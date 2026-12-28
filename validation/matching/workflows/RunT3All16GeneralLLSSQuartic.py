"""Match scalar-quartic and optional gauge terms of the general one-loop LLSS boundary."""

from __future__ import annotations


import argparse
from dataclasses import dataclass, field
import json
from pathlib import Path

import numpy as np

from validation.matching.background.general_batch1_api import decode_native
from validation.matching.NativeExpressionChecks import _direct_uv_integrals
from Numerical.Pipeline import _baseline
from Numerical.matching.ScalarMatching import b0bar, mass_eigenbasis, scalar_gauge_ward_residuals
from validation.rge.wilson.coordinates import embed_c5, symmetrize
from validation.rge.All16ConditionalFullWilsonTrial import higgs_quartic
from validation.rge.BCScalarEFTBackground import evolve, gauge_tensors
from Numerical.sources.OperatorBasis import scalar_basis
from Numerical.running.Wilson import TensorBasis
from validation.rge.CheckT3All16LLSSQuartic import (
    classes, native_two_yukawa, potential_channels, sum_heavy,
)
from validation.matching.CheckT3All16SignedBaselinePortal import (
    ALL_MODELS, HBAR, MASSES, MU_F, MU_S, PORTAL, REPRESENTATIONS, SCALAR_SQUARES, TOL, archived_data_dir,
    encode, insist, matrix, original_basis, portal_tensor, quartic_tensor, read_json,
    relative, select_rows, sha,
)
from validation.matching.bc_majorana_llss import read_operator
from validation.rge.workflows.RunT3All16CoupledLLSS import (
    HIGGS, INIT_QUARTIC, LEPTONS, LEPTON_LABELS, SM_NAMES,
    coupling_factory, run_smeft, scalar_match, transport,
)
from validation.matching.workflows.fixed_order_references import BASE_YUKAWA_SCALE, BILINEAR_FRACTION, EXTRA_QUARTIC, EXTRA_YUKAWA_SCALE, runt3_all16_general_fixed_order_MANIFEST as MANIFEST, PROBE_SEED, runt3_all16_general_fixed_order_ROOT as ROOT, TENSORS, action_tensor, field_maps, loop_coefficients, numerator, probe_inputs, scalar_mass
from validation.matching.workflows.RunT3All16IndexedLLSS import group_projector, registry, ward_checks
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import llss
from validation.matching.RunT3D2NativeLLSSAudit import (
    B2_SUBDIR, MODEL as D2, QUARTICS as D2_QUARTICS, SECTORS, project as project_d2,
    read_terms as read_d2_terms,
)
from validation.matching.self_bilinear.RunT3D2LLSSRunningBenchmark import beta_small
from validation.matching.T3GeneralLLSSGauge import finite_gauge_boundary


def kernel(q, tree):
    """Coefficient of the pole and of log(mu_F^2/M_r^2), before 1/M_r."""
    return 0.5 * np.einsum("abcd,rijcd->rijab", q, tree, optimize=True)


def hard_boundary(pair, mu_f, *, masses=MASSES):
    return HBAR * sum_heavy((1 + 2*np.log(mu_f/masses))/masses, pair)


def contraction_checks(q, tree, rotation, radial, bubbles):
    pair = kernel(q, tree)
    q_rotated = rotation.T @ q @ rotation
    tree_rotated = rotation.T @ tree @ rotation
    direct = -HBAR * np.einsum("abcd,rijcd,rcd->ijab", q_rotated, tree_rotated, radial, optimize=True) / 2
    # Normalize an identically zero action with the product norm.
    product_norm = HBAR * np.linalg.norm(q) * np.linalg.norm(tree) / min(MASSES)
    scale = np.linalg.norm(direct)
    if scale < 1e-12 * product_norm:
        scale = product_norm
    scale = max(scale, 1e-300)
    residuals = {}
    for mu_f, bubble in bubbles.items():
        soft = -HBAR * np.einsum("abcd,ijcd,cd->ijab", q_rotated,
                                 sum_heavy(1/MASSES, tree_rotated), bubble, optimize=True) / 2
        residuals[f"hard_plus_soft_vs_UV_at_{mu_f:g}_GeV"] = float(
            np.linalg.norm(hard_boundary(pair, mu_f) + soft - direct) / scale)
    return pair, residuals


def archived_quartic_check(model, grouped, cgs, channels, values, tree):
    """Compare the action to every ordinary archived quartic Laurent component."""
    checks = {}
    for name, q in channels.items():
        pair = kernel(q, tree)
        terms = grouped.get(name, ())
        if terms:
            native = native_two_yukawa(terms, name, cgs, original_basis(model), values, tree.shape)
            checks[name] = max(relative(native["PL", part], pair) for part in ("constant", "pole", "log"))
        else:
            checks[name] = float(np.linalg.norm(pair) / (np.linalg.norm(q)*np.linalg.norm(tree)))
    return checks


def d2_native_check(values, q, tree_by_flavour):
    """Check the complex D(-2) extra quartic against the native split-field export."""
    name = D2_QUARTICS[1]
    terms, provenance, _ = read_d2_terms(ROOT)
    directory = ROOT / B2_SUBDIR / D2 / "native_matching/data"
    cgs = registry(read_json(directory / "eft1_after_F_wilson_seed.json")["CGRegistry"])
    raw = select_rows(directory / "eft1_after_F_tree_inputform.txt",
                      ("NewScalar1", "T3Scalar2Minus", "T3Scalar2Plus"))
    groups = {}
    for index, row in enumerate(raw):
        if "Proj[-1]" in row:
            sector, = (s for s in SECTORS if f"T3Scalar2{s}," in row)
            operator, _ = read_operator(row)
            groups[sector] = group_projector(operator, cgs, D2, index, component_basis=scalar_basis(D2))
    results = project_d2([term for term in terms if term.family in ("tree", name)],
                        {**values, "MF": MASSES, name: EXTRA_QUARTIC}, MU_F)
    tree = sum_heavy(1/MASSES, tree_by_flavour)
    pair = kernel(q, tree_by_flavour)
    size = q.shape[0]

    def reconstruct(family, parts):
        projected = np.zeros_like(tree)
        for sector, g in groups.items():
            coef = sum(results[sector, "PL", family, part] for part in parts)
            projected += symmetrize(np.einsum("pq,ijab->piqjab", coef, g).reshape(6, 6, size, size))
        return projected

    return {
        "native_split_tree": relative(reconstruct("tree", ("tree",)), tree),
        "native_extra_quartic_pole": relative(reconstruct(name, ("pole",)), HBAR*sum_heavy(1/MASSES, pair)),
        "native_extra_quartic_hard": relative(reconstruct(name, ("constant", "log")), hard_boundary(pair, MU_F)),
    }, provenance


def wilson_tree_and_hard(tree, quartic, *, masses=MASSES, mu_f=MU_F):
    size = len(quartic)
    basis = TensorBasis(len(LEPTON_LABELS), size, tuple(map(tuple, LEPTONS)), tuple(HIGGS))
    heavy = np.arange(4, size)
    indices = np.ix_(LEPTONS.ravel(), LEPTONS.ravel(), heavy, heavy)
    hard_hh = 0.5*HBAR*np.einsum(
        "rijab,ABab,r->ijAB", tree, quartic[:4, :4, 4:, 4:],
        (1+2*np.log(mu_f/masses))/masses, optimize=True)
    hard = embed_c5(matrix(hard_hh), basis)
    tree_seed = np.zeros_like(hard)
    tree_seed[indices] = sum_heavy(1/masses, tree)
    return tree_seed, hard, indices


def with_higgs_background(quartic, mass, sm, *, higgs_mass_squared=None):
    size = len(quartic)
    q = quartic + sm["lambdaH"]*higgs_quartic(size)
    full_mass = np.zeros((size, size))
    full_mass[4:, 4:] = mass
    if higgs_mass_squared is None:
        higgs_mass_squared = -0.5*sm["lambdaH"]*246.22**2
    full_mass[:4, :4] = higgs_mass_squared*np.eye(4)
    return q, full_mass


def running_response(model, tree, ordinary, extra, q, mass, strict, sm, gauge_boundary=None):
    """Run both Wilson boundary choices on the same scalar-EFT background."""
    q, full_mass = with_higgs_background(q, mass, sm)
    tree_seed, hard, indices = wilson_tree_and_hard(tree, q)
    base = hard + tree_seed
    base[indices] += ordinary
    extension = np.zeros_like(base)
    extension[indices] = extra
    seeds = [base, extension]
    if gauge_boundary is not None:
        gauge_seed = np.zeros_like(base)
        gauge_seed[indices] = gauge_boundary
        seeds.append(gauge_seed)
    background, _ = evolve(model, sm, full_mass, q, MU_F, MU_S, rtol=1e-9)
    factory = coupling_factory(model)
    strict_wilson = hard + HBAR*np.log(MU_S/MU_F)*beta_small(tree_seed, factory(sm, q))
    strict_adm, _ = scalar_match(strict_wilson, q, full_mass, tree=tree_seed)

    def at(t):
        g, _, quartic = background(float(np.clip(np.exp(t), MU_S, MU_F)))
        return factory(g, quartic)

    final, _ = transport([*seeds, sum(seeds)], at, rtol=1e-9)
    coarse, _ = transport(seeds, at, rtol=2e-7)
    sm_s, mass_s, q_s = background(MU_S)
    at_threshold = [scalar_match(x, q_s, mass_s)[0] for x in final]
    c_total = at_threshold[-1]
    c_quartic = c_total if gauge_boundary is None else at_threshold[0]+at_threshold[1]
    low = 91.1876
    low_parts = [
        decode_native(run_smeft(x, sm_s, low)["C5_low_GeVinv"]) for x in at_threshold
    ]
    low_quartic = low_parts[-1] if gauge_boundary is None else low_parts[0]+low_parts[1]
    ward = scalar_gauge_ward_residuals(q_s, mass_s[4:, 4:], gauge_tensors(model)[0])
    return {
        "checks": {
            "strict_ADM_and_scalar_bubble_vs_radial": relative(strict_adm, strict),
            "scalar_background_quartic_Ward": ward["quartic_invariance_relative"],
            "scalar_background_mass_Ward": ward["mass_commutator_relative"],
            "Wilson_superposition": relative(sum(final[:-1]), final[-1]),
            "Wilson_solver_convergence": max(relative(a, b) for a, b in zip(coarse, final)),
            "scalar_threshold_superposition": relative(sum(at_threshold[:-1]), c_total),
            "SMEFT_superposition": relative(sum(low_parts[:-1]), low_parts[-1]),
        },
        "low_scale_GeV": low,
        "low_scale_relative_extra_quartic_boundary_shift": relative(low_quartic, low_parts[0]),
        "all_quartic_boundary_running_C5_vs_strict_at_muS": relative(c_quartic, strict),
        "C5_muS_GeVinv": {"with_extras": encode(c_quartic), "extra_boundary_only": encode(at_threshold[1])},
        "C5_low_GeVinv": {"with_extras": encode(low_quartic), "extra_boundary_only": encode(low_parts[1])},
        **({"gauge_boundary": {
            "low_scale_relative_shift": float(np.linalg.norm(low_parts[2]) /
                                              max(np.linalg.norm(low_parts[-1]), np.linalg.norm(low_quartic))),
            "delta_C5_muS_GeVinv": encode(at_threshold[2]),
            "delta_C5_low_GeVinv": encode(low_parts[2]),
            "combined_C5_low_GeVinv": encode(low_parts[-1]),
        }} if gauge_boundary is not None else {}),
    }


@dataclass(frozen=True)
class GeneralBoundary:
    baseline_yukawas: dict[str, np.ndarray]
    yukawas: dict[str, np.ndarray]
    tree: np.ndarray
    mass: np.ndarray
    quartic: np.ndarray
    ordinary_hard_quartic: np.ndarray
    extra_hard_quartic: np.ndarray
    hard_gauge: np.ndarray | None
    sm: dict
    fermion_masses: np.ndarray = field(default_factory=lambda: MASSES.copy())
    fermion_scale: float = MU_F
    higgs_mass_squared: float | None = None


def assemble_boundary(model, source, manifest, *, include_gauge):
    records, y, values, bilinear, _ = probe_inputs(model, source, manifest)
    maps = field_maps(model)
    mass = scalar_mass(model, bilinear, maps)
    eigenvalues, rotation = mass_eigenbasis(mass)
    radial = np.array([[[_direct_uv_integrals(a, b, m)[1] for b in eigenvalues] for a in eigenvalues]
                       for m in MASSES])
    bubbles = {mu: np.array([[b0bar(a, b, mu) for b in eigenvalues] for a in eigenvalues])
               for mu in (MU_F, 1.29*MU_F)}
    tree, provenance = numerator(model, values)
    base_tree, _ = numerator(model, y)
    tree_norm = np.linalg.norm(sum_heavy(1/MASSES, tree))
    d1, d2, _ = REPRESENTATIONS[model[0]]
    data = archived_data_dir(model)
    seed_path = data / "eft1_after_F_scalar_quartic_seed.json"
    seed = read_json(seed_path)
    provenance[seed_path.name] = sha(seed_path)
    q_total = portal_tensor(seed, d1, d2)
    ordinary = {}
    for name, rows in potential_channels(seed).items():
        q = quartic_tensor(seed, rows, d1, d2, name, 1.)
        q_total += INIT_QUARTIC * q
        ordinary[name] = q[4:, 4:, 4:, 4:]
    loop_path = data / "eft1_after_F_one_loop_inputform.txt"
    wilson_path = data / "eft1_after_F_wilson_seed.json"
    grouped, _ = classes(llss(loop_path, loop=True))
    cgs = registry([*seed["CGRegistry"], *read_json(wilson_path)["CGRegistry"]])
    native = archived_quartic_check(model, grouped, cgs, ordinary, y, base_tree)
    provenance.update({path.name: sha(path) for path in (loop_path, wilson_path)})
    checks = {f"baseline_native/{key}": value for key, value in native.items()}
    hard_ordinary = hard_boundary(kernel(INIT_QUARTIC*sum(ordinary.values()), tree), MU_F)
    hard_extra = np.zeros_like(hard_ordinary)
    directions = {}
    for rec in records:
        name = rec["symbol"]
        q_at_probe, _, _ = action_tensor(rec, maps, EXTRA_QUARTIC)
        q_total += q_at_probe
        heavy_q = q_at_probe[4:, 4:, 4:, 4:]
        if not np.any(heavy_q):
            directions[name] = {"heavy_scalar_quartic": False}
            continue
        for label, value in (("real", 1.), ("imag", 1j)):
            q, _, _ = action_tensor(rec, maps, value)
            _, tests = contraction_checks(q[4:, 4:, 4:, 4:], tree, rotation, radial, bubbles)
            checks.update({f"{name}/{label}/{key}": err for key, err in tests.items()})
        contribution = hard_boundary(kernel(heavy_q, tree), MU_F)
        hard_extra += contribution
        directions[name] = {
            "heavy_scalar_quartic": True,
            "hard_LLSS_GeVinv_norm_at_probe": float(np.linalg.norm(contribution)),
        }
        if model == D2 and name == D2_QUARTICS[1]:
            native_checks, hashes = d2_native_check(values, heavy_q, tree)
            checks.update(native_checks)
            provenance.update({f"D2_general_{name}": digest for name, digest in hashes.items()})
    full_pair, tests = contraction_checks(q_total[4:, 4:, 4:, 4:], tree, rotation, radial, bubbles)
    checks.update(tests)
    full_hard = hard_boundary(full_pair, MU_F)
    checks["quartic_superposition"] = relative(hard_extra+hard_ordinary, full_hard)
    checks["full_quartic_LLSS_Ward"] = ward_checks(
        model, {("PL", "hard"): full_hard}, components=("hard",))["hard"]
    insist(max(checks.values()) < TOL, f"{model}: scalar-quartic matching checks failed {checks}")
    sm = {name: _baseline(name, mu_f=MU_F, mu_s=MU_S) for name in SM_NAMES}
    gauge_boundary = None
    gauge_report = {}
    if include_gauge:
        gauge_boundary, channels = finite_gauge_boundary(model, grouped, cgs, y, values, base_tree, tree, sm)
        gauge_report = {
            "channels": channels,
            "total_gauge_hard_LLSS_over_tree": float(np.linalg.norm(gauge_boundary)/tree_norm),
        }
    report = {
        "checks": checks,
        "native_extra_quartic_directions": directions,
        "full_quartic_hard_LLSS_over_tree": float(np.linalg.norm(full_hard)/tree_norm),
        "extra_quartic_hard_LLSS_over_tree": float(np.linalg.norm(hard_extra)/tree_norm),
        **({"gauge": gauge_report} if include_gauge else {}),
        "source_sha256": provenance,
    }
    return GeneralBoundary(y, values, tree, mass, q_total, hard_ordinary, hard_extra, gauge_boundary, sm), report


def audit(model, source, manifest, run, *, include_gauge=False):
    b, report = assemble_boundary(model, source, manifest, include_gauge=include_gauge)
    report["running"] = {}
    if run:
        _, strict, _ = loop_coefficients(b.tree, b.quartic, b.mass, (MU_F, MU_S))
        running = running_response(model, b.tree, b.ordinary_hard_quartic, b.extra_hard_quartic,
                                   b.quartic, b.mass, strict, b.sm, gauge_boundary=b.hard_gauge)
        insist(max(running["checks"].values()) < 2e-8, f"{model}: running checks failed {running['checks']}")
        report["running"] = running
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=ALL_MODELS, action="append")
    parser.add_argument("--run-evolution", action="store_true")
    parser.add_argument("--include-gauge", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    source, manifest = read_json(TENSORS), read_json(MANIFEST)
    insist(source["format"] == "stage22-exact-tensors-v1" and source["source"] == "MatcheteInvariantTensors",
           "Expected the native quartic export")
    reports, failed = {}, {}
    for model in dict.fromkeys(args.model or ALL_MODELS):
        try:
            row = audit(model, source["models"][model], manifest["models"][model], args.run_evolution,
                        include_gauge=args.include_gauge)
            reports[model] = row
            extra = row["extra_quartic_hard_LLSS_over_tree"]
            message = f"{model}: max matching check {max(row['checks'].values()):.3e}; extra quartic hard LLSS/tree {100*extra:.6g}%"
            if row["running"]:
                impact = row["running"]["low_scale_relative_extra_quartic_boundary_shift"]
                message += f"; low-scale C5 shift {100*impact:.6g}%"
            if args.include_gauge:
                gauge = row["gauge"]
                maximum = max(max(channel["checks"].values()) for channel in gauge["channels"].values())
                message += f"; max gauge check {maximum:.3e}; gauge hard LLSS/tree {100*gauge['total_gauge_hard_LLSS_over_tree']:.6g}%"
                if row["running"]:
                    shift = row["running"]["gauge_boundary"]["low_scale_relative_shift"]
                    message += f"; gauge low-scale C5 shift {100*shift:.6g}%"
            print(message, flush=True)
        except (OSError, ValueError, KeyError, RuntimeError) as error:
            failed[model] = str(error)
            print(f"{model}: FAILED {error}", flush=True)
    result = {
        "passed": len(reports), "failed": failed, "models": reports,
        "scope": "Scalar-quartic sector of the one-loop LLSS boundary. The UV radial check uses the same component vertices. "
                 "The optional coupled flow uses tree-continuous renormalisable boundaries. "
                 "The finite one-loop LLSS insertions contribute to C5 starting at two-loop order. "
                 "Four-Yukawa LLSS and other two-loop C5 terms are outside this calculation.",
        "gauge_source": ("Baseline native Laurent terms, transported to the additional Yukawa channel by neutral scalar conjugation. "
                         "The matching logarithm is also checked against the UV–EFT1 beta difference."
                         if args.include_gauge else None),
        "scales_GeV": {"mu_F": MU_F, "mu_S": MU_S, "F_masses": MASSES.tolist()},
        "probe": {
            "yukawa_seed": PROBE_SEED, "baseline_yukawa_scale": BASE_YUKAWA_SCALE,
            "extra_yukawa_scale": EXTRA_YUKAWA_SCALE, "lambdaT3": encode(np.asarray(PORTAL)),
            "ordinary_heavy_scalar_quartic": INIT_QUARTIC, "extra_quartic": encode(np.asarray(EXTRA_QUARTIC)),
            "scalar_masses_before_bilinear_GeV": np.sqrt(SCALAR_SQUARES).tolist(),
            "bilinear_over_lightest_baseline_scalar_mass_squared": encode(np.asarray(BILINEAR_FRACTION)),
        },
        "source_sha256": {path.relative_to(ROOT).as_posix(): sha(path) for path in (TENSORS, MANIFEST)},
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Report: {args.output}")
    return int(bool(failed))


if __name__ == "__main__":
    raise SystemExit(main())
