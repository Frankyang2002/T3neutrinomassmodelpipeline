"""Run the general T3 benchmark using validated split-mass LLSS exports."""

from __future__ import annotations


import argparse
import json
from pathlib import Path

import numpy as np

from research.parallel_t3.background.general_batch1_api import decode_native, encode_native
from research.parallel_t3.complete.a4_direct_hard_soft import split_matchete_sum
from Numerical.matching.ScalarMatching import check_quartic, mass_eigenbasis, scalar_gauge_ward_residuals
from research.parallel_t3.threshold.renormalisable import (
    fermion_gauge_matching, fermion_lepton_matching, scalar_threshold_audit,
)
from research.running.All16ConditionalFullWilsonTrial import higgs_quartic
from research.running.BCScalarEFTBackground import evolve, gauge_tensors, symmetric_slots
from Numerical.running.Wilson import gauge_ward_residual
from validation.rge.CheckT3All16LLSSQuartic import classes, sum_heavy
from validation.matching.CheckT3All16SignedBaselinePortal import (
    ALL_MODELS, HBAR, MASSES, MU_F, MU_S, PORTAL, REPRESENTATIONS, SCALAR_SQUARES, TOL, archived_data_dir,
    encode, insist, read_json, relative, sha,
)
from research.matching.aminus4.RunT3A4DirectHardSoft import _run_smeft
from research.running.workflows.RunT3All16CoupledLLSS import (
    INIT_QUARTIC, SM_NAMES, common_scalar_scale, coupling_factory, indexed_checksum_matches, indexed_source,
    scalar_match, transport,
)
from research.orchestration.benchmarks.RunT3All16GeneralFixedOrder import (
    BASE_YUKAWA_SCALE, BILINEAR_FRACTION, EXTRA_QUARTIC, EXTRA_YUKAWA_SCALE, MANIFEST, PROBE_SEED, ROOT, TENSORS,
    loop_coefficients, numerator,
)
from research.orchestration.benchmarks.RunT3All16GeneralLLSSQuartic import (
    GeneralBoundary, assemble_boundary, hard_boundary, kernel, wilson_tree_and_hard, with_higgs_background,
)
from research.orchestration.benchmarks.RunT3All16IndexedLLSS import GENERAL_YUKAWA_MODELS, combine, load_live, project, registry, ward_checks
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import llss
from research.matching.self_bilinear.RunT3D2LLSSRunningBenchmark import beta_small
from research.matching.T3FermionScalarThreshold import match_fermion_scalar
from research.matching.T3GeneralLLSSGauge import finite_gauge_boundary

OUTPUT = Path("output/parallel_t3")
BASELINE_DIR = OUTPUT / "all16_indexed_llss"
GENERAL_DIR = OUTPUT / "all16_general_indexed_llss"
BC_REUSE_DIR = OUTPUT / "bc_majorana_llss_gauge_yukawa/20261129_090219"
NATIVE_BASIS = "MatcheteRealInterleavedHiggsS1S2"
ENDPOINT_FORMAT = "t3-native-fermion-threshold-endpoint-v1"


def source_for_model(model, baseline_dir, general_dir, reuse_dirs):
    if model not in GENERAL_YUKAWA_MODELS:
        return indexed_source(model, baseline_dir, reuse_dirs, read_json(baseline_dir/"summary.json"))
    name = "indexed_general_llss.json"
    row = read_json(general_dir/"general_summary.json")["models"].get(model, {})
    insist(row.get("status") == "Passed", f"{model}: general indexed export has not passed validation")
    expected = row["source_sha256"][name]
    path = general_dir/model/name
    if not path.is_file() or not indexed_checksum_matches(path, expected):
        raise FileNotFoundError(f"{model}: {path} does not match its validated checksum")
    return path


def encode_endpoint(boundary):
    q, mass = with_higgs_background(boundary.quartic, boundary.mass, boundary.sm,
                                   higgs_mass_squared=boundary.higgs_mass_squared)
    _, q_idx, _, _ = symmetric_slots(len(q))
    return {
        "scalar_basis": NATIVE_BASIS,
        "fermion_basis": "PositiveDiagonal",
        "mu_F_GeV": boundary.fermion_scale,
        "fermion_masses_GeV": boundary.fermion_masses.tolist(),
        "yukawas": encode_native(boundary.yukawas),
        "sm": encode_native(boundary.sm),
        "heavy_scalar_mass_squared_GeV2": boundary.mass.tolist(),
        "higgs_mass_squared_GeV2": float(mass[0, 0]),
        "quartic_tensor_symmetric_entries": q[q_idx].tolist(),
    }


def assemble_native_endpoint(model, point):
    """Validate a prepared endpoint in the same field basis as matching."""
    insist(isinstance(point, dict) and point.get("scalar_basis") == NATIVE_BASIS
           and point.get("fermion_basis") == "PositiveDiagonal",
           f"{model}: supply Matchete scalar components and positive-diagonal fermion inputs")
    d1, d2, _ = REPRESENTATIONS[model[0]]
    dim = 2*(d1+d2)
    _, q_idx, _, q_slot = symmetric_slots(4+dim)
    masses = np.asarray(point["fermion_masses_GeV"], dtype=float)
    mass = np.asarray(point["heavy_scalar_mass_squared_GeV2"], dtype=float)
    entries = np.asarray(point["quartic_tensor_symmetric_entries"], dtype=float)
    mu_f = float(point["mu_F_GeV"])
    mh2 = float(point["higgs_mass_squared_GeV2"])
    insist(masses.shape == (3,) and np.isfinite(masses).all() and min(masses) > 0,
           f"{model}: expected three finite positive fermion eigenmasses")
    insist(mass.shape == (dim, dim) and entries.shape == (len(q_idx[0]),),
           f"{model}: wrong native scalar input dimensions")
    insist(np.isfinite([mu_f, mh2]).all() and mu_f > 0 and np.isfinite(entries).all(),
           f"{model}: invalid scalar parameters or fermion scale")
    squares, _ = mass_eigenbasis(mass)
    insist(np.sqrt(max(squares)) < min(mu_f, min(masses)),
           f"{model}: input scalar spectrum overlaps the fermion threshold")
    q_full = check_quartic(entries[q_slot], dim)
    insist(isinstance(point["sm"], dict) and isinstance(point["yukawas"], dict),
           f"{model}: expected SM and heavy Yukawa objects")
    sm = {name: decode_native(value) for name, value in point["sm"].items()}
    y = {name: decode_native(value) for name, value in point["yukawas"].items()}
    extra = {"y2Conj" if model.endswith("_-2") else "y1Conj"} if model in GENERAL_YUKAWA_MODELS else set()
    insist(set(y) == {"y1", "y2"} | extra and all(mat.shape == (3, 3) for mat in y.values()),
           f"{model}: incomplete or invalid heavy-mass-basis Yukawas")
    insist(set(sm) == set(SM_NAMES), f"{model}: incomplete SM inputs")
    insist(all(np.isfinite(value).all() for value in (*sm.values(), *y.values())),
           f"{model}: nonfinite Yukawa or SM input")
    for name, value in sm.items():
        if name in {"ye", "yu", "yd"}:
            insist(value.shape == (3, 3), f"{model}: invalid {name} matrix")
        else:
            insist(value.shape == () and value.imag == 0, f"{model}: expected real scalar {name}")
            sm[name] = float(value.real)
    insist(min(sm["gY"], sm["g2"], sm["g3"]) > 0, f"{model}: expected positive SM gauge couplings")
    pure_higgs = sm["lambdaH"]*higgs_quartic(len(q_full))
    quartic = q_full-pure_higgs
    scalar_checks = scalar_gauge_ward_residuals(q_full, mass, gauge_tensors(model)[0])
    scale = max(np.linalg.norm(q_full), 1e-120)
    zeros = (quartic[:4, :4, :4, :4], quartic[:4, :4, :4, 4:], quartic[:4, 4:, 4:, 4:])
    checks = {
        "input_scalar_mass_Ward": scalar_checks["mass_commutator_relative"],
        "input_scalar_quartic_Ward": scalar_checks["quartic_invariance_relative"],
        "input_Higgs_quartic_and_Z2": float(max(np.linalg.norm(part) for part in zeros)/scale),
    }
    insist(max(checks.values()) < TOL, f"{model}: invalid scalar potential for the matching basis {checks}")
    baseline = {name: y[name] for name in ("y1", "y2")}
    tree, hashes = numerator(model, y, masses=masses)
    baseline_tree, _ = numerator(model, baseline, masses=masses)
    data = archived_data_dir(model)
    loop = data/"eft1_after_F_one_loop_inputform.txt"
    seed = data/"eft1_after_F_wilson_seed.json"
    potential = data/"eft1_after_F_scalar_quartic_seed.json"
    grouped, _ = classes(llss(loop, loop=True))
    cgs = registry([*read_json(potential)["CGRegistry"], *read_json(seed)["CGRegistry"]])
    hard_gauge, gauge_report = finite_gauge_boundary(
        model, grouped, cgs, baseline, y, baseline_tree, tree, sm, masses=masses, mu_f=mu_f)
    hard_quartic = hard_boundary(kernel(quartic[4:, 4:, 4:, 4:], tree), mu_f, masses=masses)
    checks["input_finite_quartic_LLSS_Ward"] = ward_checks(
        model, {("PL", "hard"): hard_quartic}, components=("hard",))["hard"]
    insist(max(checks.values()) < TOL, f"{model}: native endpoint LLSS checks failed {checks}")
    boundary = GeneralBoundary(baseline, y, tree, mass, quartic, hard_quartic, np.zeros_like(hard_quartic),
                               hard_gauge, sm, fermion_masses=masses, fermion_scale=mu_f, higgs_mass_squared=mh2)
    return boundary, {
        "checks": checks, "gauge": {"channels": gauge_report},
        "source_sha256": {**hashes, **{path.name: sha(path) for path in (loop, seed, potential)}},
    }


def four_yukawa_boundary(model, path, boundary):
    extra, = set(boundary.yukawas)-set(boundary.baseline_yukawas) or (None,)
    live, counts = load_live(path, model, extra_yukawa=extra)
    masses, mu_f = boundary.fermion_masses, boundary.fermion_scale
    split = combine(project(live, boundary.yukawas, masses, mu_f))
    checks = {
        "native_tree_vs_component_tree": relative(split["PL", "tree"], sum_heavy(1/masses, boundary.tree)),
        "native_four_Yukawa_chirality": relative(split["PL", "hard"], split["PR", "hard"].conj()),
        "native_four_Yukawa_Ward": ward_checks(model, split, components=("hard",))["hard"],
    }
    insist(max(checks.values()) < TOL, f"{model}: indexed source disagrees with the Wilson boundary {checks}")
    return split["PL", "hard"], {
        "checks": checks, "conjugate_yukawa": extra, "distinct_heavy_mass_labels": counts,
        "source_sha256": sha(path),
    }


def fermion_threshold(model, boundary, quartic, mass, gauge):
    """Match gauge, lepton Yukawa and scalar-potential parameters at muF."""
    data = archived_data_dir(model)
    tree_path = data/"eft1_after_F_tree_inputform.txt"
    loop_path = data/"eft1_after_F_one_loop_inputform.txt"
    uv_path = data/"uv_rgbeta_rge.json"
    eft_path = data/"eft1_rgbeta_rge.json"
    tree_text = tree_path.read_text(encoding="utf-8-sig")
    rows = split_matchete_sum(loop_path.read_text(encoding="utf-8-sig"))
    sm = boundary.sm
    masses, mu_f = boundary.fermion_masses, boundary.fermion_scale
    dg, checks = fermion_gauge_matching(read_json(uv_path), read_json(eft_path), rows, sm, masses, mu_f)
    dye, lepton_checks = fermion_lepton_matching(
        tree_text, rows, sm["ye"], boundary.baseline_yukawas, masses, mu_f)
    checks.update(lepton_checks)
    extra, = set(boundary.yukawas)-set(boundary.baseline_yukawas) or (None,)
    if extra:
        # The conjugate neutral scalar has the same weak trace. The mixed
        # ordinary/conjugate graph cancels between its real and imaginary
        # orientations in the leading-power lepton kinetic threshold.
        extra_probe = {name: np.zeros_like(y) for name, y in boundary.baseline_yukawas.items()}
        extra_probe[extra.removesuffix("Conj")] = boundary.yukawas[extra]
        additional, extra_checks = fermion_lepton_matching(tree_text, rows, sm["ye"], extra_probe, masses, mu_f)
        dye = dye + additional
        checks.update({f"conjugate_{key}": val for key, val in extra_checks.items()})
    tree = sum_heavy(1/masses, boundary.tree)
    matched_m, matched_q, native_to_symmetric, scalar_checks, cubic_sources = match_fermion_scalar(
        ROOT, model, boundary.yukawas, sm["ye"], masses, mu_f, mass, quartic, tree, dye, gauge[0])
    below = {**sm, **{name: sm[name]+shift for name, shift in dg.items()}, "ye": sm["ye"]+dye}
    report = {
        "gauge_shift_below_minus_above": dg,
        "Ye_shift_below_minus_above": encode(dye),
        "scalars_above_GeV": np.sqrt(mass_eigenbasis(mass[4:, 4:])[0]).tolist(),
        "scalars_below_GeV": np.sqrt(mass_eigenbasis(matched_m[4:, 4:])[0]).tolist(),
        "quartic_tensor_shift_norm": float(np.linalg.norm(matched_q-quartic)),
        "scalar_checks": scalar_checks,
        "checks": checks,
        "source_sha256": {**{path.name: sha(path) for path in (tree_path, loop_path, uv_path, eft_path)},
                          **cubic_sources},
    }
    return below, matched_m, matched_q, native_to_symmetric, report


def smeft(c5, sm, low, mu_s):
    endpoint = {
        "scale_GeV": mu_s, "no_heavy_fermions_active": True,
        "native_eft1_rgbeta_couplings_at_muS": encode_native(sm),
    }
    out = _run_smeft(c5, endpoint, low, boundary="T3 general simultaneous scalar matching",
                    status="GeneralT3ThresholdBenchmark")
    out["renormalisable_boundary"] = "Finite Higgs potential and gauge matching at the simultaneous scalar threshold"
    return out


def evolve_matched(model, boundary, four, low):
    masses, mu_f = boundary.fermion_masses, boundary.fermion_scale
    q_uv, m_uv = with_higgs_background(boundary.quartic, boundary.mass, boundary.sm,
                                     higgs_mass_squared=boundary.higgs_mass_squared)
    tree, hh, heavy = wilson_tree_and_hard(boundary.tree, q_uv, masses=masses, mu_f=mu_f)
    seeds = {"tree_and_hard_LLHH": tree+hh}
    for name, coefficient in (
        ("finite_quartic_LLSS", boundary.ordinary_hard_quartic+boundary.extra_hard_quartic),
        ("finite_gauge_LLSS", boundary.hard_gauge),
        ("finite_four_Yukawa_LLSS", four),
    ):
        piece = np.zeros_like(tree)
        piece[heavy] = coefficient
        seeds[name] = piece
    gauge = gauge_tensors(model)
    sm_f, mass_f, q_f, rotation, fermion = fermion_threshold(model, boundary, q_uv, m_uv, gauge)
    # The B/C Majorana native result uses a one-sided scalar EOM shift for
    # mixing between distinct doublets. Canonicalise Wilson inputs along
    # with the symmetric kinetic normalisation in the potential. The six
    # complex neutral-scalar exports treat Re and Im as one field label.
    initial = [rotation @ c @ rotation.T for c in seeds.values()]
    floor = min(MU_S, mu_f/2, np.sqrt(mass_eigenbasis(mass_f[4:, 4:])[0].min())/2)
    couplings = coupling_factory(model)

    def solve(rtol, inputs):
        at, n_bg = evolve(model, sm_f, mass_f, q_f, mu_f, floor, rtol=rtol)
        mu_s, residual = common_scalar_scale(at, floor, upper=mu_f)

        def point(t):
            g, _, q = at(float(np.clip(np.exp(t), floor, mu_f)))
            return couplings(g, q)

        wilson, n_w = transport(inputs, point, rtol=rtol, mu_s=mu_s, mu_f=mu_f)
        return mu_s, residual, at(mu_s), wilson, (n_bg, n_w)

    mu_s, scale_check, (sm_s, mass_s, q_s), fine, fine_counts = solve(1e-9, initial)
    mu_coarse, _, (sm_coarse, mass_coarse, q_coarse), coarse, coarse_counts = solve(2e-7, [*initial, sum(initial)])
    uv_point = couplings(boundary.sm, q_uv)
    strict_wilson = hh + HBAR*np.log(mu_s/mu_f)*beta_small(tree, uv_point)
    strict, _ = scalar_match(strict_wilson, q_uv, m_uv, tree=tree, mu_s=mu_s)
    _, radial, _ = loop_coefficients(boundary.tree, q_uv, boundary.mass, (mu_f, mu_s), masses=masses)
    total_wilson = sum(fine)
    c5, squares = scalar_match(total_wilson, q_s, mass_s, mu_s=mu_s)
    by_source = {name: scalar_match(value, q_s, mass_s, mu_s=mu_s)[0]
                 for name, value in zip(seeds, fine, strict=True)}
    below, scalar, scalar_checks = scalar_threshold_audit(mass_s, q_s, sm_s, gauge, mu_s)
    scalar_ward = scalar_gauge_ward_residuals(q_s, mass_s[4:, 4:], gauge[0])
    scalar_rotation = np.eye(len(mass_s))
    scalar_rotation[4:, 4:] = np.linalg.qr(np.random.default_rng(291).normal(size=mass_s[4:, 4:].shape))[0]
    rotated_quartic = np.einsum("ai,bj,ck,dl,ijkl->abcd", *([scalar_rotation]*4), q_s, optimize=True)
    rotated_c5, _ = scalar_match(scalar_rotation @ total_wilson @ scalar_rotation.T, rotated_quartic,
                                scalar_rotation @ mass_s @ scalar_rotation.T, mu_s=mu_s)
    checks = {
        **fermion["checks"], **scalar_checks,
        "scalar_geometric_mean": scale_check,
        "scalar_scale_solver_convergence": relative(mu_coarse, mu_s),
        "background_mass_solver_convergence": relative(mass_coarse, mass_s),
        "background_quartic_solver_convergence": relative(q_coarse, q_s),
        "background_SM_solver_convergence": max(relative(sm_coarse[name], value) for name, value in sm_s.items()),
        "strict_one_loop_vs_same_point_radial_UV": relative(strict, radial),
        "wilson_solver_convergence": max(relative(a, b) for a, b in zip(fine, coarse[:-1], strict=True)),
        "wilson_superposition": relative(sum(coarse[:-1]), coarse[-1]),
        "endpoint_Wilson_Ward": max(gauge_ward_residual(total_wilson, t, theta)
                                    for _, pairs in uv_point[0].gauge[:2] for t, theta in pairs),
        "endpoint_scalar_mass_Ward": scalar_ward["mass_commutator_relative"],
        "endpoint_scalar_quartic_Ward": scalar_ward["quartic_invariance_relative"],
        "scalar_threshold_superposition": relative(c5, sum(by_source.values())),
        "scalar_threshold_joint_basis_covariance": relative(c5, rotated_c5),
    }
    insist(max(checks.values()) < 2e-8, f"{model}: combined threshold/evolution checks failed {checks}")

    full = smeft(c5, below, low, mu_s)
    low_full = decode_native(full["C5_low_GeVinv"])
    low_parts = {name: decode_native(smeft(value, below, low, mu_s)["C5_low_GeVinv"])
                 for name, value in by_source.items()}
    checks["SMEFT_superposition"] = relative(low_full, sum(low_parts.values()))
    insist(checks["SMEFT_superposition"] < 2e-8, f"{model}: SMEFT linearity check failed")
    baseline = low_parts["tree_and_hard_LLHH"]
    return {
        "checks": checks,
        "mu_S_GeV": mu_s,
        "scalars_at_muS_GeV": np.sqrt(squares).tolist(),
        "fermion_threshold": fermion,
        "scalar_threshold": scalar,
        "SMEFT": full,
        "strict_C5_at_muS_GeVinv": encode(strict),
        "running_C5_at_muS_relative_shift_vs_strict": relative(c5, strict),
        "finite_LLSS_relative_low_scale_shift": relative(low_full, baseline),
        "finite_LLSS_source_norms_over_total_low_C5": {
            name: float(np.linalg.norm(value)/max(np.linalg.norm(low_full), 1e-120))
            for name, value in low_parts.items() if name != "tree_and_hard_LLHH"
        },
        "low_C5_part_GeVinv": {name: encode(value) for name, value in low_parts.items()},
        "solver_evaluations": {"fine_background_and_Wilson": fine_counts, "coarse_background_and_Wilson": coarse_counts},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-indexed-dir", type=Path, default=BASELINE_DIR)
    parser.add_argument("--general-indexed-dir", type=Path, default=GENERAL_DIR)
    parser.add_argument("--reuse-run-dir", type=Path, action="append", default=[])
    parser.add_argument("--model", choices=ALL_MODELS, action="append")
    parser.add_argument("--low-scale", type=float, default=91.1876)
    parser.add_argument("--endpoint-json", type=Path,
                        help="Read model input_endpoint entries from a native matching endpoint report")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not np.isfinite(args.low_scale) or args.low_scale <= 0:
        parser.error("--low-scale must be positive and finite")
    endpoints = None
    if args.endpoint_json is None:
        sources, manifest = read_json(TENSORS), read_json(MANIFEST)
        insist(sources["format"] == "stage22-exact-tensors-v1" and sources["source"] == "MatcheteInvariantTensors",
               "Expected the native quartic export")
        if args.low_scale >= MU_F:
            parser.error("--low-scale must be below the fermion threshold")
    else:
        document = read_json(args.endpoint_json)
        source_fingerprint = sha(args.endpoint_json)
        if document.get("input_endpoint_format") != ENDPOINT_FORMAT:
            parser.error(f"--endpoint-json must declare the {ENDPOINT_FORMAT} input convention")
        endpoints = document.get("models")
        if not isinstance(endpoints, dict) or not endpoints or set(endpoints)-set(ALL_MODELS):
            parser.error("--endpoint-json must contain at least one known T3 model in 'models'")
    catalogue = tuple(dict.fromkeys(args.model or (ALL_MODELS if endpoints is None else endpoints)))
    reuse = (*args.reuse_run_dir, BC_REUSE_DIR)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    rows = {}
    for model in catalogue:
        try:
            path = source_for_model(model, args.baseline_indexed_dir, args.general_indexed_dir, reuse)
            if endpoints is None:
                boundary, matching = assemble_boundary(model, sources["models"][model],
                                                       manifest["models"][model], include_gauge=True)
            else:
                boundary, matching = assemble_native_endpoint(model, endpoints[model]["input_endpoint"])
            insist(args.low_scale < boundary.fermion_scale, f"{model}: low scale is above the fermion threshold")
            four, native = four_yukawa_boundary(model, path, boundary)
            row = evolve_matched(model, boundary, four, args.low_scale)
            rows[model] = {"status": "Passed", **row, "quartic_and_gauge_matching": matching,
                           "indexed_LLSS": native, "input_endpoint": encode_endpoint(boundary)}
            print(f"{model}: PASSED; muS {row['mu_S_GeV']:.7g} GeV; strict UV residual "
                  f"{row['checks']['strict_one_loop_vs_same_point_radial_UV']:.3e}; "
                  f"finite LLSS low C5 shift {100*row['finite_LLSS_relative_low_scale_shift']:.6g}%", flush=True)
        except (OSError, ValueError, RuntimeError, KeyError, TypeError) as error:
            rows[model] = {"status": "Failed", "reason": str(error)}
            print(f"{model}: FAILED, {error}", flush=True)
        passed = sum(row["status"] == "Passed" for row in rows.values())
        report = {
            "requested": len(catalogue), "passed": passed, "failed": len(rows)-passed,
            "pending": len(catalogue)-len(rows), "models": rows,
            "low_scale_GeV": args.low_scale,
            "input_endpoint_format": ENDPOINT_FORMAT,
            "quartic_tensor_order": "Lexicographic nondecreasing zero-based index quadruples in 4+2(dS1+dS2) dimensions",
            **({"mu_F_GeV": MU_F, "fermion_masses_GeV": MASSES.tolist(), "probe": {
                "scalar_masses_before_bilinear_GeV": np.sqrt(SCALAR_SQUARES).tolist(),
                "Yukawa_seed": PROBE_SEED, "baseline_Yukawa_scale": BASE_YUKAWA_SCALE,
                "extra_Yukawa_scale": EXTRA_YUKAWA_SCALE,
                "lambdaT3": encode(np.asarray(PORTAL)),
                "ordinary_heavy_scalar_quartic": INIT_QUARTIC,
                "extra_quartic": encode(np.asarray(EXTRA_QUARTIC)),
                "bilinear_over_lightest_baseline_scalar_mass_squared": encode(np.asarray(BILINEAR_FRACTION)),
            }, "general_input_files_sha256": {path.relative_to(ROOT).as_posix(): sha(path)
                                              for path in (TENSORS, MANIFEST)}}
               if endpoints is None else {"input_endpoint_file": args.endpoint_json.as_posix(),
                                         "input_endpoint_sha256": source_fingerprint}),
            "scope": ("General complex-coupling benchmark at the common fermion threshold. "
                      "Ordinary non-topology Higgs portals are zero at the probe. "
                      if endpoints is None else "Explicit Matchete real scalar and positive-diagonal fermion endpoint. ")
                     + "Complete audited LLSS sectors: scalar quartic, gauge and split-mass four-Yukawa. "
                     "Finite renormalisable gauge, Ye and scalar-potential matching at muF; finite Higgs "
                     "potential and gauge matching at one common running scalar scale. "
                     "The same-point radial comparison tests the strict leading-power one-loop C5. "
                     "Finite one-loop LLSS contributes to C5 starting at two loops, within the RGE-improved result.",
        }
        temporary = args.output.with_name(args.output.name+".tmp")
        temporary.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        temporary.replace(args.output)
    print(f"Report: {args.output}")
    return int(passed != len(catalogue))


if __name__ == "__main__":
    raise SystemExit(main())
