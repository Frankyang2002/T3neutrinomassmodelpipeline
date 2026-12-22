"""Check the general T3 fixed-order Weinberg coefficient in native coordinates."""

from __future__ import annotations


import argparse
from functools import partial
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from research.joint_scalar_matching.special_mass_v6 import _native_self_mass_block, _self_rotation
from research.parallel_t3.complete.a4_direct_hard_soft import _direct_uv_integrals
from Numerical.matching.ScalarMatching import b0bar, mass_eigenbasis, scalar_gauge_ward_residuals
from research.parallel_t3.wilson.coordinates import symmetrize
from research.running.All16ConditionalFullWilsonTrial import decode_3
from research.running.BCScalarEFTBackground import gauge_tensors
from Numerical.sources.OperatorBasis import scalar_basis
from validation.matching.CheckT3All16SignedBaselinePortal import (
    ALL_MODELS, HBAR, MASSES, MU_F, MU_S, PORTAL, REPRESENTATIONS, SCALAR_SQUARES, TOL,
    archived_data_dir, encode, insist, matrix, model_audit, portal_tensor, read_json, relative, sha,
)
from validation.matching.CheckT3BCMajoranaIndexedLLSS import parse_term, project
from validation.group_factors.RGBetaTensorAlgebra import exact
from research.orchestration.benchmarks.RunT3All16IndexedLLSS import group_projector, registry, ward_checks
from research.matching.T3FermionScalarThreshold import cubic_blocks, mass_basis

ROOT = Path(__file__).resolve().parents[3]
TENSORS = ROOT / "output/parallel_t3/wilson/matchete_native_tensors.json"
MANIFEST = ROOT / "docs/general_scalar_trial_operator_manifest.json"
SELF_TREE = ROOT / "output/general_observable/fermion_first_self_fix_v2"
SPECIES = ("H", "Hdag", "S1", "S1dag", "S2", "S2dag")
MIXED = {"B_-1", "C_-1"}
PROBE_SEED = 42
BASE_YUKAWA_SCALE = .15
EXTRA_YUKAWA_SCALE = .07
EXTRA_QUARTIC = .03+.02j
BILINEAR_FRACTION = .04+.03j


def field_maps(model):
    """Map interleaved real coordinates to each native complex scalar."""
    d1, d2, _ = REPRESENTATIONS[model[0]]
    n = 4 + 2*(d1 + d2)
    out = {}
    for name, dim, offset in zip(("H", "S1", "S2"), (2, d1, d2), (0, 4, 4 + 2*d1)):
        convert = np.zeros((dim, n), complex)
        indices = offset + 2*np.arange(dim)
        convert[np.arange(dim), indices] = 1 / np.sqrt(2)
        convert[np.arange(dim), indices+1] = 1j / np.sqrt(2)
        out[name], out[name+"dag"] = convert, convert.conj()
    return out


def action_tensor(record, maps, coupling):
    """Convert +coupling P + h.c. in L to the real fourth derivative of V."""
    names = tuple(record["species"])
    counts = tuple(names.count(name) for name in SPECIES)
    dims = tuple(maps[name].shape[0] for name in names)
    insist(len(names) == 4 and list(counts) == record["counts"] and list(dims) == record["dimensions"],
           "Unexpected ordering of native quartic axes")
    native = np.array([complex(exact(value)) for value in record["components"]]).reshape(dims)
    scale = -2 * coupling * complex(exact(record["potential_prefactor"]))
    raw = scale * np.einsum("ijkl,ia,jb,kc,ld->abcd", native, *(maps[name] for name in names), optimize=True)
    q = sum(raw.real.transpose(perm) for perm in permutations(range(4)))
    return q, native, scale


def scalar_mass(model, bilinear, maps):
    """Unbroken native Hessian with one optional complex holomorphic bilinear."""
    d1, d2, _ = REPRESENTATIONS[model[0]]
    base = np.diag(np.repeat(SCALAR_SQUARES, (2*d1, 2*d2)))
    if bilinear == 0:
        return base
    if model in MIXED:
        eps = np.array([[0., 1.], [-1., 0.]])
        kernel = maps["S1dag"][:, 4:].T @ eps @ maps["S2dag"][:, 4:]
        return base - 2*(bilinear*(kernel + kernel.T)).real
    which = 1 if model.endswith("_-2") else 0
    dim = (d1, d2)[which]
    start = 0 if which == 0 else 2*d1
    selection = slice(start, start+2*dim)
    interleave = _self_rotation(dim)
    base[selection, selection] = interleave @ _native_self_mass_block(dim, SCALAR_SQUARES[which], bilinear) @ interleave.T
    return base


def numerator(model, values, *, masses=MASSES):
    blocks, provenance = cubic_blocks(ROOT, model, values)
    positive, _, _ = mass_basis(model, blocks, masses)
    by_flavour = positive.reshape(6, len(masses), -1, positive.shape[-1])
    pairs = np.einsum("prka,qrkb->rpqab", by_flavour, by_flavour, optimize=True)
    return .5 * np.stack([symmetrize(item) for item in pairs]), provenance


def split_tree_check(model, values, tree):
    """Compare the six additional Yukawa cases to the saved split-field operators."""
    path = SELF_TREE / model.replace("+", "p").replace("-", "m") / "data/eft1_after_F_wilson_seed.json"
    seed = read_json(path)
    d1, d2, _ = REPRESENTATIONS[model[0]]
    cgs = registry(seed["CGRegistry"])
    basis = scalar_basis(model)
    group = partial(group_projector, component_basis=basis)
    parsed = [parse_term(row["TermInputForm"], cgs, model, row["Index"], indexed=True, tree=True,
                         group_projector=group, yukawa_names=frozenset(values))
              for row in seed["TreeWilsonTerms"]]
    computed = project(parsed, values, MASSES, MU_F)
    rotation = np.eye(2*(d1+d2))
    section, dim = (slice(2*d1, None), d2) if model.endswith("_-2") else (slice(0, 2*d1), d1)
    rotation[section, section] = _self_rotation(dim)
    expected = rotation.T @ tree @ rotation
    return max(relative(expected, computed["PL", "tree"]),
               relative(expected.conj(), computed["PR", "tree"])), sha(path)


def loop_coefficients(tree, q, mass, *scales, masses=MASSES):
    """Compare sequential matching to a UV radial integral in the same scalar eigenbasis."""
    squared, rotation = mass_eigenbasis(mass)
    t = rotation.T @ tree @ rotation
    p = rotation.T @ q[:4, :4, 4:, 4:] @ rotation
    integral = np.array([[[_direct_uv_integrals(a, b, m) for b in squared] for a in squared]
                         for m in masses])
    fixed_tree = np.einsum("rijab,r->ijab", t, 1/masses)
    mixing = np.einsum("ijab,ABab->ijAB", fixed_tree, p)
    sequential = []
    for mu_f, mu_s in scales:
        b = np.array([[b0bar(a, c, mu_s) for c in squared] for a in squared])
        hard = .5*HBAR*np.einsum("rijab,ABab,r->ijAB", t, p, (1+2*np.log(mu_f/masses))/masses, optimize=True)
        log = HBAR*np.log(mu_s/mu_f)*mixing
        threshold = -.5*HBAR*np.einsum("ijab,ABab,ab->ijAB", fixed_tree, p, b, optimize=True)
        sequential.append(matrix(hard + log + threshold))
    uv_exact, uv_leading = (
        -.5*HBAR*np.einsum("rijab,ABab,rab->ijAB", t, p, kernel, optimize=True)
        for kernel in (integral[..., 0], integral[..., 1])
    )
    return sequential, matrix(uv_leading), matrix(uv_exact)


def check_bilinear_spectrum(model, mass, bilinear):
    d1, d2, _ = REPRESENTATIONS[model[0]]
    if model in MIXED:
        a, b = SCALAR_SQUARES
        split = np.sqrt((a-b)**2 + 4*abs(bilinear)**2)
        expected = np.repeat(((a+b-split)/2, (a+b+split)/2), 4)
    else:
        species = 1 if model.endswith("_-2") else 0
        dimensions = (d1, d2)
        centre = SCALAR_SQUARES[species]
        expected = np.r_[np.repeat(SCALAR_SQUARES[1-species], 2*dimensions[1-species]),
                         np.repeat([centre-2*abs(bilinear), centre+2*abs(bilinear)], dimensions[species])]
    return relative(mass_eigenbasis(mass)[0], np.sort(expected))


def probe_inputs(model, source, manifest):
    records = source["tensors"]
    expected = {
        f"lambdaT3ExtraQ{''.join(map(str, block['counts']))}I{index}"
        for block in manifest["extra_quartic_structures"]
        for index in range(1, block["invariants"]+1)
    }
    insist(len(records) == len(expected) and {entry["symbol"] for entry in records} == expected,
           f"{model}: quartic directions differ from the operator manifest")
    rng = np.random.default_rng(PROBE_SEED)
    y = {name: BASE_YUKAWA_SCALE*(rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3))) for name in ("y1", "y2")}
    general_y = dict(y)
    bilinear_count = sum(block["invariants"] for block in manifest["quadratic_structures_not_enabled"])
    insist(bilinear_count in (0, 1), f"{model}: unexpected bilinear multiplicity")
    bilinear = BILINEAR_FRACTION*float(min(SCALAR_SQUARES)) if bilinear_count else 0.
    if bilinear_count and model not in MIXED:
        extra = "y2Conj" if model.endswith("_-2") else "y1Conj"
        general_y[extra] = EXTRA_YUKAWA_SCALE*(rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3)))
    return records, y, general_y, bilinear, rng


def audit(model, source, manifest):
    d1, d2, _ = REPRESENTATIONS[model[0]]
    maps = field_maps(model)
    records, y, general_y, bilinear, rng = probe_inputs(model, source, manifest)
    q_base = portal_tensor(read_json(archived_data_dir(model) / "eft1_after_F_scalar_quartic_seed.json"), d1, d2)
    q = q_base.copy()
    m = scalar_mass(model, bilinear, maps)
    gauge = gauge_tensors(model)[0]
    direction = rng.normal(size=len(q))
    checks = {}
    directions = []
    for record in records:
        value, native, scale = action_tensor(record, maps, EXTRA_QUARTIC)
        q += value
        real_direction, _, _ = action_tensor(record, maps, 1.)
        imag_direction, _, _ = action_tensor(record, maps, 1j)
        directions.extend([real_direction.ravel(), imag_direction.ravel()])
        fields = [maps[s] @ direction for s in record["species"]]
        source_value = (scale*np.einsum("ijkl,i,j,k,l", native, *fields)).real
        real_value = np.einsum("abcd,a,b,c,d", value, direction, direction, direction, direction) / 24
        ward = max(scalar_gauge_ward_residuals(tensor, m, gauge)["quartic_invariance_relative"]
                   for tensor in (real_direction, imag_direction))
        checks[record["symbol"]] = max(ward, relative(real_value, source_value))
    independent_quartic_directions = int(np.linalg.matrix_rank(np.column_stack(directions))) if directions else 0
    insist(independent_quartic_directions == 2*len(records), f"{model}: rank of complex quartic directions changed")

    tree, provenance = numerator(model, general_y)
    mass_weighted = np.einsum("rijab,r->ijab", tree, 1/MASSES)
    checks["general_tree_gauge_Ward"] = ward_checks(
        model, {("PL", "tree"): mass_weighted}, components=("tree",))["tree"]
    checks["quadratic_gauge_Ward"] = scalar_gauge_ward_residuals(q, m, gauge)["mass_commutator_relative"]
    if bilinear:
        checks["complex_bilinear_spectrum"] = check_bilinear_spectrum(model, m, bilinear)
    if len(general_y) == 3:
        checks["extra_Yukawa_vs_native_tree"], provenance["split_tree_seed"] = split_tree_check(model, general_y, mass_weighted)
    (sequential, varied_f, varied_s), uv, exact_uv = loop_coefficients(
        tree, q, m, (MU_F, MU_S), (.91*MU_F, MU_S), (MU_F, 1.33*MU_S))
    checks["general_strict_vs_UV_leading"] = relative(sequential, uv)
    checks["general_fermion_scale_variation"] = relative(varied_f, uv)
    checks["general_scalar_scale_variation"] = relative(varied_s, uv)

    ordinary, _ = numerator(model, y)
    (reduced,), _, _ = loop_coefficients(ordinary, q_base, scalar_mass(model, 0, maps), (MU_F, MU_S))
    baseline_report = model_audit(model, y)
    saved = decode_3(baseline_report["C5_GeVinv"]["strict"])
    checks["zero_extensions_recovers_validated_baseline"] = relative(reduced, saved)
    insist(max(checks.values()) < TOL, f"{model}: fixed-order validation failed {checks}")
    return {
        "checks": checks,
        "extra_quartics": len(records),
        "extra_quartic_real_directions": independent_quartic_directions,
        "extra_quadratics": int(bool(bilinear)),
        "extra_Yukawas": sorted(set(general_y)-set(y)),
        "scalar_tree_masses_GeV": np.sqrt(mass_eigenbasis(m)[0]).tolist(),
        "strict_C5_GeVinv": encode(sequential),
        "general_C5_relative_shift_vs_baseline": relative(sequential, reduced),
        "UV_power_correction_vs_leading": relative(exact_uv, uv),
        "source_sha256": {**baseline_report["source_sha256"], **provenance},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=ALL_MODELS, action="append")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    source, manifest = read_json(TENSORS), read_json(MANIFEST)
    insist(source["format"] == "stage22-exact-tensors-v1" and source["source"] == "MatcheteInvariantTensors",
           "Expected the native quartic export")
    selected = args.model or ALL_MODELS
    reports, failed = {}, {}
    for model in dict.fromkeys(selected):
        try:
            row = audit(model, source["models"][model], manifest["models"][model])
            reports[model] = row
            print(f"{model}: max {max(row['checks'].values()):.3e}; "
                  f"general fixed-order C5 shift {100*row['general_C5_relative_shift_vs_baseline']:.6g}%", flush=True)
        except (OSError, ValueError, KeyError, RuntimeError) as error:
            failed[model] = str(error)
            print(f"{model}: FAILED {error}", flush=True)
    result = {
        "passed": len(reports), "failed": failed, "models": reports,
        "scope": "Strict leading one-loop C5 with additional native scalar and Yukawa directions. "
                 "The direct UV radial quadrature shares the component vertices with the sequential formula. "
                 "Finite general LLSS matching and coupled Wilson evolution are outside this check.",
        "probe": {"mu_F_GeV": MU_F, "mu_S_GeV": MU_S, "fermion_masses_GeV": MASSES.tolist(),
                  "scalar_masses_before_bilinear_GeV": np.sqrt(SCALAR_SQUARES).tolist(),
                  "yukawa_seed": PROBE_SEED, "baseline_yukawa_scale": BASE_YUKAWA_SCALE,
                  "extra_yukawa_scale": EXTRA_YUKAWA_SCALE, "lambdaT3": encode(np.asarray(PORTAL)),
                  "extra_quartic": encode(np.asarray(EXTRA_QUARTIC)),
                  "bilinear_over_lightest_baseline_scalar_mass_squared": encode(np.asarray(BILINEAR_FRACTION)),
                  "other_baseline_quartics": 0.},
        "source_sha256": {path.relative_to(ROOT).as_posix(): sha(path) for path in (TENSORS, MANIFEST)},
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Report: {args.output}")
    return int(bool(failed))


if __name__ == "__main__":
    raise SystemExit(main())
