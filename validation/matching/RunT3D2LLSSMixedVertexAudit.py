"""Audit D(-2) neutral-scalar mixed Yukawa matching in the archived native basis."""

from __future__ import annotations


import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from validation.matching.conditional.hard_llhh_source import extract_inventory
from Numerical.matching.mass_basis.FermionMassBasis import _heavy_mass_basis_data
from validation.rge.GeneralT3DynamicFermionWilson import uv_from_json
from validation.matching.self_bilinear.RunT3D2LLSSPortalHandoff import check_scalar_source, snapshot, source_scalar_projection
from validation.matching.self_bilinear.RunT3D2LLSSRunningBenchmark import EXTRA_HIGGS, independent_uv
from validation.matching.RunT3D2NativeLLSSAudit import (
    B2_SUBDIR, HBAR, MODEL, QUARTICS, ROOT, SECTORS, TOL, encode_native, insist,
    native_split_scalar_squared_masses, project, read_json, read_terms, relative, sha,
)

FAMILY = "y2_sector_cubic"
PARTS = ("pole", "constant", "log", "two_mass")
TOLERANCE = 1e-10


def sym(matrices):
    return (matrices + matrices.swapaxes(-1, -2)) / 2


def two_mass_radial(masses):
    """Minus the Euclidean radial integral after the massless numerator cancels.

    The change of variable k_E² = M_r² * t/(1-t) makes both the equal-
    and unequal-mass limits regular. Keep both independent heavy indices.
    """
    matrix = np.empty((len(masses), len(masses)))
    for r, m_r in enumerate(masses):
        for s, m_s in enumerate(masses):
            ratio = (m_s / m_r)**2
            integral = quad(lambda t: 1. / (t + ratio * (1. - t)), 0., 1., epsabs=1e-13)[0]
            matrix[r, s] = -integral / m_r**2
    return matrix


def amplitudes(values, mu, radial, *, symmetric_kinetic=False):
    """Independent leading-power external-leg, vertex and box contractions.

    With a,b real singlet indices, use Y_-=(y2+y2Conj)/sqrt(2) and
    Y_+=-i(y2-y2Conj)/sqrt(2) in the PR orientation. The weak contraction
    transports the two normalized singlet Yukawa tensors along the open
    line, leaving the tree triplet CG. The one-mass triangle is weighted by
    the inner propagator mass M_s and the exchange denominator 1/M_r.
    The two-mass box uses the chirality-flipping M_r numerator.
    """
    y1, y2, extra, mass = (values[name] for name in ("y1", "y2", "y2Conj", "MF"))
    y = np.stack((y2 + extra, -1j * (y2 - extra))) / np.sqrt(2)
    yc = y.conj()
    # A pair of unbarred internal-scalar vertices gives sum_b Y_b Y_b.
    # Expanding +/- gives this neutral mixed spurion directly.
    pair = np.einsum("pr,qs->pqrs", y2, extra) + np.einsum("pr,qs->pqrs", extra, y2)
    tree = np.einsum("pr,aqr,r->apq", y1, y, 1 / mass)
    logs = 2 * np.log(mu / mass)
    triangle_constant = quad(lambda x: -np.log(x), 0., 1., epsabs=1e-13)[0]
    lepton_constant = quad(lambda x: -(1-x)*np.log(x), 0., 1., epsabs=1e-13)[0]
    scalar_constant = quad(lambda x: -np.log(x)-(1-x), 0., 1., epsabs=1e-13)[0]
    ones = np.ones_like(mass)
    weights = {
        "pole": (0.5 * ones, ones, ones),
        "constant": (lepton_constant * ones, scalar_constant * ones, triangle_constant * ones),
        "log": (0.5 * logs, logs, logs),
    }
    result = {}
    for part, (lweight, sweight, vweight) in weights.items():
        lepton_z = np.einsum("apr,aqr,r->pq", y, yc, lweight)
        scalar_z = 4 * np.einsum("apr,bpr,r->ab", y, yc, sweight).real
        if symmetric_kinetic:
            eom_z = scalar_z
        else:
            # The archived scalar EOM assigns the mixed term to one field.
            # Its symmetric part is the two-point kinetic matrix. The
            # antisymmetric difference from the symmetric square root is
            # an infinitesimal rotation of the two real scalar fields.
            eom_z = np.diag(np.diag(scalar_z)) + 2 * np.triu(scalar_z, 1)
        insist(relative((eom_z + eom_z.T) / 2, scalar_z) < TOL,
               "Scalar field redefinition failed the kinetic cancellation")
        external = -0.5 * (
            lepton_z @ tree + tree @ lepton_z.T + np.einsum("ab,bpq->apq", eom_z, tree)
        )
        vertex = -np.einsum("pr,qksr,aks,s->apq", y1 / mass, pair, yc, vweight, optimize=True)
        result[part] = {"kinetic": HBAR * sym(external), "vertex": HBAR * sym(vertex)}
    box = np.einsum("pqrs,aks,kr,rs->apq", pair, yc, y1, mass[:, None] * radial, optimize=True)
    result["two_mass"] = {"box": HBAR * sym(box)}
    return tree, result


def compare(terms, values, mu):
    radial = two_mass_radial(values["MF"])
    tree, derived = amplitudes(values, mu, radial)
    source = project(terms, values, mu)
    norm = np.linalg.norm(tree)
    insist(norm > 0, "Nonzero probe tree required")
    pure = not (np.any(values["y2"]) and np.any(values["y2Conj"]))
    pure_box_scale = HBAR * norm * (np.linalg.norm(values["y2"])**2 + np.linalg.norm(values["y2Conj"])**2)
    errors = {}
    for part, contributions in derived.items():
        expected = sum(contributions.values())
        for chirality, target in (("PR", expected), ("PL", expected.conj())):
            native = np.stack([source[s, chirality, FAMILY, part] for s in SECTORS])
            # A pure Yukawa makes the box identically zero. Use its tree
            # times Yukawa-square scale to check roundoff in that limit.
            scale = pure_box_scale if part == "two_mass" and pure else max(
                np.linalg.norm(native), np.linalg.norm(target), 1e-100
            )
            errors[f"{part}_{chirality}"] = float(np.linalg.norm(sym(native) - target) / scale)
    insist(max(errors.values()) < TOLERANCE, f"D(-2) mixed Yukawa source mismatch: {errors}")

    # Distinguish the archived scalar field convention from a symmetric
    # kinetic square root, independently of both vertex integrals.
    _, alt = amplitudes(values, mu, radial, symmetric_kinetic=True)
    finite = sum(sum(derived[p].values()) for p in PARTS if p != "pole")
    asm_shift = sum(derived[p]["kinetic"] - alt[p]["kinetic"] for p in ("constant", "log"))
    box = derived["two_mass"]["box"]
    one_mass_vertex = derived["constant"]["vertex"] + derived["log"]["vertex"]
    full_vertex = one_mass_vertex + box
    return {
        "relative_residuals": errors,
        "maximum_relative_residual": max(errors.values()),
        "finite_full_over_tree": float(np.linalg.norm(finite) / norm),
        "finite_vertex_box_over_tree": float(np.linalg.norm(full_vertex) / norm),
        "finite_box_over_native_vertex_box": float(
            np.linalg.norm(box) / max(np.linalg.norm(full_vertex), 1e-100)
        ),
        "symmetric_kinetic_only_change_over_tree": float(np.linalg.norm(asm_shift) / norm),
        "finite_vertex_box_matrices_GeVinv": full_vertex,
    }


def check_mixed_handoff(root, values, uv_values, scalar_values, mu_f, mu_s, vertex, provenance):
    """Nonzero-spurion fixed-order scalar handoff at a common declared point."""
    check_scalar_source(root, provenance)
    path = root / B2_SUBDIR / MODEL / "one_loop_operator_ledger.json"
    ledger = read_json(path)
    extract_inventory(MODEL, ledger)
    extra_terms = [row["raw_inputform"] for row in ledger["terms"]
                   if row["sector"] == "CandidateLeptonNumberViolatingLLHH"
                   and "Proj[-1]" in row["raw_inputform"] and "y2Conj," in row["raw_inputform"]]
    insist(len(extra_terms) == 3 and all("Bar[Coupling[lambdaT3ExtraQ020101I1," in text for text in extra_terms),
           "Native LLHH mixed Higgs coupling conjugation changed")
    provenance["hard_LLHH_ledger"] = sha(path)
    y1, y2, x, mass = (values[k] for k in ("y1", "y2", "y2Conj", "MF"))
    lam, extra = (complex(uv_values[k]) for k in ("lambdaT3", EXTRA_HIGGS))
    square = native_split_scalar_squared_masses(scalar_values)
    numerator = np.einsum("pr,qr->rpq", y1, y2)
    numerator_x = np.einsum("pr,qr->rpq", y1, x)
    tree = np.stack(((y1/mass) @ (y2+x).T, -1j*(y1/mass) @ (y2-x).T)) / np.sqrt(2)

    def soft(pr, scale):
        parts = source_scalar_projection(pr, square, scale)
        return 2 * sym(lam * parts["per_unit_native_lambdaT3"] + extra.conjugate() * parts[
            "per_unit_conjugated_native_lambdaT3ExtraQ020101I1"
        ])

    source = 4 * HBAR / np.sqrt(3) * (lam*numerator.conj() + extra.conjugate()*numerator_x.conj())
    hard_flow = sym(np.einsum("rpq,r->pq", source, 1/mass))
    hard = sym(np.einsum("rpq,r->pq", source, (1+2*np.log(mu_f/mass))/mass))
    strict = hard + 2*hard_flow*np.log(mu_s/mu_f) + soft(tree, mu_s)
    direct = independent_uv(numerator, mass, square, lam, extra)["leading_power"]
    direct += independent_uv(numerator_x, mass, square, extra.conjugate(), lam.conjugate())["leading_power"]
    residual = relative(strict, direct)
    insist(residual < TOLERANCE, "Both-spurion fixed-order LLHH does not close against direct UV")
    shift = soft(vertex, mu_s)
    return {
        "fixed_order_vs_direct_leading_power_relative_residual": residual,
        "strict_one_loop_C5_GeVinv": strict,
        "isolated_vertex_and_box_insertion_at_scalar_threshold_GeVinv": shift,
        "isolated_insertion_over_strict_C5_norm": float(np.linalg.norm(shift) / np.linalg.norm(strict)),
        "scalar_threshold_GeV": mu_s,
        "convention": "Declared native Yukawa and Higgs portal values; frozen strict one loop. "
                      "The finite insertion is one contribution at two-loop order.",
    }


def audit(root):
    terms, provenance, _ = read_terms(root)
    neutral = [term for term in terms if term.family == FAMILY]
    f, s, uv_values, scalar_values = snapshot(root, provenance)
    mu = float(f["scale_GeV"])
    uv = uv_from_json(MODEL, f["native_uv_rgbeta_couplings_at_muF"], mu_f=mu)
    insist(np.count_nonzero(uv.general_couplings["y2Conj"]) == 0,
           "Archived reference benchmark must have y2Conj=0")
    basis = _heavy_mass_basis_data(
        uv, offdiagonal_atol=0., imaginary_atol=0., takagi_residual_rtol=TOL, takagi_residual_atol=TOL
    )
    rng = np.random.default_rng(33901)
    probe = {
        name: 0.16 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        for name in ("y1", "y2", "y2Conj")
    }
    mass = basis.masses_gev
    base = {"MF": mass, **probe, **dict.fromkeys(QUARTICS, 0j)}
    zeros = np.zeros((3, 3), complex)
    probes = {
        "complex_both_archived_mass_spectrum": base,
        "complex_both_shifted_matching_scale": base,
        "complex_both_exactly_degenerate": {**base, "MF": np.full(3, mass[0])},
        "complex_both_nearly_degenerate": {**base, "MF": mass[0] * np.array([1., 1+1e-12, 1-1e-12])},
        "only_y2": {**base, "y2Conj": zeros},
        "only_y2Conj": {**base, "y2": zeros},
    }
    results = {}
    for name, values in probes.items():
        scale = 1.37 * mu if name == "complex_both_shifted_matching_scale" else mu
        results[name] = compare(neutral, values, scale)

    primary = results["complex_both_archived_mass_spectrum"]
    for name in ("only_y2", "only_y2Conj"):
        insist(results[name]["finite_vertex_box_over_tree"] < TOL,
               "Mixed vertex and box must vanish when either Yukawa is zero")
    insist(primary["finite_vertex_box_over_tree"] > 1e-7 and
           primary["symmetric_kinetic_only_change_over_tree"] > 1e-7,
           "Mixed-loop or scalar EOM control is numerically trivial")
    diagonal = two_mass_radial(np.full(3, mass[0]))
    insist(relative(diagonal, np.full((3, 3), -1 / mass[0]**2)) < TOL,
           "Equal-mass Euclidean radial integral has the wrong limit")
    phases = np.exp(1j*np.array([0.21, -0.44, 0.86]))
    rephased = {**base, "y1": base["y1"] * phases.conj(),
                "y2": base["y2"] * phases, "y2Conj": base["y2Conj"] * phases}
    rotated = compare(neutral, rephased, mu)
    covariance = relative(primary["finite_vertex_box_matrices_GeVinv"],
                          rotated["finite_vertex_box_matrices_GeVinv"])
    insist(covariance < TOL, "Mixed vertex or two-mass box fails Dirac rephasing")
    handoff = check_mixed_handoff(root, base, uv_values, scalar_values, mu, float(s["scale_GeV"]),
                                  primary["finite_vertex_box_matrices_GeVinv"], provenance)
    return {
        "status": "D2MixedYukawaVertexAndBoxClosedInArchivedScalarEOMScheme",
        "model": MODEL, "muF_GeV": mu, "source_sha256": provenance,
        "source_monomials_neutral_four_yukawa": len(neutral),
        "max_relative_residual": max(row["maximum_relative_residual"] for row in results.values()),
        "heavy_Dirac_rephasing_relative_residual": covariance,
        "probes": results,
        "complex_probe_fixed_order_handoff": handoff,
        "inputs": "Deterministic complex native-coordinate probes and archived heavy masses.",
        "projection": "Lepton-exchange-symmetrized ordered native LLSS coefficients.",
        "scalar_scheme": (
            "Archived off-diagonal kinetic term removed by one triangular scalar field redefinition. "
            "A symmetric canonical transformation requires rotating the mass and portal terms as well."
        ),
        "physical_nonzero_y2Conj_benchmark_run": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = audit(ROOT)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, default=encode_native, allow_nan=False, indent=2) + "\n",
                           encoding="utf-8")
    probe = result["probes"]["complex_both_archived_mass_spectrum"]
    print("D(-2) mixed y2/y2Conj vertex and two-mass box in native EOM convention: PASSED")
    print(f"Maximum Laurent-component residual: {result['max_relative_residual']:.3e}")
    print(f"Dirac rephasing residual: {result['heavy_Dirac_rephasing_relative_residual']:.3e}")
    print(f"Finite vertex + box / tree norm, complex probe: {probe['finite_vertex_box_over_tree']:.6%}")
    handoff = result["complex_probe_fixed_order_handoff"]
    print(f"Mixed-probe fixed-order C5 vs direct UV: {handoff['fixed_order_vs_direct_leading_power_relative_residual']:.3e}")
    print("Pure-y2, pure-y2Conj and equal-mass controls: PASSED")
    print(f"Report: {args.output}")


if __name__ == "__main__":
    main()
