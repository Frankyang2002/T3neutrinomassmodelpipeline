"""Reconcile the Majorana B/C four-Yukawa LLSS logs in the two scalar bases."""

from __future__ import annotations


import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from Numerical.matching.ScalarMatching import b0bar, mass_eigenbasis
from research.parallel_t3.wilson.coordinates import symmetrize
from research.running.Aminus4EFT1Couplings import su2_generators
from validation.matching.CheckT3BCMajoranaIndexedLLSS import load_archive, load_live, parse_term, project
from validation.matching.RunT3BCMajoranaLLSSGaugeYukawaAudit import (
    CHIRAL, HBAR, M_COMMON, M_SPLIT, MU, tree_derivative, uv_betas,
)
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import (
    MODEL_COUNTS, TOL, YUKAWAS, evaluate, flavour_rows, read_json, relative, sha,
)


def pl_yukawa_block(model, values):
    """Cubic coefficients with indices (L, F, real scalar), in the PL convention."""
    # S1bar carries the delta/Pauli invariant and S2 is related by SU(2)
    # pseudoreality. The triplet normalization and relative sign are checked
    # against the full archived tree coefficient.
    eps = np.array([[0., 1.], [-1., 0.]])
    if model == "B_-1":
        g1 = np.eye(2)[:, None, :]
        g2 = g1 @ eps
    else:
        g1 = np.asarray(su2_generators(2)).transpose(1, 0, 2) * (2 / 3**.25)
        g2 = -(g1 @ eps)
    maps = (np.kron(np.eye(2), np.array([1, -1j]) / np.sqrt(2)),
            np.kron(np.eye(2), np.array([1, 1j]) / np.sqrt(2)))
    blocks = []
    for key, group, real_map in zip(("y1", "y2"), (g1, g2), maps):
        block = np.einsum("pr,iAa,ab->pirAb", values[key].conj(), group, real_map)
        blocks.append(block.reshape(6, 3 * group.shape[1], 4))
    return np.concatenate(blocks, axis=2)


def scalar_pair_action(coeff, left):
    """Infinitesimal action on the two symmetric scalar indices."""
    leg = np.einsum("ac,...cb->...ab", left, coeff, optimize=True)
    return leg + leg.swapaxes(-1, -2)


def trace_gram(block, weights):
    heavy_weights = np.repeat(weights, block.shape[1] // 3)
    # The symmetric Weyl Yukawa tensor has both LF and FL blocks.
    return 2 * np.einsum("ira,irb,r->ab", block.conj(), block, heavy_weights,
                         optimize=True).real


def mixed_kinetic_bases(gram):
    offdiag = np.zeros_like(gram)
    offdiag[:4, 4:] = gram[:4, 4:]
    # Matchete's AdjustEOMShifts retains one scalar's EOM shift.
    # With the coefficient's first index final, it doubles the upper block.
    return offdiag + offdiag.T, 2 * offdiag


def trace_family(term):
    internal = [(name, indices[1]) for name, _, indices in term.factors
                if name in YUKAWAS and indices[0] == (3, "Flavor")]
    if len(internal) != 2:
        raise ValueError("Expected two internal lepton Yukawa factors")
    if internal[0][1] != internal[1][1]:
        return "matrix"
    return "diagonal_trace" if internal[0][0] == internal[1][0] else "mixed_trace"


def read_terms(rows, registry, model, *, indexed, tree):
    return [parse_term(row, registry, model, i, indexed=indexed, tree=tree)
            for i, row in enumerate(rows)]


def scalar_bubble(c, mass2, portal, mu):
    masses, rotation = mass_eigenbasis(mass2)
    c_eigen = rotation.T @ c @ rotation
    portal_eigen = rotation.T @ portal @ rotation
    loop = np.array([[b0bar(a, b, mu) for b in masses] for a in masses])
    return np.einsum("ijab,ab,ab->ij", c_eigen, portal_eigen, loop, optimize=True)


def scalar_transport_check(tree, generator, rng):
    portal = rng.normal(size=(8, 8))
    portal = (portal + portal.T) / 2
    mass2 = np.diag(np.repeat([930.**2, 1250.**2], 4))
    r = expm(generator)
    original = scalar_bubble(tree, mass2, portal, MU)
    transformed = scalar_bubble(r @ tree @ r.T, r @ mass2 @ r.T, r @ portal @ r.T, MU)
    return relative(original, transformed)


def compare_basis(model, uv, tree_ops, read_tree, read_loop, masses, mu, rng):
    values = {y: .15 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
              for y in ("y1", "y2")}
    block = pl_yukawa_block(model, values)
    weights = np.repeat(1 / masses, block.shape[1] // len(masses))
    tree = project(read_tree, values, masses, mu)["PL", "tree"]
    component_tree = .5 * symmetrize(np.einsum(
        "ira,jrb,r->ijab", block, block, weights, optimize=True
    ))
    archived_tree = evaluate(tree_ops, values, masses, np.ones(3))
    gram = trace_gram(block, np.ones(3))
    symmetric, triangular = mixed_kinetic_bases(gram)
    diagonal = gram - symmetric
    # With these cubic vertices the BSM Yukawa vertex term vanishes in the
    # real-scalar sum. Heavy legs cancel in d(y* M*^-1 y*^T)/dln(mu).
    lepton = .5 * np.einsum("ira,jra->ij", block, block.conj(), optimize=True)
    action_lepton = np.einsum("ik,kjab->ijab", lepton, tree, optimize=True)
    matrix_ref = -(action_lepton + action_lepton.swapaxes(0, 1))
    diagonal_ref = -scalar_pair_action(tree, diagonal)
    native_mixed_ref = -scalar_pair_action(tree, triangular)
    symmetric_mixed_ref = -scalar_pair_action(tree, symmetric)
    families = {}
    for term in read_loop:
        families.setdefault(trace_family(term), []).append(term)
    projected = {name: project(terms, values, masses, mu) for name, terms in families.items()}
    slopes = {name: 2 * group["PL", "pole"] / HBAR for name, group in projected.items()}
    native_pole = sum(slopes.values())
    native_slope = 2 * project(read_loop, values, masses, mu, unit_log=True)["PL", "log"] / HBAR
    rotation_slope = scalar_pair_action(tree, triangular - symmetric)
    map_square = 1. if model == "B_-1" else 2 / np.sqrt(3)
    rgbeta_slope = -map_square * tree_derivative(tree_ops, values, masses, uv_betas(uv, values, masses))

    # The subtracted scalar self-energy derivative gives 1/2 + log(mu^2/M^2).
    finite_gram = trace_gram(block, .5 + 2 * np.log(mu / masses))
    finite_sym, finite_tri = mixed_kinetic_bases(finite_gram)
    generator = .5 * HBAR * (finite_tri - finite_sym)
    finite_shift = scalar_pair_action(tree, generator)
    mixed_source = projected["mixed_trace"]
    native_regular = sum(mixed_source.get(("PL", part), np.zeros_like(tree))
                         for part in ("finite", "lf", "log"))
    checks = {
        "native_log_vs_pole": relative(native_slope, native_pole),
        "component_tree_vs_native": relative(component_tree, tree),
        "archive_tree_vs_native": relative(archived_tree, tree),
        "matrix_slope_vs_lepton_kinetic": relative(slopes["matrix"], matrix_ref),
        "diagonal_trace_vs_scalar_kinetic": relative(slopes["diagonal_trace"], diagonal_ref),
        "mixed_trace_vs_triangular_scalar_kinetic": relative(slopes["mixed_trace"], native_mixed_ref),
        "symmetric_component_slope_vs_RGBeta": relative(matrix_ref + diagonal_ref + symmetric_mixed_ref, rgbeta_slope),
        "converted_native_slope_vs_RGBeta": relative(native_slope + rotation_slope, rgbeta_slope),
        "native_mixed_trace_finite_vs_triangular": relative(
            native_regular, -.5 * HBAR * scalar_pair_action(tree, finite_tri)
        ),
        "converted_mixed_trace_finite_vs_symmetric": relative(
            native_regular + finite_shift, -.5 * HBAR * scalar_pair_action(tree, finite_sym)
        ),
        "generator_antisymmetry": relative(generator, -generator.T),
        "scalar_bubble_basis_covariance": scalar_transport_check(tree, generator, rng),
    }
    return {
        "masses_GeV": masses.tolist(),
        "matching_scale_GeV": mu,
        "checks": checks,
        "maximum_residual": max(checks.values()),
        "raw_slope_vs_RGBeta": relative(native_slope, rgbeta_slope),
        "finite_LLSS_shift_over_tree": float(np.linalg.norm(finite_shift) / np.linalg.norm(tree)),
        "finite_scalar_generator": generator.tolist(),
    }


def audit_model(model, run_dir):
    source, registry, archive_tree, archive_loop = load_archive(model)
    uv = read_json(source["uv"])
    tree_ops = [flavour_rows(row, registry, model, i) for i, row in enumerate(archive_tree)
                if CHIRAL["PL"] in row]
    tree = read_terms(archive_tree, registry, model, indexed=False, tree=True)
    loops = read_terms(archive_loop, registry, model, indexed=False, tree=False)
    common = np.full(3, M_COMMON)
    probes = {
        "archive_common": compare_basis(model, uv, tree_ops, tree, loops, common,
                                        1.23 * MU, np.random.default_rng(42)),
        "archive_common_second_seed": compare_basis(model, uv, tree_ops, tree, loops, common,
                                                    .91 * MU, np.random.default_rng(2026)),
    }
    live_sha = None
    if run_dir is not None:
        live_path = run_dir / model / "indexed_llss.json"
        live_registry, live_tree, live_loop, _ = load_live(live_path, model)
        tree = read_terms(live_tree, live_registry, model, indexed=True, tree=True)
        loops = read_terms(live_loop, live_registry, model, indexed=True, tree=False)
        probes["indexed_split"] = compare_basis(model, uv, tree_ops, tree, loops, M_SPLIT,
                                                MU, np.random.default_rng(42))
        live_sha = sha(live_path)
    return {
        "probes": probes,
        "archive_sha256": {key: sha(path) for key, path in source.items()},
        "indexed_source_sha256": live_sha,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, help="Directory containing the two indexed_llss.json exports")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    models = {model: audit_model(model, args.run_dir) for model in MODEL_COUNTS}
    passed = all(probe["maximum_residual"] < TOL
                 for row in models.values() for probe in row["probes"].values())
    report = {
        "status": "ScalarKineticBasisAuditPassed" if passed else "ScalarKineticBasisAuditFailed",
        "models": models,
        "scope": "F-only LLSS with diagonal UV scalar masses. The scalar bubble check uses a "
                 "probe mass and portal to test basis covariance.",
        "rotation_convention": "C_new = C_native + A C_tree + C_tree A^T on scalar legs, "
                               "with the same A acting on scalar mass and portal coefficient axes.",
        "indexed_sources_checked": args.run_dir is not None,
        "physical_SMEFT_C5_computed": False,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for model, row in models.items():
        for name, probe in row["probes"].items():
            print(f"{model} {name}: raw slope residual {probe['raw_slope_vs_RGBeta']:.3e}, "
                  f"converted {probe['checks']['converted_native_slope_vs_RGBeta']:.3e}, "
                  f"max check {probe['maximum_residual']:.3e}")
    print(f"Report: {args.output}")
    raise SystemExit(0 if passed else 1)


if __name__ == "__main__":
    main()
