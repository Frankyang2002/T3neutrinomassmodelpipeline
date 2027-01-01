"""Independent validation calculations: bc majorana scalar.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations
import sys as _v59_sys

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from Numerical.matching.ScalarMatching import b0bar
from Numerical.matching.ScalarMatching import mass_eigenbasis
from validation.rge.wilson.basis import symmetrize
from validation.rge.wilson.basis import spin_generators as su2_generators
from validation.matching.fermion.bc_majorana_llss import load_archive
from validation.matching.fermion.bc_majorana_llss import load_live
from validation.matching.fermion.bc_majorana_llss import parse_term
from validation.matching.fermion.bc_majorana_llss import project
from validation.matching.fermion.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_CHIRAL as CHIRAL
from validation.matching.fermion.bc_majorana_llss import HBAR
from validation.matching.fermion.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON as M_COMMON
from validation.matching.fermion.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_M_SPLIT as M_SPLIT
from validation.matching.fermion.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_MU as MU
from validation.matching.fermion.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_tree_derivative as tree_derivative
from validation.matching.fermion.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_uv_betas as uv_betas
from validation.matching.fermion.bc_majorana_llss import MODEL_COUNTS
from validation.matching.fermion.bc_majorana_llss import TOL
from validation.matching.fermion.bc_majorana_llss import YUKAWAS
from validation.matching.fermion.bc_majorana_llss import evaluate
from validation.matching.fermion.bc_majorana_llss import flavour_rows
from validation.matching.fermion.bc_majorana_llss import read_json
from validation.matching.fermion.bc_majorana_llss import relative
from validation.matching.fermion.bc_majorana_llss import sha
from collections import Counter
from itertools import permutations
import re
import sympy as sp
from validation.matching.NativeExpressionChecks import _direct_uv_integrals
from validation.matching.NativeExpressionChecks import split_matchete_sum
from Numerical.matching.ScalarMatching import bubble_amplitude
from Numerical.matching.ScalarMatching import project_master
from Numerical.running.WilsonBeta import Couplings
from Numerical.running.WilsonBeta import master_beta
from RGE.running.intermediate.tensors.QuarticTensorAdapter import build_eft1_quartic_tensor
from validation.matching.fermion.bc_majorana_llss import combine
from validation.matching.fermion.bc_majorana_llss import COUPLING
from validation.matching.fermion.bc_majorana_llss import insist
from validation.matching.fermion.bc_majorana_llss import select_part
from validation.matching.fermion.bc_majorana_llss import stripped

# CheckT3BCMajoranaScalarKineticBasis reference
def checkt3bc_majorana_scalar_kinetic_basis_pl_yukawa_block(model, values):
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


def checkt3bc_majorana_scalar_kinetic_basis_scalar_pair_action(coeff, left):
    """Infinitesimal action on the two symmetric scalar indices."""
    leg = np.einsum("ac,...cb->...ab", left, coeff, optimize=True)
    return leg + leg.swapaxes(-1, -2)


def checkt3bc_majorana_scalar_kinetic_basis_trace_gram(block, weights):
    heavy_weights = np.repeat(weights, block.shape[1] // 3)
    # The symmetric Weyl Yukawa tensor has both LF and FL blocks.
    return 2 * np.einsum("ira,irb,r->ab", block.conj(), block, heavy_weights,
                         optimize=True).real


def checkt3bc_majorana_scalar_kinetic_basis_mixed_kinetic_bases(gram):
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


def checkt3bc_majorana_scalar_kinetic_basis_read_terms(rows, registry, model, *, indexed, tree):
    return [parse_term(row, registry, model, i, indexed=indexed, tree=tree)
            for i, row in enumerate(rows)]


def checkt3bc_majorana_scalar_kinetic_basis_scalar_bubble(c, mass2, portal, mu):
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
    original = checkt3bc_majorana_scalar_kinetic_basis_scalar_bubble(tree, mass2, portal, MU)
    transformed = checkt3bc_majorana_scalar_kinetic_basis_scalar_bubble(r @ tree @ r.T, r @ mass2 @ r.T, r @ portal @ r.T, MU)
    return relative(original, transformed)


def compare_basis(model, uv, tree_ops, read_tree, read_loop, masses, mu, rng):
    values = {y: .15 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
              for y in ("y1", "y2")}
    block = checkt3bc_majorana_scalar_kinetic_basis_pl_yukawa_block(model, values)
    weights = np.repeat(1 / masses, block.shape[1] // len(masses))
    tree = project(read_tree, values, masses, mu)["PL", "tree"]
    component_tree = .5 * symmetrize(np.einsum(
        "ira,jrb,r->ijab", block, block, weights, optimize=True
    ))
    archived_tree = evaluate(tree_ops, values, masses, np.ones(3))
    gram = checkt3bc_majorana_scalar_kinetic_basis_trace_gram(block, np.ones(3))
    symmetric, triangular = checkt3bc_majorana_scalar_kinetic_basis_mixed_kinetic_bases(gram)
    diagonal = gram - symmetric
    # With these cubic vertices the BSM Yukawa vertex term vanishes in the
    # real-scalar sum. Heavy legs cancel in d(y* M*^-1 y*^T)/dln(mu).
    lepton = .5 * np.einsum("ira,jra->ij", block, block.conj(), optimize=True)
    action_lepton = np.einsum("ik,kjab->ijab", lepton, tree, optimize=True)
    matrix_ref = -(action_lepton + action_lepton.swapaxes(0, 1))
    diagonal_ref = -checkt3bc_majorana_scalar_kinetic_basis_scalar_pair_action(tree, diagonal)
    native_mixed_ref = -checkt3bc_majorana_scalar_kinetic_basis_scalar_pair_action(tree, triangular)
    symmetric_mixed_ref = -checkt3bc_majorana_scalar_kinetic_basis_scalar_pair_action(tree, symmetric)
    families = {}
    for term in read_loop:
        families.setdefault(trace_family(term), []).append(term)
    projected = {name: project(terms, values, masses, mu) for name, terms in families.items()}
    slopes = {name: 2 * group["PL", "pole"] / HBAR for name, group in projected.items()}
    native_pole = sum(slopes.values())
    native_slope = 2 * project(read_loop, values, masses, mu, unit_log=True)["PL", "log"] / HBAR
    rotation_slope = checkt3bc_majorana_scalar_kinetic_basis_scalar_pair_action(tree, triangular - symmetric)
    map_square = 1. if model == "B_-1" else 2 / np.sqrt(3)
    rgbeta_slope = -map_square * tree_derivative(tree_ops, values, masses, uv_betas(uv, values, masses))

    # The subtracted scalar self-energy derivative gives 1/2 + log(mu^2/M^2).
    finite_gram = checkt3bc_majorana_scalar_kinetic_basis_trace_gram(block, .5 + 2 * np.log(mu / masses))
    finite_sym, finite_tri = checkt3bc_majorana_scalar_kinetic_basis_mixed_kinetic_bases(finite_gram)
    generator = .5 * HBAR * (finite_tri - finite_sym)
    finite_shift = checkt3bc_majorana_scalar_kinetic_basis_scalar_pair_action(tree, generator)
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
            native_regular, -.5 * HBAR * checkt3bc_majorana_scalar_kinetic_basis_scalar_pair_action(tree, finite_tri)
        ),
        "converted_mixed_trace_finite_vs_symmetric": relative(
            native_regular + finite_shift, -.5 * HBAR * checkt3bc_majorana_scalar_kinetic_basis_scalar_pair_action(tree, finite_sym)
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
    tree = checkt3bc_majorana_scalar_kinetic_basis_read_terms(archive_tree, registry, model, indexed=False, tree=True)
    loops = checkt3bc_majorana_scalar_kinetic_basis_read_terms(archive_loop, registry, model, indexed=False, tree=False)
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
        tree = checkt3bc_majorana_scalar_kinetic_basis_read_terms(live_tree, live_registry, model, indexed=True, tree=True)
        loops = checkt3bc_majorana_scalar_kinetic_basis_read_terms(live_loop, live_registry, model, indexed=True, tree=False)
        probes["indexed_split"] = compare_basis(model, uv, tree_ops, tree, loops, M_SPLIT,
                                                MU, np.random.default_rng(42))
        live_sha = sha(live_path)
    return {
        "probes": probes,
        "archive_sha256": {key: sha(path) for key, path in source.items()},
        "indexed_source_sha256": live_sha,
    }


def checkt3bc_majorana_scalar_kinetic_basis_main():
    parser = argparse.ArgumentParser(description='Reconcile the Majorana B/C four-Yukawa LLSS logs in the two scalar bases.')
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

# CheckT3BCMajoranaScalarThreshold reference
checkt3bc_majorana_scalar_threshold_mixed_kinetic_bases = checkt3bc_majorana_scalar_kinetic_basis_mixed_kinetic_bases
checkt3bc_majorana_scalar_threshold_pl_yukawa_block = checkt3bc_majorana_scalar_kinetic_basis_pl_yukawa_block
checkt3bc_majorana_scalar_threshold_read_terms = checkt3bc_majorana_scalar_kinetic_basis_read_terms
checkt3bc_majorana_scalar_threshold_scalar_pair_action = checkt3bc_majorana_scalar_kinetic_basis_scalar_pair_action
checkt3bc_majorana_scalar_threshold_trace_gram = checkt3bc_majorana_scalar_kinetic_basis_trace_gram



MU_S = 1400.
SCALAR_SQUARES = np.array([930.**2, 1250.**2])
LAMBDA = .21 + .13j


def portal_tensor(path, coupling):
    seed = read_json(path)
    rows = [row for row in seed["ScalarQuarticTerms"] if "Coupling[lambdaT3," in row["TermInputForm"]]
    insist(len(rows) == 2, "Expected the native Higgs portal and its conjugate")
    sparse = build_eft1_quartic_tensor({**seed, "ScalarQuarticTerms": rows}, d_s1=2, d_s2=2)
    tensor = np.zeros((12,)*4)
    for key, value in sparse.nonzero_items():
        scalar = complex(value.subs(sp.Symbol("lambdaT3"), coupling))
        insist(abs(scalar.imag) < TOL, "Native portal is complex in real scalar coordinates")
        for idx in set(permutations(i-1 for i in key)):
            tensor[idx] = scalar.real
    return tensor


def hard_portal_factor(path):
    """Read the coefficient of the archived signed PL Higgs-portal tensor."""
    rows = [row for row in split_matchete_sum(path.read_text(encoding="utf-8-sig"))
            if "GammaCC" in row and "Proj[-1]" in row and row.count("Field[H, Scalar") == 2]
    insist(len(rows) == 3 and Counter(map(select_part, rows)) == {"constant": 1, "pole": 1, "log": 1}
           and len(set(map(stripped, rows))) == 1, "Native hard LLHH Laurent identity changed")
    line = stripped(rows[0])
    yuks = [(bar, name, labels) for bar, name, labels in COUPLING.findall(line) if name in ("y1", "y2")]
    insist(len(yuks) == 2 and all(bar and "d$$1, NFlavor" in labels for bar, _, labels in yuks),
           "Expected the two conjugated Yukawas with one heavy flavour label")
    insist(Counter(name for _, name, _ in COUPLING.findall(line)) ==
           {"y1": 1, "y2": 1, "lambdaT3": 1, "MF": 1}, "Unexpected native LLHH coupling")
    for column in (1, 3):
        higgs = f"Field[H, Scalar, {{Index[d$${column}, SU2L[fund]]}}, {{}}]"
        weak = (
            f"CG[Bar[eps[SU2L]], {{Bar[Index[d$${column}, SU2L[fund]]], "
            f"Bar[Index[d$${column+1}, SU2L[fund]]]}}]"
        )
        lepton = f"Field[l, Fermion, {{Index[d$${column+1}, SU2L[fund]], Index[d$${(column+1)//2}, Flavor]}}"
        insist(higgs in line and weak in line and lepton in line, "Native Higgs or lepton index routing changed")
    sign = re.match(r"^([+-])\s+\(", line)
    denominator = re.search(r"/\((Sqrt\[3\]|3)\*Coupling\[MF, \{\}, 0\]\)$", line)
    insist(sign and denominator and "2*hbar*" in line and "Bar[Coupling[lambdaT3," not in line,
           "Unrecognized exact hard portal coefficient")
    # The master C5 convention is one half C5 multiplying the symmetric Weinberg operator.
    return 4 * (1 if sign[1] == "+" else -1) / (np.sqrt(3) if denominator[1] == "Sqrt[3]" else 3)


def as_master(a):
    return a.reshape(3, 2, 3, 2, *a.shape[2:]).transpose(0, 2, 1, 3, 4, 5)


def checkt3bc_majorana_scalar_threshold_scalar_bubble(c, q, mass2, scale):
    return bubble_amplitude(as_master(c), q, mass2, scale, detailed=False)["amplitude"]


def project_c5(a):
    return project_master(a, tolerance=TOL)[0]


def complex_matrix(a):
    return {"real": a.real.tolist(), "imag": a.imag.tolist()}


def uv_radial_amplitude(block, q, masses, squares):
    """Contract UV cubic vertices with the exact and expanded momentum integrals."""
    block = block.reshape(6, len(masses), -1, 8)
    numerators = np.stack([
        .5 * symmetrize(np.einsum("ika,jkb->ijab", block[:, r], block[:, r]))
        for r in range(len(masses))
    ])
    loop = np.array([[[_direct_uv_integrals(a, b, m) for b in squares] for a in squares] for m in masses])
    species = np.repeat(np.arange(len(squares)), 4)
    loop = loop[:, species[:, None], species[None, :], :]
    return [
        as_master(-.5 * HBAR * np.einsum("rijab,ABab,rab->ijAB", numerators, q, loop[..., part]))
        for part in range(2)
    ]


def finite_handoff(path, model, values, block, tree, q, mass2, baseline):
    registry, live_tree, live_loop, _ = load_live(path, model)
    terms = [
        *checkt3bc_majorana_scalar_threshold_read_terms(live_tree, registry, model, indexed=True, tree=True),
        *checkt3bc_majorana_scalar_threshold_read_terms(live_loop, registry, model, indexed=True, tree=False),
    ]
    components = combine(project(terms, values, M_SPLIT, MU))
    insist(relative(components["PL", "tree"], tree) < TOL, "Indexed and archived tree differ")
    correction = components["PL", "hard"]
    sym, tri = checkt3bc_majorana_scalar_threshold_mixed_kinetic_bases(checkt3bc_majorana_scalar_threshold_trace_gram(block, .5 + 2 * np.log(MU / M_SPLIT)))
    generator = .5 * HBAR * (tri - sym)
    rotation = expm(generator)
    native = checkt3bc_majorana_scalar_threshold_scalar_bubble(tree + correction, q, mass2, MU_S)
    symmetric = checkt3bc_majorana_scalar_threshold_scalar_bubble(rotation @ (tree + correction) @ rotation.T,
                              rotation @ q @ rotation.T, rotation @ mass2 @ rotation.T, MU_S)
    linear = checkt3bc_majorana_scalar_threshold_scalar_bubble(
        tree + correction + checkt3bc_majorana_scalar_threshold_scalar_pair_action(tree, generator),
        q + checkt3bc_majorana_scalar_threshold_scalar_pair_action(q, generator), mass2 + checkt3bc_majorana_scalar_threshold_scalar_pair_action(mass2, generator), MU_S,
    )
    # Pure one-loop LLSS insertion inherited into the scalar bubble. The
    # variation of the tree term cancels against the concurrent variation
    # of the portal and mass matrix at this order.
    delta = project_c5(checkt3bc_majorana_scalar_threshold_scalar_bubble(correction, q, mass2, MU_S))
    exact_residual = relative(native, symmetric)
    linear_residual = relative(native, linear)
    insist(exact_residual < TOL and linear_residual < 2e-5, "Scalar-EFT basis handoff failed")
    return {
        "indexed_source_sha256": sha(path),
        "joint_exact_rotation_residual": exact_residual,
        "linearized_rotation_residual_higher_order": linear_residual,
        "selected_four_Yukawa_C5_shift_GeVinv": complex_matrix(delta),
        "selected_shift_over_strict_one_loop_C5": float(np.linalg.norm(delta) / np.linalg.norm(baseline)),
    }


def audit(model, run_dir):
    source, registry, tree_rows, _ = load_archive(model)
    potential = source["tree"].with_name("eft1_after_F_scalar_quartic_seed.json")
    full_quartic = portal_tensor(potential, LAMBDA)
    q = full_quartic[:4, :4, 4:, 4:]
    mass2 = np.diag(np.repeat(SCALAR_SQUARES, 4))
    factor = hard_portal_factor(source["loop"])
    tree_ops = [flavour_rows(row, registry, model, i) for i, row in enumerate(tree_rows) if CHIRAL["PL"] in row]
    rng = np.random.default_rng(42)
    values = {y: .15 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))) for y in ("y1", "y2")}
    tree = evaluate(tree_ops, values, M_SPLIT, np.ones(3))
    block = checkt3bc_majorana_scalar_threshold_pl_yukawa_block(model, values)

    exact, direct = uv_radial_amplitude(block, q, M_SPLIT, SCALAR_SQUARES)
    full = np.zeros((6, 6, 12, 12), complex)
    full[:, :, 4:, 4:] = tree
    point = Couplings(np.zeros((6, 6, 12)), full_quartic, ())
    beta = as_master(master_beta(full, point)["scalar_pair"][:, :, :4, :4])
    soft = checkt3bc_majorana_scalar_threshold_scalar_bubble(tree, q, mass2, MU_S)

    def hard(scale):
        weight = 1 + 2 * np.log(scale / M_SPLIT)
        weighted = evaluate(tree_ops, values, M_SPLIT, weight)
        return as_master(.5 * HBAR * np.einsum("ijab,ABab->ijAB", weighted, q))

    native_hard = (values["y1"].conj() * ((1+2*np.log(MU/M_SPLIT)) / M_SPLIT)) @ values["y2"].conj().T
    native_hard = HBAR * factor * LAMBDA * (native_hard + native_hard.T) / 2
    fixed = hard(MU) + HBAR * beta * np.log(MU_S/MU) + soft
    second_f, second_s = 1.29 * MU, .88 * MU_S
    varied = (hard(second_f) + HBAR * beta * np.log(second_s/second_f)
              + checkt3bc_majorana_scalar_threshold_scalar_bubble(tree, q, mass2, second_s))
    baseline = project_c5(fixed)
    checks = {
        "native_hard_LLHH_vs_portal_projection": relative(native_hard, project_c5(hard(MU))),
        "strict_sequential_vs_direct_UV_leading_power": relative(fixed, direct),
        "independent_F_and_S_scale_variation": relative(varied, direct),
    }
    insist(max(checks.values()) < TOL, f"{model}: leading portal checks failed {checks}")
    out = {
        "checks": checks,
        "exact_UV_vs_leading_power": relative(exact, direct),
        "signed_hard_C5_coefficient": float(factor),
        "C5_at_scalar_threshold_GeVinv": {
            "fermion_hard": complex_matrix(native_hard),
            "scalar_EFT_log": complex_matrix(project_c5(HBAR * beta * np.log(MU_S/MU))),
            "scalar_finite": complex_matrix(project_c5(soft)),
            "sequential_strict_one_loop": complex_matrix(baseline),
            "direct_UV_leading_power": complex_matrix(project_c5(direct)),
            "direct_UV_exact": complex_matrix(project_c5(exact)),
        },
        "source_sha256": {key: sha(path) for key, path in {**source, "potential": potential}.items()},
    }
    if run_dir is not None:
        out["indexed_finite_handoff"] = finite_handoff(
            run_dir / model / "indexed_llss.json", model, values, block, tree, q, mass2, baseline
        )
    return out


def checkt3bc_majorana_scalar_threshold_main():
    parser = argparse.ArgumentParser(description='Signed fixed-order B(-1)/C(-1) portal matching and indexed LLSS basis handoff.')
    parser.add_argument("--run-dir", type=Path, help="Optional live indexed B/C exports")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    models = {model: audit(model, args.run_dir) for model in MODEL_COUNTS}
    result = {
        "status": "MajoranaPortalStrictSequentialMatchingPassed",
        "models": models,
        "scales_GeV": {"fermion": MU, "scalar": MU_S},
        "probe": {"heavy_fermion_masses_GeV": M_SPLIT.tolist(),
                  "scalar_masses_GeV": np.sqrt(SCALAR_SQUARES).tolist(),
                  "scalar_bilinear_GeV2": 0., "lambdaT3": {"real": LAMBDA.real, "imag": LAMBDA.imag},
                  "Yukawa_seed": 42, "Yukawa_scale": .15},
        "scope": "One native complex Higgs mixing portal in a fixed background. The strict comparison "
                 "includes the fermion hard contribution, EFT1 mixing log, and common scalar threshold. "
                 "The optional finite four-Yukawa insertion contributes to C5 at formal two-loop order.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for model, row in models.items():
        print(f"{model}: signed fixed order vs direct UV residual "
              f"{row['checks']['strict_sequential_vs_direct_UV_leading_power']:.3e}")
        finite = row.get("indexed_finite_handoff")
        if finite:
            print(f"  Joint scalar-basis rotation residual {finite['joint_exact_rotation_residual']:.3e}; "
                  f"selected finite LLSS shift {100*finite['selected_shift_over_strict_one_loop_C5']:.6f}%")
    print(f"Report: {args.output}")


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('CheckT3BCMajoranaScalarKineticBasis', 'CheckT3BCMajoranaScalarThreshold')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.scalar.bc_majorana_scalar <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'CheckT3BCMajoranaScalarKineticBasis':
        checkt3bc_majorana_scalar_kinetic_basis_main()
    elif check == 'CheckT3BCMajoranaScalarThreshold':
        checkt3bc_majorana_scalar_threshold_main()
    return 0




# potential_matching independent reference
potentialmatching__doc = 'Independent validation calculations: potential matching.\n\nOriginal source-specific checks and their acceptance gates remain distinct.\n'

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from fractions import Fraction
import re
import mpmath as mp
import numpy as np
from scipy.integrate import quad
from Numerical.running import evaluate_inputform_expression
from validation.matching.NativeExpressionChecks import split_matchete_sum
from validation.rge.background.ContinuousScalarReference import HBAR as potentialmatching__HBAR
from validation.rge.background.ContinuousScalarReference import beta
from validation.rge.background.ContinuousScalarReference import higgs_lambda
from validation.rge.background.ContinuousScalarReference import three_pairings
from RGE.running.weinberg.WeinbergRGE import sm_weinberg_beta
from Numerical.matching.ScalarMatching import b0bar
from Numerical.matching.ScalarMatching import mass_eigenbasis
from itertools import permutations
from math import log
from math import log1p
from math import pi

# renormalisable reference
GAUGE = ("gY", "g2", "g3")
HIGGS = slice(0, 4)
HEAVY = slice(4, None)
MASS_LOG = "Log[μbar2/Coupling[MF, {}, 0]^2]"
ARCHIVE_GAUGE = re.compile(
    r"- \(?(?:(\d+)\*)?hbar\*FieldStrength\[([BWG]), [^*]+\]\^2\*"
    + re.escape(MASS_LOG) + r"(?:\)/(\d+))?"
)
ARCHIVE_YUKAWA = re.compile(r"\+ \((3\*)?(Sqrt\[3\]\*)?hbar\*(.*)\)/(8|4|\(4\*ϵ\))")
LEPTON_BILINEAR = (
    "NCM[Bar[Field[e, Fermion, {Index[d$$2, Flavor]}, {}]], DiracProduct[Proj[-1]], "
    "Field[l, Fermion, {Index[d$$1, SU2L[fund]], Index[d$$1, Flavor]}, {}]]"
)
H_BAR = "Bar[Field[H, Scalar, {Index[d$$1, SU2L[fund]]}, {}]]"


def potentialmatching__relative(actual, expected):
    return float(np.linalg.norm(np.asarray(actual) - expected) / max(np.linalg.norm(expected), 1e-100))


def fermion_gauge_matching(uv, eft, rows, sm, masses, scale):
    """Use heavy Dynkin indices, then check the UV-to-EFT1 slope and Matchete log."""
    d = int(uv["metadata"]["dF"])
    y = Fraction(uv["metadata"]["YF"])
    multiple = Fraction(2 if uv["metadata"]["MajoranaFermion"] else 4, 3)
    per_flavour = dict(zip(GAUGE, (multiple * d * y**2, multiple * Fraction(d * (d*d - 1), 12), 0)))
    shifts = {
        name: potentialmatching__HBAR * sm[name]**3 * float(per_flavour[name]) * float(np.log(masses / scale).sum())
        for name in GAUGE
    }
    expected_log = {name: len(masses) * per_flavour[name] / 4 for name in GAUGE}
    native = dict.fromkeys(GAUGE, Fraction(0))
    names = {"B": "gY", "W": "g2", "G": "g3"}
    for term in rows:
        if "FieldStrength[" not in term or "Coupling[MF," not in term or "Field[" in term:
            continue
        match = ARCHIVE_GAUGE.fullmatch(term.strip())
        if match is None:
            raise ValueError(f"Unsupported pure-gauge Matchete threshold source: {term}")
        numerator, field, denominator = match.groups()
        native[names[field]] += Fraction(int(numerator or 1), int(denominator or 1))
    if native != expected_log:
        raise ValueError(f"Matchete gauge log differs from the heavy gauge trace: {native} vs {expected_log}")
    slopes = []
    for name in GAUGE:
        high = evaluate_inputform_expression(uv["report_betas"][name], sm)
        low = evaluate_inputform_expression(eft["report_betas"][name], sm)
        scale_beta = sm[name]**3
        slopes.append(abs((high - low) / scale_beta - len(masses) * float(per_flavour[name])))
    return shifts, {
        "fermion_gauge_RGBeta_scale_slope": float(max(slopes)),
        "fermion_gauge_Matchete_log": 0.0,
    }


def fermion_lepton_matching(tree_text, rows, ye, yukawas, masses, scale):
    """Match Ye using the signed Matchete coefficient and its one-mass kinetic integral."""
    tree = [term for term in split_matchete_sum(tree_text) if "Coupling[Ye," in term and "Proj[-1]" in term]
    ye_indices = "Coupling[Ye, {Index[d$$1, Flavor], Index[d$$2, Flavor]}, 0]"
    if tree != [f"- Bar[{ye_indices}]*{H_BAR}*{LEPTON_BILINEAR}"]:
        raise ValueError("Unexpected sign or routing of the native tree charged-lepton Yukawa")
    native = {}
    for term in rows:
        if "Coupling[Ye," not in term or "Proj[-1]" not in term or "hbar" not in term:
            continue
        match = ARCHIVE_YUKAWA.fullmatch(term.strip())
        if not match:
            raise ValueError(f"Unsupported charged-lepton matching term: {term}")
        triple, root3, body, denominator = match.groups()
        component = "log" if MASS_LOG in body else "pole" if denominator == "(4*ϵ)" else "finite"
        for name in yukawas:
            left = f"Coupling[{name}, {{Index[d$$1, Flavor], Index[d$$1, NFlavor]}}, 0]"
            right = left.replace("d$$1, Flavor", "d$$3, Flavor")
            y_e = ye_indices.replace("d$$1, Flavor", "d$$3, Flavor")
            insert = f"*{MASS_LOG}" if component == "log" else ""
            expected = f"Bar[{left}]*Bar[{y_e}]*{H_BAR}*{right}{insert}*{LEPTON_BILINEAR}"
            if body == expected and (name, component) not in native:
                native[name, component] = (bool(root3), bool(triple), denominator)
                break
        else:
            raise ValueError(f"Unexpected flavour contraction in the native charged-lepton term: {term}")

    logs = 2 * np.log(scale / masses)
    wave_constant = quad(lambda x: -(1 - x)*np.log(x), 0, 1, epsabs=1e-13)[0]
    finite_shift = np.zeros_like(ye, dtype=complex)
    integral_shift = np.zeros_like(ye, dtype=complex)
    for name, y in yukawas.items():
        root3 = native[name, "log"][0]
        expected = {"log": (root3, False, "4"), "pole": (root3, False, "(4*ϵ)"), "finite": (root3, True, "8")}
        if any(native[name, part] != coeff for part, coeff in expected.items()):
            raise ValueError(f"Unexpected {name} finite/pole/log coefficients in the charged-lepton threshold")
        weak_trace = np.sqrt(3.) if root3 else 1.
        finite_shift -= potentialmatching__HBAR * weak_trace * ((y * (3 / 8 + logs / 4)) @ y.conj().T @ ye)
        integral_shift -= 0.5 * potentialmatching__HBAR * weak_trace * ((y * (wave_constant + logs / 2)) @ y.conj().T @ ye)
    return finite_shift, {"fermion_Ye_Matchete_vs_kinetic_integral": potentialmatching__relative(finite_shift, integral_shift)}


def scalar_matching(mass, q, sm, generators, scale):
    """Match the heavy scalar determinant and gauge traces in their joint mass basis."""
    squares, rotation = mass_eigenbasis(mass[HEAVY, HEAVY])
    portal = rotation.T @ q[HIGGS, HIGGS, HEAVY, HEAVY] @ rotation
    log_m = np.log(squares / scale**2)
    divided = np.array([[-b0bar(a, b, scale) for b in squares] for a in squares])
    dm = 0.5 * potentialmatching__HBAR * np.einsum("ABaa,a->AB", portal, squares * (log_m - 1))
    pairing = np.einsum("ABab,CDab,ab->ABCD", portal, portal, divided, optimize=True)
    dq = 0.5 * potentialmatching__HBAR * three_pairings(pairing)
    rotated = rotation.T @ generators[:, HEAVY, HEAVY] @ rotation
    weights = np.einsum("iab,iba,b->i", rotated, rotated, log_m, optimize=True).real
    dg = {"gY": float(potentialmatching__HBAR * sm["gY"]**3 * weights[3] / 12),
          "g2": float(potentialmatching__HBAR * sm["g2"]**3 * weights[:3].mean() / 12), "g3": 0.}
    return dm, dq, dg


def determinant_derivatives(mass, q, scale):
    """Independent derivatives of the high-precision heavy scalar potential along h0."""
    with mp.workdps(55):
        matrix = mp.matrix(mass[HEAVY, HEAVY].tolist())
        insertion = mp.matrix(q[0, 0, HEAVY, HEAVY].tolist()) / 2
        scale2 = mp.mpf(scale)**2

        def potential(x):
            spectra = mp.eigsy(matrix + x * insertion, eigvals_only=True)
            return sum(v*v * (mp.log(v / scale2) - mp.mpf("1.5")) for v in spectra) / (64 * mp.pi**2)

        step = mp.mpf("0.03")
        lo2, lo1, mid, hi1, hi2 = (potential(i * step) for i in (-2, -1, 0, 1, 2))
        first = (lo2 - 8*lo1 + 8*hi1 - hi2) / (12*step)
        second = (-lo2 + 16*lo1 - 30*mid + 16*hi1 - hi2) / (12*step**2)
        return float(2*first), float(4*second)


def scalar_threshold_audit(mass, q, sm, gauge, scale):
    """Check scale cancellation, determinant normalisation and scalar-basis covariance."""
    generators, _ = gauge
    dm, dq, dg = scalar_matching(mass, q, sm, generators, scale)
    m_reference, lambda_reference = determinant_derivatives(mass, q, scale)
    delta = np.eye(4)
    higgs_unit = three_pairings(np.einsum("ab,cd->abcd", delta, delta))
    checks = {
        "scalar_determinant_mH_squared": potentialmatching__relative(dm[0, 0], m_reference),
        "scalar_determinant_lambdaH": potentialmatching__relative(higgs_lambda(dq), lambda_reference),
        "scalar_threshold_mH_isotropy": potentialmatching__relative(dm, np.trace(dm) / 4 * delta),
        "scalar_threshold_lambdaH_invariant": potentialmatching__relative(dq, higgs_lambda(dq) * higgs_unit),
    }

    step = 0.23
    plus = scalar_matching(mass, q, sm, generators, scale*np.exp(step))
    minus = scalar_matching(mass, q, sm, generators, scale*np.exp(-step))
    high_sm, high_m, high_q = beta(sm, mass, q, gauge)
    low = sm_weinberg_beta(gY=sm["gY"], g2_value=sm["g2"], g3=sm["g3"], lambdaH_value=sm["lambdaH"],
                           ye=sm["ye"], yu=sm["yu"], yd=sm["yd"], K=np.zeros((3, 3)))
    trace_y = sum(weight * np.vdot(sm[name], sm[name]).real for name, weight in (("ye", 1), ("yu", 3), ("yd", 3)))
    low_m = mass[HIGGS, HIGGS] * (6*sm["lambdaH"] + 2*trace_y - 4.5*sm["g2"]**2 - 1.5*sm["gY"]**2)
    dg_dt = np.array([(plus[2][name] - minus[2][name]) / (2*step) for name in GAUGE])
    checks.update({
        "scalar_mH_squared_scale_slope": potentialmatching__relative((plus[0] - minus[0]) / (2*step),
                                                   potentialmatching__HBAR*(low_m - high_m[HIGGS, HIGGS])),
        "scalar_lambdaH_scale_slope": potentialmatching__relative((plus[1] - minus[1]) / (2*step),
                                               potentialmatching__HBAR*(low[3]*higgs_unit - high_q[HIGGS, HIGGS, HIGGS, HIGGS])),
        "scalar_gauge_scale_slope": potentialmatching__relative(dg_dt, potentialmatching__HBAR*(np.asarray(low[:3]) - [high_sm[name] for name in GAUGE])),
        "scalar_Yukawa_beta_continuity": max(potentialmatching__relative(value, high_sm[name])
                                             for name, value in zip(("ye", "yu", "yd"), low[4:7])),
    })

    rotation = np.eye(len(mass))
    rng = np.random.default_rng(291)
    rotation[HEAVY, HEAVY] = np.linalg.qr(rng.normal(size=mass[HEAVY, HEAVY].shape))[0]
    rotated_q = np.einsum("ai,bj,ck,dl,ijkl->abcd", rotation, rotation, rotation, rotation, q, optimize=True)
    rotated = scalar_matching(rotation @ mass @ rotation.T, rotated_q, sm,
                               rotation @ generators @ rotation.T, scale)
    degenerate = mass.copy()
    degenerate[HEAVY, HEAVY] = scale**2 * np.eye(len(mass) - 4)
    equal_dm, equal_dq, equal_dg = scalar_matching(degenerate, q, sm, generators, scale)
    expected_dm = -0.5 * potentialmatching__HBAR * scale**2 * np.trace(q[HIGGS, HIGGS, HEAVY, HEAVY], axis1=-2, axis2=-1)
    checks.update({
        "scalar_mH_squared_basis_covariance": potentialmatching__relative(rotated[0], dm),
        "scalar_lambdaH_basis_covariance": potentialmatching__relative(rotated[1], dq),
        "scalar_gauge_basis_covariance": max(abs(rotated[2][name] - dg[name]) / (potentialmatching__HBAR*sm[name]**3) for name in GAUGE),
        "equal_mass_scalar_mH_constant": potentialmatching__relative(equal_dm, expected_dm),
        "equal_mass_scalar_lambdaH_zero": float(np.linalg.norm(equal_dq)),
        "equal_mass_scalar_gauge_zero": max(abs(value) for value in equal_dg.values()),
    })
    above = float(np.trace(mass[HIGGS, HIGGS]) / 4)
    shift = float(np.trace(dm) / 4)
    dlambda = higgs_lambda(dq)
    below = {**sm, **{name: sm[name] + dg[name] for name in GAUGE}, "lambdaH": sm["lambdaH"] + dlambda}
    return below, {
        "finite_shift_below_minus_above": {"mH_squared_GeV2": shift, "lambdaH": dlambda, **dg},
        "mH_squared_above_GeV2": above,
        "mH_squared_below_GeV2": above + shift,
    }, checks

# scalar_cw_batch3 reference
FORMAT='t3-scalar-cw-Higgs-potential-MSbar-common-MS-batch3-v1'


def _finite_real(a, name, *, shape=None):
    x=np.asarray(a)
    if shape is not None and x.shape!=shape:
        raise ValueError(f'{name}: shape {x.shape} expected {shape}')
    if not np.isfinite(x).all() or np.max(abs(x.imag))>1e-12*max(1.,float(np.max(abs(x.real)))):
        raise ValueError(f'{name}: nonfinite/non-real input')
    return np.asarray(x.real,dtype=float)


def fprime(m2:float,mu2:float)->float:
    if not np.isfinite([m2,mu2]).all() or m2<=0 or mu2<=0:
        raise ValueError('Positive finite squared masses/scales required')
    return 2*m2*(log(m2/mu2)-1.)


def divided_fprime(a:float,b:float,mu2:float)->float:
    """Stable divided difference of f'(x)=2x(log(x/mu2)-1)."""
    if not np.isfinite([a,b,mu2]).all() or min(a,b,mu2)<=0:
        raise ValueError('Positive finite squared masses/scales required')
    m=(a+b)/2
    d=(a-b)/(a+b)
    if abs(d)<1e-3:
        d2=d*d
        # ((1+d)ln(1+d)-(1-d)ln(1-d))/(2d)-1
        corr=-(d2/6+d2*d2/20+d2**3/42+d2**4/72)
    else:
        corr=((1+d)*log1p(d)-(1-d)*log1p(-d))/(2*d)-1.
    return 2*(log(m/mu2)+corr)


def _sym4(x:np.ndarray)->np.ndarray:
    """Symmetrise last four indices; channel and channel-pair axes unchanged."""
    return sum((x.transpose(tuple(range(x.ndim-4))+tuple(x.ndim-4+i for i in p))
                for p in permutations(range(4))),np.zeros_like(x))/24.


def higgs_quartic_reference()->np.ndarray:
    """Source real Higgs convention: V4=lambdaH*(H^dag H)^2/2.

    H=(h0+i h1,h2+i h3)/sqrt(2), so lambda4^H is the sum of
    Kronecker-delta pairings. Do not confuse with lambdaH*(H^dag H)^2.
    """
    eye=np.eye(4)
    return (np.einsum('ij,kl->ijkl',eye,eye)+
            np.einsum('ik,jl->ijkl',eye,eye)+
            np.einsum('il,jk->ijkl',eye,eye))


def one_loop_higgs_potential(mass_squared:np.ndarray, full_quartic:np.ndarray,
                             mu_s:float, *, channels:np.ndarray|None=None,
                             names:tuple[str,...]|None=None) -> dict:
    """Compute delta(mH^2)_ij and delta(lambda4)_ijkl, including all channels.

    Output is conditional on the FULL original EFT1 potential's source/Weyl
    frame identification. The source no-factorial fourth derivative is assumed.
    No SM gauge matching, C5 matching or external wavefunction correction
    is invented here. Those require distinct one-loop diagrams.
    """
    m=_finite_real(mass_squared,'heavy Hessian')
    if m.ndim!=2 or m.shape[0]!=m.shape[1] or m.shape[0]<2:
        raise ValueError('Require complete two-multiplet real heavy Hessian')
    n=len(m)
    q=_finite_real(full_quartic,'full real scalar quartic',shape=(n+4,)*4)
    if not np.allclose(m,m.T,atol=1e-7,rtol=1e-11):
        raise ValueError('Heavy Hessian is not symmetric')
    if not np.allclose(q,q.transpose(1,0,2,3),atol=1e-10,rtol=1e-10) or not np.allclose(q,q.transpose(0,2,1,3),atol=1e-10,rtol=1e-10) or not np.allclose(q,q.transpose(0,1,3,2),atol=1e-10,rtol=1e-10):
        raise ValueError('Quartic is not fully symmetric')
    if not (np.isfinite(mu_s) and mu_s>0):
        raise ValueError('Invalid common scalar scale')
    eig,U=np.linalg.eigh(m)
    if eig[0]<=0:
        raise ValueError('Tachyonic heavy scalar eigenstate')
    if channels is None:
        cq=q[np.newaxis]
        labels=('total_full_quartic',)
    else:
        cq=_finite_real(channels,'quartic channels')
        if cq.ndim!=5 or cq.shape[1:]!=q.shape:
            raise ValueError('Quartic channel tensor dimensions incorrect')
        labels=tuple(names or ())
        if len(labels)!=len(cq) or len(set(labels))!=len(labels) or not labels:
            raise ValueError('Unique quartic names required')
        if not np.allclose(cq.sum(axis=0),q,atol=1e-11,rtol=1e-10):
            raise ValueError('Quartic channels do not sum to the source quartic')
    # At fixed heavy background, only HHSS vertices contribute to h^2/h^4.
    hhss=cq[:,:4,:4,4:,4:]
    rotated=np.einsum('rijab,ac,bd->rijcd',hhss,U,U,optimize=True)
    if not np.allclose(rotated,rotated.swapaxes(-1,-2),atol=1e-9,rtol=1e-10):
        raise ValueError('Mass-eigenbasis HHSS coupling is not real symmetric')
    fp=np.array([fprime(float(x),mu_s*mu_s) for x in eig],float)
    dd=np.array([[divided_fprime(float(x),float(y),mu_s*mu_s) for y in eig] for x in eig],float)
    # Trace expansion: V_1^(2) = [sum_a f'(m2_a)*Q_ijaa] h_i h_j /(128pi²).
    # Hence delta mH²_ij = [sum_a f'(m2_a)*Q_ijaa] /(64pi²).
    md=np.einsum('a,rijaa->rij',fp,rotated,optimize=True)/(64*pi*pi)
    # V_1^(4) = sum_ab f'[ma2,mb2]*Q_ijab*Q_klba h_i h_j h_k h_l/(512pi²).
    # lambda4 is the FULL fourth derivative, i.e. 24 times its sym coefficient.
    raw=np.einsum('ab,rijab,sklab->rsijkl',dd,rotated,rotated,optimize=True)
    qd=_sym4(raw)*(24/(512*pi*pi))
    md_total=md.sum(axis=0)
    qd_total=qd.sum(axis=(0,1))
    ref=higgs_quartic_reference()
    dlam=float(np.vdot(ref,qd_total).real/np.vdot(ref,ref).real)
    lres=float(np.linalg.norm(qd_total-dlam*ref)/max(np.linalg.norm(qd_total),1e-100))
    mbar=float(np.trace(md_total)/4)
    mres=float(np.linalg.norm(md_total-mbar*np.eye(4))/max(np.linalg.norm(md_total),1e-100))
    channel_lambdas=np.einsum('ijkl,rsijkl->rs',ref,qd,optimize=True)/np.vdot(ref,ref)
    if not np.allclose(channel_lambdas.sum(),dlam,rtol=1e-10,atol=1e-14):
        raise AssertionError('Source-resolved one-loop quartic shift does not close')
    if not np.allclose(md_total,md.sum(axis=0),rtol=1e-10,atol=1e-14):
        raise AssertionError('Source-resolved mass threshold does not close')
    return {'format':FORMAT,'mass2_gev2':eig,'mass_eigenvectors':U,
            'higgs_mass2_channel_shifts_gev2':md,
            'higgs_mass2_shift_gev2':md_total,
            'higgs_quartic_channel_pairs':qd,
            'higgs_quartic_shift_tensor':qd_total,
            'delta_lambdaH_source_convention':dlam,
            'delta_mH_squared_source_convention_gev2':mbar,
            'quartic_projected_channel_pairs':channel_lambdas,
            'quartic_singlet_residual':lres,
            'quadratic_singlet_residual':mres,
            'channel_names':labels,
            'num_heavy_real_modes':n,
            'common_scalar_threshold_gev':float(mu_s),
            'scheme':'MSbar','unbroken_phase':True,
            'physical_source_normalization_certified':False,
            'C5_one_loop_matching_changed':False}

if __name__ == "__main__":
    raise SystemExit(main())

