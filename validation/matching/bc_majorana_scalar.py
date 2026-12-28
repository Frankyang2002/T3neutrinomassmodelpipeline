"""Independent validation calculations: bc majorana scalar.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from Numerical.matching.ScalarMatching import b0bar
from Numerical.matching.ScalarMatching import mass_eigenbasis
from validation.rge.wilson.coordinates import symmetrize
from RGE.running.intermediate.Aminus4EFT1Couplings import su2_generators
from validation.matching.bc_majorana_llss import load_archive
from validation.matching.bc_majorana_llss import load_live
from validation.matching.bc_majorana_llss import parse_term
from validation.matching.bc_majorana_llss import project
from validation.matching.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_CHIRAL as CHIRAL
from validation.matching.bc_majorana_llss import HBAR
from validation.matching.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON as M_COMMON
from validation.matching.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_M_SPLIT as M_SPLIT
from validation.matching.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_MU as MU
from validation.matching.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_tree_derivative as tree_derivative
from validation.matching.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_uv_betas as uv_betas
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import MODEL_COUNTS
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import TOL
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import YUKAWAS
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import evaluate
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import flavour_rows
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import read_json
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import relative
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import sha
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
from validation.matching.bc_majorana_llss import combine
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import COUPLING
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import insist
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import select_part
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import stripped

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
        print("Usage: python -m validation.matching.bc_majorana_scalar <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'CheckT3BCMajoranaScalarKineticBasis':
        checkt3bc_majorana_scalar_kinetic_basis_main()
    elif check == 'CheckT3BCMajoranaScalarThreshold':
        checkt3bc_majorana_scalar_threshold_main()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
