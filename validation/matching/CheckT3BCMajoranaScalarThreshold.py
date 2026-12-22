"""Signed fixed-order B(-1)/C(-1) portal matching and indexed LLSS basis handoff."""

from __future__ import annotations


import argparse
from collections import Counter
from itertools import permutations
import json
from pathlib import Path
import re

import numpy as np
import sympy as sp
from scipy.linalg import expm

from research.parallel_t3.complete.a4_direct_hard_soft import _direct_uv_integrals, split_matchete_sum
from Numerical.matching.ScalarMatching import bubble_amplitude, project_master
from research.parallel_t3.wilson.coordinates import symmetrize
from Numerical.running.WilsonBeta import Couplings, master_beta
from RGE.running.intermediate.tensors.QuarticTensorAdapter import build_eft1_quartic_tensor
from validation.matching.CheckT3BCMajoranaIndexedLLSS import combine, load_archive, load_live, project
from validation.matching.CheckT3BCMajoranaScalarKineticBasis import (
    mixed_kinetic_bases, pl_yukawa_block, read_terms, scalar_pair_action, trace_gram,
)
from validation.matching.RunT3BCMajoranaLLSSGaugeYukawaAudit import CHIRAL, HBAR, M_SPLIT, MU
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import (
    COUPLING, MODEL_COUNTS, TOL, evaluate, flavour_rows, insist, read_json, relative, select_part, sha, stripped,
)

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


def scalar_bubble(c, q, mass2, scale):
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
        *read_terms(live_tree, registry, model, indexed=True, tree=True),
        *read_terms(live_loop, registry, model, indexed=True, tree=False),
    ]
    components = combine(project(terms, values, M_SPLIT, MU))
    insist(relative(components["PL", "tree"], tree) < TOL, "Indexed and archived tree differ")
    correction = components["PL", "hard"]
    sym, tri = mixed_kinetic_bases(trace_gram(block, .5 + 2 * np.log(MU / M_SPLIT)))
    generator = .5 * HBAR * (tri - sym)
    rotation = expm(generator)
    native = scalar_bubble(tree + correction, q, mass2, MU_S)
    symmetric = scalar_bubble(rotation @ (tree + correction) @ rotation.T,
                              rotation @ q @ rotation.T, rotation @ mass2 @ rotation.T, MU_S)
    linear = scalar_bubble(
        tree + correction + scalar_pair_action(tree, generator),
        q + scalar_pair_action(q, generator), mass2 + scalar_pair_action(mass2, generator), MU_S,
    )
    # Pure one-loop LLSS insertion inherited into the scalar bubble. The
    # variation of the tree term cancels against the concurrent variation
    # of the portal and mass matrix at this order.
    delta = project_c5(scalar_bubble(correction, q, mass2, MU_S))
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
    block = pl_yukawa_block(model, values)

    exact, direct = uv_radial_amplitude(block, q, M_SPLIT, SCALAR_SQUARES)
    full = np.zeros((6, 6, 12, 12), complex)
    full[:, :, 4:, 4:] = tree
    point = Couplings(np.zeros((6, 6, 12)), full_quartic, ())
    beta = as_master(master_beta(full, point)["scalar_pair"][:, :, :4, :4])
    soft = scalar_bubble(tree, q, mass2, MU_S)

    def hard(scale):
        weight = 1 + 2 * np.log(scale / M_SPLIT)
        weighted = evaluate(tree_ops, values, M_SPLIT, weight)
        return as_master(.5 * HBAR * np.einsum("ijab,ABab->ijAB", weighted, q))

    native_hard = (values["y1"].conj() * ((1+2*np.log(MU/M_SPLIT)) / M_SPLIT)) @ values["y2"].conj().T
    native_hard = HBAR * factor * LAMBDA * (native_hard + native_hard.T) / 2
    fixed = hard(MU) + HBAR * beta * np.log(MU_S/MU) + soft
    second_f, second_s = 1.29 * MU, .88 * MU_S
    varied = (hard(second_f) + HBAR * beta * np.log(second_s/second_f)
              + scalar_bubble(tree, q, mass2, second_s))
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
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


if __name__ == "__main__":
    main()
