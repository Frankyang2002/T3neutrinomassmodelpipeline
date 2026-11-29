"""Check archived B(-1)/C(-1) scalar-quartic LLSS matching with all F removed."""

from __future__ import annotations

import argparse
from collections import Counter
from itertools import permutations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from Numerical.parallel_t3.background.general_batch1_api import read_json
from Numerical.parallel_t3.complete.a4_direct_hard_soft import (
    _direct_uv_integrals, split_matchete_sum,
)
from Numerical.parallel_t3.threshold.matching import b0bar
from Numerical.parallel_t3.wilson.coordinates import symmetrize
from Numerical.running.GeneralT3OrderedTensor import project_ordered_term
from RGE.running.intermediate.ScalarOnlyTensorAdapters import build_eft1_quartic_tensor
from scripts.RunT3D2NativeLLSSAudit import COUPLING, HBAR, INDEX, ROOT, insist, relative, sha

MASS = "Coupling[MF, {}, 0]"
LOG = f"*Log[μbar2/{MASS}^2]"
MODEL_COUNTS = {"B_-1": (6, 156), "C_-1": (8, 192)}
SCALARS = ("NewScalar1", "NewScalar2")
QUARTICS = {
    "lambdaS1Inv1": (0, 0),
    "lambdaS2Inv1": (1, 1),
    "lambda12Inv1": (0, 1),
    "lambda12Inv2": (0, 1),
}
# Matchete's exported fundamental epsilon uses epsilon_12=+1.
EPSILON = {
    "Name": "eps[SU2L]",
    "RepsInputForm": "{SU2L[fund], SU2L[fund]}",
    "TensorInputForm": "SparseArray[Automatic, {2, 2}, 0, {1, {{0, 1, 2}, {{2}, {1}}}, {1, -1}}]",
}
YUKAWAS = {"y1", "y2"}
TOL = 1e-10


def llss(path, *, loop):
    """Select the paired lepton operators with two active heavy-scalar legs."""
    rows = split_matchete_sum(path.read_text(encoding="utf-8-sig"))
    selected = []
    for row in rows:
        if "GammaCC" not in row or not any(f"Field[{s}, Scalar" in row for s in SCALARS):
            continue
        insist(row.count("Field[l, Fermion,") == 2 and
               sum(row.count(f"Field[{s}, Scalar") for s in SCALARS) == 2 and
               row.count("Proj[-1]") + row.count("Proj[1]") == 1 and
               row.count("hbar") == int(loop), "Unexpected native LLSS operator shape")
        selected.append(row)
    return selected


def select_part(row):
    epsilon, log = row.count("ϵ*"), row.count(LOG)
    insist(epsilon + log <= 1 and "LF[" not in row and row.count("Log[") == log,
           "Unrecognized Laurent term in Majorana LLSS")
    return "pole" if epsilon else "log" if log else "constant"


def stripped(row):
    text = row.replace("ϵ*", "").replace(LOG, "")
    return text.replace(f"/({MASS})", f"/{MASS}")


def flavour_rows(row, registry, model, source_index):
    """Extract a unit operator and retain its two external flavour labels."""
    canonical = stripped(row)
    factors = COUPLING.findall(canonical)
    yukawas = [(name, int(INDEX.findall(labels)[0][0])) for barred, name, labels in factors
               if name in YUKAWAS and barred and "d$$1, NFlavor" in labels]
    insist(len(yukawas) == 2 and {lab for _, lab in yukawas} == {1, 2} and
           sum(name == "MF" for _, name, _ in factors) == 1,
           "Two-Yukawa Majorana source lost a heavy or external flavour label")
    names = tuple(name for name, _ in sorted(yukawas, key=lambda item: -item[1]))
    return names, unit_operator(row, registry, model, source_index)


def unit_operator(row, registry, model, source_index):
    """Project the scalar, SU(2) and numeric factors without flavour contractions."""
    # The existing polynomial expander labels its heavy slots X and Y.
    # Relabel here solely to access those slots. The source fields are the
    # original S1 and S2 and the probe background is diagonal in that basis.
    unit = COUPLING.sub("1", stripped(row)).replace("hbar*", "")
    unit = unit.replace("NewScalar1", "NewScalarX").replace("NewScalar2", "NewScalarY")
    op = project_ordered_term(
        {"operator_template_unit_flavor_inputform": unit,
         "ordered_flavour_matrix_gev_inv": {"real": np.ones((3, 3)).tolist(), "imag": np.zeros((3, 3)).tolist()},
         "source_index": source_index},
        registry, model,
    )
    tensor = np.zeros((2, 2, 8, 8), complex)
    for record in op["components"]:
        i, j = (value - 1 for value in record["lepton_su2"])
        a, b = (value - 5 for value in record["scalar_real"])
        coefficient = record["ordered_flavour_coefficient_gev_inv"]
        tensor[i, j, a, b] += complex(coefficient["real"][0][0], coefficient["imag"][0][0])
    return tensor


def evaluate(operators, values, masses, weights):
    result = np.zeros((3, 2, 3, 2, 8, 8), complex)
    for (first, second), tensor in operators:
        w = (values[first].conj() * (weights / masses)) @ values[second].conj().T
        result += np.einsum("pq,ijab->piqjab", w, tensor)
    return symmetrize(result.reshape(6, 6, 8, 8))


def quartic_unit(seed, name):
    records = [record for record in seed["ScalarQuarticTerms"]
               if f"Coupling[{name}," in record["TermInputForm"]]
    insist(bool(records), f"Missing {name} potential")
    sparse = build_eft1_quartic_tensor({**seed, "ScalarQuarticTerms": records}, d_s1=2, d_s2=2)
    tensor = np.zeros((8,)*4)
    for key, expr in sparse.nonzero_items():
        val = complex(expr.subs({sp.Symbol(name): 1}))
        insist(abs(val.imag) < TOL and min(key) >= 5, "Expected a real heavy-scalar-only potential term")
        for idx in set(permutations(i - 5 for i in key)):
            tensor[idx] = val.real
    return tensor


def audit_model(model):
    path = ROOT / "output/full16_symbolic" / f"T3_{model[0]}_alpha_m1" / "data"
    source = {name: path / file for name, file in {
        "tree": "eft1_after_F_tree_inputform.txt",
        "one_loop": "eft1_after_F_one_loop_inputform.txt",
        "wilson": "eft1_after_F_wilson_seed.json",
        "potential": "eft1_after_F_scalar_quartic_seed.json",
    }.items()}
    tree, loop = llss(source["tree"], loop=False), llss(source["one_loop"], loop=True)
    insist((len(tree), len(loop)) == MODEL_COUNTS[model], f"{model}: archived LLSS inventory changed")
    poles = Counter(stripped(x) for x in loop if select_part(x) == "pole")
    logs = Counter(stripped(x) for x in loop if select_part(x) == "log")
    insist(poles == logs and sum(poles.values()) == len(loop) // 3,
           f"{model}: one-loop LLSS poles and matching logs no longer pair exactly")
    all_quartic = {s for row in loop for _, s, _ in COUPLING.findall(row) if s.startswith("lambda")}
    insist(all_quartic == set(QUARTICS), f"{model}: unexpected scalar-quartic source inventory")
    insist(not any("y1Conj" in row or "y2Conj" in row for row in (*tree, *loop)),
           f"{model}: extra opposite-scalar Yukawa in neutral-fermion matching")
    seed = read_json(source["wilson"])
    potential = read_json(source["potential"])
    for data in (seed, potential):
        insist(data["IntegratedFields"] == ["F"] and data["ActiveHeavyFields"] == ["S1", "S2"],
               "Expected both heavy scalar multiplets to survive the F match")
    registry = [*seed["CGRegistry"], EPSILON]
    tree_ops = [flavour_rows(row, registry, model, i) for i, row in enumerate(tree) if "Proj[-1]" in row]
    rng = np.random.default_rng(42)
    values = {name: .15 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
              for name in ("y1", "y2")}
    masses = np.array([1.01e5, 1.12e5, 1.30e5])
    mass_squared = np.array([1250.**2, 930.**2])
    mu = 1e5
    ones = np.ones_like(masses)
    log_weights = 2*np.log(mu/masses)
    results = {}
    for name, (a, b) in QUARTICS.items():
        selected = [row for row in loop if f"Coupling[{name}," in row]
        terms = [row for row in selected if "Proj[-1]" in row]
        counts = Counter(select_part(row) for row in terms)
        conjugate = Counter(select_part(row) for row in selected if "Proj[1]" in row)
        insist(counts == conjugate, f"{model}/{name}: unequal PL and PR quartic inventories")
        constants = Counter(stripped(row) for row in terms if select_part(row) == "constant")
        residues = Counter(stripped(row) for row in terms if select_part(row) == "pole")
        insist(constants == residues and len(counts) == 3, f"{model}/{name}: quartic finite constant changed")
        groups = {part: [flavour_rows(row, registry, model, i) for i, row in enumerate(terms)
                         if select_part(row) == part] for part in counts}
        q = quartic_unit(potential, name)

        def pair(weights):
            coeff = evaluate(tree_ops, values, masses, weights)
            return .5 * np.einsum("abcd,ijcd->ijab", q, coeff, optimize=True)

        pole = HBAR * evaluate(groups["pole"], values, masses, ones)
        hard = HBAR * (evaluate(groups["constant"], values, masses, ones) +
                       evaluate(groups["log"], values, masses, log_weights))
        soft = -HBAR * pair(ones) * b0bar(mass_squared[a], mass_squared[b], mu)
        radial = np.array([_direct_uv_integrals(mass_squared[a], mass_squared[b], m) for m in masses])
        direct = -HBAR * pair(masses * radial[:, 1])
        exact = -HBAR * pair(masses * radial[:, 0])
        varied = 1.31 * mu
        hard_shift = hard + 2 * pole * np.log(varied / mu)
        soft_shift = -HBAR * pair(ones) * b0bar(mass_squared[a], mass_squared[b], varied)
        errors = {
            "pole_vs_potential_pair": relative(pole, HBAR * pair(ones)),
            "finite_hard_plus_soft_vs_direct_UV_leading_power": relative(hard + soft, direct),
            "matching_scale_shift": relative(hard_shift + soft_shift, direct),
        }
        insist(max(errors.values()) < TOL, f"{model}/{name} failed: {errors}")
        results[name] = {
            **errors, "native_PL_terms_by_component": dict(counts),
            "hard_at_reference_scale_norm_GeVinv": float(np.linalg.norm(hard)),
            "exact_UV_vs_leading_power_relative_difference": relative(exact, direct),
        }

    by_pair = Counter("/".join(str(i+1) for i, name in enumerate(SCALARS) if f"Field[{name}, Scalar" in row)
                      for row in loop)
    insist(set(by_pair) == {"1", "2", "1/2"}, f"{model}: one scalar-pair LLSS sector is missing")
    return {
        "model": model, "tree_LLSS_terms": len(tree), "one_loop_LLSS_terms": len(loop),
        "one_loop_LLSS_terms_by_active_scalar_species": dict(by_pair),
        "exact_pole_log_pairs": sum(poles.values()),
        "matched_quartic_source_channels": results,
        "one_loop_quartic_terms_checked_in_both_chiralities_inventory": sum(
            2 * sum(row["native_PL_terms_by_component"].values()) for row in results.values()
        ),
        "source_sha256": {name: sha(p) for name, p in source.items()},
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    rows = {model: audit_model(model) for model in MODEL_COUNTS}
    report = {
        "status": "MajoranaLLSSScalarQuarticHardSoftSourceAuditPassed",
        "models": rows,
        "probe": {"heavy_M_GeV": [101000., 112000., 130000.], "original_scalar_masses_GeV": [1250., 930.],
                  "matching_scale_GeV": 100000., "Yukawas": "Deterministic complex native-coordinate probes."},
        "matching": "Original doublet fields with diagonal scalar background and unit native quartics. "
                    "The finite check is for archived baseline scalar quartic insertions.",
        "mixed_scalar_mass_bilinear_included": False,
        "finite_gauge_and_four_yukawa_closure_checked": False,
        "physical_sm_eft_C5_computed": False,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for model, row in rows.items():
        maximum = max(r["finite_hard_plus_soft_vs_direct_UV_leading_power"]
                      for r in row["matched_quartic_source_channels"].values())
        print(f"{model}: {row['one_loop_LLSS_terms']} archived LLSS terms, "
              f"{row['exact_pole_log_pairs']} exact pole/log pairs, 4 quartic channels PASSED")
        print(f"{model}: maximum quartic hard + soft vs direct UV residual {maximum:.3e}")
    print(f"Report: {args.output}")


if __name__ == "__main__":
    main()
