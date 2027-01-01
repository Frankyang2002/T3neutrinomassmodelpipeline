"""Independent validation calculations: bc majorana llss.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _v59_sys
runt3bcmajoranallssquarticaudit__doc = 'Check archived B(-1)/C(-1) scalar-quartic LLSS matching with all F removed.'



import argparse
from collections import Counter
from itertools import permutations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from validation.rge.background.contracts import generalbatch1api__read_json as read_json
from validation.matching.NativeExpressionChecks import _direct_uv_integrals, split_matchete_sum
from Numerical.matching.ScalarMatching import b0bar
from validation.rge.wilson.basis import symmetrize
from Numerical.interfaces.OperatorBasis import project_ordered_term
from RGE.running.intermediate.tensors.QuarticTensorAdapter import build_eft1_quartic_tensor
from validation.matching.NativeExpressionChecks import COUPLING, HBAR, INDEX, relative
from validation.matching.scalar.joint_scalar_source import two_model_joint_scalar_batch9_insist as insist, sha

ROOT = Path(__file__).resolve().parents[3]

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


def runt3bcmajoranallssquarticaudit__audit_model(model):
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


def runt3bcmajoranallssquarticaudit__main():
    p = argparse.ArgumentParser(description=runt3bcmajoranallssquarticaudit__doc)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    rows = {model: runt3bcmajoranallssquarticaudit__audit_model(model) for model in MODEL_COUNTS}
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




# bc_majorana_llss original reference

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from collections import Counter
import json
from pathlib import Path
import numpy as np
from Numerical.running import evaluate_inputform_expression
from validation.rge.wilson.basis import real_scalar_generator
from validation.rge.wilson.basis import spin_generators as su2_generators
from Numerical.running.Wilson import gauge_ward_residual
from Numerical.running.WilsonBeta import Couplings
from Numerical.running.WilsonBeta import six_term_beta_total




















import ast
from dataclasses import dataclass
import math
import re
from Numerical.interfaces.OperatorBasis import _closing
from validation.matching.NativeExpressionChecks import arithmetic
from validation.matching.NativeExpressionChecks import native_lf111

# RunT3BCMajoranaLLSSGaugeYukawaAudit reference
runt3bc_majoranallss_gauge_yukawa_audit_GAUGES = {"gL": "g2", "gY": "gY"}
PARTS = ("constant", "pole", "log")
runt3bc_majoranallss_gauge_yukawa_audit_CHIRAL = {"PL": "Proj[-1]", "PR": "Proj[1]"}
runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON = 1.0e5
runt3bc_majoranallss_gauge_yukawa_audit_MU = 1.0e5
runt3bc_majoranallss_gauge_yukawa_audit_M_SPLIT = np.array([1.01e5, 1.12e5, 1.30e5])


def runt3bc_majoranallss_gauge_yukawa_audit_gauge_pairs(source_name):
    if source_name == "gL":
        return tuple(
            (np.kron(np.eye(3), t), np.kron(np.eye(2), real_scalar_generator(t)))
            for t in su2_generators(2)
        )
    t = -0.5 * np.eye(6)
    theta = real_scalar_generator(np.diag([-0.5, -0.5, 0.5, 0.5]))
    return ((t, theta),)


def runt3bc_majoranallss_gauge_yukawa_audit_uv_betas(uv, values, masses, gauge=None):
    environment = {**values, "ye": np.zeros((3, 3)), "MF": np.diag(masses), "g2": 0., "gY": 0.}
    if gauge is not None:
        environment[gauge] = 1.
    return {key: evaluate_inputform_expression(uv["report_betas"][key], environment)
            for key in ("y1", "y2", "MF")}


def runt3bc_majoranallss_gauge_yukawa_audit_tree_derivative(ops, values, masses, betas):
    """Apply the chain rule to each barred Yukawa and the inverse Majorana mass."""
    dm = betas["MF"].conj()
    dy = {name: betas[name].conj() for name in values}
    tree_prime = np.zeros((3, 2, 3, 2, 8, 8), complex)
    weight = np.reciprocal(masses)
    inverse_derivative = -weight[:, None] * dm * weight[None, :]
    for (a, b), tensor in ops:
        ya, yb = values[a].conj(), values[b].conj()
        w = (dy[a] * weight) @ yb.T + (ya * weight) @ dy[b].T + ya @ inverse_derivative @ yb.T
        tree_prime += np.einsum("pq,ijab->piqjab", w, tensor)
    return symmetrize(tree_prime.reshape(6, 6, 8, 8))


def group_rows(rows):
    groups = {
        chirality: {part: [row for row in rows if marker in row and select_part(row) == part] for part in PARTS}
        for chirality, marker in runt3bc_majoranallss_gauge_yukawa_audit_CHIRAL.items()
    }
    for group in groups.values():
        insist(all(group.values()) and
               Counter(map(stripped, group["pole"])) == Counter(map(stripped, group["log"])),
               "Native pole and log source terms do not match")
    counts = {part: len(groups["PL"][part]) for part in PARTS}
    insist(counts == {part: len(groups["PR"][part]) for part in PARTS}, "Chiral inventories differ")
    return groups, counts


def gauge_audit(name, rows, tree_ops, registry, model, values, uv):
    groups, counts = group_rows(rows)
    ops = {part: [flavour_rows(row, registry, model, i) for i, row in enumerate(groups["PL"][part])]
           for part in PARTS}
    ones = np.ones(3)
    masses = runt3bc_majoranallss_gauge_yukawa_audit_M_SPLIT
    tree = evaluate(tree_ops, values, masses, ones)
    constant, pole, log = (evaluate(ops[part], values, masses, ones) for part in PARTS)
    pairs = runt3bc_majoranallss_gauge_yukawa_audit_gauge_pairs(name)
    beta = six_term_beta_total(tree, Couplings(np.zeros((6, 6, 8)), np.zeros((8,)*4), ((1., pairs),)))
    all_beta, gaugeless = runt3bc_majoranallss_gauge_yukawa_audit_uv_betas(uv, values, masses, runt3bc_majoranallss_gauge_yukawa_audit_GAUGES[name]), runt3bc_majoranallss_gauge_yukawa_audit_uv_betas(uv, values, masses)
    pure_gauge = {key: all_beta[key] - gaugeless[key] for key in all_beta}
    uv_tree_beta = runt3bc_majoranallss_gauge_yukawa_audit_tree_derivative(tree_ops, values, masses, pure_gauge)
    log_weights = 2 * np.log(runt3bc_majoranallss_gauge_yukawa_audit_MU / masses)
    hard = constant + evaluate(ops["log"], values, masses, log_weights)
    checks = {
        "unit_log_vs_pole": relative(log, pole),
        "finite_constant_vs_pole_over_three": relative(constant, pole / 3),
        "matching_log_slope_vs_EFT1_beta_minus_UV_tree_beta": relative(2 * log, beta - uv_tree_beta),
        "maximum_gauge_Ward_residual": max(
            gauge_ward_residual(tensor, t, theta) for t, theta in pairs for tensor in (tree, constant, pole)
        ),
    }
    insist(max(checks.values()) < TOL, f"{model}/{name}: {checks}")
    return {**checks, "source_terms_per_chirality": counts,
            "finite_norm_GeVinv_at_probe_unit_gauge_coupling": float(HBAR * np.linalg.norm(hard)),
            "finite_to_tree_at_probe_unit_gauge_coupling": float(HBAR * np.linalg.norm(hard) / np.linalg.norm(tree))}


def yukawa_operator(row, registry, model, source_index, chirality):
    factors = [(bool(bar), name, INDEX.findall(labels)) for bar, name, labels in COUPLING.findall(stripped(row))
               if name in YUKAWAS]
    insist(len(factors) == 4 and sum(bar for bar, _, _ in factors) == (3 if chirality == "PL" else 1),
           "Unexpected conjugation pattern in four-Yukawa LLSS")
    labels = Counter()
    operands = []
    for bar, name, indices in factors:
        insist(len(indices) == 2 and [kind for _, kind in indices] == ["Flavor", "NFlavor"],
               "Unexpected index ordering in four-Yukawa LLSS")
        lepton, heavy = (int(n) - 1 for n, _ in indices)
        labels.update((lepton, heavy + 3))
        operands.append((bar, name, [lepton, heavy + 3]))
    insist(labels == {0: 1, 1: 1, 2: 2, 3: 2, 4: 2}, "Unexpected four-Yukawa dummy multiplicities")
    # The NCM starts with d$$2 in PL and d$$1 in PR.
    output = [1, 0] if chirality == "PL" else [0, 1]
    return operands, output, unit_operator(row, registry, model, source_index)


def evaluate_yukawa(ops, values, common_mass):
    total = np.zeros((3, 2, 3, 2, 8, 8), complex)
    for factors, output, tensor in ops:
        operands = []
        for bar, name, indices in factors:
            operands.extend((values[name].conj() if bar else values[name], indices))
        flavour = np.einsum(*operands, output, optimize=True) / common_mass
        total += np.einsum("pq,ijab->piqjab", flavour, tensor)
    return symmetrize(total.reshape(6, 6, 8, 8))


def yukawa_log_comparison(uv, model, pole_ops, tree_ops, values):
    """Test the gauge-free log slope before using the archive for running."""
    # The pure-channel witness fixes this relative squared Yukawa normalization
    # for both y1 and y2. It is not a certification of the mixed beta terms.
    factor = 1. if model == "B_-1" else 2 / np.sqrt(3)
    mass = np.full(3, runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON)
    native, reference = {}, {}
    for active in ("y1", "y2", "both"):
        probe = {key: value if active in (key, "both") else np.zeros_like(value)
                 for key, value in values.items()}
        native[active] = 2 * evaluate_yukawa(pole_ops, probe, runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON)
        # The EFT has no BSM fermion Yukawas. At this order their pure
        # four-Yukawa source must cancel the derivative of the UV tree tensor.
        uv_prime = runt3bc_majoranallss_gauge_yukawa_audit_tree_derivative(tree_ops, probe, mass, runt3bc_majoranallss_gauge_yukawa_audit_uv_betas(uv, probe, mass))
        reference[active] = -factor * uv_prime
    errors = {active: relative(native[active], reference[active]) for active in native}
    mixed_native, mixed_ref = (bank["both"] - bank["y1"] - bank["y2"] for bank in (native, reference))
    errors["mixed_only"] = relative(mixed_native, mixed_ref)
    insist(max(errors["y1"], errors["y2"]) < TOL, f"{model}: pure-Yukawa log check changed: {errors}")
    return {
        "pure_channel_squared_Yukawa_RGBeta_normalization": factor,
        "log_slope_residuals": errors,
        "mixed_log_slope_validated": errors["mixed_only"] < TOL,
    }


def yukawa_audit(rows, tree_ops, registry, model, values, rng, uv):
    groups, counts = group_rows(rows)
    ops = {chirality: {
        part: [yukawa_operator(row, registry, model, i, chirality) for i, row in enumerate(group[part])]
        for part in PARTS
    } for chirality, group in groups.items()}
    U = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))[0]
    O = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    K = np.kron(U.conj(), np.eye(2))
    from_lepton_rotation = {name: U @ val for name, val in values.items()}
    from_majorana_rotation = {name: val @ O for name, val in values.items()}
    checks = {}
    tensors = {}
    for part in PARTS:
        pl = evaluate_yukawa(ops["PL"][part], values, runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON)
        pr = evaluate_yukawa(ops["PR"][part], values, runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON)
        rotate_l = evaluate_yukawa(ops["PL"][part], from_lepton_rotation, runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON)
        rotate_f = evaluate_yukawa(ops["PL"][part], from_majorana_rotation, runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON)
        checks[part] = {
            "PL_PR_conjugation": relative(pl, pr.conj()),
            "lepton_unitary_covariance": relative(rotate_l, np.einsum("ik,jl,klab->ijab", K, K, pl)),
            "degenerate_majorana_orthogonal_invariance": relative(rotate_f, pl),
            "maximum_gauge_Ward_residual": max(
                gauge_ward_residual(pl, t, theta) for name in runt3bc_majoranallss_gauge_yukawa_audit_GAUGES for t, theta in runt3bc_majoranallss_gauge_yukawa_audit_gauge_pairs(name)
            ),
        }
        insist(max(checks[part].values()) < TOL, f"{model}/{part}: {checks[part]}")
        tensors[part] = pl
    pole_log = relative(tensors["log"], tensors["pole"])
    insist(pole_log < TOL, f"{model}: four-Yukawa pole/log projection differs")
    tree = evaluate(tree_ops, values, np.full(3, runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON), np.ones(3))
    hard = tensors["constant"] + 2 * np.log(runt3bc_majoranallss_gauge_yukawa_audit_MU / runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON) * tensors["log"]
    return {
        "source_terms_per_chirality": counts,
        "checks_by_component": checks, "unit_log_vs_pole": pole_log,
        "UV_log_comparison": yukawa_log_comparison(uv, model, ops["PL"]["pole"], tree_ops, values),
        "finite_norm_GeVinv": float(HBAR * np.linalg.norm(hard)),
        "finite_to_tree": float(HBAR * np.linalg.norm(hard) / np.linalg.norm(tree)),
        "split_heavy_masses_validated": False,
        "independent_finite_four_Yukawa_matching_validated": False,
    }


def audit_model(model):
    folder = ROOT / "output/full16_symbolic" / f"T3_{model[0]}_alpha_m1" / "data"
    source = {kind: folder / name for kind, name in {
        "tree": "eft1_after_F_tree_inputform.txt", "loop": "eft1_after_F_one_loop_inputform.txt",
        "wilson": "eft1_after_F_wilson_seed.json", "uv_RGE": "uv_rgbeta_rge.json",
    }.items()}
    tree, loop = llss(source["tree"], loop=False), llss(source["loop"], loop=True)
    insist((len(tree), len(loop)) == MODEL_COUNTS[model], f"{model}: changed LLSS sources")
    seed, uv = read_json(source["wilson"]), read_json(source["uv_RGE"])
    insist(seed["IntegratedFields"] == ["F"] and seed["ActiveHeavyFields"] == ["S1", "S2"],
           "Expected F integrated out with two active scalars")
    insist(uv["metadata"]["MajoranaFermion"] and uv["metadata"]["YF"] == "0" and
           uv["metadata"]["dF"] == {"B_-1": 1, "C_-1": 3}[model],
           "Expected archived UV Majorana representation for the model")
    insist(uv["metadata"]["ReportBetaConvention"] == "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g",
           "Unexpected archived UV beta convention")
    registry = [*seed["CGRegistry"], EPSILON]
    tree_ops = [flavour_rows(row, registry, model, i) for i, row in enumerate(tree) if runt3bc_majoranallss_gauge_yukawa_audit_CHIRAL["PL"] in row]
    rng = np.random.default_rng(42)
    values = {name: .15 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
              for name in ("y1", "y2")}
    classified = {key: [] for key in (*runt3bc_majoranallss_gauge_yukawa_audit_GAUGES, "quartic", "four_yukawa")}
    for row in loop:
        factors = Counter(name for _, name, _ in COUPLING.findall(stripped(row)))
        extra = set(factors) - YUKAWAS - {"MF"}
        n_yukawa = sum(factors[y] for y in YUKAWAS)
        insist(factors["MF"] == 1 and len(extra) <= 1, f"{model}: unexpected archived LLSS monomial")
        if not extra:
            insist(n_yukawa == 4, f"{model}: expected four Yukawas")
            key = "four_yukawa"
        else:
            key = extra.pop()
            insist(n_yukawa == 2 and factors[key] == 1 and key in {*QUARTICS, *runt3bc_majoranallss_gauge_yukawa_audit_GAUGES},
                   f"{model}: unexpected LLSS loop channel {key}")
            key = "quartic" if key in QUARTICS else key
        classified[key].append(row)
    gauge = {name: gauge_audit(name, classified[name], tree_ops, registry, model, values, uv) for name in runt3bc_majoranallss_gauge_yukawa_audit_GAUGES}
    yukawa = yukawa_audit(classified["four_yukawa"], tree_ops, registry, model, values, rng, uv)
    return {
        "native_LLSS_term_inventory_both_chiralities": {key: len(rows) for key, rows in classified.items()},
        "gauge": gauge, "four_yukawa": yukawa,
        "source_sha256": {name: sha(path) for name, path in source.items()},
    }


def runt3bc_majoranallss_gauge_yukawa_audit_main():
    parser = argparse.ArgumentParser(description='Audit the archived B(-1)/C(-1) gauge and four-Yukawa LLSS thresholds.')
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    models = {model: audit_model(model) for model in MODEL_COUNTS}
    report = {
        "status": "MajoranaLLSSGaugeAndDegenerateFourYukawaSourceAuditPassed",
        "models": models,
        "probe": {"matching_scale_GeV": runt3bc_majoranallss_gauge_yukawa_audit_MU, "gauge_heavy_masses_GeV": runt3bc_majoranallss_gauge_yukawa_audit_M_SPLIT.tolist(),
                  "four_yukawa_common_mass_GeV": runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON, "Yukawa_seed": 42, "Yukawa_scale": .15},
        "split_mass_reason": "The archived four-Yukawa terms carry two summed heavy flavour labels "
                             "but use a common unindexed MF in the denominator and logarithm.",
        "physical_SMEFT_C5_computed": False,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for model, row in models.items():
        print(f"{model}: {row['native_LLSS_term_inventory_both_chiralities']}")
        for name, result in row["gauge"].items():
            print(f"  {name} gauge matching-log slope residual: "
                  f"{result['matching_log_slope_vs_EFT1_beta_minus_UV_tree_beta']:.3e}; "
                  f"finite / (pole/3) residual: {result['finite_constant_vs_pole_over_three']:.3e}")
        yukawa = row["four_yukawa"]
        largest = max(value for checks in yukawa["checks_by_component"].values() for value in checks.values())
        print(f"  Four-Yukawa common-mass source checks: {largest:.3e}; "
              f"finite/tree: {100*yukawa['finite_to_tree']:.6f}%")
        comparison = yukawa["UV_log_comparison"]
        slopes = comparison["log_slope_residuals"]
        print(f"  Four-Yukawa log slope vs normalized archived RGBeta: "
              f"pure y1 {slopes['y1']:.3e}; pure y2 {slopes['y2']:.3e}; both {slopes['both']:.3e}; "
              f"mixed only {slopes['mixed_only']:.3e}")
    print(f"Report: {args.output}")

# CheckT3BCMajoranaIndexedLLSS reference
checkt3bc_majorana_indexedllss_CHIRAL = runt3bc_majoranallss_gauge_yukawa_audit_CHIRAL
checkt3bc_majorana_indexedllss_GAUGES = runt3bc_majoranallss_gauge_yukawa_audit_GAUGES
checkt3bc_majorana_indexedllss_M_COMMON = runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON
checkt3bc_majorana_indexedllss_M_SPLIT = runt3bc_majoranallss_gauge_yukawa_audit_M_SPLIT
checkt3bc_majorana_indexedllss_MU = runt3bc_majoranallss_gauge_yukawa_audit_MU
checkt3bc_majorana_indexedllss_gauge_pairs = runt3bc_majoranallss_gauge_yukawa_audit_gauge_pairs
checkt3bc_majorana_indexedllss_tree_derivative = runt3bc_majoranallss_gauge_yukawa_audit_tree_derivative
checkt3bc_majorana_indexedllss_uv_betas = runt3bc_majoranallss_gauge_yukawa_audit_uv_betas



OPERATOR_START = re.compile(r"Bar\[(?=(?:CG|Field)\[)|(?:CG|Field|NCM)\[")
LEPTON = re.compile(r"Field\[l,\s*Fermion,\s*\{Index\[d\$\$\d+,\s*SU2L\[fund\]\],\s*"
                    r"Index\[d\$\$([12]),\s*Flavor\]")
LF111 = re.compile(r"LF\[\{(c\d+),\s*(c\d+)\},\s*\{1,\s*1,\s*1\}\]")
EXTERNAL = ((1, "Flavor"), (2, "Flavor"))
EXPECTED_TWO_MASS = {"B_-1": 28, "C_-1": 40}


@dataclass
class Term:
    chirality: str
    component: str
    indices: tuple
    factors: tuple
    expression: ast.expr
    group: np.ndarray


def read_operator(row):
    """Keep the original field, spinor and CG order for the weak projector."""
    terms = []
    last = 0
    chunks = []
    for match in OPERATOR_START.finditer(row):
        if match.start() < last:
            continue
        end = _closing(row, match.end() - 1) + 1
        terms.append(row[match.start():end])
        chunks.extend((row[last:match.start()], "1"))
        last = end
    chunks.append(row[last:])
    source = "*".join(terms)
    insist(len(LEPTON.findall(source)) == 2, "Missing flavour labels in native LLSS spinor")
    return source, "".join(chunks)


def parse_term(row, registry, model, source_index, *, indexed, tree, group_projector=unit_operator,
               yukawa_names=YUKAWAS):
    markers = [name for name, marker in checkt3bc_majorana_indexedllss_CHIRAL.items() if marker in row]
    insist(len(markers) == 1, "Unsupported LLSS spinor structure")
    chirality = markers[0]
    operator, expr = read_operator(row)
    external = tuple((int(i), "Flavor") for i in LEPTON.findall(operator))
    insist(set(external) == set(EXTERNAL), "Repeated or missing external lepton label")
    couplings = []

    def substitute(match):
        barred, name, labels = match.groups()
        indices = tuple((int(i), kind) for i, kind in INDEX.findall(labels))
        signature = tuple(kind for _, kind in indices)
        if name in yukawa_names:
            insist(signature == ("Flavor", "NFlavor"), f"Invalid Yukawa indices for {name}")
        else:
            insist(name == "MF" and not barred and signature == (("NFlavor",) if indexed else ()),
                   f"Unsupported mass or coupling in indexed LLSS: {name}/{signature}")
        token = f"c{len(couplings)}"
        couplings.append((name, bool(barred), indices))
        return token

    expr = COUPLING.sub(substitute, expr)
    yukawa = [factor for factor in couplings if factor[0] != "MF"]
    mass_count = len({idx for name, _, idx in couplings if name == "MF"})
    insist(mass_count in (1, 2) and len(yukawa) == (2 if tree else 4),
           "Unexpected mass or Yukawa count")
    counts = Counter(index for _, _, labels in yukawa for index in labels)
    internals = set(counts) - set(EXTERNAL)
    insist(all(counts[i] == 1 for i in EXTERNAL) and all(counts[i] == 2 for i in internals)
           and len(internals) == (1 if tree else 3), "Unexpected LLSS flavour contractions")
    insist(all(set(labels) <= set(counts) for _, _, labels in couplings),
           "Mass index has no associated Yukawa contraction")

    epsilon, log, lf = (expr.count(key) for key in ("ϵ", "Log[", "LF["))
    insist(epsilon + log + lf <= 1 and expr.count("hbar") == int(not tree),
           "Unsupported Laurent structure")
    if epsilon:
        insist(re.search(r"/\((?:(?:\d+|Sqrt\[\d+\])\*)*ϵ\*", expr) is not None,
               "Unsupported pole denominator")
        expr = expr.replace("ϵ*", "")
    if log:
        insist(re.search(r"Log\[μbar2/c\d+\^2\]", expr) is not None, "Unrecognized matching logarithm")
    if lf:
        expr, replacements = LF111.subn(r"lf(\1, \2)", expr)
        insist(replacements == 1, "Unrecognized two-mass loop function")
    component = "tree" if tree else "pole" if epsilon else "log" if log else "lf" if lf else "finite"
    expr = expr.replace("μbar2", "mu2").replace("^", "**")
    expr = expr.replace("Sqrt[", "sqrt(").replace("Log[", "log(").replace("]", ")")
    insist("[" not in expr and "{" not in expr, "Unrecognized native LLSS arithmetic")
    return Term(chirality, component, external + tuple(sorted(internals)), tuple(couplings),
                ast.parse(expr.strip(), mode="eval").body,
                group_projector(operator, registry, model, source_index))


def select_rows(rows, tree):
    if tree:
        return rows
    return [row for row in rows if sum(name in YUKAWAS for _, name, _ in COUPLING.findall(row)) == 4]


def project(terms, values, masses, mu, *, unit_log=False):
    tensors = {}
    functions = {
        "sqrt": math.sqrt, "lf": native_lf111,
        "log": (lambda arg: np.ones_like(arg)) if unit_log else np.log,
    }
    for term in terms:
        if unit_log and term.component != "log":
            continue
        shape = (3,) * len(term.indices)
        indices = dict(zip(term.indices, np.indices(shape, sparse=True)))
        environment = {"I": 1j, "hbar": HBAR, "mu2": mu**2}
        for i, (name, barred, labels) in enumerate(term.factors):
            data = masses if name == "MF" else values[name]
            val = data[tuple(indices[label] for label in labels)] if labels else masses[0]
            environment[f"c{i}"] = val.conj() if barred else val
        matrix = np.broadcast_to(arithmetic(term.expression, environment, functions), shape)
        matrix = matrix.sum(axis=tuple(range(2, len(shape))))
        scalar_shape = term.group.shape[-2:]
        tensor = np.einsum("pq,ijab->piqjab", matrix, term.group).reshape(6, 6, *scalar_shape)
        key = (term.chirality, term.component)
        tensors[key] = tensors.get(key, 0.) + symmetrize(tensor)
    insist(all(np.isfinite(tensor).all() for tensor in tensors.values()), "Non-finite LLSS tensor")
    return tensors


def combine(tensors):
    result = dict(tensors)
    for chirality in checkt3bc_majorana_indexedllss_CHIRAL:
        shape = tensors[chirality, "tree"].shape
        result[chirality, "regular"] = sum(tensors.get((chirality, component), np.zeros(shape))
                                          for component in ("finite", "lf"))
        result[chirality, "hard"] = result[chirality, "regular"] + tensors[chirality, "log"]
    return result


def load_live(path, model):
    report = read_json(path)
    insist(report["model"] == model and report["status"] == "TwoDistinctNativeMassLabelsExported" and
           report["integrated_fields"] == ["F"] and report["active_heavy_fields"] == ["S1", "S2"] and
           report["scalar_mixed_bilinear"] == 0, f"{model}: unexpected native report metadata")
    tree, loop = report["tree_llss_inputform"], report["one_loop_llss_inputform"]
    insist((len(tree), len(loop)) == MODEL_COUNTS[model], f"{model}: changed native LLSS inventory")
    terms = select_rows(loop, False)
    encoded_counts = report["four_yukawa_term_counts_by_distinct_MF_indices"]
    insist(report["four_yukawa_count"] == len(terms) and
           report["four_yukawa_cases_with_unindexed_mass"] == 0 and
           encoded_counts.get("2") == EXPECTED_TWO_MASS[model], f"{model}: missing indexed four-Yukawa source")
    registry = {row["Name"]: row for row in report["CGRegistry"]}
    registry[EPSILON["Name"]] = EPSILON
    return list(registry.values()), tree, terms, encoded_counts


def load_archive(model):
    directory = ROOT / "output/full16_symbolic" / f"T3_{model[0]}_alpha_m1" / "data"
    source = {name: directory / file for name, file in {
        "tree": "eft1_after_F_tree_inputform.txt", "loop": "eft1_after_F_one_loop_inputform.txt",
        "seed": "eft1_after_F_wilson_seed.json", "uv": "uv_rgbeta_rge.json",
    }.items()}
    registry = [*read_json(source["seed"])["CGRegistry"], EPSILON]
    tree, loop = llss(source["tree"], loop=False), llss(source["loop"], loop=True)
    insist((len(tree), len(loop)) == MODEL_COUNTS[model], f"{model}: changed common-mass archive")
    return source, registry, tree, select_rows(loop, False)


def audit(path, model):
    source, archive_registry, archive_tree, archive_loop = load_archive(model)
    live_registry, live_tree, live_loop, encoded_counts = load_live(path, model)
    live = [
        parse_term(row, live_registry, model, i, indexed=True, tree=is_tree)
        for is_tree, rows in ((True, live_tree), (False, live_loop)) for i, row in enumerate(rows)
    ]
    archive = [
        parse_term(row, archive_registry, model, i, indexed=False, tree=is_tree)
        for is_tree, rows in ((True, archive_tree), (False, archive_loop)) for i, row in enumerate(rows)
    ]
    rng = np.random.default_rng(42)
    values = {key: .15 * (rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3))) for key in ("y1", "y2")}
    common = np.full(3, checkt3bc_majorana_indexedllss_M_COMMON)
    # Use a shifted scale so a broken or dropped log is visible in the common-mass check.
    mu = 1.23 * checkt3bc_majorana_indexedllss_MU
    old = combine(project(archive, values, common, mu))
    new = combine(project(live, values, common, mu))
    split = combine(project(live, values, checkt3bc_majorana_indexedllss_M_SPLIT, checkt3bc_majorana_indexedllss_MU))
    unit = project(live, values, checkt3bc_majorana_indexedllss_M_SPLIT, checkt3bc_majorana_indexedllss_MU, unit_log=True)
    dt = .37
    shifted = combine(project(live, values, checkt3bc_majorana_indexedllss_M_SPLIT, checkt3bc_majorana_indexedllss_MU * np.exp(dt / 2)))
    permutation = [2, 0, 1]
    signs = np.array([-1., 1., -1.])
    rebased = combine(project(live, {key: v[:, permutation] * signs for key, v in values.items()},
                              checkt3bc_majorana_indexedllss_M_SPLIT[permutation], checkt3bc_majorana_indexedllss_MU))
    U = np.linalg.qr(rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)))[0]
    K = np.kron(U.conj(), np.eye(2))
    rotated = combine(project(live, {key: U @ v for key, v in values.items()}, checkt3bc_majorana_indexedllss_M_SPLIT, checkt3bc_majorana_indexedllss_MU))
    near = combine(project(live, values, common * (1 + np.array([-1e-8, 0., 1e-8])), mu))
    components = ("tree", "pole", "log", "regular", "hard")
    checks = {
        "indexed_common_mass_vs_archive": {part: relative(new["PL", part], old["PL", part])
                                            for part in components},
        "split_mass_PL_PR_conjugation": {part: relative(split["PL", part], split["PR", part].conj())
                                          for part in components},
        "majorana_sign_and_permutation_invariance": {part: relative(split["PL", part], rebased["PL", part])
                                                     for part in components},
        "lepton_unitary_covariance": {
            part: relative(np.einsum("ik,jl,klab->ijab", K, K, split["PL", part]), rotated["PL", part])
            for part in components
        },
        "gauge_Ward_residual": {
            part: max(gauge_ward_residual(split["PL", part], t, theta)
                      for name in checkt3bc_majorana_indexedllss_GAUGES for t, theta in checkt3bc_majorana_indexedllss_gauge_pairs(name)) for part in components
        },
        "split_mass_log_checks": {
            "log_coefficient_vs_pole": relative(unit["PL", "log"], split["PL", "pole"]),
            "scale_shift_vs_pole": relative(shifted["PL", "hard"] - split["PL", "hard"],
                                           dt * split["PL", "pole"]),
        },
    }
    # The near-degenerate point tests continuity, which differs from equality
    # at finite nonzero splitting. Keep its residual separate.
    close = {part: relative(near["PL", part], new["PL", part]) for part in components}
    maximum = max(value for values_by_part in checks.values() for value in values_by_part.values())
    checks_passed = maximum < TOL and max(close.values()) < 1e-6

    pure_normalization = 1. if model == "B_-1" else 2 / np.sqrt(3)
    uv = read_json(source["uv"])
    # Recover the signed archive tree group tensors and differentiate the
    # actual matrix inverse. The indexed tree has already entered the checks.
    tree_ops = [flavour_rows(row, archive_registry, model, i) for i, row in enumerate(archive_tree)
                if checkt3bc_majorana_indexedllss_CHIRAL["PL"] in row]
    derivative_checks = {}
    for tag, masses in (("common", common), ("split", checkt3bc_majorana_indexedllss_M_SPLIT)):
        slopes = {}
        references = {}
        for active in ("y1", "y2", "both"):
            probe = {key: val if active in (key, "both") else np.zeros_like(val) for key, val in values.items()}
            slopes[active] = 2 * project(live, probe, masses, checkt3bc_majorana_indexedllss_MU, unit_log=True)["PL", "log"] / HBAR
            references[active] = -pure_normalization * checkt3bc_majorana_indexedllss_tree_derivative(
                tree_ops, probe, masses, checkt3bc_majorana_indexedllss_uv_betas(uv, probe, masses)
            )
        mixed, ref_mixed = (bank["both"] - bank["y1"] - bank["y2"] for bank in (slopes, references))
        derivative_checks[tag] = {active: relative(slopes[active], references[active]) for active in slopes}
        derivative_checks[tag]["mixed_only"] = relative(mixed, ref_mixed)

    baseline_at_mu = combine(project(live, values, common, checkt3bc_majorana_indexedllss_MU))
    return {
        "source_checks_passed": checks_passed,
        "maximum_source_residual": maximum,
        "checks": checks,
        "near_degenerate_vs_exact_common_mass": close,
        "four_yukawa_term_counts_from_native_export": encoded_counts,
        "four_yukawa_hard_to_tree_at_split_probe": float(
            np.linalg.norm(split["PL", "hard"]) / np.linalg.norm(split["PL", "tree"])
        ),
        "hard_tensor_split_vs_common_relative_difference_at_same_scale": relative(
            split["PL", "hard"], baseline_at_mu["PL", "hard"]
        ),
        "log_slope_vs_pure_calibrated_archived_RGBeta": derivative_checks,
        "pure_channel_RGBeta_squared_Yukawa_normalization": pure_normalization,
        "indexed_report_sha256": sha(path),
        "archive_sha256": {key: sha(file) for key, file in source.items()},
    }


def checkt3bc_majorana_indexedllss_main():
    parser = argparse.ArgumentParser(description='Numerically check both live indexed Majorana LLSS exports against the common-mass archive.')
    parser.add_argument("run_dir", type=Path, help="Directory with B_-1/indexed_llss.json and C_-1/indexed_llss.json")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    models = {model: audit(args.run_dir / model / "indexed_llss.json", model) for model in MODEL_COUNTS}
    passed = all(row["source_checks_passed"] for row in models.values())
    output = {
        "status": "IndexedSourceChecksPassed" if passed else "IndexedSourceChecksFailed",
        "models": models,
        "probe": {"split_masses_GeV": checkt3bc_majorana_indexedllss_M_SPLIT.tolist(), "common_mass_GeV": checkt3bc_majorana_indexedllss_M_COMMON,
                  "split_comparison_scale_GeV": checkt3bc_majorana_indexedllss_MU, "common_mass_archive_check_scale_GeV": 1.23*checkt3bc_majorana_indexedllss_MU,
                  "Yukawa_seed": 42, "Yukawa_scale": .15, "scalar_mixed_bilinear": 0.},
        "physical_SMEFT_C5_computed": False,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for model, row in models.items():
        slope = row["log_slope_vs_pure_calibrated_archived_RGBeta"]
        print(f"{model}: maximum indexed source residual {row['maximum_source_residual']:.3e}")
        print(f"  Split-mass four-Yukawa hard/tree norm: {100*row['four_yukawa_hard_to_tree_at_split_probe']:.6f}%")
        print(f"  Mixed-only log residual against archived RGBeta, common {slope['common']['mixed_only']:.3e}, "
              f"split {slope['split']['mixed_only']:.3e}")
    print(f"Report: {args.output}")
    raise SystemExit(0 if passed else 1)


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('RunT3BCMajoranaLLSSGaugeYukawaAudit', 'CheckT3BCMajoranaIndexedLLSS')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.fermion.bc_majorana_llss <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'RunT3BCMajoranaLLSSGaugeYukawaAudit':
        runt3bc_majoranallss_gauge_yukawa_audit_main()
    elif check == 'CheckT3BCMajoranaIndexedLLSS':
        checkt3bc_majorana_indexedllss_main()
    return 0



def _v59_entry_RunT3BCMajoranaLLSSQuarticAudit():
    runt3bcmajoranallssquarticaudit__main()


if __name__ == "__main__":
    raise SystemExit(main())

