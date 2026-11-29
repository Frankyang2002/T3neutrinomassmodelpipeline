"""Audit the archived B(-1)/C(-1) gauge and four-Yukawa LLSS thresholds."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from Numerical.core.RGBetaEvaluator import evaluate_inputform_expression
from Numerical.running.Aminus4EFT1Couplings import real_scalar_generator, su2_generators
from RGE.running.intermediate.GeneralEFT1SevenTermFlow import gauge_ward_residual
from RGE.running.intermediate.GeneralEFT1SixTermReferenceCandidate import Couplings, six_term_beta_total
from scripts.RunT3BCMajoranaLLSSQuarticAudit import (
    COUPLING, EPSILON, HBAR, INDEX, MODEL_COUNTS, QUARTICS, ROOT, TOL, YUKAWAS,
    evaluate, flavour_rows, insist, llss, read_json, relative, select_part, sha,
    stripped, symmetrize, unit_operator,
)

GAUGES = {"gL": "g2", "gY": "gY"}
PARTS = ("constant", "pole", "log")
CHIRAL = {"PL": "Proj[-1]", "PR": "Proj[1]"}
M_COMMON = 1.0e5
MU = 1.0e5
M_SPLIT = np.array([1.01e5, 1.12e5, 1.30e5])


def gauge_pairs(source_name):
    if source_name == "gL":
        return tuple(
            (np.kron(np.eye(3), t), np.kron(np.eye(2), real_scalar_generator(t)))
            for t in su2_generators(2)
        )
    t = -0.5 * np.eye(6)
    theta = real_scalar_generator(np.diag([-0.5, -0.5, 0.5, 0.5]))
    return ((t, theta),)


def uv_betas(uv, values, masses, gauge=None):
    environment = {**values, "ye": np.zeros((3, 3)), "MF": np.diag(masses), "g2": 0., "gY": 0.}
    if gauge is not None:
        environment[gauge] = 1.
    return {key: evaluate_inputform_expression(uv["report_betas"][key], environment)
            for key in ("y1", "y2", "MF")}


def tree_derivative(ops, values, masses, betas):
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
        for chirality, marker in CHIRAL.items()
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
    masses = M_SPLIT
    tree = evaluate(tree_ops, values, masses, ones)
    constant, pole, log = (evaluate(ops[part], values, masses, ones) for part in PARTS)
    pairs = gauge_pairs(name)
    beta = six_term_beta_total(tree, Couplings(np.zeros((6, 6, 8)), np.zeros((8,)*4), ((1., pairs),)))
    all_beta, gaugeless = uv_betas(uv, values, masses, GAUGES[name]), uv_betas(uv, values, masses)
    pure_gauge = {key: all_beta[key] - gaugeless[key] for key in all_beta}
    uv_tree_beta = tree_derivative(tree_ops, values, masses, pure_gauge)
    log_weights = 2 * np.log(MU / masses)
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
    mass = np.full(3, M_COMMON)
    native, reference = {}, {}
    for active in ("y1", "y2", "both"):
        probe = {key: value if active in (key, "both") else np.zeros_like(value)
                 for key, value in values.items()}
        native[active] = 2 * evaluate_yukawa(pole_ops, probe, M_COMMON)
        # The EFT has no BSM fermion Yukawas. At this order their pure
        # four-Yukawa source must cancel the derivative of the UV tree tensor.
        uv_prime = tree_derivative(tree_ops, probe, mass, uv_betas(uv, probe, mass))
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
        pl = evaluate_yukawa(ops["PL"][part], values, M_COMMON)
        pr = evaluate_yukawa(ops["PR"][part], values, M_COMMON)
        rotate_l = evaluate_yukawa(ops["PL"][part], from_lepton_rotation, M_COMMON)
        rotate_f = evaluate_yukawa(ops["PL"][part], from_majorana_rotation, M_COMMON)
        checks[part] = {
            "PL_PR_conjugation": relative(pl, pr.conj()),
            "lepton_unitary_covariance": relative(rotate_l, np.einsum("ik,jl,klab->ijab", K, K, pl)),
            "degenerate_majorana_orthogonal_invariance": relative(rotate_f, pl),
            "maximum_gauge_Ward_residual": max(
                gauge_ward_residual(pl, t, theta) for name in GAUGES for t, theta in gauge_pairs(name)
            ),
        }
        insist(max(checks[part].values()) < TOL, f"{model}/{part}: {checks[part]}")
        tensors[part] = pl
    pole_log = relative(tensors["log"], tensors["pole"])
    insist(pole_log < TOL, f"{model}: four-Yukawa pole/log projection differs")
    tree = evaluate(tree_ops, values, np.full(3, M_COMMON), np.ones(3))
    hard = tensors["constant"] + 2 * np.log(MU / M_COMMON) * tensors["log"]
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
    tree_ops = [flavour_rows(row, registry, model, i) for i, row in enumerate(tree) if CHIRAL["PL"] in row]
    rng = np.random.default_rng(42)
    values = {name: .15 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
              for name in ("y1", "y2")}
    classified = {key: [] for key in (*GAUGES, "quartic", "four_yukawa")}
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
            insist(n_yukawa == 2 and factors[key] == 1 and key in {*QUARTICS, *GAUGES},
                   f"{model}: unexpected LLSS loop channel {key}")
            key = "quartic" if key in QUARTICS else key
        classified[key].append(row)
    gauge = {name: gauge_audit(name, classified[name], tree_ops, registry, model, values, uv) for name in GAUGES}
    yukawa = yukawa_audit(classified["four_yukawa"], tree_ops, registry, model, values, rng, uv)
    return {
        "native_LLSS_term_inventory_both_chiralities": {key: len(rows) for key, rows in classified.items()},
        "gauge": gauge, "four_yukawa": yukawa,
        "source_sha256": {name: sha(path) for name, path in source.items()},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    models = {model: audit_model(model) for model in MODEL_COUNTS}
    report = {
        "status": "MajoranaLLSSGaugeAndDegenerateFourYukawaSourceAuditPassed",
        "models": models,
        "probe": {"matching_scale_GeV": MU, "gauge_heavy_masses_GeV": M_SPLIT.tolist(),
                  "four_yukawa_common_mass_GeV": M_COMMON, "Yukawa_seed": 42, "Yukawa_scale": .15},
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


if __name__ == "__main__":
    main()
