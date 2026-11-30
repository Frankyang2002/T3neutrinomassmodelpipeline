"""Numerically check both live indexed Majorana LLSS exports against the common-mass archive."""

from __future__ import annotations

import argparse
import ast
from collections import Counter
from dataclasses import dataclass
import json
import math
from pathlib import Path
import re

import numpy as np

from Numerical.running.GeneralT3OrderedTensor import _closing
from RGE.running.intermediate.GeneralEFT1SevenTermFlow import gauge_ward_residual
from scripts.RunT3BCMajoranaLLSSGaugeYukawaAudit import (
    CHIRAL, GAUGES, M_COMMON, M_SPLIT, MU, gauge_pairs, tree_derivative, uv_betas,
)
from scripts.RunT3BCMajoranaLLSSQuarticAudit import (
    COUPLING, EPSILON, HBAR, INDEX, MODEL_COUNTS, ROOT, TOL, YUKAWAS,
    flavour_rows, insist, llss, read_json, relative, sha, symmetrize, unit_operator,
)
from scripts.RunT3D2NativeLLSSAudit import arithmetic, native_lf111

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
    markers = [name for name, marker in CHIRAL.items() if marker in row]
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
    for chirality in CHIRAL:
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
    common = np.full(3, M_COMMON)
    # Use a shifted scale so a broken or dropped log is visible in the common-mass check.
    mu = 1.23 * MU
    old = combine(project(archive, values, common, mu))
    new = combine(project(live, values, common, mu))
    split = combine(project(live, values, M_SPLIT, MU))
    unit = project(live, values, M_SPLIT, MU, unit_log=True)
    dt = .37
    shifted = combine(project(live, values, M_SPLIT, MU * np.exp(dt / 2)))
    permutation = [2, 0, 1]
    signs = np.array([-1., 1., -1.])
    rebased = combine(project(live, {key: v[:, permutation] * signs for key, v in values.items()},
                              M_SPLIT[permutation], MU))
    U = np.linalg.qr(rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)))[0]
    K = np.kron(U.conj(), np.eye(2))
    rotated = combine(project(live, {key: U @ v for key, v in values.items()}, M_SPLIT, MU))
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
                      for name in GAUGES for t, theta in gauge_pairs(name)) for part in components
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
                if CHIRAL["PL"] in row]
    derivative_checks = {}
    for tag, masses in (("common", common), ("split", M_SPLIT)):
        slopes = {}
        references = {}
        for active in ("y1", "y2", "both"):
            probe = {key: val if active in (key, "both") else np.zeros_like(val) for key, val in values.items()}
            slopes[active] = 2 * project(live, probe, masses, MU, unit_log=True)["PL", "log"] / HBAR
            references[active] = -pure_normalization * tree_derivative(
                tree_ops, probe, masses, uv_betas(uv, probe, masses)
            )
        mixed, ref_mixed = (bank["both"] - bank["y1"] - bank["y2"] for bank in (slopes, references))
        derivative_checks[tag] = {active: relative(slopes[active], references[active]) for active in slopes}
        derivative_checks[tag]["mixed_only"] = relative(mixed, ref_mixed)

    baseline_at_mu = combine(project(live, values, common, MU))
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path, help="Directory with B_-1/indexed_llss.json and C_-1/indexed_llss.json")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    models = {model: audit(args.run_dir / model / "indexed_llss.json", model) for model in MODEL_COUNTS}
    passed = all(row["source_checks_passed"] for row in models.values())
    output = {
        "status": "IndexedSourceChecksPassed" if passed else "IndexedSourceChecksFailed",
        "models": models,
        "probe": {"split_masses_GeV": M_SPLIT.tolist(), "common_mass_GeV": M_COMMON,
                  "split_comparison_scale_GeV": MU, "common_mass_archive_check_scale_GeV": 1.23*MU,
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


if __name__ == "__main__":
    main()
