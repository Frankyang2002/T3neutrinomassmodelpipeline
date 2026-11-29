"""Export and check the baseline four-Yukawa LLSS matching with split fermion masses."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np

from Numerical.parallel_t3.threshold.matching import b0bar
from Numerical.running.All16ConditionalFullWilsonTrial import original_scalar_generators
from Numerical.running.Aminus4EFT1Couplings import su2_generators
from Numerical.running.GeneralT3OrderedTensor import project_ordered_term
from RGE.running.intermediate.GeneralEFT1SevenTermFlow import gauge_ward_residual
from scripts.CheckT3All16LLSSQuartic import bubble_response
from scripts.CheckT3All16SignedBaselinePortal import (
    ALL_MODELS, COUPLING, EPSILON, MASSES, MU_F, MU_S, REPRESENTATIONS, SCALAR_SQUARES,
    TOL, archived_data_dir, insist, original_basis, portal_tensor, read_json, relative, sha,
)
from scripts.CheckT3BCMajoranaIndexedLLSS import combine, parse_term, project, select_rows
from scripts.RunT3BCMajoranaLLSSQuarticAudit import llss

MAJORANA = {"B_-1", "C_-1"}
PARTS = ("tree", "pole", "log", "regular", "hard")
ROOT = Path(__file__).resolve().parents[1]
EXPORTER = ROOT / "scripts/RunT3BCMajoranaIndexedLLSS.wl"


def group_projector(operator, registry, model, source_index):
    """Project the spinor and CG factors in the original unrotated scalar basis."""
    basis = original_basis(model)
    size = basis.total_dimension - 4
    term = {
        "source_index": source_index,
        "operator_template_unit_flavor_inputform": operator,
        "ordered_flavour_matrix_gev_inv": {
            "real": np.ones((3, 3)).tolist(), "imag": np.zeros((3, 3)).tolist(),
        },
    }
    group = np.zeros((2, 2, size, size), complex)
    for row in project_ordered_term(term, registry, model, component_basis=basis)["components"]:
        i, j = (value - 1 for value in row["lepton_su2"])
        a, b = (value - 5 for value in row["scalar_real"])
        insist(min(a, b) >= 0, "Unexpected Higgs leg in LLSS")
        entry = row["ordered_flavour_coefficient_gev_inv"]
        group[i, j, a, b] += complex(entry["real"][0][0], entry["imag"][0][0])
    return group


def registry(rows):
    by_name = {row["Name"]: row for row in rows}
    by_name.setdefault(EPSILON["Name"], EPSILON)
    return list(by_name.values())


def parse_rows(tree, loop, model, cgs, *, indexed):
    insist(bool(tree) and bool(loop), f"{model}: missing tree or four-Yukawa terms")
    return [
        parse_term(row, cgs, model, i, indexed=indexed, tree=is_tree, group_projector=group_projector)
        for is_tree, rows in ((True, tree), (False, loop)) for i, row in enumerate(rows)
    ]


def load_live(path, model):
    record = read_json(path)
    insist(record["status"] == "TwoDistinctNativeMassLabelsExported" and record["model"] == model
           and record["integrated_fields"] == ["F"] and record["active_heavy_fields"] == ["S1", "S2"]
           and record["scalar_mixed_bilinear"] == 0
           and record.get("majorana_fermion", model in MAJORANA) == (model in MAJORANA),
           f"{model}: incompatible indexed export")
    tree = record["tree_llss_inputform"]
    loop = record["one_loop_llss_inputform"]
    four = select_rows(loop, False)
    counts = Counter()
    for row in four:
        mass_labels = {args for _, name, args in COUPLING.findall(row) if name == "MF"}
        insist(mass_labels and "" not in mass_labels, f"{model}: missing heavy mass index")
        counts[str(len(mass_labels))] += 1
    insist(len(tree) == record["tree_llss_count"] and len(loop) == record["one_loop_llss_count"]
           and len(four) == record["four_yukawa_count"] and record["four_yukawa_cases_with_unindexed_mass"] == 0
           and counts == record["four_yukawa_term_counts_by_distinct_MF_indices"] and counts["2"] > 0,
           f"{model}: inconsistent indexed source inventory")
    return parse_rows(tree, four, model, registry(record["CGRegistry"]), indexed=True), dict(counts)


def load_archive(model):
    data = archived_data_dir(model)
    tree_path = data / "eft1_after_F_tree_inputform.txt"
    loop_path = data / "eft1_after_F_one_loop_inputform.txt"
    seed = data / "eft1_after_F_wilson_seed.json"
    terms = parse_rows(llss(tree_path, loop=False), select_rows(llss(loop_path, loop=True), False),
                       model, registry(read_json(seed)["CGRegistry"]), indexed=False)
    return terms, {path.name: sha(path) for path in (tree_path, loop_path, seed)}


def ward_checks(model, split):
    scalars = original_scalar_generators(model)
    fermions = {
        "SU2": tuple(np.kron(np.eye(3), t) for t in su2_generators(2)),
        "U1": (-0.5 * np.eye(6),),
    }
    pairs = [(t, theta[4:, 4:]) for group in fermions
             for t, theta in zip(fermions[group], scalars[group])]
    return {part: max(gauge_ward_residual(split["PL", part], *pair) for pair in pairs) for part in PARTS}


def audit(path, model):
    live, counts = load_live(path, model)
    archive, archive_sha = load_archive(model)
    rng = np.random.default_rng(42)
    values = {name: 0.15 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))) for name in ("y1", "y2")}
    common = np.full_like(MASSES, MU_F)
    mu_control = 1.23 * MU_F
    old = combine(project(archive, values, common, mu_control))
    new = combine(project(live, values, common, mu_control))
    split = combine(project(live, values, MASSES, MU_F))
    log_unit = project(live, values, MASSES, MU_F, unit_log=True)
    log_step = 0.37
    varied = combine(project(live, values, MASSES, MU_F * np.exp(log_step / 2)))

    permutation = [2, 0, 1]
    if model in MAJORANA:
        signs = np.array([1, -1, -1])
        heavy_factors = {"y1": signs, "y2": signs}
    else:
        phase = np.exp(1j * np.array([0.39, -0.65, 1.28]))
        heavy_factors = {"y1": phase, "y2": phase.conj()}
    rebase_values = {name: value[:, permutation] * heavy_factors[name] for name, value in values.items()}
    rebased = combine(project(live, rebase_values, MASSES[permutation], MU_F))

    u = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))[0]
    weak_rotation = np.kron(u.conj(), np.eye(2))
    rotated = combine(project(live, {name: u @ value for name, value in values.items()}, MASSES, MU_F))
    near = combine(project(live, values, common * (1 + np.array([-1e-8, 0, 1e-8])), mu_control))
    checks = {
        "indexed_common_mass_vs_archive": {part: relative(new["PL", part], old["PL", part]) for part in PARTS},
        "PL_PR_conjugation": {part: relative(split["PL", part], split["PR", part].conj()) for part in PARTS},
        "heavy_basis_invariance": {part: relative(split["PL", part], rebased["PL", part]) for part in PARTS},
        "lepton_unitary_covariance": {
            part: relative(np.einsum("ik,jl,klab->ijab", weak_rotation, weak_rotation, split["PL", part]),
                           rotated["PL", part]) for part in PARTS
        },
        "Ward_identity": ward_checks(model, split),
        "matching_log": {
            "unit_log_vs_pole": relative(log_unit["PL", "log"], split["PL", "pole"]),
            "scale_variation_vs_pole": relative(varied["PL", "hard"] - split["PL", "hard"],
                                                log_step * split["PL", "pole"]),
        },
    }
    maximum = max(value for block in checks.values() for value in block.values())
    continuity = {part: relative(near["PL", part], new["PL", part]) for part in PARTS}
    insist(maximum < TOL and max(continuity.values()) < 1e-6, f"{model}: matching checks failed {checks}")

    d1, d2, _ = REPRESENTATIONS[model[0]]
    potential = read_json(archived_data_dir(model) / "eft1_after_F_scalar_quartic_seed.json")
    portal = portal_tensor(potential, d1, d2)[:4, :4, 4:, 4:]
    scalar_m2 = np.repeat(SCALAR_SQUARES, (2 * d1, 2 * d2))
    b = np.array([[b0bar(a, c, MU_S) for c in scalar_m2] for a in scalar_m2])
    hard = split["PL", "hard"]
    response = bubble_response(portal, hard, b)
    return {
        "status": "Passed",
        "maximum_matching_check_residual": maximum,
        "residuals": checks,
        "near_degenerate_vs_exact_common_mass": continuity,
        "four_yukawa_terms_by_distinct_mass_labels": counts,
        "split_hard_LLSS_over_tree": float(np.linalg.norm(hard) / np.linalg.norm(split["PL", "tree"])),
        "common_vs_split_hard_LLSS_at_same_scale": relative(hard, combine(project(live, values, common, MU_F))["PL", "hard"]),
        "four_yukawa_C5_scalar_bubble_response_GeVinv": response["C5_scalar_bubble_response_GeVinv_per_unit_coupling"],
        "four_yukawa_C5_scalar_bubble_response_zero_at_roundoff": response["C5_scalar_bubble_response_zero_at_roundoff"],
        "source_sha256": {**archive_sha, "indexed_llss.json": sha(path)},
    }


def materialize(model, directory, reuse_dirs, executable, *, check_only):
    for root in (directory, *reuse_dirs):
        report = root / model / "indexed_llss.json"
        if report.is_file():
            return report
    if check_only:
        raise FileNotFoundError(f"No indexed source found for {model}")
    model_dir = directory / model
    model_dir.mkdir(exist_ok=True)
    log = model_dir / "native.log"
    # Retain the compact indexed JSON and log while keeping matching scratch outputs temporary.
    with tempfile.TemporaryDirectory(prefix="t3-indexed-llss-") as temp, log.open("wb") as stream:
        result = subprocess.run([executable, "-file", str(EXPORTER), model, temp],
                                cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT, check=False)
        native = Path(temp) / "indexed_llss.json"
        if result.returncode != 0 or not native.is_file():
            reason = read_json(native).get("reason") if native.is_file() else None
            raise RuntimeError(f"Wolfram export exit {result.returncode}. {reason or 'See ' + str(log)}")
        report = model_dir / "indexed_llss.json"
        temporary = report.with_suffix(".tmp")
        shutil.copyfile(native, temporary)
        temporary.replace(report)
        return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--reuse-run-dir", type=Path, action="append", default=[])
    parser.add_argument("--model", choices=ALL_MODELS, action="append")
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--wolframscript", default="wolframscript")
    args = parser.parse_args()
    directory = args.run_dir.resolve()
    directory.mkdir(parents=True, exist_ok=True)
    models = tuple(dict.fromkeys(args.model or ALL_MODELS))
    summary = directory / "summary.json"
    rows = {}
    for index, model in enumerate(models, 1):
        print(f"[{index}/{len(models)}] {model}", flush=True)
        try:
            report = materialize(model, directory, args.reuse_run_dir, args.wolframscript,
                                 check_only=args.check_only)
            rows[model] = audit(report, model)
            print(f"  PASSED, max residual {rows[model]['maximum_matching_check_residual']:.3e}", flush=True)
        except Exception as error:
            rows[model] = {"status": "Failed", "reason": str(error)}
            print(f"  FAILED: {error}", flush=True)
        passed = sum(row["status"] == "Passed" for row in rows.values())
        payload = {
            "requested": len(models), "passed": passed, "failed": len(rows) - passed, "pending": len(models) - index,
            "scope": "Original scalar basis and baseline y1/y2. B(-1) and C(-1) are Majorana. "
                     "These are source and fixed-order LLSS checks. The scalar bubble response inserts the "
                     "one-loop LLSS boundary into a one-loop diagram. Full EFT1 Wilson running is separate.",
            "mu_F_GeV": MU_F, "mu_S_GeV": MU_S, "split_fermion_masses_GeV": MASSES.tolist(),
            "scalar_masses_GeV": np.sqrt(SCALAR_SQUARES).tolist(), "models": rows,
        }
        temporary = summary.with_suffix(".tmp")
        temporary.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        temporary.replace(summary)
    print(f"Report: {summary}")
    return 0 if passed == len(models) else 1


if __name__ == "__main__":
    raise SystemExit(main())
