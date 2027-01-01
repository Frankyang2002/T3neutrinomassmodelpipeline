"""All-16 source-backed *first* threshold: integrate F, retain scalar EFT1.

For 14 models, invoke the existing universal RunSequentialT3Matching / tree
Wilson seed exporter through Lagrangian/matching/Thresholds.wl (fermion mode). For mixed
B_-1/C_-1, use the repository's separately validated scalar eigen-doublet
Matchete tree matching. No inferred SU(2) Wilson tensors are used.

The output is a genuine symbolic tree-level F-threshold matching artifact,
NOT a numerically evolved EFT1 Wilson coefficient and NOT final physical C5.

  python -X utf8 -m validation.matching.fermion.RunT3GeneralFThresholdBatch --all --preflight
  python -X utf8 -m validation.matching.fermion.RunT3GeneralFThresholdBatch --all
  python -X utf8 -m validation.matching.fermion.RunT3GeneralFThresholdBatch --models A_-4,B_-1
"""
from __future__ import annotations
import sys as _v59_sys

# Direct command-line invocation and python -m resolve the same package root.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
from common.MatchingSource import matching_source_digest, matching_source_files


from Lagrangian.matching.Runner import native_threshold_command, native_scalar_basis
from common.T3Model import neutral_t3_class_points

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import traceback

ROOT = Path(__file__).resolve().parents[3]
NATIVE = ROOT / "Lagrangian" / "matching" / "Thresholds.wl"
MATCHING = ROOT / "Lagrangian" / "matching" / "RunMatching.wl"
DEFAULT_OUT = Path("output/general_observable/fermion_first_all16_v1")
MODELS = tuple(f"{c}_{a:+d}" for c, a in neutral_t3_class_points(range(-4, 3)))
MIXED = frozenset(m for m in MODELS if native_scalar_basis(m) == "mixed-complex")
SELF = frozenset(m for m in MODELS if native_scalar_basis(m) == "self-bilinear")
FORMAT = "t3-general-first-fermion-threshold-source-matched-v1"


def tag(model: str) -> str:
    if model not in MODELS:
        raise ValueError(f"Unknown T3 model {model!r}")
    return model.replace("+", "p").replace("-", "m")


def read_json(path: Path) -> dict:
    value = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(value, dict):
        raise ValueError(f"Expected JSON object: {path}")
    return value


def save_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def sha(path: Path) -> str:
    if path.suffix.lower() == ".wl":
        return matching_source_digest(path)
    return sha256(path.read_bytes()).hexdigest()


def verify_native_tree(folder: Path, model: str, loop_order: int) -> dict:
    """Fail-closed on Matchete's exported *operator* and CG data."""
    certificate = folder / "native_status.json"
    report = read_json(certificate)
    expected = {
        "model": model, "status": "FThresholdTreeWilsonExported",
        "loop_order": loop_order, "integrated_fields": ["F"],
        "light_bsm_fields": ["S1", "S2"], "heavy_flavour_count": 3,
        "operator_basis_is_full_general_requested": True,
        "full_sequential_eft1_computed": False,
        "physical_c5_certified": False,
        "hard_one_loop_MSbar_certified": False,
        "eft1_wilson_anomalous_dimensions_implemented": False,
        "scalar_threshold_matching_implemented": False,
    }
    for k, value in expected.items():
        if report.get(k) != value or type(report.get(k)) is not type(value):
            raise ValueError(f"{model}: native certificate mismatch: {k}")
    files = list((folder / "data").glob("*wilson_seed.json"))
    if len(files) != 1 or files[0].name != report.get("wilson_seed_file"):
        raise ValueError(f"{model}: expected exactly one matching Wilson seed")
    seed = read_json(files[0])
    if seed.get("IntegratedFields") != ["F"] or seed.get("ActiveHeavyFields") != ["S1", "S2"]:
        raise ValueError(f"{model}: wrong threshold/heavy/light field inventory")
    terms = seed.get("TreeWilsonTerms")
    n = seed.get("TreeWilsonTermCount")
    if (not isinstance(n, int) or isinstance(n, bool) or n <= 0 or
            not isinstance(terms, list) or len(terms) != n or
            report.get("tree_wilson_term_count") != n):
        raise ValueError(f"{model}: missing or inconsistent tree Wilson operator terms")
    for term in terms:
        if not isinstance(term, dict) or "Field[NewFermion" in term.get("TermInputForm", ""):
            raise ValueError(f"{model}: invalid tree Wilson term containing integrated F")
        if not isinstance(term.get("TermInputForm"), str) or not term["TermInputForm"]:
            raise ValueError(f"{model}: missing exact Wilson operator expression")
    if model in SELF:
        basis = report.get("self_bilinear_mass_basis")
        if not isinstance(basis, dict):
            raise ValueError(f"{model}: missing self-bilinear mass-basis certificate")
        species = 2 if model.endswith("-2") else 1
        required = {
            "mass_basis_kind": "RealSelfBilinearSplitLightFields",
            "split_species": species,
            "scalar_mass_components_remain_light": True,
            "real_bilinear_mass_basis_candidate": True,
            "complex_self_bilinear_phase_supported": False,
            "holomorphic_bilinear_absorbed_into_split_free_masses": True,
            "field_basis_normalization_physically_certified": False,
        }
        for key, expected in required.items():
            if basis.get(key) != expected or type(basis.get(key)) is not type(expected):
                raise ValueError(f"{model}: invalid mass-basis certificate: {key}")
        if seed.get("SelfBilinearMassBasis") != basis or seed.get("WilsonSeedSource") != (
                "MatcheteFThresholdTreeReclassifiedForSplitLightScalarFields"):
            raise ValueError(f"{model}: split-field Wilson seed provenance mismatch")
        split_prefix = f"Field[T3Scalar{species}"
        old_prefix = f"Field[NewScalar{species}"
        if not any(split_prefix in item["TermInputForm"] for item in terms):
            raise ValueError(f"{model}: split-scalar fields absent from Wilson operators")
        if any(old_prefix in item["TermInputForm"] for item in terms):
            raise ValueError(f"{model}: unrotated original scalar found in Wilson operators")
        if not (folder / "self_mass_basis.json").is_file() or read_json(
                folder / "self_mass_basis.json") != basis:
            raise ValueError(f"{model}: missing independent mass-basis metadata")
    cg = seed.get("CGRegistry")
    if not isinstance(cg, (list, dict)):
        raise ValueError(f"{model}: missing CG tensor registry")
    return {
        "status": "FermionThresholdTreeWilsonExported",
        "tree_wilson_term_count": n,
        "wilson_seed": str(files[0]),
        "cg_registry_entries": len(cg),
        "raw_one_loop_F_matching_included": loop_order == 1,
        "mass_basis": "real-self-bilinear-split-light-scalar" if model in SELF
                      else "original-scalar-basis",
        "complex_self_bilinear_phase_supported": False if model in SELF else None,
        "fermion_first_matching_scheme_certified": False,
        "eft1_wilson_running_performed": False,
        "scalar_threshold_matching_performed": False,
    }


def _run_general(model: str, folder: Path, args: argparse.Namespace) -> dict:
    folder.mkdir(parents=True, exist_ok=True)
    cmd = native_threshold_command(ROOT, model, "fermion",
        [folder, model, str(args.loop_order)], executable=args.wolframscript,
        loop_order=args.loop_order, driver=NATIVE)
    env = dict(os.environ)
    for key in ("T3_EXPERIMENTAL_GENERAL_FERMIONS",
                "T3_EXPERIMENTAL_GENERAL_QUARTICS",
                "T3_EXPERIMENTAL_GENERAL_QUADRATICS",
                "T3_EXPERIMENTAL_FLAVOR_MASSES"):
        env[key] = "1"
    try:
        completed = subprocess.run(cmd, cwd=ROOT, env=env, capture_output=True,
                                   text=True, timeout=args.timeout_sec, check=False)
    except subprocess.TimeoutExpired as error:
        raise TimeoutError(f"{model}: Wolfram timed out after {args.timeout_sec}s") from error
    (folder / "native.log").write_text(
        "command: " + " ".join(cmd) + "\nexit: " + str(completed.returncode) +
        "\nstdout:\n" + completed.stdout + "\nstderr:\n" + completed.stderr,
        encoding="utf-8")
    if completed.returncode:
        native = folder / "native_status.json"
        detail = read_json(native) if native.is_file() else {}
        raise RuntimeError(f"{model}: Matchete F-threshold failed exit={completed.returncode}; "
                           f"{detail.get('error', '')}; see {folder / 'native.log'}; "
                           f"tail={(completed.stdout + completed.stderr)[-650:]}")
    return verify_native_tree(folder, model, args.loop_order)


def _run_mixed(model: str, folder: Path, args: argparse.Namespace) -> dict:
    # The only allowed source for this mass basis is the existing checked
    # experimental Matchete driver. It does NOT use the unrelated one-scale C5.
    from validation.matching.fermion import MixedFermionThreshold as tree
    folder.mkdir(parents=True, exist_ok=True)
    t = tree.run_model(model, which="final", outdir=folder / "tree",
                       wolframscript=args.wolframscript, timeout_sec=args.timeout_sec)
    if t.get("status") != tree.STATUS or t.get("physical_C5_computed") is not False:
        raise ValueError(f"{model}: wrong existing mass-eigenstate tree certificate")
    report = {
        "status": "FermionThresholdMixedMassTreeLLSSExported",
        "tree_wilson_term_count": t["llss_term_count"],
        "llss_operator_file": t["llss_file"],
        "matched_eft_file": t["matched_eft_file"],
        "mass_basis": "validated experimental mixed-doublet X,Y",
        "mass_basis_input_provenance": "existing experimental B/C mass-basis files; NOT automatically reconstructed from the current all16 numerical trajectory",
        "raw_one_loop_F_matching_included": False,
        "fermion_first_matching_scheme_certified": False,
        "eft1_wilson_running_performed": False,
        "scalar_threshold_matching_performed": False,
    }
    if args.loop_order == 1:
        x = tree.run_one_loop(model, which="final", tree_dir=folder / "tree",
                               outdir=folder / "one_loop",
                               wolframscript=args.wolframscript,
                               timeout_sec=args.timeout_sec)
        if x.get("status") != tree.LOOP_STATUS or x.get("physical_C5_computed") is not False:
            raise ValueError(f"{model}: wrong existing raw one-loop certificate")
        report["raw_one_loop_F_matching_included"] = True
        report["raw_one_loop_hard_candidate_terms"] = x["raw_hard_llhh_candidate_terms"]
    return report


def select_models(args: argparse.Namespace) -> tuple[str, ...]:
    if args.all:
        return MODELS
    if args.model:
        return (args.model,)
    chosen = [m.strip() for m in args.models.split(",")]
    if not chosen or any(m not in MODELS for m in chosen) or len(chosen) != len(set(chosen)):
        raise ValueError("--models requires distinct comma-separated identifiers from the 16-model catalogue")
    return tuple(chosen)


def run(args: argparse.Namespace) -> dict:
    selected = select_models(args)
    sources = [NATIVE, MATCHING, NATIVE.with_name("MassBasis.wl"),
               ROOT / "Lagrangian/model/LagrangianBuilder.wl",
               ROOT / "Lagrangian/model/T3ModelCatalog.wl",
               ROOT / "Lagrangian/model/T3Fields.wl",
               ROOT / "Lagrangian/model/SU2Invariants.wl",
               ROOT / "Lagrangian/interactions/ScalarPotential.wl",
               ROOT / "Lagrangian/interactions/T3Topology.wl"]
    missing = [str(path) for path in sources if not path.is_file()]
    if missing:
        raise FileNotFoundError("Missing required source file(s): " + ", ".join(missing))
    fingerprints = {str(s.relative_to(ROOT)): sha(s) for s in sources}
    root = args.output_root.resolve()
    if not args.preflight:
        root.mkdir(parents=True, exist_ok=True)
    entries = []
    for i, model in enumerate(selected, 1):
        dest = root / tag(model)
        if args.preflight:
            source_type = "existing_mixed_mass_eigenstate_matchete" if model in MIXED else "general_f_only_matchete"
            row = {"model": model, "status": "Preflight", "source_type": source_type,
                   "expected_output": str(dest)}
            if model in MIXED:
                for required in (
                    ROOT / "output/general_t3_mass_eigen_matchete" / (tag(model) + "_final_matchete.json"),
                    ROOT / "output/general_t3_mass_basis" / (tag(model) + "_final_mass_basis.json")):
                    if not required.is_file():
                        row.setdefault("missing_mixed_prerequisites", []).append(str(required))
                if row.get("missing_mixed_prerequisites"):
                    row["status"] = "PreflightMissingExistingMixedMassBasis"
        else:
            print(f"[{i}/{len(selected)}] {model}: F-first Matchete tree (loop={args.loop_order})", flush=True)
            try:
                if model not in MIXED and args.reuse and (dest / "native_status.json").is_file():
                    previous = read_json(dest / "status.json")
                    if previous.get("source_sha256") != fingerprints:
                        raise ValueError("Cannot reuse F-threshold export: native source hashes changed")
                    evidence = verify_native_tree(dest, model, args.loop_order)
                    evidence["cache"] = "ReusedSourceHashVerified"
                elif model in MIXED:
                    evidence = _run_mixed(model, dest, args)
                else:
                    evidence = _run_general(model, dest, args)
                row = {"model": model, **evidence, "source_sha256": fingerprints}
                print(f"  {row['status']}; LLSS/Wilson terms={row['tree_wilson_term_count']}", flush=True)
            except (Exception,) as error:
                row = {"model": model, "status": "Blocked", "error": f"{type(error).__name__}: {error}",
                       "traceback": traceback.format_exc(limit=7)}
                print("  BLOCKED: " + row["error"], file=sys.stderr, flush=True)
            save_json(dest / "status.json", row)
        entries.append(row)
        if not args.preflight:
            save_json(root / "summary.json", {
                "format": FORMAT, "status": "CompletedWithExplicitPerModelFailures",
                "loop_order": args.loop_order,
                "source_sha256": fingerprints,
                "model_count": len(selected),
                "tree_success_count": sum(x["status"].startswith("FermionThreshold") for x in entries),
                "full_sequential_wilson_matching_performed": False,
                "eft1_dim5_anomalous_dimension_running_performed": False,
                "scalar_threshold_renormalized_matching_performed": False,
                "matchete_rgbeta_physical_dictionary_certified": False,
                "physical_c5_prediction_certified": False,
                "models": entries,
            })
    return {"models": entries, "output_root": str(root),
            "successes": sum(x["status"].startswith("FermionThreshold") for x in entries),
            "count": len(selected)}


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    choices = p.add_mutually_exclusive_group(required=True)
    choices.add_argument("--all", action="store_true")
    choices.add_argument("--model", choices=MODELS)
    choices.add_argument("--models", type=str)
    p.add_argument("--loop-order", type=int, default=0, choices=(0, 1),
                   help="0: exact tree Wilson; 1: additionally export RAW one-loop hard correction")
    p.add_argument("--preflight", action="store_true", help="Check sources without Matchete calculation")
    p.add_argument("--reuse", action="store_true", help="Reuse previously verified native exports only when source hashes match")
    p.add_argument("--wolframscript", default="wolframscript")
    p.add_argument("--timeout-sec", type=int, default=7200)
    p.add_argument("--output-root", type=Path, default=DEFAULT_OUT)
    return p


def main(argv: list[str] | None = None) -> int:
    args = parser().parse_args(argv)
    if args.timeout_sec <= 0:
        raise SystemExit("--timeout-sec must be positive")
    if not args.preflight and not shutil.which(args.wolframscript) and not Path(args.wolframscript).is_file():
        raise SystemExit("wolframscript not found")
    report = run(args)
    print(f"F-first tree: {report['successes']}/{report['count']}; "
          "EFT1 Wilson RGEs / scalar matching: NOT performed", flush=True)
    return 0 if args.preflight or report["successes"] == report["count"] else 2




# RunT3All16IndexedLLSS independent reference
runt3all16indexedllss__doc = 'Export and check four-Yukawa LLSS matching with split fermion masses.'



import argparse
from collections import Counter
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np

from Numerical.matching.ScalarMatching import b0bar
from validation.rge.background.ScalarTensorReference import original_scalar_generators
from validation.rge.wilson.basis import spin_generators as su2_generators
from Numerical.interfaces.OperatorBasis import project_ordered_term
from Numerical.running.Wilson import gauge_ward_residual
from validation.matching.fermion.CheckT3All16LLSSQuartic import bubble_response
from validation.matching.fixed_order_references import ALL_MODELS
from validation.matching.fixed_order_references import COUPLING
from validation.matching.fixed_order_references import EPSILON
from validation.matching.fixed_order_references import MASSES
from validation.matching.fixed_order_references import MU_F
from validation.matching.fixed_order_references import MU_S
from validation.matching.fixed_order_references import REPRESENTATIONS
from validation.matching.fixed_order_references import SCALAR_SQUARES
from validation.matching.fixed_order_references import TOL
from validation.matching.fixed_order_references import archived_data_dir
from validation.matching.fixed_order_references import insist
from validation.matching.fixed_order_references import original_basis
from validation.matching.fixed_order_references import portal_tensor
from validation.matching.fixed_order_references import read_json as runt3all16indexedllss__read_json
from validation.matching.fixed_order_references import relative
from validation.matching.fixed_order_references import sha as runt3all16indexedllss__sha
from validation.matching.fermion.bc_majorana_llss import combine, parse_term, project, select_rows
from validation.matching.fermion.bc_majorana_llss import llss

MAJORANA = {"B_-1", "C_-1"}
GENERAL_YUKAWA_MODELS = ("A_-2", "A_+0", "D_-2", "D_+0", "E_-2", "E_+0")
PARTS = ("tree", "pole", "log", "regular", "hard")
ROOT = Path(__file__).resolve().parents[3]
EXPORTER = ROOT / "validation/native/matchete/RunT3IndexedLLSS.wl"


def group_projector(operator, registry, model, source_index, *, component_basis=None):
    """Project the spinor and CG factors in the specified real scalar basis."""
    basis = original_basis(model) if component_basis is None else component_basis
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


def parse_rows(tree, loop, model, cgs, *, indexed, yukawa_names=frozenset(("y1", "y2"))):
    insist(bool(tree) and bool(loop), f"{model}: missing tree or four-Yukawa terms")
    return [
        parse_term(row, cgs, model, i, indexed=indexed, tree=is_tree, group_projector=group_projector,
                   yukawa_names=yukawa_names)
        for is_tree, rows in ((True, tree), (False, loop)) for i, row in enumerate(rows)
    ]


def load_live(path, model, *, extra_yukawa=None):
    record = runt3all16indexedllss__read_json(path)
    insist(record["status"] == "TwoDistinctNativeMassLabelsExported" and record["model"] == model
           and record["integrated_fields"] == ["F"] and record["active_heavy_fields"] == ["S1", "S2"]
           and record["scalar_mixed_bilinear"] == 0
           and record.get("conjugate_yukawa") == extra_yukawa
           and record.get("majorana_fermion", model in MAJORANA) == (model in MAJORANA),
           f"{model}: incompatible indexed export")
    tree = record["tree_llss_inputform"]
    loop = record["one_loop_llss_inputform"]
    yukawa_names = frozenset(("y1", "y2") if extra_yukawa is None else ("y1", "y2", extra_yukawa))
    four = [row for row in loop if sum(name in yukawa_names for _, name, _ in COUPLING.findall(row)) == 4]
    counts = Counter()
    mixed_count = 0
    for row in four:
        factors = COUPLING.findall(row)
        mass_labels = {args for _, name, args in factors if name == "MF"}
        insist(mass_labels and "" not in mass_labels, f"{model}: missing heavy mass index")
        counts[str(len(mass_labels))] += 1
        if extra_yukawa is not None:
            mixed_count += {extra_yukawa, extra_yukawa.removesuffix("Conj")} <= {name for _, name, _ in factors}
    insist(len(tree) == record["tree_llss_count"] and len(loop) == record["one_loop_llss_count"]
           and len(four) == record["four_yukawa_count"] and record["four_yukawa_cases_with_unindexed_mass"] == 0
           and counts == record["four_yukawa_term_counts_by_distinct_MF_indices"] and counts["2"] > 0,
           f"{model}: inconsistent indexed source inventory")
    if extra_yukawa is not None:
        insist(mixed_count > 0, f"{model}: missing mixed ordinary/conjugate four-Yukawa operators")
    return parse_rows(tree, four, model, registry(record["CGRegistry"]), indexed=True,
                      yukawa_names=yukawa_names), dict(counts)


def load_archive(model):
    data = archived_data_dir(model)
    tree_path = data / "eft1_after_F_tree_inputform.txt"
    loop_path = data / "eft1_after_F_one_loop_inputform.txt"
    seed = data / "eft1_after_F_wilson_seed.json"
    terms = parse_rows(llss(tree_path, loop=False), select_rows(llss(loop_path, loop=True), False),
                       model, registry(runt3all16indexedllss__read_json(seed)["CGRegistry"]), indexed=False)
    return terms, {path.name: runt3all16indexedllss__sha(path) for path in (tree_path, loop_path, seed)}


def ward_checks(model, split, *, components=PARTS):
    scalars = original_scalar_generators(model)
    fermions = {
        "SU2": tuple(np.kron(np.eye(3), t) for t in su2_generators(2)),
        "U1": (-0.5 * np.eye(6),),
    }
    pairs = [(t, theta[4:, 4:]) for group in fermions
             for t, theta in zip(fermions[group], scalars[group])]
    return {part: max(gauge_ward_residual(split["PL", part], *pair) for pair in pairs) for part in components}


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
    potential = runt3all16indexedllss__read_json(archived_data_dir(model) / "eft1_after_F_scalar_quartic_seed.json")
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
        "source_sha256": {**archive_sha, "indexed_llss.json": runt3all16indexedllss__sha(path)},
    }


def audit_general(path, model):
    """Validate the extra neutral-scalar Yukawa at the split fermion threshold."""
    from validation.matching.fixed_order_references import runt3_all16_general_fixed_order_MANIFEST as MANIFEST, TENSORS, numerator, probe_inputs
    from validation.matching.fermion.FiniteCorrections import neutral_reflection

    source = runt3all16indexedllss__read_json(TENSORS)["models"][model]
    manifest = runt3all16indexedllss__read_json(MANIFEST)["models"][model]
    _, baseline, values, _, rng = probe_inputs(model, source, manifest)
    extra, = set(values) - set(baseline)
    ordinary = extra.removesuffix("Conj")
    live, counts = load_live(path, model, extra_yukawa=extra)
    archive, hashes = load_archive(model)

    def evaluate(v, masses=MASSES, mu=MU_F):
        return combine(project(live, v, masses, mu))

    common = np.full_like(MASSES, MU_F)
    common_scale = 1.23*MU_F
    zero = np.zeros_like(values[extra])
    archived = combine(project(archive, baseline, common, common_scale))
    restricted = evaluate({**baseline, extra: zero}, common, common_scale)
    pure_ordinary = evaluate({**values, ordinary: values[extra], extra: zero})
    pure_conjugate = evaluate({**values, ordinary: zero})
    split = evaluate(values)
    tree = np.einsum("r,rijab->ijab", 1/MASSES, numerator(model, values)[0])
    reflection = neutral_reflection(model, extra, tree.shape[-1])
    log_unit = project(live, values, MASSES, MU_F, unit_log=True)
    log_step = .37
    shifted = evaluate(values, MASSES, MU_F*np.exp(log_step/2))
    permutation = [2, 0, 1]
    phase = np.exp(1j*np.array([.39, -.65, 1.28]))
    rebased = {
        name: val[:, permutation]*(phase if name.startswith("y1") else phase.conj())
        for name, val in values.items()
    }
    rephased = evaluate(rebased, MASSES[permutation])
    u = np.linalg.qr(rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)))[0]
    weak_u = np.kron(u.conj(), np.eye(2))
    rotated = evaluate({name: u @ val for name, val in values.items()})
    equal = evaluate(values, common, common_scale)
    near = evaluate(values, common*(1+np.array([-1e-8, 0, 1e-8])), common_scale)
    checks = {
        "general_tree_vs_component_vertices": relative(split["PL", "tree"], tree),
        "matching_log_vs_pole": relative(log_unit["PL", "log"], split["PL", "pole"]),
        "matching_scale_variation": relative(shifted["PL", "hard"]-split["PL", "hard"],
                                              log_step*split["PL", "pole"]),
    }
    for part in PARTS:
        tensor = split["PL", part]
        checks.update({
            f"zero_extra_vs_common_mass_archive/{part}": relative(archived["PL", part], restricted["PL", part]),
            f"pure_conjugate_vs_reflected_ordinary/{part}": relative(
                pure_conjugate["PL", part], reflection @ pure_ordinary["PL", part] @ reflection),
            f"PL_PR_conjugacy/{part}": relative(tensor, split["PR", part].conj()),
            f"heavy_rephase_and_permutation/{part}": relative(tensor, rephased["PL", part]),
            f"lepton_unitary_covariance/{part}": relative(
                rotated["PL", part], np.einsum("ik,jl,klab->ijab", weak_u, weak_u, tensor, optimize=True)),
        })
    checks.update({f"gauge_Ward/{part}": value for part, value in ward_checks(model, split).items()})
    continuity = {part: relative(near["PL", part], equal["PL", part]) for part in PARTS}
    maximum = max(checks.values())
    insist(maximum < TOL and max(continuity.values()) < 1e-6,
           f"{model}: general four-Yukawa source checks failed {checks}, {continuity}")
    hard = split["PL", "hard"]
    baseline_only = evaluate({**baseline, extra: zero})["PL", "hard"]
    conjugate_only = pure_conjugate["PL", "hard"]
    tree_norm = np.linalg.norm(tree)
    return {
        "status": "Passed",
        "conjugate_yukawa": extra,
        "maximum_matching_check_residual": maximum,
        "residuals": checks,
        "near_degenerate_vs_exact_common_mass": continuity,
        "four_yukawa_terms_by_distinct_mass_labels": counts,
        "split_hard_LLSS_over_tree": float(np.linalg.norm(hard)/tree_norm),
        "mixed_only_hard_LLSS_over_tree": float(np.linalg.norm(hard-baseline_only-conjugate_only)/tree_norm),
        "source_sha256": {**hashes, path.name: runt3all16indexedllss__sha(path)},
    }


def materialize(model, directory, reuse_dirs, executable, *, check_only, general_yukawas=False):
    filename = "indexed_general_llss.json" if general_yukawas else "indexed_llss.json"
    for root in (directory, *reuse_dirs):
        report = root / model / filename
        if report.is_file():
            return report
    if check_only:
        raise FileNotFoundError(f"No indexed source found for {model}")
    model_dir = directory / model
    model_dir.mkdir(exist_ok=True)
    log = model_dir / ("native_general_yukawas.log" if general_yukawas else "native.log")
    # Retain the compact indexed JSON and log while keeping matching scratch outputs temporary.
    with tempfile.TemporaryDirectory(prefix="t3-indexed-llss-") as temp, log.open("wb") as stream:
        command = [executable, "-file", str(EXPORTER), model, temp]
        if general_yukawas:
            command.append("general-yukawas")
        result = subprocess.run(command,
                                cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT, check=False)
        native = Path(temp) / "indexed_llss.json"
        if result.returncode != 0 or not native.is_file():
            reason = runt3all16indexedllss__read_json(native).get("reason") if native.is_file() else None
            raise RuntimeError(f"Wolfram export exit {result.returncode}. {reason or 'See ' + str(log)}")
        report = model_dir / filename
        temporary = report.with_suffix(".tmp")
        shutil.copyfile(native, temporary)
        temporary.replace(report)
        return report


def runt3all16indexedllss__main():
    parser = argparse.ArgumentParser(description=runt3all16indexedllss__doc)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--reuse-run-dir", type=Path, action="append", default=[])
    parser.add_argument("--model", choices=ALL_MODELS, action="append")
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--general-yukawas", action="store_true")
    parser.add_argument("--wolframscript", default="wolframscript")
    args = parser.parse_args()
    directory = args.run_dir.resolve()
    directory.mkdir(parents=True, exist_ok=True)
    catalogue = GENERAL_YUKAWA_MODELS if args.general_yukawas else ALL_MODELS
    models = tuple(dict.fromkeys(args.model or catalogue))
    if not set(models) <= set(catalogue):
        parser.error("--general-yukawas requires one of " + ", ".join(catalogue))
    summary = directory / ("general_summary.json" if args.general_yukawas else "summary.json")
    rows = {}
    for index, model in enumerate(models, 1):
        print(f"[{index}/{len(models)}] {model}", flush=True)
        try:
            report = materialize(model, directory, args.reuse_run_dir, args.wolframscript,
                                 check_only=args.check_only, general_yukawas=args.general_yukawas)
            rows[model] = audit_general(report, model) if args.general_yukawas else audit(report, model)
            print(f"  PASSED, max residual {rows[model]['maximum_matching_check_residual']:.3e}", flush=True)
        except Exception as error:
            rows[model] = {"status": "Failed", "reason": str(error)}
            print(f"  FAILED: {error}", flush=True)
        passed = sum(row["status"] == "Passed" for row in rows.values())
        payload = {
            "requested": len(models), "passed": passed, "failed": len(rows) - passed, "pending": len(models) - index,
            "scope": ("Original scalar basis with the ordinary and conjugate Yukawas, "
                      "at leading power in the light scalar masses. Four-Yukawa LLSS source checks."
                      if args.general_yukawas else
                      "Original scalar basis and baseline y1/y2. B(-1) and C(-1) are Majorana. "
                      "These are source and fixed-order LLSS checks. The scalar bubble response inserts the "
                      "one-loop LLSS boundary into a one-loop diagram. Full EFT1 Wilson running is separate."),
            "mu_F_GeV": MU_F, "mu_S_GeV": MU_S, "split_fermion_masses_GeV": MASSES.tolist(),
            "scalar_masses_GeV": np.sqrt(SCALAR_SQUARES).tolist(), "models": rows,
        }
        temporary = summary.with_suffix(".tmp")
        temporary.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        temporary.replace(summary)
    print(f"Report: {summary}")
    return 0 if passed == len(models) else 1



def _v59_entry_RunT3All16IndexedLLSS():
    raise SystemExit(runt3all16indexedllss__main())


if __name__ == "__main__":
    raise SystemExit(main())

