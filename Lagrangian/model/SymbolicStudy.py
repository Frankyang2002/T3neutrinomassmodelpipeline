"""Reproducible, resumable, general-interaction symbolic T3 study (16 models).

This is the canonical entry point for the *general* UV BSM Lagrangian and
UV/EFT1 **renormalisable** one-loop RGEs. It reuses the repository's existing
Matchete and RGBeta implementations; no numerical values are introduced.

It deliberately does not perform extended-theory threshold matching, EFT1
higher-dimensional Wilson running, or final C5 matching. Those remain the
restricted pipeline's results until independently validated in the general
interaction basis. The two mixed-scalar-mass models are explicitly blocked.

Run from project root:
    python -X utf8 full16_symbolic.py
    python -X utf8 full16_symbolic.py --reports-only
    python -X utf8 full16_symbolic.py --model A_-2 --study general_a_m2
    python -B pipeline.py inventory --all
    python -B -m Lagrangian.model.SymbolicStudy --quadratic-audit
"""
from __future__ import annotations

if __name__ == "__main__" and not __package__:
    import sys as _t3_cli_sys
    from pathlib import Path as _t3_cli_path
    _t3_cli_sys.path.insert(0, str(_t3_cli_path(__file__).resolve().parents[2]))
    _t3_cli_sys.dont_write_bytecode = True


import argparse
import csv
from fractions import Fraction
import json
import os
from pathlib import Path
import re
import subprocess
from hashlib import sha256
from typing import Any

from Numerical.matching.mass_basis.ScalarMassBasis import REP, load_manifest, quadratic_kind

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DATA_ROOT = ROOT / "output/studies/general_scalar_extended/complete_scalar_symbolic"
DEFAULT_REPORT_ROOT = ROOT / "Reports/output"
FORMAT = "t3-general-interactions-16-symbolic-study-v1"
EXTRA_Y_MODELS = {"A_-2", "A_+0", "D_-2", "D_+0", "E_-2", "E_+0"}
MIXED_MASS_MODELS = {"B_-1", "C_-1"}
REQUIRED_SOURCES = (
    "validation/lagrangian/UVBuildDiagnostics.wl",
    "Lagrangian/model/LagrangianBuilder.wl",
    "Lagrangian/model/T3ModelCatalog.wl",
    "Lagrangian/model/T3Fields.wl",
    "Lagrangian/interactions/T3Topology.wl",
    "Lagrangian/interactions/ScalarPotential.wl",

    "validation/lagrangian/fixtures/GeneralScalarVerifiedQuartics.wl",
    "Lagrangian/model/SU2Invariants.wl",
    "RGE/running/rgbeta/T3RGBetaModel.wl",
    "RGE/running/rgbeta/T3RGBetaRunnerCommon.wl",
    "RGE/running/rgbeta/RunBetaFunctions.wl",
    "RGE/general/generated/general_rgbeta_quartic_registry.json",
    "docs/general_scalar_trial_operator_manifest.json",
    "Lagrangian/model/SymbolicStudy.py",
    "validation/lagrangian/RunGeneralT3QuadraticMatcheteAudit.py",
)


# Shared inventory, source validation, and live symbolic export.
MODELS={
    'A':(-4,-2,0),'B':(-3,-1,1),'C':(-3,-1,1),
    'D':(-2,0,2),'E':(-4,-2,0,2),
}


def predict(d1:int,d2:int,alpha:int) -> list[str]:
    # Each non-SM scalar is odd under Z2; two such fields are even.
    # SU(2) singlet in R_j ⊗ R_j exists for any j; the symmetric bosonic
    # square contains it only for integer j (odd SU2 dimension).
    ops=[]
    if alpha == 0 and d1%2==1:
        ops.append('self_s1')
    if alpha == -2 and d2%2==1:
        ops.append('self_s2')
    # Two distinct irreps can form an SU(2) singlet only if d1=d2.
    # Hypercharge Y1+Y2=(alpha+1) must vanish for S1 S2.
    if alpha == -1 and d1==d2:
        ops.append('mixed')
    return ops


def audit(*,manifest_path:Path|None=None,output:Path|None=None) -> dict:
    manifest=load_manifest(manifest_path or
        ROOT/'docs/general_scalar_trial_operator_manifest.json')
    found={}
    for family,alphas in MODELS.items():
        d1,d2,_=REP[family]
        for alpha in alphas:
            name=f'{family}_{alpha:+d}'
            predicted=predict(d1,d2,alpha)
            recorded_kind=quadratic_kind(manifest,name)
            if predicted != ([] if recorded_kind=='none' else [recorded_kind]):
                raise ValueError(f'Independent quadratic count disagrees with source for {name}')
            found[name]={
                'su2_dimensions':[d1,d2],
                'alpha':alpha,
                'hypercharge_s1':alpha/2,
                'hypercharge_s2':(alpha+2)/2,
                'holomorphic_mass_operators':predicted,
                'independent_complex_mass_parameters_in_declared_basis':len(predicted),
                'physically_redundant_operator_proven':False,
                'phase_removal_or_mass_diagonalization_possible': bool(predicted),
                'simultaneous_yukawa_quartic_basis_change_required':bool(predicted),
            }
    if set(found)!=set(manifest['models']) or \
       sum(x['independent_complex_mass_parameters_in_declared_basis'] for x in found.values())!=8:
        raise ValueError('Expected precisely eight quadratic entries in sixteen models')
    report={
        'status':'IndependentGaugeInvariantQuadraticInventoryVerified',
        'models':found,
        'models_checked':16,
        'quadratic_slots':8,
        'neutral_self_bilinear_slots':6,
        'opposite_hypercharge_doublet_mixing_slots':2,
        'field_convention':'complex S1 and S2, exact Z2 odd; SU2 dimensions 1,2,3',
        'claim_of_physical_basis_redundancy':False,
        'matchete_rgbeta_coupling_map_certified':False,
        'mass_threshold_matching_completed':False,
    }
    if output is not None:
        output.parent.mkdir(parents=True,exist_ok=True)
        output.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    return report



REGISTRY = ROOT / "RGE/general/generated/general_rgbeta_quartic_registry.json"
MANIFEST = ROOT / "docs/general_scalar_trial_operator_manifest.json"
LAGRANGIAN = ROOT / "validation/lagrangian/UVBuildDiagnostics.wl"
RGBETA = ROOT / "RGE/running/rgbeta/RunBetaFunctions.wl"
MASS_SYMBOLS = {"self_s1": "muT3GeneralS1Sq",
                "self_s2": "muT3GeneralS2Sq",
                "mixed": "muT3GeneralS1S2"}
INVENTORY_FORMAT = "t3-full-symmetry-allowed-scalar-symbolic-integration-v1"


def read(path: Path) -> dict:
    obj = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(obj, dict):
        raise ValueError(f"Expected JSON object: {path}")
    return obj


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def tag(model: str) -> str:
    return model.replace("+", "p").replace("-", "m")


def arguments(model: str) -> tuple[str, str, list[str]]:
    family, signed_alpha = model.split("_")
    alpha = int(signed_alpha)
    d1, d2, df = REP[family]
    return family, (f"m{-alpha}" if alpha < 0 else str(alpha)), [
        str(d1), str(d2), str(df),
    ]


def execute(name: str, command: list[str], path: Path, log: Path,
            *, env: dict[str, str] | None = None) -> dict:
    if path.exists():
        raise FileExistsError(f"Refusing to reuse stale output: {path}")
    try:
        p = subprocess.run(command, cwd=ROOT, text=True, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, check=False, env=env)
    except OSError as exc:
        raise RuntimeError(f"{name}: could not launch {command[0]}: {exc}") from exc
    log.write_text(p.stdout, encoding="utf-8")
    if p.returncode or not path.is_file():
        raise RuntimeError(f"{name}: Wolfram failed (exit={p.returncode}); "
                           f"see {log}; tail={p.stdout[-1200:]!r}")
    return read(path)


def validate_build(model: str, payload: dict, count: int) -> None:
    status = ("RequiresMixedScalarMassDiagonalization" if model in MIXED_MASS_MODELS
              else "Success")
    if (payload.get("format") != "t3-full-general-scalar-lagrangian-candidate-v1"
        or payload.get("model") != model
        or payload.get("status") != status
        or payload.get("quadratic_expected") != count
        or payload.get("quadratic_included") != count
        or payload.get("quadratic_mass_basis_blocked") != (count if model in MIXED_MASS_MODELS else 0)
        or payload.get("matching_mass_basis_ready") != (model not in MIXED_MASS_MODELS)
        or payload.get("matching_performed") is not False
        or payload.get("physical_matchete_rgbeta_mapping_certified") is not False):
        raise ValueError(f"{model}: general Lagrangian build not validated: {payload}")


def validate_betas(model: str, stage: str, payload: dict,
                   entry: dict, kind: str) -> dict:
    meta = payload.get("metadata")
    names = payload.get("beta_symbols")
    betas = payload.get("report_betas")
    added = {q["name"] for q in entry["new_rgbeta_symbols"]}
    masses = ({MASS_SYMBOLS[kind]} if kind != "none" else set())
    if not isinstance(meta, dict) or not isinstance(betas, dict) or not isinstance(names, list):
        raise ValueError(f"{model}/{stage}: missing beta data")
    expected = {
        "format": "general-t3-quadratic-rgbeta-experimental-v1",
        "status": "SuccessCandidateMassBeta",
        "physical_mapping_certified": False,
        "mass_eigenstate_threshold_matching_performed": False,
    }
    for key, val in expected.items():
        if payload.get(key) != val or type(payload.get(key)) is not type(val):
            raise ValueError(f"{model}/{stage}: bad export field {key}")
    expected_meta = {
        "GeneralScalarModel": model,
        "GeneralScalarStage": stage,
        "GeneralScalarQuadraticMassMixing": "IncludedCandidate",
        "QuadraticKind": kind,
        "QuadraticMassSymbol": MASS_SYMBOLS.get(kind),
        "GeneralScalarAdditionalQuartics": entry["total_additional_quartics"],
        "GeneralScalarQuarticBetaBasis": "RGBetaFullQuarticProjection",
        "PhysicalMatcheteRGBetaMassBasisCertified": False,
    }
    for key, val in expected_meta.items():
        if meta.get(key) != val or type(meta.get(key)) is not type(val):
            raise ValueError(f"{model}/{stage}: bad beta metadata {key} ({meta.get(key)!r})")
    if (set(meta.get("GeneralScalarNewBetaKeys", [])) != added
            or set(names) != set(betas)
            or not (added | masses | {"mS1Sq", "mS2Sq"}) <= set(betas)
            or len(names) != len(set(names))):
        raise ValueError(f"{model}/{stage}: missing/duplicated beta function")
    for name, expr in betas.items():
        if (not isinstance(expr, str) or not expr.strip() or
            any(forbidden in expr for forbidden in
                ("BetaTerm[", "Missing[", "$Failed", "$Aborted", "Indeterminate"))):
            raise ValueError(f"{model}/{stage}: unresolved beta {name}")
    return {"beta_count": len(betas), "new_quartic_betas": len(added),
            "quadratic_mass_beta": MASS_SYMBOLS.get(kind),
            "diagonal_mass_beta_keys": ["mS1Sq", "mS2Sq"]}


def check_sources(models: list[str], registry: dict, manifest: dict,
                  basis: dict) -> list[dict]:
    for required in [LAGRANGIAN, RGBETA, MANIFEST, REGISTRY,
                     ROOT / "Lagrangian/model/LagrangianBuilder.wl",
                     ROOT / "Lagrangian/interactions/T3Topology.wl"]:
        if not required.is_file():
            raise FileNotFoundError(f"Required symbolic source missing: {required}")
    result = []
    for model in models:
        family, alpha, _ = arguments(model)
        entry = registry["models"][model]
        if (entry["alpha"] != int(model.split("_")[1])
            or entry["dimensions"] != list(REP[family])):
            raise ValueError(f"Registry representation mismatch: {model}")
        kind = quadratic_kind(manifest, model)
        expected = basis["models"][model]["independent_complex_mass_parameters_in_declared_basis"]
        if expected != int(kind != "none") or expected != entry["quadratics_not_implemented"]:
            raise ValueError(f"Quadratic inventory mismatch: {model}")
        result.append({"model": model, "quadratic_kind": kind,
                       "extra_bilinears": expected,
                       "extra_quartics": entry["total_additional_quartics"],
                       "matchete_heavy_mass_basis": "Blocked" if model in MIXED_MASS_MODELS else "Permitted"})
    return result


def run_one(model: str, run_dir: Path, executable: str,
            entry: dict, kind: str) -> dict:
    family, alpha, dims = arguments(model)
    folder = run_dir / tag(model)
    folder.mkdir(parents=True, exist_ok=False)
    base = {"model": model, "quadratic_kind": kind, "status": "Failed",
            "stages": {}, "errors": [], "physical_mapping_certified": False,
            "mixed_scalar_matching_performed": False,
            "eft_wilson_running_performed": False}
    try:
        environment = os.environ.copy()
        environment["T3_EXPERIMENTAL_GENERAL_QUADRATICS"] = "1"
        build_path = folder / "lagrangian.json"
        lag = execute("Lagrangian", [executable, "-file", str(LAGRANGIAN), "build",
                    str(build_path), family, alpha], build_path,
                    folder / "lagrangian.log", env=environment)
        validate_build(model, lag, int(kind != "none"))
        base["stages"]["lagrangian"] = lag["status"]
        base["sources"] = {"lagrangian_sha256": digest(build_path),
                           "lagrangian_interaction_sha256": digest(
                               Path(lag["interaction_inputform_file"])),
                           "lagrangian_uv_sha256": digest(
                               Path(lag["uv_lagrangian_inputform_file"]))}
        # Uses the existing Matchete baseline-calibrated detailed checker.
        # B/C(-1) pass non-mass checks but intentionally fail HeavyMassBasis.
        from validation.lagrangian.RunGeneralT3QuadraticMatcheteAudit import run as audit_matchete
        mat = audit_matchete(model, folder / "matchete", executable)
        base["stages"]["matchete"] = mat["status"]
        for stage in ("UV", "EFT1"):
            path = folder / f"{stage.lower()}_rgbeta.json"
            command = [executable, "-file", str(RGBETA), "QUADRATIC", stage, *dims,
                       alpha, model, str(path)]
            data = execute(stage, command, path,
                           folder / f"{stage.lower()}_rgbeta.log")
            detail = validate_betas(model, stage, data, entry, kind)
            base["stages"][stage] = detail
            base["sources"][f"{stage.lower()}_rgbeta_sha256"] = digest(path)
        base["status"] = ("SymbolicRGExportedMassBasisBlocked" if model in MIXED_MASS_MODELS
                          else "SymbolicRGExportedMatchingUnverified")
    except (OSError, RuntimeError, ValueError, KeyError, TypeError) as exc:
        base["errors"].append(f"{type(exc).__name__}: {exc}")
    (folder / "status.json").write_text(json.dumps(base, indent=2) + "\n",
                                        encoding="utf-8")
    return base


def inventory_main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Independent scalar source inventory and optional scalar-only symbolic export.")
    models = sorted(audit()["models"])
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--model", choices=models)
    group.add_argument("--all", action="store_true")
    group.add_argument("--quadratic-audit", action="store_true",
                       help="Write the independent quadratic inventory and exit")
    ap.add_argument("--run", action="store_true", help="Execute live Matchete/RGBeta")
    ap.add_argument("--run-id", default="symbolic_v1")
    ap.add_argument("--output-root", type=Path, default=DEFAULT_DATA_ROOT)
    ap.add_argument("--wolframscript", default="wolframscript")
    args = ap.parse_args(argv)
    if args.quadratic_audit:
        if args.run:
            ap.error("--quadratic-audit cannot be combined with --run")
        output = ROOT / "output/general_t3_quadratic_eft1/quadratic_basis_audit.json"
        result = audit(output=output)
        print(f"Independent quadratic basis: {result['quadratic_slots']} slots / "
              f"{result['models_checked']} models; physical map UNCERTIFIED")
        print(output)
        return 0
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", args.run_id):
        ap.error("Invalid --run-id")
    selected = models if args.all or args.model is None else [args.model]
    registry, manifest, basis = read(REGISTRY), load_manifest(MANIFEST), audit()
    inv = check_sources(selected, registry, manifest, basis)
    print("Symmetry-allowed T3 scalar inventory (live source verified):", flush=True)
    for line in inv:
        print(f"{line['model']}: bilinears={line['extra_bilinears']} "
              f"quartics={line['extra_quartics']} "
              f"MatcheteHeavyMassBasis={line['matchete_heavy_mass_basis']}", flush=True)
    if not args.run:
        print("Source checks only; add --run to execute symbolic UV/EFT1 exports.")
        return 0
    run_dir = args.output_root / args.run_id
    if run_dir.exists():
        raise FileExistsError(f"Refusing to overwrite previous symbolic campaign: {run_dir}")
    run_dir.mkdir(parents=True)
    rows = []
    for row in inv:
        model = row["model"]
        result = run_one(model, run_dir, args.wolframscript,
                         registry["models"][model], row["quadratic_kind"])
        rows.append(result)
        print(f"{model}: {result['status']} {result['errors'][:1]}", flush=True)
        (run_dir / "summary.json").write_text(json.dumps({
            "format": INVENTORY_FORMAT, "models": rows,
            "matching_mass_basis_certified": False,
            "physical_matchete_rgbeta_mapping_certified": False,
            "full_sequential_wilson_matching_performed": False,
            "numerical_benchmarks_modified": False,
        }, indent=2) + "\n", encoding="utf-8")
    with (run_dir / "summary.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["model", "quadratic_kind", "status",
                                           "matchete", "uv_betas", "eft1_betas", "error"])
        w.writeheader()
        for r in rows:
            w.writerow({"model": r["model"], "quadratic_kind": r["quadratic_kind"],
                        "status": r["status"], "matchete": r["stages"].get("matchete"),
                        "uv_betas": r["stages"].get("UV", {}).get("beta_count"),
                        "eft1_betas": r["stages"].get("EFT1", {}).get("beta_count"),
                        "error": "; ".join(r["errors"])})
    return 0 if all(not r["errors"] for r in rows) else 1




load_json = read
model_tag = tag


def fingerprint() -> dict[str, str]:
    """Invalidate cached calculations when their principal source changes."""
    result: dict[str, str] = {}
    for relative in REQUIRED_SOURCES:
        path = ROOT / relative
        if not path.is_file():
            raise FileNotFoundError(f"Missing symbolic source: {path}")
        result[relative] = digest(path)
    # The registered quartic component tensors are source code, not merely
    # generated output. A changed tensor basis must invalidate prior betas.
    generated = [ROOT / "RGE/running/rgbeta/GeneralQuartics.wl", ROOT / "RGE/general/generated/general_rgbeta_quartic_registry.json"]
    if not all(p.is_file() for p in generated):
        raise FileNotFoundError("Missing generic registration or quartic registry")
    for path in generated:
        result[path.relative_to(ROOT).as_posix()] = digest(path)
    return result


def expected_yukawa(model: str) -> str | None:
    if model not in EXTRA_Y_MODELS:
        return None
    return "y1Conj" if model.endswith("+0") else "y2Conj"


def validate_cached(
    model: str,
    folder: Path,
    entry: dict[str, Any],
    kind: str,
    current_sources: dict[str, str],
) -> dict[str, Any]:
    """Reject partial, stale, or restricted-basis files; never trust a filename."""
    stamp = load_json(folder / "provenance.json")
    if stamp.get("model") != model or stamp.get("source_sha256") != current_sources:
        raise ValueError("source fingerprint differs (or missing provenance)")
    lag = load_json(folder / "lagrangian.json")
    validate_build(model, lag, int(kind != "none"))
    expected_quartics = int(entry["total_additional_quartics"])
    if (lag.get("quartic_expected") != expected_quartics or
        lag.get("quartic_included") != expected_quartics or
        lag.get("extra_yukawas_requested") is not True or
        lag.get("general_scalar_quadratics_requested") is not True):
        raise ValueError("general scalar/Yukawa mode or quartic inventory missing")
    ykey = expected_yukawa(model)
    yn = int(ykey is not None)
    if lag.get("extra_yukawa_expected") != yn or lag.get("extra_yukawa_included") != yn:
        raise ValueError("extra Yukawa inventory incomplete")
    interactions = lag.get("interactions", [])
    if not isinstance(interactions, list) or len(interactions) != len(set(interactions)):
        raise ValueError("interaction inventory invalid or duplicated")
    quartic_names = [x for x in interactions if x.startswith("T3ExtraQ_")]
    if len(quartic_names) != expected_quartics:
        raise ValueError("general quartics not present in BSM Lagrangian")
    y_names = [x for x in interactions if x.startswith("Yukawa1ConjugateScalar_")
               or x.startswith("Yukawa2ConjugateScalar_")]
    if len(y_names) != yn:
        raise ValueError("independent extra Yukawa vertex missing or spurious")
    if y_names and ("Yukawa1" if ykey == "y1Conj" else "Yukawa2") not in y_names[0]:
        raise ValueError("incorrect extra Yukawa species")
    for key in ("interaction_inputform_file", "uv_lagrangian_inputform_file",
                "bsm_lagrangian_inputform_file"):
        raw = lag.get(key)
        if not isinstance(raw, str) or not Path(raw).is_file():
            raise ValueError(f"Missing full symbolic expression: {key}")
        if not Path(raw).read_text(encoding="utf-8").strip():
            raise ValueError(f"Empty symbolic expression: {key}")
    stages: dict[str, Any] = {}
    expected_keys = {ykey} if ykey else set()
    for stage in ("UV", "EFT1"):
        native = load_json(folder / f"{stage.lower()}_rgbeta.json")
        result = validate_betas(model, stage, native, entry, kind)
        rge_keys = set(native["report_betas"])
        observed = rge_keys & {"y1Conj", "y2Conj"}
        if observed != (expected_keys if stage == "UV" else set()):
            raise ValueError(f"{stage}: missing/spurious additional Yukawa beta")
        stages[stage] = {**result, "path": str(folder / f"{stage.lower()}_rgbeta.json")}
    status = load_json(folder / "status.json")
    if status.get("model") != model or status.get("errors") != []:
        raise ValueError("model-specific symbolic stage failed")
    matchete = status.get("stages", {}).get("matchete")
    expected_matchete = (
        "MatcheteNonMassBasisDetailedChecksPassedHeavyMassBasisBlocked"
        if model in MIXED_MASS_MODELS else "MatcheteFullDetailedChecksPassed"
    )
    if matchete != expected_matchete:
        raise ValueError(f"Matchete diagnostic is not expected status: {matchete}")
    return {
        "model": model,
        "status": status.get("status"),
        "extra_quartics": expected_quartics,
        "extra_bilinears": int(kind != "none"),
        "extra_yukawa": ykey,
        "mass_basis": "Blocked" if model in MIXED_MASS_MODELS else "CheckedNotMatched",
        "matching_performed": False,
        "physical_rgbeta_matchete_mapping_certified": False,
        "eft1_wilson_rge_performed": False,
        "lagrangian": lag,
        "rges": stages,
        "folder": str(folder),
    }


def archive_stale_folder(folder: Path) -> Path:
    """Keep earlier results; do not silently delete or overwrite a run."""
    for n in range(1, 10000):
        candidate = folder.with_name(f"{folder.name}.superseded_{n:03d}")
        if not candidate.exists():
            folder.rename(candidate)
            return candidate
    raise RuntimeError("Too many archived revisions for " + str(folder))


def build_model(
    model: str,
    run_dir: Path,
    registry: dict[str, Any],
    manifest: dict[str, Any],
    source_hashes: dict[str, str],
    wolframscript: str,
    reports_only: bool,
) -> dict[str, Any]:
    entry = registry["models"][model]
    kind = quadratic_kind(manifest, model)
    folder = run_dir / model_tag(model)
    if folder.exists():
        try:
            cached = validate_cached(model, folder, entry, kind, source_hashes)
            cached["cache"] = "Reused"
            print(f"{model}: verified source-matched symbolic files reused", flush=True)
            return cached
        except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as exc:
            if reports_only:
                return {"model": model, "status": "Unavailable", "error": str(exc)}
            previous = archive_stale_folder(folder)
            print(f"{model}: archived stale/incomplete results -> {previous.name} ({exc})", flush=True)
    elif reports_only:
        return {"model": model, "status": "Unavailable", "error": "No saved extended symbolic output"}

    # Existing scalar driver handles the live Matchete detailed audit and both
    # UV/EFT1 RGBeta passes. Extend only this subprocess environment to include
    # the gauge-allowed conjugate-scalar Yukawas in the six applicable models.
    old = os.environ.get("T3_EXPERIMENTAL_GENERAL_FERMIONS")
    os.environ["T3_EXPERIMENTAL_GENERAL_FERMIONS"] = "1"
    try:
        result = run_one(model, run_dir, wolframscript, entry, kind)
    finally:
        if old is None:
            os.environ.pop("T3_EXPERIMENTAL_GENERAL_FERMIONS", None)
        else:
            os.environ["T3_EXPERIMENTAL_GENERAL_FERMIONS"] = old
    if result.get("errors"):
        return {"model": model, "status": "Failed", "error": "; ".join(result["errors"])}
    (folder / "provenance.json").write_text(
        json.dumps({"model": model, "source_sha256": source_hashes}, indent=2) + "\n",
        encoding="utf-8",
    )
    try:
        checked = validate_cached(model, folder, entry, kind, source_hashes)
        checked["cache"] = "Generated"
        return checked
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as exc:
        return {"model": model, "status": "ValidationFailed", "error": str(exc)}


def su2_invariants(dimension: int) -> tuple[str, str]:
    # Exact quadratic Casimir and Dynkin index; T(fund)=1/2.
    return (
        str(Fraction(dimension * dimension - 1, 4)),
        str(Fraction(dimension * (dimension * dimension - 1), 12)),
    )


def self_test() -> None:
    assert len(EXTRA_Y_MODELS) == 6 and len(MIXED_MASS_MODELS) == 2
    assert expected_yukawa("A_+0") == "y1Conj"
    assert expected_yukawa("D_-2") == "y2Conj"
    assert expected_yukawa("C_-1") is None
    assert su2_invariants(1) == ("0", "0")
    assert su2_invariants(2) == ("3/4", "1/2")
    assert su2_invariants(3) == ("2", "2")
    assert len(audit()["models"]) == 16
    print("PASS: 16 models; six extra Yukawas; two mixed scalar masses; SU(2) factors")


def main(argv: list[str] | None = None) -> int:
    import sys
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "--inventory":
        return inventory_main(argv[1:])
    if "--quadratic-audit" in argv:
        return inventory_main(argv)
    parser = argparse.ArgumentParser(description=__doc__,
        epilog="Use --inventory --help for scalar inventory/export options; --quadratic-audit for the independent quadratic count.")
    parser.add_argument("--model", help="Single model, e.g. A_-2; default all 16")
    parser.add_argument("--study", default="full16_general_symbolic", help="Report study folder")
    parser.add_argument("--run-id", default="full16_general_v1", help="Persistent data-run ID")
    parser.add_argument("--reports-only", action="store_true", help="Never run Wolfram; fail closed on missing/stale outputs")
    parser.add_argument("--wolframscript", default="wolframscript")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args(argv)
    if args.self_test:
        self_test()
        return 0
    for key in ("study", "run_id"):
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", getattr(args, key)):
            parser.error(f"--{key.replace('_', '-')} must be a simple directory name")
    basis = audit()
    models = sorted(basis["models"])
    if args.model is not None and args.model not in models:
        parser.error(f"Unknown model {args.model!r}; choose one of {', '.join(models)}")
    selected = [args.model] if args.model else models
    from Reports.GeneralSymbolicPresentation import write_reports
    source_hashes = fingerprint()
    registry = load_json(REGISTRY)
    manifest = load_manifest(MANIFEST)
    check_sources(selected, registry, manifest, basis)
    run_dir = DEFAULT_DATA_ROOT / args.run_id
    report_dir = DEFAULT_REPORT_ROOT / args.study / "GeneralSymbolic"
    if not args.reports_only:
        run_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for n, model in enumerate(selected, 1):
        try:
            row = build_model(model, run_dir, registry, manifest, source_hashes,
                              args.wolframscript, args.reports_only)
        except (OSError, RuntimeError, ValueError, KeyError, TypeError, json.JSONDecodeError) as exc:
            row = {"model": model, "status": "Failed", "error": str(exc)}
        rows.append(row)
        print(f"[{n}/{len(selected)}] {model}: {row['status']}"
              + (" — " + row["error"] if "error" in row else ""), flush=True)
        write_reports(selected[:len(rows)], rows, report_dir, run_dir)
    success = all("error" not in r for r in rows)
    print(f"Validated {sum('error' not in r for r in rows)}/{len(selected)}. "
          f"Reports: {report_dir / 'README.md'}", flush=True)
    print("Extended threshold matching / physical RGBeta dictionary: NOT CERTIFIED", flush=True)
    return 0 if success else 1


if __name__ == "__main__":
    raise SystemExit(main())
