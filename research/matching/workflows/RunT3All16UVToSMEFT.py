"""Run the validated T3 UV-to-SMEFT benchmarks and write one combined report."""

from __future__ import annotations

if __name__ == "__main__" and not __package__:
    import sys as _t3_cli_sys
    from pathlib import Path as _t3_cli_path
    _t3_cli_sys.path.insert(0, str(_t3_cli_path(__file__).resolve().parents[3]))
    _t3_cli_sys.dont_write_bytecode = True


import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import NamedTemporaryFile, TemporaryDirectory

from validation.matching.CheckT3All16SignedBaselinePortal import ALL_MODELS, MU_F, read_json
from research.orchestration.benchmarks.RunT3ADNeutralUVToSMEFT import MODELS as AD_NEUTRAL_MODELS
from research.orchestration.benchmarks.RunT3All16GeneralEndToEnd import BASELINE_DIR, ENDPOINT_FORMAT
from research.orchestration.benchmarks.RunT3All16GeneralUV import DEFAULT_MU_UV
from research.matching.mixed.RunT3BCUVToSMEFT import BETA_ROOT as BC_BETA_ROOT, MODELS as BC_MODELS
from research.orchestration.benchmarks.RunT3EUVToSMEFT import BETA_ROOT as E_BETA_ROOT, MODELS as E_MODELS

OUTPUT_ROOT = Path("output/parallel_t3")
AD_BETA_ROOT = OUTPUT_ROOT/"ad_rgbeta_joined_refresh"
DEFAULT_OUTPUT = OUTPUT_ROOT/"all16_uv_to_smeft"/"summary.json"
AD_MODELS = ("A_-4", *AD_NEUTRAL_MODELS, "D_+2")
RESIDUAL = "strict_one_loop_vs_same_point_radial_UV"
FINITE_LLSS = "finite_LLSS_relative_low_scale_shift"


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=ALL_MODELS, action="append",
                        help="Repeat to select models. Defaults to all 16.")
    parser.add_argument("--higgs-mass-squared-uv", type=float, default=-4000.,
                        help="Coefficient of +H†H in the UV potential in GeV²")
    parser.add_argument("--uv-scale", type=float, default=DEFAULT_MU_UV)
    parser.add_argument("--yukawa-factor", type=float, default=.2)
    parser.add_argument("--low-scale", type=float, default=91.1876)
    parser.add_argument("--ad-beta-root", type=Path, default=AD_BETA_ROOT)
    parser.add_argument("--bc-beta-root", type=Path, default=BC_BETA_ROOT)
    parser.add_argument("--e-beta-root", type=Path, default=E_BETA_ROOT)
    parser.add_argument("--baseline-indexed-dir", type=Path, default=BASELINE_DIR)
    parser.add_argument("--refresh-ad", action="store_true",
                        help="Refresh selected A/D beta exports before running, including the A(-4) reference for D(+2).")
    parser.add_argument("--wolframscript", default="wolframscript", help="Executable used with --refresh-ad")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args(argv)
    numbers = (args.higgs_mass_squared_uv, args.uv_scale, args.low_scale, args.yukawa_factor)
    if not all(map(math.isfinite, numbers)) or not (0 < args.low_scale < MU_F < args.uv_scale
                                                   and args.yukawa_factor > 0):
        parser.error("Expected finite UV inputs, ordered running scales and a positive Yukawa factor")
    return args


WORKFLOW_MODULES = {'RunT3GeneralRGBetaRefresh': 'research.orchestration.benchmarks.RunT3GeneralRGBetaRefresh', 'RunT3A4UVToSMEFT': 'research.matching.aminus4.RunT3A4UVToSMEFT', 'RunT3DPlus2UVToSMEFT': 'research.orchestration.benchmarks.RunT3DPlus2UVToSMEFT', 'RunT3ADNeutralUVToSMEFT': 'research.orchestration.benchmarks.RunT3ADNeutralUVToSMEFT', 'RunT3BCUVToSMEFT': 'research.matching.mixed.RunT3BCUVToSMEFT', 'RunT3EUVToSMEFT': 'research.orchestration.benchmarks.RunT3EUVToSMEFT'}


def invoke(module, arguments):
    command = [sys.executable, "-X", "utf8", "-m", WORKFLOW_MODULES[module], *map(str, arguments)]
    result = subprocess.run(command, stderr=subprocess.PIPE, encoding="utf-8", errors="replace", check=False)
    if result.stderr:
        print(result.stderr, end="", file=sys.stderr)
    lines = result.stderr.strip().splitlines()
    return result.returncode, lines[-1] if lines else None


def selections(models):
    return [arg for model in models for arg in ("--model", model)]


def try_read_report(report_path, models):
    report = read_json(report_path)
    if report.get("input_endpoint_format") != ENDPOINT_FORMAT:
        raise ValueError("Unexpected native threshold endpoint format")
    rows = report.pop("models")
    if set(rows) != set(models):
        raise ValueError("Stage report model inventory differs from the requested models")
    for model, row in rows.items():
        if row["status"] == "Failed":
            continue
        if row["status"] != "Passed":
            raise ValueError(f"{model}: unexpected stage status")
        if not (math.isfinite(row["checks"][RESIDUAL]) and math.isfinite(row[FINITE_LLSS])):
            raise ValueError(f"{model}: nonfinite validation metrics")
    return report, rows


def run_stage(module, models, beta_root, stage_args, common, report_path):
    error_line = None
    try:
        returncode, error_line = invoke(
            module, [*common, "--beta-root", beta_root, "--output", report_path, *stage_args])
        metadata, rows = try_read_report(report_path, models)
        if returncode != 0 and all(row["status"] == "Passed" for row in rows.values()):
            raise ValueError(error_line or f"Stage exited with code {returncode}")
    except (OSError, ValueError, KeyError, TypeError) as exc:
        # Single-model runners may exit before writing a report.
        reason = error_line or str(exc)
        metadata = {"error": reason}
        rows = {model: {"status": "Failed", "reason": reason} for model in models}
    return {"module": WORKFLOW_MODULES[module], "beta_root": str(beta_root), **metadata}, rows


def write_report(path, report):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile("w", dir=path.parent, suffix=".tmp", encoding="utf-8", delete=False) as output:
        temporary = Path(output.name)
    try:
        with temporary.open("w", encoding="utf-8") as output:
            json.dump(report, output, indent=2, allow_nan=False)
            output.write("\n")
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def run(args):
    models = tuple(dict.fromkeys(args.model or ALL_MODELS))
    refresh = None
    selected_ad = tuple(model for model in AD_MODELS if model in models or (model == "A_-4" and "D_+2" in models))
    if args.refresh_ad and selected_ad:
        print("Refreshing the selected A/D RGBeta exports", flush=True)
        code, error = invoke("RunT3GeneralRGBetaRefresh",
                             ["--output-root", args.ad_beta_root, "--wolframscript", args.wolframscript,
                              *selections(selected_ad)])
        refresh = {"models": selected_ad, "exit_code": code, "error": error,
                   "report": str(args.ad_beta_root/"rgbeta_refresh.json")}

    common = ["--higgs-mass-squared-uv", args.higgs_mass_squared_uv, "--uv-scale", args.uv_scale,
              "--yukawa-factor", args.yukawa_factor, "--low-scale", args.low_scale,
              "--baseline-indexed-dir", args.baseline_indexed_dir]
    routes = (
        ("RunT3A4UVToSMEFT", ("A_-4",), args.ad_beta_root, False, []),
        ("RunT3DPlus2UVToSMEFT", ("D_+2",), args.ad_beta_root, False, []),
        ("RunT3ADNeutralUVToSMEFT", AD_NEUTRAL_MODELS, args.ad_beta_root, True, []),
        ("RunT3BCUVToSMEFT", BC_MODELS, args.bc_beta_root, True, []),
        ("RunT3EUVToSMEFT", E_MODELS, args.e_beta_root, True, ["--component-quartics"]),
    )
    route_reports, rows = {}, {}
    with TemporaryDirectory(prefix="t3-uv-to-smeft-") as outputs:
        for module, catalogue, root, selectable, extras in routes:
            chosen = tuple(model for model in models if model in catalogue)
            if not chosen:
                continue
            print(f"Running {', '.join(chosen)}", flush=True)
            stage_args = [*extras, *selections(chosen)] if selectable else extras
            metadata, stage_rows = run_stage(module, chosen, root, stage_args, common, Path(outputs)/f"{module}.json")
            route_reports[module] = metadata
            rows.update(stage_rows)

    rows = {model: rows[model] for model in models}
    passed = [row for row in rows.values() if row["status"] == "Passed"]
    success = len(passed) == len(models) and (refresh is None or refresh["exit_code"] == 0)
    return {
        "status": "Passed" if success else "Failed",
        "input_endpoint_format": ENDPOINT_FORMAT,
        "requested": len(models), "passed": len(passed), "failed": len(models)-len(passed),
        "mu_UV_GeV": args.uv_scale, "mu_F_GeV": MU_F, "low_scale_GeV": args.low_scale,
        "higgs_mass_squared_UV_GeV2": args.higgs_mass_squared_uv, "UV_yukawa_factor": args.yukawa_factor,
        "max_strict_same_point_UV_residual": max((row["checks"][RESIDUAL] for row in passed), default=None),
        "AD_RGBeta_refresh": refresh, "route_reports": route_reports, "models": rows,
    }


def main(argv=None):
    args = parse_args(argv)
    report = run(args)
    write_report(args.output, report)
    for model, row in report["models"].items():
        if row["status"] == "Passed":
            print(f"{model}: strict UV residual {row['checks'][RESIDUAL]:.3e}; "
                  f"finite LLSS low C5 shift {100*row[FINITE_LLSS]:.6g}%")
        else:
            print(f"{model}: FAILED; {row['reason']}")
    print(f"{report['status'].upper()}: {report['passed']}/{report['requested']} models. Report: {args.output}")
    return int(report["status"] != "Passed")


if __name__ == "__main__":
    raise SystemExit(main())
