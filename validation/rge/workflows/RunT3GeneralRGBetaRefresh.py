"""Regenerate the general UV and EFT1 RGBeta exports in a separate output root."""

from __future__ import annotations


import argparse
import json
import os
from pathlib import Path
from tempfile import mkdtemp

from Numerical.matching.mass_basis.ScalarMassBasis import load_manifest, quadratic_kind
from Lagrangian.model import ScalarInventory as scalar
from validation.rge.CheckT3A4D2TripletQuarticGauge import audit_agrees, audit_payloads
from validation.rge.workflows.RunT3All16CoupledLLSS import indexed_checksum_matches
from validation.rge.workflows.RunT3All16GeneralUV import ALL_MODELS, checked_export
from Lagrangian.model.SymbolicStudy import expected_yukawa, fingerprint


def validate_stage(model, stage, data, entry, kind):
    result = scalar.validate_betas(model, stage, data, entry, kind)
    if data["metadata"].get("ReportBetaConvention") != "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g":
        raise ValueError(f"{model}/{stage}: unexpected beta normalization")
    names = set(data["report_betas"])
    extra = expected_yukawa(model) if stage == "UV" else None
    observed = names & {"y1Conj", "y2Conj"}
    if observed != ({extra} if extra else set()):
        raise ValueError(f"{model}/{stage}: expected conjugate Yukawa beta {extra or 'none'}, "
                         f"found {', '.join(sorted(observed)) or 'none'}")
    return result


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf-8")


def check_triplets(model, uv, eft1):
    triplets = audit_payloads(model, uv, eft1)
    if not audit_agrees(triplets):
        failures = [f"{species}/{stage}: max coefficient difference {row['max_coefficient_difference']:.3e}"
                    for species, triplet in triplets.items() for stage, row in triplet["stages"].items()
                    if not row["agrees_with_components"]]
        raise ValueError(f"{model}: triplet quartic gauge projection failed ({', '.join(failures)})")
    return triplets


def refresh_model(model, output_root, executable, entry, manifest, hashes):
    name = scalar.tag(model)
    folder = output_root/name
    kind = quadratic_kind(manifest, model)
    if folder.exists():
        provenance = scalar.read(folder/"provenance.json")
        if provenance["source_sha256"] != hashes:
            raise ValueError(f"{folder}: source fingerprint differs. Use a new output root.")
        uv, _ = checked_export(model, output_root, entry, manifest)
        status = scalar.read(folder/"status.json")
        eft_path = folder/"eft1_rgbeta.json"
        if not indexed_checksum_matches(eft_path, status["sources"]["eft1_rgbeta_sha256"]):
            raise ValueError(f"{folder}: EFT1 beta file hash differs")
        eft1 = scalar.read(eft_path)
        validate_stage(model, "UV", uv, entry, kind)
        validate_stage(model, "EFT1", eft1, entry, kind)
        check_triplets(model, uv, eft1)
        return status, "REUSED"

    _, alpha, dimensions = scalar.arguments(model)
    staging = Path(mkdtemp(prefix=f"{name}.staging.", dir=output_root))
    payloads, stages, sources = {}, {}, {}
    environment = {**os.environ, "T3_EXPERIMENTAL_GENERAL_FERMIONS": "1"}
    try:
        for stage in ("UV", "EFT1"):
            path = staging/f"{stage.lower()}_rgbeta.json"
            command = [executable, "-file", str(scalar.RGBETA), stage, *dimensions, alpha, model, str(path)]
            print(f"{model}: exporting {stage}", flush=True)
            data = scalar.execute(stage, command, path, path.with_suffix(".log"), env=environment)
            stages[stage] = validate_stage(model, stage, data, entry, kind)
            sources[f"{path.stem}_sha256"] = scalar.digest(path)
            payloads[stage] = data
        triplets = check_triplets(model, payloads["UV"], payloads["EFT1"])
        if fingerprint() != hashes:
            raise ValueError("A symbolic source changed during the export")
        status = {"model": model, "status": "RGBetaExported", "errors": [], "quadratic_kind": kind,
                  "stages": stages, "sources": sources, "triplet_gauge_checks": triplets}
        write_json(staging/"status.json", status)
        write_json(staging/"provenance.json", {"model": model, "source_sha256": hashes})
        staging.rename(folder)
        return status, "EXPORTED"
    except (OSError, RuntimeError, ValueError, KeyError) as exc:
        raise RuntimeError(f"{exc}\nExport diagnostics: {staging}") from exc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", action="append", choices=ALL_MODELS, help="Repeat to select models. Defaults to all 16.")
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--wolframscript", default="wolframscript")
    args = parser.parse_args()
    output_root = args.output_root.resolve()
    models = tuple(dict.fromkeys(args.model or ALL_MODELS))
    registry = scalar.read(scalar.REGISTRY)["models"]
    manifest = load_manifest(scalar.MANIFEST)
    hashes = fingerprint()
    output_root.mkdir(parents=True, exist_ok=True)
    rows = {}
    for model in models:
        try:
            status, action = refresh_model(model, output_root, args.wolframscript, registry[model], manifest, hashes)
            rows[model] = {"action": action, **status}
            counts = [status["stages"][stage]["beta_count"] for stage in ("UV", "EFT1")]
            print(f"{model}: {action}; {counts[0]} UV and {counts[1]} EFT1 betas", flush=True)
        except (OSError, RuntimeError, ValueError, KeyError) as exc:
            rows[model] = {"action": "FAILED", "error": str(exc)}
            print(f"{model}: FAILED; {exc}", flush=True)
    failures = sum(row["action"] == "FAILED" for row in rows.values())
    summary = output_root/"rgbeta_refresh.json"
    write_json(summary, {"requested": len(models), "passed": len(models)-failures, "failed": failures,
                         "models": rows, "source_sha256": hashes})
    print(f"Report: {summary}")
    return int(failures != 0)


if __name__ == "__main__":
    raise SystemExit(main())
