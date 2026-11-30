"""Test thesis running switches on the saved A(-4) sequential-EFT endpoint."""

import argparse
import csv
import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from scripts import RunT3All16CoupledLLSS as wilson
from scripts import RunT3All16GeneralEndToEnd as chain
from scripts.RunT3EFT1LLSSIsolation import llss_to_llhh_quartic_source


MODEL = "A_-4"
DEFAULT_DIR = Path("output/parallel_t3/thesis_new_pipeline")
STAGES = {"UV": "U0_E1_S1", "EFT1": "U1_E0_S1", "SMEFT": "U1_E1_S0"}


def frozen_background(model, sm, mass, quartic, mu_f, floor, *, rtol):
    return lambda mu: (sm, mass, quartic), 0


def frozen_transport(seeds, point, *, rtol, mu_s, mu_f):
    return np.stack(seeds), 0


def low_c5(result):
    return chain.decode_native(result["SMEFT"]["C5_low_GeVinv"])


def observables(result):
    data = result["SMEFT"]
    if data["ordering"] != "NO":
        raise ValueError("Expected normal ordering for this thesis pilot")
    u = np.asarray(data["PMNS_abs"], dtype=float)
    s13 = float(u[0, 2] ** 2)
    if not 0 <= s13 < 1:
        raise ValueError("Invalid PMNS angles")
    return {
        "delta_m21_sq_ev2": data["delta_m21_sq_eV2"],
        "delta_m3l_sq_ev2": data["delta_m31_sq_eV2"],
        "sin2_theta12": float(u[0, 1] ** 2 / (1 - s13)),
        "sin2_theta13": s13,
        "sin2_theta23": float(u[1, 2] ** 2 / (1 - s13)),
    }


def stage_rows(cases):
    full = observables(cases["U1_E1_S1"])
    rows = []
    for stage, name in STAGES.items():
        frozen = observables(cases[name])
        for key, value in full.items():
            reference = frozen[key]
            if not np.isfinite([value, reference]).all() or reference == 0:
                raise ValueError(f"Undefined stage comparison for {stage}/{key}")
            rows.append({
                "model": MODEL,
                "switch": stage,
                "observable": key,
                "full_value": value,
                "frozen_value": reference,
                "relative_change_percent": 100 * (value - reference) / reference,
                "comparison_kind": "independently_evolved_running_stage",
            })
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_DIR / "a4_pilot.json")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_DIR)
    args = parser.parse_args()

    report = chain.read_json(args.input)
    if report.get("status") != "Passed" or report.get("model") != MODEL:
        raise ValueError("Expected the passing A(-4) pilot report")
    saved = report["cases"]
    point = saved["U1_E1_S1"]["input_endpoint"]
    low = float(report["mu_low_GeV"])
    boundary, _ = chain.assemble_native_endpoint(MODEL, point)
    indexed = chain.source_for_model(
        MODEL, chain.BASELINE_DIR, chain.GENERAL_DIR, (chain.BC_REUSE_DIR,)
    )
    four, _ = chain.four_yukawa_boundary(MODEL, indexed, boundary)

    print("A(-4): replaying full running", flush=True)
    full = chain.evolve_matched(MODEL, boundary, four, low)
    residual = chain.relative(low_c5(full), low_c5(saved["U1_E1_S1"]))
    if not residual < 2e-8:
        raise RuntimeError(f"Full replay disagrees with the saved pilot: {residual:.3e}")
    print(f"Full replay low-scale C5 residual: {residual:.3e}", flush=True)

    print("A(-4): freezing the scalar EFT", flush=True)
    with patch.object(chain, "evolve", frozen_background), patch.object(
        chain, "transport", frozen_transport
    ):
        eft_frozen = chain.evolve_matched(MODEL, boundary, four, low)
    counts = eft_frozen["solver_evaluations"]
    if any(counts["fine_background_and_Wilson"]) or any(counts["coarse_background_and_Wilson"]):
        raise RuntimeError("Scalar-EFT solver ran in the frozen case")

    print("A(-4): freezing SMEFT", flush=True)
    active_smeft = chain.smeft

    def frozen_smeft(c5, sm, low_scale, mu_s):
        result = active_smeft(c5, sm, mu_s, mu_s)
        frozen = chain.decode_native(result["C5_low_GeVinv"])
        if not chain.relative(frozen, c5) < 1e-12:
            raise RuntimeError("Zero-interval SMEFT changed the matched C5")
        result["mu_low_GeV"] = low_scale
        result["couplings_evaluated_at_GeV"] = mu_s
        result["RGE_enabled"] = False
        return result

    with patch.object(chain, "smeft", frozen_smeft):
        smeft_frozen = chain.evolve_matched(MODEL, boundary, four, low)

    print("A(-4): switching off quartic LLSS-to-LLHH mixing", flush=True)
    active_beta = wilson.beta_small
    largest_removed = 0.0

    def beta_without_llss_source(c, background):
        nonlocal largest_removed
        basis = SimpleNamespace(
            nf=c.shape[0], ns=c.shape[2],
            higgs=(0, 1, 2, 3), leptons=wilson.LEPTONS,
        )
        source = llss_to_llhh_quartic_source(c, background[0].quartic, basis)
        largest_removed = max(largest_removed, float(np.linalg.norm(source)))
        return active_beta(c, background) - source

    with patch.object(wilson, "beta_small", beta_without_llss_source):
        mixing_off = chain.evolve_matched(MODEL, boundary, four, low)
    if not largest_removed > 0:
        raise RuntimeError("LLSS ablation removed no Wilson beta contribution")

    cases = {
        "U1_E1_S1": full,
        "U0_E1_S1": saved["U0_E1_S1"],
        "U1_E0_S1": eft_frozen,
        "U1_E1_S0": smeft_frozen,
        "LLSS_MIXING_OFF": mixing_off,
    }
    rows = stage_rows(cases)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "a4_stage_pilot.json"
    csv_path = args.output_dir / "a4_stage_comparisons.csv"
    json_path.write_text(json.dumps({
        "status": "Passed",
        "model": MODEL,
        "source_pilot_sha256": chain.sha(args.input),
        "full_replay_C5_residual": residual,
        "max_removed_LLSS_beta_numerator_norm": largest_removed,
        "cases": cases,
    }, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    for name, result in cases.items():
        masses = ", ".join(f"{m:.8g}" for m in result["SMEFT"]["masses_eV"])
        print(f"{name}: muS={result['mu_S_GeV']:.6g} GeV; masses=[{masses}] eV")
    print(f"A(-4) stage pilot PASSED. Report: {json_path}")
    print(f"Heatmap input: {csv_path}")


if __name__ == "__main__":
    main()
