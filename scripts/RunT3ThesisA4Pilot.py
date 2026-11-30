"""Evaluate the saved A(-4) thesis fit with the validated sequential pipeline."""

import argparse
from dataclasses import replace
import json
from pathlib import Path

import numpy as np

from Numerical.core.StateVector import pack_uv_state
from Numerical.orchestration.GeneralRunningBenchmark import initial_state
from scripts import RunT3A4UVToSMEFT as a4


FIT = Path(
    "output/studies/thesis_qualitative/uniform_scalar_001/campaigns/"
    "uniform001_all16_reference_v1/reference/A_m4"
)
BETA_ROOT = Path("output/parallel_t3/ad_rgbeta_joined_refresh")
OUTPUT = Path("output/parallel_t3/thesis_new_pipeline/a4_pilot.json")


def evaluate(state_at_f, higgs_at_f, maps, native_inputs, indexed, low_scale):
    point, component_checks = a4.native_point(state_at_f, higgs_at_f, *maps)
    boundary, matching_checks = a4.assemble_native_endpoint(a4.MODEL, point)
    four, indexed_checks = a4.four_yukawa_boundary(a4.MODEL, indexed, boundary)
    result = a4.evolve_matched(a4.MODEL, boundary, four, low_scale)
    direct, power_error = a4.signed_uv_channel(
        state_at_f, result["mu_S_GeV"], *native_inputs
    )
    residual = a4.relative(direct, a4.strict_c5(result))
    a4.insist(residual < a4.SOURCE_TOL, f"Strict UV residual too large: {residual:.3e}")
    return {
        **result,
        "input_endpoint": point,
        "component_checks": component_checks,
        "quartic_and_gauge_matching": matching_checks,
        "indexed_LLSS": indexed_checks,
        "strict_vs_signed_UV_channel": residual,
        "exact_UV_power_correction_relative": power_error,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fit-dir", type=Path, default=FIT)
    parser.add_argument("--beta-root", type=Path, default=BETA_ROOT)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--higgs-mass-squared-uv", type=float, required=True)
    args = parser.parse_args()

    config_path = args.fit_dir / "fitted_config.json"
    overrides_path = args.fit_dir / "general_uv_overrides.json"
    config = a4.read_json(config_path)
    overrides = a4.read_json(overrides_path)
    scales = config["scales"]
    mu_uv = float(config["base_state"]["mu_gev"])
    mu_f = float(scales["mu_fermion_threshold_gev"])
    nominal_mu_s = float(scales["mu_scalar_threshold_gev"])
    low_scale = float(scales["mu_low_gev"])
    if mu_f != a4.MU_F or not 0 < low_scale < nominal_mu_s < mu_f < mu_uv:
        raise ValueError("Saved scales are incompatible with the validated A(-4) runner")
    if not np.isfinite(args.higgs_mass_squared_uv):
        raise ValueError("The UV Higgs mass-squared must be finite")

    uv, eft_betas, beta_source, eft_path = a4.checked_beta_pair(a4.MODEL, args.beta_root)
    expected = set(uv["report_betas"])
    if overrides.keys() != expected:
        raise ValueError(
            f"UV input mismatch: missing {sorted(expected - overrides.keys())}, "
            f"unexpected {sorted(overrides.keys() - expected)}"
        )
    model, initial = initial_state(
        uv, mu_uv=mu_uv, mu_f=mu_f, mu_s=nominal_mu_s, overrides=overrides
    )
    if model != a4.MODEL:
        raise ValueError(f"Expected {a4.MODEL}, got {model}")

    print("A(-4): evolving saved UV inputs", flush=True)
    mh2 = args.higgs_mass_squared_uv
    final, higgs_at_f, nfev = a4.augment_uv(initial, uv, mh2, rtol=1e-10)
    tight, tight_higgs, nfev_tight = a4.augment_uv(initial, uv, mh2, rtol=3e-12)
    ordinary = np.r_[pack_uv_state(final)[0], higgs_at_f]
    refined = np.r_[pack_uv_state(tight)[0], tight_higgs]
    convergence = float(np.max(abs(refined - ordinary) / np.maximum(1., abs(ordinary))))
    a4.insist(convergence < 2e-8, f"UV solver convergence failed: {convergence:.3e}")

    gauge = a4.gauge_audit(initial, final, uv)
    a4.insist(gauge["export_vs_Dynkin_indices"] < a4.TOL, "Gauge beta audit failed")
    a4.insist(gauge["endpoint_vs_analytic_gauge_running"] < 2e-8, "Gauge running audit failed")

    scalar_maps, native_inputs, paths, coordinate_checks = a4.coordinates()
    maps = (*scalar_maps, uv["report_betas"], eft_betas)
    indexed = a4.source_for_model(
        model, a4.BASELINE_DIR, a4.GENERAL_DIR, (a4.BC_REUSE_DIR,)
    )
    cases = {}
    for name, state, higgs in (
        ("U1_E1_S1", final, higgs_at_f),
        ("U0_E1_S1", replace(initial, mu_gev=mu_f), mh2),
    ):
        print(f"A(-4): matching and running {name}", flush=True)
        row = evaluate(state, higgs, maps, native_inputs, indexed, low_scale)
        cases[name] = row
        masses = ", ".join(f"{m:.8g}" for m in row["SMEFT"]["masses_eV"])
        print(
            f"{name}: muS={row['mu_S_GeV']:.6g} GeV; "
            f"strict residual={row['strict_vs_signed_UV_channel']:.3e}; "
            f"masses=[{masses}] eV",
            flush=True,
        )

    report = {
        "status": "Passed",
        "model": model,
        "mu_UV_GeV": mu_uv,
        "mu_F_GeV": mu_f,
        "saved_nominal_mu_S_GeV": nominal_mu_s,
        "mu_low_GeV": low_scale,
        "higgs_mass_squared_UV_GeV2": mh2,
        "UV_solver_convergence": convergence,
        "UV_solver_evaluations": [nfev, nfev_tight],
        "UV_gauge_checks": gauge,
        "UV_beta_source": beta_source,
        "coordinate_checks": coordinate_checks,
        "source_sha256": {
            name: a4.sha(path)
            for name, path in {
                **paths, "fitted_config": config_path, "uv_overrides": overrides_path,
                "eft1_rgbeta": eft_path, "indexed_LLSS": indexed,
            }.items()
        },
        "cases": cases,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"A(-4) thesis pilot PASSED. Report: {args.output}")


if __name__ == "__main__":
    main()
