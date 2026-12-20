"""Recompute thesis stage comparisons for the 16 saved uniform-0.01 fits."""

import argparse
import csv
from dataclasses import replace
import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from Numerical.core.StateVector import pack_uv_state
from Numerical.orchestration.GeneralRunningBenchmark import initial_state
from scripts import RunT3A4UVToSMEFT as a4
from scripts import RunT3ADNeutralUVToSMEFT as ad
from scripts import RunT3DPlus2UVToSMEFT as d2
from scripts import RunT3BCUVToSMEFT as bc
from scripts import RunT3EUVToSMEFT as e
from scripts import RunT3All16GeneralEndToEnd as chain
from scripts import RunT3All16CoupledLLSS as wilson
from scripts.RunT3ThesisA4StagePilot import frozen_background, frozen_transport, low_c5
from scripts.RunT3EFT1LLSSIsolation import llss_to_llhh_quartic_source


FIT_ROOT = Path(
    "output/studies/thesis_qualitative/uniform_scalar_001/campaigns/"
    "uniform001_all16_reference_v1/reference"
)
OUT = Path("output/parallel_t3/thesis_new_pipeline/all16_stages")
AD_BETAS = Path("output/parallel_t3/ad_rgbeta_joined_refresh")
STAGES = {"UV": "U0_E1_S1", "EFT1": "U1_E0_S1", "SMEFT": "U1_E1_S0"}


def read_fit(model, root):
    folder = root / model.replace("-", "m").replace("+", "p")
    config_path = folder / "fitted_config.json"
    config = chain.read_json(config_path)
    paths = {"fitted_config": config_path}
    if model in bc.MAJORANA:
        result_path = folder / "result.json"
        result = chain.read_json(result_path)
        policy = result["scalar_boundary"]
        base = config["base_state"]
        values = {**base["sm"], **base["ordinary"]}
        for key in ("MF", "y1", "y2", "ye", "yu", "yd"):
            matrix = values[key]
            values[key] = chain.encode_native(
                np.asarray(matrix["real"]) + 1j * np.asarray(matrix["imag"])
            )
        for name in policy["additional_quartics"]:
            values.setdefault(name, {"real": float(policy["extra_quartic_value"]), "imag": 0.0})
        values[bc.BILINEAR] = {
            "real": float(policy["extra_mixed_bilinear_gev2"]), "imag": 0.0
        }
        paths["fit_result"] = result_path
    else:
        overrides_path = folder / "general_uv_overrides.json"
        values = chain.read_json(overrides_path)
        paths["uv_overrides"] = overrides_path
    return config, values, {name: chain.sha(path) for name, path in paths.items()}


def model_route(model, args, scalar_maps, native_inputs, exchange):
    if model in bc.MODELS:
        pair = a4.checked_beta_pair(model, args.bc_beta_root)
        flow = bc.UVScalarFlow(model, bc.component_potential(model))
        return pair, {"scalar_rhs": flow}, (
            lambda state, mh2: bc.endpoint(flow, state, mh2, pair[0]["report_betas"], pair[1])[0]
        ), flow.fermion_mass_factor

    if model in e.MODELS:
        pair = e.component_beta_pair(model, args.e_beta_root)
        rotation = np.eye(16)
        for start in (4, 10):
            rotation[start:start + 6, start:start + 6] = scalar_maps[0][6:, 6:]
        potential = e.component_potential(model, rotation, scalar_maps[2][1])
        flow = e.UVQuarticFlow(model, potential)
        return pair, {"neutral_higgs_portal": potential[-2], "quartic_rhs": flow}, (
            lambda state, mh2: ad.endpoint(
                model, state, mh2, potential, pair[0]["report_betas"], pair[1], flow
            )[0]
        ), 1.0

    pair = a4.checked_beta_pair(model, args.ad_beta_root)
    if model in ad.MODELS:
        potential = ad.component_potential(model, scalar_maps, exchange)
        return pair, {"neutral_higgs_portal": potential[-2]}, (
            lambda state, mh2: ad.endpoint(
                model, state, mh2, potential, pair[0]["report_betas"], pair[1]
            )[0]
        ), 1.0

    if model == a4.MODEL:
        maps = (*scalar_maps, pair[0]["report_betas"], pair[1])
        return pair, {}, lambda state, mh2: a4.native_point(state, mh2, *maps)[0], 1.0

    if model != d2.MODEL:
        raise ValueError(f"No validated route for {model}")
    a_uv, a_eft, _, _ = a4.checked_beta_pair(a4.MODEL, args.ad_beta_root)
    maps = (*scalar_maps, a_uv["report_betas"], a_eft)

    def d_endpoint(state, mh2):
        mapped = d2.exchange_state(state, d2.A_REPRESENTATION)
        d2.beta_covariance(state, mapped, pair[0]["report_betas"], a_uv["report_betas"])
        d2.beta_covariance(state, mapped, pair[1], a_eft)
        point, _ = a4.native_point(mapped, mh2, *maps)
        return d2.endpoint_from_exchange(state, point, exchange, scalar_maps[2])[0]

    return pair, {}, d_endpoint, 1.0


def evolve_uv(seed, uv, mh2, options):
    final, mh_f, _ = a4.augment_uv(seed, uv, mh2, rtol=1e-10, **options)
    tight, mh_tight, _ = a4.augment_uv(seed, uv, mh2, rtol=3e-12, **options)
    baseline = np.r_[pack_uv_state(final)[0], mh_f]
    refined = np.r_[pack_uv_state(tight)[0], mh_tight]
    error = float(np.max(abs(refined - baseline) / np.maximum(1.0, abs(baseline))))
    a4.insist(error < 2e-8, f"UV solver convergence failed: {error:.3e}")
    gauge = a4.gauge_audit(seed, final, uv)
    a4.insist(gauge["export_vs_Dynkin_indices"] < a4.TOL, "Gauge beta audit failed")
    a4.insist(gauge["endpoint_vs_analytic_gauge_running"] < 2e-8, "Gauge running audit failed")
    return final, mh_f, error


def run_cases(model, full_point, frozen_point, low):
    indexed = chain.source_for_model(
        model, chain.BASELINE_DIR, chain.GENERAL_DIR, (chain.BC_REUSE_DIR,)
    )

    def prepare(point):
        boundary, _ = chain.assemble_native_endpoint(model, point)
        four, _ = chain.four_yukawa_boundary(model, indexed, boundary)
        return model, boundary, four, low

    full_args = prepare(full_point)
    cases = {"U1_E1_S1": chain.evolve_matched(*full_args)}
    cases["U0_E1_S1"] = chain.evolve_matched(*prepare(frozen_point))

    with patch.object(chain, "evolve", frozen_background), patch.object(
        chain, "transport", frozen_transport
    ):
        cases["U1_E0_S1"] = chain.evolve_matched(*full_args)
    counts = cases["U1_E0_S1"]["solver_evaluations"]
    if any(counts["fine_background_and_Wilson"]) or any(counts["coarse_background_and_Wilson"]):
        raise RuntimeError("Scalar-EFT solver ran in the frozen case")

    active_smeft = chain.smeft

    def smeft_at_threshold(c5, sm, low_scale, mu_s):
        result = active_smeft(c5, sm, mu_s, mu_s)
        frozen = chain.decode_native(result["C5_low_GeVinv"])
        if not chain.relative(frozen, c5) < 1e-12:
            raise RuntimeError("Zero-interval SMEFT changed C5")
        result.update(mu_low_GeV=low_scale, couplings_evaluated_at_GeV=mu_s, RGE_enabled=False)
        return result

    with patch.object(chain, "smeft", smeft_at_threshold):
        cases["U1_E1_S0"] = chain.evolve_matched(*full_args)

    active_beta = wilson.beta_small
    largest_removed = 0.0

    def beta_without_mixing(c, background):
        nonlocal largest_removed
        basis = SimpleNamespace(
            nf=c.shape[0], ns=c.shape[2], higgs=(0, 1, 2, 3), leptons=wilson.LEPTONS
        )
        source = llss_to_llhh_quartic_source(c, background[0].quartic, basis)
        largest_removed = max(largest_removed, float(np.linalg.norm(source)))
        return active_beta(c, background) - source

    with patch.object(wilson, "beta_small", beta_without_mixing):
        cases["LLSS_MIXING_OFF"] = chain.evolve_matched(*full_args)
    if not largest_removed > 0:
        raise RuntimeError("LLSS ablation removed no beta contribution")

    return cases, largest_removed, chain.sha(indexed)


def prediction(case):
    data = case["SMEFT"]
    u = np.asarray(data["PMNS_abs"], dtype=float)
    masses = np.asarray(data["masses_eV"], dtype=float)
    # The source solver labels automatically. Apply the original thesis's
    # normal-ordering labelling before calculating its comparison observables.
    if data["ordering"] == "IO":
        u, masses = u[:, [2, 0, 1]], masses[[2, 0, 1]]
    elif data["ordering"] != "NO":
        raise ValueError(f"Unexpected mass ordering {data['ordering']}")
    s13 = float(u[0, 2] ** 2)
    if not 0 <= s13 < 1:
        raise ValueError("Invalid PMNS angles")
    return {
        "delta_m21_sq_ev2": float(masses[1] ** 2 - masses[0] ** 2),
        "delta_m3l_sq_ev2": float(masses[2] ** 2 - masses[0] ** 2),
        "sin2_theta12": float(u[0, 1] ** 2 / (1 - s13)),
        "sin2_theta13": s13,
        "sin2_theta23": float(u[1, 2] ** 2 / (1 - s13)),
    }


def heatmap_rows(model, cases):
    full = prediction(cases["U1_E1_S1"])
    for stage, label in STAGES.items():
        frozen = prediction(cases[label])
        for key, value in full.items():
            reference = frozen[key]
            if not np.isfinite([value, reference]).all() or reference == 0:
                raise ValueError(f"Undefined stage result for {model}/{stage}/{key}")
            yield {
                "model": model, "switch": stage, "observable": key,
                "full_value": value, "frozen_value": reference,
                "relative_change_percent": 100 * (value - reference) / reference,
                "comparison_kind": "independently_evolved_running_stage",
            }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=chain.ALL_MODELS, action="append")
    parser.add_argument("--fit-root", type=Path, default=FIT_ROOT)
    parser.add_argument("--ad-beta-root", type=Path, default=AD_BETAS)
    parser.add_argument("--bc-beta-root", type=Path, default=bc.BETA_ROOT)
    parser.add_argument("--e-beta-root", type=Path, default=e.BETA_ROOT)
    parser.add_argument("--output-dir", type=Path, default=OUT)
    parser.add_argument("--higgs-mass-squared-uv", type=float, required=True)
    args = parser.parse_args()
    mh2 = args.higgs_mass_squared_uv
    if not np.isfinite(mh2):
        parser.error("UV Higgs mass-squared must be finite")

    models = tuple(dict.fromkeys(args.model or chain.ALL_MODELS))
    scalar_maps, native_inputs, _, _ = a4.coordinates()
    exchange, _, _ = d2.native_intertwiner(native_inputs[1])
    args.output_dir.mkdir(parents=True, exist_ok=True)
    summary = {}
    rows = []

    for model in models:
        print(f"{model}: evaluating the saved thesis fit", flush=True)
        try:
            config, values, sources = read_fit(model, args.fit_root)
            scales = config["scales"]
            high = float(config["base_state"]["mu_gev"])
            mu_f = float(scales["mu_fermion_threshold_gev"])
            nominal_mu_s = float(scales["mu_scalar_threshold_gev"])
            low = float(scales["mu_low_gev"])
            if mu_f != a4.MU_F or low != 100.0 or not low < nominal_mu_s < mu_f < high:
                raise ValueError(f"Incompatible thesis scales for {model}")

            (uv, _, beta_source, eft_path), options, endpoint, mass_factor = model_route(
                model, args, scalar_maps, native_inputs, exchange
            )
            expected = set(uv["report_betas"])
            if values.keys() != expected:
                raise ValueError(
                    f"UV keys: missing {sorted(expected - values.keys())}, "
                    f"unexpected {sorted(values.keys() - expected)}"
                )
            found, seed = initial_state(
                uv, mu_uv=high, mu_f=mu_f, mu_s=nominal_mu_s, overrides=values
            )
            if found != model:
                raise ValueError(f"Expected {model}, got {found}")
            if mass_factor != 1.0:
                seed = replace(seed, MF=seed.MF / mass_factor).validated()

            final, mh_f, convergence = evolve_uv(seed, uv, mh2, options)
            full_point = endpoint(final, mh_f)
            frozen_point = endpoint(replace(seed, mu_gev=mu_f), mh2)
            cases, removed, indexed_hash = run_cases(model, full_point, frozen_point, low)
            model_rows = list(heatmap_rows(model, cases))
            full = cases["U1_E1_S1"]
            strict = full["checks"]["strict_one_loop_vs_same_point_radial_UV"]
            summary[model] = {
                "status": "Passed", "UV_solver_convergence": convergence,
                "input_hashes": {**sources, "EFT1_RGBeta": chain.sha(eft_path),
                                 "indexed_LLSS": indexed_hash},
                "UV_beta_source": beta_source, "scalar_scale_reference_GeV": nominal_mu_s,
                "fermion_mass_RGBeta_to_physical": mass_factor,
                "max_removed_LLSS_beta_numerator_norm": removed,
                "full_endpoint": full_point, "UV_frozen_endpoint": frozen_point,
                "cases": cases,
            }
            rows.extend(model_rows)
            print(f"{model}: PASSED; muS={full['mu_S_GeV']:.6g} GeV; strict={strict:.3e}", flush=True)
        except (OSError, ValueError, KeyError, RuntimeError, np.linalg.LinAlgError) as exc:
            summary[model] = {"status": "Failed", "reason": str(exc)}
            print(f"{model}: FAILED; {exc}", flush=True)

    passed = sum(row["status"] == "Passed" for row in summary.values())
    report = args.output_dir / "summary.json"
    report.write_text(json.dumps({
        "status": "Passed" if passed == len(models) else "Failed",
        "requested": len(models), "passed": passed,
        "mu_low_GeV": 100.0, "higgs_mass_squared_uv_GeV2": mh2,
        "scalar_matching_scale": "Geometric mean at the scalar endpoint, per case",
        "input_campaign": str(args.fit_root), "models": summary,
    }, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    if rows:
        table = args.output_dir / "running_comparisons.csv"
        with table.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    print(f"{passed}/{len(models)} stage sets passed. Report: {report}", flush=True)
    return 0 if passed == len(models) else 1


if __name__ == "__main__":
    raise SystemExit(main())
