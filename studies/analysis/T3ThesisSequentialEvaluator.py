"""Evaluate saved thesis UV inputs with the validated sequential EFT routes."""

from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np

from Numerical.observables.OscillationLikelihood import OscillationPrediction, evaluate_oscillation_fit
from Numerical.Pipeline import initial_state
from research.matching.aminus4 import RunT3A4UVToSMEFT as a4
from research.orchestration.benchmarks import RunT3ADNeutralUVToSMEFT as ad
from research.orchestration.benchmarks import RunT3DPlus2UVToSMEFT as d2
from research.matching.mixed import RunT3BCUVToSMEFT as bc
from research.orchestration.benchmarks import RunT3EUVToSMEFT as e
from research.orchestration.benchmarks import RunT3All16GeneralEndToEnd as chain
from research.running.workflows import RunT3All16CoupledLLSS as wilson


FIT_ROOT = Path("output/studies/thesis_qualitative/uniform_scalar_001/campaigns/"
                "uniform001_all16_reference_v1/reference")
AD_BETAS = Path("output/parallel_t3/ad_rgbeta_joined_refresh")
CASES = {"UV": "U0_E1_S1", "EFT1": "U1_E0_S1", "SMEFT": "U1_E1_S0"}


def read_fit(model, root):
    folder = root/model.replace("-", "m").replace("+", "p")
    config_path = folder/"fitted_config.json"
    config = chain.read_json(config_path)
    paths = {"fitted_config": config_path}
    if model in bc.MAJORANA:
        result_path = folder/"result.json"
        policy = chain.read_json(result_path)["scalar_boundary"]
        base = config["base_state"]
        values = {**base["sm"], **base["ordinary"]}
        for key in ("MF", "y1", "y2", "ye", "yu", "yd"):
            matrix = values[key]
            values[key] = chain.encode_native(np.asarray(matrix["real"]) + 1j*np.asarray(matrix["imag"]))
        for name in policy["additional_quartics"]:
            values.setdefault(name, {"real": float(policy["extra_quartic_value"]), "imag": 0.0})
        values[bc.BILINEAR] = {"real": float(policy["extra_mixed_bilinear_gev2"]), "imag": 0.0}
        paths["fit_result"] = result_path
    else:
        overrides_path = folder/"general_uv_overrides.json"
        values = chain.read_json(overrides_path)
        paths["uv_overrides"] = overrides_path
    return config, values, {name: chain.sha(path) for name, path in paths.items()}


class ReferenceCoordinates:
    def __init__(self):
        self.a_maps, inputs, _, _ = a4.coordinates()
        self.exchange, _, _ = d2.native_intertwiner(inputs[1])
        self.e_rotation = np.eye(16)
        for start in (4, 10):
            self.e_rotation[start:start+6, start:start+6] = self.a_maps[0][6:, 6:]


class Evaluator:
    def __init__(self, model, args, coordinates):
        self.model = model
        config, self.values, self.input_hashes = read_fit(model, args.fit_root)
        self.high = float(config["base_state"]["mu_gev"])
        scales = config["scales"]
        self.mu_f = float(scales["mu_fermion_threshold_gev"])
        self.nominal_mu_s = float(scales["mu_scalar_threshold_gev"])
        self.low = float(scales["mu_low_gev"])
        self.mh2 = args.higgs_mass_squared_uv
        if self.mu_f != a4.MU_F or self.low != 100.0 or not self.low < self.nominal_mu_s < self.mu_f < self.high:
            raise ValueError(f"Incompatible thesis scales for {model}")
        pair, self.options, self.endpoint, self.mass_factor = self.route(args, coordinates)
        self.uv, _, source, eft_path = pair
        expected = set(self.uv["report_betas"])
        if self.values.keys() != expected:
            raise ValueError(f"{model}: UV inventory differs: {sorted(expected ^ self.values.keys())}")
        self.indexed = chain.source_for_model(
            model, chain.BASELINE_DIR, chain.GENERAL_DIR, (chain.BC_REUSE_DIR,)
        )
        self.input_hashes.update(
            UV_RGBeta=source["sha256"], EFT1_RGBeta=chain.sha(eft_path), indexed_LLSS=chain.sha(self.indexed)
        )

    def route(self, args, coordinates):
        model = self.model
        maps, exchange = coordinates.a_maps, coordinates.exchange
        if model in bc.MODELS:
            pair = a4.checked_beta_pair(model, args.bc_beta_root)
            flow = bc.UVScalarFlow(model, bc.component_potential(model))
            return pair, {"scalar_rhs": flow}, (
                lambda state, mh2: bc.endpoint(flow, state, mh2, pair[0]["report_betas"], pair[1])[0]
            ), flow.fermion_mass_factor
        if model in e.MODELS:
            pair = e.component_beta_pair(model, args.e_beta_root)
            potential = e.component_potential(model, coordinates.e_rotation, maps[2][1])
            flow = e.UVQuarticFlow(model, potential)
        else:
            pair = a4.checked_beta_pair(model, args.ad_beta_root)
            if model in ad.MODELS:
                potential = ad.component_potential(model, maps, exchange)
                flow = None
        if model in (*ad.MODELS, *e.MODELS):
            return pair, {"neutral_higgs_portal": potential[-2], "quartic_rhs": flow}, (
                lambda state, mh2: ad.endpoint(
                    model, state, mh2, potential, pair[0]["report_betas"], pair[1], flow
                )[0]
            ), 1.0
        if model == a4.MODEL:
            native_maps = (*maps, pair[0]["report_betas"], pair[1])
            return pair, {}, lambda state, mh2: a4.native_point(state, mh2, *native_maps)[0], 1.0
        if model != d2.MODEL:
            raise ValueError(f"No validated route for {model}")
        a_uv, a_eft, _, _ = a4.checked_beta_pair(a4.MODEL, args.ad_beta_root)
        native_maps = (*maps, a_uv["report_betas"], a_eft)

        def d_endpoint(state, mh2):
            mapped = d2.exchange_state(state, d2.A_REPRESENTATION)
            d2.beta_covariance(state, mapped, pair[0]["report_betas"], a_uv["report_betas"])
            d2.beta_covariance(state, mapped, pair[1], a_eft)
            point, _ = a4.native_point(mapped, mh2, *native_maps)
            return d2.endpoint_from_exchange(state, point, exchange, maps[2])[0]

        return pair, {}, d_endpoint, 1.0

    def uv_state(self, values):
        found, seed = initial_state(
            self.uv, mu_uv=self.high, mu_f=self.mu_f, mu_s=self.nominal_mu_s, overrides=values
        )
        if found != self.model:
            raise ValueError(f"Expected {self.model}, got {found}")
        if self.mass_factor != 1.0:
            seed = replace(seed, MF=seed.MF/self.mass_factor).validated()
        return seed

    def prepare(self, values, *, uv_on=True):
        seed = self.uv_state(values)
        if uv_on:
            final, mh_f, _ = a4.augment_uv(seed, self.uv, self.mh2, rtol=1e-10, **self.options)
            gauge = a4.gauge_audit(seed, final, self.uv)
            a4.insist(gauge["export_vs_Dynkin_indices"] < a4.TOL, "Gauge beta audit failed")
            a4.insist(gauge["endpoint_vs_analytic_gauge_running"] < 2e-8, "Gauge running audit failed")
        else:
            final, mh_f = replace(seed, mu_gev=self.mu_f), self.mh2
        point = self.endpoint(final, mh_f)
        boundary, _ = chain.assemble_native_endpoint(self.model, point)
        four, _ = chain.four_yukawa_boundary(self.model, self.indexed, boundary)
        return self.model, boundary, four, self.low

    def evaluate(self, values):
        return chain.evolve_matched(*self.prepare(values))

    def stage_cases(self, values):
        full = self.prepare(values)
        cases = {"U1_E1_S1": chain.evolve_matched(*full),
                 "U0_E1_S1": chain.evolve_matched(*self.prepare(values, uv_on=False))}
        with patch.object(chain, "evolve", frozen_background), patch.object(chain, "transport", frozen_transport):
            cases["U1_E0_S1"] = chain.evolve_matched(*full)
        active_smeft = chain.smeft

        def smeft_at_threshold(c5, sm, low, mu_s):
            result = active_smeft(c5, sm, mu_s, mu_s)
            a4.insist(chain.relative(chain.decode_native(result["C5_low_GeVinv"]), c5) < 1e-12,
                      "Frozen SMEFT changed the matched C5")
            result.update(mu_low_GeV=low, couplings_evaluated_at_GeV=mu_s, RGE_enabled=False)
            return result

        with patch.object(chain, "smeft", smeft_at_threshold):
            cases["U1_E1_S0"] = chain.evolve_matched(*full)
        active_beta = wilson.beta_small
        calls = 0
        lepton = wilson.LEPTONS.ravel()
        hh = np.ix_(lepton, lepton, range(4), range(4))
        is_heavy = np.arange(full[1].mass.shape[0]+4) >= 4
        mixed_quartics = sum(is_heavy.reshape(tuple(-1 if j == i else 1 for j in range(4))).astype(int)
                              for i in range(4)) == 2

        def beta_without_mixing(c, background):
            nonlocal calls
            couplings, correction = background
            # Form the HH derivative with the cross quartic set to zero.
            # Subtraction of two equal source terms leaves a spurious tiny HH
            # sector for a pure LLSS seed, which fails the exchange audit.
            quartic = np.where(mixed_quartics, 0., couplings.quartic)
            no_cross = replace(couplings, quartic=quartic)
            result = active_beta(c, background)
            result[hh] = active_beta(c, (no_cross, correction))[hh]
            calls += 1
            return result

        with patch.object(wilson, "beta_small", beta_without_mixing):
            cases["LLSS_MIXING_OFF"] = chain.evolve_matched(*full)
        if calls == 0:
            raise RuntimeError("LLSS ablation was not called by the Wilson solver")
        return cases


def frozen_background(model, sm, mass, quartic, mu_f, floor, *, rtol):
    return lambda mu: (sm, mass, quartic), 0


def frozen_transport(seeds, point, *, rtol, mu_s, mu_f):
    return np.stack(seeds), 0


def observables(case, target):
    data = case["SMEFT"]
    u = np.asarray(data["PMNS_abs"], dtype=float)
    masses = np.asarray(data["masses_eV"], dtype=float)
    if data["ordering"] == "IO":
        u, masses = u[:, [2, 0, 1]], masses[[2, 0, 1]]
    elif data["ordering"] != "NO":
        raise ValueError(f"Unexpected mass ordering {data['ordering']}")
    s13 = float(u[0, 2]**2)
    if not 0 <= s13 < 1:
        raise ValueError("Invalid PMNS angles")
    prediction = OscillationPrediction(
        ordering="NO",
        delta_m21_sq_ev2=float(masses[1]**2 - masses[0]**2),
        delta_m3l_sq_ev2=float(masses[2]**2 - masses[0]**2),
        sin2_theta12=float(u[0, 1]**2/(1-s13)), sin2_theta13=s13,
        sin2_theta23=float(u[1, 2]**2/(1-s13)),
        takagi_residual=float(data["takagi_relative_residual"]),
    )
    fit = evaluate_oscillation_fit(prediction, target)
    return {
        "prediction": prediction.as_dict(), "chi2": fit.chi2,
        "whitened_residual": fit.whitened_residual.tolist(),
        "neutrino_masses_ev": masses.tolist(),
        "C5_low_gev_inv": matrix_json(chain.decode_native(data["C5_low_GeVinv"])),
        "mu_S_GeV": case["mu_S_GeV"],
        "strict_relative_residual": case["checks"]["strict_one_loop_vs_same_point_radial_UV"],
    }


def matrix_json(matrix):
    return {"real": matrix.real.tolist(), "imag": matrix.imag.tolist()}
