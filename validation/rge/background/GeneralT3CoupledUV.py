"""Coupled UV one-loop RGBeta evolution for ordinary B/C(alpha=-1).

Runs the *existing* Numerical.running on the model's full RGBeta
report_betas, including all six already-supported complex special quartics.
It DOES NOT apply an unverified RGBeta-to-Matchete coupling conversion and
DOES NOT continue through the fermion or scalar thresholds.
"""
from __future__ import annotations
import sys as _v59_sys

from dataclasses import dataclass

from pathlib import Path
from typing import Any, Mapping
import json

import numpy as np

MODELS = {"B_m1": 1, "C_m1": 3}
SPECIAL = ("lambdaHHdagS2S2", "lambdaHHdagS1barS1bar")
ALL_COMPLEX = (
    "lambdaHHdagS2S2", "lambdaHHdagS1barS1bar", "lambdaS1bar2S2bar2",
    "lambdaS1barS2S2bar2", "lambdaS1S1bar2S2bar", "lambdaHHdagS1barS2barCross",
)


def _complex(value: Any, label: str) -> complex:
    if not isinstance(value, Mapping) or set(value) != {"real", "imag"}:
        raise ValueError(f"{label} must be a real/imag object")
    z = complex(float(value["real"]), float(value["imag"]))
    if not np.isfinite([z.real, z.imag]).all():
        raise ValueError(f"{label} must be finite")
    return z


def _matrix(pars: Mapping[str, Any], key: str) -> np.ndarray:
    a = np.asarray(pars[key+"_real"], dtype=float)
    b = np.asarray(pars[key+"_imag"], dtype=float)
    if a.shape != (3,3) or b.shape != a.shape:
        raise ValueError(f"{key} must be a 3x3 complex matrix")
    z = a+1j*b
    if not np.isfinite(z).all():
        raise ValueError(f"{key} must have finite entries")
    return z


def construct_uv_state(model: str, parameters: Mapping[str, Any]):
    """Explicitly construct toy UV state using existing numerical conventions."""
    from Numerical.State import SMNumericalState, T3Representation, T3UVState
    if model not in MODELS:
        raise ValueError("Only ordinary B/C alpha=-1 are supported")
    heavy = np.asarray(parameters["MF"], dtype=float)
    if heavy.shape != (3,) or np.any(heavy <= 0) or not np.isfinite(heavy).all():
        raise ValueError("Three positive finite heavy masses are required")
    uv = float(parameters["scale_uv_gev"])
    if not np.isfinite(uv) or uv <= 0:
        raise ValueError("Positive finite UV scale required")
    ms1 = float(parameters["MS1"])
    ms2 = float(parameters["MS2"])
    if min(ms1, ms2) <= 0 or not np.isfinite([ms1, ms2]).all():
        raise ValueError("Positive scalar masses required")
    # Explicit illustrative SM inputs at the UV scale, not a fitted SM run.
    sm_config = parameters.get("uv_sm", {})
    if not isinstance(sm_config, Mapping):
        raise ValueError("uv_sm must be an object")
    def diag(name: str, default: tuple[float, float, float]):
        values = np.asarray(sm_config.get(name, default), dtype=float)
        if values.shape != (3,) or not np.isfinite(values).all():
            raise ValueError(f"uv_sm.{name} must have three finite diagonal entries")
        return np.diag(values.astype(complex))
    sm = SMNumericalState(
        gY=float(sm_config.get("gY", 0.36)),
        g2=float(sm_config.get("g2", 0.63)),
        g3=float(sm_config.get("g3", 1.01)),
        lambdaH=float(sm_config.get("lambdaH", 0.13)),
        yu=diag("yu", (1e-5, 0.004, 0.83)),
        yd=diag("yd", (2e-5, 0.0004, 0.018)),
        ye=diag("ye", (3e-6, 0.0006, 0.010)),
    )
    background = parameters.get("uv_scalar_quartics", {})
    if not isinstance(background, Mapping):
        raise ValueError("uv_scalar_quartics must be an object")
    def quartic(name: str, default: float):
        return float(background.get(name, default))
    optional = {name: 0.0j for name in ALL_COMPLEX}
    supplied = parameters.get("uv_rgbeta_special_quartics", {})
    if not isinstance(supplied, Mapping) or set(supplied)-set(ALL_COMPLEX):
        raise ValueError("Unknown optional uv_rgbeta_special_quartics")
    for name, value in supplied.items():
        optional[name] = _complex(value, name)
    state = T3UVState(
        mu_gev=uv,
        representation=T3Representation(2, 2, MODELS[model], -1),
        sm=sm,
        y1=_matrix(parameters,"y1"), y2=_matrix(parameters,"y2"),
        MF=np.diag(heavy.astype(complex)),
        mS1Sq=ms1**2, mS2Sq=ms2**2,
        lambdaS1=quartic("lambdaS1", 0.08),
        lambdaS2=quartic("lambdaS2", 0.08),
        lambdaH1=quartic("lambdaH1", 0.06),
        lambdaH2=quartic("lambdaH2", 0.06),
        lambda12=quartic("lambda12", 0.03),
        lambdaT3=_complex(parameters["rgbeta_lambdaT3"], "rgbeta_lambdaT3"),
        lambdaH1Adj=quartic("lambdaH1Adj", 0.02),
        lambdaH2Adj=quartic("lambdaH2Adj", 0.02),
        lambda12Adj=quartic("lambda12Adj", 0.01),
        **optional,
    )
    return state.validated()


def _encode(z: complex) -> dict[str, float]:
    v = complex(z)
    return {"real": float(v.real), "imag": float(v.imag)}


def run_coupled_uv(
    model: str, parameters: Mapping[str, Any], rgbeta_path: Path,
    source_proof_path: Path, *, n_save: int = 11,
) -> dict[str, Any]:
    """Evaluate all UV RGBeta beta functions via the production ODE runner."""
    from Numerical.running import run_uv_segment
    from Numerical.running import load_rgbeta_payload

    state = construct_uv_state(model, parameters)
    endpoint = float(parameters.get("uv_coupled_endpoint_gev", 3500.0))
    if not np.isfinite(endpoint) or endpoint <= 0:
        raise ValueError("Invalid UV-only endpoint")
    if not (state.mu_gev > endpoint > 1.001*np.max(np.real(np.diag(state.MF)))):
        raise ValueError("UV-only endpoint must be above every heavy initial fermion mass and below UV scale")
    if n_save < 2 or n_save > 2001:
        raise ValueError("n_save must be between 2 and 2001")
    payload = load_rgbeta_payload(Path(rgbeta_path))
    # Need exact exported model/representation and beta convention. The existing
    # production evaluator validates metadata and the entire state block layout.
    scales = np.geomspace(state.mu_gev, endpoint, n_save)
    trajectory = run_uv_segment(
        state, payload, endpoint, save_scales_gev=scales,
        rtol=3e-8, atol=3e-12,
    )
    final = trajectory.final_state
    if min(final.mS1Sq, final.mS2Sq) <= 0:
        raise ValueError("Negative scalar mass-squared at UV endpoint")

    # Re-evaluate the original frozen-background calculation over the EXACT
    # same interval. No Matchete values enter this RG-only comparison.
    leading_params = dict(parameters)
    leading_params["scale_ir_gev"] = endpoint
    leading = one_step_source(Path(source_proof_path), model, leading_params)

    rows = []
    for name in SPECIAL:
        z0 = complex(getattr(state, name))
        z1 = complex(getattr(final, name))
        row = {
            "coupling": name,
            "uv_initial_rgbeta": _encode(z0),
            "uv_endpoint_rgbeta": _encode(z1),
            "change_coupled": _encode(z1-z0),
            "leading_log_zero_special_background": leading["results"][name]["delta_lambda_leading_log"],
        }
        rows.append(row)
    others = {name: _encode(getattr(final, name)) for name in ALL_COMPLEX if name not in SPECIAL}
    sampled = []
    for i in range(trajectory.n_points):
        point = trajectory.state_at_index(i)
        sampled.append({
            "mu_gev": float(trajectory.mu_gev[i]),
            **{name: _encode(getattr(point, name)) for name in SPECIAL},
        })
    return {
        "status": "CoupledUVOneLoopRGBetaOnly",
        "model": model,
        "source": str(rgbeta_path),
        "uv_scale_gev": float(state.mu_gev),
        "endpoint_gev": endpoint,
        "solver_success": trajectory.solver_success,
        "solver_nfev": trajectory.nfev,
        "sampled": sampled,
        "active_couplings": rows,
        "other_special_quartics_at_endpoint": others,
        "scalar_masses_sq_at_endpoint_gev2": {
            "mS1Sq": float(final.mS1Sq), "mS2Sq": float(final.mS2Sq)
        },
        "full_matchete_rgbeta_coupling_mapping_verified": False,
        "includes_mass_threshold_matching": False,
        "includes_neutrino_mass_matching": False,
        "note": "This runs the EXISTING complete B/C(-1) UV RGBeta beta system with coupled backgrounds down to a scale above all heavy fermions. The leading-log row freezes UV backgrounds. Neither output is inserted into the Matchete C5 without a vertex-level coupling-convention check.",
    }


# Frozen-background reference used by run_coupled_uv only.
from Numerical.running import evaluate_inputform_expression
RGBETA_ACTIVE = {"lambdaHHdagS2S2", "lambdaHHdagS1barS1bar"}


def _pilot_complex(raw: Any) -> complex:
    if not isinstance(raw, dict) or set(raw) != {"real", "imag"}:
        raise ValueError("RGBeta lambdaT3 requires real/imag")
    z = complex(float(raw["real"]), float(raw["imag"]))
    if not np.isfinite([z.real, z.imag]).all():
        raise ValueError("Nonfinite lambdaT3")
    return z


def one_step_source(report: Path, model: str, parameters: dict[str, Any]) -> dict[str, Any]:
    if model not in {"B_m1", "C_m1"}:
        raise ValueError("Only B/C alpha=-1 have checked RGBeta special quartic sources")
    obj = json.loads(Path(report).read_text(encoding="utf-8-sig"))
    if obj.get("status") != "OneLoopSourcesVerified":
        raise ValueError("Formal one-loop RGBeta sources not verified")
    row = next((r for r in obj.get("results", []) if r.get("model") == model), None)
    if row is None or row.get("status") != "Analyzed":
        raise ValueError("Model RGBeta source proof not present")
    lam = _pilot_complex(parameters["rgbeta_lambdaT3"])
    yr = {}
    for species in ("y1", "y2"):
        real = np.asarray(parameters[f"{species}_real"], dtype=float)
        imag = np.asarray(parameters[f"{species}_imag"], dtype=float)
        if real.shape != (3, 3) or imag.shape != real.shape:
            raise ValueError(f"{species} must be a 3x3 matrix for this UV RGBeta model")
        yr[species] = real + 1j * imag
        if not np.isfinite(yr[species]).all():
            raise ValueError(f"{species} contains nonfinite entries")
    uv = float(parameters["scale_uv_gev"])
    ir = float(parameters["scale_ir_gev"])
    if uv <= 0 or ir <= 0 or not np.isfinite([uv, ir]).all():
        raise ValueError("RGE scales must be finite and positive")
    hbar = 1 / (16 * np.pi**2)
    env = {"lambdaT3": lam, **yr}
    results = {}
    seen = set()
    for entry in row.get("couplings", []):
        coupling = entry.get("coupling")
        if coupling not in RGBETA_ACTIVE or coupling in seen:
            raise ValueError("Unexpected or duplicate special RGBeta quartic")
        if entry.get("status") != "Analyzed" or entry.get("nonzero_formal_source") is not True or entry.get("source_independent_of_special_quartics") is not True:
            raise ValueError(f"Unverified zero-coupling source: {coupling}")
        source = entry.get("source_at_zero_special_quartics_inputform")
        if not isinstance(source, str) or not source:
            raise ValueError("Empty beta source expression")
        val = evaluate_inputform_expression(source, env)
        if isinstance(val, np.ndarray):
            raise ValueError("Expected scalar RGBeta beta source")
        beta = complex(val)
        delta = hbar * np.log(ir / uv) * beta
        if not np.isfinite([delta.real, delta.imag]).all():
            raise ValueError("Nonfinite induced coupling")
        results[coupling] = {
            "beta_one_loop": {"real": float(beta.real), "imag": float(beta.imag)},
            "delta_lambda_leading_log": {"real": float(delta.real), "imag": float(delta.imag)},
            "initial_lambda": {"real": 0.0, "imag": 0.0},
        }
        seen.add(coupling)
    if seen != RGBETA_ACTIVE:
        raise ValueError("Missing RGBeta source expression")
    return {
        "status": "ExperimentalFrozenBackgroundLeadingLog",
        "model": model,
        "scale_uv_gev": uv,
        "scale_ir_gev": ir,
        "beta_convention": "16*pi^2*d(lambda)/dln(mu)=beta^(1)",
        "results": results,
        "warning": "First-order log with frozen UV backgrounds. No coupled running or Matchete coupling conversion is claimed.",
    }

# Grouped F-first conditional trajectory
# Experimental grouped F-first B/C(-1) threshold trajectory, with honest Wilson boundary.
# 
# Implements the renormalisable UV -> scalar-only -> SM boundary using the
# already-implemented RGBeta solvers, then the AUTHORITATIVE baseline hierarchical
# C5 and SM+Weinberg running.  Extra quartics are evolved on both sides of F,
# but the extra EFT1 Wilson matching/mixing has NOT been derived or implemented.
# No extra-quartic C5 is inserted into the physical final-C5 boundary.

RGBETA_BY_MAT = {
    "lambdaT3ExtraQ020020I1": "lambdaHHdagS2S2",
    "lambdaT3ExtraQ020200I1": "lambdaHHdagS1barS1bar",
}


@dataclass(frozen=True)
class ThresholdScales:
    mu_f: float
    mu_s: float
    mu_low: float


def _positive(label: str, value: Any) -> float:
    v = float(value)
    if not np.isfinite(v) or v <= 0:
        raise ValueError(f'{label}: finite positive energy scale required')
    return v


def _complex_json(value: complex) -> dict[str, float]:
    z = complex(value)
    if not np.isfinite([z.real, z.imag]).all():
        raise ValueError('Nonfinite complex quantity')
    return {'real': float(z.real), 'imag': float(z.imag)}


def _matrix_json(matrix: np.ndarray) -> dict[str, Any]:
    m = np.asarray(matrix, dtype=complex)
    if m.shape != (3, 3) or not np.isfinite(m).all():
        raise ValueError('Nonfinite or non-3x3 C5/mass matrix')
    return {
        'real': m.real.tolist(), 'imag': m.imag.tolist(),
        'frobenius_norm': float(np.linalg.norm(m, ord='fro')),
    }


def _threshold_scales(config: Mapping[str, Any], initial_state) -> ThresholdScales:
    params = config.get('thresholds')
    if not isinstance(params, Mapping):
        raise ValueError('thresholds object is required (mu_F, mu_S, mu_low)')
    mu_f = _positive('mu_F', params['mu_F'])
    mu_s = _positive('mu_S', params['mu_S'])
    mu_low = _positive('mu_low', params['mu_low'])
    mu_uv = float(initial_state.mu_gev)
    if not mu_uv > mu_f > mu_s > mu_low:
        raise ValueError('Expected mu_UV > mu_F > mu_S > mu_low')

    # This *grouped* F-first approximation is only valid for a clean hierarchy.
    # Requiring a gap between the boundary and mass eigenvalues makes the
    # omitted multi-threshold refinements explicit.  A mass crossed in running
    # is checked again at the evolved threshold below.
    heavy_masses = np.linalg.svd(initial_state.MF, compute_uv=False)
    scalar_masses = np.sqrt([initial_state.mS1Sq, initial_state.mS2Sq])
    if not (min(heavy_masses) > mu_f > max(scalar_masses)
            and min(scalar_masses) > mu_s):
        raise ValueError(
            'Invalid grouped fermion-first mass hierarchy: require '
            'min(MF) > mu_F > max(MS1,MS2) > min(MS1,MS2) > mu_S; '
            'the Stage 11-15 MF=[1500,2100,2800], MS2=1780 toy is invalid here'
        )
    return ThresholdScales(mu_f, mu_s, mu_low)


def _guard_running_hierarchy(trajectory, scales: ThresholdScales) -> dict:
    heavy = np.asarray(trajectory.fermion_threshold.masses_gev, dtype=float)
    scalars = np.asarray(trajectory.scalar_threshold.masses_gev, dtype=float)
    if heavy.size != 3 or scalars.size != 2 or not np.isfinite(heavy).all() or not np.isfinite(scalars).all():
        raise ValueError('Expected three running fermion masses and two running scalar masses')
    if not (np.min(heavy) > scales.mu_f > np.max(scalars)
            and np.min(scalars) > scales.mu_s):
        raise ValueError(
            'Running masses violate grouped fermion-first ordering; '
            'the model requires individually ordered thresholds or a new benchmark'
        )
    return {'heavy_at_mu_f_gev': sorted(float(x) for x in heavy),
            'scalar_at_mu_s_gev': sorted(float(x) for x in scalars)}


def _validate_payload(payload: Mapping[str, Any], label: str, model: str) -> None:
    if payload.get('status') != 'Success' or not isinstance(payload.get('report_betas'), Mapping):
        raise ValueError(f'{label}: successful RGBeta report_betas is required')
    for name in ALL_COMPLEX:
        if name not in payload['report_betas']:
            raise ValueError(f'{label}: missing B/C(-1) quartic beta {name}')
    meta = payload.get('metadata', {})
    if not isinstance(meta, Mapping):
        raise ValueError(f'{label}: invalid metadata')
    if meta.get('ReportBetaConvention') != '16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g':
        raise ValueError(f'{label}: unrecognised beta convention')
    d_f = 1 if model == 'B_m1' else 3
    expected = {'dS1': 2, 'dS2': 2, 'dF': d_f, 'alpha': -1}
    if any(meta.get(key) != value for key, value in expected.items()):
        raise ValueError(f'{label}: representation metadata disagrees with {model}')
    if label == 'EFT1':
        if meta.get('IntegratedField') != 'F' or meta.get('ActiveBSMFields') != ['S1', 'S2']:
            raise ValueError('EFT1 must contain only S1/S2 after F decoupling')
    elif label == 'UV':
        if meta.get('IntegratedField') is not None or meta.get('MajoranaFermion') is not True:
            raise ValueError('UV payload must contain active Majorana F')
    else:
        raise ValueError('Unknown RGBeta stage label')
    # Detailed state-block beta coverage is also checked by production evaluators.


def _transport_summary(trajectory, baseline_c5: np.ndarray | None, low_mnu: np.ndarray | None,
                       model: str, config: Mapping[str, Any], scales: ThresholdScales) -> dict:
    uv = trajectory.uv_initial_state
    at_f = trajectory.uv_threshold_state
    after_f = trajectory.intermediate_initial_state
    at_s = trajectory.eft1_threshold_state
    by_name = {}
    for name in ALL_COMPLEX:
        f_rgb = complex(getattr(at_f, name))
        f_eft = complex(getattr(after_f, name))
        if not np.isclose(f_rgb, f_eft, rtol=1e-10, atol=1e-25):
            raise ValueError(f'{name}: unaccounted discontinuity at F matching')
        by_name[name] = {
            'uv_initial': _complex_json(getattr(uv, name)),
            'uv_at_mu_f': _complex_json(f_rgb),
            'eft1_at_mu_f': _complex_json(f_eft),
            'eft1_at_mu_s': _complex_json(getattr(at_s, name)),
            'uv_generated': _complex_json(f_rgb - complex(getattr(uv, name))),
            'intermediate_running': _complex_json(complex(getattr(at_s, name)) - f_eft),
        }
    masses = _guard_running_hierarchy(trajectory, scales)
    output = {
        'status': 'RenormalisableThresholdPathAndLegacyC5' if baseline_c5 is not None
                  else 'RenormalisableThresholdPathOnly',
        'model': model,
        'scales_gev': {'mu_uv': float(uv.mu_gev), 'mu_F': scales.mu_f,
                       'mu_S': scales.mu_s, 'mu_low': scales.mu_low},
        'running_masses_gev': masses,
        'uv_nfev': int(trajectory.uv.nfev),
        'eft1_nfev': int(trajectory.eft1.nfev),
        'quartics_rgbeta': by_name,
        'c5_active_coupling_mapping': {mat: {'rgbeta': rg, 'matchete_over_rgbeta': -1}
                                       for mat, rg in RGBETA_BY_MAT.items()},
        'source_mapping_same_field_basis_assumed': True,
        'source_mapping_checked_this_run': False,
        'fermion_threshold_renormalisable_boundary': 'continuous tree-level parameters',
        'scalar_threshold_renormalisable_boundary': 'project to SM',
        'baseline_hierarchical_c5_included': baseline_c5 is not None,
        'legacy_baseline_c5_at_mu_s_gev_inverse': _matrix_json(baseline_c5) if baseline_c5 is not None else None,
        'legacy_baseline_neutrino_mass_at_mu_low_ev': _matrix_json(low_mnu * 1e9) if low_mnu is not None else None,
        'extra_c5_status': 'BlockedMissingExtraEFT1WilsonMatchingAndAnomalousDimensions',
        'extra_c5_at_mu_s_gev_inverse': None,
        'extra_neutrino_mass_low_ev': None,
        'complete_two_loop_prediction': False,
        'strict_per_mass_thresholds': False,
        'grouped_threshold_approximation': True,
        'note': (
            'Actual UV and intermediate scalar RGBeta flow with continuous renormalisable F boundary. '
            'Optional BASELINE uses pre-existing validated hierarchical C5 input, NOT a newly matched '
            'extended theory. The extra quartics need consistent LLSS Wilson matching at F, '
            'operator mixing and matching at S. They are NOT inserted into the baseline C5. '
            'Grouped F/S thresholds require a suitable mass hierarchy and are not individual thresholds.'
        ),
    }
    return output


def run_hierarchical_stage16(model: str, config: Mapping[str, Any],
                              uv_payload: Mapping[str, Any], eft_payload: Mapping[str, Any],
                              *, final_weinberg: Path | None = None) -> dict:
    """Evolve both real renormalisable theories and, optionally, existing baseline C5."""
    if model not in ('B_m1', 'C_m1'):
        raise ValueError('Stage16 is restricted to B/C alpha=-1 ordinary models')
    from Numerical.Pipeline import (
        run_renormalisable_t3_trajectory, continue_with_weinberg_running,
    )
    from Numerical.interfaces.CoefficientEvaluation import evaluate_final_c5_on_trajectory

    uv_state = construct_uv_state(model, config)
    scales = _threshold_scales(config, uv_state)
    _validate_payload(uv_payload, 'UV', model)
    _validate_payload(eft_payload, 'EFT1', model)
    path = run_renormalisable_t3_trajectory(
        uv_state, uv_payload, eft_payload,
        mu_fermion_threshold_gev=scales.mu_f,
        mu_scalar_threshold_gev=scales.mu_s,
        uv_save_scales_gev=np.geomspace(float(uv_state.mu_gev), scales.mu_f, 9),
        eft1_save_scales_gev=np.geomspace(scales.mu_f, scales.mu_s, 9),
        rtol=3e-8, atol=3e-12,
    )
    # Guard against crossing an unintended running mass threshold at the
    # endpoints. The UV stage itself need not have a mass-threshold event.
    _guard_running_hierarchy(path, scales)
    c5 = None
    low_mnu = None
    if final_weinberg is not None:
        input_path = Path(final_weinberg)
        if not input_path.is_file():
            raise FileNotFoundError(f'Authoritative final C5 not found: {input_path}')
        c5 = evaluate_final_c5_on_trajectory(input_path, path)
        if not np.all(np.isfinite(c5)) or not np.allclose(c5, c5.T, rtol=1e-10, atol=1e-20):
            raise ValueError('Authoritative baseline C5 is not finite and symmetric')
        final_path = continue_with_weinberg_running(path, c5, scales.mu_low)
        low_mnu = -(246.22 ** 2 / 2) * np.asarray(final_path.weinberg.K, dtype=complex)
    return _transport_summary(path, c5, low_mnu, model, config, scales)


# T3GeneralYukawaCoupledUV independent reference
t3generalyukawacoupleduv__doc = 'Fully coupled *RGBeta-coordinate* UV evolution of ordinary T3 models.\n\nAll exported beta functions (including generic complex quartics and independent\nneutral-scalar Yukawas) are dynamically packed. This intentionally does not\nmodify the legacy T3UVState/UVRunner or claim a Matchete coupling conversion.\nThe endpoint must stay above all heavy thresholds. No threshold matching.\n\nRequires the 16 opt-in general RGBeta JSON files already generated by\nHistorical Workstream-A export campaign (archived); use explicit current native beta exports.\n'

import dataclasses
import json
import math
from pathlib import Path
from typing import Any, Mapping

import numpy as np
from Numerical.running import integrate_log_ivp as solve_ivp

ROOT = Path(__file__).resolve().parents[3]
REPORTS = ROOT / 'Reports/output/workstream_a/integrated_general_yukawa_uv/native'
CONFIGS = ROOT / 'configs/benchmarks'
OUTPUT = ROOT / 'Reports/output/workstream_a/full_coupled_general_yukawa_uv'

# This catalogue matches the independently verified 16-model RG exporter.
SPECS = {
    'A_m4':(1,3,2,-4),'A_m2':(1,3,2,-2),'A_p0':(1,3,2,0),
    'B_m3':(2,2,1,-3),'B_m1':(2,2,1,-1),'B_p1':(2,2,1,1),
    'C_m3':(2,2,3,-3),'C_m1':(2,2,3,-1),'C_p1':(2,2,3,1),
    'D_m2':(3,1,2,-2),'D_p0':(3,1,2,0),'D_p2':(3,1,2,2),
    'E_m4':(3,3,2,-4),'E_m2':(3,3,2,-2),'E_p0':(3,3,2,0),'E_p2':(3,3,2,2),
}
EXTRAS = {name: ('y1Conj' if spec[3] == 0 else 'y2Conj')
          for name,spec in SPECS.items() if name[0] in 'ADE' and spec[3] in (0,-2)}
MATRIX = frozenset(('yu','yd','ye','y1','y2','MF','y1Conj','y2Conj'))
REAL = frozenset(('gY','g2','g3','lambdaH','mS1Sq','mS2Sq','lambdaS1',
                  'lambdaS2','lambdaH1','lambdaH2','lambda12',
                  'lambdaH1Adj','lambdaH2Adj','lambdaS1Adj','lambdaS2Adj',
                  'lambda12Adj','lambda12Cross'))
# The six B/C alpha=-1 optional structures and all generated quartics are
# independently registered with SelfConjugate->False.
COMPLEX = frozenset(('lambdaT3','lambdaHHdagS2S2',
                     'lambdaHHdagS1barS1bar','lambdaS1bar2S2bar2',
                     'lambdaS1barS2S2bar2','lambdaS1S1bar2S2bar',
                     'lambdaHHdagS1barS2barCross'))
BETA_CONVENTION='16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g'


def require(ok: bool, msg: str) -> None:
    if not ok: raise ValueError(msg)


def scalar(raw: Any) -> complex:
    if isinstance(raw,dict):
        require(set(raw)=={'real','imag'},'Expected scalar real/imag keys')
        z=complex(float(raw['real']),float(raw['imag']))
    else:z=complex(raw)
    require(bool(np.isfinite([z.real,z.imag]).all()),'Nonfinite scalar input')
    return z


def matrix(raw: Any) -> np.ndarray:
    if isinstance(raw,dict):
        require(set(raw)=={'real','imag'},'Expected matrix real/imag keys')
        re=np.asarray(raw['real'],dtype=float)
        im=np.asarray(raw['imag'],dtype=float)
        require(re.shape==(3,3) and im.shape==re.shape,'Expected exact 3x3 matrix')
        x=re+1j*im
    else:x=np.asarray(raw,dtype=complex)
    require(x.shape==(3,3) and bool(np.isfinite(x).all()),'Expected finite 3x3 matrix')
    return x.copy()


def kind(name: str) -> str:
    if name in MATRIX:return 'matrix'
    if name in REAL:return 'real'
    if name in COMPLEX or name.startswith('lambdaT3GeneralQ'):return 'complex'
    raise ValueError(f'Unclassified RGBeta state key {name!r}: add explicit type after source verification')


def load_case(model: str, report_dir: Path=REPORTS, config_dir: Path=CONFIGS):
    require(model in SPECS,'Unknown model '+model)
    dims=SPECS[model]
    path=report_dir/(model+'.json')
    require(path.is_file(),f'Missing RGBeta report: {path}')
    payload=json.loads(path.read_text(encoding='utf-8-sig'))
    require(isinstance(payload,dict) and payload.get('status')=='Success',f'{model}: RGBeta not successful')
    meta=payload.get('metadata',{})
    require(isinstance(meta,dict),'RGBeta metadata missing')
    for name,value in zip(('dS1','dS2','dF','alpha'),dims):
        require(meta.get(name)==value,f'{model}: wrong metadata {name}')
    require(meta.get('SharedScalar') is False and meta.get('MajoranaFermion')==(dims[3]==-1),
            f'{model}: incorrect fermion/representation metadata')
    require(meta.get('GeneralScalarStage')=='UV' and meta.get('GeneralScalarQuarticBetaBasis')=='RGBetaFullQuarticProjection',
            f'{model}: full general quartic projection missing')
    require(meta.get('ReportBetaConvention')==BETA_CONVENTION,'Unsupported beta convention')
    betas=payload.get('report_betas')
    require(isinstance(betas,dict) and set(betas)==set(payload.get('betas',{})),
            'Missing or mismatched RGBeta beta dictionaries')
    expected_extra={EXTRAS[model]} if model in EXTRAS else set()
    require(set(betas)&{'y1Conj','y2Conj'}==expected_extra,f'{model}: wrong extra-Yukawa beta keys')
    for k,v in betas.items():
        kind(k)
        require(isinstance(v,str) and v.strip() and 'BetaTerm[' not in v and '$Failed' not in v,
                f'{model}: unresolved beta {k}')
    cfg=config_dir/(f'T3_dS1_{dims[0]}_dS2_{dims[1]}_dF_{dims[2]}_alpha_'+
                    (f'm{-dims[3]}' if dims[3]<0 else f'p{dims[3]}')+'.json')
    require(cfg.is_file(),f'Missing reference configuration: {cfg}')
    config=json.loads(cfg.read_text(encoding='utf-8-sig'))
    rep=config['representation']
    require(tuple(rep[k] for k in ('d_s1','d_s2','d_f','alpha'))==dims and not rep.get('shared_scalar',False),
            'Reference representation mismatch')
    return payload,config


def prepare_state(model: str,payload:Mapping[str,Any],config:Mapping[str,Any],seed_factor:float=0.3) -> dict:
    require(math.isfinite(seed_factor) and seed_factor>=0,'Seed factor must be nonnegative finite')
    c=config['base_state']; sm=c['sm']; ordinary=c['ordinary']; state={}
    norms=[np.max(np.abs(matrix(ordinary[k]))) for k in ('y1','y2')]
    seed_norm=max(float(max(norms)),1e-6)
    seed=np.array([[1,0.2+0.15j,-0.1],[0.3,0.8,0.2j],[-0.05j,0.1,0.6]],dtype=complex)
    for name in payload['report_betas']:
        typ=kind(name)
        if name in sm:raw=sm[name]
        elif name in ordinary and ordinary[name] is not None:raw=ordinary[name]
        elif name in {'y1Conj','y2Conj'}:raw=seed_factor*seed_norm*seed
        elif name.startswith('lambdaT3GeneralQ'):raw=0j
        elif name in REAL:raw=0.
        elif name in COMPLEX:raw=0j
        else:raise ValueError(f'{model}: no input data for beta variable {name}')
        if typ=='matrix':state[name]=matrix(raw)
        elif typ=='real':
            z=scalar(raw)
            require(abs(z.imag)<=1e-14,'Real coupling '+name+' has nonzero imaginary input')
            state[name]=float(z.real)
        else:state[name]=scalar(raw)
    return state


@dataclasses.dataclass(frozen=True)
class Block:
    name:str
    kind:str
    start:int
    stop:int


class DynamicLayout:
    def __init__(self,names):
        self.blocks=[]; n=0
        for name in names:
            typ=kind(name); width={'real':1,'complex':2,'matrix':18}[typ]
            self.blocks.append(Block(name,typ,n,n+width));n+=width
        self.size=n;self.names=tuple(names)
        require(len(set(self.names))==len(self.names),'Duplicate beta names')

    def pack(self,values:Mapping[str,Any], *, beta=False) -> np.ndarray:
        require(set(values)==set(self.names),'State/beta name mismatch')
        v=np.empty(self.size,dtype=float)
        for b in self.blocks:
            if b.kind=='matrix':
                z=matrix(values[b.name]); a=np.r_[z.real.ravel(),z.imag.ravel()]
            else:
                z=scalar(values[b.name]);
                if b.kind=='real':
                    require(abs(z.imag)<=1e-10*max(1.0,abs(z.real)),
                            f'{b.name}: beta of real variable has imaginary component {z.imag}')
                    a=np.array([z.real],dtype=float)
                else:a=np.array([z.real,z.imag],dtype=float)
            v[b.start:b.stop]=a
        require(bool(np.isfinite(v).all()),'Nonfinite vector')
        return v

    def unpack(self,raw:np.ndarray)->dict:
        y=np.asarray(raw,dtype=float)
        require(y.shape==(self.size,) and bool(np.isfinite(y).all()),'Bad solver vector')
        result={}
        for b in self.blocks:
            a=y[b.start:b.stop]
            if b.kind=='matrix':result[b.name]=a[:9].reshape(3,3)+1j*a[9:].reshape(3,3)
            elif b.kind=='real':result[b.name]=float(a[0])
            else:result[b.name]=complex(*a)
        return result


def pack_derivative(layout:DynamicLayout,evaluated:dict)->np.ndarray:
    return layout.pack(evaluated,beta=True)/(16*math.pi**2)


def evaluate_betas(expressions:Mapping[str,str], values:Mapping[str,Any])->dict:
    """Evaluate exact exported InputForm using the repository parser.

    The general quartic projection can contain square-root and complex
    coefficients not present in the baseline runner. Extend only named
    elementary scalar operations, never permit arbitrary Python evaluation.
    """
    from Numerical import running as parser
    env=dict(values, I=1j, Pi=math.pi, E=math.e)

    class GeneralParser(parser._Parser):
        def call_function(self, name, args):
            funcs={'Sqrt':np.emath.sqrt,'Abs':np.abs,'Re':np.real,'Im':np.imag,
                   'Conjugate':np.conjugate,'Exp':np.exp,'Log':np.log,
                   'Sin':np.sin,'Cos':np.cos}
            if name in funcs:
                self._require_arity(name,args,1)
                return funcs[name](args[0])
            if name=='Complex':
                self._require_arity(name,args,2)
                require(not isinstance(args[0],np.ndarray) and not isinstance(args[1],np.ndarray),
                        'Complex[...] expects scalar numbers')
                return complex(args[0])+1j*complex(args[1])
            if name=='ConjugateTranspose':
                self._require_arity(name,args,1)
                return np.conjugate(args[0]).T if isinstance(args[0],np.ndarray) else np.conjugate(args[0])
            return super().call_function(name,args)

    output={}
    for key,expr in expressions.items():
        try:output[key]=GeneralParser(str(expr),env).parse()
        except Exception as exc:
            raise ValueError(f'Failed RGBeta InputForm beta {key}: {exc}') from exc
    return output


def integrate(payload:dict, initial:dict, uv:float, endpoint:float, *,
              n_save:int=9,rtol:float=1e-7,atol:float=1e-10,
              evaluator=evaluate_betas):
    require(uv>endpoint>0 and bool(np.isfinite([uv,endpoint]).all()),'Invalid scale interval')
    require(2<=n_save<=1001,'Save count out of range')
    layout=DynamicLayout(payload['report_betas'].keys())
    x0=layout.pack(initial)
    equations=payload['report_betas']
    is_majorana=bool(payload.get('metadata',{}).get('MajoranaFermion',False))
    if is_majorana:
        mf=initial['MF']
        require(np.allclose(mf,mf.T,rtol=1e-10,atol=1e-9),
                'Majorana initial mass matrix is not symmetric')
    def rhs(t,x):
        state=layout.unpack(x)
        if is_majorana:
            # Symmetric Majorana mass is a constrained subspace. Symmetrize
            # only numerical drift, and reject a genuinely non-symmetric beta.
            state['MF']=.5*(state['MF']+state['MF'].T)
        betas=evaluator(equations,state)
        if is_majorana:
            m_beta=matrix(betas['MF'])
            require(norm(m_beta-m_beta.T)<=1e-7*max(1.,norm(m_beta)),
                    'Majorana MF beta breaks complex symmetric mass constraint')
            betas['MF']=.5*(m_beta+m_beta.T)
        return pack_derivative(layout,betas)
    start_beta=rhs(math.log(uv),x0)
    require(bool(np.isfinite(start_beta).all()),'Initial nonfinite derivative')
    # Evaluate in t=ln(mu), including both endpoints.
    t_eval=np.linspace(math.log(uv),math.log(endpoint),n_save)
    sol=solve_ivp(rhs,(t_eval[0],t_eval[-1]),x0,method='DOP853',t_eval=t_eval,
                  rtol=rtol,atol=atol)
    require(sol.success and len(sol.t)==n_save,'Coupled UV ODE failed: '+str(sol.message))
    require(bool(np.isfinite(sol.y).all()),'Nonfinite integrated solution')
    if is_majorana:
        mfblock=next(b for b in layout.blocks if b.name=='MF')
        n=9
        for j in range(sol.y.shape[1]):
            x=sol.y[mfblock.start:mfblock.stop,j]
            for offset in (0,n):
                part=x[offset:offset+n].reshape(3,3)
                part[:]=.5*(part+part.T)
    return layout,sol,start_beta


def endpoint_for(config:Mapping[str,Any],values:Mapping[str,Any], *, factor:float=1.5)->tuple[float,float]:
    require(factor>1.0 and math.isfinite(factor),'Endpoint buffer must exceed 1')
    initial=float(config['base_state']['mu_gev'])
    threshold=float(config['scales']['mu_fermion_threshold_gev'])
    heavy=float(np.max(np.linalg.svd(matrix(values['MF']),compute_uv=False)))
    endpoint=factor*max(threshold,heavy)
    require(initial>endpoint>0,'UV interval invalid or no room above heavy thresholds')
    return initial,endpoint


def encode(z:Any)->dict|float:
    if isinstance(z,np.ndarray):
        return {'real':z.real.tolist(),'imag':z.imag.tolist()}
    z=complex(z)
    return {'real':float(z.real),'imag':float(z.imag)}


def norm(z:Any)->float:
    return float(np.linalg.norm(np.asarray(z,dtype=complex)))


def run_model(model:str, *, seed_factor:float=0.3, n_save:int=9,
              report_dir:Path=REPORTS, config_dir:Path=CONFIGS,
              output:Path|None=None, evaluator=evaluate_betas)->dict:
    payload,config=load_case(model,report_dir,config_dir)
    state=prepare_state(model,payload,config,seed_factor)
    initial_scale,final_scale=endpoint_for(config,state)
    layout,sol,initial_beta=integrate(payload,state,initial_scale,final_scale,
                                      n_save=n_save,evaluator=evaluator)
    end=layout.unpack(sol.y[:,-1])
    final_heavy_mass=float(np.max(np.linalg.svd(end['MF'],compute_uv=False)))
    require(final_scale>1.05*final_heavy_mass,
            f'{model}: evolved heavy mass {final_heavy_mass:.6g} GeV crosses the UV-only integration endpoint {final_scale:.6g} GeV')
    extra=EXTRAS.get(model)
    comparison=None
    if extra is not None:
        # The full model is evolved again with the extra Yukawa initially zero.
        # No assumption is made that this subspace remains RG invariant.
        zero={k:(v.copy() if isinstance(v,np.ndarray) else v) for k,v in state.items()}
        zero[extra]=np.zeros((3,3),dtype=complex)
        _,control,control_beta=integrate(payload,zero,initial_scale,final_scale,
                                         n_save=n_save,evaluator=evaluator)
        control_end=layout.unpack(control.y[:,-1])
        comparison={
            'beta_extra_at_zero_frobenius':norm(layout.unpack(control_beta*(16*math.pi**2))[extra]),
            'extra_final_zero_seed_frobenius':norm(control_end[extra]),
            'extra_final_seeded_frobenius':norm(end[extra]),
            'delta_ordinary_y1_endpoint_frobenius':norm(end['y1']-control_end['y1']),
            'delta_ordinary_y2_endpoint_frobenius':norm(end['y2']-control_end['y2']),
            'delta_MF_endpoint_frobenius_gev':norm(end['MF']-control_end['MF']),
            'delta_state_endpoint_euclidean':float(np.linalg.norm(sol.y[:,-1]-control.y[:,-1])),
            'control_nfev':int(control.nfev),
            'zero_extra_yukawa_is_not_assumed_invariant':True,
        }
    # All dimensionful and quartic couplings are part of the same RHS.
    trajectories=[]
    for j,t in enumerate(sol.t):
        value=layout.unpack(sol.y[:,j])
        trajectories.append({
            'mu_gev':float(np.exp(t)),
            'coupling_frobenius_or_absolute':{name:norm(value[name]) for name in layout.names},
            'yukawa_matrices':{k:encode(value[k]) for k in ('y1','y2',extra) if k is not None},
            'MF_matrix_gev':encode(value['MF']),
        })
    result={
        'status':'CoupledGeneralYukawaRGBetaOnlyUVPassed',
        'model':model,'dimensions_alpha':list(SPECS[model]),'extra_yukawa':extra,
        'alpha':SPECS[model][3],
        'mu_initial_gev':initial_scale,'mu_final_gev':final_scale,
        'n_coupling_blocks':len(layout.names),'real_ode_size':layout.size,
        'active_couplings':list(layout.names),'nfev':int(sol.nfev),
        'rtol':1e-7,'atol':1e-10,'seed_factor_relative_to_max_yukawa':seed_factor,
        'initial_beta_derivative_euclidean':float(np.linalg.norm(initial_beta)),
        'relative_changes':{k:float(norm(end[k]-state[k])/max(norm(state[k]),1e-30))
                            for k in ('y1','y2','MF')},
        'initial_linearized_vs_coupled_relative_error':{
            k:float(norm(end[k]-state[k] -
                         layout.unpack(initial_beta*(math.log(final_scale/initial_scale)))[k]) /
                    max(norm(end[k]-state[k]),1e-30))
            for k in ('y1','y2','MF',extra) if k is not None},
        'final_heavy_mass_max_singular_gev':final_heavy_mass,
        'endpoint_above_evolved_heavy_mass':True,
        'final_scalar_masses_sq_gev2':{'mS1Sq':float(end['mS1Sq']),
                                        'mS2Sq':float(end['mS2Sq'])},
        'final_scalar_mass_sq_positive':bool(end['mS1Sq']>0 and end['mS2Sq']>0),
        'initial_extra_matrix':encode(state[extra]) if extra else None,
        'final_extra_matrix':encode(end[extra]) if extra else None,
        'seeded_vs_zero_control':comparison,
        'sampled_trajectory':trajectories,
        'full_coupled_uv_beta_vector_evolved':True,
        'general_scalar_quartic_beta_basis':'RGBetaFullQuarticProjection',
        'basis':'RGBeta-only illustrative coordinates; legacy fitted reference numerical values used as unconverted inputs',
        'physical_matchete_rgbeta_dictionary_certified':False,
        'threshold_matching_performed':False,
        'extended_neutrino_mass_prediction_performed':False,
    }
    if output is not None:
        output.parent.mkdir(parents=True,exist_ok=True)
        temp=output.with_name(output.name+'.tmp')
        temp.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
        temp.replace(output)
    return result


def self_test():
    require(len(SPECS)==16 and len(EXTRAS)==6,'Catalogue broken')
    names=['gY','y1','y1Conj','MF','lambdaT3','lambdaT3GeneralQdemo']
    lay=DynamicLayout(names)
    a={'gY':0.4,'y1':np.eye(3)*0.01,'y1Conj':np.eye(3)*(.03+.02j),
       'MF':np.eye(3)*1e5,'lambdaT3':.1+.2j,'lambdaT3GeneralQdemo':0j}
    b=lay.unpack(lay.pack(a))
    for name in names:require(np.allclose(np.asarray(a[name]),np.asarray(b[name])),'Layout round trip '+name)
    assert lay.size==1+18*3+2*2
    for bad in ['unknownX','lambdaT3UnregisteredExtra']:
        try:kind(bad)
        except ValueError:pass
        else:raise AssertionError('Unknown coupling classification bypassed')
    for bad in [np.zeros((2,2)),np.zeros((3,3,1))]:
        try:matrix(bad)
        except ValueError:pass
        else:raise AssertionError('Invalid matrix accepted')
    try:lay.pack(dict(a,gY=1+0.01j))
    except ValueError:pass
    else:raise AssertionError('Complex real-scalar accepted')
    # Synthetic all-channel coupled system with exactly solvable trajectories.
    # This tests integration and dynamic extra beta packing, not RGBeta math.
    pilot={'report_betas':{k:'unused' for k in names}}
    def evaluator(eq,env):return {k:(16*math.pi**2)*env[k] for k in eq}
    lay2,solution,beta0=integrate(pilot,a,1000.,100.,n_save=7,evaluator=evaluator)
    expected=lay2.pack(a)*.1
    require(np.allclose(solution.y[:,-1],expected,rtol=2e-7,atol=1e-7),
            'Exact exponential ODE failed')
    require(np.allclose(beta0,lay2.pack(a)),'Derivative convention wrong')
    zero=dict(a,y1Conj=np.zeros((3,3),complex))
    _,control,_=integrate(pilot,zero,1000.,100.,n_save=3,evaluator=evaluator)
    require(np.allclose(lay2.unpack(control.y[:,-1])['y1Conj'],0),'Zero-control ODE failed')
    # On the user's repository, also test compatibility with the real
    # Numerical/running/BetaFunctions.py InputForm tokeniser.
    try:
        from Numerical import running as _native_parser
    except ModuleNotFoundError:
        print('INFO: repository InputForm parser not available in isolated test; live parser test deferred')
    else:
        samples={'sqrt':'Sqrt[2]','imag':'I*lambdaT3',
                 'complex':'Complex[0,1]*lambdaT3',
                 'trace':'Tr[Matrix[y1]]','bar':'Bar[lambdaT3]'}
        parsed=evaluate_betas(samples,{'lambdaT3':1+.5j,'y1':np.eye(3,dtype=complex)})
        require(abs(parsed['sqrt']-math.sqrt(2))<1e-12,'InputForm sqrt head failed')
        require(abs(parsed['imag']-1j*(1+.5j))<1e-12,'InputForm imaginary unit failed')
        require(abs(parsed['complex']-1j*(1+.5j))<1e-12,'InputForm Complex head failed')
        require(abs(parsed['trace']-3)<1e-12,'InputForm matrix trace failed')
        require(abs(parsed['bar']-(1-.5j))<1e-12,'InputForm conjugate failed')
    print('PASS: 16-model catalogue; 6 extras; full dynamic complex layout; real/complex negative controls; exact ODE solution')



def _v59_entry_T3GeneralYukawaCoupledUV():
    self_test()

