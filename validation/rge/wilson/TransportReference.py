"""Numerically integrate the existing EFT1 psi^2 phi^2 master Wilson RGE.

This is a numerical engine for the *specified* master-basis operator class,
NOT a physical T3 boundary adapter and NOT a proof of the complete EFT1 operator
basis. It reuses validation.rge.wilson.FixedOrderWilsonReference.calculate_master_beta
without altering any of its seven terms.

Inputs are canonical master-Weyl boundary JSON objects accepted by
load_boundary. A sequence of canonical coupling snapshots, each with the same
field/component dictionary but its own mu_gev, supplies running EFT1
renormalisable couplings. Couplings are linearly interpolated in ln(mu); supply
sufficient snapshots for an accurate interpolation. The actual coefficient
state is integrated jointly, including components induced radiatively.

The output C5 is the Weinberg component generated during EFT1, *not* an
additional contribution to append to an existing fixed-order LL result.
Finite scalar matching is deliberately NOT supplied by this module.
"""
from __future__ import annotations
import sys as _v59_sys

import argparse
from dataclasses import replace
import json
from math import log, pi
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np
from Numerical.running import integrate_log_ivp as solve_ivp

from validation.rge.wilson.MasterBoundary import BoundaryError, Context, encode_matrix, load_boundary
from validation.rge.wilson.FixedOrderWilsonReference import TERMS, calculate_master_beta, project_c5

LOOP = 1.0 / (16.0 * pi * pi)
FORMAT = "t3-master-psi2phi2-numerical-running-v1"


def _check_context_geometry(reference: Context, other: Context) -> None:
    if (reference.model != other.model or reference.nf != other.nf or
        reference.ns != other.ns or reference.leptons != other.leptons or
        reference.higgs != other.higgs or len(reference.gauge) != len(other.gauge)):
        raise BoundaryError("Changing EFT1 operator or field dictionary across snapshots")
    for (g0, a), (g1, b) in zip(reference.gauge, other.gauge):
        if len(a) != len(b):
            raise BoundaryError("Changing gauge generator count across snapshots")
        for (f0, s0), (f1, s1) in zip(a, b):
            if not (np.array_equal(f0, f1) and np.array_equal(s0, s1)):
                raise BoundaryError("Gauge generator basis changes across snapshots")
    if [name for name, _ in reference.operators] != [name for name, _ in other.operators]:
        raise BoundaryError("Changing Wilson operator source dictionary across snapshots")


def _complex_norm(x: np.ndarray) -> float:
    return float(np.linalg.norm(x.ravel()))


def solve_coupled_wilson(boundary: Mapping[str, Any],
                         snapshots: Sequence[Mapping[str, Any]], *,
                         allow_synthetic: bool = False,
                         rtol: float = 1e-7,
                         atol: float = 1e-16,
                         max_step_log: float = 0.2,
                         save_points: int = 21) -> dict[str, Any]:
    """Integrate coupled C_ijab in log(mu), including the generated HH entries.

    `boundary` and each `snapshot` must be a full canonical input accepted by
    load_boundary; each snapshot additionally contains `mu_gev`. Snapshot
    operator coefficients are checked for identity only, never used as new
    Wilson initial conditions. Ordered snapshots must span [muS, muF].

    At one-loop in the Wilson beta itself the generated Weinberg component
    automatically includes gamma_55*C5; adding a separate leading log is wrong.
    """
    ctx = load_boundary(boundary, allow_synthetic=allow_synthetic)
    if not (len(snapshots) >= 2 and 2 <= save_points <= 1001 and
            np.isfinite(rtol) and rtol > 0 and np.isfinite(atol) and atol > 0 and
            np.isfinite(max_step_log) and max_step_log > 0):
        raise ValueError("Require >=2 coupling snapshots and positive solver controls")

    points = []
    for k, raw in enumerate(snapshots):
        if not isinstance(raw, Mapping):
            raise BoundaryError("Each trajectory snapshot must be a JSON object")
        mu = float(raw.get("mu_gev", float("nan")))
        if not np.isfinite(mu) or mu <= 0:
            raise BoundaryError(f"Invalid coupling snapshot scale at {k}")
        other = load_boundary(raw, allow_synthetic=allow_synthetic)
        _check_context_geometry(ctx, other)
        points.append((log(mu), other))
    points.sort(key=lambda pair: pair[0])
    ts = np.array([p[0] for p in points], float)
    if np.any(np.diff(ts) <= 0):
        raise BoundaryError("Duplicate coupling scales")
    t0, t1 = log(ctx.mu_f), log(ctx.mu_s)
    if ts[0] > t1 + 1e-12 or ts[-1] < t0 - 1e-12:
        raise BoundaryError("Coupling trajectory does not span mu_F to mu_S")
    if abs(ts[0]-t1)>1e-10 or abs(ts[-1]-t0)>1e-10:
        raise BoundaryError("Require endpoint coupling snapshots exactly at mu_S and mu_F")

    # The interpolation is on the actual running tensor data, not endpoint
    # freezing. The fixed representation generators must not be interpolated.
    yukawas = np.stack([item.yukawa for _, item in points])
    quartics = np.stack([item.quartic for _, item in points])
    gs = np.asarray([[g for g, _ in item.gauge] for _, item in points], float)
    source_tensors = [c for _, c in ctx.operators]
    c0 = sum(source_tensors, np.zeros((ctx.nf, ctx.nf, ctx.ns, ctx.ns), complex))
    shape = c0.shape
    n = c0.size
    if not np.isfinite(c0).all():
        raise BoundaryError("Nonfinite initial Wilson coefficients")
    if not np.allclose(c0, c0.swapaxes(0,1), rtol=1e-11, atol=1e-25) or not np.allclose(
            c0, c0.swapaxes(2,3), rtol=1e-11, atol=1e-25):
        raise BoundaryError("Master Wilson boundary must be pairwise symmetric")

    def evaluate(t: float) -> Context:
        i = min(max(int(np.searchsorted(ts, t, side="right") - 1), 0), len(ts)-2)
        fraction = (t-ts[i])/(ts[i+1]-ts[i])
        y = yukawas[i] + fraction*(yukawas[i+1]-yukawas[i])
        q = quartics[i] + fraction*(quartics[i+1]-quartics[i])
        couplings = gs[i] + fraction*(gs[i+1]-gs[i])
        sectors = tuple((float(g), ctx.gauge[j][1]) for j, g in enumerate(couplings))
        return replace(ctx, yukawa=y, quartic=q, gauge=sectors)

    def unpack(v: np.ndarray) -> np.ndarray:
        return (v[:n] + 1j*v[n:]).reshape(shape)

    def rhs(t: float, v: np.ndarray) -> np.ndarray:
        c = unpack(v)
        beta = sum(calculate_master_beta(evaluate(t), c).values(), np.zeros(shape, complex))
        if not np.isfinite(beta).all():
            raise FloatingPointError("Nonfinite Wilson beta during EFT1 evolution")
        deriv = LOOP*beta.ravel()
        return np.concatenate((deriv.real, deriv.imag))

    y0 = np.concatenate((c0.real.ravel(), c0.imag.ravel()))
    teval = np.linspace(t0, t1, save_points)
    solution = solve_ivp(rhs, (t0, t1), y0, method="DOP853", t_eval=teval,
                         rtol=rtol, atol=atol, max_step=max_step_log)
    if not solution.success or not np.isfinite(solution.y).all():
        raise RuntimeError(f"EFT1 Wilson ODE failed: {solution.message}")

    final = unpack(solution.y[:,-1])
    c5_initial, _, _ = project_c5(c0, ctx)
    c5_final, ward, symmetric = project_c5(final, ctx)
    beta0 = sum(calculate_master_beta(evaluate(t0), c0).values(), np.zeros(shape, complex))
    c5_beta0, _, _ = project_c5(beta0, ctx)
    leading_log = LOOP * (t1-t0) * c5_beta0
    trajectory = []
    for k, t in enumerate(solution.t):
        matrix, projection_residual, symmetry_residual = project_c5(
            unpack(solution.y[:,k]), ctx)
        trajectory.append({"mu_gev": float(np.exp(t)),
                           "C5_component_gev_inverse": encode_matrix(matrix),
                           "weinberg_projection_residual": projection_residual,
                           "flavour_symmetry_residual": symmetry_residual})
    return {
        "format": FORMAT, "model": ctx.model,
        "authority": ctx.authority,
        "status": "MasterPsi2Phi2NumericalSolved_NotCompleteEFT1OperatorBasis",
        "scales_gev": {"mu_F":ctx.mu_f, "mu_S":ctx.mu_s},
        "solver": {"success":bool(solution.success), "message":str(solution.message),
                   "method":"DOP853", "nfev":int(solution.nfev),
                   "rtol":rtol, "atol":atol, "max_step_log":max_step_log},
        "operator_shape":list(shape), "operator_sources":[name for name,_ in ctx.operators],
        "running_couplings_from_snapshots":len(points),
        "wilson_boundary_norm":_complex_norm(c0),
        "wilson_endpoint_norm":_complex_norm(final),
        "wilson_pair_symmetry_residual":max(
            float(np.max(np.abs(final-final.swapaxes(0,1)))),
            float(np.max(np.abs(final-final.swapaxes(2,3))))),
        "C5_initial_component_gev_inverse":encode_matrix(c5_initial),
        "C5_at_muS_component_gev_inverse":encode_matrix(c5_final),
        "C5_change_numerical_gev_inverse":encode_matrix(c5_final-c5_initial),
        "C5_fixed_couplings_leading_log_gev_inverse":encode_matrix(leading_log),
        "C5_numerical_minus_LL_norm":_complex_norm((c5_final-c5_initial)-leading_log),
        "weinberg_projection_residual":ward,
        "flavour_symmetry_residual":symmetric,
        "trajectory":trajectory,
        "scope": {
            "rge_equation":"Aebischer et al. 2512.16890 eq (4.85), existing seven-term code",
            "integrates_entire_psi2phi2_master_tensor":True,
            "renormalisable_couplings_are_running":True,
            "other_dimension_five_operator_classes_closed":False,
            "physical_matchete_to_master_normalization_certified":False,
            "scalar_matching_performed":False,
            "one_loop_hard_matching_performed":False,
            "add_existing_fixed_order_leading_log":False,
        },
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--boundary", type=Path, required=True)
    ap.add_argument("--coupling-trajectory", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--allow-synthetic", action="store_true")
    ap.add_argument("--rtol", type=float, default=1e-7)
    ap.add_argument("--atol", type=float, default=1e-16)
    ap.add_argument("--max-step-log", type=float, default=0.2)
    a = ap.parse_args(argv)
    if a.output.exists():
        raise FileExistsError(f"Refusing to overwrite historical output: {a.output}")
    boundary = json.loads(a.boundary.read_text(encoding="utf-8-sig"))
    payload = json.loads(a.coupling_trajectory.read_text(encoding="utf-8-sig"))
    if not isinstance(payload, list):
        raise BoundaryError("Coupling trajectory JSON must be a list of canonical snapshots")
    result = solve_coupled_wilson(boundary, payload, allow_synthetic=a.allow_synthetic,
                                  rtol=a.rtol, atol=a.atol, max_step_log=a.max_step_log)
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(f"{result['model']}: master Wilson ODE succeeded; nfev={result['solver']['nfev']}; {a.output}")
    return 0

# Independent sampled A(-4) transport in addition to canonical snapshot ODE
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping
import json
import math

import numpy as np
from Numerical.running import integrate_log_ivp as solve_ivp

from Numerical.matching.FermionMatching import (
    SourceBridgeError, embed_formal_source, load_formal_source,
)

A4_LOOP = 1.0 / (16.0 * math.pi**2)


@dataclass
class Aminus4Trajectory:
    """Existing sampled *running* renormalizable EFT1 tensors."""
    t: np.ndarray
    mu: np.ndarray
    y: np.ndarray
    quartic: np.ndarray
    fermion_labels: tuple[str, ...]
    scalar_labels: tuple[str, ...]
    couplings: tuple[dict, ...]
    gauge: dict[str, tuple[tuple[np.ndarray, np.ndarray], ...]]

    @classmethod
    def load(cls, npz_path: str | Path, json_path: str | Path | None = None):
        p = Path(npz_path)
        doc = json.loads(Path(json_path or p.with_name('A_m4_eft1_tensor_basis.json'))
                         .read_text(encoding='utf-8-sig'))
        if doc.get('model') != 'A_-4' or doc.get('both_heavy_scalars_active_until_mu_s') is not True:
            raise SourceBridgeError('Expected A(-4) EFT1 with both heavy scalars present')
        if doc.get('matchete_scalar_and_Wilson_basis_map_certified') is not False:
            raise SourceBridgeError('Unexpected change to native basis certification: re-audit')
        from validation.rge.wilson.Aminus4EFT1Couplings import F_LABELS, S_LABELS
        flabels = tuple(doc.get('fermion_basis', []))
        slabels = tuple(doc.get('real_scalar_basis', []))
        if flabels != F_LABELS or slabels != S_LABELS:
            raise SourceBridgeError('Running tensor point has incompatible label order')
        with np.load(p, allow_pickle=False) as data:
            mu = np.asarray(data['mu_gev'], dtype=float)
            Y = np.asarray(data['Y'], dtype=np.complex128)
            L = np.asarray(data['lambda4'], dtype=np.complex128)
            gauge = {}
            for kind, n in (('SU2', 3), ('U1', 1), ('SU3', 8)):
                f = np.asarray(data[f'generator_{kind}_fermion'], dtype=np.complex128)
                s = np.asarray(data[f'generator_{kind}_scalar'], dtype=np.complex128)
                if f.shape != (n, 45, 45) or s.shape != (n, 12, 12):
                    raise SourceBridgeError(f'Invalid {kind} generator dimensions')
                gauge[kind] = tuple((f[i], s[i]) for i in range(n))
        if mu.ndim != 1 or len(mu) < 3 or np.any(mu <= 0) or not np.isfinite(mu).all():
            raise SourceBridgeError('Invalid EFT1 sample scales')
        if Y.shape != (len(mu), 45, 45, 12) or L.shape != (len(mu), 12, 12, 12, 12):
            raise SourceBridgeError('Running Yukawa/quartic tensor shapes mismatch')
        if not np.isfinite(Y).all() or not np.isfinite(L).all():
            raise SourceBridgeError('Nonfinite EFT1 tensor')
        rows = doc.get('running_couplings')
        if not isinstance(rows, list) or len(rows) != len(mu):
            raise SourceBridgeError('Missing running EFT1 gauge coupling rows')
        order = np.argsort(np.log(mu))
        if np.any(np.diff(mu[order]) <= 0):
            raise SourceBridgeError('Duplicate EFT1 sample scales')
        for row in rows:
            for key in ('g2', 'gY', 'g3'):
                if key not in row or not np.isfinite(row[key]) or row[key] <= 0:
                    raise SourceBridgeError('Invalid running gauge coupling ' + key)
        return cls(np.log(mu[order]), mu[order], Y[order], L[order],
                   flabels, slabels, tuple(rows[int(i)] for i in order), gauge)

    def context(self, mu: float, mu_f: float, mu_s: float):
        """Interpolate full renormalizable tensors in t=ln(mu); no extrapolation."""
        from validation.rge.wilson.MasterBoundary import Context
        t = math.log(float(mu))
        eps = 1e-12
        if t < self.t[0] - eps or t > self.t[-1] + eps:
            raise SourceBridgeError('Wilson query lies outside EFT1 running interval')
        t = float(np.clip(t, self.t[0], self.t[-1]))
        hi = int(np.searchsorted(self.t, t, side='right'))
        if hi == 0:
            lo = hi = 0
        elif hi == len(self.t):
            lo = hi = len(self.t) - 1
        else:
            lo = hi - 1
        f = 0.0 if lo == hi else (t - self.t[lo]) / (self.t[hi] - self.t[lo])
        Y = (1-f)*self.y[lo] + f*self.y[hi]
        L = (1-f)*self.quartic[lo] + f*self.quartic[hi]
        coupling = {key: (1-f)*self.couplings[lo][key] + f*self.couplings[hi][key]
                    for key in ('gY','g2','g3')}
        sectors = tuple((coupling[name], self.gauge[kind]) for name, kind in
                        (('g2','SU2'),('gY','U1'),('g3','SU3')))
        fm = {x:i for i,x in enumerate(self.fermion_labels)}
        leptons = tuple((fm[f'L[{p},1]'], fm[f'L[{p},2]']) for p in (1,2,3))
        return Context('A_-4', 45, 12, leptons, (0,1,2,3),
                       mu_f, mu_s, Y, L, sectors, (), 'synthetic', {})



def integrate_master_tensor(initial: np.ndarray, context_at_mu, mu_f: float,
                            mu_s: float, *, rtol: float = 1e-6,
                            atol: float = 1e-18, max_step_log: float = 0.75
                            ) -> tuple[np.ndarray, dict]:
    """Integrate the FULL master tensor with running context, no fixed-order log.

    Generic low-level solver: inputs are not declared physical by this function.
    The tensor is transported all at once, so C_LLSS self-running and generated
    C_LLHH are included within the chosen psi^2 phi^2 operator class.
    """
    initial = np.asarray(initial, dtype=np.complex128)
    if initial.ndim != 4 or initial.shape[0] != initial.shape[1] or initial.shape[2] != initial.shape[3]:
        raise SourceBridgeError('Full master tensor must be (nf,nf,ns,ns)')
    if not np.isfinite(initial).all() or not 0 < mu_s < mu_f:
        raise SourceBridgeError('Nonfinite initial tensor or invalid threshold ordering')
    if not (0 < rtol < 1 and 0 < atol < 1 and max_step_log > 0):
        raise SourceBridgeError('Invalid integration tolerances/step')
    from validation.rge.wilson.FixedOrderWilsonReference import calculate_master_beta
    shape = initial.shape
    calls = 0

    def rhs(t, packed):
        nonlocal calls
        calls += 1
        ctx = context_at_mu(math.exp(t))
        terms = calculate_master_beta(ctx, packed.reshape(shape))
        if len(terms) != 7:
            raise SourceBridgeError('Expected exactly seven master beta terms')
        val = A4_LOOP * sum(terms.values())
        if val.shape != shape or not np.isfinite(val).all():
            raise SourceBridgeError('Malformed/nonfinite master beta')
        return val.reshape(-1)

    sol = solve_ivp(rhs, (math.log(mu_f), math.log(mu_s)), initial.ravel(),
                    method='DOP853', rtol=rtol, atol=atol,
                    max_step=max_step_log)
    if not sol.success or not np.isfinite(sol.y[:, -1]).all():
        raise SourceBridgeError(f'Wilson ODE failed: {sol.message}')
    return sol.y[:, -1].reshape(shape), {
        'solver':'DOP853_complex', 'rhs_calls':calls, 'nfev':int(sol.nfev),
        'relative_tolerance':rtol,'absolute_tolerance':atol,
        'one_loop_beta_terms':7, 'renormalizable_couplings_running':True,
    }


def transport(
    source_npz: str | Path,
    couplings_npz: str | Path,
    *, couplings_json: str | Path | None = None,
    heavy_source_from_rgbeta: np.ndarray | None = None,
    spinor_signed_factor: float | None = None,
    allow_formal_identity: bool = False,
    rtol: float = 1e-6, atol: float = 1e-18,
    max_step_log: float = 0.75,
) -> tuple[dict, np.ndarray]:
    """Integrate all master psi^2 phi^2 components to common scalar threshold.

    No implied physical normalization: all results are PROVISIONAL even when
    a map/factor is supplied, pending independent evidence and operator closure.
    """
    if heavy_source_from_rgbeta is None and not allow_formal_identity:
        raise SourceBridgeError('Explicit native-to-RGBeta scalar map required; '
                                'use allow_formal_identity ONLY for a diagnostic')
    if spinor_signed_factor is None and not allow_formal_identity:
        raise SourceBridgeError('Explicit GammaCC/Weyl signed factor required')
    if not (0 < rtol < 1 and 0 < atol < 1 and max_step_log > 0):
        raise SourceBridgeError('Invalid integration tolerances/step')
    src = load_formal_source(source_npz, model='A_-4')
    tr = Aminus4Trajectory.load(couplings_npz, couplings_json)
    mu_f = src.mu_f_gev
    mu_s = float(tr.mu[0])
    if abs(math.log(mu_f) - tr.t[-1]) > 1e-7 or not 0 < mu_s < mu_f:
        raise SourceBridgeError('F boundary and renormalizable EFT1 trajectory do not meet')
    initial, emb = embed_formal_source(
        src.raw, model='A_-4', fermion_labels=tr.fermion_labels,
        scalar_labels=tr.scalar_labels,
        heavy_source_from_target=heavy_source_from_rgbeta,
        spinor_signed_factor=spinor_signed_factor,
    )
    from validation.rge.wilson.FixedOrderWilsonReference import project_c5
    shape = initial.shape
    final, solver = integrate_master_tensor(
        initial, lambda mu: tr.context(mu, mu_f, mu_s), mu_f, mu_s,
        rtol=rtol, atol=atol, max_step_log=max_step_log)
    fermion_sym = float(np.max(abs(final - final.swapaxes(0,1))))
    scalar_sym = float(np.max(abs(final - final.swapaxes(2,3))))
    ctx = tr.context(mu_s, mu_f, mu_s)
    c5, ward, flavour_sym = project_c5(final, ctx)
    output = {
        'status': 'ProvisionalFullMasterTensorODE_NotPhysicalPrediction',
        'model': 'A_-4', 'mu_F_gev': mu_f, 'mu_S_gev': mu_s,
        'hierarchy': 'UV -> all fermions out -> EFT1(S1,S2) -> [all scalars later] -> SMEFT',
        'success': True, **solver,
        'master_tensor_shape': list(shape),
        'formal_source_bridge': emb,
        'C5_LLHH_formal_gev_inverse': {'real': c5.real.tolist(), 'imag': c5.imag.tolist()},
        'weinberg_LLHH_absolute_ward_residual': float(ward),
        'flavour_symmetry_absolute_residual': float(flavour_sym),
        'master_fermion_pair_absolute_residual': fermion_sym,
        'master_scalar_pair_absolute_residual': scalar_sym,
        'gamma_cc_to_weyl_normalization_certified': False,
        'matchete_to_rgbeta_scalar_map_certified': False,
        'full_dimension_five_operator_closure_verified': False,
        'finite_joint_scalar_matching_included': False,
        'SMEFT_running_included': False,
        'physical_neutrino_mass_claimed': False,
        'leading_log_must_not_be_added_again': True,
        'warning': 'Formal transport only. Missing independent GammaCC/Weyl factor and native-to-RGBeta SU(2) CG/basis verification.',
    }
    return output, final



# wilson_evolution independent reference
wilsonevolution__doc = 'Independent validation calculations: wilson evolution.\n\nOriginal source-specific checks and their acceptance gates remain distinct.\n'

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import hashlib
from pathlib import Path
import sys
from Numerical.running.Wilson import MODELS
from Numerical.running.Wilson import boundary_coordinates
from Numerical.running.Wilson import aggregate_source_coordinates
from Numerical.running.Wilson import digest
from Numerical.running.Wilson import evolve_given_gamma
from Numerical.running.Wilson import read_json
from Numerical.running.Wilson import save_json
from Numerical.running.Wilson import tag
from Numerical.running.Wilson import verify_batch
from validation.rge.mixed_wilson_tensors import generalt3wilsonpolynomialbatch__FORMAT as wilsonevolution__FORMAT
from validation.rge.mixed_wilson_tensors import STATUS
from validation.rge.mixed_wilson_tensors import build_polynomial_bridge
from validation.rge.mixed_wilson_tensors import master_weinberg_polynomial_check

# RunT3GeneralWilsonEvolution reference
runt3_general_wilson_evolution_ROOT=Path(__file__).resolve().parents[3]
runt3_general_wilson_evolution_DEFAULT_INPUT=Path('output/general_observable/ordered_wilson_tensor_v3')
runt3_general_wilson_evolution_DEFAULT_OUTPUT=Path('output/general_observable/wilson_eft1_evolution_preflight_v1')


def resolve(path:Path) -> Path:
    return path.resolve() if path.is_absolute() else (runt3_general_wilson_evolution_ROOT/path).resolve()


def run(args:argparse.Namespace) -> int:
    inp=resolve(args.boundary_root)
    out=resolve(args.output_root)
    inspected=verify_batch(inp)
    selection=MODELS if args.all else (args.model,)
    rows=[]
    for model in selection:
        info=inspected[model]
        row={k:v for k,v in info.items() if k not in ('coordinates','initial')}
        raw=read_json(Path(info['tensor_file']))
        source_labels,source_values,_=boundary_coordinates(raw,model)
        combined_labels,combined_values=aggregate_source_coordinates(source_labels,source_values)
        combined_path=out/tag(model)/'summed_ordered_boundary.json'
        save_json(combined_path, {
            'format':'t3-summed-ordered-source-wilson-boundary-v1',
            'model':model,'ordered_tensor_sha256':info['tensor_sha256'],
            'mu_F_gev':info['mu_F_gev'],
            'coordinate_basis':'ordered_Matchete_real_components_with_flavour',
            'coordinates':combined_labels,
            'real':combined_values.real.tolist(),
            'imag':combined_values.imag.tolist(),
            'uncombined_source_coordinate_count':len(source_labels),
            'combined_coordinate_count':len(combined_labels),
            'canonical_C_ijab_normalization_certified':False,
            'physical_eft1_wilson_running_certified':False,
        })
        row['summed_ordered_boundary_file']=str(combined_path)
        row['summed_ordered_coordinate_count']=len(combined_labels)
        if args.mode=='preflight':
            row['status']='BoundaryVerifiedGammaNotSupplied'
            row['full_gamma_available']=False
            if args.emit_coordinates:
                save_json(out/tag(model)/'gamma_basis_requirements.json',{
                    'format':'t3-gamma-coordinate-requirements-v1',
                    'model':model,
                    'ordered_tensor_sha256':info['tensor_sha256'],
                    'mu_F_gev':info['mu_F_gev'],
                    'source_coordinates':combined_labels,
                    'source_term_coordinates_combined_by_exact_order':True,
                    'closure_coordinates_must_be_supplied_by_gamma_source':True,
                    'gamma_matrix_derived':False,
                })
        else:
            source=resolve(args.gamma_root)/tag(model)/'gamma.json'
            try:
                if not source.is_file():
                    raise FileNotFoundError(f'Gamma source not found: {source}')
                g=read_json(source)
                raw=read_json(Path(info['tensor_file']))
                result=evolve_given_gamma(raw,model,info['tensor_sha256'],g,
                                         npoints=args.points,max_dim=args.max_gamma_dim)
                save_json(out/tag(model)/'conditional_gamma_running.json',result)
                row.update({'status':result['status'],
                            'gamma_sha256':digest(source),
                            'closure_zero_initial_coordinates':result['closure_zero_initial_coordinates'],
                            'relative_change':result['relative_change'],
                            'trajectory_file':str(out/tag(model)/'conditional_gamma_running.json')})
            except (FileNotFoundError,KeyError,ValueError,RuntimeError,TypeError) as exc:
                row.update({'status':'GammaBlocked','reason':f'{type(exc).__name__}: {exc}'})
        rows.append(row)
        print(f"{model}: {row['status']}"+(f"; {row['reason']}" if 'reason' in row else ''),flush=True)
    summary={'format':'t3-all16-ordered-wilson-gamma-handoff-v1',
             'mode':args.mode,
             'status':('VerifiedBoundaryPreflightNoGamma' if args.mode=='preflight'
                       else 'ConditionalGammaTransport' if all(x['status']=='ConditionalExplicitGammaNumericalTransport' for x in rows)
                       else 'ConditionalGammaIncomplete'),
             'selected_model_count':len(selection),
             'verified_complete_16_model_boundary':True,
             'conditional_gamma_evolved_count':sum(r['status']=='ConditionalExplicitGammaNumericalTransport' for r in rows),
             'blocked_gamma_count':sum(r['status']=='GammaBlocked' for r in rows),
             'physical_eft1_wilson_running_certified':False,
             'canonical_wilson_normalization_certified':False,
             'scalar_threshold_c5_computed':False,
             'results':rows}
    save_json(out/'summary.json',summary)
    print(f"Verified matching tensors: 16/16; conditional gamma evolved: {summary['conditional_gamma_evolved_count']}/{len(selection)}; gamma blocked: {summary['blocked_gamma_count']}; physical EFT1 running: NOT CERTIFIED")
    return 1 if summary['blocked_gamma_count'] else 0


def runt3_general_wilson_evolution_main(argv:list[str]|None=None) -> int:
    ap=argparse.ArgumentParser(description='Inspect all 16 ordered T3 Wilson boundaries; conditionally evolve exact gamma.\n\nBy default, only preflight is performed: it never manufactures a gamma matrix.\nUse --mode evolve --gamma-root <directory> only with independently supplied\nfull gamma samples in the exact ordered-source basis.\n\nExample:\n python -X utf8 -m validation.rge.wilson.TransportReference RunT3GeneralWilsonEvolution --all --mode preflight\n')
    choice=ap.add_mutually_exclusive_group(required=True)
    choice.add_argument('--all',action='store_true')
    choice.add_argument('--model',choices=MODELS)
    ap.add_argument('--mode',choices=('preflight','evolve'),default='preflight')
    ap.add_argument('--boundary-root',type=Path,default=runt3_general_wilson_evolution_DEFAULT_INPUT)
    ap.add_argument('--output-root',type=Path,default=runt3_general_wilson_evolution_DEFAULT_OUTPUT)
    ap.add_argument('--gamma-root',type=Path)
    ap.add_argument('--points',type=int,default=41)
    ap.add_argument('--max-gamma-dim',type=int,default=2500)
    ap.add_argument('--emit-coordinates',action='store_true')
    args=ap.parse_args(argv)
    if args.mode=='evolve' and args.gamma_root is None:
        ap.error('--mode evolve requires --gamma-root; no gamma is inferred')
    try:return run(args)
    except (OSError,ValueError,KeyError,TypeError) as exc:
        print('BLOCKED: '+f'{type(exc).__name__}: {exc}',file=sys.stderr)
        return 2

# RunT3GeneralWilsonPolynomialBatch reference
runt3_general_wilson_polynomial_batch_ROOT = Path(__file__).resolve().parents[3]
runt3_general_wilson_polynomial_batch_DEFAULT_INPUT = Path('output/general_observable/ordered_wilson_tensor_v3')
runt3_general_wilson_polynomial_batch_DEFAULT_OUTPUT = Path('output/general_observable/general_wilson_polynomial_batch_v1')


def absolute(path: Path) -> Path:
    return path.resolve() if path.is_absolute() else (runt3_general_wilson_polynomial_batch_ROOT / path).resolve()


def verified_source_path(model: str, payload: dict, input_root: Path) -> Path:
    directory = input_root / tag(model)
    if model in ('B_-1','C_-1'):
        path = directory / 'source_flavour.json'
        if not path.is_file():
            raise FileNotFoundError(f'{model}: missing native matched source_flavour.json')
    else:
        raw = payload.get('source_boundary')
        if not isinstance(raw, str) or not raw:
            raise ValueError(f'{model}: missing original Matchete boundary path')
        path = absolute(Path(raw))
        if not path.is_file():
            raise FileNotFoundError(f'{model}: original source boundary missing: {path}')
        if digest(path) != payload.get('source_boundary_sha256'):
            raise ValueError(f'{model}: original source boundary SHA-256 mismatch')
    return path


def runt3_general_wilson_polynomial_batch_main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description='Generic all-16 Matchete -> symmetric polynomial Wilson-coordinate bridge.\n\nRead-only source inputs. Output is not physical matching normalization or EFT1\nWilson running; no gamma matrices are invented.\n\n  python -X utf8 -m validation.rge.wilson.TransportReference RunT3GeneralWilsonPolynomialBatch --all\n')
    selector = ap.add_mutually_exclusive_group(required=True)
    selector.add_argument('--all', action='store_true')
    selector.add_argument('--models', help='Comma-separated subset (for diagnostics)')
    ap.add_argument('--boundary-root', type=Path, default=runt3_general_wilson_polynomial_batch_DEFAULT_INPUT)
    ap.add_argument('--output-root', type=Path, default=runt3_general_wilson_polynomial_batch_DEFAULT_OUTPUT)
    ap.add_argument('--skip-master-check', action='store_true',
                    help='Fixture-only: omit one-generation master Weinberg check')
    args = ap.parse_args(argv)
    if args.all:
        chosen = MODELS
    else:
        chosen = tuple(x.strip() for x in args.models.split(',') if x.strip())
        if not chosen or len(set(chosen)) != len(chosen) or not set(chosen) <= set(MODELS):
            ap.error('Unknown/duplicate model selection')
    src = absolute(args.boundary_root)
    out = absolute(args.output_root)
    if out == src or src in out.parents or out in src.parents:
        ap.error('Output and input must be distinct non-nested directories')
    try:
        checked = verify_batch(src)  # require full verified v3 input even for subsets
        master = None if args.skip_master_check else master_weinberg_polynomial_check()
    except (OSError, ValueError, KeyError, RuntimeError, ImportError) as exc:
        print(f'BLOCKED: {type(exc).__name__}: {exc}', file=sys.stderr)
        return 2
    reports = []
    for model in chosen:
        try:
            original_file = src / tag(model) / 'ordered_tensor.json'
            payload = read_json(original_file)
            source_file = verified_source_path(model, payload, src)
            source = read_json(source_file)
            bridge = build_polynomial_bridge(model, payload, source)
            bridge.update({
                'ordered_boundary_sha256':digest(original_file),
                'operator_source_sha256':digest(source_file),
                'operator_source_file':str(source_file),
            })
            path = out / tag(model) / 'polynomial_bridge.json'
            save_json(path, bridge)
            row = {'model':model, 'status':bridge['status'],
                   'source_PL_term_count':bridge['source_PL_term_count'],
                   'independent_symmetric_coordinate_count':bridge['independent_symmetric_coordinate_count'],
                   'polynomial_relative_error':bridge['polynomial_identity']['relative_monomial_difference'],
                   'flavour_permutation_histogram':bridge['flavour_permutation_histogram'],
                   'ordered_boundary_sha256':checked[model]['tensor_sha256'],
                   'output_file':str(path)}
        except (OSError, ValueError, TypeError, KeyError, IndexError, RuntimeError) as exc:
            row = {'model':model, 'status':'Blocked', 'reason':f'{type(exc).__name__}: {exc}'}
            save_json(out / tag(model) / 'error.json', row)
        reports.append(row)
        print(f'{model}: {row["status"]}', flush=True)
        save_json(out / 'summary.json', {
            'format':wilsonevolution__FORMAT,
            'status':('PolynomialBatchVerified_NoSpinorNormalization'
                      if len(reports)==len(chosen) and all(r['status']==STATUS for r in reports)
                      else 'PartialOrBlocked'),
            'models_requested':len(chosen),
            'models_verified':sum(r['status']==STATUS for r in reports),
            'models_blocked':sum(r['status']=='Blocked' for r in reports),
            'full_16_model_run':args.all,
            'master_weinberg_internal_polynomial_check':master,
            'matchete_to_master_spinor_normalization_certified':False,
            'physical_eft1_wilson_rge_computed':False,
            'results':reports,
        })
    n = sum(r['status']==STATUS for r in reports)
    print(f'Polynomial coordinate bridges: {n}/{len(chosen)}; '
          'physical Matchete spinor normalization and EFT1 running: NOT CERTIFIED')
    return 0 if n==len(chosen) else 2


def wilsonevolution__main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('RunT3GeneralWilsonEvolution', 'RunT3GeneralWilsonPolynomialBatch')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.wilson.TransportReference <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'RunT3GeneralWilsonEvolution':
        raise SystemExit(runt3_general_wilson_evolution_main())
    elif check == 'RunT3GeneralWilsonPolynomialBatch':
        raise SystemExit(runt3_general_wilson_polynomial_batch_main())
    return 0



def _v59_entry_wilson_evolution():
    raise SystemExit(wilsonevolution__main())


if __name__ == "__main__":
    raise SystemExit(main())

