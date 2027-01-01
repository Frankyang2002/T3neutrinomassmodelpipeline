"""Canonical Wilson tensor evolution and source gamma compatibility API."""
from __future__ import annotations
from Numerical.running.SourceWilson import (
    LOOP, _matrix, validate_gamma, _solve_explicit_complex_linear, evolve_explicit_gamma, FORMAT, STATUS, GAMMA_FORMAT, MODELS, tag, read_json, digest, save_json, _finite_matrix, boundary_coordinates, aggregate_source_coordinates, verify_batch, extend_to_gamma_basis, evolve_given_gamma, REAL_LINEAR_FORMAT, EQUATION, BASIS, parse_sparse_matrix, encode_sparse_matrix, validate_real_linear_source, evolve_real_linear,
)
from Numerical.running.WilsonBeta import (
    Couplings, TERMS, _finite, check_gauge_basis, collinear, master_beta,
    total_beta, light_beta, candidate_beta, six_term_beta,
)
import math
from typing import Any, Mapping
import numpy as np
from Numerical.running.IVP import integrate_log_ivp as solve_ivp
from scipy.sparse import coo_matrix, csr_matrix
from hashlib import sha256
from pathlib import Path
import json

# Canonical master tensor evolution
# Reference tensor contractions and the legacy quartic-only evolution.
#
# The unstarred crossed formula is not verified for general complex inputs.
# The numerical solver uses this evolution only with zero gauge and Yukawa
# vertices. The restricted light flow has its own checked implementation.
from dataclasses import dataclass
from math import log, pi
from typing import Any, Mapping, Sequence

import numpy as np
from Numerical.running.IVP import integrate_log_ivp as solve_ivp



def interval(log_scales, t):
    """Return the bracketing index and raw weight on an ascending grid."""
    i = int(np.searchsorted(log_scales, t, side="right")) - 1
    i = min(max(i, 0), len(log_scales) - 2)
    return i, (t - log_scales[i]) / (log_scales[i + 1] - log_scales[i])



@dataclass(frozen=True)
class TensorBasis:
    nf: int
    ns: int
    leptons: tuple[tuple[int, int], ...]  # 0-based (nu,charged), 3 generations
    higgs: tuple[int, int, int, int]       # 0-based (Re+, Im+, Re0, Im0)

    def __post_init__(self):
        if self.nf < 6 or self.ns < 4 or len(self.leptons) != 3 or len(self.higgs) != 4:
            raise ValueError("Require 3-generation leptons and four Higgs real components")
        fi = [x for pair in self.leptons for x in pair]
        if len(set(fi)) != 6 or not all(0 <= x < self.nf for x in fi):
            raise ValueError("Invalid lepton component map")
        if len(set(self.higgs)) != 4 or not all(0 <= x < self.ns for x in self.higgs):
            raise ValueError("Invalid Higgs component map")

    @property
    def independent_size(self):
        return (self.nf * (self.nf + 1)//2) * (self.ns * (self.ns + 1)//2)


class SymmetricCoordinates:
    """Complete, not lepton-truncated, separate-pair-symmetric coordinates."""
    def __init__(self, basis: TensorBasis):
        self.basis = basis
        self.fi, self.fj = np.triu_indices(basis.nf)
        self.sa, self.sb = np.triu_indices(basis.ns)
        self.shape = (len(self.fi), len(self.sa))
        self.size = int(np.prod(self.shape))

    def pack(self, c: np.ndarray) -> np.ndarray:
        return np.asarray(c)[self.fi[:, None], self.fj[:, None],
                             self.sa[None, :], self.sb[None, :]].reshape(-1)

    def unpack(self, z: np.ndarray) -> np.ndarray:
        mat = np.asarray(z, dtype=np.complex128).reshape(self.shape)
        n, s = self.basis.nf, self.basis.ns
        result = np.zeros((n, n, s, s), dtype=np.complex128)
        for f, j in ((self.fi, self.fj), (self.fj, self.fi)):
            for a, b in ((self.sa, self.sb), (self.sb, self.sa)):
                result[f[:, None], j[:, None], a[None, :], b[None, :]] = mat
        return result

    def labels(self) -> np.ndarray:
        f, j = np.repeat(self.fi, len(self.sa)), np.repeat(self.fj, len(self.sa))
        a, b = np.tile(self.sa, len(self.fi)), np.tile(self.sb, len(self.fi))
        return np.stack((f, j, a, b), axis=1).astype(np.int32) + 1


def symmetry_residual(c: np.ndarray) -> float:
    denom = max(float(np.max(np.abs(c))), 1e-300)
    return float(max(np.max(np.abs(c-c.swapaxes(0, 1))),
                     np.max(np.abs(c-c.swapaxes(2, 3)))) / denom)


def gauge_ward_residual(c: np.ndarray, t: np.ndarray, theta: np.ndarray) -> float:
    """Infinitesimal gauge-invariance residual for C_ijab in master basis.

    Gauge action on the four fields is t^T on each Weyl index and theta^T
    on each real-scalar index. Returns relative max-norm residual.
    """
    variation = (np.einsum("ki,kjab->ijab",t,c,optimize=True)
                 + np.einsum("kj,ikab->ijab",t,c,optimize=True)
                 + np.einsum("ca,ijcb->ijab",theta,c,optimize=True)
                 + np.einsum("cb,ijac->ijab",theta,c,optimize=True))
    return float(np.max(np.abs(variation))/max(np.max(np.abs(c)),1e-300))


def c5_projection(c: np.ndarray, basis: TensorBasis) -> np.ndarray:
    """4 C[nu_i,nu_j,ReH0,ReH0], NOT final scalar-matched SMEFT C5."""
    nu = [p[0] for p in basis.leptons]
    h = basis.higgs[2]
    return 4*c[np.ix_(nu, nu, [h], [h])][:, :, 0, 0]


def _encode(z: np.ndarray) -> dict:
    return {"real": np.asarray(z).real.tolist(), "imag": np.asarray(z).imag.tolist()}


def interpolate(samples: Sequence[Couplings], log_scales: np.ndarray, t: float) -> Couplings:
    if len(samples) < 2 or len(samples) != len(log_scales):
        raise ValueError("Require matching coupling samples and scales")
    i, w = interval(log_scales, t)
    return _blend(samples[i], samples[i+1], w, check=True)


def _blend(a, b, weight, *, check=False):
    if check:
        check_gauge_basis(a.gauge, b.gauge)
    w = float(np.clip(weight, 0, 1))
    gauge = tuple(((1-w)*ga+w*gb, pairs)
                  for (ga, pairs), (gb, _) in zip(a.gauge, b.gauge))
    return Couplings((1-w)*a.yukawa+w*b.yukawa,
                     (1-w)*a.quartic+w*b.quartic, gauge)


def evolve(basis: TensorBasis, initial: np.ndarray, mu_f: float, mu_s: float,
           sample_scales: Sequence[float], samples: Sequence[Couplings], *,
           points: int = 11, rtol: float = 1e-8, atol: float = 1e-18,
           method: str = "DOP853",
           beta_mode: str = "source_v1_unstarred") -> dict:
    """Run the complete ODE with log(mu)-interpolated running Y,lambda,g.

    Trajectory is complete in unique symmetric coordinates, not sparse support.
    The returned coordinate vector plus coordinates() reconstructs all C_ijab.
    """
    # All three existing conventions remain explicitly uncertified as full
    # physical EFT1 anomalous dimensions. No automatic mode selection.
    modes = {"source_v1_unstarred": master_beta,
             "ward_covariant_candidate": candidate_beta,
             "fonseca_eq22_six_term": six_term_beta}
    if beta_mode not in modes:
        raise ValueError("Unknown beta_mode: " + ", ".join(modes))
    evaluate_beta = modes[beta_mode]
    scales = np.asarray(sample_scales, dtype=float)
    if not np.isfinite(scales).all() or not np.isfinite([mu_f, mu_s]).all():
        raise ValueError("Nonfinite threshold or sample")
    if not 0 < mu_s < mu_f or not 2 <= points <= 201:
        raise ValueError("Require 0 < mu_S < mu_F and 2..201 points")
    if (scales.ndim != 1 or len(samples) != len(scales) or len(scales) < 2
            or np.any(scales <= 0) or np.any(np.diff(scales) <= 0)):
        raise ValueError("At least two strictly ascending running-coupling samples required")
    if scales[0] > mu_s*(1+1e-12) or scales[-1] < mu_f*(1-1e-12):
        raise ValueError("Coupling samples must bracket both thresholds")
    for s in samples:
        check_gauge_basis(samples[0].gauge, s.gauge)
        if np.shape(s.yukawa) != (basis.nf,basis.nf,basis.ns):
            raise ValueError("Couplings do not cover the *full* EFT1 fermion basis")
    coords = SymmetricCoordinates(basis)
    initial = np.asarray(initial, dtype=complex)
    if initial.shape != (basis.nf,basis.nf,basis.ns,basis.ns):
        raise ValueError("Canonical boundary must contain entire tensor")
    if symmetry_residual(initial) > 1e-11:
        raise ValueError("Canonical boundary lacks separate pair symmetries")
    z0 = coords.pack(_finite(initial, "initial"))
    t0, t1, x = log(mu_f), log(mu_s), np.log(scales)

    def couplings_at(t):
        i, w = interval(x, t)
        return _blend(samples[i], samples[i+1], w)

    def rhs(t, z):
        c = coords.unpack(z)
        cb = couplings_at(t)
        return LOOP*coords.pack(total_beta(evaluate_beta(c, cb)))

    # Solve exactly up to every interpolation knot. An adaptive solver that
    # crosses a kink in dY/dln(mu), d(lambda)/dln(mu), etc. can otherwise
    # produce step-size-dependent source-recomposition errors.
    ts = np.linspace(t0,t1,points)
    knots = [t0]+[float(q) for q in x if t1 < q < t0][::-1]+[t1]
    if np.any(np.diff(knots) >= 0):
        raise ValueError("Coupling interpolation knots must be descending")
    trajectory = np.empty((points,coords.size),dtype=complex)
    filled = np.zeros(points,dtype=bool)
    zz = z0.copy()
    evaluations=0
    messages=[]
    for upper,lower in zip(knots[:-1],knots[1:]):
        mask = (ts <= upper+1e-12) & (ts >= lower-1e-12) & (~filled)
        selected = np.flatnonzero(mask)
        requested = ts[selected].tolist()
        # A final lower-knot evaluation is essential even when no output
        # time lies in the current interpolation interval.
        if not requested or abs(requested[-1]-lower)>1e-12:
            requested.append(lower)
        requested = [min(upper,max(lower,float(q))) for q in requested]
        requested = sorted(set(requested),reverse=True)
        sub = solve_ivp(rhs,(upper,lower),zz,t_eval=requested,
                        rtol=rtol,atol=atol,method=method)
        if not sub.success or not np.isfinite(sub.y).all():
            raise RuntimeError("Seven-term Wilson ODE failed: " + sub.message)
        zz = sub.y[:,-1].copy()
        evaluations += sub.nfev
        messages.append(sub.message)
        for idx in selected:
            hits = np.flatnonzero(np.abs(sub.t-ts[idx])<1e-11)
            if len(hits)!=1:
                raise RuntimeError("Requested output sample was not integrated")
            trajectory[idx] = sub.y[:,hits[0]]
            filled[idx] = True
    if not np.all(filled):
        raise RuntimeError("Internal trajectory grid incomplete")
    _finite(trajectory, "trajectory")
    end = coords.unpack(trajectory[-1])
    terms0 = evaluate_beta(initial, couplings_at(t0))
    terms1 = evaluate_beta(end, couplings_at(t1))
    linear = initial + LOOP*(t1-t0)*total_beta(terms0)
    projections, norms, symmetry = [], [], []
    for t, z in zip(ts, trajectory):
        c = coords.unpack(z)
        terms = evaluate_beta(c, couplings_at(t))
        projections.append({name: _encode(c5_projection(terms[name], basis)) for name in TERMS} |
                           {"total": _encode(c5_projection(total_beta(terms), basis)),
                            "induced_LLHH": _encode(c5_projection(c, basis))})
        norms.append({name: float(np.linalg.norm(terms[name])) for name in TERMS} |
                     {"total": float(np.linalg.norm(total_beta(terms)))})
        symmetry.append(symmetry_residual(total_beta(terms)))
    zero_start = np.flatnonzero(z0 == 0)
    threshold = max(float(np.max(np.abs(z0))), 1e-300)*1e-10
    generated = zero_start[np.abs(trajectory[-1,zero_start]) > threshold]
    order = generated[np.argsort(-np.abs(trajectory[-1, generated]))]
    labels = coords.labels()
    return {
        "beta_mode": beta_mode,
        "beta_physics_certified": False,
        "anti_linear_term_names": ([TERMS[3], TERMS[4]] if beta_mode == "ward_covariant_candidate"
                                   else [TERMS[4]]),
        "basis": basis, "coordinates": labels, "scales_gev": np.exp(ts),
        "trajectory": trajectory, "initial": initial, "final": end,
        "beta_initial": terms0, "beta_final": terms1,
        "projections": projections, "norms": norms,
        "symmetry_residuals": symmetry, "solver": {
            "method": method, "rtol": rtol, "atol": atol, "nfev": int(evaluations),
            "interpolation_segments":len(knots)-1,
            "success": True, "message": "; ".join(messages)},
        "mu_F_gev": float(mu_f), "mu_S_gev": float(mu_s),
        "fixed_order_full": linear,
        "fixed_order_difference_relative": float(np.linalg.norm(end-linear) /
                   max(np.linalg.norm(initial), 1e-300)),
        "generated_indices": generated, "generated_sorted": order,
        "generated_threshold": threshold,
        "initial_support_count": int(np.count_nonzero(z0)),
    }


# Restricted light Wilson evolution
from Numerical.running.Cartesian import scalar_indices, eft1_gauge_shifts, matrix
def light_flow(model,tree,initial,q,cfg,mf,ms,at=None,strict_initial=None, *, strict_reference="MS"):
    """Run light inputs up from MS, then transport Wilson coefficients down."""
    from Numerical.running.IVP import integrate_log_ivp as solve_ivp
    from Numerical.running.SMEFT import (
        SMWeinbergInitialConditions, _pack, _unpack, _beta)
    sm = cfg['sm_at_ms']
    state = SMWeinbergInitialConditions(
        *(float(sm[k]) for k in ('gY','g2','g3','lambdaH')),
        *(matrix(cfg[k],(3,3)) for k in ('ye','yu','yd')),np.zeros((3,3),complex))
    by,b2 = eft1_gauge_shifts(model)
    loop = 16*np.pi**2
    # V = lambdaH (H†H)^2/2. Three heavy-pair channels in beta_0000.
    portal_sq = np.sum(q[0,0,4:,4:]**2)
    def background(t,z):
        dz = _beta(t,z)
        dz[0] += by*z[0]**3/loop
        dz[1] += b2*z[1]**3/loop
        dz[3] += portal_sq/loop
        return dz
    low,high = np.log([ms,mf])
    if at is None:
        bg = solve_ivp(background,(low,high),_pack(state),method='DOP853',
                       dense_output=True,rtol=1e-10,atol=1e-14)
        if not bg.success:
            raise RuntimeError(bg.message)
        at = lambda t: (bg.sol(t),q)
    top = at(high)[0]
    def rhs(t,z):
        zsm,qt = at(t)
        gy,g2,_,lh,ye,yu,yd,_ = _unpack(zsm)
        return light_beta(z.reshape(tree.shape),qt,model,gy,g2,lh,ye,yu,yd).ravel()/loop
    sol = solve_ivp(rhs,(high,low),initial.ravel(),method='DOP853',rtol=1e-10,
                    atol=max(1e-100,np.max(abs(initial))*1e-17))
    if not sol.success:
        raise RuntimeError(sol.message)
    # Fixed-order background is explicitly chosen; reference changes differ
    # by higher-loop effects. Legacy light-only inputs keep their MF beta.
    if strict_reference not in ('MF','MS'):
        raise ValueError('Unknown strict background reference')
    strict = (initial if strict_initial is None else strict_initial)+(low-high)*rhs(
        high if strict_initial is None or strict_reference=='MF' else low,tree.ravel()).reshape(tree.shape)
    return dict(final=sol.y[:,-1].reshape(tree.shape),fixed_order_full=strict,
                solver=dict(method='DOP853',nfev=sol.nfev,delta_bY=by,delta_b2=b2,
                            gY_MF=float(top[0]),g2_MF=float(top[1]),
                            lambdaH_MF=float(top[3])))
