"""Reference tensor contractions and the legacy quartic-only evolution.

The unstarred crossed formula is not verified for general complex inputs.
The numerical solver uses this evolution only with zero gauge and Yukawa
vertices. The restricted light flow has its own checked implementation.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import log, pi
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.integrate import solve_ivp



def check_gauge_basis(reference, other, error=ValueError):
    """Couplings can run. Ordered generator pairs must remain fixed."""
    if len(reference) != len(other):
        raise error("Changing gauge sector count across snapshots")
    for (_, left), (_, right) in zip(reference, other):
        if len(left) != len(right):
            raise error("Changing gauge generator count across snapshots")
        for (f0, s0), (f1, s1) in zip(left, right):
            if not (np.array_equal(f0, f1) and np.array_equal(s0, s1)):
                raise error("Gauge generator basis changes across snapshots")


def interval(log_scales, t):
    """Return the bracketing index and raw weight on an ascending grid."""
    i = int(np.searchsorted(log_scales, t, side="right")) - 1
    i = min(max(i, 0), len(log_scales) - 2)
    return i, (t - log_scales[i]) / (log_scales[i + 1] - log_scales[i])



LOOP = 1.0 / (16 * pi**2)
TERMS = ("yukawa_wavefunction", "scalar_pair", "mixed_yukawa_gauge",
         "crossed_yukawa", "conjugate_coefficient_yukawa",
         "scalar_anomalous_dimension", "fermion_anomalous_dimension")
COUPLING_FORMAT = "t3-eft1-seven-term-coupling-samples-v1"
RESULT_FORMAT = "t3-a-m4-full-seven-term-wilson-trajectory-v1"


def _finite(z: np.ndarray, description: str) -> np.ndarray:
    if not np.isfinite(z).all():
        raise ValueError(description + " contains non-finite entries")
    return z


@dataclass(frozen=True)
class Couplings:
    """Complete master-RGE tensors at one logarithmic scale.

    Each gauge sector is (g, ((t_A,theta_A),...)); t and theta are
    Hermitian generators in the Weyl and *real* scalar representations.
    SU(3) must be included for a physical quark-containing EFT1 basis.
    """
    yukawa: np.ndarray             # (nf,nf,ns), y_ija=y_jia
    quartic: np.ndarray            # (ns,ns,ns,ns), fully symmetric real
    gauge: tuple                   # ((g, ((t_A,theta_A), ...)), ...)

    def __post_init__(self):
        y, lam = np.asarray(self.yukawa), np.asarray(self.quartic)
        if y.ndim != 3 or y.shape[0] != y.shape[1] or lam.shape != (y.shape[2],)*4:
            raise ValueError("Yukawa/quartic tensor shapes incompatible")
        if not np.allclose(y, y.swapaxes(0, 1), atol=1e-13, rtol=1e-11):
            raise ValueError("Yukawa fermion exchange symmetry violated")
        if not np.allclose(lam, lam.real, atol=1e-13, rtol=1e-11):
            raise ValueError("Real-scalar quartic must be real")
        for axis in (1, 2, 3):
            if not np.allclose(lam, np.swapaxes(lam, 0, axis), atol=1e-13, rtol=1e-11):
                raise ValueError("Quartic S4 symmetry violated")
        _finite(y, "yukawa"); _finite(lam, "quartic")
        for g, pairs in self.gauge:
            if not np.isfinite(g) or not pairs:
                raise ValueError("Gauge sector requires finite coupling and generators")
            for t, theta in pairs:
                if np.shape(t) != (y.shape[0],)*2 or np.shape(theta) != (y.shape[2],)*2:
                    raise ValueError("Gauge generator dimensions disagree with basis")
                if not np.allclose(t, np.asarray(t).conj().T, atol=1e-11):
                    raise ValueError("Non-Hermitian fermion generator")
                if not np.allclose(theta, np.asarray(theta).conj().T, atol=1e-11):
                    raise ValueError("Non-Hermitian real-scalar generator")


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


def collinear(couplings: Couplings):
    """Exactly the AnomalousDimensions.py (A.2,A.3) contractions."""
    y = couplings.yukawa
    n, _, ns = y.shape
    gs = np.zeros((ns, ns), complex)
    gf = np.zeros((n, n), complex)
    for g, pairs in couplings.gauge:
        for t, theta in pairs:
            gs -= 4*g*g*(theta @ theta)
            gf -= 3*g*g*(t @ t)
    gram = np.einsum("ija,ijb->ab", y, y.conj(), optimize=True)
    gs += 0.5*(gram + gram.T)
    gf += 0.5*np.einsum("ika,jka->ij", y, y.conj(), optimize=True)
    return gs, gf


def master_beta(c: np.ndarray, couplings: Couplings, *, corrected_crossed: bool = True) -> dict[str, np.ndarray]:
    """Matrix-free full seven-term master tensor; no projected-only shortcut.

    corrected_crossed=False reproduces the repository's original two-exchange
    symbolic/numerical source *for audit only*, not for physical evolution.
    """
    y, lam = couplings.yukawa, couplings.quartic
    nf, _, ns = y.shape
    if np.shape(c) != (nf, nf, ns, ns):
        raise ValueError("Full Wilson tensor shape does not match couplings")
    _finite(c, "Wilson")
    conj = c.conj()
    contract = np.einsum
    dst = {}
    ycon = contract("kld,klab->dab", y.conj(), c, optimize=True)
    dst[TERMS[0]] = contract("ijd,dab->ijab", y, ycon, optimize=True)
    pair = contract("abcd,ijcd->ijab", lam, c, optimize=True)
    for g, pairs in couplings.gauge:
        for _, theta in pairs:
            pair -= 2*g*g*contract("ac,bd,ijcd->ijab", theta, theta, c, optimize=True)
    dst[TERMS[1]] = 0.5*(pair+pair.swapaxes(2, 3))
    base = (2*contract("jkc,klb,ilac->ijab", y, y.conj(), c, optimize=True)
            + contract("jkb,klc,ilac->ijab", y, y.conj(), c, optimize=True))
    for g, pairs in couplings.gauge:
        for tf, ts in pairs:
            base += 4*g*g*contract("lj,bc,ilac->ijab", tf, ts, c, optimize=True)
    dst[TERMS[2]] = (base + base.swapaxes(0, 1) + base.swapaxes(2, 3)
                     + base.swapaxes(0, 1).swapaxes(2, 3))
    crossed = contract("jla,ikc,lkbc->ijab", y, y, c, optimize=True)
    if corrected_crossed:
        dst[TERMS[3]] = (crossed + crossed.swapaxes(0, 1) + crossed.swapaxes(2, 3)
                         + crossed.swapaxes(0, 1).swapaxes(2, 3))
    else:
        dst[TERMS[3]] = crossed + crossed.transpose(1, 0, 3, 2)
    # NumPy greedy cannot find a useful path for the unreduced seven-index
    # contraction: explicit two-stage contraction cuts ~2e10 scalar products
    # at nf=45 to a sequence of BLAS-friendly tensor operations.
    anti_tmp = contract("ild,klab->ikabd", y, conj, optimize=True)
    dst[TERMS[4]] = (2*contract("jkd,ikabd->ijab", y, anti_tmp, optimize=True)
                     + contract("ijd,kld,klab->ijab", y, y, conj, optimize=True))
    gs, gf = collinear(couplings)
    base_s = contract("bd,ijad->ijab", gs, c, optimize=True)
    dst[TERMS[5]] = base_s + base_s.swapaxes(2, 3)
    base_f = contract("jk,ikab->ijab", gf, c, optimize=True)
    dst[TERMS[6]] = base_f + base_f.swapaxes(0, 1)
    return dst


def total_beta(terms: Mapping[str, np.ndarray]) -> np.ndarray:
    return sum((terms[n] for n in TERMS), np.zeros_like(terms[TERMS[0]]))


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
    if beta_mode != 'source_v1_unstarred':
        raise ValueError('Unsupported EFT1 reference mode')
    evaluate_beta = master_beta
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
        "anti_linear_term_names": [TERMS[4]],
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
