"""Master tensor and restricted light Wilson beta functions; existing conditional source conventions unchanged."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping
import numpy as np
from Numerical.running.Cartesian import scalar_indices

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


TERMS = ("yukawa_wavefunction", "scalar_pair", "mixed_yukawa_gauge",
         "crossed_yukawa", "conjugate_coefficient_yukawa",
         "scalar_anomalous_dimension", "fermion_anomalous_dimension")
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


def light_beta(c,q,model,gy,g2,lh,ye,yu,yd):
    """16 pi² beta restricted to invariant LLHH and LLSS with inert scalars."""
    out = np.einsum('ijab,ABab->ijAB',c,q,optimize=True)
    e = ye@ye.conj().T
    trace = np.trace(e).real+3*(np.vdot(yu,yu).real+np.vdot(yd,yd).real)
    left = np.kron(e.T,np.eye(2))
    leg = (left@c.reshape(6,-1)).reshape(c.shape)
    both = leg+leg.swapaxes(0,1)
    hh = np.s_[:,:,:4,:4]
    out[hh] += (2*lh-3*g2*g2+2*trace)*c[hh]-1.5*both[hh]
    ss = np.s_[:,:,4:,4:]
    heavy = c[ss]
    # On singlet operators the LL pair Casimir equals the scalar pair Casimir.
    # SU(2) gives 2 on symmetric weak indices and 0 on antisymmetric ones.
    swap = heavy.reshape(3,2,3,2,*heavy.shape[2:]).swapaxes(1,3).reshape(heavy.shape)
    cas = np.concatenate([np.full(2*d,gy**2*y**2+g2**2*(d*d-1)/4)
                          for d,y in scalar_indices(model)])
    gauge = gy**2*.5-1.5*g2**2-cas[:,None]-cas[None,:]
    out[ss] += .5*both[ss]+3*(gauge*heavy+g2**2*(heavy+swap))
    return out


# Explicitly opt-in candidate RGE variants (covariance checks do not certify loop physics).

# Ward-covariant candidate: conjugated crossed Wilson coefficient and transposed
# fermion gauge Casimir. The published unstarred crossed convention is unresolved.
CROSSED = "crossed_yukawa"
FERMION = "fermion_anomalous_dimension"
CANDIDATE_STATUS = "UNVERIFIED_WARD_AND_UNITARY_COVARIANT_RGE_CANDIDATE"


def crossed_candidate(c: np.ndarray, inputs: Couplings) -> np.ndarray:
    """Anti-linear crossed term: four independent external pair exchanges."""
    y = inputs.yukawa
    if c.shape != (y.shape[0], y.shape[0], y.shape[2], y.shape[2]):
        raise ValueError("Wilson/coupling dimensions do not agree")
    if not np.isfinite(c).all():
        raise ValueError("Non-finite Wilson entries")
    # Two successive contractions avoid constructing a dense anomalous matrix.
    base = np.einsum("jla,ikc,lkbc->ijab", y, y, c.conj(), optimize=True)
    return (base + base.swapaxes(0, 1) + base.swapaxes(2, 3)
            + base.transpose(1, 0, 3, 2))


def fermion_casimir_transpose_delta(c: np.ndarray, inputs: Couplings) -> np.ndarray:
    """Correct only the gauge Casimir orientation in the fermion gamma term.

    delta_gamma_f[j,k] = -3 sum_g g^2 [C2(F)^T - C2(F)]_{jk}.
    This vanishes on canonical irrep blocks with real diagonal Casimirs.
    """
    nf = c.shape[0]
    delta = np.zeros((nf, nf), dtype=complex)
    for g, pairs in inputs.gauge:
        for tf, _ in pairs:
            casimir = tf @ tf
            delta -= 3 * g*g * (casimir.T-casimir)
    base = np.einsum("jk,ikab->ijab", delta, c, optimize=True)
    return base + base.swapaxes(0, 1)


def candidate_beta(c: np.ndarray, inputs: Couplings) -> dict[str, np.ndarray]:
    """Full seven-term beta with two covariance-only candidate replacements."""
    parts = master_beta(c, inputs, corrected_crossed=True)
    parts[CROSSED] = crossed_candidate(c, inputs)
    parts[FERMION] = parts[FERMION] + fermion_casimir_transpose_delta(c, inputs)
    if set(parts) != set(TERMS):
        raise RuntimeError("Seven-term inventory changed unexpectedly")
    return parts


def candidate_beta_total(c: np.ndarray, inputs: Couplings) -> np.ndarray:
    return total_beta(candidate_beta(c, inputs))


# Fonseca--Olgoso--Santiago Eq. (22) six non-crossed channels. This is
# an independently checked candidate self-mixing block, not a complete EFT certificate.
MODE = 'fonseca_eq22_six_term'


def six_term_beta(c: np.ndarray, couplings: Couplings) -> dict[str, np.ndarray]:
    """Reuse tested six non-crossed channels; crossed contribution exactly zero."""
    parts = candidate_beta(c, couplings)
    parts['crossed_yukawa'] = np.zeros_like(c, dtype=np.complex128)
    if set(parts) != set(TERMS):
        raise RuntimeError('Wilson beta-term inventory changed')
    return parts


def six_term_beta_total(c: np.ndarray, couplings: Couplings) -> np.ndarray:
    return total_beta(six_term_beta(c, couplings))
