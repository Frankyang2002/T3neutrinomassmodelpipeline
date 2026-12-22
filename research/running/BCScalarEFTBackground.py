"""One-loop component RGEs for H and the two heavy T3 scalar multiplets."""

from __future__ import annotations

from functools import lru_cache
from itertools import combinations_with_replacement, permutations

import numpy as np
from Numerical.running import integrate_log_ivp as solve_ivp

from research.running.All16ConditionalFullWilsonTrial import original_scalar_generators
from RGE.running.weinberg.WeinbergRGE import sm_weinberg_beta


GAUGE_NAMES = ("g2", "gY", "g3")
YUKAWA_NAMES = ("ye", "yu", "yd")
GAUGE_B = np.array([-17/6, 43/6, -7.])
HBAR = 1 / (16 * np.pi**2)
DIM = 12
Q_IDX = np.array(list(combinations_with_replacement(range(DIM), 4))).T
M_IDX = np.triu_indices(DIM)
Q_SLOT = np.empty((DIM,)*4, int)
for order in permutations(range(4)):
    Q_SLOT[tuple(Q_IDX[list(order)])] = np.arange(Q_IDX.shape[1])
M_SLOT = np.empty((DIM, DIM), int)
M_SLOT[M_IDX] = M_SLOT[M_IDX[::-1]] = np.arange(len(M_IDX[0]))
N_SM = 3 + 2*3*3*3
N_MASS = len(M_IDX[0])


def higgs_lambda(q):
    return float(q[0, 0, 0, 0] / 3)


def pack(sm, mass2, q):
    m_idx, q_idx, _, _ = symmetric_slots(len(mass2))
    ys = np.array([sm[key] for key in YUKAWA_NAMES], dtype=complex).ravel()
    return np.concatenate(([sm[name] for name in GAUGE_NAMES], ys.real, ys.imag,
                           mass2[m_idx], q[q_idx]))


def unpack(state, dim=DIM):
    m_idx, _, m_slot, q_slot = symmetric_slots(dim)
    mass_end = N_SM + len(m_idx[0])
    sm = dict(zip(GAUGE_NAMES, state[:3]))
    yukawa = (state[3:30] + 1j * state[30:N_SM]).reshape(3, 3, 3)
    sm.update(zip(YUKAWA_NAMES, yukawa))
    mass2 = state[N_SM:mass_end][m_slot]
    q = state[mass_end:][q_slot]
    sm["lambdaH"] = higgs_lambda(q)
    return sm, mass2, q


def three_pairings(ab_cd):
    return ab_cd + ab_cd.transpose(0, 2, 1, 3) + ab_cd.transpose(0, 2, 3, 1)


def gauge_tensors(model):
    """Real-scalar generators weighted later by the running gauge couplings."""
    groups = original_scalar_generators(model)
    generators = np.asarray([*groups["SU2"], *groups["U1"]])
    anti = generators[:, None] @ generators[None, :] + generators[None, :] @ generators[:, None]
    if np.max(np.abs(anti.imag)) > 1e-12:
        raise ValueError("Expected real electroweak scalar anticommutators")
    return generators, anti.real


def gauge_beta_coefficients(gauge):
    """The two heavy, colourless complex scalars shift the SM gauge beta."""
    theta = gauge[0][:, 4:, 4:]
    traces = np.einsum("iab,iba->i", theta, theta).real
    # 1/6 per real scalar index, averaging over the three SU(2) generators.
    return np.array([-19 / 6 + traces[:3].sum() / 18, 41 / 6 + traces[3] / 6, -7.])


def beta(sm, mass2, q, gauge, *, gauge_b=None):
    """Return one-loop beta numerators in V=m^2 phi^2/2 + q phi^4/4!.

    The quartic and mass equations specialize Luo, Wang and Xiao,
    hep-ph/0211440, eqs. (38)-(43) and (86)-(89). After the F threshold
    the only Yukawa interactions are the SM ones, and there are no cubic
    scalar couplings or gauge-invariant fermion masses in the unbroken EFT.
    """
    gy, g2, g3 = (sm[key] for key in ("gY", "g2", "g3"))
    ye, yu, yd = (sm[key] for key in YUKAWA_NAMES)
    _, _, _, _, d_ye, d_yu, d_yd, _ = sm_weinberg_beta(
        gY=gy, g2_value=g2, g3=g3, lambdaH_value=sm["lambdaH"],
        ye=ye, yu=yu, yd=yd, K=np.zeros((3, 3)),
    )
    gauge_b = gauge_beta_coefficients(gauge) if gauge_b is None else gauge_b
    d_sm = {**dict(zip(GAUGE_NAMES, gauge_b * np.array([g2, gy, g3])**3)),
            **dict(zip(YUKAWA_NAMES, (d_ye, d_yu, d_yd)))}

    grams = [y @ y.conj().T for y in (ye, yu, yd)]
    trace = sum(w * np.trace(g).real for w, g in zip((1, 3, 3), grams))
    trace_four = sum(w * np.trace(g @ g).real for w, g in zip((1, 3, 3), grams))
    dim = q.shape[0]
    charges = np.array([g2, g2, g2, gy])
    generators = gauge[0]
    casimir_diagonals = np.einsum("iab,iba->ia", generators, generators).real
    anomalous = -3 * (charges**2 @ casimir_diagonals)
    anomalous[:4] += trace
    d_mass = np.einsum("abef,ef->ab", q, mass2) + (anomalous[:, None] + anomalous[None, :]) * mass2

    contraction = (q.reshape(dim**2, dim**2) @ q.reshape(dim**2, dim**2)).reshape(q.shape)
    d_q = three_pairings(contraction)
    anticommutator = gauge[1]
    pair_tensor = anticommutator * charges[:, None, None, None] * charges[None, :, None, None]
    pair_tensor = pair_tensor.reshape(16, dim**2)
    d_q += 3 * three_pairings((pair_tensor.T @ pair_tensor).reshape(q.shape))
    d_q += q * (anomalous[:, None, None, None] + anomalous[None, :, None, None] +
                anomalous[None, None, :, None] + anomalous[None, None, None, :])
    # The fermion box has four Higgs legs. Its SM coefficient in this
    # potential convention is -4 Tr(YeYe^dagger)^2 plus the quark traces.
    delta = np.eye(4)
    d_q[:4, :4, :4, :4] -= 4 * trace_four * three_pairings(np.einsum("ab,cd->abcd", delta, delta))
    return d_sm, d_mass, d_q


@lru_cache(maxsize=None)
def symmetric_slots(dim):
    m_idx = np.triu_indices(dim)
    q_idx = np.array(list(combinations_with_replacement(range(dim), 4))).T
    m_slot = np.empty((dim, dim), int)
    m_slot[m_idx] = m_slot[m_idx[::-1]] = np.arange(len(m_idx[0]))
    q_slot = np.empty((dim,) * 4, int)
    for order in permutations(range(4)):
        q_slot[tuple(q_idx[list(order)])] = np.arange(q_idx.shape[1])
    return m_idx, tuple(q_idx), m_slot, q_slot


def evolve(model, sm, mass2, quartic, mu_f, mu_s, *, rtol):
    gauge = gauge_tensors(model)
    gauge_b = gauge_beta_coefficients(gauge)
    dim = len(mass2)
    m_idx, q_idx, _, _ = symmetric_slots(dim)
    mass_end = N_SM + len(m_idx[0])

    # Balance the dimensionful masses and dimensionless couplings in the error norm.
    norm = np.ones(mass_end + len(q_idx[0]))
    norm[N_SM:mass_end] = np.max(abs(mass2))

    def rhs(_t, normalized):
        return HBAR * pack(*beta(*unpack(normalized * norm, dim), gauge, gauge_b=gauge_b)) / norm

    trajectory = solve_ivp(rhs, (np.log(mu_f), np.log(mu_s)), pack(sm, mass2, quartic)/norm,
                           rtol=rtol, atol=rtol*1e-4, method="DOP853", dense_output=True, max_step=.6)
    if not trajectory.success or not np.isfinite(trajectory.y).all():
        raise ValueError("Scalar-EFT background integration failed")

    def at(mu):
        if not mu_s <= mu <= mu_f:
            raise ValueError("Scalar background requested outside the matching interval")
        return unpack(trajectory.sol(np.log(mu)) * norm, dim)

    return at, trajectory.nfev
