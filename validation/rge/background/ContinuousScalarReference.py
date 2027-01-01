"""Independent continuous scalar beta-inventory and IVP reference; historical end-to-end driver archived."""
from __future__ import annotations
import sys as _v59_sys



import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import re
from typing import Any, Mapping

import numpy as np
from scipy.integrate import solve_ivp

from validation.rge.background import coupled_uv_reference as s30
from validation.rge.background import coupled_uv_reference as s31
from validation.rge.background import IntermediateEFTRunning as s33
from validation.rge.background import IntermediateEFTRunning as s34
from validation.rge.background import RunGeneralT3QuadraticEFT1 as qeft
from validation.rge.background.GeneralT3ScalarRGState import (
    GeneralT3ScalarRGState, load_registry, pack_general_scalar_state,
    unpack_general_scalar_state,
)
from Numerical.matching.mass_basis.ScalarMassBasis import load_manifest, quadratic_kind, quadratic_mass_hessian
from Numerical.State import unpack_uv_state
from Numerical.running import evaluate_inputform_expression, state_environment
from Numerical.State import beta_values_to_derivative
from Numerical.running import intermediate_scalar_state_environment
from Numerical.Pipeline import (
    fermion_threshold_masses, build_intermediate_scalar_boundary,
)

ROOT = s30.coupleda0uv_running_ROOT
STAGE22 = ROOT / 'output/general_t3_stage22'
BETA_DIR = ROOT / 'output/general_t3_quadratic_eft1'
REGISTRY = ROOT / 'RGE/running/rgbeta/QuarticRegistry.json'
MANIFEST = ROOT / 'docs/general_scalar_trial_operator_manifest.json'
OUTPUT = ROOT / 'output/studies/general_scalar_extended/continuous_full_scalar'
MODELS = tuple(s33.fermionthresholdhandoff__MODELS)
FORMAT = 't3-continuous-general-scalar-candidate-v1'
STATUS = 'CandidateContinuousUVFermionThresholdEFT1Integrated'
LOOP = 16.0 * math.pi**2
MODEL_MASS = {'self_s1': 'muT3GeneralS1Sq', 'self_s2': 'muT3GeneralS2Sq',
              'mixed': 'muT3GeneralS1S2', 'none': None}
EXPECTED_BETA_CONVENTION = '16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g'


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError('Continuous T3 scalar pipeline: ' + message)


def digest(path: Path) -> str:
    require(path.is_file(), 'missing source: ' + str(path))
    return sha256(path.read_bytes()).hexdigest()


def read(path: Path) -> dict:
    require(path.is_file(), 'missing JSON input: ' + str(path))
    raw = json.loads(path.read_text(encoding='utf-8-sig'))
    require(isinstance(raw, dict), 'expected JSON object: ' + str(path))
    return raw


def write_json_atomic(path: Path, payload: Mapping[str, Any]) -> None:
    """Publish completed JSON only; interrupted writes leave the checkpoint intact."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(payload, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    temporary.replace(path)


def cjson(value: complex) -> dict[str, float]:
    z = complex(value)
    require(math.isfinite(z.real) and math.isfinite(z.imag), 'non-finite complex value')
    return {'real': float(z.real), 'imag': float(z.imag)}


def model_tag(model: str) -> str:
    require(model in MODELS, 'unknown model ' + str(model))
    return model.replace('+', 'p').replace('-', 'm')


def run_id(value: str) -> str:
    require(bool(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,48}', value)),
            'run-id must be 1..49 letters/digits/underscore/hyphen')
    return value


def beta_inventory(payload: Mapping[str, Any], *, model: str, stage: str,
                   representation: Any, layout: Any, registry: Mapping[str, Any],
                   kind: str) -> dict[str, str]:
    """Fail closed on coupling inventories and source one-loop conventions."""
    require(payload.get('format') == 'general-t3-quadratic-rgbeta-experimental-v1',
            model + '/' + stage + ': wrong beta export format')
    require(payload.get('status') == 'SuccessCandidateMassBeta' and
            payload.get('physical_mapping_certified') is False and
            payload.get('mass_eigenstate_threshold_matching_performed') is False,
            model + '/' + stage + ': source status/certification changed')
    meta = payload.get('metadata')
    require(isinstance(meta, Mapping), model + '/' + stage + ': metadata absent')
    entry = registry['models'][model]
    expected = {
        'GeneralScalarModel': model, 'GeneralScalarStage': stage,
        'GeneralScalarBasisStatus': 'CandidateNativeRGBetaUnmappedToMatchete',
        'GeneralScalarQuarticBetaBasis': 'RGBetaFullQuarticProjection',
        'GeneralScalarQuadraticMassMixing': 'IncludedCandidate',
        'GeneralScalarAdditionalQuartics': entry['total_additional_quartics'],
        'GeneralScalarExistingStructuralCount': len(entry['preexisting_rgbeta_symbols']),
        'QuadraticKind': kind, 'QuadraticMassSymbol': MODEL_MASS[kind],
        'QuadraticPrefactorConvention': 'V2 = mu2 * invariant + h.c.; no 1/2',
        'PhysicalMatcheteRGBetaMassBasisCertified': False,
        'ReportBetaConvention': EXPECTED_BETA_CONVENTION,
        'SharedScalar': False, 'dS1': representation.d_s1,
        'dS2': representation.d_s2, 'dF': representation.d_f,
        'alpha': representation.alpha,
    }
    for k, v in expected.items():
        require(meta.get(k) == v, f'{model}/{stage}: inconsistent {k}: {meta.get(k)!r} != {v!r}')
    new = {item['name'] for item in entry['new_rgbeta_symbols']}
    require(set(meta.get('GeneralScalarNewBetaKeys', [])) == new,
            model + '/' + stage + ': additional quartic beta basis differs')
    mass = MODEL_MASS[kind]
    expected_keys = set(layout.names) | ({mass} if mass else set())
    betas = payload.get('report_betas')
    require(isinstance(betas, dict) and set(betas) == expected_keys and
            set(payload.get('beta_symbols', [])) == expected_keys,
            model + '/' + stage + ': incomplete/mismatched full beta inventory; '
            f'missing={sorted(expected_keys - set(betas or {}))}')
    require(all(isinstance(expr, str) and expr.strip() and
                not any(bad in expr for bad in ('BetaTerm[', 'Missing[', '$Failed', '$Aborted'))
                for expr in betas.values()),
            model + '/' + stage + ': unresolved beta expression')
    return betas


def coupled_rhs(t: float, y: np.ndarray, *, layout: Any, registry: dict,
                stage: str, kind: str, betas: Mapping[str, str]) -> np.ndarray:
    """All base/new-quartic/holomorphic-mass beta functions backreact."""
    require(stage in ('UV', 'EFT1'), 'invalid running stage')
    size = layout.size
    require(y.shape == (size + (2 if kind != 'none' else 0),) and np.isfinite(y).all(),
            stage + ': invalid ODE state')
    mu = float(math.exp(t))
    full = unpack_general_scalar_state(y[:size], layout, registry,
                                       uv=(stage == 'UV'), mu_gev=mu)
    base = full.baseline
    env = (state_environment(base) if stage == 'UV'
           else intermediate_scalar_state_environment(base))
    env.update(full.extra)
    symbol = MODEL_MASS[kind]
    if symbol:
        env[symbol] = complex(float(y[size]), float(y[size+1]))
    values = {name: evaluate_inputform_expression(expr, env)
              for name, expr in betas.items()}
    if symbol:
        mass_beta = values.pop(symbol)
        require(np.ndim(mass_beta) == 0, 'mass beta is not a complex scalar')
        zm = complex(mass_beta)
        require(math.isfinite(zm.real) and math.isfinite(zm.imag), 'mass beta is nonfinite')
    out = beta_values_to_derivative(values, layout, divide_by_loop_factor=True)
    if symbol:
        out = np.concatenate((out, np.array([zm.real/LOOP, zm.imag/LOOP])))
    require(out.shape == y.shape and np.isfinite(out).all(), 'bad coupled derivative')
    return out


def integrate_segment(y0: np.ndarray, *, mu_start: float, mu_end: float,
                      layout: Any, registry: dict, stage: str, kind: str,
                      betas: Mapping[str, str], points: int,
                      rtol: float = 1e-8, atol: float = 1e-11):
    require(4 <= points <= 200, 'points must be between 4 and 200')
    require(math.isfinite(mu_start) and math.isfinite(mu_end) and
            mu_start > mu_end > 0, 'RG scales must decrease and be positive')
    def rhs(t, y):
        return coupled_rhs(t, y, layout=layout, registry=registry,
                           stage=stage, kind=kind, betas=betas)
    rhs(math.log(mu_start), np.asarray(y0, dtype=float))
    result = solve_ivp(rhs, (math.log(mu_start), math.log(mu_end)),
                       np.asarray(y0, dtype=float), method='DOP853',
                       t_eval=np.linspace(math.log(mu_start), math.log(mu_end), points),
                       rtol=rtol, atol=atol, max_step=0.35)
    require(result.success and result.y.shape == (len(y0), points) and
            np.isfinite(result.y).all(), stage + ': ODE failed: ' + result.message)
    return result


def initial_uv(model: str, registry: dict, stage22: Path):
    """Reuse exact Stage29 illustrative quartic boundaries, not guessed values."""
    stage29_path = stage22 / 'stage29_convention_uv_handoff.json'
    stage29 = read(stage29_path)
    s30.coupleda0uv_running_verify_stage29_registry_provenance(stage29)
    if model == s31.BASELINE:
        names = s30.quartic_names(registry)
        vals = s30.uv_quartics(stage29, registry)
        conf = s30.CONFIG
        st, _, _ = s30.benchmark_state(read(conf))
        reused = ()
    else:
        entry, names, reused = s31.inventories(registry, model)
        vals = s31.stage29_values(stage29, entry, names, reused)
        conf = s31.config_path(entry)
        base_vector, base_layout = s31.prepare_state(read(conf), entry, reused, vals)
        st = unpack_uv_state(base_vector, base_layout, mu_gev=s30.coupleda0uv_running_START).validated()
    require(tuple(sorted(names)) == tuple(sorted(x['name'] for x in
                    registry['models'][model]['new_rgbeta_symbols'])),
            'UV additional quartic inventory changed')
    full = GeneralT3ScalarRGState(st, {name: vals[name] for name in names}).validated(registry)
    return full, conf, stage29_path


def trajectory_rows(result: Any, *, layout: Any, registry: dict,
                    stage: str, kind: str) -> list[dict]:
    rows = []
    for i, t in enumerate(result.t):
        mu = math.exp(float(t))
        y = result.y[:, i]
        st = unpack_general_scalar_state(y[:layout.size], layout, registry,
                                         uv=(stage == 'UV'), mu_gev=mu)
        base = st.baseline
        item = {'mu_gev': mu, 'mS1Sq_gev2': float(base.mS1Sq),
                'mS2Sq_gev2': float(base.mS2Sq),
                'extra_quartics': {k: cjson(v) for k, v in st.extra.items()},
                'mu2_gev2': cjson(complex(y[layout.size], y[layout.size+1])
                                if kind != 'none' else 0j)}
        rows.append(item)
    return rows


def provenance(paths: Mapping[str, Path]) -> dict[str, str]:
    return {name: digest(path) for name, path in paths.items()}


def result_is_resumable(path: Path, *, expected_inputs: dict, expected_settings: dict) -> bool:
    if not path.is_file():
        return False
    old = read(path)
    require(old.get('format') == FORMAT and old.get('status') == STATUS,
            'existing output is not a successful continuous integration: ' + str(path))
    require(old.get('input_sha256') == expected_inputs and
            old.get('settings') == expected_settings,
            'checkpoint inputs/settings changed; choose a NEW --run-id')
    return True


# BCScalarEFTBackground independent reference
bcscalareftbackground__doc = 'One-loop component RGEs for H and the two heavy T3 scalar multiplets.'


from functools import lru_cache
from itertools import combinations_with_replacement, permutations

import numpy as np
from Numerical.running import integrate_log_ivp as bcscalareftbackground__solve_ivp

from validation.rge.background.ScalarTensorReference import original_scalar_generators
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

    trajectory = bcscalareftbackground__solve_ivp(rhs, (np.log(mu_f), np.log(mu_s)), pack(sm, mass2, quartic)/norm,
                           rtol=rtol, atol=rtol*1e-4, method="DOP853", dense_output=True, max_step=.6)
    if not trajectory.success or not np.isfinite(trajectory.y).all():
        raise ValueError("Scalar-EFT background integration failed")

    def at(mu):
        if not mu_s <= mu <= mu_f:
            raise ValueError("Scalar background requested outside the matching interval")
        return unpack(trajectory.sol(np.log(mu)) * norm, dim)

    return at, trajectory.nfev
