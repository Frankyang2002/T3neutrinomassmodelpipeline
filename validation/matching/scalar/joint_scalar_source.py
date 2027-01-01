"""Independent validation calculations: joint scalar source.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _v59_sys
core__doc = "Simultaneous one-scale scalar-pair matching in the T3 real-scalar EFT1 basis.\n\nEFT1: V4 = lambda[p,q,a,b] h_p h_q s_a s_b /4! as part of the\nfully symmetric real quartic tensor, and C[fg,i,j,a,b] is the symmetric\nLLss coefficient (no conjugation in the scalar-index contraction).\n\nThe sign/prefactor is anchored to the project's EFT1 RGE convention\n  16*pi^2 d C_LLhh/d ln(mu) |_quartic = lambda_hhss C_LLss.\nThe heavy-leg bubble threshold is -lambda*C*B0bar/(2*16*pi^2).\nIt is a full finite one-loop contribution at O(C_LLss lambda) in the\nunbroken-theory dimension-five truncation. It is NOT by itself a full\none-loop matching for arbitrary unprovided EFT1 operators or schemes.\n"

from dataclasses import dataclass
import math
from typing import Mapping

import numpy as np

LOOP = 16.0 * math.pi**2


def _finite(a: np.ndarray, label: str) -> np.ndarray:
    x = np.asarray(a)
    if not (np.isfinite(x.real).all() and np.isfinite(x.imag).all()):
        raise ValueError(f"Nonfinite {label}")
    return x


def b0bar(m2a: float, m2b: float, mu: float) -> float:
    """MSbar finite B0(0; m_a^2,m_b^2), mass squares in GeV^2; mu in GeV.

    Numerically stable for exactly and nearly degenerate positive masses.
    Allows one massless propagator for independent hard-expansion diagnostics.
    Independent reference for Numerical.matching.ScalarMatching.b0bar;
    retain separate evaluation to avoid a self-comparison.
    """
    a, b, mu = float(m2a), float(m2b), float(mu)
    if not (math.isfinite(a) and math.isfinite(b) and math.isfinite(mu)):
        raise ValueError("Masses and scale must be finite")
    if a < 0 or b < 0 or a+b <= 0 or mu <= 0:
        raise ValueError("Mass squares must be nonnegative with at least one positive; scale must be positive")
    if min(a,b) == 0:
        return 1.0 - math.log(max(a,b)/(mu*mu))
    c = 0.5 * (a + b)
    d = (a - b) / (a + b)
    if abs(d) < 1.0e-3:
        # (a ln a - b ln b)/(a-b) = ln(c)+1-d^2/6-d^4/20-...
        d2 = d * d
        return -math.log(c / (mu * mu)) + d2 / 6 + d2*d2/20 + d2**3/42
    # Log ratios prevent overflow when the common mass scale is large.
    return 1.0 - (a * math.log(a/(mu*mu)) - b * math.log(b/(mu*mu))) / (a - b)


def partition_scalar_pairs(C, quartic, retained, groups, *, scalar_axes=(-2,-1), weights=None):
    """Independent ordered-pair tensor sum partitioned by real scalar groups.

    C may have arbitrary spectator indices; scalar_axes identifies its two
    scalar legs. quartic is indexed [external,external,internal,internal].
    groups must partition all real fields. Include every pair containing an
    integrated index, and no retained-retained pair. Optional symmetric
    weights (e.g. B0bar) multiply the internal pairs before contraction.
    This is a tensor diagnostic, not an EFT2 matching prescription.
    """
    c = np.moveaxis(np.asarray(_finite(C, "Wilson tensor"), complex), scalar_axes, (-2,-1))
    q = np.asarray(_finite(quartic, "quartic tensor"))
    n = c.shape[-1]
    retained = tuple(retained)
    groups = {name: tuple(indices) for name, indices in groups.items()}
    indices = [i for block in groups.values() for i in block]
    if (c.shape[-2] != n or q.shape != (n,)*4 or not retained
            or len(set(retained)) != len(retained) or not set(retained) <= set(range(n))
            or not groups or any(not block for block in groups.values())
            or sorted(indices) != list(range(n))
            or any(set(block) & set(retained) and not set(block) <= set(retained)
                   for block in groups.values())):
        raise ValueError("Invalid scalar index partition")
    if (np.linalg.norm(c-c.swapaxes(-2,-1)) > 1e-8*max(1e-25,np.linalg.norm(c))
            or np.linalg.norm(q-q.swapaxes(-2,-1)) > 1e-8*max(1e-25,np.linalg.norm(q))
            or np.any(q.imag != 0)):
        raise ValueError("Broken real-scalar tensor symmetry")
    if weights is not None:
        w = np.asarray(_finite(weights, "pair weights"))
        if w.shape != (n,n) or not np.allclose(w,w.T) or np.any(w.imag != 0):
            raise ValueError("Invalid real symmetric pair weights")
        c = c*w
    out = {}
    names = list(groups)
    for ix, name in enumerate(names):
        a = groups[name]
        for other in names[ix:]:
            b = groups[other]
            if set(a) <= set(retained) and set(b) <= set(retained):
                continue
            def block(x,y):
                return np.einsum("abcd,...cd->...ab",
                    q[np.ix_(retained,retained,x,y)],
                    c[...,x,:][...,y], optimize=True)
            value = block(a,b)
            if name != other:
                value += block(b,a)
            out[(name,other)] = np.moveaxis(value, (-2,-1), scalar_axes)
    return out


def weinberg_tensor() -> np.ndarray:
    """Dimensionless Weinberg external tensor T[i,j,A,B].

    H=(h0+i*h1,h2+i*h3)/sqrt(2), epsilon_01=+1,
    O5=(L^i eps_ij H^j)(L^k eps_kl H^l), symmetric in real Higgs legs.
    The output normalization is C5*T; the source adapter must use the same
    Lorentz, flavour and Lagrangian prefactors. No hidden conjugation.
    """
    eps = np.array([[0.0, 1.0], [-1.0, 0.0]], complex)
    t = np.array([[1, 1j, 0, 0], [0, 0, 1, 1j]], complex)/math.sqrt(2)
    v = eps @ t
    out = np.einsum("ia,jb->ijab", v, v, optimize=True)
    return 0.5 * (out + out.swapaxes(2, 3))


@dataclass(frozen=True)
class EigenBasis:
    masses2: np.ndarray
    U: np.ndarray

    @classmethod
    def from_mass2(cls, mass2: np.ndarray) -> "EigenBasis":
        m = np.asarray(_finite(mass2, "real mass-squared tensor"))
        if m.ndim != 2 or m.shape[0] != m.shape[1] or m.shape[0] < 2:
            raise ValueError("mass2 must be square with at least two real scalar components")
        if np.any(m.imag != 0):
            raise ValueError("Real scalar components require a real symmetric mass2")
        m = m.real
        if not np.allclose(m, m.T, rtol=1e-11, atol=1e-10):
            raise ValueError("Non-symmetric scalar mass2")
        masses, U = np.linalg.eigh(m)
        if np.min(masses) <= 0:
            raise ValueError("Non-positive heavy scalar eigenvalue")
        if not np.allclose(U.T@m@U, np.diag(masses), rtol=1e-10, atol=1e-7):
            raise ValueError("Mass diagonalization failure")
        return cls(masses, U)


def check_tensors(C: np.ndarray, quartic: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    C = np.asarray(_finite(C, "C_LLSS"), complex)
    q = np.asarray(_finite(quartic, "lambda_HHSS"), complex)
    if C.shape != (3, 3, 2, 2, n, n):
        raise ValueError(f"C_LLSS shape should be (3,3,2,2,{n},{n}); got {C.shape}")
    if q.shape != (4, 4, n, n):
        raise ValueError(f"lambda_HHSS shape should be (4,4,{n},{n}); got {q.shape}")
    scale = max(float(np.max(abs(C))), 1e-30)
    if not np.allclose(C, C.transpose(1, 0, 3, 2, 4, 5), rtol=1e-9, atol=1e-10*scale):
        raise ValueError("C_LLSS violates combined lepton-generation/weak-index exchange")
    if not np.allclose(C, C.swapaxes(4, 5), rtol=1e-9, atol=1e-10*scale):
        raise ValueError("C_LLSS violates scalar-leg symmetry")
    scaleq = max(float(np.max(abs(q))), 1e-30)
    if not np.allclose(q, q.swapaxes(0, 1), rtol=1e-9, atol=1e-10*scaleq):
        raise ValueError("lambda violates external Higgs real-leg symmetry")
    if not np.allclose(q, q.swapaxes(2, 3), rtol=1e-9, atol=1e-10*scaleq):
        raise ValueError("lambda violates internal real-scalar leg symmetry")
    if np.any(q.imag != 0):
        raise ValueError("Quartic potential in a real scalar basis must be real")
    return C, q.real


def rotate_to_eigenbasis(C: np.ndarray, q: np.ndarray, U: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Real orthogonal rotation s_old = U s_eigen; no Hermitian conjugation."""
    c = np.einsum("fgijab,ak,bl->fgijkl", C, U, U, optimize=True)
    quartic = np.einsum("ABab,ak,bl->ABkl", q, U, U, optimize=True)
    return c, quartic


def project_weinberg(amplitude: np.ndarray, *, strict: bool = True,
                     tolerance: float = 1.0e-8) -> tuple[np.ndarray, float]:
    """Project full LLhh amplitude onto O5, rejecting non-Weinberg leftovers.

    The residual detects missing weak/Higgs tensor structures and, in a broken
    spectrum, possible higher-dimensional EWSB contamination. It cannot certify
    that the upstream CG normalization is correct.
    """
    amplitude = np.asarray(_finite(amplitude, "LLhh amplitude"), complex)
    if amplitude.shape != (3, 3, 2, 2, 4, 4):
        raise ValueError("Full amplitude must have shape (3,3,2,2,4,4)")
    T = weinberg_tensor()
    projection = np.einsum("fgijAB,ijAB->fg", amplitude, T.conj(), optimize=True)/np.vdot(T,T)
    leftover = amplitude - np.einsum("fg,ijAB->fgijAB", projection,T,optimize=True)
    residual = float(np.linalg.norm(leftover)/max(np.linalg.norm(amplitude),1e-30))
    flavor_residual = float(np.linalg.norm(projection - projection.T))
    if flavor_residual > tolerance * max(np.linalg.norm(projection), 1e-30):
        raise ValueError("Projected C5 is not complex symmetric")
    if strict and residual > tolerance:
        raise ValueError(f"LLHH tensor is not pure Weinberg: relative residual {residual:.4g}")
    return 0.5*(projection + projection.T), residual


def scalar_bubble_matching(
    C: np.ndarray,
    quartic: np.ndarray,
    mass_squared: np.ndarray,
    mu_s: float,
    *,
    reference_scale: float | None = None,
    group_names: list[str] | None = None,
) -> dict:
    """All heavy scalar eigenstates simultaneously at mu_s; no scalar EFT2.

    Each ordered eigenstate pair contributes exactly once to the tensor sum.
    The returned per-(unordered)-pair contribution includes its correct
    1 for a=a / 2 for a!=b multiplicity. Both scalar multiplets are kept.
    """
    basis = EigenBasis.from_mass2(mass_squared)
    n = len(basis.masses2)
    C, quartic = check_tensors(C, quartic, n)
    Cmass, qmass = rotate_to_eigenbasis(C, quartic, basis.U)
    mu_s = float(mu_s)
    mref = float(mu_s if reference_scale is None else reference_scale)
    if not (math.isfinite(mu_s) and math.isfinite(mref) and mu_s > 0 and mref > 0):
        raise ValueError("Invalid matching or reference scale")
    if group_names is not None and len(group_names) != n:
        raise ValueError("group_names must specify each real scalar component")

    amp = np.zeros((3,3,2,2,4,4),dtype=complex)
    amp_ref = np.zeros_like(amp)
    pair_amplitudes: dict[str, np.ndarray] = {}
    pair_data: list[dict] = []
    scalelog = 2*math.log(mu_s/mref)
    for a in range(n):
        for b in range(a,n):
            # Non-diagonal scalar vertices carry both ordered contractions.
            factor = 1 if a==b else 2
            contraction = np.einsum("fgij,AB->fgijAB", Cmass[...,a,b],qmass[...,a,b],optimize=True)
            b_ref = b0bar(basis.masses2[a],basis.masses2[b],mref)
            b_mu = b_ref + scalelog
            pair = -factor * contraction * b_mu/(2*LOOP)
            key = f"e{a:02d}_e{b:02d}"
            pair_amplitudes[key] = pair
            amp += pair
            amp_ref += -factor * contraction*b_ref/(2*LOOP)
            participation = None
            if group_names is not None:
                participation = {
                    label:[float(np.sum(basis.U[np.array(group_names)==label,k]**2)) for k in (a,b)]
                    for label in dict.fromkeys(group_names)
                }
            pair_data.append({"pair":key,"eigenstate_indices":[a,b],
                              "masses_gev":[float(math.sqrt(basis.masses2[k])) for k in (a,b)],
                              "multiplicity":factor,
                              "b0_msbar_at_mu_s":b_mu,
                              "b0_finite_at_reference":b_ref,
                              "b0_explicit_mu_log":scalelog,
                              "scalar_species_participation":participation,
                              "frobenius_norm_full_amplitude":float(np.linalg.norm(pair))})

    return {"amplitude":amp,"amplitude_finite_reference":amp_ref,
            "amplitude_scale_log":amp-amp_ref,
            "pair_amplitudes":pair_amplitudes,"pair_data":pair_data,
            "eigenvalues_sq_gev2":basis.masses2,
            "mass_rotation_U":basis.U,
            "mu_s_gev":mu_s,"reference_scale_gev":mref}


def match_c5(C: np.ndarray, quartic: np.ndarray, mass_squared: np.ndarray,
             mu_s: float, *, c5_eft1: np.ndarray | None = None,
             group_names: list[str] | None = None, reference_scale: float | None = None,
             strict_projection: bool = True, tolerance: float = 1e-8) -> dict:
    """Add transported EFT1 C5(mu_s) once and project the simultaneous scalar loop."""
    result = scalar_bubble_matching(C,quartic,mass_squared,mu_s,
                                    reference_scale=reference_scale,group_names=group_names)
    bubble, residual = project_weinberg(result["amplitude"],strict=strict_projection,tolerance=tolerance)
    ref, _ = project_weinberg(result["amplitude_finite_reference"],strict=False)
    logs, _ = project_weinberg(result["amplitude_scale_log"],strict=False)
    direct = np.zeros((3,3),complex) if c5_eft1 is None else np.asarray(_finite(c5_eft1, "C5_EFT1"),complex)
    if direct.shape != (3,3) or not np.allclose(direct,direct.T,rtol=1e-10,atol=1e-28):
        raise ValueError("C5_EFT1 must be a symmetric complex 3x3 matrix")
    pair_c5 = {}
    for key,amplitude in result["pair_amplitudes"].items():
        pair_c5[key],_ = project_weinberg(amplitude,strict=False)
    total = direct + bubble
    return {**result,"c5_eft1":direct,"c5_scalar_bubble":bubble,
            "c5_reference_finite":ref,"c5_explicit_mu_log":logs,
            "c5_total":total,"pair_c5":pair_c5,
            "projection_residual":residual,
            "projection_passed":residual<=tolerance,
            "rge_log_identity": "d(delta_C5)/d ln(mu_s) = -project(lambda*C)/(16*pi^2) at fixed masses and couplings"}


# joint_scalar_source original reference
import sys as _v59_sys

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from typing import Any
import json
import math
import numpy as np
from typing import Mapping

# two_model_joint_scalar_batch9 reference
two_model_joint_scalar_batch9_MODELS = ('A_-4', 'D_-2')
two_model_joint_scalar_batch9_B1_SUBDIR = Path('output/parallel_t3/full_general_batch1/thesis_full_general_batch1_v1')
two_model_joint_scalar_batch9_B2_SUBDIR = Path('output/parallel_t3/full_general_batch2/thesis_full_general_batch2_raw_v1')
SYMBOLIC_SUBDIR = Path('output/full16_symbolic')
# These archived tree seeds are byte-identical to the current thesis Batch2
# F-tree source for A_-4 and D_-2, as inspected in repository main.
# Verify again on the user's local checkout before evaluating their tensors.
ORIGINAL_F_TREE_SEED = {
    'A_-4': Path('output/general_observable/fermion_first_all16_v1/A_m4/data/eft1_after_F_wilson_seed.json'),
    'D_-2': Path('output/general_observable/fermion_first_self_fix_v2/D_m2/data/eft1_after_F_wilson_seed.json'),
}
two_model_joint_scalar_batch9_FORMAT = 't3-thesis-source-derived-llss-joint-scalar-batch9-v1'
UNCOMPUTED = (
    'Finite renormalised full one-loop F-hard Wilson matching (UV minus EFT1 soft)',
    'Complete seven-channel EFT1 Wilson evolution (only scalar-pair leading log here)',
    'Complete scalar-threshold one-loop hard/soft and inherited operator inventory',
    'Absolute signed Matchete GammaCC-to-Weyl normalisation',
    'Full-general physical C5(100 GeV), Takagi masses, PMNS, NuFIT fit',
)


class IntegrationBlocked(ValueError):
    """Missing or incompatible source data; no synthetic result is substituted."""


def two_model_joint_scalar_batch9_insist(ok: bool, explanation: str) -> None:
    if not ok:
        raise IntegrationBlocked(explanation)


def sha(path: Path) -> str:
    two_model_joint_scalar_batch9_insist(path.is_file(), f'Missing source: {path}')
    return sha256(path.read_bytes()).hexdigest()


def real_scalar(value: Any, name: str, *, positive: bool = False) -> float:
    """Convert explicitly finite real RGBeta scalar, never discard an imaginary part."""
    a = np.asarray(value, dtype=np.complex128)
    two_model_joint_scalar_batch9_insist(a.shape == () and np.isfinite(a).all(), f'{name}: expected finite scalar')
    z = complex(a)
    two_model_joint_scalar_batch9_insist(abs(z.imag) <= 1e-12 * max(1.0, abs(z.real)),
           f'{name}: non-negligible imaginary component {z.imag}')
    x = float(z.real)
    two_model_joint_scalar_batch9_insist(math.isfinite(x) and (not positive or x > 0),
           f'{name}: non-finite or non-positive scalar')
    return x


def quartic_source_path(root: Path, model: str) -> Path:
    """Original (unsplit) native HHSS CG source, NOT the D split-field seed.

    D's split-field Batch2 quartic export omits unsplit NewScalar2 channels;
    source_quartic_v4 instead converts the original-field Matchete quartics
    into the split named matching basis with the existing real rotation.
    """
    two_model_joint_scalar_batch9_insist(model in two_model_joint_scalar_batch9_MODELS, f'Unsupported model {model}')
    family, alpha = model.split('_')
    tag = ('m' + alpha[1:]) if alpha.startswith('-') else ('p' + alpha[1:])
    return root / SYMBOLIC_SUBDIR / f'T3_{family}_alpha_{tag}' / 'data' / 'eft1_after_F_scalar_quartic_seed.json'


@dataclass(frozen=True)
class SourceSnapshot:
    model: str
    trajectory: Any
    uv_values: dict[str, Any]
    running: Any
    b1_folder: Path
    b2_folder: Path
    boundary_seed: Path
    quartic_seed: Path
    provenance: dict[str, str]
    extras_nonzero: dict[str, dict[str, float]]


def two_model_joint_scalar_batch9_load_snapshot(root: Path, model: str) -> SourceSnapshot:
    """Read exact saved scale endpoints with checked Batch1 input file hashes."""
    from validation.rge.background.contracts import load_batch1
    from validation.matching.scalar.benchmark_inputs import numerical_benchmark_v5_RunningSnapshot as RunningSnapshot

    root = Path(root).resolve()
    two_model_joint_scalar_batch9_insist(model in two_model_joint_scalar_batch9_MODELS, f'Unsupported model {model}')
    b1 = root / two_model_joint_scalar_batch9_B1_SUBDIR / model
    b2 = root / two_model_joint_scalar_batch9_B2_SUBDIR / model
    trajectory = load_batch1(b1)
    two_model_joint_scalar_batch9_insist(trajectory.model == model, f'{model}: Batch1 model mismatch')
    scales = trajectory.manifest['scales_gev']
    two_model_joint_scalar_batch9_insist(scales == {'UV': 1e7, 'F': 1e5, 'S': 1e3, 'low': 100},
           f'{model}: unexpected RG scale hierarchy')
    at_f = trajectory.fermion_matching_input()
    at_s = trajectory.scalar_matching_input()
    two_model_joint_scalar_batch9_insist(at_f.get('all_heavy_fermions_to_integrate_out_together') is True and
           at_f.get('both_heavy_scalar_multiplets_remain_light') is True and
           at_s.get('both_heavy_scalar_multiplets_to_integrate_out_together') is True,
           f'{model}: threshold decoupling order is inconsistent')
    uv_values = at_f['native_uv_rgbeta_couplings_at_muF']
    from validation.rge.background.contracts import decode_native
    for key in ('MF', 'y1', 'y2'):
        two_model_joint_scalar_batch9_insist(key in uv_values, f'{model}: missing F-endpoint {key}')
        a = np.asarray(decode_native(uv_values[key]), dtype=np.complex128)
        two_model_joint_scalar_batch9_insist(a.shape == (3, 3) and np.isfinite(a).all(),
               f'{model}: bad 3x3 F-endpoint {key}')
    eft = trajectory.at_scalar_threshold()
    native_at_s = at_s.get('native_eft1_rgbeta_couplings_at_muS', {})
    two_model_joint_scalar_batch9_insist(set(native_at_s) == set(eft),
           f'{model}: saved scalar handoff and RG endpoint inventories differ')
    for name in eft:
        observed = np.asarray(decode_native(native_at_s[name]), dtype=np.complex128)
        two_model_joint_scalar_batch9_insist(np.allclose(observed, eft[name], rtol=1e-13, atol=1e-11),
               f'{model}: scalar endpoint {name} differs from source trajectory')

    # RunningSnapshot supplies values in the native RGBeta coordinate system.
    # Complex phases are retained. The Matchete coordinate *identification* is
    # the existing v5 candidate map and must not be reported as established.
    numeric: dict[str, Any] = {}
    for name, value in eft.items():
        a = np.asarray(value, dtype=np.complex128)
        if a.shape != ():
            continue   # SM Yukawa matrices are not scalar couplings
        z = complex(a)
        two_model_joint_scalar_batch9_insist(np.isfinite([z.real, z.imag]).all(),
               f'{model}: nonfinite scalar RG coordinate {name}')
        numeric[name] = ({'real': float(z.real), 'imag': float(z.imag)}
                         if abs(z.imag) > 1e-12 * max(1.0, abs(z.real))
                         else float(z.real))
    m1 = real_scalar(eft['mS1Sq'], 'mS1Sq', positive=True)
    m2 = real_scalar(eft['mS2Sq'], 'mS2Sq', positive=True)
    if model == 'D_-2':
        two_model_joint_scalar_batch9_insist('muT3GeneralS2Sq' in numeric and 'y2Conj' in uv_values,
               'D(-2): missing scalar self-bilinear or extra Yukawa')
        extras = sorted(k for k in eft if k.startswith('lambdaT3GeneralQ'))
        two_model_joint_scalar_batch9_insist(len(extras) == 5, 'D(-2): expected five independently evolved extra quartics')
    else:
        two_model_joint_scalar_batch9_insist(not any(k.startswith('lambdaT3GeneralQ') for k in eft),
               'A(-4): unexpected general quartics')
    extras_nonzero = {}
    for name in sorted(k for k in eft if k.startswith('lambdaT3GeneralQ')):
        z = complex(np.asarray(eft[name]))
        if z != 0:
            extras_nonzero[name] = {'real': float(z.real), 'imag': float(z.imag)}

    running = RunningSnapshot(
        model=model, source=b1/'scalar_matching_input.json',
        sha256=sha(b1/'scalar_matching_input.json'),
        mu_f=float(scales['F']), mu_s=float(scales['S']),
        scalar_mass1_sq=m1, scalar_mass2_sq=m2,
        couplings=numeric,
        evidence={'source': 'Batch1 general UV/EFT1 RGBeta trajectory at actual muS',
                  'native_matchete_scalar_coupling_aliases_certified': False},
    )
    native_status = b2/'native_matching/native_status.json'
    native_seed = b2/'native_matching/data/eft1_after_F_wilson_seed.json'
    for path in (native_status, native_seed):
        two_model_joint_scalar_batch9_insist(path.is_file(), f'{model}: missing saved full-general F match {path}')
    status = json.loads(native_status.read_text(encoding='utf-8-sig'))
    doc = json.loads(native_seed.read_text(encoding='utf-8-sig'))
    two_model_joint_scalar_batch9_insist(status.get('model') == model and status.get('integrated_fields') == ['F']
           and status.get('heavy_flavour_count') == 3,
           f'{model}: full-general raw F-stage status invalid')
    two_model_joint_scalar_batch9_insist(doc.get('IntegratedFields') == ['F'] and
           doc.get('ActiveHeavyFields') == ['S1', 'S2'] and
           doc.get('TreeWilsonTermCount') == (2 if model == 'A_-4' else 8),
           f'{model}: full-general F-tree operator inventory changed')
    original_tree_seed = root / ORIGINAL_F_TREE_SEED[model]
    two_model_joint_scalar_batch9_insist(sha(native_seed) == sha(original_tree_seed),
           f'{model}: archived F-tree native CG source differs from current full-general thesis Batch2')
    original_seed = quartic_source_path(root, model)
    provenance = {p.name + ':' + str(i): sha(p) for i, p in enumerate((
        b1/'manifest.json', b1/'fermion_matching_input.json',
        b1/'scalar_matching_input.json', native_status, native_seed,
        original_tree_seed, original_seed
    ))}
    return SourceSnapshot(model, trajectory, uv_values, running,
                          b1, b2, native_seed, original_seed,
                          provenance, extras_nonzero)

# two_model_hard_general_batch10 reference
two_model_hard_general_batch10_B1_SUBDIR = two_model_joint_scalar_batch9_B1_SUBDIR
two_model_hard_general_batch10_B2_SUBDIR = two_model_joint_scalar_batch9_B2_SUBDIR
two_model_hard_general_batch10_MODELS = two_model_joint_scalar_batch9_MODELS
two_model_hard_general_batch10_load_snapshot = two_model_joint_scalar_batch9_load_snapshot
two_model_hard_general_batch10_insist = two_model_joint_scalar_batch9_insist

B9 = Path('output/parallel_t3/thesis_full_general_joint_scalar_batch9_v1')
LAURENT = Path('output/parallel_t3/full_general_batch2/thesis_full_general_batch2_laurent_v2')
EXTRA_D = Path('output/general_observable/lo_certification_couplings/'
               'ws2_quartic_completion_v1/D_m2/exact_extra_HHSS_reference_tensors.json')
REGISTRY = Path('RGE/running/rgbeta/QuarticRegistry.json')
two_model_hard_general_batch10_FORMAT = 't3-thesis-hard-general-hhss-batch10-v1'
REF_FORMAT = 't3-ws2-extra-hhss-exact-su2-reference-space-v1'
EXPECTED_D = {
    (0, 2, 0, 1, 0, 1): 'lambdaT3GeneralQ020101I1',
    (1, 1, 0, 0, 0, 2): 'lambdaT3GeneralQ110002I1',
}
LOOP = 16.0 * math.pi**2


def digest(path: Path) -> str:
    two_model_hard_general_batch10_insist(Path(path).is_file(), 'Missing source file: ' + str(path))
    return sha256(Path(path).read_bytes()).hexdigest()


def matrix_json(a: np.ndarray) -> dict:
    x = np.asarray(a, dtype=np.complex128)
    two_model_hard_general_batch10_insist(x.shape == (3, 3) and np.isfinite(x).all(), 'Expected finite 3x3 matrix')
    return {'real': x.real.tolist(), 'imag': x.imag.tolist()}


def matrix(value: Any, name: str = 'coefficient', *, symmetric: bool = True) -> np.ndarray:
    """Decode both actual source-specific complex 3x3 JSON representations.

    Batch 9 serialises one ``{'real': 3x3, 'imag': 3x3}`` matrix object.
    ``numerical_unsubtracted_source`` instead calls ``encode_native``, which
    serialises a 3x3 list of ``{'real': x, 'imag': y}`` entries.  Preserve
    all complex phases and the ordered flavour indices before any optional
    (complex *transpose*, never Hermitian) symmetrisation by the caller.
    """
    if isinstance(value, Mapping):
        two_model_hard_general_batch10_insist(set(value) == {'real', 'imag'},
               name + ': expected a real/imag matrix object')
        try:
            real = np.asarray(value['real'], dtype=float)
            imag = np.asarray(value['imag'], dtype=float)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError(name + ': invalid scalar values in matrix object') from exc
        two_model_hard_general_batch10_insist(real.shape == imag.shape == (3, 3),
               name + ': real/imag matrix components must both be 3x3')
        a = real + 1j * imag
    elif isinstance(value, list):
        # The existing native-JSON encoder operates recursively per element.
        two_model_hard_general_batch10_insist(len(value) == 3 and all(
            isinstance(row, list) and len(row) == 3 and all(
                isinstance(z, Mapping) and set(z) == {'real', 'imag'}
                for z in row) for row in value),
            name + ': expected a 3x3 list of real/imag complex entries')
        try:
            real = np.asarray([[z['real'] for z in row] for row in value], dtype=float)
            imag = np.asarray([[z['imag'] for z in row] for row in value], dtype=float)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError(name + ': invalid native complex-entry values') from exc
        a = real + 1j * imag
    else:
        raise ValueError(name + ': unknown source complex-matrix JSON encoding')
    two_model_hard_general_batch10_insist(a.shape == (3, 3) and np.isfinite(a).all(),
           name + ': coefficient must be a finite complex 3x3 matrix')
    if symmetric:
        two_model_hard_general_batch10_insist(np.allclose(a, a.T, rtol=1e-9, atol=1e-23),
               name + ' not complex-symmetric')
    return a


def symmetric(a: np.ndarray) -> np.ndarray:
    a = np.asarray(a, dtype=complex)
    two_model_hard_general_batch10_insist(a.shape == (3, 3) and np.isfinite(a).all(), 'Bad ordered 3x3 tensor')
    return a + a.T


def _coeff(value: Any, label: str) -> complex:
    """Decode explicitly supplied RGBeta scalar without ignoring its phase."""
    if isinstance(value, dict) and set(value) == {'real', 'imag'}:
        z = complex(float(value['real']), float(value['imag']))
    elif isinstance(value, (int, float, complex, np.number)) and not isinstance(value, bool):
        z = complex(value)
    else:
        raise ValueError(label + ': invalid numerical scalar encoding')
    two_model_hard_general_batch10_insist(np.isfinite([z.real, z.imag]).all(), label + ' must be finite scalar')
    return z


def _reference_number(s: str) -> float:
    """Parse source-authored exact radical; no arbitrary executable code."""
    import sympy as sp
    from sympy.parsing.sympy_parser import parse_expr
    two_model_hard_general_batch10_insist(isinstance(s, str) and s and len(s) <= 160 and
           all(c in '0123456789+-*/() .sqrt' for c in s),
           'Non-numeric exact SU2 tensor coefficient')
    expr = parse_expr(s, local_dict={'sqrt': sp.sqrt},
                      global_dict={'Integer': sp.Integer, 'Rational': sp.Rational,
                                   'Float': sp.Float, 'Pow': sp.Pow, 'Mul': sp.Mul,
                                   'Add': sp.Add}, evaluate=True)
    two_model_hard_general_batch10_insist(bool(expr.is_number and expr.is_real and expr.is_finite),
           'Non-real exact SU2 tensor coefficient')
    return float(expr.evalf(17))


def reference_hhss_tensor(rows: list[dict], z: complex, *, kind: str) -> np.ndarray:
    """Explicit fourth derivative q[H_A,H_B,S_a,S_b], original real basis.

    Each source row supplies an ordered (A,B,a,b) component. Insert the
    bosonic A/B and a/b exchanges once, preserving all relative signs.
    The source convention for its complex invariant is V4=-cP-c*P*.
    """
    two_model_hard_general_batch10_insist(kind in ('Re', 'Im') and isinstance(rows, list), 'Invalid reference channel')
    scale = z.real if kind == 'Re' else z.imag
    q = np.zeros((4, 4, 8, 8), float)
    seen: dict[tuple[int, int, int, int], float] = {}
    for row in rows:
        key = row.get('H1_H2_S1_S2_0based')
        two_model_hard_general_batch10_insist(isinstance(key, list) and len(key) == 4 and
               all(type(k) is int for k in key) and
               all(0 <= key[i] < (4 if i < 2 else 8) for i in range(4)),
               'Invalid reference four-point tensor coordinate')
        a, b, c, d = key
        val = scale * _reference_number(row['value_exact'])
        for orb in {(a,b,c,d),(b,a,c,d),(a,b,d,c),(b,a,d,c)}:
            if orb in seen:
                two_model_hard_general_batch10_insist(math.isclose(seen[orb], val, rel_tol=1e-12, abs_tol=1e-12),
                       'Conflicting exact reference components: ' + str(orb))
            seen[orb] = val
            q[orb] = val
    return q


def extra_hhss_from_source(doc: dict, registry: dict,
                            scalar_couplings: Mapping[str, Any]
                            ) -> tuple[dict[str, np.ndarray], dict]:
    """D2 extra channels; never silently drop an allowed HHSS coupling.

    Four other steps of this model's full generality remain separate:
    source CG/RGBeta normalization, finite F matching, complete scalar
    one-loop threshold inventory, and signed GammaCC spinor translation.
    """
    two_model_hard_general_batch10_insist(doc.get('format') == REF_FORMAT and doc.get('model') == 'D_-2',
           'Wrong D2 exact reference geometry')
    row = registry.get('models', {}).get('D_-2', {})
    new = row.get('new_rgbeta_symbols', [])
    source_map = {
        tuple(entry['counts']): entry['name'] for entry in new
        if sum(entry['counts'][:2]) == 2 and sum(entry['counts'][2:]) == 2
    }
    two_model_hard_general_batch10_insist(source_map == EXPECTED_D, 'D2 full-general HHSS registry changed')
    sectors = doc.get('monomial_sectors', [])
    two_model_hard_general_batch10_insist(len(sectors) == len(EXPECTED_D), 'D2 extra-HHSS reference channels incomplete')
    channels: dict[str, np.ndarray] = {}
    details = {}
    for sector in sectors:
        counts = tuple(sector.get('counts_H_BarH_S1_BarS1_S2_BarS2', []))
        two_model_hard_general_batch10_insist(counts in EXPECTED_D, 'Unexpected D2 HHSS reference sector')
        name = EXPECTED_D[counts]
        symbols = sector.get('source_registry_symbols', [])
        two_model_hard_general_batch10_insist(symbols == [{'rgbeta_symbol': name, 'source': 'new'}],
               'Extra HHSS source-to-RGBeta registry changed')
        references = sector.get('exact_reference_real_component_tensor_basis', [])
        two_model_hard_general_batch10_insist(len(references) == 1 and references[0].get('id') == 'reference_invariant_1',
               'D2 extra HHSS requires a unique exact reference invariant')
        two_model_hard_general_batch10_insist(name in scalar_couplings and name not in channels,
               'Missing nonzero-capable D2 HHSS coupling ' + name)
        z = _coeff(scalar_couplings[name], name)
        ref = references[0]
        q = reference_hhss_tensor(ref['Re_c_unit_tensor_components'], z, kind='Re')
        q += reference_hhss_tensor(ref['Im_c_unit_tensor_components'], z, kind='Im')
        two_model_hard_general_batch10_insist(np.isfinite(q).all() and np.max(abs(q-q.swapaxes(0,1))) < 1e-11 and
               np.max(abs(q-q.swapaxes(2,3))) < 1e-11,
               'D2 reference tensor not real/boson-symmetric')
        channels[name] = q
        details[name] = {'coupling': {'real': z.real, 'imag': z.imag},
                         'source_component_entries': {
                            'Re': len(ref['Re_c_unit_tensor_components']),
                            'Im': len(ref['Im_c_unit_tensor_components'])},
                         'Frobenius_original_real_basis': float(np.linalg.norm(q)),
                         'reference_coordinate_basis_is_canonical_SU2_not_certified_RGBeta': True}
    two_model_hard_general_batch10_insist(set(channels) == set(EXPECTED_D.values()), 'D2 extra HHSS loss')
    return channels, details


def matrix_metrics(a: np.ndarray, b: np.ndarray) -> dict:
    """Complex Frobenius diagnostics without fitting away missing counterterms."""
    a, b = np.asarray(a, complex), np.asarray(b, complex)
    two_model_hard_general_batch10_insist(a.shape == b.shape == (3, 3) and np.isfinite(a).all() and np.isfinite(b).all(),
           'Incompatible coefficient matrices')
    den = max(float(np.vdot(b,b).real), 1e-90)
    projection = complex(np.vdot(b, a) / den)
    difference = a - b
    return {'A_norm': float(np.linalg.norm(a)),
            'B_norm': float(np.linalg.norm(b)),
            'A_minus_B_norm': float(np.linalg.norm(difference)),
            'relative_to_B': float(np.linalg.norm(difference) /
                                   max(np.linalg.norm(b), 1e-100)),
            'complex_fit_coefficient_diagnostic_only':
                {'real': projection.real, 'imag': projection.imag},
            'fit_is_not_applied': True}


def _soft_response(c: np.ndarray, q: np.ndarray, mass2: np.ndarray,
                   mf: float, ms: float) -> dict:
    from validation.matching.scalar.joint_scalar_source import project_weinberg
    from validation.matching.scalar.joint_scalar_source import scalar_bubble_matching
    amplitude = np.einsum('pqijab,ABab->pqijAB', c, q, optimize=True)
    beta, ward_beta = project_weinberg(amplitude, strict=False)
    running = math.log(ms/mf) / LOOP * beta
    loop = scalar_bubble_matching(c, q, mass2, ms, reference_scale=mf)
    bubble, ward_bubble = project_weinberg(loop['amplitude'], strict=False)
    return {'beta': beta, 'leading_log': running, 'bubble': bubble,
            'total': running + bubble,
            'projection_residual_beta': float(ward_beta),
            'projection_residual_bubble': float(ward_bubble)}


def a4_seven_channel_diagnostic(snapshot, boundary) -> dict:
    """Evaluate the *complete seven-channel candidate* master beta at muF.

    This uses a formal identity native->RGBeta heavy-scalar basis. It is NOT
    substituted for Batch9's native-source scalar log, because the identity
    CG mapping and absolute signed GammaCC factor are not established.
    """
    from validation.rge.wilson.Aminus4EFT1Couplings import (
        BETA_NAMES, F_LABELS, S_LABELS, tensor_point,
    )
    from Numerical.matching.FermionMatching import embed_formal_source
    from validation.rge.wilson.workflow import beta, SYMMETRIC_TERMS
    from Numerical.running.Wilson import TensorBasis, c5_projection
    f = snapshot.running.mu_f
    s = snapshot.running.mu_s
    native = snapshot.trajectory.at('eft1', f)
    point = tensor_point(f, {name: native[name] for name in BETA_NAMES})
    full, bridge = embed_formal_source(
        boundary.raw, model='A_-4', fermion_labels=F_LABELS,
        scalar_labels=S_LABELS, heavy_source_from_target=None,
        spinor_signed_factor=None,
    )
    gauge = tuple((float(point.couplings[name]), tuple(zip(
        point.gauge[kind]['fermion'], point.gauge[kind]['scalar'])))
        for name, kind in (('gY','U1'),('g2','SU2'),('g3','SU3')))
    parts, backend = beta(full, point.Y, point.lambda4, gauge,
                          variant='fonseca_eq22_six_term')
    two_model_hard_general_batch10_insist(set(parts) == set(SYMMETRIC_TERMS), 'Seven-channel ADM inventory changed')
    fm = {label: i for i, label in enumerate(F_LABELS)}
    leptons = tuple((fm[f'L[{p},1]'], fm[f'L[{p},2]']) for p in (1,2,3))
    basis = TensorBasis(45, 12, leptons, (0,1,2,3))
    delta = {name: c5_projection(parts[name], basis)*math.log(s/f)/LOOP
             for name in SYMMETRIC_TERMS}
    for name, arr in delta.items():
        two_model_hard_general_batch10_insist(np.isfinite(arr).all() and
               np.allclose(arr, arr.T, rtol=1e-9, atol=1e-23),
               'Non-symmetric provisional A4 ADM projected term: ' + name)
    return {'status': 'SevenChannelCandidateProjected_FixedOrder_NotPhysical',
            'variant': 'fonseca_eq22_six_term',
            'backend': backend, 'model': 'A_-4',
            'formal_bridge': bridge,
            'numerical_channels': {k: matrix_json(v) for k,v in delta.items()},
            'projected_total': matrix_json(sum(delta.values(), np.zeros((3,3),complex))),
            'projected_total_Frobenius': float(np.linalg.norm(sum(delta.values(),np.zeros((3,3),complex)))),
            'includes_only_O_hbar_evolution_of_tree_source': True,
            'gamma_to_weyl_certified': False,
            'matchete_to_rgbeta_scalar_CG_basis_certified': False,
            'crossed_term_for_selected_variant_is_explicit_zero_candidate': True,
            'complete_full_general_D2_ADM_not_claimed': True}


# source_tensors independent reference
sourcetensors__doc = 'Independent validation calculations: source tensors.\n\nOriginal source-specific checks and their acceptance gates remain distinct.\n'

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from typing import Any
from typing import Callable
import json
import math
import re
import numpy as np
import sympy as sp



# source_quartic_v4 reference
source_quartic_v4_FORMAT = 't3-source-hhss-quartic-channel-export-v4'
ENDPOINT_FORMAT = 't3-source-quartic-scalar-endpoint-v4'
BACKGROUND_FORMAT = 't3-joint-scalar-conditional-background-v1'
POTENTIAL_CONVENTION = 'V=lambda_abcd*phi_a*phi_b*phi_c*phi_d/4!'


def _model_dimensions(model: str) -> tuple[int, int]:
    dims={'A':(1,3),'B':(2,2),'C':(2,2),'D':(3,1),'E':(3,3)}
    return dims[model[0]]


def source_seed_path(root: Path, model: str) -> Path:
    """The 16 original-field Matchete quartic seeds, not split/mixed EFT1 seeds."""
    from validation.matching.scalar.adapter import slug
    t=slug(model).split('_')[1]
    return Path(root)/f'T3_{model[0]}_alpha_{t}'/'data'/'eft1_after_F_scalar_quartic_seed.json'


def _coupling_name(inputform: str) -> str:
    # The source backend also enforces precisely one coupling per term.
    from validation.matching.scalar.adapter import require
    names=re.findall(r'Coupling\[([^,\]]+),',inputform)
    require(len(names)==1 and names[0].strip()!='',
            'every HHSS Matchete source term must contain precisely one coupling')
    return names[0].strip()


@dataclass(frozen=True)
class QuarticChannels:
    model: str
    seed_path: Path
    seed_sha256: str
    source_basis_labels: tuple[str, ...]
    by_name: dict[str, dict[tuple[int,int,int,int], sp.Expr]]
    seed_hhss_term_count: int
    seed_total_term_count: int
    parser: str

    @property
    def n(self) -> int:
        return len(self.source_basis_labels)


def build_source_channels(seed_path: Path, model: str,
                          *, builder: Callable[...,Any] | None = None) -> QuarticChannels:
    """Calculate each exact quartic channel in the ORIGINAL scalar basis.

    `builder` is injection solely for tests. Production uses
    RGE.running.intermediate.tensors.QuarticTensorAdapter.build_eft1_quartic_tensor.
    Expressions retain ALL source CGs, signs and factorials, unevaluated.
    """
    from validation.matching.scalar.adapter import read_json, require, digest as sourcetensors__digest
    seed_path=Path(seed_path)
    seed=read_json(seed_path)
    terms=seed.get('ScalarQuarticTerms')
    require(isinstance(terms,list) and isinstance(seed.get('CGRegistry'),list),
            f'no Matchete scalar quartic terms/CG registry: {seed_path}')
    require(seed.get('ScalarQuarticTermCount')==len(terms) and
            seed.get('IntegratedFields')==['F'] and
            seed.get('ActiveHeavyFields')==['S1','S2'],
            'not an all-F-first scalar-only EFT1 quartic source')
    if builder is None:
        from RGE.running.intermediate.tensors.QuarticTensorAdapter import build_eft1_quartic_tensor as builder
    d1,d2=_model_dimensions(model)
    n=2*(d1+d2)
    groups: dict[str,list[dict]]={}
    hhss=0
    for item in terms:
        require(isinstance(item,dict) and isinstance(item.get('TermInputForm'),str),
                'malformed native Matchete quartic term')
        h=item.get('HiggsFieldCount')
        s1=item.get('Scalar1FieldCount')
        s2=item.get('Scalar2FieldCount')
        require(all(type(i)==int and i>=0 for i in (h,s1,s2)) and h+s1+s2==4,
                'quartic field multiplicities invalid')
        if h != 2 or s1+s2 != 2:
            continue
        hhss+=1
        name=_coupling_name(item['TermInputForm'])
        groups.setdefault(name,[]).append(item)
    require(hhss>0, 'there are no HHSS quartic source terms; do not assume zero')
    result: dict[str,dict[tuple[int,int,int,int],sp.Expr]]={}
    for name,source_terms in sorted(groups.items()):
        only={'CGRegistry':seed['CGRegistry'],'ScalarQuarticTerms':source_terms}
        tensor=builder(only,d_s1=d1,d_s2=d2,shared_scalar=False)
        entries={}
        for key,expr in tensor.nonzero_items():
            key=tuple(int(i) for i in key)
            require(len(key)==4 and all(1<=i<=n+4 for i in key),
                    f'{name}: native quartic component outside original-field layout')
            hlegs=[i for i in key if i<=4]
            slegs=[i for i in key if i>=5]
            if len(hlegs)!=2 or len(slegs)!=2:
                continue
            local=(hlegs[0]-1,hlegs[1]-1,slegs[0]-5,slegs[1]-5)
            require(local not in entries, 'duplicate source tensor index')
            entries[local]=sp.simplify(expr)
        require(entries, f'{name}: source parser produced no HHSS quartic coordinates')
        result[name]=entries
    labels=('NewScalar1',)*(2*d1)+('NewScalar2',)*(2*d2)
    return QuarticChannels(model,seed_path,sourcetensors__digest(seed_path),labels,result,
                           hhss,len(terms),
                           'RGE.running.intermediate.tensors.QuarticTensorAdapter.build_eft1_quartic_tensor')


def symbolic_export(ch: QuarticChannels, boundary: SourceBoundary) -> dict:
    from validation.matching.scalar.adapter import SourceBoundary, require
    require(boundary.model==ch.model and len(boundary.labels)==ch.n,
            'quartic release differs in model or scalar dimension')
    original_basis_matches=tuple(boundary.labels)==ch.source_basis_labels
    return {'format':source_quartic_v4_FORMAT,'model':ch.model,'seed_quartic_sha256':ch.seed_sha256,
            'source_boundary_sha256':boundary.hash,
            'source_quartic_seed':str(ch.seed_path),
            'quartic_tensor_basis':'original complex (S1,S2) decomposed into canonical real fields',
            'source_real_scalar_labels':list(ch.source_basis_labels),
            'fermion_boundary_real_scalar_labels':list(boundary.labels),
            'source_basis_matches_fermion_boundary':original_basis_matches,
            'source_to_fermion_basis_rotation_required':not original_basis_matches,
            'potential_tensor_normalization':POTENTIAL_CONVENTION,
            'native_parser':ch.parser,
            'hhss_native_terms':ch.seed_hhss_term_count,
            'all_quartic_native_terms':ch.seed_total_term_count,
            'coupling_count':len(ch.by_name),
            'couplings_required_at_muS':sorted(ch.by_name),
            'channels':{name:[{'component_zero_based_HA_HB_Sa_Sb':list(key),
                               'exact_expr':sp.sstr(expr)}
                              for key,expr in sorted(entries.items())]
                        for name,entries in sorted(ch.by_name.items())},
            'native_scalar_quadratic_mass_at_muS_supplied':False,
            'quartic_couplings_at_muS_supplied':False,
            'normalization_GammaCC_to_Weyl_certified':False,
            'complete_general_scalar_potential_certified':False,
            'physical_C5_certified':False}


def _complex_number(v: Any, name: str) -> complex:
    from validation.matching.scalar.adapter import require
    if isinstance(v,bool): raise ValueError(f'{name}: boolean is not a coupling')
    if isinstance(v,(float,int)):
        z=complex(float(v))
    elif isinstance(v,dict) and set(v)=={'real','imag'}:
        z=complex(float(v['real']),float(v['imag']))
    else:
        raise ValueError(f'{name}: expected number or real/imag object')
    require(math.isfinite(z.real) and math.isfinite(z.imag),f'{name}: nonfinite')
    return z


def evaluate_channels(ch: QuarticChannels, couplings: dict[str,Any]) -> tuple[np.ndarray, tuple[str,...]]:
    """Source CG tensors evaluated at supplied SAME-scale numerical couplings.

    No missing coupling is defaulted to zero. A zero coupling must be explicit.
    """
    from validation.matching.scalar.adapter import require
    require(isinstance(couplings,dict), 'muS quartic coupling dictionary missing')
    names=tuple(sorted(ch.by_name))
    missing=set(names)-set(couplings)
    require(not missing, f'missing muS quartic values for {sorted(missing)}')
    vals={name:_complex_number(couplings[name],name) for name in names}
    # One real scalar potential must produce a real fully symmetric tensor.
    numeric=np.zeros((len(names),4,4,ch.n,ch.n),dtype=float)
    for index,name in enumerate(names):
        substitution={sp.Symbol(k):v for k,v in vals.items()}
        for (a,b,s,t),expr in ch.by_name[name].items():
            value=complex(sp.N(expr.subs(substitution),15))
            require(math.isfinite(value.real) and math.isfinite(value.imag),
                    f'{name}: nonfinite scalar component')
            require(abs(value.imag)<=1e-9*max(abs(value.real),abs(value.imag),1e-15),
                    f'{name}: potential component is complex; coupling reality/HC convention unresolved')
            for A,B in {(a,b),(b,a)}:
                for S,T in {(s,t),(t,s)}:
                    numeric[index,A,B,S,T]=value.real
    return numeric,names


def _validate_orthogonal(U: np.ndarray,n:int) -> None:
    from validation.matching.scalar.adapter import require
    require(np.isrealobj(U) and U.shape==(n,n) and np.isfinite(U).all() and
            np.allclose(U.T@U,np.eye(n),rtol=1e-10,atol=1e-10),
            'source original->boundary scalar map must be an orthogonal real n×n matrix')


def _mass2(value: Any,n:int) -> np.ndarray:
    from validation.matching.scalar.adapter import require
    a=np.asarray(value)
    require(np.isrealobj(a) and a.shape==(n,n) and np.isfinite(a).all() and
            np.allclose(a,a.T,rtol=1e-10,atol=1e-8),
            'muS source-real-basis scalar mass matrix must be finite, real, symmetric')
    a=np.asarray(a,float)
    EigenBasis.from_mass2(a)
    return a


def build_background(ch: QuarticChannels,boundary: SourceBoundary,
                     endpoint_path: Path,output_dir: Path) -> dict:
    """Construct v2/v3 compatible conditional background; no physical C5 claimed.

    Endpoint mass matrix and couplings must ALL be at same muS. For special
    scalar bases, the endpoint supplies and independently sources an explicit
    map: original_real_fields = R @ fermion_boundary_real_fields.
    """
    from validation.matching.scalar.adapter import CONVENTION, SourceBoundary, read_json, require, slug, digest as sourcetensors__digest
    e=read_json(endpoint_path)
    require(e.get('format')==ENDPOINT_FORMAT and e.get('model')==ch.model,
            'muS endpoint format/model incorrect')
    require(e.get('seed_quartic_sha256')==ch.seed_sha256 and
            e.get('source_boundary_sha256')==boundary.hash,
            'muS scalar endpoint is not hashed to Matchete source AND fermion boundary')
    require(e.get('renormalization_scheme')=='MSbar' and
            e.get('scalar_mass_origin') in ('unbroken_electroweak','EWSB_resummed') and
            e.get('both_scalar_multiplets_active_until_single_muS') is True and
            e.get('masses_and_quartics_at_same_muS') is True,
            'endpoint must declare common muS, scheme, unbroken/broken mass origin')
    mf=float(e.get('mu_f_gev',float('nan')))
    ms=float(e.get('mu_s_gev',float('nan')))
    ref=float(e.get('reference_scale_gev',ms))
    require(all(math.isfinite(x) for x in (mf,ms,ref)) and
            0<ms<=mf and ref>0 and abs(mf/boundary.mu_f_gev-1)<1e-10,
            'muS and muF scales invalid')
    provenance=e.get('provenance')
    require(isinstance(provenance,dict) and
            isinstance(provenance.get('scalar_coupling_trajectory'),str) and
            provenance['scalar_coupling_trajectory'].strip() and
            isinstance(provenance.get('scalar_mass_trajectory'),str) and
            provenance['scalar_mass_trajectory'].strip(),
            'endpoint needs actual numerical scalar mass AND coupling trajectory provenance')
    require(e.get('hhss_source_operator_set_reviewed') is True and
            isinstance(provenance.get('hhss_source_review'),str) and
            provenance['hhss_source_review'].strip(),
            'complete HHSS source operator inventory must be explicitly reviewed')
    n=ch.n
    mass_original=_mass2(e.get('mass_squared_gev2_original_real_basis_muS'),n)
    numeric,names=evaluate_channels(ch,e.get('quartic_couplings_muS'))
    if tuple(boundary.labels)==ch.source_basis_labels:
        require('original_real_equals_boundary_real_R' not in e,
                'ordinary same-basis model must not introduce an implicit field rotation')
        R=np.eye(n)
        transform='source and fermion boundary have identical canonical real component labels'
    else:
        provenance_map=provenance.get('original_to_boundary_basis_map')
        require(isinstance(provenance_map,str) and provenance_map.strip(),
                'special scalar case requires independently sourced original-to-boundary map')
        require(e.get('special_scalar_basis_transform_externally_validated') is True,
                'split/mixed scalar source basis transformation not validated')
        R=np.asarray(e.get('original_real_equals_boundary_real_R'))
        _validate_orthogonal(R,n)
        transform=provenance_map
    # original field vector = R @ boundary field vector
    mass_boundary=R.T@mass_original@R
    channels_boundary=np.einsum('cABij,ia,jb->cABab',numeric,R,R,optimize=True)
    summed=channels_boundary.sum(axis=0)
    require(np.isfinite(summed).all(),'nonfinite generated quartic tensor')
    EigenBasis.from_mass2(mass_boundary)
    output_dir=Path(output_dir)
    output_dir.mkdir(parents=True,exist_ok=True)
    name=slug(ch.model)
    target=output_dir/f'{name}.json'
    npz=output_dir/f'{name}.npz'
    require(not target.exists() and not npz.exists(),
            f'refusing to overwrite existing numerical background for {ch.model}')
    # All arrays now in boundary real component coordinates, so existing
    # conditional matching takes U = identity (no spurious second rotation).
    np.savez_compressed(npz,source_to_matching_real_U=np.eye(n),
                        mass_squared_gev2_muS=mass_boundary,
                        lambda_HHSS_muS=summed,
                        lambda_HHSS_channels_muS=channels_boundary)
    obj={'format':BACKGROUND_FORMAT,'model':ch.model,
         'source_boundary_sha256':boundary.hash,
         'source_scalar_real_labels':list(boundary.labels),
         'renormalization_scheme':'MSbar','tensor_convention':CONVENTION,
         'mu_f_gev':mf,'mu_s_gev':ms,'reference_scale_gev':ref,
         'scalar_mass_origin':e['scalar_mass_origin'],
         'same_muS_quartic_and_mass':True,'no_separate_scalar_threshold':True,
         'tensor_npz':npz.name,'quartic_channel_names':list(names),
         'provenance':{'source':f'Matchete seed {ch.seed_path}; muS endpoint {endpoint_path}',
                       'quartic_potential_normalization':POTENTIAL_CONVENTION,
                       'quartic_source_sha256':ch.seed_sha256,
                       'endpoint_sha256':sourcetensors__digest(endpoint_path),
                       'original_to_boundary_basis_map':transform,
                       'scalar_coupling_trajectory':provenance['scalar_coupling_trajectory'],
                       'scalar_mass_trajectory':provenance['scalar_mass_trajectory'],
                       'hhss_source_review':provenance['hhss_source_review']},
         'physical_C5_certified':False,
         'GammaCC_to_Weyl_normalization':None,
         'full_general_one_loop_operator_completeness_certified':False,
         'source_quartic_is_original_basis':True,
         'mass_quartic_rotated_into_fermion_boundary_basis':True}
    target.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return {'background_json':str(target),'background_npz':str(npz),
            'mu_s_gev':ms,'channels':list(names),
            'max_quartic_abs':float(np.max(abs(summed))),
            'basis_map':transform,'physical_C5_certified':False}

# source_su2_batch reference
source_su2_batch_FORMAT = 't3-eft1-full-su2-source-response-v1'
STATUS = 'SourceFactorisedFullSU2_NoQuartic'
SUMMARY_FORMAT = 't3-eft1-full-su2-source-response-batch-v1'
SUMMARY_STATUS = 'FullSU2SourceResponsesOnly_NotPhysicalC5'
EXPECTED_CONTRACTION = ('beta[p,q,i,j,H_A,H_B] = sum_{a<=b}(2-delta_ab)*'
                        'lambda[H_A,H_B,a,b]*C[p,q,i,j,a,b]')
EXPECTED_WEINBERG = '(1/2) C5[p,q] (nu_p H0 - e_p H+) (nu_q H0 - e_q H+)'


def parse_complex(raw: Any, shape: tuple[int, ...], name: str) -> np.ndarray:
    from validation.matching.scalar.adapter import require
    require(isinstance(raw, dict) and set(raw) == {'real', 'imag'},
            f'{name}: expected explicit real/imag parts')
    real = np.asarray(raw['real'], dtype=float)
    imag = np.asarray(raw['imag'], dtype=float)
    require(real.shape == shape and imag.shape == shape,
            f'{name}: invalid array shape (expected {shape})')
    value = real + 1j * imag
    require(np.isfinite(value).all(), f'{name}: nonfinite source coefficient')
    return value


def _close(a: np.ndarray, b: np.ndarray, label: str) -> float:
    from validation.matching.scalar.adapter import require
    error = float(np.max(np.abs(a - b)))
    scale = max(float(np.max(np.abs(a))), float(np.max(np.abs(b))), 1e-30)
    require(error <= 2e-9*scale + 1e-28,
            f'{label}: full SU2 source differs from fermion boundary (max {error:.4g})')
    return error


def validate_su2_response(path: Path, source: SourceBoundary) -> dict:
    """Verify every independently exported PL source, SU2 component and scalar pair.

    Only unordered scalar pairs with nonzero formal coefficient are exported;
    a pair can cancel in the sum even when individual PL sources are nonzero.
    """
    from validation.matching.scalar.adapter import SourceBoundary, read_json, require, digest as sourcetensors__digest
    o = read_json(path)
    require(o.get('format') == source_su2_batch_FORMAT and o.get('status') == STATUS,
            'unexpected full-SU2 source format/status')
    require(o.get('model') == source.model and o.get('source_boundary_sha256') == source.hash,
            'full-SU2 response is not tied to the current fermion release')
    require(float(o.get('mu_F_gev', -1)) == source.mu_f_gev and
            o.get('mu_S_gev') is None and
            o.get('N_GammaCC_to_Weyl') is None,
            'full-SU2 response is muF-only with undefined GammaCC factor')
    require(o.get('source_count') == len(source.source_indices),
            'source count differs from upstream boundary')
    for key in ('absolute_spinor_normalization_certified', 'physical_C5_computed',
                'complete_one_loop_operator_inventory_certified',
                'one_loop_fermion_hard_matching_included',
                'finite_joint_scalar_matching_included'):
        require(o.get(key) is False, f'{key}: false certification required')
    require(o.get('full_su2_contraction_convention') == EXPECTED_CONTRACTION,
            'SU2 response tensor convention changed')
    require(o.get('weinberg_tensor_convention') == EXPECTED_WEINBERG,
            'Weinberg convention changed; do not silently reinterpret')

    rows = o.get('source_resolved_blocks')
    require(isinstance(rows, list) and len(rows) == len(source.source_indices),
            'missing or repeated source SU2 blocks')
    n = len(source.labels)
    maxdiff = 0.0
    pairs_verified = 0
    source_nonzero = 0
    source_cancelled_pairs: dict[tuple[int, int], np.ndarray] = {}
    seen_source_indices: set[int] = set()
    for s, row in enumerate(rows):
        idx = row.get('matchete_source_index')
        require(idx == source.source_indices[s] and idx not in seen_source_indices,
                'Matchete PL source list order/identity changed')
        seen_source_indices.add(idx)
        entries = row.get('scalar_pairs')
        require(isinstance(entries, list), f'PL {idx}: scalar pair list missing')
        expected_pairs = {
            (a,b) for a in range(n) for b in range(a,n)
            if bool(np.any(source.by_source[s,...,a,b] != 0))
        }
        seen: set[tuple[int, int]] = set()
        for entry in entries:
            pair = entry.get('heavy_pair_one_based')
            require(isinstance(pair,list) and len(pair)==2 and
                    all(type(x) is int for x in pair), f'PL {idx}: malformed scalar pair')
            a,b = pair[0]-5,pair[1]-5
            require(0 <= a <= b < n and (a,b) not in seen,
                    f'PL {idx}: repeated/out-of-range/noncanonical scalar pair')
            seen.add((a,b))
            multiplicity = 1 if a==b else 2
            require(entry.get('ordered_pair_multiplicity') == multiplicity,
                    f'PL {idx} pair {(a,b)}: wrong ordered multiplicity')
            actual = parse_complex(entry.get('LLSS_C_pqij_per_NGamma_GeV_inv'),
                                   (3,3,2,2), f'PL {idx} pair {(a,b)}')
            expected = source.by_source[s,...,a,b]
            maxdiff = max(maxdiff, _close(actual, expected,
                         f'PL {idx} pair {(a,b)}'))
            source_cancelled_pairs[(a,b)] = (source_cancelled_pairs.get(
                (a,b), np.zeros((3,3,2,2), complex)) + actual)
            pairs_verified += 1
            if bool(np.any(actual!=0)):
                source_nonzero += 1
        require(seen == expected_pairs,
                f'PL {idx}: full-SU2 response omitted or added scalar pairs; '
                f'missing={sorted(expected_pairs-seen)}, extra={sorted(seen-expected_pairs)}')
    for (a,b), tensor in source_cancelled_pairs.items():
        maxdiff = max(maxdiff, _close(tensor, source.raw[...,a,b],
                         f'combined scalar pair {(a,b)}'))
    return {
        'full_su2_source_file_sha256': sourcetensors__digest(path),
        'source_boundary_sha256': source.hash,
        'source_count_verified': len(rows),
        'unordered_source_scalar_pairs_verified': pairs_verified,
        'nonzero_source_scalar_pairs': source_nonzero,
        'distinct_pair_count_before_cancellation': len(source_cancelled_pairs),
        'distinct_pair_count_after_cancellation': sum(
            bool(np.any(source.raw[...,a,b] != 0)) for a,b in source_cancelled_pairs),
        'max_component_abs_error_gev_inverse': maxdiff,
        'full_two_lepton_SU2_component_parity': True,
        'physical_GammaCC_normalization_certified': False,
        'full_one_loop_certified': False,
    }


def validate_su2_manifest(dir_path: Path, release_dir: Path, *,models: tuple[str,...]) -> dict:
    from validation.matching.scalar.adapter import read_json, require, digest as sourcetensors__digest
    report = read_json(dir_path/'summary.json')
    require(report.get('format') == SUMMARY_FORMAT and
            report.get('status') == SUMMARY_STATUS,
            'full-SU2 batch summary version/status changed')
    require(report.get('model_count') == 16 and
            report.get('fermion_release_summary_sha256') == sourcetensors__digest(release_dir/'summary.json'),
            'full-SU2 source manifest disagrees with 16-model fermion source release')
    require(report.get('quartic_input_kind') == 'none' and
            report.get('physical_C5_computed') is False and
            report.get('source_spinor_normalization_certified') is False,
            'source SU2 response has been mislabeled as physical')
    rows = report.get('models')
    require(isinstance(rows,list) and len(rows)==16, 'expected all 16 source SU2 records')
    indexed={}
    for row in rows:
        model=row.get('model')
        require(isinstance(model,str) and model not in indexed,
                'invalid or duplicate model in SU2 manifest')
        require(row.get('status') == STATUS, 'SU2 model is not in expected source-only state')
        indexed[model]=row
    require(set(models).issubset(indexed), 'missing requested model in full SU2 manifest')
    return indexed


def independent_source_beta_check(source: SourceBoundary,
                                  background: ScalarBackground,
                                  *, relative_tol: float = 2e-9) -> dict:
    """Contract all source scalar pairs directly, then compare with rotated beta.

    This check is independent of the per-source quartic-pivot (H0R-only) worker.
    It tests all four Higgs coordinates and both lepton SU2 indices at once.
    The source carries no certified spinor factor; the beta remains per unit N.
    """
    from validation.matching.scalar.adapter import ScalarBackground, SourceBoundary, _beta_project, _rotate, require
    U=background.U
    q=background.quartic
    q_src=np.einsum('ABkl,ak,bl->ABab',q,U,U,optimize=True)
    C=source.raw
    # Distinct unordered a,b: C_ab = C_ba, q_ab = q_ba.
    full=np.zeros((3,3,2,2,4,4),complex)
    for a in range(len(source.labels)):
        for b in range(a,len(source.labels)):
            full += (1 if a==b else 2)*np.einsum(
                'fgij,AB->fgijAB',C[...,a,b],q_src[...,a,b],optimize=True)
    direct, direct_res=project_weinberg(full,strict=False)
    rotated,_=_beta_project(_rotate(C,U),q,strict=False)
    diff=float(np.max(abs(direct-rotated)))
    scale=max(float(np.max(abs(direct))),float(np.max(abs(rotated))),1e-30)
    require(diff <= relative_tol*scale+1e-28,
            f'full-SU2 unordered scalar-pair beta differs from rotated tensor: {diff}')
    return {'full_SU2_unordered_pair_beta_parity':True,
            'beta_C5_16pi2_per_N_max_abs_error_gev_inverse':diff,
            'weinberg_projection_residual':direct_res,
            'quartic_mass_at_single_muS':background.mu_s,
            'conditional_on_unknown_GammaCC_normalization':True}


def audit_signed_evidence(native: Path, signed: Path,
                          source_release_dir: Path) -> dict:
    """Read existing evidence without inferring GammaCC phase from contact algebra.

    Missing reports remain explicit; a blocked native Feynman rule report does
    not invalidate the source-polynomial audit, but does block physical C5.
    """
    from validation.matching.scalar.adapter import read_json, require, digest as sourcetensors__digest
    result={'absolute_matchete_to_weyl_factor':None,
            'physical_spinor_normalization_certified':False,
            'source_boundary_release_sha256':sourcetensors__digest(source_release_dir/'summary.json'),
            'blocking_items':[]}
    for label,path in (('native_feynman',native),('grassmann_contact',signed)):
        if not path.is_file():
            result[label]={'status':'evidence_file_missing','path':str(path)}
            result['blocking_items'].append(f'{label} evidence missing')
            continue
        doc=read_json(path)
        result[label]={'status':doc.get('status'), 'sha256':sourcetensors__digest(path),
                       'path':str(path),'format':doc.get('format')}
        if label=='native_feynman':
            require(doc.get('format')=='t3-native-matchete-fr-evidence-v1',
                    'unsupported native Feynman-rule evidence format')
            result[label]['blocked_phase']=doc.get('blocked_phase')
            result[label]['reason']=doc.get('reason')
            if doc.get('physical_master_wilson_normalization_certified') is not True:
                result['blocking_items'].append('native signed UV-to-EFT1 four-point amplitude not certified')
        else:
            require(doc.get('format')=='t3-signed-zero-momentum-grassmann-diagnostic-v1',
                    'unsupported signed Grassmann check format')
            require(doc.get('input_release_summary_sha256')==result['source_boundary_release_sha256'],
                    'signed Grassmann evidence is not for current F-boundary release')
            if doc.get('assumed_GammaCC_phase_certified') is not True:
                result['blocking_items'].append('declared Weyl contact does not fix native GammaCC phase')
    result['blocking_items'].append('independent numerical Matchete-to-master signed normalization certificate absent')
    return result
