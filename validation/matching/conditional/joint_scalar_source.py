"""Independent validation calculations: joint scalar source.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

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
    from validation.matching.background.general_batch1_api import load_batch1
    from validation.matching.joint_scalar.benchmark_inputs import numerical_benchmark_v5_RunningSnapshot as RunningSnapshot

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
    from validation.matching.background.general_batch1_api import decode_native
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
REGISTRY = Path('RGE/general/generated/general_rgbeta_quartic_registry.json')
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
    from validation.matching.joint_scalar.core import (
        project_weinberg, scalar_bubble_matching,
    )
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
    from RGE.running.intermediate.Aminus4EFT1Couplings import (
        BETA_NAMES, F_LABELS, S_LABELS, tensor_point,
    )
    from Numerical.matching.FermionMatching import embed_formal_source
    from validation.rge.wilson.adm import beta, SYMMETRIC_TERMS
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
