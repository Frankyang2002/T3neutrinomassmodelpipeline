"""Independent validation calculations: quartic response.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

from dataclasses import dataclass
from typing import Any
from typing import Callable
from typing import Mapping
import math
import numpy as np
from dataclasses import replace
from validation.rge.quartic_beta_reference import RunningQuarticBasis
from validation.rge.quartic_beta_reference import QuarticEvidenceError
from Numerical.sources.MasterBoundary import Context
from validation.rge.FixedOrderWilsonReference import TERMS
from validation.rge.FixedOrderWilsonReference import calculate_master_beta
from dataclasses import field
from hashlib import sha256
from pathlib import Path
import json

# T3ScalarQuarticLinearResponse reference
SHAPE = (12, 12, 12, 12)


def t3_scalar_quartic_linear_response_scalar(value: Any) -> complex:
    if isinstance(value, Mapping):
        if 'real' not in value or 'imag' not in value:
            raise ValueError('Complex mapping requires real and imag')
        x = complex(float(value['real']), float(value['imag']))
    else:
        x = complex(np.asarray(value).item())
    if not (math.isfinite(x.real) and math.isfinite(x.imag)):
        raise ValueError('Non-finite scalar coupling')
    return x


def as_tensor(value: Any) -> np.ndarray:
    q = np.asarray(value)
    if q.shape != SHAPE or not np.isfinite(q).all():
        raise ValueError('Expected finite real-scalar tensor with shape (12,)*4')
    if np.iscomplexobj(q):
        if np.max(np.abs(q.imag)) > 1e-10 * max(float(np.max(np.abs(q.real))), 1e-100):
            raise ValueError('Quartic tensor has complex part')
        q = q.real
    return np.asarray(q, dtype=float)


def t3_scalar_quartic_linear_response_symmetry_residual(q: np.ndarray) -> float:
    q = as_tensor(q)
    norm = max(float(np.linalg.norm(q)), 1e-100)
    return max(float(np.linalg.norm(q - q.transpose(p))) / norm for p in (
        (1, 0, 2, 3), (0, 2, 1, 3), (0, 1, 3, 2)))


def _set(x: Mapping[str, Any], name: str, value: complex, is_complex: bool) -> dict:
    z = dict(x)
    z[name] = {'real': float(value.real), 'imag': float(value.imag)} if is_complex else float(value.real)
    return z


@dataclass
class ScalarQuarticLinearResponse:
    """Fixed-basis affine response with exact direct-reconstruction tests."""
    reference: dict[str, Any]
    reference_tensor: np.ndarray
    directions: tuple[tuple[str, str], ...]
    columns: np.ndarray
    direct: Callable[[Mapping[str, Any]], np.ndarray]

    @classmethod
    def construct(cls, reference: Mapping[str, Any],
                  direct: Callable[[Mapping[str, Any]], np.ndarray],
                  names: list[str] | tuple[str, ...],
                  complex_names: set[str] | frozenset[str], *,
                  tolerance: float = 2e-9) -> 'ScalarQuarticLinearResponse':
        ref = dict(reference)
        names = tuple(names)
        if len(names) != len(set(names)) or not names:
            raise ValueError('Coupling names must be unique and nonempty')
        if not set(complex_names) <= set(names):
            raise ValueError('Complex names not found in scalar inventory')
        q0 = as_tensor(direct(ref))
        if t3_scalar_quartic_linear_response_symmetry_residual(q0) > tolerance:
            raise ValueError('Direct reference tensor lacks bosonic index symmetry')
        columns = []
        dirs = []
        for name in names:
            if name not in ref:
                raise ValueError('Missing scalar coupling: ' + name)
            z = t3_scalar_quartic_linear_response_scalar(ref[name])
            if name not in complex_names and abs(z.imag) > 1e-12:
                raise ValueError('Expected real scalar coupling: ' + name)
            for axis, step in [('real', 1.), ('imag', 1j)] if name in complex_names else [('real', 1.)]:
                test = _set(ref, name, z + step, name in complex_names)
                col = as_tensor(direct(test)) - q0
                if t3_scalar_quartic_linear_response_symmetry_residual(col) > tolerance:
                    raise ValueError(f'Quartic derivative for {name}.{axis} not symmetric')
                columns.append(col)
                dirs.append((name, axis))
        result = cls(ref, q0, tuple(dirs), np.stack(columns), direct)
        # Independent multi-coupling, non-unit interpolation test. One-hot
        # probes alone cannot reveal nonlinear or cross-coupling terms.
        trial = dict(ref)
        for j, name in enumerate(names):
            z = t3_scalar_quartic_linear_response_scalar(ref[name])
            dr = 0.137 * math.sin(j + 1)
            di = 0.083 * math.cos(j + 1) if name in complex_names else 0.
            trial = _set(trial, name, z + complex(dr, di), name in complex_names)
        comparison = result.compare(trial)
        if comparison > tolerance:
            raise ValueError(f'Running quartic basis not affine-linear: {comparison:.4g}')
        return result

    def tensor(self, values: Mapping[str, Any]) -> np.ndarray:
        increments = []
        for name, axis in self.directions:
            if name not in values:
                raise ValueError('Running state missing scalar coupling: ' + name)
            delta = t3_scalar_quartic_linear_response_scalar(values[name]) - t3_scalar_quartic_linear_response_scalar(self.reference[name])
            increments.append(delta.imag if axis == 'imag' else delta.real)
        return self.reference_tensor + np.tensordot(np.asarray(increments, float), self.columns, axes=(0, 0))

    def compare(self, values: Mapping[str, Any]) -> float:
        exact = as_tensor(self.direct(values))
        approx = self.tensor(values)
        return float(np.linalg.norm(exact - approx) / max(np.linalg.norm(exact), 1e-100))

    def metadata(self) -> dict:
        return {'tensor_shape': list(SHAPE), 'directions': [list(x) for x in self.directions],
                'reference_norm': float(np.linalg.norm(self.reference_tensor)),
                'direction_norms': [float(np.linalg.norm(c)) for c in self.columns],
                'symmetry_residual': t3_scalar_quartic_linear_response_symmetry_residual(self.reference_tensor),
                'physical_normalisation_certified': False,
                'scheme': 'cached source-aware affine real-quartic tensor; fixed scalar basis'}

# T3QuarticWilsonBridge reference
def running_context(
    initial_context: Context,
    state: Mapping,
    basis: RunningQuarticBasis,
    *,
    expected_hhss=None,
) -> Context:
    """Preserve all Wilson conventions; replace ONLY the quartic tensor.

    `state` must contain instantaneous running RGBeta scalar coupling values.
    `basis` must cover all required quartic coupling responses in the fixed
    original Cartesian scalar basis, including Higgs and both heavy scalars.
    """
    if initial_context.model != basis.model:
        raise QuarticEvidenceError('Model mismatch between Wilson context and response basis')
    q = basis.evaluate(state)
    if q.shape != (initial_context.ns,) * 4:
        raise QuarticEvidenceError('Wilson and running tensor scalar dimensions differ')
    if expected_hhss is not None:
        basis.validate_hhss(state, expected_hhss)
    return replace(initial_context, quartic=q)


def running_seven_term_beta(
    initial_context: Context,
    master_coefficient: np.ndarray,
    state: Mapping,
    basis: RunningQuarticBasis,
    *,
    expected_hhss=None,
    extra_scalar_anomalous_dimension=None,
):
    """Evaluate the existing seven Wilson terms with a running quartic tensor.

    `extra_scalar_anomalous_dimension` optionally supplies an existing known
    (ns,ns) gamma matrix contribution, e.g. the caller's quark-Higgs correction.
    This function does not replace the caller's UV/EFT1 RGE or threshold matching.
    Return convention is 16*pi^2 dC/dln(mu), without multiplying by LOOP.
    """
    ctx = running_context(
        initial_context, state, basis, expected_hhss=expected_hhss)
    c = np.asarray(master_coefficient, dtype=complex)
    shape = (ctx.nf, ctx.nf, ctx.ns, ctx.ns)
    if c.shape != shape or not np.isfinite(c).all():
        raise QuarticEvidenceError('Invalid finite master Wilson tensor')
    terms = calculate_master_beta(ctx, c)
    if set(terms) != set(TERMS):
        raise QuarticEvidenceError('Existing seven-term Wilson inventory changed')
    if extra_scalar_anomalous_dimension is not None:
        gamma = np.asarray(extra_scalar_anomalous_dimension, complex)
        if gamma.shape != (ctx.ns, ctx.ns) or not np.isfinite(gamma).all():
            raise QuarticEvidenceError('Invalid additional scalar anomalous dimension')
        contribution = np.einsum('bd,ijad->ijab', gamma, c, optimize=True)
        terms['scalar_anomalous_dimension'] += (
            contribution + contribution.swapaxes(2, 3))
    beta = sum((terms[k] for k in TERMS), np.zeros(shape, complex))
    if not np.isfinite(beta).all():
        raise QuarticEvidenceError('Nonfinite seven-term Wilson beta')
    return beta, terms

# T3CoupledQuarticContext reference
t3_coupled_quartic_context_scalar = t3_scalar_quartic_linear_response_scalar
t3_coupled_quartic_context_symmetry_residual = t3_scalar_quartic_linear_response_symmetry_residual

MODELS = ('A_-4', 'D_-2')


def digest(path: Path) -> str:
    h = sha256()
    with Path(path).open('rb') as f:
        for part in iter(lambda: f.read(1 << 20), b''):
            h.update(part)
    return h.hexdigest()


def relative(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.linalg.norm(a - b) / max(np.linalg.norm(b), 1e-100))


def _put_hhss(q: np.ndarray, hhss: np.ndarray) -> np.ndarray:
    """Replace each H,H,S,S orbit ONCE, no repeated-orbit accumulation."""
    h = np.asarray(hhss, float)
    if h.shape != (4, 4, 8, 8) or not np.isfinite(h).all():
        raise ValueError('Expected finite 4x4x8x8 HHSS source tensor')
    if not np.allclose(h, h.swapaxes(0, 1), rtol=1e-10, atol=1e-12):
        raise ValueError('Source HHSS Higgs exchange symmetry failed')
    if not np.allclose(h, h.swapaxes(2, 3), rtol=1e-10, atol=1e-12):
        raise ValueError('Source HHSS heavy scalar exchange symmetry failed')
    # Exactly six placements for the two Higgs vs two heavy indices.
    # This writes each placement directly, with no costly permutation loops.
    q[:4, :4, 4:, 4:] = h
    q[:4, 4:, :4, 4:] = h.transpose(0, 2, 1, 3)
    q[:4, 4:, 4:, :4] = h.transpose(0, 2, 3, 1)
    q[4:, :4, :4, 4:] = h.transpose(2, 0, 1, 3)
    q[4:, :4, 4:, :4] = h.transpose(2, 0, 3, 1)
    q[4:, 4:, :4, :4] = h.transpose(2, 3, 0, 1)
    return q


@dataclass
class CandidateQuarticContext:
    model: str
    reference: dict[str, Any]
    directions: tuple[tuple[str, str], ...]
    reference_tensor: np.ndarray
    columns: np.ndarray
    input_hashes: dict[str, str]
    source_directory: str
    number_of_calls: int = 0
    max_source_hhss_relative: float = 0.0
    max_final_symmetry: float = 0.0
    max_cached_tensor_norm: float = 0.0
    sample_points: list[dict[str, float]] = field(default_factory=list)

    @classmethod
    def load(cls, project: Path, response_root: Path, model: str):
        if model not in MODELS:
            raise ValueError('Unsupported model; no generalized cached scalar basis')
        folder = Path(response_root) / model
        report_file, tensor_file = folder / 'report.json', folder / 'quartic_response.npz'
        report = json.loads(report_file.read_text(encoding='utf-8-sig'))
        if report.get('model') != model or report.get('schema') != 't3-batch3b-full-real-quartic-response-v1':
            raise ValueError(f'{model}: wrong Batch3B report/schema')
        if report.get('status') != 'FullReferenceQuarticAffineResponseChecked_PhysicalNormalizationOpen':
            raise ValueError(f'{model}: Batch3B tensor not validated')
        if report.get('output_npz_sha256') != digest(tensor_file):
            raise ValueError(f'{model}: saved tensor hash differs from report')
        hashes = report.get('input_sha256', {})
        registry_file = Path(project) / 'RGE/general/generated/general_rgbeta_quartic_registry.json'
        if hashes.get('rgbeta_registry') != digest(registry_file):
            raise ValueError(f'{model}: RGBeta registry changed since cached tensor build')
        # Batch3B reference coefficients were sourced from this precise native MF snapshot.
        from validation.matching.conditional.joint_scalar_source import two_model_joint_scalar_batch9_load_snapshot as load_snapshot
        snap = load_snapshot(Path(project), model)
        if hashes.get('quartic_seed') != digest(snap.quartic_seed):
            raise ValueError(f'{model}: source quartic changed since cached tensor build')
        reference = dict(snap.trajectory.at_fermion_threshold())
        with np.load(tensor_file, allow_pickle=False) as data:
            ref_q = np.asarray(data['reference_tensor'], dtype=float).copy()
            columns = np.asarray(data['response_columns'], dtype=float).copy()
            native = np.asarray(data['native_rotation'], dtype=float)
            mass = np.asarray(data['heavy_mass_rotation'], dtype=float)
        dirs = tuple(tuple(d) for d in report['tensor']['directions'])
        if ref_q.shape != SHAPE or columns.shape != (len(dirs), *SHAPE):
            raise ValueError(f'{model}: response tensor dimensions changed')
        for name, axis in dirs:
            if name not in reference or axis not in ('real','imag'):
                raise ValueError(f'{model}: bad cached coupling coordinate {name}/{axis}')
        for x in (ref_q, columns, native, mass):
            if not np.isfinite(x).all():
                raise ValueError('Nonfinite response or mass-basis matrix')
        if native.shape != (8, 8) or mass.shape != (8, 8) or not np.allclose(mass.T @ mass, np.eye(8), atol=1e-9):
            raise ValueError(f'{model}: invalid fixed scalar rotation')
        if t3_coupled_quartic_context_symmetry_residual(ref_q) > 1e-9:
            raise ValueError(f'{model}: tensor exchange symmetry failed')
        return cls(model, reference, dirs, ref_q, columns, dict(hashes), str(folder))

    def full_reference(self, state: Mapping[str, Any]) -> np.ndarray:
        coordinates = []
        for name, axis in self.directions:
            if name not in state or state[name] is None:
                raise ValueError(f'{self.model}: missing running coupling {name}')
            delta = t3_coupled_quartic_context_scalar(state[name]) - t3_coupled_quartic_context_scalar(self.reference[name])
            coordinates.append(delta.real if axis == 'real' else delta.imag)
        return self.reference_tensor + np.tensordot(np.asarray(coordinates), self.columns, axes=(0,0))

    def tensor(self, state: Mapping[str, Any], hhss: np.ndarray) -> np.ndarray:
        raw = self.full_reference(state)
        existing = np.asarray(raw[:4, :4, 4:, 4:])
        source = np.asarray(hhss, float)
        discrepancy = relative(existing, source)
        q = _put_hhss(raw, source)
        symmetric = t3_coupled_quartic_context_symmetry_residual(q)
        if symmetric > 1e-9:
            raise ValueError(f'{self.model}: hybrid quartic violates Bose symmetry: {symmetric}')
        if not np.isfinite(q).all():
            raise ValueError('Non-finite running quartic')
        self.number_of_calls += 1
        self.max_source_hhss_relative = max(self.max_source_hhss_relative, discrepancy)
        self.max_final_symmetry = max(self.max_final_symmetry, symmetric)
        norm = float(np.linalg.norm(q))
        self.max_cached_tensor_norm = max(self.max_cached_tensor_norm, norm)
        if self.number_of_calls in (1, 2, 10, 40, 100, 200, 500):
            self.sample_points.append({'call': self.number_of_calls,
                                       'source_vs_reference_hhss_rel': discrepancy,
                                       'full_quartic_norm': norm})
        return q

    def diagnostics(self) -> dict:
        return {
            'model': self.model,
            'status': 'ExperimentalCachedNonHHSS_OriginalSourceHHSSRetained',
            'number_of_context_calls': self.number_of_calls,
            'max_reference_vs_source_hhss_relative': self.max_source_hhss_relative,
            'max_quartic_symmetry_residual': self.max_final_symmetry,
            'max_full_tensor_norm': self.max_cached_tensor_norm,
            'sample_points': list(self.sample_points),
            'response_source_directory': self.source_directory,
            'quartic_response_directions': [list(x) for x in self.directions],
            'input_hashes': self.input_hashes,
            'full_physical_scalar_potential_certified': False,
            'full_physical_fermion_matching_certified': False,
            'joint_scalar_one_loop_matching_certified': False,
        }


def self_test():
    h = np.zeros((4,4,8,8)); h[1,2,3,4] = h[2,1,3,4] = h[1,2,4,3] = h[2,1,4,3] = 0.7
    q = np.zeros(SHAPE)
    _put_hhss(q, h)
    assert t3_coupled_quartic_context_symmetry_residual(q) < 1e-15
    assert np.allclose(q[:4,:4,4:,4:], h)
    baseline = q.copy()
    baseline[5,5,5,5] = 2.0
    assert np.isclose(baseline[5,5,5,5], 2.)
    _put_hhss(baseline, h)
    assert baseline[5,5,5,5] == 2.
    assert np.allclose(baseline[:4,:4,4:,4:], h)
    assert np.array_equal(q[:4,4:,:4,4:], h.transpose(0,2,1,3))
    print('PASS: HHSS six-orbit replacement, non-HHSS preservation, Bose symmetry')
