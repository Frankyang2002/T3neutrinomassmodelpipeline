"""Exploratory full-general Matchete C5 flavour assembly for NON-mixed T3 models.

Uses the existing Numerical/matching/EvaluateC5.wl to evaluate every
quadratic Yukawa monomial of the *full-general* one-generation Matchete C5.
It does not infer missing matching terms or substitute restricted C5 kernels.
The UV Yukawa matrices are transformed into the existing heavy-fermion mass
basis; channel flavour tensors are summed before final Majorana symmetrisation.

This is one-scale provisional C5, not fermion-first sequential EFT matching.
"""
from __future__ import annotations

from dataclasses import dataclass
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile
from typing import Any, Mapping

import numpy as np

from Numerical.matching.GeneralT3MultiModelNeutrinos import (
    COUPLING_PATTERN, YUK, kernel_parameters,
)

ROOT = Path(__file__).resolve().parents[2]
EVALUATOR_WL = ROOT / 'Numerical' / 'matching' / 'EvaluateC5.wl'
MIXED = frozenset(('B_-1', 'C_-1'))
SELF = frozenset(('A_-2', 'A_+0', 'D_-2', 'D_+0', 'E_-2', 'E_+0'))
MARKER = re.compile(r'^T3YUK(y1Conj|y2Conj|y1|y2)(Bar|Plain)$')


def _require(condition: bool, reason: str) -> None:
    if not condition:
        raise ValueError('Full-general flavour C5: ' + reason)


def _raw_matrix(raw: Any, name: str) -> np.ndarray:
    value = np.asarray(raw, dtype=complex)
    _require(value.shape == (3, 3) and np.isfinite(value.real).all()
             and np.isfinite(value.imag).all(), name + ' must be finite 3x3')
    return value


def _diagonal_positive_identity_right_rotation(uv_state: Any,
                                              basis: Any) -> np.ndarray:
    """Fill an absent vectorlike right SVD matrix only in the verified identity case.

    FinalC5TrajectoryAdapter._heavy_mass_basis_data has a fast path for already
    diagonal, positive, real MF. That path returns the identity left rotation
    but right_rotation=None for both Majorana and vectorlike representations.
    The vectorlike right rotation is also the identity in precisely that basis.
    Never silently replace a missing nontrivial SVD rotation with the identity.
    """
    mf = _raw_matrix(uv_state.MF, 'MF')
    diagonal = np.diag(mf)
    _require(np.allclose(mf, np.diag(diagonal), rtol=0.0, atol=1e-7),
             'missing vectorlike right rotation for non-diagonal MF')
    _require(np.allclose(diagonal.imag, 0.0, rtol=0.0, atol=1e-9)
             and bool(np.all(diagonal.real > 0.0)),
             'missing vectorlike right rotation for non-positive-real MF')
    identity = np.eye(3, dtype=complex)
    _require(np.allclose(np.asarray(basis.rotation), identity,
                         rtol=0.0, atol=1e-12),
             'missing vectorlike right rotation with non-identity left rotation')
    _require(np.allclose(np.asarray(basis.masses_gev, dtype=float), diagonal.real,
                         rtol=1e-10, atol=1e-7),
             'missing vectorlike right rotation with nontrivial mass ordering')
    return identity


def prepare_heavy_flavour(uv_state: Any, required: set[str]):
    """Reuse original Takagi/SVD transformations for all allowed channels.

    For an extra conjugate-scalar Yukawa the same heavy chiral leg as its
    parent y1 or y2 is assumed. This extra-vertex assignment is provisional.
    """
    from Numerical.running.FinalC5TrajectoryAdapter import _heavy_mass_basis_data

    _require({'y1', 'y2'} <= required, 'source must contain both topology Yukawas')
    basis = _heavy_mass_basis_data(
        uv_state, offdiagonal_atol=1e-7, imaginary_atol=1e-9,
        takagi_residual_rtol=1e-8, takagi_residual_atol=1e-7,
    )
    masses = np.asarray(basis.masses_gev, dtype=float)
    _require(masses.shape == (3,) and np.isfinite(masses).all() and (masses > 0).all(),
             'invalid heavy-fermion eigenmasses')
    yukawas = {'y1': _raw_matrix(basis.y1, 'y1'),
               'y2': _raw_matrix(basis.y2, 'y2')}
    extra = uv_state.general_couplings
    right_identity_fallback = False
    for key in sorted(required - {'y1', 'y2'}):
        _require(key in extra, 'matching requires missing UV Yukawa ' + key)
        raw = _raw_matrix(extra[key], key)
        if uv_state.representation.majorana_fermion:
            rotation = basis.rotation
        elif key == 'y1Conj':
            rotation = basis.rotation.conj()
        else:
            if basis.right_rotation is None:
                rotation = _diagonal_positive_identity_right_rotation(uv_state, basis)
                right_identity_fallback = True
            else:
                rotation = basis.right_rotation
        yukawas[key] = raw @ rotation
    return masses, yukawas, {
        'heavy_basis_residual': float(max(basis.takagi_residual, basis.basis_residual)),
        'extra_yukawa_rotation': 'same-heavy-leg-as-parent-assumption'
        if required - {'y1', 'y2'} else 'not-applicable',
        'vectorlike_right_rotation_identity_fast_path': right_identity_fallback,
    }


def flavour_c5_from_channels(rows: list[dict], yukawas: Mapping[str, np.ndarray],
                             channels: list[str] | None = None) -> np.ndarray:
    """Keep different Yukawa pairings and complex conjugations independent."""
    _require(isinstance(rows, list) and len(rows) > 0, 'no Matchete channels')
    result = np.zeros((3, 3), dtype=complex)
    seen: set[tuple[int, str]] = set()
    present = set()
    for row in rows:
        _require(isinstance(row, dict) and row.get('ok') is True,
                 'unevaluated or malformed Matchete channel')
        idx = int(row['index'])
        _require(idx in (0, 1, 2), 'heavy flavour index out of range')
        channel = str(row['channel'])
        _require((idx, channel) not in seen, 'duplicated heavy-flavour channel')
        seen.add((idx, channel)); present.add(channel)
        factors = row.get('factors')
        _require(isinstance(factors, list) and len(factors) == 2,
                 'channel does not contain exactly two Yukawa factors')
        vectors = []
        for factor in factors:
            match = MARKER.fullmatch(str(factor))
            _require(match is not None, 'unrecognised Yukawa marker ' + str(factor))
            name, conjugation = match.groups()
            _require(name in yukawas, 'missing Yukawa matrix ' + name)
            matrix = _raw_matrix(yukawas[name], name)
            v = matrix[:, idx]
            vectors.append(np.conjugate(v) if conjugation == 'Bar' else v)
        coefficient = complex(float(row['real']), float(row['imag']))
        _require(math.isfinite(coefficient.real) and math.isfinite(coefficient.imag),
                 'non-finite numeric kernel')
        result += coefficient * np.outer(*vectors)
    if channels is not None:
        _require(set(channels) == present, 'Matchete channel inventory not fully evaluated')
        expected = {(r, channel) for r in range(3) for channel in channels}
        _require(seen == expected, 'Matchete channel/heavy-flavour grid incomplete')
    result = (result + result.T) / 2  # Majorana, NOT Hermitian conjugation.
    _require(np.isfinite(result.real).all() and np.isfinite(result.imag).all(),
             'nonfinite assembled C5')
    return result


def validate_real_self_bilinear(model: str, value: complex) -> complex:
    """Accept a signed REAL self-bilinear, never an unimplemented complex phase.

    The fixed Matchete mass basis is S=(S_minus+i S_plus)/sqrt(2), with
    m_minus^2=m_S^2-2 Re(mu^2) and m_plus^2=m_S^2+2 Re(mu^2).
    Tiny imaginary floating-point noise may be discarded at the same relative
    tolerance as the original positive-real-only implementation.
    """
    _require(model in SELF, 'self-bilinear model not supported: ' + str(model))
    kappa = complex(value)
    _require(math.isfinite(kappa.real) and math.isfinite(kappa.imag),
             'nonfinite self-bilinear at scalar threshold')
    tol = 1e-10 * max(1.0, abs(kappa))
    _require(abs(kappa.imag) <= tol,
             f'{model}: complex self-bilinear phase unsupported; '
             f'evolved mu2={kappa.real:.17g}{kappa.imag:+.17g}j GeV^2 '
             f'(imaginary tolerance {tol:.3g} GeV^2)')
    _require(kappa.real != 0.0,
             f'{model}: zero self-bilinear requires the degenerate-mass limit')
    return complex(kappa.real, 0.0)


def signed_real_mass_basis_parameters(model: str, parameters: dict,
                                       kappa: complex, *,
                                       coefficient_symbols: set[str] | None = None) -> dict:
    """Map |mu2|-ordered mass parameters to the FIXED real-field convention.

    GeneralT3MultiModelNeutrinos.mass_params() returns masses ordered by
    absolute kappa, while Lagrangian/matching/MassBasis.wl fixes the *fields*, not
    mass ordering. For negative real kappa, exchange the numerical masses of
    the + and - labelled Matchete fields. Yukawas and quartics are untouched.
    """
    kappa = validate_real_self_bilinear(model, kappa)
    result = dict(parameters)
    if kappa.real < 0:
        _require(not coefficient_symbols or 'T3NeutralPhase' not in coefficient_symbols,
                 f'{model}: coefficient contains T3NeutralPhase; negative-real '
                 'basis change requires an explicit phase derivation')
        species = '2' if model.endswith('-2') else '1'
        plus = f'T3{species}PlusMass'
        minus = f'T3{species}MinusMass'
        _require(plus in result and minus in result,
                 f'{model}: split scalar mass symbols are missing')
        result[plus], result[minus] = result[minus], result[plus]
        # The matching source is a fixed real-field basis; a phase imported
        # from mass_params' *positive-kappa* ordering is not used here.
        if 'T3NeutralPhase' in result:
            result['T3NeutralPhase'] = 1.0
    return result


@dataclass
class GeneralT3FlavourC5:
    """Callable with the same evaluate(uv_state, eft_state) API as old C5 kernels."""

    model: str
    coefficient_path: Path
    wolframscript: str = 'wolframscript'
    hbar_value: float = 1 / (16 * math.pi**2)
    timeout_sec: int = 240

    def __post_init__(self):
        self.coefficient_path = Path(self.coefficient_path)
        _require(self.model not in MIXED, 'mixed B/C requires its mass-eigenstate matching')
        _require(self.coefficient_path.is_file(), 'missing full-general Matchete expression ' +
                 str(self.coefficient_path))
        _require(EVALUATOR_WL.is_file(), 'missing Wolfram channel evaluator')
        _require(self.hbar_value > 0 and math.isfinite(self.hbar_value), 'invalid hbar')
        source = self.coefficient_path.read_text(encoding='utf-8-sig')
        self.symbols = set(COUPLING_PATTERN.findall(source))
        self.required_yukawas = self.symbols & YUK
        _require({'y1', 'y2'} <= self.required_yukawas,
                 'full-general matched coefficient lacks y1 or y2')
        self.last_diagnostics: dict = {}

    def evaluate(self, uv_state: Any, eft_state: Any) -> np.ndarray:
        from Numerical.orchestration.GeneralRunningBenchmark import _state_values

        masses, yukawas, basis_diagnostics = prepare_heavy_flavour(
            uv_state, self.required_yukawas)
        uv = _state_values(uv_state)
        eft = _state_values(eft_state)
        needed_splitting = any(s in self.symbols for s in
                               ('T31PlusMass','T31MinusMass',
                                'T32PlusMass','T32MinusMass','T3NeutralPhase'))
        kappa = None
        if needed_splitting:
            source = ('muT3GeneralS2Sq' if self.model.endswith('-2')
                      else 'muT3GeneralS1Sq')
            _require(source in eft, 'no running scalar splitting for ' + source)
            kappa = complex(eft[source]['real'], eft[source]['imag']) if isinstance(
                eft[source], dict) else complex(eft[source])
            if self.model in SELF:
                kappa = validate_real_self_bilinear(self.model, kappa)
        points = []
        mappings: list[str] = []
        for i, mf in enumerate(masses):
            scalars, notes = kernel_parameters(
                self.symbols, self.model, uv, eft, mf,
                kappa_override=kappa, strict_mapping=False)
            if needed_splitting and self.model in SELF:
                scalars = signed_real_mass_basis_parameters(
                    self.model, scalars, kappa, coefficient_symbols=self.symbols)
            points.append({'index': i, 'couplings': scalars})
            mappings.extend(notes)
        with tempfile.TemporaryDirectory(prefix='t3_general_c5_') as temp:
            inputs = Path(temp) / 'points.json'
            outputs = Path(temp) / 'channels.json'
            inputs.write_text(json.dumps({'points': points, 'evaluation_mode': 'all',
                                          'hbar_value': self.hbar_value}),
                              encoding='utf-8')
            command = [self.wolframscript, '-file', str(EVALUATOR_WL),
                       str(self.coefficient_path), str(inputs), str(outputs)]
            proc = subprocess.run(command, cwd=ROOT, capture_output=True,
                                  text=True, timeout=self.timeout_sec, check=False)
            if proc.returncode or not outputs.is_file():
                raise RuntimeError('Full-general Matchete C5 channel evaluation failed '
                                   f'({proc.returncode}): ' +
                                   (proc.stdout + proc.stderr)[-3000:])
            payload = json.loads(outputs.read_text(encoding='utf-8-sig'))
        raw_rows = payload.get('results')
        channels = payload.get('channels')
        _require(isinstance(channels, list) and bool(channels),
                 'no channel inventory from Wolfram')
        c5 = flavour_c5_from_channels(raw_rows, yukawas, channels)
        self.last_diagnostics = {
            'matching_kind': 'full-general-Matchete-one-scale-Yukawa-channels',
            'self_bilinear_real_mass_basis_candidate': self.model in SELF,
            'self_bilinear_signed_real_mass_labels': self.model in SELF,
            'self_bilinear_negative_real_mu2': bool(
                kappa is not None and self.model in SELF and kappa.real < 0),
            'self_bilinear_mu2_at_scalar_threshold_gev2': (
                {'real': float(kappa.real), 'imag': float(kappa.imag)}
                if kappa is not None and self.model in SELF else None),
            'matched_yukawas': sorted(self.required_yukawas),
            'n_yukawa_channels': len(channels),
            'channels': channels,
            'quartic_basis_mapping_assumptions': sorted(set(mappings)),
            'hbar_value': self.hbar_value,
            **basis_diagnostics,
            'sequential_eft_wilson_matching_performed': False,
            'physical_general_c5_certified': False,
        }
        return c5
