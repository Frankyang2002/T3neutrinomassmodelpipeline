"""Independent validation calculations: quartic beta reference.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations
import sys as _v59_sys

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

from dataclasses import dataclass
from itertools import permutations
from collections import defaultdict
from pathlib import Path
import hashlib
import json
import numpy as np
import sympy as sp
from validation.conventions.group_theory.quartic_basis_algebra import exact
from typing import Mapping
import argparse

# T3ExploratoryFullQuartic reference
class ExploratoryQuarticError(ValueError):
    pass


def _is_hhss(counts):
    if len(counts) != 6 or sum(counts) != 4:
        raise ExploratoryQuarticError('Invalid six-species field counts')
    return sum(counts[:2]) == 2 and sum(counts[2:]) == 2


def _read_json(path):
    b = Path(path).read_bytes()
    return json.loads(b), hashlib.sha256(b).hexdigest()


def _number(x):
    a = exact(x)
    if sp.simplify(sp.im(a)) != 0:
        raise ExploratoryQuarticError(f'Complex Cartesian response: {x}')
    y = float(sp.N(sp.re(a), 16))
    if not np.isfinite(y):
        raise ExploratoryQuarticError('Nonfinite Cartesian response')
    return y


def _expected_registry_by_block(entry):
    groups = defaultdict(list)
    for row in entry['new_rgbeta_symbols']:
        groups[tuple(row['counts'])].append(row['name'])
    for row in entry['preexisting_rgbeta_symbols']:
        groups[tuple(row['counts'])].append(row['existing_name'])
    if sum(len(v) for v in groups.values()) != entry['total_additional_quartics']:
        raise ExploratoryQuarticError('Registry slot count differs')
    return groups


def _matchete_index(symbol, counts):
    prefix = 'lambdaT3ExtraQ' + ''.join(map(str, counts)) + 'I'
    if not symbol.startswith(prefix):
        raise ExploratoryQuarticError(f'Matchete symbol {symbol} has unexpected block')
    tail = symbol[len(prefix):]
    if not tail.isdigit() or int(tail) <= 0:
        raise ExploratoryQuarticError('Matchete invariant index malformed')
    return int(tail)


def _response_tensor(record, part, n):
    payload = next((r for r in record['responses'] if r['component'] == part), None)
    if payload is None:
        raise ExploratoryQuarticError(f'Missing {part} response for {record["symbol"]}')
    out = np.zeros((n, n, n, n), dtype=float)
    seen = set()
    for row in payload['entries']:
        idx = tuple(row['indices'])
        if len(idx) != 4 or tuple(sorted(idx)) != idx or any(not isinstance(k,int) or k < 0 or k >= n for k in idx):
            raise ExploratoryQuarticError(f'Invalid sparse Cartesian indices: {idx}')
        if idx in seen:
            raise ExploratoryQuarticError(f'Duplicate sparse tensor index {idx}')
        seen.add(idx)
        component = _number(row['lambda_abcd'])
        for perm in set(permutations(idx)):
            out[perm] = component
    return out


@dataclass(frozen=True)
class ExploratoryQuarticOverlay:
    model: str
    symbols: tuple[str, ...]
    source: str
    directions: tuple[tuple[str,str], ...]
    responses: tuple[np.ndarray, ...]
    original_baseline: object
    hhss_provider: object
    n: int
    mapping_assumption: str = 'Matchete I_k equals RGBeta block-ordered coupling k'

    def evaluate(self, state):
        hhss = self.hhss_provider(state)
        base = np.asarray(self.original_baseline(self.model, state, hhss), dtype=float)
        if base.shape != (self.n,)*4:
            raise ExploratoryQuarticError(f'{self.model}: incorrect baseline tensor shape')
        out = base.copy()
        for (symbol, part), tensor in zip(self.directions, self.responses):
            if symbol not in state:
                raise ExploratoryQuarticError(f'{self.model}: missing running {symbol}')
            raw = state[symbol]
            # The native mixed RGBeta snapshot represents complex couplings
            # as {'real': ..., 'imag': ...}; accept ordinary complex/real too.
            if isinstance(raw, dict):
                if not {'real', 'imag'} <= raw.keys():
                    raise ExploratoryQuarticError(
                        f'{self.model}/{symbol}: malformed complex scalar dictionary')
                try:
                    c = complex(float(raw['real']), float(raw['imag']))
                except (TypeError, ValueError, OverflowError) as exc:
                    raise ExploratoryQuarticError(
                        f'{self.model}/{symbol}: invalid complex scalar values') from exc
            else:
                try:
                    c = complex(raw)
                except (TypeError, ValueError, OverflowError) as exc:
                    raise ExploratoryQuarticError(
                        f'{self.model}/{symbol}: invalid scalar coupling') from exc
            if not (np.isfinite(c.real) and np.isfinite(c.imag)):
                raise ExploratoryQuarticError(f'{symbol}: nonfinite running coupling')
            out += (c.real if part == 'real' else c.imag) * tensor
        if not np.isfinite(out).all():
            raise ExploratoryQuarticError('Nonfinite exploratory tensor')
        return out

    def validate_hhss(self, state, expected, *, rtol=1e-9):
        got = self.evaluate(state)[:4,:4,4:,4:]
        expect = np.asarray(expected, dtype=float)
        if got.shape != expect.shape:
            raise ExploratoryQuarticError('HHSS shape mismatch')
        rel = np.linalg.norm(got-expect)/max(np.linalg.norm(expect),1e-300)
        if rel > rtol:
            raise ExploratoryQuarticError(f'HHSS parity failed: {rel:.3e}')
        return float(rel)


def build_overlay(model, candidate_path, registry_path, original_baseline,
                  hhss_provider, *, required_quartics=()):
    """Build an explicit *provisional* model basis from current native exports.

    No false promise: this reads the existing Stage 22 Matchete candidate file;
    it does not pretend to export independent RGBeta tensors. The resulting
    basis is compatible with Batch 4 integrate_extended_eft1(), provided its
    adapter supplies the full extended running state at every RHS evaluation.
    """
    candidates, digest = _read_json(candidate_path)
    registry, _ = _read_json(registry_path)
    if candidates.get('format') != 't3-matchete-candidate-cartesian-quartics-v1' or candidates.get('rgbeta_mapping_certified') is not False:
        raise ExploratoryQuarticError('Expected explicitly uncertified Matchete candidate export')
    if model not in registry['models'] or model not in candidates['models']:
        raise ExploratoryQuarticError(f'Model missing from source files: {model}')
    entry = registry['models'][model]
    grouped = _expected_registry_by_block(entry)
    records = candidates['models'][model]['records']
    if len(records) != entry['total_additional_quartics']:
        raise ExploratoryQuarticError('Candidate count mismatch')
    # A record's six-species content is encoded in its stable Matchete symbol.
    dirs, tensors, all_symbols = [], [], set()
    d1,d2 = {'A':(1,3),'B':(2,2),'C':(2,2),'D':(3,1),'E':(3,3)}[model[0]]
    n=4+2*(d1+d2)
    matched = set()
    for counts, names in grouped.items():
        key = ''.join(map(str, counts))
        block = [r for r in records if r['symbol'].startswith('lambdaT3ExtraQ'+key+'I')]
        ordered = sorted(block, key=lambda r: _matchete_index(r['symbol'], counts))
        if len(ordered) != len(names) or [_matchete_index(r['symbol'],counts) for r in ordered] != list(range(1,len(names)+1)):
            raise ExploratoryQuarticError(f'{model}/{key}: incomplete or ambiguous Matchete basis')
        for symbol, record in zip(names, ordered):
            matched.add(record['symbol'])
            all_symbols.add(symbol)
            if record['cartesian_dimensions'] != n:
                raise ExploratoryQuarticError('Cartesian dimensions changed')
            if _is_hhss(counts):
                # Existing q_basis supplies HHSS, including these extra HHSS channels.
                continue
            for part in ('real','imag'):
                t = _response_tensor(record, part, n)
                # By construction a non-HHSS tensor must never touch HHSS.
                if np.any(t[:4,:4,4:,4:]):
                    raise ExploratoryQuarticError('Non-HHSS tensor unexpectedly contributes to HHSS')
                dirs.append((symbol,part))
                tensors.append(t)
    if matched != {r['symbol'] for r in records}:
        raise ExploratoryQuarticError('Not all candidate records matched')
    required = tuple(sorted(set(required_quartics))) if required_quartics else tuple(sorted(all_symbols))
    missing = set(all_symbols) - set(required)
    if missing:
        raise ExploratoryQuarticError(f'Missing model quartics in running state: {sorted(missing)}')
    return ExploratoryQuarticOverlay(model, required,
        'EXPLORATORY-Matchete-block-order-'+digest[:16],
        tuple(dirs), tuple(tensors), original_baseline, hhss_provider, n)


def run_with_adapter(adapter, ren0, c0, overlay, *, eft_on=True):
    """Call Batch 4 joint DOP853 with an exploratory overlay (not certified)."""
    from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import integrate_extended_eft1
    result = integrate_extended_eft1(adapter, ren0, c0, overlay, eft_on=eft_on)
    # Batch 4's generic flag is *not* physical completeness certification.
    result['complete_quartic_response_used'] = False
    result['exploratory_full_scalar_inventory'] = True
    result['physical_rgbeta_mapping_certified'] = False
    result['quartic_approximation'] = overlay.mapping_assumption
    return result

# T3RunningQuarticTensor reference
DIMS = {'A': (1, 3), 'B': (2, 2), 'C': (2, 2),
        'D': (3, 1), 'E': (3, 3)}
MIXED = frozenset({'B_-1', 'C_-1'})


class QuarticEvidenceError(ValueError):
    pass


def _check_model(model: str) -> int:
    if model not in {
        'A_+0', 'A_-2', 'A_-4', 'B_+1', 'B_-1', 'B_-3',
        'C_+1', 'C_-1', 'C_-3', 'D_+0', 'D_+2', 'D_-2',
        'E_+0', 'E_+2', 'E_-2', 'E_-4',
    }:
        raise QuarticEvidenceError(f'Unsupported model: {model}')
    return 4 + 2 * sum(DIMS[model[0]])


def _complex(value, name):
    if isinstance(value, Mapping):
        if set(value) != {'real', 'imag'}:
            raise QuarticEvidenceError(f'{name}: malformed complex object')
        value = complex(float(value['real']), float(value['imag']))
    else:
        value = complex(value)
    if not np.isfinite(value.real) or not np.isfinite(value.imag):
        raise QuarticEvidenceError(f'{name}: nonfinite coupling')
    return value


def _tensor(value, n: int, label: str):
    tensor = np.asarray(value, dtype=float)
    if tensor.shape != (n, n, n, n):
        raise QuarticEvidenceError(
            f'{label}: expected {(n,)*4}, got {tensor.shape}')
    if not np.isfinite(tensor).all():
        raise QuarticEvidenceError(f'{label}: nonfinite coefficients')
    for axis in (1, 2, 3):
        if not np.allclose(tensor, tensor.swapaxes(0, axis),
                           rtol=1e-11, atol=1e-12):
            raise QuarticEvidenceError(f'{label}: Bose symmetry failure')
    return tensor


@dataclass(frozen=True)
class RunningQuarticBasis:
    model: str
    symbols: tuple[str, ...]
    directions: tuple[tuple[str, str], ...]
    responses: np.ndarray
    constant: np.ndarray
    source: str

    @classmethod
    def from_payload(cls, payload: Mapping, expected_symbols: set[str]):
        """Fail-closed import of an explicitly sourced real-Cartesian basis.

        Format:
          model: one of the 16
          convention: 'V4=lambda_abcd phi_a phi_b phi_c phi_d/4!'
          basis: 'fixed-original-Cartesian'
          source: nonempty evidence identifier
          constant: full n^4 tensor (typically zeros)
          responses: [{symbol,component:'real'|'imag',tensor:n^4},...]
        """
        if payload.get('format') != 't3-running-real-quartic-response-v1':
            raise QuarticEvidenceError('Unknown tensor response file format')
        model = payload.get('model')
        n = _check_model(model)
        if payload.get('convention') != 'V4=lambda_abcd phi_a phi_b phi_c phi_d/4!':
            raise QuarticEvidenceError('Quartic potential normalization unspecified')
        if payload.get('basis') != 'fixed-original-Cartesian':
            raise QuarticEvidenceError('Moving-basis scalar tensors are forbidden')
        source = payload.get('source')
        if not isinstance(source, str) or not source.strip():
            raise QuarticEvidenceError('Missing native tensor provenance')
        rows = payload.get('responses')
        if not isinstance(rows, list):
            raise QuarticEvidenceError('Missing explicit coupling responses')
        directions, matrices = [], []
        for row in rows:
            symbol, part = row.get('symbol'), row.get('component')
            if not isinstance(symbol, str) or part not in ('real', 'imag'):
                raise QuarticEvidenceError('Invalid coupling direction')
            direction = (symbol, part)
            if direction in directions:
                raise QuarticEvidenceError(f'Duplicate direction {direction}')
            directions.append(direction)
            matrices.append(_tensor(row.get('tensor'), n, str(direction)))
        symbols = {s for s, _ in directions}
        if symbols != set(expected_symbols):
            missing = sorted(set(expected_symbols) - symbols)
            excess = sorted(symbols - set(expected_symbols))
            raise QuarticEvidenceError(
                f'Model coupling mismatch: missing={missing}, excess={excess}')
        if not all((s, 'real') in directions for s in expected_symbols):
            raise QuarticEvidenceError('Missing real response of required quartic')
        offset = _tensor(payload.get('constant'), n, 'constant')
        return cls(model, tuple(sorted(symbols)), tuple(directions),
                   np.stack(matrices) if matrices else np.empty((0,)*1 + (n,)*4),
                   offset, source)

    def evaluate(self, state: Mapping) -> np.ndarray:
        missing = set(self.symbols) - set(state)
        if missing:
            raise QuarticEvidenceError(f'Missing running quartics: {sorted(missing)}')
        values = {symbol: _complex(state[symbol], symbol)
                  for symbol in self.symbols}
        coords = np.asarray([
            getattr(values[symbol], part) for symbol, part in self.directions
        ], dtype=float)
        out = self.constant + np.einsum(
            'k,kabcd->abcd', coords, self.responses, optimize=True)
        if not np.isfinite(out).all():
            raise QuarticEvidenceError('Nonfinite running quartic tensor')
        return out

    def validate_hhss(self, state: Mapping, expected: np.ndarray,
                      *, rtol: float = 1e-9):
        """Check pre-existing HHSS implementation at this exact running state."""
        n = _check_model(self.model)
        nheavy = n - 4
        q = np.asarray(expected, dtype=float)
        if q.shape != (4, 4, nheavy, nheavy):
            raise QuarticEvidenceError('HHSS reference has wrong shape')
        got = self.evaluate(state)[:4, :4, 4:, 4:]
        rel = float(np.linalg.norm(got - q) /
                    max(float(np.linalg.norm(q)), 1e-300))
        if rel > rtol:
            raise QuarticEvidenceError(
                f'HHSS source parity failed: {rel:.3e}')
        return rel


def expected_scalar_symbols(registry: Mapping, model: str,
                            baseline_symbols: set[str]) -> set[str]:
    """Demand all registry extra and preexisting couplings, plus baseline."""
    _check_model(model)
    m = registry['models'][model]
    new = {item['name'] for item in m['new_rgbeta_symbols']}
    old = {item['existing_name'] for item in m['preexisting_rgbeta_symbols']}
    if len(new) + len(old) != m['total_additional_quartics']:
        raise QuarticEvidenceError('Registry mismatch')
    if not old <= baseline_symbols:
        raise QuarticEvidenceError(
            f'Missing preexisting RGBeta couplings: {sorted(old-baseline_symbols)}')
    return set(baseline_symbols) | new

# Command-line entry point for this implementation.




def t3_running_quartic_tensor_main(argv=None):
    p=argparse.ArgumentParser(description='Validate full Cartesian quartic response evidence against a model registry.\n\nUsage: python -m validation.rge.quartic_beta_reference T3RunningQuarticTensor     --model A_-4 --responses output/.../A_-4_cartesian_responses.json     --state output/.../A_-4_state.json --registry RGE/running/rgbeta/QuarticRegistry.json     --baseline-symbols lambdaH,lambdaS1,lambdaS2,lambda12,lambdaH1,lambdaH2,lambdaT3\n\nThe --state JSON is a flat {coupling_name: value} mapping; values can be\nnumbers or {real, imag}. This command does not evolve RGEs or infer tensors.')
    p.add_argument('--model',required=True)
    p.add_argument('--responses',required=True,type=Path)
    p.add_argument('--state',required=True,type=Path)
    p.add_argument('--registry',required=True,type=Path)
    p.add_argument('--baseline-symbols',required=True,
                   help='Comma-separated complete baseline quartic coupling names')
    p.add_argument('--out',type=Path,default=None)
    a=p.parse_args(argv)
    registry=json.loads(a.registry.read_text(encoding='utf-8-sig'))
    baseline={x.strip() for x in a.baseline_symbols.split(',') if x.strip()}
    expected=expected_scalar_symbols(registry,a.model,baseline)
    data=json.loads(a.responses.read_text(encoding='utf-8-sig'))
    if data.get('model') != a.model:
        raise ValueError('Response model mismatch')
    basis=RunningQuarticBasis.from_payload(data,expected)
    state=json.loads(a.state.read_text(encoding='utf-8-sig'))
    tensor=basis.evaluate(state)
    result={'status':'ResponseReconstructionPassedNotPhysicalCertification',
            'model':a.model,'n_real_scalars':int(tensor.shape[0]),
            'n_couplings':len(basis.symbols),
            'n_directions':len(basis.directions),
            'max_abs_lambda':float(abs(tensor).max()),
            'source':basis.source,
            'physical_normalisation_certified':False}
    if a.out:
        a.out.parent.mkdir(parents=True,exist_ok=True)
        a.out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))
    return 0


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('T3RunningQuarticTensor',)
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.quartic_beta_reference <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'T3RunningQuarticTensor':
        raise SystemExit(t3_running_quartic_tensor_main())
    return 0




# quartic_response independent reference
quarticresponse__doc = 'Independent validation calculations: quartic response.\n\nOriginal source-specific checks and their acceptance gates remain distinct.\n'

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


from validation.rge.wilson.MasterBoundary import Context
from validation.rge.wilson.FixedOrderWilsonReference import TERMS
from validation.rge.wilson.FixedOrderWilsonReference import calculate_master_beta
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
        registry_file = Path(project) / 'RGE/running/rgbeta/QuarticRegistry.json'
        if hashes.get('rgbeta_registry') != digest(registry_file):
            raise ValueError(f'{model}: RGBeta registry changed since cached tensor build')
        # Batch3B reference coefficients were sourced from this precise native MF snapshot.
        from validation.matching.scalar.joint_scalar_source import two_model_joint_scalar_batch9_load_snapshot as load_snapshot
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

if __name__ == "__main__":
    raise SystemExit(main())

