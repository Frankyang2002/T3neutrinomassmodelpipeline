"""Independent validation calculations: quartic beta reference.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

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
from validation.conventions.group_factors.quartic_basis_algebra import exact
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
    from validation.rge.T3ExtendedSimultaneousEFT1 import integrate_extended_eft1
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
    p=argparse.ArgumentParser(description='Validate full Cartesian quartic response evidence against a model registry.\n\nUsage: python -m validation.rge.quartic_beta_reference T3RunningQuarticTensor     --model A_-4 --responses output/.../A_-4_cartesian_responses.json     --state output/.../A_-4_state.json --registry RGE/general/generated/general_rgbeta_quartic_registry.json     --baseline-symbols lambdaH,lambdaS1,lambdaS2,lambda12,lambdaH1,lambdaH2,lambdaT3\n\nThe --state JSON is a flat {coupling_name: value} mapping; values can be\nnumbers or {real, imag}. This command does not evolve RGEs or infer tensors.')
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


if __name__ == "__main__":
    raise SystemExit(main())
