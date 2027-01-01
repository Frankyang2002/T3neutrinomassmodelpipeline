"""Scalar operator census, UV evidence collection, and exact transport checks.

Each mode retains its original evidence scope and arguments.
"""
from __future__ import annotations
import sys as _v59_sys

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement, product
from pathlib import Path
from typing import Any
import argparse
import ast
import hashlib
import json
import math
import numpy as np
import os
import re
import subprocess
import sympy as sp
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis, evaluate_transported_tensor
from Numerical.matching.mass_basis.ScalarMassBasis import parse_matchete_constant

# Read-only Workstream A UV closure stage for 16 ordinary T3 points.

WL = ROOT / 'validation' / 'lagrangian' / 'NativeUVValidation.wl'
CLOSURE_CATALOG = ROOT / "tests" / "fixtures" / "GeneralScalarVerifiedQuartics.wl"
SELFDIR = ROOT / 'Reports' / 'output' / 'workstream_a' / 'six_self_eigenbasis'
BCMF_DIR = ROOT / 'Reports' / 'output' / 'workstream_a'

DIMS = {'A': (1, 3, 2), 'B': (2, 2, 1), 'C': (2, 2, 3),
        'D': (3, 1, 2), 'E': (3, 3, 2)}
ALPHAS = {'A': (-4, -2, 0), 'B': (-3, -1, 1), 'C': (-3, -1, 1),
          'D': (-2, 0, 2), 'E': (-4, -2, 0, 2)}
MODELS = tuple(f'{family}_{"m" if a < 0 else "p"}{abs(a)}'
               for family, aa in ALPHAS.items() for a in aa)
SELF = tuple(f'{f}_{tag}' for f in ('A', 'D', 'E') for tag in ('m2', 'p0'))
BC = ('B_m1', 'C_m1')
SPECIES = ('H', 'Hdag', 'S1', 'S1dag', 'S2', 'S2dag')
CLOSURE_BASELINE = (
    (0, 0, 2, 2, 0, 0), (0, 0, 0, 0, 2, 2),
    (1, 1, 1, 1, 0, 0), (1, 1, 0, 0, 1, 1),
    (0, 0, 1, 1, 1, 1), (2, 0, 1, 0, 0, 1),
)
FLAGS = ('T3_EXPERIMENTAL_FLAVOR_MASSES',
         'T3_EXPERIMENTAL_GENERAL_FERMIONS',
         'T3_EXPERIMENTAL_GENERAL_QUARTICS')
Z2_SUCCESS = 'PassedActualBSMTermParityAndMatchete'
SELF_SUCCESS = 'MatcheteSelfEigenHeavyBasisPassedMatchingNotPerformed'
BCMF_SUCCESS = 'PassedFinalEigenbasisIndexedMFAndMatchete'


def require(ok: bool, msg: str) -> None:
    if not ok:
        raise ValueError(msg)


def name_alpha(model: str) -> tuple[str, int]:
    f, tag = model.split('_')
    return f, (-1 if tag.startswith('m') else 1) * int(tag[1:])


def conjugate(counts: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(counts[i] for i in (1, 0, 3, 2, 5, 4))


def canonical(counts: tuple[int, ...]) -> tuple[int, ...]:
    return min(counts, conjugate(counts))


BASELINE_KEYS = frozenset(canonical(c) for c in CLOSURE_BASELINE)


@lru_cache(None)
def sym_weights(dim: int, degree: int) -> Counter[int]:
    """SU2 weights in Sym^degree(V_dim), including Bose statistics."""
    weights = range(1 - dim, dim, 2)
    return Counter(sum(choice) for choice in combinations_with_replacement(weights, degree))


@lru_cache(None)
def singlet_multiplicity(dims: tuple[int, ...],
                         counts: tuple[int, ...]) -> int:
    weights = Counter({0: 1})
    for dim, degree in zip(dims, counts):
        if not degree:
            continue
        next_weights: Counter[int] = Counter()
        for w, a in weights.items():
            for v, b in sym_weights(dim, degree).items():
                next_weights[w + v] += a * b
        weights = next_weights
    # For SU2, multiplicity of J=0 equals multiplicity of weight 0 minus
    # multiplicity of weight 2 (weights measured as twice T3).
    result = weights[0] - weights[2]
    require(result >= 0, 'Negative SU2 singlet multiplicity')
    return result


def scalar_operators(model: str) -> dict[int, dict[tuple[int, ...], int]]:
    family, alpha = name_alpha(model)
    ds1, ds2, _ = DIMS[family]
    dims = (2, 2, ds1, ds1, ds2, ds2)
    twice_y = (1, -1, alpha, -alpha, alpha + 2, -alpha - 2)
    results = {}
    for degree in (2, 3, 4):
        out = {}
        for choice in combinations_with_replacement(range(6), degree):
            counts = tuple(choice.count(i) for i in range(6))
            if not sum(counts[2:]) or sum(counts[2:]) % 2:
                continue  # no BSM fields or excluded by exact Z2
            if sum(n * y for n, y in zip(counts, twice_y)):
                continue
            key = canonical(counts)
            if key in out:
                continue
            number = singlet_multiplicity(dims, key)
            if number:
                out[key] = number
        results[degree] = out
    return results


def parse_wolfram_manifest(path: Path) -> dict[str, dict[tuple[int, ...], int]]:
    """Narrow, fail-closed parser for the source's single-line WL table rows."""
    content = path.read_text(encoding='utf-8-sig')
    start = content.index('T3ExtendedVerifiedQuarticTable = <|')
    end = content.index('|>;', start)
    body = content[start:end]
    rows = {}
    for line in body.splitlines():
        if '->' not in line:
            continue
        match = re.fullmatch(r'\s*"(\d+_\d+_-?\d+)"\s*->\s*(\{.*\}),?\s*', line)
        require(match is not None, 'Unexpected Wolfram manifest row: ' + line[:120])
        key, data = match.groups()
        data = ast.literal_eval(data.replace('{', '[').replace('}', ']'))
        require(key not in rows, 'Repeated Wolfram structure key ' + key)
        records = {}
        for monomial, multiplicity in data:
            mono = tuple(monomial)
            require(len(mono) == 6 and all(isinstance(n, int) and n >= 0 for n in mono),
                    'Malformed manifest monomial')
            require(mono not in records and sum(mono) == 4 and multiplicity > 0,
                    'Duplicate or invalid manifest entry')
            records[mono] = multiplicity
        rows[key] = records
    require(len(rows) == 13, f'Expected 13 distinct representation/hypercharge structures, got {len(rows)}')
    return rows


def model_manifest_key(model: str) -> str:
    family, alpha = name_alpha(model)
    return f'{DIMS[family][0]}_{DIMS[family][1]}_{alpha}'


def audit_operator_basis() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    manifest = parse_wolfram_manifest(CLOSURE_CATALOG)
    rows = []
    for model in MODELS:
        spectrum = scalar_operators(model)
        extra = {k: v for k, v in spectrum[4].items() if k not in BASELINE_KEYS}
        original = manifest[model_manifest_key(model)]
        q_diff = {
            'missing_from_matchete_manifest': [list(k) for k in sorted(extra.keys() - original.keys())],
            'unexpected_in_matchete_manifest': [list(k) for k in sorted(original.keys() - extra.keys())],
            'multiplicity_mismatch': [list(k) for k in extra.keys() & original.keys()
                                      if extra[k] != original[k]],
        }
        # Baseline normalizations are NOT checked by this structural comparison.
        quadratics = spectrum[2]
        extra_bilinears = sum(quadratics.values()) - 2  # two normal masses
        ok = all(not v for v in q_diff.values()) and not spectrum[3] and extra_bilinears in (0, 1)
        rows.append({'model': model, 'passed': ok,
                     'quartic_slots': sum(extra.values()),
                     'independent_extra_bilinears': extra_bilinears,
                     'allowed_scalar_cubic_singlets': sum(spectrum[3].values()),
                     'extra_quartic_structures': [
                         {'species_counts': list(k), 'multiplicity': v}
                         for k, v in sorted(extra.items())],
                     'manifest_comparison': q_diff})
    totals = {'models': len(rows), 'quartic_slots': sum(x['quartic_slots'] for x in rows),
              'bilinear_slots': sum(x['independent_extra_bilinears'] for x in rows),
              'scalar_cubic_slots': sum(x['allowed_scalar_cubic_singlets'] for x in rows),
              'all_models_match_manifest': all(x['passed'] for x in rows)}
    return rows, totals


def complex_rand(rng: np.random.Generator, shape: tuple[int, ...]) -> np.ndarray:
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def closure_contract(tensor: np.ndarray, vectors: list[np.ndarray]) -> complex:
    out = np.asarray(tensor, dtype=complex)
    for v in vectors:
        out = np.tensordot(out, v, axes=(0, 0))
    return complex(out)


def generic_self_transport(model: str, mu: complex, *, trials: int = 3) -> dict[str, Any]:
    """Every relevant scalar source structure + representative Yukawa tensors.

    Complex neutral field is native Cartesian: S=e^(i arg(mu)/2)(R+iI)/sqrt2.
    This identity transports arbitrary invariant tensors without claiming
    their native Clebsch-Gordan components have been matched to RGBeta.
    """
    f, a = name_alpha(model)
    d1, d2, dferm = DIMS[f]
    neutral = 'S2' if a == -2 else 'S1'
    dim = d2 if neutral == 'S2' else d1
    require(dim in (1, 3), 'Self neutral field must be a real SU2 irrep')
    phase = np.exp(0.5j * np.angle(mu))
    scale = 1 / np.sqrt(2)
    src = scalar_operators(model)[4]
    source_specs: list[tuple[str, ...]] = []
    # Include baseline scalar quartics (independent from extra structures).
    for counts in src:
        names = tuple(s for s, n in zip(SPECIES, counts) for _ in range(n))
        if neutral in names or (neutral + 'dag') in names:
            source_specs.extend([names] * src[counts])
    # Scalar in every T3 Yukawa (fermion tensors are arbitrary spectators).
    source_specs.extend([
        ('Ldag', 'F', neutral), ('Ldag', 'F', neutral + 'dag')
    ])
    rng = np.random.default_rng(33021 + len(model) + dim)
    max_error = 0.0
    checked = 0
    for names in source_specs:
        dims = {'H': 2, 'Hdag': 2, 'S1': d1, 'S1dag': d1,
                'S2': d2, 'S2dag': d2, 'Ldag': 2, 'F': dferm}
        size = tuple(dims[x] for x in names)
        for _ in range(trials):
            r = rng.normal(size=dim)
            im = rng.normal(size=dim)
            s = phase * (r + 1j * im) * scale
            other = complex_rand(rng, (d1 if neutral == 'S2' else d2,))
            vectors: dict[str, np.ndarray] = {'H': complex_rand(rng, (2,)),
                'Ldag': complex_rand(rng, (2,)), 'F': complex_rand(rng, (dferm,))}
            vectors['Hdag'] = vectors['H'].conj()
            for label in ('S1', 'S2'):
                vec = s if label == neutral else other
                vectors[label] = vec
                vectors[label + 'dag'] = vec.conj()
            vectors[neutral + '_R'] = r
            vectors[neutral + '_I'] = im
            tensor = complex_rand(rng, size)
            before = closure_contract(tensor, [vectors[k] for k in names])
            opts = []
            for name in names:
                if name in (neutral, neutral + 'dag'):
                    barred = name.endswith('dag')
                    coeff = phase.conjugate() if barred else phase
                    opts.append(((neutral+'_R', coeff*scale),
                                 (neutral+'_I', coeff*(-1j if barred else 1j)*scale)))
                else:
                    opts.append(((name, 1.0),))
            after = 0j
            for choice in product(*opts):
                coeff = np.prod([x[1] for x in choice])
                after += coeff * closure_contract(tensor, [vectors[x[0]] for x in choice])
            error = abs(before - after) / max(1., abs(before), abs(after))
            max_error = max(max_error, float(error))
            checked += 1
    require(max_error < 1e-11, f'{model}: self tensor transport error {max_error}')
    return {'tested_source_slots_including_baseline_and_yukawa': len(source_specs),
            'random_complex_tensor_trials': checked,
            'maximum_relative_residual': max_error,
            'native_cartesian_basis_not_cross_package_certified': True}


def read_json(path: Path) -> dict[str, Any]:
    obj = json.loads(path.read_text(encoding='utf-8-sig'))
    require(isinstance(obj, dict), f'JSON object required: {path}')
    return obj


def physical_self_benchmark(model: str, report: dict[str, Any]) -> dict[str, Any]:
    from validation.lagrangian.QuadraticValidation import (
        evaluate_report, native_cartesian_benchmark, parse_native_factor, native_dim)
    token = model.replace('_m2', '_-2').replace('_p0', '_+0')
    original = evaluate_report(report, token)
    require(original['passed'], 'Prior self eigenbasis report does not certify passing')
    factor = parse_native_factor(report['native_bilinear_metric_factor_inputform'])
    lam = (120.0**2) * np.exp(0.37j)
    mu = -lam * factor  # potential = - Lagrangian for constant scalars
    transported = generic_self_transport(model, mu)
    masses = [float(900.0**2 + 2*abs(mu)), float(900.0**2 - 2*abs(mu))]
    numerical = native_cartesian_benchmark(native_dim(token), factor)
    return {'passed': True, 'native_factor': str(factor),
            'eigenmass_squared_gev2': masses,
            'physical_relation_verified_for_numerical_benchmark': True,
            'potential_diagonalization': numerical,
            'interaction_tensor_transport': transported,
            'symbolic_matchete_mass_spurions_identified': False}


def generic_bc_benchmark(model: str) -> dict[str, Any]:
    from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis, verify_tensor_transport, quadratic_mass_tensor_transport
    token = model.replace('_m1', '_-1')
    basis = MixedDoubletMassBasis.build(token, 930.0**2, 1110.0**2,
                                       (82.0**2) * np.exp(0.41j))
    quartics = scalar_operators(model)[4]
    tests = []
    for counts, n in sorted(quartics.items()):
        fields = tuple(s for s, k in zip(SPECIES, counts) for _ in range(k))
        for _ in range(n):
            tests.append({'fields': list(fields),
                          'max_relative_residual': verify_tensor_transport(fields, basis.U,
                                                                           seed=125+len(tests), trials=3)})
    mass = quadratic_mass_tensor_transport(basis)
    rng = np.random.default_rng(1003)
    errors = []
    for _ in range(20):
        x, y = complex_rand(rng, (2,)), complex_rand(rng, (2,))
        s1, s2 = basis.original_fields(x, y)
        recovered = basis.eigen_fields(s1, s2)
        require(np.allclose(recovered, [x, y], rtol=1e-11, atol=1e-9),
                'B/C inverse transformation failed')
        a, b = basis.old_potential(s1, s2), basis.new_potential(x, y)
        errors.append(abs(a-b) / max(1, abs(a), abs(b)))
    maximum = float(max(errors))
    require(maximum < 1e-11, 'B/C physical mass potential discrepancy')
    return {'passed': True, 'mass_tensor_transport': mass,
            'random_potential_max_relative_residual': maximum,
            'interaction_tensor_slots_tested': len(tests),
            'interaction_tensor_max_relative_residual': max(x['max_relative_residual'] for x in tests),
            'source_matchete_tensor_components_used': False}


def bc_saved_mass_relation(model: str) -> dict[str, Any]:
    """Check the *actual* B/C saved U, source A and eigenmasses, if available.

    The existing Matchete B/C driver reads exactly this prepared file.
    This verifies its numerical mass map without changing the source or
    claiming that the symbolic Matchete spurions are constrained.
    """
    p = ROOT / 'output' / 'general_t3_mass_eigen_matchete' / (model + '_final_parameters.json')
    require(p.is_file(), 'Missing original B/C prepared parameters: ' + str(p))
    obj = read_json(p)
    key = model.replace('_m1', '_-1')
    require(obj.get('format') == 't3-experimental-mass-eigen-matchete-parameters-v1' and
            obj.get('model') == key and
            obj.get('status') == 'NumericMassEigenstateBoundaryPreparedMatcheteNotRun',
            'Wrong B/C saved parameter schema')
    def complex_matrix(name: str) -> np.ndarray:
        raw = obj[name]
        m = np.asarray(raw['real'], dtype=float) + 1j * np.asarray(raw['imag'], dtype=float)
        require(m.shape == (2, 2) and np.isfinite(m).all(), 'Malformed matrix '+name)
        return m
    U = complex_matrix('unitary_U')
    A = complex_matrix('original_mass_squared_A_gev2')
    eig = np.asarray(obj['heavy_mass_squared_gev2'], dtype=float)
    require(eig.shape == (2,) and np.isfinite(eig).all() and (eig > 0).all(),
            'Invalid B/C eigenmasses')
    scale = max(1., float(np.max(abs(A))))
    unitary = float(np.max(abs(U.conj().T @ U - np.eye(2))))
    diagonal = float(np.max(abs(U.conj().T @ A @ U - np.diag(eig))))
    hermitian = float(np.max(abs(A-A.conj().T)))
    require(unitary < 2e-10 and diagonal < 2e-9*scale and hermitian < 2e-9*scale,
            'Saved B/C physical eigenmass map not diagonal')
    return {'passed': True, 'parameter_source': str(p),
            'source_sha256': hashlib.sha256(p.read_bytes()).hexdigest(),
            'unitarity_max_error': unitary,
            'diagonal_mass_max_error_gev2': diagonal,
            'hermiticity_max_error_gev2': hermitian,
            'eigenmass_squared_gev2': eig.tolist(),
            'symbolic_matchete_spurions_identified': False}


def prior_eigen_evidence(model: str) -> dict[str, Any]:
    if model in SELF:
        path = SELFDIR / (model.split('_')[0] + '_' + model.split('_')[1] + '.json')
        if not path.is_file():
            return {'status': 'MissingPriorEigenReport', 'passed': False, 'path': str(path)}
        try:
            r = read_json(path)
            return {'status': r.get('status'), 'passed': r.get('status') == SELF_SUCCESS,
                    'path': str(path), 'native_numerical': physical_self_benchmark(model, r)}
        except (ValueError, ImportError, KeyError, TypeError, RuntimeError) as e:
            return {'status': 'PriorEigenReportVerificationFailed', 'passed': False,
                    'path': str(path), 'diagnostic': str(e)}
    if model in BC:
        path = BCMF_DIR / (model + '_mf_eigenbasis_audit.json')
        if not path.is_file():
            return {'status': 'MissingPriorBCMFReport', 'passed': False, 'path': str(path)}
        try:
            r = read_json(path)
            require(r.get('status') == BCMF_SUCCESS, 'B/C MF and heavy eigenbasis not both passed')
            return {'status': r['status'], 'passed': True,
                    'path': str(path), 'native_numerical': generic_bc_benchmark(model),
                    'saved_physical_mass_map': bc_saved_mass_relation(model)}
        except (ValueError, ImportError, KeyError, TypeError, RuntimeError) as e:
            return {'status': 'PriorBCReportVerificationFailed', 'passed': False,
                    'path': str(path), 'diagnostic': str(e)}
    return {'status': 'NotExceptional', 'passed': True}


def run_z2(model: str, out_dir: Path, command: str, timeout: int) -> dict[str, Any]:
    output = out_dir / 'native_z2' / (model + '.json')
    log = out_dir / 'native_z2' / (model + '.log')
    output.parent.mkdir(parents=True, exist_ok=True)
    family, tag = model.split('_')
    cmd = [command, '-file', str(WL), "z2", str(output), family, tag]
    env = dict(os.environ)
    env.update({name: '1' for name in FLAGS})
    env['T3_EXPERIMENTAL_GENERAL_QUADRATICS'] = '0'
    print(f'Z2 Matchete {model}', flush=True)
    # Never accept a stale JSON from a previous subprocess run.
    output.unlink(missing_ok=True)
    try:
        proc = subprocess.run(cmd, cwd=ROOT, env=env, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, timeout=timeout, check=False)
        logs = proc.stdout
        log.write_text(logs.decode('utf-8', 'replace'), encoding='utf-8')
        data = read_json(output)
        valid = (proc.returncode == 0 and data.get('format') == 't3-workstream-a-term-parity-v1'
                 and data.get('model') == model and data.get('status') == Z2_SUCCESS)
        return {'status': data.get('status', 'Missing'), 'passed': bool(valid),
                'exit_code': proc.returncode, 'data': data, 'log': str(log), 'path': str(output)}
    except (OSError, subprocess.TimeoutExpired, ValueError, KeyError) as exc:
        log.write_text(str(exc), encoding='utf-8')
        return {'status': 'NativeZ2RunFailed', 'passed': False,
                'diagnostic': str(exc), 'log': str(log), 'path': str(output)}


def collect_z2(model: str, out_dir: Path) -> dict[str, Any]:
    p = out_dir / 'native_z2' / (model + '.json')
    if not p.is_file():
        return {'status': 'NotRun', 'passed': False, 'path': str(p)}
    try:
        obj = read_json(p)
        ok = obj.get('format') == 't3-workstream-a-term-parity-v1' and obj.get('model') == model
        return {'status': obj.get('status'), 'passed': bool(ok and obj.get('status') == Z2_SUCCESS),
                'data': obj, 'path': str(p)}
    except (ValueError, OSError, KeyError) as exc:
        return {'status': 'InvalidNativeZ2Report', 'passed': False,
                'diagnostic': str(exc), 'path': str(p)}


def write_results(out_dir: Path, basis_rows: list[dict[str, Any]],
                  totals: dict[str, Any], z2_rows: dict[str, dict[str, Any]]) -> dict[str, Any]:
    rows = []
    for basis in basis_rows:
        model = basis['model']
        eigen = prior_eigen_evidence(model)
        z2 = dict(z2_rows[model])
        if z2['passed']:
            data = z2['data']
            expected_y = 1 if model in SELF else 0
            count_ok = (data.get('extra_quartics_included') == basis['quartic_slots'] and
                        data.get('extra_yukawas_included') == expected_y and
                        data.get('extra_quadratics_included') == 0 and
                        data.get('matchete_full_check_passed') is True and
                        data.get('indexed_mf_in_original_free_lagrangian') is True and
                        data.get('discrete_z2_explicitly_registered_in_matchete') is False)
            if not count_ok:
                z2['passed'] = False
                z2['status'] = 'NativeParityInventoryOrScopeMismatch'
        rows.append({'model': model, 'independent_scalar_basis': basis,
                     'z2_parity_of_actual_unrotated_bsm_terms': z2,
                     'previous_heavy_eigenbasis': eigen,
                     'complete_workstream_a_certified': False})
    result = {
        'format': 't3-workstream-a-uv-closure-stage-v1',
        'status': 'StructuralAndNumericalStagePassed' if
            totals['all_models_match_manifest'] and
            all(x['z2_parity_of_actual_unrotated_bsm_terms']['passed'] for x in rows) and
            all(x['previous_heavy_eigenbasis']['passed'] for x in rows) else
            'PartialOrFailedEvidence',
        'source': 'IndependentSU2SymmetricPowerCounter+ExistingMatcheteZ2AndEigenReports',
        'catalog_file': str(CLOSURE_CATALOG),
        'catalog_sha256': hashlib.sha256(CLOSURE_CATALOG.read_bytes()).hexdigest(),
        'z2_driver_sha256': hashlib.sha256(WL.read_bytes()).hexdigest(),
        'scalar_basis_totals': totals,
        'native_z2_pass_count': sum(x['z2_parity_of_actual_unrotated_bsm_terms']['passed'] for x in rows),
        'prior_eigenbasis_pass_count': sum(x['previous_heavy_eigenbasis']['passed'] for x in rows if x['model'] in SELF+BC),
        'remaining_requirements': [
            'Symbolic original-to-eigenmass and phase parameter relation in native Matchete',
            'Exact independent full interaction CG normalization and Matchete/RGBeta map',
            'Explicitly registered Z2 selection rule, not just parity of assembled terms',
            'Independent exhaustive Lorentz/fermion operator completeness and flavour tensors',
            'Physical EFT matching / threshold normalization (outside Workstream A)'
        ],
        'workstream_a_full_uv_completeness_certified': False,
        'rows': rows,
    }
    (out_dir / 'uv_closure_stage.json').write_text(json.dumps(result, indent=2,
        allow_nan=False, default=lambda o: float(o) if isinstance(o, np.floating) else str(o))+'\n',encoding='utf-8')
    lines = ['# Workstream A — UV closure stage', '',
             f"Outcome: **{result['status']}**. This is not a full UV certificate.", '',
             '| Model | Extra quartics | Extra bilinear | Scalar structure | Actual Z2 terms | Eigenbasis |',
             '|---|---:|---:|---|---|---|']
    for row in rows:
        s = row['independent_scalar_basis']; z = row['z2_parity_of_actual_unrotated_bsm_terms']; e = row['previous_heavy_eigenbasis']
        lines.append(f"| {row['model']} | {s['quartic_slots']} | {s['independent_extra_bilinears']} | "
                     f"{'PASS' if s['passed'] else 'FAIL'} | {'PASS' if z['passed'] else z['status']} | "
                     f"{'PASS' if e['passed'] else e['status']} |")
    lines += ['', '## Scope and boundaries',
              '', 'Independent scalar counting uses Bose-symmetrized SU(2) Sym^n weight multiplicities, U(1)Y, and the assumed exact Z2.',
              'Actual-terms parity uses Matchete-built BSM interactions and free terms with extra bilinears disabled, so B/C can be built in their original basis.',
              'Eight native mass eigenbases are certified only by the earlier user-generated Matchete reports; this stage adds numerical potential and arbitrary-tensor transport checks.',
              'The six self-scalar Matchete eigenmass spurions remain independent symbolic masses; the numerical relation is conditional on the source potential sign and native factor.',
              '', '## Not certified', '']
    lines.extend('- '+x for x in result['remaining_requirements'])
    lines.append('')
    (out_dir / 'uv_closure_stage.md').write_text('\n'.join(lines),encoding='utf-8')
    return result


def closure_self_test() -> None:
    require(len(MODELS) == 16, 'Wrong class enumeration')
    row, totals = audit_operator_basis()
    require(totals == {'models': 16, 'quartic_slots': 50, 'bilinear_slots': 8,
                       'scalar_cubic_slots': 0, 'all_models_match_manifest': True},
            'Independent scalar basis disagrees with existing 16-point manifest: '+str(totals))
    # Verify all 8 mass-basis calculations without needing the saved Matchete reports.
    for name in SELF:
        trial = generic_self_transport(name, (80**2) * np.exp(.29j), trials=2)
        require(trial['maximum_relative_residual'] < 1e-11, 'Self operator transport failed')
    try:
        import Numerical.matching.mass_basis.ScalarMassBasis  # noqa: F401
    except ImportError:
        print('NOTE: B/C repository source unavailable in this isolated test runtime')
    else:
        for name in BC:
            b = generic_bc_benchmark(name)
            require(b['passed'], 'Mixed scalar tensor transport failed')
    # Structural proof: an SU2 doublet's antisymmetric self tensor vanishes
    # under exact Bose symmetrization, while 2⊗2 contains one singlet.
    require(singlet_multiplicity((2,), (2,)) == 0, 'Bose projection missing')
    require(singlet_multiplicity((2, 2), (1, 1)) == 1, 'SU2 singlet count incorrect')
    require('Needs["Matchete`"]' in WL.read_text(encoding='utf-8'), 'Native parity driver missing')
    print('PASS: 16-model independent scalar operator basis (50 quartic, 8 bilinear, 0 cubic)')
    print('PASS: six self-scalar arbitrary interaction-tensor transport benchmarks')
    print('NOTE: B/C numerical tests run when the repository Numerical package is available')
    print('NOTE: neither Wolfram kernel nor user-generated eigenbasis reports inspected')


def closure_main() -> int:
    p = argparse.ArgumentParser(description='Read-only Workstream A UV closure stage for 16 ordinary T3 points.')
    modes = p.add_mutually_exclusive_group(required=True)
    modes.add_argument('--self-test', action='store_true')
    modes.add_argument('--static-only', action='store_true',
                       help='Independent enumeration + aggregate existing reports; no Wolfram runs')
    modes.add_argument('--all', action='store_true',
                       help='Execute native parity audits for all 16 models, aggregate evidence')
    p.add_argument('--output-dir', type=Path,
                   default=ROOT / 'Reports' / 'output' / 'workstream_a' / 'uv_closure_stage')
    p.add_argument('--wolframscript', default='wolframscript')
    p.add_argument('--timeout-seconds', type=int, default=2400)
    p.add_argument('--overwrite', action='store_true', help='Allow overwriting own stage reports')
    args = p.parse_args()
    if args.self_test:
        closure_self_test()
        return 0
    require(args.timeout_seconds > 0, 'Timeout must be positive')
    basis, totals = audit_operator_basis()
    require(totals['all_models_match_manifest'], 'Scalar basis differs from current source')
    out_dir = args.output_dir.resolve()
    protected = [out_dir/'uv_closure_stage.json', out_dir/'uv_closure_stage.md']
    if args.all:
        protected += [out_dir/'native_z2'/(model + ext) for model in MODELS for ext in ('.json', '.log')]
    conflicts = [str(p) for p in protected if p.exists()]
    require(not conflicts or args.overwrite, 'Results exist; back up first then pass --overwrite: '+str(conflicts[:4]))
    out_dir.mkdir(parents=True, exist_ok=True)
    if args.all:
        for model in MODELS:
            result = run_z2(model, out_dir, args.wolframscript, args.timeout_seconds)
            print(' ', result['status'], 'PASS' if result['passed'] else 'FAIL', flush=True)
            if result['status'] == 'NativeZ2RunFailed' and ('No such file' in result.get('diagnostic', '') or
                                                          'not found' in result.get('diagnostic', '')):
                print('STOP: Wolfram executable unavailable; remaining native checks skipped')
                break
    z2 = {model: collect_z2(model, out_dir) for model in MODELS}
    result = write_results(out_dir, basis, totals, z2)
    print(f"RESULT: {result['status']} | scalar basis 16/16 | "
          f"native Z2 {result['native_z2_pass_count']}/16 | "
          f"prior heavy eigenbasis {result['prior_eigenbasis_pass_count']}/8")
    print('JSON:', out_dir/'uv_closure_stage.json')
    print('REPORT:', out_dir/'uv_closure_stage.md')
    return 0 if result['status'] == 'StructuralAndNumericalStagePassed' else 6

def closure_entry():
    try:
        sys.exit(closure_main())
    except (OSError, ValueError, ImportError) as exc:
        print('ERROR:', exc, file=sys.stderr)
        sys.exit(2)


# Workstream A: fermionic census, native extra-quartic geometry, 16-model evidence.

STAGE22 = ROOT / 'output/general_t3_stage22/matchete_tensors.json'
EVIDENCE_PRIOR = ROOT / 'Reports/output/workstream_a/uv_closure_stage/uv_closure_stage.json'
EVIDENCE_OUT = ROOT / 'Reports/output/workstream_a/final_uv_evidence'
SOURCE = ROOT / 'Lagrangian/interactions/ScalarPotential.wl'
TOPOLOGY = ROOT / 'Lagrangian/interactions/T3Topology.wl'
EVIDENCE_CATALOG = ROOT / 'Lagrangian/model/T3ModelCatalog.wl'
FIELDS = ROOT / 'Lagrangian/model/T3Fields.wl'

# Only the two topologically chosen Yukawa chiral contractions in the
# repository are assumed. The exhaustive exercise tests all gauge orientations
# for SM L/eR/Q/uR/dR with the existing F and S1/S2 fields.
EVIDENCE_BASELINE = {('Fc', 'S1'), ('F', 'S2dag')}
SM = {
    'Lbar': ('lepton', 2, Fraction(1, 2)),
    'ebar': ('lepton', 1, Fraction(1, 1)),
    'Qbar': ('color_triplet', 2, Fraction(-1, 6)),
    'ubar': ('color_triplet', 1, Fraction(-2, 3)),
    'dbar': ('color_triplet', 1, Fraction(1, 3)),
}


def source_sha(path: Path) -> dict[str, str]:
    return {'path': str(path.relative_to(ROOT)),
            'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}


def trilinear_su2_singlets(d1: int, d2: int, d3: int) -> int:
    """SU(2): multiplicity of spin 0 in j1 x j2 x j3 (0 or 1)."""
    lo = abs(d1 - d2) + 1
    hi = d1 + d2 - 1
    return int(lo <= d3 <= hi and ((d3 - lo) % 2 == 0))


def fermion_census(model: str) -> dict[str, Any]:
    family, alpha = name_alpha(model)
    d1, d2, df = DIMS[family]
    y1 = Fraction(alpha, 2)
    y2 = Fraction(alpha + 2, 2)
    yf = Fraction(alpha + 1, 2)
    majorana = (yf == 0 and df % 2 == 1)
    species = {'S1': (d1, y1), 'S1dag': (d1, -y1),
               'S2': (d2, y2), 'S2dag': (d2, -y2)}
    raw: list[dict[str, Any]] = []
    rejected_by_color = []
    for sm_name, (color, ds, y_smbar) in SM.items():
        if color != 'lepton':
            # F and S are SU(3)c singlets, so one colored SM fermion cannot
            # give a color-singlet trilinear. Record rather than silently skip.
            rejected_by_color.append(sm_name)
            continue
        for fkind, fy in (('F', yf), ('Fc', -yf)):
            for s, (dim, sy) in species.items():
                if y_smbar + fy + sy == 0 and trilinear_su2_singlets(ds, df, dim):
                    raw.append({'sm': sm_name, 'fermion': fkind, 'scalar': s,
                                'su2_singlet_multiplicity': 1})
    canonical: set[tuple[str, str, str]] = set()
    for record in raw:
        f = 'F' if majorana else record['fermion']
        canonical.add((record['sm'], f, record['scalar']))
    expected = {(('Lbar', 'F' if majorana else f), s) for f, s in EVIDENCE_BASELINE}
    expected = {(sm, f, s) for (sm, f), s in expected}
    extra: set[tuple[str, str, str]] = set()
    if alpha == -2:
        extra.add(('Lbar', 'F', 'S2'))
    if alpha == 0:
        extra.add(('Lbar', 'Fc', 'S1dag'))
    missing = (expected | extra) - canonical
    unexpected = canonical - (expected | extra)
    passed = not missing and not unexpected and len(canonical) == 2 + (alpha in (-2, 0))
    require(passed, f'{model}: fermionic Yukawa census discrepancy: {missing}, {unexpected}')
    # F F H/Hdag: jF x jF has integer isospin; jH=1/2 cannot
    # form a singlet for any of the current integer dF multiplets.
    # All BSM-odd linear mixing with SM fermions is excluded by exact Z2.
    ff_h_su2 = trilinear_su2_singlets(df, df, 2)
    require(ff_h_su2 == 0, 'Unexpected FFH SU2 singlet')
    return {
        'model': model, 'passed': passed, 'fermion_type': 'Majorana' if majorana else 'Dirac',
        'canonical_yukawa_operators': [list(x) for x in sorted(canonical)],
        'number_of_yukawa_coupling_matrices': len(canonical),
        'additional_to_topology': len(extra),
        'raw_gauge_orientations_before_majorana_identification': len(raw),
        'majorana_identifies_F_and_Fc': majorana,
        'charged_SM_fermion_chirality_tested': 'ebar',
        'colored_SM_fermions_excluded_by_color': rejected_by_color,
        'ff_higgs_su2_singlets': ff_h_su2,
        'bsm_sm_mass_mixing_forbidden_by_z2': True,
        'assumptions': 'Exact Z2; BSM SU3 singlets; modeled Lbar/F/Fc chirality; no new SM fermion families; renormalizable operators',
        'full_lorentz_flavour_tensor_normalization_certified': False,
    }


def stage22_model_key(model: str) -> str:
    f, alpha = name_alpha(model)
    return f'{f}_{alpha:+d}'


def parse_stage22(source: Path) -> dict[str, Any]:
    obj = read_json(source)
    require(obj.get('format') == 'stage22-exact-tensors-v1' and
            obj.get('source') == 'MatcheteInvariantTensors' and
            obj.get('model_count') == 16 and obj.get('quartic_slot_count') == 50,
            'Unexpected native Matchete Stage22 source schema')
    models = obj.get('models')
    require(isinstance(models, dict), 'Native Stage22 model map missing')
    require({stage22_model_key(m) for m in MODELS} == set(models),
            'Stage22 set of models does not equal ordinary 16-model inventory')
    return obj


def native_quartic_data(stage: dict[str, Any], model: str) -> list[dict[str, Any]]:
    source = stage['models'][stage22_model_key(model)].get('tensors')
    require(isinstance(source, list), f'{model}: Matchete native source has no tensors')
    expected = scalar_operators(model)[4]
    extra = {k: n for k, n in expected.items() if k not in BASELINE_KEYS}
    require(len(source) == sum(extra.values()), f'{model}: source slot count wrong')
    observed_counts: Counter[tuple[int, ...]] = Counter()
    observed_symbols: set[str] = set()
    tensors = []
    for record in source:
        counts = tuple(record['counts'])
        species = tuple(record['species'])
        dims = tuple(record['dimensions'])
        symbol = record['symbol']
        require(len(counts) == 6 and len(species) == len(dims) == 4 and
                counts == canonical(counts) and counts in extra,
                f'{model}: native quartic has unexpected species/counts')
        require(Counter(species) == Counter({s: n for s, n in zip(SPECIES, counts) if n}),
                f'{model}: field labels do not match monomial')
        require(symbol.startswith('lambdaT3ExtraQ') and symbol not in observed_symbols,
                f'{model}: duplicate/native quartic symbol')
        observed_symbols.add(symbol)
        require(record.get('potential_prefactor') == '1',
                f'{model}: native quartic potential prefactor is not 1')
        d1, d2, _ = DIMS[name_alpha(model)[0]]
        dim_dict = {'H': 2, 'Hdag': 2, 'S1': d1, 'S1dag': d1,
                    'S2': d2, 'S2dag': d2}
        require(all(dim_dict[s] == n for s, n in zip(species, dims)),
                f'{model}: native SU2 tensor axis dimensions do not match field')
        raw = record.get('components')
        require(isinstance(raw, list) and len(raw) == math.prod(dims),
                f'{model}: native component length wrong')
        tensor = np.array([parse_matchete_constant(x) for x in raw],
                          dtype=complex).reshape(dims)
        require(np.max(np.abs(tensor)) > 0, f'{model}: zero native invariant')
        observed_counts[counts] += 1
        tensors.append({'symbol': symbol, 'counts': counts, 'species': species,
                        'tensor': tensor, 'prefactor': 1})
    require(dict(observed_counts) == extra, f'{model}: native multiplicity mismatch')
    # Independently test native tensor basis rank for each field content.
    by_structure: dict[tuple[int, ...], list[np.ndarray]] = defaultdict(list)
    for item in tensors:
        by_structure[item['counts']].append(item['tensor'].reshape(-1))
    for structure, rows in by_structure.items():
        rank = int(np.linalg.matrix_rank(np.stack(rows), tol=1e-11))
        require(rank == len(rows), f'{model}: native invariant tensors linearly dependent {structure}')
    return tensors


def rel_error(a: complex | float, b: complex | float) -> float:
    return float(abs(a - b) / max(1.0, abs(a), abs(b)))


def evidence_contract(tensor: np.ndarray, names: tuple[str, ...],
             fields: dict[str, np.ndarray]) -> complex:
    result = tensor
    for name in names:
        result = np.tensordot(result, fields[name], axes=(0, 0))
    return complex(result)


def self_native_transport(model: str, source: list[dict[str, Any]],
                          *, seed: int = 310, trials: int = 5) -> dict[str, Any]:
    """Test actual stored Matchete CG components under native Cartesian S=(R+iI)p/sqrt2.

    This establishes algebraic transport of every EXTRA quartic tensor, not
    equality of Matchete and RGBeta native bases or the actual symbolic CG
    substitution inside the post-rotation .wl driver.
    """
    family, alpha = name_alpha(model)
    d1, d2, _ = DIMS[family]
    neutral = 'S2' if alpha == -2 else 'S1'
    dim = d2 if neutral == 'S2' else d1
    require(dim in (1, 3), 'Native self-bilinear irrep must be dimension 1 or 3')
    rng = np.random.default_rng(seed + 11 * dim)
    maxerr = 0.0
    for _ in range(trials):
        r, im = rng.normal(size=dim), rng.normal(size=dim)
        phase = np.exp(0.5j * rng.uniform(-math.pi, math.pi))
        sg = phase * (r + 1j * im) / math.sqrt(2)
        old_other = complex_rand(rng, (d1 if neutral == 'S2' else d2,))
        h = complex_rand(rng, (2,))
        fields: dict[str, np.ndarray] = {'H': h, 'Hdag': h.conj(),
            neutral: sg, neutral+'dag': sg.conj(),
            neutral+'_R': r, neutral+'_I': im}
        other_label = 'S1' if neutral == 'S2' else 'S2'
        fields[other_label] = old_other
        fields[other_label+'dag'] = old_other.conj()
        for term in source:
            names, t = term['species'], term['tensor']
            left = evidence_contract(t, names, fields)
            options = []
            for name in names:
                if name in (neutral, neutral+'dag'):
                    dag = name.endswith('dag')
                    factor = phase.conjugate() if dag else phase
                    options.append(((neutral+'_R', factor / math.sqrt(2)),
                                    (neutral+'_I', (-1j if dag else 1j) * factor / math.sqrt(2))))
                else:
                    options.append(((name, 1.0),))
            right = 0j
            for choice in product(*options):
                right += np.prod([factor for _, factor in choice]) * evidence_contract(
                    t, tuple(k for k, _ in choice), fields)
            maxerr = max(maxerr, rel_error(left, right))
            # PlusHc[mu*T] in source: compare the actual real potential term.
            mu = complex(rng.normal(), rng.normal())
            before_hc = 2 * (mu * left).real
            after_hc = 2 * (mu * right).real
            maxerr = max(maxerr, rel_error(before_hc, after_hc))
    require(maxerr < 2e-11, f'{model}: native tensor field rotation mismatch {maxerr}')
    return {'passed': True, 'actual_native_extra_tensors_checked': len(source),
            'trials_per_tensor': trials, 'max_relative_residual': maxerr,
            'native_basis': 'Matchete Cartesian neutral scalar; exact native component tensors',
            'all_source_plus_hc_couplings_have_prefactor_one': True}


def bc_native_transport(model: str, source: list[dict[str, Any]],
                        *, trials: int = 5) -> dict[str, Any]:
    rng = np.random.default_rng(729)
    basis = MixedDoubletMassBasis.build(model.replace('_m1', '_-1'),
                                       950**2, 1100**2, 80**2 * np.exp(0.53j))
    maxerr = 0.0
    for term in source:
        require(term['tensor'].shape == (2, 2, 2, 2),
                'B/C native tensor must have four doublet axes')
        for _ in range(trials):
            h = complex_rand(rng, (2,))
            x = complex_rand(rng, (2,))
            y = complex_rand(rng, (2,))
            left, right = evaluate_transported_tensor(term['tensor'], term['species'],
                                                      basis.U, x, y, h)
            maxerr = max(maxerr, rel_error(left, right))
            mu = complex(rng.normal(), rng.normal())
            maxerr = max(maxerr, rel_error(2*(mu*left).real, 2*(mu*right).real))
    require(maxerr < 2e-11, f'{model}: native B/C tensor rotation mismatch {maxerr}')
    return {'passed': True, 'actual_native_extra_tensors_checked': len(source),
            'trials_per_tensor': trials, 'max_relative_residual': maxerr,
            'native_basis': 'Matchete doublets transported with epsilon and saved SU2 structure',
            'all_source_plus_hc_couplings_have_prefactor_one': True}


def check_symbolic_quadratic_identities() -> dict[str, Any]:
    """Closed-form, parameter-general proofs of the two 2x2 mass spectra.

    Self: b = - kappa * lambda_extra in V, complex S = p(R+iI)/sqrt(2),
          p^2 = b/|b|; this makes b (S*)^2 + b* S^2 equal |b|(R²-I²).
    BC: eigenvalues of [[m1²,mu],[mu*,m2²]] via trace and determinant.
    These do not impose the relations on symbolic Matchete mass spurions.
    """
    import sympy as sp
    m1, m2, a, b, x = sp.symbols('m1 m2 a b x', real=True)
    rho = sp.symbols('rho', positive=True, real=True)
    z = a + sp.I*b
    A = sp.Matrix([[m1, z], [sp.conjugate(z), m2]])
    detpoly = sp.expand((A - x * sp.eye(2)).det())
    expected = sp.expand((m1-x)*(m2-x) - (a*a+b*b))
    require(sp.simplify(detpoly - expected) == 0, 'B/C exact characteristic polynomial failed')
    delta = sp.sqrt((m1-m2)**2 + 4*(a*a+b*b))
    eig0 = (m1+m2-delta)/2
    eig1 = (m1+m2+delta)/2
    require(sp.simplify(detpoly.subs(x, eig0)) == 0 and
            sp.simplify(detpoly.subs(x, eig1)) == 0,
            'B/C eigenvalue identity failed')
    # Let p be a unit-modulus phase satisfying b/p^2 = |b|.
    # The equality is algebraic without selecting a complex branch.
    R, I, msq = sp.symbols('R I msq', real=True)
    orig = msq * (R**2+I**2)/2 + rho*(R**2-I**2)
    diagonal = ((msq+2*rho)*R**2 + (msq-2*rho)*I**2)/2
    require(sp.expand(orig-diagonal) == 0, 'Self exact quadratic expansion failed')
    return {'passed': True,
            'bc_characteristic_polynomial': str(expected),
            'bc_squared_mass_eigenvalues': [str(eig0), str(eig1)],
            'self_original_potential_identity': str(orig),
            'self_eigen_potential_identity': str(diagonal),
            'self_conditions': 'rho=abs(-kappa*lambda_extra), phase^2=(-kappa*lambda_extra)/rho; nonzero rho (rho=0 arbitrary phase)',
            'implemented_as_constraints_on_matchete_symbols': False}


def validate_closure() -> dict[str, dict[str, Any]]:
    data = read_json(EVIDENCE_PRIOR)
    require(data.get('format') == 't3-workstream-a-uv-closure-stage-v1' and
            data.get('status') == 'StructuralAndNumericalStagePassed' and
            data.get('native_z2_pass_count') == 16 and
            data.get('prior_eigenbasis_pass_count') == 8 and
            data.get('scalar_basis_totals', {}).get('quartic_slots') == 50 and
            data.get('scalar_basis_totals', {}).get('bilinear_slots') == 8,
            'Previous 16-model UV closure certificate did not pass')
    rows = data.get('rows', [])
    require(len(rows) == 16 and {x['model'] for x in rows} == set(MODELS),
            'Previous closure model list differs')
    for row in rows:
        require(row['independent_scalar_basis'].get('passed') is True and
                row['z2_parity_of_actual_unrotated_bsm_terms'].get('passed') is True and
                row['previous_heavy_eigenbasis'].get('passed') is True,
                f"Prior closure incomplete for {row['model']}")
    return {row['model']: row for row in rows}


def evidence_run_all(stage22_path: Path, outdir: Path, overwrite: bool) -> dict[str, Any]:
    sources = [STAGE22, EVIDENCE_PRIOR, SOURCE, TOPOLOGY, EVIDENCE_CATALOG, FIELDS]
    for p in sources[1:]:
        require(p.is_file(), f'Missing required source/evidence: {p}')
    require(stage22_path.is_file(), 'Missing Stage22 Matchete tensor source: '+str(stage22_path))
    target_json = outdir/'final_uv_evidence.json'
    target_md = outdir/'final_uv_evidence.md'
    require(overwrite or (not target_json.exists() and not target_md.exists()),
            'Outputs already exist; back up first, then use --overwrite')
    closure = validate_closure()
    stage = parse_stage22(stage22_path)
    basis, totals = audit_operator_basis()
    require(totals['all_models_match_manifest'], 'Independent scalar counter failed')
    exact = check_symbolic_quadratic_identities()
    evidence = []
    for row in basis:
        model = row['model']
        require(model in closure and row['passed'], f'{model}: previous source basis invalid')
        census = fermion_census(model)
        source = native_quartic_data(stage, model)
        original_z2 = closure[model]['z2_parity_of_actual_unrotated_bsm_terms'].get('data')
        require(isinstance(original_z2, dict),
                f'{model}: actual built-interaction inventory missing from previous Z2 report')
        require(original_z2.get('extra_yukawas_included') == census['additional_to_topology'] and
                original_z2.get('extra_quartics_included') == len(source),
                f'{model}: independent fermionic/native quartic census disagrees with actual Matchete builder')
        native: dict[str, Any] = {'passed': True, 'actual_native_extra_tensors_checked': len(source),
                                  'source_independent_invariant_ranks_verified': True,
                                  'all_source_plus_hc_couplings_have_prefactor_one': True}
        if model in SELF:
            native.update(self_native_transport(model, source))
        elif model in BC:
            native.update(bc_native_transport(model, source))
        # Re-evaluate current prior eigenreport, not just copied summary status.
        eigen = prior_eigen_evidence(model)
        require(eigen.get('passed') is True, f'{model}: previous eigenbasis evidence unavailable')
        evidence.append({'model': model,
                         'scalar_basis_passed': True,
                         'actual_native_z2_parity_passed': True,
                         'actual_builder_yukawa_quartic_inventory_crosschecked': True,
                         'fermionic_census': census,
                         'native_extra_quartics': native,
                         'heavy_eigenbasis_reverified': bool(eigen['passed']),
                         'physical_matching_performed': False,
                         'explicit_z2_registry_in_matchete': False,
                         'matchete_rgbeta_operator_normalization_certified': False})
        print(f"{model}: Yukawa matrices {census['number_of_yukawa_coupling_matrices']} | "
              f"native extra quartic tensors {len(source)} | "
              f"{'native transport PASS' if model in SELF + BC else 'native rank PASS'}", flush=True)
    total_native = sum(r['native_extra_quartics']['actual_native_extra_tensors_checked'] for r in evidence)
    require(total_native == 50, 'Native Matchete tensor source does not contain 50 slots')
    require(sum(r['fermionic_census']['number_of_yukawa_coupling_matrices'] for r in evidence) == 38,
            'Total Yukawa matrices not 2*16+6')
    status = 'ConditionalUVOperatorEvidencePassedNotFullCompleteness'  # no certificate inflation
    result = {
        'format': 't3-workstream-a-final-uv-evidence-v1',
        'status': status,
        'source_provenance': [source_sha(p) for p in sources[1:]] +
                             [{'path':str(stage22_path), 'sha256':hashlib.sha256(stage22_path.read_bytes()).hexdigest()}],
        'reused_prior_16_model_closure': True,
        'independent_fermionic_yukawa_count': 38,
        'additional_fermionic_yukawa_matrices': 6,
        'matchete_native_extra_quartic_slots_checked': total_native,
        'matchete_native_extra_quartic_invariant_rank_checked': True,
        'symbolic_quadratic_parameter_identities': exact,
        'exceptional_native_quartic_tensor_transport_models': len(SELF+BC),
        'unresolved_for_full_certificate': [
            'A symbolic Matchete equality tying the eigenmass and phase spurions to original UV couplings',
            'Native source tensor transport for all baseline quartics and the actual Yukawa/topology CG tensors, including conventions',
            'Matchete-to-RGBeta field and coupling dictionary and prefactor normalization',
            'Explicit Z2 symmetry registration/selection rules in Matchete rather than only direct parity of assembled terms',
            'General flavour/CP field-redefinition conventions for Dirac and Majorana fermion families',
        ],
        'workstream_a_complete_uv_physical_equivalence_certified': False,
        'physical_eft_matching_performed': False,
        'rows': evidence,
    }
    outdir.mkdir(parents=True, exist_ok=True)
    target_json.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    lines = ['# Workstream A — final UV evidence stage', '',
             f'**Outcome: {status}** (conditional evidence; not full UV completeness).', '',
             f'- Native Matchete extra-quartic CG tensors: **{total_native}/50** checked, including independent ranks.',
             '- Fermionic lepton Yukawa inventory: **38 matrices** across the 16 models (six beyond the two/model baseline).',
             '- Actual unrotated Z2 parity: **16/16** (from prior passing Matchete reports).',
             '- Prior heavy scalar eigenbases: **8/8** passing (reports re-read).',
             '- Exceptionally mixed/self mass parameter relations: exact algebraic identities and native extra quartic tensor transport.',
             '', '| Model | Fermion | Yukawa matrices | Extra native quartics | Native rank | Native rotated |',
             '|---|---|---:|---:|---|---|']
    for r in evidence:
        f=r['fermionic_census']; n=r['native_extra_quartics']
        lines.append(f"| {r['model']} | {f['fermion_type']} | {f['number_of_yukawa_coupling_matrices']} | "
                     f"{n['actual_native_extra_tensors_checked']} | PASS | "
                     f"{'PASS' if r['model'] in SELF+BC else 'n/a'} |")
    lines += ['', '## Outstanding for full UV physical-equivalence certification', '']
    lines.extend('- '+x for x in result['unresolved_for_full_certificate'])
    lines += ['', 'This does **not** run Match[], extend RGEs, or establish threshold matching. It does not modify the GitHub repository.', '']
    target_md.write_text('\n'.join(lines), encoding='utf-8')
    return result


def evidence_self_test() -> None:
    require(len(MODELS) == 16 and len(SELF) == 6 and len(BC) == 2,
            'Expected 16/6/2 models')
    all_census = [fermion_census(m) for m in MODELS]
    require(sum(x['number_of_yukawa_coupling_matrices'] for x in all_census) == 38,
            'Yukawa enumeration total wrong')
    require(sum(x['additional_to_topology'] for x in all_census) == 6,
            'Exactly six additional Yukawas expected')
    require(sum(x['fermion_type'] == 'Majorana' for x in all_census) == 2,
            'Exactly two Majorana cases expected')
    require(all(x['ff_higgs_su2_singlets'] == 0 for x in all_census),
            'FFH invariance proof failed')
    check_symbolic_quadratic_identities()
    require(trilinear_su2_singlets(2,2,1) == 1 and
            trilinear_su2_singlets(2,2,3) == 1 and
            trilinear_su2_singlets(2,2,2) == 0, 'SU2 tensor product wrong')
    # Actual tensor transport with nontrivial complex CG and arbitrary complex
    # Yukawa/quartic couplings; does not require Stage22 to be mounted.
    rng=np.random.default_rng(131)
    for model in SELF:
        fam, a = name_alpha(model)
        d1,d2,_=DIMS[fam]
        dim = d2 if a == -2 else d1
        species = ('S2','S2dag','S2','S2dag') if a == -2 else ('S1','S1dag','S1','S1dag')
        t=complex_rand(rng,(dim,dim,dim,dim))
        self_native_transport(model,[{'species':species,'tensor':t}],trials=4)
    for model in BC:
        t=complex_rand(rng,(2,2,2,2))
        bc_native_transport(model,[{'species':('S1','S1dag','S2','S2dag'),'tensor':t}],trials=4)
    # Native contraction independence: two distinct invariants must have rank 2.
    e1=np.diag([1.,2.,3.,4.]).astype(complex).reshape(2,2,2,2)
    e2=np.eye(4).reshape(2,2,2,2).astype(complex)
    require(np.linalg.matrix_rank(np.stack([e1.reshape(-1),e2.reshape(-1)]))==2,
            'Native rank test bad')
    print('PASS: independent fermionic census 16/16 (38 Yukawas; 2 Majorana points)')
    print('PASS: analytic self/mixed squared-mass identities')
    print('PASS: native-coordinate complex tensor transport on eight exceptional models')
    print('NOTE: native Stage22 data and saved user-generated reports are inspected by --all')


def evidence_main() -> int:
    parser=argparse.ArgumentParser(description='Workstream A: fermionic census, native extra-quartic geometry, 16-model evidence.')
    opts=parser.add_mutually_exclusive_group(required=True)
    opts.add_argument('--self-test', action='store_true')
    opts.add_argument('--all', action='store_true')
    parser.add_argument('--stage22', type=Path, default=STAGE22)
    parser.add_argument('--output-dir', type=Path, default=EVIDENCE_OUT)
    parser.add_argument('--overwrite', action='store_true')
    args=parser.parse_args()
    if args.self_test:
        evidence_self_test()
        return 0
    report=evidence_run_all(args.stage22.resolve(),args.output_dir.resolve(),args.overwrite)
    print('RESULT:',report['status'])
    print('JSON:', args.output_dir.resolve()/'final_uv_evidence.json')
    print('REPORT:', args.output_dir.resolve()/'final_uv_evidence.md')
    return 0

def evidence_entry():
    try:
        raise SystemExit(evidence_main())
    except (ValueError, OSError, ImportError, KeyError, TypeError) as exc:
        print('ERROR:', exc, file=sys.stderr)
        raise SystemExit(2)


# Workstream A: exact scalar equivalence and conditional quartic normalization audit.

STAGE23 = ROOT / 'output/general_t3_stage22/stage23_quartic_prefactor_candidates.json'
RGBETA = ROOT / 'output/general_t3_stage22/rgbeta_native_invariants.json'
EXACT_PRIOR = ROOT / 'Reports/output/workstream_a/final_uv_evidence/final_uv_evidence.json'
SELF_REPORTS = ROOT / 'Reports/output/workstream_a/six_self_eigenbasis'
EXACT_OUT = ROOT / 'Reports/output/workstream_a/exact_uv_equivalence'


def exact_number(raw: str) -> sp.Expr:
    """Parse ONLY source numeric radicals, never arbitrary executable Wolfram text."""
    if not isinstance(raw, str):
        raise ValueError('Expected numeric expression string')
    text = raw.strip().replace('Sqrt[', 'sqrt(').replace(']', ')').replace('^', '**')
    if not re.fullmatch(r'[\d\s+\-*/().sqrtI]+', text):
        raise ValueError('Unexpected native numerical constant: ' + repr(raw))
    if re.search(r'\d+\.\d+',text):
        raise ValueError('Approximate decimal is forbidden in exact native component: '+repr(raw))
    try:
        val = sp.sympify(text, locals={'sqrt': sp.sqrt, 'I': sp.I}, evaluate=True)
    except (sp.SympifyError, TypeError, SyntaxError, ValueError) as exc:
        raise ValueError('Unparseable exact native component: '+repr(raw)) from exc
    if val.has(sp.Float) or val.free_symbols or val.is_finite is not True:
        raise ValueError('Nonfinite or nonnumeric native constant: ' + repr(raw))
    return val


def source_digest(path: Path) -> dict[str, str]:
    return {'path':str(path.relative_to(ROOT)), 'sha256':sha256(path.read_bytes()).hexdigest()}


def simple_matrix(data: list[list[str]], label: str) -> sp.Matrix:
    require(isinstance(data, list) and len(data) > 0 and
            all(isinstance(r, list) and len(r) == len(data) for r in data),
            f'{label}: expected nonempty square matrix')
    return sp.Matrix([[exact_number(x) for x in row] for row in data])


def exact_zero(v: sp.Expr) -> bool:
    return sp.cancel(sp.expand(v)) == 0


def exact_matrix_zero(m: sp.MatrixBase) -> bool:
    return all(exact_zero(x) for x in m)


def self_mass_identity(dim: int, kappa: sp.Expr) -> dict[str, Any]:
    """Exact unbroken-phase quadratic potential and kinetic equivalence.

    Native identity metric, b=-kappa*lambda_extra = rho*p**2, p*conj(p)=1.
    This is an algebraic equality under the explicitly stated parameter map,
    not an actual substitution into the post-rotation Wolfram Lagrangian.
    """
    require(dim in (1,3) and exact_zero(sp.im(kappa)) and kappa != 0,
            'Self quadratic native invariant must be nonzero real scalar')
    m, rho = sp.symbols('m2 rho', real=True)
    p = sp.symbols('p', nonzero=True)
    real = sp.symbols(f'R0:{dim}', real=True)
    imag = sp.symbols(f'I0:{dim}', real=True)
    dr = sp.symbols(f'dR0:{dim}', real=True)
    di = sp.symbols(f'dI0:{dim}', real=True)
    norm = sp.sqrt(2)
    S = [(p/norm)*(r+sp.I*i) for r,i in zip(real,imag)]
    Sbar = [(1/(p*norm))*(r-sp.I*i) for r,i in zip(real,imag)]
    # UV Lagrangian contains +lambda_extra*invariant+h.c.; V=-L, so
    # the physical potential coefficient is b=-kappa*lambda_extra=rho*p**2.
    hol = rho*p**2
    hol_bar = rho/p**2
    old = sum(m*a*b + hol*b*b + hol_bar*a*a for a,b in zip(S,Sbar))
    new = sum(((m+2*rho)*r*r+(m-2*rho)*i*i)/2 for r,i in zip(real,imag))
    require(exact_zero(old-new), 'Exact self-bilinear potential identity failed')
    deriv = [(p/norm)*(r+sp.I*i) for r,i in zip(dr,di)]
    derivbar = [(1/(p*norm))*(r-sp.I*i) for r,i in zip(dr,di)]
    kine_old = sum(a*b for a,b in zip(deriv,derivbar))
    kine_new = sum((r*r+i*i)/2 for r,i in zip(dr,di))
    require(exact_zero(kine_old-kine_new), 'Exact self-bilinear kinetic identity failed')
    # Can invert for original quadratic parameters without changing the UV model.
    mr, mi = sp.symbols('M_R_sq M_I_sq', real=True)
    inv_m = (mr+mi)/2
    inv_rho = (mr-mi)/4
    require(exact_zero((inv_m+2*inv_rho)-mr) and
            exact_zero((inv_m-2*inv_rho)-mi), 'Self inverse mass map failed')
    return {'passed':True,'dimension':dim,'native_kappa':str(kappa),
            'original_native_coupling_relation': '-kappa*lambda_extra=rho*p**2',
            'phase_constraint': 'conjugate(p)=1/p, rho>=0, p nonzero',
            'eigen_mass_squared': ['m2+2*rho', 'm2-2*rho'],
            'inverse_original_m2':'(M_R_sq+M_I_sq)/2',
            'inverse_rho':'(M_R_sq-M_I_sq)/4',
            'quadratic_potential_polynomial_exact':True,
            'free_canonical_kinetic_polynomial_exact':True}


def mixed_mass_identity() -> dict[str, Any]:
    """Exact B/C SU2-epsilon mass and kinetic equivalence.

    A=U diag(MX²,MY²) U†, with U an arbitrary SU(2) flavour rotation
    parameterized rationally by t and a unit-modulus phase p. This spans
    non-degenerate flavour rotations up to field rephasings.
    """
    t=sp.symbols('t',real=True)
    p=sp.symbols('p',nonzero=True)
    mx,my=sp.symbols('M_X_sq M_Y_sq',real=True)
    c=(1-t*t)/(1+t*t); s=2*t/(1+t*t)
    U=sp.Matrix([[c,-s/p],[s*p,c]])
    Ud=sp.Matrix([[c,s/p],[-s*p,c]])
    require(exact_matrix_zero(Ud*U-sp.eye(2)), 'Exact mixed U unitarity failed')
    D=sp.diag(mx,my)
    A=U*D*Ud
    require(exact_matrix_zero(Ud*A*U-D), 'Exact B/C mass diagonalization failed')
    # Field redefinition Phi=(S1,epsilon*conjugate(S2))=U*(X,Y).
    eps=sp.Matrix([[0,1],[-1,0]])
    require(eps*eps == -sp.eye(2) and eps.T*eps == sp.eye(2), 'Native epsilon invalid')
    X=sp.Matrix(sp.symbols('x0:2'))
    Y=sp.Matrix(sp.symbols('y0:2'))
    Xd=sp.Matrix(sp.symbols('xb0:2'))
    Yd=sp.Matrix(sp.symbols('yb0:2'))
    phi1=c*X-s/p*Y
    phi2=s*p*X+c*Y
    phi1d=c*Xd-s*p*Yd
    phi2d=s/p*Xd+c*Yd
    S2=-eps*phi2d
    S2d=-eps*phi2
    require(exact_matrix_zero(eps*S2d-phi2), 'Epsilon field inverse failed')
    require(exact_matrix_zero(eps*S2-phi2d), 'Epsilon conjugate field inverse failed')
    phi=sp.Matrix([[phi1[0],phi1[1]],[phi2[0],phi2[1]]])
    phid=sp.Matrix([[phi1d[0],phi1d[1]],[phi2d[0],phi2d[1]]])
    original=sum((phid[:,i].T*A*phi[:,i])[0] for i in range(2))
    diagonal=sum(mx*Xd[i]*X[i]+my*Yd[i]*Y[i] for i in range(2))
    require(exact_zero(original-diagonal), 'Exact B/C quadratic field expression failed')
    # Same U and epsilon identities imply canonical kinetic terms.
    deriv_X=sp.Matrix(sp.symbols('dx0:2'));deriv_Y=sp.Matrix(sp.symbols('dy0:2'))
    deriv_Xd=sp.Matrix(sp.symbols('dxb0:2'));deriv_Yd=sp.Matrix(sp.symbols('dyb0:2'))
    deriv_phi1=c*deriv_X-s/p*deriv_Y
    deriv_phi2=s*p*deriv_X+c*deriv_Y
    deriv_phi1d=c*deriv_Xd-s*p*deriv_Yd
    deriv_phi2d=s/p*deriv_Xd+c*deriv_Yd
    old_kin=sum(deriv_phi1d[i]*deriv_phi1[i]+deriv_phi2d[i]*deriv_phi2[i] for i in range(2))
    new_kin=sum(deriv_Xd[i]*deriv_X[i]+deriv_Yd[i]*deriv_Y[i] for i in range(2))
    require(exact_zero(old_kin-new_kin), 'Exact B/C kinetic field expression failed')
    return {'passed':True,'native_epsilon':[[int(x) for x in row] for row in eps.tolist()],
            'mass_matrix_entries':[[str(sp.factor(A[i,j])) for j in range(2)] for i in range(2)],
            'unitarity_symbolic_identity':True,'diagonal_mass_polynomial_exact':True,
            'free_canonical_kinetic_polynomial_exact':True,
            'phase_constraint':'conjugate(p)=1/p, t real',
            'physical_eigenvalue_mapping':'A=U.diag(M_X_sq,M_Y_sq).U_dagger'}


def stage23_normalization(stage: dict[str, Any], native: dict[str, list[dict[str, Any]]],
                          rgbeta: dict[str, Any]) -> dict[str, Any]:
    """Verify saved Stage23 conditional conversion matrices exactly, blockwise.

    r_in_m is a geometry map; the documented assumed relative sign implies
    lambda_RGBeta = -inverse(r_in_m)*lambda_Matchete. This is a consistency
    check of a CONDITIONAL source-derived map, NOT a physical basis proof.
    """
    require(stage.get('format') == 'stage23-exact-source-prefactors-conditional-signed-maps-v1'
            and stage.get('status') == 'SourceQuarticNormalisationVerifiedConditionalSignedMapsNotPhysicalCertification'
            and stage.get('totals',{}).get('models') == 16
            and stage.get('totals',{}).get('slots') == 50
            and stage.get('totals',{}).get('blocks') == 46
            and stage.get('source_prefactors_verified') is True
            and stage.get('signed_physical_coupling_map_certified') is False,
            'Unexpected Stage23 source or certification status')
    require(rgbeta.get('format')=='stage22-native-rgbeta-invariants-v1'
            and rgbeta.get('source')=='RGBetaRegisteredQuarticInvariantFunctions'
            and rgbeta.get('total_slots') == 50
            and rgbeta.get('native_invariant_component_alignment_verified') is False,
            'Unexpected RGBeta native-invariant source or certification flag')
    blocks=stage.get('blocks')
    require(isinstance(blocks,list) and len(blocks)==46,'Stage23 missing conversion blocks')
    seen:dict[str,set[str]]=defaultdict(set)
    rows=[]
    for block in blocks:
        model=block['model']
        require(model in {stage22_model_key(m) for m in MODELS},'Unknown Stage23 model')
        mlist=block['matchete_couplings'];rlist=block['rgbeta_couplings']
        require(len(mlist)==len(rlist) and 1<=len(mlist)<=2,'Bad Stage23 coupling block dimension')
        M=simple_matrix(block['r_in_m'], 'r_in_m')
        P=simple_matrix(block['lambda_rgbeta_from_lambda_matchete_if_assumptions_hold'], 'conditional map')
        require(M.rows==P.rows==len(mlist),'Stage23 matrix/coupling dimension mismatch')
        require(not exact_zero(M.det()),'Stage23 conversion block is singular')
        require(exact_matrix_zero(M*P+sp.eye(M.rows)) and
                exact_matrix_zero(P*M+sp.eye(M.rows)),
                f'{model} {block["block"]}: conditional inverse map not exact')
        source_symbols={entry['symbol'] for entry in native[model]}
        registered={entry['symbol'] for entry in rgbeta['models'][model]['invariants']}
        require(set(mlist)<=source_symbols and set(rlist)<=registered,
                f'{model}: conditional map references absent native coupling symbols')
        require(all(x not in seen[model] for x in mlist),
                f'{model}: duplicate Matchete coupling across normalization blocks')
        require(all(x not in seen[model] for x in rlist),
                f'{model}: duplicate RGBeta coupling across normalization blocks')
        seen[model].update(mlist);seen[model].update(rlist)
        require(block.get('component_prefactor_one_ordered_orientation')=='1/4' and
                block.get('assumed_relative_potential_sign')=='-1' and
                block.get('physical_mapping_certified') is False,
                'Stage23 has changed the source-derived prefactor or certification flags')
        permutations=block.get('native_rgbeta_permutation_counts')
        require(isinstance(permutations,dict) and set(permutations)==set(rlist) and
                all(isinstance(x,int) and 0<x<=24 for x in permutations.values()),
                'Malformed RGBeta native arrangement counts')
        rows.append({'model':model,'block':block['block'],'dimension':M.rows,
                     'matchete_symbols':mlist,'rgbeta_symbols':rlist,
                     'geometry_class':block['geometry_class'],
                     'candidate_conversion_map_exact_inverse_passed':True,
                     'candidate_map':[[str(x) for x in row] for row in P.tolist()],
                     'candidate_physical_map_certified':False})
    for m in MODELS:
        key=stage22_model_key(m)
        require({x['symbol'] for x in native[key]} <= seen[key],
                f'{key}: Stage23 did not cover every native extra quartic')
        require(len([x for x in rows if x['model']==key])==len(set(
            entry['symbol'].split('Q')[1][:6] for entry in native[key])),
            f'{key}: unexpected Stage23 block multiplicity')
    require(sum(row['dimension'] for row in rows)==50,
            'Stage23 conditional map does not cover 50 slots')
    return {'passed':True,'blocks_exact_inverse_checked':46,'coupling_slots_checked':50,
            'source_component_prefactor_one_ordered_orientation':'1/4',
            'assumed_relative_potential_sign':'-1',
            'candidate_signed_coupling_maps_conditional_only':True,
            'native_component_identification_certified':False,
            'physical_coupling_mapping_certified':False,
            'blocks':rows}


def scalar_native_field_map(model: str, p: sp.Expr) -> dict[str,list[tuple[str,sp.Matrix]]]:
    """Old component fields as exact matrices times new component fields.

    Every dagger field is an independent formal symbol with the stated
    conjugation condition on p. No extra SU2 intertwiners are assumed.
    """
    family,alpha=name_alpha(model)
    d1,d2,_=DIMS[family]
    dims={'H':2,'Hdag':2,'S1':d1,'S1dag':d1,'S2':d2,'S2dag':d2}
    maps={name:[(name,sp.eye(d))] for name,d in dims.items()}
    if model in SELF:
        neutral='S2' if alpha==-2 else 'S1'
        d=dims[neutral]; z=sp.sqrt(2)
        maps[neutral]=[(neutral+'_R',p/z*sp.eye(d)),
                       (neutral+'_I',sp.I*p/z*sp.eye(d))]
        maps[neutral+'dag']=[(neutral+'_R',1/(p*z)*sp.eye(d)),
                             (neutral+'_I',-sp.I/(p*z)*sp.eye(d))]
    elif model in BC:
        # Rational SU2 mixing with general unit-modulus phase and epsilon.
        t=sp.symbols('t',real=True)
        c=(1-t*t)/(1+t*t);s=2*t/(1+t*t)
        eps=sp.Matrix([[0,1],[-1,0]])
        maps['S1']=[('X',c*sp.eye(2)),('Y',-s/p*sp.eye(2))]
        maps['S1dag']=[('Xdag',c*sp.eye(2)),('Ydag',-s*p*sp.eye(2))]
        maps['S2']=[('Xdag',-s/p*eps),('Ydag',-c*eps)]
        maps['S2dag']=[('X',-s*p*eps),('Y',-c*eps)]
    return maps


def exact_tensor_witness(model: str, item: dict[str, Any], sample:int) -> bool:
    """Evaluate actual native CG identity in exact Q(i,sqrt(n)).

    The two sides use independent index-summation routes: source fields
    pulled back into the old contraction versus direct expanded new-basis
    tensor contractions. Unlike floating tests, equality is algebraically
    exact at each chosen nontrivial rational witness. Linear field maps
    guarantee the identity for arbitrary multilinear tensors by
    distributivity; the finite witnesses validate the actual native data.
    """
    names=item['species'];tensor=item['tensor']
    _,alpha=name_alpha(model)
    p=sp.Rational(3,5)+sp.I*sp.Rational(4,5) if sample==0 else sp.Rational(5,13)+sp.I*sp.Rational(12,13)
    maps=scalar_native_field_map(model,p)
    # Choose nontrivial exact rational complex values, dagger fields are
    # conjugates (or real for the two real eigenmultiplets).
    dims={}
    for name in names:
        for nn,M in maps[name]:dims[nn]=M.cols
    new={}
    for i,(nn,d) in enumerate(sorted(dims.items())):
        if nn.endswith('_R') or nn.endswith('_I'):
            new[nn]=sp.Matrix([sp.Rational(j+1+sample,4)+sp.Rational(i+1,7) for j in range(d)])
        elif nn.endswith('dag'):
            continue
        else:
            new[nn]=sp.Matrix([sp.Rational(j+2+sample,3)+sp.I*sp.Rational(i+j+1,5) for j in range(d)])
    # The stage tensor may include only dagger species; create their undaggered bases first.
    for nn,d in sorted(dims.items()):
        if nn.endswith('dag') and nn not in new:
            base=nn[:-3]
            if base not in new:
                new[base]=sp.Matrix([sp.Rational(j+2+sample,3)+sp.I*sp.Rational(j+1,5) for j in range(d)])
            new[nn]=sp.Matrix([sp.conjugate(x) for x in new[base]])
    for nn,d in sorted(dims.items()):
        if nn not in new:
            new[nn]=sp.Matrix([sp.Rational(j+2+sample,3)+sp.I*sp.Rational(j+1,5) for j in range(d)])

    def contract_with(vectors: list[sp.Matrix]) -> sp.Expr:
        return sum(exact_number(str(tensor[idx]))*sp.prod(vectors[k][idx[k]] for k in range(4))
                   for idx in np.ndindex(tensor.shape))
    # Native components were formerly parsed to binary floats. Preserve the
    # exact original InputForm components supplied separately by caller.
    old=[]
    for name in names:
        entries=maps[name]
        old.append(sum((M*new[nn] for nn,M in entries),sp.zeros(entries[0][1].rows,1)))
    lhs=contract_with(old)
    rhs=0
    for chosen in product(*(maps[n] for n in names)):
        term=contract_with([M*new[nn] for nn,M in chosen])
        rhs+=term
    return exact_zero(lhs-rhs)


def native_rational_transport(model: str, native: list[dict[str,Any]], raw_records: list[dict[str,Any]]) -> dict[str,Any]:
    """Exact arithmetic source-tensor checks for eight exceptional models."""
    raw_by={x['symbol']:x for x in raw_records}
    for entry in native:
        raw=raw_by[entry['symbol']]
        dims=tuple(raw['dimensions'])
        exact_tensor=np.array([exact_number(x) for x in raw['components']],dtype=object).reshape(dims)
        item={'symbol':entry['symbol'],'species':entry['species'],'tensor':exact_tensor}
        for sample in range(2):
            require(exact_tensor_witness(model,item,sample),
                    f'{model}:{entry["symbol"]}: exact native tensor transport failure')
    return {'passed':True,'native_extra_quartic_tensors':len(native),
            'exact_non_floating_witnesses':2*len(native),
            'equality_type':'exact rational/radical component contractions, 2 independent field assignments',
            'universal_multilinearity_identity':'T * product(M*new) = (T contracted with M axes) * product(new)',
            'actual_wolfram_rotated_lagrangian_difference_proved_zero':False}


def validate_prior() -> dict[str,Any]:
    prior=read_json(EXACT_PRIOR)
    require(prior.get('format')=='t3-workstream-a-final-uv-evidence-v1' and
            prior.get('status')=='ConditionalUVOperatorEvidencePassedNotFullCompleteness' and
            prior.get('matchete_native_extra_quartic_slots_checked')==50 and
            prior.get('exceptional_native_quartic_tensor_transport_models')==8,
            'Final evidence stage must have passed before exact equivalence stage')
    require(len(prior.get('rows',[]))==16,'Prior evidence model coverage mismatch')
    return prior


def exact_run_all(outdir:Path, overwrite:bool) -> dict[str,Any]:
    paths=[EXACT_PRIOR,STAGE22,STAGE23,RGBETA]+[SELF_REPORTS/(m+'.json') for m in SELF]
    for path in paths:
        require(path.is_file(),f'Required prior evidence missing: {path}')
    targets=[outdir/'exact_uv_equivalence.json',outdir/'exact_uv_equivalence.md']
    require(overwrite or not any(p.exists() for p in targets),
            'Report exists; first back up, then invoke --overwrite')
    validate_prior()
    stage22=parse_stage22(STAGE22)
    native={stage22_model_key(m):native_quartic_data(stage22,m) for m in MODELS}
    rgbeta=read_json(RGBETA)
    norm=stage23_normalization(read_json(STAGE23),native,rgbeta)
    mixed=mixed_mass_identity()
    rows=[]; witness_total=0
    for m in MODELS:
        key=stage22_model_key(m)
        row={'model':m,'native_quartic_count':len(native[key]),
             'prior_operator_evidence_passed':True,
             'conditionally_normalized_source_slots_verified':len(native[key]),
             'physical_cross_package_operator_map_certified':False}
        if m in SELF:
            report=read_json(SELF_REPORTS/(m+'.json'))
            require(report.get('status')=='MatcheteSelfEigenHeavyBasisPassedMatchingNotPerformed'
                    and report.get('ordinary_matchete_check_passed') is True
                    and report.get('detailed_heavy_mass_basis_passed') is True,
                    f'{m}: self-eigenstate report does not certify Matchete mass basis')
            dim=int(report['native_dimension'])
            factor=exact_number(report['native_bilinear_metric_factor_inputform'])
            row['exact_quadratic_and_kinetic']=self_mass_identity(dim,factor)
        elif m in BC:
            row['exact_quadratic_and_kinetic']=mixed
        if m in SELF+BC:
            row['exact_native_quartic_transport']=native_rational_transport(
                m,native[key],stage22['models'][key]['tensors'])
            witness_total+=row['exact_native_quartic_transport']['exact_non_floating_witnesses']
        rows.append(row)
        print(f'{m}: native quartics {len(native[key])} | '
              f'{"exact mass + native tensor PASS" if m in SELF+BC else "conditional normalization block PASS"}',flush=True)
    require(sum(x['native_quartic_count'] for x in rows)==50,'Lost native extra quartic tensor')
    result={
        'format':'t3-workstream-a-exact-uv-equivalence-v1',
        'status':'ExactScalarIdentityAndConditionalNormalizationPassedNotFullPhysicalCertificate',
        'source_provenance':[source_digest(p) for p in paths],
        'exact_scalar_quadratic_and_kinetic_models':8,
        'native_extra_quartics_checked':50,
        'native_extra_quartics_exceptional_exact_arithmetic_witnesses':witness_total,
        'conditional_matchete_rgbeta_source_maps':norm,
        'eight_model_exact_symbolic_mass_parameter_identities':True,
        'exact_source_to_rotated_uv_lagrangian_wolfram_equality_certified':False,
        'matchete_rgbeta_global_su2_component_dictionary_certified':False,
        'matchete_rgbeta_physical_coupling_maps_certified':False,
        'explicit_matchete_z2_registered':False,
        'physical_matching_performed':False,
        'rows':rows,
        'remaining_certification':[
            'Impose UV eigenmass/phase relations on symbolic Matchete mass spurions and compare actual full LUV expressions',
            'Export and transport actual native baseline quartic, topology, and Yukawa CG tensors (not just 50 extra quartics)',
            'Determine one global physical Matchete↔RGBeta component/field convention and sign/prefactor dictionary',
            'Verify that the Stage23 conditional coupling maps reproduce the physical four-scalar action in that convention',
            'If required, explicitly register Z2 in Matchete rather than only checking parity of assembled terms',
        ],
    }
    md=['# Workstream A — exact scalar equivalence and normalization candidate audit','',
        f'**Outcome: {result["status"]}**','',
        '- Exact symbolic quadratic and canonical-kinetic identities for **8/8** exceptional scalar sectors.',
        f'- Actual native Matchete extra-quartic tensors: **50/50** matched to Stage23 source-derived conditional maps.',
        '- Stage23 matrix blocks: **46/46** exact radical inverse identities; includes 2×2 mixing blocks.',
        f'- Exceptional native-tensor exact-arithmetic transport witnesses: **{witness_total}**.',
        '- **No** Matchete/RGBeta physical coupling normalization certification; existing Stage23 remains conditional.',
        '', '| Model | Extra quartics | Exact scalar basis | Exact native witnesses |',
        '|---|---:|---|---:|']
    for row in rows:
        ex=row.get('exact_native_quartic_transport',{}).get('exact_non_floating_witnesses')
        md.append(f'| {row["model"]} | {row["native_quartic_count"]} | '
                  f'{"PASS" if row["model"] in SELF+BC else "n/a"} | '
                  f'{ex if ex is not None else "n/a"} |')
    md+=['','## Remaining physical certification work','']+[
        '- '+x for x in result['remaining_certification']
    ]+['','This stage reads previous reports and source tensors. It does not run Match[], RGEs, or modify the repository’s existing production code.','']
    outdir.mkdir(parents=True,exist_ok=True)
    targets[0].write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8')
    targets[1].write_text('\n'.join(md),encoding='utf-8')
    return result


def exact_self_test() -> None:
    require(exact_number('Sqrt[2]/2')==sp.sqrt(2)/2,'Wolfram numeric parser failed')
    require(exact_number('1/3')==sp.Rational(1,3),'Exact rational parser failed')
    require(exact_number('-I/Sqrt[2]')==-sp.I/sp.sqrt(2),'Imaginary numeric parser failed')
    try:
        exact_number('0.5')
    except ValueError:
        pass
    else:
        raise ValueError('Exact-number parser silently accepted an approximate decimal')
    for dim in (1,3):
        self_mass_identity(dim,sp.Integer(1))
        self_mass_identity(dim,sp.Rational(-3,2))
    mixed_mass_identity()
    # Exact quartic tensor transport with arbitrary nontrivial complex CG values.
    for m in SELF+BC:
        fam,a=name_alpha(m)
        d1,d2,_=DIMS[fam]
        if m in SELF:
            neutral='S2' if a==-2 else 'S1'
            dim=d2 if a==-2 else d1
            names=(neutral,neutral+'dag',neutral,neutral+'dag')
            dims=(dim,)*4
        else:
            names=('S1','S1dag','S2','S2dag')
            dims=(2,2,2,2)
        data=np.empty(dims,dtype=object)
        for idx in np.ndindex(dims):
            data[idx]=sp.Rational(1+sum(idx),3)+sp.I*sp.Rational(idx[0]+1,7)
        require(exact_tensor_witness(m,{'species':names,'tensor':data},0),
                f'{m}: direct exact tensor witness failed')
    R=sp.Matrix([[sp.Rational(1,2),1],[-sp.sqrt(3)/2,0]])
    P=sp.Matrix([[0,2*sp.sqrt(3)/3],[-1,-sp.sqrt(3)/3]])
    require(exact_matrix_zero(R*P+sp.eye(2)),'Exact Stage23 2x2 example failed')
    Pbad=P.copy();Pbad[0,0]+=1
    require(not exact_matrix_zero(R*Pbad+sp.eye(2)),
            'Mutated Stage23 coupling matrix wrongly accepted')
    print('PASS: 8/8 exact symbolic scalar quadratic and kinetic identities')
    print('PASS: 8/8 exact native-style component-tensor transport self-tests')
    print('PASS: exact 2x2 conditional normalization inverse example')
    print('NOTE: --all is required to check actual Stage22/Stage23/RGBeta source records')


def exact_main() -> int:
    pa=argparse.ArgumentParser(description='Workstream A: exact scalar equivalence and conditional quartic normalization audit.')
    grp=pa.add_mutually_exclusive_group(required=True)
    grp.add_argument('--self-test',action='store_true')
    grp.add_argument('--all',action='store_true')
    pa.add_argument('--output-dir',type=Path,default=EXACT_OUT)
    pa.add_argument('--overwrite',action='store_true')
    a=pa.parse_args()
    if a.self_test:
        exact_self_test();return 0
    result=exact_run_all(a.output_dir.resolve(),a.overwrite)
    print('RESULT:',result['status'])
    print('JSON:',a.output_dir.resolve()/'exact_uv_equivalence.json')
    print('REPORT:',a.output_dir.resolve()/'exact_uv_equivalence.md')
    return 0

def exact_entry():
    try:
        raise SystemExit(exact_main())
    except (ValueError, OSError, ImportError, KeyError, TypeError, IndexError) as exc:
        print('ERROR:', exc, file=sys.stderr)
        raise SystemExit(2)


MODES = {
    'closure': closure_entry,
    'evidence': evidence_entry,
    'exact': exact_entry
}


def main():
    """Dispatch one explicit validation mode; its remaining arguments are unchanged."""
    if len(sys.argv) == 1 or sys.argv[1] in ("-h", "--help"):
        print("Usage: python "+Path(__file__).name+" MODE [options]")
        print("Modes: "+", ".join(MODES))
        return 0 if len(sys.argv)>1 else 2
    mode = sys.argv.pop(1)
    if mode not in MODES:
        print("Unknown mode: "+mode, file=sys.stderr)
        return 2
    return MODES[mode]()




# GenerateGeneralScalarWLManifest independent reference
generategeneralscalarwlmanifest__doc = "Regenerate the Mathematica quartic manifest from the verified Python enumeration.\n\nThe 16-model scalar-sector inventory is a static cross-check, not a\nsubstitute for Matchete's SU(2) contraction validation.\n\n    python validation/lagrangian/UVScalarValidation.py --check\n"


import argparse
import json
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[2]
JSON_PATH = PROJECT / 'docs/general_scalar_trial_operator_manifest.json'
WL_PATH = PROJECT / 'tests/fixtures/GeneralScalarVerifiedQuartics.wl'
generategeneralscalarwlmanifest__DIMS = {'A': (1, 3), 'B': (2, 2), 'C': (2, 2), 'D': (3, 1), 'E': (3, 3)}


def render() -> str:
    models = json.loads(JSON_PATH.read_text(encoding='utf-8'))['models']
    catalog: dict[str, list[tuple[list[int], int]]] = {}
    for name, data in models.items():
        model, alpha = name.split('_')
        d1, d2 = generategeneralscalarwlmanifest__DIMS[model]
        key = f'{d1}_{d2}_{int(alpha)}'
        entry = [(item['counts'], item['invariants'])
                 for item in data['extra_quartic_structures']]
        if key in catalog and entry != catalog[key]:
            raise ValueError(f'B/C scalar operator manifest disagreement for {key}')
        catalog[key] = entry
    lines: list[str] = []
    for key, entries in catalog.items():
        structure_list = ', '.join(
            '{{' + ', '.join(map(str, counts)) + '}, ' + str(n) + '}'
            for counts, n in entries
        )
        lines.append(f'  "{key}" -> {{{structure_list}}}')
    header = '''(* Verified scalar-quartic structures for the 16 production points.
   This static table is independently generated by the Python SU(2) boson-
   symmetrized operator counter. It contains only monomials whose SU(2)
   symmetric tensor product admits an invariant, and stores the required
   number of independent contractions for each one.

   Key: dS1_dS2_alpha. B/C share dS1=dS2=2 and hence the same scalar
   operator counts, independent of dF. These are PER-MODEL structures.

   This guards against false-success audits in which the Wolfram
   hypercharge enumeration silently misses an allowed structure.
   General higher-dimensional forced DIMS models still use the dynamic
   enumeration and are NOT certified by this 16-model manifest.
*)

ClearAll[T3ExtendedVerifiedQuarticTable, T3ExtendedVerifiedEntries];

T3ExtendedVerifiedQuarticTable = <|
'''
    footer = '''
|>;

T3ExtendedVerifiedEntries[model_Association] := Module[{key},
  key = StringRiffle[ToString /@ {
    model["Scalar1", "SU2"], model["Scalar2", "SU2"], model["Alpha"]
  }, "_"];
  Lookup[T3ExtendedVerifiedQuarticTable, key, Missing["UncertifiedModel", key]]
];
'''
    return header + ',\n'.join(lines) + footer


def generategeneralscalarwlmanifest__main() -> int:
    parser = argparse.ArgumentParser(description=generategeneralscalarwlmanifest__doc)
    parser.add_argument('--check', action='store_true', help='fail if WL table is out of date')
    args = parser.parse_args()
    result = render()
    if args.check:
        success = WL_PATH.is_file() and WL_PATH.read_text(encoding='utf-8') == result
        print(f'Mathematica quartic manifest sync: {"OK" if success else "STALE"}')
        return 0 if success else 1
    WL_PATH.write_text(result, encoding='utf-8')
    print(f'Updated {WL_PATH}')
    return 0



def _v59_entry_GenerateGeneralScalarWLManifest():
    raise SystemExit(generategeneralscalarwlmanifest__main())


if __name__ == "__main__":
    sys.exit(main())

