#!/usr/bin/env python3
"""Evolve the verified native A(-4) C5 and the fixed-order reference in SMEFT."""
from __future__ import annotations


import argparse
import json
from pathlib import Path

import numpy as np

from validation.diagnostics.RunningDiagnostics import mixing_angles_from_pmns_abs
from validation.matching.background.general_batch1_api import decode_native, read_json
from validation.matching.conditional.a4_direct_hard_soft import digest_file
from validation.matching.CheckT3A4NativeWeinbergNumerics import (
    ATOL_FRACTION,
    RTOL,
    matrix_comparison,
    require,
)
from validation.matching.aminus4.RunT3A4DirectHardSoft import B1, _matches_text_digest, _run_smeft

MZ_GEV = 91.1876
NATIVE_BOUNDARY = 'comparisons.sequential_total.actual_GeVinv'
BENCHMARK_BOUNDARY = 'fixed_order_same_point.signed_symmetric_coefficients_GeVinv.sequential_total'
SPLITTINGS = ('delta_m21_sq_eV2', 'delta_m31_sq_eV2', 'delta_m32_sq_eV2')
ANGLES = ('12', '13', '23')


def evolve(c5, endpoint, scale, boundary):
    result = _run_smeft(c5, endpoint, scale, boundary=boundary,
                       status='FixedOrderAminus4BoundaryEvolvedInSMEFT')
    sin2 = mixing_angles_from_pmns_abs(result['PMNS_abs'])
    require(all(0 <= s <= 1 for s in sin2), 'Invalid PMNS mixing parameters')
    result['sin2_theta'] = dict(zip(ANGLES, sin2))
    result['theta_deg'] = dict(zip(ANGLES, np.degrees(np.arcsin(np.sqrt(sin2))).tolist()))
    return result


def observable_comparison(actual, reference):
    actual = np.asarray(actual, dtype=float)
    reference = np.asarray(reference, dtype=float)
    require(actual.shape == reference.shape
            and np.isfinite(actual).all() and np.isfinite(reference).all(),
            'Observable comparison needs matching finite arrays')
    error = np.abs(actual - reference)
    tolerance = RTOL * np.abs(reference) + ATOL_FRACTION * np.max(np.abs(reference))
    return {'all_entries_agree': bool(np.all(error <= tolerance)),
            'entries_agree': int(np.count_nonzero(error <= tolerance)),
            'entries': int(error.size), 'max_absolute_difference': float(error.max()),
            'absolute_difference': error.tolist()}


def run(native_path, benchmark_path, endpoint_path, scale=MZ_GEV):
    native, audit, endpoint = (read_json(p) for p in (native_path, benchmark_path, endpoint_path))
    require(native.get('format') == 't3-a4-native-weinberg-numerics-v1'
            and native.get('passed') is True
            and native['comparisons']['sequential_total']['all_entries_agree'] is True,
            'Expected a passed native A(-4) numerical comparison')
    require(native['model'] == audit['model'] == endpoint['model'] == 'A_-4'
            and endpoint['no_heavy_fermions_active'] is True
            and endpoint['both_heavy_scalar_multiplets_to_integrate_out_together'] is True,
            'Expected the A(-4) joint scalar endpoint')
    require(_matches_text_digest(benchmark_path, native['sources']['fixed_order_audit']['sha256']),
            'Fixed-order audit differs from the one used by the native comparison')
    require(_matches_text_digest(endpoint_path, audit['source_files']['batch1_scalar_endpoint']['sha256']),
            'Scalar endpoint differs from the one used by the fixed-order audit')
    fixed = audit['fixed_order_same_point']
    require(native['operator'] == fixed['operator'] and native['muS_GeV'] == fixed['muS_GeV']
            == endpoint['scale_GeV'] and 0 < scale <= endpoint['scale_GeV'],
            'Inconsistent C5 convention or SMEFT scales')

    c_native = decode_native(native['comparisons']['sequential_total']['actual_GeVinv'])
    c_ref = decode_native(fixed['signed_symmetric_coefficients_GeVinv']['sequential_total'])
    at_threshold = matrix_comparison(c_native, c_ref)
    native_low = evolve(c_native, endpoint, scale, NATIVE_BOUNDARY)
    ref_low = evolve(c_ref, endpoint, scale, BENCHMARK_BOUNDARY)
    comparisons = {
        'C5_muS': at_threshold,
        'C5_low': matrix_comparison(decode_native(native_low['C5_low_GeVinv']),
                                    decode_native(ref_low['C5_low_GeVinv'])),
        'masses_eV': observable_comparison(native_low['masses_eV'], ref_low['masses_eV']),
        'mass_splittings_eV2': observable_comparison([native_low[k] for k in SPLITTINGS],
                                                    [ref_low[k] for k in SPLITTINGS]),
        'PMNS_abs': observable_comparison(native_low['PMNS_abs'], ref_low['PMNS_abs']),
    }
    for key in ('sin2_theta', 'theta_deg'):
        comparisons[key] = observable_comparison([native_low[key][k] for k in ANGLES],
                                                 [ref_low[key][k] for k in ANGLES])
    ordering_agrees = native_low['ordering'] == ref_low['ordering']
    return {
        'format': 't3-a4-native-smeft-handoff-v1', 'model': 'A_-4',
        'passed': ordering_agrees and all(x['all_entries_agree'] for x in comparisons.values()),
        'scope': 'Leading-power fixed-order C5 at muS with one-loop SMEFT evolution below muS',
        'comparison_relative_tolerance': RTOL, 'comparison_absolute_tolerance_fraction': ATOL_FRACTION,
        'observable_order': {'mass_splittings_eV2': list(SPLITTINGS), 'angles': list(ANGLES)},
        'sources': {key: {'path': str(p), 'sha256': digest_file(p)} for key, p in
                    zip(('native_numerics', 'fixed_order_audit', 'scalar_endpoint'),
                        (native_path, benchmark_path, endpoint_path))},
        'native': native_low, 'fixed_order_reference': ref_low,
        'ordering_agrees': ordering_agrees, 'comparisons': comparisons,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('native_numerics', type=Path)
    parser.add_argument('--benchmark', required=True, type=Path)
    parser.add_argument('--scalar-endpoint', type=Path, default=B1/'scalar_matching_input.json')
    parser.add_argument('--scale', default=MZ_GEV, type=float, help='SMEFT endpoint in GeV')
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    try:
        report = run(args.native_numerics, args.benchmark, args.scalar_endpoint, args.scale)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(report, indent=2, allow_nan=False) + '\n'
        with args.output.open('x', encoding='utf-8') as handle:
            handle.write(payload)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError) as exc:
        parser.exit(2, f'BLOCKED: {exc}\n')

    native = report['native']
    checks = report['comparisons']
    print(f'A(-4) native SMEFT handoff at {native["mu_low_GeV"]:g} GeV: '
          f'{"PASSED" if report["passed"] else "FAILED"}')
    print(f'C5 low-scale relative residual: {checks["C5_low"]["relative_frobenius_difference"]:.3e}')
    print(f'Ordering: {native["ordering"]}')
    print('Masses [eV]:', ', '.join(f'{m:.9g}' for m in native['masses_eV']))
    print('Angles (12, 13, 23) [deg]:', ', '.join(f'{v:.9g}' for v in native['theta_deg'].values()))
    print('Report:', args.output)
    return 0 if report['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
