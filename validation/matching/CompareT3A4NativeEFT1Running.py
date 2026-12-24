#!/usr/bin/env python3
"""Compare fixed-order and scalar-EFT-evolved A(-4) at the native benchmark."""
from __future__ import annotations


import argparse
import json
from pathlib import Path

import numpy as np

from validation.matching.background.general_batch1_api import decode_native, encode_native, read_json
from validation.matching.conditional.a4_direct_hard_soft import (
    digest_file, evolve_topology, portal_coordinate_map,
)
from Numerical.matching.ScalarMatching import match_scalar_threshold
from validation.rge.T3A4NativeWilsonBridge import formal_tree_master, three_flavour_wbar
from validation.matching.CheckT3A4NativeSMEFTHandoff import ANGLES, MZ_GEV, SPLITTINGS, evolve
from validation.matching.CheckT3A4NativeSMEFTHandoff import run as check_fixed_order_handoff
from validation.matching.CheckT3A4NativeWeinbergNumerics import matrix_comparison, require
from validation.matching.aminus4.RunT3A4DirectHardSoft import A4, B1, _matches_text_digest
from validation.matching.aminus4.RunT3A4WilsonMixing import build_running_context

FIXED_PIECES = ('fermion_finite', 'scalar_eft_log', 'scalar_finite', 'sequential_total')


def relative_difference(value, reference):
    return float(np.linalg.norm(value - reference) / np.linalg.norm(reference))


def matrix_shift(delta, reference):
    return {'delta_GeVinv': encode_native(delta),
            'norm_relative_to_fixed_order': float(np.linalg.norm(delta) / np.linalg.norm(reference))}


def observable_shifts(running, fixed):
    masses = np.array(fixed['masses_eV'])
    running_masses = np.array(running['masses_eV'])
    return {
        'mass_absolute_shift_eV': (running_masses - masses).tolist(),
        'mass_relative_shift_percent': [100 * (new - old) / old if old else None
                                        for new, old in zip(running_masses.tolist(), masses.tolist())],
        'mass_splitting_shift_eV2': {key: running[key] - fixed[key] for key in SPLITTINGS},
        'theta_shift_deg': {key: running['theta_deg'][key] - fixed['theta_deg'][key] for key in ANGLES},
        'sin2_theta_shift': {key: running['sin2_theta'][key] - fixed['sin2_theta'][key] for key in ANGLES},
    }


def tree_bubble_at_running_point(first, running, cg, trajectory, fixed):
    # Change the scalar-threshold inputs while holding LLSS at its tree boundary.
    mu_f, mu_s = fixed['muF_GeV'], fixed['muS_GeV']
    context = trajectory.context(mu_s, mu_f, mu_s)
    wbar, _ = three_flavour_wbar(first)
    scales = fixed['rgbeta_topology_dictionary']['abs_yukawa_reference_over_native']
    tree = formal_tree_master(wbar / np.prod(scales), cg)
    heavy = np.arange(len(context.higgs), context.ns)
    result = match_scalar_threshold(
        full_wilson_ms=tree, full_quartic_ms=context.quartic,
        lepton_indices=np.asarray(context.leptons), higgs_indices=np.asarray(context.higgs),
        heavy_indices=heavy, R_wilson_from_background=np.eye(len(heavy)), mu_s=mu_s,
        scalar_mass2_background=np.diag(np.repeat(running['scalar_squared_masses_at_muS_GeV2'], [2, 6])),
        mode='rge_improved',
    )
    return result['c5_scalar_bubble']


def run(native_path, benchmark_path, a4, batch1, scale=MZ_GEV):
    paths = {
        'batch1_fermion_endpoint': batch1/'fermion_matching_input.json',
        'batch1_scalar_endpoint': batch1/'scalar_matching_input.json',
        'batch1_manifest': batch1/'manifest.json',
        'batch1_trajectory': batch1/'trajectories.npz',
        'tree_seed': a4/'data/eft1_after_F_wilson_seed.json',
        'quartic_seed': a4/'data/eft1_after_F_scalar_quartic_seed.json',
    }
    audit = read_json(benchmark_path)
    for key, path in paths.items():
        expected = audit['source_files'][key]['sha256']
        same = digest_file(path) == expected if key == 'batch1_trajectory' else _matches_text_digest(path, expected)
        require(same, f'Source differs from the benchmark: {key}')
    baseline = check_fixed_order_handoff(native_path, benchmark_path, paths['batch1_scalar_endpoint'], scale)
    require(baseline['passed'], 'Native fixed-order SMEFT handoff differs from the reference')

    native = read_json(native_path)
    fixed = audit['fixed_order_same_point']
    benchmark = fixed['signed_symmetric_coefficients_GeVinv']
    seeds = {key: native['comparisons'][key]['actual_GeVinv'] for key in FIXED_PIECES}
    for key, value in seeds.items():
        require(matrix_comparison(decode_native(value), decode_native(benchmark[key]))['all_entries_agree'],
                f'Native fixed-order coefficient differs from the benchmark: {key}')
    point = {**fixed, 'signed_symmetric_coefficients_GeVinv': {**benchmark, **seeds}}
    first = read_json(paths['batch1_fermion_endpoint'])
    scalar = read_json(paths['batch1_scalar_endpoint'])
    cg, portal_map = portal_coordinate_map(read_json(paths['tree_seed']), read_json(paths['quartic_seed']))
    require(np.isclose(portal_map['lambda_reference_over_lambda_native'],
                       fixed['rgbeta_topology_dictionary']['lambda_reference_over_lambda_native'],
                       rtol=1e-12, atol=0), 'Native portal conversion changed')
    print('Evolving tree LLSS and finite hard LLHH from the common fermion threshold...')
    trajectory = build_running_context(batch1, fixed['muF_GeV'], fixed['muS_GeV'])
    running = evolve_topology(point, cg, trajectory, first, scalar)
    archived = audit['eft1_running_topology']
    c5_running = decode_native(running['C5_muS_GeVinv'])
    c5_fixed = decode_native(seeds['sequential_total'])
    require(matrix_comparison(decode_native(running['strict_fixed_order_C5_muS_GeVinv']),
                              c5_fixed)['all_entries_agree'], 'Frozen EFT1 control disagrees with native C5')
    reproduced = {key: relative_difference(decode_native(running[key]), decode_native(archived[key]))
                  for key in ('C5_muS_GeVinv', 'scalar_EFT_LLHH_muS_GeVinv', 'scalar_finite_muS_GeVinv')}
    require(max(reproduced.values()) < 5e-8, 'Evolved EFT1 disagrees with the archived running case')

    bubble_tree = tree_bubble_at_running_point(first, running, cg, trajectory, fixed)
    bubble_fixed = decode_native(seeds['scalar_finite'])
    bubble_run = decode_native(running['scalar_finite_muS_GeVinv'])
    llhh_fixed = decode_native(seeds['fermion_finite']) + decode_native(seeds['scalar_eft_log'])
    contributions = {
        'LLHH_evolution_beyond_fixed_order': decode_native(running['scalar_EFT_LLHH_muS_GeVinv']) - llhh_fixed,
        'scalar_quartics_and_masses_at_muS': bubble_tree - bubble_fixed,
        'evolved_LLSS_in_scalar_bubble': bubble_run - bubble_tree,
    }
    delta = c5_running - c5_fixed
    closure = float(np.linalg.norm(sum(contributions.values()) - delta) / np.linalg.norm(c5_fixed))
    require(closure < 1e-12, 'Scalar-EFT shift decomposition does not close')

    fixed_low = baseline['native']
    running_low = evolve(c5_running, scalar, scale, 'eft1_running_topology.C5_muS_GeVinv')
    running_low['status'] = 'RunningAminus4TopologyEvolvedInSMEFT'
    return {
        'format': 't3-a4-native-eft1-running-comparison-v1', 'model': 'A_-4', 'passed': True,
        'scope': 'Tree LLSS plus finite hard LLHH with the existing six-term EFT1 evolution and finite joint scalar bubble',
        'comparison': 'Fixed-order native boundary versus EFT1 running and scalar matching with running inputs',
        'sources': {k: {'path': str(p), 'sha256': digest_file(p)} for k, p in
                    {**paths, 'native_numerics': native_path, 'fixed_order_audit': benchmark_path}.items()},
        'muF_GeV': fixed['muF_GeV'], 'muS_GeV': fixed['muS_GeV'], 'mu_low_GeV': scale,
        'eft1_running_topology': running,
        'archived_running_relative_residuals': reproduced,
        'C5_muS_fixed_GeVinv': encode_native(c5_fixed),
        'C5_muS_total_shift': matrix_shift(delta, c5_fixed),
        'C5_muS_shift_components': {k: matrix_shift(v, c5_fixed) for k, v in contributions.items()},
        'C5_muS_shift_closure_relative_to_fixed_order': closure,
        'C5_low_relative_shift': relative_difference(decode_native(running_low['C5_low_GeVinv']),
                                                     decode_native(fixed_low['C5_low_GeVinv'])),
        'fixed_order_at_low_scale': fixed_low, 'eft1_running_at_low_scale': running_low,
        'low_scale_observable_shifts': observable_shifts(running_low, fixed_low),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('native_numerics', type=Path)
    parser.add_argument('--benchmark', required=True, type=Path)
    parser.add_argument('--a4-dir', type=Path, default=A4)
    parser.add_argument('--batch1-dir', type=Path, default=B1)
    parser.add_argument('--scale', type=float, default=MZ_GEV, help='SMEFT endpoint in GeV')
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    try:
        require(not args.output.exists(), f'Output already exists: {args.output}')
        report = run(args.native_numerics, args.benchmark, args.a4_dir, args.batch1_dir, args.scale)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(report, indent=2, allow_nan=False) + '\n'
        with args.output.open('x', encoding='utf-8') as handle:
            handle.write(payload)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError) as exc:
        parser.exit(2, f'BLOCKED: {exc}\n')
    print('A(-4) scalar EFT running comparison: PASSED')
    print(f'C5 shift at muS: {100*report["C5_muS_total_shift"]["norm_relative_to_fixed_order"]:.4f}%')
    print(f'C5 shift at {args.scale:g} GeV: {100*report["C5_low_relative_shift"]:.4f}%')
    low = report['eft1_running_at_low_scale']
    print('Masses [eV]:', ', '.join(f'{m:.9g}' for m in low['masses_eV']))
    print('Angles (12, 13, 23) [deg]:', ', '.join(f'{v:.9g}' for v in low['theta_deg'].values()))
    print('Report:', args.output)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
