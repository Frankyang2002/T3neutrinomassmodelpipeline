#!/usr/bin/env python3
"""Run the verified A(-4) matching and running benchmark in one directory."""
from __future__ import annotations


import argparse
from datetime import datetime
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
OUTPUT_ROOT = ROOT/'output/parallel_t3/a4_verified_benchmark'
A4 = ROOT/'output/parallel_t3/full_general_final_one_batch/thesis_a4_fresh_f_v3/A_-4'
B1 = ROOT/'output/parallel_t3/full_general_batch1/thesis_full_general_batch1_v1/A_-4'
UV_CG = ROOT/'output/parallel_t3/a4_live_native/uv_cg_registry.json'
MATCH_SCRIPT = ROOT/'research/matching/native/RunT3A4NativeWeinbergMatch.wl'


def read_report(path):
    with path.open(encoding='utf-8-sig') as handle:
        report = json.load(handle)
    if not isinstance(report, dict) or report.get('model') != 'A_-4':
        raise ValueError(f'Expected an A(-4) report: {path}')
    return report


def run_stage(label, command, env):
    print(f'\n{label}', flush=True)
    result = subprocess.run(list(map(str, command)), cwd=ROOT, env=env, check=False)
    if result.returncode:
        raise RuntimeError(f'{label} failed with exit status {result.returncode}')


def run(args):
    if not math.isfinite(args.scale) or args.scale <= 0:
        raise ValueError('The SMEFT endpoint must be positive and finite')
    # Resolve caller paths before starting child processes from the repo root.
    a4, batch1 = args.a4_dir.resolve(), args.batch1_dir.resolve()
    scalar_endpoint = read_report(batch1/'scalar_matching_input.json')
    if args.scale > scalar_endpoint['scale_GeV']:
        raise ValueError('The SMEFT endpoint must be at or below the joint scalar threshold')
    native_input = args.native_report.resolve() if args.native_report else None
    benchmark_input = args.benchmark.resolve() if args.benchmark else None
    if native_input is None:
        wolfram = shutil.which(args.wolframscript)
        if wolfram is None:
            raise ValueError(f'Could not find {args.wolframscript}. Install wolframscript or pass --native-report.')
        wolfram = Path(wolfram).resolve()
    else:
        require_native(read_report(native_input))
    if benchmark_input:
        require_reference(read_report(benchmark_input))
    elif not args.uv_cg_registry.is_file():
        raise FileNotFoundError(f'Missing A(-4) UV CG registry: {args.uv_cg_registry}')

    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    artifacts = {
        'native_match': out/'native_match.json',
        'benchmark': out/'A4_direct_hard_soft_formal_audit.json',
        'numerics': out/'numerics.json',
        'fixed_order_smeft': out/'fixed_order_smeft.json',
        'eft1_running': out/'eft1_running.json',
    }
    env = os.environ.copy()
    for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS'):
        env.setdefault(key, '1')
    python = [sys.executable, '-X', 'utf8', '-m']

    if native_input:
        shutil.copyfile(native_input, artifacts['native_match'])
        print('Reusing verified native matching report', flush=True)
    else:
        match_env = {**env, 'T3_EXPERIMENTAL_FLAVOR_MASSES': '1',
                     'T3_EXPERIMENTAL_GENERAL_FERMIONS': '0',
                     'T3_EXPERIMENTAL_GENERAL_QUARTICS': '0',
                     'T3_EXPERIMENTAL_GENERAL_QUADRATICS': '0'}
        run_stage('Native matching, all fermions then both scalars',
                  [wolfram, '-file', MATCH_SCRIPT, artifacts['native_match']], match_env)
    native = read_report(artifacts['native_match'])
    require_native(native)

    if benchmark_input:
        shutil.copyfile(benchmark_input, artifacts['benchmark'])
        print('Reusing signed fixed-order and running benchmark', flush=True)
    else:
        run_stage('Build the signed fixed-order and running reference',
                  [*python, 'research.matching.aminus4.RunT3A4DirectHardSoft', '--a4-dir', a4,
                   '--batch1-a4-dir', batch1, '--uv-cg-registry', args.uv_cg_registry.resolve(),
                   '--eft1-running', '--output-dir', out], env)
    require_reference(read_report(artifacts['benchmark']))

    reference_args = ['--benchmark', artifacts['benchmark']]
    run_stage('Compare the native C5 matrix with the fixed-order reference',
              [*python, 'validation.matching.CheckT3A4NativeWeinbergNumerics', artifacts['native_match'],
               *reference_args, '--fermion-endpoint', batch1/'fermion_matching_input.json',
               '--output', artifacts['numerics']], env)
    run_stage('Check the fixed-order SMEFT handoff',
              [*python, 'validation.matching.CheckT3A4NativeSMEFTHandoff', artifacts['numerics'],
               *reference_args, '--scalar-endpoint', batch1/'scalar_matching_input.json',
               '--scale', args.scale, '--output', artifacts['fixed_order_smeft']], env)
    run_stage('Compare scalar-EFT running at the same benchmark',
              [*python, 'validation.matching.CompareT3A4NativeEFT1Running', artifacts['numerics'],
               *reference_args, '--a4-dir', a4, '--batch1-dir', batch1, '--scale', args.scale,
               '--output', artifacts['eft1_running']], env)

    numerics, fixed, running = (read_report(artifacts[k]) for k in
                                ('numerics', 'fixed_order_smeft', 'eft1_running'))
    if any(report.get('passed') is not True for report in (numerics, fixed, running)):
        raise ValueError('Expected passed reports from all numerical stages')
    summary = {
        'format': 't3-a4-verified-benchmark-v1',
        'model': 'A_-4',
        'passed': True,
        'scope': 'Leading-power native matching, fixed-order SMEFT and six-term scalar-EFT running comparison',
        'threshold_groups': native['threshold_groups'],
        'muF_GeV': running['muF_GeV'],
        'muS_GeV': running['muS_GeV'],
        'mu_low_GeV': running['mu_low_GeV'],
        'reused_inputs': {k: str(path) for k, path in
                          (('native_match', native_input), ('benchmark', benchmark_input)) if path},
        'native_C5_fixed_order_relative_residual':
            numerics['comparisons']['sequential_total']['relative_frobenius_difference'],
        'fixed_order_smeft_C5_low_relative_residual':
            fixed['comparisons']['C5_low']['relative_frobenius_difference'],
        'eft1_running_C5_low_relative_shift': running['C5_low_relative_shift'],
        'fixed_order_masses_eV': fixed['native']['masses_eV'],
        'eft1_running_masses_eV': running['eft1_running_at_low_scale']['masses_eV'],
        'fixed_order_theta_deg': fixed['native']['theta_deg'],
        'eft1_running_theta_deg': running['eft1_running_at_low_scale']['theta_deg'],
        'reports': {k: {'file': p.name, 'sha256': sha256(p.read_bytes()).hexdigest()}
                    for k, p in artifacts.items()},
    }
    dest = out/'summary.json'
    temporary = dest.with_suffix('.json.partial')
    temporary.write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    temporary.replace(dest)
    return dest


def require_native(report):
    if (report.get('format') != 't3-a4-native-weinberg-match-v1'
            or report.get('passed') is not True
            or report.get('indexed_diagonal_fermion_masses') is not True):
        raise ValueError('Expected a passed native Matchete report with indexed fermion masses')


def require_reference(report):
    if 'fixed_order_same_point' not in report or 'eft1_running_topology' not in report:
        raise ValueError('The benchmark must include signed fixed-order and running EFT1 results')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path,
                        default=OUTPUT_ROOT/datetime.now().strftime('%Y%m%d_%H%M%S'),
                        help='New run directory (default: timestamped under output/parallel_t3/a4_verified_benchmark)')
    parser.add_argument('--benchmark', type=Path, help='Reuse an existing signed fixed-order and running audit')
    parser.add_argument('--native-report', type=Path, help='Reuse an indexed native Matchete matching report')
    parser.add_argument('--wolframscript', default='wolframscript', help='Executable name or path on the local machine')
    parser.add_argument('--uv-cg-registry', type=Path, default=UV_CG,
                        help='Native A(-4) UV CG registry used when rebuilding the benchmark')
    parser.add_argument('--a4-dir', type=Path, default=A4, help='Archived A(-4) matching inputs')
    parser.add_argument('--batch1-dir', type=Path, default=B1, help='Archived A(-4) RG trajectory and endpoints')
    parser.add_argument('--scale', type=float, default=91.1876, help='Final SMEFT scale in GeV')
    args = parser.parse_args()
    try:
        dest = run(args)
    except (OSError, ValueError, TypeError, KeyError, RuntimeError) as exc:
        parser.exit(2, f'BLOCKED: {exc}\n')
    print(f'\nA(-4) verified benchmark: PASSED\nSummary: {dest}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
