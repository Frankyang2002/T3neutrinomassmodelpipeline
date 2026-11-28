#!/usr/bin/env python3
"""Preview or move reviewed T3 output batches while preserving their paths."""
from __future__ import annotations

import argparse
import csv
import json
from math import isclose
from pathlib import Path
import stat

ROOT = Path(__file__).resolve().parents[1]
A4_ROOT = Path('output/parallel_t3/full_general_final_one_batch')
ABLATION_ROOT = Path('output/studies/general_scalar_extended/general_sequential_rge_ablation')
YUKAWA_ROOT = ABLATION_ROOT.parent / 'optimal_yukawa_thesis_refresh'
A4_RUNS = (
    'thesis_a4_definecg_scalartrace_v8',
    'thesis_a4_hermitian_source_probe_v6',
    'thesis_a4_hermiticity_diagnosis_v4',
    'thesis_a4_match_return_triage_v7',
    'thesis_a4_source_reconstruction_v5',
    'thesis_a4_tracescan_repair_v9',
)
ABLATION_COUNTS = {'general_seq_01': 0, 'general_seq_02': 0, 'general_seq_03': 15}
YUKAWA_RUNS = (
    'optimised_yukawa_zero_conj_all16_v1',
    'optimal_yukawa_thesis_heatmaps_v1',
    'llss_off_optimised_both_v1',
)
YUKAWA_RETAINED = ('optimal_yukawa_thesis_heatmaps_3stage_v1', 'llss_off_optimised_both_v2')
T3_MODELS = {
    'A_-4', 'A_-2', 'A_+0', 'B_-3', 'B_-1', 'B_+1', 'C_-3', 'C_-1',
    'C_+1', 'D_-2', 'D_+0', 'D_+2', 'E_-4', 'E_-2', 'E_+0', 'E_+2',
}
YUKAWA_DONORS = {'A_-4', 'D_-2'}
YUKAWA_CASES = {f'{mask:04b}' for mask in range(16)}
LLSS_ROOT = Path('output/parallel_t3')
LLSS_REPORTS = {
    'eft1_llss_A4_CM': (('', 'eft1_llss_A4_thesis_report', 'A_-4'),),
    'eft1_llss_A4_default': (('', 'eft1_llss_A4_thesis_report', 'A_-4'),),
    'eft1_llss_Dm2_CM': (('', 'eft1_llss_Dm2_thesis_report', 'D_-2'),),
    'eft1_llss_both_donors_v1': (('A_m4', 'eft1_llss_both_donors_end/A_m4', 'A_-4'),),
    'eft1_llss_thesis_consistent_v1': (
        ('A_m4', 'eft1_llss_thesis_consistent_v2/A_m4', 'A_-4'),
        ('D_m2', 'eft1_llss_thesis_consistent_v2/D_m2', 'D_-2'),
    ),
}
BATCHES = {
    'a4-diagnostics': tuple(A4_ROOT/name/'A_-4' for name in A4_RUNS),
    'sequential-ablation': tuple(ABLATION_ROOT/name for name in ABLATION_COUNTS),
    'optimised-yukawa': tuple(YUKAWA_ROOT/name for name in YUKAWA_RUNS),
    'llss-report-editions': tuple(LLSS_ROOT/name for name in LLSS_REPORTS),
}


def directory_exists(path: Path) -> bool:
    if path.resolve() != path:
        raise ValueError(f'Linked path: {path}')
    if not path.exists():
        return False
    if not path.is_dir():
        raise ValueError(f'Expected a directory: {path}')
    return True


def inventory(path: Path) -> tuple[int, int]:
    count = size = 0
    for entry in path.rglob('*'):
        info = entry.lstat()
        if getattr(info, 'st_file_attributes', 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
            raise ValueError(f'Linked entry: {entry}')
        if stat.S_ISREG(info.st_mode):
            count += 1
            size += info.st_size
        elif not stat.S_ISDIR(info.st_mode):
            raise ValueError(f'Expected a regular file or directory: {entry}')
    return count, size


def read_report(path: Path) -> dict:
    with path.open(encoding='utf-8-sig') as handle:
        result = json.load(handle)
    if not isinstance(result, dict):
        raise ValueError(f'Expected a JSON object: {path}')
    return result


def check_ablation(path: Path, computed: int) -> None:
    report = read_report(path/'summary.json')
    models = report.get('requested_models', [])
    rows = report.get('model_rows', [])
    if (report.get('format') != 't3-full-general-16_U_E_W_S_ablation-v1'
            or not isinstance(models, list) or len(models) != 16 or len(set(models)) != 16
            or not isinstance(rows, list) or len(rows) != 16 or not all(isinstance(x, dict) for x in rows)
            or {x['model'] for x in rows} != set(models)
            or report.get('computed') != computed
            or sum(x.get('status') == 'Computed' for x in rows) != computed):
        raise ValueError(f'Expected {computed}/16 computed models: {path}')


def check_yukawa_manifest(path: Path, policy: str) -> None:
    manifest = read_report(path/'manifest.json')
    if (manifest.get('format') != 't3-optimised-coupled-eft1-thesis-refresh-v1'
            or manifest.get('extra_yukawas') != policy
            or manifest.get('full_cases') is not True
            or set(manifest.get('references', [])) != YUKAWA_DONORS
            or set(manifest.get('models', [])) != T3_MODELS):
        raise ValueError(f'Expected the optimised Yukawa manifest with policy {policy}: {path}')


def check_complete_yukawa(path: Path, policy: str) -> None:
    check_yukawa_manifest(path, policy)
    results = read_report(path/'results.json')
    if (results.keys() != YUKAWA_DONORS
            or any(models.keys() != T3_MODELS for models in results.values())
            or any(item.get('status') != 'Computed' or item.get('cases', {}).keys() != YUKAWA_CASES
                   for models in results.values() for item in models.values())):
        raise ValueError(f'Expected 16 cases for all 16 models and both donors: {path}')


def check_yukawa_candidate(path: Path) -> None:
    if path.name == 'optimised_yukawa_zero_conj_all16_v1':
        check_complete_yukawa(path, 'zero_and_uv_rhs_frozen')
        return
    check_yukawa_manifest(path, 'target-model-saved')
    if path.name == 'optimal_yukawa_thesis_heatmaps_v1':
        if set(path.iterdir()) != {path/'manifest.json'}:
            raise ValueError(f'Expected a manifest-only heatmap attempt: {path}')
        return
    results = read_report(path/'results.json')
    if (results.keys() != YUKAWA_DONORS or results['A_-4']
            or len(results['D_-2']) != 7
            or any(item.get('status') != 'Blocked' for item in results['D_-2'].values())):
        raise ValueError(f'Expected seven blocked D(-2) attempts and no A(-4) attempts: {path}')


def read_llss_rows(path: Path, donor: str) -> dict:
    with path.open(newline='', encoding='utf-8-sig') as handle:
        rows = list(csv.DictReader(handle))
    if (len(rows) != len(T3_MODELS) or {row.get('model') for row in rows} != T3_MODELS
            or any(row.get('status') != 'VALID_EXPLORATORY' or row.get('reference') != donor
                   for row in rows)):
        raise ValueError(f'Expected 16 valid rows for {donor}: {path}')
    return {row['model']: row for row in rows}


def check_llss_report(path: Path, *, compare_retained: bool) -> None:
    if path.name == 'eft1_llss_both_donors_v1':
        donor_dir = path/'D_m2'
        if set(donor_dir.iterdir()) != {donor_dir/'provenance.json'}:
            raise ValueError(f'Expected a provenance-only D(-2) run: {donor_dir}')
    filename = ('thesis_consistent_three_way.csv' if path.name == 'eft1_llss_thesis_consistent_v1'
                else 'all16_three_way.csv')
    for subdir, replacement, donor in LLSS_REPORTS[path.name]:
        saved = path/subdir/filename
        old_rows = read_llss_rows(saved, donor)
        if not compare_retained:
            continue
        retained = ROOT/LLSS_ROOT/replacement/filename
        new_rows = read_llss_rows(retained, donor)
        for model, old in old_rows.items():
            new = new_rows[model]
            if old.keys() != new.keys():
                raise ValueError(f'Columns differ for {model}: {saved} and {retained}')
            for column, value in old.items():
                if value == new[column]:
                    continue
                if (path.name == 'eft1_llss_Dm2_CM'
                        and column.endswith('_pct_LLSS_effect_vs_W_FROZEN')
                        and isclose(float(value), float(new[column]), rel_tol=1e-14, abs_tol=1e-14)):
                    continue
                raise ValueError(f'{model}/{column} differs: {saved} and {retained}')


def check_run(batch: str, path: Path, *, compare_retained: bool) -> tuple[int, int]:
    count, size = inventory(path)
    if batch == 'a4-diagnostics':
        result = read_report(path/'native_two_threshold_status.json')
        if result.get('model') != 'A_-4' or result.get('status') != 'Blocked_NativeStage':
            raise ValueError(f'Expected a blocked A(-4) diagnostic run: {path}')
    elif batch == 'sequential-ablation':
        check_ablation(path, ABLATION_COUNTS[path.name])
    elif batch == 'optimised-yukawa':
        check_yukawa_candidate(path)
    else:
        check_llss_report(path, compare_retained=compare_retained)
    return count, size


def run(batch: str, mode: str, archive: Path, apply: bool) -> None:
    if archive.is_relative_to(ROOT):
        raise ValueError('Choose an archive directory outside the repo')
    if batch == 'sequential-ablation' and mode == 'archive':
        retained = ROOT/ABLATION_ROOT/'general_seq_05'
        if not directory_exists(retained) or not (retained/'all16_cases.csv').is_file():
            raise ValueError(f'Missing retained ablation: {retained}')
        check_ablation(retained, 16)
    if batch == 'optimised-yukawa' and mode == 'archive':
        for name in YUKAWA_RETAINED:
            retained = ROOT/YUKAWA_ROOT/name
            if not directory_exists(retained):
                raise ValueError(f'Missing retained optimised Yukawa run: {retained}')
            check_complete_yukawa(retained, 'target-model-saved')
        comparison = ROOT/YUKAWA_ROOT/'llss_off_comparison_both_v2'/'all16_both_benchmarks.csv'
        if not comparison.is_file():
            raise ValueError(f'Missing retained LLSS-off comparison: {comparison}')
    print(f'Archive: {archive}')
    moves = []
    total_files = total_bytes = 0
    compare_retained = mode == 'archive'
    for relative in BATCHES[batch]:
        project_dir = ROOT/relative
        archived_dir = archive/relative
        source, dest = ((project_dir, archived_dir) if mode == 'archive' else
                        (archived_dir, project_dir))
        source_exists = directory_exists(source)
        dest_exists = directory_exists(dest)
        if source_exists and dest_exists:
            raise ValueError(f'Both copies exist for {relative}. Choose which copy to retain before retrying.')
        if not source_exists:
            if dest_exists:
                check_run(batch, dest, compare_retained=compare_retained)
            print(f'  {"Already at destination" if dest_exists else "Missing"}  {relative}')
            continue
        count, size = check_run(batch, source, compare_retained=compare_retained)
        moves.append((source, dest))
        total_files += count
        total_bytes += size
        print(f'  {mode.capitalize()}  {relative}  ({count} files, {size:,} bytes)')

    print(f'Total: {len(moves)} runs, {total_files} files, {total_bytes:,} bytes')
    if not apply:
        print('Preview. Pass --apply to move the listed directories.')
        return
    for source, dest in moves:
        if directory_exists(dest):
            raise FileExistsError(f'Destination already exists: {dest}')
        dest.parent.mkdir(parents=True, exist_ok=True)
        # Rename on the same volume. Retries detect previously moved runs.
        source.rename(dest)
        print(f'Moved {dest}')
    print(f'{mode.capitalize()} complete.')


def main(default_batch: str | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    if default_batch is None:
        parser.add_argument('batch', choices=BATCHES)
    parser.add_argument('mode', choices=('archive', 'restore'))
    parser.add_argument('--archive-dir', type=Path,
                        help='Archive directory on the same volume (default: a batch-specific sibling of the repo)')
    parser.add_argument('--apply', action='store_true', help='Move directories after validating the full list')
    args = parser.parse_args()
    batch = default_batch or args.batch
    archive = args.archive_dir or ROOT.with_name(ROOT.name + '_' + batch.replace('-', '_') + '_archive')
    try:
        run(batch, args.mode, archive.resolve(), args.apply)
    except (OSError, ValueError, TypeError, KeyError, AttributeError) as exc:
        parser.exit(2, f'BLOCKED: {exc}\n')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
