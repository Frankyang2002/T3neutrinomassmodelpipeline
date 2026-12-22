#!/usr/bin/env python3
"""Preview or move reviewed T3 output batches while preserving their paths."""
from __future__ import annotations


import argparse
import csv
from hashlib import sha256
import json
from math import isclose
from pathlib import Path, PureWindowsPath
import stat
from tempfile import NamedTemporaryFile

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
ZEE_ROOT = Path('Reports/output/thesis_general_5_3')
ZEE_OVALS = ZEE_ROOT/'zee_ovals_all16_dualview_v5'
ZEE_SPLIT = ZEE_ROOT/'zee_solar_atmospheric_split_short_legends_both_v4'
ZEE_SOURCE = ABLATION_ROOT.parent/'zee_style_general_sensitivity/zee_general_all16_merged_v1'
ZEE_INPUTS = (ZEE_SOURCE/'points.csv', ZEE_SOURCE/'summary.json',
              Path('configs/nufit_6_1_ic24_no.json'))
LLSS_REPLOT_BATCH = 'llss-report-replots'
LLSS_REPLOT = LLSS_ROOT/'eft1_llss_final_figures4'
LLSS_REPLOT_SOURCE = LLSS_ROOT/'eft1_llss_both_donors_end'
CORRECTED_ROOT = Path('Reports/output/thesis_qualitative')
CORRECTED_RUN = 'corrected_llss16_v4'
CORRECTED_REPORTS = {
    'corrected_all16_column_sigma': ('column_sigma_values.csv', {
        'full_value': 'full_value',
        'stage_off_value': 'off_value',
        'raw_shift_full_minus_off': 'raw_full_minus_off',
        'column_mean': 'column_mean_raw',
        'column_sample_std': 'column_sample_std_raw',
        'within_column_z': 'column_z_score',
    }),
    'corrected_all16_two_heatmaps': ('heatmap_values.csv', {
        'full_value': 'full_value',
        'stage_off_value': 'off_value',
        'change': 'normal_display_value',
    }),
}
SYMBOLIC_HISTORY_BATCH = 'symbolic-history'
SYMBOLIC_ROOT = ABLATION_ROOT.parent/'complete_scalar_symbolic'
SYMBOLIC_CANONICAL = SYMBOLIC_ROOT/'full16_general_v1'
SYMBOLIC_TAGS = {model.replace('-', 'm').replace('+', 'p'): model for model in T3_MODELS}
MIXED_HARD_ROOT = Path('output/general_sequential_pilot/mixed_scalar_hard_batch6')
DUPLICATE_BATCH = 'duplicate-outputs'
FERMION_SCAN_ROOT = Path('output/studies/thesis_qualitative/fermion_threshold')
GENERAL_REPORT_ROOT = ABLATION_ROOT.parent/'reports'
DUPLICATE_OUTPUTS = {
    FERMION_SCAN_ROOT/'all16_newhead_v1': FERMION_SCAN_ROOT/'all16_repaired_01',
    Path('output/audits/batch3b_quartic_fixed_20261111_233737'):
        Path('output/audits/batch3b_quartic_fixed_20261111_234059'),
    GENERAL_REPORT_ROOT/'llss_original_split_final': GENERAL_REPORT_ROOT/'llss_original_split_final3',
    GENERAL_REPORT_ROOT/'llss_original_split_final copy': GENERAL_REPORT_ROOT/'llss_original_split_final3',
    GENERAL_REPORT_ROOT/'llss_original_smoke_A4_sourcefix_v2/raw/a4':
        GENERAL_REPORT_ROOT/'llss_original_all16_sourcefix_v4/raw/a4',
}
CHECKSUM_BATCHES = {LLSS_REPLOT_BATCH, SYMBOLIC_HISTORY_BATCH, DUPLICATE_BATCH}
BATCHES = {
    'a4-diagnostics': tuple(A4_ROOT/name/'A_-4' for name in A4_RUNS),
    'sequential-ablation': tuple(ABLATION_ROOT/name for name in ABLATION_COUNTS),
    'optimised-yukawa': tuple(YUKAWA_ROOT/name for name in YUKAWA_RUNS),
    'llss-report-editions': tuple(LLSS_ROOT/name for name in LLSS_REPORTS),
    'zee-sensitivity-figures': (ZEE_OVALS/'models', ZEE_SPLIT),
    LLSS_REPLOT_BATCH: (LLSS_REPLOT, *(CORRECTED_ROOT/name/CORRECTED_RUN for name in CORRECTED_REPORTS)),
    SYMBOLIC_HISTORY_BATCH: (
        *(SYMBOLIC_CANONICAL/f'{tag}.superseded_001' for tag in sorted(SYMBOLIC_TAGS)),
        SYMBOLIC_CANONICAL/'E_p0.superseded_002',
        SYMBOLIC_CANONICAL/'E_p0.superseded_003',
        SYMBOLIC_ROOT/'a_m2_full_general_v1/A_m2.superseded_001',
        SYMBOLIC_ROOT/'a_m2_full_general_v1/A_m2.superseded_003',
        *(MIXED_HARD_ROOT/f'mixed_hard_{number:02d}' for number in (3, 4, 5)),
    ),
    DUPLICATE_BATCH: tuple(DUPLICATE_OUTPUTS),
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


def check_llss_table(saved: Path, donor: str, retained: Path | None, *, allow_rounding: bool) -> None:
    old_rows = read_llss_rows(saved, donor)
    if retained is None:
        return
    new_rows = read_llss_rows(retained, donor)
    for model, old in old_rows.items():
        new = new_rows[model]
        if old.keys() != new.keys():
            raise ValueError(f'Columns differ for {model}: {saved} and {retained}')
        for column, value in old.items():
            if value == new[column]:
                continue
            if (allow_rounding and column.endswith('_pct_LLSS_effect_vs_W_FROZEN')
                    and isclose(float(value), float(new[column]), rel_tol=1e-14, abs_tol=1e-14)):
                continue
            raise ValueError(f'{model}/{column} differs: {saved} and {retained}')


def check_llss_report(path: Path, *, compare_retained: bool) -> None:
    if path.name == 'eft1_llss_both_donors_v1':
        donor_dir = path/'D_m2'
        if set(donor_dir.iterdir()) != {donor_dir/'provenance.json'}:
            raise ValueError(f'Expected a provenance-only D(-2) run: {donor_dir}')
    filename = ('thesis_consistent_three_way.csv' if path.name == 'eft1_llss_thesis_consistent_v1'
                else 'all16_three_way.csv')
    for subdir, replacement, donor in LLSS_REPORTS[path.name]:
        saved = path/subdir/filename
        retained = ROOT/LLSS_ROOT/replacement/filename if compare_retained else None
        check_llss_table(saved, donor, retained, allow_rounding=path.name == 'eft1_llss_Dm2_CM')


def read_corrected_rows(path: Path, case_column: str) -> dict:
    with path.open(newline='', encoding='utf-8-sig') as handle:
        rows = list(csv.DictReader(handle))
    by_case = {(row['model'], row[case_column], row['observable']): row for row in rows}
    if len(rows) != 240 or len(by_case) != 240 or {key[0] for key in by_case} != T3_MODELS:
        raise ValueError(f'Expected 240 unique all-16 heatmap rows: {path}')
    return by_case


def check_report_replot(path: Path, *, compare_retained: bool) -> None:
    if path.name == LLSS_REPLOT.name:
        summary = read_report(path/'both_donors_summary.json')
        if summary.get('physics_recomputed') is not False:
            raise ValueError(f'Expected a saved-data replot: {path}')
        for tag, donor in (('A_m4', 'A_-4'), ('D_m2', 'D_-2')):
            saved = path/tag/'all16_three_way.csv'
            retained = ROOT/LLSS_REPLOT_SOURCE/tag/saved.name if compare_retained else None
            check_llss_table(saved, donor, retained, allow_rounding=tag == 'D_m2')
        return
    filename, fields = CORRECTED_REPORTS[path.parent.name]
    manifest = read_report(path/'manifest.json')
    if manifest.get('source_run') != CORRECTED_RUN or manifest.get('physics_recomputed') is not False:
        raise ValueError(f'Expected a saved-data heatmap: {path}')
    saved = read_corrected_rows(path/filename, 'case_off')
    if not compare_retained:
        return
    combined = ROOT/CORRECTED_ROOT/'corrected_all16_percentage_and_column_sigma'/CORRECTED_RUN
    retained = read_corrected_rows(combined/'heatmap_values.csv', 'off_case')
    if saved.keys() != retained.keys():
        raise ValueError(f'Heatmap rows differ from the combined report: {path}')
    for key, row in saved.items():
        for old, new in fields.items():
            if row[old] != retained[key][new]:
                raise ValueError(f'{key} {old} differs from the combined report: {path}')


def check_zee_inputs() -> None:
    provenance = ROOT/ZEE_OVALS/'provenance.json'
    manifest = read_report(provenance)
    if (manifest.get('format') != 't3-general-zee-dual-view-gaussian-ovals-v5'
            or manifest.get('plots_use_saved_points_only') is not True
            or set(manifest.get('models', [])) != T3_MODELS):
        raise ValueError(f'Expected the all-16 saved-input provenance: {provenance}')
    hashes = {PureWindowsPath(name).name: digest for name, digest in manifest['input_files'].items()}
    for relative in ZEE_INPUTS:
        data = (ROOT/relative).read_bytes().replace(b'\r\n', b'\n')
        windows = data.replace(b'\n', b'\r\n')
        if hashes.get(relative.name) not in (sha256(data).hexdigest(), sha256(windows).hexdigest()):
            raise ValueError(f'Saved Zee input has changed: {relative}')


def check_zee_figures(path: Path) -> None:
    if path.name == 'models':
        model_tags = {model.replace('-', 'm').replace('+', 'p') for model in T3_MODELS}
        expected = {f'{tag}_zee_{view}.{ext}' for tag in model_tags
                    for view in ('zoom_in', 'zoom_out') for ext in ('png', 'pdf')}
    else:
        manifest = read_report(path/'provenance.json')
        if (manifest.get('format') != 't3-saved-zee-sensitivity-solar-atmospheric-figures-v2-thesis-typography'
                or manifest.get('physics_rerun') is not False
                or PureWindowsPath(manifest.get('source_campaign', '')).name != ZEE_SOURCE.name):
            raise ValueError(f'Expected the saved solar/atmospheric figure provenance: {path}')
        expected = {
            PureWindowsPath(row[ext]).name
            for entry in manifest['outputs'].values()
            for row in (entry if isinstance(entry, list) else [entry])
            for ext in ('png', 'pdf')
        }
        if len(expected) != 44 or {Path(name).suffix for name in expected} != {'.png', '.pdf'}:
            raise ValueError(f'Expected provenance for 44 solar/atmospheric figure files: {path}')
        expected.add('provenance.json')
    entries = list(path.iterdir())
    if {entry.name for entry in entries} != expected or not all(entry.is_file() for entry in entries):
        raise ValueError(f'Unexpected or missing Zee figure files: {path}')


def check_symbolic_retained() -> None:
    for tag, model in sorted(SYMBOLIC_TAGS.items()):
        folder = ROOT/SYMBOLIC_CANONICAL/tag
        status = read_report(folder/'status.json')
        if status.get('model') != model or status.get('errors') != []:
            raise ValueError(f'Expected the retained symbolic export for {model}: {folder}')
        for filename in ('lagrangian.json', 'uv_rgbeta.json', 'eft1_rgbeta.json', 'provenance.json'):
            if not (folder/filename).is_file():
                raise ValueError(f'Missing retained symbolic file: {folder/filename}')
    hard_run = ROOT/MIXED_HARD_ROOT/'mixed_hard_08'
    summary = read_report(hard_run/'summary.json')
    if summary.get('status') != 'HardCandidateExported' or summary.get('native_hard_successes') != 2:
        raise ValueError(f'Expected the retained two-model hard candidate: {hard_run}')
    witness = read_report(hard_run/'component_gate.json').get('source_component_run')
    if witness != 'mixed_hard_06' or not (hard_run.parent/witness/'component_equivalence_audit.json').is_file():
        raise ValueError(f'Missing the retained component witness for {hard_run}')


def check_symbolic_history(path: Path) -> None:
    if path.parent.name == MIXED_HARD_ROOT.name:
        report = read_report(path/'summary.json')
        if report.get('status') != 'PartialOrBlocked' or report.get('native_hard_successes') != 0:
            raise ValueError(f'Expected a blocked mixed-scalar run with zero exports: {path}')
        return
    model = SYMBOLIC_TAGS[path.name.split('.')[0]]
    report = path/'status.json'
    if not report.is_file():
        report = path/'lagrangian.json'
    if read_report(report).get('model') != model:
        raise ValueError(f'Unexpected model in superseded symbolic snapshot: {path}')


def check_duplicate_output(path: Path, retained: Path) -> None:
    if not directory_exists(retained):
        raise ValueError(f'Missing retained duplicate directory: {retained}')
    for original in sorted(path.rglob('*')):
        if not original.is_file():
            continue
        copy = retained/original.relative_to(path)
        if copy.resolve() != copy or not copy.is_file():
            raise ValueError(f'Missing or linked retained duplicate file: {copy}')
        if sha256(original.read_bytes()).digest() != sha256(copy.read_bytes()).digest():
            raise ValueError(f'Files differ: {original} and {copy}')


def check_run(batch: str, relative: Path, path: Path, *, compare_retained: bool) -> tuple[int, int]:
    count, size = inventory(path)
    if batch == 'a4-diagnostics':
        result = read_report(path/'native_two_threshold_status.json')
        if result.get('model') != 'A_-4' or result.get('status') != 'Blocked_NativeStage':
            raise ValueError(f'Expected a blocked A(-4) diagnostic run: {path}')
    elif batch == 'sequential-ablation':
        check_ablation(path, ABLATION_COUNTS[path.name])
    elif batch == 'optimised-yukawa':
        check_yukawa_candidate(path)
    elif batch == 'llss-report-editions':
        check_llss_report(path, compare_retained=compare_retained)
    elif batch == 'zee-sensitivity-figures':
        check_zee_figures(path)
    elif batch == LLSS_REPLOT_BATCH:
        check_report_replot(path, compare_retained=compare_retained)
    elif batch == SYMBOLIC_HISTORY_BATCH:
        check_symbolic_history(path)
    elif compare_retained:
        check_duplicate_output(path, ROOT/DUPLICATE_OUTPUTS[relative])
    return count, size


def check_archive_checksums(batch: str, archive: Path, locations: dict[Path, Path],
                            *, mode: str, apply: bool) -> None:
    if not locations:
        return
    files = {
        (relative / entry.relative_to(directory)).as_posix(): sha256(entry.read_bytes()).hexdigest()
        for relative, directory in locations.items()
        for entry in sorted(directory.rglob('*')) if entry.is_file()
    }
    manifest = archive/f"{batch.replace('-', '_')}_manifest.json"
    data = {'batch': batch, 'sha256': files}
    if manifest.exists():
        if read_report(manifest) != data:
            raise ValueError(f'Files differ from the archive checksums: {manifest}')
    elif mode == 'restore':
        raise ValueError(f'Missing archive checksums: {manifest}')
    elif apply:
        archive.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(mode='w', encoding='utf-8', dir=archive, delete=False) as handle:
            temporary = Path(handle.name)
            json.dump(data, handle, indent=2, sort_keys=True)
            handle.write('\n')
        temporary.replace(manifest)


def run(batch: str, mode: str, archive: Path, apply: bool) -> None:
    if archive.is_relative_to(ROOT):
        raise ValueError('Choose an archive directory outside the repo')
    if batch == 'zee-sensitivity-figures' and mode == 'archive':
        check_zee_inputs()
    if batch == SYMBOLIC_HISTORY_BATCH and mode == 'archive':
        check_symbolic_retained()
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
    locations = {}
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
                check_run(batch, relative, dest, compare_retained=compare_retained)
                locations[relative] = dest
            print(f'  {"Already at destination" if dest_exists else "Missing"}  {relative}')
            continue
        count, size = check_run(batch, relative, source, compare_retained=compare_retained)
        locations[relative] = source
        moves.append((source, dest))
        total_files += count
        total_bytes += size
        print(f'  {mode.capitalize()}  {relative}  ({count} files, {size:,} bytes)')

    print(f'Total: {len(moves)} runs, {total_files} files, {total_bytes:,} bytes')
    if batch in CHECKSUM_BATCHES:
        check_archive_checksums(batch, archive, locations, mode=mode, apply=apply)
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
    if batch in CHECKSUM_BATCHES:
        moved = dict(moves)
        restored_locations = {relative: moved.get(path, path) for relative, path in locations.items()}
        check_archive_checksums(batch, archive, restored_locations, mode=mode, apply=False)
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
