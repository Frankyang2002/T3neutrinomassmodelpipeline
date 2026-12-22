# T3 output archiving

Historical instructions: some generators mentioned below have since been retired. See [the retirement ledger](NUMERICAL_RETIREMENTS.json). Existing saved outputs are unchanged.

## Byte-identical output copies

Preview and apply from the repository root. The files retain their project-relative paths under the sibling directory `T3neutrinomassmodelpipeline_duplicate_outputs_archive`.

```powershell
python -X utf8 -m tools.ArchiveT3Outputs duplicate-outputs archive
python -X utf8 -m tools.ArchiveT3Outputs duplicate-outputs archive --apply
```

Restore with `python -X utf8 -m tools.ArchiveT3Outputs duplicate-outputs restore --apply`. The archive records the original file hashes in `duplicate_outputs_manifest.json`.

| Archived folder | Retained copy | Files | Bytes on the inspected Linux checkout |
|---|---|---:|---:|
| `output/studies/thesis_qualitative/fermion_threshold/all16_newhead_v1` | `all16_repaired_01` in the same parent | 69 | 867,179 |
| `output/audits/batch3b_quartic_fixed_20261111_233737` | `batch3b_quartic_fixed_20261111_234059` in the same parent | 4 | 32,121 |
| `llss_original_split_final` | `llss_original_split_final3` | 3 | 7,438 |
| `llss_original_split_final copy` | `llss_original_split_final3` | 3 | 7,438 |
| `llss_original_smoke_A4_sourcefix_v2/raw/a4` | `llss_original_all16_sourcefix_v4/raw/a4` | 4 | 373,765 |
| Total | | 83 | 1,287,941 |

The three LLSS pairs are relative to `output/studies/general_scalar_extended/reports/`. The smoke report's top-level CSV, provenance, and Markdown report stay in the checkout. The documented fermion-threshold scan `all16_repaired_01` contains 48 saved conditional results across 16 models. The optimised Yukawa refresh points to the retained `234059` audit.

The preview and apply steps compare each original file against its retained counterpart by SHA-256. A missing or changed counterpart blocks the batch before any move. Restore validates the archived file hashes against the manifest.

On a test copy based on `f0fd2d0`, all 83 files restored byte for byte. The original LLSS all-16 renderer produced identical CSV and PNG files before and after the archive. The optimised Yukawa refresh passed its prerequisite check after the move.

## Historical symbolic runs

Preview and apply from the repository root. The files retain their original project-relative paths under `T3neutrinomassmodelpipeline_symbolic_history_archive`, a sibling directory.

```powershell
python -X utf8 -m tools.ArchiveT3Outputs symbolic-history archive
python -X utf8 -m tools.ArchiveT3Outputs symbolic-history archive --apply
```

Restore with `python -X utf8 -m tools.ArchiveT3Outputs symbolic-history restore --apply`. Keep `symbolic_history_manifest.json` in the archive directory to verify the original SHA-256 digests.

| Archived directories | Folders | Files | Bytes on the inspected Linux checkout |
|---|---:|---:|---:|
| `.superseded_` snapshots in `output/studies/general_scalar_extended/complete_scalar_symbolic/full16_general_v1/` | 18 | 221 | 1,458,170 |
| Two `.superseded_` snapshots in `output/studies/general_scalar_extended/complete_scalar_symbolic/a_m2_full_general_v1/` | 2 | 17 | 148,727 |
| `mixed_hard_03`, `mixed_hard_04`, `mixed_hard_05` in `output/general_sequential_pilot/mixed_scalar_hard_batch6/` | 3 | 54 | 582,948 |
| Total | 23 | 292 | 2,189,845 |

The ordinary model folders in `full16_general_v1` contain the retained UV and EFT1 RGBeta exports. The three archived mixed-scalar attempts each recorded zero hard exports. `mixed_hard_08` contains the two later hard candidates and cites `mixed_hard_06` for its component-equivalence evidence. Both of those runs stay in the checkout.

On the inspected copy of `f0fd2d0`, all 292 archived files restored byte for byte. Both saved-input benchmark runs completed 16/16 models and matched exactly on the summary values, observable CSVs, and matching arrays. The separate strict symbolic `--reports-only` command rejected the Linux checkout's source fingerprints before and after the move. The saved fingerprints use Windows line endings. The archived-input benchmark does not certify the current symbolic source.

The saved-input benchmark runs all 16 models with `--beta-source archived`. Use a fresh run ID if repeating it locally. Its output goes under the directory supplied to `--output-root` and the selected run ID.

```powershell
$runId = 'symbolic_archive_' + (Get-Date -Format 'yyyyMMdd_HHmmss')
python -X utf8 -m research.orchestration.benchmarks.RunT3All16DynamicSequential16 --all --beta-source archived `
  --run-id $runId --output-root output/parallel_t3/archive_validation_symbolic
```

## LLSS report replots

Run these commands from the repository root. The archive preserves relative paths under the sibling directory `T3neutrinomassmodelpipeline_llss_report_replots_archive`.

```powershell
python -X utf8 -m tools.ArchiveT3Outputs llss-report-replots archive
python -X utf8 -m tools.ArchiveT3Outputs llss-report-replots archive --apply
```

To restore the original folders, run `python -X utf8 -m tools.ArchiveT3Outputs llss-report-replots restore --apply`. Keep `llss_report_replots_manifest.json` beside the archived folders. It records one SHA-256 digest per file and is checked before and after restoration.

| Archived folder | Retained report or input | Files | Bytes on the inspected Linux checkout |
|---|---|---:|---:|
| `output/parallel_t3/eft1_llss_final_figures4` | `output/parallel_t3/eft1_llss_both_donors_end` | 55 | 7,769,498 |
| `Reports/output/thesis_qualitative/corrected_all16_column_sigma/corrected_llss16_v4` | Combined percentage and column-sigma heatmap report | 5 | 722,629 |
| `Reports/output/thesis_qualitative/corrected_all16_two_heatmaps/corrected_llss16_v4` | Combined percentage and column-sigma heatmap report | 4 | 717,059 |
| Total | | 64 | 9,209,186 |

Both standalone corrected reports match the relevant columns of the 240-row combined table under `Reports/output/thesis_qualitative/corrected_all16_percentage_and_column_sigma/corrected_llss16_v4/`. The original numerical campaign is under `output/studies/general_scalar_extended/corrected_llss_eft1_freeze/corrected_llss16_v4/`.

On a test copy based on `f0fd2d0`, the archive round trip preserved all 64 original file hashes. All 64 outputs were recreated from retained data and all 23 regenerated CSV tables matched the originals row for row.

The A(−4) and D(−2) replot uses the saved observables under `eft1_llss_both_donors_end`. The archive check allows rounding differences only in the D(−2) derived `pct_LLSS_effect_vs_W_FROZEN` columns. The report can be rendered at its original presentation settings with:

```powershell
python -X utf8 -m research.running.workflows.RunT3EFT1LLSSBothDonors `
  --output output/parallel_t3/eft1_llss_final_figures4_rebuilt `
  --font-size 20 --axis-label-fontsize 18 --bottom-tick-fontsize 16 `
  --top-tick-fontsize 19 --y-tick-fontsize 17 --cell-fontsize 16 `
  --colorbar-fontsize 15 --figure-width 23 --row-height 0.67 --dpi 300
```

The following commands regenerate the standalone corrected reports at their original paths. Either restore the originals or use these commands to recreate the outputs. Restoration requires an empty destination for each folder being moved back.

```powershell
python -X utf8 -m scripts.reporting.PlotT3CorrectedAll16ColumnSigma --run-id corrected_llss16_v4
python -X utf8 -m scripts.reporting.PlotT3CorrectedAll16TwoHeatmaps --run-id corrected_llss16_v4
```

## Zee sensitivity figure exports

Preview, move, or restore the selected exports from the repository root. The default archive is the sibling directory `T3neutrinomassmodelpipeline_zee_sensitivity_figures_archive`.

```powershell
python -X utf8 -m tools.ArchiveT3Outputs zee-sensitivity-figures archive
python -X utf8 -m tools.ArchiveT3Outputs zee-sensitivity-figures archive --apply
python -X utf8 -m tools.ArchiveT3Outputs zee-sensitivity-figures restore --apply
```

| Archived folder under `Reports/output/thesis_general_5_3/` | Contents | Files | Bytes on the inspected Linux checkout |
|---|---|---:|---:|
| `zee_ovals_all16_dualview_v5/models` | Individual 16-model zoom-in and zoom-out figures | 64 | 3,480,890 |
| `zee_solar_atmospheric_split_short_legends_both_v4` | Solar and atmospheric figures with their provenance | 45 | 9,855,173 |
| Total | | 109 | 13,336,063 |

The original oval report keeps its combined grids, diagnostic CSVs, and provenance. The archived exports can be rebuilt from the 528 saved T1/T2/T3 scan points in `output/studies/general_scalar_extended/zee_style_general_sensitivity/zee_general_all16_merged_v1/` and `configs/nufit_6_1_ic24_no.json`. The archive checks the source fingerprints from the retained oval provenance and accepts either LF or CRLF line endings.

On a test copy of commit `f0fd2d0`, both plotters regenerated all 108 archived figure files with the expected filenames. The three regenerated diagnostic CSVs matched the saved rows exactly. The archive and restore round trip preserved all 109 original files byte for byte.

To regenerate the same figure sets from the retained inputs without creating a conflict with archive restoration, give the plotters fresh output paths.

```powershell
python -X utf8 -m Reports.studies.PlotT3GeneralZeeOvals --output-dir Reports/output/thesis_general_5_3/zee_ovals_rebuilt
python -X utf8 -m Reports.studies.PlotT3SplitZeeSensitivity --thesis-width-in 8.0 --output-dir Reports/output/thesis_general_5_3/zee_split_rebuilt
```

## Earlier LLSS report editions

From the repository root, preview and then move the selected report folders into the sibling directory `T3neutrinomassmodelpipeline_llss_report_editions_archive`.

```powershell
python -X utf8 -m tools.ArchiveT3Outputs llss-report-editions archive
python -X utf8 -m tools.ArchiveT3Outputs llss-report-editions archive --apply
```

Restore the original paths with `python -X utf8 -m tools.ArchiveT3Outputs llss-report-editions restore --apply`.

| Archived folder under `output/parallel_t3/` | Retained edition under `output/parallel_t3/` | Files | Bytes on the inspected Linux checkout |
|---|---|---:|---:|
| `eft1_llss_A4_CM` | `eft1_llss_A4_thesis_report` | 27 | 2,162,986 |
| `eft1_llss_A4_default` | `eft1_llss_A4_thesis_report` | 27 | 2,241,660 |
| `eft1_llss_Dm2_CM` | `eft1_llss_Dm2_thesis_report` | 27 | 2,214,405 |
| `eft1_llss_both_donors_v1` | `eft1_llss_both_donors_end` | 29 | 2,221,570 |
| `eft1_llss_thesis_consistent_v1` | `eft1_llss_thesis_consistent_v2` | 58 | 4,464,762 |
| Total | | 168 | 13,305,383 |

The archival check compares the saved all-16 tables by model. In `eft1_llss_Dm2_CM`, the raw observables match exactly and only the derived `pct_LLSS_effect_vs_W_FROZEN` columns allow rounding differences. The maximum observed difference was 1.46 × 10⁻¹¹ percentage points. `eft1_llss_both_donors_v1` has an A(−4) replot and only a D(−2) provenance file.

The two-donor renderer reads `eft1_llss_both_donors_end`. The thesis renderer accepts `eft1_llss_thesis_consistent_v2` as its existing `--output` folder in plot-only mode. Its report formatter converts saved CSV values at display time and treats empty values as missing.

## Optimised Yukawa outputs

Run these commands from the repository root. The first command previews the paths and sizes. The second moves them into the `T3neutrinomassmodelpipeline_optimised_yukawa_archive` sibling, preserving their relative paths.

```powershell
python -X utf8 -m tools.ArchiveT3Outputs optimised-yukawa archive
python -X utf8 -m tools.ArchiveT3Outputs optimised-yukawa archive --apply
```

Use `python -X utf8 -m tools.ArchiveT3Outputs optimised-yukawa restore --apply` to restore the paths.

The batch selects three runs under `output/studies/general_scalar_extended/optimal_yukawa_thesis_refresh/`.

| Run | Saved contents | Files | Bytes on the inspected Linux checkout |
|---|---|---:|---:|
| `optimised_yukawa_zero_conj_all16_v1` | Complete run with additional conjugate Yukawas frozen at zero in the UV | 24 | 25,206,236 |
| `optimal_yukawa_thesis_heatmaps_v1` | Manifest only | 1 | 1,360 |
| `llss_off_optimised_both_v1` | Seven blocked D(−2) donor attempts | 2 | 9,561 |
| Total | | 27 | 25,217,157 |

The zero-conjugate result records a separate physics assumption. Restore the run before reproducing its own plots. The active three-stage heatmaps read `optimal_yukawa_thesis_heatmaps_3stage_v1`. The saved LLSS-off comparison uses `llss_off_optimised_both_v2` and `llss_off_comparison_both_v2`. The latter directory must be specified with `--output` when rendering the saved comparison with `research.orchestration.fits.RunT3OptimisedYukawaLLSSOff --plot-only`.

On a disposable copy of commit `b6282c3`, the archive and restore round trip preserved all 27 files byte for byte. The two report commands regenerated 22 identical output files before and after moving the archive. The LLSS-off renderer checks the saved Windows donor hashes, which were matched in the test by restoring CRLF line endings to the six donor JSON files.

The preview reports actual local byte counts, which may differ with Windows line endings.

## Sequential ablation outputs

Run these commands from the repository root. The first command previews the exact paths and sizes. The second moves the listed directories to a sibling of the checkout named `T3neutrinomassmodelpipeline_sequential_ablation_archive`, preserving their relative paths.

```powershell
python -X utf8 -m tools.ArchiveT3Outputs sequential-ablation archive
python -X utf8 -m tools.ArchiveT3Outputs sequential-ablation archive --apply
```

Restore the original paths with:

```powershell
python -X utf8 -m tools.ArchiveT3Outputs sequential-ablation restore --apply
```

The batch selects three earlier runs beneath `output/studies/general_scalar_extended/general_sequential_rge_ablation/`.

| Run | Computed models | Files | Bytes |
|---|---:|---:|---:|
| `general_seq_01` | 0/16 | 18 | 68,152 |
| `general_seq_02` | 0/16 | 18 | 62,672 |
| `general_seq_03` | 15/16 | 18 | 8,210,692 |
| Total | | 54 | 8,341,516 |

`research.running.AnalyzeT3RepresentationRunning` reads the complete `general_seq_05` run and uses `general_seq_bc_normalized_01` for B(−1) and C(−1). The archive batch leaves those input directories in place and requires `general_seq_05` to have 16 computed models. On a copy of commit `b6282c3`, regenerating the all-16 report after archiving produced the same 12 files byte for byte, with 256 cases verified.

The move reduces the checkout's working-tree size by the listed payload. The sibling archive still uses disk space, and tracked paths appear as deletions in `git status`. Git retains committed versions in its history.

## A(−4) diagnostics

The earlier A(−4) commands still use the `T3neutrinomassmodelpipeline_a4_diagnostics_archive` sibling, including any files already moved there.

```powershell
python -X utf8 -m tools.ArchiveT3A4Diagnostics archive
python -X utf8 -m tools.ArchiveT3A4Diagnostics archive --apply
python -X utf8 -m tools.ArchiveT3A4Diagnostics restore --apply
```
