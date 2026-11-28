# T3 output archiving

## Earlier LLSS report editions

From the repository root, preview and then move the selected report folders into the sibling directory `T3neutrinomassmodelpipeline_llss_report_editions_archive`.

```powershell
python -X utf8 -m scripts.ArchiveT3Outputs llss-report-editions archive
python -X utf8 -m scripts.ArchiveT3Outputs llss-report-editions archive --apply
```

Restore the original paths with `python -X utf8 -m scripts.ArchiveT3Outputs llss-report-editions restore --apply`.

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
python -X utf8 -m scripts.ArchiveT3Outputs optimised-yukawa archive
python -X utf8 -m scripts.ArchiveT3Outputs optimised-yukawa archive --apply
```

Use `python -X utf8 -m scripts.ArchiveT3Outputs optimised-yukawa restore --apply` to restore the paths.

The batch selects three runs under `output/studies/general_scalar_extended/optimal_yukawa_thesis_refresh/`.

| Run | Saved contents | Files | Bytes on the inspected Linux checkout |
|---|---|---:|---:|
| `optimised_yukawa_zero_conj_all16_v1` | Complete run with additional conjugate Yukawas frozen at zero in the UV | 24 | 25,206,236 |
| `optimal_yukawa_thesis_heatmaps_v1` | Manifest only | 1 | 1,360 |
| `llss_off_optimised_both_v1` | Seven blocked D(−2) donor attempts | 2 | 9,561 |
| Total | | 27 | 25,217,157 |

The zero-conjugate result records a separate physics assumption. Restore the run before reproducing its own plots. The active three-stage heatmaps read `optimal_yukawa_thesis_heatmaps_3stage_v1`. The saved LLSS-off comparison uses `llss_off_optimised_both_v2` and `llss_off_comparison_both_v2`. The latter directory must be specified with `--output` when rendering the saved comparison with `scripts.RunT3OptimisedYukawaLLSSOff --plot-only`.

On a disposable copy of commit `b6282c3`, the archive and restore round trip preserved all 27 files byte for byte. The two report commands regenerated 22 identical output files before and after moving the archive. The LLSS-off renderer checks the saved Windows donor hashes, which were matched in the test by restoring CRLF line endings to the six donor JSON files.

The preview reports actual local byte counts, which may differ with Windows line endings.

## Sequential ablation outputs

Run these commands from the repository root. The first command previews the exact paths and sizes. The second moves the listed directories to a sibling of the checkout named `T3neutrinomassmodelpipeline_sequential_ablation_archive`, preserving their relative paths.

```powershell
python -X utf8 -m scripts.ArchiveT3Outputs sequential-ablation archive
python -X utf8 -m scripts.ArchiveT3Outputs sequential-ablation archive --apply
```

Restore the original paths with:

```powershell
python -X utf8 -m scripts.ArchiveT3Outputs sequential-ablation restore --apply
```

The batch selects three earlier runs beneath `output/studies/general_scalar_extended/general_sequential_rge_ablation/`.

| Run | Computed models | Files | Bytes |
|---|---:|---:|---:|
| `general_seq_01` | 0/16 | 18 | 68,152 |
| `general_seq_02` | 0/16 | 18 | 62,672 |
| `general_seq_03` | 15/16 | 18 | 8,210,692 |
| Total | | 54 | 8,341,516 |

`scripts.AnalyzeT3RepresentationRunning` reads the complete `general_seq_05` run and uses `general_seq_bc_normalized_01` for B(−1) and C(−1). The archive batch leaves those input directories in place and requires `general_seq_05` to have 16 computed models. On a copy of commit `b6282c3`, regenerating the all-16 report after archiving produced the same 12 files byte for byte, with 256 cases verified.

The move reduces the checkout's working-tree size by the listed payload. The sibling archive still uses disk space, and tracked paths appear as deletions in `git status`. Git retains committed versions in its history.

## A(−4) diagnostics

The earlier A(−4) commands still use the `T3neutrinomassmodelpipeline_a4_diagnostics_archive` sibling, including any files already moved there.

```powershell
python -X utf8 -m scripts.ArchiveT3A4Diagnostics archive
python -X utf8 -m scripts.ArchiveT3A4Diagnostics archive --apply
python -X utf8 -m scripts.ArchiveT3A4Diagnostics restore --apply
```
