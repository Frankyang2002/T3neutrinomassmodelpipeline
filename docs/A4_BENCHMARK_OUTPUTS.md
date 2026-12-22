# A(−4) benchmark output retention

The compact benchmark checkpoint packages the verified A(−4) runner, its support files, and the 14 archived inputs used by its default benchmark. Extract that ZIP into the project root. The threshold order is all fermions followed by both scalars.

```powershell
python -X utf8 -m research.matching.aminus4.RunT3A4VerifiedBenchmark
```

The default run uses Matchete through `wolframscript`. To replay the packaged Matchete 0.6.1 result, run:

```powershell
python -X utf8 -m research.matching.aminus4.RunT3A4VerifiedBenchmark --native-report "output/parallel_t3/a4_verified_benchmark_inputs/native_match_reference.json"
```

The runner writes `summary.json` and its reports under `output/parallel_t3/a4_verified_benchmark/<timestamp>/`.

## Required archived inputs

The paths and hashes come from the signed reference audit. The 14 files total 180,256 bytes. Retain one verified `a4_verified_benchmark` result folder if you also want to preserve a completed reference run for comparison.

| Input | Project path | SHA-256 |
|---|---|---|
| a4 uv spinor action | `output/general_observable/a_minus4_boundary_batch1/native_spinor_action.json` | `fa212134b9215adba8620742850bb8a93d90008edcd9f703528c0cc83a4e9d73` |
| batch1 fermion endpoint | `output/parallel_t3/full_general_batch1/thesis_full_general_batch1_v1/A_-4/fermion_matching_input.json` | `535d8bc9abc20ca2bddae6741f81d02f58bbb8d14e6e3fe37b911534efd8288e` |
| batch1 manifest | `output/parallel_t3/full_general_batch1/thesis_full_general_batch1_v1/A_-4/manifest.json` | `9cbbc05ae96371bdb5e2bd0430d4b4248ad3288c6c09963b819e6689bb354120` |
| batch1 scalar endpoint | `output/parallel_t3/full_general_batch1/thesis_full_general_batch1_v1/A_-4/scalar_matching_input.json` | `930a977f376fb90e7b8ed5ab62fc5c22276b325f5f3832adca71f2fca7747b29` |
| batch1 trajectory | `output/parallel_t3/full_general_batch1/thesis_full_general_batch1_v1/A_-4/trajectories.npz` | `3cadceea8ff05868aa414a37bf30d984e99d307f0303f29a0d49e51428a24dec` |
| fresh full F one loop source | `output/parallel_t3/full_general_final_one_batch/thesis_a4_fresh_f_v3/A_-4/data/eft1_after_F_one_loop_inputform.txt` | `80d2a55ca40af1d20b7b59ce8311ef319743c4553c6f87635d35ecb24e5efe93` |
| fresh joint match audit | `output/parallel_t3/full_general_final_one_batch/thesis_a4_fresh_f_v3/A_-4/A_joint_scalar_match_diagnostics.json` | `1df409443ba34e5774ca29d5ece82bfd7d360f3d50ab8485affbfa7a6987af87` |
| fresh lagrangian audit | `output/parallel_t3/full_general_final_one_batch/thesis_a4_fresh_f_v3/A_-4/A_joint_scalar_lagrangian_audit.json` | `74a38a046b65a0c260e5071979d5fcfe9acc589e8a156a7e7eefe244275e6efb` |
| fresh native status | `output/parallel_t3/full_general_final_one_batch/thesis_a4_fresh_f_v3/A_-4/native_two_threshold_status.json` | `193b362c617eea6c3430f7c79e5111156ae0a004ec8eaaa12374290e10cefa13` |
| fresh scalar soft Weinberg source | `output/parallel_t3/full_general_final_one_batch/thesis_a4_fresh_f_v3/A_-4/A_scalar_soft_only_unrenormalized.txt` | `82ef958b88d571c429db9977aabfe929396217c1987aa289416d1e76ad688ba6` |
| fresh three flavour W definition | `output/parallel_t3/full_general_final_one_batch/thesis_a4_fresh_f_v3/A_-4/A_EFT1_Wilson_definitions.json` | `797c829ace6f6d5d105dbd2807629640f9886e360adaac26e68b51d161935ab1` |
| quartic seed | `output/parallel_t3/full_general_final_one_batch/thesis_a4_fresh_f_v3/A_-4/data/eft1_after_F_scalar_quartic_seed.json` | `ac4c7f2c87cadb98415b85bbcbbfc6e1039bc0a687177e5f28f83f4e0e9fe456` |
| tree seed | `output/parallel_t3/full_general_final_one_batch/thesis_a4_fresh_f_v3/A_-4/data/eft1_after_F_wilson_seed.json` | `3edcec0d51a502bd5796534965894bd740e6859d931cd9549c8b2368683986b9` |
| uv cg registry | `output/parallel_t3/a4_live_native/uv_cg_registry.json` | `ab8b9bbe6a336223247386f364a46ea9702df41df6cd050cda3c45455a6e7893` |

The optional LLSS RG and strict scalar-threshold audits use two additional references. Keep these if you use those direct-hard/soft runner flags.

- `output/studies/general_scalar_extended/complete_scalar_symbolic/thesis_full_general_sym_v1/A_m4/uv_rgbeta.json`
- `output/parallel_t3/full_general_final_one_batch/thesis_a4_fresh_f_v3/A_-4/A_EFT1_tree_contracted.txt`

## First archive candidates

These six A(−4) diagnostic runs ended with `Blocked_NativeStage`. The text search for each run name returned only references within its own directory. Together the six directories contain 92 files and 1,976,187 bytes. Archive the `A_-4` directories with their relative paths so the diagnostic history remains restorable.

| Project path | Bytes | Last recorded stage |
|---|---:|---|
| `output/parallel_t3/full_general_final_one_batch/thesis_a4_definecg_scalartrace_v8/A_-4` | 372,288 | `A-diagnostic-two-heavy-scalar-covariant-loop` |
| `output/parallel_t3/full_general_final_one_batch/thesis_a4_hermitian_source_probe_v6/A_-4` | 340,284 | `A-joint-heavy-scalar-soft-one-loop` |
| `output/parallel_t3/full_general_final_one_batch/thesis_a4_hermiticity_diagnosis_v4/A_-4` | 268,017 | `A-heavy-scalar-CheckLagrangian` |
| `output/parallel_t3/full_general_final_one_batch/thesis_a4_match_return_triage_v7/A_-4` | 343,727 | `A-joint-heavy-scalar-soft-one-loop` |
| `output/parallel_t3/full_general_final_one_batch/thesis_a4_source_reconstruction_v5/A_-4` | 300,700 | `A-source-reconstruction-and-alpha-graph-audit` |
| `output/parallel_t3/full_general_final_one_batch/thesis_a4_tracescan_repair_v9/A_-4` | 351,171 | `A-diagnostic-two-heavy-scalar-covariant-loop` |

The repair helper defaults to `thesis_a4_m061_scalar_v2`. The older final batch runner refers to `thesis_final_one_batch_v1`. Retain those until their callers have been reviewed.

From the repo root, preview and archive these six diagnostics:

```powershell
python -X utf8 -m tools.ArchiveT3A4Diagnostics archive
python -X utf8 -m tools.ArchiveT3A4Diagnostics archive --apply
```

The default archive is the sibling directory `<repo-name>_a4_diagnostics_archive`.
The move preserves each project-relative path. Use `--archive-dir` to select a
different directory on the same volume. To restore the runs to their original
paths, pass the same archive location when applicable:

```powershell
python -X utf8 -m tools.ArchiveT3A4Diagnostics restore --apply
```

## Repository inventory

In the inspected checkout based on `01d8ea8`, the 10,678 tracked output paths hold 350,579,027 bytes. SHA-256 groups contain 3,002 additional copies beyond the first file in each group, accounting for 50,979,886 bytes. This is an upper bound on working-tree savings by content deduplication. Workflow references can still depend on each path. The Git history retains previously committed blobs.

The input list is scoped to A(−4). The other model runners and figure builders have their own archived inputs.
