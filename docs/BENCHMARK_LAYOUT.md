# Benchmark input ownership

The active `configs/benchmarks/` directory contains only the 16 fitted
reference model inputs, their manifest and README (18 files, no code).
The ordinary numerical pipeline and the conditional reference consumers
use these paths. The model configuration bytes and the recorded model
hashes, fitted targets, source metadata and fit values are unchanged.
Only paths in the manifest and the README usage text changed. Previous
source/manifest-pinned evidence remains historical; no new physical
certification is implied.

## Retained diagnostic inputs (exact original bytes)

| Input | Current path |
| --- | --- |
| `c5_illustrative.json` | `validation/matching/mixed/c5_illustrative.json` |
| `general_d_m2_rough_benchmark_finitepart.json` | `validation/matching/self_bilinear/phase_resolved/general_d_m2_rough_benchmark_finitepart.json` |
| `t3_thesis_A4_Dm2_pilot.json` | `validation/matching/rough_inputs/t3_thesis_A4_Dm2_pilot.json` |

The C5 input is illustrative, the D(-2) input intentionally retains finite-part
diagnostic handling, and the thesis pilot is an earlier fixed benchmark,
not a new fitted or certified general-EFT result.

## Retired inputs

Four optional/obsolete inputs and the root historical ZIP are removed
from the installed checkout. The optional T3_Retired_Benchmarks.zip archive
in the distribution preserves all 26 original moved/retired files,
including the old manifest, README and root ZIP. The archive is not installed.
The retirement ledger records original SHA-256 and replacement locations.
Historical run outputs and earlier migration ledgers are not modified.
Older research notes may cite the original Numerical/benchmarks/fitted_reference
paths or earlier command names; consult the current workflow index and the
retirement ledger rather than replaying those historical commands verbatim.

## Execution

Use the existing full-study pipeline entry point and the new paths.
The EFT order is unchanged: UV -> all fermions -> EFT1 -> all scalars -> SMEFT.
No new numerical, matching or running formula is introduced.
