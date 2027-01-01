# Historical RGE organisation (phases 4–7)

The historical paths below are superseded by [RGE_FINAL_CONSOLIDATION.md](RGE_FINAL_CONSOLIDATION.md).

Scope: source structure/ownership only. The EFT sequence remains UV → integrate
out all heavy fermions → scalar EFT → integrate out all heavy scalars → SMEFT.
No new physics certification is asserted.

## Current structure

| Path | Responsibility |
| --- | --- |
| RGE/general/ | General tensor-level anomalous dimensions, fermion/scalar bases, gauge generators and Wilson tensor RGEs |
| RGE/general/wolfram/ | Matchete symbolic/component tensor exports |
| RGE/general/generated/ | 16 generated model-specific quartic declaration files and one registry consumed by the RGBeta runner |
| RGE/group_factors/core/ | Representation factors, Yukawa factors, scalar quartic basis and shared quartic tensor operations |
| RGE/group_factors/recoupling/ | Physical recoupling derivations for the quartic and portal operators |
| RGE/running/rgbeta/ | One native runner, Python interface, model definition and shared serialisation/convention functions |
| RGE/running/intermediate/ | Fermion-boundary adaptation, scalar-only tensor construction and renormalisable/Wilson intermediate-EFT evolution |
| RGE/running/backends/ | Scalar-only backend |
| RGE/running/weinberg/ | SMEFT Weinberg running and one-generation reference used by the low-energy pipeline |
| validation/group_factors/ | Independent group-factor and RGBeta recoupling checks |
| validation/rge/ | Independent C5/C12 closure, reference RGEs, topology audits and B/C mass-only native diagnostic |
| research/rge/preliminary/ | Earlier model-specific numerical implementations |
| research/rge/source_response/ | Conditional source-resolved calculations and their scope documentation |

The exact old-to-new path ledger and list of AST-identical helper consolidations
are in RGE_FINAL_MOVES.json, in this directory. This is a cumulative release;
RGE_PHASE_1_3_MOVES.json remains the previous-phase ledger.

## Consolidations

- The four renormalisable RGBeta front ends are now one
  RGE/running/rgbeta/RunBetaFunctions.wl. Select profile BASE, GENERAL, or
  QUADRATIC and stage UV or EFT1. BASE supports both ordinary and shared
  scalar models. The other profiles retain their ordinary-model contracts.
  The profile-specific JSON schema, scalar potential sign convention, and
  distinction between candidate and certified calculations are retained.
- The general and quadratic paths share full quartic registration and
  projection. QUADRATIC alone registers the extra complex bilinear
  operators; its physical Matchete mass mapping remains uncertified.
- Independent B/C(-1) Higgs/mixed-mass closure remains an opt-in calculation
  under validation/rge/, not a fourth production mode.
- Combining the two quartic tensor-algebra files centralises permutation
  multiplicity and the Hermitian norm. The typed, one-based Matchete adapter
  is retained separately from the dictionary-based zero-based recoupling
  interface; no index shift or mass normalization convention was changed.
- Exact duplicate portal generator/metric/complex-block functions and
  bookkeeping helpers were removed. Distinct validation contraction
  algorithms remain independent.
- The generator reproduced all 17 existing generated files byte-for-byte.
  Its manifest has 50 additional quartic structures, 12 already represented
  by baseline RGBeta couplings, 38 new vertices and 8 separate quadratic
  operators. The files are necessary inputs, not cached Python binaries.
- The research calculations moved, not deleted, because they have distinct
  conditional input data/contracts and cannot be proved obsolete. The
  ordinary one-generation Weinberg reference remains in the running tree
  because the low-energy output uses it. The 1,317-line component adapter
  and 1,146-line native model builder were not split: signed historical
  source contracts use their paths/hashes, and changing their implementation
  is a separate physics regression task. The largest portal modules remain
  dedicated to distinct derivations rather than being cut by line count.

Archived artifacts citing removed runners or changed source SHA256 values
are NOT silently re-certified; fresh native exports will be needed where
the source contracts enforce exact provenance. Historical exception
allowlists were not expanded.

## Regression results

- RGE before phase 1: 103 files, approximately 30,322 lines.
- After phase 3: 88 files, approximately 24,266 lines.
- After phase 7: 54 files, 14,000 lines (17 generated data files included).
  The reduction is both consolidation and relocation, not a claim that
  all these lines were deleted from the repository.
- 376 selected prior-suite cases: 372 passed, 3 skipped, 1 blocked by
  the same pre-existing A(-4) archived T3Topology.wl digest mismatch.
- Six new unittest cases passed, covering profile commands for 16 models
  and both stages; BASE ordinary/shared and custom-runner argument routing;
  exact regeneration; Wolfram lexical delimiters and source conventions;
  quartic contractions; and move ledger.
- 23 replacement Python destinations imported successfully.
- All 16 synthetic numerical benchmark CSV rows byte-identical to phase 3.
- All 48 Wilson array snapshots exactly equal to the original implementation.
- Native Wolfram execution, native RGBeta/Matchete beta equality and native
  threshold matching could not be rerun here (wolframscript unavailable).
  pytest was unavailable; portable selected unittest cases were run.

## Run from the local repository

```powershell
$env:PYTHONDONTWRITEBYTECODE = "1"
python -B -m unittest tests.test_rge_final_layout tests.test_organised_rge tests.test_final_numerical_layout
python -B solve.py --uv-demo all --compare --summary-only --out runs/rge_final_check
```

Native RGBeta smoke tests (require local Wolfram and RGBeta):

```powershell
New-Item -ItemType Directory -Force runs/rge_final_check | Out-Null
wolframscript -file RGE/running/rgbeta/RunBetaFunctions.wl BASE UV 1 3 2 m4 runs/rge_final_check/uv.json
wolframscript -file RGE/running/rgbeta/RunBetaFunctions.wl BASE EFT1 1 3 2 m4 runs/rge_final_check/eft1.json
wolframscript -file RGE/running/rgbeta/RunBetaFunctions.wl GENERAL EFT1 1 3 2 m4 A_-4 runs/rge_final_check/general.json
wolframscript -file RGE/running/rgbeta/RunBetaFunctions.wl QUADRATIC EFT1 2 2 1 m1 B_-1 runs/rge_final_check/quadratic.json
```
