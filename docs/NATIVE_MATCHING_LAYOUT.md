# Native matching organisation

Current order remains UV -> integrate out ALL fermions -> EFT1 containing
both scalar multiplets -> integrate out ALL scalars jointly -> SMEFT.
This is source organisation/generalisation of existing computations, not
a new physical one-loop certification.

The following counts describe the preceding native reorganisation. The later
[Lagrangian cleanup](LAGRANGIAN_COMPLEXITY_LAYOUT.md) reduces the native
folder to 11 files and Lagrangian to 30; TreeWilsonContraction now belongs
to its sole validation consumer.

## Counts

Executables include Python, Wolfram, PowerShell, shell and batch source
files, including tests, excluding runtime output, caches and dependencies.

| Area | Before | After |
|---|---:|---:|
| Lagrangian/matching/native | 45 | 12 |
| Lagrangian overall | 65 | 33 |
| validation | 324 | 351 |
| Repository executable sources | 737 | 732 |
| Repository executable lines | 212323 | 211801 |
| Native folder executable lines | 14721 | 6986 |

33 old native paths are removed. 28 executable destinations are relocated
or consolidated elsewhere. Five executable files are eliminated in total.
Validation grows because independent and conditional calculations are now
explicitly labelled as such; no opaque loaders or compiled Python are added.
The original sources of all edits and moves are preserved in the optional
T3_Retired_Native_Matching.zip archive (outside the installed checkout).
NATIVE_MATCHING_RETIREMENTS.json records dispositions and SHA256 digests.

## Native execution ownership

Lagrangian/matching/native contains only six common infrastructure files
(MatcheteMatching, SequentialMatching, FixedOrderMatching, ThresholdRegistry,
EFTExport, TreeWilsonContraction) and six basis-specific stage bodies
(fermion and scalar, ordinary, mixed-complex, and phase-resolved singlet).
The existing Thresholds.wl / Runner.native_threshold_route is the common
interface and MassBasis.wl owns mass basis and registry operations.
ThresholdCoefficientReports.wl belongs to matching/coefficients, and is
loaded in exactly the previous execution position. Mixed-basis checks,
partial hard/soft diagnostics, direct one-scale references and singlet
profilers are owned by validation, but the existing dispatcher still invokes
them in their original modes where necessary. No validation acceptance
predicate or independent mathematical component has been removed silently.

Ordinary and phase-resolved scalar matching now share the held,
time-constrained Matchete execution and postprocessing functions in
MatcheteMatching.wl. Their source-specific boundary schemas, input audit,
acceptance gates and output formats are retained. Mixed-complex matching
already uses RunT3Matching. The D(-2) Python campaign shares the native
process-tree cleanup in Runner.py, retaining the existing stage-specific
timeouts and diagnostics. Distinct native backend bodies remain separate
because physical boundary representations and registered CG transport differ.
The generic scalar route still fails closed for unsupported split-real
boundaries. Implementing or certifying a new complete split-real continuation
is a distinct physics task; no untested mass substitution is introduced.

## RGE and native witness commands

The two UV beta exporters share a single model-parameterised implementation,
preserving the Stage30 A(0) and Stage31 other-model JSON schemas, the exact
registered quartic-class projection and failure criteria.

    wolframscript -file validation/rge/native_reference/ExportGeneralUVBetas.wl A_+0 output/stage30_A_p0_full_uv_betas.json
    wolframscript -file validation/rge/native_reference/ExportGeneralUVBetas.wl A_-2 output/stage31_A_m2_full_uv_betas.json

The three EFT1 exporters share the native quartic-class projection from the
same file. Baseline (no extension registration), extended, and legacy B(+1)
report modes deliberately remain separate contracts. All keep uncertified
cross-package mapping and no Wilson/physical matching claims.

    wolframscript -file validation/rge/native_reference/ExportGeneralEFT1Betas.wl 1 3 2 m2 output/stage34_A_m2_eft1_full_betas.json
    wolframscript -file validation/rge/native_reference/ExportGeneralEFT1Betas.wl B_+1 output/bulk_B_p1_eft1.json
    wolframscript -file validation/rge/native_reference/ExportGeneralEFT1Betas.wl output/batch20_B_p1_eft1.json

The one-output-argument form selects the historical Batch20 B(+1) schema.
The old pre-fix quartic covariance wrapper is archived (it intentionally
expected the incorrect pre-fix invariants); the corrected independent
covariance audit remains. Other standalone RGBeta checks are in
validation/rge/native_reference. General B/C Majorana witness shares common
source extraction, preserving the singlet and triplet CG signs, rank and
model-specific output metadata.

    wolframscript -file validation/lagrangian/native/RunMixedMajoranaScalarQuadratic.wl B_-1 output/bm1_witness.json
    wolframscript -file validation/lagrangian/native/RunMixedMajoranaScalarQuadratic.wl C_-1 output/cm1_witness.json
    wolframscript -file validation/matching/workflows/RunT3IndexedLLSS.wl A_-4 output/native_llss

The existing conditional D(-2) campaign is invoked explicitly:

    python -B -m validation.matching.self_bilinear.phase_resolved.RunGeneralDMinus2SequentialMatching --help

## Verification and limits

- 583 maintained unittest cases: 579 passed, three skipped and one
  pre-existing A(-4) T3Topology.wl source-hash error.
- All 16 synthetic solver JSON and CSV summaries byte-identical to previous
  installer. These are synthetic numerical regressions, not new native physics.
- Lexical Wolfram bracket checks, exact source-inclusion order, static schema
  and model gates, Python syntax, native routing and mocked process cleanup.
- The relocation-only source tree originally gave the same expanded Wolfram
  digest for all three main launchers; subsequent deliberate shared-operation
  refactor updates the structural layout test ledger only. Historical native
  source-pinned evidence is NOT rewritten. Prior native artifacts may fail
  source hash verification and require a fresh native run.
- Wolfram/Matchete/RGBeta and pytest are unavailable in this environment.
  New generalised native exporters/witnesses have static checks but are not
  runtime-certified. Do not promote conditional results to physical C5.
- WORKFLOW_INDEX.md is the live command/source index; earlier research and
  refactoring documents describe historical paths.
