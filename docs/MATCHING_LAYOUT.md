# Matching consolidation (phases 1–5)

Historical matching consolidation description. For the current stage layout, see [Lagrangian architecture](LAGRANGIAN_ARCHITECTURE_LAYOUT.md).
Production default is UV → integrate out all F at MF → scalar EFT →
integrate out all S at MS → SMEFT. Explicit common-scale matching is a
fixed-order comparison, not the default. The command-line pipeline was already
fermion-first; the common plan API and standalone RunModel now agree with it.
The common threshold remains representable and explicitly selectable.

## Current file ownership

- Lagrangian/matching/RunModel.wl: model CLI, build and output orchestration.
- Lagrangian/matching/Runner.py: Python validation, native route selection,
  process launch and run records. ScalarThresholdMatching.py owns only
  discovery/resumption of the saved scalar boundary; it shares Runner's
  process primitive and preserves the WXF and log contracts.
- Lagrangian/matching/Thresholds.wl: native CLI, input preflight, Matchete
  initialisation and stage dispatch. The existing CLI modes remain available.
- Lagrangian/matching/RunMatching.wl: ordered library loader.
- Lagrangian/matching/RunThresholdStage.wl: fresh-kernel CLI and result wrapper.
- Lagrangian/matching/MassBasis.wl: unified native scalar bases, field
  reconstruction, mass order and CG registration. Failure-coupled diagnostics
  are retained where they are part of the exact native route.
- Lagrangian/matching/native/MatcheteMatching.wl: Match, GreensSimplify,
  EOMSimplify, EvaluateLoopFunctions and ReplaceEffectiveCouplings.
- native/SequentialMatching.wl: sequential orchestration and fresh-child
  handoff, SM comparison. Larger raw line count mostly reflects blank lines.
- native/EFTExport.wl: EFT inventories and exports.
- The native-soft validation workflow owns its indexed tree-level F contraction.
- native/ThresholdRegistry.wl: restore the saved stage, couplings and CGs.
- native/FixedOrderMatching.wl: tree, new local loop, inherited tree
  propagation and separately carried direct Weinberg contribution.
- native/ThresholdCoefficientReports.wl: coefficient/provenance and pole
  checks and exports at the threshold.
- native/fermion/: ordinary/split-real F-only source, complex-eigenstate
  source and the distinct phase-resolved singlet boundary.
- native/scalar/: corresponding scalar-only continuation and the complex
  eigenstate consistency gates. Ordinary, mixed and split-real sources retain
  their existing conventions. There is no generic certified self-bilinear
  scalar continuation; D(-2)'s explicit phase-resolved WXF contract is distinct.
- coefficients/WeinbergExtraction.wl: native operator extraction and C5
  convention; coefficients/WeinbergCoefficient.py: merged Matchete parsing
  and flavour interpretation; coefficients/MatchingAssembly.py: hard and
  inherited/running final coefficient assembly. Source ASTs retained.
- Reports/PhysicsNotation.wl: presentation/LaTeX only.
- Numerical/matching/mass_basis/: ScalarMassBasis.py builds scalar Hessians
  and field/tensor rotations; FermionMassBasis.py owns Takagi/SVD and
  heavy-fermion flavour transformation. FermionMatching.py and
  ScalarMatching.py retain the common numerical physical kernels. The existing
  independent research bubble reference remains independent: its external
  Weinberg template is twice the production template, and cross-normalisation
  is tested explicitly rather than silently substituting the conventions.
- research/matching/native/: partial A(-4)/D(-2) native hard-soft study and
  opt-in singlet scalar profiling/full-flavour-pending route.
- validation/matching/native/: direct mass-basis one-scale reference.

The 20 former scripts/matching commands have been reduced to five. Fifteen
commands now live in scripts/running, scripts/research, scripts/studies or
scripts/validation. Their existing input/output contracts remain; these have
not been deleted blindly. See MATCHING_MOVES.json for all new paths. Historical
movement ledgers still refer to the earlier versions.

## Source provenance

The extraction of the three native driver programs is lossless. The expanded
source is exactly the old program (only the intentional PhysicsNotation path
changes). common/MatchingSource.py follows explicit Get markers in the real
entry point; current source readers, instrumentation and source hashes follow
these includes. The independent mixed Y-only generated source reconstructs
the exact archived SHA256. Current source digests include fragment content,
not simply the tiny dispatcher. Historical source-pinned native exports
cannot be asserted current and must be regenerated when the gate rejects
them. Source parity is recorded in MATCHING_SOURCE_PARITY.json.

## Size and tests

Core matching: 15 files, 18,168 lines before; 30 files, 15,491 lines after.
The increased count is intentional for distinct responsibilities; moved
research/reporting code still exists elsewhere. Thresholds.wl falls from
5,536 to 614 lines; RunMatching.wl from 3,428 to a 21-line loader;
RunThresholdStage.wl from 1,793 to 175; numerical mass basis is split
into 955 scalar and 341 fermion lines. This is source organisation, not
a claim of newly completed physics.

- 106 function/class ASTs exactly unchanged across the parser, flavour,
  assembly, resume and mass-basis moves.
- Three native driver programs reconstructed exactly as explained above;
  lexical delimiter checks for all extracted files passed.
- All 16 synthetic UV-to-SMEFT benchmark CSV rows byte-identical.
- Independent B0bar check and factor-of-two projection check passed.
- Mixed CG source instrumentation and historical Y-only source SHA parity
  passed; these are static checks, NOT a native calculation.
- Portable source application tested outside the repository.
- 76 focused regression cases passed.
- Broad unittest suite: 503 cases, 499 passed, 3 skipped, 1 blocked by the
  pre-existing archived A(-4) source-digest mismatch noted below.
- Native wolframscript/Matchete unavailable; pytest unavailable. New
  Wolfram inert load smoke test provided but not executed here.
- Prior archived A(-4) T3Topology.wl source-digest mismatch remains blocked.
  No provenance or physics gate has been weakened.

## Local checks (PowerShell)
From the repository root:

```powershell
$env:PYTHONDONTWRITEBYTECODE = "1"
python -B -m unittest tests.test_matching_layout tests.test_organised_rge tests.test_numerical_consolidation tests.test_final_numerical_layout tests.python.test_general_d_m2_sequential_matching tests.python.test_general_d_m2_scalar_threshold
python -B solve.py --uv-demo all --summary-only --out "$env:TEMP/T3_matching_benchmark"
wolframscript -file .\tests\wolfram\TestMatchingModules.wl
```

Use fresh output directories for native reruns, and stop on archive provenance
failures. No commit or push is performed.
