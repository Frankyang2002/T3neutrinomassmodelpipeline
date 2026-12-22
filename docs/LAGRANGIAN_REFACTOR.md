# Lagrangian consolidation (December 2026)

Base: the main tree `988ec5b96cc53ccfcfedea28324b5c6bf682fd64`. The prior cleanup ZIP supplied the exact Git blobs for the 2,307 non-audit files. This revision is a local source refactor, not a new physics certification.

## Results

The Lagrangian directory has 80 tracked Python/Wolfram source files instead of 105 (32,801 instead of 51,902 source lines, 1,382,007 instead of 2,274,884 bytes). It is not a new repository: replace affected files and remove the obsolete paths directly in the existing working tree. No Git push/branch change is required. The 16-model catalogue, input conventions, shared Lagrangian builders, and numerical solver package remain unchanged.

The intended production sequence is UV → integrate all heavy fermions at MF → scalar EFT → integrate all heavy scalars at MS → SMEFT. Simultaneous all-heavy continuation and separate X/Y integrations are explicitly diagnostic modes only.

## Consolidated implementations

| New/current file | Retired file(s) | Selection |
|---|---|---|
| `Numerical/matching/EvaluateC5.wl` | `EvaluateGeneralC5Channels.wl`, `EvaluateGeneralC5Numerically.wl` | points JSON `evaluation_mode: all/selected`; legacy schemas inferred |
| `Lagrangian/matching/MixedMassBasis.wl` | `RunGeneralT3MassEigenMatchete.wl`, `RunGeneralT3MassEigenOneLoop.wl`, `RunGeneralT3FermionFirstEFT1Tree.wl`, `RunGeneralT3FermionFirstEFT1OneLoop.wl` | first positional argument `basis`, `direct`, `fermion-tree`, `fermion-loop`, then original input and output |
| `Lagrangian/matching/RunThresholdStage.wl`, `Lagrangian/matching/RunMatching.wl` | `RunThresholdStageEFT1Wilson.wl`, `RunT3EFT1WilsonStageLauncher.wl` | contracted Wilson metadata opt-in; default unchanged |
| `Lagrangian/RunT3GeneralOrdinaryScalarHard.wl` | `RunT3GeneralOrdinaryScalarHardBatch5.wl` | optional sixth argument `baseline` (default) or `extended`; separate inventory/count checks preserved |
| `Lagrangian/MixedScalarThresholdDiagnostics.wl` | `RunT3BCYOnlyCanonicalReconstruction.experimental.wl`, `RunT3BCXYNativeFollowup.experimental.wl`, `RunT3BCXFromSavedY.experimental.wl`, `RunT3BCFullEFT1Residual.experimental.wl`, `RunT3BCNativeCGEquivalence.experimental.wl` | first positional argument `canonical`, `xy`, `fresh-x`, `residual`, `native-cg`, then original parameter/tree/output paths |
| `Lagrangian/matching/Runner.py` | `MatchingResults.py`, `ModelValidation.py`, `WolframRunner.py` | same public functions; all implementation retained as Python source |

The existing Python entry points (including tree vs one-loop runners, ordinary scalar batch scripts, B/C diagnostics, and `pipeline.py`) retain their commands. Their internal calls select the merged Wolfram modes. The separate scalar diagnostic retains the source-defined canonical-reassembly and exact native CG checks. It explicitly refuses to fall through to Y matching from residual or fresh-X modes.

The generated `Lagrangian/RunT3BCYOnlyMatching.experimental.wl` is now untracked/ignored; the existing strict generator in `research/experimental/T3BCYOnlyMatcheteBuilder.py` recreates its exact original text. The general scalar-threshold source and generator are retained.

## Retired one-off diagnostics

These standalone research investigations had no incoming executable source references in the current tree. They are deliberately removed rather than relocated. They are no longer supported manual entry points. Their historical results and Git history are not changed. This is a maintenance decision; it is not a proof that their diagnostic computations were identical to newer checks.

- `Lagrangian/CheckAminus4PortalCGSymmetry.wl`
- `Lagrangian/ProbeAminus4HermitianPortal.wl`
- `Lagrangian/TraceAminus4PortalGreens.wl`
- `Lagrangian/TraceAminus4PortalRetention.wl`
- `Lagrangian/TestAminus4HermitianPortalProduction.wl`
- `Lagrangian/RunGeneralFermionAudit.wl`
- `Lagrangian/RunGeneralFermionStaticAudit.py`
- `Lagrangian/RunT3CombinedUVAudit.wl`
- `Lagrangian/studies/AnalyzeGeneralC5.wl`
- `Lagrangian/studies/RunWorkerCRestrictedDMinus2Finite.wl`

The remaining native UV closure, spinor normalization, mass-basis, scalar-pole and operator-ledger diagnostics implement independent checks and are not deleted merely because they are manually invoked. Historical documentation and saved provenance may refer to retired paths; these are historical records, not live entry points. Existing saved evidence whose source hashes refer to old variants must be regenerated to pass current-source preflight. Do not rewrite archived fingerprints.

## Verification

Run from the existing repo root after applying the package:

```powershell
python -m pytest -q tests
python pipeline.py inventory --all
python pipeline.py symbolic --self-test
python solve.py --uv-demo all --compare --summary-only --out runs/lagrangian_refactor_check
```

Native Matchete/RGBeta matching has **not** been rerun by the refactor environment. The optional Wolfram-only C5 regression runs both evaluator modes when wolframscript is present. Native regeneration is needed before reusing old hash-locked certification data. No new operator, threshold, RGE, or normalization is certified.

## Phase 2: UV, Yukawa and native registry validation

The first phase statistics above are retained as historical measurements.
The current layout is **65** Lagrangian source files, **32,056** source lines,
and **1,351,156** source bytes, down from 105 / 51,902 / 2,274,884 on main.
The cumulative package applies either to the original main source or to the
first-phase cleanup, and does not change production physics or push to GitHub.

### New validation commands

Each row names the complete replacement file and its mode. All retained
Python modes accept their previous options after the mode (for example,
`--self-test`, `--all`, and mode-specific saved-evidence options).
Existing saved report paths are retained; no claims of full physical
normalization, native Ward identity, or matching certification are added.

| Removed standalone Python script (.py) | Replacement (relative to Lagrangian) | Mode |
|---|---|---|
| RunT3UVClosureStage | UVScalarValidation.py | closure |
| RunT3UVFinalEvidence | UVScalarValidation.py | evidence |
| RunT3UVExactEquivalence | UVScalarValidation.py | exact |
| RunT3UVNativeBridge | UVNativeValidation.py | cg |
| RunT3UVTripletBridgeGate | UVNativeValidation.py | triplet |
| RunT3UVSymbolicClosure | UVNativeValidation.py | symbolic |
| RunT3A0DiracMassWard | UVNativeValidation.py | dirac-mass |
| RunT3YukawaComponentWard | YukawaValidation.py | ward |
| RunT3YukawaNormalizationBridge | YukawaValidation.py | normalization |
| RunT3YukawaA0ActionBridge | YukawaValidation.py | action |
| RunT3YukawaSpinorPhaseBridge | YukawaValidation.py | spinor |

| Removed standalone Wolfram script (.wl) | Replacement (relative to Lagrangian) | Mode |
|---|---|---|
| RunT3UVNativeBridge | NativeUVValidation.wl | cg |
| RunT3YukawaExtraCGExport | NativeUVValidation.wl | extra-cg |
| RunT3UVZ2TermAudit | NativeUVValidation.wl | z2 |
| RunT3YukawaSpinorPhaseNative | NativeUVValidation.wl | spinor |
| RunT3YukawaRGBetaNormalizationProbe | NativeRGBetaValidation.wl | normalization |
| RunT3RGBetaTripletCoordinateProbe | NativeRGBetaValidation.wl | triplet |
| RunT3A0DiracMassRGBetaNative | NativeRGBetaValidation.wl | dirac-mass |

The shared Matchete driver loads the package before its symbols are parsed;
it centralizes model/flag validation and native CG extraction. The RGBeta
driver centralizes package loading and strict registry-key lookup.
Native modes run in separate kernels. The production fermion-first matching
path remains unchanged. In-repo callers now pass the mode before the
original native arguments.

### Removed historical registration probe

`RunT3RGBetaExtraYukawaBridge.py` and its corresponding `.wl` are retired.
The old Python source guard fails on the current model because it requires
the **absence** of y1Conj/y2Conj in production source. The current production
helper `T3RGBetaAddGeneralFermionYukawas` implements optional extra
registration. The normalization mode now invokes that helper in its isolated
kernel rather than duplicating AddYukawa. It captures registry counts,
native invariant inputs and equality to the baseline invariant as well as
the existing prefactors, so A(0) action validation can use the new combined
native witness. Legacy prefactor-only reports still require the independent
archived extra-Yukawa report. No evidence check is replaced with a hard-coded
success status, and native Ward verification is explicitly unclaimed.

### Verification

```powershell
python -m pytest -q tests
python pipeline.py inventory --all
python pipeline.py symbolic --self-test
python validation/lagrangian/UVScalarValidation.py closure --self-test
python validation/lagrangian/UVNativeValidation.py triplet --self-test
python validation/lagrangian/YukawaValidation.py normalization --self-test
```

The eleven retained Python validation self-tests were executed in the
consolidated layout. The final test module includes direct self-tests,
CLI dispatch checks, current/legacy evidence negative controls, and
native source-level initialization checks. Native Wolfram/Matchete/RGBeta
execution and full regression testing of phase 2 still require the local
environment (pytest became unavailable in the refactor session). Source
hashes of moved native drivers must be regenerated for current-source
certificates. Do not rewrite archived provenance.

## Phase 3: D(-2) and remaining native validation

The physical F-only threshold and scalar-only threshold are still separate.
The saved-EFT D(-2) C5 diagnostics share `validation/lagrangian/C5Diagnostics.wl`.
The orchestrator invokes each mode in a fresh kernel and validates the expected
report. None of the C5 modes re-match the theory.

| Retired standalone driver suffix (RunGeneralDMinus2...) | C5 mode |
| --- | --- |
| FixedOrderComponents | components |
| C5FlavourStructureAudit | operator_structure |
| RunningSymmetryAudit | running_symmetry |
| C5FlavourAssemblyCandidate | candidate_assembly |
| C5NormalizationReference | warsaw_reference |
| C5RoughBenchmark | benchmark |
| C5PoleCancellationAudit | exact_pole |

Call modes using the common Python entry point:
```powershell
python -X utf8 -m research.matching.self_bilinear.RunGeneralDMinus2SequentialMatching --help
python -X utf8 -m research.matching.self_bilinear.RunGeneralDMinus2SequentialMatching --stage benchmark --inspect-only
python -X utf8 -m research.matching.self_bilinear.RunGeneralDMinus2SequentialMatching --stage benchmark
```
The manual mode allows the old diagnostic/provisional statuses; the sequential
pipeline retains its stricter report gates. The summary marks physical
normalization and complete SMEFT certification as false. To rerun the entire
sequential chain, omit --stage. The output report names are unchanged.

The full-scalar-loop probe duplicated the sequential scalar driver, so its
standalone WL and Python entry point are removed. Two older incomplete-EFT
experiments (ExactBSMProbe and CanonicalCoreProbe) are retired. Retained
`RunGeneralDMinus2ScalarThreshold.wl` supports the distinct profiling workflow.

Additional native validation:
- `NativeBilinearValidation.wl OUTPUT.json A|D|E -2|0` (the six-model batch);
  `NativeBilinearValidation.wl legacy-a2 OUTPUT.json` (original A(-2) report
  schema, same native tensor extraction). The two former native tensor
  entry points are removed.
- `NativeSpinorValidation.wl a4 OUTPUT.json` or
  `NativeSpinorValidation.wl bc-majorana OUTPUT.json`. Shared native load;
  the original model-specific abstract algebra checks and certification
  limits remain. The isolated four-doublet CG diagnostic stays separate.
- `research/orchestration/FastC5.py` is the implementation for both refits;
  the two identical FastLambda compatibility imports are retired.

Native kernels have not been available for the cleanup verification. Source
checks and synthetic contract tests do not substitute for native matching.
Historical output and archived provenance remain unchanged.


## Phase 4: physical mass-basis routing

Current paths take precedence over the historical mode tables above. The
native implementation remains editable. The common Python entry points are
`Lagrangian/matching/Runner.py` and `pipeline.py`.

| Current source | Protocol |
| --- | --- |
| Lagrangian/matching/Thresholds.wl | fermion, fermion-real-singlet, scalar-ordinary, scalar-real-singlet, scalar-real-singlet-profile |
| Lagrangian/matching/MixedMassBasis.wl | basis, direct, fermion-tree, fermion-loop, joint, canonical, xy, fresh-x, residual, native-cg |
| Lagrangian/matching/RunT3FullGeneralTwoThresholdNative.wl | Existing A(-4) and D(-2) full native continuation, original command protocol |
| validation/lagrangian/UVBuildDiagnostics.wl | build, quadratic, quartic |
| validation/lagrangian/NativeUVValidation.wl | cg, extra-cg, z2, spinor, bilinear, legacy-a2, a4, bc-majorana |

`native_scalar_basis(model)` classifies all 16 points using the scalar
representations and hypercharges: eight ordinary, six self-bilinear, and
two mixed-complex. `native_threshold_route` and `native_threshold_command`
select the existing backend and validate CLI argument counts. The generic
F-only route covers all 16. The ordinary and mixed-complex scalar routes
are implemented but not newly native-certified. A generic self-bilinear
split-real scalar continuation is not established: the common route
raises NotImplementedError. D(-2)'s existing phase-resolved WXF handoff
requires the explicit phase-resolved flag at both thresholds (one loop).
The independent A(-4) and D(-2) full native continuations remain available.
This is not a proof of full one-loop sequential matching for all 16 models.

`T3ModelMatching.py` is folded into Runner.py; shared B/C mass basis and
scalar registry code is factored. The experimental Y-only source generator
reproduces the former standalone program byte for byte; it is not a
production threshold. Five orphaned/manual audit studies are retired.
The ordinary hard-scalar launchers are merged into
`research/orchestration/benchmarks/RunT3GeneralOrdinaryScalarHard.py` with batch choices baseline,
extended, and all. Exact-hash UV sources used by certification gates are
left intact.

Native diagnostic paths moved from Lagrangian into validation/lagrangian;
see [LAGRANGIAN_VALIDATION_MOVES.json](LAGRANGIAN_VALIDATION_MOVES.json).
NativeBilinearValidation and NativeSpinorValidation are now modes of
NativeUVValidation, not independent scripts. Historical output files and
source-fingerprint reports are not rewritten. Regenerate evidence from the
new source when needed.

From the repository root:

```powershell
python -X utf8 -m research.matching.workflows.RunT3GeneralFThresholdBatch --all --loop-order 1 --preflight
python -X utf8 -m research.orchestration.benchmarks.RunT3GeneralOrdinaryScalarHard --batch all --preflight-only
python -X utf8 -m research.matching.self_bilinear.RunGeneralDMinus2SequentialMatching --help
python -X utf8 -m validation.lagrangian.UVScalarValidation closure --self-test
```

Phase 4: 54 -> 24 Lagrangian Python/Wolfram sources plus 12 separately
classified validators (36 combined; 18 genuinely eliminated).
Static and synthetic regressions cannot replace live Matchete/Wolfram
verification. The native mass-basis matching was not run in this environment.


## Phase 5: shared mass basis, retired old studies, organized matching

Current source locations: [LAGRANGIAN_MATCHING_MOVES.json](LAGRANGIAN_MATCHING_MOVES.json).
Old pilot drivers and their dedicated launchers/tests are listed in
[RETIRED_MATCHING_STUDIES.json](RETIRED_MATCHING_STUDIES.json). Historical
reports and their data readers are unchanged; old study outputs cannot
be regenerated by their retired commands. Use Git history if historical
reproduction is needed. The worker3 normalization audit retains its
historical source paths and recorded blob IDs; do not treat them as
new source certification.

* `Lagrangian/matching/MassBasis.wl`: select the neutral real scalar from
  representations/hypercharges, absorb the self-bilinear in split masses,
  register eigenfields and rotate evaluated fields (including Hermitian
  conjugates). Light eigenfields are used for F-only matching, Heavy for
  the direct reference. The real-phase restriction remains.
* `Lagrangian/matching/Thresholds.wl direct-self OUT CLASS ALPHA`: old
  standalone real-self one-scale reference, using the same mass-basis
  helper as F-first matching. Not the sequential EFT prediction.
* `Lagrangian/matching/RunMatching.wl`: shared exact indexed-F tree Wilson
  contraction with extra-Yukawa orientation 0/1/2, extracted from the old
  pilot and used by both specialised legacy continuations. Counts of
  contracted terms and boundary verification remain caller-specific.
* `Lagrangian/matching/MixedMassBasis.wl`: retained mixed-complex
  eigen-doublet CG/tensor transport and physical matching, since it uses
  a different native registry from the real-split route. The Y-only
  diagnostic's generated source is unchanged except for UV model
  location; no Y-only route is introduced into production.
* `Lagrangian/matching/RunT3FullGeneralTwoThresholdNative.wl`: still handles
  only existing A(-4)/D(-2) NF3 source schemas. Its shared contraction
  no longer duplicates model-specific indexed Yukawa logic. Its remaining
  scalar registry/reconstruction and explicit source guards are retained,
  not falsely generalized or certified for all 16.
* `Numerical/matching/EvaluateC5.wl` and
  `Numerical/matching/RunT3FullGeneralNativeC5Numerics.wl`: numerical
  evaluation, not UV matching.

The general sequence remains UV -> all BSM fermions -> scalar EFT ->
all BSM scalars -> SMEFT. Source reuse gates include the new mass-basis
helper where the F-only source fingerprints are checked. Historical
evidence and its hashes are not altered. Live native matching was not
executed in the cleanup environment; reproduce current evidence locally.

```powershell
python -X utf8 -m research.matching.workflows.RunT3GeneralFThresholdBatch --all --loop-order 1 --preflight
python -X utf8 -m research.matching.workflows.RunT3GeneralMatcheteMatching --help
python -X utf8 -m pytest -q tests
```

## Phase 6: model-derived scalar-threshold reconstruction

The sequence is unchanged: UV -> all heavy fermions -> scalar EFT ->
all physical heavy scalars together -> SMEFT. No native threshold command
or output schema is retired in this phase.

The common `MassBasis.wl` helper now supplies:

* `T3ScalarThresholdSpec`: computes the surviving fields and exact
  physical mass symbols from the model and explicitly selected EFT1 basis.
  Ordinary: two original complex fields. Split-real: the unaffected complex
  field plus two real components of the neutral scalar. D(-2) R/I is a
  separate phase-resolved schema, not interchangeable with minus/plus.
* `T3RestoreScalarThresholdRegistry`: reconstructs only these heavy scalar
  fields after the UV registry has been built; the integrated F remains
  absent. The original coupling/field registration sequence is preserved.
* `T3ScalarMassOrder`: changes only the exact unindexed scalar mass symbols'
  EFT-order label (1 -> 0, or reverse for the audit). Never changes mass
  values, flavour indices, other couplings, or the saved F boundary.
* `T3RestoreSeedCGs`: common RawJSON CG transport; missing records are restored
  from the exact recorded tensor and inspected for presence. WXF registry
  transport in the fresh-threshold worker remains a separate contract.
* `T3MissingCGNames`: scans the evaluated EFT1 expression objects. The former
  HoldComplete[localVariable] scans could hold only the variable name,
  so they did not reliably inspect the expression's tensor inventory.

Used by ordinary, phase-resolved D(-2) and its profiler in Thresholds.wl
and the existing A(-4)/D(-2) three-flavour native continuation.
A/D source-content, mass-promotion, finite-output and one-loop safeguards
are retained. B/C(-1) requires its separate mixed-doublet tensor rotation
and joint scalar backend. No generic split-real scalar matching route is
enabled by this reconstruction helper alone; the six neutral self-bilinear
models still need their actual native EFT1 handoffs validated individually.

The 18 source-file count is unchanged. The aim is shared reconstruction,
not artificial file-count reduction. No UV Lagrangian, RG equation,
numerical algorithm or archived evidence was replaced. Native matching
was not run in this environment (no WolframScript), and the Python pytest
runner was not installed. Five unittest static contracts and ten independent
static/source-contract functions passed; the 16-model synthetic UV demo
with strict comparison produced identical Phase 5 CSV/JSON and mass output.
The ordinary native smoke preflight is blocked by absent saved F-boundary
files; those must be regenerated locally, not invented.

From the repository root:

```powershell
python -X utf8 -m pytest -q tests/test_lagrangian_consolidation.py tests/test_t3_scalar_physical_threshold_static.py tests/test_main_layout.py
python solve.py --uv-demo all --compare --summary-only --out runs/phase6_check
```

The optional Wolfram-only tests exercise inert-head basis classification,
mass-order promotion and missing-CG transport with no Matchete dependency.
Passing them is not live Matchete certification.

### Phase 6 historical file map (18 sources)

| Path relative to Lagrangian | Role |
| --- | --- |
| model/T3ModelCatalog.wl | Allowed models, quantum numbers and hypercharges |
| model/T3Fields.wl | T3 field, coupling, flavour and heavy/light registration |
| model/SU2Invariants.wl | SU(2) representations and invariant CG tensors |
| model/LagrangianBuilder.wl | UV assembly and validation |
| interactions/T3Topology.wl | Topology Yukawa, mixing and additional Yukawa vertices |
| interactions/ScalarPotential.wl | Ordinary scalar self, portal and cross interactions |
| interactions/GeneralScalarOperators.wl | Extended scalar operator enumeration and tensor basis |
| interactions/GeneralScalarVerifiedQuartics.wl | Independent expected per-model quartic structures |
| interactions/ExportUVCGRegistry.wl | Native UV CG export for RGE group factors |
| matching/MassBasis.wl | Real-scalar mass rotations and model-derived scalar reconstruction |
| matching/MixedMassBasis.wl | Mixed-complex B/C eigen-doublet backend and diagnostics |
| matching/RunMatching.wl | Matching, sequential orchestration and Weinberg extraction |
| matching/RunThresholdStage.wl | Fresh-kernel single-threshold worker and inherited EFT transport |
| matching/Thresholds.wl | Shared native drivers, including generic F-first and ordinary scalar |
| matching/RunT3FullGeneralTwoThresholdNative.wl | Existing specialised A(-4)/D(-2) three-flavour continuations |
| matching/RunModel.wl | Wolfram command-line model runner and export |
| matching/Runner.py | Python model validation, native launch and routing |
| matching/PhysicsNotation.wl | Readable physics/LaTeX rendering |

## Phases 7–10: final Lagrangian consolidation (14 sources)

The production scalar sector now has one source, `interactions/ScalarPotential.wl`.
It builds the ordinary interactions and symmetry-allowed extensions. The
quartic selection and expected contraction counts are generated from symmetric
SU(2) weight polynomials using multiplicity n(0)-n(2), rather than from a
model lookup table. The original independently generated table is retained only
as `validation/lagrangian/fixtures/GeneralScalarVerifiedQuartics.wl` for audits.
Quadratic handling, opt-in flags, coupling names and the native CG construction
remain unchanged.

`matching/MassBasis.wl` contains both the split-real rotation and the
mixed-complex transport and tensor reconstruction. `T3ScalarBasisKind`
classifies the representation and hypercharge pattern. The existing B/C
doublet schema and D(-2) phase-resolved boundary are still distinct contracts;
classification is not a claim that every basis has a complete finite EFT.

`matching/Thresholds.wl` is the sole native threshold workflow entry point.
The mixed modes retain their CLI arguments. Single-scalar/canonical/native-CG
diagnostics are dispatched to `validation/lagrangian/MixedThresholdDiagnostics.wl`.
The former specialised three-flavour continuation is invoked with
`native-soft OUT_DIR A_-4|D_-2 [A_REUSE_F_DIR]`. It is an explicit partial
diagnostic: it preserves both previously implemented soft calculations and
the failure/status gates for missing hard inheritance and Wilson running.
No physical completion is inferred from consolidation.

| File (relative to Lagrangian/) | Responsibility |
| --- | --- |
| model/T3ModelCatalog.wl | Model quantum numbers and representation rules |
| model/T3Fields.wl | Register fields, flavour indices, masses, couplings |
| model/SU2Invariants.wl | SU(2) representations and invariant tensors |
| model/LagrangianBuilder.wl | Assemble and validate UV Lagrangian |
| interactions/T3Topology.wl | Topology Yukawas, mixing and extra Yukawas |
| interactions/ScalarPotential.wl | All scalar operator families and independent contractions |
| interactions/ExportUVCGRegistry.wl | Export native CG tensors for RGE group factors |
| matching/MassBasis.wl | Ordinary, split-real and mixed-complex mass bases and registry transport |
| matching/RunMatching.wl | Matching primitives and Weinberg extraction |
| matching/RunThresholdStage.wl | Fresh-kernel single-threshold worker |
| matching/Thresholds.wl | Dispatch native threshold workflows by boundary and mode |
| matching/RunModel.wl | CLI UV model build and export |
| matching/Runner.py | Python validation, native command launch and routing |
| matching/PhysicsNotation.wl | Human-readable physics and LaTeX |

Validation commands:

```powershell
python validation/lagrangian/GenerateGeneralScalarWLManifest.py --check
python -X utf8 -m validation.lagrangian.UVScalarValidation closure --self-test
wolframscript -file validation/lagrangian/CheckScalarOperatorEnumeration.wl
python -X utf8 -m pytest -q tests/test_lagrangian_consolidation.py tests/test_main_layout.py tests/test_t3_scalar_physical_threshold_static.py
python solve.py --uv-demo all --compare --summary-only --out output/cleanup_validation
```

The Python independent closure and all-model synthetic demo can run without
Matchete. A live Wolfram/Matchete run is required to establish new current-source
native matching evidence. Historical hashes remain historical, not new
certificates. Numerical parameter schemas and the two-threshold EFT order are
unchanged.
