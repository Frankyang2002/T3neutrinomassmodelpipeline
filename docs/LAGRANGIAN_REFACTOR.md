# Lagrangian consolidation (December 2026)

Base: the main tree `988ec5b96cc53ccfcfedea28324b5c6bf682fd64`. The prior cleanup ZIP supplied the exact Git blobs for the 2,307 non-audit files. This revision is a local source refactor, not a new physics certification.

## Results

The Lagrangian directory has 80 tracked Python/Wolfram source files instead of 105 (32,801 instead of 51,902 source lines, 1,382,007 instead of 2,274,884 bytes). It is not a new repository: replace affected files and remove the obsolete paths directly in the existing working tree. No Git push/branch change is required. The 16-model catalogue, input conventions, shared Lagrangian builders, and numerical solver package remain unchanged.

The intended production sequence is UV → integrate all heavy fermions at MF → scalar EFT → integrate all heavy scalars at MS → SMEFT. Simultaneous all-heavy continuation and separate X/Y integrations are explicitly diagnostic modes only.

## Consolidated implementations

| New/current file | Retired file(s) | Selection |
|---|---|---|
| `Lagrangian/EvaluateC5.wl` | `EvaluateGeneralC5Channels.wl`, `EvaluateGeneralC5Numerically.wl` | points JSON `evaluation_mode: all/selected`; legacy schemas inferred |
| `Lagrangian/MixedMassBasis.wl` | `RunGeneralT3MassEigenMatchete.wl`, `RunGeneralT3MassEigenOneLoop.wl`, `RunGeneralT3FermionFirstEFT1Tree.wl`, `RunGeneralT3FermionFirstEFT1OneLoop.wl` | first positional argument `basis`, `direct`, `fermion-tree`, `fermion-loop`, then original input and output |
| `Lagrangian/RunThresholdStage.wl`, `Lagrangian/RunMatching.wl` | `RunThresholdStageEFT1Wilson.wl`, `RunT3EFT1WilsonStageLauncher.wl` | contracted Wilson metadata opt-in; default unchanged |
| `Lagrangian/RunT3GeneralOrdinaryScalarHard.wl` | `RunT3GeneralOrdinaryScalarHardBatch5.wl` | optional sixth argument `baseline` (default) or `extended`; separate inventory/count checks preserved |
| `Lagrangian/MixedScalarThresholdDiagnostics.wl` | `RunT3BCYOnlyCanonicalReconstruction.experimental.wl`, `RunT3BCXYNativeFollowup.experimental.wl`, `RunT3BCXFromSavedY.experimental.wl`, `RunT3BCFullEFT1Residual.experimental.wl`, `RunT3BCNativeCGEquivalence.experimental.wl` | first positional argument `canonical`, `xy`, `fresh-x`, `residual`, `native-cg`, then original parameter/tree/output paths |
| `Lagrangian/Runner.py` | `MatchingResults.py`, `ModelValidation.py`, `WolframRunner.py` | same public functions; all implementation retained as Python source |

The existing Python entry points (including tree vs one-loop runners, ordinary scalar batch scripts, B/C diagnostics, and `pipeline.py`) retain their commands. Their internal calls select the merged Wolfram modes. The separate scalar diagnostic retains the source-defined canonical-reassembly and exact native CG checks. It explicitly refuses to fall through to Y matching from residual or fresh-X modes.

The generated `Lagrangian/RunT3BCYOnlyMatching.experimental.wl` is now untracked/ignored; the existing strict generator in `Numerical/experimental/T3BCYOnlyMatcheteBuilder.py` recreates its exact original text. The general scalar-threshold source and generator are retained.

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
python Lagrangian/UVScalarValidation.py closure --self-test
python Lagrangian/UVNativeValidation.py triplet --self-test
python Lagrangian/YukawaValidation.py normalization --self-test
```

The eleven retained Python validation self-tests were executed in the
consolidated layout. The final test module includes direct self-tests,
CLI dispatch checks, current/legacy evidence negative controls, and
native source-level initialization checks. Native Wolfram/Matchete/RGBeta
execution and full regression testing of phase 2 still require the local
environment (pytest became unavailable in the refactor session). Source
hashes of moved native drivers must be regenerated for current-source
certificates. Do not rewrite archived provenance.
