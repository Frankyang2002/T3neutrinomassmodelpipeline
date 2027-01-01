# Validation target: consolidated architecture (v59)

## Objective and hard boundaries

Reduce the actively installed validation tree from 217 files to 135 (-82,
37.8%), maintaining useful independent mathematics and the production order:
UV -> integrate all BSM fermions -> scalar EFT1 -> integrate all BSM scalars ->
SMEFT. This is source organisation and retirement, not a new physics result.
No production Lagrangian, Numerical or RGE calculation is replaced. Report
imports are adjusted to the retained independent reference APIs. Source gates,
matching and RG conventions, test fixtures, saved outputs, native included
fragments, and physical/conditional status labels remain separate.

## Execution plan and achieved count

| Phase | Action and acceptance test | Active files |
|---|---|---:|
| 0 | Inventory every source by responsibility, callers, test references and command entry point | 217 |
| 1 | Merge 52 pairs by domain; preserve calculations, resolve symbol ownership, route old commands to retained functions | 165 |
| 2 | Retire seven isolated historical Python campaigns to a source archive, not the installed checkout | 158 |
| 3 | Merge 13 additional related reference owners, check dependency direction, scale and threshold command dispatch | 145 |
| 4 | Archive eight unreferenced historical native campaign drivers; remove two empty-of-API package markers | 135 |
| 5 | Parse sources, check imports and retained command aliases, run regression and deterministic parity, validate cumulative installation | 135 |

The target is an active-source budget, not a proof of smaller theoretical scope.
The archives contain exact original code and can reproduce retired campaigns
once restored to their original paths in a separate checkout. The active
dispatcher keeps callable modes for merged entry points; retired campaign
entry points are intentionally removed. Existing evidence with obsolete source
hashes must be regenerated; do not edit hashes to grant certification.

## Actual ownership and count

| Area | v58 | v59 | Reduction | Responsibility |
|---|---:|---:|---:|---|
| root | 3 | 3 | 0 | Dispatcher and guide |
| conventions | 37 | 24 | 13 | Independent group, spinor and basis conventions |
| lagrangian | 17 | 14 | 3 | Independent UV action, operator and quadratic audits |
| matching | 71 | 40 | 31 | Fermion and scalar boundaries, coefficient and hard/soft checks |
| rge | 55 | 32 | 23 | Independent beta, scalar background and Wilson validation |
| direct_uv | 14 | 8 | 6 | Independent full-mass broken-phase reference and certification |
| native | 20 | 14 | 6 | Standalone Matchete and RGBeta drivers and shared access |
| **Total** | **217** | **135** | **82** | |

## Consolidation rules

- Retain independent references even when production calculates the same quantity.
  Do not replace independent comparisons with self-comparisons.
- Preserve exact numerical/formal conventions, operator contractions, input
  checks and fail-closed source gating. Distinct names are used when the old
  modules contain different symbols (e.g. symbolic vs numerical hbar).
- Each surviving owner has one subject: mathematical reference, source
  validation, or driver for that subject. Some modules now exceed 1,000 lines;
  those contain multiple related algorithms and legacy entry modes. Prefer
  subsequent simplification of proven redundant branches over forced merges.
- A single dispatcher replaces the removed filenames. Use
  `python -B -m validation list` and `python -B -m validation run CHECK -- ARGS`.
  The D(-2) sequential reference uses the explicit fermion-stage alias before
  its scalar stage; merging files must never reverse the EFT order.
- Preserve standalone general native exports and all Matchete/RGBeta included
  source fragments. Archive narrowly scoped campaigns only where no active
  Python or Wolfram caller or test references their file.
- Preserve all output, including Reports/output. No cache-only deployment:
  source .py and .wl files remain directly inspectable; installer clears bytecode
  and removes empty folders.

## Every moved or merged source

Paths are relative to the project root. The right-hand side is the final owner,
including transitive moves. Original versions are in the retirement archive.
The transition ledger records original hashes and renamed symbols.

| Previous file | Final owner |
|---|---|
| `validation/conventions/couplings/basis.py` | `validation/conventions/couplings/portal_normalisation.py` |
| `validation/conventions/couplings/extra_quartic_source_v6.py` | `validation/conventions/couplings/named_hhss_projection.py` |
| `validation/conventions/group_theory/QuarticTensorAlgebra.py` | `validation/conventions/group_theory/quartic_basis_algebra.py` |
| `validation/conventions/group_theory/T3BCSU2ComponentEquivalence.py` | `validation/conventions/group_theory/bc_quartic_covariance.py` |
| `validation/conventions/group_theory/ValidateDirectWeinbergGroupFactors.py` | `validation/conventions/group_theory/c12_group_factors.py` |
| `validation/conventions/group_theory/ValidatePortalQuarticFactors.py` | `validation/conventions/group_theory/PortalQuarticFactors.py` |
| `validation/conventions/group_theory/YukawaGroupFactors.py` | `validation/conventions/group_theory/YukawaBetaGroupFactors.py` |
| `validation/conventions/spinor/a_minus4_connected_amplitude_gate.py` | `validation/conventions/spinor/a_minus4_boundary_verify.py` |
| `validation/conventions/spinor/b1_native_action_contract.py` | `validation/conventions/spinor/b1_matchete_weyl.py` |
| `validation/conventions/spinor/raw_llhh.py` | `validation/conventions/spinor/boundary.py` |
| `validation/direct_uv/BuildT3DirectOneLoopInputs.py` | `validation/direct_uv/runner.py` |
| `validation/direct_uv/native_amplitude_contract.py` | `validation/direct_uv/native_action.py` |
| `validation/direct_uv/native_uv_loop_reference.py` | `validation/direct_uv/core.py` |
| `validation/lagrangian/AuditFull16GeneralSymbolicPhysics.py` | `validation/lagrangian/cg_diagnostics.py` |
| `validation/lagrangian/GenerateGeneralScalarWLManifest.py` | `validation/lagrangian/UVScalarValidation.py` |
| `validation/matching/AuditT3SavedStudyScalarBoundaries.py` | `validation/matching/normalisation_checks.py` |
| `validation/matching/CheckT3All16SignedBaselinePortal.py` | `validation/matching/fixed_order_references.py` |
| `validation/matching/RunGeneralT3NumericalC5.py` | `validation/matching/NativeCoefficients.py` |
| `validation/matching/RunGeneralT3Observable.py` | `validation/matching/ReferenceContracts.py` |
| `validation/matching/RunT3BCMassEigenYukawaC5Handoff.py` | `validation/matching/scalar/MassBasisValidation.py` |
| `validation/matching/T3ExtendedC5ExpressionReduction.py` | `validation/matching/NativeExpressionChecks.py` |
| `validation/matching/T3RGAssistedExtendedC5.py` | `validation/matching/NativeExpressionChecks.py` |
| `validation/matching/T3SequentialBatchNumerics.py` | `validation/matching/ReferenceContracts.py` |
| `validation/matching/fermion/RunGeneralDMinus2Stage1.py` | `validation/matching/scalar/RunGeneralDMinus2ScalarThreshold.py` |
| `validation/matching/fermion/RunGeneralT3EFT1HardPoleAudit.py` | `validation/matching/fermion/NativeLaurent.py` |
| `validation/matching/fermion/RunT3All16IndexedLLSS.py` | `validation/matching/fermion/RunT3GeneralFThresholdBatch.py` |
| `validation/matching/fermion/RunT3BCMajoranaLLSSQuarticAudit.py` | `validation/matching/fermion/bc_majorana_llss.py` |
| `validation/matching/fermion/RunT3D2NativeLLSSAudit.py` | `validation/matching/fermion/CheckT3All16LLSSQuartic.py` |
| `validation/matching/fermion/RunT3GeneralMixedWilsonTensor.py` | `validation/matching/fermion/MixedFermionThreshold.py` |
| `validation/matching/fermion/T3A4NativeWilsonBridge.py` | `validation/matching/fermion/Aminus4ThresholdReference.py` |
| `validation/matching/fermion/bc_native_action.py` | `validation/lagrangian/bc_registered_cg.py` |
| `validation/matching/fermion/inventory.py` | `validation/matching/fermion/hard_matching.py` |
| `validation/matching/full_general_completion.py` | `validation/matching/RoughEvaluation.py` |
| `validation/matching/scalar/AnalyzeT3BCMatchingConventions.py` | `validation/matching/scalar/bc_mass_checks.py` |
| `validation/matching/scalar/GeneralT3EFTHandoffController.py` | `validation/matching/scalar/GeneralT3SpectrumThresholdAdapter.py` |
| `validation/matching/scalar/RunT3GeneralMatcheteMatching.py` | `validation/matching/fermion/reference_kernels.py` |
| `validation/matching/scalar/ScalarCoordinateReference.py` | `validation/matching/scalar/PhysicalClosureReference.py` |
| `validation/matching/scalar/VerifyA2BilinearNormalization.py` | `validation/matching/scalar/VerifySixT3SelfBilinearBatch.py` |
| `validation/matching/scalar/core.py` | `validation/matching/scalar/joint_scalar_source.py` |
| `validation/matching/scalar/fermion_boundary_bridge.py` | `validation/matching/scalar/adapter.py` |
| `validation/matching/scalar/majorana_renormalisable_matching.py` | `validation/matching/fermion/FiniteCorrections.py` |
| `validation/matching/scalar/potential_matching.py` | `validation/matching/scalar/bc_majorana_scalar.py` |
| `validation/matching/scalar/rough_input_builder.py` | `validation/matching/scalar/benchmark_inputs.py` |
| `validation/matching/scalar/source_tensors.py` | `validation/matching/scalar/joint_scalar_source.py` |
| `validation/rge/AuditT3BCNativeQuarticMassBasis.py` | `validation/rge/VerifyT3BCSU2Basis.py` |
| `validation/rge/background/BCScalarEFTBackground.py` | `validation/rge/background/ContinuousScalarReference.py` |
| `validation/rge/background/FermionThresholdHandoff.py` | `validation/rge/background/IntermediateEFTRunning.py` |
| `validation/rge/background/RunGeneralT3GeneralQuarticRGBeta.py` | `validation/rge/background/GeneralT3ScalarRGState.py` |
| `validation/rge/background/RunSourceAuditedBenchmark.py` | `validation/rge/background/runner.py` |
| `validation/rge/background/RunT3All16CoupledLLSS.py` | `validation/rge/background/runner.py` |
| `validation/rge/background/T3GeneralYukawaCoupledUV.py` | `validation/rge/background/GeneralT3CoupledUV.py` |
| `validation/rge/background/general_batch1_api.py` | `validation/rge/background/contracts.py` |
| `validation/rge/bc_quartic_invariants.py` | `validation/rge/native_quartic_action.py` |
| `validation/rge/c5_llss_mixing.py` | `validation/rge/wilson/SourceResponse.py` |
| `validation/rge/quartic_response.py` | `validation/rge/quartic_beta_reference.py` |
| `validation/rge/wilson/GeneralDMinus2RealTensor.py` | `validation/rge/wilson/DMinus2Running.py` |
| `validation/rge/wilson/GeneralT3WilsonPolynomialBatch.py` | `validation/rge/mixed_wilson_tensors.py` |
| `validation/rge/wilson/RunT3EFT1LLSSIsolation.py` | `validation/rge/wilson/ward_and_synthetic.py` |
| `validation/rge/wilson/RunT3GeneralOrderedWilsonTensor.py` | `validation/rge/wilson/RunT3GeneralWilsonBoundary.py` |
| `validation/rge/wilson/SourceBackedEFT1Batch.py` | `validation/rge/wilson/MasterBoundary.py` |
| `validation/rge/wilson/T3BCCoupledWilsonTensor.py` | `validation/rge/wilson/T3ExtendedSimultaneousEFT1.py` |
| `validation/rge/wilson/c5_mixing_workflows.py` | `validation/rge/wilson/FixedOrderWilsonReference.py` |
| `validation/rge/wilson/joint_threshold_state.py` | `validation/rge/background/GeneralT3ScalarRGState.py` |
| `validation/rge/wilson/rough_stream2.py` | `validation/rge/wilson/WilsonContracts.py` |
| `validation/rge/wilson/wilson_evolution.py` | `validation/rge/wilson/TransportReference.py` |

## Every archived source

| Previous file | Rationale |
|---|---|
| `validation/conventions/group_theory/PortalRecouplingDerivations.py` | Historical explicit recoupling derivation campaign, reproducible from original archive; active factor tables and tensor projection validation remain. |
| `validation/conventions/group_theory/ValidateRGBetaRecouplings.py` | Historical RGBeta recoupling diagnostic campaign; native geometry, quartic action and independent factor validations remain. |
| `validation/conventions/spinor/laurent_subtraction.py` | Historical raw source/pole campaign; active NativeLaurent, hard matching and raw LLHH source gates remain. |
| `validation/direct_uv/ReviewPhysicalCBCDIndependent.py` | Historical B/C Dirac alternative benchmark driver; general full-mass direct UV and independent native UV loop remain. |
| `validation/direct_uv/gaussian_amplitude.py` | Historical conditional Gaussian first-threshold amplitude batch; canonical first-threshold and direct full-mass loop references remain. |
| `validation/direct_uv/portal_and_mixing.py` | Historical provisional source portal/mixing dictionary audit without active consumers; source-gated direct UV certification and native component checks remain. |
| `validation/lagrangian/ExportT3DirectUVHiggsPortalCG.wl` | Standalone historical portal CG export; general registered CG and scalar tensor exporters remain. |
| `validation/matching/RunT3A4NativeWeakBasisAudit.wl` | Standalone A(-4) weak-basis campaign; archived exact source witness. |
| `validation/matching/fermion/RunT3All16GeneralLLSSQuartic.py` | Historical alternative all-16 benchmark controller; retained independent indexed LLSS, quartic, D2, BC and Wilson reference checks. |
| `validation/native/matchete/RunLOExtraQuarticCGExport.wl` | Historical V6 source campaign; general UV CG and scalar tensor exports remain. |
| `validation/native/matchete/RunPhysicalA0NativeScalarQuadratic.wl` | Standalone A(0) quadratic witness; general quadratic diagnostics and six-model driver remain. |
| `validation/native/matchete/RunPhysicalCBCDNative.wl` | Historical four-model native extraction campaign; archived exact source. |
| `validation/native/matchete/RunT3A4NativeLorentzTree.wl` | Standalone A(-4) tree source benchmark; archived exact source. |
| `validation/native/matchete/RunT3A4NativeWeinbergMatch.wl` | Standalone A(-4) live benchmark; general source audit and matching drivers remain. |
| `validation/native/matchete/ThreeModelWeylProbe.wl` | Standalone three-model historical Feynman-rule witness; archived exact source. |
| `validation/rge/__init__.py` | Empty-of-API marker; namespace package with no exported names. |
| `validation/rge/background/__init__.py` | Empty-of-API marker; namespace package with no exported names. |


## Acceptance and stopping rule

- 135 files in `validation/`, comprising 100 Python, 29 Wolfram, four JSON
  contracts and two Markdown documents; active source archives are **outside**
  the installed project structure.
- All 376 discoverable unittest cases retained: 375 pass, one skip. The 30
  pytest-dependent test modules require pytest and were not run in this
  environment.
- 24 existing source/loop/strict EFT/Wilson/spinor records and 26 focused
  direct-UV, rotation and source-reference records, byte-identical to v58.
  These are deterministic/synthetic or saved-format parity checks, not live
  Matchete or RGBeta certification.
- No active WL fragment was rewritten during this phase. The eight retired WL
  standalone scripts can be restored from the archive. A live native run
  remains required on a machine with WolframScript, Matchete and RGBeta.
- Retain the 135-file target as a stopping point; further reducing validation
  merely to hit another arbitrary count would risk losing independent
  checks or creating oversized files. The next work should be versioned
  verification, not additional file-count reduction.

## Local install

The cumulative ZIP contains full replacement sources, the installer and
manifest, plus recoverable original sources. See its INSTALL.txt. Its manifest
gives the intended project path of every replacement and deletion. Preview
the installer first and check any local edits or conflicts. Never use
--clear-output unless intentionally removing generated evidence.

## Recorded execution results

- 92/92 validation modules import as the first requested validation module in
  separate Python interpreters, avoiding false success caused by import ordering.
- All retained former CLI aliases resolve to callable functions; registry lists
  144 command identifiers (156 previously, 12 retired executable campaigns).
- The two D(-2) stage help commands resolve to different parsers, preserving the
  all-fermion first threshold and scalar second threshold.
- Cumulative installer preview, apply and repeat-apply tested from both the
  v58 source tree and the original main snapshot; installed validation trees
  are byte-identical to the target. Both generated-output roots preserved;
  project bytecode and empty directories removed.
- Final repository inventory (excluding caches, .git and generated outputs):
  608 active files, down from 689; 351 executable files, down from 433.
  Validation executable source lines: 89,081, down from 95,303.
