# Validation reference consolidation

Production physics ownership and EFT order are unchanged: UV -> integrate out ALL heavy fermions -> EFT1 with both heavy scalars -> integrate out ALL heavy scalars jointly -> SMEFT. The source validation and independent direct UV amplitude remain distinct. No new physical C5 certification is implied.

## Active source counts

Counts include executable Python, Wolfram, PowerShell and shell source files (including tests), excluding runtime output and dependency environments. They are not ZIP entry counts. Historical source archives are not installed.

| Area | Before | After | Removed |
| --- | ---: | ---: | ---: |
| validation/matching | 144 | 118 | 26 |
| validation/rge | 149 | 116 | 33 |
| validation/conventions | 72 | 61 | 11 |
| validation/lagrangian | 26 | 23 | 3 |
| validation/direct_one_loop | 13 | 8 | 5 |
| validation/(root) | 1 | 1 | 0 |
| **Validation total** | **405** | **327** | **78** |
| **Repository executable source files** | **823** | **745** | **78** |
| Executable lines | 215993 | 214227 | 1766 |

The active validation count drops by 19.3%, and the repository executable-file count by 9.5%. The source line count decreases more modestly because independent calculations are retained. The originally discussed estimate of about 219 validation sources was too aggressive for a source-preserving refactor: reaching it requires further verified common physics abstractions or knowingly removing additional unique conditional/native references. No opaque loader, compiled Python, or replacement dummy is used.

## Responsibility and retirement

- Direct UV: charge_inventory.py owns component support, SU(2) weight spectra and necessary charge selection; charge_basis.py owns generator algebra, CG covariance and charge-resolved contractions. The independent broken-phase amplitude core and comparison remain separate. The old component-index contraction experiment is archived.
- Lagrangian: combine related CG and mass-basis checks. Keep separately executed native Wolfram probes and the independent scalar-operator fixture since the Wolfram kernel could not be rerun.
- Matching: shared reference files by mathematical responsibility, including native A4 running, B/C scalar and LLSS checks, D2 LLSS vertices, source-tensor assembly, fixed-order/bridge interfaces and joint scalar snapshot checks. Original independent criteria and source-gating are retained.
- RGE: group gauge/quartic, C5-LLSS mixing, source response, Wilson tensor/projection, registry-census, real-action and pole/finite references; retain unverified native-coordinate maps as conditional.
- Conventions: group CG geometry, source dictionaries, phase/normalisation and spinor Laurent checks; keep the independently computed direct UV conventions distinct from matching.
- The obsolete two-model Batch12 18-real-Yukawa fitter is archived. Its only live exports (candidate_c5_as_smeft, BENCHMARK) now reside in the existing strict completion interface with the same explicit signed-factor and complex-symmetry requirements. Six older Batch9–16 saved-artifact campaign drivers (execute_model / run_one) have no active call sites and are archived; their mathematical kernels and source checking helpers are retained. Production fitting is unchanged.
- Archived the historical B(+1) two-expression one-scale comparison; the general formal comparison and fixed-order references remain. The exact historical driver can be recovered from the archive.

All original sources that were removed or edited in this pass are preserved in the optional T3_Retired_Deep_Validation.zip nested in the installer. Refer to VALIDATION_DEEP_RETIREMENTS.json for the original SHA256 and replacement path. Historical source-pin evidence and old ledgers are not rewritten; previously saved native reports may fail a fresh digest check after paths/source bytes change. This is intentional fail-closed behavior, not a certification repair.

## Current commands

Run from the repository root using python -B -m module <check> [original options]. The selector identifies the original independent check rather than adding another script file. New module names are shown below. The dispatch help lists valid selectors.

| Old module | New command (after python -B -m) |
| --- | --- |
| validation.conventions.T3GeneralYukawaPhaseAudit | validation.conventions.convention_ledger T3GeneralYukawaPhaseAudit |
| validation.conventions.group_factors.BCQuarticRemainderCovariance | validation.conventions.group_factors.bc_quartic_covariance BCQuarticRemainderCovariance |
| validation.conventions.group_factors.C12ReverseMixingGroupFactors | validation.conventions.group_factors.c12_group_factors C12ReverseMixingGroupFactors |
| validation.conventions.group_factors.RGBeta110101Covariance | validation.conventions.group_factors.bc_quartic_covariance RGBeta110101Covariance |
| validation.conventions.group_factors.RGBetaAlignedGeometry | validation.conventions.group_factors.rgbeta_geometry RGBetaAlignedGeometry |
| validation.conventions.group_factors.RGBetaExplicitBasis | validation.conventions.group_factors.rgbeta_geometry RGBetaExplicitBasis |
| validation.conventions.group_factors.ScalarQuarticBasis | validation.conventions.group_factors.quartic_basis_algebra ScalarQuarticBasis |
| validation.direct_one_loop.AnalyseMatcheteGenerators | validation.direct_one_loop.charge_basis AnalyseMatcheteGenerators |
| validation.direct_one_loop.AuditT3ChargeChannels | validation.direct_one_loop.charge_inventory AuditT3ChargeChannels |
| validation.direct_one_loop.AuditT3ChargeSpectrum | validation.direct_one_loop.charge_inventory AuditT3ChargeSpectrum |
| validation.direct_one_loop.AuditT3ComponentMultiplicity | validation.direct_one_loop.charge_inventory AuditT3ComponentMultiplicity |
| validation.direct_one_loop.ResolveT3ChargeWeights | validation.direct_one_loop.charge_basis ResolveT3ChargeWeights |
| validation.direct_one_loop.VerifyT3CGCovariance | validation.direct_one_loop.charge_basis VerifyT3CGCovariance |
| validation.lagrangian.AuditAminus4GeneralLagrangian | validation.lagrangian.cg_diagnostics AuditAminus4GeneralLagrangian |
| validation.lagrangian.AuditT3BC110101MassBasisMap | validation.lagrangian.bc_registered_cg AuditT3BC110101MassBasisMap |
| validation.lagrangian.DiagnoseT3A4FourDoubletCG | validation.lagrangian.cg_diagnostics DiagnoseT3A4FourDoubletCG |
| validation.lagrangian.DiagnoseT3MixedCG | validation.lagrangian.cg_diagnostics DiagnoseT3MixedCG |
| validation.lagrangian.VerifyT3BCMatchete110101RegisteredCG | validation.lagrangian.bc_registered_cg VerifyT3BCMatchete110101RegisteredCG |
| validation.matching.AssessGeneralT3C5Response | validation.matching.c5_response AssessGeneralT3C5Response |
| validation.matching.AuditGeneralT3MassCrossings | validation.matching.bc_mass_checks AuditGeneralT3MassCrossings |
| validation.matching.AuditT3BCLive110101ActionBridge | validation.matching.bc_native_action AuditT3BCLive110101ActionBridge |
| validation.matching.CheckT3A4DiracWeyl | validation.matching.physical_weyl_audits CheckT3A4DiracWeyl |
| validation.matching.CheckT3A4NativeSMEFTHandoff | validation.matching.native_a4_running CheckT3A4NativeSMEFTHandoff |
| validation.matching.CheckT3A4NativeWeinbergNumerics | validation.matching.native_a4_running CheckT3A4NativeWeinbergNumerics |
| validation.matching.CheckT3BCFixedNormalization | validation.matching.normalisation_checks CheckT3BCFixedNormalization |
| validation.matching.CheckT3BCMajoranaIndexedLLSS | validation.matching.bc_majorana_llss CheckT3BCMajoranaIndexedLLSS |
| validation.matching.CheckT3BCMajoranaScalarKineticBasis | validation.matching.bc_majorana_scalar CheckT3BCMajoranaScalarKineticBasis |
| validation.matching.CheckT3BCMajoranaScalarThreshold | validation.matching.bc_majorana_scalar CheckT3BCMajoranaScalarThreshold |
| validation.matching.CompareT3A4NativeEFT1Running | validation.matching.native_a4_running CompareT3A4NativeEFT1Running |
| validation.matching.RunPhysicalB1NativeCoefficientAudit | validation.matching.physical_weyl_audits RunPhysicalB1NativeCoefficientAudit |
| validation.matching.RunPhysicalB1WeylAudit | validation.matching.physical_weyl_audits RunPhysicalB1WeylAudit |
| validation.matching.RunT3BCMajoranaLLSSGaugeYukawaAudit | validation.matching.bc_majorana_llss RunT3BCMajoranaLLSSGaugeYukawaAudit |
| validation.matching.RunT3D2LLSSGaugeKineticAudit | validation.matching.d2_llss_vertices RunT3D2LLSSGaugeKineticAudit |
| validation.matching.RunT3D2LLSSMixedVertexAudit | validation.matching.d2_llss_vertices RunT3D2LLSSMixedVertexAudit |
| validation.matching.RunT3GeneralWilsonNormalizationAudit | validation.matching.normalisation_checks RunT3GeneralWilsonNormalizationAudit |
| validation.matching.TestT3ExtendedC5ExpressionReduction | validation.matching.c5_response TestT3ExtendedC5ExpressionReduction |
| validation.matching.VerifyT3BCFullScalarMassClosure | validation.matching.bc_mass_checks VerifyT3BCFullScalarMassClosure |
| validation.matching.VerifyT3BCMatchete110101Action | validation.matching.bc_native_action VerifyT3BCMatchete110101Action |
| validation.matching.VerifyT3BCNativeLam110101Coefficients | validation.matching.bc_native_action VerifyT3BCNativeLam110101Coefficients |
| validation.matching.mixed.RunT3BCMajoranaCoupledBackground | validation.matching.mixed.majorana_eft1 RunT3BCMajoranaCoupledBackground |
| validation.matching.mixed.RunT3BCMajoranaPortalRunning | validation.matching.mixed.majorana_eft1 RunT3BCMajoranaPortalRunning |
| validation.matching.mixed.RunT3BCMajoranaRenormalisableFermionMatch | validation.matching.mixed.majorana_renormalisable_matching RunT3BCMajoranaRenormalisableFermionMatch |
| validation.matching.mixed.RunT3BCMajoranaRenormalisableScalarMatch | validation.matching.mixed.majorana_renormalisable_matching RunT3BCMajoranaRenormalisableScalarMatch |
| validation.matching.self_bilinear.RunDMinus2CorrectedEFT1 | validation.matching.self_bilinear.d2_corrected_running RunDMinus2CorrectedEFT1 |
| validation.matching.self_bilinear.RunT3D2LLSSPortalHandoff | validation.matching.self_bilinear.d2_corrected_running RunT3D2LLSSPortalHandoff |
| validation.matching.workflows.AdaptCertifiedEFT1Boundary | validation.matching.workflows.joint_scalar_bridges AdaptCertifiedEFT1Boundary |
| validation.matching.workflows.BridgeT3JointScalarEFT1 | validation.matching.workflows.joint_scalar_bridges BridgeT3JointScalarEFT1 |
| validation.matching.workflows.RunGeneralT3FrozenScalarC5 | validation.matching.workflows.fixed_order_references RunGeneralT3FrozenScalarC5 |
| validation.matching.workflows.RunGeneralT3ReferenceC5 | validation.matching.workflows.fixed_order_references RunGeneralT3ReferenceC5 |
| validation.matching.workflows.RunIntegratedEFT1JointScalarBridge | validation.matching.workflows.joint_scalar_bridges RunIntegratedEFT1JointScalarBridge |
| validation.matching.workflows.RunT3All16GeneralFixedOrder | validation.matching.workflows.fixed_order_references RunT3All16GeneralFixedOrder |
| validation.rge.AuditC12C5Mixing | validation.rge.c5_llss_mixing AuditC12C5Mixing |
| validation.rge.CheckAminus4RGBetaOperatorWitness | validation.rge.native_generator_checks CheckAminus4RGBetaOperatorWitness |
| validation.rge.CheckT3A4D2TripletQuarticGauge | validation.rge.quartic_gauge_checks CheckT3A4D2TripletQuarticGauge |
| validation.rge.CheckT3A4RGBetaQuarticBeta | validation.rge.quartic_gauge_checks CheckT3A4RGBetaQuarticBeta |
| validation.rge.CoupledC5C12SymbolicRGE | validation.rge.c5_llss_mixing CoupledC5C12SymbolicRGE |
| validation.rge.InspectAminus4RGBetaGeneratorRuleConflict | validation.rge.native_generator_checks InspectAminus4RGBetaGeneratorRuleConflict |
| validation.rge.InspectAminus4RGBetaSymbolicContractions | validation.rge.native_generator_checks InspectAminus4RGBetaSymbolicContractions |
| validation.rge.NativeQuarticActionAudit | validation.rge.native_quartic_action NativeQuarticActionAudit |
| validation.rge.QuarticPrefactorAudit | validation.rge.native_quartic_action QuarticPrefactorAudit |
| validation.rge.RGBetaTripletNativeStructureAudit | validation.rge.quartic_projection_checks RGBetaTripletNativeStructureAudit |
| validation.rge.RunT3BCQuarticChannelLogAudit | validation.rge.bc_quartic_log RunT3BCQuarticChannelLogAudit |
| validation.rge.T3BOperatorClosure | validation.rge.operator_closure T3BOperatorClosure |
| validation.rge.T3RunningQuarticTensor | validation.rge.quartic_beta_reference T3RunningQuarticTensor |
| validation.rge.ValidateC12C5Mixing | validation.rge.c5_llss_mixing ValidateC12C5Mixing |
| validation.rge.ValidateIntermediateWilsonCouplings | validation.rge.operator_closure ValidateIntermediateWilsonCouplings |
| validation.rge.VerifyAminus4GlobalQuarticProjection | validation.rge.quartic_projection_checks VerifyAminus4GlobalQuarticProjection |
| validation.rge.VerifyGeneralT3BCQuarticCovarianceCorrection | validation.rge.bc_quartic_invariants VerifyGeneralT3BCQuarticCovarianceCorrection |
| validation.rge.VerifyGeneralT3BCQuarticNativeInvariants | validation.rge.bc_quartic_invariants VerifyGeneralT3BCQuarticNativeInvariants |
| validation.rge.VerifyGeneralT3SU2Tensor110101Correction | validation.rge.bc_quartic_invariants VerifyGeneralT3SU2Tensor110101Correction |
| validation.rge.legacy.CoupledA0UVRunning | validation.rge.legacy.coupled_uv_reference CoupledA0UVRunning |
| validation.rge.legacy.CoupledUVRunning | validation.rge.legacy.coupled_uv_reference CoupledUVRunning |
| validation.rge.source_response.RunFullSU2SourceResponse | validation.rge.source_response.full_su2_response RunFullSU2SourceResponse |
| validation.rge.wilson.portal_tensor_audit | validation.rge.wilson.portal_projector_geometry portal_tensor_audit |
| validation.rge.workflows.BuildSyntheticGeneralEFT1Fixtures | validation.rge.workflows.c5_mixing_workflows BuildSyntheticGeneralEFT1Fixtures |
| validation.rge.workflows.RunGeneralEFT1C5Mixing | validation.rge.workflows.c5_mixing_workflows RunGeneralEFT1C5Mixing |
| validation.rge.workflows.RunT3GeneralWilsonEvolution | validation.rge.workflows.wilson_evolution RunT3GeneralWilsonEvolution |
| validation.rge.workflows.RunT3GeneralWilsonPolynomialBatch | validation.rge.workflows.wilson_evolution RunT3GeneralWilsonPolynomialBatch |

## Verification scope

- Same synthetic UV demo for all 16 models with --compare: the complete JSON and CSV summaries matched the previous revision byte-for-byte. The JSON SHA256 is 822e1d50c5c9c3c68c8fc14dbb9f87af9c1f09ce9cee0da6bae5f03891277238. This is numerical regression parity, not an independent physical prediction.
- Python unittest regression covers the same 586 tests from the prior revision. Baseline had one known source-pinned A(-4) digest error and three skipped tests. Full pytest and native Wolfram/Matchete/RGBeta tests cannot run in this environment; do not infer native certification.
- New consolidated Python modules imported in fresh Python processes. All edited Python files parsed. Installer verifies cumulative full-file hashes, cleans project bytecode and empty folders, and preserves local result and runtime data.
