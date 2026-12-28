# Current workflow index

Retained optional workflows by functional location. These include independent references and conditional checks, not additional production pipelines. Python modules run from the repository root with python -B -m.

## Lagrangian/model

- [`SymbolicStudy.py`](../Lagrangian/model/SymbolicStudy.py)

## Numerical/optimisation/conditional

- [`RoughEvaluation.py`](../Numerical/optimisation/conditional/RoughEvaluation.py)
- [`RunT3BCGeneralFromReference.py`](../Numerical/optimisation/conditional/RunT3BCGeneralFromReference.py)
- [`RunT3ExploratoryMixedBCWithQuartics.py`](../Numerical/optimisation/conditional/RunT3ExploratoryMixedBCWithQuartics.py)
- [`RunT3ExploratoryNonmixedWithQuartics.py`](../Numerical/optimisation/conditional/RunT3ExploratoryNonmixedWithQuartics.py)
- [`RunT3GeneralScalarBCExploratoryFit.py`](../Numerical/optimisation/conditional/RunT3GeneralScalarBCExploratoryFit.py)
- [`RunT3GeneralScalarBCPilot.py`](../Numerical/optimisation/conditional/RunT3GeneralScalarBCPilot.py)

## Numerical/running/conditional

- [`RunT3CoupledEFT1Quartic.py`](../Numerical/running/conditional/RunT3CoupledEFT1Quartic.py)
- [`RunT3CoupledEFT1SevenTerm.py`](../Numerical/running/conditional/RunT3CoupledEFT1SevenTerm.py)
- [`RunT3GeneralSequentialFitAblation.py`](../Numerical/running/conditional/RunT3GeneralSequentialFitAblation.py)
- [`RunT3GeneralSequentialLeadingLog.py`](../Numerical/running/conditional/RunT3GeneralSequentialLeadingLog.py)
- [`RunT3SimultaneousEFT1MixedBC.py`](../Numerical/running/conditional/RunT3SimultaneousEFT1MixedBC.py)
- [`SimultaneousEFT1.py`](../Numerical/running/conditional/SimultaneousEFT1.py)
- [`T3ExtendedSimultaneousAdapters.py`](../Numerical/running/conditional/T3ExtendedSimultaneousAdapters.py)

## Numerical/sources

- [`ConditionalReferenceInputs.py`](../Numerical/sources/ConditionalReferenceInputs.py)

## RGE/general

- [`GenerateGeneralT3RGBetaBasis.py`](../RGE/general/GenerateGeneralT3RGBetaBasis.py)

## RGE/general/wolfram

- [`AnalyzeGeneralT3RGBetaSources.wl`](../RGE/general/wolfram/AnalyzeGeneralT3RGBetaSources.wl)
- [`ExportGeneralT3ScalarTensorMatchete.wl`](../RGE/general/wolfram/ExportGeneralT3ScalarTensorMatchete.wl)
- [`ExportGeneralT3ScalarTensorRGBetaDeclarations.wl`](../RGE/general/wolfram/ExportGeneralT3ScalarTensorRGBetaDeclarations.wl)
- [`ExportGeneralT3ScalarTensorRGBetaInvariants.wl`](../RGE/general/wolfram/ExportGeneralT3ScalarTensorRGBetaInvariants.wl)
- [`ExportGeneralT3TensorConvention.wl`](../RGE/general/wolfram/ExportGeneralT3TensorConvention.wl)
- [`RGBetaNativeAccess.wl`](../RGE/general/wolfram/RGBetaNativeAccess.wl)
- [`RunAminus4RGBetaFreshIndexProbe.wl`](../RGE/general/wolfram/RunAminus4RGBetaFreshIndexProbe.wl)
- [`RunAminus4RGBetaGeneratorRuleConflict.wl`](../RGE/general/wolfram/RunAminus4RGBetaGeneratorRuleConflict.wl)
- [`RunAminus4RGBetaOperatorWitness.wl`](../RGE/general/wolfram/RunAminus4RGBetaOperatorWitness.wl)
- [`RunAminus4RGBetaSymbolicContractions.wl`](../RGE/general/wolfram/RunAminus4RGBetaSymbolicContractions.wl)
- [`RunPhysicalB2RGBetaGeneratorProbe.wl`](../RGE/general/wolfram/RunPhysicalB2RGBetaGeneratorProbe.wl)
- [`RunPhysicalB2RGBetaInternalActionProbe.wl`](../RGE/general/wolfram/RunPhysicalB2RGBetaInternalActionProbe.wl)
- [`RunPhysicalB2RGBetaTensorExport.wl`](../RGE/general/wolfram/RunPhysicalB2RGBetaTensorExport.wl)

## Reports

- [`AnalyticalReportHousekeeping.py`](../Reports/AnalyticalReportHousekeeping.py)
- [`BuildCombinedAnalyticalReports.py`](../Reports/BuildCombinedAnalyticalReports.py)

## Reports/plotting

- [`LLSSIsolationReport.py`](../Reports/plotting/LLSSIsolationReport.py)
- [`PlotGeneralT3C5Running.py`](../Reports/plotting/PlotGeneralT3C5Running.py)

## tests

- [`RunTests.ps1`](../tests/RunTests.ps1)
- [`run_regression.py`](../tests/run_regression.py)

## tests/python

- [`test_t3_exploratory_full_quartic.py`](../tests/python/test_t3_exploratory_full_quartic.py)
- [`test_t3_exploratory_mixedbc_with_quartics.py`](../tests/python/test_t3_exploratory_mixedbc_with_quartics.py)
- [`test_t3_exploratory_nonmixed_with_quartics.py`](../tests/python/test_t3_exploratory_nonmixed_with_quartics.py)
- [`test_t3_extended_simultaneouseft1.py`](../tests/python/test_t3_extended_simultaneouseft1.py)
- [`test_t3_matchete_cartesian_responses.py`](../tests/python/test_t3_matchete_cartesian_responses.py)
- [`test_t3_quartic_production_gate.py`](../tests/python/test_t3_quartic_production_gate.py)
- [`test_t3_quartic_wilson_bridge.py`](../tests/python/test_t3_quartic_wilson_bridge.py)
- [`test_t3_running_quartic_tensor.py`](../tests/python/test_t3_running_quartic_tensor.py)

## validation/conventions

- [`README.md`](../validation/conventions/README.md)
- [`audit.py`](../validation/conventions/audit.py)
- [`ivp_regression.py`](../validation/conventions/ivp_regression.py)

## validation/conventions/group_factors

- [`QuarticActionIdentity.py`](../validation/conventions/group_factors/QuarticActionIdentity.py)
- [`T3GeneralGroupFactorProjection.py`](../validation/conventions/group_factors/T3GeneralGroupFactorProjection.py)
- [`TripletIntertwiner.py`](../validation/conventions/group_factors/TripletIntertwiner.py)
- [`bc_quartic_covariance.py`](../validation/conventions/group_factors/bc_quartic_covariance.py)
- [`quartic_basis_algebra.py`](../validation/conventions/group_factors/quartic_basis_algebra.py)
- [`rgbeta_geometry.py`](../validation/conventions/group_factors/rgbeta_geometry.py)

## validation/conventions/physical_normalisation

- [`RunPhysicalB2RGBetaInternalActionNative.py`](../validation/conventions/physical_normalisation/RunPhysicalB2RGBetaInternalActionNative.py)

## validation/conventions/spinor

- [`spinors.py`](../validation/conventions/spinor/spinors.py)

## validation/conventions/workflows

- [`RunLOExtraQuarticCGExport.wl`](../validation/conventions/workflows/RunLOExtraQuarticCGExport.wl)

## validation/direct_one_loop

- [`BuildT3DirectOneLoopInputs.py`](../validation/direct_one_loop/BuildT3DirectOneLoopInputs.py)
- [`RunT3DirectOneLoop.py`](../validation/direct_one_loop/RunT3DirectOneLoop.py)

## validation/lagrangian

- [`GenerateGeneralScalarWLManifest.py`](../validation/lagrangian/GenerateGeneralScalarWLManifest.py)
- [`ProbeT3BCMatchete110101RegisteredCG.wl`](../validation/lagrangian/ProbeT3BCMatchete110101RegisteredCG.wl)
- [`ReviewPhysicalA0NativeScalarQuadratic.py`](../validation/lagrangian/ReviewPhysicalA0NativeScalarQuadratic.py)
- [`RunGeneralT3QuadraticMatcheteAudit.py`](../validation/lagrangian/RunGeneralT3QuadraticMatcheteAudit.py)
- [`RunT3BCMixedQuadraticKernelAudit.py`](../validation/lagrangian/RunT3BCMixedQuadraticKernelAudit.py)
- [`RunT3QuadraticMixingValidation.py`](../validation/lagrangian/RunT3QuadraticMixingValidation.py)
- [`bc_registered_cg.py`](../validation/lagrangian/bc_registered_cg.py)
- [`cg_diagnostics.py`](../validation/lagrangian/cg_diagnostics.py)

## validation/lagrangian/native

- [`RunMixedMajoranaScalarQuadratic.wl`](../validation/lagrangian/native/RunMixedMajoranaScalarQuadratic.wl)
- [`RunPhysicalA0NativeScalarQuadratic.wl`](../validation/lagrangian/native/RunPhysicalA0NativeScalarQuadratic.wl)
- [`RunPhysicalB1CCConventionProbe.wl`](../validation/lagrangian/native/RunPhysicalB1CCConventionProbe.wl)
- [`RunPhysicalB1MatcheteAction.wl`](../validation/lagrangian/native/RunPhysicalB1MatcheteAction.wl)
- [`RunPhysicalB1NativeFlavourMassContract.wl`](../validation/lagrangian/native/RunPhysicalB1NativeFlavourMassContract.wl)
- [`RunPhysicalB1SpinorConventionNative.wl`](../validation/lagrangian/native/RunPhysicalB1SpinorConventionNative.wl)
- [`RunPhysicalCBCDNative.wl`](../validation/lagrangian/native/RunPhysicalCBCDNative.wl)
- [`RunTrackBADENativeAction.wl`](../validation/lagrangian/native/RunTrackBADENativeAction.wl)

## validation/matching

- [`AuditFull16GeneralSymbolicPhysics.py`](../validation/matching/AuditFull16GeneralSymbolicPhysics.py)
- [`AuditT3OneLoopScalarVertices.py`](../validation/matching/AuditT3OneLoopScalarVertices.py)
- [`AuditT3SavedStudyScalarBoundaries.py`](../validation/matching/AuditT3SavedStudyScalarBoundaries.py)
- [`CheckT3All16SignedBaselinePortal.py`](../validation/matching/CheckT3All16SignedBaselinePortal.py)
- [`CompareGeneralT3C5.wl`](../validation/matching/CompareGeneralT3C5.wl)
- [`CompareT3BCBatch9ToTriangle.py`](../validation/matching/CompareT3BCBatch9ToTriangle.py)
- [`ProbeT3BCMatchete110101Action.wl`](../validation/matching/ProbeT3BCMatchete110101Action.wl)
- [`ProbeT3BCNativeLam110101Coefficients.wl`](../validation/matching/ProbeT3BCNativeLam110101Coefficients.wl)
- [`ResolveT3BCEFT1HermiticityAndYGate.py`](../validation/matching/ResolveT3BCEFT1HermiticityAndYGate.py)
- [`ReviewNativeMajoranaLoop.py`](../validation/matching/ReviewNativeMajoranaLoop.py)
- [`ReviewPhysicalB1ComplexConvention.py`](../validation/matching/ReviewPhysicalB1ComplexConvention.py)
- [`ReviewPhysicalCBCDIndependent.py`](../validation/matching/ReviewPhysicalCBCDIndependent.py)
- [`RunGeneralT3EFT1HardPoleAudit.py`](../validation/matching/RunGeneralT3EFT1HardPoleAudit.py)
- [`RunLOCompletenessAudit.py`](../validation/matching/RunLOCompletenessAudit.py)
- [`RunT3A4NativeWeakBasisAudit.wl`](../validation/matching/RunT3A4NativeWeakBasisAudit.wl)
- [`RunT3D2NativeLLSSAudit.py`](../validation/matching/RunT3D2NativeLLSSAudit.py)
- [`RunT3GeneralMatcheteLogCoefficientAudit.py`](../validation/matching/RunT3GeneralMatcheteLogCoefficientAudit.py)
- [`T3FermionScalarThreshold.py`](../validation/matching/T3FermionScalarThreshold.py)
- [`T3GeneralLLSSGauge.py`](../validation/matching/T3GeneralLLSSGauge.py)
- [`VerifyA2BilinearNormalization.py`](../validation/matching/VerifyA2BilinearNormalization.py)
- [`VerifySixT3SelfBilinearBatch.py`](../validation/matching/VerifySixT3SelfBilinearBatch.py)
- [`VerifyT3BCMixedBilinearMap.py`](../validation/matching/VerifyT3BCMixedBilinearMap.py)
- [`bc_majorana_llss.py`](../validation/matching/bc_majorana_llss.py)
- [`bc_majorana_scalar.py`](../validation/matching/bc_majorana_scalar.py)
- [`bc_mass_checks.py`](../validation/matching/bc_mass_checks.py)
- [`bc_native_action.py`](../validation/matching/bc_native_action.py)
- [`c5_response.py`](../validation/matching/c5_response.py)
- [`d2_llss_vertices.py`](../validation/matching/d2_llss_vertices.py)
- [`native_a4_running.py`](../validation/matching/native_a4_running.py)
- [`normalisation_checks.py`](../validation/matching/normalisation_checks.py)
- [`physical_weyl_audits.py`](../validation/matching/physical_weyl_audits.py)

## validation/matching/aminus4

- [`RunAminus4FreshIndexCausalBatch.py`](../validation/matching/aminus4/RunAminus4FreshIndexCausalBatch.py)
- [`RunAminus4FreshIndexProductionBatch.py`](../validation/matching/aminus4/RunAminus4FreshIndexProductionBatch.py)
- [`RunT3A4DirectHardSoft.py`](../validation/matching/aminus4/RunT3A4DirectHardSoft.py)
- [`RunT3A4NativeLorentzTree.wl`](../validation/matching/aminus4/RunT3A4NativeLorentzTree.wl)
- [`RunT3A4NativeWeinbergMatch.wl`](../validation/matching/aminus4/RunT3A4NativeWeinbergMatch.wl)
- [`RunT3A4WilsonMixing.py`](../validation/matching/aminus4/RunT3A4WilsonMixing.py)

## validation/matching/conditional

- [`RunT3OrdinaryHardFlavorBatch.py`](../validation/matching/conditional/RunT3OrdinaryHardFlavorBatch.py)
- [`RunT3ZeroExtraBoundaryBenchmark.py`](../validation/matching/conditional/RunT3ZeroExtraBoundaryBenchmark.py)
- [`reference_kernels.py`](../validation/matching/conditional/reference_kernels.py)

## validation/matching/mixed

- [`AnalyzeT3BCMatchingConventions.py`](../validation/matching/mixed/AnalyzeT3BCMatchingConventions.py)
- [`RunGeneralT3MixedScalarMassBasis.py`](../validation/matching/mixed/RunGeneralT3MixedScalarMassBasis.py)
- [`RunGeneralT3NumericalC5.py`](../validation/matching/mixed/RunGeneralT3NumericalC5.py)
- [`RunT3BCExtraWilsonSequential.py`](../validation/matching/mixed/RunT3BCExtraWilsonSequential.py)
- [`RunT3BCFullScalarMassEFT1.py`](../validation/matching/mixed/RunT3BCFullScalarMassEFT1.py)
- [`RunT3BCMajoranaEndToEnd.py`](../validation/matching/mixed/RunT3BCMajoranaEndToEnd.py)
- [`RunT3BCMassEigenYukawaC5Handoff.py`](../validation/matching/mixed/RunT3BCMassEigenYukawaC5Handoff.py)
- [`RunT3GeneralMixedWilsonTensor.py`](../validation/matching/mixed/RunT3GeneralMixedWilsonTensor.py)
- [`T3BCSU2ComponentEquivalence.py`](../validation/matching/mixed/T3BCSU2ComponentEquivalence.py)
- [`majorana_eft1.py`](../validation/matching/mixed/majorana_eft1.py)
- [`majorana_renormalisable_matching.py`](../validation/matching/mixed/majorana_renormalisable_matching.py)

## validation/matching/self_bilinear

- [`RunT3D2LLSSRunningBenchmark.py`](../validation/matching/self_bilinear/RunT3D2LLSSRunningBenchmark.py)
- [`RunT3SelfBilinearMassDependentC5.py`](../validation/matching/self_bilinear/RunT3SelfBilinearMassDependentC5.py)
- [`RunT3SelfBilinearNeutrino.py`](../validation/matching/self_bilinear/RunT3SelfBilinearNeutrino.py)
- [`d2_corrected_running.py`](../validation/matching/self_bilinear/d2_corrected_running.py)

## validation/matching/self_bilinear/phase_resolved

- [`RunGeneralDMinus2FullFlavorRunning.py`](../validation/matching/self_bilinear/phase_resolved/RunGeneralDMinus2FullFlavorRunning.py)
- [`RunGeneralDMinus2RealEFT1RGE.py`](../validation/matching/self_bilinear/phase_resolved/RunGeneralDMinus2RealEFT1RGE.py)
- [`RunGeneralDMinus2ScalarThreshold.py`](../validation/matching/self_bilinear/phase_resolved/RunGeneralDMinus2ScalarThreshold.py)
- [`RunGeneralDMinus2SequentialMatching.py`](../validation/matching/self_bilinear/phase_resolved/RunGeneralDMinus2SequentialMatching.py)
- [`RunGeneralDMinus2Stage1.py`](../validation/matching/self_bilinear/phase_resolved/RunGeneralDMinus2Stage1.py)

## validation/matching/workflows

- [`RunGeneralT3MassEigenMatchete.py`](../validation/matching/workflows/RunGeneralT3MassEigenMatchete.py)
- [`RunGeneralT3Observable.py`](../validation/matching/workflows/RunGeneralT3Observable.py)
- [`RunT3All16GeneralLLSSQuartic.py`](../validation/matching/workflows/RunT3All16GeneralLLSSQuartic.py)
- [`RunT3All16IndexedLLSS.py`](../validation/matching/workflows/RunT3All16IndexedLLSS.py)
- [`RunT3FullScalarNeutrino.py`](../validation/matching/workflows/RunT3FullScalarNeutrino.py)
- [`RunT3GeneralFThresholdBatch.py`](../validation/matching/workflows/RunT3GeneralFThresholdBatch.py)
- [`RunT3GeneralMatcheteMatching.py`](../validation/matching/workflows/RunT3GeneralMatcheteMatching.py)
- [`RunT3GeneralSMEFTBridge.py`](../validation/matching/workflows/RunT3GeneralSMEFTBridge.py)
- [`RunT3GeneralScalarThreshold.py`](../validation/matching/workflows/RunT3GeneralScalarThreshold.py)
- [`RunT3IndexedLLSS.wl`](../validation/matching/workflows/RunT3IndexedLLSS.wl)
- [`RunT3JointScalarMatching.py`](../validation/matching/workflows/RunT3JointScalarMatching.py)
- [`RunT3QuadraticEndpointC5.py`](../validation/matching/workflows/RunT3QuadraticEndpointC5.py)
- [`fixed_order_references.py`](../validation/matching/workflows/fixed_order_references.py)
- [`joint_scalar_bridges.py`](../validation/matching/workflows/joint_scalar_bridges.py)

## validation/rge

- [`AuditT3BCNativeQuarticMassBasis.py`](../validation/rge/AuditT3BCNativeQuarticMassBasis.py)
- [`CheckDMinus2EFT1Convergence.py`](../validation/rge/CheckDMinus2EFT1Convergence.py)
- [`CheckT3All16LLSSQuartic.py`](../validation/rge/CheckT3All16LLSSQuartic.py)
- [`ProbeT3BCMixedBilinearRGBeta.wl`](../validation/rge/ProbeT3BCMixedBilinearRGBeta.wl)
- [`RunAminus4FullGaugeWardAudit.py`](../validation/rge/RunAminus4FullGaugeWardAudit.py)
- [`RunGeneralT3QuarticExportAudit.py`](../validation/rge/RunGeneralT3QuarticExportAudit.py)
- [`RunPhysicalB2RGBetaRegistryAudit.wl`](../validation/rge/RunPhysicalB2RGBetaRegistryAudit.wl)
- [`RunT3BCMajoranaLLSSQuarticAudit.py`](../validation/rge/RunT3BCMajoranaLLSSQuarticAudit.py)
- [`RunT3RGBetaTopologyAudit.wl`](../validation/rge/RunT3RGBetaTopologyAudit.wl)
- [`VerifyA2ExtraQuarticC5.py`](../validation/rge/VerifyA2ExtraQuarticC5.py)
- [`VerifyT3BCSU2Basis.py`](../validation/rge/VerifyT3BCSU2Basis.py)
- [`bc_quartic_invariants.py`](../validation/rge/bc_quartic_invariants.py)
- [`bc_quartic_log.py`](../validation/rge/bc_quartic_log.py)
- [`native_generator_checks.py`](../validation/rge/native_generator_checks.py)
- [`native_quartic_action.py`](../validation/rge/native_quartic_action.py)
- [`quartic_beta_reference.py`](../validation/rge/quartic_beta_reference.py)
- [`quartic_gauge_checks.py`](../validation/rge/quartic_gauge_checks.py)
- [`quartic_projection_checks.py`](../validation/rge/quartic_projection_checks.py)

## validation/rge/legacy

- [`FermionThresholdHandoff.py`](../validation/rge/legacy/FermionThresholdHandoff.py)
- [`IntermediateEFTRunning.py`](../validation/rge/legacy/IntermediateEFTRunning.py)
- [`coupled_uv_reference.py`](../validation/rge/legacy/coupled_uv_reference.py)

## validation/rge/native_reference

- [`ExportAminus4EFT1Couplings.py`](../validation/rge/native_reference/ExportAminus4EFT1Couplings.py)
- [`ExportGeneralEFT1Betas.wl`](../validation/rge/native_reference/ExportGeneralEFT1Betas.wl)
- [`ExportGeneralT3BCQuarticCovarianceCorrection.wl`](../validation/rge/native_reference/ExportGeneralT3BCQuarticCovarianceCorrection.wl)
- [`ExportGeneralT3NativeQuarticAssembly.wl`](../validation/rge/native_reference/ExportGeneralT3NativeQuarticAssembly.wl)
- [`ExportGeneralT3NativeTripletStructure.wl`](../validation/rge/native_reference/ExportGeneralT3NativeTripletStructure.wl)
- [`ExportGeneralT3SU2NativeCovariance.wl`](../validation/rge/native_reference/ExportGeneralT3SU2NativeCovariance.wl)
- [`ExportGeneralUVBetas.wl`](../validation/rge/native_reference/ExportGeneralUVBetas.wl)
- [`RunSourceAuditedBenchmark.py`](../validation/rge/native_reference/RunSourceAuditedBenchmark.py)
- [`RunT3ParallelAExportComplexMatcheteV18.wl`](../validation/rge/native_reference/RunT3ParallelAExportComplexMatcheteV18.wl)
- [`RunT3ParallelAExportNativeFierz.wl`](../validation/rge/native_reference/RunT3ParallelAExportNativeFierz.wl)
- [`RunT3ParallelAExportNonportalMatcheteV16.wl`](../validation/rge/native_reference/RunT3ParallelAExportNonportalMatcheteV16.wl)
- [`RunT3ParallelAExportPortalMatchete.wl`](../validation/rge/native_reference/RunT3ParallelAExportPortalMatchete.wl)
- [`RunT3ParallelAExportPortalRGBeta.wl`](../validation/rge/native_reference/RunT3ParallelAExportPortalRGBeta.wl)
- [`RunT3ParallelAExportRGBetaComponents.wl`](../validation/rge/native_reference/RunT3ParallelAExportRGBetaComponents.wl)
- [`RunT3ParallelANativeQuarticProjectorsV10.wl`](../validation/rge/native_reference/RunT3ParallelANativeQuarticProjectorsV10.wl)
- [`RunT3ParallelANativeQuarticProjectorsV14.wl`](../validation/rge/native_reference/RunT3ParallelANativeQuarticProjectorsV14.wl)
- [`RunT3ParallelAProbeNativeS2ReductionV8.wl`](../validation/rge/native_reference/RunT3ParallelAProbeNativeS2ReductionV8.wl)

## validation/rge/source_response

- [`full_su2_response.py`](../validation/rge/source_response/full_su2_response.py)

## validation/rge/wilson

- [`native_context_quartic_v14.py`](../validation/rge/wilson/native_context_quartic_v14.py)
- [`native_quartic_projectors_v10.py`](../validation/rge/wilson/native_quartic_projectors_v10.py)
- [`portal_projector_geometry.py`](../validation/rge/wilson/portal_projector_geometry.py)
- [`scalar_action_audit.py`](../validation/rge/wilson/scalar_action_audit.py)

## validation/rge/workflows

- [`RunGeneralT3CoupledUVRunning.ps1`](../validation/rge/workflows/RunGeneralT3CoupledUVRunning.ps1)
- [`RunGeneralT3EFT1Quartics.py`](../validation/rge/workflows/RunGeneralT3EFT1Quartics.py)
- [`RunGeneralT3FermionFirstEFT1OneLoop.py`](../validation/rge/workflows/RunGeneralT3FermionFirstEFT1OneLoop.py)
- [`RunGeneralT3FermionFirstEFT1Tree.py`](../validation/rge/workflows/RunGeneralT3FermionFirstEFT1Tree.py)
- [`RunGeneralT3GeneralQuarticRGBeta.py`](../validation/rge/workflows/RunGeneralT3GeneralQuarticRGBeta.py)
- [`RunGeneralT3IntermediateEFTRunning.ps1`](../validation/rge/workflows/RunGeneralT3IntermediateEFTRunning.ps1)
- [`RunGeneralT3QuadraticEFT1.py`](../validation/rge/workflows/RunGeneralT3QuadraticEFT1.py)
- [`RunT3All16CoupledLLSS.py`](../validation/rge/workflows/RunT3All16CoupledLLSS.py)
- [`RunT3All16GeneralUV.py`](../validation/rge/workflows/RunT3All16GeneralUV.py)
- [`RunT3DirectWilsonSequential.py`](../validation/rge/workflows/RunT3DirectWilsonSequential.py)
- [`RunT3EFT1LLSSIsolation.py`](../validation/rge/workflows/RunT3EFT1LLSSIsolation.py)
- [`RunT3ExtraYukawaStack.py`](../validation/rge/workflows/RunT3ExtraYukawaStack.py)
- [`RunT3FullScalarContinuous.py`](../validation/rge/workflows/RunT3FullScalarContinuous.py)
- [`RunT3GeneralOrderedWilsonTensor.py`](../validation/rge/workflows/RunT3GeneralOrderedWilsonTensor.py)
- [`RunT3GeneralWilsonBoundary.py`](../validation/rge/workflows/RunT3GeneralWilsonBoundary.py)
- [`c5_mixing_workflows.py`](../validation/rge/workflows/c5_mixing_workflows.py)
- [`wilson_evolution.py`](../validation/rge/workflows/wilson_evolution.py)


## Benchmark inputs

- [Benchmark input ownership](BENCHMARK_LAYOUT.md)

## Lagrangian source organisation

- [Symbolic and threshold workflow consolidation](LAGRANGIAN_WORKFLOW_LAYOUT.md)

- [Final Lagrangian complexity cleanup](LAGRANGIAN_COMPLEXITY_LAYOUT.md)
- [UV CG registry exporter](../validation/conventions/group_factors/ExportUVCGRegistry.wl)
