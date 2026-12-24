# Current workflow index

Retained optional workflows by functional location. These include independent references and conditional checks, not additional production pipelines. Python modules run from the repository root with python -B -m.

## Lagrangian/matching/native

- [`ExportAminus4EFT1Couplings.py`](../Lagrangian/matching/native/ExportAminus4EFT1Couplings.py)
- [`ExportGeneralT3A0UVOneLoop.wl`](../Lagrangian/matching/native/ExportGeneralT3A0UVOneLoop.wl)
- [`ExportGeneralT3AllModelsUVOneLoop.wl`](../Lagrangian/matching/native/ExportGeneralT3AllModelsUVOneLoop.wl)
- [`ExportGeneralT3BCQuarticCovarianceCorrection.wl`](../Lagrangian/matching/native/ExportGeneralT3BCQuarticCovarianceCorrection.wl)
- [`ExportGeneralT3BCQuarticNativeCovariance.wl`](../Lagrangian/matching/native/ExportGeneralT3BCQuarticNativeCovariance.wl)
- [`ExportGeneralT3EFT1OneLoop.wl`](../Lagrangian/matching/native/ExportGeneralT3EFT1OneLoop.wl)
- [`ExportGeneralT3NativeQuarticAssembly.wl`](../Lagrangian/matching/native/ExportGeneralT3NativeQuarticAssembly.wl)
- [`ExportGeneralT3NativeTripletStructure.wl`](../Lagrangian/matching/native/ExportGeneralT3NativeTripletStructure.wl)
- [`ExportGeneralT3SU2NativeCovariance.wl`](../Lagrangian/matching/native/ExportGeneralT3SU2NativeCovariance.wl)
- [`ExportT3BPlus1EFT1GeneralOneLoop.wl`](../Lagrangian/matching/native/ExportT3BPlus1EFT1GeneralOneLoop.wl)
- [`ExportT3GeneralScalarEFT1Bulk.wl`](../Lagrangian/matching/native/ExportT3GeneralScalarEFT1Bulk.wl)
- [`RunPhysicalA0NativeScalarQuadratic.wl`](../Lagrangian/matching/native/RunPhysicalA0NativeScalarQuadratic.wl)
- [`RunPhysicalB1CCConventionProbe.wl`](../Lagrangian/matching/native/RunPhysicalB1CCConventionProbe.wl)
- [`RunPhysicalB1MatcheteAction.wl`](../Lagrangian/matching/native/RunPhysicalB1MatcheteAction.wl)
- [`RunPhysicalB1NativeFlavourMassContract.wl`](../Lagrangian/matching/native/RunPhysicalB1NativeFlavourMassContract.wl)
- [`RunPhysicalB1SpinorConventionNative.wl`](../Lagrangian/matching/native/RunPhysicalB1SpinorConventionNative.wl)
- [`RunPhysicalBm1NativeScalarQuadraticV2.wl`](../Lagrangian/matching/native/RunPhysicalBm1NativeScalarQuadraticV2.wl)
- [`RunPhysicalCBCDNative.wl`](../Lagrangian/matching/native/RunPhysicalCBCDNative.wl)
- [`RunPhysicalCm1NativeScalarQuadratic.wl`](../Lagrangian/matching/native/RunPhysicalCm1NativeScalarQuadratic.wl)
- [`RunT3A4NativeLorentzTree.wl`](../Lagrangian/matching/native/RunT3A4NativeLorentzTree.wl)
- [`RunT3A4NativeWeinbergMatch.wl`](../Lagrangian/matching/native/RunT3A4NativeWeinbergMatch.wl)
- [`RunT3BCMajoranaIndexedLLSS.wl`](../Lagrangian/matching/native/RunT3BCMajoranaIndexedLLSS.wl)
- [`RunTrackBADENativeAction.wl`](../Lagrangian/matching/native/RunTrackBADENativeAction.wl)

## Lagrangian/model

- [`ScalarInventory.py`](../Lagrangian/model/ScalarInventory.py)
- [`SymbolicStudy.py`](../Lagrangian/model/SymbolicStudy.py)

## RGE/general

- [`GenerateGeneralT3RGBetaBasis.py`](../RGE/general/GenerateGeneralT3RGBetaBasis.py)

## RGE/general/wolfram

- [`AnalyzeGeneralT3RGBetaSources.wl`](../RGE/general/wolfram/AnalyzeGeneralT3RGBetaSources.wl)
- [`ExportGeneralT3ScalarTensorMatchete.wl`](../RGE/general/wolfram/ExportGeneralT3ScalarTensorMatchete.wl)
- [`ExportGeneralT3ScalarTensorRGBetaDeclarations.wl`](../RGE/general/wolfram/ExportGeneralT3ScalarTensorRGBetaDeclarations.wl)
- [`ExportGeneralT3ScalarTensorRGBetaInvariants.wl`](../RGE/general/wolfram/ExportGeneralT3ScalarTensorRGBetaInvariants.wl)
- [`ExportGeneralT3TensorConvention.wl`](../RGE/general/wolfram/ExportGeneralT3TensorConvention.wl)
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

- [`PlotGeneralT3C5Running.py`](../Reports/plotting/PlotGeneralT3C5Running.py)

## tests

- [`RunTests.ps1`](../tests/RunTests.ps1)

## tests/python

- [`test_t3_exploratory_full_quartic.py`](../tests/python/test_t3_exploratory_full_quartic.py)
- [`test_t3_exploratory_mixedbc_with_quartics.py`](../tests/python/test_t3_exploratory_mixedbc_with_quartics.py)
- [`test_t3_exploratory_nonmixed_with_quartics.py`](../tests/python/test_t3_exploratory_nonmixed_with_quartics.py)
- [`test_t3_extended_simultaneouseft1.py`](../tests/python/test_t3_extended_simultaneouseft1.py)
- [`test_t3_matchete_cartesian_responses.py`](../tests/python/test_t3_matchete_cartesian_responses.py)
- [`test_t3_quartic_production_gate.py`](../tests/python/test_t3_quartic_production_gate.py)
- [`test_t3_quartic_wilson_bridge.py`](../tests/python/test_t3_quartic_wilson_bridge.py)
- [`test_t3_running_quartic_tensor.py`](../tests/python/test_t3_running_quartic_tensor.py)

## validation

- [`run_regression.py`](../validation/run_regression.py)

## validation/direct_one_loop

- [`BuildT3DirectOneLoopInputs.py`](../validation/direct_one_loop/BuildT3DirectOneLoopInputs.py)
- [`RunT3DirectOneLoop.py`](../validation/direct_one_loop/RunT3DirectOneLoop.py)

## validation/group_factors

- [`BCQuarticRemainderCovariance.py`](../validation/group_factors/BCQuarticRemainderCovariance.py)
- [`QuarticActionIdentity.py`](../validation/group_factors/QuarticActionIdentity.py)
- [`RGBeta110101Covariance.py`](../validation/group_factors/RGBeta110101Covariance.py)
- [`RGBetaAlignedGeometry.py`](../validation/group_factors/RGBetaAlignedGeometry.py)
- [`RGBetaExplicitBasis.py`](../validation/group_factors/RGBetaExplicitBasis.py)
- [`RGBetaTensorAlgebra.py`](../validation/group_factors/RGBetaTensorAlgebra.py)
- [`T3GeneralGroupFactorProjection.py`](../validation/group_factors/T3GeneralGroupFactorProjection.py)
- [`TripletIntertwiner.py`](../validation/group_factors/TripletIntertwiner.py)

## validation/lagrangian

- [`AuditAminus4GeneralLagrangian.py`](../validation/lagrangian/AuditAminus4GeneralLagrangian.py)
- [`AuditGeneralT3QuadraticBasis.py`](../validation/lagrangian/AuditGeneralT3QuadraticBasis.py)
- [`AuditT3BC110101MassBasisMap.py`](../validation/lagrangian/AuditT3BC110101MassBasisMap.py)
- [`DiagnoseT3A4FourDoubletCG.py`](../validation/lagrangian/DiagnoseT3A4FourDoubletCG.py)
- [`DiagnoseT3MixedCG.py`](../validation/lagrangian/DiagnoseT3MixedCG.py)
- [`GenerateGeneralScalarWLManifest.py`](../validation/lagrangian/GenerateGeneralScalarWLManifest.py)
- [`ProbeT3BCMatchete110101RegisteredCG.wl`](../validation/lagrangian/ProbeT3BCMatchete110101RegisteredCG.wl)
- [`ReviewPhysicalA0NativeScalarQuadratic.py`](../validation/lagrangian/ReviewPhysicalA0NativeScalarQuadratic.py)
- [`RunGeneralT3QuadraticAudit.py`](../validation/lagrangian/RunGeneralT3QuadraticAudit.py)
- [`RunGeneralT3QuadraticMatcheteAudit.py`](../validation/lagrangian/RunGeneralT3QuadraticMatcheteAudit.py)
- [`RunT3BCMixedQuadraticKernelAudit.py`](../validation/lagrangian/RunT3BCMixedQuadraticKernelAudit.py)
- [`RunT3QuadraticMixingValidation.py`](../validation/lagrangian/RunT3QuadraticMixingValidation.py)
- [`VerifyT3BCMatchete110101RegisteredCG.py`](../validation/lagrangian/VerifyT3BCMatchete110101RegisteredCG.py)

## validation/matching

- [`AssessGeneralT3C5Response.py`](../validation/matching/AssessGeneralT3C5Response.py)
- [`AuditFull16GeneralSymbolicPhysics.py`](../validation/matching/AuditFull16GeneralSymbolicPhysics.py)
- [`AuditGeneralT3MassCrossings.py`](../validation/matching/AuditGeneralT3MassCrossings.py)
- [`AuditT3BCLive110101ActionBridge.py`](../validation/matching/AuditT3BCLive110101ActionBridge.py)
- [`AuditT3OneLoopScalarVertices.py`](../validation/matching/AuditT3OneLoopScalarVertices.py)
- [`AuditT3SavedStudyScalarBoundaries.py`](../validation/matching/AuditT3SavedStudyScalarBoundaries.py)
- [`CheckT3A4DiracWeyl.py`](../validation/matching/CheckT3A4DiracWeyl.py)
- [`CheckT3A4NativeSMEFTHandoff.py`](../validation/matching/CheckT3A4NativeSMEFTHandoff.py)
- [`CheckT3A4NativeWeinbergNumerics.py`](../validation/matching/CheckT3A4NativeWeinbergNumerics.py)
- [`CheckT3All16SignedBaselinePortal.py`](../validation/matching/CheckT3All16SignedBaselinePortal.py)
- [`CheckT3BCFixedNormalization.py`](../validation/matching/CheckT3BCFixedNormalization.py)
- [`CheckT3BCMajoranaIndexedLLSS.py`](../validation/matching/CheckT3BCMajoranaIndexedLLSS.py)
- [`CheckT3BCMajoranaScalarKineticBasis.py`](../validation/matching/CheckT3BCMajoranaScalarKineticBasis.py)
- [`CheckT3BCMajoranaScalarThreshold.py`](../validation/matching/CheckT3BCMajoranaScalarThreshold.py)
- [`CompareGeneralT3C5.wl`](../validation/matching/CompareGeneralT3C5.wl)
- [`CompareT3A4NativeEFT1Running.py`](../validation/matching/CompareT3A4NativeEFT1Running.py)
- [`CompareT3BCBatch9ToTriangle.py`](../validation/matching/CompareT3BCBatch9ToTriangle.py)
- [`CompareT3BPlus1OneScaleC5.wl`](../validation/matching/CompareT3BPlus1OneScaleC5.wl)
- [`ProbeT3BCMatchete110101Action.wl`](../validation/matching/ProbeT3BCMatchete110101Action.wl)
- [`ProbeT3BCNativeLam110101Coefficients.wl`](../validation/matching/ProbeT3BCNativeLam110101Coefficients.wl)
- [`ResolveT3BCEFT1HermiticityAndYGate.py`](../validation/matching/ResolveT3BCEFT1HermiticityAndYGate.py)
- [`ReviewNativeMajoranaLoop.py`](../validation/matching/ReviewNativeMajoranaLoop.py)
- [`ReviewPhysicalB1ComplexConvention.py`](../validation/matching/ReviewPhysicalB1ComplexConvention.py)
- [`ReviewPhysicalCBCDIndependent.py`](../validation/matching/ReviewPhysicalCBCDIndependent.py)
- [`RunGeneralT3EFT1HardPoleAudit.py`](../validation/matching/RunGeneralT3EFT1HardPoleAudit.py)
- [`RunLOCompletenessAudit.py`](../validation/matching/RunLOCompletenessAudit.py)
- [`RunPhysicalB1NativeCoefficientAudit.py`](../validation/matching/RunPhysicalB1NativeCoefficientAudit.py)
- [`RunPhysicalB1WeylAudit.py`](../validation/matching/RunPhysicalB1WeylAudit.py)
- [`RunT3A4NativeWeakBasisAudit.wl`](../validation/matching/RunT3A4NativeWeakBasisAudit.wl)
- [`RunT3BCMajoranaLLSSGaugeYukawaAudit.py`](../validation/matching/RunT3BCMajoranaLLSSGaugeYukawaAudit.py)
- [`RunT3D2LLSSGaugeKineticAudit.py`](../validation/matching/RunT3D2LLSSGaugeKineticAudit.py)
- [`RunT3D2LLSSMixedVertexAudit.py`](../validation/matching/RunT3D2LLSSMixedVertexAudit.py)
- [`RunT3D2NativeLLSSAudit.py`](../validation/matching/RunT3D2NativeLLSSAudit.py)
- [`RunT3GeneralMatcheteLogCoefficientAudit.py`](../validation/matching/RunT3GeneralMatcheteLogCoefficientAudit.py)
- [`RunT3GeneralWilsonNormalizationAudit.py`](../validation/matching/RunT3GeneralWilsonNormalizationAudit.py)
- [`T3FermionScalarThreshold.py`](../validation/matching/T3FermionScalarThreshold.py)
- [`T3GeneralLLSSGauge.py`](../validation/matching/T3GeneralLLSSGauge.py)
- [`TestT3ExtendedC5ExpressionReduction.py`](../validation/matching/TestT3ExtendedC5ExpressionReduction.py)
- [`VerifyA2BilinearNormalization.py`](../validation/matching/VerifyA2BilinearNormalization.py)
- [`VerifySixT3SelfBilinearBatch.py`](../validation/matching/VerifySixT3SelfBilinearBatch.py)
- [`VerifyT3BCFullScalarMassClosure.py`](../validation/matching/VerifyT3BCFullScalarMassClosure.py)
- [`VerifyT3BCMatchete110101Action.py`](../validation/matching/VerifyT3BCMatchete110101Action.py)
- [`VerifyT3BCMixedBilinearMap.py`](../validation/matching/VerifyT3BCMixedBilinearMap.py)
- [`VerifyT3BCNativeLam110101Coefficients.py`](../validation/matching/VerifyT3BCNativeLam110101Coefficients.py)

## validation/matching/aminus4

- [`RunAminus4FreshIndexCausalBatch.py`](../validation/matching/aminus4/RunAminus4FreshIndexCausalBatch.py)
- [`RunAminus4FreshIndexProductionBatch.py`](../validation/matching/aminus4/RunAminus4FreshIndexProductionBatch.py)
- [`RunT3A4DirectHardSoft.py`](../validation/matching/aminus4/RunT3A4DirectHardSoft.py)
- [`RunT3A4UVToSMEFT.py`](../validation/matching/aminus4/RunT3A4UVToSMEFT.py)
- [`RunT3A4WilsonMixing.py`](../validation/matching/aminus4/RunT3A4WilsonMixing.py)

## validation/matching/conditional

- [`RunT3All16ExploratoryFit.py`](../validation/matching/conditional/RunT3All16ExploratoryFit.py)
- [`RunT3All16RoughYukawaFit.py`](../validation/matching/conditional/RunT3All16RoughYukawaFit.py)
- [`RunT3GeneralAll16FromReference.py`](../validation/matching/conditional/RunT3GeneralAll16FromReference.py)
- [`RunT3GeneralScalarBCExploratoryFit.py`](../validation/matching/conditional/RunT3GeneralScalarBCExploratoryFit.py)
- [`RunT3GeneralScalarBCPilot.py`](../validation/matching/conditional/RunT3GeneralScalarBCPilot.py)
- [`RunT3GeneralSequentialFitAblation.py`](../validation/matching/conditional/RunT3GeneralSequentialFitAblation.py)
- [`RunT3GeneralSequentialLeadingLog.py`](../validation/matching/conditional/RunT3GeneralSequentialLeadingLog.py)
- [`RunT3OrdinaryHardFlavorBatch.py`](../validation/matching/conditional/RunT3OrdinaryHardFlavorBatch.py)
- [`RunT3ZeroExtraBoundaryBenchmark.py`](../validation/matching/conditional/RunT3ZeroExtraBoundaryBenchmark.py)
- [`T3ExtendedSimultaneousAdapters.py`](../validation/matching/conditional/T3ExtendedSimultaneousAdapters.py)

## validation/matching/mixed

- [`AnalyzeT3BCMatchingConventions.py`](../validation/matching/mixed/AnalyzeT3BCMatchingConventions.py)
- [`RunGeneralT3MixedScalarMassBasis.py`](../validation/matching/mixed/RunGeneralT3MixedScalarMassBasis.py)
- [`RunGeneralT3NumericalC5.py`](../validation/matching/mixed/RunGeneralT3NumericalC5.py)
- [`RunT3BCCoupledUVToEFT1.py`](../validation/matching/mixed/RunT3BCCoupledUVToEFT1.py)
- [`RunT3BCExtraWilsonSequential.py`](../validation/matching/mixed/RunT3BCExtraWilsonSequential.py)
- [`RunT3BCFullScalarMassEFT1.py`](../validation/matching/mixed/RunT3BCFullScalarMassEFT1.py)
- [`RunT3BCGeneralFromReference.py`](../validation/matching/mixed/RunT3BCGeneralFromReference.py)
- [`RunT3BCMajoranaCoupledBackground.py`](../validation/matching/mixed/RunT3BCMajoranaCoupledBackground.py)
- [`RunT3BCMajoranaEndToEnd.py`](../validation/matching/mixed/RunT3BCMajoranaEndToEnd.py)
- [`RunT3BCMajoranaPortalRunning.py`](../validation/matching/mixed/RunT3BCMajoranaPortalRunning.py)
- [`RunT3BCMajoranaRenormalisableFermionMatch.py`](../validation/matching/mixed/RunT3BCMajoranaRenormalisableFermionMatch.py)
- [`RunT3BCMajoranaRenormalisableScalarMatch.py`](../validation/matching/mixed/RunT3BCMajoranaRenormalisableScalarMatch.py)
- [`RunT3BCMassEigenYukawaC5Handoff.py`](../validation/matching/mixed/RunT3BCMassEigenYukawaC5Handoff.py)
- [`RunT3BCSeparatedScalarThresholds.py`](../validation/matching/mixed/RunT3BCSeparatedScalarThresholds.py)
- [`RunT3BCUVToSMEFT.py`](../validation/matching/mixed/RunT3BCUVToSMEFT.py)
- [`RunT3ExploratoryMixedBCWithQuartics.py`](../validation/matching/mixed/RunT3ExploratoryMixedBCWithQuartics.py)
- [`RunT3ExploratoryNonmixedWithQuartics.py`](../validation/matching/mixed/RunT3ExploratoryNonmixedWithQuartics.py)
- [`RunT3GeneralMixedWilsonTensor.py`](../validation/matching/mixed/RunT3GeneralMixedWilsonTensor.py)
- [`RunT3SimultaneousEFT1MixedBC.py`](../validation/matching/mixed/RunT3SimultaneousEFT1MixedBC.py)
- [`T3BCSU2ComponentEquivalence.py`](../validation/matching/mixed/T3BCSU2ComponentEquivalence.py)

## validation/matching/self_bilinear

- [`RunDMinus2CorrectedEFT1.py`](../validation/matching/self_bilinear/RunDMinus2CorrectedEFT1.py)
- [`RunGeneralDMinus2FullFlavorRunning.py`](../validation/matching/self_bilinear/RunGeneralDMinus2FullFlavorRunning.py)
- [`RunGeneralDMinus2RealEFT1RGE.py`](../validation/matching/self_bilinear/RunGeneralDMinus2RealEFT1RGE.py)
- [`RunGeneralDMinus2ScalarThreshold.py`](../validation/matching/self_bilinear/RunGeneralDMinus2ScalarThreshold.py)
- [`RunGeneralDMinus2SequentialMatching.py`](../validation/matching/self_bilinear/RunGeneralDMinus2SequentialMatching.py)
- [`RunGeneralDMinus2Stage1.py`](../validation/matching/self_bilinear/RunGeneralDMinus2Stage1.py)
- [`RunT3D2LLSSPortalHandoff.py`](../validation/matching/self_bilinear/RunT3D2LLSSPortalHandoff.py)
- [`RunT3D2LLSSRunningBenchmark.py`](../validation/matching/self_bilinear/RunT3D2LLSSRunningBenchmark.py)
- [`RunT3SelfBilinearMassDependentC5.py`](../validation/matching/self_bilinear/RunT3SelfBilinearMassDependentC5.py)
- [`RunT3SelfBilinearNeutrino.py`](../validation/matching/self_bilinear/RunT3SelfBilinearNeutrino.py)

## validation/matching/workflows

- [`AdaptCertifiedEFT1Boundary.py`](../validation/matching/workflows/AdaptCertifiedEFT1Boundary.py)
- [`BridgeT3JointScalarEFT1.py`](../validation/matching/workflows/BridgeT3JointScalarEFT1.py)
- [`RunGeneralT3FrozenScalarC5.py`](../validation/matching/workflows/RunGeneralT3FrozenScalarC5.py)
- [`RunGeneralT3MassEigenMatchete.py`](../validation/matching/workflows/RunGeneralT3MassEigenMatchete.py)
- [`RunGeneralT3Observable.py`](../validation/matching/workflows/RunGeneralT3Observable.py)
- [`RunGeneralT3ReferenceC5.py`](../validation/matching/workflows/RunGeneralT3ReferenceC5.py)
- [`RunIntegratedEFT1JointScalarBridge.py`](../validation/matching/workflows/RunIntegratedEFT1JointScalarBridge.py)
- [`RunT3ADNeutralUVToSMEFT.py`](../validation/matching/workflows/RunT3ADNeutralUVToSMEFT.py)
- [`RunT3All16GeneralEndToEnd.py`](../validation/matching/workflows/RunT3All16GeneralEndToEnd.py)
- [`RunT3All16GeneralFixedOrder.py`](../validation/matching/workflows/RunT3All16GeneralFixedOrder.py)
- [`RunT3All16GeneralLLSSQuartic.py`](../validation/matching/workflows/RunT3All16GeneralLLSSQuartic.py)
- [`RunT3All16IndexedLLSS.py`](../validation/matching/workflows/RunT3All16IndexedLLSS.py)
- [`RunT3All16UVToSMEFT.py`](../validation/matching/workflows/RunT3All16UVToSMEFT.py)
- [`RunT3DPlus2UVToSMEFT.py`](../validation/matching/workflows/RunT3DPlus2UVToSMEFT.py)
- [`RunT3EUVToSMEFT.py`](../validation/matching/workflows/RunT3EUVToSMEFT.py)
- [`RunT3FullScalarNeutrino.py`](../validation/matching/workflows/RunT3FullScalarNeutrino.py)
- [`RunT3GeneralFThresholdBatch.py`](../validation/matching/workflows/RunT3GeneralFThresholdBatch.py)
- [`RunT3GeneralMatcheteMatching.py`](../validation/matching/workflows/RunT3GeneralMatcheteMatching.py)
- [`RunT3GeneralSMEFTBridge.py`](../validation/matching/workflows/RunT3GeneralSMEFTBridge.py)
- [`RunT3GeneralScalarThreshold.py`](../validation/matching/workflows/RunT3GeneralScalarThreshold.py)
- [`RunT3JointScalarMatching.py`](../validation/matching/workflows/RunT3JointScalarMatching.py)
- [`RunT3QuadraticEndpointC5.py`](../validation/matching/workflows/RunT3QuadraticEndpointC5.py)

## validation/normalisation

- [`README.md`](../validation/normalisation/README.md)
- [`audit.py`](../validation/normalisation/audit.py)
- [`ivp_regression.py`](../validation/normalisation/ivp_regression.py)

## validation/normalisation/physical_normalisation

- [`RunPhysicalB2RGBetaInternalActionNative.py`](../validation/normalisation/physical_normalisation/RunPhysicalB2RGBetaInternalActionNative.py)

## validation/normalisation/workflows

- [`RunLOExtraQuarticCGExport.wl`](../validation/normalisation/workflows/RunLOExtraQuarticCGExport.wl)

## validation/provisional


## validation/provisional/mixed

- [`AnalyzeT3BCYFlavorSymmetry.experimental.py`](../validation/provisional/mixed/AnalyzeT3BCYFlavorSymmetry.experimental.py)
- [`AssembleT3BCFormalFiniteScaleEnvelope.experimental.py`](../validation/provisional/mixed/AssembleT3BCFormalFiniteScaleEnvelope.experimental.py)
- [`BuildT3BCFHardBoundaryInterface.experimental.py`](../validation/provisional/mixed/BuildT3BCFHardBoundaryInterface.experimental.py)
- [`BuildT3BCSequentialMatchingBatch.experimental.py`](../validation/provisional/mixed/BuildT3BCSequentialMatchingBatch.experimental.py)
- [`BuildT3BCYFiniteBubbleInterface.experimental.py`](../validation/provisional/mixed/BuildT3BCYFiniteBubbleInterface.experimental.py)
- [`CompareT3BCFiniteEnvelopeToTriangle.experimental.py`](../validation/provisional/mixed/CompareT3BCFiniteEnvelopeToTriangle.experimental.py)
- [`DirectVsSequentialOneLoop.experimental.py`](../validation/provisional/mixed/DirectVsSequentialOneLoop.experimental.py)
- [`EvaluateT3BCThreeFermionTriangle.experimental.py`](../validation/provisional/mixed/EvaluateT3BCThreeFermionTriangle.experimental.py)

## validation/rge

- [`AuditT3BCNativeQuarticMassBasis.py`](../validation/rge/AuditT3BCNativeQuarticMassBasis.py)
- [`CheckAminus4RGBetaOperatorWitness.py`](../validation/rge/CheckAminus4RGBetaOperatorWitness.py)
- [`CheckDMinus2EFT1Convergence.py`](../validation/rge/CheckDMinus2EFT1Convergence.py)
- [`CheckT3A4D2TripletQuarticGauge.py`](../validation/rge/CheckT3A4D2TripletQuarticGauge.py)
- [`CheckT3A4RGBetaQuarticBeta.py`](../validation/rge/CheckT3A4RGBetaQuarticBeta.py)
- [`CheckT3All16LLSSQuartic.py`](../validation/rge/CheckT3All16LLSSQuartic.py)
- [`InspectAminus4RGBetaGeneratorRuleConflict.py`](../validation/rge/InspectAminus4RGBetaGeneratorRuleConflict.py)
- [`InspectAminus4RGBetaSymbolicContractions.py`](../validation/rge/InspectAminus4RGBetaSymbolicContractions.py)
- [`NativeQuarticActionAudit.py`](../validation/rge/NativeQuarticActionAudit.py)
- [`ProbeT3BCMixedBilinearRGBeta.wl`](../validation/rge/ProbeT3BCMixedBilinearRGBeta.wl)
- [`QuarticPrefactorAudit.py`](../validation/rge/QuarticPrefactorAudit.py)
- [`RGBetaNativeAccess.wl`](../validation/rge/RGBetaNativeAccess.wl)
- [`RGBetaTripletNativeStructureAudit.py`](../validation/rge/RGBetaTripletNativeStructureAudit.py)
- [`RunAminus4FullGaugeWardAudit.py`](../validation/rge/RunAminus4FullGaugeWardAudit.py)
- [`RunGeneralT3QuarticExportAudit.py`](../validation/rge/RunGeneralT3QuarticExportAudit.py)
- [`RunPhysicalB2RGBetaRegistryAudit.wl`](../validation/rge/RunPhysicalB2RGBetaRegistryAudit.wl)
- [`RunT3BCMajoranaLLSSQuarticAudit.py`](../validation/rge/RunT3BCMajoranaLLSSQuarticAudit.py)
- [`RunT3BCQuarticChannelLogAudit.py`](../validation/rge/RunT3BCQuarticChannelLogAudit.py)
- [`RunT3RGBetaTopologyAudit.wl`](../validation/rge/RunT3RGBetaTopologyAudit.wl)
- [`T3UVComponentQuartics.py`](../validation/rge/T3UVComponentQuartics.py)
- [`VerifyA2ExtraQuarticC5.py`](../validation/rge/VerifyA2ExtraQuarticC5.py)
- [`VerifyAminus4GlobalQuarticProjection.py`](../validation/rge/VerifyAminus4GlobalQuarticProjection.py)
- [`VerifyGeneralT3BCQuarticCovarianceCorrection.py`](../validation/rge/VerifyGeneralT3BCQuarticCovarianceCorrection.py)
- [`VerifyGeneralT3BCQuarticNativeInvariants.py`](../validation/rge/VerifyGeneralT3BCQuarticNativeInvariants.py)
- [`VerifyGeneralT3SU2Tensor110101Correction.py`](../validation/rge/VerifyGeneralT3SU2Tensor110101Correction.py)
- [`VerifyT3BCSU2Basis.py`](../validation/rge/VerifyT3BCSU2Basis.py)

## validation/rge/legacy

- [`CoupledA0UVRunning.py`](../validation/rge/legacy/CoupledA0UVRunning.py)
- [`CoupledUVRunning.py`](../validation/rge/legacy/CoupledUVRunning.py)
- [`FermionThresholdHandoff.py`](../validation/rge/legacy/FermionThresholdHandoff.py)
- [`FinalWeinbergRunning.py`](../validation/rge/legacy/FinalWeinbergRunning.py)
- [`IntermediateEFTRunning.py`](../validation/rge/legacy/IntermediateEFTRunning.py)
- [`ScalarThresholdHandoff.py`](../validation/rge/legacy/ScalarThresholdHandoff.py)

## validation/rge/native_reference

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

- [`RunFullSU2SourceResponse.py`](../validation/rge/source_response/RunFullSU2SourceResponse.py)

## validation/rge/workflows

- [`BuildSyntheticGeneralEFT1Fixtures.py`](../validation/rge/workflows/BuildSyntheticGeneralEFT1Fixtures.py)
- [`RunGeneralEFT1C5Mixing.py`](../validation/rge/workflows/RunGeneralEFT1C5Mixing.py)
- [`RunGeneralT3CoupledUVRunning.ps1`](../validation/rge/workflows/RunGeneralT3CoupledUVRunning.ps1)
- [`RunGeneralT3EFT1Quartics.py`](../validation/rge/workflows/RunGeneralT3EFT1Quartics.py)
- [`RunGeneralT3FermionFirstEFT1OneLoop.py`](../validation/rge/workflows/RunGeneralT3FermionFirstEFT1OneLoop.py)
- [`RunGeneralT3FermionFirstEFT1Tree.py`](../validation/rge/workflows/RunGeneralT3FermionFirstEFT1Tree.py)
- [`RunGeneralT3GeneralQuarticRGBeta.py`](../validation/rge/workflows/RunGeneralT3GeneralQuarticRGBeta.py)
- [`RunGeneralT3IntermediateEFTRunning.ps1`](../validation/rge/workflows/RunGeneralT3IntermediateEFTRunning.ps1)
- [`RunGeneralT3QuadraticEFT1.py`](../validation/rge/workflows/RunGeneralT3QuadraticEFT1.py)
- [`RunT3All16CoupledLLSS.py`](../validation/rge/workflows/RunT3All16CoupledLLSS.py)
- [`RunT3All16GeneralUV.py`](../validation/rge/workflows/RunT3All16GeneralUV.py)
- [`RunT3BPlus1GeneralEFT1.py`](../validation/rge/workflows/RunT3BPlus1GeneralEFT1.py)
- [`RunT3CoupledEFT1Quartic.py`](../validation/rge/workflows/RunT3CoupledEFT1Quartic.py)
- [`RunT3CoupledEFT1SevenTerm.py`](../validation/rge/workflows/RunT3CoupledEFT1SevenTerm.py)
- [`RunT3DirectWilsonSequential.py`](../validation/rge/workflows/RunT3DirectWilsonSequential.py)
- [`RunT3EFT1LLSSIsolation.py`](../validation/rge/workflows/RunT3EFT1LLSSIsolation.py)
- [`RunT3ExtraYukawaStack.py`](../validation/rge/workflows/RunT3ExtraYukawaStack.py)
- [`RunT3FullScalarContinuous.py`](../validation/rge/workflows/RunT3FullScalarContinuous.py)
- [`RunT3GeneralOrderedWilsonTensor.py`](../validation/rge/workflows/RunT3GeneralOrderedWilsonTensor.py)
- [`RunT3GeneralRGBetaRefresh.py`](../validation/rge/workflows/RunT3GeneralRGBetaRefresh.py)
- [`RunT3GeneralWilsonBoundary.py`](../validation/rge/workflows/RunT3GeneralWilsonBoundary.py)
- [`RunT3GeneralWilsonEvolution.py`](../validation/rge/workflows/RunT3GeneralWilsonEvolution.py)
- [`RunT3GeneralWilsonPolynomialBatch.py`](../validation/rge/workflows/RunT3GeneralWilsonPolynomialBatch.py)
- [`RunT3SimultaneousEFT1All16.py`](../validation/rge/workflows/RunT3SimultaneousEFT1All16.py)


## Consolidated validation entry points

- [`LLSSIsolationReport.py`](../Reports/plotting/LLSSIsolationReport.py)
- [`reference_kernels.py`](../validation/matching/conditional/reference_kernels.py)
- [`spinors.py`](../validation/normalisation/spinor/spinors.py)
- [`T3BCBasisDiagnosis.py`](../validation/provisional/T3BCBasisDiagnosis.py)
- [`T3RunningQuarticTensor.py`](../validation/rge/T3RunningQuarticTensor.py)
- [`native_context_quartic_v14.py`](../validation/rge/wilson/native_context_quartic_v14.py)
- [`native_quartic_projectors_v10.py`](../validation/rge/wilson/native_quartic_projectors_v10.py)
- [`portal_tensor_audit.py`](../validation/rge/wilson/portal_tensor_audit.py)
- [`scalar_action_audit.py`](../validation/rge/wilson/scalar_action_audit.py)
