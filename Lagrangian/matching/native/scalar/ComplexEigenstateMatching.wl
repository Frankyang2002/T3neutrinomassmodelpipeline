If[$T3ThresholdIsMixed && matchingMode === "joint",
(* BEGIN_T3ME_JOINT_BODY *)
ClearAll[T3MEVerifiedRenormalizableReconstruction];
T3MEVerifiedRenormalizableReconstruction[
  saved_, built_Association, extraParts_Association,
  nativeTopology_Association,nativeH2_Association,
  nativeS2_Association,nativeExtra_Association] := Module[
 {expanded,terms,majorana,rest,rotatedRest,renormFree,renorm,composite,
  residual,exact,relabeled,attempted=False,fullCheck=$Failed,detail=$Failed,
  qCount,clean,report},
 T3MECheckpoint["scalar-threshold-verified-renormalizable-reconstruction-started"];
 expanded=Expand[saved];
 terms=If[Head[expanded]===Plus,List@@expanded,{expanded}];
 majorana=Select[terms,!FreeQ[#,GammaCC]&];
 rest=Select[terms,FreeQ[#,GammaCC]&];
 qCount=If[modelName==="B_-1",20,24];
 If[Length[majorana]=!=qCount ||
    AnyTrue[majorana,FreeQ[#,Verbatim[NewScalarX]|Verbatim[NewScalarY],{0,Infinity}]&],
    Return[<|"status"->"UnexpectedMatchedMajoranaInventory",
      "majorana_terms"->Length[majorana],"expected"->qCount,
      "equality_proven"->False,"accepted"->False|>]];
 rotatedRest=T3MERotateInteraction[extraParts["RemainingInteractions"]];
 If[rotatedRest===$Failed ||
    !T3MEOldFieldsAbsentQ[rotatedRest],
    Return[<|"status"->"OriginalRenormalizableRotationFailed",
      "equality_proven"->False,"accepted"->False|>]];
 renormFree=CheckAbort[FreeLag[NewScalarX,NewScalarY],$Aborted];
 If[renormFree===$Failed || renormFree===$Aborted,
    Return[<|"status"->"RenormalizableFreeLagFailed",
      "equality_proven"->False,"accepted"->False|>]];
 renorm=Expand[built["LSM"]+renormFree+rotatedRest+
    Total[Values[nativeH2["Expressions"]]]+
    Total[Values[nativeS2["Expressions"]]]+
    Total[Values[nativeExtra["Expressions"]]]+
    nativeTopology["Expression"]]//RelabelIndices;
 If[!FreeQ[renorm,Verbatim[NewFermion],{0,Infinity}] ||
    FreeQ[renorm,Verbatim[NewScalarX],{0,Infinity}] ||
    FreeQ[renorm,Verbatim[NewScalarY],{0,Infinity}] ||
    !FreeQ[renorm,GammaCC],
    Return[<|"status"->"RenormalizableFieldInventoryInvalid",
      "equality_proven"->False,"accepted"->False|>]];
 composite=Expand[renorm+Total[majorana]]//RelabelIndices;
 (* First try literal equality, then strictly algebraic index relabelling.
    We intentionally do not accept numerical sample agreement, nor simply
    matching the scalar-quartic coupling count. *)
 residual=Expand[saved-composite];
 exact=TrueQ[residual===0];
 If[!exact,
   relabeled=CheckAbort[RelabelIndices[residual],$Aborted];
   exact=(relabeled=!= $Aborted &&
     (TrueQ[relabeled===0] ||
       TrueQ[TimeConstrained[Simplify[relabeled==0],15,False]]))];
 If[exact,
   attempted=True;
   fullCheck=CheckAbort[
     Quiet[CheckLagrangian[composite],{CheckLagrangian::Hermiticity}],$Aborted];
   detail=CheckAbort[
     Quiet[CheckLagrangian[composite,DetailedOutput->True],
       {CheckLagrangian::Hermiticity}],$Aborted]];
 clean=exact && TrueQ[fullCheck] && AssociationQ[detail] &&
   And@@(TrueQ[Lookup[detail,#,False]]& /@
     {"Hermiticity","CanonicallyNormalized","HeavyMassBasis",
      "GaugeInvariant","AllObjectsDefined"});
 report=<|
   "status"->If[clean,"VerifiedEquivalentReconstructionAccepted",
     If[exact,"EquivalentReconstructionFailedMatcheteChecks",
       "RenormalizableReconstructionNotAlgebraicallyIdentical"]],
   "matched_majorana_term_count"->Length[majorana],
   "renormalizable_tree_term_count"->Length[rest],
   "algebraic_equality_proven"->exact,
   "independent_matchete_check_attempted"->attempted,
   "independent_matchete_check_passed"->clean,
   "independent_hermiticity"->If[AssociationQ[detail],
     Lookup[detail,"Hermiticity","Unavailable"],"Unavailable"],
   "residual_nonzero_inputform_prefix"->If[exact,"",
     StringTake[ToString[InputForm[residual]],UpTo[600]]],
   "physical_sequential_C5_computed"->False,
   "accepted"->clean|>;
 If[clean,AssociateTo[report,"candidate"->composite]];
 T3MECheckpoint["scalar-threshold-verified-renormalizable-reconstruction-returned"];
 report
];

T3MEScalarThresholdPerform[] := Module[
 {built, sourceInt, extraQ, originals, oldPresent, status,
  b1,b2,removeA,removeB,xstatus,ystatus,free,rotated,lag,check,
  detailed,heavy,fullCount,baselineNames,oldYukawas,results,
  extraSymbols,extrasPresent,missingExtra,spurionStatus,missingSpurions,
  failureDetail, topoParts, nativeTopology, nonTopologyRotated, topoInventory,
  portalParts, nativeH2, otherRotated, portalsRotated,
  scalarParts, nativeS2, scalarRotated, yukawaParts, nativeY2,
  y1Parts, nativeY1, extraParts, nativeExtra, extraRotated,
  matchingSource, matchingResult, matchedEFT, eftPath,
  terms, llssTerms, llss, llssPath, xPresent, yPresent, fAbsent,
  xLLSS, yLLSS, oneLoopMatchingResult, oneLoopMatchedEFT,
  loopDifference, loopTerms, hardCandidates, hardRaw, hardPath,
  oneLoopEFTPath, oneLoopCorrectionPath, loopText, hardText,
  hasLoopHbar, fLoopAbsent, xLoopPresent, yLoopPresent, hardFAbsent,
  scalarEFT, treeText, treeResult, loopResult, treeMatched, loopMatched,
  correction, correctionText, completeText, deltaTerms, scalarCandidates,
  llhh, llhhText, scalarTreePath, scalarLoopPath, scalarCorrectionPath,
  scalarLLHHPath, coreCheck, detailedCore, noF, noOld,
  massX, massY, checkHeavyX, checkHeavyY,
  firstTreeLength, firstLLSSCount, treeX, treeY, firstStageOriginalCount,
  lightTreeDetail, originalTreeDetail, hermiticityTrial, hermiticityTrialDetail,
  hermiticityRewrite = "None", hermiticityAttempts = {}, treeHermiticityReport,
  hermiticityDiagnosticPath, hermiticitySectorPath, hermiticitySectorResult, stageTag, rewriteName, candidate,
  retainedFermionMass, pureBaseline, baselineFields,
  reconstruction, reconstructionProof, reconstructionPath, reconstructionClean,
  lightEigenFree, heavyEigenFree, rebasedSource, rebaseDelta, rebaseReport,
  matchAuditPath, stageSummary, stageDiagnostic, k, expr, snapText},
 If[!MatchQ[$FrontEnd,_FrontEndObject],
   T3MEFail["FrontEndUnavailable"]];
 If[Environment["T3_EXPERIMENTAL_GENERAL_QUARTICS"] === "1",
   T3MEFail["DuplicateExperimentalQuarticsOptIn"]];

 T3MECheckpoint["saved-EFT1-tree-source-preflight-started"];
 If[!FileExistsQ[treePath],
   T3MEFail["SavedEFT1TreeNotFound", treePath]];
 treeText = Quiet @ Check[Import[treePath,"Text"],$Failed];
 If[!StringQ[treeText] || StringLength[treeText]<1000 ||
    !StringContainsQ[treeText,"Field[NewScalarX"] ||
    !StringContainsQ[treeText,"Field[NewScalarY"] ||
    !StringContainsQ[treeText,"GammaCC"] ||
    StringContainsQ[treeText,"Field[NewFermion"],
   T3MEFail["SavedTreeEFT1ContentInvalid"]];
 (* This is a local Matchete artifact, not an arbitrary user program.
    Restrict obvious Wolfram evaluation/IO syntax before InputForm parsing. *)
 If[AnyTrue[{";","Get[","Import[","Export[","RunProcess[","Run[",
              "ToExpression[","Set[","SetDelayed[","Quit[","Exit[",
              "Remove[","SystemOpen[","URLRead["},StringContainsQ[treeText,#]&],
   T3MEFail["SavedEFT1TreeContainsUnsupportedExecutableSyntax"]];
 firstTreeLength=StringLength[treeText];
 T3MECheckpoint["saved-EFT1-tree-source-preflight-passed"];
 T3MECheckpoint["baseline-build-started"];
 built=BuildT3Lagrangian[model];
 If[!AssociationQ[built] || built["Status"] =!= "Success",
   T3MEFail["OriginalT3BaselineInvalid"]];
 baselineNames=built["AllowedInteractions"];
 If[Length[baselineNames] =!= 11 ||
    Count[baselineNames,_?(StringStartsQ[#,"Yukawa"]&)] =!= 2,
   T3MEFail["OriginalT3BaselineVertexInventoryChanged",
     ToString[baselineNames,InputForm]]];
 T3MECheckpoint["extra-quartic-generation-started"];
 extraQ = T3ExtendedBuildExtraQuarticCandidates[model];
 If[!ListQ[extraQ] || Length[extraQ] =!= 7 ||
    Length[DeleteDuplicates[Lookup[extraQ,"Name",{}]]] =!= 7,
   T3MEFail["SevenSourceQuarticsNotGenerated"]];
 originals=Join[
   (<|"name"->#,"class"->"Baseline"|>& /@ baselineNames),
   (<|"name"->#["Name"],"class"->"AdditionalQuartic"|>& /@ extraQ)
 ];
 T3MECheckpoint["original-interaction-assembly-started"];
 sourceInt = Expand[built["LInt"] + Total[Lookup[extraQ,"Expression",{}]]] // RelabelIndices;
 If[T3MEOldFieldsAbsentQ[sourceInt],
   T3MEFail["OriginalScalarLabelsAbsentInInternalSource",
     ToString[T3MEScalarSignatureReport[sourceInt], InputForm]]];
 extraSymbols = Table[
   Symbol["lambdaT3ExtraQ" <> StringJoin[ToString /@ extraQ[[k,"Counts"]]] <>
          "I" <> Last[StringSplit[extraQ[[k,"Name"]],"_"]]],
   {k,Length[extraQ]}];
 missingExtra = Select[extraSymbols,
   !TrueQ[T3MECouplingPresentQ[sourceInt, #]] &];
 If[Length[DeleteDuplicates[extraSymbols]] =!= 7 || missingExtra =!= {},
   Print["Missing additional Matchete Coupling labels: ",
     ToString[missingExtra, InputForm]];
   Print["Observed source internal signatures: ",
     ToString[T3MEScalarSignatureReport[sourceInt], InputForm]];
   T3MEFail["AdditionalQuarticCouplingsAbsentInOriginalSource",
     ToString[missingExtra, InputForm]]];
 oldYukawas = T3MECouplingPresentQ[sourceInt,y1] &&
             T3MECouplingPresentQ[sourceInt,y2];
 If[!oldYukawas,T3MEFail["OriginalYukawaVerticesMissing"]];

 (* Define the CG intertwiners BEFORE deregistering original field labels;
    they depend only on the already registered SU(2) representation. *)
 Print["Internalized-source representative objects: ",
   ToString[T3MEScalarSignatureReport[sourceInt], InputForm]];
 T3MECheckpoint["bridge-barred-started"];
 b1=T3MEBridge[True,T3MEBridgeBB];
 T3MECheckpoint["bridge-unbarred-started"];
 b2=T3MEBridge[False,T3MEBridgeUU];
 If[!AssociationQ[b1] || !AssociationQ[b2],
   T3MEFail["NativeSU2PseudorealBridgeFailed"]];

 (* Retain F as Heavy; replace S1/S2 by Light mass eigen-doublets. Their
    kinetic/mass terms are diagonal under FreeLag; only F is integrated out. *)
 T3MECheckpoint["remove-old-scalar-1-started"];
 removeA=Quiet@Check[RemoveField[NewScalar1];True,$Failed];
 T3MECheckpoint["remove-old-scalar-2-started"];
 removeB=Quiet@Check[RemoveField[NewScalar2];True,$Failed];
 If[removeA =!= True || removeB =!= True,
   T3MEFail["OriginalScalarDeregistrationFailed"]];
 T3MECheckpoint["register-mixing-spurions-started"];
 spurionStatus = T3MEDefineMixingSpurions[];
 If[spurionStatus =!= True,
   T3MEFail["SymbolicMixingSpurionRegistrationFailed"]];
 T3MECheckpoint["register-light-X-for-fermion-first-started"];
 xstatus=Check[
   DefineField[NewScalarX,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Light,MSX}];True,
   $Failed];
 T3MECheckpoint["register-light-Y-for-fermion-first-started"];
 ystatus=Check[
   DefineField[NewScalarY,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Light,MSY}];True,
   $Failed];
 If[xstatus =!= True || ystatus =!= True,
   T3MEFail["LightMassEigenfieldRegistrationFailed"]];
 T3MECheckpoint["fermion-heavy-two-scalars-light-FreeLag-started"];
 free=Quiet@Check[FreeLag[NewFermion,NewScalarX,NewScalarY],$Failed];
 If[free === $Failed,T3MEFail["DiagonalFreeLagFailed"]];
 T3MECheckpoint["native-topology-basis-started"];
 topoParts = T3MESeparateOriginalTopology[sourceInt];
 If[!AssociationQ[topoParts],
   T3MEFail["OriginalTopologyOperatorSeparationFailed"]];
 nativeTopology = T3MEBuildNativeTopology[];
 If[!AssociationQ[nativeTopology] ||
    !TrueQ[nativeTopology["OriginalTimesEpsilonTensorExact"]] ||
    !TrueQ[nativeTopology["SymmetricMassScalarCG"]],
   T3MEFail["NativeTopologyTensorConstructionFailed"]];
 T3MECheckpoint["native-H2-portals-started"];
 portalParts=T3MESeparateOriginalH2Portals[topoParts["RemainingInteractions"]];
 If[!AssociationQ[portalParts],
   T3MEFail["OriginalH2PortalSeparationFailed"]];
 nativeH2=T3MEBuildNativeH2Portals[];
 If[!AssociationQ[nativeH2] ||
    !TrueQ[nativeH2["ExactTensorProjectionVerified"]],
   T3MEFail["NativeH2PortalTensorConstructionFailed"]];
 T3MECheckpoint["native-S2-scalar-quartics-started"];
 scalarParts=T3MESeparateOriginalS2ScalarQuartics[
   portalParts["RemainingInteractions"]];
 If[!AssociationQ[scalarParts],
   T3MEFail["OriginalS2ScalarQuarticSeparationFailed"]];
 nativeS2=T3MEBuildNativeS2ScalarQuartics[];
 If[!AssociationQ[nativeS2] ||
    !TrueQ[nativeS2["CrossScalar"]["ExactTensorProjectionVerified"]] ||
    !TrueQ[nativeS2["S2Self"]["ExactTensorProjectionVerified"]],
   T3MEFail["NativeS2ScalarQuarticTensorConstructionFailed"]];
 T3MECheckpoint["native-Yukawa2-basis-started"];
 yukawaParts=T3MESeparateOriginalYukawa2[
   scalarParts["RemainingInteractions"]];
 If[!AssociationQ[yukawaParts],
   T3MEFail["OriginalYukawa2SeparationFailed"]];
 nativeY2=T3MEBuildNativeYukawa2[model];
 If[!AssociationQ[nativeY2] ||
    !TrueQ[nativeY2["ExactTensorProjectionVerified"]] ||
    nativeY2["OldInvariantCount"] =!= 1 ||
    nativeY2["NewInvariantCount"] =!= 1,
   T3MEFail["NativeYukawa2TensorConstructionFailed"]];
 T3MECheckpoint["native-Yukawa1-basis-started"];
 y1Parts=T3MESeparateOriginalYukawa1[yukawaParts["RemainingInteractions"]];
 If[!AssociationQ[y1Parts],
   T3MEFail["OriginalYukawa1SeparationFailed"]];
 nativeY1=T3MEBuildNativeYukawa1[model];
 If[!AssociationQ[nativeY1] ||
    !TrueQ[nativeY1["ExactTensorProjectionVerified"]] ||
    nativeY1["OldInvariantCount"] =!= 1 ||
    nativeY1["NewInvariantCount"] =!= 1,
   T3MEFail["NativeYukawa1TensorConstructionFailed"]];
 T3MECheckpoint["native-extra-quartics-started"];
 extraParts=T3MESeparateOriginalExtraQuartics[
   y1Parts["RemainingInteractions"],extraSymbols];
 If[!AssociationQ[extraParts],
   T3MEFail["OriginalExtraQuarticSeparationFailed"]];
 nativeExtra=T3MEBuildNativeExtraQuartics[model,extraQ];
 If[!AssociationQ[nativeExtra] ||
    !TrueQ[nativeExtra["AllProjectedTensorsInvariant"]] ||
    nativeExtra["SourceOperatorCount"] =!= 7 ||
    nativeExtra["RecoupledOperatorCount"] =!= 7,
   T3MEFail["NativeExtraQuarticTensorConstructionFailed"]];

 (* All source and native SU(2) CGs have now been defined in the new kernel.
    Remove the already-integrated F, retain its mass as a real coupling,
    and re-register both light EFT1 eigen-doublets as Heavy scalars. *)
 T3MECheckpoint["scalar-threshold-remove-integrated-F-started"];
 If[Quiet@Check[RemoveField[NewFermion];True,$Failed] =!= True,
   T3MEFail["IntegratedFermionDeregistrationFailed"]];
 If[Quiet@Check[DefineCoupling[MF,SelfConjugate->True];True,$Failed] =!= True,
   T3MEFail["IntegratedFermionMassCouplingRegistrationFailed"]];
 (* The canonical EOMEFT was serialized in a different Matchete kernel.
    Before changing Light to Heavy, check its Hermiticity with exactly the
    same light-X/Y field assignments used in the first matching stage.
    The absent F has already been removed, so the EFT is the correct
    field inventory for this independent check. *)
 T3MECheckpoint["saved-EFT1-tree-parse-started"];
 scalarEFT=CheckAbort[Quiet@Check[ToExpression[treeText,InputForm],$Failed],$Aborted];
 T3MECheckpoint["saved-EFT1-tree-parse-returned"];
 If[scalarEFT === $Failed || scalarEFT === $Aborted || !FreeQ[scalarEFT,NewFermion] ||
    FreeQ[scalarEFT,NewScalarX] || FreeQ[scalarEFT,NewScalarY] ||
    FreeQ[scalarEFT,GammaCC],
   T3MEFail["SavedEFT1TreeParseOrFieldPreflightFailed"]];
 T3MECheckpoint["scalar-threshold-light-EFT1-hermiticity-preflight-started"];
 lightTreeDetail=CheckAbort[
   Quiet[CheckLagrangian[scalarEFT,DetailedOutput->True],
     {CheckLagrangian::Hermiticity}],$Aborted];
 T3MECheckpoint["scalar-threshold-light-EFT1-hermiticity-preflight-returned"];
 Print["Saved canonical EFT1 before heavy reclassification: ",
   ToString[<|"Hermiticity"->If[AssociationQ[lightTreeDetail],
       Lookup[lightTreeDetail,"Hermiticity",Missing["Absent"]],$Failed],
     "CanonicallyNormalized"->If[AssociationQ[lightTreeDetail],
       Lookup[lightTreeDetail,"CanonicallyNormalized",Missing["Absent"]],$Failed]|>,InputForm]];
 (* Capture the actual scalar free Lagrangian while X and Y are still
    registered LIGHT.  The incoming EFT was serialized with this exact
    mass-power-counting assignment, so it must not be sent unchanged to
    Match after redefining those fields as Heavy. *)
 T3MECheckpoint["scalar-threshold-light-scalar-FreeLag-capture-started"];
 lightEigenFree=CheckAbort[FreeLag[NewScalarX,NewScalarY] // RelabelIndices,$Aborted];
 If[MemberQ[{$Aborted,$Failed},lightEigenFree],
   T3MEFail["ScalarThresholdLightFreeLagCaptureFailed"]];
 T3MECheckpoint["scalar-threshold-light-scalar-FreeLag-capture-returned"];
 T3MECheckpoint["scalar-threshold-reclassify-X-Y-started"];
 If[Quiet@Check[RemoveField[NewScalarX];True,$Failed] =!= True ||
    Quiet@Check[RemoveField[NewScalarY];True,$Failed] =!= True,
   T3MEFail["EFT1LightScalarDeregistrationFailed"]];
 checkHeavyX=Quiet@Check[
   DefineField[NewScalarX,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Heavy,MSX}];True,$Failed];
 checkHeavyY=Quiet@Check[
   DefineField[NewScalarY,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Heavy,MSY}];True,$Failed];
 If[checkHeavyX =!= True || checkHeavyY =!= True,
   T3MEFail["ScalarThresholdHeavyFieldRegistrationFailed"]];
 (* Re-registering the heavy fields does not retroactively rebuild free
    terms constructed in a kernel with Mass->{Light,...}.  Obtain the heavy
    free terms under the CURRENT registry, then replace the old light free
    terms only in the explicitly opted-in leading-C5 matching subtheory.
    Any mismatch is exposed by CheckLagrangian; this is NOT an equality claim
    between light and heavy power counting. *)
 T3MECheckpoint["scalar-threshold-heavy-scalar-FreeLag-capture-started"];
 heavyEigenFree=CheckAbort[FreeLag[NewScalarX,NewScalarY] // RelabelIndices,$Aborted];
 If[MemberQ[{$Aborted,$Failed},heavyEigenFree],
   T3MEFail["ScalarThresholdHeavyFreeLagCaptureFailed"]];
 T3MECheckpoint["scalar-threshold-heavy-scalar-FreeLag-capture-returned"];
 (* Save the diagnostic status of the full theory before any optional
    leading-C5 projection. This mode does not certify full-EFT Hermiticity. *)
 fullSavedTreeHermiticity=If[AssociationQ[lightTreeDetail],
   Lookup[lightTreeDetail,"Hermiticity","Unavailable"],"Unavailable"];
 leadingC5Partition=<|"status"->"NotRequested"|>;
 If[TrueQ[$T3MELeadingC5Only],
   T3MECheckpoint["scalar-threshold-leading-C5-sector-projection-started"];
   leadingC5Partition=T3MELeadingC5OneLoopProjection[scalarEFT];
   If[Lookup[leadingC5Partition,"status",""]=!=
       "ExactLeadingC5OperatorPartition",
     T3MEFail["LeadingC5SectorInventoryFailed",
       ToString[KeyDrop[leadingC5Partition,{"candidate"}],InputForm]]];
   scalarEFT=leadingC5Partition["candidate"];
   T3MECheckpoint["scalar-threshold-leading-C5-sector-projection-returned"];
   (* A power-counting-aware replacement of the two scalar free
      Lagrangians, not a replacement of interaction vertices or LLSS.
      Keep this scoped to the explicit restricted matching experiment. *)
   T3MECheckpoint["scalar-threshold-light-to-heavy-free-rebase-started"];
   rebaseDelta=Expand[heavyEigenFree-lightEigenFree] // RelabelIndices;
   rebasedSource=Expand[scalarEFT-lightEigenFree+heavyEigenFree] // RelabelIndices;
   If[rebasedSource===$Aborted || rebasedSource===$Failed ||
      FreeQ[rebasedSource,NewScalarX] || FreeQ[rebasedSource,NewScalarY] ||
      FreeQ[rebasedSource,GammaCC],
      T3MEFail["ScalarThresholdFreeLagRebaseInvalid"]];
   rebaseReport=<|
     "status"->"HeavyScalarFreeLagRebaseAttemptedNotYetVerifiedByMatch",
     "mode"->"LeadingC5OneLoopSectorOnly",
     "light_free_head"->ToString[Head[lightEigenFree],InputForm],
     "heavy_free_head"->ToString[Head[heavyEigenFree],InputForm],
     "free_lagrangians_structurally_identical"->TrueQ[lightEigenFree===heavyEigenFree],
     "power_counting_delta_is_zero"->TrueQ[rebaseDelta===0],
     "delta_contains_X"->!FreeQ[rebaseDelta,NewScalarX],
     "delta_contains_Y"->!FreeQ[rebaseDelta,NewScalarY],
     "delta_inputform_prefix"->StringTake[ToString[InputForm[rebaseDelta]],UpTo[1800]],
     "full_saved_eft_unchanged"->True,
     "physical_C5_computed"->False|>;
   Export[FileNameJoin[{DirectoryName[outPath],
      FileBaseName[outPath]<>"_free_lagrangian_rebase.json"}],
      rebaseReport,"RawJSON"];
   scalarEFT=rebasedSource;
   T3MECheckpoint["scalar-threshold-light-to-heavy-free-rebase-returned"];
   Print["Opt-in leading-C5 one-loop subtheory: excluded ",
     leadingC5Partition["excluded_count"],
     " spectator four-heavy-scalar quartics; retained LLSS=",
     leadingC5Partition["LLSS_count"],
     "; Higgs-bearing quartics=",leadingC5Partition["Higgs_quartic_count"],
     "; FULL EFT Hermiticity is NOT certified"];
 ];
 T3MECheckpoint["scalar-threshold-EFT1-lagrangian-check-started"];
 (* Do not use Check[CheckLagrangian[...,],$Failed] here: Matchete may issue
    nonfatal diagnostic messages even when its returned check is True.
    Match the first threshold and production SafeStage use CheckAbort only. *)
 coreCheck=CheckAbort[CheckLagrangian[scalarEFT],$Aborted];
 T3MECheckpoint["scalar-threshold-ordinary-lagrangian-check-returned"];
 detailedCore=CheckAbort[
   CheckLagrangian[scalarEFT,DetailedOutput->True],$Aborted];
 T3MECheckpoint["scalar-threshold-detailed-lagrangian-check-returned"];
 Print["Scalar-threshold CheckLagrangian: ",InputForm[coreCheck]];
 (* Check whether only Matchete's representation of Hermitian operators
    changed during the EOMEFT/serialization transition. Only attempt
    documented equivalence-preserving simplification functions; NEVER
    insert HC terms or replace the EFT by (L + HC[L])/2.

    Each rewrite must pass the *entire* ordinary CheckLagrangian plus the
    detailed Hermiticity, canonical, heavy-mass and gauge checks. *)
 originalTreeDetail=detailedCore;
 If[!TrueQ[coreCheck] || !AssociationQ[detailedCore] ||
    !TrueQ[Lookup[detailedCore,"HeavyMassBasis",False]],
   If[AssociationQ[detailedCore] &&
      Lookup[detailedCore,"Hermiticity",Missing["Unknown"]] === False &&
      TrueQ[Lookup[detailedCore,"HeavyMassBasis",False]] &&
      TrueQ[Lookup[detailedCore,"CanonicallyNormalized",False]] &&
      TrueQ[Lookup[detailedCore,"GaugeInvariant",False]],
     Do[
       rewriteName=stageTag;
       T3MECheckpoint["scalar-threshold-hermiticity-equivalence-"<>rewriteName<>"-started"];
       candidate=CheckAbort[
         Quiet[Switch[rewriteName,
            "OriginalRelabel", RelabelIndices[scalarEFT],
            "ExpandOnly", Expand[scalarEFT],
            "ExpandRelabel", RelabelIndices[Expand[scalarEFT]],
            "HcSimplify", RelabelIndices[HcSimplify[scalarEFT]],
            "GreensSimplify", RelabelIndices[GreensSimplify[scalarEFT]],
            _, $Failed]],$Aborted];
       If[candidate===$Failed || candidate===$Aborted ||
          !FreeQ[candidate,Verbatim[NewFermion],{0,Infinity}] ||
          FreeQ[candidate,Verbatim[NewScalarX],{0,Infinity}] ||
          FreeQ[candidate,Verbatim[NewScalarY],{0,Infinity}] ||
          FreeQ[candidate,GammaCC],
         AppendTo[hermiticityAttempts,<|"method"->rewriteName,
           "status"->"RewriteFailedOrInvalid"|>];Continue[]];
       hermiticityTrial=CheckAbort[
         Quiet[CheckLagrangian[candidate],{CheckLagrangian::Hermiticity}],$Aborted];
       hermiticityTrialDetail=CheckAbort[
         Quiet[CheckLagrangian[candidate,DetailedOutput->True],
           {CheckLagrangian::Hermiticity}],$Aborted];
       AppendTo[hermiticityAttempts,<|"method"->rewriteName,
         "ordinary"->ToString[hermiticityTrial,InputForm],
         "hermiticity"->If[AssociationQ[hermiticityTrialDetail],
           Lookup[hermiticityTrialDetail,"Hermiticity","Unavailable"],"Unavailable"],
         "canonical"->If[AssociationQ[hermiticityTrialDetail],
           Lookup[hermiticityTrialDetail,"CanonicallyNormalized","Unavailable"],"Unavailable"]|>];
       If[TrueQ[hermiticityTrial] && AssociationQ[hermiticityTrialDetail] &&
          TrueQ[Lookup[hermiticityTrialDetail,"Hermiticity",False]] &&
          TrueQ[Lookup[hermiticityTrialDetail,"CanonicallyNormalized",False]] &&
          TrueQ[Lookup[hermiticityTrialDetail,"HeavyMassBasis",False]] &&
          TrueQ[Lookup[hermiticityTrialDetail,"GaugeInvariant",False]] &&
          TrueQ[Lookup[hermiticityTrialDetail,"AllObjectsDefined",False]],
          scalarEFT=candidate;
          coreCheck=hermiticityTrial;
          detailedCore=hermiticityTrialDetail;
          hermiticityRewrite=rewriteName;
          Break[]],
       {stageTag,{"OriginalRelabel","ExpandOnly","ExpandRelabel","HcSimplify","GreensSimplify"}}]
   ];
 ];
 (* If a genuine Hermiticity failure remains, compare the saved EOMEFT
    against the original UV renormalizable X/Y interactions plus exactly its
    matched LLSS. Only exact equality AND a full new Matchete check permit
    a canonical representation replacement. *)
 reconstruction=<|"status"->"NotAttemptedOriginalPasses","accepted"->False|>;
 reconstructionPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_reconstruction_audit.json"}];
 If[!TrueQ[coreCheck] && AssociationQ[detailedCore] &&
    Lookup[detailedCore,"Hermiticity",True]===False,
   reconstruction=T3MEVerifiedRenormalizableReconstruction[
     scalarEFT,built,extraParts,nativeTopology,nativeH2,nativeS2,nativeExtra];
   reconstructionProof=KeyDrop[reconstruction,{"candidate"}];
   Quiet@Check[Export[reconstructionPath,reconstructionProof,"RawJSON"],$Failed];
   Print["Scalar-threshold reconstruction: ",
      ToString[KeyTake[reconstructionProof,{"status","algebraic_equality_proven",
        "independent_matchete_check_passed"}],InputForm]];
   If[TrueQ[Lookup[reconstruction,"accepted",False]],
     scalarEFT=reconstruction["candidate"];
     coreCheck=True;
     detailedCore=CheckAbort[
       CheckLagrangian[scalarEFT,DetailedOutput->True],$Aborted];
     If[!AssociationQ[detailedCore] ||
        !And@@(TrueQ[Lookup[detailedCore,#,False]]& /@
          {"Hermiticity","CanonicallyNormalized","HeavyMassBasis",
           "GaugeInvariant","AllObjectsDefined"}),
       T3MEFail["ReconstructionValidationNotStable"]];
     hermiticityRewrite="VerifiedRenormalizableReconstruction"]];
 (* Always export compact diagnostics so a true Hermiticity failure can be
    distinguished from a registration problem without a 100-kB box dump. *)
 hermiticityDiagnosticPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_hermiticity_diagnostics.json"}];
 treeHermiticityReport=<|
   "model"->modelName,
   "matching_scope"->If[TrueQ[$T3MELeadingC5Only],
     "LeadingC5OneLoopSectorOnly","FullEFT"],
   "full_saved_eft_hermiticity"->fullSavedTreeHermiticity,
   "excluded_four_heavy_scalar_quartic_terms"->Lookup[leadingC5Partition,
     "excluded_count",0],
   "source"->FileNameTake[treePath],
   "light_EFT1_hermiticity"->If[AssociationQ[lightTreeDetail],
     Lookup[lightTreeDetail,"Hermiticity","Unavailable"],"Unavailable"],
   "heavy_EFT1_original_hermiticity"->If[AssociationQ[originalTreeDetail],
     Lookup[originalTreeDetail,"Hermiticity","Unavailable"],"Unavailable"],
   "heavy_EFT1_original_canonical"->If[AssociationQ[originalTreeDetail],
     Lookup[originalTreeDetail,"CanonicallyNormalized","Unavailable"],"Unavailable"],
   "heavy_EFT1_original_mass_basis"->If[AssociationQ[originalTreeDetail],
     Lookup[originalTreeDetail,"HeavyMassBasis","Unavailable"],"Unavailable"],
   "equivalence_rewrite_accepted"->hermiticityRewrite,
   "reconstruction_audit_file"->If[FileExistsQ[reconstructionPath],
      FileNameTake[reconstructionPath],""],
   "equivalence_rewrite_attempts"->hermiticityAttempts,
   "final_ordinary_CheckLagrangian"->ToString[coreCheck,InputForm],
   "final_hermiticity"->If[AssociationQ[detailedCore],
     Lookup[detailedCore,"Hermiticity","Unavailable"],"Unavailable"],
   "physical_sequential_C5_computed"->False|>;
 Quiet@Check[Export[hermiticityDiagnosticPath,treeHermiticityReport,"RawJSON"],$Failed];
 Print["Scalar-threshold Hermiticity audit: ",
   ToString[KeyTake[treeHermiticityReport,{
     "light_EFT1_hermiticity","heavy_EFT1_original_hermiticity",
     "equivalence_rewrite_accepted","final_hermiticity"}],InputForm]];
 If[!TrueQ[coreCheck] || !AssociationQ[detailedCore] ||
    !TrueQ[Lookup[detailedCore,"Hermiticity",False]] ||
    !TrueQ[Lookup[detailedCore,"HeavyMassBasis",False]],
   hermiticitySectorPath=FileNameJoin[{DirectoryName[outPath],
     FileBaseName[outPath]<>"_hermiticity_sector_audit.json"}];
   hermiticitySectorResult=T3MEHermiticitySectorAudit[
     scalarEFT,hermiticitySectorPath];
   Print["Scalar-threshold Hermiticity sector diagnostic: ",hermiticitySectorPath];
   Print["Scalar-threshold diagnostic file: ",hermiticityDiagnosticPath];
   T3MEFail["SavedEFT1TreeHeavyScalarCheckFailed",
     "ordinary="<>ToString[coreCheck,InputForm]<>
     "; Hermiticity="<>ToString[If[AssociationQ[detailedCore],
       Lookup[detailedCore,"Hermiticity",False],"Unavailable"],InputForm]<>
     "; diagnostic="<>FileNameTake[hermiticityDiagnosticPath]]];
 T3MECheckpoint["scalar-threshold-match-loader-started"];
 matchingSource=FileNameJoin[{scriptDir,"RunMatching.wl"}];
 If[!FileExistsQ[matchingSource],T3MEFail["MatchingFunctionsMissing"]];
 Get[matchingSource];
 If[!TrueQ[Length[DownValues[RunT3Matching]]>0],
   T3MEFail["MatchingFunctionsUnavailable"]];
 (* Store the exact Matchete stage evidence even if the subsequent
    loop-correction guard fails.  In particular, RunT3Matching's Success
    only certifies that its stages returned rather than $Failed; warnings
    about heavy fields being light require independent inspection. *)
 matchAuditPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_matching_stage_audit.json"}];
 T3MECheckpoint["scalar-threshold-tree-Match-started"];
 treeResult=CheckAbort[RunT3Matching[scalarEFT,5,0],$Aborted];
 T3MECheckpoint["scalar-threshold-tree-Match-returned"];
 If[!AssociationQ[treeResult] || Lookup[treeResult,"Status",""]=!="Success" ||
    !KeyExistsQ[treeResult,"MatchedEFT"],
   T3MEFail["ScalarThresholdTreeMatchingFailed",
     ToString[If[AssociationQ[treeResult],Lookup[treeResult,"Status","Unknown"],
       treeResult],InputForm]]];
 treeMatched=treeResult["MatchedEFT"];
 scalarTreePath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_sm_tree.inputform.txt"}];
 If[Quiet@Check[Export[scalarTreePath,ToString[InputForm[treeMatched]],"Text"],
    $Failed]===$Failed,T3MEFail["ScalarThresholdTreeExportFailed"]];
 T3MECheckpoint["scalar-threshold-one-loop-Match-started"];
 loopResult=CheckAbort[RunT3Matching[scalarEFT,5,1],$Aborted];
 T3MECheckpoint["scalar-threshold-one-loop-Match-returned"];
 If[!AssociationQ[loopResult] || Lookup[loopResult,"Status",""]=!="Success" ||
    !KeyExistsQ[loopResult,"MatchedEFT"],
   T3MEFail["ScalarThresholdOneLoopMatchingFailed",
     ToString[If[AssociationQ[loopResult],Lookup[loopResult,"Status","Unknown"],
       loopResult],InputForm]]];
 loopMatched=loopResult["MatchedEFT"];
 (* Export stage diagnostics *before* checking that the resulting EFT
    actually contains the scalar-loop correction. *)
 stageSummary=Association@Table[k->Module[{v,textRep},
   v=Lookup[treeResult,k,Missing["StageAbsent"]];
   textRep=ToString[InputForm[v]];
   <|"head"->ToString[Head[v],InputForm],
     "characters"->StringLength[textRep],
     "explicit_hbar"->StringContainsQ[textRep,"hbar"],
     "contains_X"->StringContainsQ[textRep,"Field[NewScalarX"],
     "contains_Y"->StringContainsQ[textRep,"Field[NewScalarY"],
     "contains_GammaCC"->StringContainsQ[textRep,"GammaCC"],
     "prefix"->StringTake[textRep,UpTo[1100]]|>],
   {k,{"RawEFT","EOMEFT","MatchedEFT"}}];
 stageDiagnostic=Association@Table[k->Module[{v,textRep},
   v=Lookup[loopResult,k,Missing["StageAbsent"]];
   textRep=ToString[InputForm[v]];
   <|"head"->ToString[Head[v],InputForm],
     "characters"->StringLength[textRep],
     "explicit_hbar"->StringContainsQ[textRep,"hbar"],
     "contains_X"->StringContainsQ[textRep,"Field[NewScalarX"],
     "contains_Y"->StringContainsQ[textRep,"Field[NewScalarY"],
     "contains_GammaCC"->StringContainsQ[textRep,"GammaCC"],
     "prefix"->StringTake[textRep,UpTo[1100]]|>],
   {k,{"RawEFT","EOMEFT","MatchedEFT"}}];
 Export[matchAuditPath,<|
   "status"->"MatchStageAuditBeforeLoopValidation",
   "model"->modelName,"matching_scope"->If[TrueQ[$T3MELeadingC5Only],
     "LeadingC5OneLoopSectorOnly","FullEFT"],
   "tree_stage"->stageSummary,"one_loop_stage"->stageDiagnostic,
   "full_eft_validated"->!TrueQ[$T3MELeadingC5Only],
   "physical_sequential_C5_computed"->False|>,"RawJSON"];
 correction=Expand[loopMatched-treeMatched];
 correctionText=ToString[InputForm[correction]];
 completeText=ToString[InputForm[loopMatched]];
 If[correction === 0 || !StringContainsQ[correctionText,"hbar"] ||
    StringContainsQ[completeText,"Field[NewScalarX"] ||
    StringContainsQ[completeText,"Field[NewScalarY"] ||
    StringContainsQ[completeText,"Field[NewFermion"],
   (Print["Scalar-threshold diagnostic: tree/loop stage audit -> ",matchAuditPath];
    Print["  loop correction zero: ",correction===0,
      "; has hbar: ",StringContainsQ[correctionText,"hbar"],
      "; matched EFT retains X/Y/F: ",
      Or@@(StringContainsQ[completeText,#]& /@
        {"Field[NewScalarX","Field[NewScalarY","Field[NewFermion"})];
    T3MEFail["ScalarThresholdLoopCorrectionInvalid",
       "See "<>FileNameTake[matchAuditPath]])];
 scalarLoopPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_sm_tree_plus_loop.inputform.txt"}];
 scalarCorrectionPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_scalar_one_loop_correction.inputform.txt"}];
 If[Quiet@Check[Export[scalarLoopPath,completeText,"Text"],$Failed]===$Failed ||
    Quiet@Check[Export[scalarCorrectionPath,correctionText,"Text"],$Failed]===$Failed,
   T3MEFail["ScalarThresholdLoopExportFailed"]];
 T3MECheckpoint["scalar-threshold-LLHH-extract-started"];
 deltaTerms=With[{expanded=Expand[correction]},
   If[Head[expanded]===Plus,List@@expanded,{expanded}]];
 scalarCandidates=Select[deltaTerms,Function[term,
   Module[{s=ToString[InputForm[term]]},
     StringContainsQ[s,"GammaCC"] &&
     StringCount[s,"Field[H, Scalar"] === 2 &&
     StringCount[s,"Field[l, Fermion"] === 2 &&
     !StringContainsQ[s,"Field[NewScalarX"] &&
     !StringContainsQ[s,"Field[NewScalarY"] &&
     !StringContainsQ[s,"Field[NewFermion"]]]];
 llhh=If[scalarCandidates==={},0,Total[scalarCandidates]];
 llhhText=ToString[InputForm[llhh]];
 scalarLLHHPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_raw_scalar_llhh.inputform.txt"}];
 If[Quiet@Check[Export[scalarLLHHPath,llhhText,"Text"],$Failed]===$Failed,
   T3MEFail["ScalarThresholdLLHHExportFailed"]];
 T3MECheckpoint["scalar-threshold-LLHH-extract-returned"];
 Print["T3 scalar-threshold tree+loop matching: total loop terms=",
   Length[deltaTerms],"; raw LLHH candidates=",Length[scalarCandidates]];
 <|
   "format"->"t3-mass-eigen-eft1-scalar-threshold-probe-v1",
   "status"->"ScalarThresholdOneLoopRawSectorsExtractedNoEFT1Running",
   "model"->modelName,
   "matching_scope"->If[TrueQ[$T3MELeadingC5Only],
     "LeadingC5OneLoopSectorOnly","FullEFT"],
   "full_saved_eft_hermiticity"->fullSavedTreeHermiticity,
   "excluded_four_heavy_scalar_quartic_terms"->Lookup[leadingC5Partition,
      "excluded_count",0],
   "full_eft_validated"->If[TrueQ[$T3MELeadingC5Only],False,True],
   "full_saved_eft_unchanged_on_disk"->True,
   "input_eft1_tree"->FileNameTake[treePath],
   "input_eft1_tree_character_count"->firstTreeLength,
   "eigenfield_input_yukawas_and_quartics_reconstructed"->True,
   "fermion_removed_before_scalar_matching"->True,
   "heavy_scalar_fields"->{"NewScalarX","NewScalarY"},
   "scalar_heavy_mass_basis_detailed_check_passed"->True,
   "hermiticity_check_passed"->True,
   "hermiticity_applies_to_matching_subtheory_only"->TrueQ[$T3MELeadingC5Only],
   "canonical_EOMEFT_hermiticity_rewrite"->hermiticityRewrite,
   "hermiticity_diagnostic_file"->FileNameTake[hermiticityDiagnosticPath],
   "reconstruction_audit_file"->If[hermiticityRewrite==="VerifiedRenormalizableReconstruction",
       FileNameTake[reconstructionPath],""],
   "tree_matching_completed"->True,"one_loop_matching_completed"->True,
   "scalar_matching_stage_audit_file"->FileNameTake[matchAuditPath],
   "scalar_free_lagrangian_rebased"->TrueQ[$T3MELeadingC5Only],
   "scalar_one_loop_correction_hbar_present"->True,
   "raw_scalar_llhh_term_count"->Length[scalarCandidates],
   "scalar_loop_difference_term_count"->Length[deltaTerms],
   "sm_tree_file"->FileNameTake[scalarTreePath],
   "sm_one_loop_file"->FileNameTake[scalarLoopPath],
   "scalar_correction_file"->FileNameTake[scalarCorrectionPath],
   "raw_scalar_llhh_file"->FileNameTake[scalarLLHHPath],
   "no_scalar_fields_in_matched_eft"->True,
   "eft1_running_performed"->False,
   "hard_pole_counterterms_combined"->False,
   "hard_pole_rge_certified"->False,
   "physical_sequential_C5_computed"->False,
   "physical_matching_performed"->False
 |>
];

run=CheckAbort[
  UsingFrontEnd[Catch[T3MEScalarThresholdPerform[],"T3MassEigenStop"]],$Aborted];
If[run === $Aborted || run === $Failed || !AssociationQ[run],
  If[!FileExistsQ[outPath],
    T3MEOutput[<|"status"->"UncaughtScalarThresholdError",
      "model"->modelName,"last_stage"->$T3MELastStage,
      "stage_history"->$T3MEStageHistory,
      "kernel_result_inputform"->ToString[run,InputForm],
      "message_list_inputform"->ToString[$MessageList,InputForm],
      "physical_matching_performed"->False|>]];
  Exit[5]];
T3MEOutput[run];
If[run["status"] =!= "ScalarThresholdOneLoopRawSectorsExtractedNoEFT1Running",
  Exit[5]];
(* END_T3ME_JOINT_BODY *)
];
