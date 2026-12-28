(* Native scalar threshold: mixed-complex, ordinary, phase-resolved singlet.
   Each guarded route retains its existing CLI and evidence contract. *)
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

If[MemberQ[{"scalar-ordinary","scalar-split-real"},$T3ThresholdMode],
(* BEGIN_BODY_scalar-ordinary *)
T3AlphaKey[term_] := T3NativeAlphaIndexKey[term, "T3GenericDummy"];
model = T3ModelFromClass[modelClass, alpha, 3];
If[!AssociationQ[model], T3Fail[6, "Unknown model in T3 catalogue"]];
label = modelClass <> "_" <> If[alpha >= 0, "+", ""] <> ToString[alpha];
(* Same physical matching kernel, with explicit basis-specific provenance.
   The split-real route is experimental; it does not certify a general complex phase. *)
basisKind=If[splitInventory,"split-real","ordinary"];
preSpec=T3ScalarThresholdSpec[model,basisKind];
If[!AssociationQ[preSpec],
  T3Fail[7,"Requested scalar basis does not match the UV representation"]];
groups=T3ScalarSpeciesFieldNames[model,basisKind];
scalarFieldNames=SymbolName /@ preSpec["fields"];
scalarMassSymbols=preSpec["masses"];
If[SetT3HeavyFields[{"F"}] === $Failed,
  T3Fail[8, "Cannot reconstruct the full-general F-only UV registry"]
];
built = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[model]], $Aborted];
If[!AssociationQ[built] || Lookup[built, "Status", ""] =!= "Success" ||
   !TrueQ[Lookup[built, "AllScalarExtensionsRequested", False]] ||
   Lookup[built, "AdditionalQuadraticsIncluded", -1] =!= Boole[splitInventory] ||
   Lookup[built, "AdditionalYukawasIncluded", -1] =!= Boole[splitInventory] ||
   If[extendedInventory,
      Lookup[built, "AdditionalQuarticsIncluded", -1] =!=
        Lookup[built, "AdditionalQuarticsExpected", -2] ||
      (!splitInventory && Lookup[built, "AdditionalQuarticsIncluded", -1] =!=
        If[MemberQ[{"B", "C"}, modelClass], 1, 0]),
      Lookup[built, "AdditionalQuarticsIncluded", -1] =!= 0],
  T3Fail[9, "Scalar inventory incomplete or unexpected for the selected basis/mode"]
];
treeString = Import[sourceFiles[[1]], "Text"];
If[!StringQ[treeString] || StringLength[treeString] < 1000 ||
    StringContainsQ[treeString, "Field[NewFermion,"] ||
    !AllTrue[scalarFieldNames,StringContainsQ[treeString,"Field["<>#<>","]&] ||
    (splitInventory && StringContainsQ[treeString,
      "Field["<>SymbolName[T3SelfBasisSpec[model]["original"]]<>","]),
  T3Fail[10, "InputForm does not encode an F-free EFT1 in the requested scalar basis"]
];
(* Keep the established ordinary import order. Split-real field symbols
   are only restored below; defer its parse until the registry is present. *)
If[!splitInventory,
  tree=Quiet@Check[ToExpression[treeString,InputForm],$Failed];
  If[tree===$Failed || AtomQ[tree],T3Fail[11,"Invalid saved tree InputForm"]]];
seeds = Quiet @ Check[Import[#, "RawJSON"] & /@ sourceFiles[[2 ;; 3]], $Failed];
If[!ListQ[seeds] || !AllTrue[seeds, AssociationQ] ||
   Lookup[seeds[[1]], "IntegratedFields", {}] =!= {"F"} ||
   Lookup[seeds[[1]], "ActiveHeavyFields", {}] =!= {"S1", "S2"} ||
   Lookup[seeds[[1]], "TreeWilsonTermCount", 0] < 2,
  T3Fail[12, "Saved native F-only LLSS seed incomplete"]
];
If[splitInventory,
  selfSpec=T3SelfBasisSpec[model];
  treeDigest=IntegerString[FileHash[sourceFiles[[1]],"SHA256"],16,64];
  metadata=Lookup[seeds[[1]],"SelfBilinearMassBasis",<||>];
  priorStatus=Quiet@Check[Import[FileNameJoin[{sourceDir,"..","native_status.json"}],"RawJSON"],$Failed];
  priorBasis=Quiet@Check[Import[FileNameJoin[{sourceDir,"..","self_mass_basis.json"}],"RawJSON"],$Failed];
  If[!AssociationQ[metadata] || !AssociationQ[priorStatus] ||
     Lookup[priorStatus,"model",""] =!= label ||
     Lookup[priorStatus,"status",""] =!= "FThresholdTreeWilsonExported" ||
     Lookup[priorStatus,"integrated_fields",{}] =!= {"F"} ||
     Lookup[priorStatus,"self_bilinear_mass_basis",None] =!= metadata ||
     Lookup[priorStatus,"tree_wilson_term_count",-1] =!= seeds[[1]]["TreeWilsonTermCount"] ||
     priorBasis =!= metadata ||
     Lookup[metadata,"mass_basis_kind",""] =!= "RealSelfBilinearSplitLightFields" ||
     Lookup[metadata,"split_species",0] =!= selfSpec["species"] ||
     Lookup[metadata,"original_scalar",""] =!= SymbolName[selfSpec["original"]] ||
     Lookup[metadata,"minus_field",""] =!= SymbolName[selfSpec["minus"]] ||
     Lookup[metadata,"plus_field",""] =!= SymbolName[selfSpec["plus"]] ||
     Lookup[metadata,"minus_mass_symbol",""] =!= SymbolName[selfSpec["minus_mass"]] ||
     Lookup[metadata,"plus_mass_symbol",""] =!= SymbolName[selfSpec["plus_mass"]] ||
     Lookup[metadata,"complex_self_bilinear_phase_supported",True] =!= False ||
     !TrueQ[Lookup[metadata,"holomorphic_bilinear_absorbed_into_split_free_masses",False]] ||
     Lookup[seeds[[1]],"WilsonSeedSource",""] =!= "MatcheteFThresholdTreeReclassifiedForSplitLightScalarFields" ||
     Lookup[seeds[[2]],"Format",""] =!= "t3-split-real-eft1-quartic-inventory-v1" ||
     Lookup[seeds[[2]],"Model",""] =!= label ||
     !StringQ[treeDigest] || StringLength[treeDigest]=!=64 ||
     !AllTrue[seeds,Lookup[#,"TreeSourceSHA256",None]===treeDigest &&
          Lookup[#,"FieldCountMethod",""]==="StructuralPolynomialDegreeV1"&] ||
     Lookup[seeds[[2]],"SelfBilinearMassBasis",None] =!= metadata,
    T3Fail[12,"Split-real EFT1 metadata does not agree with model, stage and saved field basis"]];
];
(* Restore all source CGs with strict collision checks for the new route.
   Reconstruct the registered physical scalar fields before reading InputForm. *)
restored = T3RestoreSeedCGs[seeds,
  Function[item,T3Fail[13,"Native CG restoration failed",<|"Name"->item["Name"]|>]],splitInventory];
scalarSpec = T3RestoreScalarThresholdRegistry[model,basisKind,
  Function[{},T3Fail[14,"Cannot classify scalar threshold"]],
  Function[{},T3Fail[14,"Cannot register all scalars as heavy and remove F"]]];
fields = GetFields[];
heavyFlags = TrueQ /@ (Lookup[Lookup[fields, #, <||>], Heavy, False] & /@ scalarSpec["fields"]);
If[!AllTrue[heavyFlags,TrueQ] || KeyExistsQ[fields, NewFermion],
  T3Fail[15, "Invalid scalar-only heavy field registry"]
];
If[splitInventory,
  tree=Quiet@Check[ToExpression[treeString,InputForm],$Failed];
  If[tree===$Failed || AtomQ[tree] || T3SelfMassTermQ[tree] ||
     !FreeQ[tree,NewFermion] ||
     !AllTrue[scalarFieldNames,T3NativeFieldDegree[tree,{#}]>0&] ||
     !With[{original=selfSpec["original"]},FreeQ[tree,original]],
    T3Fail[11,"Invalid saved tree or unabsorbed self-bilinear"]];
];
missingCGNames = T3MissingCGNames[{tree}];
If[missingCGNames =!= {},
  T3Fail[15,"Saved EFT1 contains unregistered CG tensors",
    <|"Names"->(T3Text /@ missingCGNames)|>]];
If[splitInventory,
  sectors=T3NativeScalarSectors[tree,groups];
  seedTerms=Lookup[seeds[[1]],"TreeWilsonTerms",{}];
  quarticTerms=Lookup[seeds[[2]],"ScalarQuarticTerms",{}];
  If[!ListQ[seedTerms] || !ListQ[quarticTerms] || !AllTrue[Join[seedTerms,quarticTerms],AssociationQ] ||
     Length[seedTerms] =!= seeds[[1]]["TreeWilsonTermCount"] ||
     Length[quarticTerms] =!= Lookup[seeds[[2]],"ScalarQuarticTermCount",-1] ||
     Length[quarticTerms]===0,
    T3Fail[12,"Incomplete split-real Wilson/quartic inventory"]];
  readSeed[records_List] := Quiet@Check[ToExpression[#["TermInputForm"],InputForm]& /@ records,$Failed];
  savedWilson=readSeed[seedTerms]; savedQuartics=readSeed[quarticTerms];
  If[!ListQ[savedWilson] || !ListQ[savedQuartics] ||
     Sort[T3AlphaKey /@ savedWilson] =!= Sort[T3AlphaKey /@ sectors["Wilson"]] ||
     Sort[T3AlphaKey /@ savedQuartics] =!= Sort[T3AlphaKey /@ sectors["Quartics"]],
    T3Fail[12,"Split-real seed term inventory differs from the complete saved EFT1"]];
];
(* Matchete tree was produced with all scalars LIGHT. Promote exactly
   the physical mass labels to EFTOrder 0 for the joint scalar threshold. *)
promote[x_] := T3ScalarMassOrder[x,scalarSpec["masses"],1,0];
demote[x_] := T3ScalarMassOrder[x,scalarSpec["masses"],0,1];
sourceCounts = (Count[tree, Matchete`Coupling[#, {}, 1], Infinity] & /@
   scalarMassSymbols);
(* D(+2) source error, demonstrated by the failed local CheckLagrangian:
     y1[p,r] y2[q,r] / MF[r]  -> NFlavor[r] occurs THREE times.
   This is a diagonal heavy-mass *coefficient*, not a valid Matchete
   contraction. Replacing only MF[r] by symbolic MF[] produces a one-heavy-
   eigenvalue scalar-matching TEMPLATE while retaining both Yukawa matrices
   and the full lepton flavour structure. The original tree is unchanged.
   It is incorrect to evaluate this template once with an average MF and
   claim a full three-mass result. A downstream assembler must evaluate at
   each MF_r using y1[:,r], y2[:,r] and sum the resulting C5 matrices. *)
indexedMFPattern = HoldPattern[Matchete`Coupling[MF, {_}, 0]];
indexedMF = Cases[tree, indexedMFPattern, Infinity];
indexedMFCount = Length[indexedMF];
expectedWilsonTerms = If[splitInventory,Length[sectors["Wilson"]],
  If[extendedInventory && !MemberQ[{"B"}, modelClass], 4, 2]];
If[splitInventory && !AllTrue[sectors["Wilson"],Function[term,
    Count[term,indexedMFPattern,Infinity]===1 &&
    Count[term,HoldPattern[Power[Matchete`Coupling[MF,{_},0],-1]],Infinity]===1]],
  T3Fail[17,"Split-real Wilson terms must each have one diagonal inverse fermion mass"]];
indexedMFNFlavor = AllTrue[indexedMF,
   StringContainsQ[T3Text[#], "NFlavor"] &];
If[indexedMFCount =!= seeds[[1]]["TreeWilsonTermCount"] ||
   !indexedMFNFlavor || indexedMFCount =!= expectedWilsonTerms,
  T3Fail[17, "Unexpected diagonal NFlavor mass pattern or operator count: cannot construct a one-eigenvalue template"]
];
Print["[ordinary-hard] Source: ", indexedMFCount,
  " indexed MF[r] factors; constructing one-heavy-eigenvalue matching template"];
perEigenvalueTree = tree /. indexedMFPattern :> Matchete`Coupling[MF, {}, 0];
If[Count[perEigenvalueTree, indexedMFPattern, Infinity] =!= 0 ||
   Count[perEigenvalueTree, Matchete`Coupling[MF, {}, 0], Infinity] =!= indexedMFCount,
  T3Fail[17, "F-mass template substitution did not preserve both LLSS sources"]
];
(* Capture-safe renaming is needed because a textual InputForm import can
   reuse identical dummy names for Flavor and NFlavor indices. *)
renamedTree = CheckAbort[RelabelIndices[perEigenvalueTree], $Aborted];
If[renamedTree === $Failed || renamedTree === $Aborted,
  T3Fail[17, "Per-eigenvalue flavour-index relabelling failed"]
];
(* Reversible mass promotion is audited BEFORE dummy relabelling. *)
promotedUnrelabeled = promote[perEigenvalueTree];
matchInput = promote[renamedTree];
promotedCounts = (Count[matchInput, Matchete`Coupling[#, {}, 0], Infinity] & /@
   scalarMassSymbols);
staleCounts = (Count[matchInput, Matchete`Coupling[#, {}, 1], Infinity] & /@
   scalarMassSymbols);
reversible = TrueQ[demote[promotedUnrelabeled] === perEigenvalueTree];
promotionOK = AllTrue[sourceCounts, # > 0 &] &&
  sourceCounts === promotedCounts && AllTrue[staleCounts,#===0&] && reversible;
terms = T3Parts[matchInput];
heavyDegrees = T3Degree /@ terms;
quadratics = Select[terms, T3Degree[#] === 2 &&
    AllTrue[T3AllFields[#], MemberQ[scalarFieldNames, #] &] &];
free = CheckAbort[UsingFrontEnd[
  RelabelIndices[Expand[Apply[FreeLag,scalarSpec["fields"]]]]], $Aborted];
If[free === $Aborted || free === $Failed,
  T3Fail[16, "Heavy scalar FreeLag could not be generated"]
];
freeQuadratics = Select[T3Parts[free], T3Degree[#] === 2 &&
    AllTrue[T3AllFields[#], MemberQ[scalarFieldNames, #] &] &];
quadraticOK = Sort[T3AlphaKey /@ quadratics] ===
   Sort[T3AlphaKey /@ freeQuadratics];
noOddHeavy = Count[heavyDegrees, 1 | 3] === 0;
inputOK = promotionOK && quadraticOK && noOddHeavy;
audit = <|
  "Status" -> If[inputOK, "Passed", "Failed"],
  "Model" -> label,
  "InputSource" -> sourceFiles[[1]],
  "TreeSourceBytes" -> StringLength[treeString],
  "FullGeneralOrdinaryInventoryVerified" -> !splitInventory,
  "ScalarBasisKind" -> basisKind,
  "ExperimentalSplitRealRoute" -> splitInventory,
  "SplitRealWilsonAndQuarticInventoryChecked" -> splitInventory,
  "SplitTreeSourceSHA256" -> If[splitInventory,treeDigest,Null],
  "AdditionalQuarticsRetained" -> Lookup[built, "AdditionalQuarticsIncluded", -1],
  "HeavyScalarNames" -> scalarFieldNames,
  "IntegratedFermionStillRegistered" -> KeyExistsQ[fields, NewFermion],
  "RestoredNativeCGCount" -> restored,
  "TreeWilsonTermCount" -> seeds[[1]]["TreeWilsonTermCount"],
  "ModelSpecificExpectedTreeWilsonTermCount" -> expectedWilsonTerms,
  "OriginalLightMassCounts" -> sourceCounts,
  "IndexedFermionMassFactorsInOriginalTree" -> indexedMFCount,
  "DiagonalNFlavorMassIndexEliminatedForTemplate" -> True,
  "ExactFermionMassSpectrumEncodedInTemplate" -> False,
  "PerEigenvalueHeavyMassSumRequired" -> True,
  "OriginalFermionTreeUnmodified" -> True,
  "PromotedHeavyMassCounts" -> promotedCounts,
  "StaleLightMassCounts" -> staleCounts,
  "MassPromotionReversible" -> reversible,
  "PureHeavyQuadraticEqualToFreeLag" -> quadraticOK,
  "PureHeavyQuadraticCount" -> Length[quadratics],
  "OddHeavyScalarDegreeAbsent" -> noOddHeavy,
  "RawOneLoopMatchAttempted" -> False,
  "FullSequentialC5Certified" -> False
|>;
T3Save[auditPath, audit];
If[!inputOK, T3Fail[17, "Saved EFT1 mass/FreeLag audit failed; Match NOT attempted"]];
Print["[ordinary-hard] Checking complete scalar EFT1..."];
check = T3NativeBounded[CheckLagrangian[matchInput], limit];
audit = Join[audit, <|"CheckLagrangianResult" -> T3Text[check],
  "CheckLagrangianPassed" -> TrueQ[check]|>];
T3Save[auditPath, audit];
If[check =!= True, T3Fail[18, "Complete EFT1 CheckLagrangian failed; Match NOT attempted"]];
Print["[ordinary-hard] Running independent scalar-only Match at one loop..."];
raw = T3NativeBounded[Match[matchInput, EFTOrder -> 5, LoopOrder -> 1], limit];
If[MemberQ[{$Failed, $Aborted, $TimedOut}, raw] || AtomQ[raw] ||
   FreeQ[raw, hbar] || T3HasHeavy[raw],
  T3Fail[19, "Scalar-only Match failed, timed out, lacks hbar or retained heavy fields"]
];
Export[FileNameJoin[{outputDir, "hard_raw.wxf"}], raw, "WXF"];
(* Reuse the exact D(-2) reduction order, not a one-scale C5 shortcut. *)
current = raw;
steps = {"GreensSimplify", "EOMSimplify", "EvaluateLoopFunctions",
  "ReplaceEffectiveCouplings"};
Do[
  next = T3NativeScalarReduction[steps[[i]],current,limit];
  If[MemberQ[{$Failed, $Aborted, $TimedOut}, next] || AtomQ[next],
    T3Fail[20, "Post-processing failed at " <> steps[[i]]]];
  current = next;
  Export[FileNameJoin[{outputDir, "hard_step_" <> ToString[i] <> ".wxf"}],
    current, "WXF"],
  {i, Length[steps]}
];
hard = Expand[hbar Coefficient[Expand[current], hbar, 1]];
If[hard === 0 || T3HasHeavy[hard],
  T3Fail[21, "Processed hard O(hbar) sector empty or retains heavy fields"]
];
Export[FileNameJoin[{outputDir, "hard_hbar_sector.wxf"}], hard, "WXF"];
extract = TimeConstrained[CheckAbort[
  ExtractWeinbergCoefficient[hard], $Aborted], limit, $TimedOut];
If[!AssociationQ[extract] || Lookup[extract, "Status", ""] =!= "Success" ||
   MissingQ[Lookup[extract, "Coefficient", Missing["NotFound"]]],
  T3Fail[22, "Independent hard Weinberg extraction unavailable"]
];
Export[FileNameJoin[{outputDir, "hard_c5_candidate.txt"}],
  T3Text[extract["Coefficient"]], "Text"];
T3Save[reportPath, <|
  "Status" -> If[splitInventory,"ExperimentalSplitRealHardScalarCandidateExported",
    "HardScalarCandidateExported"], "Model" -> label,
  "ScalarBasisKind" -> basisKind,
  "ExperimentalSplitRealRoute" -> splitInventory,
  "NativeSplitRealPhysicalCertification" -> False,
  "HardOneLoopMatched" -> True,
  "HardHbarSectorExtracted" -> True,
  "PerHeavyMassEigenvalueTemplate" -> True,
  "ModelSpecificExpectedTreeWilsonTermCount" -> expectedWilsonTerms,
  "AdditionalQuarticsRetained" -> Lookup[built, "AdditionalQuarticsIncluded", -1],
  "ThreeHeavyMassNumericalSumImplemented" -> False,
  "OriginalFermionFirstTreeModified" -> False,
  "ScalarMassPromotionOnly" -> True,
  "FermionMatchingRecomputed" -> False,
  "DirectEFT1RunningAdded" -> False,
  "InheritedOneLoopAdded" -> False,
  "WeinbergExtractionStatus" -> extract["Status"],
  "HardWeinbergTermCount" -> Lookup[extract, "TermCount", 0],
  "CompleteC5Assembled" -> False,
  "FullSequentialC5Certified" -> False,
  "SU2NormalizationIndependentlyCertified" -> False
|>];
Print["[ordinary-hard] Independent one-eigenvalue scalar hard template exported; heavy-flavour numerical lift and full C5 still pending."];
Exit[0];
(* END_BODY_scalar-ordinary *)
];

If[$T3ThresholdMode === "scalar-real-singlet",
(* BEGIN_BODY_scalar-real-singlet *)
model = T3ModelFromClass["D", -2];
If[!AssociationQ[model], D2Fail[7, "D(-2) catalog missing"]];
If[SetT3HeavyFields[{"F"}] === $Failed,
  D2Fail[8, "Cannot declare fermion for UV registry rebuild"]];
uvBuild = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[model]], $Aborted];
If[!AssociationQ[uvBuild] ||
   Lookup[uvBuild, "Status", ""] =!= "Success" ||
   Lookup[uvBuild, "AdditionalQuarticsIncluded", -1] =!= 5 ||
   Lookup[uvBuild, "AdditionalQuadraticsIncluded", -1] =!= 1 ||
   Lookup[uvBuild, "AdditionalYukawasIncluded", -1] =!= 1,
  D2Fail[9, "Unrestricted UV registry could not be rebuilt"]
];
(* Rebuild field registry only; no fermion matching is performed. *)
scalarSpec = T3RestoreScalarThresholdRegistry[model,"phase-resolved-singlet",
  Function[{}, D2Fail[10, "S1 heavy-field registry restoration failed"]],
  Function[{}, D2Fail[10, "S1 heavy-field registry restoration failed"]]];
fieldRegistry = GetFields[];
If[!AllTrue[{NewScalar1, T3S2R, T3S2I},
    TrueQ[Lookup[Lookup[fieldRegistry, #, <||>], Heavy, False]] &] ||
   KeyExistsQ[fieldRegistry, NewFermion] ||
   KeyExistsQ[fieldRegistry, NewScalar2],
  D2Fail[11, "Wrong physical heavy-field registry"]
];

(* Rehydrate exactly the saved physical EFT1 objects and original CG tensors. *)
{tree, transitionTree} = Quiet @ Check[Import[#, "WXF"], $Failed] & /@
  required[[1 ;; 2]];
If[MemberQ[{tree, transitionTree}, $Failed],
  D2Fail[12, "Saved physical EFT1 WXF import failed"]
];
ClearAll[D2Rehydrate];
D2Rehydrate[x_] := Quiet @ Check[
  ToExpression[D2Text[Unevaluated[x]], InputForm], $Failed
];
transitionTree = D2Rehydrate[transitionTree];
If[transitionTree === $Failed,
  D2Fail[12, "Canonical transition EFT1 rehydration failed"]
];
Scan[Function[sym,
  If[!KeyExistsQ[GetCouplings[], sym],
    Apply[DefineCoupling, {sym, SelfConjugate -> True}]
  ]
], {CNewScalar12, CT3S2R2, CT3S2I2}];
seeds = Import[#, "RawJSON"] & /@ required[[3 ;; 4]];
If[!AllTrue[seeds, AssociationQ] ||
   !AllTrue[seeds, Lookup[#, "Status", ""] === "Success" &],
  D2Fail[13, "Saved EFT1 CG seed audit invalid"]
];
restoredCG = T3RestoreSeedCGs[seeds,
  Function[item,D2Fail[14,"CG restoration failed",<|"Name"->item["Name"]|>]]];
(* Reject any unregistered CG used by the exact saved EFT, not just the
   subset expected from the two seed files. *)
missingCGNames = T3MissingCGNames[{tree,transitionTree}];
If[missingCGNames =!= {},
  D2Fail[15, "Unregistered CG tensor present in exact saved EFT1",
    <|"Names" -> (D2Text /@ missingCGNames)|>]
];
(* Same source-to-expanded consistency criterion as the existing profiler. *)
transitionExplicit = Quiet @ CheckAbort[
  ReplaceEffectiveCouplings[transitionTree], $Aborted];
transitionEqual = !MemberQ[{$Failed, $Aborted}, transitionExplicit] &&
  TrueQ[Expand[tree - Expand[transitionExplicit]] === 0];

(* Extract the standalone SM sector from the EXACT saved EFT1 tree.
   Why not subtract uvBuild["LSM"] literally? The first-stage Matchete
   canonicalisation can rename dummy indices independently in each term.
   Thus L_SM[original] and L_SM[saved EFT1] are physically the same
   expression but not necessarily Mathematica-SameQ under Expand[].

   Safety condition: BEFORE removing any pure-SM term, check that the
   complete pure-SM term multiset in saved EFT1 equals the independently
   rebuilt UV L_SM modulo capture-avoiding dummy-index alpha renaming.
   This is NOT permission to drop arbitrary light-only EFT1 operators.
   Any mismatch stops the diagnostic before Match[].

   A canonical term key replaces each distinct Index[name, type] by a
   fixed placeholder, in the order of first occurrence in InputForm.
   The complete Index object (including its representation) is the key:
   identical dummy symbols can legitimately be reused for different
   index representations. This preserves all within-term contractions.
   No actual EFT expression passed to Matchete is renamed by this audit.
*)
ClearAll[D2AlphaIndexKey, D2AlphaMultiset];
D2AlphaIndexKey[term_] := T3NativeAlphaIndexKey[term, "D2CanonicalDummy"];
D2AlphaMultiset[terms_List] := Sort[D2AlphaIndexKey /@ terms];

exactTree = Expand[tree];
allTerms = D2Parts[exactTree];
heavySource = Select[allTerms, D2HasHeavy];
sourceSM = Select[allTerms, !D2HasHeavy[#] &];
smOriginal = Expand[uvBuild["LSM"]];
smRelabelled = Expand[RelabelIndices[uvBuild["LSM"]]];
smOriginalTerms = D2Parts[smOriginal];
smRelabelledTerms = D2Parts[smRelabelled];

sourceSMKeys = D2AlphaMultiset[sourceSM];
originalSMKeys = D2AlphaMultiset[smOriginalTerms];
relabeledSMKeys = D2AlphaMultiset[smRelabelledTerms];
smAlphaOriginal = TrueQ[sourceSMKeys === originalSMKeys];
smAlphaRelabelled = TrueQ[sourceSMKeys === relabeledSMKeys];
smAlphaCertified = smAlphaOriginal || smAlphaRelabelled;
smLabel = Which[
  smAlphaOriginal, "SavedEFT1-AlphaEquivalentToOriginalLSM",
  smAlphaRelabelled, "SavedEFT1-AlphaEquivalentToRelabelledLSM",
  True, "NotCertified"
];
(* Export bounded comparison previews in case a different local source
   version makes the alpha comparison fail. Multiset comparison uses all
   term multiplicities, not mere set membership. *)
comparisonKeys = If[smAlphaOriginal, originalSMKeys, relabeledSMKeys];
smMissingKeys = Fold[DeleteCases[#1, #2, 1, 1] &,
  comparisonKeys, sourceSMKeys];
smUnexpectedKeys = Fold[DeleteCases[#1, #2, 1, 1] &,
  sourceSMKeys, comparisonKeys];

(* Use the exact saved EFT1 representatives for subtraction, but ONLY after
   the independent alpha-equivalence certificate above is available.
   Otherwise the audit will reject the input before Match[]. *)
smStandalone = Total[sourceSM];
exactBSM = Expand[exactTree - smStandalone];
reconstructionResidual = Expand[exactBSM + smStandalone - exactTree];
bsmTerms = D2Parts[exactBSM];
heavyRemainder = Select[bsmTerms, D2HasHeavy];
remainingSM = Select[bsmTerms, !D2HasHeavy[#] &];
(* Check that no operator containing any physical heavy scalar was altered. *)
heavyPreserved = SameQ[Sort[heavySource], Sort[heavyRemainder]];
extraQNames = {
  "lambdaT3ExtraQ000004I1", "lambdaT3ExtraQ000013I1",
  "lambdaT3ExtraQ001102I1", "lambdaT3ExtraQ020101I1",
  "lambdaT3ExtraQ110002I1"
};
bsmText = D2Text[exactBSM];
sourceText = D2Text[exactTree];
missingExtra = Select[extraQNames,
  !StringContainsQ[bsmText, #] &];
wilsonTerms = Select[bsmTerms,
  StringContainsQ[D2Text[#], "GammaCC"] && D2HasHeavy[#] &];
y2Terms = Select[wilsonTerms,
  StringContainsQ[D2Text[#], "Coupling[y2,"] &];
y2ConjTerms = Select[wilsonTerms,
  StringContainsQ[D2Text[#], "Coupling[y2Conj,"] &];
wilsonUnclassified = Select[wilsonTerms,
  !MemberQ[Join[y2Terms, y2ConjTerms], #] &];
wilsonOverlap = Intersection[y2Terms, y2ConjTerms];
missingScalarNames = Select[heavyNames,
  !StringContainsQ[bsmText, "Field[" <> # <> ","] &];
oldFieldsRemain = AnyTrue[{"NewFermion", "NewScalar2"},
  StringContainsQ[bsmText, "Field[" <> # <> ","] &];
inputSafe = transitionEqual && smAlphaCertified &&
  reconstructionResidual === 0 && heavyPreserved && remainingSM === {} && missingExtra === {} &&
  missingScalarNames === {} && !oldFieldsRemain &&
  Length[wilsonTerms] > 0 && Length[y2Terms] > 0 &&
  Length[y2ConjTerms] > 0 && wilsonUnclassified === {} &&
  wilsonOverlap === {};
audit = <|
  "Status" -> If[inputSafe, "Passed", "Failed"],
  "DiagnosticOnly" -> True,
  "ExactSource" -> "eft1_after_F_realbasis_tree.wxf",
  "SMSource" -> "saved EFT1 pure-SM sector; independently compared with UV LSM",
  "SMOriginalSource" -> "full general BuildT3Lagrangian[model][LSM]",
  "SMAlphaComparisonCertified" -> smAlphaCertified,
  "SavedSMAlphaEquivalentToOriginalLSM" -> smAlphaOriginal,
  "SavedSMAlphaEquivalentToRelabelledLSM" -> smAlphaRelabelled,
  "SavedEFT1PureSMTermCount" -> Length[sourceSM],
  "OriginalLSMTermCount" -> Length[smOriginalTerms],
  "RelabelledLSMTermCount" -> Length[smRelabelledTerms],
  "SMAlphaMissingTermCount" -> Length[smMissingKeys],
  "SMAlphaUnexpectedTermCount" -> Length[smUnexpectedKeys],
  "SMAlphaMissingTermPreview" -> (StringTake[#, UpTo[500]] & /@
    Take[smMissingKeys, UpTo[4]]),
  "SMAlphaUnexpectedTermPreview" -> (StringTake[#, UpTo[500]] & /@
    Take[smUnexpectedKeys, UpTo[4]]),
  "SMIndexConvention" -> smLabel,
  "SMSubtractandContainsHeavyFields" -> D2HasHeavy[smStandalone],
  "CanonicalTransitionExpansionEqualToSavedTree" -> transitionEqual,
  "ReconstructionResidualExactlyZero" -> (reconstructionResidual === 0),
  "AllHeavyTermsPreservedExactly" -> heavyPreserved,
  "StandaloneSMTermsRemaining" -> Length[remainingSM],
  "SMSubtractandExactlyEqualsSavedPureSM" ->
    TrueQ[Expand[smStandalone - Total[sourceSM]] === 0],
  "StandaloneSMResidualPreview" ->
    (StringTake[D2Text[#], UpTo[350]] & /@ Take[remainingSM, UpTo[8]]),
  "ExactTreeTermCount" -> Length[allTerms],
  "ExactBSMTermCount" -> Length[bsmTerms],
  "SourceHeavyTermCount" -> Length[heavySource],
  "BSMHeavyTermCount" -> Length[heavyRemainder],
  "WilsonTermCount" -> Length[wilsonTerms],
  "Y1Y2WilsonTermCount" -> Length[y2Terms],
  "Y1Y2ConjWilsonTermCount" -> Length[y2ConjTerms],
  "UnclassifiedWilsonTerms" -> Length[wilsonUnclassified],
  "OverlappingWilsonTerms" -> Length[wilsonOverlap],
  "MissingExtraQuartics" -> missingExtra,
  "MissingPhysicalScalars" -> missingScalarNames,
  "OldFieldsRemain" -> oldFieldsRemain,
  "CGsRestored" -> restoredCG,
  "UnregisteredCGs" -> (D2Text /@ missingCGNames),
  "ExactTreeBytes" -> ByteCount[exactTree],
  "ExactBSMBytes" -> ByteCount[exactBSM],
  "MassRelationsImposed" -> False,
  "RunningInsertedInMatch" -> False,
  "FullGeneralScalarThresholdCertified" -> False
|>;
D2Save[auditPath, audit];
Print["[full scalar 1L] Inventory: ", Length[allTerms], " EFT1 terms; ",
  Length[bsmTerms], " BSM terms; ", Length[wilsonTerms], " LLSS terms."];
Print["[full scalar 1L] SM alpha equivalence: ", smAlphaCertified,
  " (original: ", smAlphaOriginal, "; relabelled: ",
  smAlphaRelabelled, "); saved SM terms: ", Length[sourceSM]];
Print["[full scalar 1L] Audit status: ", audit["Status"],
  "; remaining pure-SM terms: ", Length[remainingSM]];
If[!inputSafe,
  D2Fail[20, "Exact EFT1-minus-SM audit failed; Match was NOT attempted",
    <|"AuditPath" -> auditPath|>]
];

(* Registration and mass-term audit, without changing the saved EFT1.
   At the F threshold S1, S2R and S2I were declared LIGHT, so their mass
   parameters were serialized as Coupling[M, {}, 1] (EFTOrder 1).
   Here all three scalar fields are HEAVY and FreeLag generates
   Coupling[M, {}, 0]. The final argument is Matchete EFT power counting,
   NOT a loop order. Promote ONLY the three exact mass labels in a copy
   of the saved EFT1; preserve all numerical mass parameters and the
   original stage-one WXF unchanged.
   Both quadratic and interaction occurrences of these mass labels must
   be promoted to avoid mixed mass counting inside the input theory. *)
ClearAll[D2PromoteScalarMasses, D2DemoteScalarMasses];
massSymbols = scalarSpec["masses"];
D2PromoteScalarMasses[expr_] := T3ScalarMassOrder[expr,massSymbols,1,0];
D2DemoteScalarMasses[expr_] := T3ScalarMassOrder[expr,massSymbols,0,1];
sourceLightMassCounts = Table[
  With[{m = massSymbols[[i]]},
    Count[exactTree,
      HoldPattern[Matchete`Coupling[m, {}, 1]], Infinity]],
  {i, 3}];
matchInput = D2PromoteScalarMasses[exactTree];
(* The saved tree is fully explicit. Match it directly rather than rely
   on possible mass-order metadata in hidden effective coupling definitions
   in the compact transition-tree representation. *)
promotedHeavyMassCounts = Table[
  With[{m = massSymbols[[i]]},
    Count[matchInput,
      HoldPattern[Matchete`Coupling[m, {}, 0]], Infinity]],
  {i, 3}];
staleLightMassCounts = Table[
  With[{m = massSymbols[[i]]},
    Count[matchInput,
      HoldPattern[Matchete`Coupling[m, {}, 1]], Infinity]],
  {i, 3}];
exactReversiblePromotion = TrueQ[
  D2DemoteScalarMasses[matchInput] === exactTree];
promotionSafe = AllTrue[sourceLightMassCounts, # >= 1 &] &&
  sourceLightMassCounts === promotedHeavyMassCounts &&
  staleLightMassCounts === {0, 0, 0} && exactReversiblePromotion;
If[!promotionSafe,
  D2Fail[25, "Mass EFT-order promotion failed strict preservation audit",
    <|"SourceLightMassCounts" -> sourceLightMassCounts,
      "PromotedHeavyMassCounts" -> promotedHeavyMassCounts,
      "StaleLightMassCounts" -> staleLightMassCounts,
      "ExactReversiblePromotion" -> exactReversiblePromotion|>]
];
ClearAll[D2HeavyScalarQ, D2HeavyDegree, D2AllFieldNames];
D2HeavyScalarQ[Matchete`Field[name_Symbol, Matchete`Scalar, ___]] :=
  MemberQ[heavyNames, SymbolName[name]];
D2HeavyScalarQ[_] := False;
D2HeavyDegree[x_ /; D2HeavyScalarQ[x]] := 1;
D2HeavyDegree[Power[x_, n_Integer?Positive]] := n D2HeavyDegree[x];
D2HeavyDegree[x_?AtomQ] := 0;
D2HeavyDegree[x_] := Total[D2HeavyDegree /@ (List @@ x)];
D2AllFieldNames[term_] := DeleteDuplicates @ Cases[
  HoldComplete[term],
  Matchete`Field[name_Symbol, _, ___] :> SymbolName[name],
  Infinity];

selfField = Matchete`Field[T3S2I, Matchete`Scalar, {}, {}];
selfTest = D2HeavyDegree /@ {
  selfField, selfField^2, selfField^4, Matchete`Bar[selfField]^2};
If[selfTest =!= {1, 2, 4, 2},
  D2Fail[24, "Heavy field degree self-test failed",
    <|"SelfTest" -> selfTest|>]
];

registered = GetFields[];
heavies = {NewScalar1, T3S2R, T3S2I};
massLabels = {"MS1", "T3S2RMass", "T3S2IMass"};
heavyFlags = Table[
  TrueQ[Lookup[Lookup[registered, heavies[[i]], <||>], Heavy, False]],
  {i, 3}];
sourceTerms = D2Parts[exactTree];
degrees = D2HeavyDegree /@ sourceTerms;
pureHeavyQuadratics = Pick[sourceTerms,
  MapThread[And, {(# === 2 & /@ degrees),
    (AllTrue[D2AllFieldNames[#], MemberQ[heavyNames, #] &] & /@ sourceTerms)}],
  True];

(* Pure quadratic terms should match exactly the canonically registered
   FreeLag, up to dummy-index alpha renaming.  Preserve both mismatch
   previews, rather than changing the mass basis or guessing a fix. *)
free = CheckAbort[
  UsingFrontEnd[RelabelIndices[Expand[FreeLag[NewScalar1, T3S2R, T3S2I]]]],
  $Aborted];
If[free === $Aborted || free === $Failed,
  D2Fail[25, "FreeLag for the registered heavy scalars failed"]
];
freeTerms = D2Parts[free];
freePureQuadratics = Select[freeTerms,
  D2HeavyDegree[#] === 2 &&
    AllTrue[D2AllFieldNames[#], MemberQ[heavyNames, #] &] &];
originalQuadraticKeys = D2AlphaMultiset[pureHeavyQuadratics];
promotedQuadratics = D2PromoteScalarMasses /@ pureHeavyQuadratics;
sourceKeys = D2AlphaMultiset[promotedQuadratics];
freeKeys = D2AlphaMultiset[freePureQuadratics];
originalQuadraticAlphaEqual = originalQuadraticKeys === freeKeys;
quadraticAlphaEqual = sourceKeys === freeKeys;
missingKeys = Complement[freeKeys, sourceKeys];
unexpectedKeys = Complement[sourceKeys, freeKeys];
massCounts = Table[
  Count[pureHeavyQuadratics, term_ /;
    StringContainsQ[D2Text[term], "Coupling[" <> massLabels[[i]] <> ","] &&
    StringContainsQ[D2Text[term], "Field[" <> heavyNames[[i]] <> ","]],
  {i, 3}];
freeMassCounts = Table[
  Count[freePureQuadratics, term_ /;
    StringContainsQ[D2Text[term], "Coupling[" <> massLabels[[i]] <> ","] &&
    StringContainsQ[D2Text[term], "Field[" <> heavyNames[[i]] <> ","]],
  {i, 3}];

(* Quadratic alpha comparison is useful but not sufficient for the
   literal complete-EFT1 matching. Fail closed on a mismatch. *)
massSafe = promotionSafe && And @@ heavyFlags && quadraticAlphaEqual &&
  AllTrue[massCounts, # > 0 &] && AllTrue[freeMassCounts, # > 0 &] &&
  Count[degrees, 1] === 0 && Count[degrees, 3] === 0;
massAudit = Join[audit, <|
  "Status" -> If[massSafe, "Passed", "Failed"],
  "Mode" -> "FullSavedEFT1_OneLoopMassAudit",
  "FullPhysicalSMIncluded" -> True,
  "AllPhysicalScalarsRegisteredHeavy" -> (And @@ heavyFlags),
  "HeavyRegistrationFlags" -> AssociationThread[heavyNames, heavyFlags],
  "RegistryRecordsInputForm" -> AssociationThread[heavyNames,
    (D2Text[Lookup[registered, #, Missing["NotRegistered"]]] & /@ heavies)],
  "MassLabels" -> AssociationThread[heavyNames, massLabels],
  "MassPowerCountingPromotionOnly" -> promotionSafe,
  "SavedLightMassEFTOrder" -> 1,
  "ThresholdHeavyMassEFTOrder" -> 0,
  "SourceLightMassCounts" -> AssociationThread[heavyNames, sourceLightMassCounts],
  "PromotedHeavyMassCounts" -> AssociationThread[heavyNames, promotedHeavyMassCounts],
  "StaleLightMassCounts" -> AssociationThread[heavyNames, staleLightMassCounts],
  "ExactReversibleMassPromotion" -> exactReversiblePromotion,
  "OriginalQuadraticAlphaEqualToFreeLag" -> originalQuadraticAlphaEqual,
  "MassTermCounts" -> AssociationThread[heavyNames, massCounts],
  "FreeLagMassTermCounts" -> AssociationThread[heavyNames, freeMassCounts],
  "HeavyDegreeDistribution" -> (List @@@ SortBy[Tally[degrees], First]),
  "PureHeavyQuadraticTermCount" -> Length[pureHeavyQuadratics],
  "FreeLagPureQuadraticTermCount" -> Length[freePureQuadratics],
  "PureHeavyQuadraticAlphaEqualToFreeLag" -> quadraticAlphaEqual,
  "FreeLagMissingTermCount" -> Length[missingKeys],
  "FreeLagUnexpectedTermCount" -> Length[unexpectedKeys],
  "FreeLagMissingPreview" -> (StringTake[#, UpTo[450]] & /@ Take[missingKeys, UpTo[5]]),
  "FreeLagUnexpectedPreview" -> (StringTake[#, UpTo[450]] & /@ Take[unexpectedKeys, UpTo[5]]),
  "NoLinearHeavyScalarSources" -> (Count[degrees, 1] === 0),
  "PhysicalMassRelationsImposed" -> False,
  "OneLoopMatchingVerified" -> False
|>];
D2Save[auditPath, massAudit];
Print["[full scalar 1L] Heavy degree distribution: ",
  massAudit["HeavyDegreeDistribution"]];
Print["[full scalar 1L] Registered heavy: ", heavyFlags,
  "; mass terms: ", massCounts,
  "; original quadratic equality: ", originalQuadraticAlphaEqual,
  "; promoted quadratic equality: ", quadraticAlphaEqual,
  "; mass EFT-order promotion only: ", promotionSafe];
If[!massSafe,
  D2Fail[26, "Promoted heavy quadratic sector differs from registered FreeLag; no one-loop Match attempted",
    <|"AuditPath" -> auditPath|>]
];

(* Match the COMPLETE saved EFT1, with ONLY the three heavy-mass
   EFT-order labels promoted to the new threshold.  Nothing is subtracted
   and no inherited hbar or direct running is inserted here. *)
Print["[full scalar 1L] Full EFT1 CheckLagrangian..."];
checkStarted = AbsoluteTime[];
check = T3NativeBounded[CheckLagrangian[matchInput], limit];
checkElapsed = D2ElapsedSeconds[AbsoluteTime[] - checkStarted];
massAudit = Join[massAudit, <|
  "CheckLagrangianResult" -> D2Text[check],
  "CheckLagrangianSeconds" -> checkElapsed,
  "CheckLagrangianPassed" -> TrueQ[check]|>];
D2Save[auditPath, massAudit];
If[!TrueQ[check],
  D2Fail[27, "Full EFT1 CheckLagrangian failed; Match not attempted",
    <|"AuditPath" -> auditPath, "CheckResult" -> D2Text[check]|>]
];

Print["[full scalar 1L] Starting full physical EFT1 raw scalar Match, LoopOrder->1..."];
matchStarted = AbsoluteTime[];
matched = T3NativeBounded[Match[matchInput, EFTOrder -> 5, LoopOrder -> 1], limit];
matchElapsed = D2ElapsedSeconds[AbsoluteTime[] - matchStarted];
matchedHead = D2Text[Head[matched]];
matchedValid = !MemberQ[{$Failed, $Aborted, $TimedOut}, matched] &&
  !AtomQ[matched] &&
  (StringContainsQ[D2Text[matched], "Field["] ||
   StringContainsQ[D2Text[matched], "FieldStrength["]);
remainingHeavy = If[matchedValid,
  Select[heavyNames, StringContainsQ[D2Text[matched], "Field[" <> # <> ","] &],
  heavyNames];
rawResult = <|
  "Status" -> If[matchedValid && remainingHeavy === {} && !FreeQ[matched, hbar],
    "FullEFT1RawOneLoopMatchReturned", "Failed"],
  "DiagnosticOnly" -> True,
  "FullGeneralScalarThresholdCertified" -> False,
  "FullPhysicalSMIncluded" -> True,
  "MassPowerCountingPromotionOnly" -> promotionSafe,
  "OneLoopRawMatchAttempted" -> True,
  "OneLoopRawMatchReturned" -> matchedValid,
  "LoopOrder" -> 1, "EFTOrder" -> 5,
  "MatchSeconds" -> matchElapsed,
  "MatchResultHead" -> matchedHead,
  "MatchResultBytes" -> If[matchedValid, ByteCount[matched], 0],
  "MatchResultContainsHbar" -> If[matchedValid, !FreeQ[matched, hbar], False],
  "RemainingHeavyFields" -> remainingHeavy,
  "MassAuditPath" -> auditPath,
  "SimplificationPerformed" -> False,
  "HardC5Extracted" -> False,
  "InheritedOneLoopAdded" -> False,
  "DirectRunningAdded" -> False,
  "PhysicalMassRelationsImposed" -> False
|>;
D2Save[resultPath, rawResult];
If[!matchedValid || remainingHeavy =!= {} || FreeQ[matched, hbar],
  D2Fail[30, "Full physical EFT1 one-loop Match invalid, no hbar, timed out, or left heavy fields",
    <|"RawMatchResult" -> rawResult|>]
];
Export[FileNameJoin[{profileDir, "profile_full_scalar_one_loop_raw.wxf"}],
  matched, "WXF"];
Print["[full scalar 1L] Full physical EFT1 raw one-loop Match returned; bytes: ",
  ByteCount[matched], "; hbar: ", !FreeQ[matched, hbar]];


(* V3: process the ALREADY VALIDATED raw one-loop EFT in the same kernel.
   The input remains complete EFT1[L0], with ONLY heavy-mass EFT-order
   promotion. The independently inherited EFT1[L1] and direct running
   are never added here, avoiding double counting at this step.

   This is an exploratory hard one-loop threshold. In particular,
   ExtractWeinbergCoefficient is the project's existing GammaCC-based
   extractor; its normalization and flavour mapping are NOT certified. *)
ClearAll[D2ProcessStage];
processReports = {};
currentEFT = matched;
processStages = {
  "GreensSimplify", "EOMSimplify", "EvaluateLoopFunctions",
  "ReplaceEffectiveCouplings"
};
processWxfNames = {
  "profile_full_scalar_one_loop_green.wxf",
  "profile_full_scalar_one_loop_eom.wxf",
  "profile_full_scalar_one_loop_evaluated.wxf",
  "profile_full_scalar_one_loop_processed.wxf"
};

Do[
  stageName = processStages[[i]];
  Print["[full scalar 1L] ", stageName, "..."];
  stageStart = AbsoluteTime[];
  stageValue = T3NativeScalarReduction[stageName,currentEFT,limit];
  stageElapsed = D2ElapsedSeconds[AbsoluteTime[] - stageStart];
  stageGood = !MemberQ[{$Failed, $Aborted, $TimedOut}, stageValue] &&
    !AtomQ[stageValue] &&
    (StringContainsQ[D2Text[stageValue], "Field["] ||
     StringContainsQ[D2Text[stageValue], "FieldStrength["]);
  AppendTo[processReports, <|
    "Stage" -> stageName,
    "Status" -> If[stageGood, "Returned", "FailedOrFieldless"],
    "Seconds" -> stageElapsed,
    "Head" -> D2Text[Head[stageValue]],
    "Bytes" -> If[stageGood, ByteCount[stageValue], 0]
  |>];
  D2Save[resultPath, Join[rawResult, <|
    "Status" -> "FullEFT1OneLoopPostprocessingInProgress",
    "ProcessingStages" -> processReports,
    "SimplificationPerformed" -> False,
    "HardC5Extracted" -> False
  |>]];
  If[!stageGood,
    D2Fail[31, "One-loop postprocessing stage invalid/timed out: " <> stageName,
      <|"RawMatchResult" -> rawResult,
        "ProcessingStages" -> processReports|>]
  ];
  Export[FileNameJoin[{profileDir, processWxfNames[[i]]}],
    stageValue, "WXF"];
  currentEFT = stageValue;
, {i, Length[processStages]}];

(* This is the coefficient of explicit hbar in the full matched EFT,
   NOT the complete fixed-order SMEFT result. *)
processed = currentEFT;
If[FreeQ[processed, hbar],
  D2Fail[32, "Processed one-loop EFT lost all explicit hbar terms",
    <|"RawMatchResult" -> rawResult,
      "ProcessingStages" -> processReports|>]
];
loopPiece = Expand[hbar Coefficient[Expand[processed], hbar, 1]];
If[loopPiece === 0,
  D2Fail[32, "Processed one-loop EFT has no isolated O(hbar) sector",
    <|"RawMatchResult" -> rawResult,
      "ProcessingStages" -> processReports|>]
];
remainingHeavyAfter = Select[heavyNames,
  StringContainsQ[D2Text[processed], "Field[" <> # <> ","] &];
If[remainingHeavyAfter =!= {},
  D2Fail[32, "Processed EFT still contains heavy scalar fields",
    <|"RemainingHeavyFields" -> remainingHeavyAfter,
      "ProcessingStages" -> processReports|>]
];
Export[FileNameJoin[{profileDir,
  "profile_full_scalar_one_loop_hard_hbar_sector.wxf"}],
  loopPiece, "WXF"];

Print["[full scalar 1L] Extracting Weinberg sector from hard O(hbar) EFT..."];
extractStart = AbsoluteTime[];
extraction = TimeConstrained[
  CheckAbort[ExtractWeinbergCoefficient[loopPiece], $Aborted],
  limit, $TimedOut
];
extractSeconds = D2ElapsedSeconds[AbsoluteTime[] - extractStart];
extractOK = AssociationQ[extraction];
extractStatus = If[extractOK,
  Lookup[extraction, "Status", "Unknown"], D2Text[extraction]];
extractCount = If[extractOK,
  Lookup[extraction, "TermCount", 0], 0];
extractCoefficient = If[extractOK,
  Lookup[extraction, "Coefficient", Missing["NotFound"]],
  Missing["Failed"]];
If[extractOK && extractStatus === "Success" &&
   !MissingQ[extractCoefficient],
  Export[FileNameJoin[{profileDir,
    "profile_full_scalar_one_loop_hard_c5_candidate.txt"}],
    D2Text[extractCoefficient], "Text"]
];
D2Save[resultPath, Join[rawResult, <|
  "Status" -> "FullEFT1OneLoopPostprocessed",
  "ProcessingStages" -> processReports,
  "SimplificationPerformed" -> True,
  "HardHbarSectorExtracted" -> True,
  "ProcessedEFTBytes" -> ByteCount[processed],
  "ProcessedEFTHasHbar" -> !FreeQ[processed, hbar],
  "RemainingHeavyFields" -> remainingHeavyAfter,
  "WeinbergExtractionStatus" -> extractStatus,
  "WeinbergExtractionSeconds" -> extractSeconds,
  "WeinbergTermCount" -> extractCount,
  "WeinbergCandidateFileWritten" ->
    (extractOK && extractStatus === "Success" &&
     !MissingQ[extractCoefficient]),
  "HardC5Extracted" ->
    (extractOK && extractStatus === "Success" &&
     !MissingQ[extractCoefficient]),
  "FullGeneralScalarThresholdCertified" -> False,
  "FullFlavorHardC5Verified" -> False,
  "InheritedOneLoopAdded" -> False,
  "DirectRunningAdded" -> False,
  "FixedOrderSMEFTAssembled" -> False
|>]];
Print["[full scalar 1L] Full EFT1 hard one-loop EFT postprocessed; ",
  "Weinberg extraction: ", extractStatus,
  "; candidate terms: ", extractCount,
  ". No full C5 assembly has been performed."];
Exit[0];
(* END_BODY_scalar-real-singlet *)
];
