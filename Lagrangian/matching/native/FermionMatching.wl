(* Native fermion threshold: mixed-complex, ordinary, phase-resolved singlet.
   Each guarded route retains its existing CLI and evidence contract. *)
If[$T3ThresholdIsMixed && $T3MEIsMassMode,
(* BEGIN_T3ME_MASS_BODY *)
T3MEPerform[] := Module[
 {built, sourceInt, extraQ, originals, oldPresent, status, b1, b2,
  removeA, removeB, xstatus, ystatus, free, rotated, lag, check,
  detailed, heavy, fullCount, baselineNames, oldYukawas, results, extraSymbols, extrasPresent,
  missingExtra, spurionStatus, missingSpurions, failureDetail, topoParts, nativeTopology, nonTopologyRotated, topoInventory,
  portalParts, nativeH2, otherRotated, portalsRotated, scalarParts, nativeS2, scalarRotated, yukawaParts,
  nativeY2, y1Parts, nativeY1, extraParts, nativeExtra, extraRotated, matchingSource, matchingResult,
  extraction, matchedEFT, symbolicPath, eftPath, extractionStatus, rawCoefficient, transitionEOM, transitionPath,
  terms, llssTerms, llss, llssPath, xPresent, yPresent, fAbsent, xLLSS,
  yLLSS, oneLoopMatchingResult, oneLoopMatchedEFT, loopDifference, loopTerms, hardCandidates, hardRaw, hardPath,
  oneLoopEFTPath, oneLoopCorrectionPath, loopText, hardText, hasLoopHbar, fLoopAbsent, xLoopPresent, yLoopPresent,
  hardFAbsent},
 If[!MatchQ[$FrontEnd,_FrontEndObject],
   T3MEFail["FrontEndUnavailable"]];
 If[Environment["T3_EXPERIMENTAL_GENERAL_QUARTICS"] === "1",
   T3MEFail["DuplicateExperimentalQuarticsOptIn"]];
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

 (* F remains Heavy; select the eigen-doublet designation for the requested boundary. *)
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
 If[fermionFirst,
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
 T3MECheckpoint["fermion-heavy-two-scalars-light-FreeLag-started"]; Null,
 T3MECheckpoint["register-heavy-X-started"];
 xstatus=Check[
   DefineField[NewScalarX,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Heavy,MSX}];True,
   $Failed];
 T3MECheckpoint["register-heavy-Y-started"];
 ystatus=Check[
   DefineField[NewScalarY,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Heavy,MSY}];True,
   $Failed];
 If[xstatus =!= True || ystatus =!= True,
   T3MEFail["HeavyMassEigenfieldRegistrationFailed"]];
 T3MECheckpoint["diagonal-FreeLag-started"]; Null
 ];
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
 T3MECheckpoint["rotate-original-interactions-started"];
 otherRotated=T3MERotateInteraction[extraParts["RemainingInteractions"]];
 If[otherRotated === $Failed,
   T3MEFail["OriginalScalarFieldsRemainAfterRotation"]];
 portalsRotated=Total[Values[nativeH2["Expressions"]]];
 scalarRotated=Total[Values[nativeS2["Expressions"]]];
 extraRotated=Total[Values[nativeExtra["Expressions"]]];
 rotated=Expand[otherRotated+portalsRotated+scalarRotated+extraRotated+
    nativeTopology["Expression"]+nativeY2["Expression"]+
    nativeY1["Expression"]]
   // RelabelIndices;
 If[rotated === $Failed, T3MEFail["OriginalScalarFieldsRemainAfterRotation"]];
 oldPresent=!T3MEOldFieldsAbsentQ[rotated];
 If[oldPresent,T3MEFail["OriginalScalarFieldsRemain"]];
 If[!T3MECouplingPresentQ[rotated,y1] ||
    !T3MECouplingPresentQ[rotated,y2],
   T3MEFail["TransformedYukawaVertexMissing"]];
 missingSpurions = Select[{T3MEU11,T3MEU12,T3MEU21,T3MEU22},
   !TrueQ[T3MECouplingPresentQ[rotated,#]] &];
 If[missingSpurions =!= {},
   T3MEFail["MixingSpurionsMissingAfterRotation",
     ToString[missingSpurions,InputForm]]];
 extrasPresent = And @@ (T3MECouplingPresentQ[rotated,#] & /@ extraSymbols);
 If[!extrasPresent || !T3MECouplingPresentQ[rotated,lambdaT3],
   T3MEFail["TransformedQuarticVertexMissing"]];
 T3MECheckpoint["assemble-eigenstate-Lagrangian-started"];
 lag=(built["LSM"] + free + rotated) // Expand // RelabelIndices;
 If[!T3MEOldFieldsAbsentQ[lag],
   T3MEFail["OldScalarFieldInFinalLagrangian"]];
 T3MECheckpoint["final-index-preflight-started"];
 If[!TrueQ[T3MENewScalarIndexAudit[lag]] ||
    !TrueQ[T3MEBridgeIndicesTypedQ[lag]],
   T3MEFail["FinalEigenstateTensorIndexPreflightFailed"]];
 Print["T3ME representative final eigenfield internal objects: ",
   ToString[Take[DeleteDuplicates @ Cases[lag,
      f : HoldPattern[Field[NewScalarX | NewScalarY, ___]] :>
        ToString[f, InputForm], {0, Infinity}], UpTo[4]], InputForm]];

 If[fermionFirst,
 T3MECheckpoint["fermion-first-ordinary-CheckLagrangian-started"];
 check=CheckAbort[CheckLagrangian[lag],$Aborted];
 T3MECheckpoint["fermion-first-detailed-CheckLagrangian-started"];
 detailed=CheckAbort[CheckLagrangian[lag,DetailedOutput->True],$Aborted];
 heavy=AssociationQ[detailed] && TrueQ[Lookup[detailed,"HeavyMassBasis",False]];
 T3MECheckpoint["fermion-first-lagrangian-checks-returned"];
 If[!TrueQ[check] || !heavy,
   Print["F-first light-scalar CheckLagrangian: ",InputForm[check]];
   Print["F-first detailed result: ",ToString[detailed,InputForm]];
   T3MEFail["FermionFirstLightScalarLagrangianCheckFailed"]];

 (* The first EFT matching threshold must integrate out ONLY the fermion.
    NewScalarX and NewScalarY are registered Light above, never Heavy.
    Do not integrate out the scalars or insert the previously obtained
    all-heavy one-loop C5 into this intermediate EFT. *)
 T3MECheckpoint["fermion-first-production-Match-loader-started"];
 matchingSource=FileNameJoin[{scriptDir,"RunMatching.wl"}];
 If[!FileExistsQ[matchingSource],
   T3MEFail["MatchingFunctionsMissing",matchingSource]];
 Get[matchingSource];
 If[!TrueQ[Length[DownValues[RunT3Matching]]>0],
   T3MEFail["RunT3MatchingUnavailable"]];
 T3MECheckpoint["fermion-first-tree-Match-started"];
 matchingResult=CheckAbort[RunT3Matching[lag,5,0],$Aborted];
 T3MECheckpoint["fermion-first-tree-Match-returned"];
 If[!AssociationQ[matchingResult] ||
    Lookup[matchingResult,"Status",""] =!= "Success" ||
    !KeyExistsQ[matchingResult,"MatchedEFT"] ||
    (matchingMode === "fermion-tree" && !KeyExistsQ[matchingResult,"EOMEFT"]),
   Print["F-first matching status: ",
     ToString[If[AssociationQ[matchingResult],
       KeyDrop[matchingResult,{"RawEFT","GreenEFT","EOMEFT","LoopEFT","MatchedEFT"}],
       matchingResult],InputForm]];
   T3MEFail["FermionFirstTreeMatchingFailed",
     ToString[If[AssociationQ[matchingResult],
       Lookup[matchingResult,"Status","Unknown"],matchingResult],InputForm]]];
 matchedEFT=matchingResult["MatchedEFT"];
 If[matchingMode === "fermion-tree",
 (* The production sequential-matching handoff is EOMEFT, NOT MatchedEFT.
    MatchedEFT expands effective couplings after the EOM field redefinitions;
    reusing it at a later threshold can spoil canonical mass/kinetic terms.
    Keep MatchedEFT exports unchanged for existing numerical diagnostics. *)
 transitionEOM=matchingResult["EOMEFT"];
 If[transitionEOM === $Failed || transitionEOM === $Aborted ||
    FreeQ[transitionEOM,Verbatim[NewScalarX],{0,Infinity}] ||
    FreeQ[transitionEOM,Verbatim[NewScalarY],{0,Infinity}] ||
    !FreeQ[transitionEOM,Verbatim[NewFermion],{0,Infinity}] ||
    FreeQ[transitionEOM,GammaCC],
   T3MEFail["FermionFirstEOMTransitionInvalid"]];
 transitionPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_eft1_transition_eom.inputform.txt"}];
 If[Quiet@Check[Export[transitionPath,
     ToString[InputForm[transitionEOM]],"Text"],$Failed]===$Failed,
   T3MEFail["EFT1EOMTransitionExportFailed"]];
 T3MECheckpoint["fermion-first-canonical-EOMEFT-handoff-exported"]; Null
 ];
 eftPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_eft1_tree.inputform.txt"}];
 If[Quiet@Check[Export[eftPath,ToString[InputForm[matchedEFT]],"Text"],$Failed]===$Failed,
   T3MEFail["EFT1TreeExportFailed"]];
 (* Textual diagnostics intentionally follow the existing
    RunMatching.wl EFT1 Wilson seed extractor: Matchete packages internal
    GammaCC/Field symbols in contexts not safely matched by simple global
    Wolfram patterns. Select the dimension-five LLSS sector conservatively. *)
 terms=With[{expanded=Expand[matchedEFT]},
   If[Head[expanded]===Plus,List@@expanded,{expanded}]];
 llssTerms=Select[terms,Function[term,
   Module[{s=ToString[InputForm[term]]},
     StringContainsQ[s,"GammaCC"] &&
     (StringContainsQ[s,"Field[NewScalarX"] ||
      StringContainsQ[s,"Field[NewScalarY"])]]];
 llss=If[llssTerms==={},0,Total[llssTerms]];
 llssPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_llss_tree.inputform.txt"}];
 If[Quiet@Check[Export[llssPath,ToString[InputForm[llss]],"Text"],$Failed]===$Failed,
   T3MEFail["EFT1LLSSExportFailed"]];
 T3MECheckpoint["fermion-first-LLSS-sector-extracted"];
 xPresent=!FreeQ[matchedEFT,Verbatim[NewScalarX],{0,Infinity}];
 yPresent=!FreeQ[matchedEFT,Verbatim[NewScalarY],{0,Infinity}];
 fAbsent=FreeQ[matchedEFT,Verbatim[NewFermion],{0,Infinity}];
 xLLSS=AnyTrue[llssTerms,StringContainsQ[ToString[InputForm[#]],"Field[NewScalarX"]&];
 yLLSS=AnyTrue[llssTerms,StringContainsQ[ToString[InputForm[#]],"Field[NewScalarY"]&];
 If[Length[llssTerms]<1 || !xPresent || !yPresent || !fAbsent || !xLLSS || !yLLSS,
   Print["EFT1 LLSS diagnostics: ",InputForm[<|
       "llss_terms"->Length[llssTerms],"X"->xPresent,
       "Y"->yPresent,"F_absent"->fAbsent,
       "X_LLSS"->xLLSS,"Y_LLSS"->yLLSS|>]];
   Return[<|
     "status"->"FermionFirstTreeMatchedButLLSSInventoryIncomplete",
     "model"->modelName,"tree_matching_completed"->True,
     "light_scalar_fields"->{"NewScalarX","NewScalarY"},
     "matched_eft_file"->FileNameTake[eftPath],
     "llss_inputform_file"->FileNameTake[llssPath],
     "llss_term_count"->Length[llssTerms],
     "fermion_field_absent"->fAbsent,
     "x_scalar_present"->xPresent,"y_scalar_present"->yPresent,
     "physical_C5_computed"->False,"sequential_EFT1_completed"->False|>]];
 T3MECheckpoint["fermion-first-LLSS-tree-success"];
 If[matchingMode === "fermion-tree",
   Return[
 <|
   "format"->"t3-mass-eigen-fermion-first-eft1-tree-v1",
   "status"->"FermionFirstTreeLLSSExtractedNotSequentialEFT1",
   "model"->modelName,
   "matching_approach"->"FermionFirstTreeOnlyScalarsRemainLight",
   "matching_EFT_order"->5,"matching_loop_order"->0,
   "mass_basis_ordinary_check_passed"->True,
   "fermion_heavy_mass_basis_detailed_check_passed"->True,
   "source_quartic_count"->17,"source_yukawa_count"->2,
   "scalar_light_fields"->{"NewScalarX","NewScalarY"},
   "integrated_heavy_fields"->{"NewFermion"},
   "tree_matching_completed"->True,
   "fermion_field_absent"->fAbsent,
   "x_scalar_present"->xPresent,"y_scalar_present"->yPresent,
   "llss_contains_x"->xLLSS,"llss_contains_y"->yLLSS,
   "llss_term_count"->Length[llssTerms],
   "matched_eft_file"->FileNameTake[eftPath],
   "transition_eom_eft1_file"->FileNameTake[transitionPath],
   "transition_representation"->"EOMEFT",
   "llss_inputform_file"->FileNameTake[llssPath],
   "numerical_U_parameters"->T3MEMixingSpurionNumericalMap[],
   "eft1_rge_performed"->False,
   "scalar_threshold_matching_performed"->False,
   "one_loop_hard_fermion_matching_performed"->False,
   "physical_C5_computed"->False,
   "sequential_EFT1_completed"->False,
   "physical_matching_performed"->False,
   "matchete_rgbeta_quartic_normalization_certified"->False
 |>
   ]
 ];

 (* Both calls act on the SAME original tree-level UV Lagrangian. Their
    subtraction removes the O(hbar^0) matched EFT without introducing
    loop-order contamination from an already loop-corrected input. This
    follows RunSequentialT3Matching's first-threshold subtraction. *)
 T3MECheckpoint["fermion-first-one-loop-Match-started"];
 oneLoopMatchingResult=CheckAbort[RunT3Matching[lag,5,1],$Aborted];
 T3MECheckpoint["fermion-first-one-loop-Match-returned"];
 If[!AssociationQ[oneLoopMatchingResult] ||
    Lookup[oneLoopMatchingResult,"Status",""] =!= "Success" ||
    !KeyExistsQ[oneLoopMatchingResult,"MatchedEFT"],
   Print["F-first one-loop matching result: ",
     ToString[If[AssociationQ[oneLoopMatchingResult],
       KeyDrop[oneLoopMatchingResult,{"RawEFT","GreenEFT","EOMEFT","LoopEFT","MatchedEFT"}],
       oneLoopMatchingResult],InputForm]];
   T3MEFail["FermionFirstOneLoopMatchingFailed",
     ToString[If[AssociationQ[oneLoopMatchingResult],
       Lookup[oneLoopMatchingResult,"Status","Unknown"],oneLoopMatchingResult],InputForm]]];
 oneLoopMatchedEFT=oneLoopMatchingResult["MatchedEFT"];
 T3MECheckpoint["fermion-first-one-loop-EFT-difference-started"];
 loopDifference=Expand[oneLoopMatchedEFT-matchedEFT];
 loopText=ToString[InputForm[loopDifference]];
 hasLoopHbar=StringContainsQ[loopText,"hbar"];
 fLoopAbsent=!StringContainsQ[loopText,"Field[NewFermion"];
 xLoopPresent=StringContainsQ[loopText,"Field[NewScalarX"];
 yLoopPresent=StringContainsQ[loopText,"Field[NewScalarY"];
 If[loopDifference === 0 || !hasLoopHbar || !fLoopAbsent,
   Print["F-first loop-difference diagnostics: ",InputForm[<|
     "nonzero"->(loopDifference=!=0),"has_hbar"->hasLoopHbar,
     "no_fermion_field"->fLoopAbsent|>]];
   T3MEFail["FermionFirstOneLoopDifferenceInvalid"]];
 oneLoopEFTPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_eft1_tree_plus_loop.inputform.txt"}];
 oneLoopCorrectionPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_eft1_one_loop_correction.inputform.txt"}];
 If[Quiet@Check[Export[oneLoopEFTPath,
      ToString[InputForm[oneLoopMatchedEFT]],"Text"],$Failed]===$Failed ||
    Quiet@Check[Export[oneLoopCorrectionPath,loopText,"Text"],$Failed]===$Failed,
   T3MEFail["FermionFirstOneLoopEFTExportFailed"]];

 (* Only report a raw operator SECTOR. Do not strip fields, assert a
    physical coefficient or drop divergent poles: the hard coefficient
    requires separate renormalization, flavour and MSbar checks. Since
    gamma-CC Matchete expressions may contain additional loop structures,
    insist on two Higgs legs and no external light scalar legs. *)
 loopTerms=With[{expanded=Expand[loopDifference]},
   If[Head[expanded]===Plus,List@@expanded,{expanded}]];
 hardCandidates=Select[loopTerms,Function[term,
   Module[{s=ToString[InputForm[term]]},
     StringContainsQ[s,"GammaCC"] &&
     StringCount[s,"Field[H,"]>=2 &&
     !StringContainsQ[s,"Field[NewScalarX"] &&
     !StringContainsQ[s,"Field[NewScalarY"] &&
     !StringContainsQ[s,"Field[NewFermion"]]]];
 hardRaw=If[hardCandidates==={},0,Total[hardCandidates]];
 hardText=ToString[InputForm[hardRaw]];
 hardFAbsent=!StringContainsQ[hardText,"Field[NewFermion"];
 hardPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_raw_hard_llhh_sector.inputform.txt"}];
 If[Quiet@Check[Export[hardPath,hardText,"Text"],$Failed]===$Failed || !hardFAbsent,
   T3MEFail["FermionFirstRawHardSectorExportFailed"]];
 T3MECheckpoint["fermion-first-one-loop-sector-extracted"];
 Print["F-first ONE-LOOP EFT1: LLSS tree terms=",Length[llssTerms],
   "; loop-difference terms=",Length[loopTerms],
   "; raw hard LLHH candidates=",Length[hardCandidates],
   "; hbar=",hasLoopHbar];
 <|
   "format"->"t3-mass-eigen-fermion-first-eft1-oneloop-v1",
   "status"->"FermionFirstOneLoopRawSectorsExtractedNotRenormalized",
   "model"->modelName,
   "matching_approach"->"FermionFirstTreeAndOneLoopScalarsRemainLight",
   "matching_EFT_order"->5,"matching_loop_order"->1,
   "mass_basis_ordinary_check_passed"->True,
   "fermion_heavy_mass_basis_detailed_check_passed"->True,
   "source_quartic_count"->17,"source_yukawa_count"->2,
   "scalar_light_fields"->{"NewScalarX","NewScalarY"},
   "integrated_heavy_fields"->{"NewFermion"},
   "tree_matching_completed"->True,
   "fermion_field_absent"->fAbsent,
   "x_scalar_present"->xPresent,"y_scalar_present"->yPresent,
   "llss_contains_x"->xLLSS,"llss_contains_y"->yLLSS,
   "llss_term_count"->Length[llssTerms],
   "matched_eft_file"->FileNameTake[eftPath],
   "llss_inputform_file"->FileNameTake[llssPath],
   "one_loop_matched_eft_file"->FileNameTake[oneLoopEFTPath],
   "one_loop_difference_file"->FileNameTake[oneLoopCorrectionPath],
   "raw_hard_llhh_file"->FileNameTake[hardPath],
   "one_loop_matching_completed"->True,
   "loop_difference_hbar_present"->hasLoopHbar,
   "loop_difference_fermion_absent"->fLoopAbsent,
   "loop_difference_term_count"->Length[loopTerms],
   "raw_hard_llhh_candidate_term_count"->Length[hardCandidates],
   "raw_hard_llhh_no_fermion_field"->hardFAbsent,
   "raw_hard_llhh_scheme_renormalized"->False,
   "raw_hard_llhh_pole_rge_certified"->False,
   "numerical_U_parameters"->T3MEMixingSpurionNumericalMap[],
   "eft1_rge_performed"->False,
   "scalar_threshold_matching_performed"->False,
   "one_loop_hard_fermion_matching_performed"->False,
   "physical_C5_computed"->False,
   "sequential_EFT1_completed"->False,
   "physical_matching_performed"->False,
   "matchete_rgbeta_quartic_normalization_certified"->False
 |>,
 T3MECheckpoint["ordinary-CheckLagrangian-started"];
 check=CheckAbort[CheckLagrangian[lag],$Aborted];
 T3MECheckpoint["detailed-CheckLagrangian-started"];
 detailed=CheckAbort[CheckLagrangian[lag,DetailedOutput->True],$Aborted];
 heavy=AssociationQ[detailed] &&
   TrueQ[Lookup[detailed,"HeavyMassBasis",False]];
 fullCount=Length[extraQ]+Length[baselineNames];
 results=<|
  "format"->"t3-matchete-native-heavy-mass-eigenbasis-v1",
  "model"->modelName,
  "mass_basis_ordinary_check_passed"->TrueQ[check],
  "heavy_mass_basis_detailed_check_passed"->heavy,
  "all_old_scalar_fields_removed"->True,
  "all_17_quartics_present"->True,
  "both_yukawa_interactions_present"->True,
  "source_baseline_interactions"->Length[baselineNames],
  "source_extra_quartics"->Length[extraQ],
  "source_new_interaction_count"->fullCount,
  "matchete_rotation_uses_exact_symbolic_spurions"->True,
  "rotation_spurion_values_from_numerical_U"->T3MEMixingSpurionNumericalMap[],
  "source_interactions"->originals,
  "diagonal_heavy_fields"->{"NewScalarX","NewScalarY"},
  "epsilon_bridge_BB"->b1,
  "epsilon_bridge_UU"->b2,
  "native_topology_epsilon_tensor"->KeyDrop[nativeTopology,{"Expression"}],
  "native_H2_portal_epsilon_tensors"->KeyDrop[nativeH2,{"Expressions"}],
  "native_cross_scalar_epsilon_tensors"->nativeS2["CrossScalar"],
  "native_S2_self_epsilon_tensor"->nativeS2["S2Self"],
  "native_yukawa2_epsilon_tensor"->KeyDrop[nativeY2,{"Expression"}],
  "native_yukawa1_tensor"->KeyDrop[nativeY1,{"Expression"}],
  "native_additional_quartic_tensors"->KeyDrop[nativeExtra,{"Expressions"}],
  "input_unitarity_error"->unitarityError,
  "input_diagonalization_error_gev2"->massError,
  "matching_to_two_scalar_thresholds_performed"->False,
  "physical_matching_performed"->False,
  "component_basis_map_certified"->False,
  "matchete_rgbeta_quartic_normalization_certified"->False
 |>;
 T3MECheckpoint["both-Matchete-checks-returned"];
 If[!TrueQ[check] || !heavy,
   Print["Native mass eigenbasis CheckLagrangian failed: ",InputForm[check]];
   Print["Native detailed diagnostics: ",ToString[detailed,InputForm]];
   failureDetail = T3MEIsolateNonInvariantSource[
     built, free, extraQ, nativeTopology["Expression"], nativeH2,
     nativeS2,nativeY2,nativeY1,nativeExtra];
   Return[Join[results,<|"status"->"NativeHeavyMassBasisCheckFailed",
       "diagnostic"->ToString[detailed,InputForm],
       "isolated_source_failure"->failureDetail|>]]];
 T3MECheckpoint["complete-valid-eigenbasis"];
 If[matchingMode === "basis",
   Return[Join[results,<|"status"->
      "MatcheteMassEigenHeavyBasisPassedPhysicalMatchingNotPerformed"|>]]];
 (* This is a single-scale, simultaneous matching probe. The pre-existing
    fermion-first EFT1 threshold series is deliberately NOT bypassed in
    production. We only reuse the project's established Wolfram Match and
    Weinberg-extraction functions as a symbolic first physics check. *)
 T3MECheckpoint["one-loop-matching-functions-load-started"];
 matchingSource=FileNameJoin[{scriptDir,"RunMatching.wl"}];
 If[!FileExistsQ[matchingSource],
   T3MEFail["ProductionMatchingFunctionsMissing",matchingSource]];
 Get[matchingSource];
 If[!TrueQ[Length[DownValues[RunT3Matching]]>0] ||
    !TrueQ[Length[DownValues[ExtractWeinbergCoefficient]]>0],
   T3MEFail["ProductionMatchingFunctionsUnavailable"]];
 T3MECheckpoint["one-loop-match-started"];
 matchingResult=CheckAbort[RunT3Matching[lag,5,1],$Aborted];
 T3MECheckpoint["one-loop-match-returned"];
 If[!AssociationQ[matchingResult] ||
    Lookup[matchingResult,"Status",""]=!="Success" ||
    !KeyExistsQ[matchingResult,"MatchedEFT"],
   Print["Matchete matching status: ",
     ToString[If[AssociationQ[matchingResult],
       KeyDrop[matchingResult, {"RawEFT","GreenEFT","EOMEFT","LoopEFT","MatchedEFT"}],
       matchingResult],InputForm]];
   T3MEFail["DirectOneLoopMatchFailed",
     ToString[If[AssociationQ[matchingResult],
       Lookup[matchingResult,"Status","Unknown"],matchingResult],InputForm]]];
 matchedEFT=matchingResult["MatchedEFT"];
 eftPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_matched_eft.inputform.txt"}];
 If[Quiet@Check[Export[eftPath,ToString[InputForm[matchedEFT]],"Text"],$Failed]===$Failed,
   T3MEFail["MatchingEFTExportFailed"]];
 T3MECheckpoint["one-loop-Weinberg-extraction-started"];
 extraction=CheckAbort[ExtractWeinbergCoefficient[matchedEFT],$Aborted];
 T3MECheckpoint["one-loop-Weinberg-extraction-returned"];
 If[!AssociationQ[extraction],
   T3MEFail["WeinbergExtractionFailed",ToString[extraction,InputForm]]];
 extractionStatus=Lookup[extraction,"Status","Unknown"];
 If[extractionStatus =!= "Success" ||
    !TrueQ[Lookup[extraction,"Present",False]] ||
    !IntegerQ[Lookup[extraction,"HolomorphicTermCount",Missing["Absent"]]] ||
    extraction["HolomorphicTermCount"] <= 0 ||
    !KeyExistsQ[extraction,"Coefficient"] ||
    MatchQ[extraction["Coefficient"],_Missing] ||
    TrueQ[extraction["Coefficient"]===0],
   Print["Weinberg extraction diagnostic: status=",extractionStatus,
     ", terms=",Lookup[extraction,"TermCount",0],
     ", holomorphic=",Lookup[extraction,"HolomorphicTermCount",0]];
   Return[Join[results,<|
     "status"->"OneLoopMatchObtainedButWeinbergExtractionIncomplete",
     "one_loop_match_stage_completed"->True,
     "matching_approach"->"SimultaneousAllHeavyOneScaleExploratory",
     "weinberg_extraction_status"->extractionStatus,
     "weinberg_term_count"->Lookup[extraction,"TermCount",0],
     "matched_eft_inputform_file"->FileNameTake[eftPath],
     "physical_matching_performed"->False,
     "numerical_c5_computed"->False|>]]];
 (* Always store the RAW matched coefficient. RunMatching.wl's optional
    CanonicalCoefficient display attempts to identify a loop function with
    MS1/MS2 mass labels. Those are not the eigenfield labels MSX/MSY. *)
 rawCoefficient=extraction["Coefficient"];
 symbolicPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_weinberg_ordered_coefficient.inputform.txt"}];
 If[Quiet@Check[Export[symbolicPath,
      ToString[InputForm[rawCoefficient]],"Text"],$Failed]===$Failed,
   T3MEFail["WeinbergCoefficientExportFailed"]];
 T3MECheckpoint["one-loop-symbolic-coefficient-exported"];
 Join[results,<|
   "status"->"OneLoopDirectSymbolicWeinbergProbePassedNumericalC5Pending",
   "one_loop_match_stage_completed"->True,
   "matching_approach"->"SimultaneousAllHeavyOneScaleExploratory",
   "matching_EFT_order"->5,
   "matching_loop_order"->1,
   "weinberg_extraction_status"->extractionStatus,
   "weinberg_term_count"->extraction["TermCount"],
   "weinberg_holomorphic_term_count"->extraction["HolomorphicTermCount"],
   "weinberg_conjugate_term_count"->Lookup[extraction,"ConjugateTermCount",0],
   "weinberg_operator_convention"->Lookup[extraction,"OperatorConvention",""],
   "ordered_coefficient_is_canonical_flavour_symmetric_c5"->False,
   "production_sequential_matching_performed"->False,
   "numerical_c5_computed"->False,
   "physical_matching_performed"->False,
   "matched_eft_inputform_file"->FileNameTake[eftPath],
   "weinberg_ordered_coefficient_inputform_file"->FileNameTake[symbolicPath],
   "matchete_rgbeta_quartic_normalization_certified"->False|>]
 ]
];

run = CheckAbort[
  UsingFrontEnd[Catch[T3MEPerform[],"T3MassEigenStop"]],$Aborted];
If[run === $Aborted || run === $Failed || !AssociationQ[run],
  If[!FileExistsQ[outPath],
    T3MEOutput[<|"status"->"UncaughtMatcheteError","model"->modelName,
      "last_stage"->$T3MELastStage,
      "stage_history"->$T3MEStageHistory,
      "kernel_result_inputform"->ToString[run,InputForm],
      "message_list_inputform"->ToString[$MessageList,InputForm],
      "physical_matching_performed"->False,
      "component_basis_map_certified"->False|>]];
  Exit[5]
];
T3MEOutput[run];
expectedStatus = Switch[matchingMode,
  "basis", "MatcheteMassEigenHeavyBasisPassedPhysicalMatchingNotPerformed",
  "direct", "OneLoopDirectSymbolicWeinbergProbePassedNumericalC5Pending",
  "fermion-tree", "FermionFirstTreeLLSSExtractedNotSequentialEFT1",
  "fermion-loop", "FermionFirstOneLoopRawSectorsExtractedNotRenormalized"];
If[run["status"] =!= expectedStatus,
  Exit[5]
];
Exit[0];
(* END_T3ME_MASS_BODY *)
];

If[$T3ThresholdMode === "fermion",
(* BEGIN_BODY_fermion *)
Print["F-FIRST model=",modelName," loopOrder=",loopOrder];
model = T3ModelFromClass[class,alpha,3];
If[!AssociationQ[model], stop["Could not construct three-heavy-flavour model"]];
If[SetT3HeavyFields[{"F"}] === $Failed, stop["Heavy field selection failed"]];
built = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[model]],$Aborted];
If[!AssociationQ[built],stop["Full-general UV Lagrangian builder failed"]];
If[Lookup[built,"Status",None] =!= "Success" ||
   !TrueQ[Lookup[built,"FullValidation",False]] ||
   !TrueQ[Lookup[built,"FermionYukawaInventoryAssembled",False]] ||
   !TrueQ[Lookup[built,"AllScalarExtensionsRequested",False]] ||
   Lookup[built,"AdditionalQuadraticsIncluded",-1] =!= Lookup[built,"AdditionalQuadraticsExpected",-2] ||
   Lookup[built,"AdditionalQuarticsIncluded",-1] =!= Lookup[built,"AdditionalQuarticsExpected",-2],
  stop["Full-general Lagrangian is not validated and operator-complete in its declared inventory: "<>
    ToString[Lookup[built,"Status","Unknown"]]]];
(* Mass-basis preparation required by the six neutral self-bilinear models.
   Shared real-component orientation from MassBasis.wl:
      S = (S_minus + I S_plus)/Sqrt[2]
      Mminus^2 = MS^2 - 2 Re[kappa], Mplus^2 = MS^2 + 2 Re[kappa].
   These are independent mass symbols in the symbolic matching and MUST be
   substituted consistently at a numerical endpoint. All other interactions
   including every extra Yukawa/quartic remain present after rotation. *)
selfQ = Lookup[built,"AdditionalQuadraticsExpected",0] === 1;
If[selfQ =!= IntegerQ[T3SelfBasisSpecies[model]],
  stop["Quadratic inventory and neutral-real mass basis disagree"]];
lagForThreshold = built["LUV"];
selfSpecies = None;
selfMetadata = <|"mass_basis_kind"->"OriginalComplexScalars",
  "complex_self_bilinear_phase_supported"->False|>;
If[selfQ,
  If[Lookup[built,"AdditionalQuadraticsIncluded",-1] =!= 1 ||
      Lookup[built,"AdditionalYukawasIncluded",-1] =!= 1,
    stop["Self-bilinear case missing one quadratic or extra Yukawa"]];
  selfSpec=T3SelfBasisSpec[model];
  If[!AssociationQ[selfSpec], stop["Self-bilinear mass basis requires a neutral real SU2 irrep"]];
  selfSpecies=selfSpec["species"];
  originalField=selfSpec["original"];
  plusField=selfSpec["plus"]; minusField=selfSpec["minus"];
  plusMass=selfSpec["plus_mass"]; minusMass=selfSpec["minus_mass"];
  repDim=selfSpec["dimension"];
  (* Isolate only the holomorphic quadratic, never all terms involving S. *)
  hasExtraMassQ[term_] := T3SelfMassTermQ[term];
  expandedInt = Expand[built["LInt"]];
  allIntTerms = If[Head[expandedInt] === Plus,
    List @@ expandedInt, {expandedInt}];
  extraMassTerms = Select[allIntTerms, hasExtraMassQ];
  If[Length[extraMassTerms] < 2,
    stop["Could not isolate both self-bilinear and Hermitian conjugate"]];
  remainingInt = Expand[Total[Select[allIntTerms, !hasExtraMassQ[#] &]]];
  If[hasExtraMassQ[remainingInt],
    stop["Quadratic spurion remains in interaction Lagrangian"]];
  If[Length[Cases[remainingInt,
      HoldPattern[Field[x_Symbol, Scalar, _, _]] /; x === originalField,
      Infinity]] == 0,
    stop["No evaluated original scalar Field objects in retained interactions"]];

  (* CRITICAL: Sminus and Splus remain Light at the F threshold. *)
  indices=T3RegisterSelfBasis[selfSpec,Light];
  If[indices===$Failed,stop["Self-bilinear registry failed"]];
  rotationRules=T3SelfBasisRotationRules[selfSpecies];
  rotated = RelabelIndices[Expand[remainingInt /. rotationRules]];
  If[!FreeQ[rotated,originalField] || hasExtraMassQ[rotated] ||
      FreeQ[rotated,plusField] || FreeQ[rotated,minusField],
    stop["Old scalar, quadratic spurion, or missing mass eigenfield after rotation"]];
  freeEigen = If[selfSpecies === 1,
    FreeLag[NewFermion, NewScalar2, T3Scalar1Minus, T3Scalar1Plus],
    FreeLag[NewFermion, NewScalar1, T3Scalar2Minus, T3Scalar2Plus]
  ];
  lagForThreshold = RelabelIndices[Expand[built["LSM"] + freeEigen + rotated]];
  validEigen = CheckAbort[UsingFrontEnd[CheckLagrangian[lagForThreshold]],$Aborted];
  If[validEigen =!= True,
    Export[FileNameJoin[{outDir,"self_mass_basis_check_failed.inputform.txt"}],
      ToString[InputForm[lagForThreshold]],"Text"];
    stop["Real self-bilinear mass-eigenfield Lagrangian failed CheckLagrangian"]];
  selfMetadata = <|
    "mass_basis_kind"->"RealSelfBilinearSplitLightFields",
    "split_species"->selfSpecies,
    "original_scalar"->ToString[originalField,InputForm],
    "minus_field"->ToString[minusField,InputForm],
    "plus_field"->ToString[plusField,InputForm],
    "minus_mass_symbol"->ToString[minusMass,InputForm],
    "plus_mass_symbol"->ToString[plusMass,InputForm],
    "mass_relation"->"Mminus^2=MS^2-2 Re(kappa); Mplus^2=MS^2+2 Re(kappa)",
    "scalar_mass_components_remain_light"->True,
    "real_bilinear_mass_basis_candidate"->True,
    "complex_self_bilinear_phase_supported"->False,
    "holomorphic_bilinear_absorbed_into_split_free_masses"->True,
    "field_basis_normalization_physically_certified"->False
  |>;
  Export[FileNameJoin[{outDir,"self_mass_basis.json"}],selfMetadata,"RawJSON"];
  Print["F-FIRST: diagonal neutral self-bilinear; Light fields=",
    minusField,", ",plusField,"; original full interactions rotated"];
];

WriteString[$Output,"F-FIRST: model built; calling actual Matchete F-only threshold\n"];
result = CheckAbort[UsingFrontEnd[RunSequentialT3Matching[
  lagForThreshold,model,{{"F"}},5,loopOrder,outDir,
  StringReplace[modelName,{"+"->"p","-"->"m"}]]],$Aborted];
If[!AssociationQ[result] || Lookup[result,"Status",""] =!= "Success" ||
   Length[Lookup[result,"Stages",{}]] =!= 1,
  stop["Matchete F-only matching failed (inspect wolframscript log)"]];
stage = First[result["Stages"]];
If[Lookup[stage,"IntegratedFields",{}] =!= {"F"},
  stop["Unexpected integrated particle inventory"]];
If[!FreeQ[stage["TreeLagrangian"],Field[NewFermion,___]],
  stop["Integrated heavy F remains in tree EFT"]];
(* The pre-existing RunMatching.wl exporter counts only NewScalar1/2.
   A self-bilinear split renames one of those to TWO real, Light scalars;
   otherwise its old Wilson selector silently loses the corresponding terms.
   Re-export the matching-generated full LLSS operator inventory with the
   split field names and exact CG tensors, without modifying RunMatching.wl. *)
If[selfQ,
  originalSeedFiles = FileNames["*wilson_seed.json",
    FileNameJoin[{outDir,"data"}]];
  If[Length[originalSeedFiles] =!= 1,
    stop["Expected one production Wilson seed before split-field recataloguing"]];
  groups=T3ScalarSpeciesFieldNames[model,"split-real"];
  If[groups===$Failed,stop["Split scalar field inventory unavailable"]];
  sectors=T3NativeScalarSectors[stage["TreeLagrangian"],groups];
  splitTerms=sectors["Wilson"];
  splitQuartics=sectors["Quartics"];
  If[splitTerms==={} || splitQuartics==={} ||
     !AnyTrue[splitTerms,T3NativeFieldDegree[#,groups[[selfSpecies]]]>0&] ||
     !AnyTrue[splitQuartics,T3NativeFieldDegree[#,groups[[selfSpecies]]]>0&],
    stop["Split-field EFT1 source inventory incomplete"]];
  splitCGRegistry=T3NativeSectorCGRegistry[splitTerms];
  splitQuarticCGRegistry=T3NativeSectorCGRegistry[splitQuartics];
  If[splitCGRegistry===$Failed || splitQuarticCGRegistry===$Failed,
    stop["Incomplete SU2 CG registry for split-scalar EFT1"]];
  originalSeed = Import[First[originalSeedFiles],"RawJSON"];
  If[!AssociationQ[originalSeed],stop["Original Wilson seed malformed"]];
  sourceTreePath=FileNameJoin[{outDir,"data","eft1_after_F_tree_inputform.txt"}];
  If[!FileExistsQ[sourceTreePath],stop["Exact saved split-real tree source absent"]];
  treeDigest=IntegerString[FileHash[sourceTreePath,"SHA256"],16,64];
  If[!StringQ[treeDigest] || StringLength[treeDigest]=!=64,
    stop["Cannot fingerprint exact saved split-real tree"]];
  (* Keep the unmodified production export for provenance. This filename
     does NOT match the validator's *wilson_seed.json glob. *)
  Export[FileNameJoin[{outDir,"data","unsplit_seed_archive.json"}],
    originalSeed,"RawJSON"];
  splitSeed = Join[originalSeed,<|
    "TreeWilsonTermCount"->Length[splitTerms],
    "TreeWilsonTerms"->MapIndexed[Function[{term,pos},
      Module[{txt = ToString[InputForm[term]]},<|
        "Index"->First[pos],
        "Chirality"->Which[StringContainsQ[txt,"Proj[-1]"],"PL",
          StringContainsQ[txt,"Proj[1]"],"PR",True,"Unknown"],
        "Scalar1Count"->T3NativeFieldDegree[term,groups[[1]]],
        "Scalar2Count"->T3NativeFieldDegree[term,groups[[2]]],
        "CGNames"->(ToString[#,InputForm]& /@ T3NativeSectorCGNames[{term}]),
        "TermInputForm"->txt|>]],splitTerms],
    "CGRegistry"->splitCGRegistry,
    "SelfBilinearMassBasis"->selfMetadata,
    "TreeSourceSHA256"->treeDigest,
    "FieldCountMethod"->"StructuralPolynomialDegreeV1",
    "WilsonSeedSource"->"MatcheteFThresholdTreeReclassifiedForSplitLightScalarFields"
  |>];
  Export[First[originalSeedFiles],splitSeed,"RawJSON"];
  (* An explicit split-real quartic inventory. Do not feed this into legacy
     original-complex coordinate consumers. Preserve their existing export. *)
  splitQuarticSeed=<|"Format"->"t3-split-real-eft1-quartic-inventory-v1",
    "Model"->modelName,"IntegratedFields"->{"F"},"ActiveHeavyFields"->{"S1","S2"},
    "SelfBilinearMassBasis"->selfMetadata,"TreeSourceSHA256"->treeDigest,
    "FieldCountMethod"->"StructuralPolynomialDegreeV1",
    "ScalarQuarticTermCount"->Length[splitQuartics],
    "ScalarQuarticTerms"->MapIndexed[Function[{term,pos},<|
      "Index"->First[pos],"TermInputForm"->ToString[term,InputForm],
      "HiggsFieldCount"->T3NativeFieldDegree[term,{"H"}],
      "Scalar1FieldCount"->T3NativeFieldDegree[term,groups[[1]]],
      "Scalar2FieldCount"->T3NativeFieldDegree[term,groups[[2]]],
      "CGNames"->(ToString[#,InputForm]& /@ T3NativeSectorCGNames[{term}])|>],splitQuartics],
    "CGRegistry"->splitQuarticCGRegistry|>;
  Export[FileNameJoin[{outDir,"data","eft1_after_F_split_quartic_inventory.json"}],
    splitQuarticSeed,"RawJSON"];
  Print["F-FIRST: complete split-scalar Wilson terms=",Length[splitTerms],
    "; quartic terms=",Length[splitQuartics]];
];

seedFiles = FileNames["*wilson_seed.json",FileNameJoin[{outDir,"data"}]];
If[Length[seedFiles] =!= 1,stop["Expected exactly one exported EFT1 Wilson seed JSON"]];
seed = Import[First[seedFiles],"RawJSON"];
If[!AssociationQ[seed] || Lookup[seed,"IntegratedFields",{}] =!= {"F"} ||
   !IntegerQ[Lookup[seed,"TreeWilsonTermCount",None]] ||
   Lookup[seed,"TreeWilsonTermCount",0] <= 0 ||
   Length[Lookup[seed,"TreeWilsonTerms",{}]] =!= Lookup[seed,"TreeWilsonTermCount",0],
   stop["F-only Wilson seed export missing or inconsistent"]];
If[AnyTrue[seed["TreeWilsonTerms"],
    StringContainsQ[Lookup[#,"TermInputForm",""],"Field[NewFermion"] &],
  stop["Wilson seed contains integrated fermion"]];
writeStatus[<|
  "status"->"FThresholdTreeWilsonExported",
  "integrated_fields"->{"F"}, "light_bsm_fields"->{"S1","S2"},
  "heavy_flavour_count"->3,
  "tree_wilson_term_count"->seed["TreeWilsonTermCount"],
  "wilson_seed_file"->FileNameTake[First[seedFiles]],
  "full_general_extra_yukawa_count"->built["AdditionalYukawasIncluded"],
  "full_general_quartic_count"->built["AdditionalQuarticsIncluded"],
  "full_general_quadratic_count"->built["AdditionalQuadraticsIncluded"],
  "self_bilinear_mass_basis"->selfMetadata,
  "raw_one_loop_F_matching_included"->(loopOrder==1),
  "hard_one_loop_MSbar_certified"->False,
  "eft1_wilson_anomalous_dimensions_implemented"->False,
  "scalar_threshold_matching_implemented"->False|>];
Print["F-FIRST OK: ",modelName," tree Wilson terms=",seed["TreeWilsonTermCount"]];
Exit[0];
(* END_BODY_fermion *)
];

If[$T3ThresholdMode === "fermion-real-singlet",
(* BEGIN_BODY_fermion-real-singlet *)
model = T3ModelFromClass["D", -2];
If[model === $Failed || model["Scalar2", "SU2"] =!= 1 ||
   model["Scalar2", "Y"] =!= 0,
  Print["ERROR: expected neutral SU(2) singlet S2 for D(-2)."]; Exit[5]
];
If[SetT3HeavyFields[{"F"}] === $Failed, Exit[6]];
build = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[model]], $Aborted];
If[!AssociationQ[build] || Lookup[build, "Status", ""] =!= "Success",
  Print["ERROR: full-general UV build failed: ",
    If[AssociationQ[build], Lookup[build, "Status", "Unknown"], build]];
  Exit[7]
];

accepted = ToString /@ Lookup[build, "AllowedInteractions", {}];
extraQ = Select[accepted, StringStartsQ[#, "T3ExtraQ_"] &];
extraM = Select[accepted, StringStartsQ[#, "T3ExtraM_"] &];
extraY = Select[accepted, StringStartsQ[#, "Yukawa2ConjugateScalar"] &];
If[Length[extraQ] =!= 5 || Length[extraM] =!= 1 ||
   Length[extraY] =!= 1 ||
   Lookup[build, "AdditionalQuarticsIncluded", -1] =!= 5 ||
   Lookup[build, "AdditionalQuadraticsIncluded", -1] =!= 1 ||
   Lookup[build, "AdditionalYukawasIncluded", -1] =!= 1 ||
   !TrueQ[Lookup[build, "AdditionalYukawasRequested", False]] ||
   !TrueQ[Lookup[build, "AdditionalQuadraticsRequested", False]],
  Print["ERROR: incomplete general interaction inventory."]; Exit[8]
];

Export[FileNameJoin[{outputDir, "general_uv_inventory.json"}], <|
  "Model" -> "D_-2", "BuildStatus" -> build["Status"],
  "AllowedInteractions" -> accepted,
  "AdditionalQuartics" -> extraQ,
  "AdditionalQuadratics" -> extraM,
  "AdditionalYukawas" -> extraY,
  "AdditionalQuarticsCount" -> Length[extraQ],
  "AdditionalQuadraticsCount" -> Length[extraM],
  "AdditionalYukawasCount" -> Length[extraY],
  "HeavyFieldsAtFirstThreshold" -> {"F"},
  "SymmetryCompletenessCertified" ->
    TrueQ[Lookup[build, "FullSymmetryCompletenessCertified", False]],
  "GeneralFermionFlavorMassCertified" ->
    TrueQ[Lookup[build, "FermionFlavorMassGeneralityCertified", False]]
|>, "RawJSON"];

(* Remove the original singlet before defining its two REAL mass eigenfields.
   F remains Heavy; S1, R and J remain Light at the first threshold. *)
(* Register each field independently.  Matchete can emit nonfatal
   messages when removing/redefining fields; a blanket Check[...;$Failed]
   wrongly turns any message into a hard failure and hides which definition
   was actually rejected.  Validate the resulting public registries instead. *)
removeResult = CheckAbort[RemoveField[NewScalar2], $Aborted];
Print["[mass basis] RemoveField[NewScalar2]: ", InputForm[removeResult]];
If[removeResult === $Aborted,
  Print["ERROR: old scalar removal aborted."]; Exit[9]
];

realRResult = CheckAbort[
  DefineField[T3S2R, Scalar, SelfConjugate -> True,
    Mass -> {Light, T3S2RMass}],
  $Aborted
];
Print["[mass basis] DefineField[T3S2R]: ", InputForm[realRResult]];

realIResult = CheckAbort[
  DefineField[T3S2I, Scalar, SelfConjugate -> True,
    Mass -> {Light, T3S2IMass}],
  $Aborted
];
Print["[mass basis] DefineField[T3S2I]: ", InputForm[realIResult]];

phaseResult = CheckAbort[
  DefineCoupling[T3S2Phase, SelfConjugate -> False],
  $Aborted
];
Print["[mass basis] DefineCoupling[T3S2Phase]: ", InputForm[phaseResult]];

(* These are Matchete's public registries.  Inspect the registrations,
   not the printed return values (which may depend on package version). *)
registeredFields = CheckAbort[GetFields[], $Aborted];
registeredCouplings = CheckAbort[GetCouplings[], $Aborted];
fieldRegistryText = ToString[registeredFields, InputForm];
couplingRegistryText = ToString[registeredCouplings, InputForm];
realRRegistered = StringContainsQ[fieldRegistryText, "T3S2R"];
realIRegistered = StringContainsQ[fieldRegistryText, "T3S2I"];
oldS2Registered = StringContainsQ[fieldRegistryText, "NewScalar2"];
phaseRegistered = StringContainsQ[couplingRegistryText, "T3S2Phase"];
registrationOk = !MemberQ[
    {removeResult, realRResult, realIResult, phaseResult,
     registeredFields, registeredCouplings},
    $Aborted | $Failed
  ] && realRRegistered && realIRegistered &&
  !oldS2Registered && phaseRegistered;

registrationAudit = <|
  "Status" -> If[registrationOk, "Success", "Failed"],
  "RemoveOldScalarReturn" -> ToString[removeResult, InputForm],
  "RealRDefinitionReturn" -> ToString[realRResult, InputForm],
  "RealIDefinitionReturn" -> ToString[realIResult, InputForm],
  "PhaseDefinitionReturn" -> ToString[phaseResult, InputForm],
  "RealRRegistered" -> realRRegistered,
  "RealIRegistered" -> realIRegistered,
  "OriginalComplexS2StillRegistered" -> oldS2Registered,
  "PhaseRegistered" -> phaseRegistered,
  "FieldRegistryPreview" -> StringTake[fieldRegistryText, UpTo[4000]],
  "CouplingRegistryHasPhase" -> phaseRegistered
|>;
Export[FileNameJoin[{outputDir, "scalar_registration_debug.json"}],
  registrationAudit, "RawJSON"];
Print["[mass basis] Registry audit: ",
  {realRRegistered, realIRegistered, oldS2Registered, phaseRegistered}];
If[!registrationOk,
  Print["ERROR: real singlet registry invalid. See scalar_registration_debug.json."];
  Exit[9]
];
eta = T3S2Phase[];

(* Treat the neutral holomorphic bilinear as part of the physical mass
   eigenvalues, NOT as an additional interaction insertion.  Both it and its
   HC must be removed, exactly twice.  The other terms are retained. *)
kappaName = "lambdaT3ExtraM000002I1";
uvInteraction = Expand[build["LInt"]];
terms = If[Head[uvInteraction] === Plus,
  List @@ uvInteraction, {uvInteraction}];
removed = Select[terms,
  StringContainsQ[ToString[#, InputForm], kappaName] &];
kept = Select[terms,
  !StringContainsQ[ToString[#, InputForm], kappaName] &];
If[Length[removed] =!= 2,
  Print["ERROR: expected exactly two conjugate S2 mass-bilinear terms; got ",
    Length[removed]]; Exit[10]
];

(* S2 = eta (R + i J)/sqrt(2).  These rules cover both the field and its
   conjugate, including any derivative labels, without changing SU(2) CGs. *)
realRules = {
  HoldPattern[Bar[Field[NewScalar2, Scalar, ix_, dx_]]] :>
    Bar[eta] (Field[T3S2R, Scalar, ix, dx] -
      I Field[T3S2I, Scalar, ix, dx])/Sqrt[2],
  HoldPattern[Field[NewScalar2, Scalar, ix_, dx_]] :>
    eta (Field[T3S2R, Scalar, ix, dx] +
      I Field[T3S2I, Scalar, ix, dx])/Sqrt[2]
};
rotatedInteraction = RelabelIndices[Expand[Total[kept] /. realRules]];
physicalFree = RelabelIndices[
  FreeLag[NewFermion, NewScalar1, T3S2R, T3S2I]
];
physicalLag = RelabelIndices[
  Expand[build["LSM"] + physicalFree + rotatedInteraction]
];
physicalText = ToString[physicalLag, InputForm];
If[StringContainsQ[physicalText, "Field[NewScalar2"] ||
   StringContainsQ[physicalText, kappaName] ||
   !StringContainsQ[physicalText, "Field[T3S2R"] ||
   !StringContainsQ[physicalText, "Field[T3S2I"],
  Print["ERROR: the real-scalar rotation is incomplete."]; Exit[11]
];
(* Do not allow a new quartic/Yukawa to disappear in the transformation. *)
quarticSymbols = Map[Function[q, Module[{parts},
  parts = StringSplit[StringDrop[q, StringLength["T3ExtraQ_"]], "_"];
  If[Length[parts] =!= 7, Return[$Failed]];
  "lambdaT3ExtraQ" <> StringJoin[Most[parts]] <> "I" <> Last[parts]
]], extraQ];
If[MemberQ[quarticSymbols, $Failed] ||
   !AllTrue[quarticSymbols,
     StringContainsQ[physicalText, #] &] ||
   !StringContainsQ[physicalText, "y2Conj"],
  Print["ERROR: general coupling lost in physical mass-basis rotation."];
  Exit[12]
];

Export[FileNameJoin[{outputDir, "scalar_mass_basis.json"}], <|
  "Model" -> "D_-2",
  "Status" -> "RealSingletMassBasisConstructedNotNumericallyCertified",
  "OriginalComplexField" -> "NewScalar2",
  "RealFields" -> {"T3S2R", "T3S2I"},
  "PhysicalFieldDefinition" -> "S2=eta*(R+i*J)/sqrt(2)",
  "PhaseConstraint" -> "Abs[eta]=1; kappa/eta^2=Abs[kappa]",
  "HolomorphicCoupling" -> kappaName,
  "LagrangianBilinearConvention" -> "+kappa*(S2dag)^2 + h.c.",
  "RealMassSquared" -> "MS2^2-2*Abs[kappa]",
  "ImagMassSquared" -> "MS2^2+2*Abs[kappa]",
  "MassPositivityCondition" -> "MS2^2>2*Abs[kappa]",
  "MatcheteRealMassParameters" -> {"T3S2RMass", "T3S2IMass"},
  "RemovedConjugateBilinearTermCount" -> Length[removed],
  "GeneralQuarticCouplingNames" -> quarticSymbols,
  "PhysicalMassRelationsImposedInMatchete" -> False,
  "ScalarThresholdPerformed" -> False
|>, "RawJSON"];
Export[FileNameJoin[{dataDir, "physical_uv_realbasis_inputform.txt"}],
  physicalText, "Text"];

Print["Checking rebuilt real-scalar free theory..."];
freeCheck = CheckAbort[
  UsingFrontEnd[CheckLagrangian[RelabelIndices[build["LSM"] + physicalFree]]],
  $Aborted
];
Print["  free check: ", InputForm[freeCheck]];
If[freeCheck =!= True, Exit[13]];
Print["Checking FULL general D(-2) physical Lagrangian..."];
fullCheck = CheckAbort[
  UsingFrontEnd[CheckLagrangian[physicalLag]], $Aborted
];
Print["  physical check: ", InputForm[fullCheck]];
If[fullCheck =!= True,
  Print["ERROR: mass-basis full Lagrangian is not valid."]; Exit[14]
];

(* One stage only; avoid RunSequentialT3Matching's old NewScalar2-only
   intermediate tensor exporter, which would misclassify the real fields. *)
Print["=== D(-2), real scalar basis: tree matching ONLY F ==="];
treeResult = CheckAbort[
  UsingFrontEnd[RunT3Matching[physicalLag, 5, 0]], $Aborted
];
If[!AssociationQ[treeResult] ||
   Lookup[treeResult, "Status", ""] =!= "Success",
  Print["ERROR: fermion tree matching failed: ",
    If[AssociationQ[treeResult], Lookup[treeResult, "Status", ""], treeResult]];
  Exit[15]
];
tree = CompactExplicitEFT[treeResult];
transitionTree = CanonicalTransitionEFT[treeResult];
If[MemberQ[{$Failed, $Aborted}, tree] ||
   MemberQ[{$Failed, $Aborted}, transitionTree],
  Print["ERROR: fermion tree EFT canonicalisation failed."]; Exit[16]
];
Print["=== D(-2), real scalar basis: one-loop matching ONLY F ==="];
loopResult = CheckAbort[
  UsingFrontEnd[RunT3Matching[physicalLag, 5, 1]], $Aborted
];
If[!AssociationQ[loopResult] ||
   Lookup[loopResult, "Status", ""] =!= "Success",
  Print["ERROR: fermion one-loop matching failed: ",
    If[AssociationQ[loopResult], Lookup[loopResult, "Status", ""], loopResult]];
  Exit[17]
];
full = CompactExplicitEFT[loopResult];
transitionFull = CanonicalTransitionEFT[loopResult];
If[MemberQ[{$Failed, $Aborted}, full] ||
   MemberQ[{$Failed, $Aborted}, transitionFull],
  Print["ERROR: fermion one-loop EFT canonicalisation failed."]; Exit[18]
];
loopCorrection = Expand[full - tree];

(* Export native results and the exact physical-basis operator inventory. *)
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_tree.wxf"}], tree, "WXF"];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_loop.wxf"}],
  loopCorrection, "WXF"];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_transition_tree.wxf"}],
  transitionTree, "WXF"];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_transition_full.wxf"}],
  transitionFull, "WXF"];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_tree_inputform.txt"}],
  ToString[tree, InputForm], "Text"];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_loop_inputform.txt"}],
  ToString[loopCorrection, InputForm], "Text"];

expanded = Expand[tree];
allTerms = If[Head[expanded] === Plus, List @@ expanded, {expanded}];

(* A field written as Field[...]^n or Bar[Field[...]]^n counts as n
   scalar legs.  StringCount[text, "Field[..."] counts only the base once,
   so it silently excludes many holomorphic D(-2) quartics.  Count powers
   without evaluating or rewriting Matchete's private-context Field objects. *)
ClearAll[T3D2MatchingSquareEnd, T3D2ScalarFactorDegree];
T3D2MatchingSquareEnd[text_String, first_Integer] := Module[
  {depth = 0, p, char},
  For[p = first, p <= StringLength[text], p++,
    char = StringTake[text, {p}];
    If[char === "[", depth++];
    If[char === "]",
      depth--;
      If[depth === 0, Return[p]]
    ];
  ];
  $Failed
];
T3D2ScalarFactorDegree[text_String] := Module[
  {starts, total = 0, at, fragment, close, bar, tail,
   powers, degree, expected = {"H", "NewScalar1", "T3S2R", "T3S2I"}},
  starts = StringPosition[text, "Field["];
  Do[
    at = pos[[1]];
    fragment = StringDrop[text, at - 1];
    If[!AnyTrue[expected,
       StringStartsQ[fragment, "Field[" <> # <> ", Scalar"] &],
       Continue[]
    ];
    close = T3D2MatchingSquareEnd[text, at + 5];
    If[close === $Failed, Return[$Failed]];
    bar = at >= 5 &&
      StringTake[text, {at - 4, at - 1}] === "Bar[" &&
      close < StringLength[text] &&
      StringTake[text, {close + 1}] === "]";
    tail = StringDrop[text, close + If[bar, 1, 0]];
    powers = StringCases[tail, RegularExpression["^\\^[0-9]+"]];
    degree = If[powers === {}, 1, ToExpression[StringDrop[First[powers], 1]]];
    If[!IntegerQ[degree] || degree < 1 || degree > 8,
      Return[$Failed]
    ];
    total += degree,
    {pos, starts}
  ];
  total
];

wilsonTerms = Select[allTerms, Function[t,
  Module[{s = ToString[t, InputForm]},
    (* Existing LLSS export does not include operators with Higgs legs. *)
    StringContainsQ[s, "GammaCC"] &&
      T3D2ScalarFactorDegree[s] === 2 &&
      !StringContainsQ[s, "Field[H, Scalar"]
  ]
]];
treeText = ToString[tree, InputForm];
fermionAbsent = !StringContainsQ[treeText, "Field[NewFermion"];
s1Present = StringContainsQ[treeText, "Field[NewScalar1"];
rPresent = StringContainsQ[treeText, "Field[T3S2R"];
iPresent = StringContainsQ[treeText, "Field[T3S2I"];
oldS2Absent = !StringContainsQ[treeText, "Field[NewScalar2"];
qInEft = AllTrue[quarticSymbols, StringContainsQ[treeText, #] &];
yConjInEft = StringContainsQ[treeText, "y2Conj"];
If[!fermionAbsent || !s1Present || !rPresent || !iPresent ||
   !oldS2Absent || !qInEft || !yConjInEft || Length[wilsonTerms] == 0,
  Print["ERROR: real-basis EFT1 operator-preservation check failed: ",
    {fermionAbsent,s1Present,rPresent,iPresent,oldS2Absent,qInEft,
     yConjInEft,Length[wilsonTerms]}]; Exit[19]
];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_wilson_inventory.json"}], <|
  "Format" -> "D_m2_realbasis_wilson_inventory_not_tensor_adapter_input",
  "Status" -> "Success",
  "TreeWilsonTermCount" -> Length[wilsonTerms],
  "TreeWilsonTermsInputForm" -> (ToString[#, InputForm] & /@ wilsonTerms),
  "PhysicalScalarNames" -> {"NewScalar1", "T3S2R", "T3S2I"},
  "StandardComplexScalarTensorAdapterCompatible" -> False
|>, "RawJSON"];
Export[FileNameJoin[{outputDir, "first_threshold_status.json"}], <|
  "Status" -> "Success", "Model" -> "D_-2",
  "ThresholdPlan" -> {{"F"}}, "IntegratedFields" -> {"F"},
  "ActiveFields" -> {"S1", "S2R", "S2I"},
  "FermionAbsentFromEFT1Tree" -> fermionAbsent,
  "Scalar1PresentInEFT1Tree" -> s1Present,
  "RealScalarRPresentInEFT1Tree" -> rPresent,
  "RealScalarIPresentInEFT1Tree" -> iPresent,
  "OriginalComplexS2AbsentFromEFT1Tree" -> oldS2Absent,
  "GeneralExtraQuarticsRetained" -> qInEft,
  "ExtraYukawaRetainedInEFT1" -> yConjInEft,
  "TreeWilsonTermCount" -> Length[wilsonTerms],
  "ScalarMassBasisDiagonalized" -> True,
  "PhysicalMassRelationsImposed" -> False,
  "ScalarThresholdPerformed" -> False,
  "IntermediateWilsonRunningPerformed" -> False,
  "StandardComplexScalarTensorAdapterCompatible" -> False
|>, "RawJSON"];

(* -------------------------------------------------------------------- *)
(* Export exact D(-2) real-basis EFT1 tensor inputs.                     *)
(*                                                                         *)
(* This deliberately does not invoke the original complex-S2 exporter.     *)
(* CG tensors are read from the SAME live kernel as fermion matching, so    *)
(* that tree-level effective SU(2) contractions are exported exactly.      *)
(* -------------------------------------------------------------------- *)
(* Matchete can place CG heads in private contexts after matching.  In
   particular a literal Cases[..., CG[...], Infinity] can miss T3MixCG even
   though the InputForm terms contain it.  Harvest the exact serialized CG
   names, as the Python tensor adapter does, and resolve those names against
   the SAME live registry.  Do not infer or substitute CG components. *)
ClearAll[T3D2CGNames, T3D2CGRegistry];
T3D2CGNames[terms_List] := DeleteDuplicates @ Flatten[
  Map[
    Function[term,
      StringCases[
        ToString[term, InputForm],
        RegularExpression["CG\\[\\s*(?:Bar\\[\\s*)?([A-Za-z$][A-Za-z0-9$]*)"] -> "$1"
      ]
    ],
    terms
  ]
];

T3D2CGRegistry[terms_List] := Module[
  {names, items, reps, tensor, name, nameText, repText, tensorText},
  names = T3D2CGNames[terms];
  items = Table[
    nameText = names[[k]];
    (* Restricted ASCII symbol grammar above prevents arbitrary WL input.
       Resolving in this kernel preserves the existing CG registry. *)
    name = Quiet @ Check[ToExpression[nameText, InputForm], $Failed];
    If[name === $Failed || Head[name] =!= Symbol,
      Print["ERROR: CG name cannot be resolved: ", nameText];
      Return[$Failed]
    ];
    reps = Quiet @ Check[
      Matchete`PackageScope`$CGproperties[name, Indices], $Failed];
    tensor = Quiet @ Check[
      Matchete`CGManipulations`PackagePrivate`$CGtensors[name], $Failed];
    repText = ToString[reps, InputForm];
    tensorText = ToString[tensor, InputForm];
    If[MemberQ[{reps, tensor}, $Failed] ||
       MissingQ[reps] || MissingQ[tensor] ||
       !StringStartsQ[repText, "{"] ||
       !StringStartsQ[tensorText, "SparseArray["],
      Print["ERROR: no usable registered CG for ", nameText,
        "; representations: ", StringTake[repText, UpTo[120]],
        "; tensor: ", StringTake[tensorText, UpTo[120]]];
      Return[$Failed]
    ];
    <|"Name" -> nameText,
      "RepsInputForm" -> repText,
      "TensorInputForm" -> tensorText|>,
    {k, Length[names]}
  ];
  If[!ListQ[items] || Length[items] =!= Length[names],
     Return[$Failed]];
  items
];

realWilsonRecords = MapIndexed[Function[{t, pos},
  Module[{s = ToString[t, InputForm]},
    <|"Index" -> First[pos],
      "Chirality" -> Which[
        StringContainsQ[s, "Proj[-1]"], "PL",
        StringContainsQ[s, "Proj[1]"], "PR",
        True, "Unknown"],
      "TermInputForm" -> s|>
  ]], wilsonTerms];

realQuarticTerms = Select[allTerms, Function[t,
  Module[{s = ToString[t, InputForm]},
    T3D2ScalarFactorDegree[s] === 4 &&
    !StringContainsQ[s, ", Fermion,"] &&
    !StringContainsQ[s, "FieldStrength["] &&
    !StringContainsQ[s, "GammaM["] &&
    !StringContainsQ[s, "CovariantD["]
  ]
]];
realQuarticRecords = MapIndexed[Function[{t, pos},
  <|"Index" -> First[pos], "TermInputForm" -> ToString[t, InputForm]|>
], realQuarticTerms];

realWilsonCGNames = T3D2CGNames[wilsonTerms];
realQuarticCGNames = T3D2CGNames[realQuarticTerms];
Print["[real EFT1 CG] Wilson references: ", realWilsonCGNames];
Print["[real EFT1 CG] Quartic references: ", realQuarticCGNames];
realWilsonCGRegistry = T3D2CGRegistry[wilsonTerms];
realQuarticCGRegistry = T3D2CGRegistry[realQuarticTerms];
realCGExportedWilson = If[ListQ[realWilsonCGRegistry],
  Lookup[realWilsonCGRegistry, "Name", {}], {}];
realCGExportedQuartic = If[ListQ[realQuarticCGRegistry],
  Lookup[realQuarticCGRegistry, "Name", {}], {}];
realCGMissingWilson = Complement[realWilsonCGNames, realCGExportedWilson];
realCGMissingQuartic = Complement[realQuarticCGNames, realCGExportedQuartic];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_cg_registry_audit.json"}],
  <|
    "Status" -> If[realWilsonCGRegistry =!= $Failed &&
      realQuarticCGRegistry =!= $Failed &&
      realCGMissingWilson === {} && realCGMissingQuartic === {},
      "Success", "Failed"],
    "ReferencedWilsonCGNames" -> realWilsonCGNames,
    "ExportedWilsonCGNames" -> realCGExportedWilson,
    "MissingWilsonCGNames" -> realCGMissingWilson,
    "ReferencedQuarticCGNames" -> realQuarticCGNames,
    "ExportedQuarticCGNames" -> realCGExportedQuartic,
    "MissingQuarticCGNames" -> realCGMissingQuartic
  |>, "RawJSON"];
If[realWilsonCGRegistry === $Failed || realQuarticCGRegistry === $Failed ||
   realCGMissingWilson =!= {} || realCGMissingQuartic =!= {},
  Print["ERROR: real-basis CG export incomplete; Wilson missing: ",
    realCGMissingWilson, "; quartic missing: ", realCGMissingQuartic];
  Print["See data/eft1_after_F_realbasis_cg_registry_audit.json"];
  Exit[20]
];
realQuarticTexts = Lookup[realQuarticRecords, "TermInputForm", {}];
(* Keep a machine-readable inventory even when selection fails.  Every
   original extra coupling must be visible in the SELECTED quartic terms. *)
missingQuartics = Select[quarticSymbols,
  Function[q, !AnyTrue[realQuarticTexts, StringContainsQ[#, q] &]]
];
seedAudit = <|
  "Status" -> If[Length[realWilsonRecords] === Length[wilsonTerms] &&
    Length[realQuarticRecords] > 0 && missingQuartics === {},
    "Success", "Failed"],
  "TreeWilsonTerms" -> Length[wilsonTerms],
  "WilsonCGNamesReferenced" -> realWilsonCGNames,
  "QuarticCGNamesReferenced" -> realQuarticCGNames,
  "CGRegistryComplete" ->
    (realCGMissingWilson === {} && realCGMissingQuartic === {}),
  "SelectedQuarticTermCount" -> Length[realQuarticRecords],
  "ExtraQuarticsMissingFromSelectedTerms" -> missingQuartics,
  "GeneralQuarticsPresentInFullTree" ->
    Select[quarticSymbols, StringContainsQ[treeText, #] &],
  "SelectedScalarQuarticDegreeCounts" ->
    (T3D2ScalarFactorDegree /@ realQuarticTexts),
  "SelectedQuarticTermPreviews" ->
    (StringTake[#, UpTo[200]] & /@ Take[realQuarticTexts,
       UpTo[6]])
|>;
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_tensor_seed_audit.json"}],
  seedAudit, "RawJSON"];
If[seedAudit["Status"] =!= "Success",
  Print["ERROR: real-basis tensor seed incomplete: missing quartics=",
    missingQuartics, "; selected quartic terms=", Length[realQuarticRecords]];
  Print["See data/eft1_after_F_realbasis_tensor_seed_audit.json"];
  Exit[21]
];

Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_wilson_tensor_seed.json"}],
  <|"Status" -> "Success", "Model" -> "D_-2",
    "PhysicalScalarNames" -> {"NewScalar1", "T3S2R", "T3S2I"},
    "TreeWilsonTermCount" -> Length[realWilsonRecords],
    "TreeWilsonTerms" -> realWilsonRecords,
    "CGRegistry" -> realWilsonCGRegistry|>, "RawJSON"];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_quartic_tensor_seed.json"}],
  <|"Status" -> "Success", "Model" -> "D_-2",
    "PhysicalScalarNames" -> {"H", "NewScalar1", "T3S2R", "T3S2I"},
    "ScalarQuarticTermCount" -> Length[realQuarticRecords],
    "ScalarQuarticTerms" -> realQuarticRecords,
    "CGRegistry" -> realQuarticCGRegistry|>, "RawJSON"];
Print["[real EFT1 tensor seeds] ", Length[realWilsonRecords],
  " tree LLSS terms, ", Length[realQuarticRecords],
  " scalar quartic terms; CG registries ",
  Length[realWilsonCGRegistry], "/", Length[realQuarticCGRegistry]];

Print["SUCCESS: general D(-2) first threshold in real-S2 basis."];
Print["Real-scalar EFT1 Wilson RGE and scalar threshold remain separate tasks."];
Exit[0];
(* END_BODY_fermion-real-singlet *)
];
