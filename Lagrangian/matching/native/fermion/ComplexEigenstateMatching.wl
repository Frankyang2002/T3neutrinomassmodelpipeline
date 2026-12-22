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
