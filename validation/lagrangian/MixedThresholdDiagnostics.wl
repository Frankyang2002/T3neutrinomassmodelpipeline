(* Diagnostic-only mixed-complex continuations; invoked in the initialized
   Thresholds.wl kernel. Never used for production joint scalar matching. *)
(* BEGIN_T3ME_DIAGNOSTIC_BODY *)
(* Workstream C: full, unmodified symbolic residual and coupling partition.
   This is a representation comparison, NOT tensor identity proof, EFT loop
   subtraction, renormalization or a physical C5 certificate.  Export the
   original and the constructed candidate in full, so no terms are inferred
   from bounded diagnostic prefixes.  The names of the coupling groups are
   taken from native ASTs, not from text search and never silently dropped. *)
ClearAll[T3BCExportFullEFT1Residual];
T3BCExportFullEFT1Residual[saved_, composite_, residual_, dest_String] := Module[
  {prefix, raw, termList, groups, category, part,
   groupRecords={}, sumGroups, files=<||>, file, key, ix=0,
   termsWithGamma, write, result},
  prefix=FileNameJoin[{DirectoryName[dest],FileBaseName[dest]}];
  raw=Expand[residual];
  termList=If[raw===0,{},If[Head[raw]===Plus,List@@raw,{raw}]];
  termsWithGamma=Count[termList,t_ /; !FreeQ[t,GammaCC]];
  If[termsWithGamma=!=0,
    Print["Full EFT1 residual unexpectedly contains GammaCC terms."];
    Return[$Failed]];
  write[label_String,expr_] := Module[{path},
    path=prefix<>"_"<>label<>".inputform.txt";
    If[Quiet@Check[Export[path,ToString[InputForm[expr]],"Text"],$Failed]===$Failed,
      Return[$Failed]];
    FileNameTake[path]];
  files["saved_eomeft"] = write["saved_eomeft_full",saved];
  files["reconstructed_candidate"] = write["reconstructed_candidate_full",composite];
  files["symbolic_residual"] = write["full_symbolic_residual",raw];
  If[MemberQ[Values[files],$Failed],Return[$Failed]];
  category[t_] := Module[{all,labels,fields,fieldCounts,fieldKey,couplingKey},
    all=DeleteDuplicates@Cases[t,
      HoldPattern[Coupling[s_Symbol, ___]] :> SymbolName[s],{0,Infinity}];
    labels=Sort@Select[all,StringStartsQ[#,"lambda"]&];
    couplingKey=Which[Length[labels]===0,"NO_QUARTIC_COUPLING",
      Length[labels]===1,First[labels],True,"MULTIPLE_QUARTIC_COUPLINGS"];
    fields=Cases[t,HoldPattern[Field[s_Symbol,Scalar,___]] :>
      SymbolName[s],{0,Infinity}];
    fieldCounts=Counts[fields];
    fieldKey=If[fieldCounts===<||>,"NO_SCALARS",StringRiffle[
      (#+ToString[fieldCounts[#]]& /@ Sort@Keys[fieldCounts]),"_"]];
    couplingKey<>"__"<>fieldKey];
  groups=GroupBy[termList,category];
  sumGroups=If[groups===<||>,0,Total[Total /@ Values[groups]]];
  If[!TrueQ[Expand[sumGroups-raw]===0],
    Print["Full residual coupling partition does not reconstitute source."];
    Return[$Failed]];
  Do[
    ix++;
    part=Total[groups[key]];
    file=write["residual_group_"<>IntegerString[ix,10,2],part];
    If[file===$Failed,Return[$Failed]];
    AppendTo[groupRecords,<|
      "structural_sector"->key,"additive_terms"->Length[groups[key]],
      "file"->file,
      "native_CG_labels"->Sort@DeleteDuplicates@Cases[part,
        HoldPattern[CG[s_Symbol,___]]:>SymbolName[s],{0,Infinity}],
      "field_H"->StringContainsQ[ToString[InputForm[part]],"Field[H, Scalar"],
      "field_X"->StringContainsQ[ToString[InputForm[part]],"Field[NewScalarX"],
      "field_Y"->StringContainsQ[ToString[InputForm[part]],"Field[NewScalarY"]|>],
    {key,Sort@Keys[groups]}];
  If[Total[Lookup[groupRecords,"additive_terms",{}]] =!= Length[termList],
    Return[$Failed]];
  result=<|
    "format"->"t3-bc-complete-eft1-reconstruction-residual-v1",
    "status"->"CompleteSymbolicResidualExportedEquivalenceUnproven",
    "model"->modelName,
    "original_vs_independent_candidate"->"saved_minus_reconstruction",
    "matching_scope"->"FullEFT",
    "contains_majorana_residual"->False,
    "residual_zero_in_matchete_expression_algebra"->TrueQ[raw===0],
    "residual_additive_terms"->Length[termList],
    "coupling_group_partition_conserved"->True,
    "coupling_groups"->groupRecords,
    "files"->files,
    "CG_and_index_tensor_equivalence_proven"->False,
    "physical_matching_certified"->False,
    "renormalized_finite_C5_computed"->False|>;
  If[Quiet@Check[Export[prefix<>"_full_residual_manifest.json",
                        result,"RawJSON"],$Failed]===$Failed,Return[$Failed]];
  result
];

(* Exactly compare the two registered S2-cross CG tensors with the component
   constraints derived independently by T3BCSU2ComponentEquivalence.py.
   All tensor entries are the SOURCE arrays passed to DefineCG above.
   The slots are (i,j,k,l) exactly as in native CrossCGInv1/2.
   No Matchete matching is executed in this diagnostic. *)
ClearAll[T3BCNativeCrossTensorCheck];
T3BCNativeCrossTensorCheck[tensors_,dest_String]:=Module[
  {a,b,t1,t2,a1,b1,a2,b2,span1,span2,required1,required2,
   nonzero1,nonzero2,dir,stem,report},
  If[Dimensions[tensors]=!={2,2,2,2,2},Return[$Failed]];
  t1=tensors[[1]];t2=tensors[[2]];
  a=Table[KroneckerDelta[i,j] KroneckerDelta[k,l],
    {i,2},{j,2},{k,2},{l,2}];
  b=Table[KroneckerDelta[i,k] KroneckerDelta[j,l],
    {i,2},{j,2},{k,2},{l,2}];
  a1=FullSimplify[t1[[1,1,2,2]]];
  b1=FullSimplify[t1[[1,1,1,1]]-a1];
  a2=FullSimplify[t2[[1,1,2,2]]];
  b2=FullSimplify[t2[[1,1,1,1]]-a2];
  span1=TrueQ[FullSimplify[t1==a1 a+b1 b]];
  span2=TrueQ[FullSimplify[t2==a2 a+b2 b]];
  required1=span1 && TrueQ[FullSimplify[a1==1]] &&
    TrueQ[FullSimplify[b1==-1]];
  required2=span2 && TrueQ[FullSimplify[a2==b2]];
  nonzero1=!TrueQ[FullSimplify[t1==ConstantArray[0,{2,2,2,2}]]];
  nonzero2=!TrueQ[FullSimplify[t2==ConstantArray[0,{2,2,2,2}]]];
  dir=DirectoryName[dest];stem=FileBaseName[dest];
  Export[FileNameJoin[{dir,stem<>"_native_cross_cg_arrays.inputform.txt"}],
     ToString[InputForm[tensors]],"Text"];
  report=<|
    "format"->"t3-bc-native-cross-cg-exact-component-check-v1",
    "model"->modelName,
    "source"->"Exact arrays passed to DefineCG for native S2 cross quartics",
    "component_order"->"CG[i,j,k,l]",
    "basis_A"->"KroneckerDelta[i,j] KroneckerDelta[k,l]",
    "basis_B"->"KroneckerDelta[i,k] KroneckerDelta[j,l]",
    "CrossInv1_coeff_A_inputform"->ToString[InputForm[a1]],
    "CrossInv1_coeff_B_inputform"->ToString[InputForm[b1]],
    "CrossInv2_coeff_A_inputform"->ToString[InputForm[a2]],
    "CrossInv2_coeff_B_inputform"->ToString[InputForm[b2]],
    "CrossInv1_in_singlet_span"->span1,
    "CrossInv2_in_singlet_span"->span2,
    "CrossInv1_exact_required_A_minus_B"->required1,
    "CrossInv2_required_equal_A_B_coefficients"->required2,
    "CrossInv1_nonzero"->nonzero1,
    "CrossInv2_nonzero"->nonzero2,
    "native_cross_conditions_met"->(required1 && required2 && nonzero1 && nonzero2),
    "physical_matching_certified"->False,
    "renormalized_finite_C5_computed"->False|>;
  If[Quiet@Check[Export[FileNameJoin[{dir,stem<>
     "_native_cross_cg_check.json"}],report,"RawJSON"],$Failed]===$Failed,
    Return[$Failed]];
  Print["T3ME_NATIVE_CG_CHECK: model=",modelName,
    "; CrossInv1=A-B: ",required1,
    "; CrossInv2 in span(A+B): ",required2,
    "; nonzero: ",{nonzero1,nonzero2}];
  report
];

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
  If[TrueQ[$T3BCFullResidualOnly],
    $T3BCFullResidualReport=T3BCExportFullEFT1Residual[
      saved,composite,residual,outPath];
    If[!AssociationQ[$T3BCFullResidualReport],
      T3MEFail["FullEFT1ResidualExportFailed"]];
    T3MECheckpoint["full-EFT1-symbolic-residual-exported"]];
 exact=TrueQ[residual===0];
 If[!exact,
   relabeled=CheckAbort[RelabelIndices[residual],$Aborted];
   exact=(relabeled=!= $Aborted &&
     (TrueQ[relabeled===0] ||
       TrueQ[TimeConstrained[Simplify[relabeled==0],15,False]]))];
 (* This is an INDEPENDENT CheckLagrangian test, even when the saved
    EOMEFT and reassembled source differ. It does not certify equality. *)
 attempted=True;
 fullCheck=CheckAbort[
   Quiet[CheckLagrangian[composite],{CheckLagrangian::Hermiticity}],$Aborted];
 detail=CheckAbort[
   Quiet[CheckLagrangian[composite,DetailedOutput->True],
     {CheckLagrangian::Hermiticity}],$Aborted];
 clean=TrueQ[fullCheck] && AssociationQ[detail] &&
   And@@(TrueQ[Lookup[detail,#,False]]& /@
     {"Hermiticity","CanonicallyNormalized","HeavyMassBasis",
      "GaugeInvariant","AllObjectsDefined"});
 report=<|
   "status"->If[clean && exact,"VerifiedEquivalentReconstructionAccepted",
     If[clean,"IndependentCanonicalReassemblyValidatedEOMEquivalenceUnproved",
       If[exact,"EquivalentReconstructionFailedMatcheteChecks",
         "IndependentCanonicalReassemblyFailedMatcheteChecks"]]],
   "matched_majorana_term_count"->Length[majorana],
   "renormalizable_tree_term_count"->Length[rest],
   "algebraic_equality_proven"->exact,
   "independent_matchete_check_attempted"->attempted,
   "independent_matchete_check_passed"->clean,
   "original_saved_EOMEFT_algebraically_equivalent"->exact,
   "independent_canonical_source_verified_only"->(clean && !exact),
   "independent_hermiticity"->If[AssociationQ[detail],
     Lookup[detail,"Hermiticity","Unavailable"],"Unavailable"],
   "residual_nonzero_inputform_prefix"->If[exact,"",
     StringTake[ToString[InputForm[residual]],UpTo[600]]],
   "physical_sequential_C5_computed"->False,
   "accepted"->(clean && exact)|>;
 If[clean,AssociateTo[report,"candidate"->composite]];
 T3MECheckpoint["scalar-threshold-verified-renormalizable-reconstruction-returned"];
 report
];


(* Standalone X-only diagnostic performed after successful native Y-only matching.
   NO running couplings, NO inherited Y-loop in the X source.  The full raw Y
   one-loop expression is separately preserved.  An EOMEFT failure is fatal
   for this X diagnostic: never substitute MatchedEFT without explicit proof. *)
ClearAll[T3BCXFollowupCheck, T3BCXFollowup];
$T3BCXRunMatch=(Environment["T3_BC_X_FOLLOWUP_MATCH"]==="1");
T3BCXFollowupCheck[lag_] := Module[{ordinary, detail},
 ordinary=CheckAbort[Quiet[CheckLagrangian[lag],
     {CheckLagrangian::Hermiticity}],$Aborted];
 detail=CheckAbort[Quiet[CheckLagrangian[lag,DetailedOutput->True],
     {CheckLagrangian::Hermiticity}],$Aborted];
 <|"ordinary_check"->TrueQ[ordinary],
   "hermiticity"->If[AssociationQ[detail],
      TrueQ[Lookup[detail,"Hermiticity",False]],False],
   "canonical"->If[AssociationQ[detail],
      TrueQ[Lookup[detail,"CanonicallyNormalized",False]],False],
   "heavy_mass_basis"->If[AssociationQ[detail],
      TrueQ[Lookup[detail,"HeavyMassBasis",False]],False],
   "gauge_invariant"->If[AssociationQ[detail],
      TrueQ[Lookup[detail,"GaugeInvariant",False]],False],
   "all_objects_defined"->If[AssociationQ[detail],
      TrueQ[Lookup[detail,"AllObjectsDefined",False]],False]|>
];
T3BCXFollowup[yTree_Association,yLoop_Association,dest_String]:= Module[
 {stem,base,dir,rawTree,rawLoop,treeText,loopText,diagnostic,
  freeLight,freeHeavy,freeDelta,freeDeltaZero,removed,defined,rebased,check,
  directHeavyCheck,directHeavyOK,rebasedOK,rebaseAudit,matchingInput,matchingInputLabel,
  xTree,xLoop,loopDifference,loopTextX,fullTextX,candidates,terms,
  xReport,output,sourceCheck,xFullCheck,matchedText,readOnlyTree,
  success,valid,matchReport,loopSectors,report},
 dir=DirectoryName[dest];base=FileBaseName[dest];
 stem=FileNameJoin[{dir,base<>"_x_followup"}];
 report=<|"format"->"t3-bc-native-x-only-followup-v1",
   "status"->"XFollowupNotStarted", "model"->modelName,
   "y_only_native_matchete_completed"->True,
   "source_is_y_tree_EOMEFT"->True,
   "y_loop_inherited_in_x_matching"->False,
   "running_threshold_couplings_applied"->False,
   "saved_fermion_EOMEFT_equivalence_certified"->False,
   "physical_matching_certified"->False,
   "two_threshold_physical_prediction"->False|>;
 T3MECheckpoint["x-followup-input-export-started"];
 If[!KeyExistsQ[yTree,"EOMEFT"]||!KeyExistsQ[yLoop,"EOMEFT"],
   AssociateTo[report,"status"->"XFollowupMissingYOnlyEOMEFT"];
   Export[stem<>".json",report,"RawJSON"];Return[report]];
 rawTree=yTree["EOMEFT"];rawLoop=yLoop["EOMEFT"];
 treeText=ToString[InputForm[rawTree]];
 loopText=ToString[InputForm[rawLoop]];
 Export[stem<>"_y_tree_eomeft.inputform.txt",treeText,"Text"];
 Export[stem<>"_y_full_eomeft.inputform.txt",loopText,"Text"];
 If[!StringContainsQ[treeText,"Field[NewScalarX"] ||
    StringContainsQ[treeText,"Field[NewScalarY"] ||
    StringContainsQ[treeText,"Field[NewFermion"],
   AssociateTo[report,"status"->"XFollowupYTreeEOMFieldInventoryInvalid"];
   Export[stem<>".json",report,"RawJSON"];Return[report]];
 T3MECheckpoint["x-followup-light-EFT2-check-started"];
 sourceCheck=T3BCXFollowupCheck[rawTree];
 AssociateTo[report,"light_x_eft2_detailed_check"->sourceCheck];
 (* The stage-after-EOM / stage-after-coupling-replacement comparison is
    diagnostic only. Never change the canonical EOMEFT continuation source. *)
 If[KeyExistsQ[yTree,"MatchedEFT"],
   AssociateTo[report,"light_x_matched_eft_comparator_check"->
     T3BCXFollowupCheck[yTree["MatchedEFT"]]]];
 If[!And@@(TrueQ/@Values[sourceCheck]),
   AssociateTo[report,"status"->"XFollowupYTreeEOMCheckFailed"];
   Export[stem<>".json",report,"RawJSON"];Return[report]];
 T3MECheckpoint["x-followup-X-free-lagrangian-rebase-started"];
 freeLight=CheckAbort[FreeLag[NewScalarX]//RelabelIndices,$Aborted];
 If[MemberQ[{$Failed,$Aborted},freeLight],
   AssociateTo[report,"status"->"XFollowupLightFreeLagFailed"];
   Export[stem<>".json",report,"RawJSON"];Return[report]];
 removed=Quiet@Check[RemoveField[NewScalarX];True,$Failed];
 defined=If[removed===True,Quiet@Check[
   DefineField[NewScalarX,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Heavy,MSX}];True,$Failed],$Failed];
 If[defined=!=True,
   AssociateTo[report,"status"->"XFollowupHeavyXRegistrationFailed"];
   Export[stem<>".json",report,"RawJSON"];Return[report]];
 freeHeavy=CheckAbort[FreeLag[NewScalarX]//RelabelIndices,$Aborted];
 If[MemberQ[{$Failed,$Aborted},freeHeavy],
   report=Join[report,<|"status"->"XFollowupHeavyFreeLagFailed"|>];
   Export[stem<>".json",report,"RawJSON"];Return[report]];
 (* Distinguish an actual heavy-registry failure from a bad free-lagrangian
    subtraction. No approximation and no MatchedEFT fallback are allowed.
    A different free Lagrangian makes the unchanged source INELIGIBLE for
    the X match, even if it passes CheckLagrangian under the heavy registry. *)
 freeDelta=CheckAbort[Expand[freeHeavy-freeLight]//RelabelIndices,$Aborted];
 freeDeltaZero=TrueQ[freeDelta===0];
 T3MECheckpoint["x-followup-direct-heavy-registry-check-started"];
 directHeavyCheck=T3BCXFollowupCheck[rawTree];
 directHeavyOK=And@@(TrueQ/@Values[directHeavyCheck]);
 rebased=CheckAbort[Expand[rawTree-freeLight+freeHeavy]//RelabelIndices,$Aborted];
 If[MemberQ[{$Failed,$Aborted},rebased] ||
    FreeQ[rebased,NewScalarX] || !FreeQ[rebased,NewScalarY],
   report=Join[report,<|"status"->"XFollowupRebasedFieldInventoryInvalid",
     "direct_x_heavy_eft2_detailed_check"->directHeavyCheck,
     "free_lagrangians_algebraically_identical"->freeDeltaZero|>];
   Export[stem<>".json",report,"RawJSON"];Return[report]];
 Export[stem<>"_x_heavy_rebased_eft2.inputform.txt",ToString[InputForm[rebased]],"Text"];
 T3MECheckpoint["x-followup-rebased-check-started"];
 check=T3BCXFollowupCheck[rebased];
 rebasedOK=And@@(TrueQ/@Values[check]);
 (* Export a separate flat audit even if a subsequent X matching stage fails.
    The six individual Matchete flags are never hidden behind a nested
    optional report property. *)
 rebaseAudit=<|
   "status"->"XHeavyRegistryVersusRebaseComparisonCompleted",
   "model"->modelName,
   "source_light_checks"->sourceCheck,
   "direct_heavy_checks"->directHeavyCheck,
   "rebased_heavy_checks"->check,
   "source_light_check_passed"->And@@(TrueQ/@Values[sourceCheck]),
   "direct_heavy_check_passed"->directHeavyOK,
   "rebased_heavy_check_passed"->rebasedOK,
   "free_lagrangians_algebraically_identical"->freeDeltaZero,
   "free_light_and_heavy_structurally_identical"->TrueQ[freeLight===freeHeavy],
   "free_difference_inputform_prefix"->If[freeDelta===$Aborted,"ABORTED",
     StringTake[ToString[InputForm[freeDelta]],UpTo[1200]]],
   "rebase_minus_source_inputform_prefix"->StringTake[
     ToString[InputForm[Expand[rebased-rawTree]]],UpTo[1200]],
   "matched_eft_fallback_used"->False,
   "full_sequential_matching_certified"->False|>;
 If[Quiet@Check[Export[stem<>"_rebase_crosschecks.json",rebaseAudit,"RawJSON"],$Failed]===$Failed,
   report=Join[report,<|"status"->"XFollowupDiagnosticExportFailed"|>];
   Export[stem<>".json",report,"RawJSON"];Return[report]];
 report=Join[report,<|
   "rebased_x_heavy_eft2_detailed_check"->check,
   "direct_x_heavy_eft2_detailed_check"->directHeavyCheck,
   "exact_rebase_power_counting_performed"->True,
   "source_check_passed"->And@@(TrueQ/@Values[sourceCheck]),
   "direct_heavy_check_passed"->directHeavyOK,
   "rebased_check_passed"->rebasedOK,
   "free_lagrangians_algebraically_identical"->freeDeltaZero,
   "rebase_crosschecks_file"->FileNameTake[stem<>"_rebase_crosschecks.json"]|>];
 (* Matchete is allowed to match only a source with a verified heavy-field
    registry AND a justified free Lagrangian. Rebase is preferred; the
    unchanged exact EOMEFT is eligible only if freeLight==freeHeavy proven. *)
 matchingInput=rebased;
 matchingInputLabel="heavy_free_rebased_y_tree_eomeft";
 If[!rebasedOK,
   If[directHeavyOK && freeDeltaZero,
     matchingInput=rawTree;
     matchingInputLabel="unchanged_y_tree_eomeft_proven_equal_free_lagrangians",
     report=Join[report,<|"status"->"XFollowupRebasedEFT2CheckFailed"|>];
     Export[stem<>".json",report,"RawJSON"];
     Print["X followup rebase FAIL: direct heavy check=",directHeavyOK,
       "; rebase check=",rebasedOK,"; exact free difference zero=",freeDeltaZero,
       "; detailed evidence: ",stem<>"_rebase_crosschecks.json"];
     Return[report]]];
 report=Join[report,<|"matching_input_selection"->matchingInputLabel,
   "selected_x_input_full_matchete_check_passed"->True,
   "x_heavy_check_satisfied"->True|>];
 If[!TrueQ[$T3BCXRunMatch],
   report=Join[report,<|"status"->"XFollowupEFT2XHeavyCheckPassedOnly"|>];
   Export[stem<>".json",report,"RawJSON"];Return[report]];
 report=Join[report,<|"status"->"XFollowupTreeMatchingInProgress",
   "x_matching_source_validation_passed"->True|>];
 Export[stem<>".json",report,"RawJSON"];
 T3MECheckpoint["x-followup-tree-matching-started"];
 xTree=CheckAbort[RunT3Matching[matchingInput,5,0],$Aborted];
 T3MECheckpoint["x-followup-tree-matching-returned"];

 If[!AssociationQ[xTree]||Lookup[xTree,"Status",""]=!="Success"||
   !KeyExistsQ[xTree,"MatchedEFT"],
   report=Join[report,<|"status"->"XFollowupTreeMatchingFailed",
     "matchete_tree_stage_status"->If[AssociationQ[xTree],
       Lookup[xTree,"Status","NoStatus"],ToString[Head[xTree],InputForm]]|>];
   Export[stem<>".json",report,"RawJSON"];Return[report]];
 report=Join[report,<|"status"->"XFollowupOneLoopMatchingInProgress",
   "x_tree_matching_completed"->True|>];
 Export[stem<>".json",report,"RawJSON"];
 T3MECheckpoint["x-followup-one-loop-matching-started"];
 xLoop=CheckAbort[RunT3Matching[matchingInput,5,1],$Aborted];
 T3MECheckpoint["x-followup-one-loop-matching-returned"];

 If[!AssociationQ[xLoop]||Lookup[xLoop,"Status",""]=!="Success"||
   !KeyExistsQ[xLoop,"MatchedEFT"],
   report=Join[report,<|"status"->"XFollowupOneLoopMatchingFailed",
     "matchete_one_loop_stage_status"->If[AssociationQ[xLoop],
       Lookup[xLoop,"Status","NoStatus"],ToString[Head[xLoop],InputForm]]|>];
   Export[stem<>".json",report,"RawJSON"];Return[report]];
 T3MECheckpoint["x-followup-operator-export-started"];
 matchedText=ToString[InputForm[xTree["MatchedEFT"]]];
 fullTextX=ToString[InputForm[xLoop["MatchedEFT"]]];
 loopDifference=Expand[xLoop["MatchedEFT"]-xTree["MatchedEFT"]];
 loopTextX=ToString[InputForm[loopDifference]];
 Export[stem<>"_x_tree_sm.inputform.txt",matchedText,"Text"];
 Export[stem<>"_x_full_sm.inputform.txt",fullTextX,"Text"];
 Export[stem<>"_x_loop_difference.inputform.txt",loopTextX,"Text"];
 If[StringContainsQ[fullTextX,"Field[NewScalarX"] ||
    StringContainsQ[fullTextX,"Field[NewScalarY"] ||
    StringContainsQ[fullTextX,"Field[NewFermion"] ||
    !StringContainsQ[loopTextX,"hbar"],
   AssociateTo[report,"status"->"XFollowupMatchedFieldInventoryOrLoopInvalid"];
   Export[stem<>".json",report,"RawJSON"];Return[report]];
 terms=With[{e=Expand[loopDifference]},If[Head[e]===Plus,List@@e,{e}]];
 candidates=Select[terms,Function[term,
   With[{txt=ToString[InputForm[term]]},
     StringContainsQ[txt,"GammaCC"] &&
     StringCount[txt,"Field[H, Scalar"]===2 &&
     StringCount[txt,"Field[l, Fermion"]===2 &&
     !StringContainsQ[txt,"Field[NewScalarX"] &&
     !StringContainsQ[txt,"Field[NewScalarY"]]]];
 Export[stem<>"_x_raw_llhh.inputform.txt",
   ToString[InputForm[If[candidates==={},0,Total[candidates]]]],"Text"];
 AssociateTo[report,"status"->"XFollowupYTreeOnlyXRawMatchingNotCertified",
   "x_tree_matching_completed"->True,"x_one_loop_matching_completed"->True,
   "x_raw_llhh_term_count"->Length[candidates],
   "x_one_loop_correction_term_count"->Length[terms]];
 T3MECheckpoint["x-followup-matching-exports-returned"];
 Export[stem<>".json",report,"RawJSON"];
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
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Light,MSX}];True,$Failed];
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
  If[!TrueQ[$T3MELeadingC5Only],
    T3MECheckpoint["Y-only-full-EFT-free-rebase-started"];
    scalarEFT=Expand[scalarEFT-lightEigenFree+heavyEigenFree] // RelabelIndices;
    If[scalarEFT===$Failed || scalarEFT===$Aborted ||
       FreeQ[scalarEFT,NewScalarX] || FreeQ[scalarEFT,NewScalarY] ||
       FreeQ[scalarEFT,GammaCC],
      T3MEFail["YOnlyFullEFTFreeLagRebaseInvalid"]];
    T3MECheckpoint["Y-only-full-EFT-free-rebase-returned"]];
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
 (* No fall-through to native Match when the residual branch cannot run. *)
 If[TrueQ[$T3BCFullResidualOnly] &&
    (TrueQ[coreCheck] || !AssociationQ[detailedCore] ||
     Lookup[detailedCore,"Hermiticity",True]=!=False),
   T3MEFail["FullEFT1ResidualOriginalComparisonBranchUnavailable"]];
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
   If[TrueQ[$T3BCFullResidualOnly],
      If[!AssociationQ[$T3BCFullResidualReport] ||
         Lookup[$T3BCFullResidualReport,"model",""]=!=modelName,
         T3MEFail["FullEFT1ResidualReportMissing"]];
      If[diagnosticMode === "native-cg",
        With[{cgcheck=T3BCNativeCrossTensorCheck[
             $T3BCNativeCrossProjected,outPath]},
           If[!AssociationQ[cgcheck],
             T3MEFail["NativeCrossCGComponentCheckFailed"]]]];
      Return[<|
        "status"->"EFT1FullResidualExportedBeforeMatching",
        "model"->modelName,
        "residual_manifest_file"->FileBaseName[outPath]<>
          "_full_residual_manifest.json",
        "original_eomeft_equal_to_independent_candidate"->
          TrueQ[Lookup[reconstruction,"algebraic_equality_proven",False]],
        "reconstruction_check_passed"->
          TrueQ[Lookup[reconstruction,"independent_matchete_check_passed",False]],
        "matching_performed"->False,"physical_matching_certified"->False|>]];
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
 (* If and only if the independently rebuilt full EFT passes EVERY ordinary
    Matchete check, allow an opt-in experimental source-defined candidate.
    It contains EXACT saved LLSS, with every reconstructed scalar quartic.
    This is NOT an algebraically certified replacement of EOMEFT. *)
 If[!TrueQ[coreCheck] && TrueQ[$T3MEIndependentCanonicalReassembly] &&
    AssociationQ[reconstruction] &&
    TrueQ[Lookup[reconstruction,"independent_matchete_check_passed",False]] &&
    KeyExistsQ[reconstruction,"candidate"],
   T3MECheckpoint["independent-canonical-full-EFT-candidate-started"];
   candidate=reconstruction["candidate"];
   If[FreeQ[candidate,GammaCC] ||
      FreeQ[candidate,Verbatim[NewScalarX],{0,Infinity}] ||
      FreeQ[candidate,Verbatim[NewScalarY],{0,Infinity}] ||
      !FreeQ[candidate,Verbatim[NewFermion],{0,Infinity}],
     T3MEFail["IndependentCanonicalReassemblyFieldInventoryFailed"]];
   scalarEFT=candidate;
   coreCheck=CheckAbort[CheckLagrangian[scalarEFT],$Aborted];
   detailedCore=CheckAbort[
     CheckLagrangian[scalarEFT,DetailedOutput->True],$Aborted];
   If[!TrueQ[coreCheck] || !AssociationQ[detailedCore] ||
      !And@@(TrueQ[Lookup[detailedCore,#,False]]& /@
         {"Hermiticity","CanonicallyNormalized","HeavyMassBasis",
          "GaugeInvariant","AllObjectsDefined"}),
     T3MEFail["IndependentCanonicalReassemblyCheckNotStable"]];
   hermiticityRewrite="IndependentCanonicalSourceNotProvenEquivalentToSavedEOMEFT";
   T3MECheckpoint["independent-canonical-full-EFT-candidate-verified"];
 ];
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
 (* In check-only mode do not call Match. A passed independent check
    still cannot prove the EFT1 EOMEFT serialization is equivalent. *)
 If[TrueQ[$T3MEIndependentCheckOnly],
   If[hermiticityRewrite =!=
      "IndependentCanonicalSourceNotProvenEquivalentToSavedEOMEFT",
     T3MEFail["IndependentCanonicalCandidateNotEstablished"]];
   T3MECheckpoint["independent-canonical-check-only-passed"];
   Return[<|
     "format"->"t3-bc-y-only-independent-canonical-probe-v1",
     "status"->"IndependentCanonicalFullEFTCheckPassedEOMEquivalenceUnproved",
     "model"->modelName,
     "saved_eomeft_algebraic_equality_proven"->False,
     "saved_eomeft_hermiticity_passed"->False,
     "independent_canonical_lagrangian_check_passed"->True,
     "matched_majorana_term_count"->Lookup[reconstruction,
       "matched_majorana_term_count",Missing["Missing"]],
     "quartic_self_sectors_preserved"->True,
     "heavy_scalar_fields"->{"NewScalarY"},
     "light_scalar_fields"->{"H","NewScalarX"},
     "hermiticity_diagnostic_file"->FileNameTake[hermiticityDiagnosticPath],
     "reconstruction_audit_file"->FileNameTake[reconstructionPath],
     "matching_performed"->False,
     "physical_matching_performed"->False,
     "physical_sequential_C5_computed"->False|>]];
 If[hermiticityRewrite =!=
    "IndependentCanonicalSourceNotProvenEquivalentToSavedEOMEFT",
   T3MEFail["IndependentCanonicalCandidateNotEstablished"]];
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

 (* A new-kernel continuation prevents the second threshold from inheriting
    one-loop Matchete internal state from prior Y matching.  The Y-EOMEFT
    artifacts are immutable and separately source-hash-verified by the Python
    launcher. This is an experimental raw-operator check only; the saved
    F-first EOMEFT is NOT proved equivalent to the independent reconstruction. *)
 If[diagnosticMode === "fresh-x",
   Return[Module[{pathTree,pathFull,txtTree,txtFull,parsedTree,parsedFull,
           unsupported,xfresh,decision},
     pathTree=Environment["T3_BC_X_FRESH_EOM_TREE"];
     pathFull=Environment["T3_BC_X_FRESH_EOM_FULL"];
     T3MECheckpoint["x-fresh-load-saved-y-eomeft-started"];
     If[!StringQ[pathTree] || !StringQ[pathFull] ||
        !FileExistsQ[pathTree] || !FileExistsQ[pathFull],
       T3MEFail["XFreshSavedYEOMArtifactsMissing"]];
     txtTree=Quiet@Check[Import[pathTree,"Text"],$Failed];
     txtFull=Quiet@Check[Import[pathFull,"Text"],$Failed];
     unsupported={";","Get[","Import[","Export[","RunProcess[",
       "Run[","ToExpression[","Set[","SetDelayed[","Quit[","Exit[",
       "Remove[","SystemOpen[","URLRead["};
     If[!StringQ[txtTree] || !StringQ[txtFull] ||
        StringLength[txtTree]<500 || StringLength[txtFull]<500 ||
        AnyTrue[unsupported,StringContainsQ[txtTree,#]||StringContainsQ[txtFull,#]&] ||
        !StringContainsQ[txtTree,"Field[NewScalarX"] ||
        StringContainsQ[txtTree,"Field[NewScalarY"] ||
        StringContainsQ[txtTree,"Field[NewFermion"],
       T3MEFail["XFreshSavedYEOMInputInvalid"]];
     parsedTree=CheckAbort[Quiet@Check[ToExpression[txtTree,InputForm],$Failed],$Aborted];
     parsedFull=CheckAbort[Quiet@Check[ToExpression[txtFull,InputForm],$Failed],$Aborted];
     If[MemberQ[{$Failed,$Aborted},parsedTree] ||
        MemberQ[{$Failed,$Aborted},parsedFull],
       T3MEFail["XFreshSavedYEOMParseFailed"]];
     T3MECheckpoint["x-fresh-saved-y-eomeft-parsed"];
     xfresh=T3BCXFollowup[<|"EOMEFT"->parsedTree|>,
                        <|"EOMEFT"->parsedFull|>,outPath];
     decision=Lookup[xfresh,"status","XFollowupReturnedNoStatus"];
     T3MECheckpoint["x-fresh-X-followup-returned"];
     Return[<|
        "format"->"t3-bc-x-fresh-kernel-eomeft-source-v3",
        "status"->"SavedYTreeEOMConsumedForFreshXNoYRematch",
        "model"->modelName,
        "x_followup_status"->decision,
        "fresh_kernel_without_y_matching"->True,
        "x_source_is_saved_y_tree_eomeft"->True,
        "y_one_loop_correction_inherited_in_x_source"->False,
        "saved_fermion_eomeft_equivalence_certified"->False,
        "running_boundary_couplings_applied"->False,
        "physical_sequential_matching_certified"->False|>]
   ]]
 ];

 (* Residual modes and fresh-X mode must never fall through to Y matching. *)
 If[MemberQ[{"residual","native-cg","fresh-x"}, diagnosticMode],
   T3MEFail["DiagnosticModeUnexpectedlyReachedYMatching"]];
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
    !StringContainsQ[completeText,"Field[NewScalarX"] ||
    StringContainsQ[completeText,"Field[NewScalarY"] ||
    StringContainsQ[completeText,"Field[NewFermion"],
   (Print["Scalar-threshold diagnostic: tree/loop stage audit -> ",matchAuditPath];
    Print["  loop correction zero: ",correction===0,
      "; has hbar: ",StringContainsQ[correctionText,"hbar"],
      "; matched EFT retains X/Y/F: ",
      Or@@(StringContainsQ[completeText,#]& /@
        {"Field[NewScalarY","Field[NewFermion"})];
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
  (* Additional EFT2 operator inventory after native Y-only matching.
     Only terms containing two light leptons and exactly two H/X scalars
     are exported; the complete matched EFT2 is separately preserved above.
     These are raw one-loop operators and are not renormalized Wilson seeds. *)
  $T3BCYOnlySectorCounts=<||>;
  Module[{baseTerms, labels, eligible, part, nH, nX, filePath, label},
    baseTerms=Select[deltaTerms,Function[term,
      With[{s=ToString[InputForm[term]]},
        StringContainsQ[s,"GammaCC"] &&
        StringCount[s,"Field[l, Fermion"]===2 &&
        !StringContainsQ[s,"Field[NewScalarY"] &&
        !StringContainsQ[s,"Field[NewFermion"]]]];
    labels={{"LLHH",2,0},{"LLHX",1,1},{"LLXX",0,2}};
    Do[
      label=entry[[1]];nH=entry[[2]];nX=entry[[3]];
      eligible=Select[baseTerms,Function[term,
        With[{s=ToString[InputForm[term]]},
          StringCount[s,"Field[H, Scalar"]===nH &&
          StringCount[s,"Field[NewScalarX, Scalar"]===nX]]];
      part=If[eligible==={},0,Total[eligible]];
      filePath=FileNameJoin[{DirectoryName[outPath],
        FileBaseName[outPath]<>"_raw_"<>ToLowerCase[label]<>".inputform.txt"}];
      If[Quiet@Check[Export[filePath,ToString[InputForm[part]],"Text"],$Failed]===$Failed,
        T3MEFail["YOnlyEFT2OperatorSectorExportFailed",label]];
      $T3BCYOnlySectorCounts[label]=Length[eligible],
      {entry,labels}];
    Print["Y-only EFT2 raw Wilson sector counts: ",$T3BCYOnlySectorCounts]
  ];

 (* Experimental third threshold: only Y-tree EOMEFT is used, so any X
    one-loop result omits inherited Y-loop hard matching by construction. *)
 $T3BCXFollowupReport=<||>;
 If[diagnosticMode === "xy",
   $T3BCXFollowupReport=T3BCXFollowup[treeResult,loopResult,outPath];
   Print["Native X followup status: ",Lookup[$T3BCXFollowupReport,"status","Unknown"]]
 ];

 <|
   "format"->"t3-bc-y-only-matchete-eigenfield-probe-v1",
   "status"->"YOnlyIndependentCanonicalRawEFT2NotCertified",
   "model"->modelName,
   "saved_eomeft_algebraic_equality_proven"->False,
   "independent_canonical_lagrangian_check_passed"->True,
   "independent_canonical_quartics_preserved"->True,
   "matching_scope"->If[TrueQ[$T3MELeadingC5Only],
     "LeadingC5OneLoopSectorOnly","FullEFT"],
   "full_saved_eft_hermiticity"->fullSavedTreeHermiticity,
   "excluded_four_heavy_scalar_quartic_terms"->Lookup[leadingC5Partition,
      "excluded_count",0],
   "full_eft_validated"->False,
   "native_canonical_candidate_checked_only"->True,
   "full_saved_eft_unchanged_on_disk"->True,
   "input_eft1_tree"->FileNameTake[treePath],
   "input_eft1_tree_character_count"->firstTreeLength,
   "eigenfield_input_yukawas_and_quartics_reconstructed"->True,
   "fermion_removed_before_scalar_matching"->True,
   "heavy_scalar_fields"->{"NewScalarY"},
    "light_scalar_fields"->{"H","NewScalarX"},
   "scalar_heavy_mass_basis_detailed_check_passed"->True,
   "hermiticity_check_passed"->True,
   "hermiticity_applies_to_matching_subtheory_only"->TrueQ[$T3MELeadingC5Only],
   "canonical_EOMEFT_hermiticity_rewrite"->hermiticityRewrite,
   "hermiticity_diagnostic_file"->FileNameTake[hermiticityDiagnosticPath],
   "reconstruction_audit_file"->FileNameTake[reconstructionPath],
   "tree_matching_completed"->True,"one_loop_matching_completed"->True,
   "scalar_matching_stage_audit_file"->FileNameTake[matchAuditPath],
   "scalar_free_lagrangian_rebased"->TrueQ[$T3MELeadingC5Only],
   "scalar_one_loop_correction_hbar_present"->True,
   "raw_scalar_llhh_term_count"->Length[scalarCandidates],
    "raw_EFT2_operator_sector_counts"->$T3BCYOnlySectorCounts,
    "x_followup_status"->Lookup[$T3BCXFollowupReport,"status","NotRun"],
   "x_followup_is_physical"->False,
   "Y_only_eigenfield_matching_experimental"->True,
    "renormalized_sequential_matching_certified"->False,
   "scalar_loop_difference_term_count"->Length[deltaTerms],
   "sm_tree_file"->FileNameTake[scalarTreePath],
   "sm_one_loop_file"->FileNameTake[scalarLoopPath],
   "scalar_correction_file"->FileNameTake[scalarCorrectionPath],
   "raw_scalar_llhh_file"->FileNameTake[scalarLLHHPath],
   "heavy_Y_absent_and_light_X_retained_in_matched_eft"->True,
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
expectedStatuses=Switch[diagnosticMode,
  "canonical" | "xy", {"IndependentCanonicalFullEFTCheckPassedEOMEquivalenceUnproved",
      "YOnlyIndependentCanonicalRawEFT2NotCertified"},
  "fresh-x", {"SavedYTreeEOMConsumedForFreshXNoYRematch"},
  "residual" | "native-cg", {"EFT1FullResidualExportedBeforeMatching"}];
If[!MemberQ[expectedStatuses,run["status"]],Exit[5]];
(* END_T3ME_DIAGNOSTIC_BODY *)
