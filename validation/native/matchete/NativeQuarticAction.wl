(* Independent B/C mixed-scalar native component witnesses. One mode per
   fresh kernel. Source-specific reports are not physical EFT certificates.
   Usage: wolframscript -file NativeQuarticAction.wl MODE OUTPUT.json
   Modes: registered-cg, action.
   Load native package and model sources before parsing physical expressions.
*)
ClearAll["Global`*"];
If[Length[$ScriptCommandLine]=!=3,Print["Usage MODE OUTPUT.json"];Exit[64]];
$t3ComponentMode=$ScriptCommandLine[[2]];
If[!MemberQ[{"registered-cg","action"},$t3ComponentMode],Print["Unknown probe mode"];Exit[64]];
outFile=ExpandFileName[$ScriptCommandLine[[3]]];
If[FileExistsQ[outFile],Print["Refusing existing output: ",outFile];Exit[64]];
root=DirectoryName[ExpandFileName[$InputFileName],4];
load=CheckAbort[Check[UsingFrontEnd[Needs["Matchete`"];True],$Failed],$Aborted];
If[load=!=True,Print["Matchete/FrontEnd unavailable"];Exit[3]];
Get[FileNameJoin[{root,"Lagrangian","model","T3ModelCatalog.wl"}]];
Get[FileNameJoin[{root,"Lagrangian","model","LagrangianBuilder.wl"}]];

Switch[$t3ComponentMode,
 "registered-cg", (
ClearAll[T3BCGFail,T3BCGInput,T3BCGOne,T3BCGRun,T3BCGComponent];
T3BCGFail[model_String,msg_String] := Throw[
  <|"model"->model,"status"->"LiveRegisteredMatcheteCGBlocked",
    "error"->msg,"live_registered_cg_components_verified"->False,
    "direct_live_cross_tool_action_identity_verified"->False,
    "physical_matching_certified"->False|>,"T3BCRegisteredCG"];
T3BCGInput[x_] := ToString[x,InputForm];
T3BCGComponent[x_] := T3BCGInput[FullSimplify[x]];

T3BCGOne[label_String,cls_String] := Module[
  {model,sm,baseCG,all,selected,expectedNames,cgNames={},term,
   cg,raw,norm,shape,flat,items={},k,expressionSeen},
  Print["Extracting live Matchete registered 110101 CG for ",label," ..."];
  model=T3ModelFromClass[cls,-1];
  If[!AssociationQ[model] || model["Alpha"]=!=-1 ||
     model["Scalar1","SU2"]=!=2 || model["Scalar2","SU2"]=!=2,
    T3BCGFail[label,"B/C model identity changed"]];
  ResetAll[];
  sm=CheckAbort[Check[LoadModel["SM"],$Failed],$Aborted];
  If[sm===$Failed,T3BCGFail[label,"LoadModel[SM] failed"]];
  If[DefineT3Fields[model]===$Failed || DefineT3Couplings[]=!=True,
    T3BCGFail[label,"field or coupling registration failed"]];
  baseCG=CheckAbort[Check[DefineT3InvariantCGs[model],$Failed],$Aborted];
  If[baseCG===$Failed,T3BCGFail[label,"baseline CG registration failed"]];
  all=CheckAbort[Check[T3ExtendedBuildExtraQuarticCandidates[model],$Failed],$Aborted];
  If[!ListQ[all] || Length[all]=!=7,
    T3BCGFail[label,"incorrect extra quartic inventory"]];
  selected=Select[all,Lookup[#,"Counts",{}]==={1,1,0,1,0,1}&];
  expectedNames={"T3ExtraQ_1_1_0_1_0_1_1","T3ExtraQ_1_1_0_1_0_1_2"};
  If[Length[selected]=!=2 || Lookup[selected,"Name",{}]=!=expectedNames,
    T3BCGFail[label,"incorrect 110101 term selection"]];
  Do[
    cg=Symbol["T3ExtraCGQ110101I"<>ToString[k]];
    term=selected[[k]]["Expression"];
    expressionSeen=!FreeQ[term,CG[cg,_List]];
    If[!TrueQ[expressionSeen],
      T3BCGFail[label,"CG symbol absent from selected live interaction: "<>SymbolName[cg]]];
    (* GetCGTensor reads the CURRENT Matchete registration, not the
       source basis. No fallback to recomputing InvariantTensors is allowed. *)
    raw=CheckAbort[Quiet@Check[GetCGTensor[cg],$Failed],$Aborted];
    If[raw===$Failed || raw===$Aborted,
      T3BCGFail[label,"GetCGTensor failed for "<>SymbolName[cg]]];
    norm=If[Head[raw]===SparseArray,Normal[raw],raw];
    shape=Dimensions[norm];
    If[!ListQ[norm] || shape=!={2,2,2,2},
      T3BCGFail[label,"GetCGTensor returned unexpected head/dimensions for "<>
        SymbolName[cg]<>"; head="<>T3BCGInput[Head[raw]]<>
        "; dimensions="<>T3BCGInput[shape]<>
        "; preview="<>StringTake[T3BCGInput[raw],UpTo[350]]]];
    flat=Flatten[norm];
    If[Length[flat]=!=16 || !AllTrue[flat,NumericQ[FullSimplify[#]]&],
      T3BCGFail[label,"registered CG has non-numeric or incomplete components: "<>
        SymbolName[cg]]];
    AppendTo[items,<|
      "symbol"->SymbolName[cg],
      "matchete_coupling"->("lambdaT3ExtraQ110101I"<>ToString[k]),
      "term_name"->expectedNames[[k]],
      "cg_present_in_native_plus_hc_interaction"->True,
      "tensor_accessor"->"Matchete`GetCGTensor",
      "returned_head"->T3BCGInput[Head[raw]],
      "dimensions"->shape,
      "components"->(T3BCGComponent /@ flat),
      "component_count"->Length[flat]|>],
    {k,1,2}];
  Print[label,": registered CG tensors 2/2, components 32/32 extracted"];
  <|"model"->label,"status"->"LiveRegisteredMatcheteCGComponentsCaptured",
    "extra_quartic_inventory"->Length[all],"registered_tensors"->items,
    "registered_cg_components_extracted"->32,
    "live_registered_cg_components_verified"->False,
    "direct_live_cross_tool_action_identity_verified"->False,
    "physical_matching_certified"->False|>
];

T3BCGRun[] := <|
  "format"->"t3-bc-live-matchete-110101-registered-cg-v1",
  "status"->"LiveRegisteredCGExtractionPendingIndependentComparison",
  "source"->"installed Matchete GetCGTensor called after T3ExtendedBuildExtraQuarticCandidates",
  "models"-><|
    "B_-1"->Catch[T3BCGOne["B_-1","B"],"T3BCRegisteredCG"],
    "C_-1"->Catch[T3BCGOne["C_-1","C"],"T3BCRegisteredCG"]|>,
  "source_basis_tensors_substituted"->False,
  "direct_live_cross_tool_action_identity_verified"->False,
  "physical_coupling_mapping_certified"->False,
  "mass_basis_matching_certified"->False,
  "sequential_eft_matching_certified"->False,
  "production_modified"->False|>;

(* Keep front end active across ResetAll, DefineCG and GetCGTensor. *)
result=CheckAbort[Check[UsingFrontEnd[T3BCGRun[]],$Failed],$Aborted];
If[!AssociationQ[result],
  Print["Live registered CG probe failed before report construction"];Exit[5]];
If[!DirectoryQ[DirectoryName[outFile]],
  CreateDirectory[DirectoryName[outFile],CreateIntermediateDirectories->True]];
write=Quiet@Check[Export[outFile,result,"RawJSON"],$Failed];
If[write===$Failed || !FileExistsQ[outFile],
  Print["Failed to write live CG diagnostic JSON"];Exit[6]];
Print["Registered Matchete CG diagnostic: ",outFile];
If[!AllTrue[Values[result["models"]],
     Lookup[#,"status",""]==="LiveRegisteredMatcheteCGComponentsCaptured"&],
  Print["Live registered CG extraction BLOCKED; diagnostic JSON saved"];Exit[7]];
Print["Live registered Matchete CGs extracted: 64/64; independent comparison pending"];
 ),
 "action", (
ClearAll[T3BCMFail,T3BCMOne,T3BCMText];
T3BCMFail[msg_String] := Throw[<|
  "status"->"Matchete110101ActionBlocked", "error"->msg,
  "matchete_action_validated"->False,
  "cross_tool_action_equality_verified"->False,
  "physical_coupling_mapping_certified"->False,
  "physical_matching_certified"->False|>,"T3BCMatchete"];
T3BCMText[x_,max_Integer:24000] := Module[{str=ToString[x,InputForm]},
  If[StringLength[str]>max,
    T3BCMFail["Matchete expression length exceeds diagnostic limit"]];str];
T3BCMOne[label_String,cls_String] := Module[
  {model,lsm,lfree,cg,all,selected,expected,expressions,individual={},total,
   valid,sourceNames,sourceCouplings,foundSymbols,one,check,status},
  Print["Checking live Matchete 110101 Lagrangian for ",label," ..."];
  model=T3ModelFromClass[cls,-1];
  If[!AssociationQ[model] || model["Scalar1","SU2"]=!=2 ||
     model["Scalar2","SU2"]=!=2 ||
     model["Alpha"]=!=-1,T3BCMFail[label<>" model identity mismatch"]];
  ResetAll[];
  lsm=CheckAbort[Check[LoadModel["SM"],$Failed],$Aborted];
  If[lsm===$Failed,T3BCMFail[label<>" SM load failed"]];
  If[DefineT3Fields[model]===$Failed,T3BCMFail[label<>" field registration failed"]];
  If[CheckAbort[Check[DefineT3Couplings[],$Failed],$Aborted]=!=True,
    T3BCMFail[label<>" baseline coupling registration failed"]];
  cg=CheckAbort[Check[DefineT3InvariantCGs[model],$Failed],$Aborted];
  If[cg===$Failed,T3BCMFail[label<>" baseline CG registration failed"]];
  lfree=CheckAbort[Check[FreeLag[NewFermion,NewScalar1,NewScalar2]//RelabelIndices,$Failed],$Aborted];
  If[lfree===$Failed,T3BCMFail[label<>" free Lagrangian failed"]];
  all=CheckAbort[Check[T3ExtendedBuildExtraQuarticCandidates[model],$Failed],$Aborted];
  If[!ListQ[all] || Length[all]=!=7,T3BCMFail[label<>" extra-quartic inventory is not 7"]];
  selected=Select[all,Lookup[#,"Counts",{}]==={1,1,0,1,0,1}&];
  expected={"T3ExtraQ_1_1_0_1_0_1_1","T3ExtraQ_1_1_0_1_0_1_2"};
  sourceNames=Lookup[selected,"Name",{}];
  If[Length[selected]=!=2 || sourceNames=!=expected ||
     !AllTrue[selected,Lookup[#,"Class",""]==="ExtraQuartic"&],
    T3BCMFail[label<>" incorrect 110101 Matchete interaction selection"]];
  sourceCouplings=Symbol/@{"lambdaT3ExtraQ110101I1","lambdaT3ExtraQ110101I2"};
  Do[
    one=selected[[k]];
    If[FreeQ[one["Expression"],sourceCouplings[[k]]],
      T3BCMFail[label<>" expected coupling absent in native Matchete expression "<>ToString[k]]];
    check=CheckAbort[Check[
      CheckLagrangian[(lsm+lfree+one["Expression"])//RelabelIndices],$Failed],$Aborted];
    AppendTo[individual,<|
      "name"->one["Name"],
      "coupling"->SymbolName[sourceCouplings[[k]]],
      "coupling_present_in_native_expression"->True,
      "check_lagrangian_return_inputform"->T3BCMText[check,500],
      "check_lagrangian_passed"->TrueQ[check],
      "native_expression_inputform"->T3BCMText[one["Expression"]]|>],
    {k,1,2}];
  total=Total[Lookup[selected,"Expression"]]//RelabelIndices;
  valid=CheckAbort[Check[CheckLagrangian[(lsm+lfree+total)//RelabelIndices],$Failed],$Aborted];
  status=If[AllTrue[individual,TrueQ[Lookup[#,"check_lagrangian_passed",False]]&]&&TrueQ[valid],
    "LiveMatchete110101ActionTermsValidated", "Matchete110101ActionValidationFailed"];
  Print[label,": Matchete terms=",Length[selected],
    "; individual CheckLagrangian=",Lookup[individual,"check_lagrangian_passed"],
    "; combined=",TrueQ[valid]];
  <|"status"->status,"model"->label,
    "native_model_built"->True,"scalar_extra_quartics_count"->Length[all],
    "selected_110101_couplings_count"->2,"selected_terms"->individual,
    "combined_check_lagrangian_passed"->TrueQ[valid],
    "combined_check_lagrangian_return_inputform"->T3BCMText[valid,500],
    "source_operator_uses_plus_hc"->"verified separately from ScalarPotential.wl",
    "matchete_action_validated"->(status==="LiveMatchete110101ActionTermsValidated"),
    "cross_tool_action_equality_verified"->False,
    "physical_coupling_mapping_certified"->False,
    "physical_matching_certified"->False|>
];
(* Matchete requires the FrontEnd throughout its model construction and
   CheckLagrangian calls. Wrapping only Needs["Matchete`"] allows the
   FrontEnd session to end before T3BCMOne invokes native operations.
   Follow the existing ExportGeneralT3ScalarTensorMatchete.wl pattern. *)
result=CheckAbort[Check[
  UsingFrontEnd[
  <|"format"->"t3-bc-live-matchete-110101-action-terms-v1",
    "status"->"NativeMatcheteInteractionConstructionDiagnostic",
    "models"-><|
      "B_-1"->Catch[T3BCMOne["B_-1","B"],"T3BCMatchete"],
      "C_-1"->Catch[T3BCMOne["C_-1","C"],"T3BCMatchete"]|>,
    "source"->"Matchete live T3ExtendedBuildExtraQuarticCandidates and CheckLagrangian",
    "matchete_scalar_off_diagonal_mass_included"->False,
    "cross_tool_action_equality_verified"->False,
    "physical_coupling_mapping_certified"->False,
    "physical_matching_certified"->False|>
  ],$Failed],$Aborted];
If[!AssociationQ[result],Print["Could not construct Matchete action diagnostic"];Exit[5]];
If[!DirectoryQ[DirectoryName[outFile]],
  CreateDirectory[DirectoryName[outFile],CreateIntermediateDirectories->True]];
If[Check[Export[outFile,result,"RawJSON"],$Failed]===$Failed ||
   !FileExistsQ[outFile],Print["Cannot write Matchete action diagnostic"];Exit[6]];
Print["Matchete action diagnostic: ",outFile];
If[!AllTrue[Values[result["models"]],
    Lookup[#,"status",""]==="LiveMatchete110101ActionTermsValidated"&],
  Print["Matchete action diagnostic FAILED/BLOCKED; JSON saved. ",outFile];Exit[7]];
Print["Both Matchete 110101 terms validated separately and together."];
Print["Cross-tool potential/action coefficient equality and physical matching: NOT CERTIFIED"];
 )
];
Exit[0];
