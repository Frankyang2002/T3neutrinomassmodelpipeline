(* Independent native Matchete source-action witnesses, one mode per fresh kernel.
   No Match, RGE or physical EFT certificate. Original source-specific flag
   isolation, refusal to overwrite, export formats and status gates retained.
   Usage:
     wolframscript -file NativeActionProbes.wl cc OUTPUT.json
     wolframscript -file NativeActionProbes.wl action A_p0|B_m1|C_m1 OUTPUT.json
     wolframscript -file NativeActionProbes.wl flavour-mass OUTPUT.json
     wolframscript -file NativeActionProbes.wl spinor OUTPUT.json
     wolframscript -file NativeActionProbes.wl ade-action MODEL OUTPUT.json

   IMPORTANT: the setup and body are separate top-level expressions. Matchete
   and the Lagrangian source are loaded before the parser encounters definitions
   containing package symbols (Bar, NCM, DiracProduct, etc.).
*)
ClearAll["Global`*"];
If[Length[$ScriptCommandLine]<2,Print["Specify cc, action, flavour-mass, spinor or ade-action"];Exit[2]];
$t3NativeProbeMode=$ScriptCommandLine[[2]];
$t3NativeProbeArguments=Prepend[Drop[$ScriptCommandLine,2],First[$ScriptCommandLine]];
If[!MemberQ[{"cc","action","flavour-mass","spinor","ade-action"},$t3NativeProbeMode],
 Print["Unknown native action probe: ",$t3NativeProbeMode];Exit[2]];

Switch[$t3NativeProbeMode,
 "cc", (
$b1args=Rest[$t3NativeProbeArguments];
If[Length[$b1args]=!=1,Print["Usage: OUTPUT.json"];Exit[2]];
$b1out=ExpandFileName[First[$b1args]];
If[FileExistsQ[$b1out],Print["Refusing to overwrite: ",$b1out];Exit[2]];
$b1flags={"T3_EXPERIMENTAL_GENERAL_FERMIONS",
 "T3_EXPERIMENTAL_GENERAL_QUADRATICS","T3_EXPERIMENTAL_GENERAL_QUARTICS",
 "T3_EXPERIMENTAL_FLAVOR_MASSES"};
SetEnvironment[Thread[$b1flags->ConstantArray["0",Length[$b1flags]]]];
If[!AllTrue[$b1flags,Environment[#]==="0"&],Print["Flag isolation failed"];Exit[3]];
$b1root=DirectoryName[ExpandFileName[$InputFileName], 4];
 ),
 "action", (
$b1args=Rest[$t3NativeProbeArguments];
If[Length[$b1args]=!=2,Print["Usage: MODEL OUTPUT.json"];Exit[2]];
$b1model=$b1args[[1]];$b1out=ExpandFileName[$b1args[[2]]];
$b1cases=<|"A_p0"->{"A",0},"B_m1"->{"B",-1},"C_m1"->{"C",-1}|>;
If[!KeyExistsQ[$b1cases,$b1model],Print["Unsupported model"];Exit[2]];
If[FileExistsQ[$b1out],Print["Refusing to overwrite native witness"];Exit[2]];
$b1flags={"T3_EXPERIMENTAL_GENERAL_FERMIONS",
 "T3_EXPERIMENTAL_GENERAL_QUADRATICS",
 "T3_EXPERIMENTAL_GENERAL_QUARTICS",
 "T3_EXPERIMENTAL_FLAVOR_MASSES"};
$b1oldFlags=AssociationMap[Environment,$b1flags];
SetEnvironment[Thread[$b1flags->ConstantArray["0",Length[$b1flags]]]];
If[!AllTrue[$b1flags,Environment[#]==="0"&],Print["Flag isolation failed"];Exit[2]];
$b1root=DirectoryName[ExpandFileName[$InputFileName], 4];
 ),
 "flavour-mass", (
$fmArgs = Rest[$t3NativeProbeArguments];
If[Length[$fmArgs] =!= 1,
  Print["Usage: OUTPUT.json"]; Exit[2]];
$fmOut = ExpandFileName[First[$fmArgs]];
If[FileExistsQ[$fmOut],
  Print["BLOCKED: would overwrite existing witness: ", $fmOut]; Exit[2]];
$fmRoot = DirectoryName[ExpandFileName[$InputFileName], 4];
$fmFlags = {"T3_EXPERIMENTAL_GENERAL_FERMIONS",
  "T3_EXPERIMENTAL_GENERAL_QUADRATICS",
  "T3_EXPERIMENTAL_GENERAL_QUARTICS",
  "T3_EXPERIMENTAL_FLAVOR_MASSES"};
$fmPrior = AssociationMap[
  Function[x, With[{v = Environment[x]}, If[StringQ[v], v, "UNSET"]]],
  $fmFlags];
SetEnvironment[Thread[$fmFlags -> {"0", "0", "0", "1"}]];
If[(Environment /@ $fmFlags) =!= {"0", "0", "0", "1"},
  Print["BLOCKED: flag isolation failed"]; Exit[3]];
 ),
 "spinor", (
$bcArgs = Rest[$t3NativeProbeArguments];
If[Length[$bcArgs] =!= 1, Print["Usage: OUTPUT.json"]; Exit[2]];
$bcOut = ExpandFileName[First[$bcArgs]];
If[FileExistsQ[$bcOut], Print["BLOCKED: refusing to overwrite: ", $bcOut]; Exit[2]];
$bcRoot = DirectoryName[ExpandFileName[$InputFileName], 4];
$bcFlags = {"T3_EXPERIMENTAL_GENERAL_FERMIONS", "T3_EXPERIMENTAL_GENERAL_QUADRATICS",
  "T3_EXPERIMENTAL_GENERAL_QUARTICS", "T3_EXPERIMENTAL_FLAVOR_MASSES"};
$bcPrior = AssociationMap[Function[x, With[{v = Environment[x]}, If[StringQ[v], v, "UNSET"]]], $bcFlags];
SetEnvironment[Thread[$bcFlags -> ConstantArray["0", Length[$bcFlags]]]];
If[!AllTrue[$bcFlags, Environment[#] === "0" &], Print["BLOCKED: flags are not zero"]; Exit[3]];
 ),
 "ade-action", (
If[Length[$t3NativeProbeArguments]=!=3,Print["Usage MODEL OUTPUT.json"];Exit[2]];
$bdArgs=Take[$t3NativeProbeArguments,-2];
If[Length[$t3NativeProbeArguments]<2,Print["Usage MODEL OUTPUT.json"];Exit[2]];
$bdLabel=$bdArgs[[1]];$bdOut=ExpandFileName[$bdArgs[[2]]];
$bdCases=<|"A_-4"->{"A",-4},"A_-2"->{"A",-2},
  "D_-2"->{"D",-2},"D_+0"->{"D",0},"D_+2"->{"D",2},
  "E_-4"->{"E",-4},"E_-2"->{"E",-2},"E_+0"->{"E",0},"E_+2"->{"E",2}|>;
If[!KeyExistsQ[$bdCases,$bdLabel],Print["Unknown Track B model: ",$bdLabel];Exit[2]];
If[FileExistsQ[$bdOut],Print["BLOCKED: do not overwrite native evidence: ",$bdOut];Exit[2]];
$bdRoot=DirectoryName[ExpandFileName[$InputFileName], 4];
$bdFlags={"T3_EXPERIMENTAL_GENERAL_FERMIONS",
 "T3_EXPERIMENTAL_GENERAL_QUADRATICS","T3_EXPERIMENTAL_GENERAL_QUARTICS",
 "T3_EXPERIMENTAL_FLAVOR_MASSES"};
$bdBefore=AssociationMap[Function[f,With[{v=Environment[f]},If[StringQ[v],v,"UNSET"]]],$bdFlags];
SetEnvironment[Thread[$bdFlags->{"0","0","0","1"}]];
If[!And@@MapThread[(Environment[#1]===#2)&,{$bdFlags,{"0","0","0","1"}}],
  Print["BLOCKED: restricted/diagonal-flavour flags not imposed"];Exit[3]];
 )
];

(* Native package and model sources load only after mode-specific flags are set.
   Keep the original FrontEnd-scoping difference between the two B1 probes
   and the remaining three, rather than silently changing the load contract. *)
$t3NativeRoot=DirectoryName[ExpandFileName[$InputFileName],4];
$t3NativeLoaded=If[MemberQ[{"cc","action"},$t3NativeProbeMode],
 CheckAbort[Check[UsingFrontEnd[Needs["Matchete`"];True],$Failed],$Aborted],
 CheckAbort[Check[UsingFrontEnd[Needs["Matchete`"]];True,$Failed],$Aborted]];
If[$t3NativeLoaded=!=True,Print["Native Matchete unavailable"];
 Exit[If[MemberQ[{"cc","action"},$t3NativeProbeMode],3,4]]];
Get[FileNameJoin[{$t3NativeRoot,"Lagrangian","model","T3ModelCatalog.wl"}]];
Get[FileNameJoin[{$t3NativeRoot,"Lagrangian","model","LagrangianBuilder.wl"}]];

(* Source-specific calculations and exact witness formats. *)
Switch[$t3NativeProbeMode,
 "cc", (
ClearAll[B1Stop,B1Run,B1String];
B1String[x_]:=ToString[x,InputForm];
B1Stop[msg_String]:=Throw[<|"status"->"Blocked","reason"->msg|>,"B1CCStop"];
B1Run[]:=Module[{model,built,f,lfield,cc,symbolic,checks,manifest},
 model=T3ModelFromClass["A",0];
 If[!AssociationQ[model],B1Stop["A_p0 model unavailable"]];
 built=CheckAbort[Check[UsingFrontEnd[BuildT3Lagrangian[model]],$Failed],$Aborted];
 If[!AssociationQ[built]||Lookup[built,"Status",""]=!="Success"||
    !TrueQ[Lookup[built,"FullValidation",False]],
    B1Stop["Native A_p0 Lagrangian not valid"]];
 f=NewFermion[j,r];lfield=l[i,p];
 cc=DiracProduct[GammaCC];
 checks=<|
  "native_cc_antisymmetry"->TrueQ[FullSimplify[Transp[GammaCC]==-GammaCC]],
  "native_cc_square_minus_identity"->TrueQ[FullSimplify[DiracProduct[GammaCC,GammaCC]==-1]],
  "native_cconj_field_definition"->TrueQ[FullSimplify[
    NCM[Bar[lfield],CConj[f]]==NCM[Bar[lfield],cc,Transp[Bar[f]]]]],
  "native_cconj_projector_flip"->TrueQ[FullSimplify[
    CConj[NCM[PL,f]]==NCM[PR,CConj[f]]]],
  "native_assembled_yukawa_both_present"->(!FreeQ[built["LInt"],y1]&&
                                          !FreeQ[built["LInt"],y2]),
  "native_restricted_flags"->AllTrue[$b1flags,Environment[#]==="0"&]|>;
 If[!AllTrue[Values[checks],TrueQ],B1Stop["Native abstract CC check failed: "<>B1String[checks]]];
 (* DownValues/OwnValues describe the installed symbolic object, not a proof
    of a sign relative to the externally chosen Weyl gamma representation. *)
 manifest=<|
  "symbol_full_name"->Context[GammaCC]<>SymbolName[GammaCC],
  "gamma_cc_ownvalues_count"->Length[OwnValues[GammaCC]],
  "gamma_cc_downvalues_count"->Length[DownValues[GammaCC]],
  "gamma_cc_upvalues_count"->Length[UpValues[GammaCC]],
  "native_cc_squared_inputform"->B1String[DiracProduct[GammaCC,GammaCC]],
  "native_cc_transpose_inputform"->B1String[Transp[GammaCC]],
  "native_y1_bilinear_inputform"->B1String[NCM[Bar[lfield],CConj[f]]],
  "native_y2_bilinear_inputform"->B1String[NCM[Bar[lfield],f]]|>;
 <|
  "format"->"t3-b1-native-cc-abstract-v2",
  "status"->"NativeAbstractCCAlgebraVerified_NumericOrientationPending",
  "model"->"A_p0","checks"->checks,
  "installed_symbol_manifest"->manifest,
  "chosen_numeric_gamma_matrix_test_performed_here"->False,
  "installed_numeric_gamma_cc_sign_measured"->False,
  "cross_package_spinor_phase_certified"->False,
  "physical_source_certified"->False,
  "production_files_modified"->False|>
];
$b1result=CheckAbort[Catch[B1Run[],"B1CCStop"],$Aborted];
If[!AssociationQ[$b1result],$b1result=<|"status"->"Blocked","reason"->"Wolfram aborted"|>];
If[!DirectoryQ[DirectoryName[$b1out]],CreateDirectory[DirectoryName[$b1out],CreateIntermediateDirectories->True]];
If[Quiet@Check[Export[$b1out,$b1result,"RawJSON"],$Failed]===$Failed,
 Print["Export failed"];Exit[7]];
Print[Lookup[$b1result,"status","Blocked"]];
If[KeyExistsQ[$b1result,"reason"],Print[$b1result["reason"]]];
Exit[If[Lookup[$b1result,"status",""]==="NativeAbstractCCAlgebraVerified_NumericOrientationPending",0,6]];
 ),
 "action", (
ClearAll[B1Fail,B1TermQ,B1Run,B1Str];
B1Fail[s_String]:=Throw[<|"status"->"Blocked","reason"->s|>,"B1Stop"];
B1Str[x_]:=ToString[x,InputForm];
B1TermQ[t_,y_Symbol,barred_]:=If[TrueQ[barred],
  !FreeQ[t,HoldPattern[Bar[Coupling[y,___]]]],
  !FreeQ[t,HoldPattern[Coupling[y,___]]] &&
    FreeQ[t,HoldPattern[Bar[Coupling[y,___]]]]];
B1Run[]:=Module[{spec,model,built,lint,lf,terms,fterms,rows=<||>,orig,hc,
   massTerms, checks, c, h, nativeProjectors},
 spec=$b1cases[$b1model];model=T3ModelFromClass@@spec;
 If[!AssociationQ[model],B1Fail["Invalid model association"]];
 built=CheckAbort[Check[UsingFrontEnd[BuildT3Lagrangian[model]],$Failed],$Aborted];
 If[!AssociationQ[built]||Lookup[built,"Status",""]=!="Success"||
    !TrueQ[Lookup[built,"FullValidation",False]],B1Fail["Assembled native action failed validation"]];
 lint=built["LInt"];lf=built["LFree"];
 terms=List@@Expand[lint]; fterms=List@@Expand[lf];
 Do[
  orig=Select[terms,B1TermQ[#,y,False]&];hc=Select[terms,B1TermQ[#,y,True]&];
  If[Length[orig]<1||Length[hc]<1,
   B1Fail["Could not isolate original and HC for "<>SymbolName[y]]];
  rows[SymbolName[y]]=<|
   "original_term_count"->Length[orig],"hc_term_count"->Length[hc],
   "original_terms_inputform"->(B1Str/@orig),"hc_terms_inputform"->(B1Str/@hc),
   "original_projectors_inputform"->(B1Str/@Cases[orig,PL|PR,Infinity]),
   "hc_projectors_inputform"->(B1Str/@Cases[hc,PL|PR,Infinity]),
   "original_conjugation_field_inputform"->(B1Str/@Cases[orig,HoldPattern[CConj[_]],Infinity]),
   "symbolic_coupling_only_not_absolute_numerical_coefficient"->True|>;
 ,{y,{y1,y2}}];
 massTerms=Select[fterms,!FreeQ[#,MF]&];
 If[Length[massTerms]<1,B1Fail["Free action lacks MF mass term"]];
 checks=<|
   "action_success"->True,
   "both_yukawas_and_hc_isolated"->True,
   "mass_term_extracted"->True,
   "cg_names_registered_by_build"->MemberQ[Lookup[built,"AllowedInteractions",{}],"Yukawa1_GenericCG"]&&
       MemberQ[Lookup[built,"AllowedInteractions",{}],"Yukawa2_GenericCG"],
   "four_experimental_flags_zero"->AllTrue[$b1flags,Environment[#]==="0"&]|>;
 If[!AllTrue[Values[checks],TrueQ],B1Fail["Executable assembled-action contract failed: "<>B1Str[checks]]];
 nativeProjectors=Cases[{lint,lf},PL|PR,Infinity];
 <|"format"->"t3-b1-native-restricted-action-v1",
   "status"->"NativeActionTermsIsolated_PhysicalDictionaryPending",
   "model"->$b1model,"tests"->checks,
   "source_action_LFree_inputform"->B1Str[lf],
   "source_action_LInt_inputform"->B1Str[lint],
   "source_action_LUV_inputform"->B1Str[built["LUV"]],
   "mass_terms_inputform"->(B1Str/@massTerms),
   "mass_term_count"->Length[massTerms],
   "all_projectors_inputform"->(B1Str/@nativeProjectors),
   "yukawas"->rows,
   "registered_CG_symbol_names"->{"T3Y1CG","T3Y2CG"},
   "cg_component_coefficients_measured_here"->False,
   "source_gammaCC_concrete_matrix_measured"->False,
   "source_mass_flavour_matrix_general_measured"->False,
   "physical_source_certified"->False,
   "matching_or_running_performed"->False,
   "prior_process_flags"->$b1oldFlags,
   "effective_flags"->AssociationMap[Environment,$b1flags]|>
 ];
$b1res=CheckAbort[Catch[B1Run[],"B1Stop"],$Aborted];
If[!AssociationQ[$b1res],$b1res=<|"status"->"Blocked","reason"->"Aborted/non-association"|>];
If[!DirectoryQ[DirectoryName[$b1out]],CreateDirectory[DirectoryName[$b1out],CreateIntermediateDirectories->True]];
If[Quiet@Check[Export[$b1out,$b1res,"RawJSON"],$Failed]===$Failed,
 Print["Export failed"];Exit[7]];
Print[$b1model,": ",Lookup[$b1res,"status","Blocked"]];
If[Lookup[$b1res,"status",""]=!="NativeActionTermsIsolated_PhysicalDictionaryPending",Exit[6]];
Exit[0];
 ),
 "flavour-mass", (
ClearAll[FMText, FMTerms, FMCoef, FMFail, FMHash, FMRun];
FMText[x_] := ToString[x, InputForm];
FMTerms[x_] := Module[{e = Expand[x]},
  If[Head[e] === Plus, List @@ e, {e}]];
FMCoef[x_] := Times @@ Select[
  If[Head[x] === Times, List @@ x, {x}], NumberQ];
FMFail[msg_String] := Throw[
  <|"status" -> "BlockedNativeFlavourMassContract",
    "reason" -> msg, "physical_source_certified" -> False|>, "FMStop"];
FMHash[] := Module[{paths, path, file},
  paths = {"Lagrangian/model/T3ModelCatalog.wl",
    "Lagrangian/model/LagrangianBuilder.wl",
    "Lagrangian/model/T3Fields.wl",
    "Lagrangian/model/SU2Invariants.wl",
    "Lagrangian/interactions/T3Topology.wl",
    "Lagrangian/interactions/ScalarPotential.wl"};
  Association@Table[
    file = FileNameJoin[Prepend[FileNameSplit[path], $fmRoot]];
    If[!FileExistsQ[file], FMFail["Missing source file: " <> path]];
    path -> IntegerString[FileHash[file, "SHA256"], 16, 64],
    {path, paths}]];
FMRun[] := Module[{specs, rows = <||>, id, family, alpha, model, built,
    free, terms, mass, coeff, couplings, ix, fields, fieldFlavours,
    checks, sourceFile, sourceText, hashes, git},
  sourceFile = FileNameJoin[{$fmRoot, "Lagrangian", "model", "T3Fields.wl"}];
  sourceText = Import[sourceFile, "Text"];
  If[!StringContainsQ[sourceText, "T3ExperimentalFlavorMassesQ"] ||
      !StringContainsQ[sourceText, "{kind, mass, {NFlavor}}"],
    FMFail["Source no longer declares flavour-indexed mass specification"]];
  hashes = FMHash[];
  specs = {{"A_p0", "A", 0}, {"B_m1", "B", -1},
    {"C_m1", "C", -1}};
  Do[
    {id, family, alpha} = spec;
    model = T3ModelFromClass[family, alpha];
    If[!AssociationQ[model], FMFail[id <> ": model catalogue failed"]];
    built = CheckAbort[
      Check[UsingFrontEnd[BuildT3Lagrangian[model]], $Failed], $Aborted];
    If[!AssociationQ[built],
      FMFail[id <> ": Matchete did not return an action association"]];
    If[Lookup[built, "Status", ""] =!= "Success" ||
        !TrueQ[Lookup[built, "FullValidation", False]],
      FMFail[id <> ": native action did not validate with flavour masses; status=" <>
        FMText[Lookup[built, "Status", "UNAVAILABLE"]]]];
    free = built["LFree"];
    terms = FMTerms[free];
    mass = Select[terms,
      Function[t, !FreeQ[t, HoldPattern[Coupling[MF, ___]]]]];
    If[Length[mass] =!= 1,
      FMFail[id <> ": expected one canonical MF mass monomial; found " <>
        ToString[Length[mass]]]];
    coeff = FMCoef[First[mass]];
    If[coeff =!= If[id === "A_p0", -1, -1/2],
      FMFail[id <> ": unexpected Dirac/Majorana mass coefficient " <>
        FMText[coeff]]];
    couplings = Cases[First[mass],
      HoldPattern[Coupling[MF, inds_List, ___]] :> inds, Infinity];
    If[Length[couplings] =!= 1 || Length[First[couplings]] =!= 1 ||
        !MatchQ[First[couplings][[1]], HoldPattern[Index[_, NFlavor]]],
      FMFail[id <> ": MF is not an exactly one-index flavour mass; coupling=" <>
        FMText[couplings]]];
    ix = First[couplings][[1]];
    fields = Cases[First[mass],
      HoldPattern[Field[NewFermion, Fermion, inds_List, derivs_List]] :> inds,
      Infinity];
    If[Length[fields] =!= 2,
      FMFail[id <> ": mass term does not contain two fermion field factors"]];
    fieldFlavours = Cases[#, HoldPattern[Index[_, NFlavor]], Infinity] & /@ fields;
    If[!AllTrue[fieldFlavours, # === {ix} &],
      FMFail[id <> ": MF index is not the same as BOTH fermion-flavour indices"]];
    checks = <|
      "native_action_accepted" -> True,
      "exactly_one_MF_mass_monomial" -> True,
      "correct_Dirac_or_Majorana_mass_coefficient" -> True,
      "MF_has_exactly_one_NFlavor_index" -> True,
      "both_fermion_fields_share_MF_flavour_index" -> True,
      "other_three_experimental_flags_disabled" ->
        AllTrue[Take[$fmFlags, 3], Environment[#] === "0" &],
      "flavour_mass_flag_enabled" ->
        Environment[Last[$fmFlags]] === "1"|>;
    If[!AllTrue[Values[checks], TrueQ],
      FMFail[id <> ": executable checks failed"]];
    rows[id] = <|
      "checks" -> checks,
      "mass_prefactor" -> FMText[coeff],
      "mass_term_inputform" -> FMText[First[mass]],
      "mass_coupling_index_inputform" -> FMText[ix],
      "source_MF_is_one_symbol_with_index_not_a_general_flavour_matrix" -> True,
      "diagonal_mass_eigenvalue_interpretation_native" -> True,
      "three_numeric_MF_values_assigned_inside_Matchete" -> False|>;
    Print[id, ": flavour-indexed MF native action VERIFIED (", FMText[coeff], ")"];
    , {spec, specs}];
  git = Quiet@Check[RunProcess[{"git", "-C", $fmRoot, "rev-parse", "HEAD"},
    "StandardOutput"], "UNAVAILABLE"];
  <|
    "format" -> "t3-b1-live-native-flavour-diagonal-mass-contract-v1",
    "status" -> "NativeThreeModelFlavourMassActionAccepted",
    "models" -> rows, "source_sha256" -> hashes,
    "local_git_head" -> StringTrim[git],
    "experimental_flags_prior" -> $fmPrior,
    "experimental_flags_effective" -> AssociationMap[Environment, $fmFlags],
    "general_offdiagonal_MF_matrix_certified" -> False,
    "three_numeric_MF_values_assigned_inside_Matchete" -> False,
    "benchmark_MF_diagonal_extension_supported_by_native_action_form" -> True,
    "installed_GammaCC_numerical_phase_measured" -> False,
    "absolute_cross_package_spinor_phase_certified" -> False,
    "matching_or_running_performed" -> False,
    "physical_source_certified" -> False,
    "certified_models" -> 0|>
];
$fmResult = CheckAbort[Catch[FMRun[], "FMStop"], $Aborted];
If[!AssociationQ[$fmResult],
  $fmResult = <|"status" -> "BlockedNativeFlavourMassContract",
    "reason" -> "Matchete evaluation aborted/non-association",
    "physical_source_certified" -> False|>];
If[!DirectoryQ[DirectoryName[$fmOut]],
  CreateDirectory[DirectoryName[$fmOut], CreateIntermediateDirectories -> True]];
If[Quiet@Check[Export[$fmOut, $fmResult, "RawJSON"], $Failed] === $Failed,
  Print["BLOCKED: unable to export JSON witness"]; Exit[7]];
Print["Witness: ", $fmOut];
Print["Status: ", Lookup[$fmResult, "status", "Blocked"]];
If[Lookup[$fmResult, "status", ""] =!= "NativeThreeModelFlavourMassActionAccepted",
  Print["Reason: ", Lookup[$fmResult, "reason", "unknown"]]; Exit[6]];
Print["Flavour diagonal MF action: 3/3 ACCEPTED; no EFT, no source changes"];
Print["Numerical MF substitution not performed; physical certification: 0/16"];
Exit[0];
 ),
 "spinor", (
ClearAll[BCFail, BCText, BCTerms, BCNumber, BCPick, BCRun, BCSourceHashes];
BCFail[msg_String] := Throw[<|"status" -> "blocked", "reason" -> msg|>, "BCStop"];
BCText[x_] := ToString[x, InputForm];
BCTerms[e_, strings_List] := Select[
  If[Head[Expand[e]] === Plus, List @@ Expand[e], {Expand[e]}],
  Function[t, With[{s = BCText[t]}, AllTrue[strings, StringContainsQ[s, #] &]]]];
BCNumber[t_] := Times @@ Select[If[Head[t] === Times, List @@ t, {t}], NumberQ];
BCPick[e_, tokens_List, n_Integer, expected_List] := Module[{items, coeff},
 items = BCTerms[e, tokens]; coeff = BCNumber /@ items;
 If[Length[items] =!= n || coeff =!= expected,
  BCFail["Unexpected native terms for " <> BCText[tokens] <> ": coefficients=" <> BCText[coeff]]];
 <|"coefficients" -> (BCText /@ coeff), "native_terms_inputform" -> (BCText /@ items)|>];
BCSourceHashes[] := Module[{paths, f},
 paths = {"Lagrangian/model/T3ModelCatalog.wl", "Lagrangian/model/LagrangianBuilder.wl",
   "Lagrangian/model/T3Fields.wl", "Lagrangian/model/SU2Invariants.wl",
   "Lagrangian/interactions/T3Topology.wl", "Lagrangian/interactions/ScalarPotential.wl"};
 Association@Table[
   f = FileNameJoin[Prepend[FileNameSplit[path], $bcRoot]];
   If[!FileExistsQ[f], BCFail["Required source missing: " <> path]];
   path -> IntegerString[FileHash[f, "SHA256"], 16, 64], {path, paths}]];
BCRun[] := Module[{cases = <||>, specs, id, family, alpha, built, lf, lint,
  y1orig, y2orig, y1hc, y2hc, mass, checks, sample, explicit4, sym, gamma,
  sources, gith, frc, info},
 specs = {{"A_p0", "A", 0}, {"B_m1", "B", -1}, {"C_m1", "C", -1}};
 Do[
  {id, family, alpha} = entry;
  built = CheckAbort[Check[UsingFrontEnd[BuildT3Lagrangian[T3ModelFromClass[family, alpha]]],
    $Failed], $Aborted];
  If[!AssociationQ[built] || Lookup[built, "Status", ""] =!= "Success" ||
      !TrueQ[Lookup[built, "FullValidation", False]],
    BCFail["Native validated action unavailable: " <> id]];
  lf = built["LFree"]; lint = built["LInt"];
  y1orig = BCPick[lint, {"Coupling[y1,", "CG[T3Y1CG,"}, 1, {1}];
  y2orig = BCPick[lint, {"Coupling[y2,", "CG[T3Y2CG,"}, 1, {1}];
  y1hc = BCPick[lint, {"Bar[Coupling[y1,", "CG[Bar[T3Y1CG],"}, 1, {1}];
  y2hc = BCPick[lint, {"Bar[Coupling[y2,", "CG[Bar[T3Y2CG],"}, 1, {1}];
  mass = BCPick[lf, {"Coupling[MF,", "NewFermion"}, 1,
    If[id === "A_p0", {-1}, {-1/2}]];
  checks = <|
    "native_assembled_action_validated" -> True,
    "yukawa_original_and_hc_each_plus_one" -> True,
    "dirac_versus_majorana_mass_prefactor" -> True,
    "y1_original_has_GammaCC" -> If[id === "A_p0",
      StringContainsQ[First[y1orig["native_terms_inputform"]], "GammaCC"],
      !StringContainsQ[First[y1orig["native_terms_inputform"]], "GammaCC"]],
    "y1_hc_GammaCC_placement" -> If[id === "A_p0",
      StringContainsQ[First[y1hc["native_terms_inputform"]], "GammaCC"],
      StringContainsQ[First[y1hc["native_terms_inputform"]], "GammaCC"]],
    "y2_original_without_GammaCC" -> !StringContainsQ[
      First[y2orig["native_terms_inputform"]], "GammaCC"],
    "majorana_mass_has_GammaCC" -> If[id === "A_p0", True,
      StringContainsQ[First[mass["native_terms_inputform"]], "GammaCC"]],
    "restricted_flags_zero" -> AllTrue[$bcFlags, Environment[#] === "0" &]
    |>;
  If[!AllTrue[Values[checks], TrueQ], BCFail["Native spinor-operator check failed: " <> id <> " " <> BCText[checks]]];
  cases[id] = <|"native_action_passed" -> True, "mass" -> mass,
    "y1_original" -> y1orig, "y2_original" -> y2orig,
    "y1_hc" -> y1hc, "y2_hc" -> y2hc,
    "projector_strings" -> (BCText /@ Cases[{lf, lint}, HoldPattern[DiracProduct[Proj[_]]], Infinity]),
    "checks" -> checks|>;
 , {entry, specs}];
 (* CRITICAL: GammaCC is normally an abstract Clifford-algebra object,
    NOT an installed concrete four-by-four matrix. Do not infer a matrix
    phase from an empty OwnValues or a textbook choice of C. *)
 sym = GammaCC;
 explicit4 = MatrixQ[sym, NumericQ] && Dimensions[sym] === {4, 4};
 gamma = <|
   "symbol" -> BCText[Unevaluated[GammaCC]],
   "symbol_context" -> Context[GammaCC],
   "own_values_count" -> Length[OwnValues[GammaCC]],
   "down_values_count" -> Length[DownValues[GammaCC]],
   "up_values_count" -> Length[UpValues[GammaCC]],
   "explicit_numeric_4x4_exposed" -> TrueQ[explicit4],
   "installed_absolute_phase_established" -> False,
   "note" -> "Matchete symbolic GammaCC identities are not a numerical representation/phase."|>;
 frc = Names["*`FeynmanRules"];
 info = <|"feynman_rules_symbol_names" -> frc,
   "feynman_rules_called" -> False,
   "reason" -> "Capability is recorded; no undocumented call is treated as phase proof."|>;
 sources = BCSourceHashes[];
 gith = Quiet@Check[RunProcess[{"git", "-C", $bcRoot, "rev-parse", "HEAD"}, "StandardOutput"], "UNAVAILABLE"];
 <|"format" -> "t3-b1-native-spinor-convention-v1",
  "status" -> "LiveNativeB1SpinorOperatorsAudited_AbsoluteGammaCCPhaseUnresolved",
  "models" -> cases, "source_sha256" -> sources, "source_git_head" -> StringTrim[gith],
  "restricted_environment" -> <|"prior" -> $bcPrior,
    "effective" -> AssociationMap[Environment, $bcFlags]|>,
  "installed_gammaCC" -> gamma, "optional_feynman_rules_capability" -> info,
  "matchete_native_relative_sign_from_concrete_spinors_measured" -> False,
  "chosen_Weyl_convention_derived_in_this_script" -> False,
  "physical_source_certified" -> False,
  "matching_or_running_performed" -> False|>
];
$bcResult = CheckAbort[Catch[BCRun[], "BCStop"], $Aborted];
If[!AssociationQ[$bcResult] || Lookup[$bcResult, "status", ""] =!=
  "LiveNativeB1SpinorOperatorsAudited_AbsoluteGammaCCPhaseUnresolved",
 Print["BLOCKED: ", If[AssociationQ[$bcResult], Lookup[$bcResult, "reason", "native failure"], "abort"]]; Exit[5]];
If[!DirectoryQ[DirectoryName[$bcOut]],
 CreateDirectory[DirectoryName[$bcOut], CreateIntermediateDirectories -> True]];
If[Quiet@Check[Export[$bcOut, $bcResult, "RawJSON"], $Failed] === $Failed,
 Print["BLOCKED: JSON export failed"]; Exit[6]];
Print["A_+0, B_-1, C_-1: live native spinor operator and mass-factor checks PASSED"];
Print["GammaCC concrete 4x4 exposed: ", $bcResult["installed_gammaCC", "explicit_numeric_4x4_exposed"]];
Print["Absolute native GammaCC phase: UNRESOLVED (not inferred from chosen Weyl basis)"];
Print["Witness: ", $bcOut];
Print["Physical source-certified: 0/16"];
Exit[0];
 ),
 "ade-action", (
ClearAll[BDFail,BDText,BDTerms,BDSelect,BDNumber,BDCheckTerms,BDGetTensor,
  BDPayload,BDHashes,BDMain];
BDFail[s_String]:=Throw[<|"status"->"BLOCKED","reason"->s|>,"BDAbort"];
BDText[x_]:=ToString[x,InputForm];
BDTerms[x_]:=Module[{e=Expand[x]},If[Head[e]===Plus,List@@e,{e}]];
BDSelect[e_,tokens_List]:=Select[BDTerms[e],With[{s=BDText[#]},
    AllTrue[tokens,StringContainsQ[s,#]&]]&];
BDNumber[t_]:=Module[{parts=If[Head[t]===Times,List@@t,{t}]},
 Times@@Select[parts,NumberQ]];
BDCheckTerms[e_,tokens_List,expected_List]:=Module[{terms,nums},
 terms=BDSelect[e,tokens];nums=BDNumber/@terms;
 If[Sort[nums]=!=Sort[expected],
   BDFail["Native action coefficient/count changed for "<>BDText[tokens]<>
      "; got "<>BDText[nums]<>" instead of "<>BDText[expected]]];
 <|"count"->Length[terms],"prefactors"->(BDText/@nums),
   "terms_inputform"->(BDText/@terms)|>
];
BDGetTensor[name_Symbol,expectedDims_List]:=Module[{a,rr},
 rr=CheckAbort[Quiet@Check[GetCGTensor[name],$Failed],$Aborted];
 If[rr===$Failed||rr===$Aborted,BDFail["GetCGTensor failed: "<>SymbolName[name]]];
 a=If[Head[rr]===SparseArray,Normal[rr],rr];
 If[Dimensions[a]=!=expectedDims||
    !AllTrue[Flatten[a],TrueQ[NumericQ[FullSimplify[#]]]&],
   BDFail["Native tensor shape/numeric failure: "<>SymbolName[name]<>
       " expected "<>BDText[expectedDims]<>" got "<>BDText[Dimensions[a]]]];
 a
];
BDPayload[t_]:=<|"shape"->Dimensions[t],
 "real_flat"->(N[Re[#],17]&/@Flatten[t]),
 "imag_flat"->(N[Im[#],17]&/@Flatten[t])|>;
BDHashes[]:=Association@Table[
 With[{f=FileNameJoin[Prepend[FileNameSplit[p],$bdRoot]]},
  If[!FileExistsQ[f],BDFail["Missing source: "<>p]];
  p->IntegerString[FileHash[f,"SHA256"],16,64]],
 {p,{"Lagrangian/model/T3ModelCatalog.wl",
      "Lagrangian/model/T3Fields.wl",
      "Lagrangian/model/SU2Invariants.wl",
      "Lagrangian/model/LagrangianBuilder.wl",
      "Lagrangian/interactions/T3Topology.wl",
      "Lagrangian/interactions/ScalarPotential.wl"}}];
BDMain[]:=Module[{spec,model,build,lf,lint,d1,d2,df,alp,
  mass,action=<||>,tn=<||>,q,ks,name,tens,expDims,massString,
  y1o,y2o,y1h,y2h,cm,checks,kin1,kin2,repoHead},
 spec=$bdCases[$bdLabel];model=T3ModelFromClass@@spec;
 If[!AssociationQ[model],BDFail["T3 catalog failed for model"]];
 {d1,d2,df,alp}={model["Scalar1","SU2"],model["Scalar2","SU2"],
                   model["Fermion","SU2"],spec[[2]]};
 If[df=!=2||!MemberQ[{1,3},d1]||!MemberQ[{1,3},d2],
  BDFail["Unexpected native Dirac representations"]];
 build=CheckAbort[Check[UsingFrontEnd[BuildT3Lagrangian[model]],$Failed],$Aborted];
 If[!AssociationQ[build]||Lookup[build,"Status",""]=!="Success"||
    !TrueQ[Lookup[build,"FullValidation",False]],
  BDFail["Live UV Matchete CheckLagrangian not successful"]];
 lf=build["LFree"];lint=build["LInt"];
 action["scalar1_mass"]=BDCheckTerms[lf,{"Coupling[MS1,","^2","NewScalar1"},{-1}];
 action["scalar2_mass"]=BDCheckTerms[lf,{"Coupling[MS2,","^2","NewScalar2"},{-1}];
 action["fermion_mass"]=BDCheckTerms[lf,{"Coupling[MF,","NewFermion"},{-1}];
 massString=First[action["fermion_mass"]["terms_inputform"]];
 If[!StringContainsQ[massString,"Coupling[MF, {Index["]||
    !StringContainsQ[massString,"NFlavor"]||
    StringCount[massString,"NFlavor"]<3||
    !StringContainsQ[massString,"NCM[Bar["]||
    StringContainsQ[massString,"GammaCC"],
  BDFail["Native diagonal flavour-indexed DIRAC mass monomial failed"]];
 (* Yukawa: original/H.c. should be one each, with literal +1 coefficient. *)
 Do[
  name=SymbolName[y];
  action[name<>"_original"]=BDCheckTerms[lint,{"Coupling["<>name<>",","CG[T3Y"<>StringTake[name,-1]<>"CG,"},{1}];
  action[name<>"_hc"]=BDCheckTerms[lint,{"Bar[Coupling["<>name<>",","CG[Bar[T3Y"<>StringTake[name,-1]<>"CG],"},{1}];
 ,{y,{y1,y2}}];
 y1o=First[action["y1_original"]["terms_inputform"]];
 y2o=First[action["y2_original"]["terms_inputform"]];
 y1h=First[action["y1_hc"]["terms_inputform"]];
 y2h=First[action["y2_hc"]["terms_inputform"]];
 If[!StringContainsQ[y1o,"GammaCC"]||StringContainsQ[y2o,"GammaCC"]||
    !StringContainsQ[y1h,"GammaCC"]||!StringContainsQ[y2h,"GammaCC"]||
    !StringContainsQ[y1o,"Proj[1]"]||!StringContainsQ[y2o,"Proj[1]"]||
    !StringContainsQ[y1h,"Proj[-1]"]||!StringContainsQ[y2h,"Proj[-1]"],
  BDFail["Native y1/y2 GammaCC, projector, H.c. orientation failed"]];
 action["mix_original"]=BDCheckTerms[lint,{"Coupling[lambdaT3,","CG[T3MixCG,"},{1}];
 action["mix_hc"]=BDCheckTerms[lint,{"Bar[Coupling[lambdaT3,","CG[Bar[T3MixCG],"},{1}];
 (* Verify all portal invariants including their H.c.-expanded action factors. *)
 Do[
  ks=If[If[which===1,d1,d2]===1,1,2];
  Do[
   name="T3HiggsPortal"<>ToString[which]<>"CGInv"<>ToString[k];
   action["portal"<>ToString[which]<>"_Inv"<>ToString[k]]=
     BDCheckTerms[lint,{"Coupling[lambdaH"<>ToString[which]<>"Inv"<>ToString[k]<>",",
                        "CG["<>name<>","},
                      If[ks===1&&If[which===1,d1,d2]===1,{1},{1/2,1/2}]];
  ,{k,ks}];
 ,{which,{1,2}}];
 kin1=Select[BDSelect[lf,{"NewScalar1","Lorentz"}],
    !StringContainsQ[BDText[#],"Coupling[MS1,"]&];
 kin2=Select[BDSelect[lf,{"NewScalar2","Lorentz"}],
    !StringContainsQ[BDText[#],"Coupling[MS2,"]&];
 If[Length[kin1]=!=1||Length[kin2]=!=1||
    BDNumber[First[kin1]]=!=1||BDNumber[First[kin2]]=!=1,
  BDFail["Live scalar kinetic normalisation missing or not +1"]];
 (* Native tensors: dims omit SU(2) singlets; Python only inserts singleton axes. *)
 tn["T3Y1CG"]=BDPayload[BDGetTensor[T3Y1CG,DeleteCases[{2,df,d1},1]]];
 tn["T3Y2CG"]=BDPayload[BDGetTensor[T3Y2CG,DeleteCases[{2,df,d2},1]]];
 tn["T3MixCG"]=BDPayload[BDGetTensor[T3MixCG,DeleteCases[{2,2,d1,d2},1]]];
 Do[
  ks=If[If[which===1,d1,d2]===1,1,2];
  Do[
    name="T3HiggsPortal"<>ToString[which]<>"CGInv"<>ToString[k];
    expDims=DeleteCases[{2,2,If[which===1,d1,d2],If[which===1,d1,d2]},1];
    tn[name]=BDPayload[BDGetTensor[Symbol[name],expDims]];
   ,{k,ks}];
  ,{which,{1,2}}];
 checks=<|
  "restricted_general_flags_zero"->AllTrue[Take[$bdFlags,3],Environment[#]==="0"&],
  "indexed_diagonal_flavour_mass_optin_one"->(Environment[Last[$bdFlags]]==="1"),
  "full_native_Matchete_action_validated"->True,
  "exact_Dirac_MF_mass_and_flavour_indices"->True,
  "both_source_Yukawas_original_HC_chirality"->True,
  "native_source_scalar_Hessian_terms_extracted"->True,
  "full_portal_invariant_family_extracted"->True,
  "canonical_scalar_kinetic_coefficients_plus_one"->True|>;
 If[!AllTrue[Values[checks],TrueQ],BDFail["Internal native checks failed"]];
 repoHead=Quiet@Check[StringTrim[RunProcess[{"git","-C",$bdRoot,"rev-parse","HEAD"},"StandardOutput"]],"UNAVAILABLE"];
 <|"format"->"t3-track-b-ade-native-action-v1",
 "status"->"NativeRestrictedADEActionExtracted","model"->$bdLabel,
 "dimensions_alpha"->{d1,d2,df,alp},
 "hypercharges_inputform"-><|"S1"->BDText[model["Scalar1","Y"]],
   "S2"->BDText[model["Scalar2","Y"]],"F"->BDText[model["Fermion","Y"]]|>,
 "source_git_head"->repoHead,"source_sha256"->BDHashes[],
 "native_matchete_checked_lagrangian"->True,"checks"->checks,
 "native_action"-><|"fermion_mass_coefficient"->"-1",
  "flavour_mass_indexed"->True,"assembled_native_terms"->action,
  "scalar_kinetic_terms"->(BDText/@Join[kin1,kin2])|>,
 "native_tensors"->tn,
 "native_cartesian_triplet_T3_convention"->"generator matrix must be separately reviewed",
 "absolute_installed_Matchete_GammaCC_phase_measured"->False,
 "physical_source_certified"->False,"matching_RGE_EFT_executed"->False,
 "experimental_flags_prior"->$bdBefore,
 "experimental_flags_effective"->AssociationMap[Environment,$bdFlags]|>
];
$bdResult=CheckAbort[Catch[BDMain[],"BDAbort"],$Aborted];
If[!AssociationQ[$bdResult],
 Print["BLOCKED: native Mathematica abort or invalid result"];Exit[7]];
If[!DirectoryQ[DirectoryName[$bdOut]],
 CreateDirectory[DirectoryName[$bdOut],CreateIntermediateDirectories->True]];
If[Quiet@Check[Export[$bdOut,$bdResult,"RawJSON"],$Failed]===$Failed,
 Print["BLOCKED: JSON export failed"];Exit[8]];
Print[$bdLabel,": ",Lookup[$bdResult,"status","BLOCKED"]," -> ",$bdOut];
If[Lookup[$bdResult,"status",""]=!="NativeRestrictedADEActionExtracted",Exit[6]];
Exit[0];
 )
];

Exit[2];
