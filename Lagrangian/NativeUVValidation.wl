(* Native Matchete UV evidence driver. One fresh kernel per mode.
   wolframscript -file NativeUVValidation.wl MODE OUTPUT.json [FAMILY alphaTag]
   cg, extra-cg, z2: model required; spinor: fixed A(0).
   This driver is diagnostic: no Match[], no RGEs, no common-basis certificate.
*)
ClearAll["Global`*"];
$T3DiagnosticArgs=Rest[$ScriptCommandLine];
If[Length[$T3DiagnosticArgs]<2,Print["Mode and output required"];Exit[2]];
$T3DiagnosticMode=First[$T3DiagnosticArgs];
If[!MemberQ[{"cg","extra-cg","z2","spinor"},$T3DiagnosticMode] ||
   Length[$T3DiagnosticArgs]=!=If[$T3DiagnosticMode==="spinor",2,4],
  Print["Usage: cg|extra-cg|z2|spinor OUTPUT.json [FAMILY alphaTag]"];Exit[2]];
$T3DiagnosticOut=ExpandFileName[$T3DiagnosticArgs[[2]]];
If[$T3DiagnosticMode==="spinor",
  $T3DiagnosticFamily="A";$T3DiagnosticTag="p0",
  $T3DiagnosticFamily=ToUpperCase[$T3DiagnosticArgs[[3]]];
  $T3DiagnosticTag=$T3DiagnosticArgs[[4]]
];
If[!MemberQ[{"A","B","C","D","E"},$T3DiagnosticFamily] ||
   !StringMatchQ[$T3DiagnosticTag,("m"|"p")~~DigitCharacter..],
   Print["Invalid model arguments"];Exit[2]];
If[$T3DiagnosticMode==="extra-cg" &&
   (!MemberQ[{"A","D","E"},$T3DiagnosticFamily] ||
    !MemberQ[{"m2","p0"},$T3DiagnosticTag]),
   Print["Extra Yukawa unavailable for this model"];Exit[2]];
$T3DiagnosticAlpha=If[StringStartsQ[$T3DiagnosticTag,"m"],-1,1]*
  ToExpression[StringDrop[$T3DiagnosticTag,1]];
$T3DiagnosticModel=$T3DiagnosticFamily<>"_"<>$T3DiagnosticTag;
$T3DiagnosticDir=DirectoryName@ExpandFileName[$InputFileName];
$T3DiagnosticFlags={"T3_EXPERIMENTAL_GENERAL_FERMIONS",
  "T3_EXPERIMENTAL_FLAVOR_MASSES","T3_EXPERIMENTAL_GENERAL_QUARTICS"};
If[!AllTrue[$T3DiagnosticFlags,Environment[#]==="1"&] ||
    Environment["T3_EXPERIMENTAL_GENERAL_QUADRATICS"]==="1",
  Print["Require general fermion/flavour/quartic flags=1 and quadratics=0"];Exit[2]];
(* Load the package before the parser sees its unqualified public symbols. *)
$T3DiagnosticLoad=CheckAbort[Check[UsingFrontEnd[Needs["Matchete`"];True],$Failed],$Aborted];
If[$T3DiagnosticLoad=!=True,Print["Matchete load failed"];Exit[3]];
Get[FileNameJoin[{$T3DiagnosticDir,"model","T3ModelCatalog.wl"}]];
Get[FileNameJoin[{$T3DiagnosticDir,"model","LagrangianBuilder.wl"}]];

T3DiagnosticCG[name_Symbol,expected_List,interaction_,fail_] := Module[
  {raw,arr,shape,flat,examples},
  If[FreeQ[interaction,HoldPattern[CG[name,_List]]],
    fail[SymbolName[name]<>" absent from assembled interaction expression"]];
  raw=CheckAbort[Quiet@Check[GetCGTensor[name],$Failed],$Aborted];
  If[raw===$Failed || raw===$Aborted,
    fail["GetCGTensor unavailable for "<>SymbolName[name]]];
  arr=If[Head[raw]===SparseArray,Normal[raw],raw];
  shape=Dimensions[arr];
  If[shape=!=expected,
    fail["Unexpected "<>SymbolName[name]<>" tensor dimensions "<>
      ToString[shape,InputForm]<>" expected "<>ToString[expected,InputForm]]];
  flat=Flatten[arr];
  If[Length[flat]=!=Times@@expected ||
     !AllTrue[flat,TrueQ[NumericQ[FullSimplify[#]]]&],
    fail["Non-numeric or incomplete "<>SymbolName[name]<>" tensor"]];
  If[!AnyTrue[flat,!TrueQ[PossibleZeroQ[#]]&],
    fail["Identically zero "<>SymbolName[name]<>" tensor"]];
  <|"symbol"->SymbolName[name],"dimensions"->shape,
    "tensor_accessor"->"Matchete`GetCGTensor",
    "source"->"live registered Matchete CG",
    "components_inputform"->(ToString[FullSimplify[#],InputForm]&/@flat),
    "component_count"->Length[flat],
    "registered_in_assembled_interaction"->True|>
];

If[$T3DiagnosticMode==="cg",
  $T3NBOut=$T3DiagnosticOut;$T3NBClass=$T3DiagnosticFamily;
  $T3NBAlpha=$T3DiagnosticAlpha;$T3NBModel=$T3DiagnosticModel;
  ClearAll[T3NBError,T3NBString,T3NBTensor,T3NBExecute];
  T3NBError[msg_String]:=Throw[<|"status"->"NativeRegisteredCGExtractionFailed",
     "error"->msg|>,"T3NBError"];
  T3NBString[x_]:=ToString[x,InputForm];
  T3NBTensor[name_Symbol,expected_List,interaction_] :=
    T3DiagnosticCG[name,expected,interaction,T3NBError];
  T3NBExecute[]:=Module[
    {model,d1,d2,dF,built,syms,names,dims,rows,indexed,flavourMass,counts},
    model=T3ModelFromClass[$T3NBClass,$T3NBAlpha];
    If[!AssociationQ[model],T3NBError["Unknown T3 model"]];
    {d1,d2,dF}={model["Scalar1","SU2"],model["Scalar2","SU2"],
       model["Fermion","SU2"]};
    built=BuildT3Lagrangian[model];
    If[!AssociationQ[built] || Lookup[built,"Status",""]=!="Success" ||
       !TrueQ[Lookup[built,"FullValidation",False]],
      T3NBError["Matchete Lagrangian builder did not return Success"]];
    indexed=DeleteDuplicates@Cases[built["LFree"],
      HoldPattern[Coupling[n_,ids_List,___]]/;n===MF:>ids,Infinity];
    flavourMass=indexed=!={} &&
      AllTrue[indexed,MatchQ[#,{Index[_,NFlavor]}]&];
    If[!flavourMass,T3NBError["Flavour indexed MF absent from free sector"]];
    names={"Yukawa1","Yukawa2","TopologyHHSS"};
    syms={T3Y1CG,T3Y2CG,T3MixCG};
    dims={Select[{2,dF,d1},#>1&],Select[{2,dF,d2},#>1&],
      Select[{2,2,d1,d2},#>1&]};
    rows=AssociationThread[names,MapThread[T3NBTensor[#1,#2,built["LInt"]]&, 
        {syms,dims}]];
    If[!AllTrue[Values[rows],AssociationQ],T3NBError["Incomplete CG records"]];
    <|"status"->"LiveRegisteredBaselineCGsCaptured",
      "model"->$T3NBModel,
      "dimensions"->{d1,d2,dF},"alpha"->$T3NBAlpha,
      "native_tensors"->rows,
      "full_matchete_check_passed"->True,
      "indexed_flavour_mf"->True,
      "quartics_included"->Lookup[built,"AdditionalQuarticsIncluded",-1],
      "extra_yukawas_included"->Lookup[built,"AdditionalYukawasIncluded",-1],
      "rgbeta_component_basis_aligned"->False,
      "signed_physical_coupling_map_certified"->False,
      "matching_performed"->False|>
  ];
  $T3NBRun=CheckAbort[
    Check[UsingFrontEnd[Catch[T3NBExecute[],"T3NBError"]],$Failed],
    $Aborted];
  If[!AssociationQ[$T3NBRun],$T3NBRun=<|"status"->"WolframKernelFailed"|>];
  If[!DirectoryQ[DirectoryName[$T3NBOut]],
   CreateDirectory[DirectoryName[$T3NBOut],CreateIntermediateDirectories->True]];
  $T3NBReport=Join[<|"format"->"t3-workstream-a-live-baseline-cg-v1",
    "model"->$T3NBModel|>,$T3NBRun];
  $T3NBWrite=Quiet@Check[Export[$T3NBOut,$T3NBReport,"RawJSON"],$Failed];
  If[$T3NBWrite===$Failed,Print["Could not write report"];Exit[7]];
  Print[$T3NBModel,": ",Lookup[$T3NBReport,"status","Missing"]];
  If[Lookup[$T3NBReport,"status",""]=!="LiveRegisteredBaselineCGsCaptured",Exit[6]];
  Exit[0];
];

If[$T3DiagnosticMode==="extra-cg",
  out=$T3DiagnosticOut;cls=$T3DiagnosticFamily;
  alpha=$T3DiagnosticAlpha;label=$T3DiagnosticModel;
  ClearAll[WardCGRead, WardCGFail, WardCGRun];
  WardCGFail[msg_String] := Throw[<|"status" -> "ExtraCGExtractionBlocked", "reason" -> msg|>, "WardCGStop"];
  WardCGRead[name_Symbol,dims_List,interaction_] :=
    KeyDrop[T3DiagnosticCG[name,dims,interaction,WardCGFail],{"source","component_count"}];
  WardCGRun[] := Module[{model, built, df, ds, which, cBase, cExtra, cdims,
                          baseline, extra, same},
   model = T3ModelFromClass[cls, alpha];
   If[!AssociationQ[model], WardCGFail["Model construction failed"]];
   built = CheckAbort[Check[UsingFrontEnd[BuildT3Lagrangian[model]], $Failed], $Aborted];
   If[!AssociationQ[built] || Lookup[built, "Status", ""] =!= "Success" ||
      !TrueQ[Lookup[built, "FullValidation", False]] ||
      Lookup[built, "AdditionalYukawasIncluded", 0] =!= 1,
    WardCGFail["Matchete full build did not accept exactly one extra Yukawa"]];
   which = If[alpha === 0, 1, 2];
   df = model["Fermion", "SU2"];
   ds = model[If[which === 1, "Scalar1", "Scalar2"], "SU2"];
   cdims = Select[{2, df, ds}, # > 1 &];
   cBase = If[which === 1, T3Y1CG, T3Y2CG];
   cExtra = If[which === 1, T3Y1ConjCG, T3Y2ConjCG];
   baseline = WardCGRead[cBase, cdims, built["LInt"]];
   extra = WardCGRead[cExtra, cdims, built["LInt"]];
   same = TrueQ[And @@ MapThread[TrueQ[FullSimplify[#1 - #2 == 0]] &,
     {Flatten[If[Head[GetCGTensor[cBase]] === SparseArray,
       Normal[GetCGTensor[cBase]], GetCGTensor[cBase]]],
      Flatten[If[Head[GetCGTensor[cExtra]] === SparseArray,
       Normal[GetCGTensor[cExtra]], GetCGTensor[cExtra]]]}]];
   (* This is a test of native tensor EQUALITY, not a statement about the
      equality of the complex-scalar interactions or their physical couplings. *)
   <|"status" -> If[same, "LiveExtraCGEqualityVerified", "LiveExtraCGNotEqualToBaseline"],
     "model" -> label, "alpha" -> alpha, "dimensions" -> {2, df, ds},
     "extra_yukawa" -> If[which === 1, "y1Conj", "y2Conj"],
     "baseline_yukawa" -> If[which === 1, "Yukawa1", "Yukawa2"],
     "baseline_tensor" -> baseline, "extra_tensor" -> extra,
     "extra_equals_baseline_components_exactly" -> same,
     "full_matchete_check_passed" -> True,
     "physical_matchete_rgbeta_normalization_certified" -> False,
     "production_modified" -> False|>
  ];
  result = CheckAbort[Catch[WardCGRun[], "WardCGStop"], $Aborted];
  If[!AssociationQ[result], result = <|"status" -> "ExtraCGExtractionBlocked",
   "reason" -> "Wolfram evaluation failed or aborted"|>];
  result = Join[<|"format" -> "t3-live-extra-yukawa-cg-v1", "model" -> label|>, result];
  If[!DirectoryQ[DirectoryName[out]],
   CreateDirectory[DirectoryName[out], CreateIntermediateDirectories -> True]];
  If[Quiet@Check[Export[out, result, "RawJSON"], $Failed] === $Failed,
   Print["Failed to write ", out]; Exit[7]];
  Print[label, ": ", result["status"]];
  If[result["status"] =!= "LiveExtraCGEqualityVerified", Exit[6]];
  Exit[0];
];

If[$T3DiagnosticMode==="z2",
  $T3ZAOut=$T3DiagnosticOut;$T3ZAFamily=$T3DiagnosticFamily;
  $T3ZAAlpha=$T3DiagnosticAlpha;$T3ZAModel=$T3DiagnosticModel;
  T3ZATerms[expr_] := Module[{expanded=Expand[expr]},
    If[Head[expanded]===Plus,List@@expanded,{expanded}]
  ];
  (* Position/ancestor-based counting is necessary for SU(2) singlet powers.
     Mathematica canonicalises S^4 as Power[Field[...],4], so counting the
     Field[...] node once falsely labels the term Z2-odd.  This occurs
     specifically in the neutral-singlet A(0) and D(-2) quartic sectors.
     Count one factor per field with a multiplicity from EVERY positive-integer
     Power ancestor, including powers of Bar[Field[...]].  Negative/fractional
     field powers are not renormalizable monomials and fail this audit closed. *)
  T3ZABSMPositions[term_] := Position[
    term,
    HoldPattern[Field[name_Symbol, ___]] /;
      MemberQ[{NewFermion, NewScalar1, NewScalar2}, name],
    {0, Infinity}
  ];
  T3ZAAncestorPowerInfo[term_, pos_List] := Module[
    {weight=1, bad=False, parent, exponent},
    Do[
      parent=Extract[term, Take[pos,k]];
      If[Head[parent]===Power,
        exponent=parent[[2]];
        If[IntegerQ[exponent] && exponent>0,
          weight*=exponent,
          bad=True
        ];
      ],
      {k,0,Length[pos]-1}
    ];
    If[bad, Missing["UnsupportedFieldPower"], weight]
  ];
  T3ZABSMFieldData[term_] := Module[
    {positions=T3ZABSMPositions[term], name, weight},
    Table[
      name=SymbolName[Extract[term,pos][[1]]];
      weight=T3ZAAncestorPowerInfo[term,pos];
      <|"field"->name, "multiplicity"->weight|>,
      {pos, positions}
    ]
  ];
  T3ZAInspect[expr_] := Module[
    {terms, fieldData, weightLists, counts, naiveCounts, odd, zero, distribution,
     unsupported, compressed},
    terms=T3ZATerms[expr];
    fieldData=T3ZABSMFieldData /@ terms;
    unsupported=Flatten@Position[
      Map[!AllTrue[Lookup[#, "multiplicity", {}], IntegerQ[#] && #>0 &] &,
          fieldData], True
    ];
    weightLists=Lookup[#, "multiplicity", {}] & /@ fieldData;
    counts=Total /@ weightLists;
    naiveCounts=Length /@ fieldData;
    odd=Flatten@Position[Mod[counts,2],1];
    zero=Flatten@Position[counts,0];
    compressed=Flatten@Position[MapThread[Unequal,{counts,naiveCounts}],True];
    distribution=Counts[counts];
    <|"expanded_term_count"->Length[terms],
      "odd_bsm_term_count"->Length[odd],
      "no_bsm_field_term_count"->Length[zero],
      "unsupported_bsm_field_power_count"->Length[unsupported],
      "power_compressed_term_count"->Length[compressed],
      "naive_unweighted_odd_bsm_term_count"->Count[Mod[naiveCounts,2],1],
      "bsm_field_count_distribution"->Association@KeyValueMap[ToString[#1]->#2&,distribution],
      "odd_term_examples_inputform"->(ToString[terms[[#]],InputForm]& /@ Take[odd,UpTo[4]]),
      "power_compressed_examples_inputform"->(ToString[terms[[#]],InputForm]& /@ Take[compressed,UpTo[4]]),
      "unsupported_power_examples_inputform"->(ToString[terms[[#]],InputForm]& /@ Take[unsupported,UpTo[4]]),
      "zero_field_examples_inputform"->(ToString[terms[[#]],InputForm]& /@ Take[zero,UpTo[4]])|>
  ];
  T3ZAExecute[] := Module[{model,built,int,free,ok,status,rep,mfIndices,indexedMF},
    model=T3ModelFromClass[$T3ZAFamily,$T3ZAAlpha];
    If[model===$Failed,Return[<|"status"->"UnsupportedModel"|>]];
    built=BuildT3Lagrangian[model];
    If[!AssociationQ[built],Return[<|"status"->"BuilderFailed"|>]];
    int=T3ZAInspect[built["LInt"]];
    free=T3ZAInspect[built["LFree"]];
    mfIndices=Cases[built["LFree"],
      HoldPattern[Coupling[name_,ids_List,___]] /; name===MF :> ids,
      {0,Infinity}];
    indexedMF=mfIndices=!={} &&
      AllTrue[mfIndices,MatchQ[#,{Index[_,NFlavor]}]&];
    ok=indexedMF && built["Status"]==="Success" && TrueQ[built["FullValidation"]] &&
      int["expanded_term_count"]>0 && free["expanded_term_count"]>0 &&
      int["odd_bsm_term_count"]===0 && free["odd_bsm_term_count"]===0 &&
      int["no_bsm_field_term_count"]===0 && free["no_bsm_field_term_count"]===0 &&
      int["unsupported_bsm_field_power_count"]===0 &&
      free["unsupported_bsm_field_power_count"]===0;
    status=If[ok,"PassedActualBSMTermParityAndMatchete","TermParityOrBuilderFailed"];
    <|"status"->status,"model"->$T3ZAModel,
      "builder_status"->Lookup[built,"Status","Missing"],
      "matchete_full_check_passed"->TrueQ[built["FullValidation"]],
      "interaction_terms"->int,"free_terms"->free,
      "indexed_mf_in_original_free_lagrangian"->indexedMF,
      "mf_mass_indices_inputform"->(ToString[#,InputForm]& /@ DeleteDuplicates[mfIndices]),
      "extra_yukawas_included"->Lookup[built,"AdditionalYukawasIncluded",-1],
      "extra_quartics_included"->Lookup[built,"AdditionalQuarticsIncluded",-1],
      "extra_quadratics_included"->Lookup[built,"AdditionalQuadraticsIncluded",-1],
      "field_power_multiplicities_counted"->True,
      "discrete_z2_explicitly_registered_in_matchete"->False,
      "physical_matching_performed"->False|>
  ];
  $T3ZAResult=CheckAbort[UsingFrontEnd[T3ZAExecute[]],$Aborted];
  If[!AssociationQ[$T3ZAResult],$T3ZAResult=<|"status"->"Aborted"|>];
  If[!DirectoryQ[DirectoryName[$T3ZAOut]],
    CreateDirectory[DirectoryName[$T3ZAOut],CreateIntermediateDirectories->True]];
  Export[$T3ZAOut,Join[<|"format"->"t3-workstream-a-term-parity-v1",
    "model"->$T3ZAModel|>,$T3ZAResult],"RawJSON"];
  Print[$T3ZAModel,": ",Lookup[$T3ZAResult,"status","Missing"]];
  If[KeyExistsQ[$T3ZAResult,"interaction_terms"],
    Print["T3ZA parity: int odd=",$T3ZAResult["interaction_terms","odd_bsm_term_count"],
      ", power-compressed=",$T3ZAResult["interaction_terms","power_compressed_term_count"],
      ", naive odd=",$T3ZAResult["interaction_terms","naive_unweighted_odd_bsm_term_count"]];
  ];
  If[Lookup[$T3ZAResult,"status",""]=!="PassedActualBSMTermParityAndMatchete",
    Exit[6]];
  Exit[0];
];

If[$T3DiagnosticMode==="spinor",
  out=$T3DiagnosticOut;step="load-Matchete";
  ClearAll[SPFail, SPString, SPRun];
  SPFail[msg_String] := Throw[<|"status" -> "NativeSpinorConventionBlocked",
       "failed_step" -> step, "reason" -> msg|>, "SpinorPhaseStop"];
  SPString[x_] := ToString[x, InputForm];

  SPRun[] := Module[{model, built, lf, r1, r2, c, barl, spin,
     byDefinition, diracC2, transposeC, flipL, flipR, checks,
     hc, hcExpected, lInt, ccName, result},
   step = "build-native-A_p0";
   model = T3ModelFromClass["A", 0];
   If[!AssociationQ[model], SPFail["T3ModelFromClass did not return an association"]];
   built = CheckAbort[Check[UsingFrontEnd[BuildT3Lagrangian[model]], $Failed], $Aborted];
   If[!AssociationQ[built] || Lookup[built, "Status", ""] =!= "Success" ||
      !TrueQ[Lookup[built, "FullValidation", False]] ||
      Lookup[built, "AdditionalYukawasIncluded", -1] =!= 1,
     SPFail["Native Matchete A(0) model build was not accepted"]];
   lInt = built["LInt"];
   step = "find-distinct-native-yukawas";
   If[FreeQ[lInt, y1] || FreeQ[lInt, y1Conj],
     SPFail["Native A(0) assembled interaction misses y1 or y1Conj"]];
   step = "construct-native-charge-conjugate-bilinear";
   lf = l[i, p];
   r1 = NewFermion[j, r];
   c = DiracProduct[GammaCC];
   barl = Bar[lf];
   spin = NCM[barl, CConj[r1]];
   byDefinition = NCM[barl, c, Transp[Bar[r1]]];
   hc = Bar[spin];
   hcExpected = Bar[byDefinition];
   step = "check-native-charge-conjugation";
   (* All identities are tested on the NATIVE Matchete objects after loading
      and defining the same fields used by the A(0) model. *)
   diracC2 = DiracProduct[GammaCC, GammaCC];
   transposeC = Transp[GammaCC];
   flipL = CConj[NCM[PL, r1]];
   flipR = NCM[PR, CConj[r1]];
   checks = <|
    "gamma_cc_square_minus_one" -> TrueQ[FullSimplify[diracC2 == -1]],
    "gamma_cc_transpose_antisymmetric" -> TrueQ[FullSimplify[transposeC == -GammaCC]],
    "cconj_field_definition_in_bilinear" -> TrueQ[FullSimplify[spin == byDefinition]],
    "cconj_flips_left_projector" -> TrueQ[FullSimplify[flipL == flipR]],
    "hermitian_conjugate_matches_explicit_cconj" -> TrueQ[FullSimplify[hc == hcExpected]],
    "distinct_native_y1_and_y1conj_present" -> (!FreeQ[lInt, y1] && !FreeQ[lInt, y1Conj])
   |>;
   If[!AllTrue[Values[checks], TrueQ],
     SPFail["A required native identity failed: " <> SPString[checks] <>
        "; C^2=" <> SPString[diracC2] <>
        "; C^T=" <> SPString[transposeC] <>
        "; spin=" <> SPString[spin] <>
        "; expected=" <> SPString[byDefinition] <>
        "; PL flip=" <> SPString[flipL] <>
        "; PR flip=" <> SPString[flipR]]];
   step = "complete";
   <|
    "status" -> "NativeMatcheteAbstractChargeConjugationAndHcPassed",
    "format" -> "t3-workstream-a-a0-native-spinor-algebra-v1",
    "model" -> "A_p0",
    "checks" -> checks,
    "dirac_cc_square_inputform" -> SPString[diracC2],
    "gamma_cc_transpose_inputform" -> SPString[transposeC],
    "matchete_charge_conjugated_bilinear_inputform" -> SPString[spin],
    "matchete_explicit_cc_bilinear_inputform" -> SPString[byDefinition],
    "hermitian_conjugate_inputform" -> SPString[hc],
    "native_concrete_four_by_four_gamma_cc_sign_measured" -> False,
    "rgbeta_epsilon_component_orientation_measured" -> False,
    "physical_cross_package_coupling_map_certified" -> False,
    "full_A0_matchete_build_passed" -> True,
    "matching_or_betas_performed" -> False,
    "production_files_modified" -> False
   |>
  ];

  step = "run";
  res = CheckAbort[Catch[SPRun[], "SpinorPhaseStop"], $Aborted];
  If[!AssociationQ[res], res = <|
   "status" -> "NativeSpinorConventionBlocked", "failed_step" -> step,
   "reason" -> "Wolfram evaluation aborted or did not return an association"|>];
  If[!DirectoryQ[DirectoryName[out]],
   CreateDirectory[DirectoryName[out], CreateIntermediateDirectories -> True]];
  export = Quiet@Check[Export[out, res, "RawJSON"], $Failed];
  If[export === $Failed, Print["Unable to write native JSON: ", out]; Exit[7]];
  Print["A_p0 spinor phase: ", Lookup[res, "status", "Missing"]];
  If[KeyExistsQ[res, "reason"], Print["Failed: ", res["reason"]]];
  If[Lookup[res, "status", ""] =!=
       "NativeMatcheteAbstractChargeConjugationAndHcPassed", Exit[6]];
  Exit[0];
];

Exit[2];
