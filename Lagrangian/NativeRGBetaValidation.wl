(* Native RGBeta registry diagnostics. One fresh kernel per mode.
   wolframscript -file NativeRGBetaValidation.wl MODE OUTPUT.json [FAMILY alphaTag]
   normalization: model required; triplet, dirac-mass: fixed probes.
   Does not evaluate beta functions or certify cross-package normalization.
*)
ClearAll["Global`*"];
$T3DiagnosticArgs=Rest[$ScriptCommandLine];
If[Length[$T3DiagnosticArgs]<2,Print["Mode and output required"];Exit[2]];
$T3DiagnosticMode=First[$T3DiagnosticArgs];
If[!MemberQ[{"normalization","triplet","dirac-mass"},$T3DiagnosticMode] ||
   Length[$T3DiagnosticArgs]=!=If[$T3DiagnosticMode==="normalization",4,2],
   Print["Usage: normalization|triplet|dirac-mass OUTPUT.json [FAMILY alphaTag]"];Exit[2]];
$T3DiagnosticOut=ExpandFileName[$T3DiagnosticArgs[[2]]];
$T3DiagnosticSpecs=<|"A_m2"->{1,3,2,-2},"A_p0"->{1,3,2,0},
  "B_m1"->{2,2,1,-1},"C_m1"->{2,2,3,-1},"D_m2"->{3,1,2,-2},
  "D_p0"->{3,1,2,0},"E_m2"->{3,3,2,-2},"E_p0"->{3,3,2,0}|>;
If[$T3DiagnosticMode==="normalization",
  $T3DiagnosticModel=ToUpperCase[$T3DiagnosticArgs[[3]]]<>"_"<>$T3DiagnosticArgs[[4]];
  If[!KeyExistsQ[$T3DiagnosticSpecs,$T3DiagnosticModel],
    Print["Unsupported diagnostic model: ",$T3DiagnosticModel];Exit[2]]
];
If[$T3DiagnosticMode==="triplet" && FileExistsQ[$T3DiagnosticOut],
   Print["Refusing to overwrite ",$T3DiagnosticOut];Exit[2]];
$T3DiagnosticRoot=DirectoryName@DirectoryName@ExpandFileName[$InputFileName];
If[CheckAbort[Check[Needs["RGBeta`"];True,$Failed],$Aborted]=!=True,
  Print["RGBeta could not load"];Exit[3]];
Get[FileNameJoin[{$T3DiagnosticRoot,"RGE","running","rgbeta","T3RGBetaModel.wl"}]];

T3DiagnosticRegistryRead[rec_Association,key_String,fail_] := Module[{matches},
  matches=Select[Keys[rec],Last[StringSplit[ToString[#,InputForm],"`"]]===key&];
  If[Length[matches]=!=1,fail["Missing or nonunique native registry key "<>key]];
  Lookup[rec,First[matches]]
];

If[$T3DiagnosticMode==="normalization",
  $NOut=$T3DiagnosticOut;$NModel=$T3DiagnosticModel;$NSpecs=$T3DiagnosticSpecs;
  ClearAll[NFail,NKey,NRead,NOne,NRun];
  NFail[why_String]:=Throw[<|"status"->"NativeYukawaNormalizationProbeBlocked",
     "reason"->why,"failed_step"->$NStep,
     "physical_action_equivalence_verified"->False|>,"NStop"];
  $NStep="initialization";
  NRead[rec_Association,key_String] := T3DiagnosticRegistryRead[rec,key,NFail];
  NOne[sym_Symbol,expectedFields_List] := Module[
   {info,fields,orientation,couplingFn,conjugateFn,e1,e2,terms1,terms2,den1,den2,ratio1,ratio2,invariant},
   info=Lookup[$yukawas,sym,Missing["NoYukawa"]];
   If[!AssociationQ[info],NFail["Missing Yukawa registry record "<>SymbolName[sym]]];
   fields=NRead[info,"Fields"];
   If[!SameQ[fields,expectedFields],
     NFail[SymbolName[sym]<>" field orientation changed: "<>ToString[fields,InputForm]]];
   orientation=NRead[info,"Chirality"];
   If[orientation=!=Right,NFail["Unexpected chirality for "<>SymbolName[sym]]];
   invariant=NRead[info,"Invariant"];
   couplingFn=NRead[info,"Coupling"];
   conjugateFn=NRead[info,"CouplingBar"];
   e1=CheckAbort[Quiet@Check[couplingFn[t3p,t3r],$Failed],$Aborted];
   e2=CheckAbort[Quiet@Check[conjugateFn[t3p,t3r],$Failed],$Aborted];
   If[MemberQ[{$Failed,$Aborted},e1]||MemberQ[{$Failed,$Aborted},e2],
     NFail["Native coupling functions failed to evaluate"]];
   terms1=Cases[e1, HoldPattern[_[t3p,t3r]],Infinity];
   terms2=Cases[e2, HoldPattern[_[t3p,t3r]],Infinity];
   If[Length[terms1]=!=1 || Length[terms2]=!=1,
     NFail["Native coupling contains unexpected number of matrix coefficients"]];
   den1=First[terms1]; den2=First[terms2];
   If[FreeQ[den1,Bar[sym]] || FreeQ[den2,sym],
     NFail["Native Coupling/CouplingBar did not use expected symbol"]];
   ratio1=Quiet@FullSimplify[e1/den1];
   ratio2=Quiet@FullSimplify[e2/den2];
   If[!TrueQ[FullSimplify[ratio1==Sqrt[2]]] ||
      !TrueQ[FullSimplify[ratio2==Sqrt[2]]],
     NFail["Unexpected native Coupling/CouplingBar normalization for "<>SymbolName[sym]<>
       ": "<>ToString[{ratio1,ratio2},InputForm]]];
   <|"coupling"->SymbolName[sym],
     "fields_inputform"->ToString[fields,InputForm],
     "chirality"->"Right",
     "invariant_inputform"->ToString[invariant[t3ry1,t3ry2,t3ry3],InputForm],
     "coefficient_of_Matrix_Bar_y"->ToString[ratio1,InputForm],
     "coefficient_of_Matrix_y_in_CouplingBar"->ToString[ratio2,InputForm],
     "native_complex_scalar_yukawa_tensor_prefactor_verified"->True|>
  ];
  NRun[]:=Module[{spec,d1,d2,df,alpha,yF,setup,extra,inv,reg,baseline,expected,extraRow=Null,which,keysBefore,keysAfter,extraSame=Null},
   $NStep="resolve-model";
   spec=$NSpecs[$NModel];{d1,d2,df,alpha}=spec;
   yF=(alpha+1)/2;
   (* Source-identical field and baseline Yukawa definitions, but deliberately
      exclude T3RGBetaAddMasses and scalar quartics. The RGBeta AddYukawa
      normalization depends on the registered scalar being complex and on
      Chirality -> Right, not on these unrelated interactions. *)
   $NStep="build-isolated-yukawa-sector";
   Print["STEP: ",$NStep," for ",$NModel];
   setup=CheckAbort[Check[
     ResetModel[];
     T3RGBetaAddSM[];
     T3RGBetaAddHeavyFermion[df,yF];
     AddScalar[S1,GaugeRep->T3RGBetaGaugeRep[d1,alpha/2]];
     AddScalar[S2,GaugeRep->T3RGBetaGaugeRep[d2,(alpha+2)/2]];
     T3RGBetaAddT3Yukawas[d1,d2,df,yF];
     True,
     $Failed],$Aborted];
   If[setup=!=True,NFail["Isolated native gauge/field/Yukawa setup failed"]];
   $NStep="verify-baseline-yukawa-registry";
   If[Length[Keys[$yukawas]]=!=5,NFail["Expected five baseline Yukawa records, found "<>
     ToString[Length[Keys[$yukawas]]]]];
   keysBefore=Keys[$yukawas];
   $NStep="evaluate-baseline-native-coupling-functions";
   baseline={
     NOne[y1,{Bar[S1],l,F}],
     NOne[y2,{S2,l,If[alpha===-1,F,Fc]}]
   };
   If[MemberQ[{"A_m2","A_p0","D_m2","D_p0","E_m2","E_p0"},$NModel],
     If[alpha===0,
       extra=y1Conj; expected={S1,l,F}; inv=T3RGBetaYukawaInvariant[d1,df],
       extra=y2Conj; expected={Bar[S2],l,Fc}; inv=T3RGBetaYukawaInvariant[d2,df]];
     which=If[alpha===0,1,2];
     (* Use the actual production helper; do not duplicate AddYukawa.
        This environment setting is local to this diagnostic kernel. *)
     $NStep="register-extra-via-production-helper";
     SetEnvironment["T3_EXPERIMENTAL_GENERAL_FERMIONS"->"1"];
     reg=CheckAbort[Check[T3RGBetaAddGeneralFermionYukawas[d1,d2,df,yF],
       $Failed],$Aborted];
     keysAfter=Keys[$yukawas];
     If[reg=!={extra} || Length[keysAfter]=!=6 ||
        !SameQ[Complement[keysAfter,keysBefore],{extra}],
       NFail["Expected exactly one distinct extra Yukawa from the production helper"]];
     $NStep="evaluate-extra-native-coupling-functions";
     extraRow=NOne[extra,expected];
     extraSame=SameQ[NRead[Lookup[$yukawas,extra],"Invariant"],
       NRead[Lookup[$yukawas,If[which===1,y1,y2]],"Invariant"],inv];
     If[!TrueQ[extraSame],NFail["Native extra CG invariant differs from the baseline"]];
   ];
   $NStep="complete";
   <|"status"->"NativeRGBetaYukawaInternalPrefactorsVerified",
    "model"->$NModel,"dimensions_alpha"->spec,
    "baseline_yukawas"->baseline,"extra_yukawa"->extraRow,
    "extra_registration_source"->"T3RGBetaAddGeneralFermionYukawas",
    "registered_yukawas_before"->Length[keysBefore],
    "registered_yukawas_after"->Length[Keys[$yukawas]],
    "native_extra_same_invariant_as_baseline"->extraSame,
    "internal_real_scalar_tensor_prefactor"->"Sqrt[2]",
    "registration_scope"->"IsolatedGaugeFieldsAndYukawas",
    "masses_and_quartics_registered"->False,
    "source_convention"->"Coupling=2/sqrt(2)*Matrix[Bar[y]] for complex scalar, Chirality Right",
    "full_action_normalization_from_internal_prefactor_only"->False,
    "rgbeta_native_ward_invoked"->False,
    "matchete_rgbeta_physical_component_basis_certified"->False,
    "physical_action_equivalence_verified"->False,
    "production_modified"->False|>
  ];
  $NResult=CheckAbort[Catch[NRun[],"NStop"],$Aborted];
  If[!AssociationQ[$NResult],$NResult=<|"status"->"NativeYukawaNormalizationProbeBlocked",
   "reason"->"Nonassociation or aborted native result",
   "failed_step"->$NStep,
   "physical_action_equivalence_verified"->False|>];
  $NResult=Join[<|"format"->"t3-rgbeta-native-yukawa-prefactor-v1",
   "model"->$NModel|>,$NResult];
  If[!DirectoryQ[DirectoryName[$NOut]],
   CreateDirectory[DirectoryName[$NOut],CreateIntermediateDirectories->True]];
  If[Quiet@Check[Export[$NOut,$NResult,"RawJSON"],$Failed]===$Failed,
   Print["Cannot export report"];Exit[7]];
  Print[$NModel,": ",Lookup[$NResult,"status","Missing"]];
  If[Lookup[$NResult,"status",""]=!="NativeRGBetaYukawaInternalPrefactorsVerified",
    Print["FAILED STEP: ",Lookup[$NResult,"failed_step","not reported"]];
    Print["REASON: ",Lookup[$NResult,"reason","not reported"]]];
  If[Lookup[$NResult,"status",""]=!="NativeRGBetaYukawaInternalPrefactorsVerified",Exit[6]];
  Exit[0];
];

If[$T3DiagnosticMode==="triplet",
  $T3CPOut=$T3DiagnosticOut;
  $T3CPBuild = CheckAbort[Check[T3RGBetaBuild[1,3,2,-2], $Failed], $Aborted];
  If[!AssociationQ[$T3CPBuild], Print["RGBeta model build failed"]; Exit[4]];

  ClearAll[T3CPString, T3CPExactNumericQ, T3CPRecord];
  T3CPString[x_] := ToString[x, InputForm];
  T3CPExactNumericQ[x_] := TrueQ[NumericQ[x]] &&
    FreeQ[x, _Real | Indeterminate | ComplexInfinity | DirectedInfinity | _Missing];
  T3CPRecord[array_, shape_List] := Module[{flat, exactQ, strings, head, sample},
    flat = Flatten[array];
    exactQ = Dimensions[array] === shape && Length[flat] === Times@@shape &&
      AllTrue[flat, T3CPExactNumericQ];
    strings = If[TrueQ[exactQ], T3CPString /@ flat, {}];
    sample = T3CPString /@ Take[flat, UpTo[5]];
    <|"shape" -> Dimensions[array], "expected_shape" -> shape,
      "exact_numeric_components_exposed" -> TrueQ[exactQ],
      "components_inputform" -> strings,
      "diagnostic_first_values_inputform" -> sample|>
  ];

  (* Evaluate the actually installed native symbols with integer index labels.
     Avoid giving these symbols definitions or injecting guessed matrices. *)
  $T3CPDel = Table[delS2[SU2L, k, i, j], {k,1,3}, {i,1,2}, {j,1,2}];
  $T3CPGen = Table[tGen[SU2L[S2], a, i, j], {a,1,3}, {i,1,3}, {j,1,3}];
  $T3CPEps = Table[eps[SU2L[fund], i, j], {i,1,2}, {j,1,2}];
  $T3CPD = T3CPRecord[$T3CPDel,{3,2,2}];
  $T3CPG = T3CPRecord[$T3CPGen,{3,3,3}];
  $T3CPE = T3CPRecord[$T3CPEps,{2,2}];
  $T3CPBoth = TrueQ[$T3CPD["exact_numeric_components_exposed"]] &&
               TrueQ[$T3CPG["exact_numeric_components_exposed"]];
  $T3CPResult = <|
    "format" -> "t3-workstream-a-rgbeta-triplet-coordinate-probe-v1",
    "status" -> If[$T3CPBoth,"NativeRGBetaNumericTripletCandidatesExposed",
        "NativeRGBetaTripletCoordinatesNotExposedByIntegerIndexProbe"],
    "source" -> "installed RGBeta runtime after T3RGBetaBuild[1,3,2,-2]",
    "model" -> "A_-2",
    "native_triplet_CG_delS2" -> $T3CPD,
    "native_triplet_generators_tGen" -> $T3CPG,
    "native_fundamental_epsilon" -> $T3CPE,
    "integer_index_probe_only" -> True,
    "numeric_triplet_CG_and_generators_both_exposed" -> $T3CPBoth,
    "cross_package_component_basis_certified" -> False,
    "barred_field_map_certified" -> False,
    "signed_physical_coupling_dictionary_certified" -> False,
    "production_modified" -> False
  |>;
  If[!DirectoryQ[DirectoryName[$T3CPOut]],
    CreateDirectory[DirectoryName[$T3CPOut],CreateIntermediateDirectories->True]];
  $T3CPWrite = Quiet @ Check[Export[$T3CPOut,$T3CPResult,"RawJSON"],$Failed];
  If[$T3CPWrite === $Failed || !FileExistsQ[$T3CPOut],
    Print["Failed to write RGBeta probe JSON"]; Exit[5]];
  Print["RGBeta native triplet coordinate probe: ",$T3CPResult["status"]];
  Print["delS2 numeric: ",$T3CPD["exact_numeric_components_exposed"],
        "; tGen numeric: ",$T3CPG["exact_numeric_components_exposed"]];
  Print["Report: ",$T3CPOut];
  Exit[0];
];

If[$T3DiagnosticMode==="dirac-mass",
  $DMOut=$T3DiagnosticOut;$DMStep="load-rgbeta";
  ClearAll[DMFail,DMKey,DMRead,DMRun];
  DMFail[msg_String] := Throw[<|"status"->"NativeA0DiracMassProbeBlocked",
     "failed_step"->$DMStep,"reason"->msg|>,"DMStop"];
  DMRead[rec_Association,key_String] := T3DiagnosticRegistryRead[rec,key,DMFail];
  DMRun[] := Module[{setup,f,fc,m,fields,inv,expr,ch,repF,repFc,fun,coefficient,
     matrixTerms,matrixTerm,ratio,invariantKind},
   $DMStep="register-native-A_p0-fields-yukawas-and-masses";
   Print["STEP: ",$DMStep];
   setup=CheckAbort[Check[
     ResetModel[];
     T3RGBetaAddSM[];
     T3RGBetaAddHeavyFermion[2,1/2];
     AddScalar[S1,GaugeRep->T3RGBetaGaugeRep[1,0]];
     AddScalar[S2,GaugeRep->T3RGBetaGaugeRep[3,1]];
     T3RGBetaAddT3Yukawas[1,3,2,1/2];
     T3RGBetaAddMasses[1,3,2,1/2];
     True,
     $Failed],$Aborted];
   If[setup=!=True,DMFail["RGBeta A_p0 native setup emitted a message or failed"]];
   $DMStep="read-native-F-Fc-and-MF-registry";
   f=Lookup[$fermions,F,Missing["F"]];
   fc=Lookup[$fermions,Fc,Missing["Fc"]];
   m=Lookup[$fermionMasses,MF,Missing["MF"]];
   If[!And@@(AssociationQ/@{f,fc,m}),DMFail["F/Fc/MF registry entry missing"]];
   repF=DMRead[f,"GaugeRep"]; repFc=DMRead[fc,"GaugeRep"];
   fields=DMRead[m,"Fields"];
   ch=DMRead[m,"Chirality"];
   inv=DMRead[m,"Invariant"];
   expr=inv[dm1,dm2];
   If[!SameQ[repF,{U1Y[1/2],SU2L[fund]}] ||
      !SameQ[repFc,{U1Y[-1/2],SU2L[fund]}],
     DMFail["F/Fc native SU2 or U1 reps changed; current audit requires both SU2 fundamentals"]];
   If[!SameQ[fields,{F,Fc}] || ch=!=Right,
     DMFail["MF field order or chirality changed"]];
   invariantKind=Which[
     SameQ[expr,del[SU2L[fund],dm1,dm2]],"delta",
     SameQ[expr,eps[SU2L[fund],dm1,dm2]],"epsilon",
     True,"other"];
   $DMStep="read-native-MF-tensor-prefactor";
   fun=DMRead[m,"Coupling"];
   coefficient=CheckAbort[Check[fun[dmi,dmj],$Failed],$Aborted];
   If[coefficient===$Failed || coefficient===$Aborted,
    DMFail["MF tensor Coupling function failed to evaluate"]];
   matrixTerms=Cases[coefficient,HoldPattern[_[dmi,dmj]],Infinity];
   If[Length[matrixTerms]=!=1 || FreeQ[First[matrixTerms],Bar[MF]],
    DMFail["MF tensor does not contain one barred matrix coupling"]];
   matrixTerm=First[matrixTerms];
   ratio=Quiet@FullSimplify[coefficient/matrixTerm];
   If[!TrueQ[FullSimplify[ratio==2]],
    DMFail["MF tensor normalization is not 2"]];
   $DMStep="complete";
   <|"format"->"t3-workstream-a-native-a0-mass-gauge-tensor-v1",
    "status"->"NativeA0FandFcMassTensorCaptured",
    "model"->"A_p0",
    "F_gauge_rep_inputform"->ToString[repF,InputForm],
    "Fc_gauge_rep_inputform"->ToString[repFc,InputForm],
    "both_fields_in_SU2_fundamental"->True,
    "F_and_Fc_have_opposite_U1_hypercharge"->True,
    "MF_fields_inputform"->ToString[fields,InputForm],
    "MF_chirality"->"Right",
    "MF_group_invariant_inputform"->ToString[expr,InputForm],
    "MF_group_invariant_kind"->invariantKind,
    "MF_internal_mass_tensor_prefactor"->ToString[ratio,InputForm],
    "native_invariant_checked_by_rgbeta"->False,
    "component_ward_evaluated_by_native_package"->False,
    "mass_beta_evaluated"->False,
    "production_files_modified"->False|>
  ];
  $DMRes=CheckAbort[Catch[DMRun[],"DMStop"],$Aborted];
  If[!AssociationQ[$DMRes],$DMRes=<|"status"->"NativeA0DiracMassProbeBlocked",
   "failed_step"->$DMStep,"reason"->"Wolfram aborted or returned no record"|>];
  If[!DirectoryQ[DirectoryName[$DMOut]],
   CreateDirectory[DirectoryName[$DMOut],CreateIntermediateDirectories->True]];
  If[Quiet@Check[Export[$DMOut,$DMRes,"RawJSON"],$Failed]===$Failed,
   Print["Unable to write native JSON: ",$DMOut];Exit[7]];
  Print["Native A(0) mass registry: ",Lookup[$DMRes,"status","Missing"]];
  Print["Mass invariant: ",Lookup[$DMRes,"MF_group_invariant_inputform","Unavailable"]];
  If[Lookup[$DMRes,"status",""]=!="NativeA0FandFcMassTensorCaptured",
   Print["Failed step: ",Lookup[$DMRes,"failed_step","?"]];
   Print["Reason: ",Lookup[$DMRes,"reason","?"]];Exit[6]];
  Exit[0];
];

Exit[2];
