(* Independent native RGBeta geometry/invariant diagnostics.
   One mode per fresh Wolfram kernel. All source-specific checks and JSON
   formats remain separate. No physical coupling-map certificate.
   Usage: wolframscript -file NativeQuarticGeometry.wl MODE OUTPUT.json
   Modes: covariance, corrected-covariance, assembly, triplet.

   Package setup is evaluated before source expressions referring to RGBeta
   symbols are parsed. One selected calculation only; no shared mutable model.
*)
ClearAll["Global`*"];
If[Length[$ScriptCommandLine]=!=3,Print["Usage: MODE OUTPUT.json"];Exit[64]];
$t3GeometryMode=$ScriptCommandLine[[2]];
If[!MemberQ[{"covariance","corrected-covariance","assembly","triplet"},$t3GeometryMode],
 Print["Unknown RGBeta geometry mode"];Exit[64]];
outPath = ExpandFileName[$ScriptCommandLine[[3]]];
root = DirectoryName[ExpandFileName[$InputFileName], 4];
(* Unlike the historical exporters, never overwrite evidence. *)
If[FileExistsQ[outPath],Print["Refusing to overwrite existing native witness"];Exit[64]];
(* Only assembly and triplet require the complete generated registry. *)
If[MemberQ[{"assembly","triplet"},$t3GeometryMode],
 registryPath = FileNameJoin[{root,"RGE","running","rgbeta","QuarticRegistry.json"}];
 registry = Quiet@Check[Import[registryPath,"RawJSON"],$Failed];
 If[!AssociationQ[registry] || Length[Keys[Lookup[registry,"models",<||>]]] =!= 16,
  Print["Incomplete model registry"];Exit[2]];
 reg = registry;
];
If[CheckAbort[Check[Needs["RGBeta`"];True,$Failed],$Aborted]=!=True,
 Print["RGBeta unavailable"];Exit[3]];
Get[FileNameJoin[{root,"RGE","running","rgbeta","T3RGBetaModel.wl"}]];
Get[FileNameJoin[{root,"validation","native","rgbeta","RGBetaNativeAccess.wl"}]];

(* Independent native geometry calculations. *)
Switch[$t3GeometryMode,
 "covariance", (
T3S22GaugeFail[msg_] := (Print[msg]; Throw[$Failed, "T3S22Gauge"]);

(* Convert del and eps to inert component heads BEFORE inserting integer
   indices! RGBeta has del[rep,a_,a_] = Dim[rep], a TRACE convention.
   Feeding a numeric value into the original del first would turn each
   diagonal matrix entry into Dim[fund]=2 rather than KroneckerDelta=1.
   The protected heads implement component evaluation independently. *)
T3S22GaugeDelta[i_Integer, j_Integer] := KroneckerDelta[i,j];
T3S22GaugeEpsilon[i_Integer, j_Integer] := Signature[{i,j}];
T3S22GaugeComponent[expr_, inds_List] := Module[{v},
  v = expr /. {
    HoldPattern[del[SU2L[fund], i_, j_]] :> T3S22GaugeDelta[i,j],
    HoldPattern[eps[SU2L[fund], i_, j_]] :> T3S22GaugeEpsilon[i,j]
  };
  v = v /. Thread[{t3i1, t3i2, t3i3, t3i4} -> inds];
  v = FullSimplify[v];
  If[!FreeQ[v, del|eps|delS2|_Missing|Indeterminate|$Failed] ||
     !NumericQ[v] || !TrueQ[FullSimplify[Im[v] == 0]],
    T3S22GaugeFail["110101 expression has an unresolved/nonreal component: "<>
      ToString[v,InputForm]]
  ];
  v
];
T3S22GaugeTensor[expr_] := Table[
  T3S22GaugeComponent[expr,{i1,i2,i3,i4}],
  {i1,1,2},{i2,1,2},{i3,1,2},{i4,1,2}
];

(* Infinitesimal H -> U H; every Bar[field] -> Conjugate[U] Bar[field].
   Terms are contracted T_i G_{i j}, so the Lie derivative is transposed
   on each tensor index as appropriate. Three Pauli generators span su(2). *)
T3S22GaugeResiduals[ten_, n_Integer] := Module[
  {g=PauliMatrix[n]/2, gs, idx},
  gs = {g,-Conjugate[g],-Conjugate[g],-Conjugate[g]};
  Flatten[Table[
    idx={i1,i2,i3,i4};
    FullSimplify[Sum[
      Sum[gs[[axis,b,idx[[axis]]]] * Extract[ten,ReplacePart[idx,axis->b]],
        {b,1,2}], {axis,1,4}]],
    {i1,1,2},{i2,1,2},{i3,1,2},{i4,1,2}]]
];
T3S22GaugeAudit[expr_] := Module[{ten, res, nz},
  ten=T3S22GaugeTensor[expr];
  res=Table[T3S22GaugeResiduals[ten,n],{n,1,3}];
  nz=Count[#,Except[0]]& /@ res;
  <|"su2_covariant" -> (nz === {0,0,0}),
    "nonzero_residual_components_by_generator" -> nz,
    "component_tensor_flat_inputform" -> (ToString[#,InputForm]& /@ Flatten[ten])|>
];

T3S22GaugeRun[] := Module[{models=<||>,dims,build,ext,names,records,
                             exprs,audits,label,i},
  Do[
    label=spec[[1]];dims=spec[[2]];
    Print["Checking native RGBeta SU2 covariance: ",label];
    build=CheckAbort[Check[Apply[T3RGBetaBuild,dims],$Failed],$Aborted];
    If[!AssociationQ[build],T3S22GaugeFail["RGBeta model build failed: "<>label]];
    T3GeneralQuarticAddedSymbols={};
    ext = FileNameJoin[{root,"RGE","running","rgbeta","GeneralQuartics.wl"}];
    If[CheckAbort[Check[Get[ext]; T3RGBetaRegisterGeneralQuartics[root,label];True,$Failed],$Aborted]=!=True,
      T3S22GaugeFail["Generated RGBeta extension could not be loaded: "<>label]];
    names={"lambdaT3GeneralQ110101I1","lambdaHHdagS1barS2barCross"};
    records=T3Stage22NativeRecord /@ (Symbol /@ names);
    If[!And@@((StringReplace[Lookup[#,"fields_inputform",""],WhitespaceCharacter..->""]===
        "{H,Bar[H],Bar[S1],Bar[S2]}")& /@ records),
      T3S22GaugeFail["Unexpected native field order: "<>label]];
    exprs=Table[records[[i]]["_native_invariant"][t3i1,t3i2,t3i3,t3i4],
      {i,Length[records]}];
    audits=T3S22GaugeAudit /@ exprs;
    AssociateTo[models,label-><|
      "native_registered_symbols"->names,
      "native_expression_inputform"->(ToString[#,InputForm]& /@ exprs),
      "native_covariance_audits"->audits
    |>],
    {spec,{{"B_-1",{2,2,1,-1}},{"C_-1",{2,2,3,-1}}}}
  ];
  <|
    "format"->"stage22-live-rgbeta-su2-covariance-v1",
    "status"->"NativeWolframSourceCovarianceDiagnosticNotPhysicalCouplingCertificate",
    "field_convention"->"H:U, three Bar fields:Conjugate[U]",
    "models"->models,
    "potential_prefactors_verified"->False,
    "physical_coupling_mapping_certified"->False,
    "production_modified"->False
  |>
];
result=CheckAbort[Check[Catch[T3S22GaugeRun[],"T3S22Gauge"],$Failed],$Aborted];
If[!AssociationQ[result] || Length[Keys[Lookup[result,"models",<||>]]] =!= 2,
  Print["Stage22 native SU2 covariance audit FAILED"];Exit[5]];
If[!DirectoryQ[DirectoryName[outPath]],
  CreateDirectory[DirectoryName[outPath],CreateIntermediateDirectories->True]];
write=Quiet@Check[Export[outPath,result,"RawJSON"],$Failed];
If[write===$Failed || !FileExistsQ[outPath],
  Print["Stage22 native SU2 covariance JSON write FAILED"];Exit[6]];
Print["Native SU2 covariance evidence: ",outPath];
Print["This is NOT a physical Matchete-RGBeta coupling certificate"];
 ),
 "corrected-covariance", (
T3S24Fail[msg_] := (Print["Stage24: ",msg];Throw[$Failed,"T3S24"]);

(* RGBeta's del[rep,a_,a_] equals Dim[rep] for a repeated DUMMY
   index. Replace tensor heads BEFORE assigning numeric component labels,
   so a component KroneckerDelta[i,i] correctly evaluates to one. *)
T3S24Delta[a_Integer,b_Integer]:=KroneckerDelta[a,b];
T3S24Epsilon[a_Integer,b_Integer]:=Signature[{a,b}];
T3S24Component[expr_,inds_List]:=Module[{v},
  v=expr/.{
    HoldPattern[del[SU2L[fund],a_,b_]]:>T3S24Delta[a,b],
    HoldPattern[eps[SU2L[fund],a_,b_]]:>T3S24Epsilon[a,b]
  };
  v=FullSimplify[v/.Thread[{t3i1,t3i2,t3i3,t3i4}->inds]];
  If[!FreeQ[v,del|eps|delS2|_Missing|Indeterminate|$Failed]||
       !NumericQ[v]||!TrueQ[FullSimplify[Im[v]==0]],
    T3S24Fail["Unresolved SU2 component: "<>ToString[v,InputForm]]];
  v
];
T3S24Tensor[expr_]:=Table[T3S24Component[expr,{i,j,k,l}],
  {i,1,2},{j,1,2},{k,1,2},{l,1,2}];

T3S24Generators[fields_List,n_Integer]:=Module[{g=PauliMatrix[n]/2},
  If[Length[fields]=!=4,T3S24Fail["Wrong field rank"]];
  (If[StringStartsQ[#,"Bar["],-Conjugate[g],g]&) /@ fields
];
T3S24Audit[expr_,fields_List]:=Module[{tensor,res,nz,gens,idx},
  tensor=T3S24Tensor[expr];
  res=Table[
    gens=T3S24Generators[fields,n];
    Flatten@Table[
      idx={i,j,k,l};
      FullSimplify[Sum[
        Sum[gens[[axis,b,idx[[axis]]]] *
          Extract[tensor,ReplacePart[idx,axis->b]],{b,1,2}],
        {axis,1,4}]],
      {i,1,2},{j,1,2},{k,1,2},{l,1,2}],
    {n,1,3}];
  nz=(Count[#,Except[0]]&) /@ res;
  <|"su2_covariant"->(nz==={0,0,0}),
    "nonzero_residual_components_by_generator"->nz,
    "component_tensor_flat_inputform"->(ToString[#,InputForm]& /@ Flatten[tensor])|>
];

symbols={"lambdaS1barS2S2bar2","lambdaS1bar2S2bar2",
 "lambdaS1S1bar2S2bar","lambdaHHdagS1barS1bar"};
fieldSets=<|
 "lambdaS1barS2S2bar2"->{"Bar[S1]","S2","Bar[S2]","Bar[S2]"},
 "lambdaS1bar2S2bar2"->{"Bar[S1]","Bar[S1]","Bar[S2]","Bar[S2]"},
 "lambdaS1S1bar2S2bar"->{"S1","Bar[S1]","Bar[S1]","Bar[S2]"},
 "lambdaHHdagS1barS1bar"->{"Bar[H]","Bar[H]","Bar[S1]","Bar[S1]"}
|>;
proposed=<|
 "lambdaS1barS2S2bar2"->((eps[SU2L@fund,#1,#4]*del[SU2L@fund,#2,#3]+
                              eps[SU2L@fund,#1,#3]*del[SU2L@fund,#2,#4])/2 &),
 "lambdaS1bar2S2bar2"->((eps[SU2L@fund,#1,#4]*eps[SU2L@fund,#2,#3]+
                           eps[SU2L@fund,#1,#3]*eps[SU2L@fund,#2,#4])/2 &),
 "lambdaS1S1bar2S2bar"->((del[SU2L@fund,#1,#3]*eps[SU2L@fund,#2,#4]+
                           del[SU2L@fund,#1,#2]*eps[SU2L@fund,#3,#4])/2 &),
 "lambdaHHdagS1barS1bar"->((eps[SU2L@fund,#1,#4]*eps[SU2L@fund,#2,#3]+
                             eps[SU2L@fund,#1,#3]*eps[SU2L@fund,#2,#4])/2 &)
|>;

T3S24Run[]:=Module[{result=<||>,model,spec,build,ext,name,record,fs,
                    original,alternative,oldAudit,newAudit,rows},
  Do[
    model=spec[[1]];
    Print["Stage24 post-fix native RGBeta B/C covariance: ",model];
    build=CheckAbort[Check[Apply[T3RGBetaBuild,spec[[2]]],$Failed],$Aborted];
    If[!AssociationQ[build],T3S24Fail["Build failed: "<>model]];
    T3GeneralQuarticAddedSymbols={};
    ext = FileNameJoin[{root,"RGE","running","rgbeta","GeneralQuartics.wl"}];
    If[CheckAbort[Check[Get[ext]; T3RGBetaRegisterGeneralQuartics[root,model];True,$Failed],$Aborted]=!=True,
      T3S24Fail["Generated quartic extension failed: "<>model]];
    rows=<||>;
    Do[
      record=T3Stage22NativeRecord[Symbol[name]];
      fs=fieldSets[name];
      If[StringReplace[record["fields_inputform"],WhitespaceCharacter..->""]=!=
         "{"<>StringRiffle[fs,","]<>"}",
        T3S24Fail["Unexpected registered field order: "<>model<>"/"<>name]];
      original=record["_native_invariant"][t3i1,t3i2,t3i3,t3i4];
      alternative=proposed[name][t3i1,t3i2,t3i3,t3i4];
      oldAudit=T3S24Audit[original,fs];
      newAudit=T3S24Audit[alternative,fs];
      If[!TrueQ[oldAudit["su2_covariant"]]||!TrueQ[newAudit["su2_covariant"]]||
         oldAudit["component_tensor_flat_inputform"] =!= newAudit["component_tensor_flat_inputform"],
        T3S24Fail["Corrected native/proposed SU2 or components differ: "<>model<>"/"<>name]];
      AssociateTo[rows,name-><|
        "native_expression_inputform"->ToString[original,InputForm],
        "proposed_expression_inputform"->ToString[alternative,InputForm],
        "native"->oldAudit,"proposed"->newAudit
      |>],
      {name,symbols}];
    AssociateTo[result,model->rows],
    {spec,{{"B_-1",{2,2,1,-1}},{"C_-1",{2,2,3,-1}}}}];
  <|"format"->"stage24-live-rgbeta-bc-postfix-covariance-v1",
    "source"->"RGBeta native registered GroupInvariant functions",
    "convention"->"fundamental:U, Bar fields:Conjugate[U]",
    "models"->result,
    "native_non_covariant_slots"->0,
    "native_covariant_slots"->8,
    "proposed_covariant_slots"->8,
    "physical_coupling_mapping_certified"->False,
    "source_phase"->"Stage24FourSharedInvariantsLocallyCorrected",
    "production_modified"->True|>
];
result=CheckAbort[Check[Catch[T3S24Run[],"T3S24"],$Failed],$Aborted];
If[!AssociationQ[result]||Length[Keys[Lookup[result,"models",<||>]]]=!=2,
  Print["Stage24 live native covariance FAILED"];Exit[5]];
If[!DirectoryQ[DirectoryName[outPath]],
  CreateDirectory[DirectoryName[outPath],CreateIntermediateDirectories->True]];
write=Quiet@Check[Export[outPath,result,"RawJSON"],$Failed];
If[write===$Failed||!FileExistsQ[outPath],
  Print["Stage24 live JSON export FAILED"];Exit[6]];
Print["Stage24 post-fix native B/C covariance evidence: ",outPath];
Print["This is NOT a physical Matchete-RGBeta coupling certificate"];
 ),
 "assembly", (
T3S25Fail[msg_String] := (Print["Stage25 ERROR: ",msg];Throw[$Failed,"T3Stage25"]);
(* RGBeta internal identifiers do not necessarily live directly in RGBeta`.
   In particular, CouplingTensorMap has no PackageScope declaration in
   FieldsAndCouplings.m, so it may reside in RGBeta`Private`.  Names["RGBeta`*X"]
   is NOT a reliable search for the symbol X in an arbitrary subcontext.
   Search fully qualified symbol names, and require exactly one matching
   RGBeta-owned symbol.  Do not create symbols speculatively. *)
T3S25Resolve[suffix_String] := Module[{patterns, candidates},
  patterns = {
    "RGBeta`" <> suffix,
    "RGBeta`Private`" <> suffix,
    "RGBeta`*`" <> suffix,
    "*`" <> suffix
  };
  candidates = DeleteDuplicates @ Flatten[Names /@ patterns];
  candidates = Select[candidates,
    StringStartsQ[#, "RGBeta`"] && Last[StringSplit[#, "`"]] === suffix &
  ];
  If[Length[candidates] =!= 1,
    T3S25Fail["Expected one RGBeta runtime symbol named " <> suffix <>
      "; found " <> ToString[candidates, InputForm]]
  ];
  Symbol[First[candidates]]
];
(* These are genuine RGBeta implementation functions/data, not the Stage23
   Python reconstruction of the 1/N permutation weights.  Resolve them
   inside the catch-wrapped model run to avoid uncaught Throw on failure. *)
(* Stage25 compares the output of CouplingTensorMap to an independent
   reconstruction from the same registered invariant.  A nontrivial E-series
   invariant calls T3RGBetaS2TripleInvariant, which has Module[{i,j,k,l,m,n},...].
   Every independent evaluation gives new names i$NNN, j$NNN, etc.

   The live evaluated E_+0 RHS fails both previous occurrence-count tests.
   The prior Matchete/RGBeta evidence records the uncontracted invariant,
   which does satisfy term-wise pairing. Without the live failed RHS, the
   intervening simplification cannot be established. In any event, post-
   evaluation index counts are not a valid precondition for testing whether
   the native permutation assembly equals its independent reconstruction.

   For THIS ASSEMBLY-ONLY comparison, alpha-rename only the six Module-local
   names verified from T3RGBetaS2TripleInvariant in T3RGBetaModel.wl. Require
   a one-to-one base-name mapping within each expression; never rename an
   arbitrary generated symbol or any free t25i index. After renaming, compare
   the WHOLE symbolic RHS (including all numeric factors), not just indices.
   This does not certify SU(2) invariance, free-index structure, or the physical
   action. Those are distinct fail-closed checks elsewhere in the pipeline.
*)
T3S25ModuleIndexBases={"i","j","k","l","m","n"};
T3S25GeneratedLocalQ[x_Symbol] := StringMatchQ[
  SymbolName[x], RegularExpression["[A-Za-z][A-Za-z0-9]*\\$[0-9]+"]
];
T3S25AlphaNormalize[expr_] := Module[
  {generated,bases,replacements},
  generated=DeleteDuplicates@Cases[expr,
    x_Symbol /; T3S25GeneratedLocalQ[x],{0,Infinity}];
  If[generated==={},Return[expr]];
  bases=StringReplace[SymbolName[#],RegularExpression["\\$[0-9]+$"]->""]& /@ generated;
  If[!AllTrue[bases,MemberQ[T3S25ModuleIndexBases,#]&],
    T3S25Fail["Unrecognised generated local symbol in native comparison: "<>
      ToString[Thread[generated->bases],InputForm]]
  ];
  If[!DuplicateFreeQ[bases],
    T3S25Fail["More than one generated symbol shares a Module index base: "<>
      ToString[Thread[generated->bases],InputForm]]
  ];
  replacements=Thread[generated->(T3S25BoundDummy /@ bases)];
  expr /. replacements
];
T3S25SameRule[actual_,expected_] := Module[
  {lhsA,lhsB,rhsA,rhsB,canonA,canonB},
  If[Head[actual]=!=Rule || Head[expected]=!=Rule,Return[False]];
  lhsA=actual[[1]];lhsB=expected[[1]];
  If[!TrueQ[lhsA===lhsB],Return[False]];
  rhsA=actual[[2]];rhsB=expected[[2]];
  If[TrueQ[rhsA===rhsB],Return[True]];
  canonA=T3S25AlphaNormalize[rhsA];
  canonB=T3S25AlphaNormalize[rhsB];
  TrueQ[canonA===canonB] || TrueQ[Simplify[canonA-canonB]===0]
];
(* Self-test covers the exact source-defined E-series triple invariant,
   plus a generic two-branch Module expression.  Numerical coefficients,
   tensor-field labels and external indices remain part of the comparison.
   Unexpected generated symbols remain fail-closed inside AlphaNormalize. *)
T3S25AlphaSelfTest[] := Module[{u,v,e1,e2},
  u=Module[{i,j},
    T3S25TestF[i,j] T3S25TestG[i,j]+T3S25TestF[i,j] T3S25TestH[i,j]];
  v=Module[{i,j},
    T3S25TestF[i,j] T3S25TestG[i,j]+T3S25TestF[i,j] T3S25TestH[i,j]];
  e1=delS2[SU2L,a,t25i1,t25i2]*
    T3RGBetaS2TripleInvariant[a,t25i3,t25i4];
  e2=delS2[SU2L,a,t25i1,t25i2]*
    T3RGBetaS2TripleInvariant[a,t25i3,t25i4];
  If[TrueQ[u===v] ||
     !TrueQ[T3S25SameRule[{1,2,3,4}->u,{1,2,3,4}->v]] ||
     !TrueQ[T3S25SameRule[{1,2,3,4}->e1,{1,2,3,4}->e2]] ||
     TrueQ[T3S25SameRule[{1,2,3,4}->e1,{1,2,3,4}->(2e2)]] ||
     TrueQ[T3S25SameRule[{1,2,3,4}->e1,{1,2,3,4}->
       (e2 /. t25i4->t25i5)]] ||
     TrueQ[T3S25SameRule[{1,2,3,4}->e1,{1,2,3,5}->e2]],
    T3S25Fail["E-series Module-index equivalence self-test failed"]
  ];
  True
];
T3S25Inspect[sym_Symbol] := Module[
  {info,fields,inv,coup,perms,sc,idx,raw,expected,ns,
   pos,subs,coeff,complexMetricOK=True,base,phi,barPhi,indexMap,scalarContraction,
   comparisons,badIndex},
  indexMap=T3S25Resolve["$fieldIndexMap"];
  scalarContraction=T3S25Resolve["$scalarContraction"];
  info=T3Stage22NativeInfo[sym];
  fields=T3Stage22NativeGet[info,"Fields"];
  inv=T3Stage22NativeGet[info,"Invariant"];
  coup=T3Stage22NativeGet[info,"Coupling"];
  perms=T3Stage22NativeGet[info,"UniqueArrangements"];
  sc=T3Stage22NativeGet[info,"SelfConjugate"];
  If[sc =!= False || Length[fields] =!= 4 || !ListQ[perms] ||
     Length[perms]<1 || Length[perms]>24,
    T3S25Fail["Invalid native quartic field/permutation metadata for "<>SymbolName[sym]]];
  If[!AllTrue[perms,Sort[#]==={1,2,3,4}&] || Length[DeleteDuplicates[perms]]=!=Length[perms],
    T3S25Fail["Invalid native permutation list for "<>SymbolName[sym]]];
  idx={t25i1,t25i2,t25i3,t25i4};
  pos=indexMap["All"] /@ fields;
  If[!AllTrue[pos,IntegerQ] || Length[pos]=!=4,
    T3S25Fail["Field index map incomplete for "<>SymbolName[sym]]];
  ns=Length[perms];
  base=(inv@@idx)*(coup@@(T3Stage22NativeGet[info,"Indices"]@@idx));
  raw=With[{f=nativeMap},f[info,fields,idx,idx,perms]];
  If[!ListQ[raw] || Length[raw]=!=ns,
    T3S25Fail["Runtime CouplingTensorMap count differs for "<>SymbolName[sym]]];
  expected=Table[
    subs=Thread[idx->idx[[p]]];
    (pos[[Ordering[p]]] -> (base/ns /.subs)),
    {p,perms}];
  comparisons=MapThread[T3S25SameRule,{raw,expected}];
  If[!And@@comparisons,
    badIndex=First@FirstPosition[comparisons,False];
    Print["Stage25 first mismatching permutation: ",perms[[badIndex]]];
    Print["Stage25 native rule: ",ToString[raw[[badIndex]],InputForm]];
    Print["Stage25 reconstructed rule: ",ToString[expected[[badIndex]],InputForm]];
    T3S25Fail["Native quartic assembly differs from independently reconstructed tensor rule for "<>SymbolName[sym]]
  ];
  (* Index-map entries represent phi and Bar[phi], not Cartesian real/imag
     fields. Verify this convention directly from the runtime metric. *)
  Do[
    phi=If[Head[f]===Bar,f[[1]],f];barPhi=Bar[phi];
    If[!KeyExistsQ[indexMap["Scalars"],phi] || !KeyExistsQ[indexMap["Scalars"],barPhi],
      T3S25Fail["Missing complex conjugate pair in native scalar index map"]];
    If[!TrueQ[scalarContraction[[indexMap["Scalars",phi],indexMap["Scalars",barPhi]]]==2],
      complexMetricOK=False],
    {f,fields}];
  If[!complexMetricOK,T3S25Fail["Native complex-scalar metric is not factor 2"]];
  (* RGBeta's GroupsAndIndices.m defines Matrix[m_][] = m.  The stored
     Coupling pure function is 6*Matrix[sym][##1]&, but with zero flavour
     indices its evaluated VALUE is 6*sym, not 6*Matrix[sym][].
     Compare exact Wolfram expressions rather than a pre-evaluation string. *)
  coeff=coup@@(T3Stage22NativeGet[info,"Indices"]@@idx);
  If[!TrueQ[coeff===6 sym],
    T3S25Fail["Unexpected evaluated native coupling factor in "<>
      SymbolName[sym]<>": "<>ToString[coeff,InputForm]]];
  <|"symbol"->SymbolName[sym],"field_species_positions"->pos,
    "native_permutations"->ns,"native_assembly_rules_checked"->Length[raw],
    "complex_conjugate_metric_two_verified"->complexMetricOK,
    "native_coupling_value_inputform"->ToString[coeff,InputForm],
    "assembly_equals_independent_permutation_reconstruction"->True|>
];
(* Read the native declaration inventory for exact B/C reused symbols and
   all other 50 slots; its model and symbol coverage is checked fail-closed. *)
declarationsPath=FileNameJoin[{root,"output","general_t3_stage22","rgbeta_native_declarations.json"}];
declarations=Quiet@Check[Import[declarationsPath,"RawJSON"],$Failed];
If[!AssociationQ[declarations] || Length[Keys[Lookup[declarations,"models",<||>]]]=!=16,
  Print["Stage25: Need refreshed Stage22 RGBeta declarations"];Exit[4]];
T3S25RunFull[] := Module[{rows=<||>,model,meta,build,ext,names,modelRows,records,total=0,k,record,name},
  T3S25AlphaSelfTest[];
  nativeMap = T3S25Resolve["CouplingTensorMap"];
  Print["Stage25: resolved runtime quartic assembly function: ",
    ToString[nativeMap, InputForm]];
  Do[
    Print["Stage25 native quartic assembly: ",model];
    meta=Join[registry["models",model,"dimensions"],{registry["models",model,"alpha"]}];
    build=CheckAbort[Check[Apply[T3RGBetaBuild,meta],$Failed],$Aborted];
    If[!AssociationQ[build],T3S25Fail["Failed to build "<>model]];
    T3GeneralQuarticAddedSymbols={};
    ext = FileNameJoin[{root,"RGE","running","rgbeta","GeneralQuartics.wl"}];
    If[CheckAbort[Check[Get[ext]; T3RGBetaRegisterGeneralQuartics[root,model];True,$Failed],$Aborted]=!=True,
      T3S25Fail["Quartic extension failed for "<>model]];
    names=Lookup[Lookup[declarations["models",model],"declarations",{}],"symbol",{}];
    If[!ListQ[names] || Length[names]=!=registry["models",model,"total_additional_quartics"] ||
       Length[DeleteDuplicates[names]]=!=Length[names],
      T3S25Fail["Invalid slot inventory for "<>model]];
    records=Lookup[declarations["models",model],"declarations",{}];
    Do[
      name=names[[k]];record=records[[k]];
      With[{current=T3Stage22NativeRecord[Symbol[name]]},
        If[!And@@(StringReplace[Lookup[record,#],WhitespaceCharacter..->""]===
                     StringReplace[Lookup[current,#],WhitespaceCharacter..->""]& /@
                     {"fields_inputform","invariant_inputform","coupling_factor_inputform","unique_arrangements_inputform"}),
          T3S25Fail["Stale Stage22 declaration: "<>model<>"/"<>name]]],
      {k,Length[names]}];
    modelRows=T3S25Inspect[Symbol[#]]& /@ names;
    AssociateTo[rows,model->modelRows];total+=Length[modelRows],
    {model,Sort[Keys[declarations["models"]]]}];
  If[total=!=50,T3S25Fail["Expected 50 native quartics, got "<>ToString[total]]];
  <|"format"->"stage25-live-rgbeta-quartic-assembly-v1",
    "status"->"NativeComplexQuarticAssemblyCheckedNotPhysicalPotentialSignCertificate",
    "source"->"RGBeta runtime CouplingTensorMap and scalar index/contraction metric",
    "models"->rows,"slots_checked"->total,"models_checked"->16,
    "all_native_permutation_reconstructions_exact"->True,
    "all_complex_conjugate_metric_two_verified"->True,
    "native_complex_species_to_cartesian_real_intertwiner_verified"->False,
    "matchete_relative_potential_sign_verified"->False,
    "physical_coupling_mapping_certified"->False,"production_modified"->False|>
];
result=CheckAbort[Check[Catch[T3S25RunFull[],"T3Stage25"],$Failed],$Aborted];
If[!AssociationQ[result] || Lookup[result,"slots_checked",0]=!=50,
  Print["Stage25 native quartic assembly FAILED"];Exit[5]];
If[!DirectoryQ[DirectoryName[outPath]],
  CreateDirectory[DirectoryName[outPath],CreateIntermediateDirectories->True]];
write=Quiet@Check[Export[outPath,result,"RawJSON"],$Failed];
If[write===$Failed || !FileExistsQ[outPath],
  Print["Stage25 native JSON export FAILED"];Exit[6]];
Print["Stage25 native complex-field assembly evidence: ",outPath];
Print["Physical sign and Cartesian real-field basis: UNCERTIFIED"];
 ),
 "triplet", (
T3S28Fail[msg_String]:=(Print["Stage28 ERROR: ",msg];Throw[$Failed,"T3Stage28"]);
T3S28Resolve[suffix_String]:=Module[{names},
  names=DeleteDuplicates@Flatten[Names/@{"RGBeta`"<>suffix,
    "RGBeta`Private`"<>suffix,"RGBeta`*`"<>suffix,"*`"<>suffix}];
  names=Select[names,StringStartsQ[#,"RGBeta`"]&&
    Last[StringSplit[#,"`"]]===suffix&];
  If[Length[names]=!=1,T3S28Fail["Need one RGBeta symbol "<>suffix<>
    "; found: "<>ToString[names,InputForm]]];
  Symbol[First[names]]
];
T3S28Models={"A_+0","A_-2","D_+0","D_-2","E_+0","E_-2"};
T3S28Inspect[model_String]:=Module[
  {dims,meta,build,triplets={},rep,dim,cas,tr,gen,bar,orth,
   expected,im,metric,scal,barScal,pos,barPos},
  Print["Stage28 native SU2 triplet structure: ",model];
  meta=reg["models",model];dims=meta["dimensions"];
  If[!ListQ[dims]||Length[dims]=!=3,T3S28Fail["Bad dimensions "<>model]];
  expected=Switch[model,"A_+0"|"A_-2",{1,3},
    "D_+0"|"D_-2",{3,1},"E_+0"|"E_-2",{3,3},_,{}];
  If[Take[dims,2]=!=expected,T3S28Fail["Triplet species dimension mismatch "<>model]];
  build=CheckAbort[Check[Apply[T3RGBetaBuild,Join[dims,{meta["alpha"]}]],$Failed],$Aborted];
  If[!AssociationQ[build],T3S28Fail["RGBeta model build failed "<>model]];
  rep=SU2L[S2];dim=Dim[rep];cas=Casimir2[rep];tr=TraceNormalization[rep];
  If[!TrueQ[dim===3&&cas===2&&tr===2],
    T3S28Fail["Native SU2 symmetric-square dimension/Casimir/trace mismatch "<>model<>
      ": "<>ToString[{dim,cas,tr},InputForm]]];
  gen=tGen[rep,t28A,t28x,t28y];
  If[Head[gen]=!=tGen,T3S28Fail["Unexpected numeric or rewritten S2 generator "<>model]];
  bar=tGen[Bar[rep],t28A,t28x,t28y];
  If[!TrueQ[bar===-tGen[rep,t28A,t28y,t28x]],
    T3S28Fail["Native conjugate generator convention changed "<>model]];
  orth=delS2[SU2L,t28r,t28i,t28j]*delS2[SU2L,t28s,t28i,t28j];
  If[!TrueQ[orth===del[rep,t28r,t28s]],
    T3S28Fail["Native S2 symmetric-doublet contraction changed "<>model<>
      ": "<>ToString[orth,InputForm]]];
  im=T3S28Resolve["$fieldIndexMap"];
  metric=T3S28Resolve["$scalarContraction"];
  Do[
    If[dims[[k]]===3,
      scal=If[k===1,S1,S2];barScal=Bar[scal];
      If[!KeyExistsQ[$scalars,scal]||
         !MemberQ[T3Stage22NativeGet[$scalars[scal],"GaugeRep"],rep],
        T3S28Fail["Triplet field does not use SU2L[S2] "<>model]];
      If[!KeyExistsQ[im["Scalars"],scal]||!KeyExistsQ[im["Scalars"],barScal],
        T3S28Fail["Missing complex triplet/conjugate index "<>model]];
      pos=im["Scalars",scal];barPos=im["Scalars",barScal];
      If[!TrueQ[metric[[pos,barPos]]===2]||
         !TrueQ[metric[[barPos,pos]]===2],
         T3S28Fail["Native scalar conjugate metric factor changed "<>model]];
      AppendTo[triplets,SymbolName[scal]]]
    ,{k,2}];
  If[Length[triplets]=!=Count[expected,3],T3S28Fail["Triplet count differs "<>model]];
  <|"model"->model,"scalar_su2_dimensions"->expected,
    "triplet_fields"->triplets,
    "native_S2_representation"->"SU2L[S2]",
    "dimension"->dim,"quadratic_casimir"->cas,"trace_normalisation"->tr,
    "native_generator_inputform"->ToString[gen,InputForm],
    "native_generator_is_symbolic"->True,
    "native_conjugate_generator_minus_transpose"->True,
    "native_delS2_orthogonality"->True,
    "native_complex_conjugate_metric_two"->True,
    "native_numerical_generator_components_exported"->False|>
];
T3S28Run[]:=Module[{rows},
  rows=T3S28Inspect/@T3S28Models;
  <|"format"->"stage28-live-rgbeta-s2-structure-v1",
    "source"->"RGBeta runtime group representation and scalar index internals",
    "models_checked"->Length[rows],"models"->rows,
    "all_group_representation_checks_passed"->True,
    "all_native_barred_generator_rules_passed"->True,
    "all_native_delS2_contractions_passed"->True,
    "native_numerical_triplet_generators_available"->False,
    "physical_cross_package_component_basis_certified"->False,
    "physical_coupling_mapping_certified"->False,
    "production_modified"->False|>
];
result=CheckAbort[Check[Catch[T3S28Run[],"T3Stage28"],$Failed],$Aborted];
If[!AssociationQ[result]||Lookup[result,"models_checked",0]=!=6,
  Print["Stage28 native structure export FAILED"];Exit[5]];
If[!DirectoryQ[DirectoryName[outPath]],
  CreateDirectory[DirectoryName[outPath],CreateIntermediateDirectories->True]];
write=Quiet@Check[Export[outPath,result,"RawJSON"],$Failed];
If[write===$Failed||!FileExistsQ[outPath],
  Print["Stage28 JSON export FAILED"];Exit[6]];
Print["Stage28 native symbolic triplet structure: 6/6 models"]; 
Print["RGBeta S2 numerical generator components: NOT SPECIFIED by abstract tGen"]; 
Print["Physical cross-package component basis and coupling map: UNCERTIFIED"]; 
Print["Report: ",outPath];
 )
];

Exit[0];
