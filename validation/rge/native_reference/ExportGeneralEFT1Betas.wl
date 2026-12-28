(* Baseline and extended 16-model conditional renormalisable scalar EFT1 one-loop
   RGBeta export. Keeps the existing production model unchanged.
   Usage: wolframscript -file validation/rge/native_reference/ExportGeneralEFT1Betas.wl MODEL OUTPUT.json
   No Wilson coefficients, scalar quadratic extensions, or certified
   Matchete<->RGBeta coupling normalization are asserted. *)
ClearAll["Global`*"];
If[!MemberQ[{2,3,6},Length[$ScriptCommandLine]],
 Print["Usage: ExportGeneralEFT1Betas.wl MODEL OUTPUT.json (extended), dS1 dS2 dF alpha OUTPUT.json (baseline), or OUTPUT.json (B(+1) legacy)"];Exit[64]];
baselineMode = Length[$ScriptCommandLine]===6;
batch20Mode = Length[$ScriptCommandLine]===2;
model = If[batch20Mode,"B_+1",If[baselineMode,None,$ScriptCommandLine[[2]]]];
out = ExpandFileName[Last[$ScriptCommandLine]];
root = DirectoryName[ExpandFileName[$InputFileName],4];
If[!baselineMode && FileExistsQ[out],DeleteFile[out]];
If[CheckAbort[Quiet @ Check[Needs["RGBeta`"] ; True,$Failed],$Aborted] =!= True,
 Print["EFT1: Cannot load RGBeta"];Exit[2]];
(* All three historical modes use this same native class-level projection.
   Do not wrap native Monitor in Check[]; enforce result and singularity gates. *)
T3EFT1ProjectQuartics[] := Module[{messages={},result},
 result=CheckAbort[Block[{$MessageList={}},
   Module[{raw},raw=RGBeta`BetaTerm[RGBeta`Quartic,1];
     messages=DeleteDuplicates[ToString[#,InputForm]&/@$MessageList];raw]],$Aborted];
 <|"projected"->result,"messages"->messages|>
];
T3BulkFail[msg_String] := (Print["Bulk EFT1 ERROR: ",msg];Throw[$Failed,"T3Bulk"]);
T3BulkExport[] := Module[
 {registry,entry,dims,alpha,newRows,reusedRows,names,reused,extraFile,modelFile,
 commonFile,build,baseline,baseNames,qNames,projected,messages={},actual,
 nonQ,baseQ,extraQ,betas,invalid,converted,meta,projection,report,expected},
 registry=Quiet @ Check[Import[FileNameJoin[{root,"RGE","general","generated",
     "general_rgbeta_quartic_registry.json"}],"RawJSON"],$Failed];
 If[!AssociationQ[registry] || Length[Lookup[registry,"models",<||>]] =!= 16 ||
   !KeyExistsQ[registry["models"],model],T3BulkFail["Invalid 16-model registry/model"]];
 entry=registry["models"][model];
 dims=Lookup[entry,"dimensions",{}];alpha=Lookup[entry,"alpha",Null];
 newRows=Lookup[entry,"new_rgbeta_symbols",{}];
 reusedRows=Lookup[entry,"preexisting_rgbeta_symbols",{}];
 If[!ListQ[dims] || Length[dims]=!=3 || !AllTrue[dims,IntegerQ] ||
    !IntegerQ[alpha] || !ListQ[newRows] || !ListQ[reusedRows],
    T3BulkFail["Invalid model registry representation"]];
 names=Lookup[#,"name",Missing["name"]]& /@ newRows;
 reused=Lookup[#,"existing_name",Missing["existing_name"]]& /@ reusedRows;
 If[batch20Mode && (dims=!={2,2,1} || alpha=!=1 || reused=!={} ||
    names=!={"lambdaT3GeneralQ022000I1"}),
    T3BulkFail["Legacy B(+1) registry representation/extra-quartic changed"]];
 If[!AllTrue[Join[names,reused],StringQ] ||
    Length[Join[names,reused]] =!= Lookup[entry,"total_additional_quartics",-1] ||
    Length[DeleteDuplicates[Join[names,reused]]]=!=Length[Join[names,reused]],
    T3BulkFail["Invalid extra quartic symbol inventory"]];
 extraFile = FileNameJoin[{root,"RGE","running","rgbeta","GeneralQuartics.wl"}];
 modelFile=FileNameJoin[{root,"RGE","running","rgbeta","T3RGBetaModel.wl"}];
 commonFile=FileNameJoin[{root,"RGE","running","rgbeta","T3RGBetaRunnerCommon.wl"}];
 If[!And@@(FileExistsQ/@{extraFile,modelFile,commonFile}),
    T3BulkFail["Missing existing generated/native source"]];
 Get[commonFile]; Get[modelFile];
 build=Quiet@Check[Apply[T3RGBetaBuildEFT1,Append[dims,alpha]],$Failed];
 If[!AssociationQ[build] ||
    {Lookup[build,"dS1"],Lookup[build,"dS2"],Lookup[build,"dF"],Lookup[build,"alpha"]}
       =!= Append[dims,alpha] || Lookup[build,"ActiveBSMFields",{}]=!={"S1","S2"},
    T3BulkFail["Incorrect native EFT1 representation"]];
 If[CheckAbort[Check[Get[extraFile]; T3RGBetaRegisterGeneralQuartics[root,model];True,$Failed],$Aborted]=!=True ||
    !ValueQ[T3GeneralQuarticAddedSymbols] ||
    Sort[SymbolName/@T3GeneralQuarticAddedSymbols]=!=Sort[names] ||
    T3GeneralQuarticExpectedCount=!=Length[names]+Length[reused] ||
    T3GeneralQuarticReusedCount=!=Length[reused],
    T3BulkFail["Generated native quartic vertex registration failed"]];
 baseline=Quiet@Check[T3RGBetaEFT1OneLoopBetas[], $Failed];
 If[!AssociationQ[baseline] || Length[baseline]<15,
    T3BulkFail["Missing scalar EFT1 baseline beta functions"]];
 baseNames=Keys[baseline];
 If[batch20Mode,
   expected={"gY","g2","g3","yu","yd","ye","mS1Sq","mS2Sq","lambdaH","lambdaS1","lambdaS2","lambdaH1","lambdaH2","lambda12","lambdaT3","lambdaH1Adj","lambdaH2Adj","lambda12Adj"};
   If[Sort[baseNames]=!=Sort[expected],T3BulkFail["Unexpected Batch20 baseline EFT1 beta symbols"]]];

 If[!SubsetQ[baseNames,reused] || Length[Intersection[baseNames,names]]>0,
    T3BulkFail["New/reused RGBeta quartic inventory inconsistent"]];
 Print["Bulk EFT1 ",model,": native full Quartic-class projection, new=",Length[names]];
 projection=T3EFT1ProjectQuartics[];
 projected=projection["projected"];messages=projection["messages"];
 If[!AssociationQ[projected] || AnyTrue[messages,StringContainsQ[#,"singular"]&],
   Print["Native warnings: ",ToString[Take[messages,UpTo[15]],InputForm]];
   T3BulkFail["Native quartic-class projector failed"]];
 qNames=Select[baseNames,StringStartsQ[#,"lambda"]&];
 actual=Sort[SymbolName/@Keys[projected]];
 If[actual=!=Sort[Join[qNames,names]],
    T3BulkFail["Native projected quartic inventory incomplete: "<>ToString[actual,InputForm]]];
 nonQ=KeySelect[baseline,!StringStartsQ[#,"lambda"]&];
 baseQ=Association@Table[name->Lookup[projected,Symbol[name],Missing["base",name]],{name,qNames}];
 extraQ=Association@Table[name->Lookup[projected,Symbol[name],Missing["new",name]],{name,names}];
 betas=Join[nonQ,baseQ,extraQ];
 invalid[x_]:=x===$Failed||x===$Aborted||x===Indeterminate||MissingQ[x]||
      !FreeQ[HoldComplete[x],_BetaTerm|_QuarticTensors|_CheckProjection];
 If[Sort[Keys[betas]]=!=Sort[Join[baseNames,names]]||
    AnyTrue[Values[betas],invalid],T3BulkFail["Incomplete native coupled one-loop equations"]];
 converted=T3RGBetaConventionalReportBetas[betas];
 meta=<|"SharedScalar"->False,"dS1"->dims[[1]],"dS2"->dims[[2]],
  "dF"->dims[[3]],"alpha"->alpha,"IntegratedField"->"F",
  "ActiveBSMFields"->{"S1","S2"},
  "ReportBetaConvention"->"16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"|>;
 report=<|"format"->"t3-bulk-general-scalar-eft1-rgbeta-v1","status"->"Success",
   "model"->model,"metadata"->meta,
   "base_beta_symbols"->baseNames,"new_quartic_symbols"->names,
   "reused_quartic_symbols"->reused,
   "physical_coupling_mapping_certified"->False,
   "general_quadratic_terms_evolved"->False,
   "wilson_matching_performed"->False,
   "report_betas"->T3RGBetaSerializeAssociation[converted]|>;
 If[batch20Mode,report=Join[KeyDrop[report,{"reused_quartic_symbols","general_quadratic_terms_evolved"}],<|
   "format"->"batch20-b-p1-coupled-eft1-rgbeta-betas-v1",
   "stage29_quartic_evolved_in_this_export"->False,
   "source"->"Native EFT1 RGBeta BetaTerm[Quartic,1] with Stage31 B(+1) generated vertex"|>]];
 report
];
T3S34Fail[reason_String] := (
  Print["Stage34 EXPORT ERROR: ", reason];
  Throw[$Failed, "T3S34"]
);
T3S34ErrorExpressionQ[expr_] := (
  expr === $Failed || expr === $Aborted ||
  !FreeQ[Unevaluated[expr], _RGBeta`BetaTerm] ||
  !FreeQ[Unevaluated[expr], _Missing]
);

T3S34Export[] := Module[
  {cfg, build, projected, bare, report, meta, path, nonQuartic,
   quartics, all, newKeys, unexpected, messages = {}, key, beta, result, projection},
  cfg = T3RGBetaParseRunnerArguments[];
  If[TrueQ[cfg["SharedMode"]], T3S34Fail["Only ordinary split-scalar T3 is supported"]];
  If[!MemberQ[{{1,3,2},{2,2,1},{2,2,3},{3,1,2},{3,3,2}},
     {cfg["dS1"],cfg["dS2"],cfg["dF"]}],
     T3S34Fail["Unsupported scalar/fermion representation"]];
  path = cfg["OutputPath"];
  Print["Stage34: building ordinary EFT1 ",
    {cfg["dS1"],cfg["dS2"],cfg["dF"],cfg["alpha"]}];
  build = T3RGBetaBuildEFT1[cfg["dS1"],cfg["dS2"],cfg["dF"],cfg["alpha"]];
  If[!AssociationQ[build], T3S34Fail["EFT1 model builder did not return an Association"]];

  (* Gauge and SM Yukawa, then both scalar mass parameters. *)
  nonQuartic = <|
    "gY" -> RGBeta`BetaTerm[gY,1],
    "g2" -> RGBeta`BetaTerm[g2,1],
    "g3" -> RGBeta`BetaTerm[g3,1],
    "yu" -> RGBeta`BetaTerm[yu,1],
    "yd" -> RGBeta`BetaTerm[yd,1],
    "ye" -> RGBeta`BetaTerm[ye,1],
    "mS1Sq" -> RGBeta`BetaTerm[mS1Sq,1],
    "mS2Sq" -> RGBeta`BetaTerm[mS2Sq,1]
  |>;

  Print["Stage34: projecting native full EFT1 quartic class"];
  (* An RGBeta Monitor may print FrontEndObject::notavail under wolframscript,
     which is not a beta-function failure. Avoid Check[..., $Failed] here. *)
  projection=T3EFT1ProjectQuartics[];
  projected=projection["projected"];messages=projection["messages"];
  Print["Stage34: projected head=", Head[projected], "; native messages=", Length[messages]];
  If[!AssociationQ[projected] || Length[projected] == 0,
     T3S34Fail["Native quartic-class result is not a nonempty Association"]];
  If[AnyTrue[messages, StringContainsQ[#, "singular"] &],
     T3S34Fail["Singular quartic projection"]];
  quartics = Association @ KeyValueMap[(SymbolName[#1] -> #2) &, projected];
  If[!FreeQ[quartics, _Missing], T3S34Fail["Projected beta contains Missing"]];
  newKeys = Keys[quartics];
  If[Length[newKeys] != Length[DeleteDuplicates[newKeys]] ||
     Length[Intersection[newKeys, Keys[nonQuartic]]] > 0,
     T3S34Fail["Duplicate/overlapping coupling inventory"]];
  all = Join[nonQuartic, quartics];
  If[AnyTrue[Values[all], T3S34ErrorExpressionQ],
     T3S34Fail["One or more EFT1 beta expressions are missing/unresolved"]];
  If[!SubsetQ[Keys[all], {"gY","g2","g3","yu","yd","ye",
       "mS1Sq","mS2Sq","lambdaH","lambdaS1","lambdaS2",
       "lambdaH1","lambdaH2","lambda12","lambdaT3"}],
     T3S34Fail["Required EFT1 baseline beta inventory is incomplete"]];
  meta = Join[T3RGBetaCommonMetadata[cfg, build],
     <|"IntegratedField" -> "F", "ActiveBSMFields" -> {"S1","S2"},
       "ReportBetaConvention" -> "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"|>];
  report = T3RGBetaConventionalReportBetas[all];
  If[AnyTrue[Values[report], T3S34ErrorExpressionQ],
     T3S34Fail["Reported beta expression unresolved"]];
  T3RGBetaWriteJSON[path, <|
    "format" -> "stage34-ordinary-t3-eft1-projected-rgbeta-v1",
    "status" -> "Success",
    "metadata" -> meta,
    "source" -> "RGBeta BetaTerm[Quartic,1] projected in scalar-only EFT1",
    "physical_coupling_mapping_certified" -> False,
    "new_stage29_quartics_integrated" -> False,
    "beta_symbols" -> Keys[all],
    "report_betas" -> T3RGBetaSerializeAssociation[report]
  |>];
  Print["Stage34 EFT1 projected beta export PASSED: ",Length[all]," couplings"];
  Print["Report: ", path];
  True
];

If[baselineMode,
 Get[FileNameJoin[{root,"RGE/running/rgbeta/T3RGBetaRunnerCommon.wl"}]];
 Get[FileNameJoin[{root,"RGE/running/rgbeta/T3RGBetaModel.wl"}]];
 result=CheckAbort[Catch[T3S34Export[],"T3S34"],$Aborted];
 If[result=!=True,Print["Stage34 EFT1 beta export FAILED"];Exit[2]];
 Exit[0]
];
result=CheckAbort[Catch[T3BulkExport[],"T3Bulk"],$Aborted];
If[!AssociationQ[result] || Lookup[result,"status",""]=!="Success",
 Print["Bulk EFT1 export failed for ",model];Exit[2]];
If[!DirectoryQ[DirectoryName[out]],CreateDirectory[DirectoryName[out],CreateIntermediateDirectories->True]];
If[Quiet@Check[Export[out,result,"RawJSON"],$Failed]===$Failed||!FileExistsQ[out],
 Print["Bulk EFT1 JSON export failed"];Exit[3]];
Print["Bulk EFT1 ",model,": ",Length[result["base_beta_symbols"]],
 " baseline + ",Length[result["new_quartic_symbols"]]," new betas EXPORTED"];
Exit[0];
