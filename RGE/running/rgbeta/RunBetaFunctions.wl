(* Unified RGBeta runner. BASE: renormalisable UV/EFT1.
   GENERAL: full quartic projection, candidate basis.
   QUADRATIC: candidate additional complex mass couplings; not a certified
   physical Matchete mass map. V2=mu2*(Bar[S])^2+h.c. (or mixed Bar[S1] Bar[S2]).
   All three retain their original JSON contracts.
   Usage: wolframscript -file RunBetaFunctions.wl BASE UV|EFT1 dS1 dS2 dF alpha output.json
          wolframscript -file RunBetaFunctions.wl BASE UV|EFT1 SHARED dS dF output.json
          wolframscript -file RunBetaFunctions.wl GENERAL|QUADRATIC UV|EFT1 dS1 dS2 dF alpha MODEL output.json
*)
ClearAll["Global`*"];
Needs["RGBeta`"];
scriptDir = DirectoryName @ ExpandFileName[$InputFileName];
rootDir = DirectoryName @ DirectoryName @ DirectoryName[scriptDir];
Get[FileNameJoin[{scriptDir, "T3RGBetaRunnerCommon.wl"}]];
Get[FileNameJoin[{scriptDir, "T3RGBetaModel.wl"}]];

If[Length[$ScriptCommandLine] < 3, Print["Expected profile and stage"]; Exit[2]];
profile = ToUpperCase[$ScriptCommandLine[[2]]];
stage = ToUpperCase[$ScriptCommandLine[[3]]];
If[!MemberQ[{"BASE","GENERAL","QUADRATIC"},profile] ||
   !MemberQ[{"UV","EFT1"},stage], Print["Unknown profile or stage"]; Exit[2]];

T3BuildForStage[] := Switch[{stage,sharedMode},
 {"UV",True}, T3RGBetaBuildShared[dS1,dF],
 {"UV",False}, T3RGBetaBuild[dS1,dS2,dF,alpha],
 {"EFT1",True}, T3RGBetaBuildSharedEFT1[dS1,dF],
 {"EFT1",False}, T3RGBetaBuildEFT1[dS1,dS2,dF,alpha]];
T3BetasForStage[] := Switch[{stage,sharedMode},
 {"UV",True}, T3RGBetaSharedOneLoopBetas[],
 {"UV",False}, T3RGBetaOneLoopBetas[],
 {"EFT1",True}, T3RGBetaSharedEFT1OneLoopBetas[],
 {"EFT1",False}, T3RGBetaEFT1OneLoopBetas[]];

If[profile === "BASE",
config = T3RGBetaParseRunnerArguments[Join[{First[$ScriptCommandLine]}, Drop[$ScriptCommandLine,3]]];

sharedMode = config["SharedMode"];
dS1 = config["dS1"];
dS2 = config["dS2"];
dF = config["dF"];
alpha = config["alpha"];
outputPath = config["OutputPath"];

(* Build our UV model *)
build = CheckAbort[
    Quiet[
        T3BuildForStage[]
    ],
    $Aborted
];

(* If building fails we have this *)
If[!AssociationQ[build],
    T3RGBetaWriteJSON[
        outputPath,
        <|
            "status" -> "Failed",
            "stage" -> "Build",
            "dimensions" -> {dS1, dS2, dF},
            "alpha" -> alpha
        |>
    ];
    Exit[1];
];


(* Builds the jsonmeta data, as some things dont work with JSON *)
If[stage === "UV",
jsonMetadata = Join[
    T3RGBetaCommonMetadata[config, build],
    <|
        "YF" -> ToString[InputForm[build["YF"]]],
        "MajoranaFermion" -> TrueQ[build["MajoranaFermion"]]
    |>
],
jsonMetadata = Join[
    T3RGBetaCommonMetadata[config, build],
    <|
        "IntegratedField" -> "F",
        "ActiveBSMFields" -> If[sharedMode, {"S"}, {"S1", "S2"}]
    |>
]
];

(* We get our one loop beta function calculation here *)
betaAssociation = CheckAbort[
    Quiet[
        T3BetasForStage[]
    ],
    $Aborted
];

(* Fail condition for rgbeta *)
If[betaAssociation === $Aborted || !AssociationQ[betaAssociation],
    T3RGBetaWriteJSON[
        outputPath,
        <|
            "status" -> "Failed",
            "stage" -> "BetaGeneration",
            "metadata" -> jsonMetadata
        |>
    ];
    Exit[1];
];


stringBetas = T3RGBetaSerializeAssociation[betaAssociation];

(* Reverse RGBeta convention to our convention *)
reportBetaAssociation = T3RGBetaConventionalReportBetas[betaAssociation];

stringReportBetas = T3RGBetaSerializeAssociation[reportBetaAssociation];

(* TeXForm is retained as a first-pass rendering.  RGBeta has internal heads
   such as Matrix, Trans and Bar that TeXForm does not know how to typeset.
   Reports/RGEComparison.py performs the final physics-aware display cleanup
   while using these exact expressions. *)
latexReportBetas = T3RGBetaLaTeXAssociation[reportBetaAssociation];


result = <|
    "status" -> "Success",
    "metadata" -> Append[
        jsonMetadata,
        "ReportBetaConvention" ->
            "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"
    ],
    "betas" -> stringBetas,
    "report_betas" -> stringReportBetas,
    "report_beta_latex" -> latexReportBetas
|>;

T3RGBetaWriteJSON[outputPath, result];

Print["RGBeta T3 ", stage, " RGE export: SUCCESS"];
Print["Output: ", outputPath];
Exit[0]
];

T3QFail[message_] := (Print["Quadratic RGBeta error: ", message]; Exit[2]);
args = Drop[$ScriptCommandLine,3];
If[Length[args] =!= 6, Print["Expected dS1 dS2 dF alpha MODEL output.json"]; Exit[2]];
sharedMode = False;
{dS1,dS2,dF,alpha} = T3RGBetaParseIntegerToken /@ args[[1;;4]];
modelName = args[[5]];
outputPath = ExpandFileName[args[[6]]];
modelClass = Switch[{dS1,dS2,dF},
 {1,3,2},"A", {2,2,1},"B", {2,2,3},"C",
 {3,1,2},"D", {3,3,2},"E", _,"INVALID"];
expected = modelClass <> "_" <> If[alpha < 0,"-","+"] <> ToString[Abs[alpha]];
If[modelName =!= expected, T3QFail["Model/representation mismatch"]];


extensionPath = FileNameJoin[{rootDir,"RGE","running","rgbeta","GeneralQuartics.wl"}];
If[!FileExistsQ[extensionPath], Print["Missing extension: ",extensionPath];Exit[4]];
If[profile === "QUADRATIC",
registryPath = FileNameJoin[{rootDir,"RGE","general","generated",
 "general_rgbeta_quartic_registry.json"}];
registry = Import[registryPath,"RawJSON"];
If[!AssociationQ[registry] ||
    !KeyExistsQ[registry["models"],modelName],
 T3QFail["Missing model from Stage29 registry"]];
entry = registry["models",modelName];
If[entry["dimensions"] =!= {dS1,dS2,dF} ||
    entry["alpha"] =!= alpha,
 T3QFail["Registry field content mismatch"]];


];
build = If[profile === "GENERAL",
 CheckAbort[Quiet @ Check[T3BuildForStage[], $Failed], $Aborted],
 CheckAbort[T3BuildForStage[], $Aborted]];
If[!AssociationQ[build], Print["RGBeta base model build failed"];Exit[5]];
T3GeneralQuarticAddedSymbols = {};
registered = CheckAbort[Check[Get[extensionPath]; T3RGBetaRegisterGeneralQuartics[rootDir,modelName];True,$Failed],$Aborted];
If[registered =!= True ||
 Length[T3GeneralQuarticAddedSymbols] + T3GeneralQuarticReusedCount =!=
   If[profile === "GENERAL", T3GeneralQuarticExpectedCount, entry["total_additional_quartics"]],
 Print["General scalar quartic registration failed"]; Exit[6]];
If[profile === "QUADRATIC",
(* Exactly eight model-specific complex mass-parameter declarations in the
   ordinary 16-model catalogue; zero for all remaining assignments. *)
extraMassSymbol = None;
extraQuadraticKind = "none";
Which[
 alpha == 0 && MemberQ[{"A","D","E"},modelClass],
    extraMassSymbol = muT3GeneralS1Sq;
    extraQuadraticKind = "self_s1";
    AddScalarMass[muT3GeneralS1Sq,{Bar @ S1,Bar @ S1},
      GroupInvariant -> If[dS1 == 1,(1 &),
         (del[SU2L @ S2,#1,#2] &)], SelfConjugate -> False],
 alpha == -2 && MemberQ[{"A","D","E"},modelClass],
    extraMassSymbol = muT3GeneralS2Sq;
    extraQuadraticKind = "self_s2";
    AddScalarMass[muT3GeneralS2Sq,{Bar @ S2,Bar @ S2},
      GroupInvariant -> If[dS2 == 1,(1 &),
         (del[SU2L @ S2,#1,#2] &)], SelfConjugate -> False],
 alpha == -1 && MemberQ[{"B","C"},modelClass],
    extraMassSymbol = muT3GeneralS1S2;
    extraQuadraticKind = "mixed";
    AddScalarMass[muT3GeneralS1S2,{Bar @ S1,Bar @ S2},
      GroupInvariant -> (eps[SU2L @ fund,#1,#2] &),
      SelfConjugate -> False]
];
If[(extraMassSymbol === None) =!= (entry["quadratics_not_implemented"] === 0),
 T3QFail["One-to-one quadratic registry coverage failed"]];

Print["Calculating general ",stage," beta functions for ",modelName,
 " with quadratic kind ",extraQuadraticKind];

];
baseBetas = CheckAbort[Quiet @ Check[T3BetasForStage[], $Failed], $Aborted];
If[!AssociationQ[baseBetas],Print["Base RGBeta betas failed"];Exit[7]];
(* All the quartic betas, including the existing ones, require the global
   projection because independent invariants can have identical field lists. *)
projectedQuartics = CheckAbort[BetaTerm[Quartic,1], $Aborted];
If[!AssociationQ[projectedQuartics], Print["Full quartic projection failed"]; Exit[8]];
quarticNames = Association @ KeyValueMap[(SymbolName[#1] -> #2)&, projectedQuartics];
newNames = SymbolName /@ T3GeneralQuarticAddedSymbols;

If[profile === "GENERAL",
missingNames = Complement[newNames, Keys[quarticNames]];
If[missingNames =!= {},
  Print["Projected quartic betas missing new couplings: ", missingNames];
  Exit[8]
];
If[AnyTrue[Values[quarticNames],
    (# === $Failed || # === $Aborted || !FreeQ[#, BetaTerm]) &],
  Print["Full quartic projection returned an unevaluated or failed beta."];
  Exit[8]
];

(* Replace *all* old quartic beta entries using the same projected system.
   Base gauge/Yukawa/mass entries are unchanged. Join overrides matching
   entries with the right-hand association, avoiding mixed conventions. *)
baseQuarticKeys = Intersection[Keys[baseBetas], Keys[quarticNames]];
baseBetas = Join[baseBetas, KeyTake[quarticNames, baseQuarticKeys]];
extraBetas = KeyTake[quarticNames, newNames];
If[Length[extraBetas] =!= Length[newNames],
  Print["Projected quartic beta count mismatch."]; Exit[8]
];
If[Intersection[Keys[baseBetas], Keys[extraBetas]] =!= {},
  Print["Duplicate RGBeta beta symbol"];Exit[9]
];
betas = Join[baseBetas,extraBetas];

metadataConfig = <|"SharedMode"->False,"dS1"->dS1,"dS2"->dS2,
 "dF"->dF,"alpha"->alpha|>;
metadata = Join[
 T3RGBetaCommonMetadata[metadataConfig,build],
 <|"GeneralScalarModel"->modelName,"GeneralScalarStage"->stage,
 "GeneralScalarBasisStatus"->"CandidateNativeRGBetaUnmappedToMatchete",
 "GeneralScalarAdditionalQuartics"->T3GeneralQuarticExpectedCount,
 "GeneralScalarExistingStructuralCount"->T3GeneralQuarticReusedCount,
 "GeneralScalarNewBetaKeys"->Keys[extraBetas],
 "GeneralScalarQuarticBetaBasis"->"RGBetaFullQuarticProjection",
 "GeneralScalarExistingQuarticBetasProjected"->baseQuarticKeys,
 "GeneralScalarQuadraticMassMixing"->"NotIncluded",
 "NativeRGBetaCheckInvarianceUsed"->False,
 "IndependentGaugeStructureChecks"->"U1Y/Z2/field typing/SU2 candidate rank; no RGBeta Ward check",
 "ReportBetaConvention"->"16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"
 |>
];
If[stage === "UV",
 metadata = Join[metadata,
  <|"YF"->ToString[InputForm[build["YF"]]],
    "MajoranaFermion"->TrueQ[build["MajoranaFermion"]]|>]
];

report = T3RGBetaConventionalReportBetas[betas];
result = <|"status"->"Success","metadata"->metadata,
 "betas"->T3RGBetaSerializeAssociation[betas],
 "report_betas"->T3RGBetaSerializeAssociation[report]|>;
T3RGBetaWriteJSON[outputPath,result];
Print["Experimental general T3 RGBeta export: SUCCESS, model ",modelName,
 " stage ",stage," new quartics ",Length[extraBetas]];
Print["Output: ",outputPath];

Exit[0]
];

If[!SubsetQ[Keys[quarticNames],newNames],
 T3QFail["Missing general quartic beta symbols"]];
base = Join[baseBetas,quarticNames];
(* Recompute both diagonal mass beta functions WITH the new bilinear vertex.
   The first base calculation already sees it; these explicit overrides are
   a diagnostic guard against accidentally retaining pre-registration betas. *)
base = Join[base,<|
 "mS1Sq"->BetaTerm[mS1Sq,1],
 "mS2Sq"->BetaTerm[mS2Sq,1]|>];
If[extraMassSymbol =!= None,
 massBeta = CheckAbort[BetaTerm[extraMassSymbol,1],$Aborted];
 base = Join[base,<|SymbolName[extraMassSymbol]->massBeta|>]
];
If[AnyTrue[Values[base],
 (# === $Failed || # === $Aborted || !FreeQ[#,BetaTerm|Missing|Indeterminate] &)],
 T3QFail["Unresolved mass/quartic beta expression"]];
meta = Join[
 T3RGBetaCommonMetadata[<|"SharedMode"->False,"dS1"->dS1,
 "dS2"->dS2,"dF"->dF,"alpha"->alpha|>,build],
 <|"GeneralScalarModel"->modelName,"GeneralScalarStage"->stage,
 "GeneralScalarBasisStatus"->"CandidateNativeRGBetaUnmappedToMatchete",
 "GeneralScalarQuarticBetaBasis"->"RGBetaFullQuarticProjection",
 "GeneralScalarNewBetaKeys"->newNames,
 "GeneralScalarAdditionalQuartics"->entry["total_additional_quartics"],
 "GeneralScalarExistingStructuralCount"->T3GeneralQuarticReusedCount,
 "GeneralScalarQuadraticMassMixing"->"IncludedCandidate",
 "QuadraticKind"->extraQuadraticKind,
 "QuadraticMassSymbol"->If[extraMassSymbol === None,Null,SymbolName[extraMassSymbol]],
 "QuadraticPrefactorConvention"->"V2 = mu2 * invariant + h.c.; no 1/2",
 "PhysicalMatcheteRGBetaMassBasisCertified"->False,
 "ReportBetaConvention"->"16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"|>];
If[stage === "UV",
 meta = Join[meta,<|"YF"->ToString[InputForm[build["YF"]]],
 "MajoranaFermion"->TrueQ[build["MajoranaFermion"]]|>]
];
report = T3RGBetaConventionalReportBetas[base];
If[!DirectoryQ[DirectoryName[outputPath]],
 CreateDirectory[DirectoryName[outputPath],CreateIntermediateDirectories->True]];
T3RGBetaWriteJSON[outputPath,<|
 "format"->"general-t3-quadratic-rgbeta-experimental-v1",
 "status"->"SuccessCandidateMassBeta",
 "metadata"->meta,
 "beta_symbols"->Keys[base],
 "report_betas"->T3RGBetaSerializeAssociation[report],
 "physical_mapping_certified"->False,
 "mass_eigenstate_threshold_matching_performed"->False|>];
Print["Candidate RGBeta ",stage," quadratic mass beta export SUCCESS: ",modelName];
