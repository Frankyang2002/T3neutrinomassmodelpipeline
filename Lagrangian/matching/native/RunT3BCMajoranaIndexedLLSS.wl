(* Export F-only LLSS in the archived interaction basis, with MF carrying a
   diagonal NFlavor index. The legacy B/C entry point accepts all 16 models.
   Run each model in a separate Wolfram kernel. Scalar bilinears are zero. *)
ClearAll["Global`*"];
auditArgs = Rest[$ScriptCommandLine];
auditCatalogue = <|"A" -> {-4, -2, 0}, "B" -> {-3, -1, 1}, "C" -> {-3, -1, 1},
  "D" -> {-2, 0, 2}, "E" -> {-4, -2, 0, 2}|>;
If[!MemberQ[{2, 3}, Length[auditArgs]] ||
   (Length[auditArgs] === 3 && Last[auditArgs] =!= "general-yukawas"),
  Print["Usage: wolframscript -file Lagrangian/matching/native/RunT3BCMajoranaIndexedLLSS.wl MODEL OUT_DIR [general-yukawas]"];
  Exit[2]
];
{auditModel, auditOutDir} = Take[auditArgs, 2];
auditGeneral = Length[auditArgs] === 3;
auditParts = StringCases[auditModel,
  RegularExpression["^([A-E])_([+-][0-9]+)$"] :> {"$1", "$2"}];
If[Length[auditParts] =!= 1,
  Print["Invalid T3 model: ", auditModel]; Exit[2]];
auditClass = auditParts[[1, 1]];
auditAlpha = ToExpression[auditParts[[1, 2]]];
If[!MemberQ[auditCatalogue[auditClass], auditAlpha],
  Print["Model outside the 16-model catalogue: ", auditModel]; Exit[2]];
If[auditGeneral && !(MemberQ[{"A", "D", "E"}, auditClass] && MemberQ[{-2, 0}, auditAlpha]),
  Print["This model has no additional neutral-scalar Yukawa"]; Exit[2]];
auditExtra = If[auditGeneral, If[auditAlpha === -2, "y2Conj", "y1Conj"], Null];
auditYukawas = If[auditGeneral, {"y1", "y2", auditExtra}, {"y1", "y2"}];
auditOutDir = ExpandFileName[auditOutDir];
auditRoot = DirectoryName[ExpandFileName[$InputFileName], 4];
auditReport = FileNameJoin[{auditOutDir, "indexed_llss.json"}];
If[FileExistsQ[auditReport],
  Print["Output already exists: ", auditReport]; Exit[2]];
If[!DirectoryQ[auditOutDir],
  CreateDirectory[auditOutDir, CreateIntermediateDirectories -> True]];
auditFail[reason_String] := (
  Print[auditModel, ": ", reason];
  Export[auditReport, <|"model" -> auditModel, "status" -> "Failed",
    "reason" -> reason|>, "RawJSON"];
  Exit[5]
);
SetEnvironment[{
  "T3_EXPERIMENTAL_GENERAL_FERMIONS" -> If[auditGeneral, "1", "0"],
  "T3_EXPERIMENTAL_GENERAL_QUADRATICS" -> "0",
  "T3_EXPERIMENTAL_GENERAL_QUARTICS" -> "0",
  "T3_EXPERIMENTAL_FLAVOR_MASSES" -> "1"
}];
If[CheckAbort[Check[UsingFrontEnd[Needs["Matchete`"]]; True, $Failed], $Aborted] =!= True,
  auditFail["Matchete could not be loaded"]];
Get[FileNameJoin[{auditRoot, "Lagrangian", "model", "T3ModelCatalog.wl"}]];
Get[FileNameJoin[{auditRoot, "Lagrangian", "model", "LagrangianBuilder.wl"}]];
Get[FileNameJoin[{auditRoot, "Lagrangian", "matching", "RunMatching.wl"}]];
If[SetT3HeavyFields[{"F"}] =!= True, auditFail["F threshold selection failed"]];
auditSpec = T3ModelFromClass[auditClass, auditAlpha, 3];
If[!AssociationQ[auditSpec], auditFail["Could not build the catalogue model"]];
auditMajorana = TrueQ[auditSpec["Fermion", "Y"] == 0] && OddQ[auditSpec["Fermion", "SU2"]];
If[auditMajorana =!= MemberQ[{"B_-1", "C_-1"}, auditModel],
  auditFail["Unexpected heavy fermion type"]];
auditUV = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[auditSpec]], $Aborted];
If[!AssociationQ[auditUV] || auditUV["Status"] =!= "Success" ||
   !TrueQ[auditUV["FullValidation"]],
  auditFail["Matchete did not accept the indexed-mass UV action"]];
If[auditUV["AdditionalYukawasIncluded"] =!= Boole[auditGeneral],
  auditFail["Unexpected extra-Yukawa inventory in the UV action"]];
auditMassIndices[term_] := Cases[term,
   HoldPattern[Coupling[MF, ix_List, ___]] :> ix, {0, Infinity}];
auditMasses = DeleteDuplicates[auditMassIndices[auditUV["LFree"]]];
If[auditMasses === {} || !AllTrue[auditMasses, MatchQ[#, {Index[_, NFlavor]}] &],
  auditFail["UV fermion mass did not carry one NFlavor index"]];
auditMatch = CheckAbort[UsingFrontEnd[RunSequentialT3Matching[
  auditUV["LUV"], auditSpec, {{"F"}}, 5, 1, auditOutDir, auditModel]], $Aborted];
If[!AssociationQ[auditMatch] || Lookup[auditMatch, "Status", None] =!= "Success" ||
   Length[Lookup[auditMatch, "Stages", {}]] =!= 1,
  auditFail["F-only tree/one-loop matching failed"]];
auditStage = First[auditMatch["Stages"]];
If[auditStage["IntegratedFields"] =!= {"F"} || auditStage["ActiveHeavyFields"] =!= {"S1", "S2"},
  auditFail["Unexpected active fields after F matching"]];
auditTerms[x_] := With[{e = Expand[x]}, If[Head[e] === Plus, List @@ e, {e}]];
auditLLSS[expr_] := Select[auditTerms[expr], Function[term,
  !FreeQ[term, GammaCC] &&
  Length[Cases[term, HoldPattern[Field[l, Fermion, ___]], Infinity]] == 2 &&
  Length[Cases[term, HoldPattern[Field[NewScalar1 | NewScalar2, Scalar, ___]], Infinity]] == 2
]];
auditTree = auditLLSS[auditStage["TreeLagrangian"]];
auditLoop = auditLLSS[auditStage["OneLoopCorrection"]];
auditYukawaNames[term_] := Select[
  Cases[term, HoldPattern[Coupling[name_Symbol, ___]] :> SymbolName[name], Infinity],
  MemberQ[auditYukawas, #] &];
auditFour = Select[auditLoop, Function[term,
  Length[auditYukawaNames[term]] == 4
]];
If[auditTree === {} || auditFour === {},
  auditFail["Missing tree or four-Yukawa LLSS operators"]];
If[auditGeneral && (!MemberQ[Flatten[auditYukawaNames /@ auditTree], auditExtra] ||
    !MemberQ[Flatten[auditYukawaNames /@ auditFour], auditExtra]),
  auditFail["Missing conjugate Yukawa in the tree or four-Yukawa operators"]];
auditCGs = DeleteDuplicates@Cases[Join[auditTree, auditLoop],
  CG[name_, ___] :> Replace[name, Bar[x_] :> x], Infinity];
auditRegistry = Table[With[{
    reps = Matchete`PackageScope`$CGproperties[name, Indices],
    data = Matchete`CGManipulations`PackagePrivate`$CGtensors[name]},
  <|"Name" -> ToString[name, InputForm], "RepsInputForm" -> ToString[reps, InputForm],
    "TensorInputForm" -> ToString[data, InputForm]|>], {name, auditCGs}];
auditMassCount[term_] := Length[DeleteDuplicates[Cases[auditMassIndices[term], {Index[_, NFlavor]}]]];
auditUnindexed = Count[auditFour, term_ /; MemberQ[auditMassIndices[term], {}]];
auditCounts = Counts[auditMassCount /@ auditFour];
auditText[terms_List] := ToString[#, InputForm] & /@ terms;
auditOK = auditUnindexed === 0 && Lookup[auditCounts, 2, 0] > 0;
Export[auditReport, <|
  "status" -> If[auditOK, "TwoDistinctNativeMassLabelsExported", "TwoMassSourceIncomplete"],
  "model" -> auditModel, "scalar_mixed_bilinear" -> 0,
  "conjugate_yukawa" -> auditExtra,
  "majorana_fermion" -> auditMajorana,
  "integrated_fields" -> {"F"}, "active_heavy_fields" -> {"S1", "S2"},
  "tree_llss_count" -> Length[auditTree], "one_loop_llss_count" -> Length[auditLoop],
  "four_yukawa_count" -> Length[auditFour],
  "four_yukawa_cases_with_unindexed_mass" -> auditUnindexed,
  "four_yukawa_term_counts_by_distinct_MF_indices" -> KeyMap[ToString, auditCounts],
  "CGRegistry" -> auditRegistry, "tree_llss_inputform" -> auditText[auditTree],
  "one_loop_llss_inputform" -> auditText[auditLoop]|>, "RawJSON"];
Print[auditModel, ": ", Length[auditFour], " four-Yukawa terms, ",
  Lookup[auditCounts, 2, 0], " with two distinct MF indices"];
Print["Report: ", auditReport];
Exit[If[auditOK, 0, 6]];
