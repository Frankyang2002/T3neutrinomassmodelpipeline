(* Live A(-4) dimension-five threshold match in Matchete.
   wolframscript -file scripts/RunT3A4NativeWeinbergMatch.wl OUTPUT.json
*)
If[!MemberQ[$Packages, "Matchete`"], Needs["Matchete`"]];
Matchete`$TerminalMonitorEnabled = False;
Off[FrontEndObject::notavail];

A4MatchScript = ExpandFileName[$InputFileName];
A4MatchRoot = DirectoryName[DirectoryName[A4MatchScript]];
A4MatchSources = {
  "Lagrangian/model/T3ModelCatalog.wl",
  "Lagrangian/model/LagrangianBuilder.wl",
  "Lagrangian/model/T3Fields.wl",
  "Lagrangian/model/SU2Invariants.wl",
  "Lagrangian/interactions/ScalarPotential.wl",
  "Lagrangian/interactions/T3Topology.wl",
  "Lagrangian/interactions/GeneralScalarOperators.wl",
  "Lagrangian/interactions/GeneralScalarVerifiedQuartics.wl"
};
Scan[Get[FileNameJoin[{A4MatchRoot, #}]] &, Take[A4MatchSources, 2]];

A4MatchText[x_] := ToString[x, InputForm];
A4MatchHash[path_] := IntegerString[FileHash[path, "SHA256"], 16, 64];
A4MatchFail[message_] := (Print["BLOCKED: ", message]; Throw[$Failed, "A4Match"]);
A4MatchTerms[e_] := With[{x = Expand[e]}, Which[
  x === 0, {}, Head[x] === Plus, List @@ x, True, {x}]];
A4MatchFields[term_] := Sort[Cases[term, Field[name_, __] :> name, Infinity]];
A4MatchChannel[e_, fields_List] := With[{wanted = Sort[fields]},
  Total[Select[A4MatchTerms[e], !FreeQ[#, GammaCC] && A4MatchFields[#] === wanted &]]];
A4MatchGreen[e_] := GreensSimplify[e, Verbose -> False];
A4MatchReduce[e_] := ReplaceEffectiveCouplings[EOMSimplify[A4MatchGreen[e], Verbose -> False]];
A4MatchRunStage[lag_, order_] := With[{result = CheckAbort[
    Match[lag, EFTOrder -> 5, LoopOrder -> order, Verbose -> None], $Failed]},
  If[result === $Failed || !FreeQ[result, Match], A4MatchFail["Matchete Match failed"]];
  result];
A4MatchEvaluate[e_] := Expand[EvaluateLoopFunctions[e]];
A4MatchResidue[e_] := Expand[e \[Epsilon]] /. \[Epsilon] -> 0;
A4MatchFinite[e_] := e /. Power[\[Epsilon], -1] -> 0;
A4MatchZeroQ[e_] := TrueQ[Simplify[A4MatchGreen[Expand[e]]] === 0];

(* These log arguments are ratios of positive mass or scale squares. *)
A4MatchScaleSquaredQ[x_] := MatchQ[x,
  \[Mu]bar2 | Power[Coupling[MF | MS1 | MS2, _, 0], 2]];
A4MatchLogRatios[e_] := e /. entry:Log[arg_] :> With[
  {num = Numerator[arg], den = Denominator[arg]},
  If[A4MatchScaleSquaredQ[num] && A4MatchScaleSquaredQ[den], Log[num] - Log[den], entry]];

A4MatchReference[indexed_, function_] := Module[{p, q, r, i, j, k, n, m},
  m = If[indexed, MF[r], MF[]];
  PlusHc[(2 hbar/Sqrt[3]) function[m]/m * lambdaT3[] *
    Bar[y1[p, r]] Bar[y2[q, r]] Bar[eps[SU2L][i, j]] Bar[eps[SU2L][k, n]] *
    H[i] H[k] NCM[Bar[CConj[l[j, p]]], l[n, q]]]
];

A4MatchReport[] := Catch[Module[
  {model, build, tree, llss, hard, indexedMass, scalarInput,
   soft, hardPole, softPole, finite, derivatives, checks,
   hardExpected, softExpected, leadingExpected, a, b, q2, dividedDifference},
  model = T3ModelFromClass["A", -4, 3];
  indexedMass = T3ExperimentalFlavorMassesQ[];
  If[SetT3HeavyFields[{"F"}] =!= True, A4MatchFail["F-only field setup"]];
  build = CheckAbort[BuildT3Lagrangian[model], $Failed];
  If[!AssociationQ[build] || build["Status"] =!= "Success" || !TrueQ[build["FullValidation"]],
    A4MatchFail["native UV action validation"]];
  Print["A(-4) stage 1: integrate all F flavours"];
  tree = A4MatchReduce[A4MatchRunStage[build["LUV"], 0]];
  llss = A4MatchChannel[tree, {l, l, NewScalar1, NewScalar2}];
  If[Length[A4MatchTerms[llss]] =!= 2 ||
     !AllTrue[{Proj[-1], Proj[1]}, !FreeQ[llss, #] &] ||
     A4MatchChannel[tree, {l, l, H, H}] =!= 0,
    A4MatchFail["fermion tree LLSS or tree LLHH inventory"]];
  hard = A4MatchEvaluate[A4MatchGreen[A4MatchChannel[
    A4MatchRunStage[build["LUV"], {1}], {l, l, H, H}]]];

  Print["A(-4) stage 2: integrate S1 and S2 together"];
  If[ReclassifyT3Fields[model, {"S1", "S2"}, {"S1", "S2"}] =!= True,
    A4MatchFail["joint scalar field setup"]];
  (* Keep the mass eigenvalue index diagonal after removing the F field. *)
  If[indexedMass,
    RemoveCoupling[MF];
    DefineCoupling[MF, Indices -> {NFlavor}, DiagonalCoupling -> True, SelfConjugate -> True]];
  (* Promote both scalar mass orders in the full tree-level action. *)
  scalarInput = tree /. HoldPattern[Coupling[m:(MS1 | MS2), {}, 1]] :> Coupling[m, {}, 0];
  If[scalarInput === tree || (scalarInput /.
      HoldPattern[Coupling[m:(MS1 | MS2), {}, 0]] :> Coupling[m, {}, 1]) =!= tree ||
     !FreeQ[scalarInput, NewFermion],
    A4MatchFail["reversible scalar mass promotion from the F tree"]];
  If[!TrueQ[CheckLagrangian[scalarInput]],
    A4MatchFail["scalar EFT action validation with the native F tree"]];
  soft = A4MatchEvaluate[A4MatchGreen[A4MatchChannel[
    A4MatchRunStage[scalarInput, {1}], {l, l, H, H}]]];
  If[!AllTrue[{hard, soft}, !FreeQ[#, Proj[-1]] && !FreeQ[#, Proj[1]] &&
      !FreeQ[#, \[Epsilon]] && FreeQ[#, LF] && FreeQ[#, NewFermion] &],
    A4MatchFail["native LLHH Laurent inventory"]];

  hardPole = A4MatchResidue[hard];
  softPole = A4MatchResidue[soft];
  finite = Expand[A4MatchFinite[hard + soft]];
  a = MS1[]^2;
  b = MS2[]^2;
  q2 = \[Mu]bar2;
  dividedDifference[m_] := (a Log[a/m^2] - b Log[b/m^2])/(a - b);
  hardExpected = A4MatchReference[indexedMass, (1/\[Epsilon] + 1 + Log[q2/#^2]) &];
  softExpected = A4MatchReference[indexedMass, (-1/\[Epsilon] - 1 -
    (a Log[q2/a] - b Log[q2/b])/(a - b)) &];
  leadingExpected = A4MatchReference[indexedMass, dividedDifference];
  derivatives = Expand[q2 D[finite, q2]];
  checks = <|
    "nonzero_opposite_poles" -> (hardPole =!= 0 && softPole =!= 0 &&
      A4MatchZeroQ[hardPole + softPole]),
    "hard_operator_agrees" -> A4MatchZeroQ[hard - hardExpected],
    "soft_operator_agrees" -> A4MatchZeroQ[soft - softExpected],
    "common_matching_scale_cancels" -> A4MatchZeroQ[derivatives],
    "leading_power_UV_operator_agrees" -> A4MatchZeroQ[A4MatchLogRatios[finite - leadingExpected]]
  |>;
  Print["A(-4) exact operator checks: ", Count[Values[checks], True], "/", Length[checks]];
  <|"format" -> "t3-a4-native-weinberg-match-v1", "model" -> "A_-4",
    "matchete_version" -> $MatcheteVersion, "wolfram_version" -> $Version,
    "dimension" -> 5, "loop_order" -> 1,
    "threshold_groups" -> {{"F"}, {"S1", "S2"}},
    "fermion_flavours" -> 3, "indexed_diagonal_fermion_masses" -> indexedMass,
    "scalar_input" -> "Full validated F tree with both scalar mass EFT orders promoted",
    "checks" -> checks, "passed" -> AllTrue[Values[checks], TrueQ],
    "tree_LLSS_inputform" -> A4MatchText[llss],
    "fermion_hard_LLHH_inputform" -> A4MatchText[hard],
    "scalar_soft_LLHH_inputform" -> A4MatchText[soft],
    "combined_finite_LLHH_inputform" -> A4MatchText[finite],
    "source_hashes" -> AssociationMap[A4MatchHash[FileNameJoin[{A4MatchRoot, #}]] &, A4MatchSources],
    "script_sha256" -> A4MatchHash[A4MatchScript]|>
], "A4Match"];

A4MatchMain[args_List] := Module[{out, tmp, report},
  If[Length[args] =!= 1, Print["Usage: OUTPUT.json"]; Return[2]];
  out = ExpandFileName[First[args]];
  tmp = out <> ".partial";
  If[FileExistsQ[out] || FileExistsQ[tmp], Print["Output exists: ", out]; Return[2]];
  report = A4MatchReport[];
  If[!AssociationQ[report], Return[3]];
  If[!DirectoryQ[DirectoryName[out]],
    CreateDirectory[DirectoryName[out], CreateIntermediateDirectories -> True]];
  If[Check[Export[tmp, report, "RawJSON"], $Failed] === $Failed ||
     Check[Import[tmp, "RawJSON"], $Failed] =!= report ||
     Check[RenameFile[tmp, out], $Failed] === $Failed, Return[4]];
  Print["Report: ", out];
  If[TrueQ[report["passed"]], 0, 5]
];

If[Length[$ScriptCommandLine] > 0, Exit[A4MatchMain[Rest[$ScriptCommandLine]]]];
