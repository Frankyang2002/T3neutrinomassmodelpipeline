(* Export validated A(-4) UV spin chains and a live F-only dimension-five
   tree match. Matchete GammaCC stays abstract in the exported action.
   wolframscript -file scripts/RunT3A4NativeLorentzTree.wl OUTPUT.json
*)
If[!MemberQ[$Packages, "Matchete`"], Needs["Matchete`"]];
Matchete`$TerminalMonitorEnabled = False;
Off[FrontEndObject::notavail];

A4TreeScript = ExpandFileName[$InputFileName];
A4TreeRoot = DirectoryName[DirectoryName[A4TreeScript]];
A4TreeSources = {
  "Lagrangian/model/T3ModelCatalog.wl",
  "Lagrangian/model/LagrangianBuilder.wl",
  "Lagrangian/model/T3Fields.wl",
  "Lagrangian/model/SU2Invariants.wl",
  "Lagrangian/interactions/ScalarPotential.wl",
  "Lagrangian/interactions/T3Topology.wl",
  "Lagrangian/interactions/GeneralScalarOperators.wl",
  "Lagrangian/interactions/GeneralScalarVerifiedQuartics.wl"
};
Scan[Get[FileNameJoin[{A4TreeRoot, #}]] &, Take[A4TreeSources, 2]];
A4TreeText[x_] := ToString[x, InputForm];
A4TreeHash[path_] := IntegerString[FileHash[path, "SHA256"], 16, 64];
A4TreeTerms[expr_] := With[{x = Expand[expr]}, If[Head[x] === Plus, List @@ x, {x}]];
A4TreePair[terms_, projector_] := Select[terms, !FreeQ[#, Proj[projector]] &];
A4TreeStrip[expr_] := FullSimplify[expr /. {
  HoldPattern[Bar[Coupling[___]]] -> 1, HoldPattern[Coupling[___]] -> 1,
  HoldPattern[Bar[Field[___]]] -> 1, HoldPattern[Field[___]] -> 1,
  HoldPattern[Bar[CG[___]]] -> 1, HoldPattern[CG[___]] -> 1,
  HoldPattern[NCM[___]] -> 1}];
A4TreeRow[terms_] := <|"terms_inputform" -> (A4TreeText /@ terms),
  "prefactors" -> (A4TreeStrip /@ terms)|>;
A4TreeFail[message_] := (Print["BLOCKED: ", message]; Throw[$Failed, "A4Tree"]);

A4TreeReport[] := Catch[Module[
  {uv, vertices, mass, raw, tree, llss, channels, hashes},
  If[SetT3HeavyFields[{"F"}] =!= True, A4TreeFail["F-only threshold setup"]];
  uv = CheckAbort[BuildT3Lagrangian[T3ModelFromClass["A", -4, 3]], $Failed];
  If[!AssociationQ[uv] || uv["Status"] =!= "Success" || !TrueQ[uv["FullValidation"]],
    A4TreeFail["native A(-4) UV action validation"]];
  vertices = Table[With[{symbol = name}, Select[A4TreeTerms[uv["LInt"]],
    !FreeQ[#, HoldPattern[Coupling[symbol, __]]] &]], {name, {y1, y2}}];
  mass = Select[A4TreeTerms[FreeLag[NewFermion]], !FreeQ[#, MF] &];
  If[Length[mass] =!= 1 || A4TreeStrip[First[mass]] =!= -1,
    A4TreeFail["native Dirac mass prefactor"]];
  Print["Matching A(-4) with only F heavy at dimension five and tree order"];
  raw = CheckAbort[Match[uv["LUV"], EFTOrder -> 5, LoopOrder -> 0, Verbose -> None], $Failed];
  If[raw === $Failed, A4TreeFail["native tree Match"]];
  tree = CheckAbort[ReplaceEffectiveCouplings[EOMSimplify[GreensSimplify[raw]]], $Failed];
  If[tree === $Failed || !FreeQ[tree, HoldPattern[Field[NewFermion, __]]],
    A4TreeFail["tree reduction or heavy-field removal"]];
  llss = Select[A4TreeTerms[tree], !FreeQ[#, GammaCC] &&
    !FreeQ[#, NewScalar1] && !FreeQ[#, NewScalar2] &];
  channels = AssociationThread[{"y1", "y2", "LLSS"} -> Append[vertices, llss]];
  If[!AllTrue[Values[channels], Function[terms,
    Length[terms] === 2 && Length[A4TreePair[terms, -1]] === 1 &&
    Length[A4TreePair[terms, 1]] === 1 && (A4TreeStrip /@ terms) === {1, 1}]],
    Print[InputForm[channels]];
    A4TreeFail["unexpected native chiral terms or prefactors"]];
  If[!AllTrue[llss, !FreeQ[#, T3MixCG] && !FreeQ[#, MF] &&
    !FreeQ[#, HoldPattern[Coupling[y1, __]]] &&
    !FreeQ[#, HoldPattern[Coupling[y2, __]]] &],
    A4TreeFail["unexpected native LLSS couplings or weak tensor"]];
  hashes = AssociationMap[A4TreeHash[FileNameJoin[{A4TreeRoot, #}]] &, A4TreeSources];
  <|"format" -> "t3-a4-native-lorentz-tree-v1", "model" -> "A_-4",
    "matchete_version" -> $MatcheteVersion, "wolfram_version" -> $Version,
    "only_integrated_multiplet" -> "F", "active_heavy_sector_scalars" -> {"S1", "S2"},
    "tree_eft_dimension" -> 5, "uv_validated" -> True,
    "channels" -> Map[Function[terms, <|"PL" -> A4TreeRow[A4TreePair[terms, -1]],
      "PR" -> A4TreeRow[A4TreePair[terms, 1]]|>], channels],
    "mass" -> A4TreeRow[mass],
    "native_cc_square_inputform" -> A4TreeText[DiracProduct[GammaCC, GammaCC]],
    "native_cc_transpose_inputform" -> A4TreeText[Transp[GammaCC]],
    "source_hashes" -> hashes, "script_sha256" -> A4TreeHash[A4TreeScript]|>
], "A4Tree"];

A4TreeRun[args_List] := Module[{out, report, tmp},
  If[Length[args] =!= 1, Print["Usage: OUTPUT.json"]; Return[2]];
  out = ExpandFileName[First[args]];
  tmp = out <> ".partial";
  If[FileExistsQ[out] || FileExistsQ[tmp], Print["Output exists: ", out]; Return[2]];
  report = A4TreeReport[];
  If[!AssociationQ[report], Return[3]];
  If[!DirectoryQ[DirectoryName[out]],
    CreateDirectory[DirectoryName[out], CreateIntermediateDirectories -> True]];
  If[Check[Export[tmp, report, "RawJSON"], $Failed] === $Failed ||
     Check[Import[tmp, "RawJSON"], $Failed] =!= report ||
     Check[RenameFile[tmp, out], $Failed] === $Failed, Return[4]];
  Print["A(-4) native F-only tree: two LLSS chiral terms, prefactors +1/+1"];
  Print["Report: ", out];
  0
];

If[Length[$ScriptCommandLine] > 0, Exit[A4TreeRun[Rest[$ScriptCommandLine]]]];
