
ClearAll[
  SafeStage,
  RunStages,
  MatchingStages,
  RunT3Matching,
  RunSequentialT3Matching,
  ExportIntermediateEFTForRGE,
  RunSMBaselineMatching,
  BuildMatchedEFTDifference
];

(* ---------------------------------------------------------------------- *)

(* Matching pipeline                                                       *)

(* ---------------------------------------------------------------------- *)

(* Wrapper to make the code deal with errors.



   Important for sequential matching:

   Matchete can emit diagnostic/warning messages when a theory contains both

   Heavy and Light BSM fields.  Mathematica's Check[expr, $Failed] treats

   *any* message as a failure, even when expr itself returns a perfectly valid

   EFT.  That made the first partial-threshold Match look like a hard failure.



   We therefore distinguish:

     - an actual returned $Failed,

     - an abort,

     - ordinary messages/warnings.



   Messages remain visible in the Wolfram log, but do not by themselves turn

   a successful Matchete result into $Failed. *)

SafeStage[operation_] := CheckAbort[
  operation,
  $Aborted
];

(* Run ordered matching stages while retaining every intermediate result.

 We are running many functions in a row, this a helper function for function running*)

RunStages[input_, stages_List, prefix_Association : <||>] := Module[
  {current = input, results = <||>, stageName, function, key, failureStatus, value},
  Do[
    {stageName, function, key, failureStatus} = specification;
    Print["Running ", stageName, "..."];
    (* Specification looks like {  humanReadableName,  functionToRun,  resultKey,  errorStatus}

    Example is {"Match",  Match[#, EFTOrder -> eftOrder, LoopOrder -> loopOrder] &, "RawEFT",  "MatchFailed"}*)
    value = SafeStage[function[current]];
    results[key] = value; (* We keep intermediate representations, not just leaving the last one *)
    Print[
      "  ", stageName, " result head: ",
      Quiet @ Check[Head[value], "Unknown"]
    ];
    (* Detect genuine returned failures.  A warning message alone is not a

       failure; it is still present in stdout/stderr for inspection. *)
    If[MemberQ[{$Failed, $Aborted}, value],
      Print["ERROR: ", stageName, " failed or aborted."];
      Return[Join[<|"Status" -> failureStatus|>, prefix, results]]
    ];
    (* Output to next stage *)
    current = value,
    {specification, stages}
  ];
  Join[<|"Status" -> "Success"|>, prefix, results]
];

(* We get actual Matchete workflow&#x20;

1. First we match&#x20;

2. then we green simplify to get green basis, getting rid of redundancies coming from integration by parts and identities etc&#x20;

3. EOM simplify remove operator redundancies from EOM&#x20;

4. Evaluate loop functions&#x20;

5. replace effective couplings with our original couplings*)

MatchingStages[eftOrder_Integer, loopOrder_Integer] := {
  {
    "Match",
    Match[#, EFTOrder -> eftOrder, LoopOrder -> loopOrder] &,
    "RawEFT",
    "MatchFailed"
  },
  {"GreensSimplify", GreensSimplify, "GreenEFT", "GreensSimplifyFailed"},
  {"EOMSimplify", EOMSimplify, "EOMEFT", "EOMSimplifyFailed"},
  {
    "EvaluateLoopFunctions",
    EvaluateLoopFunctions,
    "LoopEFT",
    "LoopEvaluationFailed"
  },
  {
    "ReplaceEffectiveCouplings",
    ReplaceEffectiveCouplings,
    "MatchedEFT",
    "EffectiveCouplingReplacementFailed"
  }
};

(* Convenient Wrapper to get EFT order and loop order, just does the matching *)

RunT3Matching[LUV_, eftOrder_Integer : 5, loopOrder_Integer : 1] := Module[
  {metadata},
  metadata = <|"EFTOrder" -> eftOrder, "LoopOrder" -> loopOrder|>;
  Print["\nRunning Matchete matching..."];
  Print["EFT order: ", eftOrder, "; loop order: ", loopOrder];
  With[{result = RunStages[LUV, MatchingStages[eftOrder, loopOrder], metadata]},
    If[Lookup[result, "Status", ""] === "Success",
      Print["Matching pipeline completed successfully."]
    ];
    result
  ]
];

(* Common bounded native scalar-threshold operations. The argument is held
   so the front end and time/abort gates enclose the actual computation.
   Callers retain the basis-specific input and output acceptance checks. *)
ClearAll[T3NativeBounded,T3NativeScalarReduction];
SetAttributes[T3NativeBounded,HoldFirst];
T3NativeBounded[operation_,seconds_] := TimeConstrained[
  CheckAbort[UsingFrontEnd[operation],$Aborted],seconds,$TimedOut];
T3NativeScalarReduction[stage_String,expr_,seconds_] :=
  T3NativeBounded[Switch[stage,
    "GreensSimplify", GreensSimplify[expr],
    "EOMSimplify", EOMSimplify[expr],
    "EvaluateLoopFunctions", EvaluateLoopFunctions[expr],
    "ReplaceEffectiveCouplings", ReplaceEffectiveCouplings[expr],
    _, $Failed],seconds];

(* Shared audit-only canonical index keys. Never rename the matching input. *)
ClearAll[T3NativeAlphaIndexKey];
T3NativeAlphaIndexKey[term_, prefix_String] := Module[{indices, rules},
  indices = DeleteDuplicates @ Cases[
    HoldComplete[term], HoldPattern[Index[_, _]], Infinity];
  rules = Table[With[{original = indices[[i]], rep = indices[[i, 2]], slot = i},
    original -> Index[Symbol["Global`" <> prefix <> ToString[slot]], rep]],
    {i, Length[indices]}];
  ToString[term /. rules, InputForm]
];

(* Shared scalar-EFT term inventory. Names are supplied by the basis;
   this preserves the existing textual heavy-field audit convention. *)
ClearAll[T3NativeExpandedTerms,T3NativeContainsNamedFields];
T3NativeExpandedTerms[expr_] := Module[{expanded = Expand[expr]},
  If[expanded === 0, {}, If[Head[expanded] === Plus, List @@ expanded, {expanded}]]
];
T3NativeContainsNamedFields[expr_, names_List] := Module[{text = ToString[expr, InputForm]},
  AnyTrue[names, StringContainsQ[text, "Field[" <> # <> ","] &]
];

(* Polynomial degree in selected real or complex scalar fields, including
   repeated Field objects represented as Power. Audit only; no input rewrite. *)
ClearAll[T3NativeFieldDegree];
T3NativeFieldDegree[expr_, names_List] := Module[{degree},
  degree[x_] := Which[
    AtomQ[x], 0,
    Head[x] === Power && IntegerQ[x[[2]]] && x[[2]] > 0,
      x[[2]] degree[x[[1]]],
    Head[Head[x]] === Symbol && SymbolName[Head[x]] === "Field",
      If[Length[x] >= 2 && Head[x[[1]]] === Symbol && Head[x[[2]]] === Symbol &&
         SymbolName[x[[2]]] === "Scalar",
         Boole[MemberQ[names, SymbolName[x[[1]]]]], 0],
    True, Total[degree /@ (List @@ x)]
  ];
  degree[expr]
];
