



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







