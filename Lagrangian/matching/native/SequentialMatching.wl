(* ---------------------------------------------------------------------- *)

(* Fixed-order sequential matching helpers                                 *)

(* ---------------------------------------------------------------------- *)



(* A private bookkeeping symbol used only to propagate an already-generated

   one-loop correction through the tree-level matching at the next threshold.

   We always extract only the coefficient linear in this symbol. *)

ClearAll[T3SequentialLoopBookkeeper];



EnsureSequentialLoopBookkeeper[] := Module[{result},

  result = Quiet @ Check[

    DefineCoupling[

      T3SequentialLoopBookkeeper,

      SelfConjugate -> True

    ],

    $Failed

  ];



  Print[

    "  Sequential loop bookkeeper registration: ",

    If[result === $Failed, "FAILED", "OK"]

  ];



  If[result === $Failed, $Failed, True]

];



PrepareSequentialMatchInput[lag_] := Module[{green, eom},

  Print["  Canonicalising EFT before the next threshold..."];



  green = SafeStage[GreensSimplify[lag]];

  If[MemberQ[{$Failed, $Aborted}, green], Return[$Failed]];



  eom = SafeStage[EOMSimplify[green]];

  If[MemberQ[{$Failed, $Aborted}, eom], Return[$Failed]];



  eom

];



CompactExplicitEFT[result_Association] := Module[{eom, explicit},

  eom = Lookup[result, "EOMEFT", $Failed];

  If[eom === $Failed, Return[$Failed]];



  (* Replace the effective couplings so loop-order bookkeeping remains

     explicit, but deliberately do NOT evaluate loop functions here. *)

  explicit = SafeStage[ReplaceEffectiveCouplings[eom]];

  explicit

];



CanonicalTransitionEFT[result_Association] := Module[{eom},

  eom = Lookup[result, "EOMEFT", $Failed];

  If[eom === $Failed, Return[$Failed]];



  (* IMPORTANT:

     This is the representation carried to a later threshold.

     Do not call ReplaceEffectiveCouplings here.  EOMSimplify has already

     performed the field redefinitions needed to keep the kinetic terms

     canonical.  Expanding the effective couplings can re-expose the

     wave-function / renormalizable threshold shifts and make the next

     Match reject the Lagrangian as non-canonical. *)

  eom

];





LinearBookkeepingCoefficient[expr_, n_Integer] := Module[{expanded},

  expanded = Quiet @ Check[Expand[expr], expr];

  Coefficient[expanded, T3SequentialLoopBookkeeper[], n]

];



(* ---------------------------------------------------------------------- *)

(* Sequential threshold matching                                           *)

(* ---------------------------------------------------------------------- *)





(* ---------------------------------------------------------------------- *)

(* Fresh-kernel threshold transition                                      *)

(* ---------------------------------------------------------------------- *)





PrintFreshKernelSummary[stdout_String, stderr_String] := Module[

  {lines, important, compact},



  lines = Select[

    StringSplit[stdout <> "\n" <> stderr, {"\r\n", "\n", "\r"}],

    StringLength[StringTrim[#]] > 0 &

  ];



  important = Select[

    lines,

    Function[line,

      Or[

        StringStartsQ[StringTrim[line], "[fresh kernel]"],

        StringStartsQ[StringTrim[line], "ERROR:"],

        StringStartsQ[StringTrim[line], "WARNING:"],

        StringStartsQ[StringTrim[line], "Running Matchete matching"],

        StringStartsQ[StringTrim[line], "EFT order:"],

        StringStartsQ[StringTrim[line], "Running Match"],

        StringContainsQ[line, "Match result head:"],

        StringContainsQ[line, "Matching pipeline completed successfully"],

        StringContainsQ[line, "CheckLagrangian::"],

        StringContainsQ[line, "FindDummyIndices::"],

        StringContainsQ[line, "UndefinedObject"],

        StringTrim[line] === "$Aborted"

      ]

    ]

  ];



  compact = DeleteDuplicates @ Map[

    Function[line,

      Which[

        StringContainsQ[line, "CheckLagrangian::Hermiticity"],

          "  [fresh kernel] Matchete error: CheckLagrangian::Hermiticity",

        StringContainsQ[line, "CheckLagrangian::CanonicallyNormalized"],

          "  [fresh kernel] Matchete error: CheckLagrangian::CanonicallyNormalized",

        StringContainsQ[line, "FindDummyIndices::trippleindex"],

          "  [fresh kernel] Matchete error: FindDummyIndices::trippleindex",

        StringLength[line] > 220,

          StringTake[line, 220] <> " ... [full message in stdout.log]",

        True,

          line

      ]

    ],

    important

  ];



  Scan[Print, compact];



  If[Length[compact] < Length[lines],

    Print[

      "  [fresh kernel] Suppressed ",

      Length[lines] - Length[compact],

      " verbose line(s); full child output is saved to stdout.log."

    ]

  ];

];



RunFreshThresholdStage[

  currentTree_,

  currentLoop_,

  transitionTree_,

  transitionFull_,

  model_Association,

  group_List,

  active_List,

  level_Integer,

  eftOrder_Integer,

  loopOrder_Integer,

  outputDirectory_String,

  contractedWilsonMode_: False

] := Module[

  {

    stageScript, transitionDir, treePath, loopPath,

    transitionTreePath, transitionFullPath, cgPath,

    resultPath, logPath, command, process, result, dS1, dS2, dF, alpha,

    cgNames, cgRegistry, normalizeCGName

  },



  stageScript = FileNameJoin @ {

    $T3MatchingSourceDirectory,

    "RunThresholdStage.wl"

  };



  transitionDir = FileNameJoin @ {

    outputDirectory,

    "debug",

    "fresh_kernel_stage_" <> ToString[level]

  };

  Quiet @ CreateDirectory[

    transitionDir,

    CreateIntermediateDirectories -> True

  ];



  treePath = FileNameJoin[{transitionDir, "input_tree.wxf"}];

  loopPath = FileNameJoin[{transitionDir, "input_loop.wxf"}];

  transitionTreePath =

    FileNameJoin[{transitionDir, "input_transition_tree.wxf"}];

  transitionFullPath =

    FileNameJoin[{transitionDir, "input_transition_full.wxf"}];

  cgPath = FileNameJoin[{transitionDir, "input_cg_registry.wxf"}];

  resultPath = FileNameJoin[{transitionDir, "result.wxf"}];

  logPath = FileNameJoin[{transitionDir, "stdout.log"}];



  (* The explicit tree/loop split is retained for reporting and diagnostics.

     The separate transition pair is what the next Match actually consumes:

       transitionTree = canonical EOM EFT at O(hbar^0)

       transitionFull = canonical EOM EFT through O(hbar)

     Crucially, effective couplings remain unexpanded in these transition

     expressions. *)

  Export[treePath, currentTree, "WXF"];

  Export[loopPath, currentLoop, "WXF"];

  Export[transitionTreePath, transitionTree, "WXF"];

  Export[transitionFullPath, transitionFull, "WXF"];



  Print[

    "  Exporting canonical transition EFTs without expanding effective ",

    "couplings."

  ];



  normalizeCGName[name_] := Replace[name, Bar[x_] :> x];



  cgNames = DeleteDuplicates @ Cases[

    HoldComplete[

      currentTree,

      currentLoop,

      transitionTree,

      transitionFull

    ],

    CG[name_, ___] :> normalizeCGName[name],

    Infinity

  ];



  cgRegistry = DeleteCases[

    Map[

      Function[name,

        Module[{reps, tensor},

          reps = Quiet @ Check[

            Matchete`PackageScope`$CGproperties[name, Indices],

            $Failed

          ];

          tensor = Quiet @ Check[

            Matchete`CGManipulations`PackagePrivate`$CGtensors[name],

            $Failed

          ];

          If[

            reps === $Failed || tensor === $Failed ||

              MissingQ[reps] || MissingQ[tensor],

            Nothing,

            <|"Name" -> name, "Reps" -> reps, "Tensor" -> tensor|>

          ]

        ]

      ],

      cgNames

    ],

    Nothing

  ];



  Export[cgPath, cgRegistry, "WXF"];



  Print[

    "  Exported fresh-kernel CG registry: ",

    Length[cgRegistry],

    " definition(s)."

  ];



  dS1 = model["Scalar1", "SU2"];

  dS2 = model["Scalar2", "SU2"];

  dF = model["Fermion", "SU2"];

  alpha = model["Alpha"];



  Print[

    "\n  Launching fresh Wolfram kernel for threshold stage ",

    level,

    " (", StringRiffle[group, ", "], ")..."

  ];



  command = {

    "wolframscript",

    "-file",

    stageScript,

    resultPath,

    ToString[eftOrder],

    ToString[loopOrder],

    ToString[dS1],

    ToString[dS2],

    ToString[dF],

    If[alpha < 0, "m" <> ToString[Abs[alpha]], "p" <> ToString[alpha]],

    StringRiffle[active, ","],

    StringRiffle[group, ","],

    treePath,

    loopPath,

    transitionTreePath,

    transitionFullPath,

    cgPath

  };



  If[TrueQ[contractedWilsonMode],
    command = Join[command, {"", "results", "contracted_wilsons"}]
  ];

  Print[

    "  Fresh-kernel CLI payload count (after -file script): ",

    Length[command] - 3

  ];



  process = RunProcess[command];



  Export[

    logPath,

    Lookup[process, "StandardOutput", ""] <>

      Lookup[process, "StandardError", ""],

    "Text"

  ];



  PrintFreshKernelSummary[

    Lookup[process, "StandardOutput", ""],

    Lookup[process, "StandardError", ""]

  ];



  If[

    Lookup[process, "ExitCode", 1] =!= 0 ||

      !FileExistsQ[resultPath],

    Print[

      "ERROR: fresh-kernel threshold stage ", level,

      " failed. See ", logPath

    ];

    Return[$Failed]

  ];



  result = Quiet @ Check[Import[resultPath, "WXF"], $Failed];



  If[

    !AssociationQ[result] ||

      Lookup[result, "Status", ""] =!= "Success",

    Print[

      "ERROR: fresh-kernel threshold stage ", level,

      " returned an invalid result. See ", logPath

    ];

    Return[$Failed]

  ];



  result

];



RunSequentialT3Matching[

  LUV_,

  model_Association,

  thresholdPlan_List,

  eftOrder_Integer : 5,

  loopOrder_Integer : 1,

  outputDirectory_String : "",

  modelLabel_String : "T3"

] := Module[

  {

    stageResults = {},

    active = {"F", "S1", "S2"},

    currentTree = LUV,

    currentLoop = 0,

    currentTransitionTree = LUV,

    currentTransitionFull = LUV,

    group,

    level,

    treeInput,

    treeResult,

    oneLoopResult,

    treeExplicit,

    fullFromTreeExplicit,

    localLoopCorrection,

    inheritedLoopCorrection,

    probeInput,

    probeCanonical,

    probeTreeResult,

    probeExplicit,

    probeTreeCheck,

    nextTree,

    nextLoop,

    nextFullCompact,

    nextFullReport,

    nextTransitionTree,

    nextTransitionFull,

    diagnosticPath,

    freshStage

  },



  If[thresholdPlan === {},

    Return[<|"Status" -> "EmptyThresholdPlan", "Stages" -> {}|>]

  ];



  Do[

    group = thresholdPlan[[level]];



    Print[

      "\n=== Threshold stage ", level, ": integrating ",

      StringRiffle[group, ", "], " ==="

    ];



    (* Stage 1 is matched in the UV kernel that built the model.  Every later

       threshold is deliberately delegated to a brand-new Wolfram kernel.

       This prevents Matchete's global field registry from carrying the

       previous stage's Light/Heavy assignment into the next EFT. *)

    If[level > 1,

      freshStage = RunFreshThresholdStage[

        currentTree,

        currentLoop,

        currentTransitionTree,

        currentTransitionFull,

        model,

        group,

        active,

        level,

        eftOrder,

        loopOrder,

        outputDirectory

      ];



      If[freshStage === $Failed,

        Return[<|

          "Status" -> "FreshKernelThresholdFailed",

          "FailedLevel" -> level,

          "Stages" -> stageResults

        |>]

      ];



      active = Complement[active, group];



      AppendTo[

        stageResults,

        <|

          "Level" -> level,

          "IntegratedFields" -> group,

          "ActiveHeavyFields" -> active,

          "TreeLagrangian" -> freshStage["TreeLagrangian"],

          "OneLoopCorrection" -> freshStage["OneLoopCorrection"],

          "CompactLagrangian" -> freshStage["CompactLagrangian"],

          "Lagrangian" -> freshStage["Lagrangian"]

        |>

      ];



      currentTree = freshStage["TreeLagrangian"];

      currentLoop = freshStage["OneLoopCorrection"];

      currentTransitionTree = freshStage["TransitionTreeLagrangian"];

      currentTransitionFull = freshStage["TransitionFullLagrangian"];



      Continue[];

    ];



    (* -------------------------------------------------------------- *)

    (* Prepare the incoming EFT while the PREVIOUS stage registry is   *)

    (* still active.  At this point the fields that survive the last   *)

    (* threshold are still flagged Light, so EOMSimplify is allowed to *)

    (* perform the field redefinitions needed for canonical form.      *)

    (* -------------------------------------------------------------- *)



    treeInput = If[

      level === 1,

      currentTree,

      PrepareSequentialMatchInput[currentTree]

    ];



    If[treeInput === $Failed,

      Return[<|

        "Status" -> "TreeInputCanonicalisationFailed",

        "FailedLevel" -> level,

        "Stages" -> stageResults

      |>]

    ];



    (* Prepare the full EFT through one loop BEFORE changing the surviving

       fields from Light to Heavy.



       Matchete already carries loop order with its native symbol hbar

       (hbar = 1/(16 Pi^2)).  Using the actual one-loop EFT here is preferable

       to introducing an artificial epsilon: currentTree + currentLoop is a

       canonical EFT through O(hbar).  After the tree-level match at the next

       threshold we explicitly project the result back to O(hbar), removing

       all hbar^2 and higher terms generated by nonlinear tree matching. *)

    probeCanonical = $Failed;



    If[level > 1 && currentLoop =!= 0,

      Print[

        "  Preparing full inherited EFT through O(hbar) while surviving ",

        "fields are still Light..."

      ];



      probeInput = Expand[currentTree + currentLoop];



      If[FreeQ[probeInput, hbar],

        Print[

          "ERROR: inherited one-loop EFT contains no explicit Matchete hbar. ",

          "Cannot perform fixed-order sequential projection safely."

        ];

        Return[<|

          "Status" -> "MissingHbarBookkeeping",

          "FailedLevel" -> level,

          "Stages" -> stageResults

        |>]

      ];



      probeCanonical = PrepareSequentialMatchInput[probeInput];



      If[probeCanonical === $Failed,

        Return[<|

          "Status" -> "LoopProbeCanonicalisationFailed",

          "FailedLevel" -> level,

          "Stages" -> stageResults

        |>]

      ]

    ];



    If[level > 1,

      Print[

        "  Re-registering active T3 fields: ",

        active,

        "; heavy at this stage: ",

        group

      ];



      If[ReclassifyT3Fields[model, group, active] === $Failed,

        Return[<|

          "Status" -> "FieldReclassificationFailed",

          "FailedLevel" -> level,

          "Stages" -> stageResults

        |>]

      ];



      Print[

        "  Preserved integrated mass parameters as real couplings: ",

        Complement[{"F", "S1", "S2"}, active]

      ];



    ];



    (* -------------------------------------------------------------- *)

    (* 1. Tree-level image of the tree-level EFT                      *)

    (* -------------------------------------------------------------- *)



    Print["\n  [A] Tree matching of the tree-level EFT"];

    treeResult = RunT3Matching[treeInput, eftOrder, 0];



    If[

      !AssociationQ[treeResult] ||

        Lookup[treeResult, "Status", ""] =!= "Success",

      Return[<|

        "Status" -> "TreeMatchingFailed",

        "FailedLevel" -> level,

        "StageResult" -> treeResult,

        "Stages" -> stageResults

      |>]

    ];



    treeExplicit = CompactExplicitEFT[treeResult];

    nextTransitionTree = CanonicalTransitionEFT[treeResult];



    If[

      treeExplicit === $Failed || nextTransitionTree === $Failed,

      Return[<|

        "Status" -> "TreeExplicitEFTFailed",

        "FailedLevel" -> level,

        "Stages" -> stageResults

      |>]

    ];



    (* -------------------------------------------------------------- *)

    (* 2. One-loop matching acts ONLY on the tree-level EFT           *)

    (* -------------------------------------------------------------- *)



    If[loopOrder >= 1,

      Print["\n  [B] One-loop matching of the tree-level EFT"];

      oneLoopResult = RunT3Matching[treeInput, eftOrder, 1];



      If[

        !AssociationQ[oneLoopResult] ||

          Lookup[oneLoopResult, "Status", ""] =!= "Success",

        Return[<|

          "Status" -> "OneLoopMatchingFailed",

          "FailedLevel" -> level,

          "StageResult" -> oneLoopResult,

          "Stages" -> stageResults

        |>]

      ];



      fullFromTreeExplicit = CompactExplicitEFT[oneLoopResult];

      nextTransitionFull = CanonicalTransitionEFT[oneLoopResult];



      If[

        fullFromTreeExplicit === $Failed ||

          nextTransitionFull === $Failed,

        Return[<|

          "Status" -> "OneLoopExplicitEFTFailed",

          "FailedLevel" -> level,

          "Stages" -> stageResults

        |>]

      ];



      (* M^(1)[L^(0)] = M_{tree+1loop}[L^(0)] - M_tree[L^(0)] *)

      localLoopCorrection = Expand[

        fullFromTreeExplicit - treeExplicit

      ],

      localLoopCorrection = 0;

      oneLoopResult = treeResult;

      nextTransitionFull = nextTransitionTree

    ];



    (* -------------------------------------------------------------- *)

    (* 3. Propagate the loop correction inherited from earlier stages *)

    (*    through TREE matching only.                                 *)

    (*                                                                *)

    (*    M0[L0 + eps L1] = M0[L0] + eps dM0[L1] + O(eps^2).         *)

    (*    We explicitly extract the eps coefficient, so no two-loop   *)

    (*    contamination from (L1)^2 is retained.                      *)

    (* -------------------------------------------------------------- *)



    inheritedLoopCorrection = 0;



    If[level > 1 && currentLoop =!= 0,

      Print[

        "\n  [C] Tree propagation of the inherited one-loop EFT "

        "(native hbar projection)"

      ];



      (* probeCanonical was prepared above while the surviving fields were

         still Light.  Perform only a tree-level Match here. *)

      probeTreeResult = RunT3Matching[probeCanonical, eftOrder, 0];



      If[

        !AssociationQ[probeTreeResult] ||

          Lookup[probeTreeResult, "Status", ""] =!= "Success",

        Return[<|

          "Status" -> "InheritedLoopTreeMatchingFailed",

          "FailedLevel" -> level,

          "StageResult" -> probeTreeResult,

          "Stages" -> stageResults

        |>]

      ];



      probeExplicit = CompactExplicitEFT[probeTreeResult];



      If[probeExplicit === $Failed,

        Return[<|

          "Status" -> "InheritedLoopExplicitEFTFailed",

          "FailedLevel" -> level,

          "Stages" -> stageResults

        |>]

      ];



      (* M0[L0 + hbar L1] - M0[L0] can contain hbar^2, hbar^3, ... because

         tree matching is nonlinear in EFT couplings.  Keep exactly the

         coefficient linear in Matchete's native loop-counting parameter. *)

      probeTreeCheck = Expand[probeExplicit /. hbar -> 0];



      inheritedLoopCorrection = Expand[

        hbar Coefficient[

          Expand[probeExplicit - treeExplicit],

          hbar,

          1

        ]

      ];



      Print[

        "    inherited one-loop terms: ",

        Lookup[

          ExpressionDiagnostics[inheritedLoopCorrection],

          "TermCount",

          "?"

        ]

      ];



      Print[

        "    hbar^0 tree-check byte difference: ",

        Quiet @ Check[

          ByteCount @ Expand[probeTreeCheck - treeExplicit],

          "Unavailable"

        ]

      ];



      Print[

        "    discarded higher-loop terms present: ",

        !FreeQ[

          Expand[probeExplicit - treeExplicit -

            inheritedLoopCorrection],

          hbar

        ]

      ];

    ];



    (* -------------------------------------------------------------- *)

    (* 4. Assemble the EFT truncated consistently through one loop.   *)

    (* -------------------------------------------------------------- *)



    nextTree = treeExplicit;

    nextLoop = Expand[

      localLoopCorrection + inheritedLoopCorrection

    ];

    nextFullCompact = Expand[nextTree + nextLoop];



    (* Evaluate loop functions only for the report/final exported form.

       The compact tree/loop split is what is carried to another threshold. *)

    nextFullReport = SafeStage[

      EvaluateLoopFunctions[nextFullCompact]

    ];



    If[MemberQ[{$Failed, $Aborted}, nextFullReport],

      nextFullReport = nextFullCompact

    ];



    active = Complement[active, group];



    AppendTo[

      stageResults,

      <|

        "Level" -> level,

        "IntegratedFields" -> group,

        "ActiveHeavyFields" -> active,

        "TreeMatching" -> treeResult,

        "OneLoopMatching" -> oneLoopResult,

        "TreeLagrangian" -> nextTree,

        "OneLoopCorrection" -> nextLoop,

        "TransitionTreeLagrangian" -> nextTransitionTree,

        "TransitionFullLagrangian" -> nextTransitionFull,

        "CompactLagrangian" -> nextFullCompact,

        "Lagrangian" -> nextFullReport

      |>

    ];



    If[outputDirectory =!= "",

      diagnosticPath = FileNameJoin @ {

        outputDirectory,

        "debug",

        "perturbative_stage_" <> ToString[level] <> ".json"

      };



      Quiet @ CreateDirectory[

        DirectoryName[diagnosticPath],

        CreateIntermediateDirectories -> True

      ];



      Export[

        diagnosticPath,

        <|

          "Level" -> level,

          "IntegratedFields" -> group,

          "ActiveHeavyFields" -> active,

          "Tree" -> ExpressionDiagnostics[nextTree],

          "LocalOneLoop" -> ExpressionDiagnostics[localLoopCorrection],

          "InheritedOneLoop" -> ExpressionDiagnostics[inheritedLoopCorrection],

          "TotalOneLoop" -> ExpressionDiagnostics[nextLoop],

          "FullCompact" -> ExpressionDiagnostics[nextFullCompact]

        |>,

        "RawJSON"

      ];



      Print["  Perturbative-stage diagnostics: ", diagnosticPath];



      ExportIntermediateEFTForRGE[

        outputDirectory,

        level,

        group,

        active,

        nextTree,

        nextLoop,

        nextFullCompact

      ]

    ];



    If[level < Length[thresholdPlan],

      Print[

        "  Carrying separate tree and one-loop EFT pieces to threshold stage ",

        level + 1,

        "."

      ]

    ];



    currentTree = nextTree;

    currentLoop = nextLoop;

    currentTransitionTree = nextTransitionTree;

    currentTransitionFull = nextTransitionFull,

    {level, Length[thresholdPlan]}

  ];



  <|

    "Status" -> "Success",

    "Stages" -> stageResults,

    "MatchedEFT" -> Last[stageResults]["Lagrangian"],

    "CompactMatchedEFT" -> Last[stageResults]["CompactLagrangian"],

    "TreeEFT" -> Last[stageResults]["TreeLagrangian"],

    "OneLoopCorrection" -> Last[stageResults]["OneLoopCorrection"],

    "EFTOrder" -> eftOrder,

    "LoopOrder" -> loopOrder,

    "PerturbativeTruncation" -> "O(1-loop)"

  |>

];



(* Pure SM has no heavy field: if Match fails, canonicalise LSM directly and use standard forms for it.&#x20;

 We are comparing SM and full lagrangian so we match Pure SM as well*)

RunSMBaselineMatching[LSM_, eftOrder_Integer : 5, loopOrder_Integer : 1] := Module[

  {attempt, metadata, stages, result},



  attempt = RunT3Matching[LSM, eftOrder, loopOrder];



  If[AssociationQ[attempt] && Lookup[attempt, "Status", ""] === "Success",

    Return[Append[attempt, "BaselineMode" -> "FullMatchPipeline"]]

  ];



  If[!(AssociationQ[attempt] && Lookup[attempt, "Status", ""] === "MatchFailed"),

    Return[attempt]

  ];



  Print["Pure SM has no matchable heavy field; canonicalising LSM directly."];



  (* Keep the historical failure-status strings used by downstream diagnostics. *)

  stages = {

    {"GreensSimplifySM", GreensSimplify, "GreenEFT", "SMGreensSimplifyFailed"},

    {"EOMSimplifySM", EOMSimplify, "EOMEFT", "SMEOMSimplifyFailed"},

    {

      "EvaluateLoopFunctionsSM",

      EvaluateLoopFunctions,

      "LoopEFT",

      "SMLoopEvaluationFailed"

    },

    {

      "ReplaceEffectiveCouplingsSM",

      ReplaceEffectiveCouplings,

      "MatchedEFT",

      "SMEffectiveCouplingReplacementFailed"

    }

  };



  metadata = <|

    "BaselineMode" -> "DirectCanonicalisation",

    "EFTOrder" -> eftOrder,

    "LoopOrder" -> loopOrder

  |>;



  RunStages[LSM, stages, metadata]

];



(* Gives us BSM contribution to EFT by doing FullEFT-SMEFT=BSMEFT *)

BuildMatchedEFTDifference[fullEFT_, smEFT_] := Module[
  {
    input,
    greenDifference,
    loopDifference,
    bsmEFT
  },

  (* fullEFT and smEFT have already been independently reduced through the
     complete Matchete matching/canonicalisation pipeline. Their difference
     is therefore not a standalone EFT with its own complete LO kinetic
     sector. In particular, the SM kinetic terms cancel in fullEFT - smEFT.
     Calling EOMSimplify on the difference alone therefore makes Matchete
     search for canonical LO kinetic terms which are intentionally absent. *)
  input = Expand[fullEFT - smEFT];

  Print["Running GreensSimplifyDifference..."];
  greenDifference = SafeStage[GreensSimplify[input]];
  If[MemberQ[{$Failed, $Aborted}, greenDifference],
    Print["ERROR: GreensSimplifyDifference failed or aborted."];
    Return[<|
      "Status" -> "DifferenceGreensSimplifyFailed",
      "InputDifference" -> input,
      "GreenDifference" -> greenDifference
    |>]
  ];

  Print[
    "Skipping EOMSimplifyDifference: full and SM EFTs were already ",
    "EOM-canonicalised before subtraction."
  ];

  Print["Running EvaluateLoopFunctionsDifference..."];
  loopDifference = SafeStage[EvaluateLoopFunctions[greenDifference]];
  If[MemberQ[{$Failed, $Aborted}, loopDifference],
    Print["ERROR: EvaluateLoopFunctionsDifference failed or aborted."];
    Return[<|
      "Status" -> "DifferenceLoopEvaluationFailed",
      "InputDifference" -> input,
      "GreenDifference" -> greenDifference,
      "EOMDifference" -> Missing["NotApplicable"],
      "LoopDifference" -> loopDifference
    |>]
  ];

  Print["Running ReplaceEffectiveCouplingsDifference..."];
  bsmEFT = SafeStage[ReplaceEffectiveCouplings[loopDifference]];
  If[MemberQ[{$Failed, $Aborted}, bsmEFT],
    Print["ERROR: ReplaceEffectiveCouplingsDifference failed or aborted."];
    Return[<|
      "Status" -> "DifferenceEffectiveCouplingReplacementFailed",
      "InputDifference" -> input,
      "GreenDifference" -> greenDifference,
      "EOMDifference" -> Missing["NotApplicable"],
      "LoopDifference" -> loopDifference,
      "BSMEFT" -> bsmEFT
    |>]
  ];

  Print["Matched EFT difference constructed successfully."];

  <|
    "Status" -> "Success",
    "InputDifference" -> input,
    "GreenDifference" -> greenDifference,
    "EOMDifference" -> Missing["NotApplicable"],
    "EOMFallbackUsed" -> False,
    "DifferenceEOMSimplifySkipped" -> True,
    "LoopDifference" -> loopDifference,
    "BSMEFT" -> bsmEFT
  |>
];


