(* Extract the threshold-generated Weinberg coefficient from the
   AUTHORITATIVE resumed threshold-2 result.  This includes:
     [B] new one-loop matching at the S1/S2 threshold,
     [C] tree propagation of inherited stage-1 O(hbar) terms, and
     [C] tree propagation of the EFT1 heavy-field running insertion.

   The pure-SM Weinberg running coefficient remains separate because it does
   not pass through threshold-2 matching. *)
authoritativeWeinbergExtraction = Quiet @ Check[
  ExtractWeinbergCoefficient[nextCompact],
  <|"Status" -> "Failed", "Present" -> False|>
];

authoritativeThresholdC5 = If[
  AssociationQ[authoritativeWeinbergExtraction] &&
  Lookup[authoritativeWeinbergExtraction, "Status", "Failed"] === "Success",
  Lookup[authoritativeWeinbergExtraction, "Coefficient", 0],
  0
];

authoritativeC5Dir = DirectoryName[resultPath];
authoritativeThresholdC5Path = FileNameJoin[
  {authoritativeC5Dir, "c5_threshold_with_eft1_running.txt"}
];
authoritativeDirectC5Path = FileNameJoin[
  {authoritativeC5Dir, "c5_direct_eft1_running.txt"}
];

If[
  authoritativeThresholdC5 =!= 0,
  Export[
    authoritativeThresholdC5Path,
    ToString[InputForm[authoritativeThresholdC5]],
    "String"
  ];
  Print[
    "[fresh kernel] Authoritative resumed threshold C5 exported: ",
    authoritativeThresholdC5Path
  ],
  Print[
    "ERROR: could not extract authoritative Weinberg coefficient from ",
    "resumed threshold-2 EFT."
  ];
  Exit[21]
];

Export[
  authoritativeDirectC5Path,
  ToString[InputForm[eft1WilsonRunningDirectWeinberg]],
  "String"
];

Print[
  "[fresh kernel] Direct EFT1 Weinberg running coefficient exported: ",
  authoritativeDirectC5Path
];

(* ---------------------------------------------------------------------- *)
(* Pole/RGE consistency diagnostic.

   The inherited stage-1 hard contribution contains a 1/epsilon pole, while
   the separately constructed EFT1 running gives the finite logarithm.
   In the one-generation reduction expected for this T3-B benchmark, the
   coefficient of Log[MS/MF] should be twice the residue of the hard-region
   1/epsilon pole.  That is exactly the relation needed for the usual
   hard/soft cancellation:
       r [1/eps + log(mu^2/MF^2) + finite]
     - r [1/eps + log(mu^2/MS^2)]
       = finite + 2 r log(MS/MF).

   This is a diagnostic only: it does not subtract the pole or alter the
   authoritative coefficient. *)

ClearAll[CollapseT3FlavorIndices];

CollapseT3FlavorIndices[expr_] := Expand[
  expr /.
    Index[_, Flavor] -> Index[T3Flavor1, Flavor] /.
    Index[_, NFlavor] -> Index[T3NFlavor1, NFlavor]
];

c5HardPoleResidue = Quiet @ Check[
  Coefficient[
    Expand[authoritativeThresholdC5],
    1/\[Epsilon]
  ],
  $Failed
];

c5DirectLogCoefficient = Quiet @ Check[
  Coefficient[
    Expand[eft1WilsonRunningDirectWeinberg],
    Log[MS/Coupling[MF, {}, 0]]
  ],
  $Failed
];

c5HardPoleResidueOneGen = If[
  c5HardPoleResidue === $Failed,
  $Failed,
  CollapseT3FlavorIndices[c5HardPoleResidue]
];

c5DirectLogCoefficientOneGen = If[
  c5DirectLogCoefficient === $Failed,
  $Failed,
  CollapseT3FlavorIndices[c5DirectLogCoefficient]
];

c5PoleRGEConsistency = If[
  MemberQ[
    {
      c5HardPoleResidueOneGen,
      c5DirectLogCoefficientOneGen
    },
    $Failed
  ],
  False,
  TrueQ[
    Quiet @ Check[
      Simplify[
        Expand[
          c5DirectLogCoefficientOneGen -
            2 c5HardPoleResidueOneGen
        ]
      ] === 0,
      False
    ]
  ]
];

c5PoleRGERatio = If[
  MemberQ[
    {
      c5HardPoleResidueOneGen,
      c5DirectLogCoefficientOneGen
    },
    $Failed | 0
  ],
  Missing["Undefined"],
  Quiet @ Check[
    FullSimplify[
      c5DirectLogCoefficientOneGen /
        c5HardPoleResidueOneGen
    ],
    Missing["SimplifyFailed"]
  ]
];

c5PoleRGEPath = FileNameJoin[
  {authoritativeC5Dir, "c5_pole_rge_consistency.json"}
];

c5PoleRGEDiagnostic = <|
  "Status" -> "Success",
  "HardPoleResidueInputForm" ->
    ToString[InputForm[c5HardPoleResidue]],
  "DirectRunningLogCoefficientInputForm" ->
    ToString[InputForm[c5DirectLogCoefficient]],
  "HardPoleResidueOneGenerationInputForm" ->
    ToString[InputForm[c5HardPoleResidueOneGen]],
  "DirectRunningLogCoefficientOneGenerationInputForm" ->
    ToString[InputForm[c5DirectLogCoefficientOneGen]],
  "DirectLogToPoleRatioOneGenerationInputForm" ->
    ToString[InputForm[c5PoleRGERatio]],
  "DirectLogEqualsTwicePoleResidueOneGeneration" ->
    c5PoleRGEConsistency
|>;

Export[c5PoleRGEPath, c5PoleRGEDiagnostic, "JSON"];

Print["[fresh kernel] C5 pole/RGE consistency:"];
Print[
  "  direct-log coefficient / hard-pole residue = ",
  c5PoleRGERatio
];
Print[
  "  direct-log coefficient == 2 * hard-pole residue: ",
  c5PoleRGEConsistency
];
Print[
  "  diagnostic exported: ",
  c5PoleRGEPath
];

(* Detailed perturbative-source exports are validation-only. *)
c5Stage2Provenance = <|
  "Status" -> "NotRun",
  "Reason" -> "validation mode disabled"
|>;
c5Stage2ProvenancePath = Missing["NotRun"];
c5Stage2APath = Missing["NotRun"];
c5Stage2BPath = Missing["NotRun"];
c5Stage2CInheritedPath = Missing["NotRun"];
c5Stage2CRunningPath = Missing["NotRun"];

If[validationMode,
  (* Export perturbative-source C5 diagnostics.  These files answer the
     renormalisation question without changing the final result:

       A              : tree threshold matching
       B_one_loop     : new one-loop threshold matching
       C_inherited    : tree propagation of inherited stage-1 O(hbar)
       C_running      : tree propagation of EFT1 leading-log heavy running

     The direct pure-SM Weinberg running term is already exported separately
     above because it bypasses threshold-2 matching. *)
  c5ProvenanceDir = DirectoryName[resultPath];

  c5Stage2APath = FileNameJoin[
    {c5ProvenanceDir, "c5_stage2_A.txt"}
  ];
  c5Stage2BPath = FileNameJoin[
    {c5ProvenanceDir, "c5_stage2_B_one_loop.txt"}
  ];
  c5Stage2CInheritedPath = FileNameJoin[
    {c5ProvenanceDir, "c5_stage2_C_inherited.txt"}
  ];
  c5Stage2CRunningPath = FileNameJoin[
    {c5ProvenanceDir, "c5_stage2_C_running.txt"}
  ];
  c5Stage2ProvenancePath = FileNameJoin[
    {c5ProvenanceDir, "c5_stage2_provenance.json"}
  ];

  c5Stage2ADiagnostic =
    C5PieceDiagnostic["A_tree", treeExplicit];

  c5Stage2BDiagnostic =
    C5PieceDiagnostic["B_one_loop", localLoopCorrection];

  c5Stage2CInheritedDiagnostic =
    C5PieceDiagnostic[
      "C_inherited",
      inheritedThresholdLoopCorrection
    ];

  c5Stage2CRunningDiagnostic =
    C5PieceDiagnostic[
      "C_running",
      runningHeavyLoopCorrection
    ];

  ExportC5Piece[c5Stage2APath, c5Stage2ADiagnostic];
  ExportC5Piece[c5Stage2BPath, c5Stage2BDiagnostic];
  ExportC5Piece[
    c5Stage2CInheritedPath,
    c5Stage2CInheritedDiagnostic
  ];
  ExportC5Piece[
    c5Stage2CRunningPath,
    c5Stage2CRunningDiagnostic
  ];

  c5Stage2Provenance = <|
    "Status" -> "Success",
    "Stage1InheritedTransition" -> <|
      "ContainsUVPole" -> stage1InheritedLoopHasUVPole,
      "PoleTermCount" -> Length[stage1InheritedPoleTerms],
      "PoleTermsPath" -> stage1InheritedPolePath,
      "EvaluateLoopFunctionsSucceeded" ->
        !TrueQ[stage1InheritedLoopEvaluated === $Failed],
      "ContainsUVPoleAfterEvaluateLoopFunctions" ->
        stage1InheritedEvaluatedHasUVPole,
      "EvaluatedPoleTermCount" ->
        Length[stage1InheritedEvaluatedPoleTerms],
      "EvaluatedPoleTermsPath" ->
        stage1InheritedEvaluatedPolePath,
      "ReplaceEffectiveCouplingsBeforeC" -> <|
        "Succeeded" ->
          !TrueQ[stage1TransitionExpandedEffective === $Failed],
        "FullTransitionContainsUVPole" ->
          stage1TransitionExpandedEffectiveHasUVPole,
        "LoopPieceContainsUVPole" ->
          stage1ExpandedEffectiveLoopHasUVPole,
        "PoleTermCount" ->
          Length[stage1ExpandedEffectivePoleTerms],
        "PoleTermsPath" ->
          stage1ExpandedEffectivePolePath
      |>
    |>,
    "A" -> c5Stage2ADiagnostic,
    "B" -> c5Stage2BDiagnostic,
    "CInherited" -> c5Stage2CInheritedDiagnostic,
    "CRunning" -> c5Stage2CRunningDiagnostic,
    "DirectWeinbergRunning" -> <|
      "Present" -> !TrueQ[eft1WilsonRunningDirectWeinberg === 0],
      "ContainsHbar" -> !FreeQ[eft1WilsonRunningDirectWeinberg, hbar],
      "ContainsUVPole" -> C5HasUVPole[
        eft1WilsonRunningDirectWeinberg
      ],
      "CoefficientTermCount" -> C5TermCount[
        eft1WilsonRunningDirectWeinberg
      ],
      "CoefficientInputForm" ->
        ToString[InputForm[eft1WilsonRunningDirectWeinberg]]
    |>,
    "AuthoritativeThresholdC5" -> <|
      "ContainsHbar" -> !FreeQ[authoritativeThresholdC5, hbar],
      "ContainsUVPole" -> C5HasUVPole[authoritativeThresholdC5],
      "CoefficientTermCount" -> C5TermCount[
        authoritativeThresholdC5
      ],
      "CoefficientInputForm" ->
        ToString[InputForm[authoritativeThresholdC5]]
    |>
  |>;

  Export[c5Stage2ProvenancePath, c5Stage2Provenance, "JSON"];

  Print["[fresh kernel] C5 provenance diagnostics:"];
  Print[
    "  [A] present=", Lookup[c5Stage2ADiagnostic, "WeinbergPresent", False],
    "; pole=", Lookup[c5Stage2ADiagnostic, "ContainsUVPole", False],
    "; terms=", Lookup[c5Stage2ADiagnostic, "CoefficientTermCount", 0]
  ];
  Print[
    "  [B] present=", Lookup[c5Stage2BDiagnostic, "WeinbergPresent", False],
    "; pole=", Lookup[c5Stage2BDiagnostic, "ContainsUVPole", False],
    "; terms=", Lookup[c5Stage2BDiagnostic, "CoefficientTermCount", 0]
  ];
  Print[
    "  [C inherited] present=",
    Lookup[c5Stage2CInheritedDiagnostic, "WeinbergPresent", False],
    "; pole=",
    Lookup[c5Stage2CInheritedDiagnostic, "ContainsUVPole", False],
    "; terms=",
    Lookup[c5Stage2CInheritedDiagnostic, "CoefficientTermCount", 0]
  ];
  Print[
    "  [C running] present=",
    Lookup[c5Stage2CRunningDiagnostic, "WeinbergPresent", False],
    "; pole=",
    Lookup[c5Stage2CRunningDiagnostic, "ContainsUVPole", False],
    "; terms=",
    Lookup[c5Stage2CRunningDiagnostic, "CoefficientTermCount", 0]
  ];
  Print[
    "[fresh kernel] C5 provenance JSON exported: ",
    c5Stage2ProvenancePath
  ];

];

nextReport = SafeStage[EvaluateLoopFunctions[nextCompact]];
If[MemberQ[{$Failed, $Aborted}, nextReport],
  nextReport = nextCompact
];

