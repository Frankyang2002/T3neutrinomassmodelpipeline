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
  T3ExportThresholdProvenance[];
];

nextReport = SafeStage[EvaluateLoopFunctions[nextCompact]];
If[MemberQ[{$Failed, $Aborted}, nextReport],
  nextReport = nextCompact
];

