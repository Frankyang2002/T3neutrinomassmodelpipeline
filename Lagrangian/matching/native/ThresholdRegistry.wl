Get[modelCatalogFile];
Get[builderFile];
Get[matchingFile];

model = T3ModelFromDimensions[dS1, dS2, dF, alpha];
If[model === $Failed,
  Print["ERROR: could not reconstruct T3 model in fresh threshold kernel."];
  Exit[4]
];

Print[
  "[fresh kernel] Active T3 fields: ", activeFields,
  "; Heavy now: ", heavyFields
];

(* Completely new registry. *)
ResetAll[];
LSM = LoadModel["SM"];
If[LSM === $Failed,
  Print["ERROR: SM failed to load in fresh threshold kernel."];
  Exit[5]
];

If[SetT3HeavyFields[heavyFields] === $Failed,
  Print["ERROR: invalid heavy-field group."];
  Exit[6]
];

If[DefineT3FieldObjects[model, True, activeFields] === $Failed,
  Print["ERROR: active T3 field definition failed."];
  Exit[7]
];

If[Check[DefineT3Couplings[], $Failed] === $Failed,
  Print["ERROR: T3 coupling definition failed."];
  Exit[8]
];

(* Register independent Wilson tensors only when explicitly requested.
   The default threshold path retains its original registry. *)
If[contractedWilsonMode,
(* Experimental contracted EFT1 Wilson tensors. Their exact heavy-mass
   dependence is saved as a separate UV-to-EFT1 definition. They are not
   physical RGBeta couplings or certified threshold-running variables. *)
If[Quiet @ Check[
   DefineCoupling[T3EFT1W12, Indices -> {Flavor, Flavor},
     SelfConjugate -> False];
   DefineCoupling[T3EFT1WExtra, Indices -> {Flavor, Flavor},
     SelfConjugate -> False]; True, False] =!= True,
  Print["ERROR: EFT1 flavour Wilson tensor registry failed."]; Exit[81]];
Print["[fresh kernel] Restored contracted EFT1 Wilson tensor flavour indices."];
];

cgStatus = DefineT3InvariantCGs[model];
If[cgStatus === $Failed,
  Print["ERROR: T3 CG definition failed."];
  Exit[9]
];

(* The intermediate EFT contains not only the three topology CGs above,
   but also every scalar-potential invariant tensor that was generated in
   the original UV kernel (for example T3HiggsPortal1CGInv1/Inv2,
   T3Scalar1SelfCGInv*, T3CrossScalarCGInv*, ...).

   WXF serialises the symbolic CG names, not Matchete's private tensor
   registry.  Therefore every one of those named CGs must be reconstructed
   in this fresh kernel before the imported EFT can be interpreted.  Calling
   the scalar-potential candidate builder here is intentional: we use its
   deterministic side effect of defining the same invariant CG families and
   their couplings; the candidate expressions themselves are discarded. *)
Print["[fresh kernel] Reconstructing scalar-potential invariant registry..."];
scalarRegistryCandidates = BuildGeneralScalarPotentialCandidates[model];

If[!ListQ[scalarRegistryCandidates],
  Print["ERROR: scalar-potential invariant registry reconstruction failed."];
  Exit[91]
];

Print[
  "[fresh kernel] Scalar-potential registry reconstructed: ",
  Length[scalarRegistryCandidates],
  " invariant candidate(s)."
];

Print["[fresh kernel] Restoring serialized intermediate-EFT CG registry..."];
serializedCGRegistry = Quiet @ Check[Import[cgPath, "WXF"], $Failed];

If[serializedCGRegistry === $Failed || !ListQ[serializedCGRegistry],
  Print["ERROR: failed to import intermediate-EFT CG registry."];
  Exit[92]
];

restoredCGCount = 0;

Scan[
  Function[item,
    Module[{name, reps, tensor, existing},
      name = item["Name"];
      reps = item["Reps"];
      tensor = item["Tensor"];

      existing = Quiet @ Check[
        Matchete`PackageScope`$CGproperties[name, Indices],
        $Failed
      ];

      If[
        existing === $Failed || MissingQ[existing],
        If[
          Quiet @ Check[
            DefineCG[name, reps, tensor];
            True,
            False
          ],
          restoredCGCount++
        ]
      ]
    ]
  ],
  serializedCGRegistry
];

Print[
  "[fresh kernel] Restored ",
  restoredCGCount,
  " previously missing CG definition(s)."
];

PreserveIntegratedT3MassCouplings[activeFields];

(* EOMSimplify at the previous threshold introduces effective couplings for
   lower-power / quadratic terms.  In the T3 intermediate EFT the scalar
   quadratic coefficients CNewScalar12 and CNewScalar22 multiply
       Bar[NewScalar1] NewScalar1
   and
       Bar[NewScalar2] NewScalar2,
   respectively, so they are Hermitian (self-conjugate) couplings.

   Their symbolic names survive WXF serialization, but Matchete's private
   coupling metadata does not.  Re-register them in the fresh kernel before
   importing/matching the inherited one-loop EFT. *)
Print["[fresh kernel] Reconstructing inherited effective-coupling metadata..."];

If[MemberQ[activeFields, "S1"],
  Quiet @ Check[
    DefineCoupling[CNewScalar12, SelfConjugate -> True],
    Null
  ]
];

If[MemberQ[activeFields, "S2"],
  Quiet @ Check[
    DefineCoupling[CNewScalar22, SelfConjugate -> True],
    Null
  ]
];

Print[
  "[fresh kernel] Effective scalar couplings restored for: ",
  Intersection[activeFields, {"S1", "S2"}]
];

(* Optional full-flavor leading-log running generated between threshold 1
   and this threshold.

   This insertion is already O(hbar):
       Delta L_run = hbar Log[muLow/muHigh] beta^(1)[L^(0)].

   It MUST therefore enter only [C], where O(hbar) terms are propagated by
   tree matching.  Feeding it to [B] would one-loop match an already one-loop
   quantity and create an O(hbar^2) contribution. *)
eft1WilsonRunningHeavyInsertion = 0;
eft1WilsonRunningWeinbergCoefficient = 0;
eft1WilsonRunningWeinbergDefinition = {};
eft1WilsonRunningLogReplacement = {};
eft1WilsonRunningDirectWeinberg = 0;
eft1WilsonRunningDirectWeinbergAdded = False;
eft1WilsonRunningDirectWeinbergEqualScaleVanishes = Missing["NotChecked"];
eft1WilsonRunningLoaded = False;

If[runningInsertionPath =!= None,
  If[!FileExistsQ[runningInsertionPath],
    Print[
      "ERROR: requested EFT1 running insertion does not exist: ",
      runningInsertionPath
    ];
    Exit[93]
  ];

  Print[
    "[fresh kernel] Loading full-flavor EFT1 running insertion: ",
    runningInsertionPath
  ];

  (* Do not wrap Get[...] in Check here.  The generated insertion can cause
     harmless Matchete/Wolfram messages while defining indexed expressions;
     Check would treat any such message as a hard load failure even when the
     file was read successfully.  Load quietly, then validate the definitions
     we actually require. *)
  runningLoadResult = Quiet[Get[runningInsertionPath]];

  If[!ValueQ[EFT1WilsonRunningHeavyInsertion],
    Print[
      "ERROR: EFT1 running insertion was read, but ",
      "EFT1WilsonRunningHeavyInsertion is not defined."
    ];
    Print["  Get result: ", InputForm[runningLoadResult]];
    Exit[94]
  ];

  eft1WilsonRunningHeavyInsertion =
    Expand[EFT1WilsonRunningHeavyInsertion];

  If[!FreeQ[eft1WilsonRunningHeavyInsertion, Get | Import],
    Print[
      "ERROR: running insertion contains unresolved file-loading constructs."
    ];
    Exit[95]
  ];

  If[ValueQ[EFT1WilsonRunningLogReplacement],
    eft1WilsonRunningLogReplacement =
      EFT1WilsonRunningLogReplacement;
  ];

  (* The pure-SM Weinberg running term does not need threshold-2 matching.
     Keep its coefficient separate so the parent/final-EFT layer can carry it
     directly once the Weinberg operator is assembled there. *)
  If[DownValues[EFT1WilsonRunningWeinbergCoefficient] =!= {},
    eft1WilsonRunningWeinbergDefinition =
      DownValues[EFT1WilsonRunningWeinbergCoefficient];

    eft1WilsonRunningWeinbergCoefficient =
      EFT1WilsonRunningWeinbergCoefficient[
        Index[EFT1FlavorP, Flavor],
        Index[EFT1FlavorQ, Flavor]
      ];

    If[ListQ[eft1WilsonRunningLogReplacement] ||
       Head[eft1WilsonRunningLogReplacement] === Rule,
      eft1WilsonRunningWeinbergCoefficient =
        Expand[
          eft1WilsonRunningWeinbergCoefficient /.
            eft1WilsonRunningLogReplacement
        ];
    ];
  ];

  eft1WilsonRunningLoaded = True;

  Print[
    "[fresh kernel] EFT1 running heavy insertion loaded. Terms: ",
    Lookup[
      ExpressionDiagnostics[eft1WilsonRunningHeavyInsertion],
      "TermCount",
      "?"
    ]
  ];
];

currentTree = Quiet @ Check[Import[treePath, "WXF"], $Failed];
currentLoop = Quiet @ Check[Import[loopPath, "WXF"], $Failed];
transitionTree =
  Quiet @ Check[Import[transitionTreePath, "WXF"], $Failed];
transitionFull =
  Quiet @ Check[Import[transitionFullPath, "WXF"], $Failed];

If[
  currentTree === $Failed ||
  currentLoop === $Failed ||
  transitionTree === $Failed ||
  transitionFull === $Failed,
  Print["ERROR: failed to import intermediate EFT."];
  Exit[10]
];

(* Rehydrate only after the fresh field/coupling/CG registry exists. *)
Print[
  "[fresh kernel] Rehydrating canonical transition EFTs under fresh registry..."
];

RehydrateMatcheteExpression[expr_] := Quiet @ Check[
  ToExpression[
    ToString[InputForm[Unevaluated[expr]]],
    InputForm
  ],
  $Failed
];

transitionTreeRehydrated =
  RehydrateMatcheteExpression[transitionTree];
transitionFullRehydrated =
  RehydrateMatcheteExpression[transitionFull];

If[
  transitionTreeRehydrated === $Failed ||
  transitionFullRehydrated === $Failed,
  Print["ERROR: failed to rehydrate canonical transition EFTs."];
  Exit[101]
];

transitionTree = transitionTreeRehydrated;
transitionFull = transitionFullRehydrated;

Print[
  "[fresh kernel] Transition rehydration complete. Tree bytes: ",
  ByteCount[transitionTree],
  "; full O(hbar) bytes: ",
  ByteCount[transitionFull]
];

(* Upstream pole/effective-coupling provenance is validation-only.  These
   diagnostics do not enter the authoritative threshold result. *)
stage1InheritedLoopHasUVPole = False;
stage1InheritedPoleTerms = {};
stage1InheritedPolePath = Missing["NotRun"];
stage1InheritedLoopEvaluated = $Failed;
stage1InheritedEvaluatedHasUVPole = False;
stage1InheritedEvaluatedPoleTerms = {};
stage1InheritedEvaluatedPolePath = Missing["NotRun"];
stage1TransitionExpandedEffective = $Failed;
stage1TransitionExpandedEffectiveHasUVPole = False;
stage1ExpandedEffectiveLoop = $Failed;
stage1ExpandedEffectiveLoopHasUVPole = False;
stage1ExpandedEffectivePoleTerms = {};
stage1ExpandedEffectivePolePath = Missing["NotRun"];

If[validationMode,
  (* Upstream pole provenance.  Inspect the inherited stage-1 O(hbar)
     transition before threshold-2 matching.  This answers whether stage 2 is
     generating a UV pole or merely propagating one already present in EFT1. *)
  ClearAll[InheritedHasUVPole];

  InheritedHasUVPole[expr_] := Module[{s = ToString[InputForm[expr]]},
    Or[
      StringContainsQ[s, "\\[Epsilon]"],
      StringContainsQ[s, "\\[CurlyEpsilon]"],
      StringContainsQ[s, "ϵ"],
      StringContainsQ[s, "ε"],
      StringContainsQ[s, "1/Epsilon"],
      StringContainsQ[s, "1/CurlyEpsilon"],
      StringContainsQ[s, "Power[Epsilon, -1]"],
      StringContainsQ[s, "Power[CurlyEpsilon, -1]"]
    ]
  ];

  stage1InheritedLoopRaw = Expand[
    hbar Coefficient[
      Expand[transitionFull - transitionTree],
      hbar,
      1
    ]
  ];

  stage1InheritedLoopHasUVPole =
    InheritedHasUVPole[stage1InheritedLoopRaw];

  stage1InheritedLoopTerms = If[
    Head[Expand[stage1InheritedLoopRaw]] === Plus,
    List @@ Expand[stage1InheritedLoopRaw],
    {Expand[stage1InheritedLoopRaw]}
  ];

  stage1InheritedPoleTerms = Select[
    stage1InheritedLoopTerms,
    InheritedHasUVPole
  ];

  stage1InheritedPolePath = FileNameJoin[
    {DirectoryName[resultPath], "stage1_inherited_uv_pole_terms.txt"}
  ];

  Export[
    stage1InheritedPolePath,
    ToString[InputForm[stage1InheritedPoleTerms]],
    "String"
  ];

  Print[
    "[fresh kernel] Stage-1 inherited O(hbar) transition contains UV pole: ",
    stage1InheritedLoopHasUVPole,
    "; pole-term count: ",
    Length[stage1InheritedPoleTerms]
  ];

  (* A raw inherited loop expression may still contain unevaluated Matchete
     loop functions.  Evaluate those functions BEFORE threshold-2 matching to
     distinguish:
       (i) a UV pole already encoded in the stage-1 one-loop EFT, from
       (ii) a pole introduced only by threshold-2 tree matching/canonicalisation.
  *)
  stage1InheritedLoopEvaluated = Quiet @ Check[
    EvaluateLoopFunctions[stage1InheritedLoopRaw],
    $Failed
  ];

  stage1InheritedEvaluatedHasUVPole = If[
    stage1InheritedLoopEvaluated === $Failed,
    False,
    InheritedHasUVPole[stage1InheritedLoopEvaluated]
  ];

  stage1InheritedEvaluatedTerms = If[
    stage1InheritedLoopEvaluated === $Failed,
    {},
    If[
      Head[Expand[stage1InheritedLoopEvaluated]] === Plus,
      List @@ Expand[stage1InheritedLoopEvaluated],
      {Expand[stage1InheritedLoopEvaluated]}
    ]
  ];

  stage1InheritedEvaluatedPoleTerms = Select[
    stage1InheritedEvaluatedTerms,
    InheritedHasUVPole
  ];

  stage1InheritedEvaluatedPolePath = FileNameJoin[
    {
      DirectoryName[resultPath],
      "stage1_inherited_evaluated_uv_pole_terms.txt"
    }
  ];

  Export[
    stage1InheritedEvaluatedPolePath,
    ToString[InputForm[stage1InheritedEvaluatedPoleTerms]],
    "String"
  ];

  Print[
    "[fresh kernel] Stage-1 inherited O(hbar) after EvaluateLoopFunctions ",
    "contains UV pole: ",
    stage1InheritedEvaluatedHasUVPole,
    "; pole-term count: ",
    Length[stage1InheritedEvaluatedPoleTerms]
  ];

  (* Effective-coupling provenance.
     The inherited transition itself is finite, but RunT3Matching's RawEFT
     already contains the pole.  Test whether expanding reconstructed Matchete
     effective couplings BEFORE Match exposes that pole. *)
  stage1TransitionExpandedEffective = Quiet @ Check[
    ReplaceEffectiveCouplings[transitionFullCanonical],
    $Failed
  ];

  stage1TransitionExpandedEffectiveHasUVPole = If[
    stage1TransitionExpandedEffective === $Failed,
    False,
    InheritedHasUVPole[stage1TransitionExpandedEffective]
  ];

  stage1ExpandedEffectiveLoop = If[
    stage1TransitionExpandedEffective === $Failed,
    $Failed,
    Expand[
      hbar Coefficient[
        Expand[stage1TransitionExpandedEffective - transitionTree],
        hbar,
        1
      ]
    ]
  ];

  stage1ExpandedEffectiveLoopHasUVPole = If[
    stage1ExpandedEffectiveLoop === $Failed,
    False,
    InheritedHasUVPole[stage1ExpandedEffectiveLoop]
  ];

  stage1ExpandedEffectivePoleTerms = If[
    stage1ExpandedEffectiveLoop === $Failed,
    {},
    Select[
      If[
        Head[Expand[stage1ExpandedEffectiveLoop]] === Plus,
        List @@ Expand[stage1ExpandedEffectiveLoop],
        {Expand[stage1ExpandedEffectiveLoop]}
      ],
      InheritedHasUVPole
    ]
  ];

  stage1ExpandedEffectivePolePath = FileNameJoin[
    {
      DirectoryName[resultPath],
      "stage1_effective_coupling_expanded_uv_pole_terms.txt"
    }
  ];

  Export[
    stage1ExpandedEffectivePolePath,
    ToString[InputForm[stage1ExpandedEffectivePoleTerms]],
    "String"
  ];

  Print[
    "[fresh kernel] ReplaceEffectiveCouplings before [C]: success=",
    !TrueQ[stage1TransitionExpandedEffective === $Failed],
    "; full transition pole=",
    stage1TransitionExpandedEffectiveHasUVPole,
    "; O(hbar) pole=",
    stage1ExpandedEffectiveLoopHasUVPole,
    "; pole-term count=",
    Length[stage1ExpandedEffectivePoleTerms]
  ];

];

(* Diagnose which quadratic kinetic sector changes at O(hbar).  This is
   deliberately diagnostic only: do not remove or rewrite any term yet. *)
Print["[fresh kernel] Diagnosing transition kinetic sectors..."];

transitionTreeExpanded = Quiet @ Check[
  ReplaceEffectiveCouplings[transitionTree, Superleading -> True],
  $Failed
];
transitionFullExpanded = Quiet @ Check[
  ReplaceEffectiveCouplings[transitionFull, Superleading -> True],
  $Failed
];

SafeOperatorClass[lag_, fields_List, derivatives_Integer] := Quiet @ Check[
  SelectOperatorClass[lag, fields, derivatives],
  $Failed
];

NonzeroClassDifferenceQ[a_, b_] := Which[
  a === $Failed || b === $Failed, Missing["Unavailable"],
  True, !TrueQ[Expand[a - b] === 0]
];

If[
  transitionTreeExpanded =!= $Failed &&
  transitionFullExpanded =!= $Failed,

  gaugeDiagnostics = <|
    "U1Y(BB)" -> NonzeroClassDifferenceQ[
      SafeOperatorClass[transitionFullExpanded, {B, B}, 0],
      SafeOperatorClass[transitionTreeExpanded, {B, B}, 0]
    ],
    "SU2L(WW)" -> NonzeroClassDifferenceQ[
      SafeOperatorClass[transitionFullExpanded, {W, W}, 0],
      SafeOperatorClass[transitionTreeExpanded, {W, W}, 0]
    ],
    "SU3c(GG)" -> NonzeroClassDifferenceQ[
      SafeOperatorClass[transitionFullExpanded, {G, G}, 0],
      SafeOperatorClass[transitionTreeExpanded, {G, G}, 0]
    ]
  |>;

  scalar1KineticDiagnostics = DeleteDuplicates @ {
    NonzeroClassDifferenceQ[
      SafeOperatorClass[
        transitionFullExpanded,
        {NewScalar1, Bar[NewScalar1]},
        2
      ],
      SafeOperatorClass[
        transitionTreeExpanded,
        {NewScalar1, Bar[NewScalar1]},
        2
      ]
    ],
    NonzeroClassDifferenceQ[
      SafeOperatorClass[
        transitionFullExpanded,
        {NewScalar1, NewScalar1},
        2
      ],
      SafeOperatorClass[
        transitionTreeExpanded,
        {NewScalar1, NewScalar1},
        2
      ]
    ]
  };

  scalar2KineticDiagnostics = DeleteDuplicates @ {
    NonzeroClassDifferenceQ[
      SafeOperatorClass[
        transitionFullExpanded,
        {NewScalar2, Bar[NewScalar2]},
        2
      ],
      SafeOperatorClass[
        transitionTreeExpanded,
        {NewScalar2, Bar[NewScalar2]},
        2
      ]
    ],
    NonzeroClassDifferenceQ[
      SafeOperatorClass[
        transitionFullExpanded,
        {NewScalar2, NewScalar2},
        2
      ],
      SafeOperatorClass[
        transitionTreeExpanded,
        {NewScalar2, NewScalar2},
        2
      ]
    ]
  };

  Print[
    "[fresh kernel] O(hbar) gauge-kinetic differences: ",
    InputForm[gaugeDiagnostics]
  ];
  Print[
    "[fresh kernel] O(hbar) S1 two-derivative differences: ",
    InputForm[scalar1KineticDiagnostics]
  ];
  Print[
    "[fresh kernel] O(hbar) S2 two-derivative differences: ",
    InputForm[scalar2KineticDiagnostics]
  ],

  Print[
    "[fresh kernel] WARNING: could not expand effective couplings for ",
    "kinetic-sector diagnostics."
  ]
];


(* Gauge-coupling threshold canonicalisation.

   Matchete normalises gauge theories with gauge couplings multiplying the
   gauge kinetic operators rather than sitting inside the covariant
   derivative.  Therefore an O(hbar) threshold correction to F_{\mu\nu}^2
   is a renormalisable gauge-coupling matching correction.

   Before a later Match, absorb that correction into the definition of the
   low-energy gauge couplings by restoring the tree-level gauge-kinetic
   form.  The correction is NOT discarded: it is retained explicitly in
   gaugeKineticThresholdCorrection as the threshold matching relation.

   At the one-loop order used here, replacing a high-energy gauge coupling
   by its threshold-shifted low-energy value inside quantities already of
   O(hbar) would change only O(hbar^2) terms. *)

GaugeClass[lag_, fields_List] := Quiet @ Check[
  SelectOperatorClass[lag, fields, 0],
  0
];

transitionGaugeTree =
  GaugeClass[transitionTreeExpanded, {B, B}] +
  GaugeClass[transitionTreeExpanded, {W, W}] +
  GaugeClass[transitionTreeExpanded, {G, G}];

transitionGaugeFull =
  GaugeClass[transitionFullExpanded, {B, B}] +
  GaugeClass[transitionFullExpanded, {W, W}] +
  GaugeClass[transitionFullExpanded, {G, G}];

gaugeKineticThresholdCorrection = Expand[
  transitionGaugeFull - transitionGaugeTree
];

Print[
  "[fresh kernel] Gauge-coupling threshold shift present: ",
  !TrueQ[gaugeKineticThresholdCorrection === 0]
];

transitionFullCanonical = Expand[
  transitionFullExpanded - gaugeKineticThresholdCorrection
];

Print[
  "[fresh kernel] Absorbing O(hbar) gauge-kinetic threshold correction ",
  "into low-energy gauge couplings before [C]."
];

(* Do not call CheckLagrangian directly on the imported serialized EFT.
   For some representations Matchete's checker can Abort[] the kernel rather
   than returning a recoverable diagnostic.  Match itself performs the same
   consistency checks and gives us a usable failure message. *)

