(* A. Tree match of L^(0). *)
Print["[fresh kernel] [A] Tree matching L^(0)..."];
treeResult = RunT3Matching[transitionTree, eftOrder, 0];
If[
  !AssociationQ[treeResult] ||
    Lookup[treeResult, "Status", ""] =!= "Success",
  Print["ERROR: fresh-kernel tree matching failed."];
  Exit[11]
];

treeExplicit = CompactExplicitEFT[treeResult];
If[treeExplicit === $Failed,
  Print["ERROR: failed to construct explicit tree EFT."];
  Exit[12]
];

(* B. New one-loop threshold contribution M^(1)[L^(0)]. *)
localLoopCorrection = 0;
oneLoopResult = treeResult;
bSanityPath = Missing["NotRun"];

If[loopOrder >= 1,
  Print["[fresh kernel] [B] One-loop matching L^(0)..."];
  oneLoopResult = RunT3Matching[transitionTree, eftOrder, 1];

  If[
    !AssociationQ[oneLoopResult] ||
      Lookup[oneLoopResult, "Status", ""] =!= "Success",
    Print["ERROR: fresh-kernel one-loop matching failed."];
    Exit[13]
  ];

  fullFromTreeExplicit = CompactExplicitEFT[oneLoopResult];
  If[fullFromTreeExplicit === $Failed,
    Print["ERROR: failed to construct explicit one-loop EFT."];
    Exit[14]
  ];

  localLoopCorrection =
    Expand[fullFromTreeExplicit - treeExplicit];

  If[validationMode,
  T3DiagnoseLocalLoop[];
];

];

(* C. Inherited one-loop contribution M^(0)[L^(1)].
   Match the already-canonical full EFT only at tree order, then keep the
   coefficient linear in Matchete's native hbar. *)
inheritedLoopCorrection = 0;

If[
  currentLoop =!= 0 || !TrueQ[eft1WilsonRunningHeavyInsertion === 0],

  Print[
    "[fresh kernel] [C] Tree propagation of inherited/running O(hbar) EFT..."
  ];

  (* The full EFT was canonicalised in the parent kernel while S1/S2 were
     still Light.  Do NOT rebuild it here as currentTree + currentLoop:
     that sum contains the pre-field-redefinition one-loop kinetic terms
     that caused CheckLagrangian::CanonicallyNormalized. *)
  (* transitionFull is the EOMSimplify-canonical representation from the
     previous kernel, with effective couplings intentionally NOT expanded. *)
  fullInput = Expand[
    transitionFullCanonical + eft1WilsonRunningHeavyInsertion
  ];

  If[eft1WilsonRunningLoaded,
    Print[
      "[fresh kernel] Added EFT1 leading-log heavy insertion to [C] only."
    ]
  ];

  (* This probe has expanded effective couplings already.  The explicit
     hbar bookkeeping is therefore visible before/after tree matching. *)
  probeTreeResult = RunT3Matching[fullInput, eftOrder, 0];

  If[
    !AssociationQ[probeTreeResult] ||
      Lookup[probeTreeResult, "Status", ""] =!= "Success",
    Print["ERROR: inherited-loop tree propagation failed."];
    Exit[16]
  ];

  probeExplicit = CompactExplicitEFT[probeTreeResult];

  (* The dummy EFT1RunLog coupling exists only to keep CheckLagrangian happy.
     Once matching/simplification is complete, restore the actual threshold
     logarithm. *)
  If[Head[eft1WilsonRunningLogReplacement] === Rule,
    probeExplicit =
      Expand[probeExplicit /. eft1WilsonRunningLogReplacement];

    Print[
      "[fresh kernel] Restored physical EFT1 running logarithm after [C]."
    ];
  ];

  If[probeExplicit === $Failed,
    Print["ERROR: inherited-loop explicit EFT failed."];
    Exit[17]
  ];

  If[FreeQ[probeExplicit, hbar],
    Print[
      "ERROR: inherited-loop result still contains no explicit hbar after ",
      "effective-coupling expansion; fixed-order projection is unsafe."
    ];
    Exit[15]
  ];

  Print[
    "[fresh kernel] Explicit hbar restored after effective-coupling expansion."
  ];

  inheritedLoopCorrection = Expand[
    hbar Coefficient[
      Expand[probeExplicit - treeExplicit],
      hbar,
      1
    ]
  ];

  Print[
    "[fresh kernel] Inherited one-loop terms: ",
    Lookup[
      ExpressionDiagnostics[inheritedLoopCorrection],
      "TermCount",
      "?"
    ]
  ];
];

(* Provenance-only decomposition of [C].
   In normal results mode no extra Matchete match is performed. *)
inheritedThresholdLoopCorrection = inheritedLoopCorrection;
runningHeavyLoopCorrection = 0;
c5InheritedPipelineDiagnostics = <|"Status" -> "NotRun"|>;
c5InheritedPipelinePath = Missing["NotRun"];
inheritedExpandedRawDiagnostic = <|
  "ExtractionStatus" -> "NotRun",
  "WeinbergPresent" -> False,
  "ContainsUVPole" -> False,
  "CoefficientTermCount" -> 0,
  "CoefficientInputForm" -> "0"
|>;

If[validationMode,
  T3DiagnoseInheritedRunning[];
];

(* D. Pure-SM Weinberg component generated directly by EFT1 running.

   This piece contains no S1/S2 fields, so threshold-2 matching is the
   identity on it.  Importantly, the final Matchete Weinberg sector used by
   ExtractWeinbergCoefficient has already contracted/stripped the explicit
   Flavor indices from the operator structure.  Therefore trying to rebuild a
   full-flavor LLHH operator from that final Matchete expression is not
   well-defined: the flavor information belongs to the coefficient, not to
   the stripped operator template.

   Carry the full-flavor coefficient separately and combine it with the
   threshold-generated C5 at the coefficient/report layer.  This preserves
   the p,q flavor dependence exactly and avoids inventing a Matchete operator
   convention that is no longer present in the compact final EFT. *)

nextTree = treeExplicit;
nextLoop = Expand[localLoopCorrection + inheritedLoopCorrection];
nextCompact = Expand[nextTree + nextLoop];

Print[
  "[fresh kernel] Direct Weinberg definition available: ",
  eft1WilsonRunningWeinbergDefinition =!= {}
];

If[
  eft1WilsonRunningLoaded &&
  eft1WilsonRunningWeinbergDefinition =!= {},

  Print[
    "[fresh kernel] Carrying direct EFT1-generated Weinberg running " ,
    "coefficient separately from threshold matching..."
  ];

  (* eft1WilsonRunningWeinbergCoefficient was sampled at formal Flavor
     indices when the insertion file was loaded.  hbar is restored here
     because the exported beta/transport coefficient is the O(hbar^0)
     coefficient multiplying the one-loop correction. *)
  eft1WilsonRunningDirectWeinberg = Expand[
    hbar * eft1WilsonRunningWeinbergCoefficient
  ];

  eft1WilsonRunningDirectWeinbergEqualScaleVanishes = TrueQ[
    Quiet @ Check[
      Simplify[
        Expand[
          eft1WilsonRunningDirectWeinberg /.
            MS -> Coupling[MF, {}, 0]
        ]
      ] === 0,
      False
    ]
  ];

  If[!TrueQ[eft1WilsonRunningDirectWeinbergEqualScaleVanishes],
    Print[
      "ERROR: direct EFT1 Weinberg running coefficient does not vanish " ,
      "at equal scales."
    ];
    Exit[20]
  ];

  eft1WilsonRunningDirectWeinbergAdded = True;

  Print[
    "[fresh kernel] Direct EFT1 Weinberg running coefficient carried " ,
    "separately to final C5."
  ];
  Print[
    "[fresh kernel] Direct Weinberg equal-scale check: ",
    eft1WilsonRunningDirectWeinbergEqualScaleVanishes
  ];
];

