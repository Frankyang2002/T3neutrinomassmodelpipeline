(* RunThresholdStage.wl

   Execute ONE sequential T3 threshold in a completely fresh Matchete kernel.

   CLI:
     result.wxf EFTOrder LoopOrder dS1 dS2 dF alpha
     active-fields-csv heavy-fields-csv input-tree.wxf input-loop.wxf
     transition-tree.wxf transition-full.wxf cg-registry.wxf
     [eft1-running-insertion.wl] [validation-mode] [contracted_wilsons]

   The optional 15th argument is the full-flavor EFT1 leading-log insertion
   produced by EFT1WilsonFlavorMatcheteExporter.py.  It is consumed ONLY by
   fixed-order tree propagation [C], never by the new one-loop threshold
   matching [B].

   The optional 16th argument controls expensive validation-only re-matches.
   Use "validation" for a final/debug validation run.  Any other value (or an
   omitted argument) gives the normal results mode, which performs the
   authoritative [A]/[B]/[C] calculation but skips provenance-only re-matches.

   The previous EFT is imported only after the SM, representations, fields,
   couplings, and CG tensors have been freshly registered for THIS threshold.
*)

ClearAll["Global`*"];

scriptDirectory = DirectoryName @ ExpandFileName[$InputFileName];

args = Rest[$ScriptCommandLine];
If[Length[args] < 14,
  Print[
    "ERROR: RunThresholdStage.wl received too few arguments: ",
    Length[args],
    " (expected 14). Raw $ScriptCommandLine = ",
    InputForm[$ScriptCommandLine]
  ];
  Exit[2]
];

resultPath = ExpandFileName @ args[[1]];
eftOrder = ToExpression @ args[[2]];
loopOrder = ToExpression @ args[[3]];
dS1 = ToExpression @ args[[4]];
dS2 = ToExpression @ args[[5]];
dF = ToExpression @ args[[6]];
alphaToken = args[[7]];
alpha = Which[
  StringStartsQ[alphaToken, "m"],
    -ToExpression @ StringDrop[alphaToken, 1],
  StringStartsQ[alphaToken, "p"],
    ToExpression @ StringDrop[alphaToken, 1],
  True,
    ToExpression @ alphaToken
];
activeFields = Select[StringSplit[args[[8]], ","], StringLength[#] > 0 &];
heavyFields = Select[StringSplit[args[[9]], ","], StringLength[#] > 0 &];
treePath = ExpandFileName @ args[[10]];
loopPath = ExpandFileName @ args[[11]];
transitionTreePath = ExpandFileName @ args[[12]];
transitionFullPath = ExpandFileName @ args[[13]];
cgPath = ExpandFileName @ args[[14]];

runningInsertionPath = If[
  Length[args] >= 15 && StringLength[args[[15]]] > 0,
  ExpandFileName @ args[[15]],
  None
];

contractedWilsonMode = Length[args] >= 17 && args[[17]] === "contracted_wilsons";

validationMode = If[
  Length[args] >= 16,
  MemberQ[
    {"validation", "validate", "debug", "true", "1"},
    ToLowerCase @ StringTrim @ args[[16]]
  ],
  False
];

Print[
  "[fresh kernel] Threshold mode: ",
  If[validationMode, "validation", "results"]
];

Print["[fresh kernel] Loading Matchete..."];
matcheteLoaded = UsingFrontEnd[Needs["Matchete`"]; True];
If[!TrueQ[matcheteLoaded],
  Print["ERROR: Matchete failed to load in fresh threshold kernel."];
  Exit[3]
];

modelCatalogFile =
  FileNameJoin[{scriptDirectory, "..", "model", "T3ModelCatalog.wl"}];
builderFile =
  FileNameJoin[{scriptDirectory, "..", "model", "LagrangianBuilder.wl"}];
matchingFile =
  FileNameJoin[{scriptDirectory, "RunMatching.wl"}];

Get[FileNameJoin[{scriptDirectory, "native", "ThresholdRegistry.wl"}]]; (* T3_INCLUDE native/ThresholdRegistry.wl *)
Get[FileNameJoin[{scriptDirectory, "native", "FixedOrderMatching.wl"}]]; (* T3_INCLUDE native/FixedOrderMatching.wl *)
Get[FileNameJoin[{scriptDirectory, "coefficients", "ThresholdCoefficientReports.wl"}]]; (* T3_INCLUDE coefficients/ThresholdCoefficientReports.wl *)
(* Prepare the canonical representations to be consumed by a still-later
   threshold.  The tree transition comes directly from the tree match's
   EOMEFT.  The full transition is canonicalised from the consistently
   truncated one-loop result while the surviving fields are still Light in
   this stage's output. *)
nextTransitionTree = CanonicalTransitionEFT[treeResult];

nextTransitionFull = PrepareSequentialMatchInput[nextCompact];

If[
  nextTransitionTree === $Failed ||
  nextTransitionFull === $Failed,
  Print["ERROR: failed to prepare canonical transition EFT for next stage."];
  Exit[18]
];

result = <|
  "Status" -> "Success",
  "TreeLagrangian" -> nextTree,
  "OneLoopCorrection" -> nextLoop,
  "GaugeKineticThresholdCorrection" -> gaugeKineticThresholdCorrection,
  "EFT1WilsonRunningLoaded" -> eft1WilsonRunningLoaded,
  "EFT1WilsonRunningHeavyInsertion" -> eft1WilsonRunningHeavyInsertion,
  "EFT1WilsonRunningWeinbergCoefficient" ->
    eft1WilsonRunningWeinbergCoefficient,
  "EFT1WilsonRunningWeinbergDefinition" ->
    eft1WilsonRunningWeinbergDefinition,
  "EFT1WilsonRunningLogReplacement" ->
    eft1WilsonRunningLogReplacement,
  "EFT1WilsonRunningDirectWeinberg" ->
    eft1WilsonRunningDirectWeinberg,
  "EFT1WilsonRunningDirectWeinbergCoefficientContribution" ->
    eft1WilsonRunningDirectWeinberg,
  "EFT1WilsonRunningDirectWeinbergAdded" ->
    eft1WilsonRunningDirectWeinbergAdded,
  "EFT1WilsonRunningDirectWeinbergCarriedSeparately" ->
    eft1WilsonRunningDirectWeinbergAdded,
  "EFT1WilsonRunningDirectWeinbergEqualScaleVanishes" ->
    eft1WilsonRunningDirectWeinbergEqualScaleVanishes,
  "AuthoritativeWeinbergExtraction" ->
    authoritativeWeinbergExtraction,
  "AuthoritativeThresholdC5" ->
    authoritativeThresholdC5,
  "AuthoritativeThresholdC5Path" ->
    authoritativeThresholdC5Path,
  "AuthoritativeDirectWeinbergC5Path" ->
    authoritativeDirectC5Path,
  "C5Stage2Provenance" -> c5Stage2Provenance,
  "C5Stage2ProvenancePath" -> c5Stage2ProvenancePath,
  "C5Stage2CInheritedPipeline" -> c5InheritedPipelineDiagnostics,
  "C5Stage2CInheritedPipelinePath" -> c5InheritedPipelinePath,
  "C5Stage2CInheritedExpandedInputRaw" ->
    inheritedExpandedRawDiagnostic,
  "Stage2BSanityPath" -> bSanityPath,
  "C5PoleRGEConsistency" -> c5PoleRGEDiagnostic,
  "C5PoleRGEConsistencyPath" -> c5PoleRGEPath,
  "C5Stage2APath" -> c5Stage2APath,
  "C5Stage2BPath" -> c5Stage2BPath,
  "C5Stage2CInheritedPath" -> c5Stage2CInheritedPath,
  "C5Stage2CRunningPath" -> c5Stage2CRunningPath,
  "TransitionTreeLagrangian" -> nextTransitionTree,
  "TransitionFullLagrangian" -> nextTransitionFull,
  "CompactLagrangian" -> nextCompact,
  "Lagrangian" -> nextReport,
  "FreshKernel" -> True,
  "ValidationMode" -> validationMode,
  "ActiveFieldsAtStart" -> activeFields,
  "HeavyFieldsAtStage" -> heavyFields
|>;

Export[resultPath, result, "WXF"];

Print["[fresh kernel] Threshold stage completed successfully."];
Exit[0];
