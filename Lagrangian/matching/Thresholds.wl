(* Shared native threshold entry point.
   All F flavours are removed together; the subsequent scalar stage consumes
   the saved EFT1 and removes all physical BSM scalars together.
   Each mode is a fresh Wolfram kernel; no new physical normalization claimed.

   direct-self OUTPUT_DIR CLASS ALPHA (one-scale validation reference)
   fermion OUT_DIR MODEL 0|1
   fermion-real-singlet OUTPUT_DIR
   scalar-ordinary CLASS ALPHA F_BOUNDARY_DIR OUTPUT_DIR TIMEOUT [baseline|extended]
   scalar-real-singlet OUTPUT_DIR RUNNING_INSERTION.wl TIMEOUT
   scalar-real-singlet-profile OUTPUT_DIR RUNNING_INSERTION.wl [profile:MODE SECONDS]
   Example profile:full-tree 90

   The real-singlet modes retain the phase-dependent D(-2) WXF schema.
   Mixed basis: basis|direct|fermion-tree|fermion-loop INPUT.json OUTPUT.json
   joint|canonical|xy|fresh-x|residual|native-cg INPUT.json EFT1_TREE.txt OUTPUT.json
   native-soft OUT_DIR A_-4|D_-2 [A_REUSE_F_DIR] (partial diagnostic only)
   Mixed rotations live in MassBasis.wl. Both scalars are removed together
   in production matching; single-scalar diagnostic modes never certify C5.
*)
ClearAll["Global`*"];
$T3ThresholdCLI = Rest[$ScriptCommandLine];
If[Length[$T3ThresholdCLI] < 1,
  Print["Missing native threshold mode"]; Exit[2]];
$T3ThresholdMode = First[$T3ThresholdCLI];
args = Rest[$T3ThresholdCLI];
If[!MemberQ[{"fermion","fermion-real-singlet","scalar-ordinary",
             "scalar-real-singlet","scalar-real-singlet-profile","direct-self",
             "basis","direct","fermion-tree","fermion-loop","joint","canonical","xy",
             "fresh-x","residual","native-cg","native-soft"}, $T3ThresholdMode],
  Print["Unknown native threshold mode"]; Exit[2]];
$T3ThresholdRoot = DirectoryName @ ExpandFileName[$InputFileName];
$T3ThresholdIsMixed=MemberQ[{"basis","direct","fermion-tree","fermion-loop",
  "joint","canonical","xy","fresh-x","residual","native-cg"},$T3ThresholdMode];
If[$T3ThresholdIsMixed,
args = Rest[$ScriptCommandLine];
If[Length[args] < 1, Print["MixedMassBasis: missing mode"]; Exit[2]];
matchingMode = args[[1]];
$T3MEMassModes = {"basis","direct","fermion-tree","fermion-loop"};
$T3MEDiagnosticModes = {"canonical","xy","fresh-x","residual","native-cg"};
$T3MEIsMassMode = MemberQ[$T3MEMassModes, matchingMode];
$T3MEIsScalarMode = matchingMode === "joint" || MemberQ[$T3MEDiagnosticModes, matchingMode];
If[!($T3MEIsMassMode || $T3MEIsScalarMode) ||
   ($T3MEIsMassMode && Length[args] =!= 3) ||
   ($T3MEIsScalarMode && Length[args] =!= 4),
  Print["MixedMassBasis: invalid mode or argument count"]; Exit[2]];
fermionFirst = MemberQ[{"fermion-tree","fermion-loop"}, matchingMode];
diagnosticMode = matchingMode;
inPath = ExpandFileName[args[[2]]];
If[$T3MEIsMassMode, outPath = ExpandFileName[args[[3]]],
  treePath = ExpandFileName[args[[3]]]; outPath = ExpandFileName[args[[4]]]];
scriptDir = DirectoryName @ ExpandFileName[$InputFileName];
If[$T3MEIsScalarMode,
outPath = ExpandFileName[args[[4]]];
scriptDir = DirectoryName @ ExpandFileName[$InputFileName];
(* Opt-in leading Weinberg-sector projection.  This does NOT fix Hermiticity
   of the FULL EFT and cannot be represented as complete scalar EFT matching.
   Its 1-loop LLHH subtheory keeps every LLSS and Higgs-bearing quartic.
   Four-heavy-scalar interactions cannot supply the required two external H
   lines together with LLSS at one loop.  Never run this mode silently. *)
$T3MELeadingC5Only = (Environment["T3_EFT1_LEADING_C5_ONLY"] === "1");
(* Opt-in independent tree construction. Never pretend EOMEFT equality. *)
$T3MEIndependentCanonicalReassembly =
  (Environment["T3_BC_Y_INDEPENDENT_CANONICAL"] === "1");
$T3MEIndependentCheckOnly =
  (Environment["T3_BC_Y_INDEPENDENT_CHECK_ONLY"] === "1");
(* Workstream C: independent, no-Match native CG component condition probe.
   Original native CG source preserved; only an exact component check is added. *)
(* Workstream C: independent, no-Match residual export.  This fork is based
   on the verified archived native source.  Never replace the production
   Y-only or X-only scripts with this diagnostic. *)
$T3BCFullResidualOnly = MemberQ[{"residual","native-cg"}, diagnosticMode];
If[TrueQ[$T3BCFullResidualOnly],
  If[TrueQ[$T3MELeadingC5Only],
    Print["Full EFT1 residual requires T3_EFT1_LEADING_C5_ONLY unset."];Exit[2]];
  $T3MEIndependentCanonicalReassembly = True;
  $T3MEIndependentCheckOnly = True;
];


];
(* BEGIN_T3ME_COMMON_HEAD *)

(* Durable last-completed stage. This file is intentionally distinct from
   the result JSON and survives an abort inside UsingFrontEnd or Matchete. *)
progressPath = FileNameJoin[{DirectoryName[outPath], FileBaseName[outPath] <> ".progress.json"}];
$T3MELastStage = "script-initialized";
$T3MEStageHistory = {};
T3MECheckpoint[stage_String] := Module[{report},
  $T3MELastStage = stage;
  AppendTo[$T3MEStageHistory, stage];
  Print["T3ME_STAGE: ", stage];
  report = <|
    "format" -> "t3-matchete-eigenfield-progress-v1",
    "model" -> If[ValueQ[modelName], modelName, "Unknown"],
    "last_stage" -> stage,
    "stage_history" -> $T3MEStageHistory,
    "physical_matching_performed" -> False
  |>;
  Quiet @ Check[Export[progressPath, report, "RawJSON"], $Failed];
  stage
];
T3MECheckpoint["script-initialized"];

T3MEOutput[data_Association] := Module[{},
  If[!DirectoryQ[DirectoryName[outPath]],
    CreateDirectory[DirectoryName[outPath], CreateIntermediateDirectories -> True]];
  Export[outPath, data, "RawJSON"];
  Print["Mass-eigenstate Matchete result: ", Lookup[data,"status","Unknown"],
        " -> ",outPath];
  data
];
T3MEFail[stage_String, note_: ""] := (
  T3MEOutput[<|"status" -> stage, "diagnostic" -> note,
   "model" -> Lookup[input,"model","Unknown"],
   "mass_basis_ordinary_check_passed" -> False,
   "last_stage" -> $T3MELastStage,
   "stage_history" -> $T3MEStageHistory,
   "all_old_scalar_fields_removed" -> False,
   "physical_matching_performed" -> False,
   "component_basis_map_certified" -> False|>];
  Throw[$Failed,"T3MassEigenStop"]
);

input = Quiet @ Check[Import[inPath,"RawJSON"],$Failed];
If[!AssociationQ[input] ||
   Lookup[input,"format",""] =!= "t3-experimental-mass-eigen-matchete-parameters-v1" ||
   Lookup[input,"status",""] =!= "NumericMassEigenstateBoundaryPreparedMatcheteNotRun" ||
   !MemberQ[{"B_-1","C_-1"},Lookup[input,"model",""]] ||
   Lookup[input,"quartic_source_count",0] =!= 17 ||
   Lookup[input,"yukawa_source_count",0] =!= 2,
  Print["Invalid Matchete mass-basis parameter schema"]; Exit[2]
];
modelName = input["model"];
class = StringTake[modelName,1];
expectedDims = If[class === "B",{2,2,1,-1},{2,2,3,-1}];
If[Lookup[input,"dimensions_alpha",{}] =!= expectedDims,
  Print["Model representation mismatch"];Exit[2]
];

(* Access scalar flavour-space U and squared masses via explicit numeric JSON.
   Never ToExpression a string from an external file.
   IMPORTANT: do not assign to global symbol u: Matchete uses u as the
   SM up-quark field label during LoadModel["SM"]. Giving it matrix OwnValues
   corrupts DefineField::FieldLabel. The $T3ME prefix avoids field labels. *)
complex2[obj_] := Table[
  N[obj["real"][[i,j]]] + I N[obj["imag"][[i,j]]],
  {i,2},{j,2}
];
$T3MEUnitaryMatrix = Quiet @ Check[complex2[input["unitary_U"]],$Failed];
aMatrix = Quiet @ Check[complex2[input["original_mass_squared_A_gev2"]],$Failed];
eigenSq = Lookup[input,"heavy_mass_squared_gev2",{}];
If[!MatrixQ[$T3MEUnitaryMatrix,NumericQ] || Dimensions[$T3MEUnitaryMatrix] =!= {2,2} ||
   !MatrixQ[aMatrix,NumericQ] || Dimensions[aMatrix] =!= {2,2} ||
   Length[eigenSq] =!= 2 || !And@@(NumericQ /@ eigenSq) ||
   !And@@(Positive /@ eigenSq),
  Print["Malformed or tachyonic mass eigenstate input"];Exit[2]
];
matScale = Max[1, Max[Abs[Flatten[aMatrix]]]];
unitarityError = Max[Abs[Flatten[ConjugateTranspose[$T3MEUnitaryMatrix].$T3MEUnitaryMatrix - IdentityMatrix[2]]]];
massError = Max[Abs[Flatten[ConjugateTranspose[$T3MEUnitaryMatrix].aMatrix.$T3MEUnitaryMatrix - DiagonalMatrix[eigenSq]]]];
If[unitarityError > 2 10^-10 || massError > 2 10^-9 matScale,
  Print["Input U/mass diagonalization failed",{unitarityError,massError}];Exit[2]
];

(* END_T3ME_COMMON_HEAD *)
];
If[$T3ThresholdMode === "native-soft",
t3args = Rest[$T3ThresholdCLI];
If[!MemberQ[{2, 3}, Length[t3args]] ||
   !MemberQ[{"A_-4", "D_-2"}, t3args[[2]]],
  Print["Usage: OUT_DIR A_-4|D_-2 [A_REUSE_F_DIR]"]; Exit[2]];
t3out = ExpandFileName[t3args[[1]]];
t3modelName = t3args[[2]];
t3reuse = If[Length[t3args] === 3, ExpandFileName[t3args[[3]]], None];
t3root = DirectoryName @ ExpandFileName[$InputFileName];
t3project = DirectoryName[t3root,2];
If[!DirectoryQ[t3out], CreateDirectory[t3out, CreateIntermediateDirectories -> True]];
t3status = FileNameJoin[{t3out, "native_two_threshold_status.json"}];
t3stage = "initial";
ClearAll[t3Write, t3Stop, t3Save];
t3Write[status_String, reason_String : "", more_ : <||>] := Module[{rec},
  rec = Join[<|
    "format" -> "t3-full-general-two-threshold-local-continuation-v3",
    "model" -> t3modelName, "status" -> status, "stage" -> t3stage,
    "reason" -> reason, "heavy_fermion_flavours" -> 3,
    "fermion_groups" -> {{"F"}}, "scalar_groups" -> {{"S1", "S2"}},
    "group_count" -> 2, "one_loop_matching_requested" -> True,
    "eft1_wilson_rge_inserted" -> False,
    "renormalized_finite_wilsons_verified" -> False,
    "complete_hard_plus_soft_matching_performed" -> False,
    "full_general_numerical_c5_verified" -> False|>, more];
  Export[t3status, rec, "RawJSON"];
  Print[t3modelName, " ", status, " at ", t3stage,
    If[reason === "", "", ": " <> reason]];
  rec
];
t3Stop[msg_String, more_ : <||>] := (
  t3Write["Blocked_NativeStage", msg, more]; Exit[5]);
t3Save[name_String, obj_, kind_String : "WXF"] := Module[
  {p = FileNameJoin[{t3out, name}]},
  If[Quiet @ Check[Export[p, obj, kind], $Failed] === $Failed ||
     !FileExistsQ[p], t3Stop["Could not export " <> name]];
  p
];
If[!And @@ (Environment[#] === "1" & /@ {
    "T3_EXPERIMENTAL_GENERAL_FERMIONS",
    "T3_EXPERIMENTAL_GENERAL_QUARTICS",
    "T3_EXPERIMENTAL_GENERAL_QUADRATICS",
    "T3_EXPERIMENTAL_FLAVOR_MASSES"}),
  t3Stop["All four native full-general switches must be set to 1"]];

(* Both mass-basis continuations share one native package initialization.
   The D branch only reads the verified NF=3 F boundary; it never rematches F. *)
If[t3modelName === "D_-2",
(* BEGIN_D_PREFLIGHT *)
(* D(-2) physical scalar-threshold continuation, loaded by
   Thresholds.wl native-soft in its own Wolfram process.

   Exact source: successful NF=3, one-loop F-first Batch2 EXPORTS.
   No fermion matching is re-run. The neutral S2 self-bilinear has already
   been diagonalised into T3Scalar2Minus/T3Scalar2Plus; both eigenfields and
   NewScalar1 are made HEAVY and removed in one Matchete scalar Match[].

   W12[p,q] = Sum_r y1[p,r] y2[q,r]/MF[r]
   WExtra[p,q] = Sum_r y1[p,r] y2Conj[q,r]/MF[r]
   The tree EFT1 boundary is algebraically reparameterised, not reduced
   to a single fermion flavour. F one-loop hard terms are saved separately.

   LIMITATION: no complete F-hard Wilson finite counterterms or EFT1 Wilson
   running are implemented here. Its soft one-loop Weinberg coefficient is
   explicitly NONRENORMALISED and NOT a physical C5 prediction.
*)
t3stage = "D-verify-NF3-physical-F-source";
t3DSource = FileNameJoin[{t3project, "output", "parallel_t3",
  "full_general_batch2", "thesis_full_general_batch2_raw_v1",
  "D_-2", "native_matching"}];
t3DData = FileNameJoin[{t3DSource, "data"}];
t3DStatus = FileNameJoin[{t3DSource, "native_status.json"}];
t3DBasis = FileNameJoin[{t3DSource, "self_mass_basis.json"}];
t3DTreePath = FileNameJoin[{t3DData, "eft1_after_F_tree_inputform.txt"}];
t3DHardPath = FileNameJoin[{t3DData, "eft1_after_F_one_loop_inputform.txt"}];
t3DWilsonSeed = FileNameJoin[{t3DData, "eft1_after_F_wilson_seed.json"}];
t3DQuarticSeed = FileNameJoin[{t3DData, "eft1_after_F_scalar_quartic_seed.json"}];
t3DNeeded = {t3DStatus, t3DBasis, t3DTreePath, t3DHardPath,
  t3DWilsonSeed, t3DQuarticSeed};
If[!And @@ (FileExistsQ /@ t3DNeeded),
  t3Stop["Missing verified three-flavour D physical F source",
    <|"missing" -> Select[t3DNeeded, !FileExistsQ[#] &]|>]];
t3DMeta = Quiet @ Check[Import[t3DStatus, "RawJSON"], $Failed];
t3DMass = Quiet @ Check[Import[t3DBasis, "RawJSON"], $Failed];
If[!AssociationQ[t3DMeta] || !AssociationQ[t3DMass] ||
   Lookup[t3DMeta, "status", ""] =!= "FThresholdTreeWilsonExported" ||
   Lookup[t3DMeta, "heavy_flavour_count", 0] =!= 3 ||
   !TrueQ[Lookup[t3DMeta, "raw_one_loop_F_matching_included", False]] ||
   Lookup[t3DMass, "mass_basis_kind", ""] =!=
     "RealSelfBilinearSplitLightFields" ||
   Lookup[t3DMass, "split_species", 0] =!= 2 ||
   Lookup[t3DMass, "minus_field", ""] =!= "T3Scalar2Minus" ||
   Lookup[t3DMass, "plus_field", ""] =!= "T3Scalar2Plus" ||
   TrueQ[Lookup[t3DMass, "complex_self_bilinear_phase_supported", True]],
  t3Stop["F source is not the validated NF=3 real-bilinear mass basis"]];

(* END_D_PREFLIGHT *)
];
];
If[$T3ThresholdMode === "fermion",
(* BEGIN_PREFLIGHT_fermion *)
If[Length[args] =!= 3, Print["Usage: OUT_DIR MODEL 0|1"]; Exit[2]];
outDir = ExpandFileName[args[[1]]];
modelName = args[[2]];
loopOrder = Which[args[[3]] === "0", 0, args[[3]] === "1", 1, True, -1];
validModels = <|"A"->{-4,-2,0}, "B"->{-3,1}, "C"->{-3,1},
  "D"->{-2,0,2}, "E"->{-4,-2,0,2}|>;
parsed = StringCases[modelName,
  RegularExpression["^([A-E])_([+-][0-9]+)$"] :> {"$1", "$2"}];
If[Length[parsed] =!= 1 || loopOrder < 0,
  Print["Invalid model/loop order"]; Exit[2]];
class = parsed[[1,1]];
alpha = ToExpression[parsed[[1,2]]];
If[!MemberQ[Lookup[validModels,class,{}],alpha],
  Print["Mixed models require the B/C eigen-doublet driver; invalid model: ",modelName]; Exit[2]];
If[!And@@(Environment[#] === "1" & /@ {
   "T3_EXPERIMENTAL_GENERAL_FERMIONS", "T3_EXPERIMENTAL_GENERAL_QUARTICS",
   "T3_EXPERIMENTAL_GENERAL_QUADRATICS", "T3_EXPERIMENTAL_FLAVOR_MASSES"}),
  Print["All general interactions and heavy flavour masses must be enabled"]; Exit[2]];
If[!DirectoryQ[outDir], CreateDirectory[outDir,CreateIntermediateDirectories->True]];
statusPath = FileNameJoin[{outDir,"native_status.json"}];
sourceDir = DirectoryName@ExpandFileName[$InputFileName];
ClearAll[writeStatus,stop];
writeStatus[rec_Association] := Export[statusPath,
  Join[<|"model"->modelName,"loop_order"->loopOrder,
   "operator_basis_is_full_general_requested"->True,
   "full_sequential_eft1_computed"->False,
   "physical_c5_certified"->False|>,rec],"RawJSON"];
stop[reason_String] := (writeStatus[<|"status"->"Failed", "error"->reason|>];
  Print["F-FIRST FAILED: ",reason]; Exit[5]);
(* END_PREFLIGHT_fermion *)
];
If[$T3ThresholdMode === "fermion-real-singlet",
(* BEGIN_PREFLIGHT_fermion-real-singlet *)
scriptDir = DirectoryName @ ExpandFileName[$InputFileName];
If[Length[args] =!= 1, Print["Usage: OUTPUT_DIR"]; Exit[2]];
outputDir = ExpandFileName[args[[1]]];
dataDir = FileNameJoin[{outputDir, "data"}];
If[Environment["T3_EXPERIMENTAL_GENERAL_QUADRATICS"] =!= "1" ||
   Environment["T3_EXPERIMENTAL_GENERAL_FERMIONS"] =!= "1",
  Print["ERROR: both general-interaction flags must be 1."]; Exit[3]
];
Quiet @ CreateDirectory[dataDir, CreateIntermediateDirectories -> True];

(* END_PREFLIGHT_fermion-real-singlet *)
];
If[$T3ThresholdMode === "scalar-ordinary",
(* BEGIN_PREFLIGHT_scalar-ordinary *)
If[!MemberQ[{5, 6}, Length[args]],
  Print["Usage: MODEL_CLASS ALPHA F_BOUNDARY_DIR OUTPUT_DIR TIMEOUT_SECONDS [baseline|extended]"];
  Exit[2]
];
inventoryMode = If[Length[args] == 6, args[[6]], "baseline"];
If[!MemberQ[{"baseline","extended"}, inventoryMode],
  Print["Invalid inventory mode"]; Exit[2]];
extendedInventory = inventoryMode === "extended";
modelClass = args[[1]];
(* Avoid a leading '-' argv token, which wolframscript treats as an option.
   Python passes m4/p2, not -4/+2. Parse digits only. *)
alphaToken = args[[2]];
alpha = Which[
  StringMatchQ[alphaToken, "m" ~~ DigitCharacter ..],
    -ToExpression[StringDrop[alphaToken, 1], InputForm],
  StringMatchQ[alphaToken, "p" ~~ DigitCharacter ..],
     ToExpression[StringDrop[alphaToken, 1], InputForm],
  True, $Failed
];
sourceDir = ExpandFileName[args[[3]]];
outputDir = ExpandFileName[args[[4]]];
limit = Quiet @ Check[ToExpression[args[[5]], InputForm], $Failed];
If[!MemberQ[{"A", "B", "C", "D", "E"}, modelClass] ||
   !IntegerQ[alpha] || !IntegerQ[limit] || limit < 30 || limit > 7200,
  Print["Invalid model/timeout"]; Exit[2]
];
If[!DirectoryQ[outputDir],
  CreateDirectory[outputDir, CreateIntermediateDirectories -> True]];
reportPath = FileNameJoin[{outputDir, "hard_scalar_report.json"}];
auditPath = FileNameJoin[{outputDir, "hard_scalar_input_audit.json"}];
sourceFiles = FileNameJoin[{sourceDir, #}] & /@ {
  "eft1_after_F_tree_inputform.txt",
  "eft1_after_F_wilson_seed.json",
  "eft1_after_F_scalar_quartic_seed.json"
};
ClearAll[T3Text, T3Save, T3Fail, T3Parts, T3HasHeavy,
  T3AllFields, T3Degree, T3AlphaKey];
T3Text[x_] := ToString[x, InputForm];
T3Save[path_, a_Association] := Export[path, a, "RawJSON"];
T3Fail[code_Integer, reason_String, extras_: <||>] := (
  T3Save[reportPath, Join[<|
    "Status" -> "Failed", "Reason" -> reason, "ExitCode" -> code,
    "HardOneLoopMatched" -> False, "FullSequentialC5Certified" -> False
  |>, extras]];
  Print["[ordinary-hard] ERROR: ", reason]; Exit[code]
);
T3Parts[expr_] := Module[{x = Expand[expr]},
  If[x === 0, {}, If[Head[x] === Plus, List @@ x, {x}]]
];
T3HasHeavy[expr_] := AnyTrue[{"NewScalar1", "NewScalar2"},
  StringContainsQ[T3Text[expr], "Field[" <> # <> ","] &];
T3AllFields[expr_] := DeleteDuplicates @ Cases[HoldComplete[expr],
  Matchete`Field[n_Symbol, _, ___] :> SymbolName[n], Infinity];
T3Degree[Matchete`Field[n_Symbol, Matchete`Scalar, ___]] /;
  MemberQ[{NewScalar1, NewScalar2}, n] := 1;
T3Degree[Power[x_, k_Integer?Positive]] := k T3Degree[x];
T3Degree[x_?AtomQ] := 0;
T3Degree[x_] := Total[T3Degree /@ (List @@ x)];
If[Environment["T3_EXPERIMENTAL_GENERAL_QUADRATICS"] =!= "1" ||
   Environment["T3_EXPERIMENTAL_GENERAL_FERMIONS"] =!= "1",
  T3Fail[3, "Full-general fermion/quadratic environment flags are required"]
];
If[!And @@ (FileExistsQ /@ sourceFiles),
  T3Fail[4, "Missing saved fermion-first EFT1 tree or tensor seeds"]
];
scriptDir = DirectoryName @ ExpandFileName[$InputFileName];
(* END_PREFLIGHT_scalar-ordinary *)
];
If[$T3ThresholdMode === "scalar-real-singlet",
(* BEGIN_PREFLIGHT_scalar-real-singlet *)
If[Length[args] =!= 3,
  Print["Usage: OUTPUT_DIR RUNNING_INSERTION.wl MATCH_TIMEOUT_SECONDS"];
  Exit[2]
];
outputDir = ExpandFileName[args[[1]]];
insertionPath = ExpandFileName[args[[2]]];
limit = Quiet @ Check[ToExpression[args[[3]], InputForm], $Failed];
If[!IntegerQ[limit] || limit < 5 || limit > 3600,
  Print["ERROR: timeout must be an integer between 5 and 3600"];
  Exit[2]
];
dataDir = FileNameJoin[{outputDir, "data"}];
profileDir = FileNameJoin[{dataDir, "general_d_m2_scalar_threshold", "profile_tree"}];
CreateDirectory[profileDir, CreateIntermediateDirectories -> True];
auditPath = FileNameJoin[{profileDir, "profile_full_scalar_one_loop_audit.json"}];
resultPath = FileNameJoin[{profileDir, "profile_full_scalar_one_loop_result.json"}];
scriptDir = DirectoryName @ ExpandFileName[$InputFileName];

ClearAll[D2Text, D2Save, D2Fail, D2Parts, D2HasHeavy,
  D2ElapsedSeconds];
D2Text[x_] := ToString[x, InputForm];
(* Quantize to milliseconds to avoid RawJSON scientific zero tokens. *)
D2ElapsedSeconds[seconds_?NumericQ] := Module[
  {milliseconds = Max[0, Round[1000 seconds]]},
  If[milliseconds === 0, 0, N[milliseconds/1000]]
];
D2Save[path_String, content_Association] := Export[path, content, "RawJSON"];
D2Fail[code_Integer, reason_String, extras_: <||>] := (
  Print["[full scalar 1L] ERROR: ", reason];
  D2Save[resultPath, Join[<|
    "Status" -> "Failed", "Reason" -> reason,
    "ExitCode" -> code, "DiagnosticOnly" -> True,
    "FullGeneralScalarThresholdCertified" -> False
  |>, extras]];
  Exit[code]
);
D2Parts[expr_] := Module[{e = Expand[expr]},
  If[e === 0, {}, If[Head[e] === Plus, List @@ e, {e}]]
];
heavyNames = {"NewScalar1", "T3S2R", "T3S2I"};
D2HasHeavy[expr_] := Module[{t = D2Text[expr]},
  AnyTrue[heavyNames, StringContainsQ[t, "Field[" <> # <> ","] &]
];
If[Environment["T3_EXPERIMENTAL_GENERAL_QUADRATICS"] =!= "1" ||
   Environment["T3_EXPERIMENTAL_GENERAL_FERMIONS"] =!= "1",
  D2Fail[3, "Full-general interaction environment flags are required"]
];
If[!FileExistsQ[insertionPath],
  D2Fail[4, "Preflight direct-running file missing (never added to Match)"]
];
required = FileNameJoin[{dataDir, #}] & /@ {
  "eft1_after_F_realbasis_tree.wxf",
  "eft1_after_F_realbasis_transition_tree.wxf",
  "eft1_after_F_realbasis_wilson_tensor_seed.json",
  "eft1_after_F_realbasis_quartic_tensor_seed.json"
};
If[!And @@ (FileExistsQ /@ required),
  D2Fail[5, "Required first-threshold continuation/CG seed is missing",
    <|"Missing" -> Pick[required, Not /@ (FileExistsQ /@ required)]|>]
];

Print["[full scalar 1L] Loading Matchete and restoring physical field registry..."];
(* END_PREFLIGHT_scalar-real-singlet *)
];
If[$T3ThresholdMode === "scalar-real-singlet-profile",
(* BEGIN_PREFLIGHT_scalar-real-singlet-profile *)
If[!MemberQ[{2, 4}, Length[args]],
  Print["Usage: OUTPUT_DIR RUNNING_INSERTION.wl [profile:MODE SECONDS]"];
  Exit[2]
];
profileMode = Length[args] === 4;
profileProbe = If[profileMode, StringReplace[args[[3]], "profile:" -> ""], ""];
profileAllowed = {
  "inspect", "sm-only", "s2r-only", "s1-only", "heavy-only",
  "free", "scalar-standard", "scalar-general",
  "scalar-with-y2", "scalar-with-y2Conj",
  "bsm-free", "bsm-standard", "bsm-general", "bsm-with-y2",
  "bsm-with-y2Conj", "bsm-with-both", "full-tree",
  "renormalisable", "with_y2", "with_y2Conj"
};
profileLimit = If[profileMode,
  Quiet @ Check[ToExpression[args[[4]], InputForm], $Failed], 0];
If[profileMode && (!StringStartsQ[args[[3]], "profile:"] ||
   !MemberQ[profileAllowed, profileProbe] ||
   !IntegerQ[profileLimit] || profileLimit < 5 || profileLimit > 3600),
  Print["ERROR: invalid tree profile mode or timeout"]; Exit[2]
];
outputDir = ExpandFileName[args[[1]]];
insertionPath = ExpandFileName[args[[2]]];
dataDir = FileNameJoin[{outputDir, "data"}];
stageDir = FileNameJoin[{dataDir, "general_d_m2_scalar_threshold"}];
CreateDirectory[stageDir, CreateIntermediateDirectories -> True];
profileDir = FileNameJoin[{stageDir, "profile_tree"}];
If[profileMode,
  CreateDirectory[profileDir, CreateIntermediateDirectories -> True]
];
statusPath = If[profileMode,
  FileNameJoin[{profileDir, "wolfram_profile_status_" <> profileProbe <> ".json"}],
  FileNameJoin[{stageDir, "wolfram_scalar_threshold_status.json"}]
];
scriptDir = DirectoryName @ ExpandFileName[$InputFileName];

ClearAll[D2SaveStatus, D2Stop, D2Text, D2Success, D2CouplingPresent];
D2SaveStatus[status_String, details_: <||>] := Export[statusPath,
  Join[<|
    "Status" -> status, "Model" -> "D_-2",
    "IntegratedFields" -> {"NewScalar1", "T3S2R", "T3S2I"},
    "PhysicalMassRelationsImposed" -> False,
    "FullFlavorHardC5Verified" -> False,
    "DirectRunningIncludedInLoopMatch" -> False,
    "RGBetaMappingCertified" -> False
  |>, details], "RawJSON"];
D2Stop[code_Integer, label_String, details_: <||>] := (
  Print["ERROR: ", label];
  D2SaveStatus["Failed", Join[<|"Failure" -> label,
    "ExitCode" -> code|>, details]];
  Exit[code]
);
D2Text[expression_] := ToString[expression, InputForm];
D2Success[result_] := AssociationQ[result] &&
  Lookup[result, "Status", ""] === "Success";
D2SaveStatus["Started"];

If[Environment["T3_EXPERIMENTAL_GENERAL_QUADRATICS"] =!= "1" ||
   Environment["T3_EXPERIMENTAL_GENERAL_FERMIONS"] =!= "1",
  D2Stop[3, "Both general interaction flags must be enabled"]
];
If[!FileExistsQ[insertionPath], D2Stop[4, "Running insertion missing"]];
fileNames = {
  "eft1_after_F_realbasis_tree.wxf",
  "eft1_after_F_realbasis_loop.wxf",
  "eft1_after_F_realbasis_transition_tree.wxf",
  "eft1_after_F_realbasis_transition_full.wxf"
};
paths = FileNameJoin[{dataDir, #}] & /@ fileNames;
If[!TrueQ[And @@ (FileExistsQ /@ paths)],
  D2Stop[5, "Missing real-basis EFT1 WXF continuation",
    <|"MissingFiles" -> Pick[fileNames, Not /@ (FileExistsQ /@ paths)]|>]
];

Print["[D(-2) scalar threshold] Loading Matchete in a fresh kernel..."];
(* END_PREFLIGHT_scalar-real-singlet-profile *)
];
If[$T3ThresholdMode === "direct-self",
(* BEGIN_PREFLIGHT_direct-self *)
If[Length[args] =!= 3, Print["Usage: OUTPUT_DIR A|D|E m2|p0"]; Exit[2]];
out = ExpandFileName[args[[1]]];
family = ToUpperCase[args[[2]]];
alpha = Switch[args[[3]], "m2" | "-2", -2, "p0" | "0" | "+0", 0, _, 999];
If[!MemberQ[{"A", "D", "E"}, family] || !MemberQ[{-2, 0}, alpha],
  Print["ERROR: not one of the six self-bilinear T3 models"]; Exit[2]
];
If[Environment["T3_EXPERIMENTAL_GENERAL_FERMIONS"] =!= "1" ||
   Environment["T3_EXPERIMENTAL_GENERAL_QUARTICS"] =!= "1" ||
   Environment["T3_EXPERIMENTAL_GENERAL_QUADRATICS"] =!= "1",
  Print["ERROR: all three full-general flags required"]; Exit[2]
];
If[!DirectoryQ[out], CreateDirectory[out, CreateIntermediateDirectories -> True]];
printStatus[code_, msg_] := (Print["ERROR: ", msg]; Exit[code]);
(* END_PREFLIGHT_direct-self *)
];
(* Load Matchete before parsing the native calculation bodies below. *)
If[$T3ThresholdIsMixed,
(* BEGIN_T3ME_COMMON_LOAD *)
T3MECheckpoint["matchete-load-start"];
loadStatus=CheckAbort[Check[UsingFrontEnd[Needs["Matchete`"];True],$Failed],$Aborted];
T3MECheckpoint["matchete-load-returned"];
If[loadStatus =!= True,Print["Matchete package unavailable"];Exit[3]];
(* END_T3ME_COMMON_LOAD *)
];
If[$T3ThresholdMode === "native-soft",
t3stage = If[t3modelName === "D_-2", "D-rebuild-Matchete-physical-registry", "A-matchete-load"];
If[CheckAbort[UsingFrontEnd[Needs["Matchete`"]; True], $Aborted] =!= True,
  t3Stop[If[t3modelName === "D_-2", "Matchete could not be loaded for D(-2)", "Matchete could not be loaded"]]];
];
If[!$T3ThresholdIsMixed && $T3ThresholdMode =!= "native-soft",
(* Load native package before parsing any native calculation body. *)
If[$T3ThresholdMode === "fermion",
  Needs["Matchete`"];
  $T3ThresholdLoaded = True,
  $T3ThresholdLoaded = If[$T3ThresholdMode === "fermion-real-singlet",
    CheckAbort[Check[UsingFrontEnd[Needs["Matchete`"]; True], $Failed], $Aborted],
    CheckAbort[UsingFrontEnd[Needs["Matchete`"]; True], $Aborted]]
];
If[$T3ThresholdLoaded =!= True,
  Switch[$T3ThresholdMode,
    "direct-self", printStatus[3,"Matchete not loaded"],
    "fermion-real-singlet", Print["ERROR: Matchete load failed."]; Exit[4],
    "scalar-ordinary", T3Fail[5, "Matchete failed to load"],
    "scalar-real-singlet", D2Fail[6, "Matchete did not load"],
    "scalar-real-singlet-profile", D2Stop[6, "Matchete failed to load"],
    _, Exit[4]]
];
If[$T3ThresholdMode =!= "fermion",
  Get[FileNameJoin[{$T3ThresholdRoot, "..", "..", "Reports", "PhysicsNotation.wl"}]]];
Get[FileNameJoin[{$T3ThresholdRoot, "..", "model", "T3ModelCatalog.wl"}]];
Get[FileNameJoin[{$T3ThresholdRoot, "..", "model", "LagrangianBuilder.wl"}]];
Get[FileNameJoin[{$T3ThresholdRoot, "RunMatching.wl"}]];
Get[FileNameJoin[{$T3ThresholdRoot, "MassBasis.wl"}]];
];
If[$T3ThresholdIsMixed,
(* BEGIN_T3ME_COMMON_MODEL *)
Get[FileNameJoin[{scriptDir,"..", "model","T3ModelCatalog.wl"}]];
Get[FileNameJoin[{scriptDir,"..", "model","LagrangianBuilder.wl"}]];
model=T3ModelFromClass[class,-1];
T3MECheckpoint["source-files-loaded"];
If[model === $Failed, Print["Cannot construct original model"];Exit[3]];

(* END_T3ME_COMMON_MODEL *)
Get[FileNameJoin[{scriptDir,"MassBasis.wl"}]];
If[T3ScalarBasisKind[model]=!="mixed-complex",Print["Mixed basis incompatible with model"];Exit[3]];
];
Get[FileNameJoin[{$T3ThresholdRoot, "native", "scalar", "ComplexEigenstateChecks.wl"}]]; (* T3_INCLUDE native/scalar/ComplexEigenstateChecks.wl *)
Get[FileNameJoin[{$T3ThresholdRoot, "native", "fermion", "ComplexEigenstateMatching.wl"}]]; (* T3_INCLUDE native/fermion/ComplexEigenstateMatching.wl *)
Get[FileNameJoin[{$T3ThresholdRoot, "native", "scalar", "ComplexEigenstateMatching.wl"}]]; (* T3_INCLUDE native/scalar/ComplexEigenstateMatching.wl *)
If[$T3ThresholdIsMixed && MemberQ[$T3MEDiagnosticModes,matchingMode],
Get[FileNameJoin[{scriptDir,"..","..","validation","lagrangian","MixedThresholdDiagnostics.wl"}]];
Exit[0];
];
If[$T3ThresholdIsMixed,Exit[0]];
Get[FileNameJoin[{$T3ThresholdRoot, "native", "conditional", "PartialHardSoftMatching.wl"}]]; (* T3_INCLUDE native/conditional/PartialHardSoftMatching.wl *)
If[$T3ThresholdMode === "native-soft",Exit[5]];
Get[FileNameJoin[{$T3ThresholdRoot, "..", "..", "validation", "matching", "native", "DirectMassBasisReference.wl"}]]; (* T3_INCLUDE ../../validation/matching/native/DirectMassBasisReference.wl *)

Get[FileNameJoin[{$T3ThresholdRoot, "native", "fermion", "FermionMatching.wl"}]]; (* T3_INCLUDE native/fermion/FermionMatching.wl *)
Get[FileNameJoin[{$T3ThresholdRoot, "native", "fermion", "PhaseResolvedSinglet.wl"}]]; (* T3_INCLUDE native/fermion/PhaseResolvedSinglet.wl *)
Get[FileNameJoin[{$T3ThresholdRoot, "native", "scalar", "ScalarMatching.wl"}]]; (* T3_INCLUDE native/scalar/ScalarMatching.wl *)
Get[FileNameJoin[{$T3ThresholdRoot, "native", "scalar", "PhaseResolvedSinglet.wl"}]]; (* T3_INCLUDE native/scalar/PhaseResolvedSinglet.wl *)
Get[FileNameJoin[{$T3ThresholdRoot, "native", "conditional", "ScalarThresholdProfile.wl"}]]; (* T3_INCLUDE native/conditional/ScalarThresholdProfile.wl *)
