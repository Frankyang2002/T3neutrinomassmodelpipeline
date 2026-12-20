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
  Get[FileNameJoin[{$T3ThresholdRoot, "PhysicsNotation.wl"}]]];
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
If[$T3ThresholdIsMixed && $T3MEIsScalarMode,
(* BEGIN_T3ME_SCALAR_HELPERS *)
(* Fail-closed partition audit of the *saved* Matchete EOMEFT.  This does
   not modify the Lagrangian used for matching.  All partitions are defined
   on exact expanded terms, so their sum reconstructs the original EFT. *)
ClearAll[T3MEHermiticitySectorAudit, T3MEHermiticitySectorCheck];
T3MEHermiticitySectorCheck[expr_] := Module[{result, keys},
  result=CheckAbort[
    Quiet[CheckLagrangian[expr,DetailedOutput->True],
      {CheckLagrangian::Hermiticity}],$Aborted];
  keys={"Hermiticity","CanonicallyNormalized","HeavyMassBasis",
        "GaugeInvariant","AllObjectsDefined"};
  If[!AssociationQ[result],
    Return[<|"result"->ToString[Head[result],InputForm],
      "hermiticity"->"Unavailable"|>]];
  <|"result"->"DetailedCheckReturned", "hermiticity"->Lookup[result,"Hermiticity","Unavailable"],
    "canonically_normalized"->Lookup[result,"CanonicallyNormalized","Unavailable"],
    "heavy_mass_basis"->Lookup[result,"HeavyMassBasis","Unavailable"],
    "gauge_invariant"->Lookup[result,"GaugeInvariant","Unavailable"],
    "all_objects_defined"->Lookup[result,"AllObjectsDefined","Unavailable"]|>
];
T3MEHermiticitySectorAudit[eft_, dest_String] := Module[
 {expanded, terms, indexed, llss, quartics, rest, xx, yy, xy,
  qSelf, qPortal, groups, results=<||>, sector, testExpr, idx, text,
  audit, name, counts, originalCount, notHermitian, preview, failGroups,
  qLabels, qCouplingResults, qSelected,qOther,label},
 T3MECheckpoint["scalar-threshold-hermiticity-sector-audit-started"];
 expanded=Expand[eft];
 terms=If[Head[expanded]===Plus,List@@expanded,{expanded}];
 indexed=Map[Function[t,<|"term"->t,"text"->ToString[t,InputForm]|>],terms];
 llss=Select[indexed,StringContainsQ[#["text"],"GammaCC"]&];
 quartics=Select[indexed,Function[item,
   With[{st=item["text"]},
     !StringContainsQ[st,"GammaCC"] &&
     (StringContainsQ[st,"Field[NewScalarX, Scalar"] ||
      StringContainsQ[st,"Field[NewScalarY, Scalar"]) &&
     (StringCount[st,"Field[NewScalarX, Scalar"]+
      StringCount[st,"Field[NewScalarY, Scalar"]+
      StringCount[st,"Field[H, Scalar"])===4]]];
 rest=Select[indexed,Function[item,
   !MemberQ[llss,item] && !MemberQ[quartics,item]]];
 (* The XX, XY and YY sectors include each corresponding conjugate; this
    avoids treating one chirality in isolation as a Hermitian Lagrangian. *)
 xx=Select[llss,StringContainsQ[#["text"],"Field[NewScalarX, Scalar"] &&
   !StringContainsQ[#["text"],"Field[NewScalarY, Scalar"]&];
 yy=Select[llss,StringContainsQ[#["text"],"Field[NewScalarY, Scalar"] &&
   !StringContainsQ[#["text"],"Field[NewScalarX, Scalar"]&];
 xy=Select[llss,StringContainsQ[#["text"],"Field[NewScalarX, Scalar"] &&
   StringContainsQ[#["text"],"Field[NewScalarY, Scalar"]&];
 qSelf=Select[quartics,StringCount[#["text"],"Field[H, Scalar"]===0&];
 qPortal=Select[quartics,StringCount[#["text"],"Field[H, Scalar"]===2&];
 groups=<|
   "full_expanded"->indexed,
   "background_no_LLSS_or_BSM_quartics"->rest,
   "background_plus_all_LLSS"->Join[rest,llss],
   "background_plus_all_BSM_quartics"->Join[rest,quartics],
   "without_LLSS"->Join[rest,quartics],
   "without_BSM_quartics"->Join[rest,llss],
   "background_plus_XX_LLSS"->Join[rest,xx],
   "background_plus_XY_LLSS"->Join[rest,xy],
   "background_plus_YY_LLSS"->Join[rest,yy],
   "background_plus_scalar_self_quartics"->Join[rest,qSelf],
   "background_plus_Higgs_portal_quartics"->Join[rest,qPortal]
 |>;
 counts=<|"all_terms"->Length[indexed],"LLSS"->Length[llss],
   "BSM_quartics"->Length[quartics],"background"->Length[rest],
   "XX_LLSS"->Length[xx],"XY_LLSS"->Length[xy],
   "YY_LLSS"->Length[yy],"scalar_self_quartics"->Length[qSelf],
   "Higgs_portal_quartics"->Length[qPortal]|>;
 (* Do not silently classify away unrecognized LLSS/quartic sectors. *)
 If[Length[Join[llss,quartics,rest]] =!= Length[indexed],
   Return[<|"status"->"PartitionCountMismatch","counts"->counts|>]];
 Do[
   sector=groups[name];
   testExpr=If[sector==={},0,Total[sector[[All,"term"]]]];
   results[name]=Join[
     <|"term_count"->Length[sector]|>,
     T3MEHermiticitySectorCheck[testExpr]],
   {name,Keys[groups]}];
 (* Coupling-resolved test isolates which original scalar quartic label
    actually controls the failed Hermiticity check. These are pure diagnostic
    deletions, NEVER used as a matching Lagrangian. *)
 qLabels=Sort@DeleteDuplicates@Flatten[
   StringCases[#["text"],
     RegularExpression["Coupling\\[(lambda[A-Za-z0-9]+),"]->"$1"]& /@ qSelf];
 qCouplingResults=<||>;
 Do[
   qSelected=Select[qSelf,
     StringContainsQ[#["text"],"Coupling["<>label<>","]&];
   qOther=Select[qSelf,
     !StringContainsQ[#["text"],"Coupling["<>label<>","]&];
   If[qSelected =!= {},
     qCouplingResults[label]=<|
       "term_count"->Length[qSelected],
       "background_plus_coupling"->T3MEHermiticitySectorCheck[
         Total[Join[rest,qSelected][[All,"term"]]]]["hermiticity"],
       "background_plus_self_quartics_without_coupling"->
         T3MEHermiticitySectorCheck[
           Total[Join[rest,qOther][[All,"term"]]]]["hermiticity"]|>],
   {label,qLabels}];
 failGroups=Select[Keys[results],results[#]["hermiticity"]===False&];
 (* Only compact, bounded source excerpts. Never export the huge formatted
    Mathematica CheckLagrangian result or silently alter any operator. *)
 preview=AssociationMap[
   Function[k,Take[Map[StringTake[#["text"],UpTo[250]]&,
      If[k==="LLSS",llss,If[k==="BSM_quartics",quartics,rest]]],UpTo[3]]],
   {"LLSS","BSM_quartics","background"}];
 audit=<|
   "status"->"HermiticitySectorAuditCompletedNotMatching",
   "partition_conserves_exact_terms"->True,
   "counts"->counts,
   "sector_checks"->results,
   "scalar_self_quartic_coupling_isolation"->qCouplingResults,
   "sectors_failing_hermiticity"->failGroups,
   "sample_inputform_prefixes"->preview,
   "scalar_threshold_matching_performed"->False,
   "physical_sequential_C5_computed"->False|>;
 If[Quiet@Check[Export[dest,audit,"RawJSON"],$Failed]===$Failed,
   Return[<|"status"->"AuditExportFailed"|>]];
 T3MECheckpoint["scalar-threshold-hermiticity-sector-audit-returned"];
 Print["Scalar-threshold Hermiticity sector audit: ",
   ToString[<|"counts"->counts,"failing_sectors"->failGroups|>,InputForm]];
 Print["Scalar-threshold self-quartic coupling isolation: ",
   ToString[qCouplingResults,InputForm]];
 audit
];


(* Strictly identify the quartic-only spectator sector at this specific
   1-loop LLHH boundary, without redefining couplings or editing the
   original saved canonical tree. Every original term must belong to either
   the retained or excluded multiset. Exactly 122 spectator scalar self
   quartics are expected for B_-1 and C_-1; unexpected structures abort. *)
ClearAll[T3MELeadingC5OneLoopProjection];
T3MELeadingC5OneLoopProjection[eft_] := Module[
 {expanded, terms, records, spectator, kept, majors, higgsQuartics,
  background, rest, expr, total, retCount, expCount, sourceHashes},
 expanded=Expand[eft];
 terms=If[Head[expanded]===Plus,List@@expanded,{expanded}];
 records=Map[<|"term"->#,"text"->ToString[#,InputForm]|>&,terms];
 spectator=Select[records, Function[item,
   With[{text=item["text"]},
    !StringContainsQ[text,"GammaCC"] &&
    StringCount[text,"Field[H, Scalar"]===0 &&
    (StringCount[text,"Field[NewScalarX, Scalar"]+
     StringCount[text,"Field[NewScalarY, Scalar"])===4]]];
 kept=Select[records,!MemberQ[spectator,#]&];
 majors=Select[kept,StringContainsQ[#["text"],"GammaCC"]&];
 higgsQuartics=Select[kept,Function[item,
   With[{text=item["text"]},
    !StringContainsQ[text,"GammaCC"] &&
    StringCount[text,"Field[H, Scalar"]===2 &&
    (StringCount[text,"Field[NewScalarX, Scalar"]+
     StringCount[text,"Field[NewScalarY, Scalar"])===2]]];
 background=Select[kept,Function[item,
   !MemberQ[majors,item] && !MemberQ[higgsQuartics,item]]];
 expCount=If[modelName==="B_-1",20,24];
 retCount=Length[kept];
 expr=Total[kept[[All,"term"]]];
 If[Length[spectator]=!=122 || Length[majors]=!=expCount ||
    Length[higgsQuartics]=!=52 || Length[background]=!=21 ||
    retCount=!=21+52+expCount ||
    Length[spectator]+retCount=!=Length[terms] ||
    !TrueQ[Expand[Total[terms]-Total[spectator[[All,"term"]]]-expr]===0] ||
    FreeQ[expr,GammaCC] || FreeQ[expr,lambdaT3],
   Return[<|"status"->"RejectedUnexpectedOperatorInventory",
     "saved_term_count"->Length[terms],
     "excluded_count"->Length[spectator],"kept_count"->retCount,
     "LLSS_count"->Length[majors],"Higgs_quartic_count"->Length[higgsQuartics],
     "background_count"->Length[background]|>]];
 <|"status"->"ExactLeadingC5OperatorPartition",
   "original_saved_tree_unchanged"->True,
   "saved_term_count"->Length[terms],
   "excluded_count"->Length[spectator],
   "kept_count"->retCount,
   "LLSS_count"->Length[majors],
   "Higgs_quartic_count"->Length[higgsQuartics],
   "background_count"->Length[background],
   "candidate"->expr|>
];

(* Verify a possible loss of Hermitian representation at the F-first EOMEFT
   handoff.  At tree level through dimension five, F exchange creates LLSS;
   the renormalizable scalar interactions themselves are already present in
   the independently validated UV mass-eigenfield Lagrangian. Rebuild those
   interactions from the same native SU(2) source, but only permit replacing
   EOMEFT if their sum with the EXACT saved LLSS equals EOMEFT algebraically.
   This is an equality gate, not a projection onto a Hermitian subspace. *)
(* END_T3ME_SCALAR_HELPERS *)
];
If[$T3ThresholdIsMixed && $T3MEIsMassMode,
(* BEGIN_T3ME_MASS_BODY *)
T3MEPerform[] := Module[
 {built, sourceInt, extraQ, originals, oldPresent, status, b1, b2,
  removeA, removeB, xstatus, ystatus, free, rotated, lag, check,
  detailed, heavy, fullCount, baselineNames, oldYukawas, results, extraSymbols, extrasPresent,
  missingExtra, spurionStatus, missingSpurions, failureDetail, topoParts, nativeTopology, nonTopologyRotated, topoInventory,
  portalParts, nativeH2, otherRotated, portalsRotated, scalarParts, nativeS2, scalarRotated, yukawaParts,
  nativeY2, y1Parts, nativeY1, extraParts, nativeExtra, extraRotated, matchingSource, matchingResult,
  extraction, matchedEFT, symbolicPath, eftPath, extractionStatus, rawCoefficient, transitionEOM, transitionPath,
  terms, llssTerms, llss, llssPath, xPresent, yPresent, fAbsent, xLLSS,
  yLLSS, oneLoopMatchingResult, oneLoopMatchedEFT, loopDifference, loopTerms, hardCandidates, hardRaw, hardPath,
  oneLoopEFTPath, oneLoopCorrectionPath, loopText, hardText, hasLoopHbar, fLoopAbsent, xLoopPresent, yLoopPresent,
  hardFAbsent},
 If[!MatchQ[$FrontEnd,_FrontEndObject],
   T3MEFail["FrontEndUnavailable"]];
 If[Environment["T3_EXPERIMENTAL_GENERAL_QUARTICS"] === "1",
   T3MEFail["DuplicateExperimentalQuarticsOptIn"]];
 T3MECheckpoint["baseline-build-started"];
 built=BuildT3Lagrangian[model];
 If[!AssociationQ[built] || built["Status"] =!= "Success",
   T3MEFail["OriginalT3BaselineInvalid"]];
 baselineNames=built["AllowedInteractions"];
 If[Length[baselineNames] =!= 11 ||
    Count[baselineNames,_?(StringStartsQ[#,"Yukawa"]&)] =!= 2,
   T3MEFail["OriginalT3BaselineVertexInventoryChanged",
     ToString[baselineNames,InputForm]]];
 T3MECheckpoint["extra-quartic-generation-started"];
 extraQ = T3ExtendedBuildExtraQuarticCandidates[model];
 If[!ListQ[extraQ] || Length[extraQ] =!= 7 ||
    Length[DeleteDuplicates[Lookup[extraQ,"Name",{}]]] =!= 7,
   T3MEFail["SevenSourceQuarticsNotGenerated"]];
 originals=Join[
   (<|"name"->#,"class"->"Baseline"|>& /@ baselineNames),
   (<|"name"->#["Name"],"class"->"AdditionalQuartic"|>& /@ extraQ)
 ];
 T3MECheckpoint["original-interaction-assembly-started"];
 sourceInt = Expand[built["LInt"] + Total[Lookup[extraQ,"Expression",{}]]] // RelabelIndices;
 If[T3MEOldFieldsAbsentQ[sourceInt],
   T3MEFail["OriginalScalarLabelsAbsentInInternalSource",
     ToString[T3MEScalarSignatureReport[sourceInt], InputForm]]];
 extraSymbols = Table[
   Symbol["lambdaT3ExtraQ" <> StringJoin[ToString /@ extraQ[[k,"Counts"]]] <>
          "I" <> Last[StringSplit[extraQ[[k,"Name"]],"_"]]],
   {k,Length[extraQ]}];
 missingExtra = Select[extraSymbols,
   !TrueQ[T3MECouplingPresentQ[sourceInt, #]] &];
 If[Length[DeleteDuplicates[extraSymbols]] =!= 7 || missingExtra =!= {},
   Print["Missing additional Matchete Coupling labels: ",
     ToString[missingExtra, InputForm]];
   Print["Observed source internal signatures: ",
     ToString[T3MEScalarSignatureReport[sourceInt], InputForm]];
   T3MEFail["AdditionalQuarticCouplingsAbsentInOriginalSource",
     ToString[missingExtra, InputForm]]];
 oldYukawas = T3MECouplingPresentQ[sourceInt,y1] &&
             T3MECouplingPresentQ[sourceInt,y2];
 If[!oldYukawas,T3MEFail["OriginalYukawaVerticesMissing"]];

 (* Define the CG intertwiners BEFORE deregistering original field labels;
    they depend only on the already registered SU(2) representation. *)
 Print["Internalized-source representative objects: ",
   ToString[T3MEScalarSignatureReport[sourceInt], InputForm]];
 T3MECheckpoint["bridge-barred-started"];
 b1=T3MEBridge[True,T3MEBridgeBB];
 T3MECheckpoint["bridge-unbarred-started"];
 b2=T3MEBridge[False,T3MEBridgeUU];
 If[!AssociationQ[b1] || !AssociationQ[b2],
   T3MEFail["NativeSU2PseudorealBridgeFailed"]];

 (* F remains Heavy; select the eigen-doublet designation for the requested boundary. *)
 T3MECheckpoint["remove-old-scalar-1-started"];
 removeA=Quiet@Check[RemoveField[NewScalar1];True,$Failed];
 T3MECheckpoint["remove-old-scalar-2-started"];
 removeB=Quiet@Check[RemoveField[NewScalar2];True,$Failed];
 If[removeA =!= True || removeB =!= True,
   T3MEFail["OriginalScalarDeregistrationFailed"]];
 T3MECheckpoint["register-mixing-spurions-started"];
 spurionStatus = T3MEDefineMixingSpurions[];
 If[spurionStatus =!= True,
   T3MEFail["SymbolicMixingSpurionRegistrationFailed"]];
 If[fermionFirst,
 T3MECheckpoint["register-light-X-for-fermion-first-started"];
 xstatus=Check[
   DefineField[NewScalarX,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Light,MSX}];True,
   $Failed];
 T3MECheckpoint["register-light-Y-for-fermion-first-started"];
 ystatus=Check[
   DefineField[NewScalarY,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Light,MSY}];True,
   $Failed];
 If[xstatus =!= True || ystatus =!= True,
   T3MEFail["LightMassEigenfieldRegistrationFailed"]];
 T3MECheckpoint["fermion-heavy-two-scalars-light-FreeLag-started"]; Null,
 T3MECheckpoint["register-heavy-X-started"];
 xstatus=Check[
   DefineField[NewScalarX,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Heavy,MSX}];True,
   $Failed];
 T3MECheckpoint["register-heavy-Y-started"];
 ystatus=Check[
   DefineField[NewScalarY,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Heavy,MSY}];True,
   $Failed];
 If[xstatus =!= True || ystatus =!= True,
   T3MEFail["HeavyMassEigenfieldRegistrationFailed"]];
 T3MECheckpoint["diagonal-FreeLag-started"]; Null
 ];
 free=Quiet@Check[FreeLag[NewFermion,NewScalarX,NewScalarY],$Failed];
 If[free === $Failed,T3MEFail["DiagonalFreeLagFailed"]];
 T3MECheckpoint["native-topology-basis-started"];
 topoParts = T3MESeparateOriginalTopology[sourceInt];
 If[!AssociationQ[topoParts],
   T3MEFail["OriginalTopologyOperatorSeparationFailed"]];
 nativeTopology = T3MEBuildNativeTopology[];
 If[!AssociationQ[nativeTopology] ||
    !TrueQ[nativeTopology["OriginalTimesEpsilonTensorExact"]] ||
    !TrueQ[nativeTopology["SymmetricMassScalarCG"]],
   T3MEFail["NativeTopologyTensorConstructionFailed"]];
 T3MECheckpoint["native-H2-portals-started"];
 portalParts=T3MESeparateOriginalH2Portals[topoParts["RemainingInteractions"]];
 If[!AssociationQ[portalParts],
   T3MEFail["OriginalH2PortalSeparationFailed"]];
 nativeH2=T3MEBuildNativeH2Portals[];
 If[!AssociationQ[nativeH2] ||
    !TrueQ[nativeH2["ExactTensorProjectionVerified"]],
   T3MEFail["NativeH2PortalTensorConstructionFailed"]];
 T3MECheckpoint["native-S2-scalar-quartics-started"];
 scalarParts=T3MESeparateOriginalS2ScalarQuartics[
   portalParts["RemainingInteractions"]];
 If[!AssociationQ[scalarParts],
   T3MEFail["OriginalS2ScalarQuarticSeparationFailed"]];
 nativeS2=T3MEBuildNativeS2ScalarQuartics[];
 If[!AssociationQ[nativeS2] ||
    !TrueQ[nativeS2["CrossScalar"]["ExactTensorProjectionVerified"]] ||
    !TrueQ[nativeS2["S2Self"]["ExactTensorProjectionVerified"]],
   T3MEFail["NativeS2ScalarQuarticTensorConstructionFailed"]];
 T3MECheckpoint["native-Yukawa2-basis-started"];
 yukawaParts=T3MESeparateOriginalYukawa2[
   scalarParts["RemainingInteractions"]];
 If[!AssociationQ[yukawaParts],
   T3MEFail["OriginalYukawa2SeparationFailed"]];
 nativeY2=T3MEBuildNativeYukawa2[model];
 If[!AssociationQ[nativeY2] ||
    !TrueQ[nativeY2["ExactTensorProjectionVerified"]] ||
    nativeY2["OldInvariantCount"] =!= 1 ||
    nativeY2["NewInvariantCount"] =!= 1,
   T3MEFail["NativeYukawa2TensorConstructionFailed"]];
 T3MECheckpoint["native-Yukawa1-basis-started"];
 y1Parts=T3MESeparateOriginalYukawa1[yukawaParts["RemainingInteractions"]];
 If[!AssociationQ[y1Parts],
   T3MEFail["OriginalYukawa1SeparationFailed"]];
 nativeY1=T3MEBuildNativeYukawa1[model];
 If[!AssociationQ[nativeY1] ||
    !TrueQ[nativeY1["ExactTensorProjectionVerified"]] ||
    nativeY1["OldInvariantCount"] =!= 1 ||
    nativeY1["NewInvariantCount"] =!= 1,
   T3MEFail["NativeYukawa1TensorConstructionFailed"]];
 T3MECheckpoint["native-extra-quartics-started"];
 extraParts=T3MESeparateOriginalExtraQuartics[
   y1Parts["RemainingInteractions"],extraSymbols];
 If[!AssociationQ[extraParts],
   T3MEFail["OriginalExtraQuarticSeparationFailed"]];
 nativeExtra=T3MEBuildNativeExtraQuartics[model,extraQ];
 If[!AssociationQ[nativeExtra] ||
    !TrueQ[nativeExtra["AllProjectedTensorsInvariant"]] ||
    nativeExtra["SourceOperatorCount"] =!= 7 ||
    nativeExtra["RecoupledOperatorCount"] =!= 7,
   T3MEFail["NativeExtraQuarticTensorConstructionFailed"]];
 T3MECheckpoint["rotate-original-interactions-started"];
 otherRotated=T3MERotateInteraction[extraParts["RemainingInteractions"]];
 If[otherRotated === $Failed,
   T3MEFail["OriginalScalarFieldsRemainAfterRotation"]];
 portalsRotated=Total[Values[nativeH2["Expressions"]]];
 scalarRotated=Total[Values[nativeS2["Expressions"]]];
 extraRotated=Total[Values[nativeExtra["Expressions"]]];
 rotated=Expand[otherRotated+portalsRotated+scalarRotated+extraRotated+
    nativeTopology["Expression"]+nativeY2["Expression"]+
    nativeY1["Expression"]]
   // RelabelIndices;
 If[rotated === $Failed, T3MEFail["OriginalScalarFieldsRemainAfterRotation"]];
 oldPresent=!T3MEOldFieldsAbsentQ[rotated];
 If[oldPresent,T3MEFail["OriginalScalarFieldsRemain"]];
 If[!T3MECouplingPresentQ[rotated,y1] ||
    !T3MECouplingPresentQ[rotated,y2],
   T3MEFail["TransformedYukawaVertexMissing"]];
 missingSpurions = Select[{T3MEU11,T3MEU12,T3MEU21,T3MEU22},
   !TrueQ[T3MECouplingPresentQ[rotated,#]] &];
 If[missingSpurions =!= {},
   T3MEFail["MixingSpurionsMissingAfterRotation",
     ToString[missingSpurions,InputForm]]];
 extrasPresent = And @@ (T3MECouplingPresentQ[rotated,#] & /@ extraSymbols);
 If[!extrasPresent || !T3MECouplingPresentQ[rotated,lambdaT3],
   T3MEFail["TransformedQuarticVertexMissing"]];
 T3MECheckpoint["assemble-eigenstate-Lagrangian-started"];
 lag=(built["LSM"] + free + rotated) // Expand // RelabelIndices;
 If[!T3MEOldFieldsAbsentQ[lag],
   T3MEFail["OldScalarFieldInFinalLagrangian"]];
 T3MECheckpoint["final-index-preflight-started"];
 If[!TrueQ[T3MENewScalarIndexAudit[lag]] ||
    !TrueQ[T3MEBridgeIndicesTypedQ[lag]],
   T3MEFail["FinalEigenstateTensorIndexPreflightFailed"]];
 Print["T3ME representative final eigenfield internal objects: ",
   ToString[Take[DeleteDuplicates @ Cases[lag,
      f : HoldPattern[Field[NewScalarX | NewScalarY, ___]] :>
        ToString[f, InputForm], {0, Infinity}], UpTo[4]], InputForm]];

 If[fermionFirst,
 T3MECheckpoint["fermion-first-ordinary-CheckLagrangian-started"];
 check=CheckAbort[CheckLagrangian[lag],$Aborted];
 T3MECheckpoint["fermion-first-detailed-CheckLagrangian-started"];
 detailed=CheckAbort[CheckLagrangian[lag,DetailedOutput->True],$Aborted];
 heavy=AssociationQ[detailed] && TrueQ[Lookup[detailed,"HeavyMassBasis",False]];
 T3MECheckpoint["fermion-first-lagrangian-checks-returned"];
 If[!TrueQ[check] || !heavy,
   Print["F-first light-scalar CheckLagrangian: ",InputForm[check]];
   Print["F-first detailed result: ",ToString[detailed,InputForm]];
   T3MEFail["FermionFirstLightScalarLagrangianCheckFailed"]];

 (* The first EFT matching threshold must integrate out ONLY the fermion.
    NewScalarX and NewScalarY are registered Light above, never Heavy.
    Do not integrate out the scalars or insert the previously obtained
    all-heavy one-loop C5 into this intermediate EFT. *)
 T3MECheckpoint["fermion-first-production-Match-loader-started"];
 matchingSource=FileNameJoin[{scriptDir,"RunMatching.wl"}];
 If[!FileExistsQ[matchingSource],
   T3MEFail["MatchingFunctionsMissing",matchingSource]];
 Get[matchingSource];
 If[!TrueQ[Length[DownValues[RunT3Matching]]>0],
   T3MEFail["RunT3MatchingUnavailable"]];
 T3MECheckpoint["fermion-first-tree-Match-started"];
 matchingResult=CheckAbort[RunT3Matching[lag,5,0],$Aborted];
 T3MECheckpoint["fermion-first-tree-Match-returned"];
 If[!AssociationQ[matchingResult] ||
    Lookup[matchingResult,"Status",""] =!= "Success" ||
    !KeyExistsQ[matchingResult,"MatchedEFT"] ||
    (matchingMode === "fermion-tree" && !KeyExistsQ[matchingResult,"EOMEFT"]),
   Print["F-first matching status: ",
     ToString[If[AssociationQ[matchingResult],
       KeyDrop[matchingResult,{"RawEFT","GreenEFT","EOMEFT","LoopEFT","MatchedEFT"}],
       matchingResult],InputForm]];
   T3MEFail["FermionFirstTreeMatchingFailed",
     ToString[If[AssociationQ[matchingResult],
       Lookup[matchingResult,"Status","Unknown"],matchingResult],InputForm]]];
 matchedEFT=matchingResult["MatchedEFT"];
 If[matchingMode === "fermion-tree",
 (* The production sequential-matching handoff is EOMEFT, NOT MatchedEFT.
    MatchedEFT expands effective couplings after the EOM field redefinitions;
    reusing it at a later threshold can spoil canonical mass/kinetic terms.
    Keep MatchedEFT exports unchanged for existing numerical diagnostics. *)
 transitionEOM=matchingResult["EOMEFT"];
 If[transitionEOM === $Failed || transitionEOM === $Aborted ||
    FreeQ[transitionEOM,Verbatim[NewScalarX],{0,Infinity}] ||
    FreeQ[transitionEOM,Verbatim[NewScalarY],{0,Infinity}] ||
    !FreeQ[transitionEOM,Verbatim[NewFermion],{0,Infinity}] ||
    FreeQ[transitionEOM,GammaCC],
   T3MEFail["FermionFirstEOMTransitionInvalid"]];
 transitionPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_eft1_transition_eom.inputform.txt"}];
 If[Quiet@Check[Export[transitionPath,
     ToString[InputForm[transitionEOM]],"Text"],$Failed]===$Failed,
   T3MEFail["EFT1EOMTransitionExportFailed"]];
 T3MECheckpoint["fermion-first-canonical-EOMEFT-handoff-exported"]; Null
 ];
 eftPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_eft1_tree.inputform.txt"}];
 If[Quiet@Check[Export[eftPath,ToString[InputForm[matchedEFT]],"Text"],$Failed]===$Failed,
   T3MEFail["EFT1TreeExportFailed"]];
 (* Textual diagnostics intentionally follow the existing
    RunMatching.wl EFT1 Wilson seed extractor: Matchete packages internal
    GammaCC/Field symbols in contexts not safely matched by simple global
    Wolfram patterns. Select the dimension-five LLSS sector conservatively. *)
 terms=With[{expanded=Expand[matchedEFT]},
   If[Head[expanded]===Plus,List@@expanded,{expanded}]];
 llssTerms=Select[terms,Function[term,
   Module[{s=ToString[InputForm[term]]},
     StringContainsQ[s,"GammaCC"] &&
     (StringContainsQ[s,"Field[NewScalarX"] ||
      StringContainsQ[s,"Field[NewScalarY"])]]];
 llss=If[llssTerms==={},0,Total[llssTerms]];
 llssPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_llss_tree.inputform.txt"}];
 If[Quiet@Check[Export[llssPath,ToString[InputForm[llss]],"Text"],$Failed]===$Failed,
   T3MEFail["EFT1LLSSExportFailed"]];
 T3MECheckpoint["fermion-first-LLSS-sector-extracted"];
 xPresent=!FreeQ[matchedEFT,Verbatim[NewScalarX],{0,Infinity}];
 yPresent=!FreeQ[matchedEFT,Verbatim[NewScalarY],{0,Infinity}];
 fAbsent=FreeQ[matchedEFT,Verbatim[NewFermion],{0,Infinity}];
 xLLSS=AnyTrue[llssTerms,StringContainsQ[ToString[InputForm[#]],"Field[NewScalarX"]&];
 yLLSS=AnyTrue[llssTerms,StringContainsQ[ToString[InputForm[#]],"Field[NewScalarY"]&];
 If[Length[llssTerms]<1 || !xPresent || !yPresent || !fAbsent || !xLLSS || !yLLSS,
   Print["EFT1 LLSS diagnostics: ",InputForm[<|
       "llss_terms"->Length[llssTerms],"X"->xPresent,
       "Y"->yPresent,"F_absent"->fAbsent,
       "X_LLSS"->xLLSS,"Y_LLSS"->yLLSS|>]];
   Return[<|
     "status"->"FermionFirstTreeMatchedButLLSSInventoryIncomplete",
     "model"->modelName,"tree_matching_completed"->True,
     "light_scalar_fields"->{"NewScalarX","NewScalarY"},
     "matched_eft_file"->FileNameTake[eftPath],
     "llss_inputform_file"->FileNameTake[llssPath],
     "llss_term_count"->Length[llssTerms],
     "fermion_field_absent"->fAbsent,
     "x_scalar_present"->xPresent,"y_scalar_present"->yPresent,
     "physical_C5_computed"->False,"sequential_EFT1_completed"->False|>]];
 T3MECheckpoint["fermion-first-LLSS-tree-success"];
 If[matchingMode === "fermion-tree",
   Return[
 <|
   "format"->"t3-mass-eigen-fermion-first-eft1-tree-v1",
   "status"->"FermionFirstTreeLLSSExtractedNotSequentialEFT1",
   "model"->modelName,
   "matching_approach"->"FermionFirstTreeOnlyScalarsRemainLight",
   "matching_EFT_order"->5,"matching_loop_order"->0,
   "mass_basis_ordinary_check_passed"->True,
   "fermion_heavy_mass_basis_detailed_check_passed"->True,
   "source_quartic_count"->17,"source_yukawa_count"->2,
   "scalar_light_fields"->{"NewScalarX","NewScalarY"},
   "integrated_heavy_fields"->{"NewFermion"},
   "tree_matching_completed"->True,
   "fermion_field_absent"->fAbsent,
   "x_scalar_present"->xPresent,"y_scalar_present"->yPresent,
   "llss_contains_x"->xLLSS,"llss_contains_y"->yLLSS,
   "llss_term_count"->Length[llssTerms],
   "matched_eft_file"->FileNameTake[eftPath],
   "transition_eom_eft1_file"->FileNameTake[transitionPath],
   "transition_representation"->"EOMEFT",
   "llss_inputform_file"->FileNameTake[llssPath],
   "numerical_U_parameters"->T3MEMixingSpurionNumericalMap[],
   "eft1_rge_performed"->False,
   "scalar_threshold_matching_performed"->False,
   "one_loop_hard_fermion_matching_performed"->False,
   "physical_C5_computed"->False,
   "sequential_EFT1_completed"->False,
   "physical_matching_performed"->False,
   "matchete_rgbeta_quartic_normalization_certified"->False
 |>
   ]
 ];

 (* Both calls act on the SAME original tree-level UV Lagrangian. Their
    subtraction removes the O(hbar^0) matched EFT without introducing
    loop-order contamination from an already loop-corrected input. This
    follows RunSequentialT3Matching's first-threshold subtraction. *)
 T3MECheckpoint["fermion-first-one-loop-Match-started"];
 oneLoopMatchingResult=CheckAbort[RunT3Matching[lag,5,1],$Aborted];
 T3MECheckpoint["fermion-first-one-loop-Match-returned"];
 If[!AssociationQ[oneLoopMatchingResult] ||
    Lookup[oneLoopMatchingResult,"Status",""] =!= "Success" ||
    !KeyExistsQ[oneLoopMatchingResult,"MatchedEFT"],
   Print["F-first one-loop matching result: ",
     ToString[If[AssociationQ[oneLoopMatchingResult],
       KeyDrop[oneLoopMatchingResult,{"RawEFT","GreenEFT","EOMEFT","LoopEFT","MatchedEFT"}],
       oneLoopMatchingResult],InputForm]];
   T3MEFail["FermionFirstOneLoopMatchingFailed",
     ToString[If[AssociationQ[oneLoopMatchingResult],
       Lookup[oneLoopMatchingResult,"Status","Unknown"],oneLoopMatchingResult],InputForm]]];
 oneLoopMatchedEFT=oneLoopMatchingResult["MatchedEFT"];
 T3MECheckpoint["fermion-first-one-loop-EFT-difference-started"];
 loopDifference=Expand[oneLoopMatchedEFT-matchedEFT];
 loopText=ToString[InputForm[loopDifference]];
 hasLoopHbar=StringContainsQ[loopText,"hbar"];
 fLoopAbsent=!StringContainsQ[loopText,"Field[NewFermion"];
 xLoopPresent=StringContainsQ[loopText,"Field[NewScalarX"];
 yLoopPresent=StringContainsQ[loopText,"Field[NewScalarY"];
 If[loopDifference === 0 || !hasLoopHbar || !fLoopAbsent,
   Print["F-first loop-difference diagnostics: ",InputForm[<|
     "nonzero"->(loopDifference=!=0),"has_hbar"->hasLoopHbar,
     "no_fermion_field"->fLoopAbsent|>]];
   T3MEFail["FermionFirstOneLoopDifferenceInvalid"]];
 oneLoopEFTPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_eft1_tree_plus_loop.inputform.txt"}];
 oneLoopCorrectionPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_eft1_one_loop_correction.inputform.txt"}];
 If[Quiet@Check[Export[oneLoopEFTPath,
      ToString[InputForm[oneLoopMatchedEFT]],"Text"],$Failed]===$Failed ||
    Quiet@Check[Export[oneLoopCorrectionPath,loopText,"Text"],$Failed]===$Failed,
   T3MEFail["FermionFirstOneLoopEFTExportFailed"]];

 (* Only report a raw operator SECTOR. Do not strip fields, assert a
    physical coefficient or drop divergent poles: the hard coefficient
    requires separate renormalization, flavour and MSbar checks. Since
    gamma-CC Matchete expressions may contain additional loop structures,
    insist on two Higgs legs and no external light scalar legs. *)
 loopTerms=With[{expanded=Expand[loopDifference]},
   If[Head[expanded]===Plus,List@@expanded,{expanded}]];
 hardCandidates=Select[loopTerms,Function[term,
   Module[{s=ToString[InputForm[term]]},
     StringContainsQ[s,"GammaCC"] &&
     StringCount[s,"Field[H,"]>=2 &&
     !StringContainsQ[s,"Field[NewScalarX"] &&
     !StringContainsQ[s,"Field[NewScalarY"] &&
     !StringContainsQ[s,"Field[NewFermion"]]]];
 hardRaw=If[hardCandidates==={},0,Total[hardCandidates]];
 hardText=ToString[InputForm[hardRaw]];
 hardFAbsent=!StringContainsQ[hardText,"Field[NewFermion"];
 hardPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_raw_hard_llhh_sector.inputform.txt"}];
 If[Quiet@Check[Export[hardPath,hardText,"Text"],$Failed]===$Failed || !hardFAbsent,
   T3MEFail["FermionFirstRawHardSectorExportFailed"]];
 T3MECheckpoint["fermion-first-one-loop-sector-extracted"];
 Print["F-first ONE-LOOP EFT1: LLSS tree terms=",Length[llssTerms],
   "; loop-difference terms=",Length[loopTerms],
   "; raw hard LLHH candidates=",Length[hardCandidates],
   "; hbar=",hasLoopHbar];
 <|
   "format"->"t3-mass-eigen-fermion-first-eft1-oneloop-v1",
   "status"->"FermionFirstOneLoopRawSectorsExtractedNotRenormalized",
   "model"->modelName,
   "matching_approach"->"FermionFirstTreeAndOneLoopScalarsRemainLight",
   "matching_EFT_order"->5,"matching_loop_order"->1,
   "mass_basis_ordinary_check_passed"->True,
   "fermion_heavy_mass_basis_detailed_check_passed"->True,
   "source_quartic_count"->17,"source_yukawa_count"->2,
   "scalar_light_fields"->{"NewScalarX","NewScalarY"},
   "integrated_heavy_fields"->{"NewFermion"},
   "tree_matching_completed"->True,
   "fermion_field_absent"->fAbsent,
   "x_scalar_present"->xPresent,"y_scalar_present"->yPresent,
   "llss_contains_x"->xLLSS,"llss_contains_y"->yLLSS,
   "llss_term_count"->Length[llssTerms],
   "matched_eft_file"->FileNameTake[eftPath],
   "llss_inputform_file"->FileNameTake[llssPath],
   "one_loop_matched_eft_file"->FileNameTake[oneLoopEFTPath],
   "one_loop_difference_file"->FileNameTake[oneLoopCorrectionPath],
   "raw_hard_llhh_file"->FileNameTake[hardPath],
   "one_loop_matching_completed"->True,
   "loop_difference_hbar_present"->hasLoopHbar,
   "loop_difference_fermion_absent"->fLoopAbsent,
   "loop_difference_term_count"->Length[loopTerms],
   "raw_hard_llhh_candidate_term_count"->Length[hardCandidates],
   "raw_hard_llhh_no_fermion_field"->hardFAbsent,
   "raw_hard_llhh_scheme_renormalized"->False,
   "raw_hard_llhh_pole_rge_certified"->False,
   "numerical_U_parameters"->T3MEMixingSpurionNumericalMap[],
   "eft1_rge_performed"->False,
   "scalar_threshold_matching_performed"->False,
   "one_loop_hard_fermion_matching_performed"->False,
   "physical_C5_computed"->False,
   "sequential_EFT1_completed"->False,
   "physical_matching_performed"->False,
   "matchete_rgbeta_quartic_normalization_certified"->False
 |>,
 T3MECheckpoint["ordinary-CheckLagrangian-started"];
 check=CheckAbort[CheckLagrangian[lag],$Aborted];
 T3MECheckpoint["detailed-CheckLagrangian-started"];
 detailed=CheckAbort[CheckLagrangian[lag,DetailedOutput->True],$Aborted];
 heavy=AssociationQ[detailed] &&
   TrueQ[Lookup[detailed,"HeavyMassBasis",False]];
 fullCount=Length[extraQ]+Length[baselineNames];
 results=<|
  "format"->"t3-matchete-native-heavy-mass-eigenbasis-v1",
  "model"->modelName,
  "mass_basis_ordinary_check_passed"->TrueQ[check],
  "heavy_mass_basis_detailed_check_passed"->heavy,
  "all_old_scalar_fields_removed"->True,
  "all_17_quartics_present"->True,
  "both_yukawa_interactions_present"->True,
  "source_baseline_interactions"->Length[baselineNames],
  "source_extra_quartics"->Length[extraQ],
  "source_new_interaction_count"->fullCount,
  "matchete_rotation_uses_exact_symbolic_spurions"->True,
  "rotation_spurion_values_from_numerical_U"->T3MEMixingSpurionNumericalMap[],
  "source_interactions"->originals,
  "diagonal_heavy_fields"->{"NewScalarX","NewScalarY"},
  "epsilon_bridge_BB"->b1,
  "epsilon_bridge_UU"->b2,
  "native_topology_epsilon_tensor"->KeyDrop[nativeTopology,{"Expression"}],
  "native_H2_portal_epsilon_tensors"->KeyDrop[nativeH2,{"Expressions"}],
  "native_cross_scalar_epsilon_tensors"->nativeS2["CrossScalar"],
  "native_S2_self_epsilon_tensor"->nativeS2["S2Self"],
  "native_yukawa2_epsilon_tensor"->KeyDrop[nativeY2,{"Expression"}],
  "native_yukawa1_tensor"->KeyDrop[nativeY1,{"Expression"}],
  "native_additional_quartic_tensors"->KeyDrop[nativeExtra,{"Expressions"}],
  "input_unitarity_error"->unitarityError,
  "input_diagonalization_error_gev2"->massError,
  "matching_to_two_scalar_thresholds_performed"->False,
  "physical_matching_performed"->False,
  "component_basis_map_certified"->False,
  "matchete_rgbeta_quartic_normalization_certified"->False
 |>;
 T3MECheckpoint["both-Matchete-checks-returned"];
 If[!TrueQ[check] || !heavy,
   Print["Native mass eigenbasis CheckLagrangian failed: ",InputForm[check]];
   Print["Native detailed diagnostics: ",ToString[detailed,InputForm]];
   failureDetail = T3MEIsolateNonInvariantSource[
     built, free, extraQ, nativeTopology["Expression"], nativeH2,
     nativeS2,nativeY2,nativeY1,nativeExtra];
   Return[Join[results,<|"status"->"NativeHeavyMassBasisCheckFailed",
       "diagnostic"->ToString[detailed,InputForm],
       "isolated_source_failure"->failureDetail|>]]];
 T3MECheckpoint["complete-valid-eigenbasis"];
 If[matchingMode === "basis",
   Return[Join[results,<|"status"->
      "MatcheteMassEigenHeavyBasisPassedPhysicalMatchingNotPerformed"|>]]];
 (* This is a single-scale, simultaneous matching probe. The pre-existing
    fermion-first EFT1 threshold series is deliberately NOT bypassed in
    production. We only reuse the project's established Wolfram Match and
    Weinberg-extraction functions as a symbolic first physics check. *)
 T3MECheckpoint["one-loop-matching-functions-load-started"];
 matchingSource=FileNameJoin[{scriptDir,"RunMatching.wl"}];
 If[!FileExistsQ[matchingSource],
   T3MEFail["ProductionMatchingFunctionsMissing",matchingSource]];
 Get[matchingSource];
 If[!TrueQ[Length[DownValues[RunT3Matching]]>0] ||
    !TrueQ[Length[DownValues[ExtractWeinbergCoefficient]]>0],
   T3MEFail["ProductionMatchingFunctionsUnavailable"]];
 T3MECheckpoint["one-loop-match-started"];
 matchingResult=CheckAbort[RunT3Matching[lag,5,1],$Aborted];
 T3MECheckpoint["one-loop-match-returned"];
 If[!AssociationQ[matchingResult] ||
    Lookup[matchingResult,"Status",""]=!="Success" ||
    !KeyExistsQ[matchingResult,"MatchedEFT"],
   Print["Matchete matching status: ",
     ToString[If[AssociationQ[matchingResult],
       KeyDrop[matchingResult, {"RawEFT","GreenEFT","EOMEFT","LoopEFT","MatchedEFT"}],
       matchingResult],InputForm]];
   T3MEFail["DirectOneLoopMatchFailed",
     ToString[If[AssociationQ[matchingResult],
       Lookup[matchingResult,"Status","Unknown"],matchingResult],InputForm]]];
 matchedEFT=matchingResult["MatchedEFT"];
 eftPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_matched_eft.inputform.txt"}];
 If[Quiet@Check[Export[eftPath,ToString[InputForm[matchedEFT]],"Text"],$Failed]===$Failed,
   T3MEFail["MatchingEFTExportFailed"]];
 T3MECheckpoint["one-loop-Weinberg-extraction-started"];
 extraction=CheckAbort[ExtractWeinbergCoefficient[matchedEFT],$Aborted];
 T3MECheckpoint["one-loop-Weinberg-extraction-returned"];
 If[!AssociationQ[extraction],
   T3MEFail["WeinbergExtractionFailed",ToString[extraction,InputForm]]];
 extractionStatus=Lookup[extraction,"Status","Unknown"];
 If[extractionStatus =!= "Success" ||
    !TrueQ[Lookup[extraction,"Present",False]] ||
    !IntegerQ[Lookup[extraction,"HolomorphicTermCount",Missing["Absent"]]] ||
    extraction["HolomorphicTermCount"] <= 0 ||
    !KeyExistsQ[extraction,"Coefficient"] ||
    MatchQ[extraction["Coefficient"],_Missing] ||
    TrueQ[extraction["Coefficient"]===0],
   Print["Weinberg extraction diagnostic: status=",extractionStatus,
     ", terms=",Lookup[extraction,"TermCount",0],
     ", holomorphic=",Lookup[extraction,"HolomorphicTermCount",0]];
   Return[Join[results,<|
     "status"->"OneLoopMatchObtainedButWeinbergExtractionIncomplete",
     "one_loop_match_stage_completed"->True,
     "matching_approach"->"SimultaneousAllHeavyOneScaleExploratory",
     "weinberg_extraction_status"->extractionStatus,
     "weinberg_term_count"->Lookup[extraction,"TermCount",0],
     "matched_eft_inputform_file"->FileNameTake[eftPath],
     "physical_matching_performed"->False,
     "numerical_c5_computed"->False|>]]];
 (* Always store the RAW matched coefficient. RunMatching.wl's optional
    CanonicalCoefficient display attempts to identify a loop function with
    MS1/MS2 mass labels. Those are not the eigenfield labels MSX/MSY. *)
 rawCoefficient=extraction["Coefficient"];
 symbolicPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_weinberg_ordered_coefficient.inputform.txt"}];
 If[Quiet@Check[Export[symbolicPath,
      ToString[InputForm[rawCoefficient]],"Text"],$Failed]===$Failed,
   T3MEFail["WeinbergCoefficientExportFailed"]];
 T3MECheckpoint["one-loop-symbolic-coefficient-exported"];
 Join[results,<|
   "status"->"OneLoopDirectSymbolicWeinbergProbePassedNumericalC5Pending",
   "one_loop_match_stage_completed"->True,
   "matching_approach"->"SimultaneousAllHeavyOneScaleExploratory",
   "matching_EFT_order"->5,
   "matching_loop_order"->1,
   "weinberg_extraction_status"->extractionStatus,
   "weinberg_term_count"->extraction["TermCount"],
   "weinberg_holomorphic_term_count"->extraction["HolomorphicTermCount"],
   "weinberg_conjugate_term_count"->Lookup[extraction,"ConjugateTermCount",0],
   "weinberg_operator_convention"->Lookup[extraction,"OperatorConvention",""],
   "ordered_coefficient_is_canonical_flavour_symmetric_c5"->False,
   "production_sequential_matching_performed"->False,
   "numerical_c5_computed"->False,
   "physical_matching_performed"->False,
   "matched_eft_inputform_file"->FileNameTake[eftPath],
   "weinberg_ordered_coefficient_inputform_file"->FileNameTake[symbolicPath],
   "matchete_rgbeta_quartic_normalization_certified"->False|>]
 ]
];

run = CheckAbort[
  UsingFrontEnd[Catch[T3MEPerform[],"T3MassEigenStop"]],$Aborted];
If[run === $Aborted || run === $Failed || !AssociationQ[run],
  If[!FileExistsQ[outPath],
    T3MEOutput[<|"status"->"UncaughtMatcheteError","model"->modelName,
      "last_stage"->$T3MELastStage,
      "stage_history"->$T3MEStageHistory,
      "kernel_result_inputform"->ToString[run,InputForm],
      "message_list_inputform"->ToString[$MessageList,InputForm],
      "physical_matching_performed"->False,
      "component_basis_map_certified"->False|>]];
  Exit[5]
];
T3MEOutput[run];
expectedStatus = Switch[matchingMode,
  "basis", "MatcheteMassEigenHeavyBasisPassedPhysicalMatchingNotPerformed",
  "direct", "OneLoopDirectSymbolicWeinbergProbePassedNumericalC5Pending",
  "fermion-tree", "FermionFirstTreeLLSSExtractedNotSequentialEFT1",
  "fermion-loop", "FermionFirstOneLoopRawSectorsExtractedNotRenormalized"];
If[run["status"] =!= expectedStatus,
  Exit[5]
];
Exit[0];
(* END_T3ME_MASS_BODY *)
];
If[$T3ThresholdIsMixed && matchingMode === "joint",
(* BEGIN_T3ME_JOINT_BODY *)
ClearAll[T3MEVerifiedRenormalizableReconstruction];
T3MEVerifiedRenormalizableReconstruction[
  saved_, built_Association, extraParts_Association,
  nativeTopology_Association,nativeH2_Association,
  nativeS2_Association,nativeExtra_Association] := Module[
 {expanded,terms,majorana,rest,rotatedRest,renormFree,renorm,composite,
  residual,exact,relabeled,attempted=False,fullCheck=$Failed,detail=$Failed,
  qCount,clean,report},
 T3MECheckpoint["scalar-threshold-verified-renormalizable-reconstruction-started"];
 expanded=Expand[saved];
 terms=If[Head[expanded]===Plus,List@@expanded,{expanded}];
 majorana=Select[terms,!FreeQ[#,GammaCC]&];
 rest=Select[terms,FreeQ[#,GammaCC]&];
 qCount=If[modelName==="B_-1",20,24];
 If[Length[majorana]=!=qCount ||
    AnyTrue[majorana,FreeQ[#,Verbatim[NewScalarX]|Verbatim[NewScalarY],{0,Infinity}]&],
    Return[<|"status"->"UnexpectedMatchedMajoranaInventory",
      "majorana_terms"->Length[majorana],"expected"->qCount,
      "equality_proven"->False,"accepted"->False|>]];
 rotatedRest=T3MERotateInteraction[extraParts["RemainingInteractions"]];
 If[rotatedRest===$Failed ||
    !T3MEOldFieldsAbsentQ[rotatedRest],
    Return[<|"status"->"OriginalRenormalizableRotationFailed",
      "equality_proven"->False,"accepted"->False|>]];
 renormFree=CheckAbort[FreeLag[NewScalarX,NewScalarY],$Aborted];
 If[renormFree===$Failed || renormFree===$Aborted,
    Return[<|"status"->"RenormalizableFreeLagFailed",
      "equality_proven"->False,"accepted"->False|>]];
 renorm=Expand[built["LSM"]+renormFree+rotatedRest+
    Total[Values[nativeH2["Expressions"]]]+
    Total[Values[nativeS2["Expressions"]]]+
    Total[Values[nativeExtra["Expressions"]]]+
    nativeTopology["Expression"]]//RelabelIndices;
 If[!FreeQ[renorm,Verbatim[NewFermion],{0,Infinity}] ||
    FreeQ[renorm,Verbatim[NewScalarX],{0,Infinity}] ||
    FreeQ[renorm,Verbatim[NewScalarY],{0,Infinity}] ||
    !FreeQ[renorm,GammaCC],
    Return[<|"status"->"RenormalizableFieldInventoryInvalid",
      "equality_proven"->False,"accepted"->False|>]];
 composite=Expand[renorm+Total[majorana]]//RelabelIndices;
 (* First try literal equality, then strictly algebraic index relabelling.
    We intentionally do not accept numerical sample agreement, nor simply
    matching the scalar-quartic coupling count. *)
 residual=Expand[saved-composite];
 exact=TrueQ[residual===0];
 If[!exact,
   relabeled=CheckAbort[RelabelIndices[residual],$Aborted];
   exact=(relabeled=!= $Aborted &&
     (TrueQ[relabeled===0] ||
       TrueQ[TimeConstrained[Simplify[relabeled==0],15,False]]))];
 If[exact,
   attempted=True;
   fullCheck=CheckAbort[
     Quiet[CheckLagrangian[composite],{CheckLagrangian::Hermiticity}],$Aborted];
   detail=CheckAbort[
     Quiet[CheckLagrangian[composite,DetailedOutput->True],
       {CheckLagrangian::Hermiticity}],$Aborted]];
 clean=exact && TrueQ[fullCheck] && AssociationQ[detail] &&
   And@@(TrueQ[Lookup[detail,#,False]]& /@
     {"Hermiticity","CanonicallyNormalized","HeavyMassBasis",
      "GaugeInvariant","AllObjectsDefined"});
 report=<|
   "status"->If[clean,"VerifiedEquivalentReconstructionAccepted",
     If[exact,"EquivalentReconstructionFailedMatcheteChecks",
       "RenormalizableReconstructionNotAlgebraicallyIdentical"]],
   "matched_majorana_term_count"->Length[majorana],
   "renormalizable_tree_term_count"->Length[rest],
   "algebraic_equality_proven"->exact,
   "independent_matchete_check_attempted"->attempted,
   "independent_matchete_check_passed"->clean,
   "independent_hermiticity"->If[AssociationQ[detail],
     Lookup[detail,"Hermiticity","Unavailable"],"Unavailable"],
   "residual_nonzero_inputform_prefix"->If[exact,"",
     StringTake[ToString[InputForm[residual]],UpTo[600]]],
   "physical_sequential_C5_computed"->False,
   "accepted"->clean|>;
 If[clean,AssociateTo[report,"candidate"->composite]];
 T3MECheckpoint["scalar-threshold-verified-renormalizable-reconstruction-returned"];
 report
];

T3MEScalarThresholdPerform[] := Module[
 {built, sourceInt, extraQ, originals, oldPresent, status,
  b1,b2,removeA,removeB,xstatus,ystatus,free,rotated,lag,check,
  detailed,heavy,fullCount,baselineNames,oldYukawas,results,
  extraSymbols,extrasPresent,missingExtra,spurionStatus,missingSpurions,
  failureDetail, topoParts, nativeTopology, nonTopologyRotated, topoInventory,
  portalParts, nativeH2, otherRotated, portalsRotated,
  scalarParts, nativeS2, scalarRotated, yukawaParts, nativeY2,
  y1Parts, nativeY1, extraParts, nativeExtra, extraRotated,
  matchingSource, matchingResult, matchedEFT, eftPath,
  terms, llssTerms, llss, llssPath, xPresent, yPresent, fAbsent,
  xLLSS, yLLSS, oneLoopMatchingResult, oneLoopMatchedEFT,
  loopDifference, loopTerms, hardCandidates, hardRaw, hardPath,
  oneLoopEFTPath, oneLoopCorrectionPath, loopText, hardText,
  hasLoopHbar, fLoopAbsent, xLoopPresent, yLoopPresent, hardFAbsent,
  scalarEFT, treeText, treeResult, loopResult, treeMatched, loopMatched,
  correction, correctionText, completeText, deltaTerms, scalarCandidates,
  llhh, llhhText, scalarTreePath, scalarLoopPath, scalarCorrectionPath,
  scalarLLHHPath, coreCheck, detailedCore, noF, noOld,
  massX, massY, checkHeavyX, checkHeavyY,
  firstTreeLength, firstLLSSCount, treeX, treeY, firstStageOriginalCount,
  lightTreeDetail, originalTreeDetail, hermiticityTrial, hermiticityTrialDetail,
  hermiticityRewrite = "None", hermiticityAttempts = {}, treeHermiticityReport,
  hermiticityDiagnosticPath, hermiticitySectorPath, hermiticitySectorResult, stageTag, rewriteName, candidate,
  retainedFermionMass, pureBaseline, baselineFields,
  reconstruction, reconstructionProof, reconstructionPath, reconstructionClean,
  lightEigenFree, heavyEigenFree, rebasedSource, rebaseDelta, rebaseReport,
  matchAuditPath, stageSummary, stageDiagnostic, k, expr, snapText},
 If[!MatchQ[$FrontEnd,_FrontEndObject],
   T3MEFail["FrontEndUnavailable"]];
 If[Environment["T3_EXPERIMENTAL_GENERAL_QUARTICS"] === "1",
   T3MEFail["DuplicateExperimentalQuarticsOptIn"]];

 T3MECheckpoint["saved-EFT1-tree-source-preflight-started"];
 If[!FileExistsQ[treePath],
   T3MEFail["SavedEFT1TreeNotFound", treePath]];
 treeText = Quiet @ Check[Import[treePath,"Text"],$Failed];
 If[!StringQ[treeText] || StringLength[treeText]<1000 ||
    !StringContainsQ[treeText,"Field[NewScalarX"] ||
    !StringContainsQ[treeText,"Field[NewScalarY"] ||
    !StringContainsQ[treeText,"GammaCC"] ||
    StringContainsQ[treeText,"Field[NewFermion"],
   T3MEFail["SavedTreeEFT1ContentInvalid"]];
 (* This is a local Matchete artifact, not an arbitrary user program.
    Restrict obvious Wolfram evaluation/IO syntax before InputForm parsing. *)
 If[AnyTrue[{";","Get[","Import[","Export[","RunProcess[","Run[",
              "ToExpression[","Set[","SetDelayed[","Quit[","Exit[",
              "Remove[","SystemOpen[","URLRead["},StringContainsQ[treeText,#]&],
   T3MEFail["SavedEFT1TreeContainsUnsupportedExecutableSyntax"]];
 firstTreeLength=StringLength[treeText];
 T3MECheckpoint["saved-EFT1-tree-source-preflight-passed"];
 T3MECheckpoint["baseline-build-started"];
 built=BuildT3Lagrangian[model];
 If[!AssociationQ[built] || built["Status"] =!= "Success",
   T3MEFail["OriginalT3BaselineInvalid"]];
 baselineNames=built["AllowedInteractions"];
 If[Length[baselineNames] =!= 11 ||
    Count[baselineNames,_?(StringStartsQ[#,"Yukawa"]&)] =!= 2,
   T3MEFail["OriginalT3BaselineVertexInventoryChanged",
     ToString[baselineNames,InputForm]]];
 T3MECheckpoint["extra-quartic-generation-started"];
 extraQ = T3ExtendedBuildExtraQuarticCandidates[model];
 If[!ListQ[extraQ] || Length[extraQ] =!= 7 ||
    Length[DeleteDuplicates[Lookup[extraQ,"Name",{}]]] =!= 7,
   T3MEFail["SevenSourceQuarticsNotGenerated"]];
 originals=Join[
   (<|"name"->#,"class"->"Baseline"|>& /@ baselineNames),
   (<|"name"->#["Name"],"class"->"AdditionalQuartic"|>& /@ extraQ)
 ];
 T3MECheckpoint["original-interaction-assembly-started"];
 sourceInt = Expand[built["LInt"] + Total[Lookup[extraQ,"Expression",{}]]] // RelabelIndices;
 If[T3MEOldFieldsAbsentQ[sourceInt],
   T3MEFail["OriginalScalarLabelsAbsentInInternalSource",
     ToString[T3MEScalarSignatureReport[sourceInt], InputForm]]];
 extraSymbols = Table[
   Symbol["lambdaT3ExtraQ" <> StringJoin[ToString /@ extraQ[[k,"Counts"]]] <>
          "I" <> Last[StringSplit[extraQ[[k,"Name"]],"_"]]],
   {k,Length[extraQ]}];
 missingExtra = Select[extraSymbols,
   !TrueQ[T3MECouplingPresentQ[sourceInt, #]] &];
 If[Length[DeleteDuplicates[extraSymbols]] =!= 7 || missingExtra =!= {},
   Print["Missing additional Matchete Coupling labels: ",
     ToString[missingExtra, InputForm]];
   Print["Observed source internal signatures: ",
     ToString[T3MEScalarSignatureReport[sourceInt], InputForm]];
   T3MEFail["AdditionalQuarticCouplingsAbsentInOriginalSource",
     ToString[missingExtra, InputForm]]];
 oldYukawas = T3MECouplingPresentQ[sourceInt,y1] &&
             T3MECouplingPresentQ[sourceInt,y2];
 If[!oldYukawas,T3MEFail["OriginalYukawaVerticesMissing"]];

 (* Define the CG intertwiners BEFORE deregistering original field labels;
    they depend only on the already registered SU(2) representation. *)
 Print["Internalized-source representative objects: ",
   ToString[T3MEScalarSignatureReport[sourceInt], InputForm]];
 T3MECheckpoint["bridge-barred-started"];
 b1=T3MEBridge[True,T3MEBridgeBB];
 T3MECheckpoint["bridge-unbarred-started"];
 b2=T3MEBridge[False,T3MEBridgeUU];
 If[!AssociationQ[b1] || !AssociationQ[b2],
   T3MEFail["NativeSU2PseudorealBridgeFailed"]];

 (* Retain F as Heavy; replace S1/S2 by Light mass eigen-doublets. Their
    kinetic/mass terms are diagonal under FreeLag; only F is integrated out. *)
 T3MECheckpoint["remove-old-scalar-1-started"];
 removeA=Quiet@Check[RemoveField[NewScalar1];True,$Failed];
 T3MECheckpoint["remove-old-scalar-2-started"];
 removeB=Quiet@Check[RemoveField[NewScalar2];True,$Failed];
 If[removeA =!= True || removeB =!= True,
   T3MEFail["OriginalScalarDeregistrationFailed"]];
 T3MECheckpoint["register-mixing-spurions-started"];
 spurionStatus = T3MEDefineMixingSpurions[];
 If[spurionStatus =!= True,
   T3MEFail["SymbolicMixingSpurionRegistrationFailed"]];
 T3MECheckpoint["register-light-X-for-fermion-first-started"];
 xstatus=Check[
   DefineField[NewScalarX,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Light,MSX}];True,
   $Failed];
 T3MECheckpoint["register-light-Y-for-fermion-first-started"];
 ystatus=Check[
   DefineField[NewScalarY,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Light,MSY}];True,
   $Failed];
 If[xstatus =!= True || ystatus =!= True,
   T3MEFail["LightMassEigenfieldRegistrationFailed"]];
 T3MECheckpoint["fermion-heavy-two-scalars-light-FreeLag-started"];
 free=Quiet@Check[FreeLag[NewFermion,NewScalarX,NewScalarY],$Failed];
 If[free === $Failed,T3MEFail["DiagonalFreeLagFailed"]];
 T3MECheckpoint["native-topology-basis-started"];
 topoParts = T3MESeparateOriginalTopology[sourceInt];
 If[!AssociationQ[topoParts],
   T3MEFail["OriginalTopologyOperatorSeparationFailed"]];
 nativeTopology = T3MEBuildNativeTopology[];
 If[!AssociationQ[nativeTopology] ||
    !TrueQ[nativeTopology["OriginalTimesEpsilonTensorExact"]] ||
    !TrueQ[nativeTopology["SymmetricMassScalarCG"]],
   T3MEFail["NativeTopologyTensorConstructionFailed"]];
 T3MECheckpoint["native-H2-portals-started"];
 portalParts=T3MESeparateOriginalH2Portals[topoParts["RemainingInteractions"]];
 If[!AssociationQ[portalParts],
   T3MEFail["OriginalH2PortalSeparationFailed"]];
 nativeH2=T3MEBuildNativeH2Portals[];
 If[!AssociationQ[nativeH2] ||
    !TrueQ[nativeH2["ExactTensorProjectionVerified"]],
   T3MEFail["NativeH2PortalTensorConstructionFailed"]];
 T3MECheckpoint["native-S2-scalar-quartics-started"];
 scalarParts=T3MESeparateOriginalS2ScalarQuartics[
   portalParts["RemainingInteractions"]];
 If[!AssociationQ[scalarParts],
   T3MEFail["OriginalS2ScalarQuarticSeparationFailed"]];
 nativeS2=T3MEBuildNativeS2ScalarQuartics[];
 If[!AssociationQ[nativeS2] ||
    !TrueQ[nativeS2["CrossScalar"]["ExactTensorProjectionVerified"]] ||
    !TrueQ[nativeS2["S2Self"]["ExactTensorProjectionVerified"]],
   T3MEFail["NativeS2ScalarQuarticTensorConstructionFailed"]];
 T3MECheckpoint["native-Yukawa2-basis-started"];
 yukawaParts=T3MESeparateOriginalYukawa2[
   scalarParts["RemainingInteractions"]];
 If[!AssociationQ[yukawaParts],
   T3MEFail["OriginalYukawa2SeparationFailed"]];
 nativeY2=T3MEBuildNativeYukawa2[model];
 If[!AssociationQ[nativeY2] ||
    !TrueQ[nativeY2["ExactTensorProjectionVerified"]] ||
    nativeY2["OldInvariantCount"] =!= 1 ||
    nativeY2["NewInvariantCount"] =!= 1,
   T3MEFail["NativeYukawa2TensorConstructionFailed"]];
 T3MECheckpoint["native-Yukawa1-basis-started"];
 y1Parts=T3MESeparateOriginalYukawa1[yukawaParts["RemainingInteractions"]];
 If[!AssociationQ[y1Parts],
   T3MEFail["OriginalYukawa1SeparationFailed"]];
 nativeY1=T3MEBuildNativeYukawa1[model];
 If[!AssociationQ[nativeY1] ||
    !TrueQ[nativeY1["ExactTensorProjectionVerified"]] ||
    nativeY1["OldInvariantCount"] =!= 1 ||
    nativeY1["NewInvariantCount"] =!= 1,
   T3MEFail["NativeYukawa1TensorConstructionFailed"]];
 T3MECheckpoint["native-extra-quartics-started"];
 extraParts=T3MESeparateOriginalExtraQuartics[
   y1Parts["RemainingInteractions"],extraSymbols];
 If[!AssociationQ[extraParts],
   T3MEFail["OriginalExtraQuarticSeparationFailed"]];
 nativeExtra=T3MEBuildNativeExtraQuartics[model,extraQ];
 If[!AssociationQ[nativeExtra] ||
    !TrueQ[nativeExtra["AllProjectedTensorsInvariant"]] ||
    nativeExtra["SourceOperatorCount"] =!= 7 ||
    nativeExtra["RecoupledOperatorCount"] =!= 7,
   T3MEFail["NativeExtraQuarticTensorConstructionFailed"]];

 (* All source and native SU(2) CGs have now been defined in the new kernel.
    Remove the already-integrated F, retain its mass as a real coupling,
    and re-register both light EFT1 eigen-doublets as Heavy scalars. *)
 T3MECheckpoint["scalar-threshold-remove-integrated-F-started"];
 If[Quiet@Check[RemoveField[NewFermion];True,$Failed] =!= True,
   T3MEFail["IntegratedFermionDeregistrationFailed"]];
 If[Quiet@Check[DefineCoupling[MF,SelfConjugate->True];True,$Failed] =!= True,
   T3MEFail["IntegratedFermionMassCouplingRegistrationFailed"]];
 (* The canonical EOMEFT was serialized in a different Matchete kernel.
    Before changing Light to Heavy, check its Hermiticity with exactly the
    same light-X/Y field assignments used in the first matching stage.
    The absent F has already been removed, so the EFT is the correct
    field inventory for this independent check. *)
 T3MECheckpoint["saved-EFT1-tree-parse-started"];
 scalarEFT=CheckAbort[Quiet@Check[ToExpression[treeText,InputForm],$Failed],$Aborted];
 T3MECheckpoint["saved-EFT1-tree-parse-returned"];
 If[scalarEFT === $Failed || scalarEFT === $Aborted || !FreeQ[scalarEFT,NewFermion] ||
    FreeQ[scalarEFT,NewScalarX] || FreeQ[scalarEFT,NewScalarY] ||
    FreeQ[scalarEFT,GammaCC],
   T3MEFail["SavedEFT1TreeParseOrFieldPreflightFailed"]];
 T3MECheckpoint["scalar-threshold-light-EFT1-hermiticity-preflight-started"];
 lightTreeDetail=CheckAbort[
   Quiet[CheckLagrangian[scalarEFT,DetailedOutput->True],
     {CheckLagrangian::Hermiticity}],$Aborted];
 T3MECheckpoint["scalar-threshold-light-EFT1-hermiticity-preflight-returned"];
 Print["Saved canonical EFT1 before heavy reclassification: ",
   ToString[<|"Hermiticity"->If[AssociationQ[lightTreeDetail],
       Lookup[lightTreeDetail,"Hermiticity",Missing["Absent"]],$Failed],
     "CanonicallyNormalized"->If[AssociationQ[lightTreeDetail],
       Lookup[lightTreeDetail,"CanonicallyNormalized",Missing["Absent"]],$Failed]|>,InputForm]];
 (* Capture the actual scalar free Lagrangian while X and Y are still
    registered LIGHT.  The incoming EFT was serialized with this exact
    mass-power-counting assignment, so it must not be sent unchanged to
    Match after redefining those fields as Heavy. *)
 T3MECheckpoint["scalar-threshold-light-scalar-FreeLag-capture-started"];
 lightEigenFree=CheckAbort[FreeLag[NewScalarX,NewScalarY] // RelabelIndices,$Aborted];
 If[MemberQ[{$Aborted,$Failed},lightEigenFree],
   T3MEFail["ScalarThresholdLightFreeLagCaptureFailed"]];
 T3MECheckpoint["scalar-threshold-light-scalar-FreeLag-capture-returned"];
 T3MECheckpoint["scalar-threshold-reclassify-X-Y-started"];
 If[Quiet@Check[RemoveField[NewScalarX];True,$Failed] =!= True ||
    Quiet@Check[RemoveField[NewScalarY];True,$Failed] =!= True,
   T3MEFail["EFT1LightScalarDeregistrationFailed"]];
 checkHeavyX=Quiet@Check[
   DefineField[NewScalarX,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Heavy,MSX}];True,$Failed];
 checkHeavyY=Quiet@Check[
   DefineField[NewScalarY,Scalar,SelfConjugate->False,
     Indices->{T3BSMd2},Charges->{U1Y[-1/2]},Mass->{Heavy,MSY}];True,$Failed];
 If[checkHeavyX =!= True || checkHeavyY =!= True,
   T3MEFail["ScalarThresholdHeavyFieldRegistrationFailed"]];
 (* Re-registering the heavy fields does not retroactively rebuild free
    terms constructed in a kernel with Mass->{Light,...}.  Obtain the heavy
    free terms under the CURRENT registry, then replace the old light free
    terms only in the explicitly opted-in leading-C5 matching subtheory.
    Any mismatch is exposed by CheckLagrangian; this is NOT an equality claim
    between light and heavy power counting. *)
 T3MECheckpoint["scalar-threshold-heavy-scalar-FreeLag-capture-started"];
 heavyEigenFree=CheckAbort[FreeLag[NewScalarX,NewScalarY] // RelabelIndices,$Aborted];
 If[MemberQ[{$Aborted,$Failed},heavyEigenFree],
   T3MEFail["ScalarThresholdHeavyFreeLagCaptureFailed"]];
 T3MECheckpoint["scalar-threshold-heavy-scalar-FreeLag-capture-returned"];
 (* Save the diagnostic status of the full theory before any optional
    leading-C5 projection. This mode does not certify full-EFT Hermiticity. *)
 fullSavedTreeHermiticity=If[AssociationQ[lightTreeDetail],
   Lookup[lightTreeDetail,"Hermiticity","Unavailable"],"Unavailable"];
 leadingC5Partition=<|"status"->"NotRequested"|>;
 If[TrueQ[$T3MELeadingC5Only],
   T3MECheckpoint["scalar-threshold-leading-C5-sector-projection-started"];
   leadingC5Partition=T3MELeadingC5OneLoopProjection[scalarEFT];
   If[Lookup[leadingC5Partition,"status",""]=!=
       "ExactLeadingC5OperatorPartition",
     T3MEFail["LeadingC5SectorInventoryFailed",
       ToString[KeyDrop[leadingC5Partition,{"candidate"}],InputForm]]];
   scalarEFT=leadingC5Partition["candidate"];
   T3MECheckpoint["scalar-threshold-leading-C5-sector-projection-returned"];
   (* A power-counting-aware replacement of the two scalar free
      Lagrangians, not a replacement of interaction vertices or LLSS.
      Keep this scoped to the explicit restricted matching experiment. *)
   T3MECheckpoint["scalar-threshold-light-to-heavy-free-rebase-started"];
   rebaseDelta=Expand[heavyEigenFree-lightEigenFree] // RelabelIndices;
   rebasedSource=Expand[scalarEFT-lightEigenFree+heavyEigenFree] // RelabelIndices;
   If[rebasedSource===$Aborted || rebasedSource===$Failed ||
      FreeQ[rebasedSource,NewScalarX] || FreeQ[rebasedSource,NewScalarY] ||
      FreeQ[rebasedSource,GammaCC],
      T3MEFail["ScalarThresholdFreeLagRebaseInvalid"]];
   rebaseReport=<|
     "status"->"HeavyScalarFreeLagRebaseAttemptedNotYetVerifiedByMatch",
     "mode"->"LeadingC5OneLoopSectorOnly",
     "light_free_head"->ToString[Head[lightEigenFree],InputForm],
     "heavy_free_head"->ToString[Head[heavyEigenFree],InputForm],
     "free_lagrangians_structurally_identical"->TrueQ[lightEigenFree===heavyEigenFree],
     "power_counting_delta_is_zero"->TrueQ[rebaseDelta===0],
     "delta_contains_X"->!FreeQ[rebaseDelta,NewScalarX],
     "delta_contains_Y"->!FreeQ[rebaseDelta,NewScalarY],
     "delta_inputform_prefix"->StringTake[ToString[InputForm[rebaseDelta]],UpTo[1800]],
     "full_saved_eft_unchanged"->True,
     "physical_C5_computed"->False|>;
   Export[FileNameJoin[{DirectoryName[outPath],
      FileBaseName[outPath]<>"_free_lagrangian_rebase.json"}],
      rebaseReport,"RawJSON"];
   scalarEFT=rebasedSource;
   T3MECheckpoint["scalar-threshold-light-to-heavy-free-rebase-returned"];
   Print["Opt-in leading-C5 one-loop subtheory: excluded ",
     leadingC5Partition["excluded_count"],
     " spectator four-heavy-scalar quartics; retained LLSS=",
     leadingC5Partition["LLSS_count"],
     "; Higgs-bearing quartics=",leadingC5Partition["Higgs_quartic_count"],
     "; FULL EFT Hermiticity is NOT certified"];
 ];
 T3MECheckpoint["scalar-threshold-EFT1-lagrangian-check-started"];
 (* Do not use Check[CheckLagrangian[...,],$Failed] here: Matchete may issue
    nonfatal diagnostic messages even when its returned check is True.
    Match the first threshold and production SafeStage use CheckAbort only. *)
 coreCheck=CheckAbort[CheckLagrangian[scalarEFT],$Aborted];
 T3MECheckpoint["scalar-threshold-ordinary-lagrangian-check-returned"];
 detailedCore=CheckAbort[
   CheckLagrangian[scalarEFT,DetailedOutput->True],$Aborted];
 T3MECheckpoint["scalar-threshold-detailed-lagrangian-check-returned"];
 Print["Scalar-threshold CheckLagrangian: ",InputForm[coreCheck]];
 (* Check whether only Matchete's representation of Hermitian operators
    changed during the EOMEFT/serialization transition. Only attempt
    documented equivalence-preserving simplification functions; NEVER
    insert HC terms or replace the EFT by (L + HC[L])/2.

    Each rewrite must pass the *entire* ordinary CheckLagrangian plus the
    detailed Hermiticity, canonical, heavy-mass and gauge checks. *)
 originalTreeDetail=detailedCore;
 If[!TrueQ[coreCheck] || !AssociationQ[detailedCore] ||
    !TrueQ[Lookup[detailedCore,"HeavyMassBasis",False]],
   If[AssociationQ[detailedCore] &&
      Lookup[detailedCore,"Hermiticity",Missing["Unknown"]] === False &&
      TrueQ[Lookup[detailedCore,"HeavyMassBasis",False]] &&
      TrueQ[Lookup[detailedCore,"CanonicallyNormalized",False]] &&
      TrueQ[Lookup[detailedCore,"GaugeInvariant",False]],
     Do[
       rewriteName=stageTag;
       T3MECheckpoint["scalar-threshold-hermiticity-equivalence-"<>rewriteName<>"-started"];
       candidate=CheckAbort[
         Quiet[Switch[rewriteName,
            "OriginalRelabel", RelabelIndices[scalarEFT],
            "ExpandOnly", Expand[scalarEFT],
            "ExpandRelabel", RelabelIndices[Expand[scalarEFT]],
            "HcSimplify", RelabelIndices[HcSimplify[scalarEFT]],
            "GreensSimplify", RelabelIndices[GreensSimplify[scalarEFT]],
            _, $Failed]],$Aborted];
       If[candidate===$Failed || candidate===$Aborted ||
          !FreeQ[candidate,Verbatim[NewFermion],{0,Infinity}] ||
          FreeQ[candidate,Verbatim[NewScalarX],{0,Infinity}] ||
          FreeQ[candidate,Verbatim[NewScalarY],{0,Infinity}] ||
          FreeQ[candidate,GammaCC],
         AppendTo[hermiticityAttempts,<|"method"->rewriteName,
           "status"->"RewriteFailedOrInvalid"|>];Continue[]];
       hermiticityTrial=CheckAbort[
         Quiet[CheckLagrangian[candidate],{CheckLagrangian::Hermiticity}],$Aborted];
       hermiticityTrialDetail=CheckAbort[
         Quiet[CheckLagrangian[candidate,DetailedOutput->True],
           {CheckLagrangian::Hermiticity}],$Aborted];
       AppendTo[hermiticityAttempts,<|"method"->rewriteName,
         "ordinary"->ToString[hermiticityTrial,InputForm],
         "hermiticity"->If[AssociationQ[hermiticityTrialDetail],
           Lookup[hermiticityTrialDetail,"Hermiticity","Unavailable"],"Unavailable"],
         "canonical"->If[AssociationQ[hermiticityTrialDetail],
           Lookup[hermiticityTrialDetail,"CanonicallyNormalized","Unavailable"],"Unavailable"]|>];
       If[TrueQ[hermiticityTrial] && AssociationQ[hermiticityTrialDetail] &&
          TrueQ[Lookup[hermiticityTrialDetail,"Hermiticity",False]] &&
          TrueQ[Lookup[hermiticityTrialDetail,"CanonicallyNormalized",False]] &&
          TrueQ[Lookup[hermiticityTrialDetail,"HeavyMassBasis",False]] &&
          TrueQ[Lookup[hermiticityTrialDetail,"GaugeInvariant",False]] &&
          TrueQ[Lookup[hermiticityTrialDetail,"AllObjectsDefined",False]],
          scalarEFT=candidate;
          coreCheck=hermiticityTrial;
          detailedCore=hermiticityTrialDetail;
          hermiticityRewrite=rewriteName;
          Break[]],
       {stageTag,{"OriginalRelabel","ExpandOnly","ExpandRelabel","HcSimplify","GreensSimplify"}}]
   ];
 ];
 (* If a genuine Hermiticity failure remains, compare the saved EOMEFT
    against the original UV renormalizable X/Y interactions plus exactly its
    matched LLSS. Only exact equality AND a full new Matchete check permit
    a canonical representation replacement. *)
 reconstruction=<|"status"->"NotAttemptedOriginalPasses","accepted"->False|>;
 reconstructionPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_reconstruction_audit.json"}];
 If[!TrueQ[coreCheck] && AssociationQ[detailedCore] &&
    Lookup[detailedCore,"Hermiticity",True]===False,
   reconstruction=T3MEVerifiedRenormalizableReconstruction[
     scalarEFT,built,extraParts,nativeTopology,nativeH2,nativeS2,nativeExtra];
   reconstructionProof=KeyDrop[reconstruction,{"candidate"}];
   Quiet@Check[Export[reconstructionPath,reconstructionProof,"RawJSON"],$Failed];
   Print["Scalar-threshold reconstruction: ",
      ToString[KeyTake[reconstructionProof,{"status","algebraic_equality_proven",
        "independent_matchete_check_passed"}],InputForm]];
   If[TrueQ[Lookup[reconstruction,"accepted",False]],
     scalarEFT=reconstruction["candidate"];
     coreCheck=True;
     detailedCore=CheckAbort[
       CheckLagrangian[scalarEFT,DetailedOutput->True],$Aborted];
     If[!AssociationQ[detailedCore] ||
        !And@@(TrueQ[Lookup[detailedCore,#,False]]& /@
          {"Hermiticity","CanonicallyNormalized","HeavyMassBasis",
           "GaugeInvariant","AllObjectsDefined"}),
       T3MEFail["ReconstructionValidationNotStable"]];
     hermiticityRewrite="VerifiedRenormalizableReconstruction"]];
 (* Always export compact diagnostics so a true Hermiticity failure can be
    distinguished from a registration problem without a 100-kB box dump. *)
 hermiticityDiagnosticPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_hermiticity_diagnostics.json"}];
 treeHermiticityReport=<|
   "model"->modelName,
   "matching_scope"->If[TrueQ[$T3MELeadingC5Only],
     "LeadingC5OneLoopSectorOnly","FullEFT"],
   "full_saved_eft_hermiticity"->fullSavedTreeHermiticity,
   "excluded_four_heavy_scalar_quartic_terms"->Lookup[leadingC5Partition,
     "excluded_count",0],
   "source"->FileNameTake[treePath],
   "light_EFT1_hermiticity"->If[AssociationQ[lightTreeDetail],
     Lookup[lightTreeDetail,"Hermiticity","Unavailable"],"Unavailable"],
   "heavy_EFT1_original_hermiticity"->If[AssociationQ[originalTreeDetail],
     Lookup[originalTreeDetail,"Hermiticity","Unavailable"],"Unavailable"],
   "heavy_EFT1_original_canonical"->If[AssociationQ[originalTreeDetail],
     Lookup[originalTreeDetail,"CanonicallyNormalized","Unavailable"],"Unavailable"],
   "heavy_EFT1_original_mass_basis"->If[AssociationQ[originalTreeDetail],
     Lookup[originalTreeDetail,"HeavyMassBasis","Unavailable"],"Unavailable"],
   "equivalence_rewrite_accepted"->hermiticityRewrite,
   "reconstruction_audit_file"->If[FileExistsQ[reconstructionPath],
      FileNameTake[reconstructionPath],""],
   "equivalence_rewrite_attempts"->hermiticityAttempts,
   "final_ordinary_CheckLagrangian"->ToString[coreCheck,InputForm],
   "final_hermiticity"->If[AssociationQ[detailedCore],
     Lookup[detailedCore,"Hermiticity","Unavailable"],"Unavailable"],
   "physical_sequential_C5_computed"->False|>;
 Quiet@Check[Export[hermiticityDiagnosticPath,treeHermiticityReport,"RawJSON"],$Failed];
 Print["Scalar-threshold Hermiticity audit: ",
   ToString[KeyTake[treeHermiticityReport,{
     "light_EFT1_hermiticity","heavy_EFT1_original_hermiticity",
     "equivalence_rewrite_accepted","final_hermiticity"}],InputForm]];
 If[!TrueQ[coreCheck] || !AssociationQ[detailedCore] ||
    !TrueQ[Lookup[detailedCore,"Hermiticity",False]] ||
    !TrueQ[Lookup[detailedCore,"HeavyMassBasis",False]],
   hermiticitySectorPath=FileNameJoin[{DirectoryName[outPath],
     FileBaseName[outPath]<>"_hermiticity_sector_audit.json"}];
   hermiticitySectorResult=T3MEHermiticitySectorAudit[
     scalarEFT,hermiticitySectorPath];
   Print["Scalar-threshold Hermiticity sector diagnostic: ",hermiticitySectorPath];
   Print["Scalar-threshold diagnostic file: ",hermiticityDiagnosticPath];
   T3MEFail["SavedEFT1TreeHeavyScalarCheckFailed",
     "ordinary="<>ToString[coreCheck,InputForm]<>
     "; Hermiticity="<>ToString[If[AssociationQ[detailedCore],
       Lookup[detailedCore,"Hermiticity",False],"Unavailable"],InputForm]<>
     "; diagnostic="<>FileNameTake[hermiticityDiagnosticPath]]];
 T3MECheckpoint["scalar-threshold-match-loader-started"];
 matchingSource=FileNameJoin[{scriptDir,"RunMatching.wl"}];
 If[!FileExistsQ[matchingSource],T3MEFail["MatchingFunctionsMissing"]];
 Get[matchingSource];
 If[!TrueQ[Length[DownValues[RunT3Matching]]>0],
   T3MEFail["MatchingFunctionsUnavailable"]];
 (* Store the exact Matchete stage evidence even if the subsequent
    loop-correction guard fails.  In particular, RunT3Matching's Success
    only certifies that its stages returned rather than $Failed; warnings
    about heavy fields being light require independent inspection. *)
 matchAuditPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_matching_stage_audit.json"}];
 T3MECheckpoint["scalar-threshold-tree-Match-started"];
 treeResult=CheckAbort[RunT3Matching[scalarEFT,5,0],$Aborted];
 T3MECheckpoint["scalar-threshold-tree-Match-returned"];
 If[!AssociationQ[treeResult] || Lookup[treeResult,"Status",""]=!="Success" ||
    !KeyExistsQ[treeResult,"MatchedEFT"],
   T3MEFail["ScalarThresholdTreeMatchingFailed",
     ToString[If[AssociationQ[treeResult],Lookup[treeResult,"Status","Unknown"],
       treeResult],InputForm]]];
 treeMatched=treeResult["MatchedEFT"];
 scalarTreePath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_sm_tree.inputform.txt"}];
 If[Quiet@Check[Export[scalarTreePath,ToString[InputForm[treeMatched]],"Text"],
    $Failed]===$Failed,T3MEFail["ScalarThresholdTreeExportFailed"]];
 T3MECheckpoint["scalar-threshold-one-loop-Match-started"];
 loopResult=CheckAbort[RunT3Matching[scalarEFT,5,1],$Aborted];
 T3MECheckpoint["scalar-threshold-one-loop-Match-returned"];
 If[!AssociationQ[loopResult] || Lookup[loopResult,"Status",""]=!="Success" ||
    !KeyExistsQ[loopResult,"MatchedEFT"],
   T3MEFail["ScalarThresholdOneLoopMatchingFailed",
     ToString[If[AssociationQ[loopResult],Lookup[loopResult,"Status","Unknown"],
       loopResult],InputForm]]];
 loopMatched=loopResult["MatchedEFT"];
 (* Export stage diagnostics *before* checking that the resulting EFT
    actually contains the scalar-loop correction. *)
 stageSummary=Association@Table[k->Module[{v,textRep},
   v=Lookup[treeResult,k,Missing["StageAbsent"]];
   textRep=ToString[InputForm[v]];
   <|"head"->ToString[Head[v],InputForm],
     "characters"->StringLength[textRep],
     "explicit_hbar"->StringContainsQ[textRep,"hbar"],
     "contains_X"->StringContainsQ[textRep,"Field[NewScalarX"],
     "contains_Y"->StringContainsQ[textRep,"Field[NewScalarY"],
     "contains_GammaCC"->StringContainsQ[textRep,"GammaCC"],
     "prefix"->StringTake[textRep,UpTo[1100]]|>],
   {k,{"RawEFT","EOMEFT","MatchedEFT"}}];
 stageDiagnostic=Association@Table[k->Module[{v,textRep},
   v=Lookup[loopResult,k,Missing["StageAbsent"]];
   textRep=ToString[InputForm[v]];
   <|"head"->ToString[Head[v],InputForm],
     "characters"->StringLength[textRep],
     "explicit_hbar"->StringContainsQ[textRep,"hbar"],
     "contains_X"->StringContainsQ[textRep,"Field[NewScalarX"],
     "contains_Y"->StringContainsQ[textRep,"Field[NewScalarY"],
     "contains_GammaCC"->StringContainsQ[textRep,"GammaCC"],
     "prefix"->StringTake[textRep,UpTo[1100]]|>],
   {k,{"RawEFT","EOMEFT","MatchedEFT"}}];
 Export[matchAuditPath,<|
   "status"->"MatchStageAuditBeforeLoopValidation",
   "model"->modelName,"matching_scope"->If[TrueQ[$T3MELeadingC5Only],
     "LeadingC5OneLoopSectorOnly","FullEFT"],
   "tree_stage"->stageSummary,"one_loop_stage"->stageDiagnostic,
   "full_eft_validated"->!TrueQ[$T3MELeadingC5Only],
   "physical_sequential_C5_computed"->False|>,"RawJSON"];
 correction=Expand[loopMatched-treeMatched];
 correctionText=ToString[InputForm[correction]];
 completeText=ToString[InputForm[loopMatched]];
 If[correction === 0 || !StringContainsQ[correctionText,"hbar"] ||
    StringContainsQ[completeText,"Field[NewScalarX"] ||
    StringContainsQ[completeText,"Field[NewScalarY"] ||
    StringContainsQ[completeText,"Field[NewFermion"],
   (Print["Scalar-threshold diagnostic: tree/loop stage audit -> ",matchAuditPath];
    Print["  loop correction zero: ",correction===0,
      "; has hbar: ",StringContainsQ[correctionText,"hbar"],
      "; matched EFT retains X/Y/F: ",
      Or@@(StringContainsQ[completeText,#]& /@
        {"Field[NewScalarX","Field[NewScalarY","Field[NewFermion"})];
    T3MEFail["ScalarThresholdLoopCorrectionInvalid",
       "See "<>FileNameTake[matchAuditPath]])];
 scalarLoopPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_sm_tree_plus_loop.inputform.txt"}];
 scalarCorrectionPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_scalar_one_loop_correction.inputform.txt"}];
 If[Quiet@Check[Export[scalarLoopPath,completeText,"Text"],$Failed]===$Failed ||
    Quiet@Check[Export[scalarCorrectionPath,correctionText,"Text"],$Failed]===$Failed,
   T3MEFail["ScalarThresholdLoopExportFailed"]];
 T3MECheckpoint["scalar-threshold-LLHH-extract-started"];
 deltaTerms=With[{expanded=Expand[correction]},
   If[Head[expanded]===Plus,List@@expanded,{expanded}]];
 scalarCandidates=Select[deltaTerms,Function[term,
   Module[{s=ToString[InputForm[term]]},
     StringContainsQ[s,"GammaCC"] &&
     StringCount[s,"Field[H, Scalar"] === 2 &&
     StringCount[s,"Field[l, Fermion"] === 2 &&
     !StringContainsQ[s,"Field[NewScalarX"] &&
     !StringContainsQ[s,"Field[NewScalarY"] &&
     !StringContainsQ[s,"Field[NewFermion"]]]];
 llhh=If[scalarCandidates==={},0,Total[scalarCandidates]];
 llhhText=ToString[InputForm[llhh]];
 scalarLLHHPath=FileNameJoin[{DirectoryName[outPath],
   FileBaseName[outPath]<>"_raw_scalar_llhh.inputform.txt"}];
 If[Quiet@Check[Export[scalarLLHHPath,llhhText,"Text"],$Failed]===$Failed,
   T3MEFail["ScalarThresholdLLHHExportFailed"]];
 T3MECheckpoint["scalar-threshold-LLHH-extract-returned"];
 Print["T3 scalar-threshold tree+loop matching: total loop terms=",
   Length[deltaTerms],"; raw LLHH candidates=",Length[scalarCandidates]];
 <|
   "format"->"t3-mass-eigen-eft1-scalar-threshold-probe-v1",
   "status"->"ScalarThresholdOneLoopRawSectorsExtractedNoEFT1Running",
   "model"->modelName,
   "matching_scope"->If[TrueQ[$T3MELeadingC5Only],
     "LeadingC5OneLoopSectorOnly","FullEFT"],
   "full_saved_eft_hermiticity"->fullSavedTreeHermiticity,
   "excluded_four_heavy_scalar_quartic_terms"->Lookup[leadingC5Partition,
      "excluded_count",0],
   "full_eft_validated"->If[TrueQ[$T3MELeadingC5Only],False,True],
   "full_saved_eft_unchanged_on_disk"->True,
   "input_eft1_tree"->FileNameTake[treePath],
   "input_eft1_tree_character_count"->firstTreeLength,
   "eigenfield_input_yukawas_and_quartics_reconstructed"->True,
   "fermion_removed_before_scalar_matching"->True,
   "heavy_scalar_fields"->{"NewScalarX","NewScalarY"},
   "scalar_heavy_mass_basis_detailed_check_passed"->True,
   "hermiticity_check_passed"->True,
   "hermiticity_applies_to_matching_subtheory_only"->TrueQ[$T3MELeadingC5Only],
   "canonical_EOMEFT_hermiticity_rewrite"->hermiticityRewrite,
   "hermiticity_diagnostic_file"->FileNameTake[hermiticityDiagnosticPath],
   "reconstruction_audit_file"->If[hermiticityRewrite==="VerifiedRenormalizableReconstruction",
       FileNameTake[reconstructionPath],""],
   "tree_matching_completed"->True,"one_loop_matching_completed"->True,
   "scalar_matching_stage_audit_file"->FileNameTake[matchAuditPath],
   "scalar_free_lagrangian_rebased"->TrueQ[$T3MELeadingC5Only],
   "scalar_one_loop_correction_hbar_present"->True,
   "raw_scalar_llhh_term_count"->Length[scalarCandidates],
   "scalar_loop_difference_term_count"->Length[deltaTerms],
   "sm_tree_file"->FileNameTake[scalarTreePath],
   "sm_one_loop_file"->FileNameTake[scalarLoopPath],
   "scalar_correction_file"->FileNameTake[scalarCorrectionPath],
   "raw_scalar_llhh_file"->FileNameTake[scalarLLHHPath],
   "no_scalar_fields_in_matched_eft"->True,
   "eft1_running_performed"->False,
   "hard_pole_counterterms_combined"->False,
   "hard_pole_rge_certified"->False,
   "physical_sequential_C5_computed"->False,
   "physical_matching_performed"->False
 |>
];

run=CheckAbort[
  UsingFrontEnd[Catch[T3MEScalarThresholdPerform[],"T3MassEigenStop"]],$Aborted];
If[run === $Aborted || run === $Failed || !AssociationQ[run],
  If[!FileExistsQ[outPath],
    T3MEOutput[<|"status"->"UncaughtScalarThresholdError",
      "model"->modelName,"last_stage"->$T3MELastStage,
      "stage_history"->$T3MEStageHistory,
      "kernel_result_inputform"->ToString[run,InputForm],
      "message_list_inputform"->ToString[$MessageList,InputForm],
      "physical_matching_performed"->False|>]];
  Exit[5]];
T3MEOutput[run];
If[run["status"] =!= "ScalarThresholdOneLoopRawSectorsExtractedNoEFT1Running",
  Exit[5]];
(* END_T3ME_JOINT_BODY *)
];
If[$T3ThresholdIsMixed && MemberQ[$T3MEDiagnosticModes,matchingMode],
Get[FileNameJoin[{scriptDir,"..","..","validation","lagrangian","MixedThresholdDiagnostics.wl"}]];
Exit[0];
];
If[$T3ThresholdIsMixed,Exit[0]];
If[$T3ThresholdMode === "native-soft",
(* BEGIN_NATIVE_SOFT_DRIVER *)
Get[FileNameJoin[{t3root, "..", "model", "T3ModelCatalog.wl"}]];
Get[FileNameJoin[{t3root, "..", "model", "LagrangianBuilder.wl"}]];
Get[FileNameJoin[{t3root, "RunMatching.wl"}]];
Get[FileNameJoin[{t3root, "MassBasis.wl"}]];
If[t3modelName === "D_-2",
(* BEGIN_D_SCALAR_BODY *)
t3DModel = T3ModelFromClass["D", -2, 3];
If[!AssociationQ[t3DModel] || SetT3HeavyFields[{"F"}] === $Failed,
  t3Stop["D(-2) three-flavour model/registry unavailable"]];
t3DBuild = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[t3DModel]], $Aborted];
If[!AssociationQ[t3DBuild] ||
   Lookup[t3DBuild, "Status", ""] =!= "Success" ||
   !TrueQ[Lookup[t3DBuild, "FullValidation", False]] ||
   Lookup[t3DBuild, "AdditionalQuarticsIncluded", -1] =!= 5 ||
   Lookup[t3DBuild, "AdditionalQuadraticsIncluded", -1] =!= 1 ||
   Lookup[t3DBuild, "AdditionalYukawasIncluded", -1] =!= 1,
  t3Stop["D(-2) complete UV coupling inventory failed"]];
(* Rebuild field objects only. DO NOT repeat F matching. *)
t3DScalarSpec = T3RestoreScalarThresholdRegistry[t3DModel,"split-real",
  Function[{},t3Stop["Cannot classify D split-real scalar threshold"]],
  Function[{},t3Stop["Cannot register D physical scalar fields at scalar threshold"]]];
(* These are new independent EFT1 Wilson tensors, registered AFTER the
   fresh physical field basis exists. Do not Check[] warning messages. *)
Quiet[DefineCoupling[T3EFT1W12, Indices -> {Flavor, Flavor},
   SelfConjugate -> False]];
Quiet[DefineCoupling[T3EFT1WExtra, Indices -> {Flavor, Flavor},
   SelfConjugate -> False]];
t3DCouplings = GetCouplings[];
If[!AssociationQ[t3DCouplings] ||
   !And @@ (KeyExistsQ[t3DCouplings, #] & /@
     {T3EFT1W12, T3EFT1WExtra}),
  t3Stop["Could not register D(-2) physical EFT1 flavour-Wilson tensors"]];
t3DFields = GetFields[];
If[!AssociationQ[t3DFields] ||
   !And @@ (TrueQ[Lookup[Lookup[t3DFields, #, <||>], Heavy, False]] & /@
     {NewScalar1, T3Scalar2Minus, T3Scalar2Plus}) ||
   KeyExistsQ[t3DFields, NewScalar2] ||
   KeyExistsQ[t3DFields, NewFermion],
  t3Stop["D physical scalar heavy-field inventory is inconsistent"]];
If[DefineT3InvariantCGs[t3DModel] === $Failed ||
   !ListQ[BuildGeneralScalarPotentialCandidates[t3DModel]],
  t3Stop["D invariant CG reconstruction failed"]];

t3stage = "D-rehydrate-exact-three-flavour-EFT1";
t3DSeeds = Quiet @ Check[
  Import[#, "RawJSON"] & /@ {t3DWilsonSeed, t3DQuarticSeed}, $Failed];
If[!ListQ[t3DSeeds] || Length[t3DSeeds] =!= 2 ||
   !AllTrue[t3DSeeds, AssociationQ],
  t3Stop["D EFT1 CG seed metadata malformed"]];
t3DRestoredCGs = T3RestoreSeedCGs[t3DSeeds,
  Function[item,t3Stop["Could not restore D CG "<>item["Name"]]]];
t3DTreeText = Import[t3DTreePath, "Text"];
t3DHardText = Import[t3DHardPath, "Text"];
If[!StringQ[t3DTreeText] || !StringQ[t3DHardText] ||
   !StringContainsQ[t3DTreeText, "T3Scalar2Minus"] ||
   !StringContainsQ[t3DTreeText, "T3Scalar2Plus"] ||
   !StringContainsQ[t3DHardText, "hbar"],
  t3Stop["D physical F source text inventory invalid"]];
(* Batch2 stores exact Matchete InputForm. This evaluation is done only
   after Matchete model and CG symbols have been registered. *)
t3DTree = Quiet @ Check[ToExpression[t3DTreeText, InputForm], $Failed];
If[t3DTree === $Failed || FreeQ[t3DTree, GammaCC],
  t3Stop["D saved first-threshold tree cannot be rehydrated"]];
t3DUnregistered = T3MissingCGNames[{t3DTree}];
If[t3DUnregistered =!= {},
  t3Stop["D first-threshold tree contains unregistered CG tensors",
    <|"CGs" -> (ToString[#, InputForm] & /@ t3DUnregistered)|>]];
(* Preserve F hard source as an exact InputForm file; it is NOT inserted
   into a second one-loop match or discarded. *)
t3Save["D_full_F_hard_one_loop_preserved.txt", t3DHardText, "Text"];
t3Save["D_full_F_tree_original.wxf", t3DTree];

(* Contract the full indexed MF[r] inverses in all 8 LLSS monomials.
   The two different Yukawa sectors and both Hermitian conjugates remain. *)
t3DContractResult=T3ContractTreeWilson[t3DTree,2,Function[msg,t3Stop[msg]]];
If[!AssociationQ[t3DContractResult],t3Stop["D tree contraction failed"]];
t3DContracted=t3DContractResult["expression"];
t3DWilsonCount=t3DContractResult["counts"];
If[t3DWilsonCount =!= <|"baseline" -> 4, "extra" -> 4|> ||
   FreeQ[t3DContracted, T3EFT1W12] ||
   FreeQ[t3DContracted, T3EFT1WExtra] ||
   !FreeQ[t3DContracted,
     HoldPattern[Coupling[MF, {Index[_, NFlavor]}, 0]]] ||
   !FreeQ[t3DContracted, NewFermion],
  t3Stop["D tree flavour Wilson contract not complete",
    <|"contract_counts" -> t3DWilsonCount|>]];
t3Save["D_EFT1_tree_contracted.wxf", t3DContracted];
t3Save["D_EFT1_tree_contracted.txt",
  ToString[t3DContracted, InputForm], "Text"];
t3Save["D_EFT1_Wilson_definitions.json", <|
  "W12[p,q]" -> "Sum[y1[p,r]*y2[q,r]/MF[r],{r,1,3}]",
  "WExtra[p,q]" -> "Sum[y1[p,r]*y2Conj[q,r]/MF[r],{r,1,3}]",
  "mass_basis" -> {"NewScalar1", "T3Scalar2Minus", "T3Scalar2Plus"},
  "three_independent_fermion_flavours" -> True,
  "one_loop_hard_reparameterised" -> False,
  "physical_self_bilinear_complex_phase_supported" -> False|>, "RawJSON"];

(* Scalar masses were light at F threshold (EFT order 1) and become
   heavy at scalar threshold (EFT order 0). Only these three mass labels
   change power counting. No numerical scalar spectrum is invented. *)
t3stage = "D-promote-all-physical-scalar-masses";
t3DPhysicalMassNames = t3DScalarSpec["masses"];
t3DMassCounts = AssociationThread[
  (ToString[#, InputForm] & /@ t3DPhysicalMassNames),
  (With[{m = #}, Count[t3DContracted,
       HoldPattern[Coupling[m, {}, 1]], Infinity]] & /@
    t3DPhysicalMassNames)];
If[!AllTrue[Values[t3DMassCounts], # > 0 &],
  t3Stop["D source is missing one or more scalar mass symbols",
    <|"original_scalar_mass_occurrences" -> t3DMassCounts|>]];
t3DMatchInput = T3ScalarMassOrder[t3DContracted,t3DPhysicalMassNames,1,0];
t3DDemoted = T3ScalarMassOrder[t3DMatchInput,t3DPhysicalMassNames,0,1];
If[!TrueQ[t3DDemoted === t3DContracted] ||
   AnyTrue[t3DPhysicalMassNames, Function[m,
     !FreeQ[t3DMatchInput, Coupling[m, {}, 1]]]],
  t3Stop["D scalar power-counting mass promotion not reversible"]];
t3Save["D_EFT1_physical_scalar_match_input.wxf", t3DMatchInput];

t3stage = "D-physical-scalar-CheckLagrangian";
t3DChecked = TimeConstrained[
  CheckAbort[UsingFrontEnd[CheckLagrangian[t3DMatchInput]], $Aborted],
  2400, $TimedOut];
If[t3DChecked =!= True,
  t3Stop["D physical scalar EFT1 CheckLagrangian failed",
    <|"check_result" -> ToString[t3DChecked, InputForm],
      "reused_F_boundary" -> t3DTreePath|>]];
t3stage = "D-joint-physical-scalar-soft-one-loop";
t3DMatched = TimeConstrained[
  CheckAbort[UsingFrontEnd[
    Match[t3DMatchInput, EFTOrder -> 5, LoopOrder -> 1]], $Aborted],
  3600, $TimedOut];
If[MemberQ[{$Failed, $Aborted, $TimedOut}, t3DMatched] ||
   AtomQ[t3DMatched] || FreeQ[t3DMatched, hbar] ||
   !FreeQ[t3DMatched,
     Field[(NewScalar1|T3Scalar2Minus|T3Scalar2Plus), ___]],
  t3Stop["D joint physical scalar Match returned invalid EFT or left heavy scalars",
    <|"result_head" -> ToString[Head[t3DMatched], InputForm]|>]];
t3Save["D_scalar_soft_only_raw_matched.wxf", t3DMatched];
(* Standard Matchete postprocessing, each part retained; no hard F source
   or hbar-order running is spliced into this new one-loop Match. *)
t3DProcessed = t3DMatched;
Do[
  t3DProcessed = TimeConstrained[CheckAbort[UsingFrontEnd[
    Switch[step,
      "GreensSimplify", GreensSimplify[t3DProcessed],
      "EOMSimplify", EOMSimplify[t3DProcessed],
      "EvaluateLoopFunctions", EvaluateLoopFunctions[t3DProcessed],
      "ReplaceEffectiveCouplings", ReplaceEffectiveCouplings[t3DProcessed]]],
    $Aborted], 2400, $TimedOut];
  If[MemberQ[{$Failed, $Aborted, $TimedOut}, t3DProcessed],
    t3Stop["D scalar-soft postprocessing failed at " <> step]];
  t3Save["D_scalar_soft_only_" <> step <> ".wxf", t3DProcessed],
  {step, {"GreensSimplify", "EOMSimplify", "EvaluateLoopFunctions",
    "ReplaceEffectiveCouplings"}}
];
t3DOneLoop = hbar Coefficient[Expand[t3DProcessed], hbar, 1];
If[t3DOneLoop === 0,
  t3Stop["D physical scalar result has no O(hbar) soft contribution"]];
t3DWeinberg = CheckAbort[
  ExtractWeinbergCoefficient[t3DOneLoop], $Aborted];
If[!AssociationQ[t3DWeinberg] ||
   Lookup[t3DWeinberg, "Status", ""] =!= "Success" ||
   Lookup[t3DWeinberg, "TermCount", 0] <= 0,
  t3Stop["D physical scalar soft Weinberg extraction failed"]];
t3Save["D_scalar_soft_only_unrenormalized.wxf",
  t3DWeinberg["Coefficient"]];
t3Save["D_scalar_soft_only_unrenormalized.txt",
  ToString[t3DWeinberg["Coefficient"], InputForm], "Text"];
t3stage = "D-physical-soft-success-hard-inheritance-pending";
t3Write["D_PhysicalScalarSoftOnly_HardInheritanceAndWilsonRGPending",
  "Three-flavour physical scalar threshold matched; F hard, EFT1 Wilson RG and finite renormalisation are absent. NOT physical C5.",
  <|"first_threshold_reused" -> True,
    "F_source_three_flavours" -> True,
    "D_physical_mass_basis" -> {"NewScalar1", "T3Scalar2Minus", "T3Scalar2Plus"},
    "joint_scalar_match_performed" -> True,
    "wilson_tree_contractions" -> t3DWilsonCount,
    "physical_scalar_soft_Weinberg_terms" -> t3DWeinberg["TermCount"],
    "D_hard_source_text" -> "D_full_F_hard_one_loop_preserved.txt",
    "D_soft_source_WXF" -> "D_scalar_soft_only_unrenormalized.wxf"|>];
Exit[5];
(* END_D_SCALAR_BODY *)
  t3Stop["D(-2) physical continuation returned without a status"];
];
If[t3modelName === "A_-4",
(* BEGIN_A_F_BODY *)
t3model = T3ModelFromClass["A", -4, 3];
If[!AssociationQ[t3model], t3Stop["Three-flavour A(-4) catalog failed"]];
If[SetT3HeavyFields[{"F"}] === $Failed,
  t3Stop["Common F threshold declaration failed"]];
t3stage = "A-F-boundary-reuse-or-match";
If[StringQ[t3reuse],
  t3treePath = FileNameJoin[{t3reuse, "input_tree.wxf"}];
  t3loopPath = FileNameJoin[{t3reuse, "input_loop.wxf"}];
  If[!And @@ (FileExistsQ /@ {t3treePath, t3loopPath}),
    t3Stop["Requested F reuse lacks tree/loop WXF"]];
  t3tree = Quiet @ Check[Import[t3treePath, "WXF"], $Failed];
  t3hard = Quiet @ Check[Import[t3loopPath, "WXF"], $Failed];
  If[MemberQ[{t3tree, t3hard}, $Failed] || FreeQ[t3tree, GammaCC] ||
     FreeQ[t3hard, hbar],
    t3Stop["Reused F WXF lacks LLSS or one-loop hard source"]];
  t3reused = True,
  t3build = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[t3model]], $Aborted];
  If[!AssociationQ[t3build] || Lookup[t3build, "Status", ""] =!= "Success" ||
     !TrueQ[Lookup[t3build, "FullValidation", False]] ||
     !TrueQ[Lookup[t3build, "AllScalarExtensionsRequested", False]] ||
     Lookup[t3build, "AdditionalQuarticsIncluded", -1] =!= 0,
    t3Stop["Full general A(-4) UV builder failed"]];
  t3f = CheckAbort[UsingFrontEnd[RunSequentialT3Matching[
      t3build["LUV"], t3model, {{"F"}}, 5, 1,
      t3out, t3modelName]], $Aborted];
  If[!AssociationQ[t3f] || Lookup[t3f, "Status", ""] =!= "Success" ||
     Length[Lookup[t3f, "Stages", {}]] =!= 1,
    t3Stop["F-only native matching failed"]];
  t3tree = First[t3f["Stages"]]["TreeLagrangian"];
  t3hard = First[t3f["Stages"]]["OneLoopCorrection"];
  t3reused = False
];
t3Save["A_full_F_tree_original.wxf", t3tree];
t3Save["A_full_F_hard_one_loop_preserved.wxf", t3hard];

(* IMPORTANT FIX: DO NOT invoke DefineCoupling here. This parent kernel
   has no reconstructed EFT1 Matchete field/coupling registry. The fresh
   scalar kernel RunThresholdStage.wl performs ResetAll[],
   LoadModel["SM"], DefineT3FieldObjects[], DefineT3Couplings[], then
   registers T3EFT1W12/T3EFT1WExtra. A symbolic Coupling[...] is valid
   for WXF transport without parent-kernel registration. *)
t3stage = "A-tree-flavour-Wilson-contract";
t3ContractResult=T3ContractTreeWilson[t3tree,0,Function[msg,t3Stop[msg]]];
If[!AssociationQ[t3ContractResult],t3Stop["A tree contraction failed"]];
t3treeW=t3ContractResult["expression"];
t3WCount=t3ContractResult["counts","baseline"];
If[t3WCount =!= 2 || FreeQ[t3treeW, T3EFT1W12] ||
   !FreeQ[t3treeW, Power[Coupling[MF, {Index[_, NFlavor]}, 0], -1]],
  t3Stop["Unexpected A(-4) Wilson tree inventory",
    <|"converted_W_terms" -> t3WCount|>]];
t3Save["A_EFT1_tree_contracted.wxf", t3treeW];
t3Save["A_EFT1_tree_contracted.txt", ToString[t3treeW, InputForm], "Text"];
t3Save["A_EFT1_Wilson_definitions.json", <|
   "W12[p,q]" -> "Sum[y1[p,r]*y2[q,r]/MF[r],{r,1,3}]",
   "conjugate_W12" -> "Conjugate[W12[p,q]] for positive real MF[r]",
   "all_three_fermions_integrated_together" -> True,
   "one_loop_hard_reparameterised" -> False,
   "renormalised_Wilson_boundary_verified" -> False|>, "RawJSON"];

(* END_A_F_BODY *)
(* BEGIN_A_SCALAR_BODY *)
(* A(-4): native scalar threshold, local-only continuation, v8 CG trace and scalar-loop isolation.
   Call from Thresholds.wl native-soft after it has saved
   A_EFT1_tree_contracted.wxf and A_full_F_hard_one_loop_preserved.wxf.

   This script restores a consistent Matchete registry, changes ONLY the
   EFT order of the two scalar masses from Light (1) to Heavy (0), audits
   the change and integrates out BOTH BSM scalars at ONE threshold.

   Inputs are the THREE-FLAVOUR tree EFT1 Wilson tensors, obtained at ONE
   fermion threshold (all three heavy flavours). Stage-one hard O(hbar) operators
   is preserved but deliberately excluded from this scalar-soft Match.

   Neither finite renormalisation nor complete EFT1 Wilson RG is performed.
   The output is scalar-soft only and MUST NOT be called physical C5.
*)

If[!ValueQ[t3out] || !ValueQ[t3model] ||
   !AssociationQ[t3model] || DownValues[t3Save] === {} ||
   DownValues[t3Stop] === {},
  Print["ERROR: A(-4) continuation must be invoked from the native parent."];
  Exit[4]
];

t3stage = "A-rebuild-full-general-scalar-registry";
t3ABuild = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[t3model]], $Aborted];
If[!AssociationQ[t3ABuild] ||
   Lookup[t3ABuild, "Status", ""] =!= "Success" ||
   !TrueQ[Lookup[t3ABuild, "FullValidation", False]] ||
   !TrueQ[Lookup[t3ABuild, "AllScalarExtensionsRequested", False]] ||
   Lookup[t3ABuild, "AdditionalQuarticsIncluded", -1] =!= 0 ||
   Lookup[t3ABuild, "AdditionalQuadraticsIncluded", -1] =!= 0,
  t3Stop["A(-4) full-general registry rebuild failed"]
];

(* BuildT3Lagrangian resets Matchete, and the initial F registry was
   correct for the UV threshold only.  Re-register the physical EFT1
   with precisely S1 and S2 Heavy, with no fermion field present. *)
t3AScalarSpec = T3RestoreScalarThresholdRegistry[t3model,"ordinary",
  Function[{},t3Stop["A(-4) ordinary scalar basis classification failed"]],
  Function[{},t3Stop["A(-4) joint heavy-scalar registry reconstruction failed"]]];

Quiet[DefineCoupling[T3EFT1W12, Indices -> {Flavor, Flavor},
  SelfConjugate -> False]];
t3ACouplings = GetCouplings[];
If[!AssociationQ[t3ACouplings] ||
   !KeyExistsQ[t3ACouplings, T3EFT1W12],
  t3Stop["A(-4) flavour Wilson tensor was not registered in physical EFT1"]
];

(* Rebuild all invariant tensor conventions, not only the triangle CG.
   Scalar potential reconstruction is necessary for the portal/self/cross
   quartic tensors carried by the saved EFT1. *)
If[DefineT3InvariantCGs[t3model] === $Failed ||
   !ListQ[BuildGeneralScalarPotentialCandidates[t3model]],
  t3Stop["A(-4) scalar-potential CG reconstruction failed"]
];
t3AFields = GetFields[];
If[!AssociationQ[t3AFields] ||
   !And @@ (TrueQ[
     Lookup[Lookup[t3AFields, #, <||>], Heavy, False]] & /@
       {NewScalar1, NewScalar2}) ||
   KeyExistsQ[t3AFields, NewFermion],
  t3Stop["A(-4) physical second-threshold field inventory invalid"]
];

(* Import only after rebuilding the complete field, coupling and CG
   metadata. WXF stores expressions, not Matchete's private registries. *)
t3stage = "A-rehydrate-three-flavour-EFT1-tree";
t3AInputPath = FileNameJoin[{t3out, "A_EFT1_tree_contracted.wxf"}];
t3AHardPath = FileNameJoin[{t3out,
  "A_full_F_hard_one_loop_preserved.wxf"}];
If[!And @@ (FileExistsQ /@ {t3AInputPath, t3AHardPath}),
  t3Stop["A(-4) contracted tree or preserved F hard source missing"]
];
t3ARaw = Quiet @ Check[Import[t3AInputPath, "WXF"], $Failed];
If[t3ARaw === $Failed,
  t3Stop["A(-4) could not import three-flavour tree EFT1 WXF"]
];
t3ATree = Quiet @ Check[
  ToExpression[ToString[t3ARaw, InputForm], InputForm], $Failed];
If[t3ATree === $Failed || FreeQ[t3ATree, T3EFT1W12] ||
   FreeQ[t3ATree, GammaCC] || !FreeQ[t3ATree, NewFermion] ||
   !FreeQ[t3ATree,
     HoldPattern[Coupling[MF, {Index[_, NFlavor]}, 0]]],
  t3Stop["A(-4) rehydrated EFT1 tree fails exact Wilson inventory"]
];

t3AMissingCGs = T3MissingCGNames[{t3ATree}];
If[t3AMissingCGs =!= {},
  t3Stop["Unregistered A(-4) CG tensor in saved EFT1",
    <|"missing_CGs" -> (ToString[#, InputForm] & /@ t3AMissingCGs)|>]
];

(* Verified failure in previous run:
       Coupling[MS1,{},1]^2 and Coupling[MS2,{},1]^2
   were carried from the F threshold, while the scalar registry at mu_S
   has Mass->{Heavy,MS1/MS2}.  Change only the mass EFT-order LABEL,
   never the mass or a scalar coupling numerical value. *)
t3stage = "A-reversible-scalar-mass-power-counting";
t3AMassSymbols = t3AScalarSpec["masses"];
t3AOriginalMassCounts = AssociationThread[{ "MS1", "MS2" }, {
  Count[t3ATree, HoldPattern[Coupling[MS1, {}, 1]], Infinity],
  Count[t3ATree, HoldPattern[Coupling[MS2, {}, 1]], Infinity]
}];
If[!AllTrue[Values[t3AOriginalMassCounts], # > 0 &],
  t3Stop["A(-4) missing expected light scalar mass terms",
    <|"source_mass_counts" -> t3AOriginalMassCounts|>]
];
t3AMatchInput = T3ScalarMassOrder[t3ATree,t3AMassSymbols,1,0];
t3ADemoted = T3ScalarMassOrder[t3AMatchInput,t3AMassSymbols,0,1];
t3APromotedMassCounts = AssociationThread[{ "MS1", "MS2" }, {
  Count[t3AMatchInput, HoldPattern[Coupling[MS1, {}, 0]], Infinity],
  Count[t3AMatchInput, HoldPattern[Coupling[MS2, {}, 0]], Infinity]
}];
t3AMassValid = TrueQ[t3ADemoted === t3ATree] &&
  t3AOriginalMassCounts === t3APromotedMassCounts &&
  FreeQ[t3AMatchInput, HoldPattern[Coupling[MS1, {}, 1]]] &&
  FreeQ[t3AMatchInput, HoldPattern[Coupling[MS2, {}, 1]]];
t3AAuditPath = FileNameJoin[{t3out,
  "A_joint_scalar_mass_power_counting_audit.json"}];
Export[t3AAuditPath, <|
  "model" -> "A_-4",
  "source" -> "A_EFT1_tree_contracted.wxf",
  "source_light_mass_EFT_order" -> 1,
  "target_heavy_mass_EFT_order" -> 0,
  "source_mass_counts" -> t3AOriginalMassCounts,
  "promoted_mass_counts" -> t3APromotedMassCounts,
  "exact_reversible_mass_promotion" -> t3AMassValid,
  "numerical_mass_values_changed" -> False,
  "fermion_flavours_in_tree_Wilson_definition" -> 3,
  "both_scalars_integrated_in_one_match" -> True,
  "F_hard_inherited" -> False,
  "EFT1_Wilson_RG_included" -> False,
  "renormalized_physical_C5_verified" -> False
|>, "RawJSON"];
If[!t3AMassValid,
  t3Stop["A(-4) scalar-mass promotion failed exact reversible audit",
    <|"audit_path" -> t3AAuditPath|>]
];
t3Save["A_EFT1_joint_heavy_scalar_match_input.wxf", t3AMatchInput];

(* The previous run passed the reversible heavy-mass audit, but
   CheckLagrangian returned False. Earlier A fresh-kernel logs also showed
   CheckLagrangian::Hermiticity. Do not ignore that result. First try
   mathematically equivalent dummy-index relabelling and independently
   reconstructed SM kinetic/Yukawa terms, proving term-wise alpha equivalence
   before allowing either candidate to be matched. If neither passes,
   identify whether the EFT1 W or lambdaT3 sectors cause the failure, and
   STOP without modifying the physics or inventing a C5. *)
t3stage = "A-heavy-scalar-CheckLagrangian";
ClearAll[t3ACheckSafe, t3AParts, t3AAlphaKey, t3AAlphaKeys,
  t3ABSMTermQ, t3AZeroWilson, t3AZeroMix];
t3ACheckSafe[expr_] := TimeConstrained[
  CheckAbort[UsingFrontEnd[CheckLagrangian[expr]], $Aborted],
  900, $TimedOut];
t3AParts[expr_] := Module[{x = Expand[expr]},
  If[x === 0, {}, If[Head[x] === Plus, List @@ x, {x}]]];
(* All placeholder indices carry the ORIGINAL representation, and each
   distinct index is renamed consistently only within its OWN monomial.
   This is an audit, never an instruction to change a contraction. *)
t3AAlphaKey[term_] := Module[{indices, rules},
  indices = DeleteDuplicates @ Cases[HoldComplete[term],
    HoldPattern[Index[_, _]], Infinity];
  rules = Table[
    With[{old = indices[[k]], rep = indices[[k, 2]], slot = k},
      old -> Index[Symbol["Global`T3ACanonicalDummy" <> ToString[slot]],
        rep]], {k, Length[indices]}];
  ToString[term /. rules, InputForm]];
t3AAlphaKeys[expr_] := Sort[t3AAlphaKey /@ t3AParts[expr]];
t3ABSMTermQ[term_] := !FreeQ[term, NewScalar1 | NewScalar2 | T3EFT1W12];

t3ACheckOriginal = t3ACheckSafe[t3AMatchInput];
t3ACheck = t3ACheckOriginal;
t3ACheckMode = "ExactSavedTree";
t3ASelectedInput = t3AMatchInput;
t3ARelabelEquivalent = False;
t3ACheckRelabel = Missing["NotNeeded"];
t3ASMAlphaEquivalent = False;
t3ACheckSMRebuild = Missing["NotNeeded"];
t3ASMPreserved = False;

If[!TrueQ[t3ACheck],
  (* No operators are dropped: only dummy indices are canonicalised. *)
  t3ARelabelCandidate = CheckAbort[
    UsingFrontEnd[RelabelIndices[Expand[t3AMatchInput]]], $Aborted];
  If[!MemberQ[{$Failed, $Aborted}, t3ARelabelCandidate],
    t3ARelabelEquivalent = TrueQ[
      t3AAlphaKeys[t3ARelabelCandidate] === t3AAlphaKeys[t3AMatchInput]];
    If[t3ARelabelEquivalent,
      t3ACheckRelabel = t3ACheckSafe[t3ARelabelCandidate];
      If[TrueQ[t3ACheckRelabel],
        t3ACheck = True;
        t3ACheckMode = "ProvenDummyIndexRelabel";
        t3ASelectedInput = t3ARelabelCandidate]
    ]
  ];
];

If[!TrueQ[t3ACheck],
  (* The SM terms are recreated from the same validated UV model, but may
     replace the saved SM sector ONLY if the entire term multiset is
     identical modulo capture-avoiding dummy-index renaming. *)
  t3AAllTerms = t3AParts[t3AMatchInput];
  t3ASMTerms = Select[t3AAllTerms, !t3ABSMTermQ[#] &];
  t3ABSMTerms = Select[t3AAllTerms, t3ABSMTermQ];
  t3ASMOriginal = Expand[t3ABuild["LSM"]];
  t3ASMAlphaEquivalent = TrueQ[
    Sort[t3AAlphaKey /@ t3ASMTerms] === t3AAlphaKeys[t3ASMOriginal]];
  If[t3ASMAlphaEquivalent,
    t3ASMRebuilt = Expand[Total[t3ABSMTerms] + t3ASMOriginal];
    t3ASMPreserved = TrueQ[
      t3AAlphaKeys[t3ASMRebuilt] === t3AAlphaKeys[t3AMatchInput]];
    If[t3ASMPreserved,
      t3ACheckSMRebuild = t3ACheckSafe[t3ASMRebuilt];
      If[TrueQ[t3ACheckSMRebuild],
        t3ACheck = True;
        t3ACheckMode = "ProvenEquivalentSMRepresentation";
        t3ASelectedInput = t3ASMRebuilt]
    ]
  ]
];

(* ---------------------------------------------------------------------- *)
(* V5: Verify the saved EFT1 against a source-reconstructed scalar theory.
   The F-threshold TREE can only add fermion-exchange operators carrying
   light leptons/scalars. Do not assume the stored SM sector is identical
   to the SM built in the fresh kernel: inspect it explicitly.

   The older alpha-equivalence key used first-encounter index ordering.
   Mathematica's canonical Times ordering can itself depend on dummy names.
   Here we take the minimum over ALL within-representation permutations.
   This is invariant under dummy renaming, while it preserves every
   contraction, CG orientation, coefficient, and operator. A candidate is
   NEVER matched unless the *whole Lagrangian* is proven equivalent.
*)
ClearAll[t3AGraphIndexKey, t3AGraphKeys, t3AGraphDifference,
  t3AHasWilson, t3ASourceNoF, t3APermutationLimit];
t3APermutationLimit = 10000;
t3AGraphIndexKey[term_] := Module[
  {indices, groups, choices, cost, strings, rules, positions, perms},
  indices = DeleteDuplicates @ Cases[HoldComplete[term],
    HoldPattern[Index[_, _]], Infinity];
  If[indices === {}, Return[ToString[term, InputForm]]];
  groups = SortBy[GatherBy[indices, ToString[Last[#], InputForm] &],
    ToString[Last[First[#]], InputForm] &];
  cost = Times @@ (Factorial[Length[#]] & /@ groups);
  If[cost > t3APermutationLimit,
    Return[Missing["TooManyDummyPermutations", cost]]];
  choices = Tuples[Permutations /@ groups];
  strings = Table[
    rules = Flatten[Table[
      With[{rep = Last[groups[[g, 1]]], seq = choice[[g]], group = g},
        Table[With[{old = seq[[j]], slot = j},
          old -> Index[Symbol["Global`T3AGraphDummy" <>
            ToString[group] <> "n" <> ToString[slot]], rep]],
          {j, Length[seq]}]],
      {g, Length[groups]}], 1];
    ToString[term /. rules, InputForm],
    {choice, choices}];
  First[Sort[strings]]
];
t3AGraphKeys[expr_] := Sort[t3AGraphIndexKey /@ t3AParts[expr]];
t3AGraphDifference[base_List, proposal_List] := Module[
  {a = Counts[base], b = Counts[proposal], labels, diffs},
  labels = Union[Keys[a], Keys[b]];
  diffs = Select[Table[<|"key" -> key,
      "saved" -> Lookup[a, key, 0],
      "proposed" -> Lookup[b, key, 0]|>, {key, labels}],
    #["saved"] =!= #["proposed"] &];
  <|"distinct_mismatched_monomials" -> Length[diffs],
    "saved_unmatched_term_count" ->
      Total[Max[0, #["saved"] - #["proposed"]] & /@ diffs],
    "proposal_unmatched_term_count" ->
      Total[Max[0, #["proposed"] - #["saved"]] & /@ diffs],
    "previews" -> (Map[Function[row, <|
        "saved" -> row["saved"], "proposed" -> row["proposed"],
        "key_preview" -> StringTake[row["key"], UpTo[450]]|>],
       Take[diffs, UpTo[8]]])|>
];
t3AHasWilson[term_] := !FreeQ[term,
  HoldPattern[Coupling[T3EFT1W12, ___]]];
t3ASourceNoF[term_] := FreeQ[term, NewFermion];
(* Exact syntactic CG orientation inventory. Bar[...] is deliberately
   NOT stripped; doing so would incorrectly assume tensor identities. *)
ClearAll[t3ACGOrientations];
t3ACGOrientations[expr_] := Counts[
  (ToString[#, InputForm] & /@ Cases[HoldComplete[expr],
    CG[name_, ___] :> name, Infinity])];

(* An optional diagnostic computation may use a UV-derived Hermitian
   Wilson completion if the literal F-boundary comparison is inconclusive.
   It NEVER certifies physical EFT1 or finite C5. Off by default. *)
t3AExploratoryEnabled =
  Environment["T3_A4_EXPLORATORY_SOURCE_MATCH"] === "1";
t3ASelectedExploratory = False;
t3AExploratoryReason = "NotAttempted";
t3AWPRCount = 0;
t3AWPLCount = 0;
t3AWHcConstructed = False;
t3AWHcPaired = False;
t3AWHolomorphicGraphPreserved = False;
t3AWHcCheck = Missing["NotRun"];
t3AWHcCandidate = Missing["NotBuilt"];
t3AGraphAudit = <|"attempted" -> False|>;
t3ACheckReconstructed = Missing["NotNeeded"];
t3ACheckScalarBase = Missing["NotNeeded"];
t3AFullGraphEquivalent = False;
t3ASelectedFromSource = False;
If[!TrueQ[t3ACheck],
  t3stage = "A-source-reconstruction-and-alpha-graph-audit";
  (* LSM and all renormalizable scalar interactions come from the same
     UV builder that previously passed its own CheckLagrangian. The F
     Yukawas are excluded ONLY from this independent reconstruction. *)
  t3ASourceScalarInteractions = Select[t3AParts[t3ABuild["LInt"]],
    t3ASourceNoF];
  t3ASourceFInteractions = Select[t3AParts[t3ABuild["LInt"]],
    !t3ASourceNoF[#] &];
  t3ASavedWTerms = Select[t3AParts[t3AMatchInput], t3AHasWilson];
  If[Length[t3ASavedWTerms] =!= 2 ||
     Length[t3ASourceFInteractions] === 0,
    t3Stop["A(-4) source reconstruction has unexpected F/W inventory",
      <|"wilson_terms" -> Length[t3ASavedWTerms],
        "UV_F_interaction_terms" -> Length[t3ASourceFInteractions]|>]
  ];
  (* These are new expressions in the currently registered HEAVY-scalar
     theory; no F or its free Lagrangian is reintroduced. *)
  t3AScalarBase = RelabelIndices[Expand[
    t3ABuild["LSM"] + FreeLag[NewScalar1, NewScalar2] +
      Total[t3ASourceScalarInteractions]]];
  t3AReconstructed = RelabelIndices[
    Expand[t3AScalarBase + Total[t3ASavedWTerms]]];
  t3ASavedSMGraphKeys = t3AGraphKeys[Total[t3ASMTerms]];
  t3ABuiltSMGraphKeys = t3AGraphKeys[t3ABuild["LSM"]];
  t3ASMGraphEquivalent = TrueQ[
    t3ASavedSMGraphKeys === t3ABuiltSMGraphKeys];
  t3ASavedGraphKeys = t3AGraphKeys[t3AMatchInput];
  t3ARebuiltGraphKeys = t3AGraphKeys[t3AReconstructed];
  t3AGraphComputable = FreeQ[
    {t3ASavedGraphKeys, t3ARebuiltGraphKeys},
    Missing["TooManyDummyPermutations", _], Infinity];
  t3AFullGraphEquivalent = t3AGraphComputable &&
    TrueQ[t3ASavedGraphKeys === t3ARebuiltGraphKeys];
  (* V6: always test the complete SOURCE-rebuilt candidate as a
     DIAGNOSTIC, even when exact graph equivalence is not established.
     Previously this field was NotNeeded, concealing whether the saved
     scalar sector or the saved F-induced Wilson pair caused Hermiticity. *)
  t3ACheckScalarBase = t3ACheckSafe[t3AScalarBase];
  t3ACheckReconstructed = t3ACheckSafe[t3AReconstructed];
  If[t3AFullGraphEquivalent,
    If[TrueQ[t3ACheckReconstructed],
      t3ASelectedInput = t3AReconstructed;
      t3ACheck = True;
      t3ACheckMode = "SourceReconstructed_ProvenWholeEFTAlphaGraphEquivalent";
      t3ASelectedFromSource = True]
  ];

  (* V6: test the Hermitian partner implied by the holomorphic MATCHED
     F-threshold Wilson. A mismatch with the saved opposite chirality is
     recorded; it is NOT silently declared to be an equivalent operator.
     PlusHc uses Matchete's actual conjugation operation/CG registry. *)
  t3AWPRTerms = Select[t3ASavedWTerms,
    StringContainsQ[ToString[#, InputForm], "Proj[1]"] &];
  t3AWPLTerms = Select[t3ASavedWTerms,
    StringContainsQ[ToString[#, InputForm], "Proj[-1]"] &];
  t3AWPRCount = Length[t3AWPRTerms];
  t3AWPLCount = Length[t3AWPLTerms];
  If[t3AWPRCount === 1 && t3AWPLCount === 1,
    t3AWPlusHc = CheckAbort[
      UsingFrontEnd[PlusHc[First[t3AWPRTerms]]], $Aborted];
    t3AWHcConstructed = !MemberQ[{$Failed, $Aborted}, t3AWPlusHc] &&
      FreeQ[t3AWPlusHc, PlusHc] &&
      !FreeQ[t3AWPlusHc, T3EFT1W12];
    If[t3AWHcConstructed,
      t3AWPlusHcTerms = t3AParts[t3AWPlusHc];
      t3AWHoloTerms = Select[t3AWPlusHcTerms,
        StringContainsQ[ToString[#, InputForm], "Proj[1]"] &];
      t3AWHcTerms = Select[t3AWPlusHcTerms,
        StringContainsQ[ToString[#, InputForm], "Proj[-1]"] &];
      t3AWHcPaired = Length[t3AWPlusHcTerms] === 2 &&
        Length[t3AWHoloTerms] === 1 && Length[t3AWHcTerms] === 1;
      If[t3AWHcPaired,
        t3AWHolomorphicGraphPreserved = TrueQ[
          t3AGraphKeys[Total[t3AWHoloTerms]] ===
          t3AGraphKeys[Total[t3AWPRTerms]]];
        t3AWHcPairGraphMatchesSaved = TrueQ[
          t3AGraphKeys[Total[t3AWPlusHcTerms]] ===
          t3AGraphKeys[Total[t3ASavedWTerms]]];
        t3AWHcCandidate = RelabelIndices[Expand[
          t3AScalarBase + t3AWPlusHc]];
        t3AWHcCheck = t3ACheckSafe[t3AWHcCandidate];
        t3Save["A_source_hermitian_W_completion_DIAGNOSTIC.wxf",
          t3AWHcCandidate];
      ];
    ];
  ];

  (* Non-authoritative numerical probe: the source scalar theory is
     independently valid; the holomorphic Wilson is unmodified; its HC
     partner is generated by Matchete. Nonetheless, a missing exact
     equivalence certificate prevents calling this the actual EFT1.
     Only run it with explicit experimental opt-in. *)
  t3AExploratoryQualified = TrueQ[t3ACheckScalarBase] &&
    t3AWHcConstructed && t3AWHcPaired &&
    t3AWHolomorphicGraphPreserved && TrueQ[t3AWHcCheck];
  t3AExploratoryReason = Which[
    !t3AExploratoryEnabled, "NotOptedIn",
    !t3AExploratoryQualified, "HermitianSourceCandidateDidNotValidate",
    t3AFullGraphEquivalent, "LiteralGraphAlreadyEquivalent",
    True, "QualifiedNonEquivalentDiagnosticOnly"];
  If[!TrueQ[t3ACheck] && t3AExploratoryEnabled &&
     t3AExploratoryQualified && !t3AFullGraphEquivalent,
    t3ASelectedInput = t3AWHcCandidate;
    t3ASelectedExploratory = True;
    t3ACheck = True;
    t3ACheckMode =
      "ExploratoryUVScalarBasePlusExactHolomorphicWAndMatcheteHC";
  ];
  t3AGraphAudit = <|
    "attempted" -> True,
    "UV_F_interaction_terms_excluded_from_EFT1" ->
      Length[t3ASourceFInteractions],
    "UV_scalar_interaction_terms_preserved" ->
      Length[t3ASourceScalarInteractions],
    "saved_W_terms_added" -> Length[t3ASavedWTerms],
    "scalar_base_CheckLagrangian" -> ToString[t3ACheckScalarBase, InputForm],
    "complete_rebuilt_CheckLagrangian" ->
      ToString[t3ACheckReconstructed, InputForm],
    "SM_sector_alpha_graph_equivalent_to_UV_LSM" ->
      t3ASMGraphEquivalent,
    "saved_SM_CG_orientations" ->
      t3ACGOrientations[Total[t3ASMTerms]],
    "reconstructed_SM_CG_orientations" ->
      t3ACGOrientations[t3ABuild["LSM"]],
    "saved_W_CG_orientations" ->
      t3ACGOrientations[Total[t3ASavedWTerms]],
    "SM_sector_graph_mismatch" ->
      t3AGraphDifference[t3ASavedSMGraphKeys, t3ABuiltSMGraphKeys],
    "graph_key_computable" -> t3AGraphComputable,
    "whole_EFT_graph_alpha_equivalent" -> t3AFullGraphEquivalent,
    "full_EFT_reconstruction_used_for_matching" -> t3ASelectedFromSource,
    "reconstructed_full_CheckLagrangian_DIAGNOSTIC_ONLY" ->
      ToString[t3ACheckReconstructed, InputForm],
    "saved_W_PR_terms" -> t3AWPRCount,
    "saved_W_PL_terms" -> t3AWPLCount,
    "W_from_matched_PR_PlusHc_constructed" -> t3AWHcConstructed,
    "W_PlusHc_two_chiralities" -> t3AWHcPaired,
    "W_PlusHc_CG_orientations" ->
      If[t3AWHcPaired,
        t3ACGOrientations[t3AWPlusHc], <||>],
    "W_matched_PR_graph_preserved" -> t3AWHolomorphicGraphPreserved,
    "W_PlusHc_pair_matches_saved_tree" ->
      If[ValueQ[t3AWHcPairGraphMatchesSaved],
        t3AWHcPairGraphMatchesSaved, Missing["NotChecked"]],
    "source_Hermitian_W_complete_CheckLagrangian_DIAGNOSTIC_ONLY" ->
      ToString[t3AWHcCheck, InputForm],
    "exploratory_opt_in_requested" -> t3AExploratoryEnabled,
    "exploratory_qualified" -> t3AExploratoryQualified,
    "exploratory_selected" -> t3ASelectedExploratory,
    "exploratory_reason" -> t3AExploratoryReason,
    "literal_F_boundary_equivalence_certified" -> t3AFullGraphEquivalent,
    "mismatch" -> If[t3AGraphComputable,
      t3AGraphDifference[t3ASavedGraphKeys, t3ARebuiltGraphKeys],
      <|"reason" -> "graph-permutation-limit"|>]|>;
  Export[FileNameJoin[{t3out, "A_source_reconstruction_audit.json"}],
    t3AGraphAudit, "RawJSON"];
  (* Retain independently checkable WXF provenance even on failure. *)
  t3Save["A_source_reconstructed_complete_EFT1_DIAGNOSTIC.wxf",
    t3AReconstructed];
];

(* Diagnostic-only projections. Never pass either projected Lagrangian to
   the physical scalar matching stage. *)
t3ACheckWithoutW = Missing["NotNeeded"];
t3ACheckWithoutWAndMix = Missing["NotNeeded"];
If[!TrueQ[t3ACheck],
  t3AZeroWilson = Expand[t3AMatchInput /. {
    HoldPattern[Bar[Coupling[T3EFT1W12, ___]]] :> 0,
    HoldPattern[Coupling[T3EFT1W12, ___]] :> 0}];
  t3ACheckWithoutW = t3ACheckSafe[t3AZeroWilson];
  t3AZeroMix = Expand[t3AZeroWilson /. {
    HoldPattern[Bar[Coupling[lambdaT3, ___]]] :> 0,
    HoldPattern[Coupling[lambdaT3, ___]] :> 0}];
  t3ACheckWithoutWAndMix = t3ACheckSafe[t3AZeroMix]
];

Export[FileNameJoin[{t3out, "A_joint_scalar_lagrangian_audit.json"}], <|
  "model" -> "A_-4",
  "CheckLagrangian_original" -> ToString[t3ACheckOriginal, InputForm],
  "CheckLagrangian_relabelled" -> ToString[t3ACheckRelabel, InputForm],
  "CheckLagrangian_equivalent_SM_rebuilt" ->
    ToString[t3ACheckSMRebuild, InputForm],
  "CheckLagrangian_without_W_DIAGNOSTIC_ONLY" ->
    ToString[t3ACheckWithoutW, InputForm],
  "CheckLagrangian_without_W_and_lambdaT3_DIAGNOSTIC_ONLY" ->
    ToString[t3ACheckWithoutWAndMix, InputForm],
  "relabelled_exactly_alpha_equivalent" -> t3ARelabelEquivalent,
  "saved_SM_exactly_alpha_equivalent_to_built_LSM" ->
    t3ASMAlphaEquivalent,
  "SM_rebuild_preserves_complete_EFT_alpha_equivalence" ->
    t3ASMPreserved,
  "SourceReconstruction" -> t3AGraphAudit,
  "exploratory_non_equivalent_source_used" -> t3ASelectedExploratory,
  "CheckLagrangian_result" -> ToString[t3ACheck, InputForm],
  "CheckLagrangian_passed" -> TrueQ[t3ACheck],
  "accepted_canonicalisation" -> t3ACheckMode,
  "mass_promotion_reversible" -> t3AMassValid,
  "projection_used_for_physical_match" -> False,
  "matched_C5_physically_certified" -> False|>, "RawJSON"];
If[!TrueQ[t3ACheck],
  t3Stop["A(-4) CheckLagrangian still false; inspect SourceReconstruction mismatch and scalar_base_CheckLagrangian in A_source_reconstruction_audit.json",
    <|"check_result" -> ToString[t3ACheck, InputForm],
      "mass_audit_path" -> t3AAuditPath,
      "lagrangian_audit_path" -> FileNameJoin[{t3out,
        "A_joint_scalar_lagrangian_audit.json"}]|>]
];
(* The authoritative path is alpha-graph equivalent and CheckLagrangian
   verified. If the opt-in exploratory path was selected, the candidate is
   STRICTLY non-authoritative and is written under diagnostic filenames. *)
t3AMatchInput = t3ASelectedInput;
t3AOutputPrefix = If[t3ASelectedExploratory,
  "A_exploratory_source_soft_", "A_scalar_soft_only_"];
t3Save[If[t3ASelectedExploratory,
  "A_source_hermitian_exploratory_checked_input.wxf",
  "A_EFT1_joint_heavy_scalar_checked_input.wxf"], t3AMatchInput];

(* One common scalar threshold (S1,S2). Scalar-soft only.  In v6,
   CheckLagrangian passed for the exploratory Hermitian source, but Match
   returned an atom (Head Symbol).  A Symbol head is NOT a diagnosis:
   the actual expression may be $Failed, $Aborted, or $TimedOut.

   V7 preserves the same selected theory. No CG, Yukawa, or scalar coupling
   is projected/altered. It now runs a tree-level Match first and saves the
   EXACT return identity from every raw Matchete call, plus message labels.
   An optional Wilson-free diagnostic runs ONLY after a failed main Match.
   That diagnostic is never used to supply physical Wilson coefficients.
*)
t3stage = "A-joint-heavy-scalar-match-checkpoints";
(* V9: TraceScan is used with only its DOCUMENTED TraceScan options.
   TraceOriginal is an option of Trace, not TraceScan, and passing it left
   TraceScan unevaluated in v8 (TraceScan::optx). The visitor is purely
   observational: it records attempts to define CG tensors before Matchete
   rejects a non-invariant one; no invariant validation is disabled. *)
ClearAll[t3ACGTraceVisitor];
SetAttributes[t3ACGTraceVisitor, HoldAllComplete];
t3ACGTraceCount = 0;
t3ACGTraceStream = None;
t3ACGTracePath = FileNameJoin[{t3out,
  "A_one_loop_DefineCG_calls_DIAGNOSTIC.txt"}];
t3ACGTraceEnabled = Environment["T3_A4_TRACE_DEFINECG"] === "1";
t3ACGTraceVisitor[held_] := Module[{line},
  t3ACGTraceCount++;
  If[Head[t3ACGTraceStream] === OutputStream &&
      t3ACGTraceCount <= 2000,
    line = ToString[Unevaluated[held], InputForm];
    WriteString[t3ACGTraceStream,
      ToString[t3ACGTraceCount] <> "\t" <>
      StringTake[line, UpTo[30000]] <> "\n"];
    Flush[t3ACGTraceStream]
  ];
];
ClearAll[t3AMatchAttempt, t3AMatchReport, t3AMatchFailureReport,
  t3AMatchStatusName, t3AMatchFieldNames];
t3AMatchFieldNames[expr_] := If[AtomQ[expr], {},
  Select[{NewScalar1, NewScalar2},
    !FreeQ[expr, HoldPattern[Field[#, ___]]] &]];
t3AMatchStatusName[value_] := Which[
  value === $Failed, "$Failed",
  value === $Aborted, "$Aborted",
  value === $TimedOut, "$TimedOut",
  AtomQ[value], "OtherAtomicResult",
  Head[value] === TraceScan, "UnevaluatedTraceScan_InvalidInstrumentation",
  True, "ExpressionReturned"];
(* Block the message LIST locally; do not suppress messages going to the
   normal stdout/stderr log. This is a supplemental machine-readable trace. *)
t3AMatchAttempt[expr_, loop_Integer, limit_Integer, label_String] := Module[
  {value = $Failed, started, seconds, messages = {}, headText, name,
   heavyRemaining, resultValid, msgPreview},
  Print["[A4-match] BEGIN ", label, "; loop order=", loop,
    "; EFTOrder=5; timeout=", limit, " seconds"];
  started = AbsoluteTime[];
  value = Block[{$MessageList = {}},
    Module[{v},
      v = TimeConstrained[
        CheckAbort[UsingFrontEnd[
          If[t3ACGTraceEnabled && loop === 1 &&
              label === "selected-full-theory-one-loop",
            TraceScan[t3ACGTraceVisitor,
              Match[expr, EFTOrder -> 5, LoopOrder -> loop],
              HoldPattern[DefineCG[___]],
              TraceInternal -> True],
            Match[expr, EFTOrder -> 5, LoopOrder -> loop]
          ]], $Aborted],
        limit, $TimedOut];
      messages = ToString[#, InputForm] & /@ $MessageList;
      v]];
  seconds = N[Max[0, AbsoluteTime[] - started]];
  name = t3AMatchStatusName[value];
  headText = ToString[Head[value], InputForm];
  heavyRemaining = ToString[#, InputForm] & /@ t3AMatchFieldNames[value];
  resultValid = !AtomQ[value] && heavyRemaining === {} &&
    (loop === 0 || !FreeQ[value, hbar]);
  msgPreview = StringTake[#, UpTo[1000]] & /@ Take[messages, UpTo[20]];
  Print["[A4-match] END ", label, "; returned=", name,
    "; head=", headText, "; elapsed=", seconds,
    "; heavy fields remain=", heavyRemaining,
    "; explicit hbar=", !FreeQ[value, hbar]];
  <|"result" -> value, "report" -> <|
     "label" -> label, "EFTOrder" -> 5, "LoopOrder" -> loop,
     "elapsed_seconds" -> seconds, "return_status" -> name,
     "return_head" -> headText,
     "return_InputForm_if_atomic" -> If[AtomQ[value],
       ToString[value, InputForm], "NonatomicExpression"],
     "non_atomic_EFT_returned" -> !AtomQ[value],
     "explicit_hbar" -> !FreeQ[value, hbar],
     "remaining_heavy_scalar_fields" -> heavyRemaining,
     "message_count_captured" -> Length[messages],
     "message_labels_preview" -> msgPreview,
     "structurally_valid_for_requested_order" -> resultValid,
     "native_matchete_used" -> True|>|>
];
t3AMatchReport = <|
  "format" -> "t3-a-minus4-joint-scalar-match-triage-v7",
  "model" -> "A_-4", "source_theory" -> t3ACheckMode,
  "exploratory_non_equivalent_source" -> TrueQ[t3ASelectedExploratory],
  "saved_F_EFT1_boundary_equivalence_certified" ->
    !TrueQ[t3ASelectedExploratory] && TrueQ[t3AFullGraphEquivalent],
  "CheckLagrangian_passed" -> TrueQ[t3ACheck],
  "F_threshold_recomputed" -> False,
  "fermion_generations_in_W" -> 3,
  "scalars_integrated_together" -> {"S1", "S2"},
  "matching_at_one_loop_succeeded" -> False,
  "F_hard_inherited" -> False,
  "EFT1_Wilson_running_included" -> False,
  "physical_C5_certified" -> False|>;
t3AMatchDiagFile = FileNameJoin[{t3out,
  "A_joint_scalar_match_diagnostics.json"}];
ClearAll[t3ASaveMatchReport];
t3ASaveMatchReport[] := Export[t3AMatchDiagFile,
  t3AMatchReport, "RawJSON"];
t3ASaveMatchReport[];
(* Tree matching is a structural control. It must not be confused with
   tree-level neutrino-mass generation, or used as a substitute for one loop. *)
t3ATreeProbe = t3AMatchAttempt[t3AMatchInput, 0, 900,
  "selected-full-theory-tree-control"];
t3AMatchReport = Join[t3AMatchReport,
  <|"tree_control" -> t3ATreeProbe["report"]|>];
t3ASaveMatchReport[];
If[!TrueQ[t3ATreeProbe["report"]["structurally_valid_for_requested_order"]],
  t3Stop["A(-4) TREE Matchete Match failed before the one-loop test; inspect A_joint_scalar_match_diagnostics.json and native_two_threshold.log",
    <|"diagnostic_path" -> t3AMatchDiagFile,
      "tree_return" -> t3ATreeProbe["report"]["return_status"],
      "source_theory" -> t3ACheckMode|>]
];
(* An optional raw tree WXF can be saved for reproducibility. It does not
   enter the one-loop computation; Match is re-run with the SAME input. *)
If[Environment["T3_A4_SAVE_TREE_CONTROL_WXF"] === "1",
  t3Save["A_joint_scalar_tree_control_raw_DIAGNOSTIC.wxf",
    t3ATreeProbe["result"]]];
Clear[t3ATreeProbe];
t3stage = "A-joint-heavy-scalar-soft-one-loop";
If[t3ACGTraceEnabled,
  t3ACGTraceStream = OpenWrite[t3ACGTracePath];
  WriteString[t3ACGTraceStream,
    "# DefineCG call sequence before a possible Matchete Abort[]\n"];
  Flush[t3ACGTraceStream]
];
t3AOneLoopAttempt = t3AMatchAttempt[t3AMatchInput, 1, 3600,
  "selected-full-theory-one-loop"];
If[Head[t3ACGTraceStream] === OutputStream,
  Close[t3ACGTraceStream]; t3ACGTraceStream = None];
t3AMatched = t3AOneLoopAttempt["result"];
t3AMatchReport = Join[t3AMatchReport,
  <|"one_loop" -> t3AOneLoopAttempt["report"],
    "DefineCG_trace_enabled" -> t3ACGTraceEnabled,
    "DefineCG_trace_count" -> t3ACGTraceCount,
    "DefineCG_trace_file" -> If[t3ACGTraceEnabled,
      "A_one_loop_DefineCG_calls_DIAGNOSTIC.txt", "NotRequested"],
    "matching_at_one_loop_succeeded" ->
      TrueQ[t3AOneLoopAttempt["report"]["structurally_valid_for_requested_order"]],
    "instrumentation_return_unevaluated" ->
      (t3AMatchStatusName[t3AMatched] ===
        "UnevaluatedTraceScan_InvalidInstrumentation")|>];
t3ASaveMatchReport[];
If[!TrueQ[t3AOneLoopAttempt["report"]["structurally_valid_for_requested_order"]],
  (* Diagnostic ONLY; same kernel, so a previous failed Matchete call could
     affect internals. This is not independent validation, and its output
     is NEVER used as physical C5. Default off to avoid expensive repeats. *)
  If[Environment["T3_A4_PROBE_WILSON_FREE_MATCH"] === "1" &&
      ValueQ[t3AScalarBase] && TrueQ[t3ACheckScalarBase],
    t3AWithoutW = t3AMatchAttempt[t3AScalarBase, 1, 1200,
      "diagnostic-only-source-scalar-base-no-W"];
    t3AMatchReport = Join[t3AMatchReport,
      <|"wilson_free_probe" -> t3AWithoutW["report"],
        "wilson_free_probe_same_kernel_after_failure" -> True,
        "wilson_free_probe_used_for_physics" -> False|>];
    t3ASaveMatchReport[];
    Clear[t3AWithoutW]
  ];
  (* V8: target the S1/S2 hard scalar loop directly, as a separate
     topology-only native Matchete calculation. CovariantLoop is a public
     API and must retain its own full EFT and gauge/CG validation. This
     does NOT replace failed Match, and does not include inherited F hard,
     EFT1 Wilson RG, other scalar traces, or finite renormalisation.

     If CovariantLoop succeeds, export its raw input and postprocessed
     Weinberg terms for independent numerical cross-checks. The outer
     physical-completion status remains blocked, by construction. *)
  If[Environment["T3_A4_PROBE_TWO_HEAVY_TRACE"] === "1",
    t3stage = "A-diagnostic-two-heavy-scalar-covariant-loop";
    ClearAll[t3ATraceSummary];
    t3ATraceMessages = {};
    t3ATraceStarted = AbsoluteTime[];
    t3ATraceCGEnabled = t3ACGTraceEnabled;
    t3ATraceCGPath = FileNameJoin[{t3out,
      "A_two_heavy_DefineCG_calls_DIAGNOSTIC.txt"}];
    If[t3ATraceCGEnabled,
      t3ACGTraceCount = 0;
      t3ACGTraceStream = OpenWrite[t3ATraceCGPath];
      WriteString[t3ACGTraceStream,
        "# DefineCG calls in the two-heavy CovariantLoop (diagnostic only)\n"];
      Flush[t3ACGTraceStream]
    ];
    Print["[A4-target] BEGIN CovariantLoop with both heavy scalars."];
    t3ATraceRaw = Block[{$MessageList = {}}, Module[{v},
      v = TimeConstrained[CheckAbort[UsingFrontEnd[
        If[t3ATraceCGEnabled,
          TraceScan[t3ACGTraceVisitor,
            CovariantLoop[t3AMatchInput, {NewScalar1, NewScalar2},
              EFTOrder -> 5, Mode -> Matching],
            HoldPattern[DefineCG[___]], TraceInternal -> True],
          CovariantLoop[t3AMatchInput, {NewScalar1, NewScalar2},
            EFTOrder -> 5, Mode -> Matching]
        ]], $Aborted], 1800, $TimedOut];
      t3ATraceMessages = ToString[#, InputForm] & /@ $MessageList;
      v]];
    t3ATraceCGCount = t3ACGTraceCount;
    If[Head[t3ACGTraceStream] === OutputStream,
      Close[t3ACGTraceStream]; t3ACGTraceStream = None];
    t3ATraceSummary = <|
      "DefineCG_trace_enabled" -> t3ATraceCGEnabled,
      "DefineCG_trace_count" -> If[t3ATraceCGEnabled,
        t3ATraceCGCount, 0],
      "DefineCG_trace_file" -> If[t3ATraceCGEnabled,
        "A_two_heavy_DefineCG_calls_DIAGNOSTIC.txt", "NotRequested"],
      "kind" -> "TwoHeavyScalarCovariantLoopOnly",
      "physical_C5_certified" -> False,
      "full_one_loop_Match_replaced" -> False,
      "one_loop_return" -> t3AMatchStatusName[t3ATraceRaw],
      "return_head" -> ToString[Head[t3ATraceRaw], InputForm],
      "elapsed_seconds" -> N[Max[0, AbsoluteTime[] - t3ATraceStarted]],
      "message_labels" -> Take[t3ATraceMessages, UpTo[15]],
      "explicit_hbar" -> !FreeQ[t3ATraceRaw, hbar],
      "remaining_heavy_fields" -> t3AMatchFieldNames[t3ATraceRaw],
      "raw_Weinberg_present" ->
        !FreeQ[t3ATraceRaw, GammaCC] && !FreeQ[t3ATraceRaw, Field[l, ___]]|>;
    If[!AtomQ[t3ATraceRaw] &&
        t3AMatchFieldNames[t3ATraceRaw] === {},
      t3Save["A_two_heavy_scalar_CovariantLoop_raw_DIAGNOSTIC.wxf",
        t3ATraceRaw];
      (* Run the same Matchete reduction sequence used in the validated
         D(-2) scalar stage, without adding any extra hbar. *)
      t3ATraceProcessed = t3ATraceRaw;
      t3ATracePostOK = True;
      Do[
        t3ATraceProcessed = TimeConstrained[
          CheckAbort[UsingFrontEnd[Switch[t3AStep,
            "GreensSimplify", GreensSimplify[t3ATraceProcessed],
            "EOMSimplify", EOMSimplify[t3ATraceProcessed],
            "EvaluateLoopFunctions", EvaluateLoopFunctions[t3ATraceProcessed],
            "ReplaceEffectiveCouplings", ReplaceEffectiveCouplings[t3ATraceProcessed],
            _, $Failed]], $Aborted], 900, $TimedOut];
        If[MemberQ[{$Failed, $Aborted, $TimedOut}, t3ATraceProcessed],
          t3ATracePostOK = False;
          t3ATraceSummary = Join[t3ATraceSummary,
            <|"postprocess_failed_at" -> t3AStep|>];
          Break[]
        ];
        t3Save["A_two_heavy_scalar_" <> t3AStep <>
          "_DIAGNOSTIC.wxf", t3ATraceProcessed],
        {t3AStep, {"GreensSimplify", "EOMSimplify",
          "EvaluateLoopFunctions", "ReplaceEffectiveCouplings"}}];
      If[t3ATracePostOK,
        t3ATraceLinear = If[FreeQ[t3ATraceProcessed, hbar],
          t3ATraceProcessed,
          hbar Coefficient[Expand[t3ATraceProcessed], hbar, 1]];
        t3ATraceWeinberg = CheckAbort[UsingFrontEnd[
          ExtractWeinbergCoefficient[t3ATraceLinear]], $Aborted];
        t3ATraceExtractOK = AssociationQ[t3ATraceWeinberg] &&
          Lookup[t3ATraceWeinberg, "Status", ""] === "Success" &&
          Lookup[t3ATraceWeinberg, "TermCount", 0] > 0;
        t3ATraceSummary = Join[t3ATraceSummary, <|
          "postprocessing_succeeded" -> True,
          "Weinberg_extraction_succeeded" -> t3ATraceExtractOK,
          "Weinberg_term_count" -> If[t3ATraceExtractOK,
             t3ATraceWeinberg["TermCount"], 0],
          "hbar_in_processed" -> !FreeQ[t3ATraceProcessed, hbar]|>];
        If[t3ATraceExtractOK,
          t3Save["A_two_heavy_scalar_Weinberg_DIAGNOSTIC.wxf",
            t3ATraceWeinberg["Coefficient"]];
          t3Save["A_two_heavy_scalar_Weinberg_DIAGNOSTIC.txt",
            ToString[t3ATraceWeinberg["Coefficient"], InputForm], "Text"]
        ]
      ]
    ];
    t3AMatchReport = Join[t3AMatchReport,
      <|"two_heavy_scalar_trace_DIAGNOSTIC_ONLY" -> t3ATraceSummary|>];
    t3ASaveMatchReport[];
    Print["[A4-target] END CovariantLoop; status=",
      t3ATraceSummary["one_loop_return"],
      "; output diagnostic-only, not physical C5."]
  ];
  t3Stop["A(-4) raw Matchete Match failed at one loop: " <>
      t3AOneLoopAttempt["report"]["return_status"] <>
      "; inspect A_joint_scalar_match_diagnostics.json and native_two_threshold.log",
    <|"diagnostic_path" -> t3AMatchDiagFile,
      "one_loop_return" -> t3AOneLoopAttempt["report"]["return_status"],
      "one_loop_return_inputform" ->
        t3AOneLoopAttempt["report"]["return_InputForm_if_atomic"],
      "source_theory" -> t3ACheckMode|>]
];
Clear[t3AOneLoopAttempt];
t3Save[t3AOutputPrefix <> "raw_matched.wxf", t3AMatched];

(* The same physical-threshold postprocessing which succeeded in D(-2). *)
t3AProcessed = t3AMatched;
Do[
  t3AProcessed = TimeConstrained[CheckAbort[UsingFrontEnd[
    Switch[step,
      "GreensSimplify", GreensSimplify[t3AProcessed],
      "EOMSimplify", EOMSimplify[t3AProcessed],
      "EvaluateLoopFunctions", EvaluateLoopFunctions[t3AProcessed],
      "ReplaceEffectiveCouplings", ReplaceEffectiveCouplings[t3AProcessed],
      _, $Failed]], $Aborted], 2400, $TimedOut];
  If[MemberQ[{$Failed, $Aborted, $TimedOut}, t3AProcessed],
    t3Stop["A(-4) scalar-soft postprocessing failed at " <> step]];
  t3Save[t3AOutputPrefix <> step <> ".wxf", t3AProcessed],
  {step, {"GreensSimplify", "EOMSimplify",
    "EvaluateLoopFunctions", "ReplaceEffectiveCouplings"}}
];
t3AOneLoop = hbar Coefficient[Expand[t3AProcessed], hbar, 1];
If[t3AOneLoop === 0,
  t3Stop["A(-4) physical scalar match has no O(hbar) soft contribution"]
];
t3AWeinberg = CheckAbort[
  ExtractWeinbergCoefficient[t3AOneLoop], $Aborted];
If[!AssociationQ[t3AWeinberg] ||
   Lookup[t3AWeinberg, "Status", ""] =!= "Success" ||
   Lookup[t3AWeinberg, "TermCount", 0] <= 0,
  t3Stop["A(-4) physical scalar-soft Weinberg extraction failed"]
];
t3Save[t3AOutputPrefix <> "unrenormalized.wxf", t3AWeinberg["Coefficient"]];
t3Save[t3AOutputPrefix <> "unrenormalized.txt",
  ToString[t3AWeinberg["Coefficient"], InputForm], "Text"];

t3stage = If[t3ASelectedExploratory,
  "A-exploratory-source-soft-no-boundary-equivalence",
  "A-physical-soft-success-hard-inheritance-pending"];
t3Write[
  If[t3ASelectedExploratory,
    "A_ExploratoryHermitianScalarSoft_NoEFTBoundaryCertificate",
    "A_PhysicalScalarSoftOnly_HardInheritanceAndWilsonRGPending"],
  If[t3ASelectedExploratory,
    "Diagnostic scalar match succeeded for source-rebuilt Hermitian Wilson EFT, but exact equivalence to F boundary is unproven. NOT physical C5.",
    "Three-flavour joint heavy scalar-soft matching succeeded; F hard, EFT1 Wilson RG and finite renormalisation remain absent. NOT physical C5."],
  <|"first_threshold_reused" -> TrueQ[t3reused],
    "A_joint_scalar_match_performed" -> True,
    "A_mass_power_counting_reversibly_promoted" -> True,
    "A_physical_scalar_soft_Weinberg_terms" ->
      If[t3ASelectedExploratory, 0, t3AWeinberg["TermCount"]],
    "A_exploratory_scalar_soft_Weinberg_terms" ->
      If[t3ASelectedExploratory, t3AWeinberg["TermCount"], 0],
    "F_boundary_operator_equivalence_certified" ->
      !TrueQ[t3ASelectedExploratory] && TrueQ[t3AFullGraphEquivalent],
    "exploratory_source_theory_used" -> TrueQ[t3ASelectedExploratory],
    "A_hard_source_WXF" -> "A_full_F_hard_one_loop_preserved.wxf",
    "A_soft_source_WXF" -> t3AOutputPrefix <> "unrenormalized.wxf"|>];
(* Exit 5 intentionally: scalar soft is not the requested completed C5. *)
Exit[5];
(* END_A_SCALAR_BODY *)
  t3Stop["A(-4) physical continuation returned without a status"];
];
(* END_NATIVE_SOFT_DRIVER *)
];
If[$T3ThresholdMode === "native-soft",Exit[5]];
If[$T3ThresholdMode === "direct-self",
(* BEGIN_BODY_direct-self *)
model = T3ModelFromClass[family, alpha];
If[model === $Failed, printStatus[4, "model catalogue rejected point"]];
If[SetT3HeavyFields[{"F", "S1", "S2"}] === $Failed,
   printStatus[4, "heavy fields could not be assigned"]];
build = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[model]], $Aborted];
If[!AssociationQ[build] || Lookup[build,"Status",""] =!= "Success",
   printStatus[5, "full-general original-basis Lagrangian failed validation"]];
If[Lookup[build,"AdditionalQuadraticsIncluded",0] =!= 1 ||
   Lookup[build,"AdditionalYukawasIncluded",0] =!= 1 ||
   Lookup[build,"AdditionalQuarticsIncluded",-1] =!=
     Lookup[build,"AdditionalQuarticsExpected",-2],
   printStatus[5, "general interaction inventory incomplete"]];

(* Select the quadratic operator by its registered coupling name, NEVER
   by the names of its scalar fields (which would also remove quartics). *)
expanded = Expand[build["LInt"]];
allTerms = If[Head[expanded] === Plus, List @@ expanded, {expanded}];
hasExtraMassQ[term_] := T3SelfMassTermQ[term];
extraMassTerms = Select[allTerms, hasExtraMassQ];
If[Length[extraMassTerms] < 2,
  printStatus[6, "could not isolate both holomorphic mass insertion and h.c."]];
interactions = Expand[Total[Select[allTerms, !hasExtraMassQ[#] &]]];
If[hasExtraMassQ[interactions],
   printStatus[6, "self-bilinear interaction still present after mass-basis extraction"]];

selfSpec=T3SelfBasisSpec[model];
If[!AssociationQ[selfSpec],
  printStatus[6,"self-bilinear scalar is not a neutral real SU(2) irrep"]];
species=selfSpec["species"]; original=selfSpec["original"];
plus=selfSpec["plus"]; minus=selfSpec["minus"];
plusMass=selfSpec["plus_mass"]; minusMass=selfSpec["minus_mass"];
repDim=selfSpec["dimension"];
indices=T3RegisterSelfBasis[selfSpec,Heavy];
If[indices===$Failed,printStatus[6,"self-bilinear registry failed"]];
rotationRules=T3SelfBasisRotationRules[species,True];
(* Clear a diagnostic from a prior attempt; a successful rotation must not
   leave a stale failure report in the same per-model output folder. *)
rotationDebugPath = FileNameJoin[{out, "self_mass_basis_rotation_debug.json"}];
If[FileExistsQ[rotationDebugPath], DeleteFile[rotationDebugPath]];
rotatedRaw = Expand[interactions /. rotationRules];
rotated = RelabelIndices[rotatedRaw];

(* Keep the fail-closed mass-basis check, but make it diagnostically useful.
   A mass term or original field in the interaction cannot be discarded. *)
listTerms[expr_] := Module[{e = Expand[expr]},
  If[Head[e] === Plus, List @@ e, {e}]
];
shortString[x_] := Module[{str = ToString[x, InputForm]},
  StringTake[str, Min[1400, StringLength[str]]]
];
(* Check for the exact Matchete Field[old, Scalar, ...] wrapper as well as
   old bare symbols: the live failure was 23 such evaluated field terms. *)
wrappedBefore = Cases[interactions,
  HoldPattern[Field[s_Symbol, Scalar, _, _]] /; s === original,
  Infinity];
wrappedAfter = Cases[rotatedRaw,
  HoldPattern[Field[s_Symbol, Scalar, _, _]] /; s === original,
  Infinity];
Print["ROTATION FIELD WRAPPERS: before=", Length[wrappedBefore],
      "; after=", Length[wrappedAfter]];
If[wrappedBefore === {},
   printStatus[6, "no evaluated original Field[...] objects found to rotate"]];
If[FreeQ[rotatedRaw, plus] || FreeQ[rotatedRaw, minus],
   printStatus[6, "the rotation did not retain BOTH scalar mass eigenfields"]];
oldRaw = Select[listTerms[rotatedRaw], !FreeQ[#, original] &];
oldFinal = Select[listTerms[rotated], !FreeQ[#, original] &];
massRaw = Select[listTerms[rotatedRaw], hasExtraMassQ];
massFinal = Select[listTerms[rotated], hasExtraMassQ];
Print["ROTATION CHECK: old field before RelabelIndices=", Length[oldRaw],
  "; after=", Length[oldFinal],
  "; extra mass before=", Length[massRaw],
  "; after=", Length[massFinal]];
If[oldFinal =!= {} || massFinal =!= {},
  rotationDiagnostic = <|
    "model" -> family <> "_" <> If[alpha === -2, "-2", "+0"],
    "status" -> "UnrotatedFieldOrMassDetected",
    "original_field" -> SymbolName[original],
    "old_field_terms_before_relabel_count" -> Length[oldRaw],
    "old_field_terms_after_relabel_count" -> Length[oldFinal],
    "mass_terms_before_relabel_count" -> Length[massRaw],
    "mass_terms_after_relabel_count" -> Length[massFinal],
    "old_field_terms_before_relabel" -> shortString /@ Take[oldRaw, UpTo[6]],
    "old_field_terms_after_relabel" -> shortString /@ Take[oldFinal, UpTo[6]],
    "mass_terms_before_relabel" -> shortString /@ Take[massRaw, UpTo[6]],
    "mass_terms_after_relabel" -> shortString /@ Take[massFinal, UpTo[6]]
  |>;
  Export[FileNameJoin[{out, "self_mass_basis_rotation_debug.json"}],
    rotationDiagnostic, "RawJSON"];
  Print["ROTATION DEBUG saved to ",
    FileNameJoin[{out, "self_mass_basis_rotation_debug.json"}]];
  If[oldFinal =!= {},
    Print["First unrotated old-field term: ", shortString[First[oldFinal]]]];
  If[massFinal =!= {},
    Print["First remaining holomorphic mass term: ",
      shortString[First[massFinal]]]];
  printStatus[6, "unrotated field or holomorphic mass survives; see diagnostic JSON"]
];
remaining = If[species === 2, NewScalar1, NewScalar2];
smLag = Expand[build["LUV"] - build["LBSM"]];
freeEigen = With[{rest = remaining, a = minus, b = plus},
  FreeLag[NewFermion, rest, a, b]
];
newUV = Expand[smLag + freeEigen + rotated] // RelabelIndices;
Print["Self-bilinear: species=S",species,
      ", rep dimension=",repDim,
      "; bilinear absorbed in masses ",minusMass," / ",plusMass];
Print["Retained ordinary + additional Yukawas and ALL original general quartics."];

(* Fail closed if field redefinitions have not produced a valid canonical
   theory. This is a required live check, not a claim it has already passed. *)
valid = CheckAbort[UsingFrontEnd[CheckLagrangian[newUV]], $Aborted];
Print["Rotated CheckLagrangian result: ",InputForm[valid]];
If[valid =!= True,
  Export[FileNameJoin[{out,"self_mass_basis_debug.txt"}],
         ToString[Short[newUV,25],InputForm],"Text"];
  printStatus[7, "rotated Lagrangian not validated by Matchete"]
];

(* One-scale direct matching in the mass eigenbasis; do not silently invoke
   the original non-diagonal RunModel.wl path. *)
matching = CheckAbort[UsingFrontEnd[RunT3Matching[newUV,5,1]], $Aborted];
If[!AssociationQ[matching] || Lookup[matching,"Status",""] =!= "Success",
  Print["Matching status: ",InputForm[If[AssociationQ[matching],Lookup[matching,"Status"],matching]]];
  printStatus[8, "mass-eigenfield general one-loop matching failed"]
];
matched = matching["MatchedEFT"];
weinberg = ExtractWeinbergCoefficient[matched];
coefficient = Lookup[weinberg,"Coefficient",Missing["NoWeinbergCoefficient"]];
If[MissingQ[coefficient] || coefficient === 0 || coefficient === $Failed,
  printStatus[9, "no Weinberg coefficient from the general mass-basis match"]
];
sourceText = ToString[coefficient,InputForm];
If[!StringContainsQ[sourceText,"T31PlusMass" | "T32PlusMass"] ||
   !StringContainsQ[sourceText,"T31MinusMass" | "T32MinusMass"],
   printStatus[9, "C5 lost at least one self-bilinear mass eigenstate"]];
If[!StringContainsQ[sourceText,"y1"] || !StringContainsQ[sourceText,"y2"] ||
   !StringContainsQ[sourceText,If[alpha === -2,"y2Conj","y1Conj"]],
   printStatus[9, "C5 lacks a required full-general Yukawa channel"]];
Export[FileNameJoin[{out,"c5_coefficient.txt"}],sourceText,"Text"];
Export[FileNameJoin[{out,"self_mass_basis_metadata.json"}],<|
    "status"->"CandidateRealSelfBilinearGeneralOneScaleMatched",
    "model"->family<>"_"<>If[alpha===-2,"-2","+0"],
    "split_species"->species,
    "mass_symbol_plus"->ToString[plusMass,InputForm],
    "mass_symbol_minus"->ToString[minusMass,InputForm],
    "original_general_quartics"->build["AdditionalQuarticsIncluded"],
    "additional_yukawas"->build["AdditionalYukawasIncluded"],
    "self_bilinear_nonzero_by_mass_splitting"->True,
    "complex_bilinear_phase_supported"->False,
    "sequential_eft_wilson_matching_performed"->False,
    "physical_coupling_map_certified"->False
    |>,"RawJSON"];
Print["GENERAL SELF-BILINEAR MASS-BASIS C5: SUCCESS"];
Exit[0];
(* END_BODY_direct-self *)
];

If[$T3ThresholdMode === "fermion",
(* BEGIN_BODY_fermion *)
Print["F-FIRST model=",modelName," loopOrder=",loopOrder];
model = T3ModelFromClass[class,alpha,3];
If[!AssociationQ[model], stop["Could not construct three-heavy-flavour model"]];
If[SetT3HeavyFields[{"F"}] === $Failed, stop["Heavy field selection failed"]];
built = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[model]],$Aborted];
If[!AssociationQ[built],stop["Full-general UV Lagrangian builder failed"]];
If[Lookup[built,"Status",None] =!= "Success" ||
   !TrueQ[Lookup[built,"FullValidation",False]] ||
   !TrueQ[Lookup[built,"FermionYukawaInventoryAssembled",False]] ||
   !TrueQ[Lookup[built,"AllScalarExtensionsRequested",False]] ||
   Lookup[built,"AdditionalQuadraticsIncluded",-1] =!= Lookup[built,"AdditionalQuadraticsExpected",-2] ||
   Lookup[built,"AdditionalQuarticsIncluded",-1] =!= Lookup[built,"AdditionalQuarticsExpected",-2],
  stop["Full-general Lagrangian is not validated and operator-complete in its declared inventory: "<>
    ToString[Lookup[built,"Status","Unknown"]]]];
(* Mass-basis preparation required by the six neutral self-bilinear models.
   Shared real-component orientation from MassBasis.wl:
      S = (S_minus + I S_plus)/Sqrt[2]
      Mminus^2 = MS^2 - 2 Re[kappa], Mplus^2 = MS^2 + 2 Re[kappa].
   These are independent mass symbols in the symbolic matching and MUST be
   substituted consistently at a numerical endpoint. All other interactions
   including every extra Yukawa/quartic remain present after rotation. *)
selfQ = Lookup[built,"AdditionalQuadraticsExpected",0] === 1;
If[selfQ =!= IntegerQ[T3SelfBasisSpecies[model]],
  stop["Quadratic inventory and neutral-real mass basis disagree"]];
lagForThreshold = built["LUV"];
selfSpecies = None;
selfMetadata = <|"mass_basis_kind"->"OriginalComplexScalars",
  "complex_self_bilinear_phase_supported"->False|>;
If[selfQ,
  If[Lookup[built,"AdditionalQuadraticsIncluded",-1] =!= 1 ||
      Lookup[built,"AdditionalYukawasIncluded",-1] =!= 1,
    stop["Self-bilinear case missing one quadratic or extra Yukawa"]];
  selfSpec=T3SelfBasisSpec[model];
  If[!AssociationQ[selfSpec], stop["Self-bilinear mass basis requires a neutral real SU2 irrep"]];
  selfSpecies=selfSpec["species"];
  originalField=selfSpec["original"];
  plusField=selfSpec["plus"]; minusField=selfSpec["minus"];
  plusMass=selfSpec["plus_mass"]; minusMass=selfSpec["minus_mass"];
  repDim=selfSpec["dimension"];
  (* Isolate only the holomorphic quadratic, never all terms involving S. *)
  hasExtraMassQ[term_] := T3SelfMassTermQ[term];
  expandedInt = Expand[built["LInt"]];
  allIntTerms = If[Head[expandedInt] === Plus,
    List @@ expandedInt, {expandedInt}];
  extraMassTerms = Select[allIntTerms, hasExtraMassQ];
  If[Length[extraMassTerms] < 2,
    stop["Could not isolate both self-bilinear and Hermitian conjugate"]];
  remainingInt = Expand[Total[Select[allIntTerms, !hasExtraMassQ[#] &]]];
  If[hasExtraMassQ[remainingInt],
    stop["Quadratic spurion remains in interaction Lagrangian"]];
  If[Length[Cases[remainingInt,
      HoldPattern[Field[x_Symbol, Scalar, _, _]] /; x === originalField,
      Infinity]] == 0,
    stop["No evaluated original scalar Field objects in retained interactions"]];

  (* CRITICAL: Sminus and Splus remain Light at the F threshold. *)
  indices=T3RegisterSelfBasis[selfSpec,Light];
  If[indices===$Failed,stop["Self-bilinear registry failed"]];
  rotationRules=T3SelfBasisRotationRules[selfSpecies];
  rotated = RelabelIndices[Expand[remainingInt /. rotationRules]];
  If[!FreeQ[rotated,originalField] || hasExtraMassQ[rotated] ||
      FreeQ[rotated,plusField] || FreeQ[rotated,minusField],
    stop["Old scalar, quadratic spurion, or missing mass eigenfield after rotation"]];
  freeEigen = If[selfSpecies === 1,
    FreeLag[NewFermion, NewScalar2, T3Scalar1Minus, T3Scalar1Plus],
    FreeLag[NewFermion, NewScalar1, T3Scalar2Minus, T3Scalar2Plus]
  ];
  lagForThreshold = RelabelIndices[Expand[built["LSM"] + freeEigen + rotated]];
  validEigen = CheckAbort[UsingFrontEnd[CheckLagrangian[lagForThreshold]],$Aborted];
  If[validEigen =!= True,
    Export[FileNameJoin[{outDir,"self_mass_basis_check_failed.inputform.txt"}],
      ToString[InputForm[lagForThreshold]],"Text"];
    stop["Real self-bilinear mass-eigenfield Lagrangian failed CheckLagrangian"]];
  selfMetadata = <|
    "mass_basis_kind"->"RealSelfBilinearSplitLightFields",
    "split_species"->selfSpecies,
    "original_scalar"->ToString[originalField,InputForm],
    "minus_field"->ToString[minusField,InputForm],
    "plus_field"->ToString[plusField,InputForm],
    "minus_mass_symbol"->ToString[minusMass,InputForm],
    "plus_mass_symbol"->ToString[plusMass,InputForm],
    "mass_relation"->"Mminus^2=MS^2-2 Re(kappa); Mplus^2=MS^2+2 Re(kappa)",
    "scalar_mass_components_remain_light"->True,
    "real_bilinear_mass_basis_candidate"->True,
    "complex_self_bilinear_phase_supported"->False,
    "holomorphic_bilinear_absorbed_into_split_free_masses"->True,
    "field_basis_normalization_physically_certified"->False
  |>;
  Export[FileNameJoin[{outDir,"self_mass_basis.json"}],selfMetadata,"RawJSON"];
  Print["F-FIRST: diagonal neutral self-bilinear; Light fields=",
    minusField,", ",plusField,"; original full interactions rotated"];
];

WriteString[$Output,"F-FIRST: model built; calling actual Matchete F-only threshold\n"];
result = CheckAbort[UsingFrontEnd[RunSequentialT3Matching[
  lagForThreshold,model,{{"F"}},5,loopOrder,outDir,
  StringReplace[modelName,{"+"->"p","-"->"m"}]]],$Aborted];
If[!AssociationQ[result] || Lookup[result,"Status",""] =!= "Success" ||
   Length[Lookup[result,"Stages",{}]] =!= 1,
  stop["Matchete F-only matching failed (inspect wolframscript log)"]];
stage = First[result["Stages"]];
If[Lookup[stage,"IntegratedFields",{}] =!= {"F"},
  stop["Unexpected integrated particle inventory"]];
If[!FreeQ[stage["TreeLagrangian"],Field[NewFermion,___]],
  stop["Integrated heavy F remains in tree EFT"]];
(* The pre-existing RunMatching.wl exporter counts only NewScalar1/2.
   A self-bilinear split renames one of those to TWO real, Light scalars;
   otherwise its old Wilson selector silently loses the corresponding terms.
   Re-export the matching-generated full LLSS operator inventory with the
   split field names and exact CG tensors, without modifying RunMatching.wl. *)
If[selfQ,
  originalSeedFiles = FileNames["*wilson_seed.json",
    FileNameJoin[{outDir,"data"}]];
  If[Length[originalSeedFiles] =!= 1,
    stop["Expected one production Wilson seed before split-field recataloguing"]];
  treeTerms = Module[{t = Expand[stage["TreeLagrangian"]]},
    If[Head[t] === Plus, List @@ t, {t}]];
  scalarLabels = {"Field[NewScalar1", "Field[NewScalar2",
    "Field[T3Scalar1Minus", "Field[T3Scalar1Plus",
    "Field[T3Scalar2Minus", "Field[T3Scalar2Plus"};
  splitTerms = Select[treeTerms, Function[term,
    Module[{txt = ToString[InputForm[term]], cnt},
      cnt = Total[StringCount[txt, #] & /@ scalarLabels];
      StringContainsQ[txt, "GammaCC"] && cnt === 2
    ]]];
  If[splitTerms === {},
    stop["No GammaCC with two light scalar factors found in split-field tree EFT"]];
  (* Require a matching-generated operator containing the rotated scalar. *)
  splitLabel = If[selfSpecies === 1,"Field[T3Scalar1","Field[T3Scalar2"];
  If[!AnyTrue[splitTerms,
    StringContainsQ[ToString[InputForm[#]],splitLabel] &],
    stop["No tree Wilson term contains the split scalar mass eigenfields"]];
  relevantCG = DeleteDuplicates @ Cases[HoldComplete @@ splitTerms,
    CG[name_,___] :> Replace[name,Bar[x_] :> x],Infinity];
  splitCGRegistry = Map[Function[name, Module[{reps,tensor},
    reps = Quiet @ Check[Matchete`PackageScope`$CGproperties[name,Indices],$Failed];
    tensor = Quiet @ Check[Matchete`CGManipulations`PackagePrivate`$CGtensors[name],$Failed];
    If[MemberQ[{$Failed},reps] || MemberQ[{$Failed},tensor] ||
       MissingQ[reps] || MissingQ[tensor],
      Nothing,
      <|"Name"->ToString[Unevaluated[name],InputForm],
        "RepsInputForm"->ToString[InputForm[reps]],
        "TensorInputForm"->ToString[InputForm[tensor]]|>
    ]]],relevantCG];
  If[Length[splitCGRegistry] =!= Length[relevantCG],
    stop["Incomplete SU2 CG registry for split-scalar tree Wilson sector"]];
  originalSeed = Import[First[originalSeedFiles],"RawJSON"];
  If[!AssociationQ[originalSeed],stop["Original Wilson seed malformed"]];
  (* Keep the unmodified production export for provenance. This filename
     does NOT match the validator's *wilson_seed.json glob. *)
  Export[FileNameJoin[{outDir,"data","unsplit_seed_archive.json"}],
    originalSeed,"RawJSON"];
  splitSeed = Join[originalSeed,<|
    "TreeWilsonTermCount"->Length[splitTerms],
    "TreeWilsonTerms"->MapIndexed[Function[{term,pos},
      Module[{txt = ToString[InputForm[term]]},<|
        "Index"->First[pos],
        "Chirality"->Which[StringContainsQ[txt,"Proj[-1]"],"PL",
          StringContainsQ[txt,"Proj[1]"],"PR",True,"Unknown"],
        "Scalar1Count"->Total[StringCount[txt,#] & /@
          {"Field[NewScalar1","Field[T3Scalar1Minus","Field[T3Scalar1Plus"}],
        "Scalar2Count"->Total[StringCount[txt,#] & /@
          {"Field[NewScalar2","Field[T3Scalar2Minus","Field[T3Scalar2Plus"}],
        "CGNames"->(ToString[Unevaluated[#],InputForm]& /@
          DeleteDuplicates@Cases[HoldComplete[term],
          CG[name_,___]:>Replace[name,Bar[x_]:>x],Infinity]),
        "TermInputForm"->txt|>]],splitTerms],
    "CGRegistry"->splitCGRegistry,
    "SelfBilinearMassBasis"->selfMetadata,
    "WilsonSeedSource"->"MatcheteFThresholdTreeReclassifiedForSplitLightScalarFields"
  |>];
  Export[First[originalSeedFiles],splitSeed,"RawJSON"];
  Print["F-FIRST: complete split-scalar Wilson terms=",Length[splitTerms]];
];

seedFiles = FileNames["*wilson_seed.json",FileNameJoin[{outDir,"data"}]];
If[Length[seedFiles] =!= 1,stop["Expected exactly one exported EFT1 Wilson seed JSON"]];
seed = Import[First[seedFiles],"RawJSON"];
If[!AssociationQ[seed] || Lookup[seed,"IntegratedFields",{}] =!= {"F"} ||
   !IntegerQ[Lookup[seed,"TreeWilsonTermCount",None]] ||
   Lookup[seed,"TreeWilsonTermCount",0] <= 0 ||
   Length[Lookup[seed,"TreeWilsonTerms",{}]] =!= Lookup[seed,"TreeWilsonTermCount",0],
   stop["F-only Wilson seed export missing or inconsistent"]];
If[AnyTrue[seed["TreeWilsonTerms"],
    StringContainsQ[Lookup[#,"TermInputForm",""],"Field[NewFermion"] &],
  stop["Wilson seed contains integrated fermion"]];
writeStatus[<|
  "status"->"FThresholdTreeWilsonExported",
  "integrated_fields"->{"F"}, "light_bsm_fields"->{"S1","S2"},
  "heavy_flavour_count"->3,
  "tree_wilson_term_count"->seed["TreeWilsonTermCount"],
  "wilson_seed_file"->FileNameTake[First[seedFiles]],
  "full_general_extra_yukawa_count"->built["AdditionalYukawasIncluded"],
  "full_general_quartic_count"->built["AdditionalQuarticsIncluded"],
  "full_general_quadratic_count"->built["AdditionalQuadraticsIncluded"],
  "self_bilinear_mass_basis"->selfMetadata,
  "raw_one_loop_F_matching_included"->(loopOrder==1),
  "hard_one_loop_MSbar_certified"->False,
  "eft1_wilson_anomalous_dimensions_implemented"->False,
  "scalar_threshold_matching_implemented"->False|>];
Print["F-FIRST OK: ",modelName," tree Wilson terms=",seed["TreeWilsonTermCount"]];
Exit[0];
(* END_BODY_fermion *)
];
If[$T3ThresholdMode === "fermion-real-singlet",
(* BEGIN_BODY_fermion-real-singlet *)
model = T3ModelFromClass["D", -2];
If[model === $Failed || model["Scalar2", "SU2"] =!= 1 ||
   model["Scalar2", "Y"] =!= 0,
  Print["ERROR: expected neutral SU(2) singlet S2 for D(-2)."]; Exit[5]
];
If[SetT3HeavyFields[{"F"}] === $Failed, Exit[6]];
build = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[model]], $Aborted];
If[!AssociationQ[build] || Lookup[build, "Status", ""] =!= "Success",
  Print["ERROR: full-general UV build failed: ",
    If[AssociationQ[build], Lookup[build, "Status", "Unknown"], build]];
  Exit[7]
];

accepted = ToString /@ Lookup[build, "AllowedInteractions", {}];
extraQ = Select[accepted, StringStartsQ[#, "T3ExtraQ_"] &];
extraM = Select[accepted, StringStartsQ[#, "T3ExtraM_"] &];
extraY = Select[accepted, StringStartsQ[#, "Yukawa2ConjugateScalar"] &];
If[Length[extraQ] =!= 5 || Length[extraM] =!= 1 ||
   Length[extraY] =!= 1 ||
   Lookup[build, "AdditionalQuarticsIncluded", -1] =!= 5 ||
   Lookup[build, "AdditionalQuadraticsIncluded", -1] =!= 1 ||
   Lookup[build, "AdditionalYukawasIncluded", -1] =!= 1 ||
   !TrueQ[Lookup[build, "AdditionalYukawasRequested", False]] ||
   !TrueQ[Lookup[build, "AdditionalQuadraticsRequested", False]],
  Print["ERROR: incomplete general interaction inventory."]; Exit[8]
];

Export[FileNameJoin[{outputDir, "general_uv_inventory.json"}], <|
  "Model" -> "D_-2", "BuildStatus" -> build["Status"],
  "AllowedInteractions" -> accepted,
  "AdditionalQuartics" -> extraQ,
  "AdditionalQuadratics" -> extraM,
  "AdditionalYukawas" -> extraY,
  "AdditionalQuarticsCount" -> Length[extraQ],
  "AdditionalQuadraticsCount" -> Length[extraM],
  "AdditionalYukawasCount" -> Length[extraY],
  "HeavyFieldsAtFirstThreshold" -> {"F"},
  "SymmetryCompletenessCertified" ->
    TrueQ[Lookup[build, "FullSymmetryCompletenessCertified", False]],
  "GeneralFermionFlavorMassCertified" ->
    TrueQ[Lookup[build, "FermionFlavorMassGeneralityCertified", False]]
|>, "RawJSON"];

(* Remove the original singlet before defining its two REAL mass eigenfields.
   F remains Heavy; S1, R and J remain Light at the first threshold. *)
(* Register each field independently.  Matchete can emit nonfatal
   messages when removing/redefining fields; a blanket Check[...;$Failed]
   wrongly turns any message into a hard failure and hides which definition
   was actually rejected.  Validate the resulting public registries instead. *)
removeResult = CheckAbort[RemoveField[NewScalar2], $Aborted];
Print["[mass basis] RemoveField[NewScalar2]: ", InputForm[removeResult]];
If[removeResult === $Aborted,
  Print["ERROR: old scalar removal aborted."]; Exit[9]
];

realRResult = CheckAbort[
  DefineField[T3S2R, Scalar, SelfConjugate -> True,
    Mass -> {Light, T3S2RMass}],
  $Aborted
];
Print["[mass basis] DefineField[T3S2R]: ", InputForm[realRResult]];

realIResult = CheckAbort[
  DefineField[T3S2I, Scalar, SelfConjugate -> True,
    Mass -> {Light, T3S2IMass}],
  $Aborted
];
Print["[mass basis] DefineField[T3S2I]: ", InputForm[realIResult]];

phaseResult = CheckAbort[
  DefineCoupling[T3S2Phase, SelfConjugate -> False],
  $Aborted
];
Print["[mass basis] DefineCoupling[T3S2Phase]: ", InputForm[phaseResult]];

(* These are Matchete's public registries.  Inspect the registrations,
   not the printed return values (which may depend on package version). *)
registeredFields = CheckAbort[GetFields[], $Aborted];
registeredCouplings = CheckAbort[GetCouplings[], $Aborted];
fieldRegistryText = ToString[registeredFields, InputForm];
couplingRegistryText = ToString[registeredCouplings, InputForm];
realRRegistered = StringContainsQ[fieldRegistryText, "T3S2R"];
realIRegistered = StringContainsQ[fieldRegistryText, "T3S2I"];
oldS2Registered = StringContainsQ[fieldRegistryText, "NewScalar2"];
phaseRegistered = StringContainsQ[couplingRegistryText, "T3S2Phase"];
registrationOk = !MemberQ[
    {removeResult, realRResult, realIResult, phaseResult,
     registeredFields, registeredCouplings},
    $Aborted | $Failed
  ] && realRRegistered && realIRegistered &&
  !oldS2Registered && phaseRegistered;

registrationAudit = <|
  "Status" -> If[registrationOk, "Success", "Failed"],
  "RemoveOldScalarReturn" -> ToString[removeResult, InputForm],
  "RealRDefinitionReturn" -> ToString[realRResult, InputForm],
  "RealIDefinitionReturn" -> ToString[realIResult, InputForm],
  "PhaseDefinitionReturn" -> ToString[phaseResult, InputForm],
  "RealRRegistered" -> realRRegistered,
  "RealIRegistered" -> realIRegistered,
  "OriginalComplexS2StillRegistered" -> oldS2Registered,
  "PhaseRegistered" -> phaseRegistered,
  "FieldRegistryPreview" -> StringTake[fieldRegistryText, UpTo[4000]],
  "CouplingRegistryHasPhase" -> phaseRegistered
|>;
Export[FileNameJoin[{outputDir, "scalar_registration_debug.json"}],
  registrationAudit, "RawJSON"];
Print["[mass basis] Registry audit: ",
  {realRRegistered, realIRegistered, oldS2Registered, phaseRegistered}];
If[!registrationOk,
  Print["ERROR: real singlet registry invalid. See scalar_registration_debug.json."];
  Exit[9]
];
eta = T3S2Phase[];

(* Treat the neutral holomorphic bilinear as part of the physical mass
   eigenvalues, NOT as an additional interaction insertion.  Both it and its
   HC must be removed, exactly twice.  The other terms are retained. *)
kappaName = "lambdaT3ExtraM000002I1";
uvInteraction = Expand[build["LInt"]];
terms = If[Head[uvInteraction] === Plus,
  List @@ uvInteraction, {uvInteraction}];
removed = Select[terms,
  StringContainsQ[ToString[#, InputForm], kappaName] &];
kept = Select[terms,
  !StringContainsQ[ToString[#, InputForm], kappaName] &];
If[Length[removed] =!= 2,
  Print["ERROR: expected exactly two conjugate S2 mass-bilinear terms; got ",
    Length[removed]]; Exit[10]
];

(* S2 = eta (R + i J)/sqrt(2).  These rules cover both the field and its
   conjugate, including any derivative labels, without changing SU(2) CGs. *)
realRules = {
  HoldPattern[Bar[Field[NewScalar2, Scalar, ix_, dx_]]] :>
    Bar[eta] (Field[T3S2R, Scalar, ix, dx] -
      I Field[T3S2I, Scalar, ix, dx])/Sqrt[2],
  HoldPattern[Field[NewScalar2, Scalar, ix_, dx_]] :>
    eta (Field[T3S2R, Scalar, ix, dx] +
      I Field[T3S2I, Scalar, ix, dx])/Sqrt[2]
};
rotatedInteraction = RelabelIndices[Expand[Total[kept] /. realRules]];
physicalFree = RelabelIndices[
  FreeLag[NewFermion, NewScalar1, T3S2R, T3S2I]
];
physicalLag = RelabelIndices[
  Expand[build["LSM"] + physicalFree + rotatedInteraction]
];
physicalText = ToString[physicalLag, InputForm];
If[StringContainsQ[physicalText, "Field[NewScalar2"] ||
   StringContainsQ[physicalText, kappaName] ||
   !StringContainsQ[physicalText, "Field[T3S2R"] ||
   !StringContainsQ[physicalText, "Field[T3S2I"],
  Print["ERROR: the real-scalar rotation is incomplete."]; Exit[11]
];
(* Do not allow a new quartic/Yukawa to disappear in the transformation. *)
quarticSymbols = Map[Function[q, Module[{parts},
  parts = StringSplit[StringDrop[q, StringLength["T3ExtraQ_"]], "_"];
  If[Length[parts] =!= 7, Return[$Failed]];
  "lambdaT3ExtraQ" <> StringJoin[Most[parts]] <> "I" <> Last[parts]
]], extraQ];
If[MemberQ[quarticSymbols, $Failed] ||
   !AllTrue[quarticSymbols,
     StringContainsQ[physicalText, #] &] ||
   !StringContainsQ[physicalText, "y2Conj"],
  Print["ERROR: general coupling lost in physical mass-basis rotation."];
  Exit[12]
];

Export[FileNameJoin[{outputDir, "scalar_mass_basis.json"}], <|
  "Model" -> "D_-2",
  "Status" -> "RealSingletMassBasisConstructedNotNumericallyCertified",
  "OriginalComplexField" -> "NewScalar2",
  "RealFields" -> {"T3S2R", "T3S2I"},
  "PhysicalFieldDefinition" -> "S2=eta*(R+i*J)/sqrt(2)",
  "PhaseConstraint" -> "Abs[eta]=1; kappa/eta^2=Abs[kappa]",
  "HolomorphicCoupling" -> kappaName,
  "LagrangianBilinearConvention" -> "+kappa*(S2dag)^2 + h.c.",
  "RealMassSquared" -> "MS2^2-2*Abs[kappa]",
  "ImagMassSquared" -> "MS2^2+2*Abs[kappa]",
  "MassPositivityCondition" -> "MS2^2>2*Abs[kappa]",
  "MatcheteRealMassParameters" -> {"T3S2RMass", "T3S2IMass"},
  "RemovedConjugateBilinearTermCount" -> Length[removed],
  "GeneralQuarticCouplingNames" -> quarticSymbols,
  "PhysicalMassRelationsImposedInMatchete" -> False,
  "ScalarThresholdPerformed" -> False
|>, "RawJSON"];
Export[FileNameJoin[{dataDir, "physical_uv_realbasis_inputform.txt"}],
  physicalText, "Text"];

Print["Checking rebuilt real-scalar free theory..."];
freeCheck = CheckAbort[
  UsingFrontEnd[CheckLagrangian[RelabelIndices[build["LSM"] + physicalFree]]],
  $Aborted
];
Print["  free check: ", InputForm[freeCheck]];
If[freeCheck =!= True, Exit[13]];
Print["Checking FULL general D(-2) physical Lagrangian..."];
fullCheck = CheckAbort[
  UsingFrontEnd[CheckLagrangian[physicalLag]], $Aborted
];
Print["  physical check: ", InputForm[fullCheck]];
If[fullCheck =!= True,
  Print["ERROR: mass-basis full Lagrangian is not valid."]; Exit[14]
];

(* One stage only; avoid RunSequentialT3Matching's old NewScalar2-only
   intermediate tensor exporter, which would misclassify the real fields. *)
Print["=== D(-2), real scalar basis: tree matching ONLY F ==="];
treeResult = CheckAbort[
  UsingFrontEnd[RunT3Matching[physicalLag, 5, 0]], $Aborted
];
If[!AssociationQ[treeResult] ||
   Lookup[treeResult, "Status", ""] =!= "Success",
  Print["ERROR: fermion tree matching failed: ",
    If[AssociationQ[treeResult], Lookup[treeResult, "Status", ""], treeResult]];
  Exit[15]
];
tree = CompactExplicitEFT[treeResult];
transitionTree = CanonicalTransitionEFT[treeResult];
If[MemberQ[{$Failed, $Aborted}, tree] ||
   MemberQ[{$Failed, $Aborted}, transitionTree],
  Print["ERROR: fermion tree EFT canonicalisation failed."]; Exit[16]
];
Print["=== D(-2), real scalar basis: one-loop matching ONLY F ==="];
loopResult = CheckAbort[
  UsingFrontEnd[RunT3Matching[physicalLag, 5, 1]], $Aborted
];
If[!AssociationQ[loopResult] ||
   Lookup[loopResult, "Status", ""] =!= "Success",
  Print["ERROR: fermion one-loop matching failed: ",
    If[AssociationQ[loopResult], Lookup[loopResult, "Status", ""], loopResult]];
  Exit[17]
];
full = CompactExplicitEFT[loopResult];
transitionFull = CanonicalTransitionEFT[loopResult];
If[MemberQ[{$Failed, $Aborted}, full] ||
   MemberQ[{$Failed, $Aborted}, transitionFull],
  Print["ERROR: fermion one-loop EFT canonicalisation failed."]; Exit[18]
];
loopCorrection = Expand[full - tree];

(* Export native results and the exact physical-basis operator inventory. *)
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_tree.wxf"}], tree, "WXF"];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_loop.wxf"}],
  loopCorrection, "WXF"];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_transition_tree.wxf"}],
  transitionTree, "WXF"];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_transition_full.wxf"}],
  transitionFull, "WXF"];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_tree_inputform.txt"}],
  ToString[tree, InputForm], "Text"];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_loop_inputform.txt"}],
  ToString[loopCorrection, InputForm], "Text"];

expanded = Expand[tree];
allTerms = If[Head[expanded] === Plus, List @@ expanded, {expanded}];

(* A field written as Field[...]^n or Bar[Field[...]]^n counts as n
   scalar legs.  StringCount[text, "Field[..."] counts only the base once,
   so it silently excludes many holomorphic D(-2) quartics.  Count powers
   without evaluating or rewriting Matchete's private-context Field objects. *)
ClearAll[T3D2MatchingSquareEnd, T3D2ScalarFactorDegree];
T3D2MatchingSquareEnd[text_String, first_Integer] := Module[
  {depth = 0, p, char},
  For[p = first, p <= StringLength[text], p++,
    char = StringTake[text, {p}];
    If[char === "[", depth++];
    If[char === "]",
      depth--;
      If[depth === 0, Return[p]]
    ];
  ];
  $Failed
];
T3D2ScalarFactorDegree[text_String] := Module[
  {starts, total = 0, at, fragment, close, bar, tail,
   powers, degree, expected = {"H", "NewScalar1", "T3S2R", "T3S2I"}},
  starts = StringPosition[text, "Field["];
  Do[
    at = pos[[1]];
    fragment = StringDrop[text, at - 1];
    If[!AnyTrue[expected,
       StringStartsQ[fragment, "Field[" <> # <> ", Scalar"] &],
       Continue[]
    ];
    close = T3D2MatchingSquareEnd[text, at + 5];
    If[close === $Failed, Return[$Failed]];
    bar = at >= 5 &&
      StringTake[text, {at - 4, at - 1}] === "Bar[" &&
      close < StringLength[text] &&
      StringTake[text, {close + 1}] === "]";
    tail = StringDrop[text, close + If[bar, 1, 0]];
    powers = StringCases[tail, RegularExpression["^\\^[0-9]+"]];
    degree = If[powers === {}, 1, ToExpression[StringDrop[First[powers], 1]]];
    If[!IntegerQ[degree] || degree < 1 || degree > 8,
      Return[$Failed]
    ];
    total += degree,
    {pos, starts}
  ];
  total
];

wilsonTerms = Select[allTerms, Function[t,
  Module[{s = ToString[t, InputForm]},
    (* Existing LLSS export does not include operators with Higgs legs. *)
    StringContainsQ[s, "GammaCC"] &&
      T3D2ScalarFactorDegree[s] === 2 &&
      !StringContainsQ[s, "Field[H, Scalar"]
  ]
]];
treeText = ToString[tree, InputForm];
fermionAbsent = !StringContainsQ[treeText, "Field[NewFermion"];
s1Present = StringContainsQ[treeText, "Field[NewScalar1"];
rPresent = StringContainsQ[treeText, "Field[T3S2R"];
iPresent = StringContainsQ[treeText, "Field[T3S2I"];
oldS2Absent = !StringContainsQ[treeText, "Field[NewScalar2"];
qInEft = AllTrue[quarticSymbols, StringContainsQ[treeText, #] &];
yConjInEft = StringContainsQ[treeText, "y2Conj"];
If[!fermionAbsent || !s1Present || !rPresent || !iPresent ||
   !oldS2Absent || !qInEft || !yConjInEft || Length[wilsonTerms] == 0,
  Print["ERROR: real-basis EFT1 operator-preservation check failed: ",
    {fermionAbsent,s1Present,rPresent,iPresent,oldS2Absent,qInEft,
     yConjInEft,Length[wilsonTerms]}]; Exit[19]
];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_wilson_inventory.json"}], <|
  "Format" -> "D_m2_realbasis_wilson_inventory_not_tensor_adapter_input",
  "Status" -> "Success",
  "TreeWilsonTermCount" -> Length[wilsonTerms],
  "TreeWilsonTermsInputForm" -> (ToString[#, InputForm] & /@ wilsonTerms),
  "PhysicalScalarNames" -> {"NewScalar1", "T3S2R", "T3S2I"},
  "StandardComplexScalarTensorAdapterCompatible" -> False
|>, "RawJSON"];
Export[FileNameJoin[{outputDir, "first_threshold_status.json"}], <|
  "Status" -> "Success", "Model" -> "D_-2",
  "ThresholdPlan" -> {{"F"}}, "IntegratedFields" -> {"F"},
  "ActiveFields" -> {"S1", "S2R", "S2I"},
  "FermionAbsentFromEFT1Tree" -> fermionAbsent,
  "Scalar1PresentInEFT1Tree" -> s1Present,
  "RealScalarRPresentInEFT1Tree" -> rPresent,
  "RealScalarIPresentInEFT1Tree" -> iPresent,
  "OriginalComplexS2AbsentFromEFT1Tree" -> oldS2Absent,
  "GeneralExtraQuarticsRetained" -> qInEft,
  "ExtraYukawaRetainedInEFT1" -> yConjInEft,
  "TreeWilsonTermCount" -> Length[wilsonTerms],
  "ScalarMassBasisDiagonalized" -> True,
  "PhysicalMassRelationsImposed" -> False,
  "ScalarThresholdPerformed" -> False,
  "IntermediateWilsonRunningPerformed" -> False,
  "StandardComplexScalarTensorAdapterCompatible" -> False
|>, "RawJSON"];

(* -------------------------------------------------------------------- *)
(* Export exact D(-2) real-basis EFT1 tensor inputs.                     *)
(*                                                                         *)
(* This deliberately does not invoke the original complex-S2 exporter.     *)
(* CG tensors are read from the SAME live kernel as fermion matching, so    *)
(* that tree-level effective SU(2) contractions are exported exactly.      *)
(* -------------------------------------------------------------------- *)
(* Matchete can place CG heads in private contexts after matching.  In
   particular a literal Cases[..., CG[...], Infinity] can miss T3MixCG even
   though the InputForm terms contain it.  Harvest the exact serialized CG
   names, as the Python tensor adapter does, and resolve those names against
   the SAME live registry.  Do not infer or substitute CG components. *)
ClearAll[T3D2CGNames, T3D2CGRegistry];
T3D2CGNames[terms_List] := DeleteDuplicates @ Flatten[
  Map[
    Function[term,
      StringCases[
        ToString[term, InputForm],
        RegularExpression["CG\\[\\s*(?:Bar\\[\\s*)?([A-Za-z$][A-Za-z0-9$]*)"] -> "$1"
      ]
    ],
    terms
  ]
];

T3D2CGRegistry[terms_List] := Module[
  {names, items, reps, tensor, name, nameText, repText, tensorText},
  names = T3D2CGNames[terms];
  items = Table[
    nameText = names[[k]];
    (* Restricted ASCII symbol grammar above prevents arbitrary WL input.
       Resolving in this kernel preserves the existing CG registry. *)
    name = Quiet @ Check[ToExpression[nameText, InputForm], $Failed];
    If[name === $Failed || Head[name] =!= Symbol,
      Print["ERROR: CG name cannot be resolved: ", nameText];
      Return[$Failed]
    ];
    reps = Quiet @ Check[
      Matchete`PackageScope`$CGproperties[name, Indices], $Failed];
    tensor = Quiet @ Check[
      Matchete`CGManipulations`PackagePrivate`$CGtensors[name], $Failed];
    repText = ToString[reps, InputForm];
    tensorText = ToString[tensor, InputForm];
    If[MemberQ[{reps, tensor}, $Failed] ||
       MissingQ[reps] || MissingQ[tensor] ||
       !StringStartsQ[repText, "{"] ||
       !StringStartsQ[tensorText, "SparseArray["],
      Print["ERROR: no usable registered CG for ", nameText,
        "; representations: ", StringTake[repText, UpTo[120]],
        "; tensor: ", StringTake[tensorText, UpTo[120]]];
      Return[$Failed]
    ];
    <|"Name" -> nameText,
      "RepsInputForm" -> repText,
      "TensorInputForm" -> tensorText|>,
    {k, Length[names]}
  ];
  If[!ListQ[items] || Length[items] =!= Length[names],
     Return[$Failed]];
  items
];

realWilsonRecords = MapIndexed[Function[{t, pos},
  Module[{s = ToString[t, InputForm]},
    <|"Index" -> First[pos],
      "Chirality" -> Which[
        StringContainsQ[s, "Proj[-1]"], "PL",
        StringContainsQ[s, "Proj[1]"], "PR",
        True, "Unknown"],
      "TermInputForm" -> s|>
  ]], wilsonTerms];

realQuarticTerms = Select[allTerms, Function[t,
  Module[{s = ToString[t, InputForm]},
    T3D2ScalarFactorDegree[s] === 4 &&
    !StringContainsQ[s, ", Fermion,"] &&
    !StringContainsQ[s, "FieldStrength["] &&
    !StringContainsQ[s, "GammaM["] &&
    !StringContainsQ[s, "CovariantD["]
  ]
]];
realQuarticRecords = MapIndexed[Function[{t, pos},
  <|"Index" -> First[pos], "TermInputForm" -> ToString[t, InputForm]|>
], realQuarticTerms];

realWilsonCGNames = T3D2CGNames[wilsonTerms];
realQuarticCGNames = T3D2CGNames[realQuarticTerms];
Print["[real EFT1 CG] Wilson references: ", realWilsonCGNames];
Print["[real EFT1 CG] Quartic references: ", realQuarticCGNames];
realWilsonCGRegistry = T3D2CGRegistry[wilsonTerms];
realQuarticCGRegistry = T3D2CGRegistry[realQuarticTerms];
realCGExportedWilson = If[ListQ[realWilsonCGRegistry],
  Lookup[realWilsonCGRegistry, "Name", {}], {}];
realCGExportedQuartic = If[ListQ[realQuarticCGRegistry],
  Lookup[realQuarticCGRegistry, "Name", {}], {}];
realCGMissingWilson = Complement[realWilsonCGNames, realCGExportedWilson];
realCGMissingQuartic = Complement[realQuarticCGNames, realCGExportedQuartic];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_cg_registry_audit.json"}],
  <|
    "Status" -> If[realWilsonCGRegistry =!= $Failed &&
      realQuarticCGRegistry =!= $Failed &&
      realCGMissingWilson === {} && realCGMissingQuartic === {},
      "Success", "Failed"],
    "ReferencedWilsonCGNames" -> realWilsonCGNames,
    "ExportedWilsonCGNames" -> realCGExportedWilson,
    "MissingWilsonCGNames" -> realCGMissingWilson,
    "ReferencedQuarticCGNames" -> realQuarticCGNames,
    "ExportedQuarticCGNames" -> realCGExportedQuartic,
    "MissingQuarticCGNames" -> realCGMissingQuartic
  |>, "RawJSON"];
If[realWilsonCGRegistry === $Failed || realQuarticCGRegistry === $Failed ||
   realCGMissingWilson =!= {} || realCGMissingQuartic =!= {},
  Print["ERROR: real-basis CG export incomplete; Wilson missing: ",
    realCGMissingWilson, "; quartic missing: ", realCGMissingQuartic];
  Print["See data/eft1_after_F_realbasis_cg_registry_audit.json"];
  Exit[20]
];
realQuarticTexts = Lookup[realQuarticRecords, "TermInputForm", {}];
(* Keep a machine-readable inventory even when selection fails.  Every
   original extra coupling must be visible in the SELECTED quartic terms. *)
missingQuartics = Select[quarticSymbols,
  Function[q, !AnyTrue[realQuarticTexts, StringContainsQ[#, q] &]]
];
seedAudit = <|
  "Status" -> If[Length[realWilsonRecords] === Length[wilsonTerms] &&
    Length[realQuarticRecords] > 0 && missingQuartics === {},
    "Success", "Failed"],
  "TreeWilsonTerms" -> Length[wilsonTerms],
  "WilsonCGNamesReferenced" -> realWilsonCGNames,
  "QuarticCGNamesReferenced" -> realQuarticCGNames,
  "CGRegistryComplete" ->
    (realCGMissingWilson === {} && realCGMissingQuartic === {}),
  "SelectedQuarticTermCount" -> Length[realQuarticRecords],
  "ExtraQuarticsMissingFromSelectedTerms" -> missingQuartics,
  "GeneralQuarticsPresentInFullTree" ->
    Select[quarticSymbols, StringContainsQ[treeText, #] &],
  "SelectedScalarQuarticDegreeCounts" ->
    (T3D2ScalarFactorDegree /@ realQuarticTexts),
  "SelectedQuarticTermPreviews" ->
    (StringTake[#, UpTo[200]] & /@ Take[realQuarticTexts,
       UpTo[6]])
|>;
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_tensor_seed_audit.json"}],
  seedAudit, "RawJSON"];
If[seedAudit["Status"] =!= "Success",
  Print["ERROR: real-basis tensor seed incomplete: missing quartics=",
    missingQuartics, "; selected quartic terms=", Length[realQuarticRecords]];
  Print["See data/eft1_after_F_realbasis_tensor_seed_audit.json"];
  Exit[21]
];

Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_wilson_tensor_seed.json"}],
  <|"Status" -> "Success", "Model" -> "D_-2",
    "PhysicalScalarNames" -> {"NewScalar1", "T3S2R", "T3S2I"},
    "TreeWilsonTermCount" -> Length[realWilsonRecords],
    "TreeWilsonTerms" -> realWilsonRecords,
    "CGRegistry" -> realWilsonCGRegistry|>, "RawJSON"];
Export[FileNameJoin[{dataDir, "eft1_after_F_realbasis_quartic_tensor_seed.json"}],
  <|"Status" -> "Success", "Model" -> "D_-2",
    "PhysicalScalarNames" -> {"H", "NewScalar1", "T3S2R", "T3S2I"},
    "ScalarQuarticTermCount" -> Length[realQuarticRecords],
    "ScalarQuarticTerms" -> realQuarticRecords,
    "CGRegistry" -> realQuarticCGRegistry|>, "RawJSON"];
Print["[real EFT1 tensor seeds] ", Length[realWilsonRecords],
  " tree LLSS terms, ", Length[realQuarticRecords],
  " scalar quartic terms; CG registries ",
  Length[realWilsonCGRegistry], "/", Length[realQuarticCGRegistry]];

Print["SUCCESS: general D(-2) first threshold in real-S2 basis."];
Print["Real-scalar EFT1 Wilson RGE and scalar threshold remain separate tasks."];
Exit[0];
(* END_BODY_fermion-real-singlet *)
];
If[$T3ThresholdMode === "scalar-ordinary",
(* BEGIN_BODY_scalar-ordinary *)
T3AlphaKey[term_] := Module[{ids, rules},
  ids = DeleteDuplicates @ Cases[HoldComplete[term], Index[_, _], Infinity];
  rules = Table[With[{rep = ids[[i, 2]], slot = i},
    ids[[i]] -> Index[Symbol["Global`T3GenericDummy" <> ToString[slot]], rep]],
    {i, Length[ids]}];
  T3Text[term /. rules]
];
model = T3ModelFromClass[modelClass, alpha, 3];
If[!AssociationQ[model], T3Fail[6, "Unknown model in T3 catalogue"]];
label = modelClass <> "_" <> If[alpha >= 0, "+", ""] <> ToString[alpha];
(* This first physics backend handles the ordinary mass class ONLY. *)
If[!AssociationQ[T3ScalarThresholdSpec[model,"ordinary"]],
  T3Fail[7, "Special scalar mass model requires physical mass-basis matching"]
];
If[SetT3HeavyFields[{"F"}] === $Failed,
  T3Fail[8, "Cannot reconstruct the full-general F-only UV registry"]
];
built = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[model]], $Aborted];
If[!AssociationQ[built] || Lookup[built, "Status", ""] =!= "Success" ||
   !TrueQ[Lookup[built, "AllScalarExtensionsRequested", False]] ||
   Lookup[built, "AdditionalQuadraticsIncluded", -1] =!= 0 ||
   Lookup[built, "AdditionalYukawasIncluded", -1] =!= 0 ||
   If[extendedInventory,
      Lookup[built, "AdditionalQuarticsIncluded", -1] =!=
        Lookup[built, "AdditionalQuarticsExpected", -2] ||
      Lookup[built, "AdditionalQuarticsIncluded", -1] =!=
        If[MemberQ[{"B", "C"}, modelClass], 1, 0],
      Lookup[built, "AdditionalQuarticsIncluded", -1] =!= 0],
  T3Fail[9, "Ordinary inventory incomplete or unexpected for the selected baseline/extended mode"]
];
(* Use source-derived actual first-threshold EFT1, not a new symbolic estimate. *)
treeString = Import[sourceFiles[[1]], "Text"];
If[!StringQ[treeString] || StringLength[treeString] < 1000 ||
    StringContainsQ[treeString, "Field[NewFermion,"] ||
    !StringContainsQ[treeString, "Field[NewScalar1,"] ||
    !StringContainsQ[treeString, "Field[NewScalar2,"],
  T3Fail[10, "InputForm does not encode an F-free EFT1 containing both heavy scalars"]
];
tree = Quiet @ Check[ToExpression[treeString, InputForm], $Failed];
If[tree === $Failed || AtomQ[tree], T3Fail[11, "Invalid saved tree InputForm"]];
seeds = Quiet @ Check[Import[#, "RawJSON"] & /@ sourceFiles[[2 ;; 3]], $Failed];
If[!ListQ[seeds] || !AllTrue[seeds, AssociationQ] ||
   Lookup[seeds[[1]], "IntegratedFields", {}] =!= {"F"} ||
   Lookup[seeds[[1]], "ActiveHeavyFields", {}] =!= {"S1", "S2"} ||
   Lookup[seeds[[1]], "TreeWilsonTermCount", 0] < 2,
  T3Fail[12, "Saved native F-only LLSS seed incomplete"]
];
(* Full general Lagrangian re-creates the native CG registry; additionally
   import exactly the CG tensors used by first-threshold EFT1. *)
restored = T3RestoreSeedCGs[seeds,
  Function[item,T3Fail[13,"Native CG restoration failed",<|"Name"->item["Name"]|>]]];
(* Important: retain all exact EFT1 operators and the pure SM. *)
scalarSpec = T3RestoreScalarThresholdRegistry[model,"ordinary",
  Function[{},T3Fail[14,"Cannot classify ordinary scalar threshold"]],
  Function[{},T3Fail[14,"Cannot register both scalars as heavy and remove F"]]];

fields = GetFields[];
heavyFlags = TrueQ /@ (Lookup[Lookup[fields, #, <||>], Heavy, False] & /@
  {NewScalar1, NewScalar2});
If[heavyFlags =!= {True, True} || KeyExistsQ[fields, NewFermion],
  T3Fail[15, "Invalid scalar-only heavy field registry"]
];
missingCGNames = T3MissingCGNames[{tree}];
If[missingCGNames =!= {},
  T3Fail[15,"Saved EFT1 contains unregistered CG tensors",
    <|"Names"->(T3Text /@ missingCGNames)|>]];
(* Matchete tree was produced with both scalars LIGHT. Promote exactly their
   two physical mass labels to EFTOrder 0 for the scalar threshold. *)
promote[x_] := T3ScalarMassOrder[x,scalarSpec["masses"],1,0];
demote[x_] := T3ScalarMassOrder[x,scalarSpec["masses"],0,1];
sourceCounts = (Count[tree, Matchete`Coupling[#, {}, 1], Infinity] & /@
   {MS1, MS2});
(* D(+2) source error, demonstrated by the failed local CheckLagrangian:
     y1[p,r] y2[q,r] / MF[r]  -> NFlavor[r] occurs THREE times.
   This is a diagonal heavy-mass *coefficient*, not a valid Matchete
   contraction. Replacing only MF[r] by symbolic MF[] produces a one-heavy-
   eigenvalue scalar-matching TEMPLATE while retaining both Yukawa matrices
   and the full lepton flavour structure. The original tree is unchanged.
   It is incorrect to evaluate this template once with an average MF and
   claim a full three-mass result. A downstream assembler must evaluate at
   each MF_r using y1[:,r], y2[:,r] and sum the resulting C5 matrices. *)
indexedMFPattern = HoldPattern[Matchete`Coupling[MF, {_}, 0]];
indexedMF = Cases[tree, indexedMFPattern, Infinity];
indexedMFCount = Length[indexedMF];
expectedWilsonTerms = If[extendedInventory && !MemberQ[{"B"}, modelClass], 4, 2];
indexedMFNFlavor = AllTrue[indexedMF,
   StringContainsQ[T3Text[#], "NFlavor"] &];
If[indexedMFCount =!= seeds[[1]]["TreeWilsonTermCount"] ||
   !indexedMFNFlavor || indexedMFCount =!= expectedWilsonTerms,
  T3Fail[17, "Unexpected diagonal NFlavor mass pattern or operator count: cannot construct a one-eigenvalue template"]
];
Print["[ordinary-hard] Source: ", indexedMFCount,
  " indexed MF[r] factors; constructing one-heavy-eigenvalue matching template"];
perEigenvalueTree = tree /. indexedMFPattern :> Matchete`Coupling[MF, {}, 0];
If[Count[perEigenvalueTree, indexedMFPattern, Infinity] =!= 0 ||
   Count[perEigenvalueTree, Matchete`Coupling[MF, {}, 0], Infinity] =!= indexedMFCount,
  T3Fail[17, "F-mass template substitution did not preserve both LLSS sources"]
];
(* Capture-safe renaming is needed because a textual InputForm import can
   reuse identical dummy names for Flavor and NFlavor indices. *)
renamedTree = CheckAbort[RelabelIndices[perEigenvalueTree], $Aborted];
If[renamedTree === $Failed || renamedTree === $Aborted,
  T3Fail[17, "Per-eigenvalue flavour-index relabelling failed"]
];
(* Reversible mass promotion is audited BEFORE dummy relabelling. *)
promotedUnrelabeled = promote[perEigenvalueTree];
matchInput = promote[renamedTree];
promotedCounts = (Count[matchInput, Matchete`Coupling[#, {}, 0], Infinity] & /@
   {MS1, MS2});
staleCounts = (Count[matchInput, Matchete`Coupling[#, {}, 1], Infinity] & /@
   {MS1, MS2});
reversible = TrueQ[demote[promotedUnrelabeled] === perEigenvalueTree];
promotionOK = AllTrue[sourceCounts, # > 0 &] &&
  sourceCounts === promotedCounts && staleCounts === {0, 0} && reversible;
terms = T3Parts[matchInput];
heavyDegrees = T3Degree /@ terms;
quadratics = Select[terms, T3Degree[#] === 2 &&
    AllTrue[T3AllFields[#], MemberQ[{"NewScalar1", "NewScalar2"}, #] &] &];
free = CheckAbort[UsingFrontEnd[
  RelabelIndices[Expand[FreeLag[NewScalar1, NewScalar2]]]], $Aborted];
If[free === $Aborted || free === $Failed,
  T3Fail[16, "Heavy scalar FreeLag could not be generated"]
];
freeQuadratics = Select[T3Parts[free], T3Degree[#] === 2 &&
    AllTrue[T3AllFields[#], MemberQ[{"NewScalar1", "NewScalar2"}, #] &] &];
quadraticOK = Sort[T3AlphaKey /@ quadratics] ===
   Sort[T3AlphaKey /@ freeQuadratics];
noOddHeavy = Count[heavyDegrees, 1 | 3] === 0;
inputOK = promotionOK && quadraticOK && noOddHeavy;
audit = <|
  "Status" -> If[inputOK, "Passed", "Failed"],
  "Model" -> label,
  "InputSource" -> sourceFiles[[1]],
  "TreeSourceBytes" -> StringLength[treeString],
  "FullGeneralOrdinaryInventoryVerified" -> True,
  "AdditionalQuarticsRetained" -> Lookup[built, "AdditionalQuarticsIncluded", -1],
  "HeavyScalarNames" -> {"NewScalar1", "NewScalar2"},
  "IntegratedFermionStillRegistered" -> KeyExistsQ[fields, NewFermion],
  "RestoredNativeCGCount" -> restored,
  "TreeWilsonTermCount" -> seeds[[1]]["TreeWilsonTermCount"],
  "ModelSpecificExpectedTreeWilsonTermCount" -> expectedWilsonTerms,
  "OriginalLightMassCounts" -> sourceCounts,
  "IndexedFermionMassFactorsInOriginalTree" -> indexedMFCount,
  "DiagonalNFlavorMassIndexEliminatedForTemplate" -> True,
  "ExactFermionMassSpectrumEncodedInTemplate" -> False,
  "PerEigenvalueHeavyMassSumRequired" -> True,
  "OriginalFermionTreeUnmodified" -> True,
  "PromotedHeavyMassCounts" -> promotedCounts,
  "StaleLightMassCounts" -> staleCounts,
  "MassPromotionReversible" -> reversible,
  "PureHeavyQuadraticEqualToFreeLag" -> quadraticOK,
  "PureHeavyQuadraticCount" -> Length[quadratics],
  "OddHeavyScalarDegreeAbsent" -> noOddHeavy,
  "RawOneLoopMatchAttempted" -> False,
  "FullSequentialC5Certified" -> False
|>;
T3Save[auditPath, audit];
If[!inputOK, T3Fail[17, "Saved EFT1 mass/FreeLag audit failed; Match NOT attempted"]];
Print["[ordinary-hard] Checking complete scalar EFT1..."];
check = TimeConstrained[CheckAbort[
  UsingFrontEnd[CheckLagrangian[matchInput]], $Aborted], limit, $TimedOut];
audit = Join[audit, <|"CheckLagrangianResult" -> T3Text[check],
  "CheckLagrangianPassed" -> TrueQ[check]|>];
T3Save[auditPath, audit];
If[check =!= True, T3Fail[18, "Complete EFT1 CheckLagrangian failed; Match NOT attempted"]];
Print["[ordinary-hard] Running independent scalar-only Match at one loop..."];
raw = TimeConstrained[CheckAbort[UsingFrontEnd[
  Match[matchInput, EFTOrder -> 5, LoopOrder -> 1]], $Aborted],
  limit, $TimedOut];
If[MemberQ[{$Failed, $Aborted, $TimedOut}, raw] || AtomQ[raw] ||
   FreeQ[raw, hbar] || T3HasHeavy[raw],
  T3Fail[19, "Scalar-only Match failed, timed out, lacks hbar or retained heavy fields"]
];
Export[FileNameJoin[{outputDir, "hard_raw.wxf"}], raw, "WXF"];
(* Reuse the exact D(-2) reduction order, not a one-scale C5 shortcut. *)
current = raw;
steps = {"GreensSimplify", "EOMSimplify", "EvaluateLoopFunctions",
  "ReplaceEffectiveCouplings"};
Do[
  next = TimeConstrained[CheckAbort[UsingFrontEnd[Switch[steps[[i]],
     "GreensSimplify", GreensSimplify[current],
     "EOMSimplify", EOMSimplify[current],
     "EvaluateLoopFunctions", EvaluateLoopFunctions[current],
     "ReplaceEffectiveCouplings", ReplaceEffectiveCouplings[current],
     _, $Failed]], $Aborted], limit, $TimedOut];
  If[MemberQ[{$Failed, $Aborted, $TimedOut}, next] || AtomQ[next],
    T3Fail[20, "Post-processing failed at " <> steps[[i]]]];
  current = next;
  Export[FileNameJoin[{outputDir, "hard_step_" <> ToString[i] <> ".wxf"}],
    current, "WXF"],
  {i, Length[steps]}
];
hard = Expand[hbar Coefficient[Expand[current], hbar, 1]];
If[hard === 0 || T3HasHeavy[hard],
  T3Fail[21, "Processed hard O(hbar) sector empty or retains heavy fields"]
];
Export[FileNameJoin[{outputDir, "hard_hbar_sector.wxf"}], hard, "WXF"];
extract = TimeConstrained[CheckAbort[
  ExtractWeinbergCoefficient[hard], $Aborted], limit, $TimedOut];
If[!AssociationQ[extract] || Lookup[extract, "Status", ""] =!= "Success" ||
   MissingQ[Lookup[extract, "Coefficient", Missing["NotFound"]]],
  T3Fail[22, "Independent hard Weinberg extraction unavailable"]
];
Export[FileNameJoin[{outputDir, "hard_c5_candidate.txt"}],
  T3Text[extract["Coefficient"]], "Text"];
T3Save[reportPath, <|
  "Status" -> "HardScalarCandidateExported", "Model" -> label,
  "HardOneLoopMatched" -> True,
  "HardHbarSectorExtracted" -> True,
  "PerHeavyMassEigenvalueTemplate" -> True,
  "ModelSpecificExpectedTreeWilsonTermCount" -> expectedWilsonTerms,
  "AdditionalQuarticsRetained" -> Lookup[built, "AdditionalQuarticsIncluded", -1],
  "ThreeHeavyMassNumericalSumImplemented" -> False,
  "OriginalFermionFirstTreeModified" -> False,
  "ScalarMassPromotionOnly" -> True,
  "FermionMatchingRecomputed" -> False,
  "DirectEFT1RunningAdded" -> False,
  "InheritedOneLoopAdded" -> False,
  "WeinbergExtractionStatus" -> extract["Status"],
  "HardWeinbergTermCount" -> Lookup[extract, "TermCount", 0],
  "CompleteC5Assembled" -> False,
  "FullSequentialC5Certified" -> False,
  "SU2NormalizationIndependentlyCertified" -> False
|>];
Print["[ordinary-hard] Independent one-eigenvalue scalar hard template exported; heavy-flavour numerical lift and full C5 still pending."];
Exit[0];
(* END_BODY_scalar-ordinary *)
];
If[$T3ThresholdMode === "scalar-real-singlet",
(* BEGIN_BODY_scalar-real-singlet *)
model = T3ModelFromClass["D", -2];
If[!AssociationQ[model], D2Fail[7, "D(-2) catalog missing"]];
If[SetT3HeavyFields[{"F"}] === $Failed,
  D2Fail[8, "Cannot declare fermion for UV registry rebuild"]];
uvBuild = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[model]], $Aborted];
If[!AssociationQ[uvBuild] ||
   Lookup[uvBuild, "Status", ""] =!= "Success" ||
   Lookup[uvBuild, "AdditionalQuarticsIncluded", -1] =!= 5 ||
   Lookup[uvBuild, "AdditionalQuadraticsIncluded", -1] =!= 1 ||
   Lookup[uvBuild, "AdditionalYukawasIncluded", -1] =!= 1,
  D2Fail[9, "Unrestricted UV registry could not be rebuilt"]
];
(* Rebuild field registry only; no fermion matching is performed. *)
scalarSpec = T3RestoreScalarThresholdRegistry[model,"phase-resolved-singlet",
  Function[{}, D2Fail[10, "S1 heavy-field registry restoration failed"]],
  Function[{}, D2Fail[10, "S1 heavy-field registry restoration failed"]]];
fieldRegistry = GetFields[];
If[!AllTrue[{NewScalar1, T3S2R, T3S2I},
    TrueQ[Lookup[Lookup[fieldRegistry, #, <||>], Heavy, False]] &] ||
   KeyExistsQ[fieldRegistry, NewFermion] ||
   KeyExistsQ[fieldRegistry, NewScalar2],
  D2Fail[11, "Wrong physical heavy-field registry"]
];

(* Rehydrate exactly the saved physical EFT1 objects and original CG tensors. *)
{tree, transitionTree} = Quiet @ Check[Import[#, "WXF"], $Failed] & /@
  required[[1 ;; 2]];
If[MemberQ[{tree, transitionTree}, $Failed],
  D2Fail[12, "Saved physical EFT1 WXF import failed"]
];
ClearAll[D2Rehydrate];
D2Rehydrate[x_] := Quiet @ Check[
  ToExpression[D2Text[Unevaluated[x]], InputForm], $Failed
];
transitionTree = D2Rehydrate[transitionTree];
If[transitionTree === $Failed,
  D2Fail[12, "Canonical transition EFT1 rehydration failed"]
];
Scan[Function[sym,
  If[!KeyExistsQ[GetCouplings[], sym],
    Apply[DefineCoupling, {sym, SelfConjugate -> True}]
  ]
], {CNewScalar12, CT3S2R2, CT3S2I2}];
seeds = Import[#, "RawJSON"] & /@ required[[3 ;; 4]];
If[!AllTrue[seeds, AssociationQ] ||
   !AllTrue[seeds, Lookup[#, "Status", ""] === "Success" &],
  D2Fail[13, "Saved EFT1 CG seed audit invalid"]
];
restoredCG = T3RestoreSeedCGs[seeds,
  Function[item,D2Fail[14,"CG restoration failed",<|"Name"->item["Name"]|>]]];
(* Reject any unregistered CG used by the exact saved EFT, not just the
   subset expected from the two seed files. *)
missingCGNames = T3MissingCGNames[{tree,transitionTree}];
If[missingCGNames =!= {},
  D2Fail[15, "Unregistered CG tensor present in exact saved EFT1",
    <|"Names" -> (D2Text /@ missingCGNames)|>]
];
(* Same source-to-expanded consistency criterion as the existing profiler. *)
transitionExplicit = Quiet @ CheckAbort[
  ReplaceEffectiveCouplings[transitionTree], $Aborted];
transitionEqual = !MemberQ[{$Failed, $Aborted}, transitionExplicit] &&
  TrueQ[Expand[tree - Expand[transitionExplicit]] === 0];

(* Extract the standalone SM sector from the EXACT saved EFT1 tree.
   Why not subtract uvBuild["LSM"] literally? The first-stage Matchete
   canonicalisation can rename dummy indices independently in each term.
   Thus L_SM[original] and L_SM[saved EFT1] are physically the same
   expression but not necessarily Mathematica-SameQ under Expand[].

   Safety condition: BEFORE removing any pure-SM term, check that the
   complete pure-SM term multiset in saved EFT1 equals the independently
   rebuilt UV L_SM modulo capture-avoiding dummy-index alpha renaming.
   This is NOT permission to drop arbitrary light-only EFT1 operators.
   Any mismatch stops the diagnostic before Match[].

   A canonical term key replaces each distinct Index[name, type] by a
   fixed placeholder, in the order of first occurrence in InputForm.
   The complete Index object (including its representation) is the key:
   identical dummy symbols can legitimately be reused for different
   index representations. This preserves all within-term contractions.
   No actual EFT expression passed to Matchete is renamed by this audit.
*)
ClearAll[D2AlphaIndexKey, D2AlphaMultiset];
D2AlphaIndexKey[term_] := Module[{indices, rules, canon},
  indices = DeleteDuplicates @ Cases[
    HoldComplete[term], HoldPattern[Index[_, _]], Infinity];
  rules = Table[
    With[{original = indices[[i]], rep = indices[[i, 2]],
          slot = i},
      original -> Index[
        Symbol["Global`D2CanonicalDummy" <> ToString[slot]], rep]
    ], {i, Length[indices]}];
  canon = term /. rules;
  ToString[canon, InputForm]
];
D2AlphaMultiset[terms_List] := Sort[D2AlphaIndexKey /@ terms];

exactTree = Expand[tree];
allTerms = D2Parts[exactTree];
heavySource = Select[allTerms, D2HasHeavy];
sourceSM = Select[allTerms, !D2HasHeavy[#] &];
smOriginal = Expand[uvBuild["LSM"]];
smRelabelled = Expand[RelabelIndices[uvBuild["LSM"]]];
smOriginalTerms = D2Parts[smOriginal];
smRelabelledTerms = D2Parts[smRelabelled];

sourceSMKeys = D2AlphaMultiset[sourceSM];
originalSMKeys = D2AlphaMultiset[smOriginalTerms];
relabeledSMKeys = D2AlphaMultiset[smRelabelledTerms];
smAlphaOriginal = TrueQ[sourceSMKeys === originalSMKeys];
smAlphaRelabelled = TrueQ[sourceSMKeys === relabeledSMKeys];
smAlphaCertified = smAlphaOriginal || smAlphaRelabelled;
smLabel = Which[
  smAlphaOriginal, "SavedEFT1-AlphaEquivalentToOriginalLSM",
  smAlphaRelabelled, "SavedEFT1-AlphaEquivalentToRelabelledLSM",
  True, "NotCertified"
];
(* Export bounded comparison previews in case a different local source
   version makes the alpha comparison fail. Multiset comparison uses all
   term multiplicities, not mere set membership. *)
comparisonKeys = If[smAlphaOriginal, originalSMKeys, relabeledSMKeys];
smMissingKeys = Fold[DeleteCases[#1, #2, 1, 1] &,
  comparisonKeys, sourceSMKeys];
smUnexpectedKeys = Fold[DeleteCases[#1, #2, 1, 1] &,
  sourceSMKeys, comparisonKeys];

(* Use the exact saved EFT1 representatives for subtraction, but ONLY after
   the independent alpha-equivalence certificate above is available.
   Otherwise the audit will reject the input before Match[]. *)
smStandalone = Total[sourceSM];
exactBSM = Expand[exactTree - smStandalone];
reconstructionResidual = Expand[exactBSM + smStandalone - exactTree];
bsmTerms = D2Parts[exactBSM];
heavyRemainder = Select[bsmTerms, D2HasHeavy];
remainingSM = Select[bsmTerms, !D2HasHeavy[#] &];
(* Check that no operator containing any physical heavy scalar was altered. *)
heavyPreserved = SameQ[Sort[heavySource], Sort[heavyRemainder]];
extraQNames = {
  "lambdaT3ExtraQ000004I1", "lambdaT3ExtraQ000013I1",
  "lambdaT3ExtraQ001102I1", "lambdaT3ExtraQ020101I1",
  "lambdaT3ExtraQ110002I1"
};
bsmText = D2Text[exactBSM];
sourceText = D2Text[exactTree];
missingExtra = Select[extraQNames,
  !StringContainsQ[bsmText, #] &];
wilsonTerms = Select[bsmTerms,
  StringContainsQ[D2Text[#], "GammaCC"] && D2HasHeavy[#] &];
y2Terms = Select[wilsonTerms,
  StringContainsQ[D2Text[#], "Coupling[y2,"] &];
y2ConjTerms = Select[wilsonTerms,
  StringContainsQ[D2Text[#], "Coupling[y2Conj,"] &];
wilsonUnclassified = Select[wilsonTerms,
  !MemberQ[Join[y2Terms, y2ConjTerms], #] &];
wilsonOverlap = Intersection[y2Terms, y2ConjTerms];
missingScalarNames = Select[heavyNames,
  !StringContainsQ[bsmText, "Field[" <> # <> ","] &];
oldFieldsRemain = AnyTrue[{"NewFermion", "NewScalar2"},
  StringContainsQ[bsmText, "Field[" <> # <> ","] &];
inputSafe = transitionEqual && smAlphaCertified &&
  reconstructionResidual === 0 && heavyPreserved && remainingSM === {} && missingExtra === {} &&
  missingScalarNames === {} && !oldFieldsRemain &&
  Length[wilsonTerms] > 0 && Length[y2Terms] > 0 &&
  Length[y2ConjTerms] > 0 && wilsonUnclassified === {} &&
  wilsonOverlap === {};
audit = <|
  "Status" -> If[inputSafe, "Passed", "Failed"],
  "DiagnosticOnly" -> True,
  "ExactSource" -> "eft1_after_F_realbasis_tree.wxf",
  "SMSource" -> "saved EFT1 pure-SM sector; independently compared with UV LSM",
  "SMOriginalSource" -> "full general BuildT3Lagrangian[model][LSM]",
  "SMAlphaComparisonCertified" -> smAlphaCertified,
  "SavedSMAlphaEquivalentToOriginalLSM" -> smAlphaOriginal,
  "SavedSMAlphaEquivalentToRelabelledLSM" -> smAlphaRelabelled,
  "SavedEFT1PureSMTermCount" -> Length[sourceSM],
  "OriginalLSMTermCount" -> Length[smOriginalTerms],
  "RelabelledLSMTermCount" -> Length[smRelabelledTerms],
  "SMAlphaMissingTermCount" -> Length[smMissingKeys],
  "SMAlphaUnexpectedTermCount" -> Length[smUnexpectedKeys],
  "SMAlphaMissingTermPreview" -> (StringTake[#, UpTo[500]] & /@
    Take[smMissingKeys, UpTo[4]]),
  "SMAlphaUnexpectedTermPreview" -> (StringTake[#, UpTo[500]] & /@
    Take[smUnexpectedKeys, UpTo[4]]),
  "SMIndexConvention" -> smLabel,
  "SMSubtractandContainsHeavyFields" -> D2HasHeavy[smStandalone],
  "CanonicalTransitionExpansionEqualToSavedTree" -> transitionEqual,
  "ReconstructionResidualExactlyZero" -> (reconstructionResidual === 0),
  "AllHeavyTermsPreservedExactly" -> heavyPreserved,
  "StandaloneSMTermsRemaining" -> Length[remainingSM],
  "SMSubtractandExactlyEqualsSavedPureSM" ->
    TrueQ[Expand[smStandalone - Total[sourceSM]] === 0],
  "StandaloneSMResidualPreview" ->
    (StringTake[D2Text[#], UpTo[350]] & /@ Take[remainingSM, UpTo[8]]),
  "ExactTreeTermCount" -> Length[allTerms],
  "ExactBSMTermCount" -> Length[bsmTerms],
  "SourceHeavyTermCount" -> Length[heavySource],
  "BSMHeavyTermCount" -> Length[heavyRemainder],
  "WilsonTermCount" -> Length[wilsonTerms],
  "Y1Y2WilsonTermCount" -> Length[y2Terms],
  "Y1Y2ConjWilsonTermCount" -> Length[y2ConjTerms],
  "UnclassifiedWilsonTerms" -> Length[wilsonUnclassified],
  "OverlappingWilsonTerms" -> Length[wilsonOverlap],
  "MissingExtraQuartics" -> missingExtra,
  "MissingPhysicalScalars" -> missingScalarNames,
  "OldFieldsRemain" -> oldFieldsRemain,
  "CGsRestored" -> restoredCG,
  "UnregisteredCGs" -> (D2Text /@ missingCGNames),
  "ExactTreeBytes" -> ByteCount[exactTree],
  "ExactBSMBytes" -> ByteCount[exactBSM],
  "MassRelationsImposed" -> False,
  "RunningInsertedInMatch" -> False,
  "FullGeneralScalarThresholdCertified" -> False
|>;
D2Save[auditPath, audit];
Print["[full scalar 1L] Inventory: ", Length[allTerms], " EFT1 terms; ",
  Length[bsmTerms], " BSM terms; ", Length[wilsonTerms], " LLSS terms."];
Print["[full scalar 1L] SM alpha equivalence: ", smAlphaCertified,
  " (original: ", smAlphaOriginal, "; relabelled: ",
  smAlphaRelabelled, "); saved SM terms: ", Length[sourceSM]];
Print["[full scalar 1L] Audit status: ", audit["Status"],
  "; remaining pure-SM terms: ", Length[remainingSM]];
If[!inputSafe,
  D2Fail[20, "Exact EFT1-minus-SM audit failed; Match was NOT attempted",
    <|"AuditPath" -> auditPath|>]
];

(* Registration and mass-term audit, without changing the saved EFT1.
   At the F threshold S1, S2R and S2I were declared LIGHT, so their mass
   parameters were serialized as Coupling[M, {}, 1] (EFTOrder 1).
   Here all three scalar fields are HEAVY and FreeLag generates
   Coupling[M, {}, 0]. The final argument is Matchete EFT power counting,
   NOT a loop order. Promote ONLY the three exact mass labels in a copy
   of the saved EFT1; preserve all numerical mass parameters and the
   original stage-one WXF unchanged.
   Both quadratic and interaction occurrences of these mass labels must
   be promoted to avoid mixed mass counting inside the input theory. *)
ClearAll[D2PromoteScalarMasses, D2DemoteScalarMasses];
massSymbols = scalarSpec["masses"];
D2PromoteScalarMasses[expr_] := T3ScalarMassOrder[expr,massSymbols,1,0];
D2DemoteScalarMasses[expr_] := T3ScalarMassOrder[expr,massSymbols,0,1];
sourceLightMassCounts = Table[
  With[{m = massSymbols[[i]]},
    Count[exactTree,
      HoldPattern[Matchete`Coupling[m, {}, 1]], Infinity]],
  {i, 3}];
matchInput = D2PromoteScalarMasses[exactTree];
(* The saved tree is fully explicit. Match it directly rather than rely
   on possible mass-order metadata in hidden effective coupling definitions
   in the compact transition-tree representation. *)
promotedHeavyMassCounts = Table[
  With[{m = massSymbols[[i]]},
    Count[matchInput,
      HoldPattern[Matchete`Coupling[m, {}, 0]], Infinity]],
  {i, 3}];
staleLightMassCounts = Table[
  With[{m = massSymbols[[i]]},
    Count[matchInput,
      HoldPattern[Matchete`Coupling[m, {}, 1]], Infinity]],
  {i, 3}];
exactReversiblePromotion = TrueQ[
  D2DemoteScalarMasses[matchInput] === exactTree];
promotionSafe = AllTrue[sourceLightMassCounts, # >= 1 &] &&
  sourceLightMassCounts === promotedHeavyMassCounts &&
  staleLightMassCounts === {0, 0, 0} && exactReversiblePromotion;
If[!promotionSafe,
  D2Fail[25, "Mass EFT-order promotion failed strict preservation audit",
    <|"SourceLightMassCounts" -> sourceLightMassCounts,
      "PromotedHeavyMassCounts" -> promotedHeavyMassCounts,
      "StaleLightMassCounts" -> staleLightMassCounts,
      "ExactReversiblePromotion" -> exactReversiblePromotion|>]
];
ClearAll[D2HeavyScalarQ, D2HeavyDegree, D2AllFieldNames];
D2HeavyScalarQ[Matchete`Field[name_Symbol, Matchete`Scalar, ___]] :=
  MemberQ[heavyNames, SymbolName[name]];
D2HeavyScalarQ[_] := False;
D2HeavyDegree[x_ /; D2HeavyScalarQ[x]] := 1;
D2HeavyDegree[Power[x_, n_Integer?Positive]] := n D2HeavyDegree[x];
D2HeavyDegree[x_?AtomQ] := 0;
D2HeavyDegree[x_] := Total[D2HeavyDegree /@ (List @@ x)];
D2AllFieldNames[term_] := DeleteDuplicates @ Cases[
  HoldComplete[term],
  Matchete`Field[name_Symbol, _, ___] :> SymbolName[name],
  Infinity];

selfField = Matchete`Field[T3S2I, Matchete`Scalar, {}, {}];
selfTest = D2HeavyDegree /@ {
  selfField, selfField^2, selfField^4, Matchete`Bar[selfField]^2};
If[selfTest =!= {1, 2, 4, 2},
  D2Fail[24, "Heavy field degree self-test failed",
    <|"SelfTest" -> selfTest|>]
];

registered = GetFields[];
heavies = {NewScalar1, T3S2R, T3S2I};
massLabels = {"MS1", "T3S2RMass", "T3S2IMass"};
heavyFlags = Table[
  TrueQ[Lookup[Lookup[registered, heavies[[i]], <||>], Heavy, False]],
  {i, 3}];
sourceTerms = D2Parts[exactTree];
degrees = D2HeavyDegree /@ sourceTerms;
pureHeavyQuadratics = Pick[sourceTerms,
  MapThread[And, {(# === 2 & /@ degrees),
    (AllTrue[D2AllFieldNames[#], MemberQ[heavyNames, #] &] & /@ sourceTerms)}],
  True];

(* Pure quadratic terms should match exactly the canonically registered
   FreeLag, up to dummy-index alpha renaming.  Preserve both mismatch
   previews, rather than changing the mass basis or guessing a fix. *)
free = CheckAbort[
  UsingFrontEnd[RelabelIndices[Expand[FreeLag[NewScalar1, T3S2R, T3S2I]]]],
  $Aborted];
If[free === $Aborted || free === $Failed,
  D2Fail[25, "FreeLag for the registered heavy scalars failed"]
];
freeTerms = D2Parts[free];
freePureQuadratics = Select[freeTerms,
  D2HeavyDegree[#] === 2 &&
    AllTrue[D2AllFieldNames[#], MemberQ[heavyNames, #] &] &];
originalQuadraticKeys = D2AlphaMultiset[pureHeavyQuadratics];
promotedQuadratics = D2PromoteScalarMasses /@ pureHeavyQuadratics;
sourceKeys = D2AlphaMultiset[promotedQuadratics];
freeKeys = D2AlphaMultiset[freePureQuadratics];
originalQuadraticAlphaEqual = originalQuadraticKeys === freeKeys;
quadraticAlphaEqual = sourceKeys === freeKeys;
missingKeys = Complement[freeKeys, sourceKeys];
unexpectedKeys = Complement[sourceKeys, freeKeys];
massCounts = Table[
  Count[pureHeavyQuadratics, term_ /;
    StringContainsQ[D2Text[term], "Coupling[" <> massLabels[[i]] <> ","] &&
    StringContainsQ[D2Text[term], "Field[" <> heavyNames[[i]] <> ","]],
  {i, 3}];
freeMassCounts = Table[
  Count[freePureQuadratics, term_ /;
    StringContainsQ[D2Text[term], "Coupling[" <> massLabels[[i]] <> ","] &&
    StringContainsQ[D2Text[term], "Field[" <> heavyNames[[i]] <> ","]],
  {i, 3}];

(* Quadratic alpha comparison is useful but not sufficient for the
   literal complete-EFT1 matching. Fail closed on a mismatch. *)
massSafe = promotionSafe && And @@ heavyFlags && quadraticAlphaEqual &&
  AllTrue[massCounts, # > 0 &] && AllTrue[freeMassCounts, # > 0 &] &&
  Count[degrees, 1] === 0 && Count[degrees, 3] === 0;
massAudit = Join[audit, <|
  "Status" -> If[massSafe, "Passed", "Failed"],
  "Mode" -> "FullSavedEFT1_OneLoopMassAudit",
  "FullPhysicalSMIncluded" -> True,
  "AllPhysicalScalarsRegisteredHeavy" -> (And @@ heavyFlags),
  "HeavyRegistrationFlags" -> AssociationThread[heavyNames, heavyFlags],
  "RegistryRecordsInputForm" -> AssociationThread[heavyNames,
    (D2Text[Lookup[registered, #, Missing["NotRegistered"]]] & /@ heavies)],
  "MassLabels" -> AssociationThread[heavyNames, massLabels],
  "MassPowerCountingPromotionOnly" -> promotionSafe,
  "SavedLightMassEFTOrder" -> 1,
  "ThresholdHeavyMassEFTOrder" -> 0,
  "SourceLightMassCounts" -> AssociationThread[heavyNames, sourceLightMassCounts],
  "PromotedHeavyMassCounts" -> AssociationThread[heavyNames, promotedHeavyMassCounts],
  "StaleLightMassCounts" -> AssociationThread[heavyNames, staleLightMassCounts],
  "ExactReversibleMassPromotion" -> exactReversiblePromotion,
  "OriginalQuadraticAlphaEqualToFreeLag" -> originalQuadraticAlphaEqual,
  "MassTermCounts" -> AssociationThread[heavyNames, massCounts],
  "FreeLagMassTermCounts" -> AssociationThread[heavyNames, freeMassCounts],
  "HeavyDegreeDistribution" -> (List @@@ SortBy[Tally[degrees], First]),
  "PureHeavyQuadraticTermCount" -> Length[pureHeavyQuadratics],
  "FreeLagPureQuadraticTermCount" -> Length[freePureQuadratics],
  "PureHeavyQuadraticAlphaEqualToFreeLag" -> quadraticAlphaEqual,
  "FreeLagMissingTermCount" -> Length[missingKeys],
  "FreeLagUnexpectedTermCount" -> Length[unexpectedKeys],
  "FreeLagMissingPreview" -> (StringTake[#, UpTo[450]] & /@ Take[missingKeys, UpTo[5]]),
  "FreeLagUnexpectedPreview" -> (StringTake[#, UpTo[450]] & /@ Take[unexpectedKeys, UpTo[5]]),
  "NoLinearHeavyScalarSources" -> (Count[degrees, 1] === 0),
  "PhysicalMassRelationsImposed" -> False,
  "OneLoopMatchingVerified" -> False
|>];
D2Save[auditPath, massAudit];
Print["[full scalar 1L] Heavy degree distribution: ",
  massAudit["HeavyDegreeDistribution"]];
Print["[full scalar 1L] Registered heavy: ", heavyFlags,
  "; mass terms: ", massCounts,
  "; original quadratic equality: ", originalQuadraticAlphaEqual,
  "; promoted quadratic equality: ", quadraticAlphaEqual,
  "; mass EFT-order promotion only: ", promotionSafe];
If[!massSafe,
  D2Fail[26, "Promoted heavy quadratic sector differs from registered FreeLag; no one-loop Match attempted",
    <|"AuditPath" -> auditPath|>]
];

(* Match the COMPLETE saved EFT1, with ONLY the three heavy-mass
   EFT-order labels promoted to the new threshold.  Nothing is subtracted
   and no inherited hbar or direct running is inserted here. *)
Print["[full scalar 1L] Full EFT1 CheckLagrangian..."];
checkStarted = AbsoluteTime[];
check = TimeConstrained[
  CheckAbort[UsingFrontEnd[CheckLagrangian[matchInput]], $Aborted],
  limit, $TimedOut];
checkElapsed = D2ElapsedSeconds[AbsoluteTime[] - checkStarted];
massAudit = Join[massAudit, <|
  "CheckLagrangianResult" -> D2Text[check],
  "CheckLagrangianSeconds" -> checkElapsed,
  "CheckLagrangianPassed" -> TrueQ[check]|>];
D2Save[auditPath, massAudit];
If[!TrueQ[check],
  D2Fail[27, "Full EFT1 CheckLagrangian failed; Match not attempted",
    <|"AuditPath" -> auditPath, "CheckResult" -> D2Text[check]|>]
];

Print["[full scalar 1L] Starting full physical EFT1 raw scalar Match, LoopOrder->1..."];
matchStarted = AbsoluteTime[];
matched = TimeConstrained[
  CheckAbort[UsingFrontEnd[
    Match[matchInput, EFTOrder -> 5, LoopOrder -> 1]], $Aborted],
  limit, $TimedOut];
matchElapsed = D2ElapsedSeconds[AbsoluteTime[] - matchStarted];
matchedHead = D2Text[Head[matched]];
matchedValid = !MemberQ[{$Failed, $Aborted, $TimedOut}, matched] &&
  !AtomQ[matched] &&
  (StringContainsQ[D2Text[matched], "Field["] ||
   StringContainsQ[D2Text[matched], "FieldStrength["]);
remainingHeavy = If[matchedValid,
  Select[heavyNames, StringContainsQ[D2Text[matched], "Field[" <> # <> ","] &],
  heavyNames];
rawResult = <|
  "Status" -> If[matchedValid && remainingHeavy === {} && !FreeQ[matched, hbar],
    "FullEFT1RawOneLoopMatchReturned", "Failed"],
  "DiagnosticOnly" -> True,
  "FullGeneralScalarThresholdCertified" -> False,
  "FullPhysicalSMIncluded" -> True,
  "MassPowerCountingPromotionOnly" -> promotionSafe,
  "OneLoopRawMatchAttempted" -> True,
  "OneLoopRawMatchReturned" -> matchedValid,
  "LoopOrder" -> 1, "EFTOrder" -> 5,
  "MatchSeconds" -> matchElapsed,
  "MatchResultHead" -> matchedHead,
  "MatchResultBytes" -> If[matchedValid, ByteCount[matched], 0],
  "MatchResultContainsHbar" -> If[matchedValid, !FreeQ[matched, hbar], False],
  "RemainingHeavyFields" -> remainingHeavy,
  "MassAuditPath" -> auditPath,
  "SimplificationPerformed" -> False,
  "HardC5Extracted" -> False,
  "InheritedOneLoopAdded" -> False,
  "DirectRunningAdded" -> False,
  "PhysicalMassRelationsImposed" -> False
|>;
D2Save[resultPath, rawResult];
If[!matchedValid || remainingHeavy =!= {} || FreeQ[matched, hbar],
  D2Fail[30, "Full physical EFT1 one-loop Match invalid, no hbar, timed out, or left heavy fields",
    <|"RawMatchResult" -> rawResult|>]
];
Export[FileNameJoin[{profileDir, "profile_full_scalar_one_loop_raw.wxf"}],
  matched, "WXF"];
Print["[full scalar 1L] Full physical EFT1 raw one-loop Match returned; bytes: ",
  ByteCount[matched], "; hbar: ", !FreeQ[matched, hbar]];


(* V3: process the ALREADY VALIDATED raw one-loop EFT in the same kernel.
   The input remains complete EFT1[L0], with ONLY heavy-mass EFT-order
   promotion. The independently inherited EFT1[L1] and direct running
   are never added here, avoiding double counting at this step.

   This is an exploratory hard one-loop threshold. In particular,
   ExtractWeinbergCoefficient is the project's existing GammaCC-based
   extractor; its normalization and flavour mapping are NOT certified. *)
ClearAll[D2ProcessStage];
processReports = {};
currentEFT = matched;
processStages = {
  "GreensSimplify", "EOMSimplify", "EvaluateLoopFunctions",
  "ReplaceEffectiveCouplings"
};
processWxfNames = {
  "profile_full_scalar_one_loop_green.wxf",
  "profile_full_scalar_one_loop_eom.wxf",
  "profile_full_scalar_one_loop_evaluated.wxf",
  "profile_full_scalar_one_loop_processed.wxf"
};

Do[
  stageName = processStages[[i]];
  Print["[full scalar 1L] ", stageName, "..."];
  stageStart = AbsoluteTime[];
  stageValue = TimeConstrained[
    CheckAbort[
      UsingFrontEnd[Switch[stageName,
        "GreensSimplify", GreensSimplify[currentEFT],
        "EOMSimplify", EOMSimplify[currentEFT],
        "EvaluateLoopFunctions", EvaluateLoopFunctions[currentEFT],
        "ReplaceEffectiveCouplings", ReplaceEffectiveCouplings[currentEFT],
        _, $Failed
      ]],
      $Aborted
    ],
    limit, $TimedOut
  ];
  stageElapsed = D2ElapsedSeconds[AbsoluteTime[] - stageStart];
  stageGood = !MemberQ[{$Failed, $Aborted, $TimedOut}, stageValue] &&
    !AtomQ[stageValue] &&
    (StringContainsQ[D2Text[stageValue], "Field["] ||
     StringContainsQ[D2Text[stageValue], "FieldStrength["]);
  AppendTo[processReports, <|
    "Stage" -> stageName,
    "Status" -> If[stageGood, "Returned", "FailedOrFieldless"],
    "Seconds" -> stageElapsed,
    "Head" -> D2Text[Head[stageValue]],
    "Bytes" -> If[stageGood, ByteCount[stageValue], 0]
  |>];
  D2Save[resultPath, Join[rawResult, <|
    "Status" -> "FullEFT1OneLoopPostprocessingInProgress",
    "ProcessingStages" -> processReports,
    "SimplificationPerformed" -> False,
    "HardC5Extracted" -> False
  |>]];
  If[!stageGood,
    D2Fail[31, "One-loop postprocessing stage invalid/timed out: " <> stageName,
      <|"RawMatchResult" -> rawResult,
        "ProcessingStages" -> processReports|>]
  ];
  Export[FileNameJoin[{profileDir, processWxfNames[[i]]}],
    stageValue, "WXF"];
  currentEFT = stageValue;
, {i, Length[processStages]}];

(* This is the coefficient of explicit hbar in the full matched EFT,
   NOT the complete fixed-order SMEFT result. *)
processed = currentEFT;
If[FreeQ[processed, hbar],
  D2Fail[32, "Processed one-loop EFT lost all explicit hbar terms",
    <|"RawMatchResult" -> rawResult,
      "ProcessingStages" -> processReports|>]
];
loopPiece = Expand[hbar Coefficient[Expand[processed], hbar, 1]];
If[loopPiece === 0,
  D2Fail[32, "Processed one-loop EFT has no isolated O(hbar) sector",
    <|"RawMatchResult" -> rawResult,
      "ProcessingStages" -> processReports|>]
];
remainingHeavyAfter = Select[heavyNames,
  StringContainsQ[D2Text[processed], "Field[" <> # <> ","] &];
If[remainingHeavyAfter =!= {},
  D2Fail[32, "Processed EFT still contains heavy scalar fields",
    <|"RemainingHeavyFields" -> remainingHeavyAfter,
      "ProcessingStages" -> processReports|>]
];
Export[FileNameJoin[{profileDir,
  "profile_full_scalar_one_loop_hard_hbar_sector.wxf"}],
  loopPiece, "WXF"];

Print["[full scalar 1L] Extracting Weinberg sector from hard O(hbar) EFT..."];
extractStart = AbsoluteTime[];
extraction = TimeConstrained[
  CheckAbort[ExtractWeinbergCoefficient[loopPiece], $Aborted],
  limit, $TimedOut
];
extractSeconds = D2ElapsedSeconds[AbsoluteTime[] - extractStart];
extractOK = AssociationQ[extraction];
extractStatus = If[extractOK,
  Lookup[extraction, "Status", "Unknown"], D2Text[extraction]];
extractCount = If[extractOK,
  Lookup[extraction, "TermCount", 0], 0];
extractCoefficient = If[extractOK,
  Lookup[extraction, "Coefficient", Missing["NotFound"]],
  Missing["Failed"]];
If[extractOK && extractStatus === "Success" &&
   !MissingQ[extractCoefficient],
  Export[FileNameJoin[{profileDir,
    "profile_full_scalar_one_loop_hard_c5_candidate.txt"}],
    D2Text[extractCoefficient], "Text"]
];
D2Save[resultPath, Join[rawResult, <|
  "Status" -> "FullEFT1OneLoopPostprocessed",
  "ProcessingStages" -> processReports,
  "SimplificationPerformed" -> True,
  "HardHbarSectorExtracted" -> True,
  "ProcessedEFTBytes" -> ByteCount[processed],
  "ProcessedEFTHasHbar" -> !FreeQ[processed, hbar],
  "RemainingHeavyFields" -> remainingHeavyAfter,
  "WeinbergExtractionStatus" -> extractStatus,
  "WeinbergExtractionSeconds" -> extractSeconds,
  "WeinbergTermCount" -> extractCount,
  "WeinbergCandidateFileWritten" ->
    (extractOK && extractStatus === "Success" &&
     !MissingQ[extractCoefficient]),
  "HardC5Extracted" ->
    (extractOK && extractStatus === "Success" &&
     !MissingQ[extractCoefficient]),
  "FullGeneralScalarThresholdCertified" -> False,
  "FullFlavorHardC5Verified" -> False,
  "InheritedOneLoopAdded" -> False,
  "DirectRunningAdded" -> False,
  "FixedOrderSMEFTAssembled" -> False
|>]];
Print["[full scalar 1L] Full EFT1 hard one-loop EFT postprocessed; ",
  "Weinberg extraction: ", extractStatus,
  "; candidate terms: ", extractCount,
  ". No full C5 assembly has been performed."];
Exit[0];
(* END_BODY_scalar-real-singlet *)
];
If[$T3ThresholdMode === "scalar-real-singlet-profile",
(* BEGIN_BODY_scalar-real-singlet-profile *)
model = T3ModelFromClass["D", -2];
If[model === $Failed, D2Stop[7, "Cannot reconstruct D(-2) catalog"]];

(* Rebuild the exact unrestricted UV registry first; this is *not* another
   UV matching.  It redefines all independently generated CGs, including
   the five non-topology quartics and the extra Yukawa coupling. *)
Print["[D(-2) scalar threshold] Restoring full general UV CG/coupling registry..."];
If[SetT3HeavyFields[{"F"}] === $Failed,
  D2Stop[8, "Heavy-field setup failed"]];
uvBuild = CheckAbort[UsingFrontEnd[BuildT3Lagrangian[model]], $Aborted];
If[!D2Success[uvBuild] ||
   Lookup[uvBuild, "AdditionalQuarticsIncluded", -1] =!= 5 ||
   Lookup[uvBuild, "AdditionalQuadraticsIncluded", -1] =!= 1 ||
   Lookup[uvBuild, "AdditionalYukawasIncluded", -1] =!= 1,
  D2Stop[9, "General UV registry reconstruction failed",
    <|"BuildStatus" -> If[AssociationQ[uvBuild],
      Lookup[uvBuild,"Status","Unknown"], D2Text[uvBuild]]|>]
];

(* F is integrated out.  S1 and both real S2 components are all Heavy.
   Use native Matchete field definitions with the same symbols as EFT1 WXF.
   RemoveField returns Null on success in this Matchete version. *)
scalarSpec = T3RestoreScalarThresholdRegistry[model,"phase-resolved-singlet",
  Function[{}, D2Stop[10, "S1 heavy-field classification failed"]],
  Function[{}, D2Stop[11, "S1 field registration failed"]]];

fieldText = D2Text[GetFields[]];
If[!TrueQ[And @@ (StringContainsQ[fieldText, #] & /@
       {"NewScalar1", "T3S2R", "T3S2I"})] ||
   StringContainsQ[fieldText, "NewFermion"] ||
   StringContainsQ[fieldText, "NewScalar2"] ||
   !TrueQ[And @@ (StringContainsQ[fieldText,
       # <> " -> <|Type -> Scalar"] & /@ {"T3S2R", "T3S2I"})],
  D2Stop[12, "Incorrect real-heavy-scalar field registry",
    <|"RegistryPreview" -> StringTake[fieldText, UpTo[2500]]|>]
];
fieldRegistry = GetFields[];
If[!AllTrue[{NewScalar1, T3S2R, T3S2I},
      TrueQ[Lookup[Lookup[fieldRegistry, #, <||>], Heavy, False]] &],
  D2Stop[12, "Not all three physical scalars are registered as Heavy"]
];
Export[FileNameJoin[{stageDir, "real_scalar_registry_audit.json"}], <|
  "Status" -> "Success", "OldFermionAbsent" -> True,
  "OldComplexS2Absent" -> True,
  "PhysicalScalarFields" -> {"NewScalar1", "T3S2R", "T3S2I"},
  "HeavyMassSymbols" -> {"MS1", "T3S2RMass", "T3S2IMass"},
  "ExtraQuartics" -> 5, "ExtraYukawas" -> 1
|>, "RawJSON"];

(* Rehydrate WXF *after* fields and couplings are registered.  Re-creating
   the old complex S2 would invalidate both the mass basis and matching. *)
Print["[D(-2) scalar threshold] Importing four physical EFT1 continuations..."];
wxf = Quiet @ Check[Import[#, "WXF"], $Failed] & /@ paths;
If[MemberQ[wxf, $Failed] || Length[wxf] =!= 4,
  D2Stop[13, "WXF continuation import failed"]];
{currentTree, currentLoop, transitionTree, transitionFull} = wxf;
ClearAll[D2Rehydrate];
D2Rehydrate[expr_] := Quiet @ Check[
  ToExpression[ToString[InputForm[Unevaluated[expr]]], InputForm], $Failed
];
transitionTree = D2Rehydrate[transitionTree];
transitionFull = D2Rehydrate[transitionFull];
If[MemberQ[{transitionTree, transitionFull}, $Failed],
  D2Stop[14, "Transition rehydration failed"]];

(* Inherited wave-function/mass effective couplings may be serialized in
   the canonical EFT with no registry metadata.  Known Hermitian scalar
   quadratic effective couplings are restored as in RunThresholdStage.wl.
   Unknown private effective-coupling names cause an explicit diagnostic,
   rather than silently guessing their conjugation properties. *)
Scan[Function[sym,
  If[!KeyExistsQ[GetCouplings[], sym],
    Apply[DefineCoupling, {sym, SelfConjugate -> True}]
  ]
], {CNewScalar12, CT3S2R2, CT3S2I2}];

(* A mass basis is not sufficient if fresh Matchete has forgotten a CG.
   Compare the actual serialized EFT with the live CG registry.  Regenerate
   missing seed CGs using their exact original tensors (no invented CG). *)
seedPaths = {
  FileNameJoin[{dataDir, "eft1_after_F_realbasis_wilson_tensor_seed.json"}],
  FileNameJoin[{dataDir, "eft1_after_F_realbasis_quartic_tensor_seed.json"}]
};
If[!TrueQ[And @@ (FileExistsQ /@ seedPaths)],
  D2Stop[15, "Same-kernel physical-basis CG seed files missing"]];
seeds = Import[#, "RawJSON"] & /@ seedPaths;
If[!AllTrue[seeds, AssociationQ] ||
   !AllTrue[seeds, Lookup[#, "Status", ""] === "Success" &],
  D2Stop[16, "Invalid physical-basis CG seeds"]];
restored = T3RestoreSeedCGs[seeds,
  Function[item,D2Stop[17,"CG restoration failed",<|"CGName"->item["Name"]|>]]];
Print["[D(-2) scalar threshold] Restored ", restored,
  " extra EFT1 CG tensor(s)."];
(* Unknown CGs would invalidate Matchete's contraction rules. *)
missingCGNames = T3MissingCGNames[{transitionTree,transitionFull}];
If[missingCGNames =!= {},
  D2Stop[17, "EFT1 references CG tensors absent in fresh kernel",
    <|"MissingCGNames" -> (D2Text /@ missingCGNames)|>]
];

(* Keep the direct SM Weinberg insertion strictly outside Match[]. *)
Print["[D(-2) scalar threshold] Loading direct full-flavour running..."];
Get[insertionPath];
If[!ValueQ[EFT1D2WilsonRunningHeavyInsertion] ||
   !TrueQ[EFT1D2WilsonRunningHeavyInsertion === 0] ||
   DownValues[EFT1D2WilsonRunningWeinbergCoefficient] === {},
  D2Stop[18, "Direct-running insertion has incompatible contract"]
];
p = Index[T3D2ExternalFlavorP, Flavor];
q = Index[T3D2ExternalFlavorQ, Flavor];
directC5 = EFT1D2WilsonRunningWeinbergCoefficient[p, q];
If[FreeQ[directC5, Log] ||
   FreeQ[directC5, y1] &&
   !StringContainsQ[D2Text[directC5], "y1"],
  D2Stop[19, "Direct running is not an explicit logarithmic flavour tensor"]
];
Export[FileNameJoin[{stageDir, "direct_running_c5_inputform.txt"}],
  D2Text[directC5], "Text"];

(* Gauge kinetic shifts are matched as coupling renormalization.  Mirror the
   verified fixed-order fresh-kernel threshold code; do not regard an O(hbar)
   gauge kinetic correction as a new noncanonical operator. *)
treeExpanded = Quiet @ Check[
  ReplaceEffectiveCouplings[transitionTree, Superleading -> True], $Failed];
fullExpanded = Quiet @ Check[
  ReplaceEffectiveCouplings[transitionFull, Superleading -> True], $Failed];
If[MemberQ[{treeExpanded, fullExpanded}, $Failed],
  D2Stop[20, "Cannot expand inherited effective couplings"]];
ClearAll[D2GaugeClass];
D2GaugeClass[lag_, fields_List] := Quiet @ Check[
  SelectOperatorClass[lag, fields, 0], 0];
gaugeTree = Total[D2GaugeClass[treeExpanded, #] & /@
  {{B, B}, {W, W}, {G, G}}];
gaugeFull = Total[D2GaugeClass[fullExpanded, #] & /@
  {{B, B}, {W, W}, {G, G}}];
gaugeShift = Expand[gaugeFull - gaugeTree];
transitionFullCanonical = Expand[fullExpanded - gaugeShift];
Export[FileNameJoin[{stageDir, "inherited_gauge_shift_inputform.txt"}],
  D2Text[gaugeShift], "Text"];

(* -----------------------------------------------------------------------
   Incremental tree-level profiler for physical D(-2) EFT1.

   Important distinction: removing GammaCC LLSS terms from the complete EFT1
   does NOT construct a minimal renormalisable scalar sector.  The original
   baseline timed out, so construct new inputs from known canonical sectors:
      free:          exact registered SM + heavy scalar FreeLag
      scalar-standard: free + non-extra scalar quartic interactions
      scalar-general:  standard + all five general extra quartics
      scalar-with-y2:  general + y1-y2 LLSS Wilson terms + h.c.
      scalar-with-y2Conj: general + y1-y2Conj LLSS terms + h.c.

   This is profiling ONLY.  The authoritative [A]/[B]/[C] below still uses
   the complete original canonical transition EFT without removing terms.
   ----------------------------------------------------------------------- *)
If[profileMode,
  Print["[profile] Preparing independently classified physical EFT1 sectors..."];
  profileStarted = AbsoluteTime[];
  profileCompactTree = Expand[transitionTree];
  profileTree = Expand[currentTree];
  profileTransitionExplicit = Quiet @ CheckAbort[
    ReplaceEffectiveCouplings[transitionTree], $Aborted];
  profileExactRepresentation = If[
    MemberQ[{$Failed, $Aborted}, profileTransitionExplicit], False,
    TrueQ[Expand[profileTree - Expand[profileTransitionExplicit]] === 0]
  ];
  profileTerms = If[Head[profileTree] === Plus,
    List @@ profileTree, {profileTree}];
  profileTexts = D2Text /@ profileTerms;
  profileBSMNames = {"NewScalar1", "T3S2R", "T3S2I"};
  profileExtraNames = {
    "lambdaT3ExtraQ000004I1", "lambdaT3ExtraQ000013I1",
    "lambdaT3ExtraQ001102I1", "lambdaT3ExtraQ020101I1",
    "lambdaT3ExtraQ110002I1"
  };

  (* Count powers, not just textual Field[...] occurrences: R^4 is four
     scalar legs although it contains only one Field expression.  An
     unrecognised field representation is a hard inspection failure. *)
  ClearAll[D2ProfileScalarDegree];
  D2ProfileScalarDegree[term_] := Module[{objects, powers, barredPowers},
    objects = Cases[HoldComplete[term],
      HoldPattern[Field[_, Scalar, ___]] :> 1, Infinity];
    powers = Cases[HoldComplete[term],
      HoldPattern[Power[Field[_, Scalar, ___], n_Integer?Positive]] :>
        n - 1, Infinity];
    barredPowers = Cases[HoldComplete[term],
      HoldPattern[Power[Bar[Field[_, Scalar, ___]], n_Integer?Positive]] :>
        n - 1, Infinity];
    Total[objects] + Total[powers] + Total[barredPowers]
  ];
  profileBSMQ[text_String] := Or @@ (
    StringContainsQ[text, "Field[" <> # <> ","] & /@
      profileBSMNames
  );
  profileWilsonQ[text_String] :=
    StringContainsQ[text, "GammaCC"] && profileBSMQ[text];
  profileWPositions = Select[Range[Length[profileTerms]],
    profileWilsonQ[profileTexts[[#]]] &];
  profileRenPositions = Complement[Range[Length[profileTerms]],
    profileWPositions];
  profileY2Positions = Select[profileWPositions,
    StringContainsQ[profileTexts[[#]], "Coupling[y2,"] &];
  profileY2ConjPositions = Select[profileWPositions,
    StringContainsQ[profileTexts[[#]], "Coupling[y2Conj,"] &];
  profileUnknown = Complement[profileWPositions,
    Join[profileY2Positions, profileY2ConjPositions]];
  profileOverlap = Intersection[profileY2Positions, profileY2ConjPositions];
  profileRen = Total[profileTerms[[profileRenPositions]]];
  profileY2 = Total[profileTerms[[profileY2Positions]]];
  profileY2Conj = Total[profileTerms[[profileY2ConjPositions]]];
  profileExact = TrueQ[
    Expand[profileRen + Total[profileTerms[[profileWPositions]]] -
      profileTree] === 0];

  (* Scalar contacts only: exclude fermions, derivatives, field strengths,
     Gamma/spinor operators, and every Higgs-only term already in L_SM.
     All selected contacts must contain exactly four scalar field powers.
     The tree matching may also contain unrelated higher-dimensional terms;
     these are intentionally absent from this isolated renormalisable probe. *)
  profileForbidden = {
    ", Fermion,", "FieldStrength[", "GammaCC", "GammaM[",
    "NCM[", "CovariantD[", "Derivative[", "CD[", "hbar"
  };
  profileScalarCandidates = Select[profileRenPositions,
    Function[pos,
      Module[{text = profileTexts[[pos]]},
        profileBSMQ[text] &&
        StringContainsQ[text, ", Scalar,"] &&
        !AnyTrue[profileForbidden, StringContainsQ[text, #] &]
      ]
    ]
  ];
  profileCandidateDegrees = D2ProfileScalarDegree /@
    profileTerms[[profileScalarCandidates]];
  profileQuarticPositions = Select[profileScalarCandidates,
    D2ProfileScalarDegree[profileTerms[[#]]] === 4 &];
  profileQuarticUnresolved = Select[profileScalarCandidates,
    D2ProfileScalarDegree[profileTerms[[#]]] === 0 &];
  profileExtraQuarticPositions = Select[profileQuarticPositions,
    StringContainsQ[profileTexts[[#]], "lambdaT3ExtraQ"] &];
  profileStandardQuarticPositions = Complement[
    profileQuarticPositions, profileExtraQuarticPositions];
  profileMissingExtra = Select[profileExtraNames,
    Function[coupling,
      !AnyTrue[profileExtraQuarticPositions,
        Function[pos, StringContainsQ[profileTexts[[pos]], coupling]]]
    ]
  ];
  profileQuarticHbar = Select[profileQuarticPositions,
    !FreeQ[profileTerms[[#]], hbar] &];

  (* The full-general UV construction supplied L_SM; the newly registered
     physical heavy scalar objects supply canonical free mass/kinetic terms.
     Unlike the old 'non-GammaCC' probe, this never accidentally includes
     unclassified higher-dimensional EFT operators. *)
  (* Smoke probes use the same post-F physical registry, but deliberately
     separate the SM and heavy-field free kinetic/mass sectors.  A successful
     isolated Match is not a substitute for the full physical EFT1 Match. *)
  profileSMOnly = CheckAbort[
    RelabelIndices[Expand[uvBuild["LSM"]]], $Aborted];
  profileS2ROnly = CheckAbort[
    RelabelIndices[Expand[FreeLag[T3S2R]]], $Aborted];
  profileS1Only = CheckAbort[
    RelabelIndices[Expand[FreeLag[NewScalar1]]], $Aborted];
  profileHeavyOnly = CheckAbort[
    RelabelIndices[Expand[FreeLag[NewScalar1, T3S2R, T3S2I]]],
    $Aborted];
  profileFree = CheckAbort[
    RelabelIndices[Expand[
      uvBuild["LSM"] + FreeLag[NewScalar1, T3S2R, T3S2I]
    ]], $Aborted
  ];
  profileStandard = If[profileFree === $Aborted, $Aborted,
    RelabelIndices[Expand[
      profileFree + Total[profileTerms[[profileStandardQuarticPositions]]]
    ]]
  ];
  profileGeneral = If[profileStandard === $Aborted, $Aborted,
    RelabelIndices[Expand[
      profileStandard + Total[profileTerms[[profileExtraQuarticPositions]]]
    ]]
  ];

  (* Diagnostic comparison with the same heavy-scalar free and quartic
     interactions but WITHOUT stand-alone L_SM.  The SM gauge/light fields
     that occur inside covariant derivatives and BSM operators are retained.
     Do not interpret this reduced input as the authoritative EFT1.  Pure
     SM terms must be restored in the final SMEFT, and the one-loop heavy
     threshold must not be assumed equivalent without its own validation. *)
  profileBSMFree = profileHeavyOnly;
  profileBSMStandard = RelabelIndices[Expand[
    profileBSMFree + Total[profileTerms[[profileStandardQuarticPositions]]]
  ]];
  profileBSMGeneral = RelabelIndices[Expand[
    profileBSMStandard + Total[profileTerms[[profileExtraQuarticPositions]]]
  ]];
  profileBSMWithY2 = RelabelIndices[Expand[profileBSMGeneral + profileY2]];
  profileBSMWithY2Conj = RelabelIndices[Expand[
    profileBSMGeneral + profileY2Conj]];
  profileBSMWithBoth = RelabelIndices[Expand[
    profileBSMGeneral + profileY2 + profileY2Conj]];

  profileAudit = <|
    "Status" -> "Inspected", "Model" -> "D_-2",
    "FullGeneralInteractionFlags" -> True,
    "RealHeavyScalars" -> {"NewScalar1", "T3S2R", "T3S2I"},
    "ScalarMassLabels" -> {"MS1", "T3S2RMass", "T3S2IMass"},
    "ProfileStartUnix" -> profileStarted - 2208988800,
    "TreeByteCount" -> ByteCount[profileTree],
    "TreeLeafCount" -> LeafCount[profileTree],
    "TreeInputSource" -> "eft1_after_F_realbasis_tree.wxf",
    "CompactTransitionHead" -> D2Text[Head[profileCompactTree]],
    "ExplicitMatchesExpandedCanonical" -> profileExactRepresentation,
    "ExpandedTermCount" -> Length[profileTerms],
    "GammaCCScalarWilsonTermCount" -> Length[profileWPositions],
    "Y1Y2WilsonTermCount" -> Length[profileY2Positions],
    "Y1Y2ConjWilsonTermCount" -> Length[profileY2ConjPositions],
    "UnclassifiedWilsonTermCount" -> Length[profileUnknown],
    "OverlappingWilsonTermCount" -> Length[profileOverlap],
    "ExactTermPartition" -> profileExact,
    "ScalarPotentialCandidateCount" -> Length[profileScalarCandidates],
    "ScalarPotentialCandidateDegrees" -> profileCandidateDegrees,
    "SelectedScalarQuarticTermCount" -> Length[profileQuarticPositions],
    "StandardScalarQuarticTermCount" ->
      Length[profileStandardQuarticPositions],
    "ExtraScalarQuarticTermCount" ->
      Length[profileExtraQuarticPositions],
    "MissingGeneralQuarticCouplings" -> profileMissingExtra,
    "UnresolvedScalarFieldDegreeCount" -> Length[profileQuarticUnresolved],
    "NonzeroHbarQuarticTerms" -> Length[profileQuarticHbar],
    "SMOnlyBytes" -> ByteCount[profileSMOnly],
    "S2RFreeOnlyBytes" -> ByteCount[profileS2ROnly],
    "S1FreeOnlyBytes" -> ByteCount[profileS1Only],
    "AllHeavyFreeOnlyBytes" -> ByteCount[profileHeavyOnly],
    "SMPlusFreeHeavyScalarBytes" -> ByteCount[profileFree],
    "StandardScalarSectorBytes" -> ByteCount[profileStandard],
    "GeneralScalarSectorBytes" -> ByteCount[profileGeneral],
    "BSMFreeSectorBytes" -> ByteCount[profileBSMFree],
    "BSMStandardSectorBytes" -> ByteCount[profileBSMStandard],
    "BSMGeneralSectorBytes" -> ByteCount[profileBSMGeneral],
    "BSMGeneralSectorContainsExplicitLSM" -> False,
    "BSMWithY2SectorBytes" -> ByteCount[profileBSMWithY2],
    "BSMWithY2ConjSectorBytes" -> ByteCount[profileBSMWithY2Conj],
    "SMFreeScalarSectorSource" ->
      "UV general L_SM plus registered heavy S1, R, I FreeLag",
    "QuarticSource" -> "complete explicit matched EFT1 tree; exact scalar power degree=4",
    "SMHiggsSelfQuarticNotDuplicated" -> True,
    "AllGeneralQuarticsIncludedInDiagnosticGeneralSector" ->
      (profileMissingExtra === {}),
    "DirectWeinbergInsertedIntoMatch" -> False,
    "AuthoritativeFullTreeUntouched" -> True,
    "BuildAndInventorySeconds" -> AbsoluteTime[] - profileStarted
  |>;
  Export[FileNameJoin[{profileDir, "operator_sector_audit.json"}],
    profileAudit, "RawJSON"];
  Print["[profile] EFT1 terms: ", Length[profileTerms],
    "; LLSS: ", Length[profileWPositions],
    "; scalar quartics: ", Length[profileQuarticPositions],
    " (general: ", Length[profileExtraQuarticPositions], ")"];
  Print["[profile] Explicit/canonical tree equivalent: ",
    profileExactRepresentation, "; missing general quartics: ",
    profileMissingExtra];

  If[!profileExactRepresentation || !profileExact ||
     Length[profileWPositions] === 0 || Length[profileUnknown] > 0 ||
     Length[profileOverlap] > 0 || Length[profileY2Positions] === 0 ||
     Length[profileY2ConjPositions] === 0,
    D2Stop[31, "Cannot safely partition physical EFT1 tree for profiling",
      <|"Audit" -> profileAudit|>]
  ];
  If[Length[profileQuarticPositions] === 0 ||
     Length[profileExtraQuarticPositions] === 0 ||
     profileMissingExtra =!= {} || Length[profileQuarticUnresolved] > 0 ||
     Length[profileQuarticHbar] > 0 ||
     MemberQ[{$Failed, $Aborted}, profileSMOnly] ||
     MemberQ[{$Failed, $Aborted}, profileS2ROnly] ||
     MemberQ[{$Failed, $Aborted}, profileS1Only] ||
     MemberQ[{$Failed, $Aborted}, profileHeavyOnly] ||
     MemberQ[{$Failed, $Aborted}, profileFree] ||
     MemberQ[{$Failed, $Aborted}, profileStandard] ||
     MemberQ[{$Failed, $Aborted}, profileGeneral] ||
     MemberQ[{$Failed, $Aborted}, profileBSMFree] ||
     MemberQ[{$Failed, $Aborted}, profileBSMStandard] ||
     MemberQ[{$Failed, $Aborted}, profileBSMGeneral] ||
     MemberQ[{$Failed, $Aborted}, profileBSMWithY2] ||
     MemberQ[{$Failed, $Aborted}, profileBSMWithY2Conj] ||
     MemberQ[{$Failed, $Aborted}, profileBSMWithBoth],
    D2Stop[34, "Cannot certify incremental scalar-sector inventory",
      <|"Audit" -> profileAudit|>]
  ];

  If[profileProbe === "inspect",
    D2SaveStatus["ProfileTreeInspected", <|
      "OperatorAudit" -> FileNameJoin[{profileDir, "operator_sector_audit.json"}]
    |>];
    Print["[profile] Structural inspection complete; no Match[] called."];
    Exit[0]
  ];

  profileInput = Switch[profileProbe,
    "sm-only", profileSMOnly,
    "s2r-only", profileS2ROnly,
    "s1-only", profileS1Only,
    "heavy-only", profileHeavyOnly,
    "free", profileFree,
    "scalar-standard", profileStandard,
    "scalar-general", profileGeneral,
    "scalar-with-y2", RelabelIndices[Expand[profileGeneral + profileY2]],
    "scalar-with-y2Conj", RelabelIndices[Expand[profileGeneral + profileY2Conj]],
    "bsm-free", profileBSMFree,
    "bsm-standard", profileBSMStandard,
    "bsm-general", profileBSMGeneral,
    "bsm-with-y2", profileBSMWithY2,
    "bsm-with-y2Conj", profileBSMWithY2Conj,
    "bsm-with-both", profileBSMWithBoth,
    (* Legacy baselines remain available only as explicit diagnostic modes. *)
    "renormalisable", profileRen,
    "with_y2", Expand[profileRen + profileY2],
    "with_y2Conj", Expand[profileRen + profileY2Conj],
    "full-tree", transitionTree,
    _, $Failed
  ];
  If[profileInput === $Failed,
    D2Stop[32, "Unrecognized diagnostic input"]];
  Print["[profile] Starting ", profileProbe,
    " tree Match[] only; Wolfram limit ", profileLimit, " s"];
  Print["[profile] Input bytes: ", ByteCount[profileInput],
    "; leaves: ", LeafCount[profileInput],
    "; memory-in-use: ", MemoryInUse[]];
  profileMatchStarted = AbsoluteTime[];
  (* Stage 1 successfully runs Matchete matching inside UsingFrontEnd.
     Do the same here: Matchete's headless Match[] may invoke frontend
     services even after a separate UsingFrontEnd[Needs[...]] returned. *)
  profileMatch = TimeConstrained[
    CheckAbort[
      UsingFrontEnd[
        Match[profileInput, EFTOrder -> 5, LoopOrder -> 0]
      ],
      $Aborted
    ],
    profileLimit, $TimedOut
  ];
  profileMatchSeconds = AbsoluteTime[] - profileMatchStarted;
  profileResultStatus = Which[
    profileMatch === $TimedOut, "TimedOut",
    profileMatch === $Failed, "Failed",
    profileMatch === $Aborted, "Aborted",
    Head[profileMatch] === Match, "UnevaluatedMatch",
    True, "MatchReturned"
  ];
  profileResult = <|
    "Status" -> profileResultStatus,
    "Probe" -> profileProbe,
    "ElapsedSeconds" -> profileMatchSeconds,
    "InputByteCount" -> ByteCount[profileInput],
    "InputLeafCount" -> LeafCount[profileInput],
    "ResultHead" -> D2Text[Head[profileMatch]],
    "ResultByteCount" -> If[profileResultStatus === "MatchReturned",
      ByteCount[profileMatch], 0],
    "MemoryInUse" -> MemoryInUse[],
    "MaxMemoryUsed" -> MaxMemoryUsed[],
    "DiagnosticOnly" -> True,
    "FullGeneralMatchingCertified" -> False
  |>;
  profileResultPath = FileNameJoin[{profileDir,
    "probe_result_" <> profileProbe <> ".json"}];
  profileExportStatus = Quiet @ Check[
    Export[profileResultPath, profileResult, "RawJSON"], $Failed];
  If[profileExportStatus === $Failed || !FileExistsQ[profileResultPath],
    D2Stop[35, "Profile probe result JSON export failed",
      <|"Probe" -> profileProbe, "Path" -> profileResultPath|>]
  ];
  D2SaveStatus["ProfileTreeProbeFinished", <|
    "Probe" -> profileProbe,
    "ProbeStatus" -> profileResultStatus,
    "ElapsedSeconds" -> profileMatchSeconds,
    "ResultPath" -> profileResultPath
  |>];
  Print["[profile] ", profileProbe, ": ", profileResultStatus,
    "; elapsed s: ", NumberForm[profileMatchSeconds, {8, 2}]];
  Exit[If[profileResultStatus === "MatchReturned" ||
    profileResultStatus === "TimedOut", 0, 33]]
];

(* Consistency with successful general D(-2) first threshold:
   keep Matchete's full sequence (Match, GreensSimplify, EOMSimplify,
   EvaluateLoopFunctions, ReplaceEffectiveCouplings) inside a live
   service frontend for ALL three fixed-order stages. No physics changed. *)
(* [A] Matching the tree EFT at tree order. *)
Print["[D(-2) scalar threshold] [A] Tree Match of EFT1 L0"];
Print["[D(-2) scalar threshold] [A] tree input: ",
  ByteCount[transitionTree], " bytes; ", LeafCount[transitionTree], " leaves"];
d2StageAStart = AbsoluteTime[];
treeResult = UsingFrontEnd[RunT3Matching[transitionTree, 5, 0]];
Print["[D(-2) scalar threshold] [A] elapsed seconds: ",
  AbsoluteTime[] - d2StageAStart];
If[!D2Success[treeResult],
  D2Stop[21, "Scalar tree matching failed",
    <|"StageResult" -> If[AssociationQ[treeResult],
      Lookup[treeResult,"Status","Unknown"],D2Text[treeResult]]|>]];
treeMatched = CompactExplicitEFT[treeResult];
If[treeMatched === $Failed,
  D2Stop[22, "Scalar tree EFT could not be expanded"]];
Export[FileNameJoin[{stageDir, "scalar_hard_tree.wxf"}], treeMatched, "WXF"];

(* [B] Local hard one-loop matching acts ONLY on tree-level EFT1. *)
Print["[D(-2) scalar threshold] [B] One-loop Match of EFT1 L0"];
d2StageBStart = AbsoluteTime[];
loopResult = UsingFrontEnd[RunT3Matching[transitionTree, 5, 1]];
Print["[D(-2) scalar threshold] [B] elapsed seconds: ",
  AbsoluteTime[] - d2StageBStart];
If[!D2Success[loopResult], D2Stop[23, "Scalar one-loop matching failed",
  <|"StageResult" -> If[AssociationQ[loopResult],
    Lookup[loopResult,"Status","Unknown"],D2Text[loopResult]]|>]];
loopMatched = CompactExplicitEFT[loopResult];
If[loopMatched === $Failed,
  D2Stop[24, "Scalar one-loop EFT could not be expanded"]];
localLoop = Expand[loopMatched - treeMatched];
Export[FileNameJoin[{stageDir, "scalar_hard_local_one_loop.wxf"}],
  localLoop, "WXF"];

(* [C] Inherited one-loop EFT1 correction, propagated by TREE matching. *)
Print["[D(-2) scalar threshold] [C] Tree propagation of inherited O(hbar) EFT1"];
d2StageCStart = AbsoluteTime[];
probeResult = UsingFrontEnd[RunT3Matching[transitionFullCanonical, 5, 0]];
Print["[D(-2) scalar threshold] [C] elapsed seconds: ",
  AbsoluteTime[] - d2StageCStart];
If[!D2Success[probeResult], D2Stop[25, "Inherited one-loop tree propagation failed",
  <|"StageResult" -> If[AssociationQ[probeResult],
    Lookup[probeResult,"Status","Unknown"],D2Text[probeResult]]|>]];
probeMatched = CompactExplicitEFT[probeResult];
If[probeMatched === $Failed || FreeQ[probeMatched, hbar],
  D2Stop[26, "Inherited EFT lacks explicit hbar after tree propagation"]];
inheritedLoop = Expand[hbar Coefficient[
  Expand[probeMatched - treeMatched], hbar, 1]];
Export[FileNameJoin[{stageDir, "scalar_inherited_one_loop.wxf"}],
  inheritedLoop, "WXF"];

(* Fixed-order SMEFT: tree plus two disjoint one-loop sources.  The direct
   running piece remains a separate pure-SM coefficient with NO hbar in the
   generated .wl, and is combined only after scalar hard matching. *)
hardEFT = Expand[treeMatched + localLoop + inheritedLoop];
hardText = D2Text[hardEFT];
If[AnyTrue[{"NewScalar1", "T3S2R", "T3S2I", "NewFermion", "NewScalar2"},
     StringContainsQ[hardText, "Field[" <> # <> ","] &],
  D2Stop[28, "Matched EFT still contains integrated-out BSM fields"]
];
Export[FileNameJoin[{stageDir, "scalar_hard_smeft.wxf"}], hardEFT, "WXF"];
Export[FileNameJoin[{stageDir, "scalar_hard_smeft_inputform.txt"}],
  D2Text[hardEFT], "Text"];

Print["[D(-2) scalar threshold] Extracting hard Weinberg operator..."];
hardExtraction = Quiet @ Check[
  ExtractWeinbergCoefficient[hardEFT], $Failed];
hardStatus = If[AssociationQ[hardExtraction],
  Lookup[hardExtraction,"Status","Unknown"], "Failed"];
hardC5 = If[hardStatus === "Success",
  Lookup[hardExtraction,"Coefficient", $Failed], $Failed];
If[hardC5 === $Failed || MissingQ[hardC5],
  D2Stop[27, "Hard scalar C5 extraction not certified",
    <|"ExtractionStatus" -> hardStatus,
      "HardSMEFTExported" -> True|>]
];
Export[FileNameJoin[{stageDir, "scalar_hard_c5_inputform.txt"}],
  D2Text[hardC5], "Text"];

(* Do not blindly add hardC5 to a p,q-indexed tensor if Matchete's
   extracted hard coefficient contains its own dummy flavours.  Export a
   fixed-order assembly formula and each independently checkable source.
   A tensor index-map check is required before physical C5 certification. *)
Export[FileNameJoin[{stageDir, "smeft_c5_assembly.wl"}],
  "(* Matchete native loop bookkeeping: hbar=1/(16 Pi^2). *)\n" <>
  "(* HARD_C5: see scalar_hard_c5_inputform.txt (Matchete flavour dummies). *)\n" <>
  "(* RUN_C5: see direct_running_c5_inputform.txt (external p,q). *)\n" <>
  "(* C5_SMEFT[p,q] = HARD_C5[p,q] + hbar RUN_C5[p,q]. *)\n",
  "Text"];
D2SaveStatus["HardScalarThresholdMatched_FlavorAssemblyPending", <|
  "TreeMatching" -> True,
  "OneLoopMatching" -> True,
  "InheritedLoopTreePropagation" -> True,
  "HardSMEFTExported" -> True,
  "HardC5ExtractionStatus" -> hardStatus,
  "HardC5InputForm" -> FileNameJoin[{stageDir, "scalar_hard_c5_inputform.txt"}],
  "RunningC5InputForm" -> FileNameJoin[{stageDir, "direct_running_c5_inputform.txt"}],
  "SMEFTC5AssemblyPath" -> FileNameJoin[{stageDir, "smeft_c5_assembly.wl"}],
  "PhysicalMassRelationsImposed" -> False,
  "FullFlavorHardC5Verified" -> False,
  "AllScalarFieldsIntegratedOut" -> True
|>];
Print["SUCCESS: scalar threshold and hard C5 extracted; full-flavour hard/index assembly pending."];
Exit[0];
(* END_BODY_scalar-real-singlet-profile *)
];
