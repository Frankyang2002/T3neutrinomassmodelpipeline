(* Live restricted T3 UV topology and one-loop gauge checks for the 16
   ordinary models. The EFT1 gauge checks use the scalar-only registry.
   Usage: wolframscript -file scripts/RunT3RGBetaTopologyAudit.wl OUTPUT.json
*)
If[Quiet@Check[Needs["RGBeta`"]; True, False] =!= True,
  Print["BLOCKED: RGBeta could not be loaded"]; Exit[3]];
T3AuditScript = ExpandFileName[$InputFileName];
T3AuditRoot = DirectoryName[DirectoryName[T3AuditScript]];
T3AuditModelPath = "RGE/running/rgbeta/T3RGBetaModel.wl";
T3AuditCataloguePath = "RGE/general/generated/general_rgbeta_quartic_registry.json";
Get[FileNameJoin[{T3AuditRoot, T3AuditModelPath}]];

T3AuditText[x_] := ToString[x, InputForm];
T3AuditHash[path_] := IntegerString[FileHash[path, "SHA256"], 16, 64];
T3AuditEvaluate[expr_] := CheckAbort[
  TimeConstrained[Quiet@Check[expr, $Failed], 10, $TimedOut], $Aborted];
SetAttributes[T3AuditEvaluate, HoldAll];
T3AuditFailureQ[x_] := MemberQ[{$Failed, $Aborted, $TimedOut}, x];
T3AuditRead[record_Association, name_String] := Module[{keys},
  keys = Select[Keys[record],
    Last[StringSplit[T3AuditText[#], "`"]] === name &];
  If[Length[keys] === 1, Lookup[record, First[keys]], $Failed]
];
T3AuditVertex[registry_, symbol_, fields_List, axes_List, flavour_List] :=
 Module[{record, inv, coupling, bar, value},
  record = Lookup[registry, symbol, <||>];
  inv = T3AuditRead[record, "Invariant"];
  coupling = T3AuditRead[record, "Coupling"];
  bar = T3AuditRead[record, "CouplingBar"];
  If[T3AuditRead[record, "Fields"] =!= fields ||
     MemberQ[{inv, coupling, bar}, $Failed], Return[$Failed]];
  If[If[flavour === {}, T3AuditRead[record, "SelfConjugate"] =!= False,
      T3AuditRead[record, "Chirality"] =!= Right], Return[$Failed]];
  value = T3AuditEvaluate[{inv @@ axes, coupling @@ flavour, bar @@ flavour}];
  If[!ListQ[value] || MemberQ[value, $Failed], Return[$Failed]];
  <|"name" -> SymbolName[symbol], "fields" -> T3AuditText[fields],
    "kernel" -> First[value], "coupling" -> T3AuditText[value[[2]]],
    "coupling_bar" -> T3AuditText[value[[3]]]|>
];

(* Compare the raw invariant product with contractions of unit group tensors.
   p,q and h,k stay open. These expressions use the registry's formal
   indices. No Lorentz sign, coupling normalization or field redefinition
   is folded into the target. *)
T3AuditDelta[i_, j_] := del[SU2L[fund], i, j];
T3AuditEpsilon[i_, j_] := eps[SU2L[fund], i, j];
T3AuditProjector[] := (T3AuditDelta[taP, taH] T3AuditDelta[taQ, taK] +
  T3AuditDelta[taP, taK] T3AuditDelta[taQ, taH])/2;
T3AuditTrace[] := T3AuditDelta[taP, taQ] T3AuditDelta[taH, taK];
T3AuditEpsilonProjector[] :=
  (T3AuditEpsilon[taH, taP] T3AuditEpsilon[taK, taQ] +
   T3AuditEpsilon[taK, taP] T3AuditEpsilon[taH, taQ])/2;
T3AuditTargets["A"] := {-T3AuditProjector[]};
T3AuditTargets["B"] := {T3AuditEpsilonProjector[], T3AuditTrace[] - T3AuditProjector[]};
T3AuditTargets["C"] := {(T3AuditTrace[] + T3AuditProjector[])/2};
T3AuditTargets["D"] := {T3AuditProjector[]};
T3AuditTargets["E"] := {T3AuditTrace[] - T3AuditProjector[], T3AuditEpsilonProjector[]};

T3AuditCompare[value_, targets_List] := Module[{differences},
  differences = If[T3AuditFailureQ[value], {},
    (T3AuditEvaluate[FullSimplify[Expand[value - #]]] & /@ targets)];
  <|"native_value" -> T3AuditText[value],
    "targets" -> (T3AuditText /@ targets),
    "differences" -> (T3AuditText /@ differences),
    "status" -> Which[
      MemberQ[differences, 0], "EXACT",
      AnyTrue[Prepend[differences, value], T3AuditFailureQ], "EVALUATION_BLOCKED",
      True, "UNRESOLVED_OR_DIFFERENT"]|>
];

(* RGBeta leaves some external epsilons in opposite index order. Compare
   all 16 open components of the already reduced expression. This uses
   only delta and oriented epsilon on the external doublets. No native
   definitions, internal tensors, or contraction rules are modified. *)
T3AuditExternalComponents[expr_] := Module[{inert, axes, values},
  inert = expr /. {
    HoldPattern[del[SU2L[fund], i_, j_]] :> Inactive[KroneckerDelta][i, j],
    HoldPattern[eps[SU2L[fund], i_, j_]] :> Inactive[Signature][{i, j}]};
  axes = {taH, taK, taP, taQ};
  values = (Activate[inert /. Thread[axes -> #]] &) /@
    Tuples[{1, 2}, Length[axes]];
  If[AllTrue[values, MatchQ[#, _Integer | _Rational] &], values, $Failed]
];

T3AuditTopology[class_, majorana_] := Module[
  {second, vertices, y1Kernel, massKernel, y2Kernel, portalKernel,
   value, targets, nativeComponents, targetComponents, componentResidual},
  second = If[majorana, F, Fc];
  vertices = {
    T3AuditVertex[$yukawas, y1, {Bar[S1], l, F}, {taS, taP, taF}, {taI, taJ}],
    T3AuditVertex[$fermionMasses, MF, {F, second}, {taF, taFc}, {taJ, taKf}],
    T3AuditVertex[$yukawas, y2, {S2, l, second}, {taT, taQ, taFc}, {taL, taKf}],
    T3AuditVertex[$quartics, lambdaT3, {H, H, S1, Bar[S2]},
      {taH, taK, taS, taT}, {}]};
  If[MemberQ[vertices, $Failed],
    Return[<|"status" -> "REGISTRY_MISMATCH"|>]];
  {y1Kernel, massKernel, y2Kernel, portalKernel} = Lookup[vertices, "kernel"];
  value = T3AuditEvaluate[Expand[y1Kernel massKernel y2Kernel portalKernel]];
  targets = T3AuditTargets[class];
  nativeComponents = T3AuditExternalComponents[value];
  targetComponents = T3AuditExternalComponents[First[targets]];
  componentResidual = If[ListQ[nativeComponents] && ListQ[targetComponents],
    Max[Abs[nativeComponents - targetComponents]], $Failed];
  Join[T3AuditCompare[value, targets],
    <|"exact_external_component_match" -> (componentResidual === 0),
      "external_component_axis_order" -> {"H", "H", "L", "L"},
      "max_external_component_residual" ->
        If[componentResidual === $Failed, Null, T3AuditText[componentResidual]],
      "vertices" -> (MapAt[T3AuditText, #, Key["kernel"]] & /@ vertices)|>]
];

(* b for dg/dln(mu) = b g^3/(16 Pi^2), with the project's Q=T3+Y.
   One complex scalar contributes T(R)/3 and one Weyl fermion 2 T(R)/3.
   The heavy flavour multiplicity is three. The SM inputs are fixed. *)
T3AuditIndex[d_] := d (d^2 - 1)/12;
T3AuditGaugeExpected[{d1_, d2_, df_, alpha_}, uv_] := Module[
  {yf = (alpha + 1)/2, weyl},
  weyl = If[uv, 3 If[yf === 0, 1, 2], 0];
  {41/6 + (d1 (alpha/2)^2 + d2 ((alpha + 2)/2)^2)/3 +
     2 weyl df yf^2/3,
   -19/6 + (T3AuditIndex[d1] + T3AuditIndex[d2])/3 +
     2 weyl T3AuditIndex[df]/3,
   -7}
];
T3AuditGauge[args_, uv_] := Module[{symbols, expected},
  symbols = {gY, g2, g3};
  expected = T3AuditGaugeExpected[args, uv];
  AssociationThread[SymbolName /@ symbols,
    MapThread[Function[{g, b},
      Module[{raw},
        (* Native BetaTerm returns d(g^2)/dln(mu), with the loop factor
           stripped. RGBeta's progress display can emit a front-end
           message in a headless kernel while still returning the beta. *)
        raw = CheckAbort[TimeConstrained[
          Quiet[BetaTerm[g, 1], FrontEndObject::notavail], 10, $TimedOut], $Aborted];
        Join[T3AuditCompare[raw, {2 b g^4}], <|"expected_b" -> T3AuditText[b]|>]
      ]], {symbols, expected}]]
];

T3AuditStage[class_, args_, uv_] := Module[{build, majorana, active, gauge},
  build = T3AuditEvaluate[Apply[If[uv, T3RGBetaBuild, T3RGBetaBuildEFT1], args]];
  If[!AssociationQ[build], Return[<|"status" -> "BUILD_BLOCKED"|>]];
  majorana = args[[4]] === -1;
  active = KeyExistsQ[$fermions, #] & /@ {F, Fc};
  If[active =!= If[uv, {True, !majorana}, {False, False}] ||
    (!uv && (AnyTrue[{y1, y2}, KeyExistsQ[$yukawas, #] &] ||
       KeyExistsQ[$fermionMasses, MF])) ||
    !AllTrue[{S1, S2}, KeyExistsQ[$scalars, #] &],
    Return[<|"status" -> "FIELD_REGISTRY_MISMATCH"|>]];
  gauge = T3AuditGauge[args, uv];
  Join[<|"status" -> "BUILT", "heavy_weyl_fields" -> Pick[{"F", "Fc"}, active],
     "heavy_flavours_per_weyl_field" -> If[uv, Dim[heavy], 0],
     "gauge" -> gauge|>,
    If[uv, <|"uv_topology" -> T3AuditTopology[class, majorana]|>, <||>]]
];

T3AuditCase[name_, entry_] := Module[{args, class},
  args = Append[entry["dimensions"], entry["alpha"]];
  class = First[StringSplit[name, "_"]];
  <|"dimensions_alpha" -> args, "mass_type" -> If[Last[args] === -1, "Majorana", "Dirac"],
    "UV" -> T3AuditStage[class, args, True],
    "EFT1" -> T3AuditStage[class, args, False]|>
];

T3AuditReport[] := Module[
  {catalogue, entries, cases, stages, gauges, topology, counts, flags},
  flags = {"T3_EXPERIMENTAL_GENERAL_FERMIONS", "T3_EXPERIMENTAL_GENERAL_QUADRATICS",
    "T3_EXPERIMENTAL_GENERAL_QUARTICS", "T3_EXPERIMENTAL_FLAVOR_MASSES"};
  If[AnyTrue[flags, Environment[#] === "1" &],
    Print["BLOCKED: unrestricted T3 feature flag enabled"]; Return[$Failed]];
  catalogue = Quiet@Check[Import[
    FileNameJoin[{T3AuditRoot, T3AuditCataloguePath}], "RawJSON"], $Failed];
  entries = If[AssociationQ[catalogue], Lookup[catalogue, "models", <||>], <||>];
  If[!AssociationQ[entries] || Length[entries] =!= 16,
    Print["BLOCKED: expected the 16 ordinary T3 models in the registry"]; Return[$Failed]];
  cases = Association@KeyValueMap[Function[{name, entry},
    Print["Checking RGBeta ", name]; name -> T3AuditCase[name, entry]], KeySort[entries]];
  stages = Flatten[Lookup[Values[cases], {"UV", "EFT1"}]];
  gauges = Flatten[Values /@ Lookup[Select[stages, #["status"] === "BUILT" &], "gauge"]];
  topology = Lookup[Lookup[Values[cases], "UV"], "uv_topology", <||>];
  counts = <|"stages_built" -> Count[Lookup[stages, "status"], "BUILT"],
    "gauge_exact" -> Count[Lookup[gauges, "status", ""], "EXACT"],
    "uv_topology_native_symbolic_exact" -> Count[Lookup[topology, "status", ""], "EXACT"],
    "uv_topology_external_component_exact" ->
      Count[Lookup[topology, "exact_external_component_match", False], True]|>;
  <|"format" -> "t3-rgbeta-topology-audit-v1",
    "rgbeta_version" -> $RGBetaVersion, "wolfram_version" -> $Version,
    "audit_script_sha256" -> T3AuditHash[T3AuditScript],
    "model_source" -> T3AuditModelPath,
    "model_sha256" -> T3AuditHash[FileNameJoin[{T3AuditRoot, T3AuditModelPath}]],
    "catalogue_source" -> T3AuditCataloguePath,
    "catalogue_sha256" -> T3AuditHash[FileNameJoin[{T3AuditRoot, T3AuditCataloguePath}]],
    "physical_action_certified" -> False, "nongauge_beta_functions_tested" -> False,
    "threshold_matching_performed" -> False,
    "counts" -> counts, "models" -> cases|>
];

T3AuditRun[args_List] := Module[{out, temp, report, counts},
  If[Length[args] =!= 1, Print["Usage: OUTPUT.json"]; Return[2]];
  out = ExpandFileName[First[args]];
  temp = out <> ".partial";
  If[FileExistsQ[out] || FileExistsQ[temp],
    Print["BLOCKED: output or partial already exists: ", out]; Return[2]];
  report = T3AuditReport[];
  If[!AssociationQ[report], Return[3]];
  If[!DirectoryQ[DirectoryName[out]],
    CreateDirectory[DirectoryName[out], CreateIntermediateDirectories -> True]];
  If[Quiet@Check[Export[temp, report, "RawJSON"], $Failed] === $Failed ||
     !FileExistsQ[temp] || Quiet@Check[Import[temp, "RawJSON"], $Failed] =!= report ||
     Quiet@Check[RenameFile[temp, out], $Failed] === $Failed,
    Print["BLOCKED: could not finalize report: ", out]; Return[4]];
  counts = report["counts"];
  Print["RGBeta registries: ", counts["stages_built"], "/32 built"];
  Print["One-loop gauge beta terms: ", counts["gauge_exact"], "/96 exact"];
  Print["UV topology native symbolic equality: ",
    counts["uv_topology_native_symbolic_exact"], "/16 exact"];
  Print["UV topology external-component equality: ",
    counts["uv_topology_external_component_exact"], "/16 exact"];
  Print["Report: ", out];
  If[counts["stages_built"] === 32 && counts["gauge_exact"] === 96 &&
     counts["uv_topology_external_component_exact"] === 16, 0, 6]
];

If[Length[$ScriptCommandLine] > 0,
  Exit[T3AuditRun[Rest[$ScriptCommandLine]]]];
