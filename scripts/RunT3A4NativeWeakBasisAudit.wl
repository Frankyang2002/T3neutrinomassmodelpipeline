(* Audit the A(-4) Matchete weak generators and signed group tensors in the
   symmetric-square SU(2) reference used for RGBeta. Requires Matchete 0.6.1.
   wolframscript -file scripts/RunT3A4NativeWeakBasisAudit.wl OUTPUT.json
*)
If[!MemberQ[$Packages, "Matchete`"], Needs["Matchete`"]];
Matchete`$TerminalMonitorEnabled = False;

A4WeakScript = ExpandFileName[$InputFileName];
A4WeakRoot = DirectoryName[DirectoryName[A4WeakScript]];
A4WeakSources = {
  "Lagrangian/model/T3ModelCatalog.wl",
  "Lagrangian/model/LagrangianBuilder.wl",
  "Lagrangian/model/T3Fields.wl",
  "Lagrangian/model/SU2Invariants.wl",
  "Lagrangian/interactions/T3Topology.wl",
  "Lagrangian/interactions/ScalarPotential.wl",
  "Lagrangian/interactions/GeneralScalarOperators.wl",
  "Lagrangian/interactions/GeneralScalarVerifiedQuartics.wl",
  "RGE/running/rgbeta/T3RGBetaModel.wl"
};
Scan[Get[FileNameJoin[{A4WeakRoot, #}]] &, Take[A4WeakSources, 2]];

A4WeakText[value_] := ToString[value, InputForm];
A4WeakHash[path_] := IntegerString[FileHash[path, "SHA256"], 16, 64];
A4WeakZeroQ[value_] := AllTrue[Flatten[{FullSimplify[value]}], # === 0 &];
A4WeakRead[name_, shape_List] := Module[{value},
  value = CheckAbort[Check[Normal[GetCGTensor[name]], $Failed], $Failed];
  If[Dimensions[value] =!= shape || !AllTrue[Flatten[value], NumericQ[#] && FreeQ[#, _Real] &],
    Print["BLOCKED: missing exact native tensor ", name];
    Throw[$Failed, "A4Weak"]];
  value
];

A4WeakReport[] := Catch[Module[
  {model, lsm, nativeDoublet, nativeHeavyDoublet, nativeTriplet,
   g1, g2, mix, eps, metric, symmetric, projector, triplet, generators,
   adjointFrame, aligned, mixMatrix, singletMatrix, scale, z,
   movedGenerators, movedY2, exchanged, checks, y, charges, wrongFrame},
  ResetAll[];
  lsm = CheckAbort[LoadModel["SM"], $Failed];
  model = T3ModelFromClass["A", -4, 3];
  If[lsm === $Failed || !AssociationQ[model] ||
     DefineT3Fields[model] =!= True || !AssociationQ[DefineT3InvariantCGs[model]],
    Print["BLOCKED: A(-4) field/CG registration failed"]; Return[$Failed]];

  nativeDoublet = A4WeakRead[gen[SU2L[fund]], {3, 2, 2}];
  nativeHeavyDoublet = A4WeakRead[gen[T3BSMd2], {3, 2, 2}];
  nativeTriplet = A4WeakRead[gen[T3BSMd3], {3, 3, 3}];
  g1 = A4WeakRead[T3Y1CG, {2, 2}];
  g2 = A4WeakRead[T3Y2CG, {2, 2, 3}];
  mix = A4WeakRead[T3MixCG, {2, 2, 3}];

  eps = {{0, 1}, {-1, 0}};
  metric = KroneckerProduct[eps, eps];
  (* Columns are |++>, (|+->+|-+>)/Sqrt[2], |-->. *)
  symmetric = {{1, 0, 0}, {0, 1/Sqrt[2], 0}, {0, 1/Sqrt[2], 0}, {0, 0, 1}};
  singletMatrix = metric . symmetric;
  generators = Table[PauliMatrix[a]/2, {a, 3}];
  projector = IdentityMatrix[2];
  triplet = FullSimplify[
    Transpose[symmetric] .
      (KroneckerProduct[#, projector] + KroneckerProduct[projector, #]) .
      symmetric] & /@ generators;
  (* Determine the common adjoint frame from the registered SM doublet. *)
  adjointFrame = FullSimplify[Table[
    2 Tr[nativeDoublet[[a]] . generators[[b]]], {a, 3}, {b, 3}]];
  aligned = Table[Sum[adjointFrame[[a, b]] triplet[[b]], {b, 3}], {a, 3}];

  (* Solve the field rotation from CGs before testing the kinetic generators. *)
  mixMatrix = Flatten[mix, 1];
  scale = FullSimplify[Sqrt[(ConjugateTranspose[mixMatrix] . mixMatrix)[[1, 1]]]];
  z = FullSimplify[ConjugateTranspose[mixMatrix] . singletMatrix / scale];
  movedGenerators = FullSimplify[ConjugateTranspose[z] . # . z] & /@ nativeTriplet;
  (* eta_Matchete = eps . Fc_reference on the weak index. The conjugate y2
     term contains unbarred S2, while the portal contains barred S2. *)
  movedY2 = Table[Sum[
    Conjugate[g2[[i, j, c]]] eps[[j, k]] z[[c, m]], {j, 2}, {c, 3}],
    {i, 2}, {k, 2}, {m, 3}];
  exchanged = Table[Sum[Conjugate[g1[[i, j]] g2[[k, j, a]]], {j, 2}],
    {i, 2}, {k, 2}, {a, 3}];
  wrongFrame = FullSimplify[ConjugateTranspose[z] . # . z] & /@ nativeTriplet[[{1, 3, 2}]];
  y = model["Scalar2", "Y"];
  charges = FullSimplify[Diagonal[triplet[[3]] + y IdentityMatrix[3]]];
  checks = <|
    "fundamental_adjoint_frame" -> (
      A4WeakZeroQ[Transpose[adjointFrame] . adjointFrame - IdentityMatrix[3]] &&
      A4WeakZeroQ[nativeDoublet - Table[
        Sum[adjointFrame[[a, b]] generators[[b]], {b, 3}], {a, 3}]]),
    "heavy_doublet_same_axes" -> A4WeakZeroQ[nativeHeavyDoublet - nativeDoublet],
    "triplet_rotation_unitary" -> A4WeakZeroQ[ConjugateTranspose[z] . z - IdentityMatrix[3]],
    "triplet_generators" -> MapThread[A4WeakZeroQ[#1 - #2] &,
      {movedGenerators, aligned}],
    "swapped_generator_order_rejected" -> !A4WeakZeroQ[wrongFrame - aligned],
    "wrong_complex_field_map_rejected" -> !A4WeakZeroQ[
      (Transpose[z] . # . Conjugate[z] & /@ nativeTriplet) - aligned],
    "conjugate_doublet_epsilon_intertwines" -> A4WeakZeroQ[
      (Transpose[eps] . (-Conjugate[#]) . eps & /@ nativeHeavyDoublet)
      - nativeHeavyDoublet],
    "UV_yukawa_exchange_equals_mix_CG" -> A4WeakZeroQ[exchanged - mix],
    "F_only_LLSS_group_tensor" -> A4WeakZeroQ[Flatten[exchanged, 1] . z - scale singletMatrix],
    "y1_barred_group_tensor" -> A4WeakZeroQ[Conjugate[g1] - eps],
    "y2_barred_group_tensor" -> A4WeakZeroQ[Flatten[movedY2, 1] + scale singletMatrix],
    "portal_group_tensor" -> A4WeakZeroQ[mixMatrix . Conjugate[z] + scale symmetric],
    "neutral_S2_first" -> (charges === {0, -1, -2})|>;

  <|"format" -> "t3-a4-native-matchete-weak-basis-v1", "model" -> "A_-4",
    "matchete_version" -> $MatcheteVersion, "wolfram_version" -> $Version,
    "scope" -> "Registered Matchete SU(2) tensors versus the declared symmetric-square reference",
    "passed" -> AllTrue[Flatten[Values[checks]], TrueQ], "checks" -> checks,
    "source_hashes" -> AssociationMap[A4WeakHash[FileNameJoin[{A4WeakRoot, #}]] &,
      A4WeakSources],
    "script_sha256" -> A4WeakHash[A4WeakScript],
    "matchete_adjoint_from_reference_xyz" -> adjointFrame,
    "native_fundamental_generators_inputform" -> Map[A4WeakText, nativeDoublet, {3}],
    "native_heavy_doublet_generators_inputform" -> Map[A4WeakText, nativeHeavyDoublet, {3}],
    "native_triplet_generators_inputform" -> Map[A4WeakText, nativeTriplet, {3}],
    "native_CG_inputform" -> AssociationThread[{"y1", "y2", "mix"} ->
      (A4WeakText /@ {g1, g2, mix})],
    "S2_matchete_from_reference_inputform" -> Map[A4WeakText, z, {2}],
    "S2_electric_charges_in_reference_order" -> charges,
    "group_factors" -> AssociationThread[{"y1_barred", "y2_barred", "portal", "F_only_LLSS"} ->
      (A4WeakText /@ {1, -scale, -scale, scale})],
    "native_RGBeta_numeric_axes_exported" -> False,
    "Lorentz_charge_conjugation_conversion_fixed" -> False,
    "complete_physical_C5_certified" -> False|>
], "A4Weak"];

A4WeakRun[args_List] := Module[{out, report, temp},
  If[Length[args] =!= 1, Print["Usage: OUTPUT.json"]; Return[2]];
  out = ExpandFileName[First[args]];
  temp = out <> ".partial";
  If[FileExistsQ[out] || FileExistsQ[temp], Print["Output exists: ", out]; Return[2]];
  report = A4WeakReport[];
  If[!AssociationQ[report], Return[3]];
  If[!DirectoryQ[DirectoryName[out]],
    CreateDirectory[DirectoryName[out], CreateIntermediateDirectories -> True]];
  If[Check[Export[temp, report, "RawJSON"], $Failed] === $Failed ||
     Check[Import[temp, "RawJSON"], $Failed] =!= report ||
     Check[RenameFile[temp, out], $Failed] === $Failed, Return[4]];
  Print["A(-4) weak-basis audit: ", If[report["passed"], "PASSED", "FAILED"]];
  Print["Report: ", out];
  If[report["passed"], 0, 5]
];

If[Length[$ScriptCommandLine] > 0, Exit[A4WeakRun[Rest[$ScriptCommandLine]]]];
