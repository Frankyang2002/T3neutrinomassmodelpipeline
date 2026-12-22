(* D(-2) Weinberg diagnostics from the saved physical EFT1/scalar outputs.
   No mode invokes Match[]. Reports and exact checks retain their original scope.
   wolframscript -file C5Diagnostics.wl MODE OUTPUT_DIR [MODE_ARGUMENT]
   MODE = components | operator_structure | running_symmetry | candidate_assembly |
          warsaw_reference | benchmark | exact_pole.
   The components/running/assembly argument is the running insertion file;
   benchmark takes a config JSON; exact_pole takes NF (currently only 1).
*)
ClearAll["Global`*"];
$T3D2C5CLI = Rest[$ScriptCommandLine];
If[Length[$T3D2C5CLI] < 2, Print["Expected MODE and OUTPUT_DIR"]; Exit[2]];
$T3D2C5Mode = First[$T3D2C5CLI];
$T3D2C5Args = Rest[$T3D2C5CLI];
If[!MemberQ[{"components","operator_structure","running_symmetry","candidate_assembly",
             "warsaw_reference","benchmark","exact_pole"}, $T3D2C5Mode],
  Print["Unknown D(-2) C5 diagnostic mode"]; Exit[2]];
D2Text[x_] := ToString[x, InputForm];

(* Each preflight retains its own status/error contract. *)
If[$T3D2C5Mode === "components",
  args = $T3D2C5Args;
  If[Length[args] =!= 2,
    Print["Usage: OUTPUT_DIR RUNNING_INSERTION.wl"];
    Exit[2]
  ];
  outputDir = ExpandFileName[args[[1]]];
  insertionPath = ExpandFileName[args[[2]]];
  dataDir = FileNameJoin[{outputDir, "data"}];
  profileDir = FileNameJoin[{dataDir, "general_d_m2_scalar_threshold", "profile_tree"}];
  CreateDirectory[profileDir, CreateIntermediateDirectories -> True];
  resultPath = FileNameJoin[{profileDir, "profile_fixed_order_components_result.json"}];
  scriptDir = FileNameJoin[{DirectoryName[ExpandFileName[$InputFileName], 3], "Lagrangian"}];

  ClearAll[ D2Save, D2Fail, D2Terms, D2ContainsHeavy,
    D2HeavyScalarQ, D2HeavyDegree, D2CoefficientStatus];

  D2Save[content_Association] := Export[resultPath, content, "RawJSON"];
  D2Fail[code_Integer, reason_String, extra_: <||>] := (
    Print["[fixed-order] ERROR: ", reason];
    D2Save[Join[<|"Status" -> "Failed", "Reason" -> reason,
      "ExitCode" -> code, "FixedOrderSMEFTAssembled" -> False|>, extra]];
    Exit[code]
  );
  D2Terms[x_] := Module[{e = Expand[x]},
    If[e === 0, {}, If[Head[e] === Plus, List @@ e, {e}]]
  ];
  heavyNames = {"NewScalar1", "T3S2R", "T3S2I"};
  D2ContainsHeavy[x_] := Module[{s = D2Text[x]},
    AnyTrue[heavyNames, StringContainsQ[s, "Field[" <> # <> ","] &]
  ];
  D2HeavyScalarQ[Matchete`Field[name_Symbol, Matchete`Scalar, ___]] :=
    MemberQ[heavyNames, SymbolName[name]];
  D2HeavyScalarQ[_] := False;
  D2HeavyDegree[x_ /; D2HeavyScalarQ[x]] := 1;
  D2HeavyDegree[Power[x_, n_Integer?Positive]] := n D2HeavyDegree[x];
  D2HeavyDegree[x_?AtomQ] := 0;
  D2HeavyDegree[x_] := Total[D2HeavyDegree /@ (List @@ x)];

  If[!FileExistsQ[insertionPath],
    D2Fail[3, "Direct running insertion file missing"]
  ];
  required = <|
    "Tree" -> FileNameJoin[{dataDir, "eft1_after_F_realbasis_tree.wxf"}],
    "FirstLoop" -> FileNameJoin[{dataDir, "eft1_after_F_realbasis_loop.wxf"}],
    "HardProcessed" -> FileNameJoin[{profileDir,
      "profile_full_scalar_one_loop_processed.wxf"}],
    "HardHbar" -> FileNameJoin[{profileDir,
      "profile_full_scalar_one_loop_hard_hbar_sector.wxf"}],
    "HardCandidate" -> FileNameJoin[{profileDir,
      "profile_full_scalar_one_loop_hard_c5_candidate.txt"}],
    "HardResult" -> FileNameJoin[{profileDir,
      "profile_full_scalar_one_loop_result.json"}],
    "MassAudit" -> FileNameJoin[{profileDir,
      "profile_full_scalar_one_loop_audit.json"}]
  |>;
  missing = Select[Keys[required], !FileExistsQ[required[#]] &];
  If[missing =!= {}, D2Fail[4, "Required saved files missing",
    <|"MissingKeys" -> missing|>]];

  Print["[fixed-order] Loading Matchete and the existing extractor; no matching..."];
];

If[$T3D2C5Mode === "operator_structure",
  args = $T3D2C5Args;
  If[Length[args] =!= 1,
    Print["Usage: OUTPUT_DIR"]; Exit[2]
  ];
  outputDir = ExpandFileName[args[[1]]];
  dataDir = FileNameJoin[{outputDir, "data"}];
  profileDir = FileNameJoin[{dataDir, "general_d_m2_scalar_threshold", "profile_tree"}];
  CreateDirectory[profileDir, CreateIntermediateDirectories -> True];
  reportPath = FileNameJoin[{profileDir, "profile_c5_flavour_structure_result.json"}];
  hardTermsPath = FileNameJoin[{profileDir, "profile_c5_flavour_structure_hard_terms.json"}];
  inheritedTermsPath = FileNameJoin[{profileDir, "profile_c5_flavour_structure_inherited_terms.json"}];
  scriptDir = FileNameJoin[{DirectoryName[ExpandFileName[$InputFileName], 3], "Lagrangian"}];

  ClearAll[ D2Fail, D2Terms, D2HasHeavy, D2FieldQ, D2FieldDegree,
    D2FlavourNames, D2Records, D2SourceSummary];

  D2Fail[code_Integer, message_String, extra_: <||>] := (
    Print["[C5 structure] ERROR: ", message];
    Export[reportPath, Join[<|"Status" -> "Failed", "Reason" -> message,
      "ExitCode" -> code, "FixedOrderSMEFTAssembled" -> False|>, extra], "RawJSON"];
    Exit[code]
  );
  D2Terms[x_] := Module[{e = Expand[x]},
    If[e === 0, {}, If[Head[e] === Plus, List @@ e, {e}]]
  ];
  D2HasHeavy[x_] := Module[{s = D2Text[x]},
    AnyTrue[{"NewScalar1", "T3S2R", "T3S2I"},
      StringContainsQ[s, "Field[" <> # <> ","] &]
  ];
  (* Counts Field[..., ...]^n with its true multiplicity, including fields
     inside Bar[..] or NCM[..].  No dependence on string occurrence counts. *)
  D2FieldQ[Matchete`Field[name_Symbol, ___], target_String] :=
    SymbolName[name] === target;
  D2FieldQ[_, _String] := False;
  D2FieldDegree[x_ /; D2FieldQ[x, "H"], "H"] := 1;
  D2FieldDegree[x_ /; D2FieldQ[x, "l"], "l"] := 1;
  D2FieldDegree[Power[x_, n_Integer?Positive], target_String] :=
    n D2FieldDegree[x, target];
  D2FieldDegree[x_?AtomQ, _String] := 0;
  D2FieldDegree[x_, target_String] :=
    Total[D2FieldDegree[#, target] & /@ (List @@ x)];
  (* Flavour-index labels are diagnostic, not a mapping of flavour dummies
     into the external physical labels p,q. *)
  D2FlavourNames[x_] := DeleteDuplicates @ StringCases[D2Text[x],
    RegularExpression["Index\\[([^,\\]\\[]+),\\s*(?:Matchete`)?Flavor\\]"] -> "$1"];
  D2Records[terms_List, source_String] := MapIndexed[Function[{t, pos},
    Module[{s = D2Text[t], nH, nL, hol, hc},
      nH = D2FieldDegree[t, "H"];
      nL = D2FieldDegree[t, "l"];
      hol = StringContainsQ[s, "Proj[-1]"];
      hc = StringContainsQ[s, "Proj[1]"];
      <|
        "Index" -> First[pos], "Source" -> source,
        "HiggsLegs" -> nH, "LeptonDoubletLegs" -> nL,
        "LLHHFieldContent" -> (nH === 2 && nL === 2),
        "HasPL" -> hol, "HasPR" -> hc,
        "Chirality" -> Which[hol && !hc, "PL", hc && !hol, "PR",
          hol && hc, "Mixed", True, "Unknown"],
        "FlavourIndexLabels" -> D2FlavourNames[t],
        "HasHeavyScalar" -> D2HasHeavy[t],
        "HasGammaCC" -> !FreeQ[t, GammaCC],
        "HasHbar" -> !FreeQ[t, hbar],
        "InputForm" -> s
      |>
    ]], terms];
  D2SourceSummary[records_List] := <|
    "TermCount" -> Length[records],
    "PLTermCount" -> Count[Lookup[records, "Chirality", {}], "PL"],
    "PRTermCount" -> Count[Lookup[records, "Chirality", {}], "PR"],
    "MixedOrUnknownChiralityCount" -> Count[Lookup[records, "Chirality", {}],
      "Mixed" | "Unknown"],
    "TwoHiggsTwoLeptonCount" -> Count[Lookup[records, "LLHHFieldContent", {}], True],
    "NonLLHHCount" -> Count[Lookup[records, "LLHHFieldContent", {}], False],
    "AnyHeavyScalarInOperator" -> MemberQ[Lookup[records, "HasHeavyScalar", {}], True],
    "DistinctFlavourIndexLabels" -> DeleteDuplicates @ Flatten[
      Lookup[records, "FlavourIndexLabels", {}]]
  |>;

  paths = <|
    "PriorReport" -> FileNameJoin[{profileDir, "profile_fixed_order_components_result.json"}],
    "HardHbar" -> FileNameJoin[{profileDir, "profile_full_scalar_one_loop_hard_hbar_sector.wxf"}],
    "FirstLoop" -> FileNameJoin[{dataDir, "eft1_after_F_realbasis_loop.wxf"}]
  |>;
  missing = Select[Keys[paths], !FileExistsQ[paths[#]] &];
  If[missing =!= {}, D2Fail[3, "Missing saved inputs", <|"MissingKeys" -> missing|>]];
  prior = Quiet @ Check[Import[paths["PriorReport"], "RawJSON"], $Failed];
  If[!AssociationQ[prior] || Lookup[prior, "Status", ""] =!= "ComponentsAudited" ||
     Lookup[prior, "HardC5LinearInHbar", False] =!= True ||
     Lookup[prior, "InheritedPureSMWeinbergExtractionStatus", ""] =!= "Success",
    D2Fail[4, "Prior fixed-order component audit not certified"]
  ];

  Print["[C5 structure] Loading Matchete and project Weinberg extractor; no matching..."];
];

If[$T3D2C5Mode === "running_symmetry",
  args = $T3D2C5Args;
  If[Length[args] =!= 2,
    Print["Usage: FIRST_THRESHOLD_OUTPUT_DIR DIRECT_RUNNING_INSERTION.wl"];
    Exit[2]
  ];
  outputDir = ExpandFileName[args[[1]]];
  insertionPath = ExpandFileName[args[[2]]];
  profileDir = FileNameJoin[{outputDir, "data", "general_d_m2_scalar_threshold", "profile_tree"}];
  If[!DirectoryQ[profileDir],
    CreateDirectory[profileDir, CreateIntermediateDirectories -> True]
  ];
  root = FileNameJoin[{profileDir, "profile_c5_running_symmetry_audit"}];
  reportPath = root <> "_result.json";
  logPrefix = "[running symmetry] ";
  ClearAll[ D2Fail, D2Terms, D2Export, D2SymbolName];

  D2Terms[x_] := Module[{v = Expand[x]},
    If[v === 0, {}, If[Head[v] === Plus, List @@ v, {v}]]
  ];
  D2Export[suffix_String, expression_] := Module[{path = root <> "_" <> suffix},
    Export[path <> ".wxf", expression, "WXF"];
    Export[path <> ".txt", D2Text[expression], "Text"];
    path
  ];
  D2Fail[code_Integer, reason_String] := (
    Print[logPrefix, "ERROR: ", reason];
    Export[reportPath, <|
      "Status" -> "Failed", "Reason" -> reason, "ExitCode" -> code,
      "NoNewMatchPerformed" -> True,
      "DirectRunningSourceUnmodified" -> True
    |>, "RawJSON"];
    Exit[code]
  );

  If[!FileExistsQ[insertionPath], D2Fail[3, "Direct-running insertion file missing"]];
  Print[logPrefix, "Loading Matchete and direct-running definition; no Match..."];
];

If[$T3D2C5Mode === "candidate_assembly",
  args = $T3D2C5Args;
  If[Length[args] =!= 2, Print["Usage: OUTPUT_DIR RUNNING_INSERTION.wl"]; Exit[2]];
  outputDir = ExpandFileName[args[[1]]];
  insertionPath = ExpandFileName[args[[2]]];
  dataDir = FileNameJoin[{outputDir, "data"}];
  profileDir = FileNameJoin[{dataDir, "general_d_m2_scalar_threshold", "profile_tree"}];
  If[!DirectoryQ[profileDir],
    CreateDirectory[profileDir, CreateIntermediateDirectories -> True]
  ];
  reportPath = FileNameJoin[{profileDir, "profile_c5_flavour_candidate_result.json"}];
  pairAuditPath = FileNameJoin[{profileDir, "profile_c5_flavour_candidate_lepton_pairs.json"}];
  logPrefix = "[C5 flavour candidate] ";
  scriptDir = FileNameJoin[{DirectoryName[ExpandFileName[$InputFileName], 3], "Lagrangian"}];

  ClearAll[ D2Fail, D2Terms, D2HasHeavy, D2FlavourNames,
    D2LeptonFlavourNames, D2MapFlavour, D2ValidCoefficientQ,
    D2ExportExpression, D2JSONSafe];

  (* RawJSON cannot encode arbitrary Wolfram symbols (such as List at Part 0).
     Failure diagnostics are converted recursively to JSON-compatible types. *)
  D2JSONSafe[x_Association] := Association @ KeyValueMap[
    ToString[#1] -> D2JSONSafe[#2] &, x];
  D2JSONSafe[x_List] := D2JSONSafe /@ x;
  D2JSONSafe[x_String] := x;
  D2JSONSafe[x_Integer] := x;
  D2JSONSafe[True] := True;
  D2JSONSafe[False] := False;
  D2JSONSafe[Null] := Null;
  D2JSONSafe[x_Real] := N[x, MachinePrecision];
  D2JSONSafe[x_] := D2Text[x];
  D2Fail[code_Integer, reason_String, details_: <||>] := Module[{failure},
    Print[logPrefix, "ERROR: ", reason];
    failure = Join[<|"Status" -> "Failed", "Reason" -> reason,
      "ExitCode" -> code, "NoNewMatchPerformed" -> True,
      "FixedOrderSMEFTCertified" -> False|>, details];
    Export[reportPath, D2JSONSafe[failure], "RawJSON"];
    Exit[code]
  ];
  D2Terms[x_] := Module[{v = Expand[x]},
    If[v === 0, {}, If[Head[v] === Plus, List @@ v, {v}]]
  ];
  D2HasHeavy[x_] := Module[{s = D2Text[x]},
    AnyTrue[{"NewScalar1", "T3S2R", "T3S2I"},
      StringContainsQ[s, "Field[" <> # <> ","] &]
  ];
  (* All flavour labels, including those occurring inside Coupling objects.
     Every retained operator must refer to the same two internal labels. *)
  D2FlavourNames[x_] := DeleteDuplicates @ Cases[x,
    Matchete`Index[i_Symbol, t_Symbol] /; SymbolName[t] === "Flavor" :>
      SymbolName[i], Infinity];
  (* Only the flavour indices actually on lepton doublet fields.  The order
     is recorded separately, since it may matter to the operator convention. *)
  D2LeptonFlavourNames[x_] := Flatten @ Cases[x,
    Matchete`Field[f_Symbol, t_Symbol, ind_, deriv_] /;
      SymbolName[f] === "l" && SymbolName[t] === "Fermion" :>
      Cases[ind, Matchete`Index[i_Symbol, flav_Symbol] /;
        SymbolName[flav] === "Flavor" :> SymbolName[i], Infinity],
    Infinity];
  (* Map only Index[...,Flavor], not gauge or Lorentz dummy indices. *)
  D2MapFlavour[x_, a_Symbol, b_Symbol] := x /. {
    Matchete`Index[i_Symbol, fl_Symbol] /;
        SymbolName[fl] === "Flavor" && SymbolName[i] === "d$$1" :>
      Matchete`Index[a, fl],
    Matchete`Index[i_Symbol, fl_Symbol] /;
        SymbolName[fl] === "Flavor" && SymbolName[i] === "d$$2" :>
      Matchete`Index[b, fl]
  };
  D2ValidCoefficientQ[x_] := x =!= $Failed && x =!= $Aborted &&
    !MissingQ[x] && x =!= 0 && !D2HasHeavy[x];
  D2ExportExpression[name_String, expr_] := Module[{root},
    root = FileNameJoin[{profileDir, "profile_c5_flavour_candidate_" <> name}];
    Export[root <> ".wxf", expr, "WXF"];
    Export[root <> ".txt", D2Text[expr], "Text"];
    root
  ];

  required = <|
    "PreviousStructureAudit" -> FileNameJoin[{profileDir,
      "profile_c5_flavour_structure_result.json"}],
    "ComponentAudit" -> FileNameJoin[{profileDir,
      "profile_fixed_order_components_result.json"}],
    "HardHbar" -> FileNameJoin[{profileDir,
      "profile_full_scalar_one_loop_hard_hbar_sector.wxf"}],
    "FirstLoop" -> FileNameJoin[{dataDir,
      "eft1_after_F_realbasis_loop.wxf"}],
    "RunningInsertion" -> insertionPath
  |>;
  missing = Select[Keys[required], !FileExistsQ[required[#]] &];
  If[missing =!= {}, D2Fail[3, "Missing saved inputs",
    <|"MissingKeys" -> missing|>]];
  structure = Quiet @ Check[Import[required["PreviousStructureAudit"], "RawJSON"], $Failed];
  components = Quiet @ Check[Import[required["ComponentAudit"], "RawJSON"], $Failed];
  If[!AssociationQ[structure] || !AssociationQ[components] ||
    Lookup[structure, "Status", ""] =!= "WeinbergStructureAudited" ||
    Lookup[components, "Status", ""] =!= "ComponentsAudited" ||
    Lookup[structure, "AllCandidateTermsHaveTwoLeptonsTwoHiggs", False] =!= True ||
    Lookup[structure, "AllCandidateTermsHaveUnambiguousChirality", False] =!= True ||
    Lookup[structure, "HardC5IsLinearInHbar", False] =!= True ||
    Lookup[structure, "InheritedC5IsLinearInHbar", False] =!= True,
    D2Fail[4, "Prerequisite coefficient/operator audits not passed"]
  ];

  Print[logPrefix, "Loading Matchete/extractor and saved WXF; NO Match..."];
];

If[$T3D2C5Mode === "warsaw_reference",
  args = $T3D2C5Args;
  If[Length[args] =!= 1,
    Print["Usage: FIRST_THRESHOLD_OUTPUT_DIR"];
    Exit[2]
  ];
  outputDir = ExpandFileName[args[[1]]];
  profileDir = FileNameJoin[{outputDir, "data", "general_d_m2_scalar_threshold", "profile_tree"}];
  If[!DirectoryQ[profileDir],
    Print["[C5 normalization] Missing profile directory: ", profileDir];
    Exit[3]
  ];
  reportPath = FileNameJoin[{profileDir, "profile_c5_normalization_reference_result.json"}];
  refTermsPath = FileNameJoin[{profileDir, "profile_c5_normalization_warsaw_reference_terms.txt"}];
  refCoeffPath = FileNameJoin[{profileDir, "profile_c5_normalization_warsaw_reference_coefficient.txt"}];
  scriptDir = FileNameJoin[{DirectoryName[ExpandFileName[$InputFileName], 3], "Lagrangian"}];

  ClearAll[D2TextNorm, D2SafeNorm, D2FailNorm, D2TermsNorm, D2DegreeNorm,
    D2FieldQNorm, D2EpsilonNorm, D2HiggsNorm, D2UnitWilsonNorm];
  D2TextNorm[x_] := ToString[x, InputForm];
  D2SafeNorm[x_Association] := Association @ KeyValueMap[
    ToString[#1] -> D2SafeNorm[#2] &, x];
  D2SafeNorm[x_List] := D2SafeNorm /@ x;
  D2SafeNorm[x_String] := x;
  D2SafeNorm[x_Integer] := x;
  D2SafeNorm[True] := True;
  D2SafeNorm[False] := False;
  D2SafeNorm[Null] := Null;
  D2SafeNorm[x_Real] := N[x, MachinePrecision];
  D2SafeNorm[x_] := D2TextNorm[x];
  D2FailNorm[code_Integer, reason_String, extra_: <||>] := Module[{record},
    Print["[C5 normalization] ERROR: ", reason];
    record = Join[<|"Status" -> "Failed", "Reason" -> reason,
       "ExitCode" -> code, "NoNewMatching" -> True,
       "C5NormalizationIndependentlyCertified" -> False|>, extra];
    Export[reportPath, D2SafeNorm[record], "RawJSON"];
    Exit[code]
  ];
  D2TermsNorm[x_] := Module[{expanded = Expand[x]},
    If[expanded === 0, {},
      If[Head[expanded] === Plus, List @@ expanded, {expanded}]]
  ];
  D2FieldQNorm[Matchete`Field[name_Symbol, ___], target_String] :=
    SymbolName[name] === target;
  D2FieldQNorm[_, _String] := False;
  D2DegreeNorm[x_ /; D2FieldQNorm[x, "H"], "H"] := 1;
  D2DegreeNorm[x_ /; D2FieldQNorm[x, "l"], "l"] := 1;
  D2DegreeNorm[Power[x_, n_Integer?Positive], target_String] :=
    n D2DegreeNorm[x, target];
  D2DegreeNorm[x_?AtomQ, _String] := 0;
  D2DegreeNorm[x_, target_String] := Total[
    D2DegreeNorm[#, target] & /@ (List @@ x)];
  D2UnitWilsonNorm[x_] := x /. {
    HoldPattern[Matchete`Bar[Matchete`Coupling[___]]] :> 1,
    HoldPattern[Matchete`Coupling[___]] :> 1
  };

  priorPath = FileNameJoin[{profileDir, "profile_c5_flavour_candidate_result.json"}];
  candidatePath = FileNameJoin[{profileDir, "profile_c5_flavour_candidate_total_provisional.wxf"}];
  If[!FileExistsQ[priorPath] || !FileExistsQ[candidatePath],
    D2FailNorm[4, "Provisional flavour candidate or its audit is missing"]
  ];
  prior = Quiet @ Check[Import[priorPath, "RawJSON"], $Failed];
  If[!AssociationQ[prior] ||
     Lookup[prior, "Status", ""] =!= "C5FlavourCandidateExported" ||
     Lookup[prior, "RunningSymmetricModuloSummationDummies", False] =!= True ||
     Lookup[prior, "TotalCandidateLinearInHbar", False] =!= True ||
     Lookup[prior, "FixedOrderC5CandidateAssembled", False] =!= True,
    D2FailNorm[5, "Required flavour and fixed-order audits are not passed"]
  ];

  Print["[C5 normalization] Loading official Warsaw reference; no matching invoked..."];
];

If[$T3D2C5Mode === "benchmark",
  args = $T3D2C5Args;
  If[Length[args] =!= 2,
    Print["Usage: FIRST_THRESHOLD_OUTPUT_DIR BENCHMARK_JSON"];
    Exit[2]
  ];
  outputDir = ExpandFileName[args[[1]]];
  configPath = ExpandFileName[args[[2]]];
  profileDir = FileNameJoin[{outputDir, "data", "general_d_m2_scalar_threshold", "profile_tree"}];
  candidatePath = FileNameJoin[{profileDir, "profile_c5_flavour_candidate_total_provisional.wxf"}];
  flavourReportPath = FileNameJoin[{profileDir, "profile_c5_flavour_candidate_result.json"}];
  normReportPath = FileNameJoin[{profileDir, "profile_c5_normalization_reference_result.json"}];
  reportPath = FileNameJoin[{profileDir, "profile_c5_rough_benchmark_result.json"}];
  inventoryPath = FileNameJoin[{profileDir, "profile_c5_rough_benchmark_couplings.json"}];
  c5RealPath = FileNameJoin[{profileDir, "profile_c5_rough_benchmark_C5_real_GeVinv.csv"}];
  c5ImagPath = FileNameJoin[{profileDir, "profile_c5_rough_benchmark_C5_imag_GeVinv.csv"}];
  mnuRealPath = FileNameJoin[{profileDir, "profile_c5_rough_benchmark_mnu_real_eV.csv"}];
  mnuImagPath = FileNameJoin[{profileDir, "profile_c5_rough_benchmark_mnu_imag_eV.csv"}];
  poleRealPath = FileNameJoin[{profileDir, "profile_c5_rough_benchmark_C5_pole_residue_real.csv"}];
  poleImagPath = FileNameJoin[{profileDir, "profile_c5_rough_benchmark_C5_pole_residue_imag.csv"}];

  ClearAll[ D2SafeJSON, D2Fail, D2Name, D2Label, D2NumericalCoupling,
    D2Yukawa, D2Evaluate, D2ExpandFiniteSums, D2EvaluateEntry,
    D2MuBar2Q, D2DimRegQ, D2SplitPole, D2ResidualNames, D2FiniteNumberQ];

  D2Name[s_Symbol] := SymbolName[Unevaluated[s]];
  D2Name[x_] := D2Text[x];
  D2SafeJSON[x_Association] := Association @ KeyValueMap[ToString[#1] -> D2SafeJSON[#2] &, x];
  D2SafeJSON[x_List] := D2SafeJSON /@ x;
  D2SafeJSON[x_String] := x;
  D2SafeJSON[x_Integer] := x;
  D2SafeJSON[True] := True;
  D2SafeJSON[False] := False;
  D2SafeJSON[Null] := Null;
  (* Matchete/Wolfram can print zero as 0.e-7, which RawJSON rejects. *)
  D2SafeJSON[x_Real] := Module[{v = N[x, MachinePrecision]},
    If[TrueQ[v == 0], 0, v]
  ];
  D2SafeJSON[x_] := D2Text[x];
  D2Fail[code_Integer, reason_String, info_: <||>] := Module[{rec},
    Print["[C5 benchmark] ERROR: ", reason];
    rec = Join[<|"Status" -> "Failed", "Reason" -> reason,
      "ExitCode" -> code, "NumericalBenchmarkCertifiedPhysical" -> False,
      "NoNewMatchPerformed" -> True|>, info];
    Export[reportPath, D2SafeJSON[rec], "RawJSON"];
    Exit[code]
  ];

  If[!AllTrue[{candidatePath, flavourReportPath, normReportPath, configPath}, FileExistsQ],
    Print["[C5 benchmark] Missing files: ",
      Select[{candidatePath, flavourReportPath, normReportPath, configPath}, !FileExistsQ[#] &]];
    D2Fail[3, "Required candidate, audits or configuration missing"]
  ];
  flavour = Quiet @ Check[Import[flavourReportPath, "RawJSON"], $Failed];
  norm = Quiet @ Check[Import[normReportPath, "RawJSON"], $Failed];
  config = Quiet @ Check[Import[configPath, "RawJSON"], $Failed];
  If[!AssociationQ[flavour] || !AssociationQ[norm] || !AssociationQ[config],
    D2Fail[4, "Could not read JSON prerequisites"]
  ];
  If[Lookup[flavour, "Status", ""] =!= "C5FlavourCandidateExported" ||
     !TrueQ[Lookup[flavour, "RunningSymmetricModuloSummationDummies", False]] ||
     !TrueQ[Lookup[flavour, "FixedOrderC5CandidateAssembled", False]] ||
     Lookup[norm, "Status", ""] =!= "WarsawNormalizationReferenceAudited" ||
     !TrueQ[Lookup[norm, "ProjectExtractorRecognizesWarsawWeinbergOperator", False]] ||
     !TrueQ[Lookup[norm, "ProjectExtractorLinearOnWarsawReference", False]] ||
     !TrueQ[Lookup[norm, "WarsawOperatorNeutrinoVEVComponentIsPlusVSquaredOverTwo", False]] ||
     ToString[Lookup[norm, "WarsawOrderedCoefficientWithReferenceCouplingsSetToOne", ""]] =!= "1",
    D2Fail[5, "Flavour or normalization-reference prerequisite not passed"]
  ];

  massNames = {"MF", "MS1", "MS2", "T3S2RMass", "T3S2IMass", "MuScalar"};
  mf = Lookup[config, "MF_GeV", Missing["MF"]];
  ms1 = Lookup[config, "MS1_GeV", Missing["MS1"]];
  ms2 = Lookup[config, "MS2_GeV", Missing["MS2"]];
  kappa = Lookup[config, "AbsKappaS_GeV2", Missing["Kappa"]];
  mu = Lookup[config, "MuScalar_GeV", Missing["Mu"]];
  vev = Lookup[config, "Vev_GeV", Missing["Vev"]];
  nf = Lookup[config, "NF", Missing["NF"]];
  yukawas = Lookup[config, "Yukawas", <||>];
  scalarCouplings = Lookup[config, "ScalarCouplings", <||>];
  dimless = Lookup[config, "DimensionlessParameters", <||>];
  otherLambda = Lookup[config, "OtherLambdaDefault", Missing["Lambda"]];
  poleHandling = Lookup[config, "PoleHandling", "Reject"];
  If[!MemberQ[{"Reject", "FinitePartDiagnostic"}, poleHandling],
    D2Fail[6, "PoleHandling must be Reject or FinitePartDiagnostic"]
  ];
  If[!And @@ (NumericQ /@ {mf, ms1, ms2, kappa, mu, vev, otherLambda}) ||
     !IntegerQ[nf] || nf < 1 || nf > 6 ||
     Min[N[{mf, ms1, ms2, mu, vev}]] <= 0 || kappa < 0 ||
     ms2^2 <= 2 kappa ||
     !AssociationQ[yukawas] || !AssociationQ[scalarCouplings] ||
     !AssociationQ[dimless],
    D2Fail[6, "Invalid toy parameters or nonpositive scalar mass squared"]
  ];
  If[!AllTrue[{"y1", "y2", "y2Conj"},
    Function[n, KeyExistsQ[yukawas, n] && MatrixQ[yukawas[n], NumericQ] &&
      Dimensions[yukawas[n]] === {3, nf}]],
    D2Fail[7, "Each independent Yukawa must be a numeric 3 x NF matrix"]
  ];
  mr = Sqrt[ms2^2 - 2 kappa];
  mi = Sqrt[ms2^2 + 2 kappa];
  Print["[C5 benchmark] Masses GeV: MF=", mf, ", MS1=", ms1,
    ", mR=", N[mr], ", mI=", N[mi], "; NF=", nf];

  Print["[C5 benchmark] Loading candidate WXF; NO Match called..."];
];

If[$T3D2C5Mode === "exact_pole",
  args = $T3D2C5Args;
  If[Length[args] =!= 2,
    Print["Usage: FIRST_THRESHOLD_OUTPUT_DIR NF (currently 1)"]; Exit[2]
  ];
  outputDir = ExpandFileName[args[[1]]];
  nf = Quiet @ Check[ToExpression[args[[2]], InputForm], $Failed];
  If[nf =!= 1,
    Print["[C5 pole] Only the independently validated NF=1 contraction is supported."];
    Exit[3]
  ];
  profileDir = FileNameJoin[{outputDir, "data", "general_d_m2_scalar_threshold", "profile_tree"}];
  root = FileNameJoin[{profileDir, "profile_c5_pole_cancellation"}];
  reportPath = root <> "_result.json";
  residuePath = root <> "_residue_exact.wxf";
  residueTextPath = root <> "_residue_exact.txt";
  candidatePath = FileNameJoin[{profileDir, "profile_c5_flavour_candidate_total_provisional.wxf"}];
  benchmarkReportPath = FileNameJoin[{profileDir, "profile_c5_rough_benchmark_result.json"}];
  flavourReportPath = FileNameJoin[{profileDir, "profile_c5_flavour_candidate_result.json"}];

  ClearAll[ D2Name, D2JSONSafe, D2Fail, D2DimRegQ,
    D2PoleResidue, D2ExpandFiniteSums, D2ReduceNF1, D2TermCount];

  D2Name[s_Symbol] := SymbolName[Unevaluated[s]];
  D2Name[x_] := D2Text[x];
  D2JSONSafe[x_Association] := Association @ KeyValueMap[ToString[#1] -> D2JSONSafe[#2] &, x];
  D2JSONSafe[x_List] := D2JSONSafe /@ x;
  D2JSONSafe[x_String] := x;
  D2JSONSafe[x_Integer] := x;
  D2JSONSafe[True] := True;
  D2JSONSafe[False] := False;
  D2JSONSafe[x_Real] := Module[{v = N[x, MachinePrecision]}, If[TrueQ[v == 0], 0, v]];
  D2JSONSafe[x_] := D2Text[x];
  D2Fail[code_Integer, msg_String, details_: <||>] := (
    Print["[C5 pole] ERROR: ", msg];
    Export[reportPath, D2JSONSafe[Join[<|
      "Status" -> "Failed", "Reason" -> msg, "ExitCode" -> code,
      "NoNewMatchPerformed" -> True,
      "RenormalizationCertified" -> False|>, details]], "RawJSON"];
    Exit[code]
  );
  D2TermCount[x_] := Module[{v = Expand[x]},
    If[v === 0, 0, If[Head[v] === Plus, Length[List @@ v], 1]]
  ];
  D2DimRegQ[s_Symbol] := MemberQ[
    {FromCharacterCode[1013], FromCharacterCode[949]}, D2Name[s]
  ];
  D2DimRegQ[_] := False;
  D2PoleResidue[expression_] := Module[
    {poles, unsupported, tagged, remaining, residue, higher},
    poles = Cases[expression,
      (HoldPattern[Power[s_Symbol, -1]] /; D2DimRegQ[s]) :> D2Name[s], Infinity];
    unsupported = Cases[expression,
      (HoldPattern[Power[s_Symbol, power_Integer]] /;
        D2DimRegQ[s] && power =!= -1) :> D2Text[Power[s, power]], Infinity];
    If[unsupported =!= {}, Return[<|
      "Status" -> "UnsupportedRegulatorPowers", "Preview" -> Take[unsupported, UpTo[3]]|>]];
    tagged = expression /. (
      HoldPattern[Power[s_Symbol, -1]] /; D2DimRegQ[s]) :> D2PoleMarker;
    remaining = DeleteDuplicates @ Cases[tagged,
      (s_Symbol /; D2DimRegQ[s]) :> D2Name[s], Infinity];
    If[remaining =!= {}, Return[<|
      "Status" -> "UnresolvedDimensionalRegulator", "Preview" -> remaining|>]];
    residue = Coefficient[Expand[tagged], D2PoleMarker, 1];
    higher = !FreeQ[residue, D2PoleMarker] ||
      Coefficient[Expand[tagged], D2PoleMarker, 2] =!= 0;
    If[higher, Return[<|"Status" -> "HigherOrderPole"|>]];
    <|"Status" -> "Separated", "PoleOccurrences" -> Length[poles],
      "Residue" -> residue|>
  ];
  D2ExpandFiniteSums[expression_] := FixedPoint[
    Function[x, x /. HoldPattern[
      Sum[body_, {r_Symbol, lo_Integer, hi_Integer}]] :>
        If[hi < lo, 0, Total[Table[body /. r -> k, {k, lo, hi}]]]],
    expression, 12
  ];
  D2ReduceNF1[expression_] := Module[{x},
    x = expression /. (s_Symbol /; D2Name[s] === "NF") :> 1;
    x = D2ExpandFiniteSums[x];
    x /. (HoldPattern[Matchete`Index[label_, rep_]] /;
        D2Name[rep] === "NFlavor") :> Matchete`Index[1, rep]
  ];

  If[!FileExistsQ[candidatePath] || !FileExistsQ[flavourReportPath],
    D2Fail[4, "Saved provisional C5 or flavour audit missing"]
  ];
  flavour = Quiet @ Check[Import[flavourReportPath, "RawJSON"], $Failed];
  If[!AssociationQ[flavour] ||
    Lookup[flavour, "Status", ""] =!= "C5FlavourCandidateExported" ||
    !TrueQ[Lookup[flavour, "RunningSymmetricModuloSummationDummies", False]] ||
    !TrueQ[Lookup[flavour, "TotalCandidateLinearInHbar", False]],
    D2Fail[5, "Saved flavour audit is not certified for this provisional candidate"]
  ];
  Print["[C5 pole] Loading Matchete and candidate WXF; no Match..."];
];

(* Load before parsing the native calculation sections. *)
$T3D2C5Loaded = CheckAbort[UsingFrontEnd[Needs["Matchete`"]; True], $Aborted];
If[$T3D2C5Loaded =!= True,
  Switch[$T3D2C5Mode,
    "components", D2Fail[5, "Matchete did not load"],
    "operator_structure", D2Fail[5, "Could not load Matchete"],
    "running_symmetry", D2Fail[4, "Matchete failed to load"],
    "candidate_assembly", D2Fail[5, "Matchete did not load"],
    "warsaw_reference", D2FailNorm[6, "Matchete could not be loaded"],
    "benchmark", D2Fail[8, "Matchete could not load"],
    "exact_pole", D2Fail[6, "Matchete did not load"]
  ]; Exit[3]
];
If[MemberQ[{"components","operator_structure","candidate_assembly"}, $T3D2C5Mode],
  Get[FileNameJoin[{scriptDir, "..", "Reports", "PhysicsNotation.wl"}]]];
If[MemberQ[{"components","operator_structure","candidate_assembly","warsaw_reference"}, $T3D2C5Mode],
  Get[FileNameJoin[{scriptDir, "matching", "RunMatching.wl"}]]];

If[$T3D2C5Mode === "components",
  massAudit = Quiet @ Check[Import[required["MassAudit"], "RawJSON"], $Failed];
  hardResult = Quiet @ Check[Import[required["HardResult"], "RawJSON"], $Failed];
  If[!AssociationQ[massAudit] || !AssociationQ[hardResult] ||
     Lookup[massAudit, "Status", ""] =!= "Passed" ||
     Lookup[massAudit, "MassPowerCountingPromotionOnly", False] =!= True ||
     Lookup[massAudit, "CheckLagrangianPassed", False] =!= True ||
     Lookup[hardResult, "Status", ""] =!= "FullEFT1OneLoopPostprocessed" ||
     Lookup[hardResult, "WeinbergExtractionStatus", ""] =!= "Success" ||
     Lookup[hardResult, "WeinbergCandidateFileWritten", False] =!= True,
    D2Fail[6, "Saved v3 raw match/mass/extraction certification missing"]
  ];

  paths = Lookup[required, {"Tree", "FirstLoop", "HardProcessed", "HardHbar"}];
  imported = Table[
    Quiet @ Check[Import[paths[[i]], "WXF"], $Failed], {i, Length[paths]}];
  If[MemberQ[imported, $Failed], D2Fail[7, "Saved WXF import failed"]];
  {tree, firstLoop, hardProcessed, hardHbarSaved} = imported;

  (* Check the same multiplicity counting that was independently tested on
     the 79-term saved EFT1 tree. *)
  selfField = Matchete`Field[T3S2I, Matchete`Scalar, {}, {}];
  selfTest = D2HeavyDegree /@ {
    selfField, selfField^2, selfField^4, Matchete`Bar[selfField]^2};
  If[selfTest =!= {1, 2, 4, 2},
    D2Fail[8, "Heavy-degree self-test failed", <|"SelfTest" -> selfTest|>]
  ];
  treeTerms = D2Terms[tree];
  treeDegrees = D2HeavyDegree /@ treeTerms;
  noLinearTree = Count[treeDegrees, 1] === 0;
  If[!noLinearTree || Length[treeTerms] =!= 79,
    D2Fail[9, "Saved EFT1 tree changed or has linear heavy sources",
      <|"TreeTermCount" -> Length[treeTerms],
        "HeavyDegreeDistribution" -> (List @@@ SortBy[Tally[treeDegrees], First])|>]
  ];

  (* Verify the previously saved hard hbar piece against the complete
     processed one-loop expression. Never simply assume the file is current. *)
  hardExtracted = Expand[hbar Coefficient[Expand[hardProcessed], hbar, 1]];
  hardHbarEqual = TrueQ[Expand[hardHbarSaved - hardExtracted] === 0];
  hardHigherOrder = !TrueQ[Coefficient[Expand[hardProcessed], hbar, 2] === 0];
  noHeavyInProcessed = !D2ContainsHeavy[hardProcessed];
  If[!hardHbarEqual || hardHigherOrder || !noHeavyInProcessed ||
     hardHbarSaved === 0,
    D2Fail[10, "Saved hard hbar provenance or heavy-field audit failed",
      <|"HardSavedMatchesProcessedHbar" -> hardHbarEqual,
        "HardHasExplicitHbarSquared" -> hardHigherOrder,
        "HardProcessedContainsHeavy" -> !noHeavyInProcessed|>]
  ];

  Print["[fixed-order] Re-extracting candidate hard C5..."];
  hardExt = CheckAbort[ExtractWeinbergCoefficient[hardHbarSaved], $Aborted];
  If[!AssociationQ[hardExt] ||
     Lookup[hardExt, "Status", ""] =!= "Success",
    D2Fail[11, "Existing project extractor failed on saved hard hbar sector"]
  ];
  hardC5 = hardExt["Coefficient"];
  hardC5Linear = TrueQ[
    Expand[hardC5 - hbar Coefficient[Expand[hardC5], hbar, 1]] === 0
  ];
  hardC5Text = D2Text[hardC5];
  oldC5Text = StringTrim[Import[required["HardCandidate"], "Text"]];
  matchingCandidateText = (StringTrim[hardC5Text] === oldC5Text);
  If[!hardC5Linear || !matchingCandidateText,
    D2Fail[12, "Hard candidate has changed or has non-linear hbar structure",
      <|"HardC5LinearInHbar" -> hardC5Linear,
        "HardCandidateMatchesSavedText" -> matchingCandidateText|>]
  ];

  (* At O(hbar), S^(0)=0 and the inherited first-threshold correction
     contributes through its S=0 projection. This is NOT a separately
     EOM-reduced SMEFT and is NOT to be one-loop matched again. *)
  loopTerms = D2Terms[firstLoop];
  inheritedPureSMTerms = Select[loopTerms, !D2ContainsHeavy[#] &];
  inheritedWithHeavyTerms = Select[loopTerms, D2ContainsHeavy];
  inheritedPureSM = Expand[Total[inheritedPureSMTerms]];
  inheritedNonHbar = Coefficient[inheritedPureSM, hbar, 0];
  inheritedHbarSquared = Coefficient[inheritedPureSM, hbar, 2];
  inheritedHbar = Expand[hbar Coefficient[inheritedPureSM, hbar, 1]];
  Export[FileNameJoin[{profileDir,
    "profile_fixed_order_components_inherited_pure_sm.wxf"}],
    inheritedPureSM, "WXF"];

  Print["[fixed-order] Inspecting inherited pure-SM Weinberg sector..."];
  inheritedExt = CheckAbort[ExtractWeinbergCoefficient[inheritedHbar], $Aborted];
  inheritedStatus = If[AssociationQ[inheritedExt],
    Lookup[inheritedExt, "Status", "Unknown"], D2Text[inheritedExt]];
  inheritedCount = If[AssociationQ[inheritedExt],
    Lookup[inheritedExt, "TermCount", 0], 0];
  inheritedC5 = If[inheritedStatus === "Success",
    Lookup[inheritedExt, "Coefficient", Missing["CoefficientMissing"]],
    If[inheritedStatus === "NotFound", 0, Missing["NotCertified"]]];
  If[inheritedStatus === "Success" && !MissingQ[inheritedC5],
    Export[FileNameJoin[{profileDir,
      "profile_fixed_order_components_inherited_c5_candidate.txt"}],
      D2Text[inheritedC5], "Text"]
  ];

  (* Direct one-loop running source has no native hbar. Keep it separate,
     and do not combine it with a hard coefficient whose flavour labels
     and symmetric LLHH normalization have not been verified. *)
  Print["[fixed-order] Checking separate direct running insertion..."];
  Get[insertionPath];
  If[DownValues[EFT1D2WilsonRunningWeinbergCoefficient] === {} ||
     !ValueQ[EFT1D2WilsonRunningHeavyInsertion] ||
     EFT1D2WilsonRunningHeavyInsertion =!= 0,
    D2Fail[13, "Direct running insertion has incompatible contract"]
  ];
  p = Index[T3D2ExternalFlavorP, Flavor];
  q = Index[T3D2ExternalFlavorQ, Flavor];
  directC5 = EFT1D2WilsonRunningWeinbergCoefficient[p, q];
  directContainsLog = !FreeQ[directC5, Log];
  directHasHbar = !FreeQ[directC5, hbar];
  If[!directContainsLog || directHasHbar,
    D2Fail[14, "Direct running has unexpected Log/hbar bookkeeping",
      <|"RunningHasLog" -> directContainsLog,
        "RunningHasExplicitHbar" -> directHasHbar|>]
  ];
  Export[FileNameJoin[{profileDir,
    "profile_fixed_order_components_running_c5_no_hbar.txt"}],
    D2Text[directC5], "Text"];

  inheritedClean = TrueQ[inheritedNonHbar === 0] &&
    TrueQ[inheritedHbarSquared === 0] &&
    MemberQ[{"Success", "NotFound"}, inheritedStatus] &&
    !MissingQ[inheritedC5];
  result = <|
    "Status" -> If[inheritedClean, "ComponentsAudited", "InheritedSectorReviewRequired"],
    "DiagnosticOnly" -> True,
    "NoNewMatchPerformed" -> True,
    "TreeTermCount" -> Length[treeTerms],
    "TreeHeavyDegreeDistribution" -> (List @@@ SortBy[Tally[treeDegrees], First]),
    "TreeHasLinearHeavySource" -> !noLinearTree,
    "HardProcessedByteCount" -> ByteCount[hardProcessed],
    "SavedHardSectorMatchesProcessedO1" -> hardHbarEqual,
    "SavedHardSectorContainsHeavy" -> D2ContainsHeavy[hardHbarSaved],
    "HardC5LinearInHbar" -> hardC5Linear,
    "HardCandidateMatchesSavedText" -> matchingCandidateText,
    "HardWeinbergExtractionStatus" -> Lookup[hardExt, "Status", "Unknown"],
    "HardWeinbergTermCount" -> Lookup[hardExt, "TermCount", 0],
    "HardWeinbergHolomorphicTermCount" -> Lookup[hardExt, "HolomorphicTermCount", 0],
    "HardWeinbergConjugateTermCount" -> Lookup[hardExt, "ConjugateTermCount", 0],
    "HardC5HasY2" -> StringContainsQ[hardC5Text, "y2,"],
    "HardC5HasY2Conj" -> StringContainsQ[hardC5Text, "y2Conj,"],
    "FirstThresholdLoopTermCount" -> Length[loopTerms],
    "InheritedPureSMTermCount" -> Length[inheritedPureSMTerms],
    "InheritedHeavyTermCount" -> Length[inheritedWithHeavyTerms],
    "InheritedPureSMHasZeroHbarPart" -> TrueQ[inheritedNonHbar === 0],
    "InheritedPureSMHasHbarSquared" -> !TrueQ[inheritedHbarSquared === 0],
    "InheritedPureSMWeinbergExtractionStatus" -> inheritedStatus,
    "InheritedPureSMWeinbergTermCount" -> inheritedCount,
    "InheritedPureSMC5CandidateWritten" ->
      (inheritedStatus === "Success" && !MissingQ[inheritedC5]),
    "DirectRunningHasLog" -> directContainsLog,
    "DirectRunningHasExplicitHbar" -> directHasHbar,
    "FlavourAssemblyCertified" -> False,
    "HardC5NormalizationCertified" -> False,
    "InheritedPureSMCanonicallyReducedAtSecondThreshold" -> False,
    "PhysicalScalarMassRelationsImposed" -> False,
    "FixedOrderSMEFTAssembled" -> False,
    "FullGeneralScalarThresholdCertified" -> False,
    "ComponentConvention" ->
      "Hard and inherited already contain native hbar; running has no hbar: at O(hbar) C5=hard+inherited+hbar*running, after flavour/normalization checks"
  |>;
  D2Save[result];
  Print["[fixed-order] ", result["Status"],
    "; hard Weinberg terms: ", result["HardWeinbergTermCount"],
    "; inherited pure-SM: ", Length[inheritedPureSMTerms],
    "; inherited Weinberg: ", inheritedStatus,
    "; no new Match[] called."];
  Exit[If[inheritedClean, 0, 20]];
];

If[$T3D2C5Mode === "operator_structure",
  hard = Quiet @ Check[Import[paths["HardHbar"], "WXF"], $Failed];
  firstLoop = Quiet @ Check[Import[paths["FirstLoop"], "WXF"], $Failed];
  If[MemberQ[{hard, firstLoop}, $Failed], D2Fail[6, "Could not import saved WXF"]];

  (* Probe the degree counter to avoid the previously diagnosed Field^n bug. *)
  hSample = Matchete`Field[H, Matchete`Scalar, {}, {}];
  lSample = Matchete`Field[l, Matchete`Fermion, {}, {}];
  selfTest = {D2FieldDegree[hSample, "H"], D2FieldDegree[hSample^2, "H"],
    D2FieldDegree[Matchete`Bar[hSample]^2, "H"],
    D2FieldDegree[lSample^2, "l"]};
  If[selfTest =!= {1, 2, 2, 2},
    D2Fail[7, "Field-degree self-test failed", <|"SelfTest" -> selfTest|>]
  ];

  (* No scalar threshold matching is applied to the inherited O(hbar) action.
     Zero linear sources in L0 imply that its O(hbar) contribution is the
     pure-SM (heavy-field-zero) projection at this order. *)
  inheritedTerms = Select[D2Terms[firstLoop], !D2HasHeavy[#] &];
  inherited = Expand[Total[inheritedTerms]];
  inheritedHbar = Expand[hbar Coefficient[inherited, hbar, 1]];
  If[!TrueQ[Expand[inherited - inheritedHbar] === 0],
    D2Fail[8, "Inherited projected action has terms outside O(hbar)"]
  ];

  hardExt = CheckAbort[ExtractWeinbergCoefficient[hard], $Aborted];
  inheritedExt = CheckAbort[ExtractWeinbergCoefficient[inheritedHbar], $Aborted];
  If[!AssociationQ[hardExt] || !AssociationQ[inheritedExt] ||
     Lookup[hardExt, "Status", ""] =!= "Success" ||
     Lookup[inheritedExt, "Status", ""] =!= "Success",
    D2Fail[9, "Weinberg extractor returned non-success"]
  ];
  (* Important: these terms are from the project's existing GammaCC extractor.
     Inspect their actual light-field content before claiming they are LLHH. *)
  hardRecords = D2Records[Lookup[hardExt, "Terms", {}], "HardScalar1L"];
  inheritedRecords = D2Records[Lookup[inheritedExt, "Terms", {}], "InheritedFermion1L"];
  hardSummary = D2SourceSummary[hardRecords];
  inheritedSummary = D2SourceSummary[inheritedRecords];
  If[Length[hardRecords] =!= Lookup[hardExt, "TermCount", -1] ||
     Length[inheritedRecords] =!= Lookup[inheritedExt, "TermCount", -1] ||
     Length[hardRecords] =!= Lookup[prior, "HardWeinbergTermCount", -1] ||
     Length[inheritedRecords] =!= Lookup[prior, "InheritedPureSMWeinbergTermCount", -1],
    D2Fail[10, "Weinberg inventory changed from prior audit"]
  ];
  Export[hardTermsPath, hardRecords, "RawJSON"];
  Export[inheritedTermsPath, inheritedRecords, "RawJSON"];

  hardC5 = hardExt["Coefficient"];
  inheritedC5 = inheritedExt["Coefficient"];
  allLLHH = hardSummary["NonLLHHCount"] === 0 &&
    inheritedSummary["NonLLHHCount"] === 0;
  noMixed = hardSummary["MixedOrUnknownChiralityCount"] === 0 &&
    inheritedSummary["MixedOrUnknownChiralityCount"] === 0;
  result = <|
    "Status" -> If[allLLHH && noMixed,
      "WeinbergStructureAudited", "WeinbergStructureReviewRequired"],
    "NoNewMatching" -> True,
    "HardWeinberg" -> hardSummary,
    "InheritedWeinberg" -> inheritedSummary,
    "AllCandidateTermsHaveTwoLeptonsTwoHiggs" -> allLLHH,
    "AllCandidateTermsHaveUnambiguousChirality" -> noMixed,
    "HardC5HasY2" -> StringContainsQ[D2Text[hardC5], "y2,"],
    "HardC5HasY2Conj" -> StringContainsQ[D2Text[hardC5], "y2Conj,"],
    "HardC5IsLinearInHbar" ->
      TrueQ[Expand[hardC5 - hbar Coefficient[Expand[hardC5], hbar, 1]] === 0],
    "InheritedC5IsLinearInHbar" ->
      TrueQ[Expand[inheritedC5 - hbar Coefficient[Expand[inheritedC5], hbar, 1]] === 0],
    "HardOperatorRecordsFile" -> hardTermsPath,
    "InheritedOperatorRecordsFile" -> inheritedTermsPath,
    "FlavourIndexMappingCertified" -> False,
    "C5SymmetricNormalizationCertified" -> False,
    "FixedOrderSMEFTAssembled" -> False
  |>;
  Export[reportPath, result, "RawJSON"];
  Print["[C5 structure] ", result["Status"],
    "; hard LLHH: ", hardSummary["TwoHiggsTwoLeptonCount"], "/",
    hardSummary["TermCount"], "; inherited LLHH: ",
    inheritedSummary["TwoHiggsTwoLeptonCount"], "/",
    inheritedSummary["TermCount"]];
  Exit[If[allLLHH && noMixed, 0, 20]];
];

If[$T3D2C5Mode === "running_symmetry",
  getResult = CheckAbort[Get[insertionPath]; True, $Aborted];
  If[getResult =!= True, D2Fail[5, "Direct-running insertion failed to load"]];
  If[DownValues[EFT1D2WilsonRunningWeinbergCoefficient] === {} ||
     !ValueQ[EFT1D2WilsonRunningHeavyInsertion] ||
     EFT1D2WilsonRunningHeavyInsertion =!= 0,
    D2Fail[6, "Direct-running generator contract not satisfied"]
  ];

  p = Matchete`Index[T3D2ExternalFlavorP, Flavor];
  q = Matchete`Index[T3D2ExternalFlavorQ, Flavor];
  runPQ = CheckAbort[EFT1D2WilsonRunningWeinbergCoefficient[p, q], $Aborted];
  runQP = CheckAbort[EFT1D2WilsonRunningWeinbergCoefficient[q, p], $Aborted];
  If[MemberQ[{$Failed, $Aborted}, runPQ] ||
     MemberQ[{$Failed, $Aborted}, runQP],
    D2Fail[7, "Running function failed on external flavour indices"]
  ];
  If[FreeQ[runPQ, Log] || !FreeQ[runPQ, hbar] ||
     FreeQ[runQP, Log] || !FreeQ[runQP, hbar],
    D2Fail[8, "Running expression lacks Log or unexpectedly contains hbar"]
  ];

  (* Fresh calls generate r$... symbols for bound Sum indices.  Equality of
     flavour tensors requires alpha-equivalence of those local binders.
     Canonicalize ONLY a single-index finite Sum binder: do not rename free
     flavour, gauge or Lorentz indices, and do not alter the source generator.
     Inactive[Sum] prevents Mathematica from re-creating fresh binders. *)
  ClearAll[D2AlphaDummy, D2AlphaCanon, D2ActiveSums, D2InertSums];
  D2AlphaCanon[x_] := x /. {
    HoldPattern[Sum[body_, {r_Symbol, lo_, hi_}]] :>
      Inactive[Sum][body /. r -> D2AlphaDummy,
        {D2AlphaDummy, lo, hi}]
  };
  D2ActiveSums[x_] := Length @ Cases[{x}, _Sum, Infinity];
  D2InertSums[x_] := Length @ Cases[{x},
    HoldPattern[Inactive[Sum][_, {_, _, _}]], Infinity];
  If[!FreeQ[runPQ, D2AlphaDummy] || !FreeQ[runQP, D2AlphaDummy],
    D2Fail[9, "Chosen alpha-equivalence dummy is already present in source"]
  ];
  alphaPQ = D2AlphaCanon[runPQ];
  alphaQP = D2AlphaCanon[runQP];
  originalSums = {D2ActiveSums[runPQ], D2ActiveSums[runQP]};
  normalizedSums = {D2InertSums[alphaPQ], D2InertSums[alphaQP]};
  If[Min[originalSums] < 1 || originalSums =!= normalizedSums ||
     D2ActiveSums[alphaPQ] =!= 0 || D2ActiveSums[alphaQP] =!= 0,
    D2Fail[10, "Unrecognized Sum structure; refusing partial alpha normalization"]
  ];
  alphaResidual = Expand[alphaPQ - alphaQP];
  alphaEqual = TrueQ[alphaResidual === 0];
  alphaResidualRoot = D2Export["alpha_normalized_pq_minus_qp", alphaResidual];
  Print[logPrefix, "Alpha-normalized p-q symmetry: ", alphaEqual,
    "; finite sums checked: ", originalSums];

  residual = Expand[runPQ - runQP];
  residualTerms = D2Terms[residual];
  (* Keep the simple exact polynomial check distinct from further symbolic
     simplification; neither should silently change the matching result. *)
  expandedEqual = TrueQ[residual === 0];
  simplified = TimeConstrained[
    CheckAbort[Quiet[Simplify[residual]], $Aborted], 15, $Aborted
  ];
  simplifiedZero = TrueQ[simplified === 0];
  simplifyReturned = simplified =!= $Aborted && simplified =!= $Failed;

  pqRoot = D2Export["pq_as_defined", runPQ];
  qpRoot = D2Export["qp_swapped", runQP];
  residualRoot = D2Export["pq_minus_qp", residual];
  (* Write both halves ONLY as audit metadata, not as a replacement for the
     supplied definition.  The required normalization depends on whether
     the generator denotes C5 or ordered A5. *)
  symmetricPartRoot = D2Export["symmetric_part_NOT_APPLIED", (runPQ + runQP)/2];
  antiPartRoot = D2Export["antisymmetric_part_NOT_APPLIED", residual/2];
  GetDefinitionPath = root <> "_generator_definition.txt";
  Export[GetDefinitionPath,
    D2Text[DownValues[EFT1D2WilsonRunningWeinbergCoefficient]], "Text"];

  Print[logPrefix, "Expanded p-q symmetry: ", expandedEqual,
    "; simplified symmetry: ", simplifiedZero,
    "; residual terms: ", Length[residualTerms]];

  report = <|
    "Status" -> "RunningSymmetryAudited",
    "NoNewMatchPerformed" -> True,
    "DirectRunningSourceUnmodified" -> True,
    "SourceInsertionFile" -> insertionPath,
    "DefinitionFile" -> GetDefinitionPath,
    "InputHasLog" -> True,
    "InputHasExplicitHbar" -> False,
    "InputHeavyInsertionIsZero" -> True,
    "SymmetricByExpand" -> expandedEqual,
    "SimplifyCompleted" -> simplifyReturned,
    "SymmetricBySimplify" -> simplifiedZero,
    "SymmetricModuloSummationDummies" -> alphaEqual,
    "AlphaNormalizationFullyCoveredSums" -> True,
    "BoundSumCountsPQandQP" -> originalSums,
    "AlphaNormalizedResidualTermCount" -> Length[D2Terms[alphaResidual]],
    "AlphaNormalizedResidualRoot" -> alphaResidualRoot,
    "ResidualTermCount" -> Length[residualTerms],
    "ResidualTermPreviews" ->
      (StringTake[D2Text[#], UpTo[900]] & /@ Take[residualTerms, UpTo[10]]),
    "PQExpressionRoot" -> pqRoot,
    "QPExpressionRoot" -> qpRoot,
    "ResidualExpressionRoot" -> residualRoot,
    "SymmetricPartDiagnosticRoot" -> symmetricPartRoot,
    "AntisymmetricPartDiagnosticRoot" -> antiPartRoot,
    "RunningFlavourSymmetryCertifiedModuloDummyRenaming" -> alphaEqual,
    "RunningNormalizationCertified" -> False,
    "FixedOrderSMEFTCertified" -> False
  |>;
  Export[reportPath, report, "RawJSON"];
  Print[logPrefix, "Audited; report: ", reportPath];
  Exit[0];
];

If[$T3D2C5Mode === "candidate_assembly",
  {hard, firstLoop} = Quiet @ Check[Import[#, "WXF"], $Failed] & /@
    {required["HardHbar"], required["FirstLoop"]};
  If[MemberQ[{hard, firstLoop}, $Failed], D2Fail[6, "Saved WXF import failed"]];

  (* Because L0 has no heavy-field linear source, the O(hbar) inherited action
     contributes at S=0.  As in the preceding successful audits, never run the
     O(hbar) inherited correction through another one-loop Match. *)
  inherited = Expand[Total[Select[D2Terms[firstLoop], !D2HasHeavy[#] &]]];
  inheritedHbar = Expand[hbar Coefficient[inherited, hbar, 1]];
  If[!TrueQ[Expand[inherited - inheritedHbar] === 0],
    D2Fail[7, "Inherited pure-SM sector not strictly linear in hbar"]
  ];

  hardExt = CheckAbort[ExtractWeinbergCoefficient[hard], $Aborted];
  inhExt = CheckAbort[ExtractWeinbergCoefficient[inheritedHbar], $Aborted];
  If[!AssociationQ[hardExt] || !AssociationQ[inhExt] ||
      Lookup[hardExt, "Status", ""] =!= "Success" ||
      Lookup[inhExt, "Status", ""] =!= "Success" ||
      Lookup[hardExt, "TermCount", 0] =!= 68 ||
      Lookup[inhExt, "TermCount", 0] =!= 12 ||
      Lookup[hardExt, "HolomorphicTermCount", 0] =!= 34 ||
      Lookup[inhExt, "HolomorphicTermCount", 0] =!= 6,
    D2Fail[8, "Weinberg extractor count/status changed"]
  ];
  hardHol = Lookup[hardExt, "HolomorphicTerms", {}];
  inhHol = Lookup[inhExt, "HolomorphicTerms", {}];
  allHol = Join[hardHol, inhHol];

  (* Audit ONLY actual term positions, never a Position[] pattern that can
     match the head List at position 0.  The v1 Position[leptonPairs, pair_/;...]
     erroneously evaluated Sort[List] and caused a fieldless JSON error. *)
  leptonPairs = D2LeptonFlavourNames /@ allHol;
  If[Length[allHol] =!= 40 || Length[leptonPairs] =!= 40,
    D2Fail[9, "Unexpected holomorphic term inventory before flavour mapping",
      <|"HardTermCount" -> Length[hardHol],
        "InheritedTermCount" -> Length[inhHol]|>]
  ];
  (* Export the entire 40-term census BEFORE the strict map check.  Even on
     failure the source terms and exact lepton labels remain available. *)
  pairRecords = Table[
    <|"Position" -> k,
      "Source" -> If[k <= Length[hardHol], "Hard", "Inherited"],
      "LeptonFlavourLabels" -> leptonPairs[[k]],
      "IndexCount" -> Length[leptonPairs[[k]]],
      "TermPreview" -> StringTake[D2Text[allHol[[k]]], UpTo[800]]|>,
    {k, Length[leptonPairs]}
  ];
  Export[pairAuditPath, D2JSONSafe[pairRecords], "RawJSON"];
  badPairs = Select[Range[Length[leptonPairs]],
    !(ListQ[leptonPairs[[#]]] &&
        Sort[leptonPairs[[#]]] === {"d$$1", "d$$2"}) &
  ];
  Print[logPrefix, "Holomorphic lepton flavour pairs: ",
    Length[leptonPairs], "; invalid: ", Length[badPairs],
    "; inventory: ", pairAuditPath];
  If[badPairs =!= {},
    D2Fail[9, "Some holomorphic LLHH terms lack two distinct external flavours",
      <|"BadTermPositions" -> badPairs,
        "LeptonPairInventoryPath" -> pairAuditPath,
        "BadTermLeptonLabels" -> (leptonPairs[[#]] & /@ Take[badPairs, UpTo[12]]),
        "BadTermPreviews" -> (StringTake[D2Text[allHol[[#]]], UpTo[800]] & /@
          Take[badPairs, UpTo[12]])|>]
  ];

  hardOrdered = Lookup[hardExt, "Coefficient", $Failed];
  inhOrdered = Lookup[inhExt, "Coefficient", $Failed];
  If[!D2ValidCoefficientQ[hardOrdered] || !D2ValidCoefficientQ[inhOrdered] ||
    !TrueQ[Expand[hardOrdered - hbar Coefficient[hardOrdered, hbar, 1]] === 0] ||
    !TrueQ[Expand[inhOrdered - hbar Coefficient[inhOrdered, hbar, 1]] === 0],
    D2Fail[10, "Extracted ordered coefficients are invalid or not O(hbar)"]
  ];
  (* Work with loop-factor-free A5; all final candidates carry one hbar. *)
  aHard = Coefficient[Expand[hardOrdered], hbar, 1];
  aInh = Coefficient[Expand[inhOrdered], hbar, 1];
  allowed = Sort[{"d$$1", "d$$2"}];
  labelsHard = Sort[D2FlavourNames[aHard]];
  labelsInh = Sort[D2FlavourNames[aInh]];
  If[labelsHard =!= allowed || labelsInh =!= allowed,
    D2Fail[11, "Ordered coefficient has unexpected flavour-index labels",
      <|"HardFlavourLabels" -> labelsHard,
        "InheritedFlavourLabels" -> labelsInh|>]
  ];

  pName = T3D2ExternalFlavorP;
  qName = T3D2ExternalFlavorQ;
  hardPQ = D2MapFlavour[aHard, pName, qName];
  hardQP = D2MapFlavour[aHard, qName, pName];
  inhPQ = D2MapFlavour[aInh, pName, qName];
  inhQP = D2MapFlavour[aInh, qName, pName];
  If[AnyTrue[{hardPQ, hardQP, inhPQ, inhQP},
    MemberQ[D2FlavourNames[#], "d$$1" | "d$$2"] &],
    D2Fail[12, "Internal flavour indices survived replacement"]
  ];
  (* From RunMatching.wl WeinbergOperatorConvention[]: C5=A5(p,q)+A5(q,p).
     Keep the convention explicit; do not apply it twice to the direct RGE. *)
  hardSymNoHbar = Expand[hardPQ + hardQP];
  inhSymNoHbar = Expand[inhPQ + inhQP];

  Print[logPrefix, "Loading independent full-flavour running insertion..."];
  Get[insertionPath];
  If[DownValues[EFT1D2WilsonRunningWeinbergCoefficient] === {} ||
     !ValueQ[EFT1D2WilsonRunningHeavyInsertion] ||
     EFT1D2WilsonRunningHeavyInsertion =!= 0,
    D2Fail[13, "Direct running contract changed"]
  ];
  p = Matchete`Index[pName, Flavor];
  q = Matchete`Index[qName, Flavor];
  runPQ = EFT1D2WilsonRunningWeinbergCoefficient[p, q];
  runQP = EFT1D2WilsonRunningWeinbergCoefficient[q, p];
  If[FreeQ[runPQ, Log] || !FreeQ[runPQ, hbar],
    D2Fail[14, "Direct running must contain Log and no explicit hbar"]
  ];
  (* Matchete/Wolfram Sum uses fresh bound r$... symbols each time the
     generator is evaluated.  A raw Expand equality check may therefore be
     false despite equality modulo dummy-index renaming.  Compare under an
     inert, explicitly scoped single-index Sum normal form.  No changes are
     made to runPQ or to the physical candidateRunning = hbar runPQ below. *)
  ClearAll[D2AlphaDummy, D2AlphaCanon, D2ActiveSums, D2InertSums];
  D2AlphaCanon[x_] := x /. {
    HoldPattern[Sum[body_, {r_Symbol, lo_, hi_}]] :>
      Inactive[Sum][body /. r -> D2AlphaDummy,
        {D2AlphaDummy, lo, hi}]
  };
  D2ActiveSums[x_] := Length @ Cases[{x}, _Sum, Infinity];
  D2InertSums[x_] := Length @ Cases[{x},
    HoldPattern[Inactive[Sum][_, {_, _, _}]], Infinity];
  runSymmetric = TrueQ[Expand[runPQ - runQP] === 0];
  If[!FreeQ[runPQ, D2AlphaDummy] || !FreeQ[runQP, D2AlphaDummy],
    D2Fail[16, "Alpha-normalization dummy collides with source symbol"]
  ];
  alphaPQ = D2AlphaCanon[runPQ];
  alphaQP = D2AlphaCanon[runQP];
  sourceSums = {D2ActiveSums[runPQ], D2ActiveSums[runQP]};
  convertedSums = {D2InertSums[alphaPQ], D2InertSums[alphaQP]};
  If[Min[sourceSums] < 1 || sourceSums =!= convertedSums ||
     D2ActiveSums[alphaPQ] =!= 0 || D2ActiveSums[alphaQP] =!= 0,
    D2Fail[17, "Unsupported running-sum structure; no silent symmetrization"]
  ];
  runSymmetricAlpha = TrueQ[Expand[alphaPQ - alphaQP] === 0];

  candidateHard = hbar hardSymNoHbar;
  candidateInherited = hbar inhSymNoHbar;
  candidateRunning = hbar runPQ;
  candidateTotal = Expand[candidateHard + candidateInherited + candidateRunning];
  If[!TrueQ[Expand[candidateTotal - hbar Coefficient[candidateTotal, hbar, 1]] === 0] ||
    D2HasHeavy[candidateTotal],
    D2Fail[15, "Candidate sum is not one-loop-only or contains heavy fields"]
  ];

  roots = <|
    "HardSymmetric" -> D2ExportExpression["hard_symmetric", candidateHard],
    "InheritedSymmetric" -> D2ExportExpression["inherited_symmetric", candidateInherited],
    "RunningAsSupplied" -> D2ExportExpression["running_as_supplied", candidateRunning],
    "TotalProvisional" -> D2ExportExpression["total_provisional", candidateTotal]
  |>;

  report = <|
    "Status" -> "C5FlavourCandidateExported",
    "NoNewMatchPerformed" -> True,
    "HardHolomorphicTermCount" -> Length[hardHol],
    "InheritedHolomorphicTermCount" -> Length[inhHol],
    "EachHolomorphicTermHasTwoDifferentLeptonFlavourLabels" -> True,
    "OriginalFlavourLabels" -> allowed,
    "LeptonPairInventoryPath" -> pairAuditPath,
    "MappedExternalFlavourLabels" -> {"T3D2ExternalFlavorP", "T3D2ExternalFlavorQ"},
    "ProjectConvention" -> WeinbergOperatorConvention[],
    "HardSymmetricByConstruction" -> True,
    "InheritedSymmetricByConstruction" -> True,
    "RunningLeftUnsymmetrized" -> True,
    "RunningSymmetricUnderExchangeByExpand" -> runSymmetric,
    "RunningSymmetricModuloSummationDummies" -> runSymmetricAlpha,
    "RunningAlphaNormalizationFullyCoveredSums" -> True,
    "RunningBoundSumCountsPQandQP" -> sourceSums,
    "HardCoefficientHasNativeHbar" -> True,
    "InheritedCoefficientHasNativeHbar" -> True,
    "RunningInsertedWithHbar" -> True,
    "TotalCandidateLinearInHbar" -> True,
    "SourceFiles" -> required,
    "OutputRoots" -> roots,
    "FixedOrderC5CandidateAssembled" -> True,
    "OperatorNormalizationIndependentlyCertified" -> False,
    "InheritedSMCanonicalizationCertified" -> False,
    "PhysicalScalarMassRelationsImposed" -> False,
    "FixedOrderSMEFTCertified" -> False
  |>;
  Export[reportPath, report, "RawJSON"];
  Print[logPrefix, report["Status"], "; running symmetric by Expand: ",
    runSymmetric, "; modulo Sum dummies: ", runSymmetricAlpha,
    "; candidate total: ", roots["TotalProvisional"], ".wxf"];
  Exit[0];
];

If[$T3D2C5Mode === "warsaw_reference",
  If[DownValues[ExtractWeinbergCoefficient] === {},
    D2FailNorm[7, "Project Weinberg extractor is unavailable"]
  ];

  (* Do not evaluate or re-register any D(-2) BSM fields.  The Warsaw basis
     is independently loaded in a fresh Matchete kernel. *)
  warsaw = CheckAbort[UsingFrontEnd[LoadModel["SMEFT_Warsaw"]], $Aborted];
  If[MemberQ[{$Aborted, $Failed, Null}, warsaw] ||
     !FreeQ[warsaw, LoadModel],
    D2FailNorm[8, "Matchete Warsaw reference model did not load",
      <|"ReturnHead" -> D2TextNorm[Head[warsaw]]|>]
  ];

  (* Strict operator-content selection, not merely an unrestricted GammaCC
     substring match; other SMEFT operators may also contain charge conjugation. *)
  warsawTerms = D2TermsNorm[warsaw];
  warsawWeinberg = Select[warsawTerms,
    !FreeQ[#, Matchete`GammaCC] &&
      D2DegreeNorm[#, "H"] === 2 && D2DegreeNorm[#, "l"] === 2 &
  ];
  Export[refTermsPath, StringRiffle[D2TextNorm /@ warsawWeinberg, "\n\n"], "Text"];
  If[warsawWeinberg === {},
    D2FailNorm[9, "No explicit LLHH GammaCC terms found in Warsaw reference",
      <|"WarsawTotalTermCount" -> Length[warsawTerms],
        "WarsawReferenceTermsPath" -> refTermsPath|>]
  ];

  refExpr = Total[warsawWeinberg];
  refExt = CheckAbort[ExtractWeinbergCoefficient[refExpr], $Aborted];
  If[!AssociationQ[refExt] || Lookup[refExt, "Status", ""] =!= "Success",
    D2FailNorm[10, "Project extractor did not recognize Warsaw Q_llHH",
      <|"ReferenceExtractionStatus" -> If[AssociationQ[refExt],
        Lookup[refExt, "Status", "Unknown"], D2TextNorm[refExt]],
        "WarsawReferenceTermsPath" -> refTermsPath|>]
  ];

  refHol = Lookup[refExt, "HolomorphicTerms", {}];
  refHC = Lookup[refExt, "ConjugateTerms", {}];
  refOrdered = Lookup[refExt, "Coefficient", $Failed];
  If[refHol === {} || refHC === {} || refOrdered === $Failed ||
     MissingQ[refOrdered],
    D2FailNorm[11, "Warsaw reference cannot be separated into PL/PR coefficients"]
  ];
  refNames = DeleteDuplicates @ Cases[refHol,
    Matchete`Coupling[name_Symbol, ___] :> SymbolName[name], Infinity];
  refFactor = Quiet @ Check[Factor[D2UnitWilsonNorm[refOrdered]], $Failed];
  Export[refCoeffPath, D2TextNorm[refOrdered], "Text"];

  (* Linearity of the project's extractor under an independent coefficient
     rescaling of the reference operator: catches hidden additive terms or
     double symmetrization in the extraction routine. *)
  scaledExt = CheckAbort[ExtractWeinbergCoefficient[3 refExpr], $Aborted];
  scaledCoefficient = If[AssociationQ[scaledExt],
    Lookup[scaledExt, "Coefficient", $Failed], $Failed];
  linearReference = scaledCoefficient =!= $Failed &&
    TrueQ[Expand[scaledCoefficient - 3 refOrdered] === 0];

  (* Component-level EWSB verification of the Warsaw operator convention
     Q_llHH = epsilon_{in} epsilon_{jm} H^i H^j (l_p^n)^T C l_q^m.
     With H=(0,v/sqrt(2)) the neutrino-neutrino component is +v^2/2.
     For L \supset +(1/2) C5 Q + h.c. and the conventional Majorana
     mass term -(1/2) nu^T C m_nu nu + h.c., m_nu=-(v^2/2) C5.
     This does not establish the relative normalization of arbitrary CGs
     in the D(-2) matched EFT; that requires explicit tensor projection. *)
  D2EpsilonNorm[i_Integer, j_Integer] := Which[
    i === 1 && j === 2, 1,
    i === 2 && j === 1, -1,
    True, 0
  ];
  D2HiggsNorm[i_Integer] := If[i === 2, vD2Reference/Sqrt[2], 0];
  ewsbNN = Simplify[Sum[
    D2EpsilonNorm[i, 1] D2EpsilonNorm[j, 1] *
      D2HiggsNorm[i] D2HiggsNorm[j],
    {i, 1, 2}, {j, 1, 2}]];
  ewsbCorrect = TrueQ[Simplify[ewsbNN - vD2Reference^2/2] === 0];

  refFactorNumeric = NumberQ[refFactor] && refFactor =!= 0;
  report = <|
    "Status" -> "WarsawNormalizationReferenceAudited",
    "NoNewMatching" -> True,
    "ProvisionalCandidateUnchanged" -> True,
    "PriorFlavourCandidateStatus" -> prior["Status"],
    "WarsawModel" -> "SMEFT_Warsaw",
    "WarsawTotalTermCount" -> Length[warsawTerms],
    "WarsawWeinbergTermCount" -> Length[warsawWeinberg],
    "WarsawHolomorphicTermCount" -> Length[refHol],
    "WarsawConjugateTermCount" -> Length[refHC],
    "WarsawReferenceCouplingNames" -> refNames,
    "ProjectExtractorRecognizesWarsawWeinbergOperator" -> True,
    "ProjectExtractorLinearOnWarsawReference" -> linearReference,
    "WarsawOrderedCoefficientWithReferenceCouplingsSetToOne" -> D2TextNorm[refFactor],
    "WarsawOrderedCoefficientUnitWilsonFactorNumeric" -> refFactorNumeric,
    "WarsawSymmetricUnitWilsonFactorAssumingEqualPQandQP" ->
      If[refFactorNumeric, D2TextNorm[2 refFactor], "NotEstablished"],
    "WarsawOperatorNeutrinoVEVComponentIsPlusVSquaredOverTwo" -> ewsbCorrect,
    "MajoranaMassConvention" -> "For L+(1/2)C5 Q_llHH+h.c. and Lmass=-(1/2)nu^T C m nu+h.c., m=-v^2 C5/2",
    "WarsawReferenceTermsPath" -> refTermsPath,
    "WarsawReferenceOrderedCoefficientPath" -> refCoeffPath,
    "FullDMinus2SU2CGNormalizationCertified" -> False,
    "FullPhysicalC5NormalizationCertified" -> False,
    "PhysicalMassRelationsImposed" -> False,
    "NumericalBenchmarkPerformed" -> False
  |>;
  Export[reportPath, D2SafeNorm[report], "RawJSON"];
  Print["[C5 normalization] Warsaw reference: ", Length[warsawWeinberg],
    " LLHH terms; holomorphic: ", Length[refHol],
    "; HC: ", Length[refHC],
    "; reference factor: ", D2TextNorm[refFactor],
    "; extractor linear: ", linearReference,
    "; EWSB: ", ewsbCorrect];
  If[!TrueQ[linearReference] || !TrueQ[ewsbCorrect],
    Exit[20]
  ];
  Exit[0];
];

If[$T3D2C5Mode === "benchmark",
  candidate = Quiet @ Check[Import[candidatePath, "WXF"], $Failed];
  If[candidate === $Failed || candidate === $Aborted || candidate === 0,
    D2Fail[9, "Cannot import nonzero provisional C5 candidate"]
  ];
  (* Preflight inventory is exported before any attempted numerical evaluation.
     No scalar coupling or unknown constant is silently set to zero. *)
  allCouplings = DeleteDuplicates @ Cases[candidate,
    HoldPattern[Matchete`Coupling[n_Symbol, idx_List, ord_]] :>
      <|"Name" -> D2Name[n], "IndexCount" -> Length[idx],
        "PowerCounting" -> D2Text[ord]|>, Infinity];
  scalarNames = Sort @ DeleteDuplicates @ Cases[allCouplings,
    a_Association /; Lookup[a, "IndexCount", -1] === 0 :> a["Name"]];
  flavNames = Sort @ DeleteDuplicates @ Cases[allCouplings,
    a_Association /; Lookup[a, "IndexCount", -1] > 0 :> a["Name"]];
  Export[inventoryPath, <|
    "Couplings" -> allCouplings, "ScalarParameterNames" -> scalarNames,
    "IndexedCouplingNames" -> flavNames,
    "BenchmarkIsIllustrative" -> True, "Configuration" -> configPath|>, "RawJSON"];
  Print["[C5 benchmark] Coupling names: ", scalarNames,
    "; indexed: ", flavNames];

  (* Mass substitutions are physical second-threshold masses; the first
     threshold WXF is never modified.  The three mass symbols have order 0
     in the saved second-threshold candidate. *)
  scalarValues = Join[
    <|"MF" -> N[mf, 20], "MS1" -> N[ms1, 20],
      "MS2" -> N[ms2, 20], "T3S2RMass" -> N[mr, 20],
      "T3S2IMass" -> N[mi, 20], "MuScalar" -> N[mu, 20]|>,
    Association @ KeyValueMap[#1 -> N[#2, 20] &, dimless],
    Association @ KeyValueMap[#1 -> N[#2, 20] &, scalarCouplings]
  ];
  (* Catch an unsupported indexed coupling without fabricating a matrix. *)
  unsupportedIndexed = Complement[flavNames, {"y1", "y2", "y2Conj"}];
  If[unsupportedIndexed =!= {},
    D2Fail[10, "Other flavour-indexed couplings need explicit benchmark matrices",
      <|"UnsupportedIndexedCouplings" -> unsupportedIndexed,
        "InventoryPath" -> inventoryPath|>]
  ];
  (* Dimensionless quartics not individually specified use the declared
     illustrative OtherLambdaDefault; ALL such assignments are recorded. *)
  filledLambdaNames = Select[scalarNames,
    StringStartsQ[#, "lambda"] && !KeyExistsQ[scalarValues, #] &];
  Scan[(scalarValues[#] = N[otherLambda, 20]) &, filledLambdaNames];
  unknownScalar = Complement[scalarNames, Keys[scalarValues]];
  If[unknownScalar =!= {},
    D2Fail[11, "Unassigned scalar parameters; add values to JSON config",
      <|"UnassignedScalarParameters" -> unknownScalar,
        "InventoryPath" -> inventoryPath|>]
  ];
  Print["[C5 benchmark] Illustrative fallback quartics: ", filledLambdaNames];

  D2Label[Matchete`Index[label_, _]] := label;
  D2Label[Matchete`Bar[x_]] := D2Label[x];
  D2Label[x_] := x;
  D2Yukawa[name_String, p_Integer, r_Integer] := Module[{mat},
    mat = Lookup[yukawas, name, Missing["NoYukawa"]];
    If[!MatrixQ[mat, NumericQ] || p < 1 || p > 3 || r < 1 || r > nf,
      Indeterminate, N[mat[[p, r]], 20]]
  ];
  D2NumericalCoupling[n_Symbol, idx_List, order_] := Module[{name, labels},
    name = D2Name[n];
    If[idx === {}, Return[Lookup[scalarValues, name, D2MissingValue[name]]]];
    labels = D2Label /@ idx;
    If[MemberQ[{"y1", "y2", "y2Conj"}, name] && Length[labels] === 2,
      Return[D2Yukawa[name, labels[[1]], labels[[2]]]]
    ];
    D2UnknownIndexed[name, labels]
  ];
  (* The saved coefficient contains Sum[..., {r$..., 1, NF}].  In the
     previous benchmark the Yukawa lookup happened FIRST.  That left the
     heavy-fermion flavour index symbolic inside an unevaluated coupling,
     leading to nonnumeric entries or lengthy symbolic simplification.

     Resolve NF and hbar ONCE, then explicitly unroll finite Sum iterators,
     and ONLY THEN substitute Yukawa matrix entries.  Do not remove sums,
     project flavour indices, or assign any unknown coupling to zero. *)
  D2ExpandFiniteSums[expr_] := FixedPoint[
    Function[x, x /. HoldPattern[Sum[body_, {r_Symbol, lo_Integer,
          hi_Integer}]] :> If[hi < lo, 0,
        Total[Table[body /. r -> k, {k, lo, hi}]]]],
    expr, 12
  ];

  (* Matchete's renormalization scale is mu_bar^2, not MuScalar itself.
     InputForm can contain either Mubar2 or the Greek-mu name mu-bar2. *)
  D2MuBar2Q[s_Symbol] := MemberQ[
    {"Mubar2", FromCharacterCode[956] <> "bar2"}, D2Name[s]];
  D2MuBar2Q[_] := False;
  (* The Greek lunate epsilon (U+03F5) denotes a dimensional pole.
     This must NEVER be mistaken for a Yukawa index or set numerically. *)
  D2DimRegQ[s_Symbol] := MemberQ[
    {FromCharacterCode[1013], FromCharacterCode[949]}, D2Name[s]];
  D2DimRegQ[_] := False;
  muBarSymbols = DeleteDuplicates @ Cases[candidate,
    s_Symbol /; D2MuBar2Q[s] :> D2Text[s], Infinity];
  dimRegSymbols = DeleteDuplicates @ Cases[candidate,
    s_Symbol /; D2DimRegQ[s] :> D2Text[s], Infinity];
  Print["[C5 benchmark] Scale-squared symbols: ", muBarSymbols,
    "; dimensional regulator symbols: ", dimRegSymbols];
  numericTemplate = candidate /. {
    s_Symbol /; D2Name[s] === "NF" :> nf,
    s_Symbol /; D2Name[s] === "hbar" :> 1/(16 Pi^2),
    s_Symbol /; D2MuBar2Q[s] :> N[mu^2, 20]
  };
  numericTemplate = D2ExpandFiniteSums[numericTemplate];
  remainingSums = Cases[numericTemplate, HoldPattern[Sum[___]], Infinity];
  remainingNF = Cases[numericTemplate,
    s_Symbol /; D2Name[s] === "NF" :> D2Text[s], Infinity];
  Print["[C5 benchmark] Finite sums prepared: remaining Sum heads=",
    Length[remainingSums], "; remaining NF symbols=", Length[remainingNF]];
  If[remainingSums =!= {} || remainingNF =!= {},
    D2Fail[12, "Finite heavy-fermion sums were not fully expanded",
      <|"RemainingSumCount" -> Length[remainingSums],
        "RemainingSumPreview" -> (StringTake[D2Text[#], UpTo[500]] & /@
          Take[remainingSums, UpTo[3]]),
        "RemainingNFSymbols" -> DeleteDuplicates[remainingNF]|>]
  ];

  (* After summing explicit Sum binders, Matchete's inherited EFT can
     retain implicit NFlavor dummy labels (d$$1 etc.). For NF=1 and ONLY
     NF=1, all such typed labels unambiguously denote the sole generation.
     For NF>1 an explicit contraction implementation is required; never
     invent a flavour assignment. Ordinary external Flavor labels remain. *)
  implicitNFlavorBefore = DeleteDuplicates @ Cases[numericTemplate,
    HoldPattern[Matchete`Index[label_, rep_]] /;
      D2Name[rep] === "NFlavor" :> D2Text[label], Infinity];
  If[nf === 1,
    numericTemplate = numericTemplate /.
      (HoldPattern[Matchete`Index[label_, rep_]] /;
        D2Name[rep] === "NFlavor") :> Matchete`Index[1, rep]
  ];
  implicitNFlavorAfter = DeleteDuplicates @ Cases[numericTemplate,
    HoldPattern[Matchete`Index[label_, rep_]] /;
      D2Name[rep] === "NFlavor" && !IntegerQ[label] :> D2Text[label], Infinity];
  Print["[C5 benchmark] Unresolved typed NFlavor indices before/after: ",
    implicitNFlavorBefore, " / ", implicitNFlavorAfter];
  If[implicitNFlavorAfter =!= {},
    D2Fail[12, "Uncontracted heavy-generation index; NF>1 needs explicit tensor contraction",
      <|"NF" -> nf, "UnresolvedNFlavorLabels" -> implicitNFlavorAfter|>]
  ];

  (* Explicitly separate Laurent pole and finite part.  In the benchmark
     there are simple 1/epsilon poles from the one-loop coefficient.  A
     nonzero pole is physically UNRENORMALIZED; removing it is only allowed
     in the opt-in FinitePartDiagnostic mode, never silently. *)
  D2SplitPole[expression_] := Module[
    {poles, unsupported, tagged, residue, finite, leftovers},
    poles = Cases[expression,
      HoldPattern[Power[s_Symbol, -1]] /; D2DimRegQ[s] :> D2Text[s], Infinity];
    unsupported = Cases[expression,
      HoldPattern[Power[s_Symbol, n_Integer]] /;
        D2DimRegQ[s] && n =!= -1 :> D2Text[Power[s, n]], Infinity];
    If[unsupported =!= {},
      Return[<|"Status" -> "UnsupportedRegulatorPower",
        "Preview" -> Take[unsupported, UpTo[3]]|>]
    ];
    tagged = expression /.
      (HoldPattern[Power[s_Symbol, -1]] /; D2DimRegQ[s]) :>
        D2RegulatorPoleMarker;
    leftovers = DeleteDuplicates @ Cases[tagged,
      s_Symbol /; D2DimRegQ[s] :> D2Text[s], Infinity];
    If[leftovers =!= {},
      Return[<|"Status" -> "RegulatorNotFullyIsolated",
        "Preview" -> leftovers|>]
    ];
    residue = Coefficient[Expand[tagged], D2RegulatorPoleMarker, 1];
    finite = Expand[tagged /. D2RegulatorPoleMarker -> 0];
    If[!FreeQ[residue, D2RegulatorPoleMarker],
      Return[<|"Status" -> "HigherOrderRegulatorPole", "Preview" -> {}|>]
    ];
    <|"Status" -> "Separated", "Finite" -> finite,
      "PoleResidue" -> residue, "SimplePoleOccurrences" -> Length[poles]|>
  ];

  (* Every Yukawa lookup now receives two concrete integer indices. *)
  D2Evaluate[expr_, p_Integer, q_Integer] := Module[{v, split},
    v = expr /. {
      HoldPattern[Matchete`Index[lab_Symbol, flav_]] /;
          D2Name[lab] === "T3D2ExternalFlavorP" :> Matchete`Index[p, flav],
      HoldPattern[Matchete`Index[lab_Symbol, flav_]] /;
          D2Name[lab] === "T3D2ExternalFlavorQ" :> Matchete`Index[q, flav]
    };
    (* Keep typed Yukawa indices in diagnostics in case an unsummed
       NFlavor/Flavor label survives a future candidate representation. *)
    $D2LastTypedYukawaIndices = Take[DeleteDuplicates @ Cases[v,
      HoldPattern[Matchete`Coupling[n_Symbol, idx_List, order_]] /;
        MemberQ[{"y1", "y2", "y2Conj"}, D2Name[n]] :>
          D2Text[idx], Infinity], UpTo[12]];
    v = v /. HoldPattern[Matchete`Coupling[n_Symbol, idx_List, order_]] :>
      D2NumericalCoupling[n, idx, order];
    v = v //. {
      HoldPattern[Matchete`Bar[z_?NumericQ]] :> Conjugate[z],
      HoldPattern[Matchete`Bar[Matchete`Bar[z_]]] :> z
    };
    $D2LastPreNumericEntry = v;
    split = D2SplitPole[v];
    If[Lookup[split, "Status", ""] =!= "Separated", Return[split]];
    split = Join[split, <|
      "Finite" -> Quiet @ CheckAbort[
        TimeConstrained[N[split["Finite"], 18], 25, $Aborted], $Aborted],
      "PoleResidue" -> Quiet @ CheckAbort[
        TimeConstrained[N[split["PoleResidue"], 18], 25, $Aborted], $Aborted]
    |>];
    split
  ];

  D2EvaluateEntry[p_Integer, q_Integer] := Module[{entry, fin, residue},
    entry = D2Evaluate[numericTemplate, p, q];
    fin = Lookup[entry, "Finite", $Failed];
    residue = Lookup[entry, "PoleResidue", $Failed];
    Print["[C5 benchmark] C5[", p, ",", q, "] finite numeric=",
      NumericQ[fin], "; pole residue numeric=", NumericQ[residue],
      "; pole occurrences=", Lookup[entry, "SimplePoleOccurrences", -1]];
    If[!TrueQ[NumericQ[fin]] || !TrueQ[NumericQ[residue]] ||
       !FreeQ[{fin, residue},
         Indeterminate | ComplexInfinity | DirectedInfinity[_]],
      D2Fail[12, "Nonnumeric finite or pole C5 entry after coupling substitution",
        <|"BadMatrixEntry" -> {p, q},
          "PoleSplitStatus" -> Lookup[entry, "Status", "Unknown"],
          "PoleSplitPreview" -> Lookup[entry, "Preview", {}],
          "EntryPreview" -> StringTake[D2Text[fin], UpTo[1800]],
          "PoleResiduePreview" -> StringTake[D2Text[residue], UpTo[800]],
          "UnresolvedCouplingCount" -> Length[Cases[fin,
            HoldPattern[Matchete`Coupling[___]], Infinity]],
          "UnresolvedBarCount" -> Length[Cases[fin,
            HoldPattern[Matchete`Bar[___]], Infinity]],
          "UnresolvedSumCount" -> Length[Cases[fin,
            HoldPattern[Sum[___]], Infinity]],
          "UnknownYukawaCount" -> Length[Cases[fin,
            HoldPattern[D2Yukawa[___]], Infinity]],
          "UnknownScalarValues" -> DeleteDuplicates[Cases[fin,
            HoldPattern[D2MissingValue[n_]] :> D2Text[n], Infinity]],
          "EntryTimedOut" -> MemberQ[{fin, residue}, $Aborted],
          "PreNumericEntryPreview" -> StringTake[
            D2Text[$D2LastPreNumericEntry], UpTo[1800]],
          "TypedYukawaIndexPreview" -> $D2LastTypedYukawaIndices,
          "RemainingSymbolsInputForm" -> Take[
            DeleteDuplicates[Cases[fin,
              s_Symbol :> D2Text[s], Infinity]], UpTo[24]],
          "InventoryPath" -> inventoryPath|>]
    ];
    entry
  ];
  entryGrid = Table[D2EvaluateEntry[p, q], {p, 1, 3}, {q, 1, 3}];
  matrixC5 = Map[Lookup[#, "Finite"] &, entryGrid, {2}];
  matrixPole = Map[Lookup[#, "PoleResidue"] &, entryGrid, {2}];
  poleCount = Total[Flatten[Map[Lookup[#, "SimplePoleOccurrences", 0] &,
    entryGrid, {2}]]];
  maxPoleAbs = Max[Abs[Flatten[N[matrixPole, 15]]]];
  Print["[C5 benchmark] Dimensional-pole occurrences: ", poleCount,
    "; maximal C5 pole residue: ", maxPoleAbs];
  If[!MatrixQ[matrixPole, NumericQ] ||
    !FreeQ[matrixPole, Indeterminate | ComplexInfinity | DirectedInfinity[_]],
    D2Fail[12, "Dimensional pole residues did not evaluate numerically"]
  ];
  Export[poleRealPath, N[Re[matrixPole], 12], "CSV"];
  Export[poleImagPath, N[Im[matrixPole], 12], "CSV"];
  If[poleHandling === "Reject" && TrueQ[maxPoleAbs > 0],
    D2Fail[15, "Nonzero 1/epsilon pole remains in assembled C5; benchmark requires an explicit finite-part diagnostic choice or a renormalized coefficient",
      <|"DimRegPolePresent" -> True,
        "C5PoleResidueMaxAbs_GeVinv" -> N[maxPoleAbs, 15],
        "PoleOccurrenceCount" -> poleCount,
        "PoleHandling" -> poleHandling,
        "PoleResidueRealCSV" -> poleRealPath,
        "PoleResidueImagCSV" -> poleImagPath,
        "RenormalizationCertified" -> False|>]
  ];
  (* Strong numeric gate: catches any unresolved Coupling, Matchete Bar,
     unevaluated Sum, loop function, flavour or hidden free symbol. *)
  If[!MatrixQ[matrixC5, NumericQ] ||
    !FreeQ[matrixC5, Indeterminate | ComplexInfinity | DirectedInfinity[_]] ||
    AnyTrue[Flatten[matrixC5],
      (!NumericQ[N[Re[#], MachinePrecision]] ||
        !NumericQ[N[Im[#], MachinePrecision]]) &],
    D2Fail[12, "Candidate did not evaluate to a finite numeric 3x3 matrix",
      <|"EntryHeads" -> (D2Text[Head[#]] & /@ Flatten[matrixC5]),
        "EntryPreviews" -> (StringTake[D2Text[#], UpTo[1000]] & /@
          Take[Flatten[matrixC5], UpTo[4]]),
        "UnresolvedCouplingCount" -> Length[Cases[matrixC5,
          HoldPattern[Matchete`Coupling[___]], Infinity]],
        "UnresolvedBarCount" -> Length[Cases[matrixC5,
          HoldPattern[Matchete`Bar[___]], Infinity]],
        "UnresolvedSumCount" -> Length[Cases[matrixC5,
          HoldPattern[Sum[___]], Infinity]],
        "UnknownYukawaCount" -> Length[Cases[matrixC5,
          HoldPattern[D2Yukawa[___]], Infinity]],
        "UnknownScalarValues" -> DeleteDuplicates[Cases[matrixC5,
          HoldPattern[D2MissingValue[n_]] :> D2Text[n], Infinity]],
        "EntryAbortedCount" -> Count[Flatten[matrixC5], $Aborted],
        "InventoryPath" -> inventoryPath|>]
  ];
  matrixC5 = N[matrixC5, 15];
  symResidual = Max[Abs[Flatten[matrixC5 - Transpose[matrixC5]]]];
  symScale = Max[10^-100, Max[Abs[Flatten[matrixC5]]]];
  If[!TrueQ[N[symResidual/symScale] < 10^-8],
    D2Fail[13, "Numeric C5 is not symmetric",
      <|"RelativeSymmetryResidual" -> D2Text[symResidual/symScale]|>]
  ];
  (* The reference convention is Lsupset+(1/2) C5 Q +h.c., therefore
     mnu=-(v^2/2)C5.  In general complex-symmetric cases the physical
     Takagi masses are singular values, NOT ordinary eigenvalues. *)
  mnuEV = N[-(vev^2/2) matrixC5 10^9, 15];
  massesEV = Sort[N[SingularValueList[mnuEV], 12]];
  If[!VectorQ[massesEV, NumericQ] || Length[massesEV] =!= 3,
    D2Fail[14, "Takagi singular values could not be obtained"]
  ];
  Export[c5RealPath, N[Re[matrixC5], 12], "CSV"];
  Export[c5ImagPath, N[Im[matrixC5], 12], "CSV"];
  Export[mnuRealPath, N[Re[mnuEV], 12], "CSV"];
  Export[mnuImagPath, N[Im[mnuEV], 12], "CSV"];
  report = <|
    "Status" -> If[poleHandling === "FinitePartDiagnostic",
      "ProvisionalFinitePartBenchmarkEvaluated", "ProvisionalNumericalBenchmarkEvaluated"],
    "NoNewMatchPerformed" -> True,
    "PhysicalC5NormalizationIndependentlyCertified" -> False,
    "NumericalBenchmarkCertifiedPhysical" -> False,
    "WarsawReferencePassed" -> True,
    "FlavourSymmetryCertified" -> True,
    "BenchmarkConfigPath" -> configPath,
    "CandidatePath" -> candidatePath,
    "NF" -> nf,
    "MS2_GeV" -> ms2,
    "AbsKappaS_GeV2" -> kappa,
    "T3S2RMass_GeV" -> N[mr, 15],
    "T3S2IMass_GeV" -> N[mi, 15],
    "OneOver16PiSquared" -> N[1/(16 Pi^2), 14],
    "PoleHandling" -> poleHandling,
    "DimRegPolePresent" -> TrueQ[maxPoleAbs > 0],
    "C5PoleResidueMaxAbs_GeVinv" -> N[maxPoleAbs, 15],
    "PoleOccurrenceCount" -> poleCount,
    "RenormalizationCertified" -> False,
    "FinitePartOnly" -> (poleHandling === "FinitePartDiagnostic"),
    "ImplicitNFlavorLabelsMappedToOne" -> (nf === 1 && implicitNFlavorBefore =!= {}),
    "MuBar2ParameterNames" -> muBarSymbols,
    "RegulatorNames" -> dimRegSymbols,
    "PoleResidueRealCSV" -> poleRealPath,
    "PoleResidueImagCSV" -> poleImagPath,
    "FallbackLambdaAssignments" -> filledLambdaNames,
    "ScalarCouplingAssignments" -> scalarValues,
    "C5RelativeSymmetryResidual" -> N[symResidual/symScale, 14],
    "NeutrinoMasses_eV" -> massesEV,
    "MassSquaredDifferences_eV2" -> {massesEV[[2]]^2 - massesEV[[1]]^2,
      massesEV[[3]]^2 - massesEV[[1]]^2},
    "C5RealCSV" -> c5RealPath, "C5ImagCSV" -> c5ImagPath,
    "NeutrinoMassRealCSV" -> mnuRealPath,
    "NeutrinoMassImagCSV" -> mnuImagPath,
    "CouplingInventoryPath" -> inventoryPath,
    "BenchmarkPurpose" -> "Illustrative unrenormalized one-loop finite-part diagnostic; not a fitted or scheme-certified neutrino spectrum"
  |>;
  Export[reportPath, D2SafeJSON[report], "RawJSON"];
  Print["[C5 benchmark] Status: ", report["Status"]];
  Print["[C5 benchmark] Neutrino masses (Takagi singular values, eV): ", massesEV];
  Print["[C5 benchmark] C5 relative symmetry residual: ", symResidual/symScale];
  Exit[0];
];

If[$T3D2C5Mode === "exact_pole",
  candidate = Quiet @ Check[Import[candidatePath, "WXF"], $Failed];
  If[candidate === $Failed || candidate === $Aborted || candidate === 0,
    D2Fail[7, "Candidate WXF is invalid"]
  ];
  If[FreeQ[candidate, hbar], D2Fail[8, "Candidate has no explicit loop factor"]];
  If[!FreeQ[candidate, D2PoleMarker],
    D2Fail[9, "Reserved pole marker already occurs in saved C5"]
  ];

  Print["[C5 pole] Extracting exact pole before numeric substitutions..."];
  pole = TimeConstrained[
    CheckAbort[D2PoleResidue[candidate], $Aborted], 90, $Aborted];
  If[pole === $Aborted || !AssociationQ[pole] ||
      Lookup[pole, "Status", ""] =!= "Separated",
    D2Fail[10, "Could not isolate exact dimensional pole", <|
      "PoleStatus" -> If[AssociationQ[pole], Lookup[pole, "Status", ""], D2Text[pole]],
      "Details" -> If[AssociationQ[pole], Lookup[pole, "Preview", {}], {}]|>]
  ];
  residue = pole["Residue"];
  (* This is a strictly algebraic check with exact coefficients and symbolic
     masses/Yukawas; no Rationalize[] of approximate benchmark values. *)
  resNF1 = TimeConstrained[
    CheckAbort[Expand[D2ReduceNF1[residue]], $Aborted], 90, $Aborted];
  If[resNF1 === $Aborted, D2Fail[11, "NF=1 exact contraction timed out"]];
  remainingSums = Cases[resNF1, HoldPattern[Sum[___]], Infinity];
  remainingNF = Cases[resNF1,
    (s_Symbol /; D2Name[s] === "NF") :> D2Text[s], Infinity];
  remainingNFlavor = Cases[resNF1,
    (HoldPattern[Matchete`Index[label_, rep_]] /;
      D2Name[rep] === "NFlavor" && !IntegerQ[label]) :> D2Text[label], Infinity];
  If[remainingSums =!= {} || remainingNF =!= {} || remainingNFlavor =!= {},
    D2Fail[12, "Heavy-fermion flavour contraction remains incomplete", <|
      "RemainingSumCount" -> Length[remainingSums],
      "RemainingNFCount" -> Length[remainingNF],
      "RemainingNFlavorIndexCount" -> Length[remainingNFlavor]|>]
  ];
  zeroByExpand = TrueQ[resNF1 === 0];
  reduced = If[zeroByExpand, 0, TimeConstrained[
    CheckAbort[Quiet[Cancel[Together[resNF1]]], $Aborted], 90, $Aborted]];
  reductionAborted = (reduced === $Aborted);
  zeroByTogether = TrueQ[reduced === 0];
  If[reductionAborted,
    reduced = resNF1;
    zeroByTogether = False
  ];
  (* Do not call an expression with a residual pole renormalized. *)
  Export[residuePath, reduced, "WXF"];
  Export[residueTextPath, D2Text[reduced], "Text"];
  bench = If[FileExistsQ[benchmarkReportPath],
    Quiet @ Check[Import[benchmarkReportPath, "RawJSON"], <||>], <||>];
  If[!AssociationQ[bench], bench = <||>];
  status = If[zeroByExpand || zeroByTogether,
    "ExactNF1PoleCancellationVerified", "ExactNF1PoleCancellationNotEstablished"];
  report = <|
    "Status" -> status,
    "NoNewMatchPerformed" -> True,
    "SavedCandidateUnmodified" -> True,
    "NF" -> nf,
    "OriginalSimplePoleOccurrences" -> Lookup[pole, "PoleOccurrences", 0],
    "RawResidueTermCount" -> D2TermCount[residue],
    "AfterNF1ExpansionTermCount" -> D2TermCount[resNF1],
    "ReducedResidueTermCount" -> D2TermCount[reduced],
    "ExactZeroByExpand" -> zeroByExpand,
    "ExactZeroByTogether" -> zeroByTogether,
    "ExactPoleCancellationVerifiedForNF1" -> (zeroByExpand || zeroByTogether),
    "ReductionTimedOut" -> reductionAborted,
    "ResidualPreview" -> StringTake[D2Text[reduced], UpTo[1600]],
    "ResidualWXF" -> residuePath,
    "ResidualInputForm" -> residueTextPath,
    "PreviousNumericPoleMaxAbs_GeVinv" -> Lookup[bench, "C5PoleResidueMaxAbs_GeVinv", Missing["Unknown"]],
    "RenormalizationCertified" -> False,
    "PhysicalNormalizationIndependentlyCertified" -> False
  |>;
  Export[reportPath, D2JSONSafe[report], "RawJSON"];
  Print["[C5 pole] ", status, "; exact residual terms: ", D2TermCount[reduced],
    "; report: ", reportPath];
  Exit[0];
];

Exit[2];
