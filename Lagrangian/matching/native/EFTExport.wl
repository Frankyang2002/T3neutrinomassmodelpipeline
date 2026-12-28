(* ---------------------------------------------------------------------- *)

(* Intermediate-EFT diagnostics                                            *)

(* ---------------------------------------------------------------------- *)

ExpressionDiagnostics[expr_] := Module[
  {expanded, terms, held, byteCount, leafCount, fields, couplings},
  expanded = Quiet @ Check[Expand[expr], expr];
  terms = If[Head[expanded] === Plus, List @@ expanded, {expanded}];
  held = HoldComplete[expr];
  fields = DeleteDuplicates @ Cases[
    held,
    Field[name_, ___] :> ToString[Unevaluated[name], InputForm],
    Infinity
  ];
  couplings = DeleteDuplicates @ Cases[
    held,
    Coupling[name_, ___] :> ToString[Unevaluated[name], InputForm],
    Infinity
  ];
  <|
    "Head" -> ToString[Head[expr], InputForm],
    "TermCount" -> Length[terms],
    "LeafCount" -> Quiet @ Check[LeafCount[expr], Missing["Unavailable"]],
    "ByteCount" -> Quiet @ Check[ByteCount[expr], Missing["Unavailable"]],
    "Fields" -> fields,
    "Couplings" -> couplings
  |>
];

ExportExpressionDiagnostics[
  outputDirectory_String,
  modelLabel_String,
  level_Integer,
  result_Association
] := Module[
  {keys, payload, path},
  keys = {"RawEFT", "GreenEFT", "EOMEFT", "LoopEFT", "MatchedEFT"};
  payload = Association @ Map[
    Function[key,
      key -> If[
        KeyExistsQ[result, key],
        ExpressionDiagnostics[result[key]],
        <|"Missing" -> True|>
      ]
    ],
    keys
  ];
  path = FileNameJoin @ {
    outputDirectory,
    "debug",
    "sequential_stage_" <> ToString[level] <> "_expressions.json"
  };
  Quiet @ CreateDirectory[DirectoryName[path], CreateIntermediateDirectories -> True];
  Export[path, payload, "RawJSON"];
  path
];

(* ---------------------------------------------------------------------- *)

(* Intermediate-EFT export for later RGE construction                      *)

(* ---------------------------------------------------------------------- *)

ExportIntermediateEFTForRGE[
  outputDirectory_String,
  level_Integer,
  integratedFields_List,
  activeFields_List,
  treeEFT_,
  oneLoopCorrection_,
  compactEFT_
] := Module[
  {
    dataDirectory,
    prefix,
    treePath,
    loopPath,
    compactPath,
    metadataPath,
    wilsonSeedPath,
    quarticSeedPath,
    payload,
    expandedTree,
    treeTerms,
    wilsonTerms,
    scalarQuarticTerms,
    normalizeCGName,
    relevantCGNames,
    quarticCGNames,
    cgRegistry,
    quarticCGRegistry,
    wilsonSeed,
    quarticSeed
  },
  dataDirectory = FileNameJoin[{outputDirectory, "data"}];
  Quiet @ CreateDirectory[
    dataDirectory,
    CreateIntermediateDirectories -> True
  ];
  prefix = "eft" <> ToString[level] <> "_after_" <>
    StringRiffle[integratedFields, "_"];
  treePath = FileNameJoin[{
    dataDirectory,
    prefix <> "_tree_inputform.txt"
  }];
  loopPath = FileNameJoin[{
    dataDirectory,
    prefix <> "_one_loop_inputform.txt"
  }];
  compactPath = FileNameJoin[{
    dataDirectory,
    prefix <> "_compact_inputform.txt"
  }];
  metadataPath = FileNameJoin[{
    dataDirectory,
    prefix <> "_rge_export.json"
  }];
  wilsonSeedPath = FileNameJoin[{
    dataDirectory,
    prefix <> "_wilson_seed.json"
  }];
  quarticSeedPath = FileNameJoin[{
    dataDirectory,
    prefix <> "_scalar_quartic_seed.json"
  }];
  (* InputForm is intentionally used here rather than TeX.  The next RGE

     stage needs the exact Matchete symbolic structure: Field, CG, NCM,

     projectors, hbar, effective couplings, and all gauge-index data. *)
  Export[
    treePath,
    ToString[InputForm[treeEFT]],
    "Text"
  ];
  Export[
    loopPath,
    ToString[InputForm[oneLoopCorrection]],
    "Text"
  ];
  Export[
    compactPath,
    ToString[InputForm[compactEFT]],
    "Text"
  ];
  (* Export the exact tree-level Majorana-type psi^2 phi^2 sector together

     with every CG tensor it references.  This is the bridge to the Python

     WilsonTensorRGE tensor representation: Python should not infer SU(2)

     contractions from field dimensions alone. *)
  expandedTree = Expand[treeEFT];
  treeTerms = If[
    Head[expandedTree] === Plus,
    List @@ expandedTree,
    {expandedTree}
  ];
  (* Use the serialized InputForm for classification rather than matching

     Matchete's private-context symbols directly.  Objects such as Field,

     GammaCC and Proj can live in Matchete private contexts, so literal

     Mathematica patterns may silently miss valid operators. *)
  wilsonTerms = Select[
    treeTerms,
    Function[term,
      Module[{termText, scalarCount},
        termText = ToString[InputForm[term]];
        scalarCount =
          StringCount[termText, "Field[NewScalar1"] +
          StringCount[termText, "Field[NewScalar2"];
        StringContainsQ[termText, "GammaCC"] &&
        scalarCount === 2
      ]
    ]
  ];
  normalizeCGName[name_] := Replace[name, Bar[x_] :> x];
  relevantCGNames = DeleteDuplicates @ Cases[
    HoldComplete @@ wilsonTerms,
    CG[name_, ___] :> normalizeCGName[name],
    Infinity
  ];
  cgRegistry = DeleteCases[
    Map[
      Function[name,
        Module[{reps, tensor},
          reps = Quiet @ Check[
            Matchete`PackageScope`$CGproperties[name, Indices],
            $Failed
          ];
          tensor = Quiet @ Check[
            Matchete`CGManipulations`PackagePrivate`$CGtensors[name],
            $Failed
          ];
          If[
            reps === $Failed || tensor === $Failed ||
              MissingQ[reps] || MissingQ[tensor],
            Nothing,
            <|
              "Name" -> ToString[Unevaluated[name], InputForm],
              "RepsInputForm" -> ToString[InputForm[reps]],
              "TensorInputForm" -> ToString[InputForm[tensor]]
            |>
          ]
        ]
      ],
      relevantCGNames
    ],
    Nothing
  ];
  wilsonSeed = <|
    "Level" -> level,
    "IntegratedFields" -> integratedFields,
    "ActiveHeavyFields" -> activeFields,
    "TreeWilsonTermCount" -> Length[wilsonTerms],
    "TreeWilsonTerms" -> MapIndexed[
      Function[{term, position},
        <|
          "Index" -> First[position],
          "Chirality" -> Module[{termText = ToString[InputForm[term]]},
            Which[
              StringContainsQ[termText, "Proj[-1]"], "PL",
              StringContainsQ[termText, "Proj[1]"], "PR",
              True, "Unknown"
            ]
          ],
          "Scalar1Count" ->
            StringCount[ToString[InputForm[term]], "Field[NewScalar1"],
          "Scalar2Count" ->
            StringCount[ToString[InputForm[term]], "Field[NewScalar2"],
          "BarredScalar1Count" ->
            StringCount[
              ToString[InputForm[term]],
              "Bar[Field[NewScalar1"
            ],
          "BarredScalar2Count" ->
            StringCount[
              ToString[InputForm[term]],
              "Bar[Field[NewScalar2"
            ],
          "CGNames" -> (
            ToString[Unevaluated[#], InputForm] & /@
              DeleteDuplicates @ Cases[
                HoldComplete[term],
                CG[name_, ___] :> normalizeCGName[name],
                Infinity
              ]
          ),
          "TermInputForm" -> ToString[InputForm[term]]
        |>
      ],
      wilsonTerms
    ],
    "CGRegistry" -> cgRegistry
  |>;
  Export[wilsonSeedPath, wilsonSeed, "RawJSON"];
  Print[
    "  Intermediate EFT Wilson seed: ",
    Length[wilsonTerms],
    " tree-level psi^2 phi^2 term(s), ",
    Length[cgRegistry],
    " CG definition(s) -> ",
    wilsonSeedPath
  ];
  (* Export the complete renormalisable scalar-quartic sector in exact

     InputForm.  The Python RGE layer will convert these complex-field

     monomials into the fully symmetric real-scalar lambda_abcd tensor using



         V4 = (1/4!) lambda_abcd phi_a phi_b phi_c phi_d.



     Select structurally from the canonical tree EFT: exactly four scalar

     field factors, no fermion fields, and no derivatives.  This keeps all

     Higgs, S1, S2, portal, cross-scalar, and T3 loop-closing quartics without

     hard-coding a representation-dependent list of couplings. *)
  scalarQuarticTerms = Select[
    treeTerms,
    Function[term,
      Module[{termText, scalarCount},
        termText = ToString[InputForm[term]];
        scalarCount =
          StringCount[termText, "Field[H, Scalar"] +
          StringCount[termText, "Field[NewScalar1, Scalar"] +
          StringCount[termText, "Field[NewScalar2, Scalar"];
        scalarCount === 4 &&
        !StringContainsQ[termText, ", Fermion,"] &&
        !StringContainsQ[termText, "FieldStrength["] &&
        !StringContainsQ[termText, "GammaM["] &&
        !StringContainsQ[termText, "CovariantD["]
      ]
    ]
  ];
  quarticCGNames = DeleteDuplicates @ Cases[
    HoldComplete @@ scalarQuarticTerms,
    CG[name_, ___] :> normalizeCGName[name],
    Infinity
  ];
  quarticCGRegistry = DeleteCases[
    Map[
      Function[name,
        Module[{reps, tensor},
          reps = Quiet @ Check[
            Matchete`PackageScope`$CGproperties[name, Indices],
            $Failed
          ];
          tensor = Quiet @ Check[
            Matchete`CGManipulations`PackagePrivate`$CGtensors[name],
            $Failed
          ];
          If[
            reps === $Failed || tensor === $Failed ||
              MissingQ[reps] || MissingQ[tensor],
            Nothing,
            <|
              "Name" -> ToString[Unevaluated[name], InputForm],
              "RepsInputForm" -> ToString[InputForm[reps]],
              "TensorInputForm" -> ToString[InputForm[tensor]]
            |>
          ]
        ]
      ],
      quarticCGNames
    ],
    Nothing
  ];
  quarticSeed = <|
    "Level" -> level,
    "IntegratedFields" -> integratedFields,
    "ActiveHeavyFields" -> activeFields,
    "ScalarQuarticTermCount" -> Length[scalarQuarticTerms],
    "ScalarQuarticTerms" -> MapIndexed[
      Function[{term, position},
        Module[{termText, couplingNames},
          termText = ToString[InputForm[term]];
          couplingNames = DeleteDuplicates @ Cases[
            HoldComplete[term],
            coupling_[___] /;
              Head[Unevaluated[coupling]] === Symbol &&
              StringMatchQ[
                SymbolName[Unevaluated[coupling]],
                "lambda" ~~ ___ | "\\[Lambda]"
              ] :>
                SymbolName[Unevaluated[coupling]],
            Infinity
          ];
          <|
            "Index" -> First[position],
            "Couplings" -> couplingNames,
            "CGNames" -> (
              ToString[Unevaluated[#], InputForm] & /@
                DeleteDuplicates @ Cases[
                  HoldComplete[term],
                  CG[name_, ___] :> normalizeCGName[name],
                  Infinity
                ]
            ),
            "HiggsFieldCount" ->
              StringCount[termText, "Field[H, Scalar"],
            "Scalar1FieldCount" ->
              StringCount[termText, "Field[NewScalar1, Scalar"],
            "Scalar2FieldCount" ->
              StringCount[termText, "Field[NewScalar2, Scalar"],
            "TermInputForm" -> termText
          |>
        ]
      ],
      scalarQuarticTerms
    ],
    "CGRegistry" -> quarticCGRegistry
  |>;
  Export[quarticSeedPath, quarticSeed, "RawJSON"];
  Print[
    "  Intermediate EFT scalar-quartic seed: ",
    Length[scalarQuarticTerms],
    " tree-level scalar quartic term(s), ",
    Length[quarticCGRegistry],
    " CG definition(s) -> ",
    quarticSeedPath
  ];
  payload = <|
    "Level" -> level,
    "IntegratedFields" -> integratedFields,
    "ActiveHeavyFields" -> activeFields,
    "TreeFile" -> FileNameTake[treePath],
    "OneLoopFile" -> FileNameTake[loopPath],
    "CompactFile" -> FileNameTake[compactPath],
    "WilsonSeedFile" -> FileNameTake[wilsonSeedPath],
    "ScalarQuarticSeedFile" -> FileNameTake[quarticSeedPath],
    "TreeDiagnostics" -> ExpressionDiagnostics[treeEFT],
    "OneLoopDiagnostics" -> ExpressionDiagnostics[oneLoopCorrection],
    "CompactDiagnostics" -> ExpressionDiagnostics[compactEFT]
  |>;
  Export[metadataPath, payload, "RawJSON"];
  Print[
    "  Intermediate EFT RGE export: ",
    metadataPath
  ];
  <|
    "TreePath" -> treePath,
    "OneLoopPath" -> loopPath,
    "CompactPath" -> compactPath,
    "MetadataPath" -> metadataPath,
    "WilsonSeedPath" -> wilsonSeedPath,
    "ScalarQuarticSeedPath" -> quarticSeedPath
  |>
];


(* Exact basis-aware EFT1 inventory for split-real fields. The old ordinary
   exporter and its archived contracts are left intact. *)
ClearAll[T3NativeScalarSectors,T3NativeSectorCGNames,T3NativeSectorCGRegistry];
T3NativeScalarSectors[tree_, groups_List] := Module[{terms, names, wilson, quartics},
  names = Flatten[groups];
  terms = T3NativeExpandedTerms[tree];
  wilson = Select[terms, Function[term,
    StringContainsQ[ToString[term,InputForm],"GammaCC"] &&
    T3NativeFieldDegree[term,names] === 2]];
  quartics = Select[terms, Function[term, Module[{text = ToString[term,InputForm]},
    T3NativeFieldDegree[term,Prepend[names,"H"]] === 4 &&
    !AnyTrue[{", Fermion,", "FieldStrength[", "GammaM[", "CovariantD["},StringContainsQ[text,#]&]
  ]]];
  <|"Wilson"->wilson,"Quartics"->quartics|>
];
T3NativeSectorCGNames[terms_List] := DeleteDuplicates @ Cases[terms,
  CG[name_,___] :> Replace[name,Bar[x_] :> x],Infinity];
T3NativeSectorCGRegistry[terms_List] := Module[{names, records},
  names = T3NativeSectorCGNames[terms];
  records = Map[Function[name,Module[{reps,tensor},
    reps=Quiet@Check[Matchete`PackageScope`$CGproperties[name,Indices],$Failed];
    tensor=Quiet@Check[Matchete`CGManipulations`PackagePrivate`$CGtensors[name],$Failed];
    If[reps===$Failed || tensor===$Failed || MissingQ[reps] || MissingQ[tensor],
      Nothing,
      <|"Name"->ToString[name,InputForm],"RepsInputForm"->ToString[reps,InputForm],
        "TensorInputForm"->ToString[tensor,InputForm]|>]
  ]],names];
  If[Length[records] =!= Length[names],$Failed,records]
];
