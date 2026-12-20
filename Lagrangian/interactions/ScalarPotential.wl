(* Scalar-potential invariant basis and candidate construction for T3 models.
   Extracted from LagrangianBuilder.wl; physics behaviour is unchanged except
   for Hermitian phases of anti-Hermitian Higgs-scalar portal CG tensors. *)

(* All non-singlet irreps have one Matchete representation index regardless of
   their dimension. *)
ScalarNorm[which_Integer, d_Integer?Positive, i_] := If[
  d === 1,
  ScalarFieldValue[which, True] ScalarFieldValue[which, False],
  ScalarFieldValue[which, True, i] ScalarFieldValue[which, False, i]
];

ScalarSelf[which_, d_, coupling_] := Module[{i, j},
  coupling[]/2 ScalarNorm[which, d, i] ScalarNorm[which, d, j]
];

HiggsPortal[which_, d_, coupling_] := Module[{i, j},
  coupling[] Bar[H[i]] H[i] ScalarNorm[which, d, j]
];

CrossScalarPortal[d1_, d2_] := Module[{i, j},
  lambda12[] ScalarNorm[1, d1, i] ScalarNorm[2, d2, j]
];

(* Convert an invariant tensor to a flat vector so linear independence can be
   tested even when the SU(2) invariant is just the scalar 1. *)
TensorVector[tensor_] := If[
  ArrayDepth[tensor] === 0,
  {tensor},
  Flatten[Normal[tensor]]
];

(* Exchange two representation-index slots of an invariant tensor. *)
SwapTensorSlots[tensor_, first_Integer, second_Integer] := Module[{permutation},
  permutation = Range[ArrayDepth[tensor]];
  permutation[[{first, second}]] = permutation[[{second, first}]];
  Transpose[tensor, permutation]
];

(* Project an invariant tensor onto all requested identical-boson symmetric
   subspaces.  Each pair refers to positions after singlet slots are removed. *)
SymmetrizeTensorPairs[tensor_, pairs_List] := Fold[
  (#1 + SwapTensorSlots[#1, #2[[1]], #2[[2]]])/2 &,
  tensor,
  pairs
];

(* Keep a linearly independent basis from a list of invariant tensors. *)
IndependentTensorBasis[tensors_List] := Module[
  {selected = {}, vectors = {}, vector, newRank},
  Scan[
    Function[tensor,
      vector = TensorVector[tensor];
      newRank = MatrixRank[Append[vectors, vector]];
      If[newRank > Length[vectors],
        AppendTo[selected, tensor];
        AppendTo[vectors, vector];
      ];
    ],
    tensors
  ];
  selected
];

(* Return every physical SU(2) invariant tensor for a field structure.
   symmetricPairs is a list such as {{1,3},{2,4}} for
   S^\dagger S S^\dagger S. *)
PhysicalSU2InvariantBasis[
  dims_List,
  objectConjugated_List,
  symmetricPairs_: {},
  smPositions_: {}
] := Module[
  {keep, keptDims, keptConj, algebraReps, cgReps, tensors,
   positionMap, pairsAfterDrop, projected, basis},

  If[Length[dims] =!= Length[objectConjugated], Return[$Failed]];
  If[!AllTrue[dims, IntegerQ[#] && Positive[#] &], Return[$Failed]];
  Scan[EnsureBSMRepresentation, DeleteDuplicates[dims]];
  keep = Flatten@Position[dims, _?(# > 1 &)];
  keptDims = dims[[keep]];
  keptConj = objectConjugated[[keep]];
  If[keptDims === {},
    Return[
      <|
        "Basis" -> {1},
        "CGReps" -> {},
        "Keep" -> {},
        "RawCount" -> 1,
        "PhysicalCount" -> 1
      |>
    ]
  ];

  algebraReps = MapThread[
    Function[{d, conjugated},
      Module[{label = SU2DynkinLabel[d]},
        If[EvenQ[d] && TrueQ[conjugated], CRep[label], label]
      ]
    ],
    {keptDims, keptConj}
  ];

  cgReps = MapThread[
    Function[{originalPosition, d, conjugated},
      Module[{baseRep},
        baseRep = If[
          MemberQ[smPositions, originalPosition],
          SU2L[fund],
          BSMRepresentationName[d]
        ];
        If[EvenQ[d] && !TrueQ[conjugated], Bar[baseRep], baseRep]
      ]
    ],
    {keep, keptDims, keptConj}
  ];

  tensors = Check[InvariantTensors[SU[2], algebraReps], $Failed];
  If[tensors === $Failed || !ListQ[tensors] || tensors === {},
    Return[$Failed]
  ];
  positionMap = AssociationThread[keep -> Range[Length[keep]]];
  pairsAfterDrop = Cases[
    symmetricPairs,
    {first_Integer, second_Integer} /;
      KeyExistsQ[positionMap, first] &&
      KeyExistsQ[positionMap, second] :>
        {positionMap[first], positionMap[second]}
  ];
  projected = SymmetrizeTensorPairs[#, pairsAfterDrop] & /@ tensors;
  basis = IndependentTensorBasis[projected];
  If[basis === {}, Return[$Failed]];
  <|
    "Basis" -> basis,
    "CGReps" -> cgReps,
    "Keep" -> keep,
    "RawCount" -> Length[tensors],
    "PhysicalCount" -> Length[basis]
  |>
];

(* Define a dynamically named real Matchete coupling. *)
DefineDynamicRealCoupling[coupling_Symbol] := Module[{defined},
  defined = Check[
    Apply[DefineCoupling, {coupling, SelfConjugate -> True}];
    coupling,
    $Failed
  ];
  defined
];

(* Define one CG tensor and one independent coupling for every physical
   invariant in a scalar-potential field structure. *)
DefineSU2InvariantFamily[
  cgBase_String,
  couplingBase_String,
  dims_List,
  objectConjugated_List,
  symmetricPairs_: {},
  smPositions_: {}
] := Module[
  {data, basis, cgReps, keep, cgNames, couplings, cgName, couplingName,
   cgDefined, couplingDefined},

  data = PhysicalSU2InvariantBasis[
    dims,
    objectConjugated,
    symmetricPairs,
    smPositions
  ];
  If[data === $Failed, Return[$Failed]];
  basis = data["Basis"];
  cgReps = data["CGReps"];
  keep = data["Keep"];

  cgNames = Table[
    If[cgReps === {},
      None,
      cgName = Symbol[cgBase <> "Inv" <> ToString[index]];
      cgDefined = Check[
        Apply[DefineCG, {cgName, cgReps, basis[[index]]}];
        cgName,
        $Failed
      ];
      If[cgDefined === $Failed, Return[$Failed]];
      cgName
    ],
    {index, Length[basis]}
  ];

  couplings = Table[
    couplingName = Symbol[couplingBase <> "Inv" <> ToString[index]];
    couplingDefined = DefineDynamicRealCoupling[couplingName];
    If[couplingDefined === $Failed, Return[$Failed]];
    couplingName,
    {index, Length[basis]}
  ];

  Print[
    "  ", couplingBase,
    ": raw SU(2) invariants=", data["RawCount"],
    ", physical invariants=", data["PhysicalCount"]
  ];

  <|
    "CGs" -> cgNames,
    "Couplings" -> couplings,
    "Keep" -> keep,
    "Count" -> Length[basis]
  |>
];

(* Return a scalar field with or without its SU(2) index. *)
ScalarPotentialFieldValue[
  which_Integer,
  conjugated_,
  d_Integer?Positive,
  index_
] := If[
  d === 1,
  ScalarFieldValue[which, conjugated],
  ScalarFieldValue[which, conjugated, index]
];

(* Build all independent (S^\dagger S)(S^\dagger S) contractions. *)
BuildScalarSelfInvariantCandidates[
  which_Integer,
  d_Integer?Positive] := Module[
  {family, indices, labels, cg, coupling, fieldProduct, baseName},
  baseName = "lambdaS" <> ToString[which];
  family = DefineSU2InvariantFamily[
    "T3Scalar" <> ToString[which] <> "SelfCG",
    baseName,
    {d, d, d, d},
    {True, False, True, False},
    {{1, 3}, {2, 4}},
    {}
  ];
  If[family === $Failed, Return[{}]];
  Table[
    indices = Array[Unique["s"] &, 4];
    labels = indices[[family["Keep"]]];
    cg = family["CGs"][[invariant]];
    coupling = family["Couplings"][[invariant]];
    fieldProduct =
      ScalarPotentialFieldValue[which, True, d, indices[[1]]] *
      ScalarPotentialFieldValue[which, False, d, indices[[2]]] *
      ScalarPotentialFieldValue[which, True, d, indices[[3]]] *
      ScalarPotentialFieldValue[which, False, d, indices[[4]]];
    <|
      "Name" -> "Scalar" <> ToString[which] <> "SelfInv" <> ToString[invariant],
      "Class" -> "ScalarSelf",
      "Expression" ->
        coupling[]/2 fieldProduct If[cg === None, 1, CG[cg, labels]]
    |>,
    {invariant, family["Count"]}
  ]
];

(* Fix a real portal coupling's Hermitian phase using the actual Matchete CG.
   For rank-4 tensors, the Hermitian-conjugate map swaps the H/Hdag and S/Sdag
   indices: T^HC_{ijab} = Conjugate[T_{ji ba}]. For scalar singlets only the
   Higgs pair is present. An anti-Hermitian basis tensor needs an explicit I
   inside PlusHc; otherwise the physical operator is projected to zero.
   Fail closed on a mixed-Hermiticity CG rather than dropping a structure. *)
T3HiggsPortalHermitianPhase[cg_, d_Integer?Positive] := Module[
  {tensor, hc, dims, perm, norm, herm, anti, maxAbs},
  If[cg === None, Return[1]];
  tensor = Quiet @ Check[
    Matchete`CGManipulations`PackagePrivate`$CGtensors[cg], $Failed];
  If[tensor === $Failed || Head[tensor] === Missing,
    Print["ERROR: unavailable portal CG tensor: ", cg]; Return[$Failed]
  ];
  tensor = Normal[tensor];
  dims = Dimensions[tensor];
  If[dims =!= If[d === 1, {2, 2}, {2, 2, d, d}],
    Print["ERROR: unexpected portal CG dimensions: ", cg, " ", dims];
    Return[$Failed]
  ];
  perm = If[d === 1, {2, 1}, {2, 1, 4, 3}];
  hc = Conjugate[Transpose[tensor, perm]];
  maxAbs[expr_] := N[Max[Abs[Flatten[N[expr, 25]]]], 16];
  norm = maxAbs[tensor];
  If[!TrueQ[norm > 10^-12],
    Print["ERROR: zero portal CG tensor: ", cg]; Return[$Failed]
  ];
  herm = maxAbs[tensor - hc];
  anti = maxAbs[tensor + hc];
  Which[
    TrueQ[herm < 10^-10 norm], 1,
    TrueQ[anti < 10^-10 norm], I,
    True,
      Print["ERROR: portal CG is neither Hermitian nor anti-Hermitian: ",
        cg, " hermResidual=", herm, " antiResidual=", anti];
      $Failed
  ]
];

(* Build all independent (H^\dagger H)(S^\dagger S) contractions. *)
BuildHiggsPortalInvariantCandidates[
  which_Integer,
  d_Integer?Positive] := Module[
  {family, indices, labels, cg, coupling, fieldProduct, baseName, phase,
   results = {}},
  baseName = "lambdaH" <> ToString[which];
  family = DefineSU2InvariantFamily[
    "T3HiggsPortal" <> ToString[which] <> "CG",
    baseName,
    {2, 2, d, d},
    {True, False, True, False},
    {},
    {1, 2}
  ];
  If[family === $Failed, Return[$Failed]];
  Do[
    indices = Array[Unique["p"] &, 4];
    labels = indices[[family["Keep"]]];
    cg = family["CGs"][[invariant]];
    coupling = family["Couplings"][[invariant]];
    phase = T3HiggsPortalHermitianPhase[cg, d];
    If[phase === $Failed, Return[$Failed]];
    If[phase === I,
      Print["  ", baseName, "Inv", invariant,
        ": anti-Hermitian CG; using I inside PlusHc"]
    ];
    fieldProduct =
      Bar[H[indices[[1]]]] H[indices[[2]]] *
      ScalarPotentialFieldValue[which, True, d, indices[[3]]] *
      ScalarPotentialFieldValue[which, False, d, indices[[4]]];
    AppendTo[results,
      <|
        "Name" -> "HiggsPortal" <> ToString[which] <> "Inv" <> ToString[invariant],
        "Class" -> "Portal",
        "Expression" ->
          1/2 PlusHc[
            phase coupling[] fieldProduct If[cg === None, 1, CG[cg, labels]]
          ]
      |>
    ],
    {invariant, family["Count"]}
  ];
  results
];

(* Build all independent (S1^\dagger S1)(S2^\dagger S2) contractions. *)
BuildCrossScalarInvariantCandidates[
  d1_Integer?Positive,
  d2_Integer?Positive] := Module[
  {family, indices, labels, cg, coupling, fieldProduct},
  family = DefineSU2InvariantFamily[
    "T3CrossScalarCG",
    "lambda12",
    {d1, d1, d2, d2},
    {True, False, True, False},
    {},
    {}
  ];
  If[family === $Failed, Return[{}]];
  Table[
    indices = Array[Unique["c"] &, 4];
    labels = indices[[family["Keep"]]];
    cg = family["CGs"][[invariant]];
    coupling = family["Couplings"][[invariant]];
    fieldProduct =
      ScalarPotentialFieldValue[1, True, d1, indices[[1]]] *
      ScalarPotentialFieldValue[1, False, d1, indices[[2]]] *
      ScalarPotentialFieldValue[2, True, d2, indices[[3]]] *
      ScalarPotentialFieldValue[2, False, d2, indices[[4]]];
    <|
      "Name" -> "ScalarCrossPortalInv" <> ToString[invariant],
      "Class" -> "Portal",
      "Expression" ->
        coupling[] fieldProduct If[cg === None, 1, CG[cg, labels]]
    |>,
    {invariant, family["Count"]}
  ]
];

(* Build the complete scalar-potential invariant basis for the two T3 scalars. *)
BuildGeneralScalarPotentialCandidates[model_Association] := Module[{d1, d2},
  d1 = model["Scalar1", "SU2"];
  d2 = model["Scalar2", "SU2"];
  Join[
    BuildScalarSelfInvariantCandidates[1, d1],
    BuildScalarSelfInvariantCandidates[2, d2],
    BuildHiggsPortalInvariantCandidates[1, d1],
    BuildHiggsPortalInvariantCandidates[2, d2],
    BuildCrossScalarInvariantCandidates[d1, d2]
  ]
];

(* Experimental extension of the ordinary T3 scalar operator basis.

   Scalar species are ordered H, Hdag, S1, S1dag, S2, S2dag.
   All extra degree-four, gauge- and Z2-invariant monomials are considered.
   Hermitian-conjugate pairs are counted once and given a complex coupling.
   The pre-existing scalar structures and the T3 topology coupling are not
   redefined.  Distinct SU(2) contractions are projected onto the fully
   symmetric bosonic tensor space BEFORE testing independence.

   Only quartic interactions can currently be included in the UV Lagrangian.
   Quadratic mixing terms are catalogued, but are deliberately NOT inserted
   into the diagonal-mass Matchete/RGBeta/matching pipeline.

   Opt in for a Matchete matching experiment by setting the environment
   variable T3_EXPERIMENTAL_GENERAL_QUARTICS=1 before running RunModel.wl.
   This flag does NOT extend RGBeta or the downstream numerical boundary data.
*)

ClearAll[
  T3ExtendedSpecies,
  T3ExtendedConjugateCounts,
  T3ExtendedCanonicalCounts,
  T3ExtendedStructureKey,
  T3ExtendedSpeciesList,
  T3ExtendedSpeciesHypercharges2,
  T3ExtendedAllowedStructureQ,
  T3ExtendedCandidateStructures,
  T3ExtendedBaselineQuartics,
  T3ExtendedBaselineQuadratics,
  T3ExtendedExtraQuarticStructures,
  T3ExtendedVerifiedStructureCount,
  T3ExtendedStructureExpectedMultiplicities,
  T3ExtendedExtraQuadraticStructures,
  T3ExtendedFieldDimensions,
  T3ExtendedFieldConjugatedQ,
  T3ExtendedFieldValue,
  T3ExtendedSymmetrizeGroup,
  T3ExtendedBosonicTensorBasis,
  T3ExtendedDefineComplexFamily,
  T3ExtendedBuildCandidates,
  T3ExtendedBuildExtraQuarticCandidates,
  T3ExtendedDescribeQuadraticOperators,
  T3ExperimentalGeneralQuarticsQ
];

T3ExtendedSpecies = {"H", "Hdag", "S1", "S1dag", "S2", "S2dag"};

T3ExtendedConjugateCounts[counts_List] := counts[[{2, 1, 4, 3, 6, 5}]];

T3ExtendedCanonicalCounts[counts_List] := First @ Sort[{
  counts, T3ExtendedConjugateCounts[counts]
}];

T3ExtendedStructureKey[counts_List] := StringRiffle[ToString /@ counts, "_"];

T3ExtendedSpeciesList[counts_List] := Flatten @ MapThread[
  ConstantArray,
  {T3ExtendedSpecies, counts}
];

(* Twice the hypercharges; all coefficients are integers for T3 alpha. *)
T3ExtendedSpeciesHypercharges2[model_Association] := With[
  {y1 = 2 model["Scalar1", "Y"], y2 = 2 model["Scalar2", "Y"]},
  {1, -1, y1, -y1, y2, -y2}
];

T3ExtendedAllowedStructureQ[
  model_Association, counts_List, degree_Integer
] := TrueQ[
  Length[counts] === 6 &&
  Total[counts] === degree &&
  AllTrue[counts, IntegerQ[#] && NonNegative[#] &] &&
  EvenQ[Total[counts[[3 ;; 6]]]] &&
  Total[counts T3ExtendedSpeciesHypercharges2[model]] === 0 &&
  (* At least one BSM scalar is needed. SM-only terms belong to LoadModel["SM"]. *)
  Total[counts[[3 ;; 6]]] > 0
];

T3ExtendedCandidateStructures[model_Association, degree_Integer] :=
  Sort @ DeleteDuplicates @ (
    T3ExtendedCanonicalCounts /@
    Select[
      Tuples[Range[0, degree], 6],
      T3ExtendedAllowedStructureQ[model, #, degree] &
    ]
  );

(* The pre-existing generator includes all physical contractions of the
   following monomials.  H-only is supplied by the Standard Model, while
   H H S1 S2dag is handled by BuildT3MixingCandidates. *)
T3ExtendedBaselineQuartics = (
  T3ExtendedCanonicalCounts /@ {
    {0, 0, 2, 2, 0, 0},
    {0, 0, 0, 0, 2, 2},
    {1, 1, 1, 1, 0, 0},
    {1, 1, 0, 0, 1, 1},
    {0, 0, 1, 1, 1, 1},
    {2, 0, 1, 0, 0, 1}
  }
);

T3ExtendedBaselineQuadratics = (
  T3ExtendedCanonicalCounts /@ {
    {0, 0, 1, 1, 0, 0},
    {0, 0, 0, 0, 1, 1}
  }
);

(* The SU(2) singlet multiplicity is the weight-zero multiplicity minus
   the weight-two multiplicity (weights in units of twice T3).
   Count each symmetric-power weight multiset once. Shift weights to
   nonnegative powers of z and remove the total shift at extraction.
   The independently generated 16-model fixture lives in validation only. *)
ClearAll[T3ExtendedSymmetricWeightSeries,T3ExtendedSingletMultiplicity,
  T3ExtendedComputedQuarticEntries];
T3ExtendedSymmetricWeightSeries[dim_Integer,degree_Integer,z_] :=
  If[degree===0,1,Total[(z^(2 Total[#]-2 degree)& /@
    Select[Tuples[Range[dim],degree],OrderedQ])]];
T3ExtendedSingletMultiplicity[model_Association,counts_List] := Module[
  {dims,z,shift,poly},
  dims=T3ExtendedFieldDimensions[model,T3ExtendedSpecies];
  shift=Total[counts (dims-1)];
  poly=Expand[Times@@MapThread[T3ExtendedSymmetricWeightSeries[#1,#2,z]&,
    {dims,counts}]];
  Coefficient[poly,z,shift]-Coefficient[poly,z,shift+2]
];
T3ExtendedComputedQuarticEntries[model_Association] := Select[
  {#,T3ExtendedSingletMultiplicity[model,#]}& /@
    Complement[T3ExtendedCandidateStructures[model,4],T3ExtendedBaselineQuartics],
  Last[#]>0&
];
T3ExtendedExtraQuarticStructures[model_Association] :=
  First /@ T3ExtendedComputedQuarticEntries[model];

(* Retain the established public accessor name; the expected count is now
   obtained independently of the Matchete tensor construction, not a table. *)
T3ExtendedVerifiedStructureCount[model_Association] :=
  Total[Last /@ T3ExtendedComputedQuarticEntries[model]];
T3ExtendedStructureExpectedMultiplicities[model_Association] := Module[
  {entries=T3ExtendedComputedQuarticEntries[model]},
  AssociationThread[T3ExtendedStructureKey /@ (First /@ entries),
    Last /@ entries]
];

T3ExtendedExtraQuadraticStructures[model_Association] := Complement[
  T3ExtendedCandidateStructures[model, 2],
  T3ExtendedBaselineQuadratics
];

T3ExtendedFieldDimensions[model_Association, names_List] := Replace[
  names,
  {
    "H" | "Hdag" -> 2,
    "S1" | "S1dag" -> model["Scalar1", "SU2"],
    "S2" | "S2dag" -> model["Scalar2", "SU2"]
  },
  {1}
];

T3ExtendedFieldConjugatedQ[name_String] := StringEndsQ[name, "dag"];

T3ExtendedFieldValue[
  name_String, d_Integer?Positive, index_
] := Switch[
  name,
  "H", H[index],
  "Hdag", Bar[H[index]],
  "S1", ScalarPotentialFieldValue[1, False, d, index],
  "S1dag", ScalarPotentialFieldValue[1, True, d, index],
  "S2", ScalarPotentialFieldValue[2, False, d, index],
  "S2dag", ScalarPotentialFieldValue[2, True, d, index]
];

(* Average over the FULL symmetric group of an identical boson species.
   Successive pairwise projections do not suffice for three or four fields. *)
T3ExtendedSymmetrizeGroup[tensor_, positions_List] := Module[
  {rank = ArrayDepth[tensor], permutations},
  If[Length[positions] < 2, Return[tensor]];
  permutations = Permutations[positions];
  Total[
    (Transpose[
      tensor,
      ReplacePart[Range[rank], Thread[positions -> #]]
    ] &) /@ permutations
  ] / Length[permutations]
];

(* Use the existing Matchete/SU(2) invariant construction, then project
   completely onto Sym^n(R) for EACH repeated field species. *)
T3ExtendedBosonicTensorBasis[model_Association, names_List] := Module[
  {dims, isBar, base, keep, originalGroups, positionMap, groups, basis},

  dims = T3ExtendedFieldDimensions[model, names];
  isBar = T3ExtendedFieldConjugatedQ /@ names;

  base = PhysicalSU2InvariantBasis[
    dims,
    isBar,
    {},
    Flatten @ Position[names, "H" | "Hdag"]
  ];
  If[base === $Failed, Return[$Failed]];

  keep = base["Keep"];
  positionMap = AssociationThread[keep -> Range[Length[keep]]];
  originalGroups = Select[
    GatherBy[Range[Length[names]], names[[#]] &],
    Length[#] > 1 &
  ];
  groups = Select[
    (Lookup[positionMap, Intersection[keep, #]] &) /@ originalGroups,
    Length[#] > 1 &
  ];

  basis = IndependentTensorBasis[
    Fold[T3ExtendedSymmetrizeGroup[#1, #2] &, #, groups] & /@
      base["Basis"]
  ];

  If[basis === {}, Return[$Failed]];
  Association[base, "Basis" -> basis, "PhysicalCount" -> Length[basis]]
];

(* This function registers independent COMPLEX couplings for monomials that
   are distinct from their own Hermitian conjugates.  Every extra quartic
   structure in the current 16 supported ordinary models has this property. *)
T3ExtendedDefineComplexFamily[
  data_Association, counts_List, prefix_String
] := Module[
  {basis, cgReps, cgNames = {}, couplings = {}, cg, coupling, key},

  basis = data["Basis"];
  cgReps = data["CGReps"];
  key = StringJoin[ToString /@ counts];

  Do[
    If[cgReps === {},
      AppendTo[cgNames, None],
      cg = Symbol["T3ExtraCG" <> prefix <> key <> "I" <> ToString[i]];
      If[Check[DefineCG[cg, cgReps, basis[[i]]]; True, $Failed] === $Failed,
        Return[$Failed]
      ];
      AppendTo[cgNames, cg]
    ];

    coupling = Symbol["lambdaT3Extra" <> prefix <> key <> "I" <> ToString[i]];
    If[Check[DefineCoupling[coupling, SelfConjugate -> False]; True, $Failed] === $Failed,
      Return[$Failed]
    ];
    AppendTo[couplings, coupling],
    {i, Length[basis]}
  ];

  <|"CGs" -> cgNames, "Couplings" -> couplings|>
];

(* Do not silently drop structures if any SU(2) basis or Matchete coupling
   definition fails. An incomplete basis is a failed audit, not a successful
   audit with fewer operators. *)
T3ExtendedBuildCandidates[
  model_Association, degree_Integer, structures_List
] := Module[
  {results = {}, counts, names, data, family, dims, indices, labels,
   product, cg, coupling, contribution, prefix, multiplicities, expected},

  multiplicities = If[degree === 4,
    T3ExtendedStructureExpectedMultiplicities[model], Missing["NotQuartic"]
  ];
  prefix = If[degree === 4, "Q", "M"];

  Do[
    counts = structures[[structureIndex]];
    If[counts === T3ExtendedConjugateCounts[counts],
      Print["ERROR: extra self-adjoint scalar structure needs a real-coupling basis: ", counts];
      Return[$Failed]
    ];

    names = T3ExtendedSpeciesList[counts];
    dims = T3ExtendedFieldDimensions[model, names];
    data = T3ExtendedBosonicTensorBasis[model, names];
    If[data === $Failed,
      Print["ERROR: SU(2) invariant basis failed for ", names];
      Return[$Failed]
    ];

    expected = If[AssociationQ[multiplicities],
      Lookup[multiplicities, T3ExtendedStructureKey[counts], Missing["UnknownStructure"]],
      Missing["Uncertified"]
    ];
    If[IntegerQ[expected] && data["PhysicalCount"] =!= expected,
      Print["ERROR: expected ", expected, " SU(2) singlet(s) for ", names,
        ", but Matchete constructed ", data["PhysicalCount"]];
      Return[$Failed]
    ];
    Print["General scalar structure ", names,
      ": SU(2) singlets=", data["PhysicalCount"],
      ", expected=", expected];

    family = T3ExtendedDefineComplexFamily[data, counts, prefix];
    If[family === $Failed,
      Print["ERROR: CG or coupling registration failed for ", names];
      Return[$Failed]
    ];

    indices = Array[Unique["t3extra"] &, degree];
    labels = indices[[data["Keep"]]];
    product = Times @@ MapThread[
      T3ExtendedFieldValue,
      {names, dims, indices}
    ];

    Do[
      cg = family["CGs"][[i]];
      coupling = family["Couplings"][[i]];
      contribution = coupling[] product If[cg === None, 1, CG[cg, labels]];
      AppendTo[results,
        <|
          "Name" -> "T3Extra" <> prefix <> "_" <>
            T3ExtendedStructureKey[counts] <> "_" <> ToString[i],
          "Class" -> If[degree === 4, "ExtraQuartic", "ExtraQuadratic"],
          "Expression" -> PlusHc[contribution],
          "Counts" -> counts
        |>
      ],
      {i, data["PhysicalCount"]}
    ],
    {structureIndex, Length[structures]}
  ];

  results
];

T3ExtendedBuildExtraQuarticCandidates[model_Association] := Module[
  {candidates, expected},
  candidates = T3ExtendedBuildCandidates[
    model, 4, T3ExtendedExtraQuarticStructures[model]
  ];
  If[!ListQ[candidates], Return[$Failed]];
  expected = T3ExtendedVerifiedStructureCount[model];
  If[IntegerQ[expected] && Length[candidates] =!= expected,
    Print["ERROR: incomplete scalar-quartic model: generated ",
      Length[candidates], " candidates, expected ", expected,
      " from exact SU(2) weight enumeration."];
    Return[$Failed]
  ];
  candidates
];

(* Catalogue only: these terms need a non-diagonal mass treatment before
   they can be enabled in a production Lagrangian.  No Matchete couplings
   are registered by this reporting function. *)
T3ExtendedDescribeQuadraticOperators[model_Association] := Module[
  {counts, names, data},
  Cases[
    Table[
      names = T3ExtendedSpeciesList[counts];
      data = T3ExtendedBosonicTensorBasis[model, names];
      If[data === $Failed,
        Nothing,
        <|
          "Structure" -> names,
          "Counts" -> counts,
          "IndependentComplexCouplings" -> data["PhysicalCount"]
        |>
      ],
      {counts, T3ExtendedExtraQuadraticStructures[model]}
    ],
    _Association
  ]
];

T3ExperimentalGeneralQuarticsQ[] :=
  Environment["T3_EXPERIMENTAL_GENERAL_QUARTICS"] === "1";
