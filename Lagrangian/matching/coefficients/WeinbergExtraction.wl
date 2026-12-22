(* ---------------------------------------------------------------------- *)

(* Weinberg-operator extraction                                            *)

(* ---------------------------------------------------------------------- *)



ClearAll[

  InternalHeadName,

  InternalSymbolName,

  MatcheteFieldName,

  CountMatcheteField,

  ContainsNamedSymbolQ,

  ContainsProjectorQ,

  BarredMatcheteFieldQ,

  WeinbergLHHTermQ,

  ExtractWeinbergTerms,

  StripWeinbergOperatorStructure,

  CompactWeinbergCoefficient,

  T3ThreeMassLoopExpanded,

  CanonicalWeinbergCoefficient,

  WeinbergOperatorConvention,

  ExtractWeinbergCoefficient

];



InternalHeadName[x_] := Quiet@Check[

  SymbolName[Unevaluated[Head[x]]],

  ToString[Unevaluated[Head[x]], InputForm]

];



InternalSymbolName[x_Symbol] := SymbolName[Unevaluated[x]];

InternalSymbolName[x_] := ToString[Unevaluated[x], InputForm];



MatcheteFieldName[field_] := Module[{args},

  If[InternalHeadName[Unevaluated[field]] =!= "Field", Return[""]];

  args = List @@ Unevaluated[field];

  If[args === {}, "", InternalSymbolName[args[[1]]]]

];



CountMatcheteField[expr_, name_String] := Count[

  Unevaluated[expr],

  object_ /; InternalHeadName[Unevaluated[object]] === "Field" &&

    MatcheteFieldName[Unevaluated[object]] === name,

  Infinity

];



ContainsNamedSymbolQ[expr_, name_String] := !FreeQ[

  Unevaluated[expr],

  symbol_Symbol /; InternalSymbolName[Unevaluated[symbol]] === name,

  Infinity

];



ContainsProjectorQ[expr_, chirality_Integer] := !FreeQ[

  Unevaluated[expr],

  object_ /; InternalHeadName[Unevaluated[object]] === "Proj" &&

    Quiet@Check[(List @@ Unevaluated[object]) === {chirality}, False],

  Infinity

];



BarredMatcheteFieldQ[object_, name_String] := Module[{args, inner},

  If[InternalHeadName[Unevaluated[object]] =!= "Bar", Return[False]];

  args = List @@ Unevaluated[object];

  If[Length[args] =!= 1, Return[False]];



  inner = args[[1]];

  InternalHeadName[Unevaluated[inner]] === "Field" &&

    MatcheteFieldName[Unevaluated[inner]] === name

];



(* GammaCC is the marker for the Weinberg operator. *)

WeinbergLHHTermQ[term_] := !FreeQ[Unevaluated[term], GammaCC];



(*

1. We find all terms with GammaCC and thats it

*)

ExtractWeinbergTerms[eft_] := Module[{expanded, terms},

  expanded = Expand[eft];



  (* Get Weinberg Terms based on the prefactor with Times[] with GammaCC*)

  terms = DeleteDuplicates @ Cases[

    expanded,

    term_Times /; !FreeQ[term, GammaCC],

    Infinity

  ];



  (* If Times[] doesnt exist we look for NCM (non commutative multiplication chain) instead which should have GammaCC *)

  If[terms === {} && !FreeQ[expanded, GammaCC],

    terms = DeleteDuplicates @ Cases[

      expanded,

      chain_NCM /; !FreeQ[chain, GammaCC],

      Infinity

    ]

  ];



  terms

];



(* Strip only the universal LLHH structure; retain the physical prefactor. *)

StripWeinbergOperatorStructure[term_] := Module[{stripped},

  stripped = term /. {

    chain_NCM /; !FreeQ[chain, GammaCC] :> 1,

    Field[H, Scalar, inds_, derivs_] :> 1,

    CG[___] :> 1

  };



  Quiet@Check[Simplify[Expand[stripped]], stripped]

];



(*&#x20;

Combine all non conjugated term prefactors into a compact C5 expression.

So A*LLHH + B*LLHH + C*LLHH -> A+B+C

 *)

CompactWeinbergCoefficient[terms_List] := Module[{pieces, combined},

  If[terms === {}, Return[Missing["NoHolomorphicTerms"]]];



  pieces = StripWeinbergOperatorStructure /@ terms;

  combined = Total[pieces];



  Quiet@Check[

    FactorTerms[Cancel[Together[combined]]],

    Simplify[combined]

  ]

];





(*

  Standard finite three-propagator mass function for the common-threshold

  T3 one-loop diagram.  The arguments are squared masses.  This helper is

  deliberately kept separate from the raw Matchete coefficient: it is only

  used to recognise and present the result compactly.

*)

T3ThreeMassLoopExpanded[a_, b_, c_] :=

  (a*b*Log[a/b] - a*c*Log[a/c] - b*c*Log[a/b] + b*c*Log[a/c]) /

  ((a - b)*(a - c)*(b - c));



(*

  We report the Weinberg operator in the symmetric convention



    L_EFT ⊃ (1/2) C5^(ij) O_ij + h.c.,

    O_ij = (L_i^T C eps H) (H^T eps L_j),



  with C5^(ij) = C5^(ji).  Matchete's ordered coefficient A5 is therefore

  converted at the reporting level through C5^(ij) = A5^(ij) + A5^(ji).

  The exact Matchete expression is

  retained as "Coefficient".  "CanonicalCoefficient" is display metadata:

  whenever the coefficient contains the standard finite T3 three-mass loop

  function, replace only that mass function by T3LoopI[MF^2,MS1^2,MS2^2].

*)

WeinbergOperatorConvention[] :=

  "L_EFT superset (1/2) C5^(ij) O_ij + h.c., with O_ij = (L_i^T C eps H)(H^T eps L_j) and symmetric C5; the ordered Matchete coefficient A5 is mapped by C5^(ij) = A5^(ij) + A5^(ji).";



CanonicalWeinbergCoefficient[coefficient_] := Module[

  {mf, ms1, ms2, loopExpanded, ratio, check},



  If[MissingQ[coefficient] || coefficient === 0, Return[coefficient]];



  mf = Coupling[MF, {}, 0];

  ms1 = Coupling[MS1, {}, 0];

  ms2 = Coupling[MS2, {}, 0];

  loopExpanded = T3ThreeMassLoopExpanded[mf^2, ms1^2, ms2^2];



  ratio = Quiet@Check[

    FactorTerms[Cancel[Together[coefficient/loopExpanded]]],

    $Failed

  ];



  If[ratio === $Failed, Return[coefficient]];



  check = Quiet@Check[

    Simplify[Together[coefficient - ratio*loopExpanded]],

    $Failed

  ];



  If[TrueQ[check === 0],

    ratio*T3LoopI[mf^2, ms1^2, ms2^2],

    coefficient

  ]

];



(*

1. Check for existence of coefficient

2. Use ExtractWeinbergTerms to get our Weinberg terms

3. Sort our terms into holomorphic and conjugate terms

4. We use CompactWeinbergCoefficient to get our coefficient

5. We return a report on this

*)

ExtractWeinbergCoefficient[eft_] := Module[

  {

    present,

    terms,

    holomorphicTerms,

    conjugateTerms,

    sector,

    holomorphicSector,

    coefficient,

    canonicalCoefficient,

    status

  },



  (* Check if weinberg charged conjugated gamma is present in eft *)

  present = !FreeQ[eft, GammaCC];



  If[!TrueQ[present],

    Return[<|

      "Status" -> "NotFound",

      "Present" -> False,

      "TermCount" -> 0,

      "Terms" -> {},

      "Sector" -> 0,

      "Coefficient" -> 0

    |>]

  ];



  (* Gets all Weinberg terms *)

  terms = ExtractWeinbergTerms[eft];



  If[terms === {},

    Return[<|

      "Status" -> "PresentIsolationPending",

      "Present" -> True,

      "TermCount" -> 0,

      "Terms" -> {},

      "Sector" -> 0,

      "Coefficient" -> Missing["PendingCanonicalisation"]

    |>]

  ];



  sector = Simplify[Expand[Total[terms]]];



  (* C5 uses the P_L LLHH sector, we look at holomorphic terms;

   keep P_R only as the Hermitian-conjugate audit. *)

  holomorphicTerms = Select[terms, !FreeQ[#, Proj[-1]] &];

  conjugateTerms = Select[terms, !FreeQ[#, Proj[1]] &];



  If[holomorphicTerms === {},

    Return[<|

      "Status" -> "PresentHolomorphicIsolationPending",

      "Present" -> True,

      "TermCount" -> Length[terms],

      "HolomorphicTermCount" -> 0,

      "ConjugateTermCount" -> Length[conjugateTerms],

      "Terms" -> terms,

      "HolomorphicTerms" -> {},

      "ConjugateTerms" -> conjugateTerms,

      "Sector" -> sector,

      "HolomorphicSector" -> 0,

      "Coefficient" -> Missing["PendingCanonicalisation"]

    |>]

  ];



  holomorphicSector = Simplify[Expand[Total[holomorphicTerms]]];

  (* Obtain Weinberg Coefficient itself from our terms *)

  coefficient = CompactWeinbergCoefficient[holomorphicTerms];

  canonicalCoefficient = CanonicalWeinbergCoefficient[coefficient];

  status = If[MissingQ[coefficient], "CoefficientPending", "Success"];



  <|

    "Status" -> status,

    "Present" -> True,

    "TermCount" -> Length[terms],

    "HolomorphicTermCount" -> Length[holomorphicTerms],

    "ConjugateTermCount" -> Length[conjugateTerms],

    "Terms" -> terms,

    "HolomorphicTerms" -> holomorphicTerms,

    "ConjugateTerms" -> conjugateTerms,

    "Sector" -> sector,

    "HolomorphicSector" -> holomorphicSector,

    "Coefficient" -> coefficient,

    "CanonicalCoefficient" -> canonicalCoefficient,

    "OperatorConvention" -> WeinbergOperatorConvention[]

  |>

];

