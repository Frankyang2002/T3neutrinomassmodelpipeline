(* T3RGBetaModel.wl
   Tells RGBeta the gauge groups, fields, representations and interactions etc

   Current supported SU(2) dimensions:
       1 = singlet
       2 = doublet
       3 = triplet

   This file defines the renormalisable gauge/fermion/scalar field content and
   the SM + T3 Yukawa sector in RGBeta. 
*)

ClearAll[
    T3RGBetaSupportedDimensionQ,
    T3RGBetaRep,
    T3RGBetaGaugeRep,
    T3RGBetaYukawaInvariant,
    T3RGBetaBuild,
    T3RGBetaAddSM,
    T3RGBetaAddHeavyFermion,
    T3RGBetaAddT3Yukawas,
    T3RGBetaAddScalarMasses,
    T3RGBetaAddMasses,
    T3RGBetaPairInvariant,
    T3RGBetaAddBasicQuartics,
    T3RGBetaS2TripleInvariant,
    T3RGBetaMixInvariant,
    T3RGBetaAddMixingQuartic,
    T3RGBetaPortalAdjInvariant,
    T3RGBetaAddRGClosedQuartics,
    T3RGBetaBuildEFT1,
    T3RGBetaOneLoopBetas,
    T3RGBetaEFT1OneLoopBetas,
    T3RGBetaBuildShared,
    T3RGBetaBuildSharedEFT1,
    T3RGBetaSharedOneLoopBetas,
    T3RGBetaSharedEFT1OneLoopBetas
];


T3RGBetaSupportedDimensionQ[d_Integer] := MemberQ[{1, 2, 3}, d];

(* SU2 Rep for RGBeta *)
T3RGBetaRep[1] := None;
T3RGBetaRep[2] := SU2L[fund];
T3RGBetaRep[3] := SU2L[S2];
 
(* U(1) Rep for RGBeta *)
T3RGBetaGaugeRep[d_Integer, y_] := If[
    d === 1,
    {U1Y[y]},
    {U1Y[y], T3RGBetaRep[d]}
];


(* These define the invariant tensor required to contract our SU2 indices
these are the clebsch gordon. 
These are for the SU(2) dimensions for the scalar and fermion
*)

(*Note we have a singlet here so we contract only 2 fields*)
T3RGBetaYukawaInvariant[2, 1] :=
    (eps[SU2L @ fund, #1, #2] &);

T3RGBetaYukawaInvariant[1, 2] :=
    (eps[SU2L @ fund, #2, #3] &);

(*We contract 3 fields here so we use this clebsch gordon*)
T3RGBetaYukawaInvariant[2, 3] :=
    (delS2[SU2L, #3, #1, #2] &);

T3RGBetaYukawaInvariant[3, 2] :=
    (delS2[SU2L, #1, #2, #3] &);

(* We add the standard model *)
T3RGBetaAddSM[] := Module[{},
    AddGaugeGroup[gY, U1Y, U1];
    AddGaugeGroup[g2, SU2L, SU[2]];
    AddGaugeGroup[g3, SU3c, SU[3]];

    Dim[gen] = 3;

    AddFermion[
        q,
        GaugeRep -> {
            U1Y[1/6],
            SU2L[fund],
            SU3c[fund]
        },
        FlavorIndices -> {gen}
    ];

    AddFermion[
        u,
        GaugeRep -> {
            U1Y[-2/3],
            Bar @ SU3c[fund]
        },
        FlavorIndices -> {gen}
    ];

    AddFermion[
        d,
        GaugeRep -> {
            U1Y[1/3],
            Bar @ SU3c[fund]
        },
        FlavorIndices -> {gen}
    ];

    AddFermion[
        l,
        GaugeRep -> {
            U1Y[-1/2],
            SU2L[fund]
        },
        FlavorIndices -> {gen}
    ];

    AddFermion[
        e,
        GaugeRep -> {
            U1Y[1]
        },
        FlavorIndices -> {gen}
    ];

    AddScalar[
        H,
        GaugeRep -> {
            U1Y[1/2],
            SU2L[fund]
        }
    ];

    (* Standard-model Yukawa structures. *)
    AddYukawa[
        yu,
        {H, q, u},
        GroupInvariant -> (
            del[SU3c @ fund, #2, #3] *
            eps[SU2L @ fund, #1, #2] &
        ),
        CouplingIndices -> ({gen[#2], gen[#3]} &),
        Chirality -> Right
    ];

    AddYukawa[
        yd,
        {Bar @ H, q, d},
        GroupInvariant -> (
            del[SU3c @ fund, #2, #3] *
            del[SU2L @ fund, #1, #2] &
        ),
        CouplingIndices -> ({gen[#2], gen[#3]} &),
        Chirality -> Right
    ];

    AddYukawa[
        ye,
        {Bar @ H, l, e},
        GroupInvariant -> (
            del[SU2L @ fund, #1, #2] &
        ),
        CouplingIndices -> ({gen[#2], gen[#3]} &),
        Chirality -> Right
    ];
];


T3RGBetaAddHeavyFermion[dF_Integer, yF_] := Module[{},
    Dim[heavy] = 3;

    If[yF === 0,
        (* Real/neutral representation: one heavy Weyl field with a Majorana
           mass.  This is the T3-B/T3-C situation at alpha=-1. *)
        AddFermion[
            F,
            GaugeRep -> T3RGBetaGaugeRep[dF, 0],
            FlavorIndices -> {heavy}
        ],

        (* Two left-Weyl fields in conjugate gauge
           representations. *)
        AddFermion[
            F,
            GaugeRep -> T3RGBetaGaugeRep[dF, yF],
            FlavorIndices -> {heavy}
        ];

        AddFermion[
            Fc,
            GaugeRep -> T3RGBetaGaugeRep[dF, -yF],
            FlavorIndices -> {heavy}
        ];
    ];
];

(* Get BSM yukawas *)
T3RGBetaAddT3Yukawas[
    dS1_Integer,
    dS2_Integer,
    dF_Integer,
    yF_
] := Module[
    {inv1, inv2, secondHeavy},

    inv1 = T3RGBetaYukawaInvariant[dS1, dF];
    inv2 = T3RGBetaYukawaInvariant[dS2, dF];

    secondHeavy = If[yF === 0, F, Fc];

    AddYukawa[
        y1,
        {Bar @ S1, l, F},
        GroupInvariant -> inv1,
        CouplingIndices -> ({gen[#2], heavy[#3]} &),
        Chirality -> Right
    ];

    AddYukawa[
        y2,
        {S2, l, secondHeavy},
        GroupInvariant -> inv2,
        CouplingIndices -> ({gen[#2], heavy[#3]} &),
        Chirality -> Right
    ];
];

(* We add scalar mass term *)
T3RGBetaAddScalarMasses[
    dS1_Integer,
    dS2_Integer
] := Module[
    {scalarInvariant1, scalarInvariant2},

    scalarInvariant1 = If[
        dS1 === 1,
        (1 &),
        (del[T3RGBetaRep[dS1], #1, #2] &)
    ];

    scalarInvariant2 = If[
        dS2 === 1,
        (1 &),
        (del[T3RGBetaRep[dS2], #1, #2] &)
    ];

    AddScalarMass[
        mS1Sq,
        {Bar @ S1, S1},
        GroupInvariant -> scalarInvariant1
    ];

    AddScalarMass[
        mS2Sq,
        {Bar @ S2, S2},
        GroupInvariant -> scalarInvariant2
    ];
];

(* Opt-in Workstream A general-fermion Yukawas.  The original restricted
   topology is preserved unless T3_EXPERIMENTAL_GENERAL_FERMIONS=1.
   CheckInvariance is deliberately not invoked: RGBeta v1.2.0's symbolic
   diagnostic is not a certified Ward check for these component tensors.
   Independent exact component Ward evidence lives in Workstream A reports.
   This DOES NOT establish a physical Matchete/RGBeta coupling dictionary. *)
T3RGBetaAddGeneralFermionYukawas[
    dS1_Integer, dS2_Integer, dF_Integer, yF_
] := Module[{which, extra, fields, invariant, scalarY, fermionY,
             expectedName, countBefore, registered},
    If[Environment["T3_EXPERIMENTAL_GENERAL_FERMIONS"] =!= "1",
        Return[{}]
    ];
    (* Hypercharges of S1 and S2 are yF-1/2 and yF+1/2. *)
    which = Which[
        TrueQ[yF === 1/2], 1,
        TrueQ[yF === -1/2], 2,
        True, 0
    ];
    If[which === 0, Return[{}]];
    If[dF =!= 2 || !MemberQ[{1, 3}, If[which === 1, dS1, dS2]],
        Print["Invalid general-fermion Yukawa representation: ",
            {dS1, dS2, dF, yF}];
        Return[$Failed]
    ];
    invariant = T3RGBetaYukawaInvariant[If[which === 1, dS1, dS2], dF];
    If[which === 1,
        extra = y1Conj;
        fields = {S1, l, F};
        scalarY = yF - 1/2;
        fermionY = yF,
        extra = y2Conj;
        fields = {Bar[S2], l, Fc};
        scalarY = -(yF + 1/2);
        fermionY = -yF
    ];
    If[!TrueQ[FullSimplify[-1/2 + scalarY + fermionY == 0]],
        Print["General Yukawa U1Y test failed"];
        Return[$Failed]
    ];
    expectedName = If[which === 1, y1, y2];
    If[!AssociationQ[$yukawas] || Length[$yukawas] =!= 5 ||
       !KeyExistsQ[$yukawas, expectedName] || KeyExistsQ[$yukawas, extra],
        Print["Unexpected RGBeta Yukawa registry before optional extension"];
        Return[$Failed]
    ];
    countBefore = Length[$yukawas];
    registered = CheckAbort[Check[
        AddYukawa[extra, fields,
            GroupInvariant -> invariant,
            CouplingIndices -> ({gen[#2], heavy[#3]} &),
            Chirality -> Right]; True,
        $Failed], $Aborted];
    If[registered =!= True || Length[$yukawas] =!= countBefore + 1 ||
       !KeyExistsQ[$yukawas, extra],
        Print["Extra RGBeta Yukawa registration failed"];
        Return[$Failed]
    ];
    {extra}
];

(* We add scalar and fermion mass term *)
T3RGBetaAddMasses[
    dS1_Integer,
    dS2_Integer,
    dF_Integer,
    yF_
] := Module[
    {fermionInvariant},

    T3RGBetaAddScalarMasses[dS1, dS2];

    If[yF === 0,
        fermionInvariant = If[
            dF === 1,
            (1 &),
            (del[T3RGBetaRep[dF], #1, #2] &)
        ];

        AddFermionMass[
            MF,
            {F, F},
            GroupInvariant -> fermionInvariant,
            MassIndices -> ({heavy[#1], heavy[#2]} &),
            Chirality -> Right
        ],

        (* F and Fc are both registered as unbarred SU(2) fundamentals
           when dF == 2. Their invariant Dirac mass needs epsilon, not
           delta. The singlet and real triplet cases retain their forms. *)
        fermionInvariant = Which[
            dF === 1, (1 &),
            dF === 2, (eps[T3RGBetaRep[dF], #1, #2] &),
            dF === 3, (del[T3RGBetaRep[dF], #1, #2] &),
            True, Return[$Failed]
        ];

        AddFermionMass[
            MF,
            {F, Fc},
            GroupInvariant -> fermionInvariant,
            MassIndices -> ({heavy[#1], heavy[#2]} &),
            Chirality -> Right
        ];
    ];
];


(* ---------------------------------------------------------------------- *)
(* Scalar potential                                                        *)
(* ---------------------------------------------------------------------- *)

(* For scalar potential, we have some simple contractions
But with non-singlets, we can obtain multiple singlets made by our fields
This means we need to incorporate each way to contract a field *)

T3RGBetaPairInvariant[1, i_, j_] := 1;
T3RGBetaPairInvariant[2, i_, j_] := del[SU2L @ fund, i, j];
T3RGBetaPairInvariant[3, i_, j_] := del[SU2L @ S2, i, j];


T3RGBetaAddBasicQuartics[
    dS1_Integer,
    dS2_Integer
] := Module[{},
    (* Coupling normalization follows the current Matchete Lagrangian:
         lambdaH /2 (H†H)^2
         lambdaS1/2 (S1†S1)^2
         lambdaS2/2 (S2†S2)^2
         lambdaH1 (H†H)(S1†S1)
         lambdaH2 (H†H)(S2†S2)
         lambda12 (S1†S1)(S2†S2)
    *)
    SetReal[
        lambdaH,
        lambdaS1,
        lambdaS2,
        lambdaH1,
        lambdaH2,
        lambda12
    ];

    AddQuartic[
        lambdaH,
        {Bar @ H, H, Bar @ H, H},
        GroupInvariant -> (
            del[SU2L @ fund, #1, #2] *
            del[SU2L @ fund, #3, #4] / 2 &
        )
    ];

    AddQuartic[
        lambdaS1,
        {Bar @ S1, S1, Bar @ S1, S1},
        GroupInvariant -> (
            T3RGBetaPairInvariant[dS1, #1, #2] *
            T3RGBetaPairInvariant[dS1, #3, #4] / 2 &
        )
    ];

    AddQuartic[
        lambdaS2,
        {Bar @ S2, S2, Bar @ S2, S2},
        GroupInvariant -> (
            T3RGBetaPairInvariant[dS2, #1, #2] *
            T3RGBetaPairInvariant[dS2, #3, #4] / 2 &
        )
    ];

    AddQuartic[
        lambdaH1,
        {Bar @ H, H, Bar @ S1, S1},
        GroupInvariant -> (
            del[SU2L @ fund, #1, #2] *
            T3RGBetaPairInvariant[dS1, #3, #4] &
        )
    ];

    AddQuartic[
        lambdaH2,
        {Bar @ H, H, Bar @ S2, S2},
        GroupInvariant -> (
            del[SU2L @ fund, #1, #2] *
            T3RGBetaPairInvariant[dS2, #3, #4] &
        )
    ];

    AddQuartic[
        lambda12,
        {Bar @ S1, S1, Bar @ S2, S2},
        GroupInvariant -> (
            T3RGBetaPairInvariant[dS1, #1, #2] *
            T3RGBetaPairInvariant[dS2, #3, #4] &
        )
    ];
];


(*  The symmetric triplet is composed of the symmetric component of doublet x doublet 
and try to contract our indices for the 2x2 with this*)
T3RGBetaS2TripleInvariant[a_, b_, c_] := Module[
    {i, j, k, l, m, n},
    delS2[SU2L, a, i, j] *
    delS2[SU2L, b, k, l] *
    delS2[SU2L, c, m, n] *
    eps[SU2L @ fund, i, k] *
    eps[SU2L @ fund, j, m] *
    eps[SU2L @ fund, l, n]
];


(* Topology quartic:
       lambdaT3 H H S1 S2† + h.c.
   The inputs are the dimensions of our scalar fields 
*)
(*Singlets so we only need 3 fields contracted*)
T3RGBetaMixInvariant[1, 3] :=
    (delS2[SU2L, #4, #1, #2] &);

T3RGBetaMixInvariant[3, 1] :=
    (delS2[SU2L, #3, #1, #2] &);

(* We contract the HH and then SS and then together *)
T3RGBetaMixInvariant[2, 2] :=
    (
        delS2[SU2L, a, #1, #2] *
        delS2[SU2L, a, #3, #4] &
    );

T3RGBetaMixInvariant[3, 3] :=
    (
        Module[{a},
            delS2[SU2L, a, #1, #2] *
            T3RGBetaS2TripleInvariant[a, #3, #4]
        ] &
    );


T3RGBetaAddMixingQuartic[
    dS1_Integer,
    dS2_Integer
] := AddQuartic[
    lambdaT3,
    {H, H, S1, Bar @ S2},
    GroupInvariant -> T3RGBetaMixInvariant[dS1, dS2],
    SelfConjugate -> False
];



(* Topology quartic:
       H H S1 S2
       tGen is our generators, SU2L for 2dim, S2 for 3dim
*)

(* Extracted the generators for the doublet doublets*)
T3RGBetaPortalAdjInvariant[2] :=
    (
        tGen[SU2L @ fund, A, #1, #2] *
        tGen[SU2L @ fund, A, #3, #4] &
    );


(* Extracted generators for doublet triplet*)
(* Localise the contracted SU(2) adjoint index at EACH invariant call.
   The fixed symbol A corrupts global quartic projection when other
   adjoint invariants are instantiated in the same expression. *)
T3RGBetaPortalAdjInvariant[3] :=
    (
        Module[{adj},
            tGen[SU2L @ fund, adj, #1, #2] *
            tGen[SU2L @ S2, adj, #3, #4]
        ] &
    );


T3RGBetaAddRGClosedQuartics[
    dS1_Integer,
    dS2_Integer,
    dF_Integer,
    alpha_Integer
] := Module[{},
    If[dS1 > 1,
        SetReal[lambdaH1Adj];

        AddQuartic[
            lambdaH1Adj,
            {Bar @ H, H, Bar @ S1, S1},
            GroupInvariant -> T3RGBetaPortalAdjInvariant[dS1]
        ];
    ];

    If[dS2 > 1,
        SetReal[lambdaH2Adj];

        AddQuartic[
            lambdaH2Adj,
            {Bar @ H, H, Bar @ S2, S2},
            GroupInvariant -> T3RGBetaPortalAdjInvariant[dS2]
        ];
    ];


    (* This is for SSSS now, not HHSS *)
    If[dS1 == 3,
        SetReal[lambdaS1Adj];

        AddQuartic[
            lambdaS1Adj,
            {Bar @ S1, S1, Bar @ S1, S1},
            GroupInvariant -> (
                Module[{adj},
                    tGen[SU2L @ S2, adj, #1, #2] *
                    tGen[SU2L @ S2, adj, #3, #4] / 2
                ] &
            )
        ];
    ];

    If[dS2 == 3,
        SetReal[lambdaS2Adj];

        AddQuartic[
            lambdaS2Adj,
            {Bar @ S2, S2, Bar @ S2, S2},
            GroupInvariant -> (
                Module[{adj},
                    tGen[SU2L @ S2, adj, #1, #2] *
                    tGen[SU2L @ S2, adj, #3, #4] / 2
                ] &
            )
        ];
    ];


    (* Now S1S1S2S2 contractions *)
    If[dS1 > 1 && dS2 > 1,
        SetReal[lambda12Adj];

        AddQuartic[
            lambda12Adj,
            {Bar @ S1, S1, Bar @ S2, S2},
            GroupInvariant -> (
                Module[{adj},
                    tGen[T3RGBetaRep[dS1], adj, #1, #2] *
                    tGen[T3RGBetaRep[dS2], adj, #3, #4]
                ] &
            )
        ];
    ];

    If[dS1 == 3 && dS2 == 3,
        SetReal[lambda12Cross];

        AddQuartic[
            lambda12Cross,
            {Bar @ S1, S1, Bar @ S2, S2},
            GroupInvariant -> (
                del[SU2L @ S2, #1, #3] *
                del[SU2L @ S2, #2, #4] +
                del[SU2L @ S2, #1, #4] *
                del[SU2L @ S2, #2, #3] &
            )
        ];
    ];


    (* Also HHSS, the hypercharge requirement makes the term viable *)
    If[dS1 == 2 && dS2 == 2 && alpha == -1,
        AddQuartic[
            lambdaHHdagS2S2,
            {Bar @ H, Bar @ H, S2, S2},
            GroupInvariant -> (
                delS2[SU2L, a, #1, #2] *
                delS2[SU2L, a, #3, #4] &
            ),
            SelfConjugate -> False
        ];

        AddQuartic[
            lambdaHHdagS1barS1bar,
            {Bar @ H, Bar @ H, Bar @ S1, Bar @ S1},
            GroupInvariant -> (
                (eps[SU2L @ fund, #1, #4] * eps[SU2L @ fund, #2, #3] +
                 eps[SU2L @ fund, #1, #3] * eps[SU2L @ fund, #2, #4]) / 2 &
            ),
            SelfConjugate -> False
        ];

        AddQuartic[
            lambdaS1bar2S2bar2,
            {Bar @ S1, Bar @ S1, Bar @ S2, Bar @ S2},
            GroupInvariant -> (
                (eps[SU2L @ fund, #1, #4] * eps[SU2L @ fund, #2, #3] +
                 eps[SU2L @ fund, #1, #3] * eps[SU2L @ fund, #2, #4]) / 2 &
            ),
            SelfConjugate -> False
        ];


        AddQuartic[
            lambdaS1barS2S2bar2,
            {Bar @ S1, S2, Bar @ S2, Bar @ S2},
            GroupInvariant -> (
                (eps[SU2L @ fund, #1, #4] * del[SU2L @ fund, #2, #3] +
                 eps[SU2L @ fund, #1, #3] * del[SU2L @ fund, #2, #4]) / 2 &
            ),
            SelfConjugate -> False
        ];

        AddQuartic[
            lambdaS1S1bar2S2bar,
            {S1, Bar @ S1, Bar @ S1, Bar @ S2},
            GroupInvariant -> (
                (del[SU2L @ fund, #1, #3] * eps[SU2L @ fund, #2, #4] +
                 del[SU2L @ fund, #1, #2] * eps[SU2L @ fund, #3, #4]) / 2 &
            ),
            SelfConjugate -> False
        ];

        AddQuartic[
            lambdaHHdagS1barS2barCross,
            {H, Bar @ H, Bar @ S1, Bar @ S2},
            GroupInvariant -> (
                del[SU2L @ fund, #1, #3] *
                eps[SU2L @ fund, #2, #4] &
            ),
            SelfConjugate -> False
        ];
    ];
];


(* We get our UV built here and stored in T3RGBetaLastBuild *)
T3RGBetaBuild[
    dS1_Integer,
    dS2_Integer,
    dF_Integer,
    alpha_Integer
] := Module[
    {yS1, yS2, yF},

    If[
        !And @@ (T3RGBetaSupportedDimensionQ /@ {dS1, dS2, dF}),
        Return[$Failed]
    ];

    yS1 = alpha/2;
    yF  = (alpha + 1)/2;
    yS2 = (alpha + 2)/2;

    ResetModel[];

    T3RGBetaAddSM[];

    T3RGBetaAddHeavyFermion[dF, yF];

    AddScalar[
        S1,
        GaugeRep -> T3RGBetaGaugeRep[dS1, yS1]
    ];

    AddScalar[
        S2,
        GaugeRep -> T3RGBetaGaugeRep[dS2, yS2]
    ];

    T3RGBetaAddT3Yukawas[dS1, dS2, dF, yF];
    (* Extension is opt-in; disabled mode produces the original five Yukawas. *)
    If[T3RGBetaAddGeneralFermionYukawas[dS1, dS2, dF, yF] === $Failed,
        Return[$Failed]
    ];
    T3RGBetaAddMasses[dS1, dS2, dF, yF];

    T3RGBetaAddBasicQuartics[dS1, dS2];
    T3RGBetaAddMixingQuartic[dS1, dS2];
    T3RGBetaAddRGClosedQuartics[dS1, dS2, dF, alpha];

    T3RGBetaLastBuild = <|
        "dS1" -> dS1,
        "dS2" -> dS2,
        "dF" -> dF,
        "alpha" -> alpha
    |>;

    <|
        "dS1" -> dS1,
        "dS2" -> dS2,
        "dF" -> dF,
        "alpha" -> alpha,
        "YS1" -> yS1,
        "YS2" -> yS2,
        "YF" -> yF,
        "MajoranaFermion" -> (yF === 0)
    |>
];


(* ---------------------------------------------------------------------- *)
(* Intermediate EFT after integrating out F  
    We dont do int S first due to dim 6 operator cbb                      *)
(* ---------------------------------------------------------------------- *)

T3RGBetaBuildEFT1[
    dS1_Integer,
    dS2_Integer,
    dF_Integer,
    alpha_Integer
] := Module[
    {yS1, yS2},

    If[
        !And @@ (T3RGBetaSupportedDimensionQ /@ {dS1, dS2, dF}),
        Return[$Failed]
    ];

    yS1 = alpha/2;
    yS2 = (alpha + 2)/2;

    ResetModel[];

    (* Active renormalisable theory between the two thresholds:
         SM + S1 + S2.
       The fermion F, its Yukawas y1/y2, and MF are absent because F has
       already been integrated out.  Higher-dimensional operators generated
       by the F threshold are handled by the separate EFT1 Wilson-coefficient
       RGE stage; RGBeta here supplies the renormalisable running only. *)
    T3RGBetaAddSM[];

    AddScalar[
        S1,
        GaugeRep -> T3RGBetaGaugeRep[dS1, yS1]
    ];

    AddScalar[
        S2,
        GaugeRep -> T3RGBetaGaugeRep[dS2, yS2]
    ];

    T3RGBetaAddScalarMasses[dS1, dS2];
    T3RGBetaAddBasicQuartics[dS1, dS2];
    T3RGBetaAddMixingQuartic[dS1, dS2];
    T3RGBetaAddRGClosedQuartics[dS1, dS2, dF, alpha];

    T3RGBetaLastEFT1Build = <|
        "dS1" -> dS1,
        "dS2" -> dS2,
        "dF" -> dF,
        "alpha" -> alpha
    |>;

    <|
        "dS1" -> dS1,
        "dS2" -> dS2,
        "dF" -> dF,
        "alpha" -> alpha,
        "YS1" -> yS1,
        "YS2" -> yS2,
        "IntegratedField" -> "F",
        "ActiveBSMFields" -> {"S1", "S2"}
    |>
];

(* We get our RGBetas *)
T3RGBetaEFT1OneLoopBetas[] := Module[
    {result, meta, dS1, dS2, alpha},

    meta = T3RGBetaLastEFT1Build;
    dS1 = meta["dS1"];
    dS2 = meta["dS2"];
    alpha = meta["alpha"];

    result = <|
        "gY" -> Quiet[BetaTerm[gY, 1]],
        "g2" -> Quiet[BetaTerm[g2, 1]],
        "g3" -> Quiet[BetaTerm[g3, 1]],
        "yu" -> Quiet[BetaTerm[yu, 1]],
        "yd" -> Quiet[BetaTerm[yd, 1]],
        "ye" -> Quiet[BetaTerm[ye, 1]],
        "mS1Sq" -> Quiet[BetaTerm[mS1Sq, 1]],
        "mS2Sq" -> Quiet[BetaTerm[mS2Sq, 1]],
        "lambdaH" -> Quiet[BetaTerm[lambdaH, 1]],
        "lambdaS1" -> Quiet[BetaTerm[lambdaS1, 1]],
        "lambdaS2" -> Quiet[BetaTerm[lambdaS2, 1]],
        "lambdaH1" -> Quiet[BetaTerm[lambdaH1, 1]],
        "lambdaH2" -> Quiet[BetaTerm[lambdaH2, 1]],
        "lambda12" -> Quiet[BetaTerm[lambda12, 1]],
        "lambdaT3" -> Quiet[BetaTerm[lambdaT3, 1]]
    |>;

    (* Other couplings that only exist with conditions *)
    If[dS1 > 1,
        AssociateTo[
            result,
            "lambdaH1Adj" -> Quiet[BetaTerm[lambdaH1Adj, 1]]
        ];
    ];

    If[dS2 > 1,
        AssociateTo[
            result,
            "lambdaH2Adj" -> Quiet[BetaTerm[lambdaH2Adj, 1]]
        ];
    ];

    If[dS1 == 3,
        AssociateTo[
            result,
            "lambdaS1Adj" -> Quiet[BetaTerm[lambdaS1Adj, 1]]
        ];
    ];

    If[dS2 == 3,
        AssociateTo[
            result,
            "lambdaS2Adj" -> Quiet[BetaTerm[lambdaS2Adj, 1]]
        ];
    ];

    If[dS1 > 1 && dS2 > 1,
        AssociateTo[
            result,
            "lambda12Adj" -> Quiet[BetaTerm[lambda12Adj, 1]]
        ];
    ];

    If[dS1 == 3 && dS2 == 3,
        AssociateTo[
            result,
            "lambda12Cross" -> Quiet[BetaTerm[lambda12Cross, 1]]
        ];
    ];

    If[dS1 == 2 && dS2 == 2 && alpha == -1,
        AssociateTo[
            result,
            <|
                "lambdaHHdagS2S2" ->
                    Quiet[BetaTerm[lambdaHHdagS2S2, 1]],
                "lambdaHHdagS1barS1bar" ->
                    Quiet[BetaTerm[lambdaHHdagS1barS1bar, 1]],
                "lambdaS1bar2S2bar2" ->
                    Quiet[BetaTerm[lambdaS1bar2S2bar2, 1]],
                "lambdaS1barS2S2bar2" ->
                    Quiet[BetaTerm[lambdaS1barS2S2bar2, 1]],
                "lambdaS1S1bar2S2bar" ->
                    Quiet[BetaTerm[lambdaS1S1bar2S2bar, 1]],
                "lambdaHHdagS1barS2barCross" ->
                    Quiet[BetaTerm[lambdaHHdagS1barS2barCross, 1]]
            |>
        ];
    ];

    result
];


T3RGBetaOneLoopBetas[] := Module[
    {result, meta, dS1, dS2, alpha},

    meta = T3RGBetaLastBuild;
    dS1 = meta["dS1"];
    dS2 = meta["dS2"];
    alpha = meta["alpha"];

    result = <|
        "gY" -> Quiet[BetaTerm[gY, 1]],
        "g2" -> Quiet[BetaTerm[g2, 1]],
        "g3" -> Quiet[BetaTerm[g3, 1]],
        "yu" -> Quiet[BetaTerm[yu, 1]],
        "yd" -> Quiet[BetaTerm[yd, 1]],
        "ye" -> Quiet[BetaTerm[ye, 1]],
        "y1" -> Quiet[BetaTerm[y1, 1]],
        "y2" -> Quiet[BetaTerm[y2, 1]],
        "MF" -> Quiet[BetaTerm[MF, 1]],
        "mS1Sq" -> Quiet[BetaTerm[mS1Sq, 1]],
        "mS2Sq" -> Quiet[BetaTerm[mS2Sq, 1]],
        "lambdaH" -> Quiet[BetaTerm[lambdaH, 1]],
        "lambdaS1" -> Quiet[BetaTerm[lambdaS1, 1]],
        "lambdaS2" -> Quiet[BetaTerm[lambdaS2, 1]],
        "lambdaH1" -> Quiet[BetaTerm[lambdaH1, 1]],
        "lambdaH2" -> Quiet[BetaTerm[lambdaH2, 1]],
        "lambda12" -> Quiet[BetaTerm[lambda12, 1]],
        "lambdaT3" -> Quiet[BetaTerm[lambdaT3, 1]]
    |>;

    If[dS1 > 1,
        AssociateTo[
            result,
            "lambdaH1Adj" -> Quiet[BetaTerm[lambdaH1Adj, 1]]
        ];
    ];

    If[dS2 > 1,
        AssociateTo[
            result,
            "lambdaH2Adj" -> Quiet[BetaTerm[lambdaH2Adj, 1]]
        ];
    ];

    If[dS1 == 3,
        AssociateTo[
            result,
            "lambdaS1Adj" -> Quiet[BetaTerm[lambdaS1Adj, 1]]
        ];
    ];

    If[dS2 == 3,
        AssociateTo[
            result,
            "lambdaS2Adj" -> Quiet[BetaTerm[lambdaS2Adj, 1]]
        ];
    ];

    If[dS1 > 1 && dS2 > 1,
        AssociateTo[
            result,
            "lambda12Adj" -> Quiet[BetaTerm[lambda12Adj, 1]]
        ];
    ];

    If[dS1 == 3 && dS2 == 3,
        AssociateTo[
            result,
            "lambda12Cross" -> Quiet[BetaTerm[lambda12Cross, 1]]
        ];
    ];

    If[dS1 == 2 && dS2 == 2 && alpha == -1,
        AssociateTo[
            result,
            <|
                "lambdaHHdagS2S2" ->
                    Quiet[BetaTerm[lambdaHHdagS2S2, 1]],
                "lambdaHHdagS1barS1bar" ->
                    Quiet[BetaTerm[lambdaHHdagS1barS1bar, 1]],
                "lambdaS1bar2S2bar2" ->
                    Quiet[BetaTerm[lambdaS1bar2S2bar2, 1]],
                "lambdaS1barS2S2bar2" ->
                    Quiet[BetaTerm[lambdaS1barS2S2bar2, 1]],
                "lambdaS1S1bar2S2bar" ->
                    Quiet[BetaTerm[lambdaS1S1bar2S2bar, 1]],
                "lambdaHHdagS1barS2barCross" ->
                    Quiet[BetaTerm[lambdaHHdagS1barS2barCross, 1]]
            |>
        ];
    ];

    (* These one-loop beta functions must be included in the same UV system
       if their independent flavour matrices have been registered. *)
    If[KeyExistsQ[$yukawas, y1Conj],
        AssociateTo[result, "y1Conj" -> Quiet[BetaTerm[y1Conj, 1]]]
    ];
    If[KeyExistsQ[$yukawas, y2Conj],
        AssociateTo[result, "y2Conj" -> Quiet[BetaTerm[y2Conj, 1]]]
    ];
    result
];

(* ---------------------------------------------------------------------- *)
(* If shared scalars we use the following instead                         *)
(* ---------------------------------------------------------------------- *)

T3RGBetaAddSharedScalarMass[dS_Integer] := Module[{inv},
    inv = If[dS === 1, (1 &), (del[T3RGBetaRep[dS], #1, #2] &)];
    AddScalarMass[mSSq, {Bar @ S, S}, GroupInvariant -> inv];
];

T3RGBetaAddSharedYukawa[dS_Integer, dF_Integer] := Module[{inv},
    inv = T3RGBetaYukawaInvariant[dS, dF];
    AddYukawa[
        h, {S, l, F},
        GroupInvariant -> inv,
        CouplingIndices -> ({gen[#2], heavy[#3]} &),
        Chirality -> Right
    ];
];

T3RGBetaAddSharedQuartics[] := Module[{},
    SetReal[lambdaH, lambdaS, lambda3, lambda4, lambda5];

    AddQuartic[
        lambdaH, {Bar @ H, H, Bar @ H, H},
        GroupInvariant -> (
            del[SU2L @ fund, #1, #2] * del[SU2L @ fund, #3, #4] / 2 &
        )
    ];
    AddQuartic[
        lambdaS, {Bar @ S, S, Bar @ S, S},
        GroupInvariant -> (
            del[SU2L @ fund, #1, #2] * del[SU2L @ fund, #3, #4] / 2 &
        )
    ];
    AddQuartic[
        lambda3, {Bar @ H, H, Bar @ S, S},
        GroupInvariant -> (
            del[SU2L @ fund, #1, #2] * del[SU2L @ fund, #3, #4] &
        )
    ];
    AddQuartic[
        lambda4, {Bar @ H, S, Bar @ S, H},
        GroupInvariant -> (
            del[SU2L @ fund, #1, #2] * del[SU2L @ fund, #3, #4] &
        )
    ];
    AddQuartic[
        lambda5, {Bar @ H, S, Bar @ H, S},
        GroupInvariant -> (
            del[SU2L @ fund, #1, #2] * del[SU2L @ fund, #3, #4] / 2 &
        ),
        SelfConjugate -> False
    ];
];

T3RGBetaBuildShared[dS_Integer, dF_Integer] := Module[{},
    If[dS =!= 2 || !MemberQ[{1, 3}, dF], Return[$Failed]];
    ResetModel[];
    T3RGBetaAddSM[];
    T3RGBetaAddHeavyFermion[dF, 0];
    AddScalar[S, GaugeRep -> {U1Y[1/2], SU2L[fund]}];
    T3RGBetaAddSharedYukawa[dS, dF];
    T3RGBetaAddSharedScalarMass[dS];
    AddFermionMass[
        MF, {F, F},
        GroupInvariant -> If[dF === 1, (1 &), (del[T3RGBetaRep[dF], #1, #2] &)],
        MassIndices -> ({heavy[#1], heavy[#2]} &),
        Chirality -> Right
    ];
    T3RGBetaAddSharedQuartics[];
    T3RGBetaLastSharedBuild = <|"dS" -> dS, "dF" -> dF|>;
    <|
        "SharedScalar" -> True,
        "dS" -> dS, "dF" -> dF, "alpha" -> -1,
        "YS" -> 1/2, "YF" -> 0, "MajoranaFermion" -> True
    |>
];

T3RGBetaBuildSharedEFT1[dS_Integer, dF_Integer] := Module[{},
    If[dS =!= 2 || !MemberQ[{1, 3}, dF], Return[$Failed]];
    ResetModel[];
    T3RGBetaAddSM[];
    AddScalar[S, GaugeRep -> {U1Y[1/2], SU2L[fund]}];
    T3RGBetaAddSharedScalarMass[dS];
    T3RGBetaAddSharedQuartics[];
    T3RGBetaLastSharedEFT1Build = <|"dS" -> dS, "dF" -> dF|>;
    <|
        "SharedScalar" -> True,
        "dS" -> dS, "dF" -> dF, "alpha" -> -1,
        "YS" -> 1/2, "IntegratedField" -> "F",
        "ActiveBSMFields" -> {"S"}
    |>
];

T3RGBetaSharedOneLoopBetas[] := <|
    "gY" -> Quiet[BetaTerm[gY, 1]],
    "g2" -> Quiet[BetaTerm[g2, 1]],
    "g3" -> Quiet[BetaTerm[g3, 1]],
    "yu" -> Quiet[BetaTerm[yu, 1]],
    "yd" -> Quiet[BetaTerm[yd, 1]],
    "ye" -> Quiet[BetaTerm[ye, 1]],
    "h" -> Quiet[BetaTerm[h, 1]],
    "MF" -> Quiet[BetaTerm[MF, 1]],
    "mSSq" -> Quiet[BetaTerm[mSSq, 1]],
    "lambdaH" -> Quiet[BetaTerm[lambdaH, 1]],
    "lambdaS" -> Quiet[BetaTerm[lambdaS, 1]],
    "lambda3" -> Quiet[BetaTerm[lambda3, 1]],
    "lambda4" -> Quiet[BetaTerm[lambda4, 1]],
    "lambda5" -> Quiet[BetaTerm[lambda5, 1]]
|>;

T3RGBetaSharedEFT1OneLoopBetas[] := <|
    "gY" -> Quiet[BetaTerm[gY, 1]],
    "g2" -> Quiet[BetaTerm[g2, 1]],
    "g3" -> Quiet[BetaTerm[g3, 1]],
    "yu" -> Quiet[BetaTerm[yu, 1]],
    "yd" -> Quiet[BetaTerm[yd, 1]],
    "ye" -> Quiet[BetaTerm[ye, 1]],
    "mSSq" -> Quiet[BetaTerm[mSSq, 1]],
    "lambdaH" -> Quiet[BetaTerm[lambdaH, 1]],
    "lambdaS" -> Quiet[BetaTerm[lambdaS, 1]],
    "lambda3" -> Quiet[BetaTerm[lambda3, 1]],
    "lambda4" -> Quiet[BetaTerm[lambda4, 1]],
    "lambda5" -> Quiet[BetaTerm[lambda5, 1]]
|>;

