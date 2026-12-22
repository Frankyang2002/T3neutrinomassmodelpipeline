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
