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
