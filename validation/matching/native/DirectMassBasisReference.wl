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
