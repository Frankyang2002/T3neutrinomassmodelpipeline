(* Runtime registration of the generated candidate quartic basis.
   The JSON registry is the sole model-specific source. The declaration
   string is identical to the old generated AddQuartic expression, including
   slot order, bars, pure-function invariant and SelfConjugate option.
   The registry is repository source, not external executable input.
   This does not certify the Matchete/RGBeta coordinate map. *)
ClearAll[T3RGBetaRegisterGeneralQuartics, T3RGBetaGeneralQuarticDeclaration];

T3RGBetaGeneralQuarticDeclaration[v_Association] := Module[
 {name, fields, invariant, allowedFields, words},
 name = Lookup[v, "name", Null];
 fields = Lookup[v, "fields", Null];
 invariant = Lookup[v, "invariant", Null];
 allowedFields = {"H", "Bar @ H", "S1", "Bar @ S1", "S2", "Bar @ S2"};
 If[!StringQ[name] || !StringMatchQ[name, RegularExpression["lambdaT3GeneralQ[0-4]{6}I[1-9][0-9]*"]] ||
    !ListQ[fields] || Length[fields] =!= 4 ||
    !AllTrue[fields, MemberQ[allowedFields,#]&] ||
    !StringQ[invariant] ||
    !StringMatchQ[invariant, RegularExpression["[a-zA-Z0-9#@, .+*/()\\[\\]{}-]+"]],
   Print["Invalid general quartic declaration"]; Abort[]];
 words = StringCases[invariant, RegularExpression["[A-Za-z][A-Za-z0-9]*"]];
 If[!AllTrue[words, MemberQ[{"del","eps","delS2","SU2L","S2","fund","Module","a","T3RGBetaS2TripleInvariant"},#]&],
   Print["Unrecognized group-invariant symbol"]; Abort[]];
 "AddQuartic[" <> name <> ", {" <> StringRiffle[fields, ", "] <>
  "}, GroupInvariant -> (" <> invariant <> " &), SelfConjugate -> False]"
];

T3RGBetaRegisterGeneralQuartics[projectRoot_String, model_String] := Module[
 {registry, entry, vertices, reused, declarations},
 registry = Import[FileNameJoin[{projectRoot,"RGE","general","generated",
    "general_rgbeta_quartic_registry.json"}],"RawJSON"];
 If[!AssociationQ[registry] || !AssociationQ[Lookup[registry,"models",Null]] ||
    !KeyExistsQ[registry["models"], model],
   Print["Missing general quartic registry model: ",model]; Abort[]];
 entry = registry["models",model];
 vertices = Lookup[entry, "new_rgbeta_symbols", Null];
 reused = Lookup[entry, "preexisting_rgbeta_symbols", Null];
 If[!ListQ[vertices] || !ListQ[reused] || !AllTrue[vertices,AssociationQ] ||
    !AllTrue[reused,AssociationQ] ||
    Length[DeleteDuplicates[Join[(Lookup[#,"name",Null]& /@ vertices),(Lookup[#,"existing_name",Null]& /@ reused)]]] =!= Length[vertices]+Length[reused] ||
    Length[vertices]+Length[reused] =!= Lookup[entry,"total_additional_quartics",-1],
   Print["Invalid general quartic registry coverage"]; Abort[]];
 declarations = T3RGBetaGeneralQuarticDeclaration /@ vertices;
 T3GeneralQuarticAddedSymbols = {};
 T3GeneralQuarticExpectedCount = entry["total_additional_quartics"];
 T3GeneralQuarticReusedCount = Length[reused];
 Do[
  ToExpression[declarations[[k]], InputForm];
  AppendTo[T3GeneralQuarticAddedSymbols, Symbol[vertices[[k]]["name"]]],
  {k, Length[vertices]}
 ];
 If[Length[T3GeneralQuarticAddedSymbols]+T3GeneralQuarticReusedCount =!= T3GeneralQuarticExpectedCount,
   Print["General RGBeta quartic coverage mismatch"]; Abort[]];
 True
];
