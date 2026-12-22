(* Registry-only Wolfram smoke test (does not require RGBeta).
   Captures actual AddQuartic calls as held expressions; no physical
   beta-function or native-RGBeta certification is inferred. *)
ClearAll["Global`*"];
root = DirectoryName @ DirectoryName @ DirectoryName @ ExpandFileName[$InputFileName];
Get[FileNameJoin[{root,"RGE","running","rgbeta","GeneralQuartics.wl"}]];
registry = Import[FileNameJoin[{root,"RGE","general","generated",
 "general_rgbeta_quartic_registry.json"}],"RawJSON"];
SetAttributes[AddQuartic, HoldAllComplete];
AddQuartic[args___] := AppendTo[captured, HoldComplete[AddQuartic[args]]];
fail[msg_] := (Print[msg]; Exit[1]);
total=0;
Do[
 entry=registry["models",model];
 captured={};
 result=CheckAbort[Check[T3RGBetaRegisterGeneralQuartics[root,model],$Failed],$Aborted];
 If[result=!=True,fail["Registration failed: "<>model]];
 expected=Map[
   ToExpression["AddQuartic["<>#["name"]<>", {"<>
      StringRiffle[#["fields"],", "]<>"}, GroupInvariant -> ("<>
      #["invariant"]<>" &), SelfConjugate -> False]",InputForm,HoldComplete]&,
   entry["new_rgbeta_symbols"]];
 If[captured=!=expected,fail["Declaration order or expression changed: "<>model]];
 If[(SymbolName /@ T3GeneralQuarticAddedSymbols)=!=(Lookup[#,"name",Null]& /@ entry["new_rgbeta_symbols"]),
    fail["Symbol inventory changed: "<>model]];
 If[T3GeneralQuarticExpectedCount=!=entry["total_additional_quartics"] ||
    T3GeneralQuarticReusedCount=!=Length[entry["preexisting_rgbeta_symbols"]],
    fail["Coverage changed: "<>model]];
 total+=Length[captured],
 {model,Keys[registry["models"]]}];
 If[total=!=38,fail["Global vertex count changed"]];
 Print["PASS: 16 models, 38 held AddQuartic registrations (no RGBeta evaluation)."];
