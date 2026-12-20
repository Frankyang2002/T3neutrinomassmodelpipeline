(* Independent fixture check of the production exact SU(2) multiplicities.
   Run with wolframscript; does not load Matchete or certify its CG tensors. *)
ClearAll["Global`*"];
root=DirectoryName[DirectoryName[DirectoryName[ExpandFileName[$InputFileName]]]];
Get[FileNameJoin[{root,"Lagrangian","model","T3ModelCatalog.wl"}]];
Get[FileNameJoin[{root,"Lagrangian","interactions","ScalarPotential.wl"}]];
Get[FileNameJoin[{root,"validation","lagrangian","fixtures","GeneralScalarVerifiedQuartics.wl"}]];
points=Flatten[KeyValueMap[Function[{family,alphas},({family,#}& /@ alphas)],
 <|"A"->{-4,-2,0},"B"->{-3,-1,1},"C"->{-3,-1,1},
   "D"->{-2,0,2},"E"->{-4,-2,0,2}|>],1];
total=0;
Do[
 model=T3ModelFromClass@@point;
 actual=T3ExtendedComputedQuarticEntries[model];
 expected=T3ExtendedVerifiedEntries[model];
 If[!ListQ[expected]||Sort[actual]=!=Sort[expected],
  Print["FAIL: ",point," generated ",actual," expected ",expected];Exit[1]];
 total+=Total[Last /@ actual],
 {point,points}];
If[total=!=50,Print["FAIL: extra quartic total ",total];Exit[2]];
Print["PASS: exact SU(2) multiplicities for all 16 models, 50 extra quartic contractions"];Exit[0];
