(* Load the extracted library with inert Matchete-style symbols; this tests
   module loading, not an actual native matching or physics certificate. *)
ClearAll["Global`*"];
root = DirectoryName @ DirectoryName @ DirectoryName @ ExpandFileName[$InputFileName];
Get[FileNameJoin[{root,"Lagrangian","matching","RunMatching.wl"}]];
If[!And@@(Length[DownValues[#]]>0 & /@ {RunT3Matching,
  RunSequentialT3Matching, ExportIntermediateEFTForRGE, ExtractWeinbergCoefficient,
  T3ContractTreeWilson}), Print["Matching library load failed"]; Exit[1]];
Get[FileNameJoin[{root,"Lagrangian","matching","MassBasis.wl"}]];
If[T3ScalarMassOrder[Matchete`Coupling[MS1,{},1],{MS1},1,0] =!=
    Matchete`Coupling[MS1,{},0], Print["Mass-order rule failed"]; Exit[2]];
Print["PASS: matching modules loaded and inert mass-order rule checked."];
