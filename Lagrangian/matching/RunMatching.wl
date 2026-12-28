(* Common Matchete matching library. Load after Matchete and model definitions.
   The executable threshold entry points remain RunModel, RunThresholdStage
   and Thresholds; basis-specific drivers retain their own input contracts. *)
$T3MatchingSourceDirectory=DirectoryName[ExpandFileName[$InputFileName]];
Get[FileNameJoin[{$T3MatchingSourceDirectory, "native", "MatcheteMatching.wl"}]]; (* T3_INCLUDE native/MatcheteMatching.wl *)
Get[FileNameJoin[{$T3MatchingSourceDirectory, "native", "EFTExport.wl"}]]; (* T3_INCLUDE native/EFTExport.wl *)
Get[FileNameJoin[{$T3MatchingSourceDirectory, "native", "SequentialMatching.wl"}]]; (* T3_INCLUDE native/SequentialMatching.wl *)
Get[FileNameJoin[{$T3MatchingSourceDirectory, "coefficients", "WeinbergExtraction.wl"}]]; (* T3_INCLUDE coefficients/WeinbergExtraction.wl *)
