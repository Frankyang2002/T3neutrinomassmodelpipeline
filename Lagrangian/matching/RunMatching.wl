(*

  RunMatching.wl

  Matchete UV -> EFT matching plus Weinberg-operator extraction.

  Intermediate EFTs are retained for diagnostics.



  All this file does is&#x20;

  1. We match each stage

*)
$T3MatchingSourceDirectory=DirectoryName[ExpandFileName[$InputFileName]];
Get[FileNameJoin[{$T3MatchingSourceDirectory, "native", "MatcheteMatching.wl"}]]; (* T3_INCLUDE native/MatcheteMatching.wl *)
Get[FileNameJoin[{$T3MatchingSourceDirectory, "native", "EFTExport.wl"}]]; (* T3_INCLUDE native/EFTExport.wl *)
Get[FileNameJoin[{$T3MatchingSourceDirectory, "native", "SequentialMatching.wl"}]]; (* T3_INCLUDE native/SequentialMatching.wl *)
Get[FileNameJoin[{$T3MatchingSourceDirectory, "coefficients", "WeinbergExtraction.wl"}]]; (* T3_INCLUDE coefficients/WeinbergExtraction.wl *)
Get[FileNameJoin[{$T3MatchingSourceDirectory, "native", "TreeWilsonContraction.wl"}]]; (* T3_INCLUDE native/TreeWilsonContraction.wl *)
