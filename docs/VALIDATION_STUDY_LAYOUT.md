# Validation and study ownership

Historical record of the preceding phase. See [current physics validation consolidation](PHYSICS_VALIDATION_LAYOUT.md) for current counts and entry points.

The maintained UV -> integrate out all BSM fermions -> scalar EFT -> integrate out all BSM scalars -> SMEFT calculation remains unchanged. This phase removes the standalone studies namespace and retires historical drivers that are not needed for maintained checks. The production pipeline may call validation gates; conditional reference workflows are not authoritative production matching.

## Active source

| Validation area | Responsibility |
|---|---|
| backends | Tests of external symbolic backend interfaces |
| diagnostics | Numerical and threshold consistency diagnostics |
| direct_one_loop | Independent direct UV amplitude evaluation and same-point EFT comparison |
| group_factors | Independent SU(2), scalar quartic, Yukawa and representation checks |
| inputs | Frozen inputs for retained conditional checks, not production defaults |
| lagrangian | Native Lagrangian/source-level checks |
| matching | Independent fermion, scalar and sequential threshold checks, conditional reference calculations |
| normalisation | Physical normalisation, spinor conventions and native/direct UV amplitude checks |
| provisional | Explicitly provisional or experimental implementations required by retained workflows and tests |
| rge | Independent beta-function, coupling response and EFT evolution checks |

Thirty-nine other historical study/validation files and two study package initialisers are retired; two dedicated historical test files are also retired. Forty study files are relocated into their existing scientific domains. Two historical thesis campaign drivers are replaced by the small pieces actually reused: the source benchmark reading, Yukawa decoding and override helpers in `validation/matching/background/general_batch1_api.py`, the subprocess capture helper in `Lagrangian/matching/Runner.py`, and the conditional batch11 workflow constants in its existing module. The old refit-only tests are archived, but the independent reference-fit test and physical matching tests remain. The legacy target path embedded in the frozen pilot JSON is resolved through the existing NuFIT path resolver, rather than changing the frozen input bytes.

The exact original paths, source SHA-256 values and replacements are recorded in `VALIDATION_STUDY_RETIREMENTS.json`. Optional `T3_Retired_Validation_Studies.zip` contains the original files and pre-refactor versions of affected files, and is not installed. Prior historical source archives and existing local output data are preserved.

## Size and verification

Executable source files (.py, .wl, .ps1, .sh, .bat, excluding output): 930 -> 885; 240,027 -> 226,934 lines. Validation alone has 515 executable source files; previously validation and studies together had 558. The retained workflows are still numerous because they include independent native physics derivations, provisional studies and normalisation witnesses. A later deletion requires specific dependency and physics review; being unused by solve.py is not sufficient evidence of redundancy.

- Broad Python unittest run: 584 cases, 580 passed, 3 skipped and 1 pre-existing A(-4) source-hash error (T3Topology.wl); reproduced the same failure on the preceding tree. No hash bypass or fabricated certification.
- Two additional regression cases for relocated direct UV model inventory and retained pilot benchmark helpers passed, as did the existing layout tests.
- All 42 replacement Python module paths imported successfully.
- All 16 synthetic benchmark summaries reproduced bit-for-bit: SHA-256 ac62a3b2512cca17eb61f9def44f835f313ee44a4a323f5b0d611c0ae6d4e117.
- Frozen physical benchmark input bytes unchanged. Native Wolfram/Matchete/RGBeta matching was not rerun. Source-dependent saved certificates may need regeneration after relocation; no status is promoted.

See `WORKFLOW_INDEX.md` for current workflow paths.
