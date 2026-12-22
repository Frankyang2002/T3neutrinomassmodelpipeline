# Research, validation, study and report consolidation

This revision is a local source cleanup of the previous no-scripts package. It
does not regenerate native matching evidence or change the EFT order:
UV -> all BSM fermions at MF -> EFT1 evolution -> all BSM scalars together at
MS -> SMEFT and neutrino observables.

## Actual scope

122 former source paths are retired or consolidated (including superseded
scripts, legacy launchers, and historical fitting/report campaigns). 14 other
files are relocated by scientific responsibility. Previous source and original
hashes are identified in STREAMLINE_RETIREMENTS.json and STREAMLINE_MOVES.json.
The cumulative cleanup manifest lists every full replacement and deletion path.
Old thesis commands and their exact historical report/optimisation checkpoints
are deliberately no longer maintained; the previous no-scripts bundle contains
their original source. Saved scientific input/output files were not rewritten by
the installer. A replacement path indicates where a retained equivalent
command or implementation lives; a null replacement records retirement, not
a claim that a historical campaign can be reproduced exactly by the new solver.

### Benchmark workflows

- research/orchestration/LambdaRefit.py implements the shared preparation,
  cross-evaluation, analysis, and both original/adaptive fit strategies formerly
  split across three fixed-coupling entrypoints. The 1e-9 preset keeps the
  adaptive Sobol algorithm and its bounds; the 5e-9 and 5e-10 presets keep the
  original Sobol algorithm. Default metadata keys and checkpoint conventions
  are retained for archived inputs. These are legacy **saved-artifact** fits,
  not the primary pipeline nor validated new physical full-general matching.
- research/orchestration/LambdaComparison.py replaces the separate comparison
  wrappers; its explicit preset selects the saved fitting results. It no longer
  depends on a separate module mutating the refit's globals on import.
- validation/matching/DiagnoseT3All16FermionThreshold.py now covers the
  A(-4)-only diagnostic including optional tighter source-sum tolerance and
  largest tensor components, while keeping the B/C source-scale caution.

Commands from the project root (PowerShell):

    $env:PYTHONDONTWRITEBYTECODE = "1"
    python -B -m research.orchestration.LambdaRefit --preset 1e-9 --help
    python -B -m research.orchestration.LambdaRefit --preset 5e-9 --help
    python -B -m research.orchestration.LambdaRefit --preset 5e-10 --help
    python -B -m research.orchestration.LambdaComparison --preset 5e-10 --help
    python -B -m validation.matching.DiagnoseT3All16FermionThreshold --models A_-4 --source-additivity-rtol 1e-11

A full historical fit requires the correct saved benchmark artifacts. Review
the command options; do not substitute the synthetic numerical benchmark for
native source inputs.

### Responsibility

- model/SymbolicStudy.py, model/ScalarInventory.py, model/FullStudy.py own
  the public symbolic/inventory and existing full-study orchestration.
  The current root pipeline.py subcommands still provide the primary API.
- Lagrangian/matching/native/conditional/ owns the native hard-soft and scalar
  profile fragments already loaded by Thresholds.wl. The expanded Wolfram
  programs are byte-identical; the file-path-inclusive source-tree hash changes,
  so native source-pinned artifacts may require fresh regeneration.
- Reports/latex/Formatting.py (pure formatting), Compiler.py (LaTeX invocation),
  RGEExpressions.py (RGE expression preparation) and GroupFactorTables.py
  (group-factor tables/data) split large report document writers along
  responsibility boundaries. The 90 extracted definitions have identical
  Python ASTs; public imports remain available from the original report modules.
- Nine synthetic unittest suites are now in tests/python/ with discoverable
  test names. These 48 tests already passed before relocation.
- V1 of the B(-1) native portal/self-energy check was explicitly superseded
  by V2, which corrects the false portal identity assumption. Retain the V2
  independent check, not the known incorrect V1 implementation.

See the current WORKFLOW_INDEX.md and STREAMLINE_RETIREMENTS.json for command
replacements. Remaining distinct conditional calculations, independent
normalisation references, and native source checks are kept rather than
claiming they are redundant or certified.

## Verification

- All-16 synthetic UV numeric benchmark summary CSV: byte-identical.
- Symbolic self-test: 16 models, six extra Yukawa assignments, two mixed scalar
  masses, SU(2) factors; scalar manifest sync passed.
- Python unittest selection: 561 tests, 557 pass, 3 skipped, 1 pre-existing
  fail-closed A(-4) Class-A CG source hash discrepancy. The six main-layout
  assertions also pass when invoked directly.
- 90 extracted report definitions and expanded native matching programs
  preserve source parity. The preset preparation regression checks seed
  scaling, not a fresh physics fit.
- Native wolframscript/Matchete/RGBeta execution and pytest-only collection are
  unavailable in this environment. A source/hash mismatch must not be
  overridden merely to make a test pass.

The 50–70% target discussed for these four directories remains a longer-term
goal: unique physics and test-covered paths are retained when equivalence
cannot be established. Do not infer that the existing sequential full-general
physics is now certified or complete. No GitHub operations are performed.
