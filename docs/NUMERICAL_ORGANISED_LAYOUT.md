# Numerical organisation: phases 1–7 (complete)

**Superseded layout:** see [four-phase numerical consolidation](NUMERICAL_ALL_PHASES.md) for the current paths and Cartesian scan/fit backend.

Subsequent RGE consolidation: [RGE phases 1–3](RGE_PHASE_1_3.md). The counts and verification below describe the numerical-organisation release; the later RGE cleanup adds sources/WilsonContracts.py and brings both opt-in numerical Wilson candidates into running/WilsonBeta.py.
The required order is UV -> integrate out all F -> scalar EFT ->
integrate out all S at one common threshold -> SMEFT.

## Current ownership
| Path under Numerical/ | Responsibility |
| --- | --- |
| Pipeline.py | Common all-fermion-first scheduler, RGBeta adapters, explicit and supplied-C5 continuation |
| State.py | Validated numerical states and vector layouts |
| Config.py | Configuration |
| running/IVP.py | Single SciPy IVP backend and scale validation |
| running/BetaFunctions.py | Evaluate and validate source RGBeta expressions |
| running/Renormalisable.py | Source-driven UV and intermediate scalar segment integration |
| running/Cartesian.py | Restricted real-Cartesian physical beta and background transport |
| running/WilsonBeta.py | Seven-term master beta and restricted light beta kernels |
| running/Wilson.py | Wilson representation, conditional source gamma and evolution |
| running/SMEFT.py | SM+Weinberg beta functions and evolution |
| matching/MassBasis.py | All scalar and heavy-fermion mass-basis calculations |
| matching/FermionMatching.py | Common F threshold matching |
| matching/ScalarMatching.py | Common S threshold matching |
| sources/OperatorBasis.py | Ordered Matchete operator tensor conversion |
| sources/CouplingMap.py | Numerical coupling dictionary from explicit component polynomials |
| sources/CoefficientEvaluation.py | Existing symbolic Weinberg evaluation and renormalisable trajectory handoff |
| sources/NativeCoefficients.py | Conditional full-general source coefficient evaluation; distinct text/channel and mixed source contracts preserved |
| sources/Endpoint.py | Read/validate saved Wilson and background manifests, common scalar matching and result serialization |
| sources/CartesianInputs.py | Compact input formats and conditional Cartesian background/Wilson endpoint preparation |
| sources/RGBetaInputs.py | General RGBeta input validation, running snapshots and external matching-kernel entrypoint |
| sources/EvaluateC5.wl | Text Mathematica evaluator |
| sources/EvaluateNativeC5.wl | Native Mathematica evaluator |
| observables/Neutrinos.py | Mass matrix and neutrino observables |
| observables/OscillationLikelihood.py | Oscillation prediction vector, target covariance and Gaussian chi-square |
| optimisation/Scan.py | Generic deterministic scans, shared T3 point evaluator and scan command |
| optimisation/ScanConfig.py | Parse and validate scan inputs and bind parameters into the UV state |
| optimisation/BenchmarkParameters.py | Benchmark bounds, Sobol sampling, representation retargeting and parameter application |
| optimisation/BenchmarkSearch.py | Automatic benchmark search, local refinement, selection and compatible-cache reuse |
| optimisation/Fit.py | Local sensitivity screening, residual optimisation, seed and result handling |

Folders are lowercase Python packages, to avoid Windows case-only path
collisions with earlier versions. The old running package name is reused;
its __init__.py reexports the existing research API and contains no physical
implementations. New core code imports the actual submodule directly.

The source-specific heavy fermion Takagi/SVD and Cartesian mass basis
conventions have been moved together, not assumed physically interchangeable.
The two Mathematica files retain their original bytes. No new physics
matching or beta-function derivation is claimed. No numerical input contracts have
been retired in these phases. Legacy source-based endpoint C5 must not be
indiscriminately combined with explicit Wilson evolution.

## Phase 3: shared execution

`run_fermion_first` is the common scheduler for UV evolution, the common
fermion boundary, and evolution of the scalar-only EFT. The RGBeta
renormalisable/benchmark/explicit-Wilson paths use `run_rgbeta_stages`;
the restricted Cartesian UV background uses the same scheduler with packed
real Cartesian coordinates. The latter still prepares its conditional
hard coefficient using its previous MS mass/background assumptions; moving
the scheduler does not establish a new physical matching calculation at MF.

`run_matched_smeft` is the common continuation from an already scalar-matched
C5 at MS. Three distinct input contracts remain:

- `run_sequential`: source-supplied F tensor, seven-term explicit Wilson
  evolution, common scalar pair bubble matching, SMEFT. RGE-improved and
  conditional, not certified complete finite one-loop matching.
- `run_with_endpoint_c5`: source-supplied final-C5 evaluator on the
  renormalisable trajectory, then SMEFT. No additional scalar bubble or
  explicit EFT1 Wilson evolution (the source may already include logs).
- `run_case` (Endpoint.py): validated saved EFT1 endpoint, common joint
  scalar matching, SMEFT. Preserves strict/improved counting and match-only
  mode; does not claim to execute the supplied UV or EFT1 stages again.

The compact controller prepares its endpoint through CartesianInputs.py
and uses run_case. Historical Pipeline import names remain aliases to actual
implementations; current CLI input paths use owning modules directly.
No change to symbolic source certification or archived hashes.

## Phases 4–7: shared optimisation, responsibility-based layout and cleanup

Scan and fit use the same `build_configured_evaluator` in
`Numerical/optimisation/Scan.py`. Its per-point evaluator calls
`Pipeline.run_with_endpoint_c5`, with the supplied coefficient builder
called once at MS. Sobol and sensitivity workflows also use this point
evaluator. No source-specific matching implementation was replaced with an
approximation. The plotting/reporting route retains its sampled trajectory
and contribution diagnostics.

Benchmark selection is a normal numerical run dependency, so it belongs
in optimisation/, not a research-only directory. Controlled T1/T2/T3
sensitivity studies now live at studies/analysis/BenchmarkSensitivity.py.
The Gaussian likelihood belongs to observables/, not the optimiser.
Old flat Scan.py/Fit.py are deleted rather than kept as compatibility
wrappers. Repository callers were updated to the owning files; past
external Python imports must also migrate. Historical provenance labels are
unchanged. Removed the unused _npz stub which always raised, and eliminated
the duplicate configured point-evaluator setup. Distinct physical and input
contracts, and the two JSON serialization formats, are retained.

Numerical/ contains 35 source files including five package markers plus its
root marker, compared with 30 in phase 3. Python lines decrease from 14,157
to 13,778; the new research sensitivity module is outside Numerical/.
The old Scan.py (2,784 lines) and Fit.py (1,491 lines) no longer exist.
MassBasis.py (1,290 lines) is intentionally preserved as a single physical
mass-basis owner. Fit.py (972 lines) and BenchmarkSearch.py (884 lines)
are the largest remaining optimisation modules. The common Pipeline.py is
695 lines. File count is not a target in itself.

## Verification

- 31 focused unittest cases passed, including all-16 exact point-evaluator
  parity (chi-square, prediction, whitened residuals; synthetic supplied
  C5 at MS), shared fit factory, existing Sobol search/refinement functions,
  sensitivity and layout tests.
- 367 selected regression cases: 363 passed, 3 skipped, 1 blocked by the
  pre-existing A(-4) T3Topology.wl archived source digest mismatch.
- 16 synthetic Cartesian UV-to-SMEFT CSV benchmark rows (strict and improved)
  byte-identical to phase 3.
- All 16 nonzero synthetic source UV/EFT1 trajectories exactly match the
  stored baseline; all 16 RGBeta snapshot JSON records are byte-identical.
- 43 distinct moved symbol imports verified; scan, fit and RGBeta CLI help work.
- Native Wolfram/Matchete/RGBeta matching was not rerun. The complete pytest
  suite could not be run because pytest is unavailable in this environment.
  No prior physics certification is expanded by these checks.

Run from the repository root:
```powershell
$env:PYTHONDONTWRITEBYTECODE = "1"
$env:OPENBLAS_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
python -B -m unittest tests.test_organised_optimisation tests.test_final_numerical_layout tests.test_numerical_consolidation tests.test_numerical_retirement tests.test_unified_numerical_engine tests.test_final_c5_bridge tests.test_final_c5_trajectory_adapter
python -B solve.py --uv-demo all --compare --summary-only --out runs/numerical_organised_final_check
python -B pipeline.py scan --help
python -B pipeline.py fit --help
```

This completes the numerical organisation plan. Subsequent physics improvements
are distinct from this refactor and would require native source verification.
