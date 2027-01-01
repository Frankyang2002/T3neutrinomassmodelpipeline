# Numerical: shared execution and benchmark search

This release builds on the four-phase numerical consolidation. It does not change
the EFT ordering: UV -> remove all fermions at MF -> EFT1 -> remove all
scalars at MS -> SMEFT. No physical matching certification is upgraded.

## Maintained ownership

- Numerical/Pipeline.py: `evaluate_cartesian_case(point, ...)` constructs the
  boundary and evaluates it without creating per-point JSON or NPZ files.
  `evaluate_endpoint(w, wa, b, ba, ...)` owns scalar threshold orchestration,
  SMEFT continuation and observables, returning the report and named array
  groups. `run_cartesian_case(config, output_dir, ...)` remains the saved API.
- Numerical/interfaces/Endpoint.py: EFT1 boundary schema and validation,
  saved manifest/tensor loading, hashing and serialization. `run_case` calls
  the same Pipeline calculation, writes the original NPZs and manifest with
  real file hashes. In-memory evaluation has no file hashes. Point-bound
  finite LLSS inputs require explicit source_path and are not accepted for
  parameter optimisation.
- Numerical/interfaces/OperatorBasis.py: ordered native Matchete LLSS
  components, without assuming canonical Wilson normalization.
- Numerical/interfaces/RGBetaInputs.py: RGBeta export initial-state and
  numerical boundary adapters, including saved-kernel CLI.
- Numerical/optimisation/Scan.py: both backends use the common configured
  evaluator. Cartesian scans/fits now evaluate in memory.
- Numerical/optimisation/BenchmarkSearch.py: the same Sobol plus local
  least-squares search works with the explicit Cartesian or original
  RGBeta/source-C5 backend. The source workflow and legacy cache signature
  remain supported; Cartesian has its own cache filename by default and
  signature (backend, base state, target, numerical settings, parameter
  profile and search settings). A Cartesian config must explicitly supply
  its parameters and a model-consistent base state; it cannot retarget a
  representation-specific tensor or reuse point-bound finite LLSS.
- Numerical/optimisation/BenchmarkParameters.py: both benchmark application
  and scan evaluation use the same checked dotted bindings.
- Numerical/interfaces/CoefficientEvaluation.py: maintained saved-source C5
  trajectory adapter. Still needed for original benchmarks.
- validation/matching/numerical_reference/: NativeCoefficients.py,
  EvaluateC5.wl and EvaluateNativeC5.wl are relocated here; all in-repository
  reference consumers updated. Their conditional coefficient conventions
  are preserved, but native Wolfram execution was not available. No
  compatibility stub is left in Numerical for private reference imports.
  The exact source moves are recorded in NUMERICAL_ALL_PHASES_MOVES.json.

## Interface consolidation

The former Numerical/sources directory no longer exists. Its five maintained
files are in Numerical/interfaces. ScalarBasis.py now sits next to
ScalarMassBasis.py in matching/mass_basis, preserving its exact original
function implementations and native coordinates. MasterBoundary.py and
WilsonContracts.py moved to validation/rge/source_response along with the
validation-only CertifiedFermionBoundaryAdapter.py from RGE/running/intermediate.
This prevents the RGE core from importing the moved diagnostic boundary tools.
CouplingMap.py had no active source callers and has been retired; its full
original source is in the optional T3_Retired_Numerical_References.zip, not
installed. Old import paths intentionally have no compatibility stubs.
All in-repository imports and active source-file paths were updated. The
move ledger preserves original file hashes and function-level matching
parity pins; historical provenance files are not rewritten.

## Size

Numerical: 41 -> 38 Python/Wolfram files (14,850 -> 13,975 lines).
Interfaces: 9 -> 5 files (3,189 -> 1,494 lines); Endpoint.py 464 -> 173.
Pipeline.py is now 1,031 lines because the endpoint orchestrator moved there;
no second threshold calculation or IVP was introduced. Overall active
Python/Wolfram source count: 725 -> 724. Other removals from the core are
relocations rather than deletions. The installer removes project bytecode
and empty directories while leaving existing output results untouched.

## Commands (repository root)

    python -B -m Numerical.optimisation.BenchmarkSearch examples/cartesian_benchmark.json --out output/cartesian_benchmark_demo/benchmark.json
    python -B -m Numerical.optimisation.Scan examples/cartesian_scan.json
    python -B -m Numerical.optimisation.Fit examples/cartesian_scan.json --seed-result output/cartesian_scan_demo/scan.json --active-count 1 --max-nfev 2 --output output/cartesian_scan_demo/fit.json
    python -B -m unittest tests.test_parameter_scan tests.test_final_numerical_layout tests.test_numerical_consolidation

The benchmark example is a two-point synthetic A(-4) demonstration with one
coordinate and a deliberately short local refinement. It is not a viable
neutrino oscillation fit. The CLI uses the same benchmark cache and
refinement code as the saved-source workflow. The target path is relative
to the repository root (or absolute). The Cartesian backend is conditional,
not complete native matching. A different model requires its own explicit
base state and coordinate bindings.

## Verification

All 16 general-quartic Cartesian UV demos, in both strict_one_loop and
rge_improved modes, reproduced every saved NPZ array exactly (32 comparisons
with maximum absolute difference 0). The two-point Cartesian Sobol example
ran with no failed points and local refinement reduced chi2 from 929020.01
to 887653.02. It remained BestAvailable, not Accepted. The source-only
portable app also ran A(-4) with general quartics and both counting modes.
The preceding focused regression set (51 tests) passed, including saved/in-memory
array equality, no NPZ output from memory evaluation, unchanged input,
benchmark cache reuse and mode/model guards. The wider suite's existing
A(-4) source-fingerprint error remains fail-closed; it needs a regenerated
native CG source witness, not an updated expected hash to force a pass.
Native Wolfram/Matchete/RGBeta execution was unavailable here.

The interface consolidation separately reproduced every saved numerical array in all 32 model/mode comparisons exactly, passed the 36-test layout suite (35 pass, 1 skip), and executed the source-only portable example. No native certification is claimed.
