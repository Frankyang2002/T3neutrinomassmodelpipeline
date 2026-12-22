# Numerical consolidation — phase 1 (following Lagrangian phase 10)

**Current paths:** see [phase 4 flat numerical layout](NUMERICAL_FINAL_LAYOUT.md). The following descriptions and source paths are historical.

**Historical phase-1 record.** For current module paths and the unified sequential controller, see [Numerical engine](NUMERICAL_ENGINE.md).

The research pipeline continues to remove all heavy fermions first, then all
physical heavy scalars together, then evolve SMEFT. This phase changes source
ownership, not the physical threshold equations or saved benchmark conventions.

## Inventory

The previous source tree had 643 non-cache files, of which 457 were Python.
This phase leaves 522 non-cache files under Numerical/. **110 files were relocated**
to existing reporting/study/validation namespaces, and **11 net source files
were eliminated by consolidation**. Relocation is not repository-size reduction.

| Original Numerical subdirectory | Before | After |
| --- | ---: | ---: |
| analysis | 16 | 0 |
| basis | 1 | 1 |
| benchmarks | 18 | 18 |
| configs | 19 | 19 |
| core | 6 | 5 |
| diagnostics | 28 | 0 |
| direct_one_loop | 8 | 8 |
| experimental | 54 | 51 |
| fitting | 8 | 8 |
| joint_scalar_matching | 25 | 25 |
| lo_certification | 142 | 142 |
| lo_patterns_16 | 32 | 0 |
| matching | 7 | 7 |
| orchestration | 63 | 63 |
| parallel_t3 | 123 | 123 |
| plotting | 34 | 0 |
| running | 59 | 52 |

For every one of the 643 original files, [NUMERICAL_FILE_AUDIT.csv](NUMERICAL_FILE_AUDIT.csv)
records its inspected module docstring or title, public functions/classes,
static import count, decision and current path. Import counts do not prove
reachability; command-line and dynamic callers may exist. The machine-readable
exact path ledger is [NUMERICAL_SOURCE_MOVES.json](NUMERICAL_SOURCE_MOVES.json).

## Consolidated numerical engines

| Current path | Responsibility |
| --- | --- |
| Numerical/core/State.py | Validated UV and post-F scalar-only state types |
| Numerical/core/StateVector.py | UV/EFT1 real vector packing and beta derivative packing |
| Numerical/core/GeneralCouplingLayout.py | Valid representation-dependent optional couplings |
| Numerical/core/RGBetaEvaluator.py | One InputForm parser and separate UV/EFT1 source validation |
| Numerical/running/RenormalisableRunning.py | Shared log-scale ODE integration; stage-specific state reconstruction and Majorana projection |
| Numerical/running/ThresholdBoundary.py | UV to scalar-only and scalar-only to SM state projections; not finite one-loop matching |
| Numerical/running/WilsonEvolution.py | Conditional dense complex-linear and sparse real-linear Wilson transport, including C* terms |
| Numerical/matching/GeneralScalarMassBasis.py | General real Hessian, model quadratic inventories, mixed doublet and split-real mass bases |

The existing SM Weinberg stage/evolution modules have not been collapsed:
they separate the RGE calculator from configuration and result handoff.
The shared renormalisable solver preserves the UV Majorana projection,
while the scalar-EFT solver preserves exact user-supplied physical save scales.
The distinct gamma schemas and physical-status fields remain unchanged.

## Non-production source ownership

- Reports/plotting: plots, dashboards and HTML templates.
- studies/analysis and studies/lo_patterns_16: studies of saved results and leading-order patterns.
- validation/diagnostics: diagnostic and numerical validation entry points.

No unique physics implementation or fitted input is deleted by relocation.
Certified historical hashes were not rewritten. In particular, the prior
Lagrangian consolidation invalidated one archived A(-4) source-provenance
gate: that test fails identically before and after this numerical phase.

## Checks

- Existing state, packing, RGBeta, UV and scalar-EFT unittest suites.
- 16/16 frozen benchmark structural checks, replacing the obsolete config-template diagnostic.
- 16/16 actual UV and scalar-EFT Python ODE trajectories byte-identical to phase 10
  under identical synthetic non-zero beta functions. This does not certify native beta functions.
- 16/16 solve.py synthetic UV demo summaries identical.
- Mass-basis and explicit Wilson evolution regression tests, including nonzero conjugate(C).
- All changed Python source files parse. No native Wolfram/Matchete execution.

Run locally from the repository root:

```powershell
python -m validation.diagnostics.NumericalConfigCheck
python -m pytest -q tests/test_numerical_consolidation.py tests/test_numerical_state.py tests/test_state_vector.py tests/test_beta_vector.py tests/test_rgbeta_evaluator.py tests/test_uv_runner.py tests/test_intermediate_scalar_runner.py tests/test_final_sm_boundary.py tests/test_t3_general_wilson_evolution.py
python solve.py --uv-demo all --compare --summary-only --out output/numerical_cleanup_validation
```

## Remaining work

The largest groups still need algorithm-level review: lo_certification,
parallel_t3, orchestration, running and experimental. Many versioned source
workstreams contain distinct normalization proofs, boundary schemas or
conditional calculations. Do not delete one merely because a later filename
has a higher version number. Next phases should identify their actual general
kernels, move purely validating routines only after checking their source-hash
contracts, and remove superseded drivers only with demonstrated equivalence.
