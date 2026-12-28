# Repository layout

The maintained calculation follows UV → integrate out all BSM fermions → scalar EFT → integrate out all BSM scalars → SMEFT. The supported entry points are `pipeline.py`, `solve.py` and `full16_symbolic.py`.

| Domain | Owner |
| --- | --- |
| Field content, interactions, model inventory and symbolic study | Lagrangian/model, Lagrangian/interactions |
| Matching and scalar mass bases | Lagrangian/matching |
| Beta functions and symbolic RGE derivation | RGE |
| Numerical matching, IVPs, optimisation and observables | Numerical |
| Model identities and common orchestration | common |
| Scientific diagnostics and independent conditional checks | validation |
| Conditional research references (not production) | validation/matching/conditional, validation/provisional |
| General plotting and reporting | Reports |
| Test entry point | tests/RunTests.ps1 |
| Tests | tests |
| Inputs and examples | configs/defaults, configs/targets, configs/benchmarks, validation/matching diagnostic inputs, examples |
| Documentation and saved results | docs, output |

See [core and study consolidation](CORE_STUDY_LAYOUT.md) and [current workflow index](WORKFLOW_INDEX.md). Former historical layouts are documented in the migration ledgers. The `t3`, `model`, `physics`, `research`, `scripts`, `Reports/studies` and `studies/lo_patterns_16` trees no longer exist in maintained source. The standalone tools, audit, benchmarks and studies trees have also been retired or consolidated. See [input and maintenance layout](INPUT_MAINTENANCE_LAYOUT.md).

See [physics validation consolidation](PHYSICS_VALIDATION_LAYOUT.md) for the current validation responsibilities and optional historical archive.
