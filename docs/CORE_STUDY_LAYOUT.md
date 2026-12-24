# Core ownership and historical study retirement

The maintained physics ordering is unchanged: UV → all BSM fermions out → scalar EFT → all BSM scalars out → SMEFT.

## Ownership
- `Lagrangian/model/ScalarInventory.py` and `SymbolicStudy.py`: symbolic model inventory and verification.
- `Numerical/optimisation/FullStudy.py`, `BenchmarkSensitivity.py`, `YukawaGrouping.py`: frozen fitted references and retained generic sensitivity/grouping routines.
- `common/T3Study.py`: model selection and study request construction.
- `Numerical/observables/NeutrinoMass.py`: symbolic C5-to-mass conversion; `LowEnergyNeutrino.py`: explicit low-energy preparation; `Neutrinos.py`: shared numerical observable calculation, trajectory and JSON output stage.
- `Reports/plotting/BuildComparisonReports.py` and `PlotGeneralT3C5Running.py`: reusable plot/report rendering.
- Historical report CLIs were retired after extracting `load_reference` (conditional rough-fit module) and `fixed_for_model` / `reference_with_lambda` (retained general all-16 benchmark study).

## Retirement
The optional archive preserves original paths and SHA-256 digests. It is not installed. The LO-pattern campaign, thesis-only reports, frozen-report reconstruction and unused study drivers are not part of the maintained solver. Remaining studies still have references from retained validation, tests or workflows; their physics is not promoted to certified status by this reorganisation. Existing saved outputs and configurations are kept.

| Domain | Sources before | Sources after |
| --- | ---: | ---: |
| `model/` | 5 | 0 |
| `physics/` | 5 | 0 |
| `t3/` | 1 | 0 |
| `studies/` | 138 | 54 |
| `Reports/` | 62 | 38 |
| `Reports/studies/` | 18 | 0 |
| `Numerical/` | 39 | 44 |
| `Lagrangian/` | 56 | 58 |
| `common/` | 9 | 10 |
| `tools/` | 27 | 25 |

Total maintained executable sources: 1070 → 954.

See `CORE_STUDY_RETIREMENTS.json` for exact moves and retirements. Native Wolfram/Matchete calculations require external software and stored-source certificates; no new physical certification is implied.
