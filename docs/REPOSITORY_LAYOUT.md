# Repository layout after cleanup

## Supported entry points

Run from the repository root. Primary interfaces are `pipeline.py`,
`solve.py`, and `full16_symbolic.py`. The matching workflow remains
UV -> integrate out all BSM fermions -> scalar EFT -> integrate out all BSM
scalars -> SMEFT. See [Lagrangian cleanup](LAGRANGIAN_REFACTOR.md) for
consolidated modes and retired scripts.

| Domain | Project directory |
| --- | --- |
| UV Lagrangian | Lagrangian/model, Lagrangian/interactions |
| Physical matching and mass bases | Lagrangian/matching |
| D(-2) sequential matching | Lagrangian/matching (Thresholds.wl) |
| Renormalization group | RGE |
| Numerical running, matching, fits | Numerical |
| Numerical diagnostics | validation/diagnostics |
| Numerical research analysis and LO patterns | studies/analysis, studies/lo_patterns_16 |
| Numerical plots and report generation | Reports/plotting, Reports/ |
| Supported general commands and shared launchers | scripts/ |
| A(-4), D(-2), B/C and mixed research | scripts/aminus4, scripts/dminus2, scripts/mixed |
| Matching and running studies | scripts/matching, scripts/running |
| Leading-order and parallel studies | scripts/leading_order, scripts/parallel |
| Native Lagrangian validation | validation/lagrangian/ |
| Validation and numerical fits | scripts/validation, scripts/fitting |
| Reports, plots and study-specific drivers | scripts/reporting, scripts/studies |
| Tests | tests/ |
| Saved results and historical evidence | output/, Reports/, audit/ |

162 standalone Python scripts were moved from scripts/ into the domain
folders. Each was checked for direct executable references from other
repository sources and configuration files, relative imports, sibling
imports, and ambiguous use of __file__. The repository root calculation
is adjusted by one parent. This is a static audit, not proof of executing
all research programs. Direct callers and dynamically coupled or
provenance-linked sources are left at their existing paths.

The exact mapping of old to new paths is [SCRIPT_MOVES.json](SCRIPT_MOVES.json).
For example, instead of the former root-level command, run:

```powershell
python -X utf8 -m research.lo_certification.workflows.RunLOSpinorHardThreshold --help
python -X utf8 -m validation.matching.VerifySixT3SelfBilinearBatch --help
```

The code is retained as editable Python and Wolfram source. There are no
bytecode replacements or new compatibility wrapper files. Historical data,
output hashes, benchmark configurations and one-off archived evidence
remain in the repository. Regenerate current-source fingerprints when
rerunning native certificates; do not alter archived reports to match new
paths or hashes. A historical report may therefore mention a retired
entry point or an old source path. Use the move map and mode table to
locate the replacement.

The Lagrangian tree now has 14 Python/Wolfram source files (105 before
cleanup, 54 after Phase 3, 24 after Phase 4 and 18 after Phase 6). The
model/, interactions/ and matching/ directories contain 4, 3 and 7 files
respectively. No loose sources remain at the Lagrangian root.
The independent scalar reference fixture and mixed scalar diagnostics
are in validation/lagrangian/. All scalar generation is in ScalarPotential.wl,
all basis transport is in MassBasis.wl, and native threshold workflows
dispatch through Thresholds.wl. See the final 14-file map in
[LAGRANGIAN_REFACTOR.md](LAGRANGIAN_REFACTOR.md#phases-710-final-lagrangian-consolidation-14-sources).

The objective is to eliminate verified duplicates and obsolete study
entry points, not merge physically different boundary contracts merely
to reach a file-count target.

Phase 6 shares the scalar-threshold registry, mass-label and RawJSON CG
reconstruction inside MassBasis.wl, retaining separate boundary protocols.
See [Lagrangian cleanup](LAGRANGIAN_REFACTOR.md#phase-6-model-derived-scalar-threshold-reconstruction).

See [Numerical consolidation](NUMERICAL_REFACTOR.md) and [full file inventory](NUMERICAL_FILE_AUDIT.csv) for the numerical cleanup.
