# Report ownership and cleanup

The two generated output roots are deliberately different:

- `output/`: machine-readable physics, matching/RGE artifacts, numerical JSON and generated configuration candidates. Tracked by Git if the user chooses to commit them.
- `Reports/output/`: human-readable PDFs, TeX sources, figures, HTML dashboards and readable CSV summaries. Existing ignore policy has not been changed.

This update does **not** clear either generated output directory. It changes maintained sources and removes only four historical unreferenced PNGs from the old `Reports/figure/` source tree. The cumulative installer archives previous cleanup history; the new report retirement archive contains original bytes of removed report sources and graphics. Refer to `REPORTS_COMPACT_MOVES.json` for the full relocation/retirement ledger.

## Numerical ownership

- `Numerical/Workflow.py`: integrated calculation and atomic raw diagnostic JSON persistence.
- `Numerical/diagnostics/TrajectoryDiagnostics.py`: trajectory sampling, fitted-point recomputation, saved optimiser validation and raw diagnostics.
- `Numerical/diagnostics/WeinbergDiagnostics.py`: evaluate final C5 hard/direct/combined and sample fixed-order intermediate direct mixing (not an LLSS self-running insertion).
- `Numerical/optimisation/SensitivityScan.py`: benchmark sensitivity calculation.
- `Numerical/optimisation/YukawaSimilarity.py`: Yukawa grouping, distances and candidate configurations; raw defaults now under `output/full/yukawa_grouping`, readable CSV under `Reports/output/full/yukawa_grouping`.

## Report ownership

- `Reports/NumericalResults.py`: bridge from the integrated pipeline to plotting and run status.
- `Reports/diagnostics/BestFitDiagnostics.py`: render saved best-fit JSON; existing CLI may request calculation first. A raw output path under repository `output/` automatically mirrors to `Reports/output/`; explicit custom destinations retain their former behavior or use `--report-dir`.
- `Reports/GeneralSymbolicPresentation.py`: includes saved Wolfram expression to TeX conversion.
- `Reports/GroupFactorReports.py`: writes stage TeX, augments actual F-first C12 projection, then compiles each document once.
- `Reports/plotting/InteractiveModelComparison.py`: common cross-model and within-model dashboard data and rendering without filesystem staging.
- Other independent analytical report and plot generators remain.

## Commands

```powershell
python -B -m Reports.BuildCombinedAnalyticalReports --help
python -B -m Reports.plotting.BuildComparisonReports --help
python -B -m Reports.plotting.InteractiveModelComparison --help
python -B -m Numerical.optimisation.YukawaSimilarity --help
python -B -m Numerical.diagnostics.TrajectoryDiagnostics --help
python -B -m Reports.diagnostics.BestFitDiagnostics --help
python -B -m unittest tests.test_reports_compact tests.test_final_numerical_layout tests.test_workflow_layout tests.test_streamline tests.test_organised_optimisation
```

No matching formula, beta function, boundary operation, or threshold ordering was intentionally modified. Native end-to-end Wolfram regeneration is not verified by this cleanup.
