"""Presentation bridge for the integrated numerical workflow."""
from __future__ import annotations

from pathlib import Path
from common.RunRecords import RunRecord
from Numerical.Workflow import (
    PIPELINE_NUMERICAL_CONFIG_KIND,
    is_pipeline_numerical_results_config,
    run_numerical_diagnostics,
)
from Reports.plotting.RunningResultFigures import generate_running_result_figures

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW_OUTPUT_ROOT = PROJECT_ROOT / "output"
REPORT_OUTPUT_ROOT = PROJECT_ROOT / "Reports" / "output"


def _report_figure_dir(record: RunRecord) -> Path:
    """Return the presentation-output directory corresponding to one raw run.

    Raw numerical data remains under ``output/`` while presentation-ready
    figures mirror the study/model path under ``Reports/output/``.
    """

    output_dir = Path(record.output_dir).resolve()
    raw_root = RAW_OUTPUT_ROOT.resolve()

    try:
        relative_run_dir = output_dir.relative_to(raw_root)
    except ValueError as exc:
        raise ValueError(
            "Pipeline numerical figure output expects record.output_dir to be "
            f"inside the project raw-output root {RAW_OUTPUT_ROOT}; got "
            f"{record.output_dir}."
        ) from exc

    return REPORT_OUTPUT_ROOT / relative_run_dir / "figures"


def run_pipeline_numerical_results(
    record: RunRecord,
    numerical_config: Path,
) -> bool:
    """Generate raw diagnostics and presentation figures for one pipeline record."""

    summary = record.summary
    print(
        f"  {record.name}: starting integrated numerical results...",
        flush=True,
    )

    try:
        figure_dir = _report_figure_dir(record)
        diagnostics_path = run_numerical_diagnostics(record, numerical_config)
        figure_dir.mkdir(parents=True, exist_ok=True)
        generate_running_result_figures(
            diagnostics_path,
            figure_dir,
        )

    except Exception as exc:
        summary["PipelineNumericalResultsStatus"] = "Failed"
        summary["PipelineNumericalResultsError"] = str(exc)
        print(
            f"  {record.name}: integrated numerical results failed: {exc}"
        )
        return False

    summary["PipelineNumericalResultsStatus"] = "Success"
    summary["PipelineNumericalResultsConfig"] = str(
        Path(numerical_config).resolve()
    )
    summary["RunningDiagnosticsFile"] = (
        diagnostics_path.relative_to(record.output_dir).as_posix()
    )
    summary["RunningFiguresDirectory"] = (
        figure_dir.relative_to(PROJECT_ROOT).as_posix()
    )

    print(
        f"  {record.name}: integrated numerical results=Success"
        f" -> {figure_dir}",
        flush=True,
    )
    return True

