from __future__ import annotations

import os

import re
import shutil
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
from typing import Iterable

from common.RunRecords import RunRecord


# Human-readable reports are kept separate from machine-readable pipeline output.
PROJECT_ROOT = Path(__file__).resolve().parent.parent
REPORT_OUTPUT_DIR = PROJECT_ROOT / "Reports" / "output"

# These are presentation metadata matching the RunModel invocation convention.
EFT_ORDER = 5
LOOP_ORDER = 1


# ---------------------------------------------------------------------------
# Shared report notation
# Presentation-only: no matching normalization or RGE physics is defined here.
# ---------------------------------------------------------------------------

from Reports.latex.Formatting import (
    PAPER_SYMBOL_LATEX,
    RGBETA_SYMBOL_OVERRIDES,
    RENDERED_PAPER_REPLACEMENTS,
    latex_document_preamble,
    paper_symbol_latex,
    rgbeta_symbol_latex,
    BETA_LATEX_OVERRIDES,
    beta_symbol_latex,
    paper_notation_key_lines,
    apply_paper_notation,
    normalise_physics_latex,
    summary_fraction,
    latex_fraction,
    record_quantum_numbers,
    latex_model_heading,
    split_latex_equation,
    latex_aligned_block,
    split_latex_terms,
    FIELD_PATTERNS,
    latex_field_signature,
    grouped_lagrangian_terms,
    field_signature_label,
    FIELD_SIGNATURE_ORDER,
    field_signature_sort_key,
    _term_chunks,
    matrix_cell,
    latex_escape_text,
    latex_status,
    append_report_expression,
)

# RGBeta's raw special-cross symbol historically renders with its explicit
# field-content name before the later paper-notation cleanup. Keep that
# presentation behavior explicit rather than hiding it in RGEComparison.
# ---------------------------------------------------------------------------
# Stage-aware report paths
# Consolidated from the former Reports/StageReports.py module.
# ---------------------------------------------------------------------------

def final_eft_stage_label(records: Iterable[object]) -> str:
    """Return the final recorded physical EFT-stage label.

    Stage labels come from each run's physical threshold metadata. If no
    stage metadata is available, use the neutral fallback ``EFT`` rather than
    assuming the ordinary-T3 ``S1,S2`` field content.
    """
    for record in records:
        stages = getattr(record, "eft_stages", None)
        if stages:
            return stages[-1].label

    return "EFT"


def lagrangian_report_path(
    stage_label: str,
    report_root: Path | None = None,
) -> Path:
    root = report_root or REPORT_OUTPUT_DIR
    return root / "Lagrangian" / f"{stage_label}.tex"


def rge_report_path(
    stage_label: str,
    report_root: Path | None = None,
) -> Path:
    root = report_root or REPORT_OUTPUT_DIR
    return root / "RGE" / f"{stage_label}.tex"


def group_factor_report_path(
    stage_label: str,
    report_root: Path | None = None,
) -> Path:
    root = report_root or REPORT_OUTPUT_DIR
    return root / "GroupFactors" / f"GF_{stage_label}.tex"


def c5_report_path(report_root: Path | None = None) -> Path:
    root = report_root or REPORT_OUTPUT_DIR
    return root / "Lagrangian" / "C5.tex"


# ---------------------------------------------------------------------------
# LaTeX/report helpers
# ---------------------------------------------------------------------------


# The Lagrangian builder currently prints the generic T3 heavy fields as
# NewScalar1, NewScalar2 and N. These names are translated here into the
# physical labels S1, S2 and F used by the pipeline.
# ---------------------------------------------------------------------------
# Primary Lagrangian report
# ---------------------------------------------------------------------------

def write_lagrangian_report(records: list[RunRecord]) -> Path:
    """Create the concise human-facing Lagrangian and Weinberg report."""

    output_path = REPORT_OUTPUT_DIR / "lagrangian_report.tex"

    lines: list[str] = [
        *latex_document_preamble(
            "10pt",
            "margin=1.7cm",
            "amsmath,amssymb,adjustbox,booktabs,array,longtable",
            r"\allowdisplaybreaks[4]",
            r"\setlength{\emergencystretch}{3em}",
        ),
        r"\section*{T3 Lagrangian and Weinberg-operator report}",
        *paper_notation_key_lines(),
        rf"EFT order: ${EFT_ORDER}$; loop order: ${LOOP_ORDER}$.",
        (
            r"Implementation names are translated into physics notation: "
            r"$S_1,S_2,F$ denote the new fields and "
            r"$\mathcal{I}^{(n)}$ denotes the $n$th independent gauge-invariant "
            r"tensor contraction when more than one invariant exists."
        ),
    ]

    if not records:
        lines.append(r"No models were run.")

    for model_number, record in enumerate(records, start=1):
        summary = record.summary

        if model_number > 1:
            lines.append(r"\clearpage")

        lines.extend(
            [
                rf"\subsection*{{$" + latex_model_heading(record) + r"$}",
                r"\begin{center}",
                r"\begin{tabular}{>{\bfseries}l l >{\bfseries}l l}",
                r"\toprule",
                (
                    r"Build & "
                    + latex_status(summary.get("BuildStatus"))
                    + r" & Matching & "
                    + latex_status(summary.get("MatchingStatus"))
                    + r" \\"
                ),
                (
                    r"T3 ingredients & "
                    + latex_status(summary.get("T3IngredientsPresent"))
                    + r" & Weinberg extraction & "
                    + latex_status(summary.get("WeinbergExtractionStatus"))
                    + r" \\"
                ),
                r"\bottomrule",
                r"\end{tabular}",
                r"\end{center}",
            ]
        )

        accepted = summary.get("AcceptedInteractions", [])
        lines.append(r"\subsubsection*{Accepted interactions}")

        if accepted:
            lines.append(
                ", ".join(
                    rf"\texttt{{{latex_escape_text(name)}}}"
                    for name in accepted
                )
                + "."
            )
        else:
            lines.append(r"\textit{No accepted interactions were reported.}")

        append_report_expression(
            lines,
            r"BSM free Lagrangian $\mathcal{L}_{\mathrm{free}}$",
            summary.get("FreeLagrangianLaTeX", ""),
            summary.get("FreeLagrangianConversionSuccess") is True,
        )
        append_report_expression(
            lines,
            r"Interaction Lagrangian $\mathcal{L}_{\mathrm{int}}$",
            summary.get("InteractionLagrangianLaTeX", ""),
            summary.get("InteractionLagrangianConversionSuccess") is True,
        )
        append_report_expression(
            lines,
            (
                r"BSM-induced EFT contribution "
                r"$\Delta\mathcal{L}_{\mathrm{EFT}}$"
            ),
            summary.get("BSMEFTLagrangianLaTeX", ""),
            summary.get("BSMEFTConversionSuccess") is True,
        )
        append_report_expression(
            lines,
            r"Weinberg sector",
            summary.get("WeinbergSectorLaTeX", ""),
            summary.get("WeinbergSectorConversionSuccess") is True,
        )
        append_report_expression(
            lines,
            r"Weinberg coefficient $C_5$",
            summary.get("WeinbergCoefficientLaTeX", ""),
            summary.get("WeinbergCoefficientConversionSuccess") is True,
        )

    lines.extend(
        [
            r"\end{document}",
            "",
        ]
    )

    output_path.write_text(
        "\n".join(lines),
        encoding="utf-8",
    )

    print(f"\nLagrangian report:\n{output_path}")

    return output_path


# ---------------------------------------------------------------------------
# Full Lagrangian reports
# ---------------------------------------------------------------------------

def write_latex_lagrangian_table(records: list[RunRecord]) -> Path:
    """Create the complete UV and matched EFT Lagrangian report."""

    output_path = REPORT_OUTPUT_DIR / "eft_lagrangians.tex"

    lines: list[str] = [
        *latex_document_preamble(
            "10pt",
            "margin=1.5cm",
            "amsmath,amssymb,adjustbox,pdflscape,longtable",
            r"\allowdisplaybreaks[4]",
            r"\setlength{\emergencystretch}{3em}",
        ),
        r"\section*{T3 UV and EFT Lagrangians}",
        *paper_notation_key_lines(),
        rf"EFT order: ${EFT_ORDER}$; loop order: ${LOOP_ORDER}$.",
        r"\begin{landscape}",
        r"\footnotesize",
    ]

    included_models = 0

    for record in records:
        summary = record.summary

        if (
            summary.get("BuildStatus") != "Success"
            or summary.get("MatchingStatus") != "Success"
        ):
            continue

        if summary.get("UVConversionSuccess") is not True:
            continue

        if summary.get("EFTConversionSuccess") is not True:
            continue

        uv_latex = summary.get("UVLagrangianLaTeX", "").strip()
        eft_latex = summary.get("EFTLagrangianLaTeX", "").strip()

        if not uv_latex or not eft_latex:
            continue

        included_models += 1

        lines.extend(
            [
                rf"\subsection*{{$"
                + latex_model_heading(record)
                + r"$}",
                r"\textbf{Full UV Lagrangian}",
                *latex_aligned_block(normalise_physics_latex(uv_latex)),
                r"\textbf{Matched EFT Lagrangian}",
                *latex_aligned_block(normalise_physics_latex(eft_latex)),
                r"\medskip\hrule\medskip",
            ]
        )

    if included_models == 0:
        lines.append(
            r"No fully converted UV/EFT results are available."
        )

    lines.extend(
        [
            r"\end{landscape}",
            r"\end{document}",
            "",
        ]
    )

    output_path.write_text(
        "\n".join(lines),
        encoding="utf-8",
    )

    print(f"\nFull UV/EFT Lagrangian report:\n{output_path}")

    return output_path


def write_bsm_lagrangian_table(records: list[RunRecord]) -> Path:
    """Create the BSM UV and induced EFT Lagrangian report."""

    output_path = REPORT_OUTPUT_DIR / "bsm_lagrangians.tex"

    lines: list[str] = [
        *latex_document_preamble(
            "10pt",
            "margin=1.5cm",
            "amsmath,amssymb,adjustbox,pdflscape,longtable",
            r"\allowdisplaybreaks[4]",
            r"\setlength{\emergencystretch}{3em}",
        ),
        r"\section*{T3 BSM UV and matched EFT contributions}",
        *paper_notation_key_lines(),
        rf"EFT order: ${EFT_ORDER}$; loop order: ${LOOP_ORDER}$.",
        (
            r"The EFT expressions show "
            r"$\Delta\mathcal{L}_{\mathrm{EFT}}="
            r"\mathcal{L}_{\mathrm{matched}}^{\mathrm{SM+BSM}}"
            r"-\mathcal{L}_{\mathrm{matched}}^{\mathrm{SM}}$."
        ),
        r"\begin{landscape}",
        r"\footnotesize",
    ]

    included_models = 0

    for record in records:
        summary = record.summary

        if (
            summary.get("BuildStatus") != "Success"
            or summary.get("MatchingStatus") != "Success"
        ):
            continue

        uv_ok = summary.get("BSMUVConversionSuccess") is True
        eft_ok = summary.get("BSMEFTConversionSuccess") is True

        uv_latex = summary.get(
            "BSMUVLagrangianLaTeX",
            "",
        ).strip()

        eft_latex = summary.get(
            "BSMEFTLagrangianLaTeX",
            "",
        ).strip()

        if not uv_ok and not eft_ok:
            continue

        included_models += 1

        lines.extend(
            [
                rf"\subsection*{{$"
                + latex_model_heading(record)
                + r"$}",
                r"\textbf{BSM UV Lagrangian}",
            ]
        )

        if uv_ok and uv_latex:
            lines.extend(latex_aligned_block(normalise_physics_latex(uv_latex)))
        else:
            lines.append(r"\textit{BSM UV Lagrangian unavailable.}")

        lines.append(
            r"\textbf{$\Delta\mathcal{L}_{\mathrm{EFT}}$}"
        )

        if eft_ok and eft_latex:
            lines.extend(latex_aligned_block(normalise_physics_latex(eft_latex)))
        else:
            lines.append(
                r"\textit{Matched BSM EFT difference unavailable.}"
            )

        lines.append(r"\medskip\hrule\medskip")

    if included_models == 0:
        lines.append(
            r"No fully converted BSM results are available."
        )

    lines.extend(
        [
            r"\end{landscape}",
            r"\end{document}",
            "",
        ]
    )

    output_path.write_text(
        "\n".join(lines),
        encoding="utf-8",
    )

    print(f"\nBSM-only Lagrangian report:\n{output_path}")

    return output_path


# ---------------------------------------------------------------------------
# Lagrangian term tables
# ---------------------------------------------------------------------------

def _study_lagrangian_report_path(stage_label: str, report_root: Path | None = None) -> Path:
    """Return the Lagrangian report path, optionally rooted in one study directory.

    ``pipeline.finish_runs`` passes ``report_root`` for study-aware output such as
    ``Reports/output/single`` or ``Reports/output/full/hypercharge``.  Keep the
    historical StageReports helper as the fallback for callers that do not pass
    a study root.
    """
    if report_root is None:
        return lagrangian_report_path(stage_label)
    return Path(report_root) / "Lagrangian" / f"{stage_label}.tex"

def write_bsm_field_table(
    records: list[RunRecord],
    *,
    summary_key: str,
    output_path: Path,
    title: str,
    description: str,
    empty_value: str = "",
    fallback_summary_key: str | None = None,
    require_matching: bool = True,
) -> Path:
    """Create a comparison table grouping Lagrangian terms by field content.

    The preferred source is ``summary_key`` (normally the BSM-only expression).
    If that expression is unavailable, ``fallback_summary_key`` is used so that
    report generation does not silently become empty merely because one optional
    conversion flag or BSM subtraction failed.

    UV reports only require a successful build. EFT reports additionally require
    successful matching.
    """

    output_path.parent.mkdir(parents=True, exist_ok=True)

    rows = []
    signatures: set[tuple[str, ...]] = set()

    for record in records:
        summary = record.summary

        if summary.get("BuildStatus") != "Success":
            continue

        if require_matching and summary.get("MatchingStatus") != "Success":
            continue

        latex = str(summary.get(summary_key, "") or "").strip()

        if not latex and fallback_summary_key:
            latex = str(summary.get(fallback_summary_key, "") or "").strip()

        if not latex:
            continue

        grouped = grouped_lagrangian_terms(latex)

        if not grouped:
            continue

        quantum_numbers = record_quantum_numbers(record)

        rows.append(
            (
                record,
                quantum_numbers,
                grouped,
            )
        )

        signatures.update(grouped)

    ordered_signatures = sorted(
        signatures,
        key=field_signature_sort_key,
    )

    lines: list[str] = [
        *latex_document_preamble(
            "8pt",
            "margin=0.8cm",
            "amsmath,amssymb,adjustbox,pdflscape,longtable,array,booktabs",
            r"\setlength{\tabcolsep}{2pt}",
            r"\renewcommand{\arraystretch}{1.25}",
        ),
        r"\begin{landscape}",
        rf"\section*{{{title}}}",
        rf"EFT order: ${EFT_ORDER}$; loop order: ${LOOP_ORDER}$. ",
        description,
        *paper_notation_key_lines(),
        r"\tiny",
    ]

    if not rows or not ordered_signatures:
        lines.append(
            r"No Lagrangian expressions were available for this sector."
        )
    else:
        # Keep only a few field-content columns on each page so the expressions
        # remain readable rather than being compressed into an unusable table.
        chunk_size = 3

        chunks = [
            ordered_signatures[index:index + chunk_size]
            for index in range(
                0,
                len(ordered_signatures),
                chunk_size,
            )
        ]

        for page_number, signature_chunk in enumerate(
            chunks,
            start=1,
        ):
            if len(chunks) > 1:
                lines.append(
                    rf"\subsection*{{Field combinations "
                    rf"{page_number} of {len(chunks)}}}"
                )

            widths = " ".join(
                r">{\raggedright\arraybackslash}p{0.21\linewidth}"
                for _ in signature_chunk
            )

            column_spec = (
                r"@{}cccccccc "
                + widths
                + r"@{}"
            )

            header = [
                r"Model",
                r"$\alpha$",
                r"$d_{S_1}$",
                r"$Y_{S_1}$",
                r"$d_{S_2}$",
                r"$Y_{S_2}$",
                r"$d_F$",
                r"$Y_F$",
                *[
                    field_signature_label(signature)
                    for signature in signature_chunk
                ],
            ]

            lines.extend(
                [
                    rf"\begin{{longtable}}{{{column_spec}}}",
                    r"\toprule",
                    " & ".join(header) + r" \\",
                    r"\midrule",
                    r"\endfirsthead",
                    r"\toprule",
                    " & ".join(header) + r" \\",
                    r"\midrule",
                    r"\endhead",
                ]
            )

            for record, quantum_numbers, grouped in rows:
                (
                    d_s1,
                    y_s1,
                    d_s2,
                    y_s2,
                    d_f,
                    y_f,
                ) = quantum_numbers

                per_signature_chunks = {
                    signature: _term_chunks(grouped.get(signature, []))
                    for signature in signature_chunk
                }
                continuation_rows = max(
                    [len(parts) for parts in per_signature_chunks.values()] + [1]
                )

                for continuation_index in range(continuation_rows):
                    if continuation_index == 0:
                        metadata_cells = [
                            latex_escape_text(record.name),
                            rf"${record.alpha}$",
                            rf"${d_s1}$",
                            rf"${latex_fraction(y_s1)}$",
                            rf"${d_s2}$",
                            rf"${latex_fraction(y_s2)}$",
                            rf"${d_f}$",
                            rf"${latex_fraction(y_f)}$",
                        ]
                    else:
                        metadata_cells = [r"\textit{cont.}", "", "", "", "", "", "", ""]

                    expression_cells = []
                    for signature in signature_chunk:
                        parts = per_signature_chunks[signature]
                        if continuation_index < len(parts):
                            expression_cells.append(
                                matrix_cell(parts[continuation_index], empty_value)
                            )
                        else:
                            expression_cells.append(empty_value)

                    lines.append(
                        " & ".join(metadata_cells + expression_cells) + r" \\"
                    )

                lines.append(r"\midrule")

            lines.extend(
                [
                    r"\bottomrule",
                    r"\end{longtable}",
                ]
            )

            if page_number != len(chunks):
                lines.append(r"\clearpage")

    lines.extend(
        [
            r"\end{landscape}",
            r"\end{document}",
            "",
        ]
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(
        "\n".join(lines),
        encoding="utf-8",
    )

    print(f"\nLagrangian comparison table:\n{output_path}")

    return output_path

def write_bsm_uv_field_table(
    records: list[RunRecord],
    empty_value: str = "",
    *,
    report_root: Path | None = None,
) -> Path:
    """Create the UV Lagrangian comparison table by field content."""

    return write_bsm_field_table(
        records,
        summary_key="BSMUVLagrangianLaTeX",
        fallback_summary_key="UVLagrangianLaTeX",
        require_matching=False,
        output_path=_study_lagrangian_report_path("UV", report_root),
        title="T3 UV Lagrangian terms grouped by field content",
        description=(
            r"Rows are model configurations and columns are field configurations. "
            r"The BSM-only UV expression is preferred; the full UV Lagrangian is "
            r"used as a fallback when the BSM-only conversion is unavailable."
        ),
        empty_value=empty_value,
    )

def write_bsm_matched_field_table(
    records: list[RunRecord],
    empty_value: str = "",
    *,
    report_root: Path | None = None,
) -> Path:
    """Create one Lagrangian comparison report for every matched EFT stage."""

    stage_labels: list[str] = []

    for record in records:
        for stage in record.summary.get("EFTStages", []):
            label = str(stage.get("Label", "")).strip()
            if label and label not in stage_labels:
                stage_labels.append(label)

    if not stage_labels:
        # Historical fallback for old summaries.
        stage_labels = [final_eft_stage_label(records)]

    last_path = _study_lagrangian_report_path(stage_labels[-1], report_root)

    for stage_label in stage_labels:
        stage_records: list[RunRecord] = []

        for record in records:
            stage_payload = next(
                (
                    stage
                    for stage in record.summary.get("EFTStages", [])
                    if stage.get("Label") == stage_label
                ),
                None,
            )

            if stage_payload is None:
                continue

            stage_summary = dict(record.summary)
            stage_summary["BSMEFTLagrangianLaTeX"] = stage_payload.get(
                "BSMEFTLagrangianLaTeX",
                "",
            )
            stage_summary["EFTLagrangianLaTeX"] = stage_payload.get(
                "EFTLagrangianLaTeX",
                "",
            )
            stage_summary["MatchingStatus"] = (
                "Success"
                if record.summary.get("SequentialMatchingStatus") == "Success"
                else record.summary.get("MatchingStatus", "Unknown")
            )

            stage_records.append(
                RunRecord(
                    name=record.name,
                    alpha=record.alpha,
                    d_s1=record.d_s1,
                    d_s2=record.d_s2,
                    d_f=record.d_f,
                    return_code=record.return_code,
                    summary=stage_summary,
                    output_dir=record.output_dir,
                    eft_stages=record.eft_stages,
                )
            )

        if not stage_records:
            continue

        stage_info = next(
            (
                stage
                for stage in stage_records[0].summary.get("EFTStages", [])
                if stage.get("Label") == stage_label
            ),
            {},
        )
        active = stage_info.get("ActiveHeavyFields", [])
        integrated = stage_info.get("IntegratedFields", [])

        description = (
            r"Rows are model configurations and columns are field configurations. "
            + "This stage integrates out "
            + ", ".join(integrated)
            + ". Remaining active T3 fields: "
            + (", ".join(active) if active else "none")
            + "."
        )

        last_path = write_bsm_field_table(
            stage_records,
            summary_key="BSMEFTLagrangianLaTeX",
            fallback_summary_key="EFTLagrangianLaTeX",
            require_matching=True,
            output_path=_study_lagrangian_report_path(stage_label, report_root),
            title=(
                "T3 matched EFT Lagrangian terms: "
                + stage_label.replace("_", r"\_")
            ),
            description=description,
            empty_value=empty_value,
        )

        compile_latex_document(last_path)

    return last_path


def _c5_display_indices(latex: str) -> str:
    """Rename Matchete's generated free/dummy labels for human-facing C5 output."""
    text = str(latex)
    replacements = {
        "i_1": "i",
        "i_2": "j",
        "r_1": "r",
    }
    for raw, pretty in replacements.items():
        text = text.replace(raw, pretty)
    return text


def _swap_c5_flavour_indices(latex: str) -> str:
    r"""Return the same ordered coefficient with only flavour labels i <-> j.

    Do not replace bare letters globally: that would corrupt LaTeX commands such
    as ``\right`` and ``\overline``.  Here the free flavour labels occur only as
    comma-delimited indices inside the displayed Yukawa subscripts.
    """
    text = _c5_display_indices(latex)

    # Swap only index tokens, using a temporary placeholder.
    text = re.sub(r"(?<=,)i(?=[,}])", "__C5_I__", text)
    text = re.sub(r"(?<=,)j(?=[,}])", "i", text)
    text = text.replace("__C5_I__", "j")

    return text


def write_c5_coefficient_report(
    records: list[RunRecord],
    *,
    report_root: Path | None = None,
) -> Path:
    """Create a compact study-level C5 comparison table.

    The report deliberately contains only the ordered coefficient extracted
    from Matchete and the corresponding symmetric physical Wilson coefficient.
    """

    output_path = c5_report_path(report_root=report_root)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    rows: list[tuple[RunRecord, str]] = []

    for record in records:
        summary = record.summary

        coefficient_latex = str(
            summary.get("WeinbergCanonicalCoefficientLaTeX")
            or summary.get("CanonicalCoefficientLaTeX")
            or summary.get("WeinbergCoefficientLaTeX")
            or ""
        ).strip()

        # Presentation-only consistency: use uppercase I_3 in the report.
        coefficient_latex = coefficient_latex.replace(
            r"i_3\left(",
            r"I_3\left(",
        )
        coefficient_latex = _c5_display_indices(coefficient_latex)
        coefficient_latex = normalise_physics_latex(coefficient_latex)

        coefficient_ok = (
            summary.get("WeinbergCanonicalCoefficientConversionSuccess") is True
            or summary.get("CanonicalCoefficientConversionSuccess") is True
            or summary.get("WeinbergCoefficientConversionSuccess") is True
        )

        if coefficient_ok and coefficient_latex:
            rows.append((record, coefficient_latex))

    lines: list[str] = [
        *latex_document_preamble(
            "8pt",
            "margin=0.7cm",
            "amsmath,amssymb,adjustbox,longtable,array,booktabs,pdflscape",
            r"\setlength{\tabcolsep}{4pt}",
            r"\renewcommand{\arraystretch}{1.35}",
        ),
        r"\begin{landscape}",
        r"\section*{T3 Weinberg-operator coefficient comparison}",
        *paper_notation_key_lines(),
    ]

    if not rows:
        lines.append(
            r"\textit{No successfully converted Weinberg coefficient was available.}"
        )
    else:
        lines.extend(
            [
                r"\scriptsize",
                r"\begin{longtable}{@{}l "
                r">{\raggedright\arraybackslash}p{0.42\linewidth} "
                r">{\raggedright\arraybackslash}p{0.42\linewidth}@{}}",
                r"\toprule",
                (
                    r"Model & Ordered coefficient extracted from Matchete "
                    r"& Symmetric physical Wilson coefficient \\"
                ),
                r"\midrule",
                r"\endfirsthead",
                r"\toprule",
                (
                    r"Model & Ordered coefficient extracted from Matchete "
                    r"& Symmetric physical Wilson coefficient \\"
                ),
                r"\midrule",
                r"\endhead",
            ]
        )

        for record, coefficient_latex in rows:
            ordered_cell = (
                r"\(\displaystyle A_5^{ij}="
                + coefficient_latex
                + r"\)"
            )
            # Factor out the common mass/loop/coupling prefactor so the
            # symmetric coefficient is compact and easy to compare across models.
            ordered_flavour = (
                r"\overline{y_{1,i,r}} \overline{y_{2,j,r}}"
            )
            swapped_flavour = (
                r"\overline{y_{1,j,r}} \overline{y_{2,i,r}}"
            )

            common_prefactor = coefficient_latex.replace(
                ordered_flavour,
                "",
                1,
            ).strip()

            symmetric_cell = (
                r"\(\displaystyle C_5^{ij}="
                + common_prefactor
                + r"\left("
                + ordered_flavour
                + r"+"
                + swapped_flavour
                + r"\right)\)"
            )

            lines.append(
                " & ".join(
                    [
                        latex_escape_text(record.name),
                        ordered_cell,
                        symmetric_cell,
                    ]
                )
                + r" \\"
            )
            lines.append(r"\midrule")

        lines.extend(
            [
                r"\bottomrule",
                r"\end{longtable}",
            ]
        )

    lines.extend(
        [
            r"\end{landscape}",
            r"\end{document}",
            "",
        ]
    )

    output_path.write_text(
        "\n".join(lines),
        encoding="utf-8",
    )

    print(f"\nC5 coefficient report:\n{output_path}")
    return output_path

from Reports.latex.Compiler import (
    compile_latex_document,
)

