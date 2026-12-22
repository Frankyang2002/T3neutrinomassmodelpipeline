from __future__ import annotations

import re

import sympy as sp

"""Across-model comparison report for the UV one-loop T3 RGEs from RGBeta."""

import json
from pathlib import Path
from typing import Any

from common.RunRecords import RunRecord
from Reports.ReportGeneration import (
    compile_latex_document,
    final_eft_stage_label,
    latex_escape_text,
    latex_fraction,
    latex_document_preamble,
    matrix_cell,
    paper_notation_key_lines,
    paper_symbol_latex,
    record_quantum_numbers,
    rge_report_path,
    rgbeta_symbol_latex,
    split_latex_terms,
)


# Put the common couplings first; representation-dependent quartics follow in
# alphabetical order so new RGBeta couplings are picked up automatically.
from Reports.latex.RGEExpressions import (
    PREFERRED_COUPLING_ORDER,
    GLOSSARY_ROWS,
    _load_json_payload_from_summary,
    _coupling_symbol,
    load_uv_rge_payload,
    load_eft1_renormalisable_rge_payload,
    load_eft1_wilson_rge_payload,
    _ordered_couplings,
    _extract_balanced,
    _split_top_level_commas,
    _clean_index,
    _rewrite_rgbeta_calls,
    _normalise_rgbeta_latex,
    normalise_rgbeta_latex,
    _trace_shorthand_latex,
    _beta_cell,
    _comparison_term_signature,
    _coupling_term_rows,
    _rge_term_cell,
    _search_name_line,
    _comparison_record,
    _append_term_comparison_tables,
)

def write_rge_comparison(
    records: list[RunRecord],
    *,
    report_root: Path | None = None,
) -> Path:
    """Create the across-model UV RGE comparison report.

    There is one section per running coupling.  Within that section, rows are
    model configurations and columns are aligned additive RGE terms.  Cells
    contain the complete term, including its model-dependent coefficient.
    """

    output_path = rge_report_path("UV", report_root=report_root)

    rows: list[tuple[RunRecord, dict[str, Any]]] = []
    coupling_names: set[str] = set()

    for record in records:
        if record.summary.get("UVRGEStatus") != "Success":
            continue

        payload = load_uv_rge_payload(record)
        if payload is None:
            continue

        raw_betas = payload.get("betas", {})
        latex_betas = payload.get("report_beta_latex", {})
        report_betas = payload.get("report_betas", {})

        if not isinstance(raw_betas, dict):
            raw_betas = {}
        if not isinstance(latex_betas, dict):
            latex_betas = {}
        if not isinstance(report_betas, dict):
            report_betas = {}

        coupling_names.update(str(name) for name in report_betas or raw_betas)
        coupling_names.update(str(name) for name in latex_betas)
        rows.append((record, payload))

    lines: list[str] = [
        *latex_document_preamble(
            "8pt",
            "margin=0.65cm",
            "amsmath,amssymb,adjustbox,pdflscape,longtable,array,booktabs",
            r"\setlength{\tabcolsep}{2pt}",
            r"\renewcommand{\arraystretch}{1.2}",
        ),
        r"\begin{landscape}",
        r"\section*{T3 UV one-loop RGE term comparison}",
        *paper_notation_key_lines(),
        (
            r"Each running coupling has its own table. Rows are model configurations "
            r"and columns are additive structures in the beta function. Every populated "
            r"cell contains the complete model-specific term, including its numerical "
            r"coefficient. A dash means that the term is absent for that configuration."
        ),
        r"\medskip",
        (
            r"All equations use "
            r"$16\pi^2\,\mu\,dX/d\mu=\beta_X^{(1)}$. "
            r"Gauge-coupling results use the same RGBeta $g^2\rightarrow g$ conversion "
            r"as in the previous report."
        ),
    ]

    if not rows:
        lines.append(r"No successful UV RGBeta results are available.")
    else:
        for coupling_number, coupling in enumerate(
            _ordered_couplings(coupling_names),
            start=1,
        ):
            if coupling_number > 1:
                lines.append(r"\clearpage")

            symbol = _coupling_symbol(coupling)

            signatures, model_terms, representative = _coupling_term_rows(
                rows,
                coupling,
            )

            lines.extend(
                [
                    rf"\section*{{$\beta_{{{symbol}}}^{{(1)}}$}}",
                    _search_name_line(coupling),
                    rf"\[16\pi^2\,\mu\frac{{d {symbol}}}{{d\mu}}="
                    rf"\beta_{{{symbol}}}^{{(1)}}\]",
                ]
            )

            if not signatures:
                lines.append(
                    r"\textit{No LaTeX beta-function terms were available for this coupling.}"
                )
                continue

            _append_term_comparison_tables(
                lines,
                signatures,
                model_terms,
                representative,
                rows,
                quantity_name=coupling,
            )

    lines.extend(
        [
            r"\end{landscape}",
            r"\end{document}",
            "",
        ]
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"\nUV RGE term-comparison report:\n{output_path}")
    return output_path

def write_and_compile_rge_comparison(
    records: list[RunRecord],
    *,
    report_root: Path | None = None,
) -> Path:
    """Write and compile the across-model UV RGE comparison report."""

    report_tex = write_rge_comparison(records, report_root=report_root)
    compile_latex_document(report_tex)
    return report_tex



def _renormalisable_rows_from_loader(
    records: list[RunRecord],
    loader,
) -> tuple[list[tuple[RunRecord, dict[str, Any]]], set[str]]:
    """Collect successful RGBeta rows and coupling names for one EFT stage."""

    rows: list[tuple[RunRecord, dict[str, Any]]] = []
    coupling_names: set[str] = set()

    for record in records:
        payload = loader(record)
        if payload is None:
            continue

        raw_betas = payload.get("betas", {})
        latex_betas = payload.get("report_beta_latex", {})
        report_betas = payload.get("report_betas", {})

        if not isinstance(raw_betas, dict):
            raw_betas = {}
        if not isinstance(latex_betas, dict):
            latex_betas = {}
        if not isinstance(report_betas, dict):
            report_betas = {}

        coupling_names.update(str(name) for name in report_betas or raw_betas)
        coupling_names.update(str(name) for name in latex_betas)
        rows.append((record, payload))

    return rows, coupling_names


def _sympify_report_expression(raw: str) -> sp.Expr | None:
    """Parse one saved SymPy expression from the Wilson-RGE JSON."""

    try:
        return sp.expand(
            sp.sympify(
                str(raw),
                locals={
                    "conjugate": sp.conjugate,
                    "sqrt": sp.sqrt,
                    "I": sp.I,
                },
            )
        )
    except (TypeError, ValueError, SyntaxError, sp.SympifyError):
        return None


def _wilson_component_sort_key(component: str) -> tuple[int, ...]:
    try:
        return tuple(int(piece) for piece in component.split(","))
    except ValueError:
        return (10**9,)


def _wilson_component_symbol(component: str) -> str:
    pieces = component.split(",")
    if len(pieces) != 4:
        return r"C_{\mathrm{" + latex_escape_text(component) + r"}}"
    i, j, a, b = pieces
    return rf"C_{{{i}{j}{a}{b}}}"


def _eft1_wilson_component_rows(
    records: list[RunRecord],
    component: str,
) -> tuple[
    list[str],
    dict[int, dict[str, list[str]]],
    dict[str, str],
]:
    """Align additive terms of one Wilson beta component across models."""

    signature_order: list[str] = []
    model_terms: dict[int, dict[str, list[str]]] = {}
    representative: dict[str, str] = {}

    for row_index, record in enumerate(records):
        payload = load_eft1_wilson_rge_payload(record)
        if payload is None:
            model_terms[row_index] = {}
            continue

        beta_entry = (payload.get("betas", {}) or {}).get(component)
        if not isinstance(beta_entry, dict):
            model_terms[row_index] = {}
            continue

        expression = _sympify_report_expression(beta_entry.get("total", ""))
        if expression is None:
            model_terms[row_index] = {}
            continue

        grouped: dict[str, list[str]] = {}
        for term in sp.Add.make_args(sp.expand(expression)):
            signature = _sympy_term_signature(term)
            latex_term = sp.latex(term)
            grouped.setdefault(signature, []).append(latex_term)

            if signature not in representative:
                representative[signature] = sp.latex(
                    sp.expand(term.as_coeff_Mul()[1])
                )
                signature_order.append(signature)

        model_terms[row_index] = grouped

    return signature_order, model_terms, representative


def write_eft1_rge_comparison(
    records: list[RunRecord],
    *,
    report_root: Path | None = None,
) -> Path:
    """Create the complete intermediate-EFT RGE report after integrating out F.

    The report contains both:
      1. the renormalisable RGBeta running of SM + S1 + S2; and
      2. the one-loop running/mixing of the tree-generated dimension-five
         psi^2 phi^2 Wilson tensor.

    The Wilson section is component-level because the current master-RGE
    calculation is stored in the real scalar basis C_{ijab}.
    """

    stage_label = "EFT_1_after_F"
    output_path = rge_report_path(stage_label, report_root=report_root)

    ren_rows, coupling_names = _renormalisable_rows_from_loader(
        records,
        load_eft1_renormalisable_rge_payload,
    )

    wilson_records = [
        record
        for record in records
        if load_eft1_wilson_rge_payload(record) is not None
    ]

    wilson_components: set[str] = set()
    for record in wilson_records:
        payload = load_eft1_wilson_rge_payload(record)
        if payload is None:
            continue
        betas = payload.get("betas", {}) or {}
        if isinstance(betas, dict):
            wilson_components.update(str(name) for name in betas)

    lines: list[str] = [
        *latex_document_preamble(
            "8pt",
            "margin=0.65cm",
            "amsmath,amssymb,adjustbox,pdflscape,longtable,array,booktabs",
            r"\setlength{\tabcolsep}{2pt}",
            r"\renewcommand{\arraystretch}{1.2}",
        ),
        r"\begin{landscape}",
        r"\section*{T3 intermediate-EFT one-loop RGE term comparison: EFT\_1 after $F$}",
        (
            r"This stage has active field content SM+$S_1+S_2$. "
            r"The report combines the renormalisable RGBeta running with the "
            r"dimension-five $\psi^2\phi^2$ Wilson-coefficient running generated "
            r"after integrating out $F$."
        ),
        r"\medskip",
        (
            r"Throughout, $16\pi^2\,\mu\,dX/d\mu=\beta_X^{(1)}$. "
            r"For the Wilson sector only the tree-generated stage-1 coefficient "
            r"$C^{(0)}$ is inserted into the one-loop anomalous dimension; the "
            r"one-loop threshold piece is retained as a boundary term and is not "
            r"run again at this order."
        ),
        *paper_notation_key_lines(),
        r"\section*{Renormalisable EFT1 couplings}",
    ]

    if not ren_rows:
        lines.append(
            r"\textit{No successful renormalisable EFT1 RGBeta results are available.}"
        )
    else:
        for coupling_number, coupling in enumerate(
            _ordered_couplings(coupling_names),
            start=1,
        ):
            if coupling_number > 1:
                lines.append(r"\clearpage")

            symbol = _coupling_symbol(coupling)
            signatures, model_terms, representative = _coupling_term_rows(
                ren_rows,
                coupling,
            )

            lines.extend(
                [
                    rf"\section*{{$\beta_{{{symbol}}}^{{(1)}}$}}",
                    _search_name_line(coupling),
                    rf"\[16\pi^2\,\mu\frac{{d {symbol}}}{{d\mu}}="
                    rf"\beta_{{{symbol}}}^{{(1)}}\]",
                ]
            )

            if not signatures:
                lines.append(
                    r"\textit{No LaTeX beta-function terms were available for this coupling.}"
                )
                continue

            _append_term_comparison_tables(
                lines,
                signatures,
                model_terms,
                representative,
                ren_rows,
                quantity_name=coupling,
            )

    lines.extend(
        [
            r"\clearpage",
            r"\section*{Dimension-five $\psi^2\phi^2$ Wilson coefficients}",
            (
                r"The Wilson tensor is reported in the real-scalar component basis "
                r"$C_{ijab}$. Each component with a nonzero one-loop beta function "
                r"has its own table. Components absent at the matching boundary but "
                r"generated by operator mixing are included automatically."
            ),
        ]
    )

    if not wilson_records:
        lines.append(
            r"\textit{No successful EFT1 Wilson-RGE results are available.}"
        )
    else:
        ordered_components = sorted(
            wilson_components,
            key=_wilson_component_sort_key,
        )

        for component_number, component in enumerate(
            ordered_components,
            start=1,
        ):
            if component_number > 1:
                lines.append(r"\clearpage")

            symbol = _wilson_component_symbol(component)
            signatures, model_terms, representative = _eft1_wilson_component_rows(
                wilson_records,
                component,
            )

            lines.extend(
                [
                    rf"\section*{{$\beta_{{{symbol}}}^{{(1)}}$}}",
                    _search_name_line(component),
                    rf"\[16\pi^2\,\mu\frac{{d {symbol}}}{{d\mu}}="
                    rf"\beta_{{{symbol}}}^{{(1)}}\]",
                ]
            )

            if not signatures:
                lines.append(
                    r"\textit{No nonzero beta-function terms for this component.}"
                )
                continue

            _append_term_comparison_tables(
                lines,
                signatures,
                model_terms,
                representative,
                wilson_records,
                quantity_name=component,
            )

    lines.extend(
        [
            r"\end{landscape}",
            r"\end{document}",
            "",
        ]
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"\nIntermediate-EFT RGE term-comparison report:\n{output_path}")
    return output_path


def _eft1_rge_report_applicable(records: list[RunRecord]) -> bool:
    """Return True only when an actual EFT_1-after-F stage exists."""

    for record in records:
        stages = record.summary.get("EFTStages", []) or []
        if not stages:
            continue

        first_stage = stages[0]
        if (
            first_stage.get("IntegratedFields") == ["F"]
            and set(first_stage.get("ActiveHeavyFields", []) or []) == {"S1", "S2"}
        ):
            return True

    return False


def write_and_compile_eft1_rge_comparison(
    records: list[RunRecord],
    *,
    report_root: Path | None = None,
) -> Path | None:
    """Write EFT1 RGE report only when the intermediate EFT really exists."""

    if not _eft1_rge_report_applicable(records):
        stale_tex = rge_report_path("EFT_1_after_F", report_root=report_root)
        stale_paths = [
            stale_tex,
            stale_tex.with_suffix(".pdf"),
            stale_tex.with_suffix(".aux"),
            stale_tex.with_suffix(".log"),
            stale_tex.with_suffix(".out"),
        ]
        for stale_path in stale_paths:
            try:
                stale_path.unlink()
            except FileNotFoundError:
                pass

        print(
            "\nIntermediate-EFT RGE report skipped: "
            "no EFT_1-after-F stage exists for this study."
        )
        return None

    report_tex = write_eft1_rge_comparison(records, report_root=report_root)
    compile_latex_document(report_tex)
    return report_tex


def _parse_beta_ratio(summary: dict[str, Any]) -> sp.Expr | None:
    """Parse the saved matched-EFT beta/C5 expression."""

    raw = summary.get("BetaOverC5")
    if not raw:
        return None

    try:
        return sp.expand(
            sp.sympify(
                str(raw),
                locals={
                    "conjugate": sp.conjugate,
                },
            )
        )
    except (TypeError, ValueError, SyntaxError, sp.SympifyError):
        return None


def _sympy_term_signature(term: sp.Expr) -> str:
    """Coefficient-insensitive structural key for one additive SymPy term."""

    _, structure = sp.sympify(term).as_coeff_Mul()
    return sp.srepr(structure)


def _normalise_final_eft_latex(latex: str) -> str:
    """Convert raw SymPy names in the final C5 RGE to report notation.

    This is presentation-only.  The saved BetaOverC5 expression remains
    untouched and authoritative.
    """

    text = str(latex)

    # Conjugated Yukawa symbols first, before replacing the bare names.
    conjugate_map = {
        r"\overline{ye}": r"Y_e^\dagger",
        r"\overline{yd}": r"Y_d^\dagger",
        r"\overline{yu}": r"Y_u^\dagger",
        r"\overline{y1}": r"y_1^\dagger",
        r"\overline{y2}": r"y_2^\dagger",
    }
    for raw, pretty in conjugate_map.items():
        text = text.replace(raw, pretty)

    symbol_map = {
        "lambdaH": r"\lambda_1",
        "lambdaT3": r"\lambda_5",
        "gY": r"g_1",
        "g2": r"g_2",
        "g3": r"g_3",
        "ye": r"Y_e",
        "yd": r"Y_d",
        "yu": r"Y_u",
        "y1": r"y_1",
        "y2": r"y_2",
    }

    for raw in sorted(symbol_map, key=len, reverse=True):
        pretty = symbol_map[raw]
        # SymPy emits these as ordinary identifier text rather than \text{...}.
        text = re.sub(
            rf"(?<![A-Za-z0-9]){re.escape(raw)}(?![A-Za-z0-9])",
            lambda _match, p=pretty: p,
            text,
        )

    return text


def _final_eft_term_rows(
    records: list[RunRecord],
) -> tuple[
    list[str],
    dict[int, dict[str, list[str]]],
    dict[str, str],
]:
    """Align additive terms of the final SMEFT C5 beta across models."""

    signature_order: list[str] = []
    model_terms: dict[int, dict[str, list[str]]] = {}
    representative: dict[str, str] = {}

    c5 = sp.Symbol("C_5")

    for row_index, record in enumerate(records):
        ratio = _parse_beta_ratio(record.summary)
        if ratio is None:
            continue

        grouped: dict[str, list[str]] = {}

        for term in sp.Add.make_args(sp.expand(ratio)):
            signature = _sympy_term_signature(term)

            # The report is written as beta_C5, not beta_C5/C5, so every
            # populated cell contains the complete additive RGE term.
            latex_term = _normalise_final_eft_latex(
                sp.latex(sp.expand(c5 * term))
            )

            grouped.setdefault(signature, []).append(latex_term)

            if signature not in representative:
                representative[signature] = _normalise_final_eft_latex(
                    sp.latex(sp.expand(c5 * term.as_coeff_Mul()[1]))
                )
                signature_order.append(signature)

        model_terms[row_index] = grouped

    return signature_order, model_terms, representative


def write_final_eft_rge_comparison(
    records: list[RunRecord],
    *,
    report_root: Path | None = None,
) -> Path:
    """Create the across-model final-EFT Weinberg RGE comparison report."""

    stage_label = final_eft_stage_label(records)
    output_path = rge_report_path(stage_label, report_root=report_root)

    successful_records = [
        record
        for record in records
        if record.summary.get("RGEStatus") == "Success"
        and _parse_beta_ratio(record.summary) is not None
    ]

    signatures, model_terms, representative = _final_eft_term_rows(
        successful_records
    )

    lines: list[str] = [
        *latex_document_preamble(
            "8pt",
            "margin=0.65cm",
            "amsmath,amssymb,adjustbox,pdflscape,longtable,array,booktabs",
            r"\setlength{\tabcolsep}{2pt}",
            r"\renewcommand{\arraystretch}{1.2}",
        ),
        r"\begin{landscape}",
        rf"\section*{{T3 final-EFT one-loop RGE term comparison: {latex_escape_text(stage_label)}}}",
        (
            r"All T3 particles have been integrated out at this stage. "
            r"The active theory is the SM plus the dimension-five Weinberg operator. "
            r"Rows are the UV model configurations that produced the matched coefficient, "
            r"while columns align the additive structures in its one-loop beta function. "
            r"Each populated cell contains the complete term, including its coefficient "
            r"and the factor $C_5$."
        ),
        r"\medskip",
        (
            r"We use "
            r"$16\pi^2\,\mu\,dC_5/d\mu=\beta_{C_5}^{(1)}$."
        ),
        *paper_notation_key_lines(),
        r"\section*{$\beta_{C_5}^{(1)}$}",
        _search_name_line("C5"),
        r"\[16\pi^2\,\mu\frac{dC_5}{d\mu}=\beta_{C_5}^{(1)}\]",
    ]

    if not successful_records:
        lines.append(
            r"\textit{No successful matched-EFT RGE results are available.}"
        )
    elif not signatures:
        lines.append(
            r"\textit{No additive beta-function terms could be parsed.}"
        )
    else:
        _append_term_comparison_tables(
            lines,
            signatures,
            model_terms,
            representative,
            successful_records,
            quantity_name="C5",
        )

    lines.extend(
        [
            r"\end{landscape}",
            r"\end{document}",
            "",
        ]
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"\nFinal-EFT RGE term-comparison report:\n{output_path}")
    return output_path


def write_and_compile_final_eft_rge_comparison(
    records: list[RunRecord],
    *,
    report_root: Path | None = None,
) -> Path:
    """Write and compile the final-EFT Weinberg RGE comparison report."""

    report_tex = write_final_eft_rge_comparison(records, report_root=report_root)
    compile_latex_document(report_tex)
    return report_tex
