"""Read, normalize and compare RGE expression data for reports."""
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

PREFERRED_COUPLING_ORDER = (
    "gY",
    "g2",
    "g3",
    "yu",
    "yd",
    "ye",
    "y1",
    "y2",
    "h",
    "MF",
    "mS1Sq",
    "mS2Sq",
    "mSSq",
    "lambdaH",
    "lambdaS",
    "lambda3",
    "lambda4",
    "lambda5",
    "lambdaS1",
    "lambdaS2",
    "lambdaH1",
    "lambdaH2",
    "lambda12",
    "lambdaT3",
)


GLOSSARY_ROWS = (
    (r"$g_Y$", r"$U(1)_Y$ gauge coupling", r"Contained in $D_\mu=\partial_\mu+i g_Y Y B_\mu+\cdots$.", r"Hypercharge gauge interaction."),
    (r"$g_2$", r"$SU(2)_L$ gauge coupling", r"Contained in $D_\mu=\partial_\mu+i g_2 T^a W^a_\mu+\cdots$.", r"Strongly sensitive to the $SU(2)_L$ representations of the new fields."),
    (r"$g_3$", r"$SU(3)_c$ gauge coupling", r"Contained in the QCD covariant derivative.", r"The T3 fields used here are colour singlets, so their one-loop contribution to $\beta_{g_3}$ vanishes."),
    (r"$Y_u$", r"SM up-type Yukawa matrix", r"$-\bar Q\,Y_u\,\widetilde H\,u+\mathrm{h.c.}$", r"SM Yukawa interaction."),
    (r"$Y_d$", r"SM down-type Yukawa matrix", r"$-\bar Q\,Y_d\,H\,d+\mathrm{h.c.}$", r"SM Yukawa interaction."),
    (r"$Y_e$", r"SM charged-lepton Yukawa matrix", r"$-\bar L\,Y_e\,H\,e+\mathrm{h.c.}$", r"SM charged-lepton Yukawa interaction."),
    (r"$y_1$", r"T3 Yukawa matrix", r"$-\,\bar L\,y_1\,F\,S_1^{(\dagger)}+\mathrm{h.c.}$", r"Schematic only: the required conjugation and $SU(2)$ invariant tensor depend on the T3 representation assignment."),
    (r"$y_2$", r"T3 Yukawa matrix", r"$-\,\bar L\,y_2\,F\,S_2^{(\dagger)}+\mathrm{h.c.}$", r"Schematic only. Together with $y_1$ and $\lambda_{T3}$ it participates in the neutrino-mass loop."),
    (r"$M_F$", r"BSM fermion mass matrix", r"$-\bar F\,M_F F$ (Dirac/vector-like case), or the corresponding allowed mass term.", r"May be matrix-valued when several generations of $F$ are present."),
    (r"$m_{S_1}^2$", r"scalar mass-squared", r"$-m_{S_1}^2 S_1^\dagger S_1$", r"Quadratic scalar-potential parameter."),
    (r"$m_{S_2}^2$", r"scalar mass-squared", r"$-m_{S_2}^2 S_2^\dagger S_2$", r"Quadratic scalar-potential parameter."),
    (r"$\lambda_H$", r"SM Higgs quartic", r"$-\lambda_H(H^\dagger H)^2$", r"Overall sign follows the project's Lagrangian/potential convention."),
    (r"$\lambda_{S_1}$", r"$S_1$ self quartic", r"$-\lambda_{S_1}(S_1^\dagger S_1)^2$", r"Singlet contraction of the scalar bilinears."),
    (r"$\lambda_{S_2}$", r"$S_2$ self quartic", r"$-\lambda_{S_2}(S_2^\dagger S_2)^2$", r"Singlet contraction of the scalar bilinears."),
    (r"$\lambda_{H1}$", r"Higgs--$S_1$ quartic", r"$-\lambda_{H1}(H^\dagger H)(S_1^\dagger S_1)$", r"Singlet--singlet mixed quartic."),
    (r"$\lambda_{H2}$", r"Higgs--$S_2$ quartic", r"$-\lambda_{H2}(H^\dagger H)(S_2^\dagger S_2)$", r"Singlet--singlet mixed quartic."),
    (r"$\lambda_{12}$", r"$S_1$--$S_2$ quartic", r"$-\lambda_{12}(S_1^\dagger S_1)(S_2^\dagger S_2)$", r"Singlet--singlet mixed quartic."),
    (r"$\lambda_{T3}$", r"T3 loop-closing quartic", r"$-\lambda_{T3}\,H H S_1 S_2+\mathrm{h.c.}$", r"Schematic field content. Conjugations and the invariant tensor are fixed by hypercharge and the $SU(2)$ representations; this is the quartic joining the two scalar lines to the two Higgs legs in T3."),
    (r"$\lambda_{H1}^{\rm Adj}$", r"adjoint Higgs--$S_1$ quartic", r"$-\lambda_{H1}^{\rm Adj}(H^\dagger T^a H)(S_1^\dagger T^a S_1)$", r"Exists only when the relevant representations admit the adjoint bilinear."),
    (r"$\lambda_{H2}^{\rm Adj}$", r"adjoint Higgs--$S_2$ quartic", r"$-\lambda_{H2}^{\rm Adj}(H^\dagger T^a H)(S_2^\dagger T^a S_2)$", r"Independent from the singlet contraction $\lambda_{H2}$."),
    (r"$\lambda_{12}^{\rm Adj}$", r"adjoint $S_1$--$S_2$ quartic", r"$-\lambda_{12}^{\rm Adj}(S_1^\dagger T^a S_1)(S_2^\dagger T^a S_2)$", r"Representation-dependent independent invariant."),
    (r"$\lambda_{S_1}^{(A)}$", r"adjoint-type $S_1$ self quartic", r"$-\lambda_{S_1}^{(A)}(S_1^\dagger T^A S_1)(S_1^\dagger T^A S_1)$", r"Only appears where that self-contraction is independent/non-vanishing."),
    (r"$\lambda_{S_2}^{(A)}$", r"adjoint-type $S_2$ self quartic", r"$-\lambda_{S_2}^{(A)}(S_2^\dagger T^A S_2)(S_2^\dagger T^A S_2)$", r"Only appears where that self-contraction is independent/non-vanishing."),
    (r"$\lambda_{12}^{(\times)}$", r"crossed $S_1$--$S_2$ invariant", r"$-\lambda_{12}^{(\times)}(S_1^\dagger S_2)(S_2^\dagger S_1)$", r"Independent crossed contraction used when this quartic is present."),
    (r"$\lambda_{H^\dagger H^\dagger S_1^\dagger S_1^\dagger}$", r"special quartic", r"$-\lambda_{H^\dagger H^\dagger S_1^\dagger S_1^\dagger}\,H^\dagger H^\dagger S_1^\dagger S_1^\dagger+\mathrm{h.c.}$", r"Only registered when gauge invariance allows this field content."),
    (r"$\lambda_{H^\dagger H^\dagger S_2 S_2}$", r"special quartic", r"$-\lambda_{H^\dagger H^\dagger S_2 S_2}\,H^\dagger H^\dagger S_2 S_2+\mathrm{h.c.}$", r"Representation/hypercharge dependent."),
    (r"$\lambda_{S_1^{\dagger 2}S_2^{\dagger 2}}$", r"special $S_1$--$S_2$ quartic", r"$-\lambda_{S_1^{\dagger 2}S_2^{\dagger 2}}(S_1^\dagger)^2(S_2^\dagger)^2+\mathrm{h.c.}$", r"Exact invariant contraction is model dependent."),
    (r"$\lambda_{S_1^\dagger S_2 S_2^{\dagger 2}}$", r"special $S_1$--$S_2$ quartic", r"$-\lambda_{S_1^\dagger S_2 S_2^{\dagger 2}}\,S_1^\dagger S_2(S_2^\dagger)^2+\mathrm{h.c.}$", r"Field-content notation mirrors the RGBeta coupling name."),
    (r"$\lambda_{S_1 S_1^{\dagger 2}S_2^\dagger}$", r"special $S_1$--$S_2$ quartic", r"$-\lambda_{S_1 S_1^{\dagger 2}S_2^\dagger}\,S_1(S_1^\dagger)^2S_2^\dagger+\mathrm{h.c.}$", r"Field-content notation mirrors the RGBeta coupling name."),
    (r"$\lambda_{H H^\dagger S_1^\dagger S_2^\dagger}^{\rm Cross}$", r"special crossed Higgs--scalar quartic", r"A crossed invariant with field content $H,H^\dagger,S_1^\dagger,S_2^\dagger$.", r"Exact $SU(2)$ tensor contraction depends on the representation assignment."),
)


def _load_json_payload_from_summary(
    record: RunRecord,
    summary_key: str,
    *,
    require_success_key: str | None = None,
) -> dict[str, Any] | None:
    """Load one JSON payload referenced by a record summary field."""

    if require_success_key is not None:
        if record.summary.get(require_success_key) != "Success":
            return None

    relative_path = record.summary.get(summary_key)
    if not relative_path:
        return None

    path = record.output_dir / str(relative_path)
    if not path.is_file():
        return None

    try:
        payload = json.loads(path.read_text(encoding="utf-8-sig"))
    except (OSError, json.JSONDecodeError):
        return None

    if payload.get("status") != "Success":
        return None

    return payload


def _coupling_symbol(name: str) -> str:
    """Return the shared report symbol, with a safe fallback for unknown names."""
    shared = paper_symbol_latex(name)
    if shared != name:
        return shared

    return r"\mathrm{" + latex_escape_text(name) + "}"


def load_uv_rge_payload(record: RunRecord) -> dict[str, Any] | None:
    """Load one run's successful UV RGBeta payload."""
    return _load_json_payload_from_summary(record, "UVRGEFile")


def load_eft1_renormalisable_rge_payload(
    record: RunRecord,
) -> dict[str, Any] | None:
    """Load the successful EFT1 renormalisable RGBeta payload."""
    return _load_json_payload_from_summary(
        record,
        "EFT1RenormalisableRGEFile",
        require_success_key="EFT1RenormalisableRGEStatus",
    )


def load_eft1_wilson_rge_payload(
    record: RunRecord,
) -> dict[str, Any] | None:
    """Load the successful EFT1 dimension-five Wilson RGE payload."""
    return _load_json_payload_from_summary(
        record,
        "EFT1WilsonRGEFile",
        require_success_key="EFT1WilsonRGEStatus",
    )


def _ordered_couplings(names: set[str]) -> list[str]:
    preferred = [name for name in PREFERRED_COUPLING_ORDER if name in names]
    remaining = sorted(names.difference(preferred))
    return preferred + remaining


def _extract_balanced(text: str, open_index: int, opener: str, closer: str) -> tuple[str, int] | None:
    """Return the contents and closing index of one balanced delimiter group."""

    if open_index >= len(text) or text[open_index] != opener:
        return None

    depth = 0
    for index in range(open_index, len(text)):
        char = text[index]
        if char == opener:
            depth += 1
        elif char == closer:
            depth -= 1
            if depth == 0:
                return text[open_index + 1:index], index
    return None


def _split_top_level_commas(text: str) -> list[str]:
    """Split function arguments without splitting nested function calls."""

    parts: list[str] = []
    start = 0
    paren = bracket = brace = 0
    for index, char in enumerate(text):
        if char == "(":
            paren += 1
        elif char == ")":
            paren -= 1
        elif char == "[":
            bracket += 1
        elif char == "]":
            bracket -= 1
        elif char == "{":
            brace += 1
        elif char == "}":
            brace -= 1
        elif char == "," and paren == bracket == brace == 0:
            parts.append(text[start:index].strip())
            start = index + 1
    parts.append(text[start:].strip())
    return [part for part in parts if part]


def _clean_index(text: str) -> str:
    """Turn RGBeta flavor-index wrappers into ordinary i,j,... indices."""

    value = text.strip()
    value = value.replace(r"\text{$\$$i}", "i")
    value = value.replace(r"\text{$\$$j}", "j")
    value = value.replace(r"\text{$\$$k}", "k")
    value = value.replace(r"\text{$\$$l}", "l")
    value = value.replace(r"\text{$\$$m}", "m")
    value = value.replace(r"\text{$\$$n}", "n")
    return value


def _rewrite_rgbeta_calls(latex: str) -> str:
    """Convert RGBeta's internal TeXForm heads to conventional matrix notation."""

    text = latex

    # Work from the innermost call outward.  TeXForm renders the relevant
    # RGBeta heads as \text{Name}(...) (or Tr[...]).
    call_names = ("Bar", "Trans", "gen", "heavy", "Matrix")

    changed = True
    while changed:
        changed = False
        best_pos = -1
        best_name = None
        for name in call_names:
            pos = text.rfind(r"\text{" + name + "}(")
            if pos > best_pos:
                best_pos = pos
                best_name = name

        if best_name is not None and best_pos >= 0:
            prefix = r"\text{" + best_name + "}"
            open_index = best_pos + len(prefix)
            parsed = _extract_balanced(text, open_index, "(", ")")
            if parsed is not None:
                argument, close_index = parsed
                end_index = close_index

                if best_name in {"gen", "heavy"}:
                    replacement = _clean_index(argument)

                elif best_name == "Bar":
                    replacement = rf"\left({argument}\right)^{{*}}"

                elif best_name == "Trans":
                    stripped = argument.strip()
                    star_suffix = r"\right)^{*}"
                    if stripped.startswith(r"\left(") and stripped.endswith(star_suffix):
                        core = stripped[len(r"\left("):-len(star_suffix)]
                        replacement = rf"\left({core}\right)^{{\dagger}}"
                    else:
                        replacement = rf"\left({argument}\right)^{{T}}"

                else:  # Matrix
                    factors = _split_top_level_commas(argument)
                    product = r"\,".join(factors)
                    replacement = product

                    # RGBeta represents an indexed matrix product as
                    # Matrix[A,B,...](gen[$i],gen[$j]).
                    next_index = close_index + 1
                    if next_index < len(text) and text[next_index] == "(":
                        parsed_indices = _extract_balanced(text, next_index, "(", ")")
                        if parsed_indices is not None:
                            indices_text, second_close = parsed_indices
                            indices = _split_top_level_commas(indices_text)
                            indices = [_clean_index(index) for index in indices]
                            if indices:
                                replacement = (
                                    rf"\left({product}\right)_{{"
                                    + "".join(indices)
                                    + "}"
                                )
                            end_index = second_close

                text = text[:best_pos] + replacement + text[end_index + 1:]
                changed = True
                continue

        # Tr is rendered with square brackets.
        tr_pos = text.rfind(r"\text{Tr}[")
        if tr_pos >= 0:
            open_index = tr_pos + len(r"\text{Tr}")
            parsed = _extract_balanced(text, open_index, "[", "]")
            if parsed is not None:
                argument, close_index = parsed
                argument = argument.replace(".", r"\,")
                replacement = rf"\operatorname{{Tr}}\!\left({argument}\right)"
                text = text[:tr_pos] + replacement + text[close_index + 1:]
                changed = True

    return text


def _normalise_rgbeta_latex(latex: str) -> str:
    """Return human-readable physics LaTeX from RGBeta's TeXForm output."""

    text = _rewrite_rgbeta_calls(latex.strip())

    # RGBeta symbols are ordinary Mathematica symbols, so TeXForm otherwise
    # emits them as \text{symbol}.  Map the physics names explicitly.
    symbol_names = (
        "gY",
        "g2",
        "g3",
        "yu",
        "yd",
        "ye",
        "y1",
        "y2",
        "h",
        "MF",
        "mSSq",
        "mS1Sq",
        "mS2Sq",
        "lambdaH",
        "lambdaS",
        "lambda3",
        "lambda4",
        "lambda5",
        "lambdaS1",
        "lambdaS2",
        "lambdaH1",
        "lambdaH2",
        "lambda12",
        "lambdaT3",
        "lambdaH1Adj",
        "lambdaH2Adj",
        "lambdaS1Adj",
        "lambdaS2Adj",
        "lambda12Adj",
        "lambda12Cross",
        "lambdaHHdagS2S2",
        "lambdaHHdagS1barS1bar",
        "lambdaS1bar2S2bar2",
        "lambdaS1barS2S2bar2",
        "lambdaS1S1bar2S2bar",
        "lambdaHHdagS1barS2barCross",
    )

    # Long names must be replaced before shorter names such as lambdaH.
    for name in sorted(symbol_names, key=len, reverse=True):
        # Treat every replacement as one TeX atom.  This is important for
        # couplings that already carry a superscript in their display name,
        # e.g. lambdaH1Adj -> \lambda_{H1}^{\rm Adj}.  RGBeta may then
        # raise that coupling to a power; without grouping, TeX sees
        # \lambda_{H1}^{\rm Adj}^2 and aborts with "Double superscript".
        replacement = "{" + rgbeta_symbol_latex(name) + "}"
        text = text.replace(r"\text{" + name + "}", replacement)
        text = re.sub(
            rf"(?<![A-Za-z0-9_]){re.escape(name)}(?![A-Za-z0-9_])",
            lambda _match, replacement=replacement: replacement,
            text,
        )

    text = _clean_index(text)
    text = _trace_shorthand_latex(text)
    return text


def normalise_rgbeta_latex(latex: str) -> str:
    """Public report-layer wrapper for RGBeta LaTeX normalization."""
    return _normalise_rgbeta_latex(latex)


def _trace_shorthand_latex(latex: str) -> str:
    """Use the report's T_nu^(1,2) names for simple neutrino-sector traces.

    The SM T combination is factored in the GroupFactors comparison tables,
    where individual additive coefficients are available.  Here we only
    replace exact single heavy-Yukawa traces without changing algebra.
    """
    text = latex
    patterns = {
        r"\operatorname{Tr}\!\left({y_1}\,\left({y_1}\right)^{\dagger}\right)": r"T_{\nu}^{(1)}",
        r"\operatorname{Tr}\!\left({y_2}\,\left({y_2}\right)^{\dagger}\right)": r"T_{\nu}^{(2)}",
        r"\operatorname{Tr}\!\left(y_1\,\left(y_1\right)^{\dagger}\right)": r"T_{\nu}^{(1)}",
        r"\operatorname{Tr}\!\left(y_2\,\left(y_2\right)^{\dagger}\right)": r"T_{\nu}^{(2)}",
        r"\operatorname{Tr}\!\left({h}\,\left({h}\right)^{\dagger}\right)": r"T_\nu",
        r"\operatorname{Tr}\!\left(h\,\left(h\right)^{\dagger}\right)": r"T_\nu",
    }
    for raw, short in patterns.items():
        text = text.replace(raw, short)
    return text


def _beta_cell(latex: str | None, raw: str | None) -> str:
    """Render one beta function as additive lines inside a comparison cell."""

    if latex and latex.strip():
        cleaned = _normalise_rgbeta_latex(latex)
        terms = split_latex_terms(cleaned)
        return matrix_cell(terms or [cleaned], empty_value=r"---")

    if raw and raw.strip():
        # Old output files can still be inspected, but rerunning is required for
        # the physics-aware LaTeX conversion and conventional gauge normalization.
        return r"\scriptsize\texttt{" + latex_escape_text(raw.strip()) + r"}"

    return r"---"


def _comparison_term_signature(term: str) -> str:
    """Return a coefficient-insensitive key used to align RGE terms across models.

    The *cell* always keeps the complete original term.  This key is used only
    to decide which terms belong in the same comparison column.
    """

    text = term.strip()
    text = re.sub(r"^[+-]\s*", "", text)
    text = text.replace(r"\left", "").replace(r"\right", "")
    text = re.sub(r"\s+", "", text)

    # Ignore representation-dependent numerical prefactors while retaining the
    # symbolic tensor/matrix structure.  Powers/subscripts such as g_2^2 remain.
    text = re.sub(
        r"\\frac\{[-+]?\d+\}\{[-+]?\d+\}",
        r"\\mathsf{c}",
        text,
    )
    text = re.sub(
        r"\\sqrt\{\d+\}",
        r"\\mathsf{c}",
        text,
    )

    # Replace ordinary multiplicative integers, but avoid numbers that are
    # explicitly part of a subscript or superscript.
    text = re.sub(
        r"(?<![_^])(?<![_^]\{)(?<![A-Za-z])\d+(?![A-Za-z])",
        "c",
        text,
    )

    return text


def _coupling_term_rows(
    rows: list[tuple[RunRecord, dict[str, Any]]],
    coupling: str,
) -> tuple[
    list[str],
    dict[int, dict[str, list[str]]],
    dict[str, str],
]:
    """Collect and align the complete additive terms of one beta function."""

    ordered_signatures: list[str] = []
    model_terms: dict[int, dict[str, list[str]]] = {}
    representative: dict[str, str] = {}

    for row_index, (_record, payload) in enumerate(rows):
        latex_betas = payload.get("report_beta_latex", {}) or {}
        latex = latex_betas.get(coupling)

        if not latex or not str(latex).strip():
            model_terms[row_index] = {}
            continue

        cleaned = _normalise_rgbeta_latex(str(latex))
        terms = split_latex_terms(cleaned) or [cleaned]

        grouped: dict[str, list[str]] = {}

        for term in terms:
            signature = _comparison_term_signature(term)

            if signature not in representative:
                representative[signature] = term

            if signature not in ordered_signatures:
                ordered_signatures.append(signature)

            grouped.setdefault(signature, []).append(term)

        model_terms[row_index] = grouped

    return ordered_signatures, model_terms, representative


def _rge_term_cell(terms: list[str] | None) -> str:
    """Render the complete model-specific RGE term(s) in one comparison cell."""

    if not terms:
        return r"---"

    return matrix_cell(terms, empty_value=r"---")


def _search_name_line(name: str) -> str:
    """Render only the human-facing quantity symbol."""
    symbol = _coupling_symbol(str(name)) if name != "C5" else r"C_5"
    return rf"\noindent\textbf{{Quantity: }}${symbol}$\par\smallskip"


def _comparison_record(row: RunRecord | tuple[RunRecord, dict[str, Any]]) -> RunRecord:
    """Return the model record from either report-row representation."""

    if isinstance(row, tuple):
        return row[0]
    return row


def _append_term_comparison_tables(
    lines: list[str],
    signatures: list[str],
    model_terms: dict[int, dict[str, list[str]]],
    representative: dict[str, str],
    rows: list[RunRecord] | list[tuple[RunRecord, dict[str, Any]]],
    *,
    quantity_name: str,
    chunk_size: int = 3,
) -> None:
    """Append the shared chunked term legend and model-comparison tables."""

    signature_chunks = [
        signatures[index:index + chunk_size]
        for index in range(0, len(signatures), chunk_size)
    ]

    for chunk_number, signature_chunk in enumerate(signature_chunks, start=1):
        if chunk_number > 1:
            lines.append(r"\clearpage")
            lines.append(_search_name_line(quantity_name))

        if len(signature_chunks) > 1:
            lines.append(
                rf"\subsection*{{Terms {chunk_number} of {len(signature_chunks)}}}"
            )

        lines.extend(
            [
                r"\begin{center}",
                r"\begin{tabular}{@{}c >{\raggedright\arraybackslash}p{0.82\linewidth}@{}}",
                r"\toprule",
                r"Column & Representative term structure \\",
                r"\midrule",
            ]
        )

        for local_index, signature in enumerate(signature_chunk, start=1):
            lines.append(
                rf"T{local_index} & "
                + r"\(\displaystyle "
                + representative[signature]
                + r"\) \\"
            )
            lines.append(r"\midrule")

        lines.extend(
            [
                r"\bottomrule",
                r"\end{tabular}",
                r"\end{center}",
                r"\smallskip",
            ]
        )

        widths = " ".join(
            r">{\raggedright\arraybackslash}p{0.21\linewidth}"
            for _ in signature_chunk
        )
        column_spec = r"@{}llcccccc " + widths + r"@{}"
        headers = [
            r"Model",
            r"$\alpha$",
            r"$d_{S_1}$",
            r"$Y_{S_1}$",
            r"$d_{S_2}$",
            r"$Y_{S_2}$",
            r"$d_F$",
            r"$Y_F$",
            *[
                rf"T{index}"
                for index in range(1, len(signature_chunk) + 1)
            ],
        ]

        lines.extend(
            [
                r"\tiny",
                rf"\begin{{longtable}}{{{column_spec}}}",
                r"\toprule",
                " & ".join(headers) + r" \\",
                r"\midrule",
                r"\endfirsthead",
                r"\toprule",
                " & ".join(headers) + r" \\",
                r"\midrule",
                r"\endhead",
            ]
        )

        for row_index, row in enumerate(rows):
            record = _comparison_record(row)
            d_s1, y_s1, d_s2, y_s2, d_f, y_f = record_quantum_numbers(record)
            grouped = model_terms.get(row_index, {})
            cells = [
                latex_escape_text(record.name),
                rf"${record.alpha}$",
                rf"${d_s1}$",
                rf"${latex_fraction(y_s1)}$",
                rf"${d_s2}$",
                rf"${latex_fraction(y_s2)}$",
                rf"${d_f}$",
                rf"${latex_fraction(y_f)}$",
                *[
                    _rge_term_cell(grouped.get(signature))
                    for signature in signature_chunk
                ],
            ]
            lines.append(" & ".join(cells) + r" \\")
            lines.append(r"\midrule")

        lines.extend([r"\bottomrule", r"\end{longtable}"])

