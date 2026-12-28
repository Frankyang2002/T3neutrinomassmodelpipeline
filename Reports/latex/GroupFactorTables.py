"""Group-factor data extraction and tabular renderers (not the underlying RGE physics)."""
from __future__ import annotations

import re
"""Stage-aware analytic group-factor comparison reports for the T3 pipeline.

The report layer is downstream of the physics implementations.  All numerical
group factors are read from the analytic modules in ``RGE.group_factors``.
The report uses a single paper-style notation throughout:

* numbered scalar couplings and masses are used consistently in every table;
* one beta function is compared across runs in one table;
* run/model labels are columns, while RGE structures are rows;
* every EFT stage recorded by the threshold pipeline receives a GroupFactors
  report, independent of the threshold ordering;
* the special F-first stage retains the full analytic EFT1 treatment;
* fully decoupled stages display the universal SMEFT Weinberg-operator group
  factors;
* other threshold orderings receive a stage-content/group-theory report without
  reusing beta-function coefficients from a different EFT;
* the F-threshold Wilson tensor is reconstructed from the exported seed rather
  than hard-coded from A--E benchmark values.

For wide studies the run columns are split into chunks so that the generated
PDF remains readable.
"""

from dataclasses import asdict
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import sympy as sp

from common.RunRecords import RunRecord
from Reports.ReportGeneration import (
    beta_symbol_latex,
    compile_latex_document,
    group_factor_report_path,
    latex_escape_text,
    latex_document_preamble,
    paper_notation_key_lines,
    paper_symbol_latex,
    split_latex_terms,
)
from validation.conventions.group_factors.ValidateDirectWeinbergGroupFactors import (
    direct_weinberg_group_factor,
)
from validation.conventions.group_factors.ValidateMassGroupFactors import (
    expected_fermion_mass_coefficients,
)
from validation.conventions.group_factors.YukawaBetaGroupFactors import complete_yukawa_group_factors
from RGE.group_factors.recoupling.PortalQuarticGroupFactors import (
    portal_quartic_beta_group_factors,
)
from validation.conventions.group_factors.ValidateMixingQuarticGroupFactors import (
    mixing_quartic_group_factors,
)
from validation.conventions.group_factors.ValidateMassGroupFactors import (
    scalar_mass_group_factors,
)
from RGE.running.intermediate.tensors.WilsonTensorAdapter import _term_prefactor as _eft1_wilson_term_prefactor
from Reports.RGEComparison import (
    load_eft1_renormalisable_rge_payload,
    load_uv_rge_payload,
    normalise_rgbeta_latex,
)

MAX_RUN_COLUMNS = 3


def _latex_expression(value: object) -> str:
    """Render exact rational/SymPy/string values as mathematical LaTeX."""
    try:
        return sp.latex(sp.sympify(str(value), locals={"sqrt": sp.sqrt}))
    except (sp.SympifyError, TypeError, ValueError):
        return latex_escape_text(value)


def _model_column_label(record: RunRecord) -> str:
    """Compact mathematical run label used as a table column heading."""
    name = latex_escape_text(record.name)
    return rf"\mathrm{{{name}}}\;(\alpha={record.alpha})"


def _run_key(record: RunRecord) -> str:
    """Return a key unique across hypercharge and dimension comparison scans.

    ``record.name`` alone is not unique in the hypercharge study: the five
    alpha values for T3-A all have the same model name.  Using the full
    representation/hypercharge assignment prevents later runs from overwriting
    earlier columns in the comparison dictionaries.
    """
    return (
        f"{record.name}|"
        f"shared={int(record.shared_scalar)}|"
        f"dS1={record.d_s1}|dS2={record.d_s2}|dF={record.d_f}|"
        f"alpha={record.alpha}"
    )


def _hypercharges(record: RunRecord) -> tuple[sp.Rational, sp.Rational, sp.Rational]:
    alpha = int(record.alpha)
    return (
        sp.Rational(alpha, 2),
        sp.Rational(alpha + 2, 2),
        sp.Rational(alpha + 1, 2),
    )


def _valid_records(records: Iterable[RunRecord]) -> list[RunRecord]:
    return [record for record in records if record.summary.get("BuildStatus") == "Success"]


def _chunk_records(values: Sequence[RunRecord], size: int = MAX_RUN_COLUMNS):
    for start in range(0, len(values), size):
        yield list(values[start : start + size])


def _union_keys(per_run: Mapping[str, Mapping[str, object]]) -> list[str]:
    """Preserve first-seen physics ordering while forming a union of structures."""
    keys: list[str] = []
    seen: set[str] = set()
    for values in per_run.values():
        for key in values:
            if key not in seen:
                seen.add(key)
                keys.append(key)
    return keys


_TOKEN_TEX = {
    # Keep these exact spellings local for byte-for-byte report compatibility.
    "mSSq": r"m_S^{2}",
    "mS1Sq": r"m_1^{2}",
    "mS2Sq": r"m_2^{2}",
    "g2_sq": r"g_2^2",
    "gY_sq": r"g_1^2",
    "g2_four": r"g_2^4",
    "gY_four": r"g_1^4",
    "g2sq_gYsq": r"g_1^2g_2^2",
    "C5": r"C_5",
    "Tr_y1": r"T_{\nu}^{(1)}",
    "Tr_y2": r"T_{\nu}^{(2)}",
    "Tnu": r"T_\nu",
    "Tr_Yd": r"\operatorname{Tr}(Y_d^\dagger Y_d)",
    "Tr_Ye": r"\operatorname{Tr}(Y_e^\dagger Y_e)",
    "Tr_Yu": r"\operatorname{Tr}(Y_u^\dagger Y_u)",
    "T": r"T",
    "Tr_y1Ye": r"\operatorname{Tr}(y_1^\dagger y_1Y_e^\dagger Y_e)",
    "Tr_y2Ye": r"\operatorname{Tr}(y_2^\dagger y_2Y_e^\dagger Y_e)",
    "Tr_y1y2": r"\operatorname{Tr}(y_1^\dagger y_1y_2^\dagger y_2)",
    "Tr_MF_y1": r"M_F^\dagger M_F\,T_{\nu}^{(1)}",
    "Tr_MF_y2": r"M_F^\dagger M_F\,T_{\nu}^{(2)}",
    "abs_lambdaT3_sq": r"|\lambda_5|^2",
}


_SPECIAL_STRUCTURE_TEX = {
    # Context-independent special structures only.
}


def _simple_token_tex(token: str) -> str:
    """Render one simple coupling/token without duplicating report notation."""
    if token in _TOKEN_TEX:
        return _TOKEN_TEX[token]

    symbol = paper_symbol_latex(token)
    if symbol != token:
        return symbol

    return rf"\mathrm{{{latex_escape_text(token)}}}"


def _structure_tex(key: str) -> str:
    """Convert implementation structure names into mathematical LaTeX."""
    if key in _SPECIAL_STRUCTURE_TEX:
        return _SPECIAL_STRUCTURE_TEX[key]

    if key in _TOKEN_TEX:
        return _TOKEN_TEX[key]

    symbol = paper_symbol_latex(key)
    if symbol != key:
        return symbol

    # Generated non-singlet sectors use ``beta_x:term``.
    if ":" in key:
        beta_name, term = key.split(":", 1)
        beta_tex = _beta_name_tex(beta_name.removeprefix("beta_"))
        return rf"{beta_tex}\;:\;{_structure_tex(term)}"

    pieces = key.split("*")
    rendered: list[str] = []
    for piece in pieces:
        if piece.endswith("_sq") and piece not in _TOKEN_TEX:
            base = piece[:-3]
            rendered.append(rf"\left({_structure_tex(base)}\right)^2")
        else:
            rendered.append(_simple_token_tex(piece))
    return r"\,".join(rendered)


def _beta_name_tex(name: str) -> str:
    """Return the shared human-facing beta-function label."""
    return beta_symbol_latex(name)


def _as_rational(value: object) -> sp.Rational | None:
    """Return an exact rational when a group-factor value is numeric."""
    try:
        expr = sp.sympify(str(value))
    except (sp.SympifyError, TypeError, ValueError):
        return None
    return sp.Rational(expr) if expr.is_Rational else None


def _compact_trace_group_factors(values: Mapping[str, object]) -> dict[str, object]:
    """Replace the paper combination 3 Tr(Yd)+Tr(Ye)+3 Tr(Yu) by T.

    This is applied only when all three coefficients have exactly the ratio
    required by the definition of T, so no physics information is discarded.
    """
    result = dict(values)
    keys = list(result)

    for ye_key in keys:
        if "Tr_Ye" not in ye_key:
            continue
        yd_key = ye_key.replace("Tr_Ye", "Tr_Yd")
        yu_key = ye_key.replace("Tr_Ye", "Tr_Yu")
        if yd_key not in result or yu_key not in result:
            continue

        c_e = _as_rational(result[ye_key])
        c_d = _as_rational(result[yd_key])
        c_u = _as_rational(result[yu_key])
        if c_e is None or c_d is None or c_u is None:
            continue
        if c_d != 3 * c_e or c_u != 3 * c_e:
            continue

        t_key = ye_key.replace("Tr_Ye", "T")
        result[t_key] = c_e
        del result[ye_key]
        del result[yd_key]
        del result[yu_key]

    keys = list(result)
    for y1_key in keys:
        if "Tr_y1" not in y1_key or y1_key not in result:
            continue
        y2_key = y1_key.replace("Tr_y1", "Tr_y2")
        if y2_key not in result:
            continue
        c1 = _as_rational(result[y1_key])
        c2 = _as_rational(result[y2_key])
        if c1 is None or c2 is None or c1 != c2:
            continue
        result[y1_key.replace("Tr_y1", "Tnu")] = c1
        del result[y1_key]
        del result[y2_key]

    return result


def _fit_group_factor_math(latex: str) -> str:
    """Fit an inline mathematical table entry within its fixed-width column."""
    return rf"\adjustbox{{max width=\linewidth}}{{{latex}}}"


def _comparison_table(
    beta_tex: str,
    records: Sequence[RunRecord],
    per_record_values: Mapping[str, Mapping[str, object]],
) -> list[str]:
    """One beta function, structures in rows and run coefficients in columns."""
    if not records:
        return []

    lines = [rf"\subsection*{{$ {beta_tex} $}}"]
    compact_values = {
        run_key: _compact_trace_group_factors(values)
        for run_key, values in per_record_values.items()
    }
    all_keys = _union_keys(compact_values)

    for chunk_index, chunk in enumerate(_chunk_records(records), start=1):
        if len(records) > MAX_RUN_COLUMNS:
            lines.append(
                rf"\textit{{Run block {chunk_index}: "
                rf"{latex_escape_text(chunk[0].name)}--{latex_escape_text(chunk[-1].name)}}}"
            )

        colspec = "@{}p{0.37\\linewidth}" + "p{0.19\\linewidth}" * len(chunk) + "@{}"
        lines.append(rf"\begin{{longtable}}{{{colspec}}}")
        lines.append(r"\toprule")
        header = [r"$\mathcal{S}$"] + [
            rf"$ {_model_column_label(record)} $" for record in chunk
        ]
        lines.append(" & ".join(_fit_group_factor_math(cell) for cell in header) + r" \\")
        lines.append(r"\midrule")

        for key in all_keys:
            row = [rf"$ {_structure_tex(key)} $"]
            for record in chunk:
                values = compact_values.get(_run_key(record), {})
                if key in values:
                    row.append(rf"$ {_latex_expression(values[key])} $")
                else:
                    row.append(r"$0$")
            lines.append(" & ".join(_fit_group_factor_math(cell) for cell in row) + r" \\")

        lines.append(r"\bottomrule")
        lines.append(r"\end{longtable}")

    return lines


def _mixing_quartic_terms(mix, *, include_heavy_yukawa: bool) -> dict[str, object]:
    terms: dict[str, object] = {
        "lambdaT3*Tr_Yd": mix.yd_trace,
        "lambdaT3*Tr_Ye": mix.ye_trace,
        "lambdaT3*Tr_Yu": mix.yu_trace,
        "lambdaT3*lambdaH": mix.lambdaH,
        "lambdaT3*lambdaH1": mix.lambdaH1,
        "lambdaT3*lambdaH2": mix.lambdaH2,
        "lambdaT3*lambda12": mix.lambda12,
        "g2_sq*lambdaT3": mix.su2_gauge,
        "gY_sq*lambdaT3": mix.u1_gauge,
    }
    if include_heavy_yukawa:
        terms["lambdaT3*Tr_y1"] = mix.y1_trace
        terms["lambdaT3*Tr_y2"] = mix.y2_trace
    if mix.has_lambdaH1Adj:
        terms["lambdaT3*lambdaH1Adj"] = mix.lambdaH1Adj
    if mix.has_lambdaH2Adj:
        terms["lambdaT3*lambdaH2Adj"] = mix.lambdaH2Adj
    if mix.has_lambda12Adj:
        terms["lambdaT3*lambda12Adj"] = mix.lambda12Adj
    if mix.has_lambda12Cross:
        terms["lambdaT3*lambda12Cross"] = mix.lambda12Cross
    return terms


def _uv_group_factor_data(record: RunRecord) -> dict[str, dict[str, object]]:
    y = complete_yukawa_group_factors(
        dS1=record.d_s1,
        dS2=record.d_s2,
        dF=record.d_f,
        alpha=record.alpha,
    )
    mf = expected_fermion_mass_coefficients(
        record.d_s1,
        record.d_s2,
        record.d_f,
        record.alpha,
    )
    ms = scalar_mass_group_factors(
        record.d_s1, record.d_s2, record.d_f, record.alpha
    )
    portal = portal_quartic_beta_group_factors(
        record.d_s1, record.d_s2, record.d_f, record.alpha
    )
    mix = mixing_quartic_group_factors(
        record.d_s1, record.d_s2, record.d_f, record.alpha
    )

    return {
        "y1": asdict(y.y1),
        "y2": asdict(y.y2),
        "MF": {
            "y1_left": mf["y1_left"],
            "y2_right": mf["y2_right"],
            "su2_gauge": mf["su2_gauge"],
            "u1_gauge": mf["u1_gauge"],
        },
        "mS1Sq": dict(ms.beta_mS1Sq),
        "mS2Sq": dict(ms.beta_mS2Sq),
        "lambdaH1": dict(portal.beta_lambdaH1),
        "lambdaH2": dict(portal.beta_lambdaH2),
        "lambda12": dict(portal.beta_lambda12),
        "lambdaT3": _mixing_quartic_terms(mix, include_heavy_yukawa=True),
        "generated_non_singlet": dict(portal.generated_non_singlet),
    }


def _fermion_mass_structure_latex(key: str) -> str:
    mapping = {
        "y1_left": r"(y_1^T y_1^*)M_F",
        "y2_right": r"M_F(y_2^\dagger y_2)",
        "su2_gauge": r"g_2^2M_F",
        "u1_gauge": r"g_1^2M_F",
    }
    return mapping.get(key, _structure_tex(key))


def _comparison_table_yukawa(
    beta_name: str,
    records: Sequence[RunRecord],
    per_record_values: Mapping[str, Mapping[str, object]],
) -> list[str]:
    """Render analytic y1/y2 group factors against the actual RGE structures."""
    if beta_name == "y1":
        structures = {
            "trace": r"T_{\nu}^{(1)}\,y_1",
            "self_matrix": r"y_1y_1^\dagger y_1",
            "cross_matrix": r"y_2y_2^\dagger y_1",
            "charged_lepton_matrix": r"Y_eY_e^\dagger y_1",
            "su2_gauge": r"g_2^2\,y_1",
            "u1_gauge": r"g_1^2\,y_1",
        }
    elif beta_name == "y2":
        structures = {
            "trace": r"T_{\nu}^{(2)}\,y_2",
            "self_matrix": r"y_2y_2^\dagger y_2",
            "cross_matrix": r"y_1y_1^\dagger y_2",
            "charged_lepton_matrix": r"Y_eY_e^\dagger y_2",
            "su2_gauge": r"g_2^2\,y_2",
            "u1_gauge": r"g_1^2\,y_2",
        }
    else:
        raise ValueError(f"Unsupported Yukawa beta name: {beta_name}")

    lines = [rf"\subsection*{{$ \beta_{{{beta_name}}} $}}"]
    for chunk in _chunk_records(records):
        colspec = "@{}p{0.37\\linewidth}" + "p{0.19\\linewidth}" * len(chunk) + "@{}"
        lines.extend([
            rf"\begin{{longtable}}{{{colspec}}}",
            r"\toprule",
            " & ".join(
                [r"$\mathcal{S}$"]
                + [rf"$ {_model_column_label(record)} $" for record in chunk]
            ) + r" \\",
            r"\midrule",
        ])
        for key, structure in structures.items():
            row = [rf"$ {structure} $"]
            for record in chunk:
                value = per_record_values.get(_run_key(record), {}).get(key)
                row.append(r"$0$" if value is None else rf"$ {_latex_expression(value)} $")
            lines.append(" & ".join(row) + r" \\")
        lines.extend([r"\bottomrule", r"\end{longtable}"])
    return lines


def _fermion_mass_comparison_table(
    records: Sequence[RunRecord],
    per_record_values: Mapping[str, Mapping[str, object]],
) -> list[str]:
    if not records:
        return []

    lines = [r"\subsection*{$ \beta_{M_F} $}"]
    all_keys = _union_keys(per_record_values)

    for chunk_index, chunk in enumerate(_chunk_records(records), start=1):
        if len(records) > MAX_RUN_COLUMNS:
            lines.append(rf"\textit{{Run block {chunk_index}}}")

        colspec = "@{}p{0.37\\linewidth}" + "p{0.19\\linewidth}" * len(chunk) + "@{}"
        lines.append(rf"\begin{{longtable}}{{{colspec}}}")
        lines.append(r"\toprule")
        header = [r"$\mathcal{S}$"] + [
            rf"$ {_model_column_label(record)} $" for record in chunk
        ]
        lines.append(" & ".join(_fit_group_factor_math(cell) for cell in header) + r" \\")
        lines.append(r"\midrule")

        for key in all_keys:
            row = [rf"$ {_fermion_mass_structure_latex(key)} $"]
            for record in chunk:
                values = per_record_values.get(_run_key(record), {})
                row.append(
                    rf"$ {_latex_expression(values[key])} $" if key in values else r"$0$"
                )
            lines.append(" & ".join(_fit_group_factor_math(cell) for cell in row) + r" \\")

        lines.append(r"\bottomrule")
        lines.append(r"\end{longtable}")

    return lines


def _eft1_active_scalar_terms(values: Mapping[str, object]) -> dict[str, object]:
    """Keep only structures built from fields/couplings active after F decouples."""
    forbidden_tokens = ("y1", "y2", "MF")
    return {
        key: value
        for key, value in values.items()
        if not any(token in key for token in forbidden_tokens)
    }


def _eft1_group_factor_data(record: RunRecord) -> dict[str, dict[str, object]]:
    ms = scalar_mass_group_factors(
        record.d_s1, record.d_s2, record.d_f, record.alpha
    )
    portal = portal_quartic_beta_group_factors(
        record.d_s1, record.d_s2, record.d_f, record.alpha
    )
    mix = mixing_quartic_group_factors(
        record.d_s1, record.d_s2, record.d_f, record.alpha
    )

    return {
        "mS1Sq": _eft1_active_scalar_terms(ms.beta_mS1Sq),
        "mS2Sq": _eft1_active_scalar_terms(ms.beta_mS2Sq),
        "lambdaH1": _eft1_active_scalar_terms(portal.beta_lambdaH1),
        "lambdaH2": _eft1_active_scalar_terms(portal.beta_lambdaH2),
        "lambda12": _eft1_active_scalar_terms(portal.beta_lambda12),
        "lambdaT3": _mixing_quartic_terms(mix, include_heavy_yukawa=False),
        "generated_non_singlet": _eft1_active_scalar_terms(
            portal.generated_non_singlet
        ),
    }


def _representation_table(records: Sequence[RunRecord], *, include_f: bool) -> list[str]:
    lines = [
        r"\subsection*{Field representations}",
        r"\begin{longtable}{@{}lccc" + ("c" if include_f else "") + r"@{}}",
        r"\toprule",
    ]
    header = [r"run", r"$S_1$", r"$S_2$", r"$\alpha$"]
    if include_f:
        header.insert(3, r"$F$")
    lines.append(" & ".join(header) + r" \\")
    lines.append(r"\midrule")

    for record in records:
        ys1, ys2, yf = _hypercharges(record)
        row = [
            rf"$\mathrm{{{latex_escape_text(record.name)}}}$",
            rf"$({record.d_s1},{sp.latex(ys1)})$",
            rf"$({record.d_s2},{sp.latex(ys2)})$",
        ]
        if include_f:
            row.append(rf"$({record.d_f},{sp.latex(yf)})$")
        row.append(rf"${record.alpha}$")
        lines.append(" & ".join(row) + r" \\")

    lines.extend([r"\bottomrule", r"\end{longtable}"])
    return lines


def _matching_scalar_product_tex(term: Mapping[str, object]) -> str:
    """Render the two scalar legs of a matched term in the complex basis.

    The Matchete seed records both the total number of S1/S2 legs and the
    number of barred legs.  A barred complex scalar is displayed as a daggered
    field.  This presentation deliberately occurs before the conversion to
    global real scalar coordinates.
    """
    pieces: list[str] = []

    for index in (1, 2):
        count = int(term.get(f"Scalar{index}Count", 0) or 0)
        barred = int(term.get(f"BarredScalar{index}Count", 0) or 0)

        if barred < 0 or barred > count:
            raise ValueError(
                f"Invalid barred-scalar count for S{index}: "
                f"{barred} barred out of {count} total."
            )

        unbarred = count - barred

        pieces.extend(
            [rf"S_{index}^\dagger"] * barred
        )
        pieces.extend(
            [rf"S_{index}"] * unbarred
        )

    if len(pieces) != 2:
        raise ValueError(
            "Expected exactly two scalar legs in an EFT1 Wilson term, "
            f"found {len(pieces)}."
        )

    return r"\,".join(pieces)


def _matching_cg_tex(term: Mapping[str, object]) -> str:
    """Render the invariant contractions in one matched complex term."""
    names = [
        str(name)
        for name in (term.get("CGNames", []) or [])
        if str(name).strip()
    ]

    if not names:
        return r"\mathbf{1}"

    rendered: list[str] = []

    invariant_tex = {
        "eps[SU2L]": r"\epsilon",
        "T3Y1CG": r"\mathcal{C}_{LS_1F}",
        "T3Y2CG": r"\mathcal{C}_{LS_2F}",
        "T3MixCG": r"\mathcal{I}_{LLS_1S_2}",
    }

    for name in names:
        rendered.append(
            invariant_tex.get(
                name,
                rf"\mathrm{{{latex_escape_text(name)}}}",
            )
        )

    return r"\,".join(rendered)


def _matching_operator_rows(
    record: RunRecord,
) -> tuple[list[str], str]:
    """Summarise F-threshold operators in the original complex scalar basis.
    """
    seed_path = (
        record.output_dir
        / "data"
        / "eft1_after_F_wilson_seed.json"
    )

    if not seed_path.is_file():
        return [], "No exported EFT1 Wilson seed was available for this run."

    import json

    seed = json.loads(
        seed_path.read_text(encoding="utf-8")
    )

    terms = list(
        seed.get("TreeWilsonTerms", []) or []
    )

    representatives = [
        term
        for term in terms
        if str(term.get("Chirality", "")).strip() == "PL"
    ]

    # Defensive fallback for a future Matchete export containing only one
    # chirality rather than an explicit PL/PR pair.
    if not representatives:
        representatives = terms

    rows: list[str] = []

    seen: set[
        tuple[
            str,
            str,
            tuple[str, ...],
        ]
    ] = set()

    for term in representatives:
        scalar_product = _matching_scalar_product_tex(term)

        prefactor = sp.simplify(
            _eft1_wilson_term_prefactor(term)
        )

        prefactor_tex = (
            sp.latex(prefactor)
            .replace("MF", r"M_F")
        )

        cg_names = tuple(
            str(name)
            for name in (term.get("CGNames", []) or [])
            if str(name).strip()
        )

        cg_tex = _matching_cg_tex(term)

        # Remove only exact duplicate descriptions.  Different scalar
        # structures, coefficients or CG contractions remain independent.
        key = (
            scalar_product,
            sp.srepr(prefactor),
            cg_names,
        )

        if key in seen:
            continue

        seen.add(key)

        operator_tex = (
            r"(L_i^T C L_j)\,"
            + scalar_product
            + r"+\mathrm{h.c.}"
        )

        rows.append(
            rf"$ {operator_tex} $"
            rf" & $ {prefactor_tex} $"
            rf" & $ {cg_tex} $ \\"
        )

    count = len(rows)

    noun = (
        "structure"
        if count == 1
        else "structures"
    )

    note = (
        f"{count} independent complex matched {noun} displayed. "
    )

    return rows, note


def _direct_weinberg_comparison(records: Sequence[RunRecord]) -> list[str]:
    values: dict[str, dict[str, object]] = {}
    for record in records:
        rw = direct_weinberg_group_factor(record.d_s1, record.d_s2, record.d_f)
        values[_run_key(record)] = {"RW": rw.reduced_factor}

    lines = [
        r"\section*{Full Weinberg-coefficient RGE in EFT1}",
        r"Writing the canonical mixed LLSS coefficient as $C_{12}$, the coupled "
        r"one-loop Weinberg equation used in the $F$-first EFT is",
        r"\begin{align}",
        r"16\pi^2\frac{dC_5}{d\ln\mu}={}&"
        r"(2\lambda_1-3g_2^2+2T)C_5\\",
        r"&-\frac32\left[(Y_e^\dagger Y_e)^T C_5"
        r"+C_5(Y_e^\dagger Y_e)\right]\\",
        r"&+R_W\,\lambda_5\,C_{12}.",
        r"\end{align}",
        r"Note: $\frac{7}{2}$ thing isnt there if we integrate out our fermion F so its not here "
        r"\subsection*{Direct $C_{12}\to C_5$ recoupling factor}",
        r"For each representation the source term is",
        r"\["
        r"16\pi^2\,\beta_{C_5}\supset "
        r"R_W\,\lambda_5\,C_{12}."
        r"\]",
    ]

    for chunk in _chunk_records(records):
        colspec = "@{}p{0.37\\linewidth}" + "p{0.19\\linewidth}" * len(chunk) + "@{}"
        lines.append(rf"\begin{{longtable}}{{{colspec}}}")
        lines.append(r"\toprule")
        header = [r"$\mathcal{S}$"] + [
            rf"$ {_model_column_label(record)} $" for record in chunk
        ]
        lines.append(" & ".join(header) + r" \\")
        lines.append(r"\midrule")
        row = [r"$R_W$"] + [
            rf"$ {_latex_expression(values[_run_key(record)]['RW'])} $" for record in chunk
        ]
        lines.append(" & ".join(row) + r" \\")
        lines.extend([r"\bottomrule", r"\end{longtable}"])

    return lines


def _extract_braced(text: str, start: int) -> tuple[str, int] | None:
    """Extract one balanced {...} group starting at ``start``."""
    if start >= len(text) or text[start] != "{":
        return None
    depth = 0
    for index in range(start, len(text)):
        if text[index] == "{":
            depth += 1
        elif text[index] == "}":
            depth -= 1
            if depth == 0:
                return text[start + 1:index], index
    return None


def _numeric_prefactor(term: str) -> tuple[sp.Rational, str]:
    """Split a rendered additive term into exact numeric coefficient and structure."""
    value = term.strip()
    sign = sp.Integer(1)
    if value.startswith("+"):
        value = value[1:].lstrip()
    elif value.startswith("-"):
        sign = -1
        value = value[1:].lstrip()

    # \frac{n}{d} X or \frac{n X}{d}.
    if value.startswith(r"\frac"):
        pos = len(r"\frac")
        first = _extract_braced(value, pos)
        if first is not None:
            numerator, first_end = first
            second_start = first_end + 1
            second = _extract_braced(value, second_start)
            if second is not None:
                denominator, second_end = second
                try:
                    den = sp.Integer(denominator.strip())
                except (TypeError, ValueError):
                    den = None
                if den is not None:
                    num_match = re.match(r"^\s*(\d+)(?:\s+|(?=\\|\{|\())(.*)$", numerator, re.S)
                    if num_match:
                        num = sp.Integer(num_match.group(1))
                        inside_structure = num_match.group(2).strip()
                        remainder = value[second_end + 1:].strip()
                        structure = " ".join(
                            piece for piece in (inside_structure, remainder) if piece
                        )
                        return sp.Rational(sign * num, den), structure
                    if numerator.strip().isdigit():
                        num = sp.Integer(numerator.strip())
                        structure = value[second_end + 1:].strip()
                        return sp.Rational(sign * num, den), structure
                    remainder = value[second_end + 1:].strip()
                    structure = " ".join(
                        piece for piece in (numerator.strip(), remainder) if piece
                    )
                    return sp.Rational(sign, den), structure

    integer = re.match(r"^(\d+)(?:\s+)(.*)$", value, re.S)
    if integer:
        return sign * sp.Integer(integer.group(1)), integer.group(2).strip()

    return sp.Rational(sign), value


def _strip_outer_parentheses(text: str) -> str | None:
    value = text.strip()
    if not (value.startswith("(") and value.endswith(")")):
        return None
    depth = 0
    for index, char in enumerate(value):
        if char == "(":
            depth += 1
        elif char == ")":
            depth -= 1
            if depth == 0 and index != len(value) - 1:
                return None
    return value[1:-1].strip() if depth == 0 else None


def _expanded_rge_terms(latex: str) -> list[tuple[sp.Rational, str]]:
    """Expand simple parenthesised sums after a common numerical prefactor."""
    output: list[tuple[sp.Rational, str]] = []
    for top_term in split_latex_terms(latex) or [latex]:
        outer_coeff, structure = _numeric_prefactor(top_term)
        inner = _strip_outer_parentheses(structure)
        if inner is None:
            output.append((outer_coeff, structure))
            continue
        inner_terms = split_latex_terms(inner)
        if len(inner_terms) <= 1:
            output.append((outer_coeff, structure))
            continue
        for inner_term in inner_terms:
            inner_coeff, inner_structure = _numeric_prefactor(inner_term)
            output.append((sp.Rational(outer_coeff * inner_coeff), inner_structure))
    return output


def _clean_rge_structure_latex(structure: str) -> str:
    """Canonicalize harmless RGBeta TeX formatting for cross-run alignment."""
    value = structure.strip()
    value = value.replace(r"\left", "").replace(r"\right", "")
    value = value.replace(r"\,", " ")
    value = re.sub(r"\{(Y_[ude]|y_[12]|g_[123])\}", r"\1", value)
    value = re.sub(r"\s+", " ", value).strip()
    return value


def _trace_factor(structure: str) -> tuple[str | None, str]:
    """Identify a leading single-species trace and return its remaining structure."""
    value = _clean_rge_structure_latex(structure)
    if not value.startswith(r"\operatorname{Tr}"):
        return None, value

    # RGBeta's normalized form is Tr( Y_x (Y_x)^dagger ) times the rest.
    open_index = value.find("(")
    if open_index < 0:
        return None, value
    depth = 0
    close_index = None
    for index in range(open_index, len(value)):
        if value[index] == "(":
            depth += 1
        elif value[index] == ")":
            depth -= 1
            if depth == 0:
                close_index = index
                break
    if close_index is None:
        return None, value

    trace_body = value[open_index + 1:close_index]
    remainder = value[close_index + 1:].strip()
    species = None
    for candidate in ("Y_d", "Y_e", "Y_u", "y_1", "y_2", "h"):
        if candidate in trace_body:
            others = [
                item for item in ("Y_d", "Y_e", "Y_u", "y_1", "y_2", "h")
                if item != candidate and item in trace_body
            ]
            if not others:
                species = candidate
                break
    return species, remainder


def _compact_saved_trace_terms(
    terms: list[tuple[sp.Rational, str]],
) -> list[tuple[sp.Rational, str]]:
    """Use T and T_nu^(i) whenever the saved RGE terms permit it."""
    ordinary: list[tuple[sp.Rational, str]] = []
    traces: dict[tuple[str, str], sp.Rational] = {}

    for coeff, structure in terms:
        species, remainder = _trace_factor(structure)
        if species is None:
            ordinary.append((coeff, _clean_rge_structure_latex(structure)))
        else:
            key = (species, remainder)
            traces[key] = traces.get(key, sp.Rational(0)) + coeff

    # Combine the exact paper T = Tr(Yeâ€ Ye+3Yuâ€ Yu+3Ydâ€ Yd).
    remainders = {remainder for _, remainder in traces}
    used: set[tuple[str, str]] = set()
    for remainder in sorted(remainders):
        kd, ke, ku = ("Y_d", remainder), ("Y_e", remainder), ("Y_u", remainder)
        if kd in traces and ke in traces and ku in traces:
            ce = traces[ke]
            if traces[kd] == 3 * ce and traces[ku] == 3 * ce:
                structure = r"T" + (r"\," + remainder if remainder else "")
                ordinary.append((ce, structure))
                used.update((kd, ke, ku))

    for remainder in sorted(remainders):
        k1, k2 = ("y_1", remainder), ("y_2", remainder)
        if k1 in traces and k2 in traces and k1 not in used and k2 not in used:
            if traces[k1] == traces[k2]:
                structure = r"T_\nu" + (r"\," + remainder if remainder else "")
                ordinary.append((traces[k1], structure))
                used.update((k1, k2))

    for (species, remainder), coeff in traces.items():
        if (species, remainder) in used:
            continue
        if species == "y_1":
            structure = r"T_{\nu}^{(1)}" + (r"\," + remainder if remainder else "")
        elif species == "y_2":
            structure = r"T_{\nu}^{(2)}" + (r"\," + remainder if remainder else "")
        elif species == "h":
            structure = r"T_\nu" + (r"\," + remainder if remainder else "")
        else:
            trace_symbol = {
                "Y_d": r"\operatorname{Tr}(Y_d^\dagger Y_d)",
                "Y_e": r"\operatorname{Tr}(Y_e^\dagger Y_e)",
                "Y_u": r"\operatorname{Tr}(Y_u^\dagger Y_u)",
            }[species]
            structure = trace_symbol + (r"\," + remainder if remainder else "")
        ordinary.append((coeff, structure))

    return ordinary


def _saved_rge_term_table(
    beta_tex: str,
    records: Sequence[RunRecord],
    per_run: Mapping[str, Mapping[str, object]],
) -> list[str]:
    """Render saved RGBeta beta functions as structure/coefficients tables."""
    if not records:
        return []

    all_structures = _union_keys(per_run)
    lines = [rf"\subsection*{{$ {beta_tex} $}}"]

    for chunk in _chunk_records(records):
        colspec = "@{}p{0.37\\linewidth}" + "p{0.19\\linewidth}" * len(chunk) + "@{}"
        lines.extend([
            rf"\begin{{longtable}}{{{colspec}}}",
            r"\toprule",
            " & ".join(
                [r"$\mathcal{S}$"]
                + [rf"$ {_model_column_label(record)} $" for record in chunk]
            ) + r" \\",
            r"\midrule",
        ])

        for structure in all_structures:
            row = [rf"$ {structure} $"]
            for record in chunk:
                value = per_run.get(_run_key(record), {}).get(structure)
                row.append(r"$0$" if value is None else rf"$ {_latex_expression(value)} $")
            lines.append(" & ".join(_fit_group_factor_math(cell) for cell in row) + r" \\")

        lines.extend([r"\bottomrule", r"\end{longtable}"])

    return lines


def _saved_rge_beta_sections(
    records: Sequence[RunRecord],
    *,
    loader,
    couplings: Sequence[str],
    title: str,
) -> list[str]:
    """Render gauge/Yukawa RGBeta results in the same comparison-table format."""
    lines = [rf"\section*{{{title}}}"]

    for coupling in couplings:
        per_run: dict[str, dict[str, object]] = {}
        have_any = False

        for record in records:
            run_key = _run_key(record)
            payload = loader(record)
            per_run[run_key] = {}
            if payload is None:
                continue
            latex = (payload.get("report_beta_latex", {}) or {}).get(coupling)
            if not latex or not str(latex).strip():
                continue

            normalized = normalise_rgbeta_latex(str(latex))
            terms = _compact_saved_trace_terms(_expanded_rge_terms(normalized))
            for coefficient, structure in terms:
                structure = _clean_rge_structure_latex(structure)
                per_run[run_key][structure] = (
                    sp.Rational(per_run[run_key].get(structure, 0))
                    + sp.Rational(coefficient)
                )
                have_any = True

        if not have_any:
            continue

        symbol = paper_symbol_latex(coupling)
        lines.extend(
            _saved_rge_term_table(
                rf"\beta_{{{symbol}}}^{{(1)}}",
                records,
                per_run,
            )
        )

    return lines

