from __future__ import annotations

import re
"""Stage-aware analytic group-factor comparison reports for the T3 pipeline.

The report layer is downstream of the physics implementations.  All numerical
group factors are read from the analytic modules in ``validation.conventions.group_theory``.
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
from validation.conventions.group_theory.c12_group_factors import direct_weinberg_group_factor
from validation.conventions.group_theory.ValidateMassGroupFactors import (
    expected_fermion_mass_coefficients,
)
from validation.conventions.group_theory.YukawaBetaGroupFactors import complete_yukawa_group_factors
from validation.conventions.group_theory.PortalQuarticFactors import (
    portal_quartic_beta_group_factors,
)
from validation.conventions.group_theory.ValidateMixingQuarticGroupFactors import (
    mixing_quartic_group_factors,
)
from validation.conventions.group_theory.ValidateMassGroupFactors import (
    scalar_mass_group_factors,
)
from RGE.running.intermediate.tensors.WilsonTensorAdapter import _term_prefactor as _eft1_wilson_term_prefactor
from Reports.RGEComparison import (
    load_eft1_renormalisable_rge_payload,
    load_uv_rge_payload,
    normalise_rgbeta_latex,
)


from Reports.latex.GroupFactorTables import (
    MAX_RUN_COLUMNS,
    _latex_expression,
    _model_column_label,
    _run_key,
    _hypercharges,
    _valid_records,
    _chunk_records,
    _union_keys,
    _TOKEN_TEX,
    _SPECIAL_STRUCTURE_TEX,
    _simple_token_tex,
    _structure_tex,
    _beta_name_tex,
    _as_rational,
    _compact_trace_group_factors,
    _fit_group_factor_math,
    _comparison_table,
    _mixing_quartic_terms,
    _uv_group_factor_data,
    _fermion_mass_structure_latex,
    _comparison_table_yukawa,
    _fermion_mass_comparison_table,
    _eft1_active_scalar_terms,
    _eft1_group_factor_data,
    _representation_table,
    _matching_scalar_product_tex,
    _matching_cg_tex,
    _matching_operator_rows,
    _direct_weinberg_comparison,
    _extract_braced,
    _numeric_prefactor,
    _strip_outer_parentheses,
    _expanded_rge_terms,
    _clean_rge_structure_latex,
    _trace_factor,
    _compact_saved_trace_terms,
    _saved_rge_term_table,
    _saved_rge_beta_sections,
)

def _weinberg_index_conventions() -> list[str]:
    """Explain flavour versus scalar indices used by the EFT1 Wilson tensor."""
    return [
        r"\section*{Weinberg and scalar-index conventions}",
        r"The index sets in the EFT1 Wilson coefficient have different physical meanings:",
        r"\begin{itemize}",
        r"\item $i,j$ are lepton-flavour indices.  These are the indices that survive "
        r"into the low-energy Weinberg coefficient $C_5^{ij}$.",
        r"\item In a complex irreducible-representation basis, $A$ labels a component "
        r"of $S_1$ and $B$ labels a component of $S_2$.  The operator coefficient may "
        r"therefore be written schematically as $C_{LLS_1S_2}^{ij;AB}$.",
        r"\item The EFT1 Wilson adapter converts the scalar fields to a global real-scalar "
        r"basis.  The stored tensor is then $C_{ijab}$.  The indices $a,b$ label real "
        r"scalar components in that basis; they are neither flavour indices nor generator indices.",
        r"\item At the scalar threshold the scalar indices are contracted through the "
        r"$\lambda_5$ interaction and the $SU(2)_L$ recoupling.  The result is the "
        r"scalar-free SMEFT coefficient $C_5^{ij}$, symmetric in $i,j$.",
        r"\end{itemize}",
    ]


def _eft1_c12_master_rge_section() -> list[str]:
    """Render a compact and then component-level EFT1 C12 RGE.

    The paper-style matrix equation is used only to organize the flavour and
    scalar-index action.  The authoritative implementation remains the complete
    real-scalar psi^2 phi^2 tensor equation in ``RGE.running.intermediate.tensors.WilsonTensorRGE``.
    """
    return [
        r""
    ]


def _matching_operator_section(
    records: Sequence[RunRecord],
) -> list[str]:
    """Display F-threshold ma tching in the original complex scalar basis."""
    lines = [
        r"."
    ]

    for record in records:
        rows, note = _matching_operator_rows(record)

        lines.append(
            rf"\subsection*{{$ {_model_column_label(record)} $}}"
        )

        lines.append(
            rf"\textit{{{latex_escape_text(note)}}}"
        )

        if not rows:
            continue

        lines.extend(
            [
                r"\begin{longtable}{@{}"
                r"p{0.36\linewidth}"
                r"p{0.25\linewidth}"
                r"p{0.29\linewidth}"
                r"@{}}",
                r"\toprule",
                r"complex matched operator"
                r" & matched prefactor"
                r" & $SU(2)_L$ invariant \\",
                r"\midrule",
                *rows,
                r"\bottomrule",
                r"\end{longtable}",
            ]
        )

    return lines

def _generated_non_singlet_section(
    records: Sequence[RunRecord],
    stage_data: Mapping[str, Mapping[str, Mapping[str, object]]],
) -> list[str]:
    """Render one comparison table for each generated extra quartic coupling.

    The analytic portal module stores these entries as
    ``beta_<coupling>:<structure>``.  Here they are regrouped so every beta
    function has structures in rows and models/runs in columns, matching the
    rest of the report.
    """
    coupling_order = (
        "lambdaH1Adj",
        "lambdaH2Adj",
        "lambda12Adj",
        "lambda12Cross",
        "lambdaS1Adj",
        "lambdaS2Adj",
    )

    grouped: dict[str, dict[str, dict[str, object]]] = {
        coupling: {_run_key(record): {} for record in records}
        for coupling in coupling_order
    }

    discovered: list[str] = []

    for record in records:
        run_key = _run_key(record)
        flat = stage_data[run_key].get("generated_non_singlet", {})
        for full_key, value in flat.items():
            if ":" not in full_key:
                continue
            beta_key, structure = full_key.split(":", 1)
            if not beta_key.startswith("beta_"):
                continue
            coupling = beta_key.removeprefix("beta_")
            if coupling not in grouped:
                grouped[coupling] = {
                    _run_key(item): {}
                    for item in records
                }
            grouped[coupling][run_key][structure] = value
            if coupling not in discovered:
                discovered.append(coupling)

    ordered = [
        coupling
        for coupling in coupling_order
        if coupling in discovered
    ] + [
        coupling
        for coupling in discovered
        if coupling not in coupling_order
    ]

    if not ordered:
        return []

    lines = [r"\section*{Additional scalar-coupling beta functions}"]
    for coupling in ordered:
        per_run = grouped[coupling]
        if not any(per_run.values()):
            continue
        lines.extend(
            _comparison_table(
                _beta_name_tex(coupling),
                records,
                per_run,
            )
        )
    return lines


def _notation_table(rows: Sequence[tuple[str, str]]) -> list[str]:
    lines = [
        r"\section*{Notation key}",
        r"\begin{longtable}{@{}p{0.23\linewidth}p{0.69\linewidth}@{}}",
        r"\toprule",
        r"symbol & interaction / definition \\",
        r"\midrule",
    ]
    lines.extend(rf"{symbol} & {term} \\" for symbol, term in rows)
    lines.extend([r"\bottomrule", r"\end{longtable}"])
    return lines


def _uv_notation_key() -> list[str]:
    return _notation_table([
        (r"$g_1,g_2,g_3$", r"SM gauge interactions"),
        (r"$Y_u,Y_d,Y_e$", r"SM Yukawa interactions"),
        (r"$y_1$", r"$LFS_1+\mathrm{h.c.}$"),
        (r"$y_2$", r"$LFS_2+\mathrm{h.c.}$"),
        (r"$M_F$", r"$-\bar FM_FF$"),
        (r"$T$", r"$\operatorname{Tr}(Y_e^\dagger Y_e+3Y_u^\dagger Y_u+3Y_d^\dagger Y_d)$"),
        (r"$T_\nu^{(1)}$", r"$\operatorname{Tr}(y_1^\dagger y_1)$"),
        (r"$T_\nu^{(2)}$", r"$\operatorname{Tr}(y_2^\dagger y_2)$"),
        (r"$T_\nu$", r"$T_\nu^{(1)}+T_\nu^{(2)}$"),
        (r"$m_1^2,m_2^2$", r"$m_1^2S_1^\dagger S_1,\ m_2^2S_2^\dagger S_2$"),
        (r"$\lambda_1$", r"$\frac12\lambda_1(H^\dagger H)^2$"),
        (r"$\lambda_{S_i}^{(1)}$", r"$\frac12\lambda_{S_i}^{(1)}(S_i^\dagger S_i)^2$"),
        (r"$\lambda_{HS_i}^{(1)}$", r"$(H^\dagger H)(S_i^\dagger S_i)$"),
        (r"$\lambda_{HS_i}^{(A)}$", r"$(H^\dagger T^AH)(S_i^\dagger T^AS_i)$"),
        (r"$\lambda_5$", r"$HHS_1S_2^\dagger+\mathrm{h.c.}$"),
        (r"$\lambda_{12}^{(1)}$", r"$(S_1^\dagger S_1)(S_2^\dagger S_2)$"),
        (r"$\lambda_{12}^{(A)}$", r"$(S_1^\dagger T^AS_1)(S_2^\dagger T^AS_2)$"),
        (r"$\lambda_{12}^{(\times)}$", r"$(S_1^\dagger S_2)(S_2^\dagger S_1)$"),
    ])


def _eft1_notation_key() -> list[str]:
    return _notation_table([
        (r"$g_1,g_2,g_3$", r"SM gauge interactions"),
        (r"$Y_u,Y_d,Y_e$", r"SM Yukawa interactions"),
        (r"$T$", r"$\operatorname{Tr}(Y_e^\dagger Y_e+3Y_u^\dagger Y_u+3Y_d^\dagger Y_d)$"),
        (r"$m_1^2,m_2^2$", r"$m_1^2S_1^\dagger S_1,\ m_2^2S_2^\dagger S_2$"),
        (r"$\lambda_1$", r"$\frac12\lambda_1(H^\dagger H)^2$"),
        (r"$\lambda_{S_i}^{(1)}$", r"$\frac12\lambda_{S_i}^{(1)}(S_i^\dagger S_i)^2$"),
        (r"$\lambda_{HS_i}^{(1)}$", r"$(H^\dagger H)(S_i^\dagger S_i)$"),
        (r"$\lambda_{HS_i}^{(A)}$", r"$(H^\dagger T^AH)(S_i^\dagger T^AS_i)$"),
        (r"$\lambda_5$", r"$HHS_1S_2^\dagger+\mathrm{h.c.}$"),
        (r"$\lambda_{12}^{(1)}$", r"$(S_1^\dagger S_1)(S_2^\dagger S_2)$"),
        (r"$\lambda_{12}^{(A)}$", r"$(S_1^\dagger T^AS_1)(S_2^\dagger T^AS_2)$"),
        (r"$\lambda_{12}^{(\times)}$", r"$(S_1^\dagger S_2)(S_2^\dagger S_1)$"),
        (r"$C_{LLS_1S_2}^{ij;AB}$", r"$L_iL_jS_1^AS_2^B$"),
        (r"$C_{ijab}$", r"$L_iL_j\phi_a\phi_b$"),
        (r"$C_5^{ij}$", r"$(L_i^TCL_j)HH$"),
        (r"$R_W$", r"$16\pi^2\beta_{C_5}\supset R_W\lambda_5C_{LLS_1S_2}$"),
    ])


def _group_factor_document_header(title: str, stage_text: str) -> list[str]:
    return [
        *latex_document_preamble(
            "9pt",
            "a4paper,margin=1.15cm",
            "amsmath,amssymb,booktabs,longtable,array,adjustbox",
            r"\setlength{\parindent}{0pt}",
            r"\setlength{\parskip}{0.45em}",
            r"\setlength{\tabcolsep}{3.5pt}",
            r"\renewcommand{\arraystretch}{1.16}",
        ),
        rf"\section*{{{title}}}",
        stage_text,
        r"\["
        r"j=\frac{d-1}{2},\qquad "
        r"C_2(d)=\frac{d^2-1}{4},\qquad "
        r"T(d)=\frac{d(d^2-1)}{12}."
        r"\]",
        r"In every comparison table, $\mathcal{S}$ denotes the RGE structure "
        r"multiplying the displayed group factor in $16\pi^2\beta$.",
    ]


def _stage_summary_payload(record: RunRecord, stage_label: str) -> Mapping[str, object] | None:
    """Return one serialized EFT-stage payload by label."""
    for stage in record.summary.get("EFTStages", []) or []:
        if str(stage.get("Label", "")).strip() == stage_label:
            return stage
    return None


def _stage_display_labels(records: Sequence[RunRecord]) -> list[str]:
    """Return all EFT-stage labels in first-seen threshold order."""
    labels: list[str] = []
    for record in records:
        for stage in record.summary.get("EFTStages", []) or []:
            label = str(stage.get("Label", "")).strip()
            if label and label not in labels:
                labels.append(label)
    return labels


def _records_at_stage(
    records: Sequence[RunRecord],
    stage_label: str,
) -> list[RunRecord]:
    """Return successful records that actually contain ``stage_label``."""
    return [
        record
        for record in _valid_records(records)
        if _stage_summary_payload(record, stage_label) is not None
    ]


def _active_fields_for_stage(
    record: RunRecord,
    stage_label: str,
) -> tuple[str, ...]:
    payload = _stage_summary_payload(record, stage_label) or {}
    return tuple(str(field) for field in payload.get("ActiveHeavyFields", []) or [])


def _integrated_fields_for_stage(
    record: RunRecord,
    stage_label: str,
) -> tuple[str, ...]:
    payload = _stage_summary_payload(record, stage_label) or {}
    return tuple(str(field) for field in payload.get("IntegratedFields", []) or [])


def _stage_is_f_first_eft1(
    record: RunRecord,
    stage_label: str,
) -> bool:
    """Return True for the analytically supported SM+S1+S2 EFT after F."""
    return (
        set(_integrated_fields_for_stage(record, stage_label)) == {"F"}
        and set(_active_fields_for_stage(record, stage_label))
        == ({"S"} if record.shared_scalar else {"S1", "S2"})
    )


def _stage_is_fully_decoupled(
    record: RunRecord,
    stage_label: str,
) -> bool:
    """Return True when no T3 heavy field remains dynamical."""
    return len(_active_fields_for_stage(record, stage_label)) == 0


def _stage_content_table(
    records: Sequence[RunRecord],
    stage_label: str,
) -> list[str]:
    """Show the threshold action and surviving heavy-field content."""
    if not records:
        return []

    shared = all(record.shared_scalar for record in records)
    if shared:
        lines = [
            r"\section*{Stage field content}",
            r"\begin{longtable}{@{}lcc p{0.24\linewidth}p{0.24\linewidth}@{}}",
            r"\toprule",
            r"run & $S$ & $F$ & integrated at this stage & active after matching \\",
            r"\midrule",
        ]
        for record in records:
            y_s = sp.Rational(1, 2)
            y_f = sp.Rational(0)
            integrated = _integrated_fields_for_stage(record, stage_label)
            active = _active_fields_for_stage(record, stage_label)
            lines.append(
                " & ".join(
                    [
                        latex_escape_text(record.name),
                        rf"$({record.d_s1},{_latex_expression(y_s)})$",
                        rf"$({record.d_f},{_latex_expression(y_f)})$",
                        latex_escape_text(", ".join(integrated) if integrated else "none"),
                        latex_escape_text(", ".join(active) if active else "none"),
                    ]
                )
                + r" \\"
            )
        lines.extend([r"\bottomrule", r"\end{longtable}"])
        return lines

    lines = [
        r"\section*{Stage field content}",
        r"\begin{longtable}{@{}lccc p{0.20\linewidth}p{0.20\linewidth}@{}}",
        r"\toprule",
        r"run & $S_1$ & $S_2$ & $F$ & integrated at this stage & active after matching \\",
        r"\midrule",
    ]

    for record in records:
        y_s1, y_s2, y_f = _hypercharges(record)
        representations = {
            "S1": rf"$({record.d_s1},{_latex_expression(y_s1)})$",
            "S2": rf"$({record.d_s2},{_latex_expression(y_s2)})$",
            "F": rf"$({record.d_f},{_latex_expression(y_f)})$",
        }
        integrated = _integrated_fields_for_stage(record, stage_label)
        active = _active_fields_for_stage(record, stage_label)
        lines.append(
            " & ".join(
                [
                    latex_escape_text(record.name),
                    representations["S1"],
                    representations["S2"],
                    representations["F"],
                    latex_escape_text(", ".join(integrated) if integrated else "none"),
                    latex_escape_text(", ".join(active) if active else "none"),
                ]
            )
            + r" \\"
        )

    lines.extend([r"\bottomrule", r"\end{longtable}"])
    return lines


def _active_quantity_table(
    records: Sequence[RunRecord],
    stage_label: str,
) -> list[str]:
    """List which T3 renormalisable quantities remain active in a generic stage.

    This table deliberately does not recycle UV beta-function coefficients after
    a field has been removed.  The coefficient set changes with the EFT field
    content and must come from a dedicated stage-RGE calculation.
    """
    if not records:
        return []

    quantity_rules = (
        (r"$y_1$", lambda active: {"F", "S1"}.issubset(active)),
        (r"$y_2$", lambda active: {"F", "S2"}.issubset(active)),
        (r"$M_F$", lambda active: "F" in active),
        (r"$m_1^2$", lambda active: "S1" in active),
        (r"$m_2^2$", lambda active: "S2" in active),
        (r"$\lambda_{S_1}^{(1)}$", lambda active: "S1" in active),
        (r"$\lambda_{S_2}^{(1)}$", lambda active: "S2" in active),
        (r"$\lambda_{HS_1}^{(1)},\,\lambda_{HS_1}^{(A)}$", lambda active: "S1" in active),
        (r"$\lambda_{HS_2}^{(1)},\,\lambda_{HS_2}^{(A)}$", lambda active: "S2" in active),
        (
            r"$\lambda_5,\,\lambda_{12}^{(1)},\,\lambda_{12}^{(A)},\,\lambda_{12}^{(\times)}$",
            lambda active: {"S1", "S2"}.issubset(active),
        ),
    )

    lines = [
        r"\section*{Active renormalisable T3 quantities}",
        r"$g_1$, $g_2$, $g_3$, $Y_u$, $Y_d$, $Y_e$ and the SM Higgs "
        r"couplings remain active at every stage.",
        r"\begin{longtable}{@{}p{0.45\linewidth}"
        + "c" * len(records)
        + r"@{}}",
        r"\toprule",
        " & ".join(
            [r"quantity"]
            + [rf"$ {_model_column_label(record)} $" for record in records]
        )
        + r" \\",
        r"\midrule",
    ]

    for symbol, predicate in quantity_rules:
        cells = [symbol]
        for record in records:
            active = set(_active_fields_for_stage(record, stage_label))
            cells.append(r"$\checkmark$" if predicate(active) else r"$-$")
        lines.append(" & ".join(cells) + r" \\")

    lines.extend([r"\bottomrule", r"\end{longtable}"])
    return lines


def _smeft_notation_key() -> list[str]:
    """Minimal notation key for a stage with only the SMEFT Weinberg operator."""
    return [
        r"\section*{Notation key}",
        r"\begin{longtable}{@{}p{0.19\linewidth}p{0.73\linewidth}@{}}",
        r"\toprule",
        r"symbol & interaction / definition \\",
        r"\midrule",
        r"$g_1$ & $D_\mu\supset i g_1 Y B_\mu$ \\",
        r"$g_2$ & $D_\mu\supset i g_2 T^A W_\mu^A$ \\",
        r"$g_3$ & $D_\mu\supset i g_3 t^A G_\mu^A$ \\",
        r"$Y_u$ & $-\bar Q\,Y_u\,\widetilde H\,u+\mathrm{h.c.}$ \\",
        r"$Y_d$ & $-\bar Q\,Y_d\,H\,d+\mathrm{h.c.}$ \\",
        r"$Y_e$ & $-\bar L\,Y_e\,H\,e+\mathrm{h.c.}$ \\",
        r"$T$ & $\operatorname{Tr}\!\left(Y_e^\dagger Y_e"
        r"+3Y_u^\dagger Y_u+3Y_d^\dagger Y_d\right)$ \\",
        r"$\lambda_1$ & $\frac12\lambda_1(H^\dagger H)^2$ \\",
        r"$C_5^{ij}$ & $(L_i^T C L_j)\,H H$ \\",
        r"\bottomrule",
        r"\end{longtable}",
    ]


def _smeft_c5_group_factor_table(records: Sequence[RunRecord]) -> list[str]:
    """Universal one-loop SMEFT Weinberg group factors after full decoupling."""
    per_run = {
        _run_key(record): {
            "lambdaH*C5": sp.Integer(2),
            "g2_sq*C5": sp.Integer(-3),
            "T*C5": sp.Integer(2),
            "YeLeft": sp.Rational(-3, 2),
            "YeRight": sp.Rational(-3, 2),
        }
        for record in records
    }

    previous = dict(_SPECIAL_STRUCTURE_TEX)
    _SPECIAL_STRUCTURE_TEX.update(
        {
            "YeLeft": r"(Y_e^\dagger Y_e)^T C_5",
            "YeRight": r"C_5(Y_e^\dagger Y_e)",
        }
    )
    try:
        return _comparison_table(
            r"\beta_{C_5}",
            records,
            per_run,
        )
    finally:
        _SPECIAL_STRUCTURE_TEX.clear()
        _SPECIAL_STRUCTURE_TEX.update(previous)


def _write_gf_f_first_stage_shared(
    records: list[RunRecord],
    *,
    stage_label: str,
    report_root: Path,
) -> Path:
    path = group_factor_report_path(stage_label, report_root=report_root)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = _group_factor_document_header(
        "Scotogenic/shared-scalar group factors: " + stage_label.replace("_", r"\_"),
        r"Active theory: $\mathrm{SM}+S+C_{LLSS}$. The heavy fermion is absent.",
    )
    lines.extend(_shared_scalar_notation_key())
    lines.extend(_stage_content_table(records, stage_label))
    lines.extend(_saved_rge_beta_sections(
        records,
        loader=load_eft1_renormalisable_rge_payload,
        couplings=("gY", "g2", "g3", "yu", "yd", "ye", "mSSq",
                   "lambdaH", "lambdaS", "lambda3", "lambda4", "lambda5"),
        title="Renormalisable one-loop beta functions in this EFT",
    ))
    lines.extend(_eft1_c12_master_rge_section())
    lines.extend(_direct_weinberg_comparison(records))
    lines.extend([
        r"\section*{Matching-basis note}",
        r"The Matchete threshold calculation still uses the two formal T3 scalar "
        r"legs internally.  In this report they are identified with one physical "
        r"field through $S_1=i\sigma_2S^*$ and $S_2=S$; raw formal-basis "
        r"$y_1/y_2$ component samples are therefore not displayed.",
    ])
    lines.extend([r"\end{document}", ""])
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def _write_gf_f_first_stage(
    records: list[RunRecord],
    *,
    stage_label: str,
    report_root: Path,
) -> Path:
    """Write the full analytically supported F-first intermediate-EFT report."""
    if records and all(record.shared_scalar for record in records):
        return _write_gf_f_first_stage_shared(
            records, stage_label=stage_label, report_root=report_root
        )
    path = group_factor_report_path(stage_label, report_root=report_root)
    path.parent.mkdir(parents=True, exist_ok=True)

    lines = _group_factor_document_header(
        "T3 group factors: " + stage_label.replace("_", r"\_"),
        (
            r"Active theory: $\mathrm{SM}+S_1+S_2+C_{LLS_1S_2}$.  "
            r"The fermion $F$ is absent, so $y_1$, $y_2$ and $M_F$ are not "
            r"running EFT couplings."
        ),
    )
    lines.extend(_uv_notation_key())
    lines.extend(_stage_content_table(records, stage_label))
    lines.extend(_representation_table(records, include_f=False))
    lines.extend(
        _saved_rge_beta_sections(
            records,
            loader=load_eft1_renormalisable_rge_payload,
            couplings=("gY", "g2", "g3", "yu", "yd", "ye"),
            title="Gauge and Yukawa beta functions in this EFT",
        )
    )

    eft_data = {
        _run_key(record): _eft1_group_factor_data(record)
        for record in records
    }

    for key in ("mS1Sq", "mS2Sq", "lambdaH1", "lambdaH2", "lambda12", "lambdaT3"):
        lines.extend(
            _comparison_table(
                _beta_name_tex(key),
                records,
                {
                    _run_key(record): eft_data[_run_key(record)][key]
                    for record in records
                },
            )
        )

    lines.extend(_generated_non_singlet_section(records, eft_data))
    lines.extend(_eft1_c12_master_rge_section())
    lines.extend(_direct_weinberg_comparison(records))
    lines.extend(_matching_operator_section(records))

    lines.extend(
        [
            r"\section*{Next threshold}",
            r"Further matching depends on the next field or fields selected by "
            r"the threshold plan.  Once all T3 fields are removed, their "
            r"representation dependence is carried by the matched $C_5$ "
            r"boundary condition and the subsequent SMEFT running is universal.",
            r"\end{document}",
            "",
        ]
    )

    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def _write_gf_fully_decoupled_stage(
    records: list[RunRecord],
    *,
    stage_label: str,
    report_root: Path,
) -> Path:
    """Write the universal SMEFT GroupFactors report after all T3 fields decouple."""
    path = group_factor_report_path(stage_label, report_root=report_root)
    path.parent.mkdir(parents=True, exist_ok=True)

    lines = _group_factor_document_header(
        "T3 group factors: " + stage_label.replace("_", r"\_"),
        (
            r"Active theory: SMEFT with the Weinberg operator $C_5$.  "
            r"No T3 heavy field remains dynamical."
        ),
    )
    lines.extend(_smeft_notation_key())
    lines.extend(_stage_content_table(records, stage_label))
    if records and all(record.shared_scalar for record in records):
        lines.extend(
            [
                r"\section*{Decoupling statement}",
                r"All dependence on the heavy scalar $S$ and fermion $F$ is "
                r"contained in the matched boundary value "
                r"$C_5(\mu_{\mathrm{th}})$.  Below the final threshold the "
                r"one-loop Weinberg-operator running is the universal SMEFT result.",
            ]
        )
    else:
        lines.extend(
            [
                r"\section*{Decoupling statement}",
                r"All dependence on the original $S_1$, $S_2$ and $F$ "
                r"representations is contained in the matched boundary value "
                r"$C_5(\mu_{\mathrm{th}})$.  The one-loop running below the final "
                r"threshold is common to all T3 classes.",
            ]
        )
    lines.extend(_smeft_c5_group_factor_table(records))
    lines.extend(
        [
            r"\section*{Flavor form}",
            r"\begin{align}",
            r"16\pi^2\frac{dC_5}{d\ln\mu}"
            r"&=(2\lambda_1-3g_2^2+2T)C_5\\",
            r"&\quad-\frac32\left["
            r"(Y_e^\dagger Y_e)^T C_5+C_5(Y_e^\dagger Y_e)"
            r"\right].",
            r"\end{align}",
            r"\end{document}",
            "",
        ]
    )

    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def _write_gf_generic_intermediate_stage(
    records: list[RunRecord],
    *,
    stage_label: str,
    report_root: Path,
) -> Path:
    """Write a safe GroupFactors report for any other threshold ordering.

    A dedicated RGE coefficient table is intentionally not fabricated here:
    removing S1 or S2 before F changes the dynamical field content, so the UV
    or F-first EFT beta coefficients cannot simply be recycled.
    """
    path = group_factor_report_path(stage_label, report_root=report_root)
    path.parent.mkdir(parents=True, exist_ok=True)

    active_examples = sorted(
        {
            tuple(_active_fields_for_stage(record, stage_label))
            for record in records
        }
    )
    active_text = "; ".join(
        ", ".join(active) if active else "none"
        for active in active_examples
    )

    lines = _group_factor_document_header(
        "T3 group factors: " + stage_label.replace("_", r"\_"),
        (
            r"Threshold-order-aware EFT stage.  Active heavy-field content: "
            + latex_escape_text(active_text)
            + r"."
        ),
    )
    lines.extend(_eft1_notation_key())
    lines.extend(_stage_content_table(records, stage_label))
    lines.extend(_active_quantity_table(records, stage_label))
    lines.extend(
        [
            r"\section*{Stage-specific group-factor status}",
            r"The threshold ordering at this stage is supported by the report "
            r"layer, so a PDF is produced for it.  A dedicated analytic "
            r"renormalisable-RGE group-factor module is not currently available "
            r"for this reduced heavy-field content.  Coefficients from the UV "
            r"theory or from the special $F$-first EFT are therefore not reused "
            r"here, because doing so would assign beta-function coefficients "
            r"from the wrong dynamical theory.",
            r"\section*{Representation invariants}",
        ]
    )
    lines.extend(_representation_table(records, include_f=True))
    lines.extend(
        [
            r"\section*{Next threshold}",
            r"The next GroupFactors PDF is generated from the next serialized "
            r"EFT-stage label in the threshold plan, independent of which field "
            r"is removed next.",
            r"\end{document}",
            "",
        ]
    )

    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def write_gf_stage(
    records: list[RunRecord],
    *,
    stage_label: str,
    report_root: Path,
) -> Path | None:
    """Write the GroupFactors report for one actual serialized EFT stage."""
    relevant = _records_at_stage(records, stage_label)
    if not relevant:
        return None

    if all(_stage_is_f_first_eft1(record, stage_label) for record in relevant):
        return _write_gf_f_first_stage(
            relevant,
            stage_label=stage_label,
            report_root=report_root,
        )

    if all(_stage_is_fully_decoupled(record, stage_label) for record in relevant):
        return _write_gf_fully_decoupled_stage(
            relevant,
            stage_label=stage_label,
            report_root=report_root,
        )

    return _write_gf_generic_intermediate_stage(
        relevant,
        stage_label=stage_label,
        report_root=report_root,
    )


def _shared_scalar_notation_key() -> list[str]:
    return [
        r"\section*{Notation key}",
        r"\begin{longtable}{@{}p{0.21\linewidth}p{0.71\linewidth}@{}}",
        r"\toprule",
        r"symbol & interaction / definition \\",
        r"\midrule",
        r"$S$ & physical inert scalar doublet, $S\sim(2,+1/2)$ \\",
        r"$\widetilde S$ & $i\sigma_2S^*$; formal matching leg $S_1=\widetilde S$, while $S_2=S$ \\",
        r"$F$ & neutral singlet or triplet Majorana fermion \\",
        r"$h$ & $LFS+\mathrm{h.c.}$ \\",
        r"$M_F$ & heavy-fermion Majorana mass \\",
        r"$T_\nu$ & $\operatorname{Tr}(h^\dagger h)$ \\",
        r"$m_S^2$ & $m_S^2 S^\dagger S$ \\",
        r"$\lambda_1$ & $\frac12\lambda_1(H^\dagger H)^2$ \\",
        r"$\lambda_2$ & $\frac12\lambda_2(S^\dagger S)^2$ \\",
        r"$\lambda_3$ & $\lambda_3(H^\dagger H)(S^\dagger S)$ \\",
        r"$\lambda_4$ & $\lambda_4(H^\dagger S)(S^\dagger H)$ \\",
        r"$\lambda_5$ & $\frac12\lambda_5[(H^\dagger S)^2+\mathrm{h.c.}]$ \\",
        r"\bottomrule",
        r"\end{longtable}",
    ]


def _write_gf_uv_shared(records: list[RunRecord], *, report_root: Path) -> Path:
    path = group_factor_report_path("UV", report_root=report_root)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = _group_factor_document_header(
        "Scotogenic/shared-scalar group factors: UV",
        (
            r"Active theory: $\mathrm{SM}+S+F$.  The formal T3 legs are "
            r"identified as $S_1=i\sigma_2S^*$ and $S_2=S$, so the physical "
            r"scalar is counted once in loops."
        ),
    )
    lines.extend(_shared_scalar_notation_key())
    lines.extend(_saved_rge_beta_sections(
        records,
        loader=load_uv_rge_payload,
        couplings=("gY", "g2", "g3", "yu", "yd", "ye", "h", "MF", "mSSq",
                   "lambdaH", "lambdaS", "lambda3", "lambda4", "lambda5"),
        title="One-loop beta functions in the physical one-scalar theory",
    ))
    lines.extend([
        r"\section*{Formal matching bridge}",
        r"Matchete keeps the validated two-leg T3 topology, but those legs are two descriptions of the same physical scalar in this branch.",
        r"\end{document}", "",
    ])
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def write_gf_uv(records: list[RunRecord], *, report_root: Path) -> Path:
    valid = _valid_records(records)
    if valid and all(record.shared_scalar for record in valid):
        return _write_gf_uv_shared(valid, report_root=report_root)
    path = group_factor_report_path("UV", report_root=report_root)
    path.parent.mkdir(parents=True, exist_ok=True)

    lines = _group_factor_document_header(
        "T3 group factors: UV",
        (
            r"Active theory: $\mathrm{SM}+S_1+S_2+F$.  "
            r"The same beta function is shown across runs in a single comparison "
            r"table, with exact analytic group factors in the run columns."
        ),
    )
    lines.extend(paper_notation_key_lines())
    lines.extend(_representation_table(valid, include_f=True))
    lines.extend(
        _saved_rge_beta_sections(
            valid,
            loader=load_uv_rge_payload,
            couplings=("gY", "g2", "g3", "yu", "yd", "ye", "y1", "y2"),
            title="Gauge and Yukawa beta functions",
        )
    )

    uv_data = {_run_key(record): _uv_group_factor_data(record) for record in valid}

    lines.extend(
        _fermion_mass_comparison_table(
            valid,
            {_run_key(record): uv_data[_run_key(record)]["MF"] for record in valid},
        )
    )

    for key in ("mS1Sq", "mS2Sq", "lambdaH1", "lambdaH2", "lambda12", "lambdaT3"):
        lines.extend(
            _comparison_table(
                _beta_name_tex(key),
                valid,
                {_run_key(record): uv_data[_run_key(record)][key] for record in valid},
            )
        )

    lines.extend(_generated_non_singlet_section(valid, uv_data))

    lines.extend(
        [
            r"\section*{First threshold}",
            r"The first EFT GroupFactors report below is selected from the "
            r"actual threshold plan stored in the run.  No assumption is made "
            r"here about whether $F$, $S_1$, $S_2$, or a degenerate set is "
            r"integrated out first.",
            r"\end{document}",
            "",
        ]
    )

    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def write_stage_group_factor_reports(
    records: list[RunRecord],
    *,
    report_root: Path,
) -> list[Path]:
    """Write UV plus every EFT-stage GroupFactors TeX report.

    Stage labels are taken directly from ``summary["EFTStages"]``.  Therefore
    the report set follows the threshold plan actually used in the run:
    F-first, S1-first, S2-first, simultaneous thresholds, or longer sequential
    chains all receive one PDF per recorded EFT stage.
    """
    valid = _valid_records(records)
    outputs: list[Path] = []

    uv = write_gf_uv(valid, report_root=report_root)
    outputs.append(uv)

    for stage_label in _stage_display_labels(valid):
        stage_report = write_gf_stage(
            valid,
            stage_label=stage_label,
            report_root=report_root,
        )
        if stage_report is None:
            continue
        outputs.append(stage_report)

    return outputs




def write_group_factor_reports(records: list[RunRecord], *, report_root: Path) -> tuple[list[Path], list[dict]]:
    """Write all stage TeX, augment F-first C12 factors, then compile once."""
    from Reports.C12GroupFactorPDF import refresh_stage_group_factor_pdfs

    outputs = write_stage_group_factor_reports(records, report_root=report_root)
    c12 = refresh_stage_group_factor_pdfs(records, outputs, compile_pdf=False)
    for path in outputs:
        compile_latex_document(path)
    for row in c12:
        if not Path(row["pdf"]).is_file():
            raise RuntimeError(f"PDF compilation did not produce {row['pdf']}")
    return outputs, c12


def write_and_compile_stage_group_factor_reports(records: list[RunRecord], *, report_root: Path) -> list[Path]:
    """Compatibility entry point returning just the generated TeX paths."""
    return write_group_factor_reports(records, report_root=report_root)[0]
