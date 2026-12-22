"""Pure LaTeX notation and expression formatting; no physics calculation."""
from __future__ import annotations
import re
from fractions import Fraction
from common.RunRecords import RunRecord

PAPER_SYMBOL_LATEX: dict[str, str] = {
    "gY": r"g_1",
    "g2": r"g_2",
    "g3": r"g_3",
    "yu": r"Y_u",
    "yd": r"Y_d",
    "ye": r"Y_e",
    "y1": r"y_1",
    "y2": r"y_2",
    "h": r"h",
    "MF": r"M_F",
    "mSSq": r"m_S^2",
    "mS1Sq": r"m_1^2",
    "mS2Sq": r"m_2^2",
    "lambdaH": r"\lambda_1",
    "lambdaS": r"\lambda_2",
    "lambda3": r"\lambda_3",
    "lambda4": r"\lambda_4",
    "lambda5": r"\lambda_5",
    "lambdaS1": r"\lambda_{S_1}^{(1)}",
    "lambdaS2": r"\lambda_{S_2}^{(1)}",
    "lambdaH1": r"\lambda_{HS_1}^{(1)}",
    "lambdaH2": r"\lambda_{HS_2}^{(1)}",
    "lambdaH1Adj": r"\lambda_{HS_1}^{(A)}",
    "lambdaH2Adj": r"\lambda_{HS_2}^{(A)}",
    "lambdaT3": r"\lambda_5",
    "lambda12": r"\lambda_{12}^{(1)}",
    "lambda12Adj": r"\lambda_{12}^{(A)}",
    "lambda12Cross": r"\lambda_{12}^{(\times)}",
    "lambdaS1Adj": r"\lambda_{S_1}^{(A)}",
    "lambdaS2Adj": r"\lambda_{S_2}^{(A)}",
    "lambdaHHdagS1barS1bar": r"\lambda_{7}",
    "lambdaHHdagS2S2": r"\lambda_{8}",
    "lambdaS1bar2S2bar2": r"\lambda_{9}",
    "lambdaS1barS2S2bar2": r"\lambda_{10}",
    "lambdaS1S1bar2S2bar": r"\lambda_{11}",
    "lambdaHHdagS1barS2barCross": r"\lambda_{12}",
}


RGBETA_SYMBOL_OVERRIDES: dict[str, str] = {
    "lambdaHHdagS1barS2barCross": (
        r"\lambda_{H H^\dagger S_1^\dagger S_2^\dagger}^{\rm Cross}"
    ),
}


RENDERED_PAPER_REPLACEMENTS: dict[str, str] = {
    r"\lambda_{H H^\dagger S_1^\dagger S_2^\dagger}^{\rm Cross}": r"\lambda_{12}",
    r"\lambda_{S_1 S_1^{\dagger 2}S_2^\dagger}": r"\lambda_{11}",
    r"\lambda_{S_1^\dagger S_2 S_2^{\dagger 2}}": r"\lambda_{10}",
    r"\lambda_{S_1^{\dagger 2}S_2^{\dagger 2}}": r"\lambda_9",
    r"\lambda_{H^\dagger H^\dagger S_2 S_2}": r"\lambda_8",
    r"\lambda_{H^\dagger H^\dagger S_1^\dagger S_1^\dagger}": r"\lambda_7",
    r"\lambda_{12}^{\rm Cross}": r"\lambda_{12}^{(\times)}",
    r"\lambda_{12}^{\rm Adj}": r"\lambda_{12}^{(A)}",
    r"\lambda_{H2}^{\rm Adj}": r"\lambda_{HS_2}^{(A)}",
    r"\lambda_{H1}^{\rm Adj}": r"\lambda_{HS_1}^{(A)}",
    r"\lambda_{S_2}^{\rm Adj}": r"\lambda_{S_2}^{(A)}",
    r"\lambda_{S_1}^{\rm Adj}": r"\lambda_{S_1}^{(A)}",
    r"\lambda_{T3}": r"\lambda_5",
    r"\lambda_{12}": r"\lambda_{12}^{(1)}",
    r"\lambda_{H2}": r"\lambda_{HS_2}^{(1)}",
    r"\lambda_{H1}": r"\lambda_{HS_1}^{(1)}",
    r"\lambda_{S_2}": r"\lambda_{S_2}^{(1)}",
    r"\lambda_{S_1}": r"\lambda_{S_1}^{(1)}",
    r"\lambda_H": r"\lambda_1",
    r"g_Y": r"g_1",
    r"m_{S_1}^2": r"m_1^2",
    r"m_{S_2}^2": r"m_2^2",
    r"M_{S_1}": r"m_1",
    r"M_{S_2}": r"m_2",
}


def latex_document_preamble(
    font_size: str,
    geometry: str,
    packages: str,
    *extra_lines: str,
) -> list[str]:
    """Build the shared LaTeX article preamble used by generated reports.

    Report-specific content starts after ``\\begin{document}``; callers keep
    control of page layout, landscape mode, titles, and table sizing.
    """
    return [
        rf"\documentclass[{font_size}]{{article}}",
        rf"\usepackage[{geometry}]{{geometry}}",
        rf"\usepackage{{{packages}}}",
        r"\usepackage[T1]{fontenc}",
        *extra_lines,
        r"\begin{document}",
    ]


def paper_symbol_latex(name: str) -> str:
    """Return the canonical human-facing symbol for one pipeline quantity."""
    return PAPER_SYMBOL_LATEX.get(str(name), str(name))


def rgbeta_symbol_latex(name: str) -> str:
    """Return the report symbol used while normalising raw RGBeta LaTeX."""
    key = str(name)
    return RGBETA_SYMBOL_OVERRIDES.get(key, paper_symbol_latex(key))


BETA_LATEX_OVERRIDES: dict[str, str] = {
    # Preserve exact historical GroupFactorReports spelling.
    "h": r"\beta_h",
    "mSSq": r"\beta_{m_S^{2}}",
    "mS1Sq": r"\beta_{m_1^{2}}",
    "mS2Sq": r"\beta_{m_2^{2}}",
}


def beta_symbol_latex(name: str) -> str:
    """Return the canonical human-facing beta-function label."""
    key = str(name)

    if key in BETA_LATEX_OVERRIDES:
        return BETA_LATEX_OVERRIDES[key]

    if key in PAPER_SYMBOL_LATEX:
        return rf"\beta_{{{PAPER_SYMBOL_LATEX[key]}}}"

    return rf"\beta_{{\mathrm{{{key}}}}}"


def paper_notation_key_lines(*, heading: str = "Notation key") -> list[str]:
    """Return the common symbol/index key used in human-facing reports."""
    return [
        rf"\section*{{{heading}}}",
        r"\begin{longtable}{@{}p{0.23\linewidth}p{0.69\linewidth}@{}}",
        r"\toprule",
        r"symbol & interaction / definition \\",
        r"\midrule",
        r"$g_1$ & $D_\mu\supset i g_1YB_\mu$ \\",
        r"$g_2$ & $D_\mu\supset i g_2T^AW_\mu^A$ \\",
        r"$g_3$ & $D_\mu\supset i g_3t^AG_\mu^A$ \\",
        r"$Y_u$ & $-\bar QY_u\widetilde Hu+\mathrm{h.c.}$ \\",
        r"$Y_d$ & $-\bar QY_dHd+\mathrm{h.c.}$ \\",
        r"$Y_e$ & $-\bar LY_eHe+\mathrm{h.c.}$ \\",
        r"$y_1$ & $LFS_1+\mathrm{h.c.}$ \\",
        r"$y_2$ & $LFS_2+\mathrm{h.c.}$ \\",
        r"$M_F$ & $-\bar FM_FF$ \\",
        r"$T$ & $\operatorname{Tr}(Y_e^\dagger Y_e+3Y_u^\dagger Y_u+3Y_d^\dagger Y_d)$ \\",
        r"$T_\nu^{(1)}$ & $\operatorname{Tr}(y_1^\dagger y_1)$ \\",
        r"$T_\nu^{(2)}$ & $\operatorname{Tr}(y_2^\dagger y_2)$ \\",
        r"$T_\nu$ & $T_\nu^{(1)}+T_\nu^{(2)}$ \\",
        r"$m_1^2$ & $m_1^2S_1^\dagger S_1$ \\",
        r"$m_2^2$ & $m_2^2S_2^\dagger S_2$ \\",
        r"$\lambda_1$ & $\frac12\lambda_1(H^\dagger H)^2$ \\",
        r"$\lambda_{S_1}^{(1)}$ & $\frac12\lambda_{S_1}^{(1)}(S_1^\dagger S_1)^2$ \\",
        r"$\lambda_{S_2}^{(1)}$ & $\frac12\lambda_{S_2}^{(1)}(S_2^\dagger S_2)^2$ \\",
        r"$\lambda_{HS_1}^{(1)}$ & $\lambda_{HS_1}^{(1)}(H^\dagger H)(S_1^\dagger S_1)$ \\",
        r"$\lambda_{HS_2}^{(1)}$ & $\lambda_{HS_2}^{(1)}(H^\dagger H)(S_2^\dagger S_2)$ \\",
        r"$\lambda_{HS_1}^{(A)}$ & $\lambda_{HS_1}^{(A)}(H^\dagger T^AH)(S_1^\dagger T^AS_1)$ \\",
        r"$\lambda_{HS_2}^{(A)}$ & $\lambda_{HS_2}^{(A)}(H^\dagger T^AH)(S_2^\dagger T^AS_2)$ \\",
        r"$\lambda_5$ & $\lambda_5HHS_1S_2^\dagger+\mathrm{h.c.}$ \\",
        r"$\lambda_{12}^{(1)}$ & $\lambda_{12}^{(1)}(S_1^\dagger S_1)(S_2^\dagger S_2)$ \\",
        r"$\lambda_{12}^{(A)}$ & $\lambda_{12}^{(A)}(S_1^\dagger T^AS_1)(S_2^\dagger T^AS_2)$ \\",
        r"$\lambda_{12}^{(\times)}$ & $\lambda_{12}^{(\times)}(S_1^\dagger S_2)(S_2^\dagger S_1)$ \\",
        r"$\lambda_{S_1}^{(A)}$ & $\lambda_{S_1}^{(A)}(S_1^\dagger T^A S_1)(S_1^\dagger T^A S_1)$ \\",
        r"$\lambda_{S_2}^{(A)}$ & $\lambda_{S_2}^{(A)}(S_2^\dagger T^A S_2)(S_2^\dagger T^A S_2)$ \\",
        r"$\alpha$ & $Y_{S_1}=\alpha/2,\ Y_F=(\alpha+1)/2,\ Y_{S_2}=(\alpha+2)/2$ \\",
        r"$C_2(d)$ & $(d^2-1)/4$ \\",
        r"$T(d)$ & $d(d^2-1)/12$ \\",
        r"$C_{LLS_1S_2}^{ij;AB}$ & $L_iL_jS_1^AS_2^B$ \\",
        r"$C_{ijab}$ & $L_iL_j\phi_a\phi_b$ \\",
        r"$C_5^{ij}$ & $(L_i^TCL_j)HH$ \\",
        r"$R_W$ & $16\pi^2\beta_{C_5}\supset R_W\lambda_5C_{LLS_1S_2}$ \\",
        r"\bottomrule",
        r"\end{longtable}",
    ]


def apply_paper_notation(latex: str) -> str:
    """Convert rendered implementation symbols to common report notation."""
    if not latex:
        return latex

    text = str(latex)

    for raw, pretty in RENDERED_PAPER_REPLACEMENTS.items():
        text = text.replace(raw, pretty)

    for raw in sorted(PAPER_SYMBOL_LATEX, key=len, reverse=True):
        pretty = PAPER_SYMBOL_LATEX[raw]
        text = text.replace(r"\text{" + raw + "}", "{" + pretty + "}")
        text = re.sub(
            rf"(?<![A-Za-z0-9]){re.escape(raw)}(?![A-Za-z0-9])",
            lambda _match, replacement=pretty: replacement,
            text,
        )

    return text


def normalise_physics_latex(latex: str) -> str:
    """Clean implementation/Matchete notation for human-facing reports.

    This is deliberately a presentation-only pass: it does not alter the
    underlying matching output.  It maps Matchete/internal symbol names to the
    notation used in the report and keeps physically meaningful conjugation
    explicit.
    """
    if not latex:
        return latex

    text = latex

    # Renormalisation scale. Mathematica/TeXForm can render the symbol mubar2
    # as the particularly ugly ``\\text{$\\mu $bar2}``.
    text = text.replace(r"\text{$\mu $bar2}", r"\bar{\mu}^{2}")
    text = text.replace(r"\text{mubar2}", r"\bar{\mu}^{2}")
    text = text.replace(r"\mathrm{mubar2}", r"\bar{\mu}^{2}")

    # Matchete coefficients generated for the scalar bilinears after the first
    # threshold.  Name them by the operator they multiply rather than exposing
    # the internal CNewScalar12/CNewScalar22 symbols.  Do this before replacing
    # the field names so we do not accidentally modify the coefficient name.
    text = text.replace(r"\text{CNewScalar12}", r"C_{S_1^\dagger S_1}")
    text = text.replace(r"\text{CNewScalar22}", r"C_{S_2^\dagger S_2}")
    text = re.sub(
        r"(?<![A-Za-z0-9])CNewScalar12(?![A-Za-z0-9])",
        lambda _match: r"C_{S_1^\dagger S_1}",
        text,
    )
    text = re.sub(
        r"(?<![A-Za-z0-9])CNewScalar22(?![A-Za-z0-9])",
        lambda _match: r"C_{S_2^\dagger S_2}",
        text,
    )

    # Generic heavy-field implementation names.
    text = text.replace(r"\text{NewScalar1}", r"S_1")
    text = text.replace(r"\text{NewScalar2}", r"S_2")
    text = re.sub(
        r"(?<![A-Za-z0-9])NewScalar1(?![A-Za-z0-9])",
        r"S_1",
        text,
    )
    text = re.sub(
        r"(?<![A-Za-z0-9])NewScalar2(?![A-Za-z0-9])",
        r"S_2",
        text,
    )

    # T3 Clebsch--Gordan / invariant tensors.  Bar[...] is not discarded: it
    # denotes the complex-conjugate invariant tensor.  Render it as a star.
    cg_map = {
        "T3Y1CG": r"\mathcal{C}_{LS_1F}",
        "T3Y2CG": r"\mathcal{C}_{LS_2F}",
        "T3MixCG": r"\mathcal{I}_{LLS_1S_2}",
    }
    for raw_name, pretty in cg_map.items():
        text = text.replace(
            r"\text{Bar}(\text{" + raw_name + "})",
            "{" + pretty + r"}^{*}",
        )
        text = text.replace(r"\text{" + raw_name + "}", pretty)

    # The SU(2) epsilon tensor is real in the convention used here, so the
    # conjugated Matchete form does not need a visible bar.
    text = text.replace(
        r"\text{Bar}(\text{eps}(\text{SU2L}))",
        r"\epsilon",
    )
    text = text.replace(r"\text{eps}(\text{SU2L})", r"\epsilon")

    # Some tensors have already been partially prettified by the Wolfram
    # exporter.  Remove remaining \text{} wrappers from their labels.
    invariant_label_map = {
        "y1": "y_1",
        "y2": "y_2",
        "T3": "T3",
        "H1": "H1",
        "H2": "H2",
        "S1": "S_1",
        "S2": "S_2",
    }
    for raw_label, pretty_label in invariant_label_map.items():
        text = text.replace(
            r"\mathcal{I}_{\text{" + raw_label + "},",
            r"\mathcal{I}_{" + pretty_label + ",",
        )
        text = text.replace(
            r"\mathcal{I}_{\text{" + raw_label + "}}",
            r"\mathcal{I}_{" + pretty_label + "}",
        )

    # Scalar masses.
    text = text.replace(r"M_{\text{S1}}", r"m_1")
    text = text.replace(r"M_{\text{S2}}", r"m_2")

    # Scalar couplings.  The trailing integer labels independent invariant
    # contractions, so display it as (n), not as an algebraic power.
    def _lambda_text_repl(match: re.Match[str]) -> str:
        label = match.group(1)
        invariant = match.group(2)
        label_map = {"S1": "S_1", "S2": "S_2"}
        pretty = label_map.get(label, label)
        result = rf"\lambda_{{{pretty}}}"
        if invariant is not None:
            result += rf"^{{({invariant})}}"
        return result

    text = re.sub(
        r"\\lambda\s*_\{\\text\{([^}]+)\}\}(?:\{\}\^(\d+))?",
        _lambda_text_repl,
        text,
    )

    def _lambda_plain_repl(match: re.Match[str]) -> str:
        label = match.group(1)
        invariant = match.group(2)
        result = rf"\lambda_{{{label}}}"
        if invariant is not None:
            result += rf"^{{({invariant})}}"
        return result

    text = re.sub(
        r"\\lambda\s*_\{(12)\}(?:\{\}\^(\d+))?",
        _lambda_plain_repl,
        text,
    )

    return apply_paper_notation(text)


def summary_fraction(summary: dict, key: str) -> Fraction | None:
    """Read an exact number such as -1/2 from the Wolfram summary."""

    raw_value = summary.get(key)

    if raw_value in (None, ""):
        return None

    try:
        return Fraction(str(raw_value))
    except (ValueError, ZeroDivisionError):
        return None


def latex_fraction(value: Fraction | None) -> str:
    """Convert an exact Fraction to LaTeX."""

    if value is None:
        return r"\text{N/A}"

    if value.denominator == 1:
        return str(value.numerator)

    sign = "-" if value < 0 else ""
    magnitude = abs(value)

    return (
        rf"{sign}\frac{{{magnitude.numerator}}}"
        rf"{{{magnitude.denominator}}}"
    )


def record_quantum_numbers(
    record: RunRecord,
) -> tuple[int, Fraction | None, int, Fraction | None, int, Fraction | None]:
    """Return dimensions and actual hypercharges reported by Wolfram."""

    summary = record.summary

    return (
        int(summary.get("Scalar1SU2", record.d_s1)),
        summary_fraction(summary, "Scalar1Hypercharge"),
        int(summary.get("Scalar2SU2", record.d_s2)),
        summary_fraction(summary, "Scalar2Hypercharge"),
        int(summary.get("FermionSU2", record.d_f)),
        summary_fraction(summary, "FermionHypercharge"),
    )


def latex_model_heading(record: RunRecord) -> str:
    """Create the representation heading used in generated reports."""

    d_s1, y_s1, d_s2, y_s2, d_f, y_f = record_quantum_numbers(record)

    if record.shared_scalar:
        return (
            rf"{record.name}:\quad "
            rf"S=({d_s2},{latex_fraction(y_s2)}),\quad "
            rf"\widetilde S=({d_s1},{latex_fraction(y_s1)}),\quad "
            rf"F=({d_f},{latex_fraction(y_f)})"
        )

    return (
        rf"{record.name},\ \alpha={record.alpha}:\quad "
        rf"S_1=({d_s1},{latex_fraction(y_s1)}),\quad "
        rf"S_2=({d_s2},{latex_fraction(y_s2)}),\quad "
        rf"F=({d_f},{latex_fraction(y_f)})"
    )


def split_latex_equation(latex: str, target_length: int = 92) -> list[str]:
    """Split a LaTeX sum at top-level + and - operators."""

    if not latex:
        return [r"\text{Not available}"]

    terms = split_latex_terms(latex)

    if not terms:
        return [latex.strip()]

    lines: list[str] = []
    current_line = ""

    for term in terms:
        candidate = f"{current_line} {term}".strip()

        if current_line and len(candidate) > target_length:
            lines.append(current_line)
            current_line = term
        else:
            current_line = candidate

    if current_line:
        lines.append(current_line)

    return lines


def latex_aligned_block(latex: str) -> list[str]:
    """Create page-breakable LaTeX displays for a long expression."""

    output: list[str] = []

    for equation_line in split_latex_equation(latex):
        output.extend(
            [
                (
                    r"\noindent\adjustbox{max width=\linewidth}"
                    r"{$\displaystyle "
                    + equation_line
                    + r"$}\par"
                ),
                r"\smallskip",
            ]
        )

    return output


def split_latex_terms(latex: str) -> list[str]:
    """Split a LaTeX expression into signed top-level additive terms."""

    if not latex or not latex.strip():
        return []

    text = latex.strip()

    terms: list[str] = []
    current: list[str] = []

    brace_depth = 0
    paren_depth = 0
    bracket_depth = 0
    escaped = False

    for index, char in enumerate(text):
        if escaped:
            current.append(char)
            escaped = False
            continue

        if char == "\\":
            current.append(char)
            escaped = True
            continue

        if char == "{":
            brace_depth += 1
        elif char == "}":
            brace_depth = max(0, brace_depth - 1)
        elif char == "(":
            paren_depth += 1
        elif char == ")":
            paren_depth = max(0, paren_depth - 1)
        elif char == "[":
            bracket_depth += 1
        elif char == "]":
            bracket_depth = max(0, bracket_depth - 1)

        top_level = (
            brace_depth == 0
            and paren_depth == 0
            and bracket_depth == 0
        )

        previous = text[index - 1] if index else ""

        if (
            char in "+-"
            and top_level
            and current
            and previous not in "^_eE"
        ):
            term = "".join(current).strip()

            if term:
                terms.append(term)

            current = [char]
        else:
            current.append(char)

    term = "".join(current).strip()

    if term:
        terms.append(term)

    return terms


FIELD_PATTERNS: tuple[tuple[str, tuple[str, ...]], ...] = (
    (
        r"S_1",
        (
            r"\\text\{NewScalar1\}",
            r"S_\{1(?:,[^}]*)?\}",
            r"S_1(?![A-Za-z0-9])",
        ),
    ),
    (
        r"S_2",
        (
            r"\\text\{NewScalar2\}",
            r"S_\{2(?:,[^}]*)?\}",
            r"S_2(?![A-Za-z0-9])",
        ),
    ),
    (
        r"F",
        (
            r"N(?:_|\^)",
            r"(?<![A-Za-z\\])F(?:_|\^)",
        ),
    ),
    (r"H", (r"(?<![A-Za-z\\])H(?:_|\^)",)),
    (
        r"\ell",
        (
            r"\\ell",
            r"\\mathcal\{l\}",
            r"\\mathscr\{l\}",
            r"(?<![A-Za-z\\])L(?:_|\^)",
        ),
    ),
    (r"e", (r"(?<![A-Za-z\\])e(?:_|\^)",)),
    (r"q", (r"(?<![A-Za-z\\])q(?:_|\^)",)),
    (r"u", (r"(?<![A-Za-z\\])u(?:_|\^)",)),
    (r"d", (r"(?<![A-Za-z\\])d(?:_|\^)",)),
    (r"B_{\mu\nu}", (r"B(?:_|\^)",)),
    (r"W_{\mu\nu}", (r"W(?:_|\^)",)),
    (r"G_{\mu\nu}", (r"G(?:X)?(?:_|\^)",)),
)


def latex_field_signature(term: str) -> tuple[str, ...]:
    """Return the physical fields occurring in one LaTeX term."""

    searchable_term = term

    # Remove Lorentz-index/scale commands before looking for fields.
    ignored_commands = (
        r"\mubar",
        r"\overline\mu",
        r"\bar\mu",
        r"\mu",
        r"\nu",
        r"\rho",
        r"\sigma",
        r"\alpha",
        r"\beta",
        r"\gamma",
        r"\delta",
        r"\epsilon",
        r"\varepsilon",
        r"\hbar",
    )

    for command in ignored_commands:
        searchable_term = re.sub(
            re.escape(command),
            " ",
            searchable_term,
        )

    fields: list[str] = []

    for label, patterns in FIELD_PATTERNS:
        if any(
            re.search(pattern, searchable_term)
            for pattern in patterns
        ):
            fields.append(label)

    # Keep covariant derivatives as a useful distinction for kinetic terms.
    if re.search(
        r"(?:\\mathrm\{D\}|\\mathcal\{D\}|D)(?:_|\^)",
        term,
    ):
        fields.append(r"D")

    return tuple(fields) or (r"\text{constant}",)


def grouped_lagrangian_terms(
    latex: str,
) -> dict[tuple[str, ...], list[str]]:
    """Group additive Lagrangian terms by field content."""

    latex = normalise_physics_latex(latex)
    grouped: dict[tuple[str, ...], list[str]] = {}

    for term in split_latex_terms(latex):
        signature = latex_field_signature(term)

        grouped.setdefault(signature, []).append(term)

    return grouped


def field_signature_label(signature: tuple[str, ...]) -> str:
    """Render a field combination as a LaTeX table heading."""

    return "$" + r"\,".join(signature) + "$"


FIELD_SIGNATURE_ORDER = {
    r"H": 0,
    r"S_1": 1,
    r"S_2": 2,
    r"F": 3,
    r"\ell": 4,
    r"e": 5,
    r"q": 6,
    r"u": 7,
    r"d": 8,
    r"B_{\mu\nu}": 9,
    r"W_{\mu\nu}": 10,
    r"G_{\mu\nu}": 11,
    r"D": 12,
    r"\text{constant}": 99,
}


def field_signature_sort_key(signature: tuple[str, ...]) -> tuple:
    """Sort columns by physical field content; the synthetic constant bucket is last."""
    if signature == (r"\text{constant}",):
        return (99, 99, ())
    physical_fields = tuple(field for field in signature if field != r"D")
    ranks = tuple(FIELD_SIGNATURE_ORDER.get(field, 50) for field in physical_fields)
    return (len(physical_fields), ranks, int(r"D" in signature), signature)


def _term_chunks(terms: list[str], max_terms: int = 3) -> list[list[str]]:
    """Split long cells into continuation rows so longtable can page-break."""
    return [terms[i:i + max_terms] for i in range(0, len(terms), max_terms)]


def matrix_cell(terms: list[str], empty_value: str = "") -> str:
    """Render all terms belonging to one field combination."""

    if not terms:
        return empty_value

    joined = r" \\ ".join(terms)

    return (
        r"\scriptsize\adjustbox{max width=\linewidth}"
        r"{$\begin{gathered} "
        + joined
        + r"\end{gathered}$}"
    )


def latex_escape_text(value: object) -> str:
    """Escape ordinary text before placing it in a LaTeX document."""

    replacements = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
    }

    return "".join(
        replacements.get(character, character)
        for character in str(value)
    )


def latex_status(value: object) -> str:
    """Render one pipeline status as compact LaTeX text."""

    if value is True or value == "Success":
        return r"\textbf{Success}"

    if value is False:
        return r"\textbf{Failed}"

    return latex_escape_text(value if value not in (None, "") else "Unknown")


def append_report_expression(
    lines: list[str],
    title: str,
    latex: str,
    available: bool,
) -> None:
    """Append one readable expression or an explicit unavailable notice."""

    lines.append(rf"\subsubsection*{{{title}}}")

    if available and latex.strip():
        lines.extend(latex_aligned_block(normalise_physics_latex(latex)))
    else:
        lines.append(r"\textit{Not available for this model.}")

