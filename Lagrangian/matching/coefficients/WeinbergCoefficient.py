"""Flavor lifting and hierarchical final Weinberg coefficient interpretation.

The original two-vertex restricted matching remains unchanged. Additional
Yukawa channels are supported by ``build_general_majorana_c5_flavor_matrix``;
each channel requires a genuinely matched one-generation loop kernel.
This file does not derive scalar mixing, SU(2) factors or loop integrals.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import sympy as sp

def _matching_square_bracket(text: str, open_index: int) -> int:
    if text[open_index] != "[":
        raise ValueError("Expected '[' at open_index.")

    depth = 0
    for index in range(open_index, len(text)):
        char = text[index]
        if char == "[":
            depth += 1
        elif char == "]":
            depth -= 1
            if depth == 0:
                return index

    raise ValueError("Unbalanced Mathematica square brackets.")


def _first_top_level_argument(arguments: str) -> str:
    depth = 0

    for pos, char in enumerate(arguments):
        if char in "[{(":
            depth += 1
        elif char in "]})":
            depth -= 1
        elif char == "," and depth == 0:
            return arguments[:pos].strip()

    return arguments.strip()


def _replace_matchete_barred_couplings(text: str) -> str:
    marker = "Bar[Coupling["
    result = text

    while marker in result:
        start = result.index(marker)
        bar_open = start + len("Bar")
        bar_close = _matching_square_bracket(result, bar_open)
        inner = result[bar_open + 1 : bar_close]

        if not inner.startswith("Coupling["):
            raise ValueError(
                f"Unexpected Bar contents while parsing Matchete C5: {inner}"
            )

        coupling_open = inner.index("[")
        coupling_close = _matching_square_bracket(inner, coupling_open)
        arguments = inner[coupling_open + 1 : coupling_close]
        name = _first_top_level_argument(arguments)

        result = (
            result[:start]
            + f"conjugate({name})"
            + result[bar_close + 1 :]
        )

    return result


def _replace_matchete_couplings(text: str) -> str:
    marker = "Coupling["
    result = text

    while marker in result:
        start = result.index(marker)
        open_index = start + len("Coupling")
        close_index = _matching_square_bracket(result, open_index)
        arguments = result[open_index + 1 : close_index]
        name = _first_top_level_argument(arguments)
        result = result[:start] + name + result[close_index + 1 :]

    return result


def parse_matchete_c5(text: str) -> sp.Expr:
    """Convert one Matchete C5 expression into the project's SymPy form."""

    stripped = text.strip()
    if not stripped:
        raise ValueError("The matched C5 coefficient file is empty.")

    cleaned = _replace_matchete_barred_couplings(stripped)
    cleaned = _replace_matchete_couplings(cleaned)
    cleaned = cleaned.replace("Conjugate[", "conjugate(")
    cleaned = cleaned.replace("Log[", "log(")
    cleaned = cleaned.replace("Sqrt[", "sqrt(")
    cleaned = cleaned.replace("]", ")")
    cleaned = cleaned.replace("^", "**")

    return sp.simplify(
        sp.sympify(
            cleaned,
            locals={
                "log": sp.log,
                "sqrt": sp.sqrt,
                "conjugate": sp.conjugate,
            },
        )
    )


def extract_one_generation_loop_kernel(
    kappa_1g: sp.Expr,
    *,
    y1_name: str = "y1",
    y2_name: str = "y2",
) -> sp.Expr:
    """Remove the one-generation Yukawa product from the matched C5."""
    y1 = sp.Symbol(y1_name)
    y2 = sp.Symbol(y2_name)
    yukawa_product = sp.conjugate(y1) * sp.conjugate(y2)
    kernel = sp.cancel(kappa_1g / yukawa_product)
    if sp.simplify(kernel * yukawa_product - kappa_1g) != 0:
        raise ValueError(
            "Could not factor the matched C5 into "
            "F_loop * conjugate(y1) * conjugate(y2)."
        )
    return sp.factor(kernel)


def symbolic_t3_yukawas(
    n_lepton: int = 3,
    n_heavy: int = 3,
) -> tuple[sp.Matrix, sp.Matrix]:
    """Return symbolic y1_pr and y2_pr matrices."""
    y1 = sp.Matrix(n_lepton, n_heavy,
                   lambda p, r: sp.Symbol(f"y1_{p + 1}{r + 1}"))
    y2 = sp.Matrix(n_lepton, n_heavy,
                   lambda p, r: sp.Symbol(f"y2_{p + 1}{r + 1}"))
    return y1, y2


def build_majorana_c5_flavor_matrix(
    kernel: sp.Expr,
    y1: sp.MatrixBase,
    y2: sp.MatrixBase,
    *,
    fermion_mass_symbol: sp.Symbol | None = None,
    heavy_masses: list[sp.Expr] | tuple[sp.Expr, ...] | None = None,
) -> sp.Matrix:
    """Build the original symmetric lepton-flavor Majorana C5 matrix."""
    if y1.shape != y2.shape:
        raise ValueError("y1 and y2 must have the same shape.")
    n_lepton, n_heavy = y1.shape
    if heavy_masses is not None and len(heavy_masses) != n_heavy:
        raise ValueError("heavy_masses must contain one mass per heavy generation.")
    if heavy_masses is not None and fermion_mass_symbol is None:
        fermion_mass_symbol = sp.Symbol("MF")

    def entry(p: int, q: int) -> sp.Expr:
        value = sp.S.Zero
        for r in range(n_heavy):
            kernel_r = kernel
            if heavy_masses is not None:
                kernel_r = kernel_r.subs(fermion_mass_symbol, heavy_masses[r])
            value += kernel_r * (
                sp.conjugate(y1[p, r]) * sp.conjugate(y2[q, r])
                + sp.conjugate(y2[p, r]) * sp.conjugate(y1[q, r])
            )
        return value

    c5 = sp.MutableDenseMatrix.zeros(n_lepton, n_lepton)
    for p in range(n_lepton):
        for q in range(p, n_lepton):
            value = entry(p, q)
            c5[p, q] = value
            c5[q, p] = value
    return sp.Matrix(c5)


def build_general_majorana_c5_flavor_matrix(
    yukawas: Mapping[str, sp.MatrixBase],
    channel_kernels: Mapping[tuple[str, str], sp.Expr],
    *,
    fermion_mass_symbol: sp.Symbol | None = None,
    heavy_masses: list[sp.Expr] | tuple[sp.Expr, ...] | None = None,
) -> sp.Matrix:
    """Sum *supplied, matched* one-loop channels into a symmetric C5.

    Keys like ("y1", "y2Conj") identify external Yukawa vertices, NOT a
    prescription for which channels are physically allowed. Only pass a
    channel after deriving its full loop kernel including its SU(2) factor,
    masses, scalar interactions and relative normalization.

    Each kernel multiplies conjugate(Y_a[p,r])*conjugate(Y_b[q,r]) plus the
    external-lepton interchange, exactly as in the restricted implementation.
    The formula assumes Yukawa matrices are in the diagonal heavy-fermion mass
    basis. Off-diagonal fermion masses require a separate basis rotation.
    """
    if not channel_kernels:
        raise ValueError("channel_kernels is empty: no matched C5 calculation")
    if fermion_mass_symbol is None:
        fermion_mass_symbol = sp.Symbol("MF")
    shapes = {tuple(matrix.shape) for matrix in yukawas.values()}
    if len(shapes) != 1:
        raise ValueError("All Yukawa matrices must have matching dimensions")
    if not shapes:
        raise ValueError("No Yukawa matrices supplied")
    n_lepton, n_heavy = next(iter(shapes))
    if heavy_masses is not None and len(heavy_masses) != n_heavy:
        raise ValueError("Heavy mass list length does not match Yukawa columns")
    result = sp.zeros(n_lepton)
    for channel, kernel in channel_kernels.items():
        if not isinstance(channel, tuple) or len(channel) != 2:
            raise ValueError(f"Invalid matching channel {channel!r}")
        first, second = channel
        if first not in yukawas or second not in yukawas:
            raise ValueError(f"Missing Yukawa matrix for channel {channel!r}")
        y_first, y_second = yukawas[first], yukawas[second]
        for r in range(n_heavy):
            coefficient = sp.sympify(kernel)
            if heavy_masses is not None:
                coefficient = coefficient.subs(fermion_mass_symbol, heavy_masses[r])
            for p in range(n_lepton):
                for q in range(p, n_lepton):
                    term = coefficient * (
                        sp.conjugate(y_first[p, r]) * sp.conjugate(y_second[q, r])
                        + sp.conjugate(y_second[p, r]) * sp.conjugate(y_first[q, r])
                    )
                    result[p, q] += term
                    if q != p:
                        result[q, p] += term
    return sp.Matrix(result)


def build_flavor_c5_from_matchete(
    c5_path: Path,
    *,
    n_lepton: int = 3,
    n_heavy: int = 3,
    split_heavy_masses: bool = True,
) -> dict:
    """Read a restricted one-generation Matchete C5 and lift it to flavor."""
    c5_path = Path(c5_path)
    kappa_1g = parse_matchete_c5(c5_path.read_text(encoding="utf-8"))
    kernel = extract_one_generation_loop_kernel(kappa_1g)
    y1, y2 = symbolic_t3_yukawas(n_lepton=n_lepton, n_heavy=n_heavy)
    heavy_masses = ([sp.Symbol(f"MF{r + 1}") for r in range(n_heavy)]
                    if split_heavy_masses else None)
    c5 = build_majorana_c5_flavor_matrix(kernel, y1, y2,
                                         heavy_masses=heavy_masses)
    return {"kappa_1g": kappa_1g, "kernel": kernel, "y1": y1,
            "y2": y2, "heavy_masses": heavy_masses, "K": c5}


def write_flavor_matching_outputs(
    output_dir: Path,
    result: dict,
    *,
    debug_outputs: bool = False,
) -> dict:
    """Write the existing full-flavor debug artifacts."""
    output_dir = Path(output_dir)
    debug_dir = output_dir / "debug"
    matrix_path = debug_dir / "c5_flavor_matrix.txt"
    kernel_path = debug_dir / "c5_loop_kernel.txt"
    if debug_outputs:
        debug_dir.mkdir(parents=True, exist_ok=True)
        matrix_path.write_text(sp.sstr(result["K"]) + "\n", encoding="utf-8")
        kernel_path.write_text(sp.sstr(result["kernel"]) + "\n", encoding="utf-8")
    return {
        "C5FlavorMatrixFile": matrix_path.relative_to(output_dir).as_posix()
        if debug_outputs else "",
        "C5LoopKernelFile": kernel_path.relative_to(output_dir).as_posix()
        if debug_outputs else "",
        "HeavyFlavorGenerations": result["y1"].cols,
        "LeptonFlavorGenerations": result["y1"].rows,
    }


def _load_payload(path: Path) -> dict:
    path = Path(path)
    payload = json.loads(path.read_text(encoding="utf-8"))

    if payload.get("status") != "Success":
        raise ValueError(
            "final_weinberg_coefficient.json is not successful."
        )

    combined = payload.get("combined", {})
    if not combined.get("ready_for_physical_majorana_numerics", False):
        raise ValueError(
            "Final Weinberg coefficient is not marked ready for physical "
            "Majorana numerics."
        )

    return payload


def _parse_direct_c12_prefactor(raw_expression: str) -> sp.Expr:
    """Extract A from a direct-running expression A*C12[p,q]."""

    marker = "C12[p,q]"

    if marker not in raw_expression:
        raise ValueError(
            "Direct running expression does not contain C12[p,q]."
        )

    text = raw_expression.replace(marker, "1")
    text = text.replace("^", "**")

    prefactor = sp.sympify(
        text,
        locals={
            "log": sp.log,
            "sqrt": sp.sqrt,
        },
    )

    return sp.simplify(prefactor)


def load_hierarchical_majorana_c5(
    final_weinberg_path: Path,
    *,
    n_lepton: int = 3,
    n_heavy: int = 3,
    split_heavy_masses: bool = True,
) -> dict:
    """Build the symbolic physical Majorana C5 from the final matching JSON."""

    final_weinberg_path = Path(final_weinberg_path)
    payload = _load_payload(final_weinberg_path)

    hard = payload.get("renormalized_hard_threshold", {})
    hard_expression = hard.get("expression")

    if hard.get("status") != "Success" or not hard_expression:
        raise ValueError(
            "Renormalized hard threshold is unavailable."
        )

    hard_1g = parse_matchete_c5(hard_expression)
    hard_kernel = extract_one_generation_loop_kernel(hard_1g)

    direct = payload.get("direct_running_contribution", {})
    raw_direct = direct.get("raw_expression", "")

    if not direct.get("manifestly_symmetric_under_pq", False):
        raise ValueError(
            "Direct running contribution is not validated as p<->q symmetric."
        )

    direct_prefactor = _parse_direct_c12_prefactor(raw_direct)
    MF = sp.Symbol("MF")
    hbar = sp.Symbol("hbar")

    # C12[p,q] carries 1/(2 MF) times the symmetric Yukawa structure.
    running_kernel = sp.simplify(hbar * direct_prefactor / MF)

    y1, y2 = symbolic_t3_yukawas(
        n_lepton=n_lepton,
        n_heavy=n_heavy,
    )

    if split_heavy_masses:
        heavy_masses = [
            sp.Symbol(f"MF{r + 1}")
            for r in range(n_heavy)
        ]
    else:
        heavy_masses = None

    c5_hard = build_majorana_c5_flavor_matrix(
        hard_kernel,
        y1,
        y2,
        fermion_mass_symbol=MF,
        heavy_masses=heavy_masses,
    )

    c5_running = build_majorana_c5_flavor_matrix(
        running_kernel,
        y1,
        y2,
        fermion_mass_symbol=MF,
        heavy_masses=heavy_masses,
    )

    c5 = sp.Matrix(
        n_lepton,
        n_lepton,
        lambda p, q: sp.simplify(c5_hard[p, q] + c5_running[p, q]),
    )

    symmetry_difference = c5 - c5.T
    if any(sp.simplify(entry) != 0 for entry in symmetry_difference):
        raise RuntimeError(
            "Final Weinberg adapter produced a non-symmetric C5 matrix."
        )

    return {
        "source_kind": "final_weinberg_json",
        "payload": payload,
        "hard_kernel": hard_kernel,
        "running_kernel": running_kernel,
        "y1": y1,
        "y2": y2,
        "heavy_masses": heavy_masses,
        "K_hard": c5_hard,
        "K_running": c5_running,
        "K": c5,
    }


def is_hierarchical_final_c5(path: Path) -> bool:
    """Return whether path is the authoritative hierarchical final-C5 JSON."""

    path = Path(path)

    if path.suffix.lower() != ".json":
        return False

    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return False

    return (
        payload.get("scheme") == "fixed_order_one_loop_MSbar_hierarchical"
        and "physical_majorana_hard_threshold" in payload
        and "direct_running_contribution" in payload
    )


# Textual C5 algebra and basis/renormalisation checks.
def _normalise_expression(value: Any) -> str | None:
    """Return a compact symbolic expression when a JSON value contains one."""
    if isinstance(value, str):
        value = value.strip()
        return value or None

    if isinstance(value, (int, float)):
        return str(value)

    if isinstance(value, dict):
        for key in (
            "expression",
            "coefficient",
            "value",
            "running_correction",
            "delta",
            "beta",
            "transported",
        ):
            if key in value:
                result = _normalise_expression(value[key])
                if result is not None:
                    return result

    return None

def _strip_outer_quotes(text: str) -> str:
    if len(text) >= 2 and text[0] == text[-1] and text[0] in {"'", '"'}:
        return text[1:-1].strip()
    return text

def _looks_flavor_indexed(expr: str) -> bool:
    """Conservative indicator that an expression explicitly retains p,q."""
    patterns = (
        r"\bp\b",
        r"\bq\b",
        r"\[[^\]]*p[^\]]*,[^\]]*q[^\]]*\]",
        r"\([^\)]*p[^\)]*,[^\)]*q[^\)]*\)",
    )
    return any(re.search(pattern, expr) for pattern in patterns)

def _contains_uv_pole(expr: str) -> bool:
    """Detect a 1/epsilon divergence in supported textual forms."""
    compact = expr.replace(" ", "")
    lower = compact.lower()

    if "\\[epsilon]" in lower:
        return True

    patterns = (
        r"1/[εϵ]",
        r"1/epsilon\b",
        r"[εϵ]\*\*-1",
        r"epsilon\*\*-1",
        r"Power\[[εϵ],-1\]",
        r"Power\[epsilon,-1\]",
    )
    return any(
        re.search(pattern, compact, flags=re.IGNORECASE)
        for pattern in patterns
    )

def _drop_wolfram_epsilon_terms(expr: str) -> tuple[str, int]:
    pattern = re.compile(
        r"\s*\+\s*"
        r"\((?P<num>[^()]*)\)"
        r"/\("
        r"\\\[Epsilon\]\*"
        r"(?P<den>[^()]*)"
        r"\)"
    )
    renormalized, count = pattern.subn("", expr)
    return renormalized, count

def _set_matchete_matching_scale_to_mf(expr: str) -> tuple[str, int]:
    patterns = (
        re.compile(
            r"Log\["
            r"\\\[Mu\]bar2/"
            r"Coupling\[MF,\s*\{\},\s*0\]\^2"
            r"\]"
        ),
        re.compile(r"Log\[\\\[Mu\]bar2/MF\^2\]"),
    )

    out = expr
    replacements = 0
    for pattern in patterns:
        out, count = pattern.subn("0", out)
        replacements += count
    return out, replacements

def _build_msbar_hard_at_mf(
    threshold_expr: str,
    *,
    validation_ok: bool,
) -> dict[str, Any]:
    if not validation_ok:
        return {
            "status": "Blocked",
            "scheme": "MSbar",
            "matching_scale": "MF",
            "expression": None,
            "pole_terms_removed": 0,
            "matching_logs_set_to_zero": 0,
            "reason": (
                "UV-pole subtraction requires a validated pole/RGE "
                "consistency relation"
            ),
        }

    without_pole, pole_count = _drop_wolfram_epsilon_terms(threshold_expr)
    at_mf, log_count = _set_matchete_matching_scale_to_mf(without_pole)
    still_has_pole = _contains_uv_pole(at_mf)

    status = "Success" if pole_count > 0 and not still_has_pole else "Failed"
    reason = None
    if pole_count == 0:
        reason = (
            "Validated subtraction requested, but no recognized Matchete "
            "1/epsilon additive term was removed"
        )
    elif still_has_pole:
        reason = "Renormalized hard expression still contains a UV pole"

    return {
        "status": status,
        "scheme": "MSbar",
        "matching_scale": "MF",
        "expression": at_mf if status == "Success" else None,
        "pole_terms_removed": pole_count,
        "matching_logs_set_to_zero": log_count,
        "contains_uv_pole_after_subtraction": still_has_pole,
        "reason": reason,
    }

def _swap_matchete_external_flavor_indices(
    expr: str,
    p_index: str,
    q_index: str,
) -> str:
    p_token = f"Index[{p_index}, Flavor]"
    q_token = f"Index[{q_index}, Flavor]"
    marker = "__T3_EXTERNAL_FLAVOR_SWAP__"

    if p_token not in expr or q_token not in expr:
        return expr

    return (
        expr.replace(p_token, marker)
        .replace(q_token, p_token)
        .replace(marker, q_token)
    )

def _build_physical_majorana_hard(
    renormalized_hard_expr: str | None,
    threshold_info: dict[str, Any],
) -> dict[str, Any]:
    if not isinstance(renormalized_hard_expr, str):
        return {
            "status": "Blocked",
            "expression": None,
            "reason": "Renormalized hard threshold is unavailable",
        }

    external = list(threshold_info.get("external_flavor_indices", []))
    if len(external) < 2:
        return {
            "status": "Blocked",
            "expression": None,
            "reason": "Two explicit external Flavor indices were not found",
        }

    p_index, q_index = external[:2]
    swapped = _swap_matchete_external_flavor_indices(
        renormalized_hard_expr,
        p_index,
        q_index,
    )

    if swapped == renormalized_hard_expr:
        return {
            "status": "Blocked",
            "expression": None,
            "reason": "Could not construct a distinct p<->q swapped hard term",
        }

    symmetric = f"(({renormalized_hard_expr}) + ({swapped}))"

    return {
        "status": "Success",
        "symmetrization": "C[p,q] + C[q,p]",
        "expression": symmetric,
        "ordered_expression": renormalized_hard_expr,
        "swapped_expression": swapped,
        "external_flavor_indices": [p_index, q_index],
        "one_generation_ordered_to_physical_factor": 2,
        "reason": None,
    }

def _swap_generic_pq(expr: str) -> str:
    marker = "__T3_GENERIC_PQ_SWAP__"
    out = expr
    replacements = (
        ("[p,", f"[{marker},"),
        ("[q,", "[p,"),
        (f"[{marker},", "[q,"),
        (",p]", f",{marker}]"),
        (",q]", ",p]"),
        (f",{marker}]", ",q]"),
    )
    for old, new in replacements:
        out = out.replace(old, new)
    return out

def _direct_running_is_manifestly_symmetric(expr: str) -> bool:
    compact = re.sub(r"\s+", "", expr)
    swapped = re.sub(r"\s+", "", _swap_generic_pq(expr))

    if compact == swapped:
        return True

    required = (
        "conjugate(y1[p,r])conjugate(y2[q,r])",
        "conjugate(y2[p,r])conjugate(y1[q,r])",
    )
    return all(piece in compact for piece in required)

def _contains_explicit_hbar(expr: str) -> bool:
    compact = expr.replace(" ", "")
    return bool(
        re.search(r"\bhbar\b", compact, flags=re.IGNORECASE)
        or "1/(16*pi**2)" in compact.lower()
        or "1/(16*pi^2)" in compact.lower()
    )

def _contains_unexpanded_c12(expr: str) -> bool:
    return bool(
        re.search(r"\bC12\s*[\[(]", expr)
        or re.search(r"\bEFT1C12\s*[\[(]", expr)
    )

def _expand_boundary_tensors(
    expr: str,
    payload: dict[str, Any],
) -> tuple[str, dict[str, str]]:
    boundaries = payload.get("boundary_tensors")
    if not isinstance(boundaries, dict):
        return expr, {}

    expanded = expr
    replacements: dict[str, str] = {}

    for name in ("C11", "C12", "C22"):
        info = boundaries.get(name)
        if not isinstance(info, dict):
            continue

        definition = _normalise_expression(info.get("definition_text"))
        if definition is None:
            continue

        replacements[name] = definition
        for pattern in (
            rf"\b{re.escape(name)}\s*\[\s*p\s*,\s*q\s*\]",
            rf"\b{re.escape(name)}\s*\(\s*p\s*,\s*q\s*\)",
        ):
            expanded = re.sub(
                pattern,
                lambda _m, d=definition: f"({d})",
                expanded,
            )

    return expanded, replacements

def _matchete_threshold_flavor_info(expr: str) -> dict[str, Any]:
    flavor_tokens = re.findall(r"Index\[([^,\]]+),\s*Flavor\]", expr)
    nflavor_tokens = re.findall(r"Index\[([^,\]]+),\s*NFlavor\]", expr)

    unique_flavor = list(dict.fromkeys(flavor_tokens))
    unique_nflavor = list(dict.fromkeys(nflavor_tokens))

    if len(unique_flavor) < 2:
        return {
            "explicit_full_flavor": False,
            "external_flavor_indices": unique_flavor,
            "internal_nflavor_indices": unique_nflavor,
            "normalised_expression": None,
        }

    normalised = expr
    for symbol, replacement in zip(unique_flavor[:2], ("p", "q")):
        normalised = re.sub(
            rf"Index\[{re.escape(symbol)},\s*Flavor\]",
            replacement,
            normalised,
        )

    internal_labels = ("r", "s", "t", "u")
    for symbol, replacement in zip(unique_nflavor, internal_labels):
        normalised = re.sub(
            rf"Index\[{re.escape(symbol)},\s*NFlavor\]",
            replacement,
            normalised,
        )

    normalised = re.sub(
        r"Bar\[Coupling\[([A-Za-z0-9_]+),\s*\{([^}]*)\},\s*0\]\]",
        lambda m: f"conjugate({m.group(1)}[{m.group(2).replace(' ', '')}])",
        normalised,
    )
    normalised = re.sub(
        r"Coupling\[([A-Za-z0-9_]+),\s*\{\},\s*0\]",
        r"\1",
        normalised,
    )
    normalised = normalised.replace("Sqrt[3]", "sqrt(3)")
    normalised = re.sub(r"Log\[([^\]]+)\]", r"log(\1)", normalised)

    return {
        "explicit_full_flavor": True,
        "external_flavor_indices": unique_flavor[:2],
        "internal_nflavor_indices": unique_nflavor,
        "normalised_expression": normalised,
    }
