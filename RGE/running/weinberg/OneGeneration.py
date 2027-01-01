"""One-generation SMEFT Weinberg RGE benchmark.

This module owns the analytic/tensor RGE calculation only. File parsing,
stage output, and pipeline bookkeeping are handled elsewhere.
"""

from __future__ import annotations

import json
from pathlib import Path
import sympy as sp
from Lagrangian.matching.coefficients.WeinbergCoefficient import is_hierarchical_final_c5, load_hierarchical_majorana_c5
from Lagrangian.matching.coefficients.WeinbergCoefficient import parse_matchete_c5

from RGE.running.intermediate.tensors.GaugeGenerators import build_gauge_sectors
from RGE.running.intermediate.tensors.GaugeGenerators import g2
from RGE.running.intermediate.tensors.WilsonTensorRGE import (
    WilsonRGEInputs,
    calculate_complete_wilson_tensor_rge,
)
from RGE.running.intermediate.tensors.SMTensorBasis import (
    SparseWilsonLookup,
    build_sm_eft,
    build_sm_yukawa,
    build_weinberg_wilson_tensor,
    validate_weinberg_tensor_symmetry,
    yd,
    ye,
    yu,
)


lambdaH = sp.Symbol("lambdaH")


def higgs_quartic(a: int, b: int, c: int, d: int) -> sp.Expr:
    """Return lambda_abcd for V=(lambdaH/2)(H^dagger H)^2."""

    delta = lambda x, y: sp.Integer(1 if x == y else 0)

    return lambdaH * (
        delta(a, b) * delta(c, d)
        + delta(a, c) * delta(b, d)
        + delta(a, d) * delta(b, c)
    )


def calculate_one_generation_weinberg_benchmark(kappa: sp.Expr) -> dict:
    """Evaluate the one-generation Weinberg coefficient with the general tensor RGE."""

    scalar_model, fermion_basis = build_sm_eft()
    yukawa = build_sm_yukawa(scalar_model, fermion_basis)

    wilson = build_weinberg_wilson_tensor(
        scalar_model,
        fermion_basis,
        kappa,
    )

    validate_weinberg_tensor_symmetry(wilson)
    coefficient = SparseWilsonLookup(wilson)

    nu = fermion_basis.global_index("L", 1)
    h0_r = scalar_model.block("H").local_to_global(3)
    component = (nu, nu, h0_r, h0_r)
    c_value = coefficient[component]

    inputs = WilsonRGEInputs(
        fermion_dimension=fermion_basis.dimension,
        yukawa=yukawa,
        quartic=higgs_quartic,
        gauge_sectors=build_gauge_sectors(
            scalar_model,
            fermion_basis,
        ),
    )

    contributions = calculate_complete_wilson_tensor_rge(
        model=scalar_model,
        inputs=inputs,
        output_component=component,
        coefficient=coefficient,
    )

    beta_ratio = sp.factor(
        sp.simplify(contributions["total"] / c_value)
    )

    expected_ratio = (
        -3 * g2**2
        + 2 * lambdaH
        + 6 * yu * sp.conjugate(yu)
        + 6 * yd * sp.conjugate(yd)
        - ye * sp.conjugate(ye)
    )

    return {
        "component": component,
        "contributions": contributions,
        "beta_ratio": beta_ratio,
        "expected_ratio": expected_ratio,
        "difference": sp.factor(
            sp.expand(beta_ratio - expected_ratio)
        ),
        "dot_kappa": sp.factor(
            sp.simplify(2 * contributions["total"])
        ),
    }


def _output_relative_path(path: Path, output_dir: Path) -> str:
    """Return a portable report path relative to one model directory."""

    try:
        return path.relative_to(output_dir).as_posix()
    except ValueError:
        return str(path)


def run_one_generation_weinberg_benchmark(
    c5_path: Path,
    output_dir: Path,
    *,
    debug_outputs: bool = False,
) -> dict:
    """Read one matched C5 coefficient, calculate its EFT beta, and save outputs."""

    c5_path = Path(c5_path)
    output_dir = Path(output_dir)
    data_dir = output_dir / "data"
    debug_dir = output_dir / "debug"
    data_dir.mkdir(parents=True, exist_ok=True)

    if debug_outputs:
        debug_dir.mkdir(parents=True, exist_ok=True)

    # The hierarchical pipeline supplies the physical full-flavor JSON. This
    # stage is the universal one-generation SMEFT RGE benchmark, so reduce that
    # physical coefficient to a 1x1 flavor problem.
    if is_hierarchical_final_c5(c5_path):
        adapted = load_hierarchical_majorana_c5(
            c5_path,
            n_lepton=1,
            n_heavy=1,
            split_heavy_masses=False,
        )
        kappa = sp.simplify(adapted["K"][0, 0])
        c5_input_kind = "final_weinberg_json_one_generation_reduction"
        matching_assumption = (
            "Hierarchical physical Majorana C5 reduced to one generation "
            "for the universal SMEFT RGE benchmark"
        )
    else:
        kappa = parse_matchete_c5(
            c5_path.read_text(encoding="utf-8")
        )
        c5_input_kind = "legacy_scalar_c5"
        matching_assumption = "Common heavy T3 threshold"

    result = calculate_one_generation_weinberg_benchmark(kappa)

    if sp.simplify(result["difference"]) != 0:
        raise RuntimeError(
            "One-generation Weinberg benchmark failed its internal SM check: "
            f"{result['difference']}"
        )

    beta_path = data_dir / "c5_beta.txt"
    ratio_path = debug_dir / "c5_beta_over_c5.txt"
    summary_path = data_dir / "rge_summary.json"

    beta_path.write_text(
        str(result["dot_kappa"]) + "\n",
        encoding="utf-8",
    )

    if debug_outputs:
        ratio_path.write_text(
            str(result["beta_ratio"]) + "\n",
            encoding="utf-8",
        )

    summary = {
        "RGEStatus": "Success",
        "TheoryBelowThreshold": "SMEFT",
        "MatchingAssumption": matching_assumption,
        "C5InputKind": c5_input_kind,
        "C5InputFile": _output_relative_path(c5_path, output_dir),
        "C5BetaFile": _output_relative_path(beta_path, output_dir),
        "C5BetaOverC5File": (
            _output_relative_path(ratio_path, output_dir)
            if debug_outputs
            else ""
        ),
        "RGEComponent": list(result["component"]),
        "BetaOverC5": str(result["beta_ratio"]),
        "C5Beta": str(result["dot_kappa"]),
    }

    summary_path.write_text(
        json.dumps(summary, indent=2),
        encoding="utf-8",
    )

    return summary
