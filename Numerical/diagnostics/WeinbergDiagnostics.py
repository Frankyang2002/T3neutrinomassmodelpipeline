"""Numerical decomposition of the hierarchical final C5 coefficient.

The authoritative hierarchical matching result is

    C5_final = C5_hard + C5_direct

at the grouped scalar threshold.  ``FinalWeinbergAdapter`` already constructs
the symbolic physical Majorana matrices ``K_hard``, ``K_running`` and ``K``.
This module evaluates those same objects numerically on a
``T3RenormalisableTrajectory`` for plotting and diagnostics.

Also samples the direct LLSS -> O5 term between thresholds by varying MS.
No new matching formula or LLSS self-running insertion is introduced here.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import numpy as np
import sympy as sp

from Numerical.interfaces.CoefficientEvaluation import extract_final_c5_inputs
from Numerical.interfaces.CoefficientEvaluation import _hierarchical_scale_substitutions, _sympy_substitutions_from_config
from Numerical.Pipeline import T3RenormalisableTrajectory
from Lagrangian.matching.coefficients.WeinbergCoefficient import load_hierarchical_majorana_c5


@dataclass(frozen=True)
class FinalC5ContributionBreakdown:
    """Numerical hard, direct-running, and combined physical C5 matrices."""

    hard: np.ndarray
    direct_running: np.ndarray
    combined: np.ndarray

    def validated(self) -> "FinalC5ContributionBreakdown":
        hard = np.asarray(self.hard, dtype=complex)
        direct = np.asarray(self.direct_running, dtype=complex)
        combined = np.asarray(self.combined, dtype=complex)

        for name, matrix in (
            ("hard", hard),
            ("direct_running", direct),
            ("combined", combined),
        ):
            if matrix.shape != (3, 3):
                raise ValueError(f"{name} must be a 3x3 matrix.")
            if not np.all(np.isfinite(matrix.real)) or not np.all(
                np.isfinite(matrix.imag)
            ):
                raise ValueError(f"{name} contains non-finite entries.")
            if not np.allclose(
                matrix,
                matrix.T,
                rtol=1.0e-10,
                atol=1.0e-14,
            ):
                raise ValueError(f"{name} must be symmetric.")

        if not np.allclose(
            hard + direct,
            combined,
            rtol=1.0e-9,
            atol=1.0e-14,
        ):
            raise ValueError(
                "Combined C5 does not equal hard + direct-running contributions."
            )

        return FinalC5ContributionBreakdown(
            hard=hard.copy(),
            direct_running=direct.copy(),
            combined=combined.copy(),
        )

    def as_json_dict(self) -> dict:
        result = self.validated()

        def block(matrix: np.ndarray) -> dict:
            return {
                "real": matrix.real.tolist(),
                "imag": matrix.imag.tolist(),
                "abs": np.abs(matrix).tolist(),
                "frobenius_norm": float(np.linalg.norm(matrix, ord="fro")),
            }

        hard_norm = float(np.linalg.norm(result.hard, ord="fro"))
        direct_norm = float(np.linalg.norm(result.direct_running, ord="fro"))

        return {
            "hard": block(result.hard),
            "direct_running": block(result.direct_running),
            "combined": block(result.combined),
            "direct_to_hard_norm_ratio": (
                None if hard_norm == 0.0 else direct_norm / hard_norm
            ),
        }


def _evaluate_symbolic_matrix(
    matrix: sp.Matrix,
    substitutions: dict[sp.Expr, complex | float],
    *, context: str = "final-C5 contribution",
) -> np.ndarray:
    values = np.empty((matrix.rows, matrix.cols), dtype=complex)

    for i in range(matrix.rows):
        for j in range(matrix.cols):
            value = sp.N(matrix[i, j].subs(substitutions), 18)

            if value.free_symbols:
                raise ValueError(
                    f"Unresolved symbols remain in {context} "
                    f"({i},{j}): {sorted(map(str, value.free_symbols))}"
                )

            values[i, j] = complex(value)

    return values


def evaluate_final_c5_contributions(
    final_weinberg_path: Path,
    trajectory: T3RenormalisableTrajectory,
) -> FinalC5ContributionBreakdown:
    """Evaluate the hard, direct, and combined C5 matrices at the scalar threshold."""

    inputs = extract_final_c5_inputs(trajectory)
    config = inputs.as_config()

    symbolic = load_hierarchical_majorana_c5(
        Path(final_weinberg_path),
        n_lepton=3,
        n_heavy=len(inputs.heavy_masses_gev),
        split_heavy_masses=True,
    )

    substitutions = _sympy_substitutions_from_config(config)
    substitutions.update(_hierarchical_scale_substitutions(config))

    result = FinalC5ContributionBreakdown(
        hard=_evaluate_symbolic_matrix(
            symbolic["K_hard"],
            substitutions,
        ),
        direct_running=_evaluate_symbolic_matrix(
            symbolic["K_running"],
            substitutions,
        ),
        combined=_evaluate_symbolic_matrix(
            symbolic["K"],
            substitutions,
        ),
    )

    return result.validated()


@dataclass(frozen=True)
class IntermediateWeinbergRunning:
    """Sampled direct LLSS -> Weinberg contribution."""

    mu_gev: np.ndarray
    delta_c5: np.ndarray

    @property
    def delta_c5_abs(self) -> np.ndarray:
        return np.abs(self.delta_c5)


def sample_intermediate_direct_weinberg(
    final_weinberg_path: Path,
    trajectory: T3RenormalisableTrajectory,
    scales_gev: Sequence[float],
) -> IntermediateWeinbergRunning:
    """Sample the implemented fixed-order direct C5 contribution.

    ``K_running`` in ``FinalWeinbergAdapter`` contains the direct one-loop
    intermediate-EFT contribution.  Its lower scale enters through ``MS``.
    Replacing ``MS`` by each requested ``mu`` therefore gives the accumulated
    contribution at that scale without introducing an additional RGE model.
    """

    scales = np.asarray(scales_gev, dtype=float)

    if scales.ndim != 1 or scales.size < 2:
        raise ValueError(
            "scales_gev must be a one-dimensional sequence with at least "
            "two entries."
        )
    if not np.all(np.isfinite(scales)) or np.any(scales <= 0.0):
        raise ValueError("All scales_gev entries must be finite and positive.")

    mu_f = float(trajectory.mu_fermion_threshold_gev)
    mu_s = float(trajectory.mu_scalar_threshold_gev)
    lower = min(mu_f, mu_s)
    upper = max(mu_f, mu_s)

    if np.any(scales < lower) or np.any(scales > upper):
        raise ValueError(
            "Every intermediate Weinberg save scale must lie between the "
            "fermion and scalar thresholds."
        )

    inputs = extract_final_c5_inputs(trajectory)
    config = inputs.as_config()

    symbolic = load_hierarchical_majorana_c5(
        Path(final_weinberg_path),
        n_lepton=3,
        n_heavy=len(inputs.heavy_masses_gev),
        split_heavy_masses=True,
    )
    k_running = symbolic["K_running"]

    substitutions = _sympy_substitutions_from_config(config)
    substitutions.update(_hierarchical_scale_substitutions(config))
    ms_symbol = sp.Symbol("MS")

    matrices: list[np.ndarray] = []
    for mu in scales:
        point_substitutions = dict(substitutions)
        point_substitutions[ms_symbol] = float(mu)
        matrices.append(
            _evaluate_symbolic_matrix(k_running, point_substitutions, context="direct intermediate Weinberg entry")
        )

    values = np.asarray(matrices, dtype=complex)

    if values.shape != (scales.size, 3, 3):
        raise RuntimeError(
            "Unexpected sampled direct-Weinberg trajectory shape: "
            f"{values.shape}."
        )

    if not np.allclose(
        values,
        np.swapaxes(values, 1, 2),
        rtol=1.0e-10,
        atol=1.0e-14,
    ):
        raise RuntimeError(
            "Sampled direct intermediate Weinberg matrices are not symmetric."
        )

    return IntermediateWeinbergRunning(
        mu_gev=scales.copy(),
        delta_c5=values,
    )
