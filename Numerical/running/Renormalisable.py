"""Source-driven UV and scalar EFT renormalisable trajectories."""
from __future__ import annotations

from Numerical.running.IVP import integrate_log_ivp, _validate_scales, _log_save_scales
from Numerical.running.BetaFunctions import evaluate_rgbeta_payload, evaluate_intermediate_scalar_rgbeta_payload, derivative_from_rgbeta_payload, intermediate_scalar_derivative_from_payload

# Canonical RGBeta UV and scalar-EFT running
# Numerical one-loop UV and scalar-only EFT1 running for T3.
#
# This is the first genuine UV ODE layer.  It evolves the complete canonical
# ``T3UVState`` or ``SharedT3UVState`` using RGBeta's exported one-loop beta
# functions.
#
# The independent variable is
#
#     t = ln(mu),
#
# and the RGBeta reporting convention is
#
#     16*pi^2 dX/dt = beta_X^(1).
#
# Unlike the older final-Weinberg numerical stage, this runner retains the full
# integration trajectory rather than only the endpoint.
from dataclasses import dataclass
from typing import Any, Mapping

import numpy as np
solve_ivp = integrate_log_ivp

from Numerical.State import beta_values_to_derivative
from Numerical.State import SharedT3UVState, T3UVState
from Numerical.State import (
    StateVectorLayout,
    pack_uv_state,
    unpack_uv_state,
)


UVState = T3UVState | SharedT3UVState


@dataclass(frozen=True)
class UVRunningPoint:
    """One saved point along a UV RGE trajectory."""

    mu_gev: float
    vector: np.ndarray


@dataclass(frozen=True)
class UVRunningResult:
    """Complete numerical result for one UV RGE segment."""

    mu_initial_gev: float
    mu_final_gev: float
    layout: StateVectorLayout
    mu_gev: np.ndarray
    t: np.ndarray
    y: np.ndarray
    solver_success: bool
    solver_message: str
    nfev: int
    njev: int
    nlu: int

    @property
    def n_points(self) -> int:
        return int(self.mu_gev.size)

    @property
    def final_vector(self) -> np.ndarray:
        return self.y[:, -1].copy()

    @property
    def initial_vector(self) -> np.ndarray:
        return self.y[:, 0].copy()

    def state_at_index(self, index: int) -> UVState:
        """Reconstruct the validated state stored at one trajectory point."""

        return unpack_uv_state(
            self.y[:, index],
            self.layout,
            mu_gev=float(self.mu_gev[index]),
        )

    @property
    def final_state(self) -> UVState:
        return self.state_at_index(-1)

    @property
    def initial_state(self) -> UVState:
        return self.state_at_index(0)

    def points(self) -> tuple[UVRunningPoint, ...]:
        """Return immutable point objects for simple downstream iteration."""

        return tuple(
            UVRunningPoint(
                mu_gev=float(self.mu_gev[index]),
                vector=self.y[:, index].copy(),
            )
            for index in range(self.n_points)
        )


from Numerical.State import (IntermediateScalarState,
    pack_intermediate_scalar_state, unpack_intermediate_scalar_state)


def _prepare_save_scales(
    save_scales_gev: np.ndarray | list[float] | tuple[float, ...] | None,
    *,
    mu_initial_gev: float,
    mu_final_gev: float,
) -> tuple[np.ndarray | None, np.ndarray | None]:
    if save_scales_gev is None:
        return None, None

    scales = np.asarray(save_scales_gev, dtype=float)

    if scales.ndim != 1 or scales.size == 0:
        raise ValueError(
            "save_scales_gev must be a non-empty one-dimensional sequence."
        )

    if not np.all(np.isfinite(scales)) or np.any(scales <= 0.0):
        raise ValueError(
            "All save_scales_gev entries must be finite and positive."
        )

    lower = min(mu_initial_gev, mu_final_gev)
    upper = max(mu_initial_gev, mu_final_gev)

    if np.any(scales < lower) or np.any(scales > upper):
        raise ValueError(
            "Every save scale must lie inside the integration interval."
        )

    scales = np.unique(scales)

    if mu_final_gev < mu_initial_gev:
        scales = scales[::-1]

    if scales[0] != mu_initial_gev:
        scales = np.insert(scales, 0, mu_initial_gev)

    if scales[-1] != mu_final_gev:
        scales = np.append(scales, mu_final_gev)

    return np.log(scales), scales.copy()


def _project_majorana_mf_vector(
    y: np.ndarray,
    layout: StateVectorLayout,
) -> np.ndarray:
    """Project the heavy-fermion mass block onto the Majorana symmetric manifold."""
    if not layout.representation.majorana_fermion:
        return y

    block = layout.block("MF")
    if block.kind != "complex_matrix" or len(block.shape) != 2:
        raise RuntimeError("MF block is not a complex matrix.")
    if block.shape[0] != block.shape[1]:
        raise RuntimeError("Majorana MF block must be square.")

    result = np.asarray(y, dtype=float).copy()
    n = int(np.prod(block.shape))
    data = result[block.start:block.stop]

    real = data[:n].reshape(block.shape)
    imag = data[n:].reshape(block.shape)

    real[:] = 0.5 * (real + real.T)
    imag[:] = 0.5 * (imag + imag.T)

    return result


def _state_from_solver_vector(
    t: float,
    y: np.ndarray,
    layout: StateVectorLayout,
) -> UVState:
    physical_y = _project_majorana_mf_vector(y, layout)
    return unpack_uv_state(
        physical_y,
        layout,
        mu_gev=float(np.exp(t)),
    )


def _rhs_factory(
    payload: Mapping[str, Any],
    layout: StateVectorLayout,
):
    """Build ``dy/dt`` for a fixed RGBeta theory definition."""

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        state = _state_from_solver_vector(t, y, layout)
        evaluated = evaluate_rgbeta_payload(payload, state)

        return beta_values_to_derivative(
            evaluated,
            layout,
            divide_by_loop_factor=True,
        )

    return rhs


def _integrate_segment(rhs, y0, layout, mu_initial, mu_final, *,
                       save_scales_gev, rtol, atol, method, max_step_log,
                       majorana_projection=False, exact_physical_grid=False,
                       failure_prefix="Numerical RGE integration failed: "):
    """Integrate a renormalisable stage in log(mu) without changing its schema."""
    t_eval, exact_scales = _prepare_save_scales(
        save_scales_gev, mu_initial_gev=mu_initial, mu_final_gev=mu_final)
    solution = solve_ivp(
        rhs, t_span=(np.log(mu_initial), np.log(mu_final)), y0=y0,
        method=method, t_eval=t_eval, rtol=float(rtol), atol=float(atol),
        max_step=float(max_step_log))
    if not solution.success:
        raise RuntimeError(failure_prefix + str(solution.message))
    if majorana_projection and layout.representation.majorana_fermion:
        solution.y = np.column_stack([
            _project_majorana_mf_vector(solution.y[:, index], layout)
            for index in range(solution.y.shape[1])])
    if exact_physical_grid and exact_scales is not None:
        mu_values = exact_scales.copy()
    else:
        mu_values = np.asarray(np.exp(solution.t), dtype=float)
        mu_values[0] = mu_initial
        mu_values[-1] = mu_final
    return solution, mu_values


def run_uv_segment(
    initial_state: UVState,
    rgbeta_payload: Mapping[str, Any],
    mu_final_gev: float,
    *,
    save_scales_gev: np.ndarray | list[float] | tuple[float, ...] | None = None,
    rtol: float = 1.0e-8,
    atol: float = 1.0e-11,
    method: str = "DOP853",
    max_step_log: float = np.inf,
) -> UVRunningResult:
    """Evolve one complete UV T3 state between two positive scales."""

    state = initial_state.validated()
    mu_initial, mu_final = _validate_scales(
        state.mu_gev,
        mu_final_gev,
    )

    y0, layout = pack_uv_state(state)

    derivative0, derivative_layout = derivative_from_rgbeta_payload(
        rgbeta_payload,
        state,
    )

    if derivative_layout != layout:
        raise RuntimeError("RGBeta derivative layout does not match the UV state layout.")

    if derivative0.shape != y0.shape:
        raise RuntimeError("Initial RGBeta derivative does not match the state vector.")

    solution, mu_values = _integrate_segment(
        _rhs_factory(rgbeta_payload, layout), y0, layout, mu_initial, mu_final,
        save_scales_gev=save_scales_gev, rtol=rtol, atol=atol, method=method,
        max_step_log=max_step_log, majorana_projection=True,
        failure_prefix="UV numerical RGE integration failed: ")

    return UVRunningResult(
        mu_initial_gev=mu_initial,
        mu_final_gev=mu_final,
        layout=layout,
        mu_gev=np.asarray(mu_values, dtype=float),
        t=np.asarray(solution.t, dtype=float),
        y=np.asarray(solution.y, dtype=float),
        solver_success=bool(solution.success),
        solver_message=str(solution.message),
        nfev=int(solution.nfev),
        njev=int(getattr(solution, "njev", 0) or 0),
        nlu=int(getattr(solution, "nlu", 0) or 0),
    )


# Scalar-only EFT1 trajectory and stage.
@dataclass(frozen=True)
class IntermediateScalarRunningPoint:
    """One saved point on a scalar-only intermediate-EFT trajectory."""

    mu_gev: float
    vector: np.ndarray


@dataclass(frozen=True)
class IntermediateScalarRunningResult:
    """Complete numerical result for one scalar-only intermediate-EFT segment."""

    mu_initial_gev: float
    mu_final_gev: float
    layout: StateVectorLayout
    mu_gev: np.ndarray
    t: np.ndarray
    y: np.ndarray
    solver_success: bool
    solver_message: str
    nfev: int
    njev: int
    nlu: int

    @property
    def n_points(self) -> int:
        return int(self.mu_gev.size)

    @property
    def initial_vector(self) -> np.ndarray:
        return self.y[:, 0].copy()

    @property
    def final_vector(self) -> np.ndarray:
        return self.y[:, -1].copy()

    def state_at_index(self, index: int) -> IntermediateScalarState:
        return unpack_intermediate_scalar_state(
            self.y[:, index],
            self.layout,
            mu_gev=float(self.mu_gev[index]),
        )

    @property
    def initial_state(self) -> IntermediateScalarState:
        return self.state_at_index(0)

    @property
    def final_state(self) -> IntermediateScalarState:
        return self.state_at_index(-1)

    def points(self) -> tuple[IntermediateScalarRunningPoint, ...]:
        return tuple(
            IntermediateScalarRunningPoint(
                mu_gev=float(self.mu_gev[index]),
                vector=self.y[:, index].copy(),
            )
            for index in range(self.n_points)
        )


def _state_from_vector(
    t: float,
    y: np.ndarray,
    layout: StateVectorLayout,
) -> IntermediateScalarState:
    return unpack_intermediate_scalar_state(
        y,
        layout,
        mu_gev=float(np.exp(t)),
    )


def _eft1_rhs_factory(
    payload: Mapping[str, Any],
    layout: StateVectorLayout,
):
    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        state = _state_from_vector(t, y, layout)
        evaluated = evaluate_intermediate_scalar_rgbeta_payload(payload, state)

        return beta_values_to_derivative(
            evaluated,
            layout,
            divide_by_loop_factor=True,
        )

    return rhs


def run_intermediate_scalar_segment(
    initial_state: IntermediateScalarState,
    rgbeta_payload: Mapping[str, Any],
    mu_final_gev: float,
    *,
    save_scales_gev: np.ndarray | list[float] | tuple[float, ...] | None = None,
    rtol: float = 1.0e-8,
    atol: float = 1.0e-11,
    method: str = "DOP853",
    max_step_log: float = np.inf,
) -> IntermediateScalarRunningResult:
    """Evolve one renormalisable scalar-only state between two positive scales."""

    state = initial_state.validated()

    mu_initial, mu_final = _validate_scales(
        state.mu_gev,
        mu_final_gev,
    )

    y0, layout = pack_intermediate_scalar_state(state)

    derivative0, derivative_layout = intermediate_scalar_derivative_from_payload(
        rgbeta_payload,
        state,
    )

    if derivative_layout != layout:
        raise RuntimeError(
            "RGBeta intermediate derivative layout does not match the state layout."
        )

    if derivative0.shape != y0.shape:
        raise RuntimeError(
            "Initial RGBeta intermediate derivative does not match the state vector."
        )

    solution, mu_values = _integrate_segment(
        _eft1_rhs_factory(rgbeta_payload, layout), y0, layout, mu_initial, mu_final,
        save_scales_gev=save_scales_gev, rtol=rtol, atol=atol, method=method,
        max_step_log=max_step_log, exact_physical_grid=True,
        failure_prefix="Intermediate scalar numerical RGE integration failed: ")

    return IntermediateScalarRunningResult(
        mu_initial_gev=mu_initial,
        mu_final_gev=mu_final,
        layout=layout,
        mu_gev=mu_values,
        t=np.asarray(solution.t, dtype=float),
        y=np.asarray(solution.y, dtype=float),
        solver_success=bool(solution.success),
        solver_message=str(solution.message),
        nfev=int(solution.nfev),
        njev=int(getattr(solution, "njev", 0) or 0),
        nlu=int(getattr(solution, "nlu", 0) or 0),
    )


EFT1RunningPoint = IntermediateScalarRunningPoint
EFT1RunningResult = IntermediateScalarRunningResult
run_eft1_segment = run_intermediate_scalar_segment
