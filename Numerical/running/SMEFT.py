"""SM and Weinberg evolution with left lepton flavour on the rows of Ye."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from Numerical.running.IVP import integrate_log_ivp as solve_ivp

LOOP = 16.0 * np.pi**2


def _real_trace(matrix: np.ndarray) -> float:
    return float(np.real_if_close(np.trace(matrix), tol=1000).real)


def sm_weinberg_beta(
    *,
    gY: float,
    g2_value: float,
    g3: float,
    lambdaH_value: float,
    ye: np.ndarray,
    yu: np.ndarray,
    yd: np.ndarray,
    K: np.ndarray,
) -> tuple[
    float,
    float,
    float,
    float,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
]:
    """Return the one-loop beta numerators for the final SM + Weinberg EFT.

    The returned quantities satisfy

        16*pi^2 dX/dln(mu) = beta_X.

    This function contains the RGE model only; it performs no numerical
    integration and stores no trajectory.
    """

    ye = np.asarray(ye, dtype=complex)
    yu = np.asarray(yu, dtype=complex)
    yd = np.asarray(yd, dtype=complex)
    K = np.asarray(K, dtype=complex)

    ye_ye_dag = ye @ ye.conj().T
    yu_yu_dag = yu @ yu.conj().T
    yd_yd_dag = yd @ yd.conj().T

    T = (
        _real_trace(ye_ye_dag)
        + 3.0 * _real_trace(yu_yu_dag)
        + 3.0 * _real_trace(yd_yd_dag)
    )
    H4 = (
        _real_trace(ye_ye_dag @ ye_ye_dag)
        + 3.0 * _real_trace(yu_yu_dag @ yu_yu_dag)
        + 3.0 * _real_trace(yd_yd_dag @ yd_yd_dag)
    )

    beta_gY = (41.0 / 6.0) * gY**3
    beta_g2 = (-19.0 / 6.0) * g2_value**3
    beta_g3 = -7.0 * g3**3

    beta_yu = (
        (
            T
            - (17.0 / 12.0) * gY**2
            - (9.0 / 4.0) * g2_value**2
            - 8.0 * g3**2
        )
        * yu
        + 1.5 * (yu_yu_dag @ yu - yd_yd_dag @ yu)
    )

    beta_yd = (
        (
            T
            - (5.0 / 12.0) * gY**2
            - (9.0 / 4.0) * g2_value**2
            - 8.0 * g3**2
        )
        * yd
        + 1.5 * (yd_yd_dag @ yd - yu_yu_dag @ yd)
    )

    beta_ye = (
        (
            T
            - (15.0 / 4.0) * gY**2
            - (9.0 / 4.0) * g2_value**2
        )
        * ye
        + 1.5 * (ye_ye_dag @ ye)
    )

    beta_lambdaH = (
        12.0 * lambdaH_value**2
        + lambdaH_value
        * (
            -3.0 * gY**2
            - 9.0 * g2_value**2
            + 4.0 * T
        )
        + (3.0 / 4.0) * gY**4
        + (3.0 / 2.0) * gY**2 * g2_value**2
        + (9.0 / 4.0) * g2_value**4
        - 4.0 * H4
    )

    beta_K = (
        (
            2.0 * lambdaH_value
            - 3.0 * g2_value**2
            + 2.0 * T
        )
        * K
        - 1.5
        * (
            ye_ye_dag.T @ K
            + K @ ye_ye_dag
        )
    )

    return (
        float(beta_gY),
        float(beta_g2),
        float(beta_g3),
        float(beta_lambdaH),
        np.asarray(beta_ye, dtype=complex),
        np.asarray(beta_yu, dtype=complex),
        np.asarray(beta_yd, dtype=complex),
        np.asarray(beta_K, dtype=complex),
    )


@dataclass(frozen=True)
class SMWeinbergInitialConditions:
    gY: float
    g2: float
    g3: float
    lambdaH: float
    ye: np.ndarray
    yu: np.ndarray
    yd: np.ndarray
    K: np.ndarray

    def validated(self) -> "SMWeinbergInitialConditions":
        ye = np.asarray(self.ye, dtype=complex)
        yu = np.asarray(self.yu, dtype=complex)
        yd = np.asarray(self.yd, dtype=complex)
        K = np.asarray(self.K, dtype=complex)

        for name, arr in (("ye", ye), ("yu", yu), ("yd", yd)):
            if arr.shape != (3, 3):
                raise ValueError(f"{name} must be a full complex 3x3 matrix.")
            if not np.all(np.isfinite(arr.real)) or not np.all(
                np.isfinite(arr.imag)
            ):
                raise ValueError(f"{name} must contain only finite entries.")

        if K.shape != (3, 3):
            raise ValueError("K must be a 3x3 matrix.")
        if not np.all(np.isfinite(K.real)) or not np.all(np.isfinite(K.imag)):
            raise ValueError("K must contain only finite entries.")
        if not np.allclose(K, K.T, rtol=1e-10, atol=1e-14):
            raise ValueError("K must be symmetric.")

        scalars = {
            "gY": self.gY,
            "g2": self.g2,
            "g3": self.g3,
            "lambdaH": self.lambdaH,
        }
        for name, value in scalars.items():
            if not np.isfinite(float(value)):
                raise ValueError(f"{name} must be finite.")

        return SMWeinbergInitialConditions(
            gY=float(self.gY),
            g2=float(self.g2),
            g3=float(self.g3),
            lambdaH=float(self.lambdaH),
            ye=ye.copy(),
            yu=yu.copy(),
            yd=yd.copy(),
            K=K.copy(),
        )


@dataclass(frozen=True)
class SMWeinbergEvolutionResult:
    mu_initial: float
    mu_final: float
    gY: float
    g2: float
    g3: float
    lambdaH: float
    ye: np.ndarray
    yu: np.ndarray
    yd: np.ndarray
    K: np.ndarray
    solver_success: bool
    solver_message: str
    nfev: int


def _pack_complex_matrix(matrix: np.ndarray) -> np.ndarray:
    matrix = np.asarray(matrix, dtype=complex)
    return np.concatenate(
        [matrix.real.reshape(-1), matrix.imag.reshape(-1)]
    )


def _unpack_complex_matrix(
    y: np.ndarray,
    start: int,
) -> tuple[np.ndarray, int]:
    real = y[start : start + 9].reshape(3, 3)
    imag = y[start + 9 : start + 18].reshape(3, 3)
    return real + 1j * imag, start + 18


def _pack(state: SMWeinbergInitialConditions) -> np.ndarray:
    state = state.validated()
    return np.concatenate(
        [
            np.array(
                [state.gY, state.g2, state.g3, state.lambdaH],
                dtype=float,
            ),
            _pack_complex_matrix(state.ye),
            _pack_complex_matrix(state.yu),
            _pack_complex_matrix(state.yd),
            _pack_complex_matrix(state.K),
        ]
    )


def _unpack(y: np.ndarray) -> tuple[
    float,
    float,
    float,
    float,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
]:
    y = np.asarray(y, dtype=float)
    if y.shape != (76,):
        raise ValueError(
            f"Full-flavour Weinberg ODE vector must have length 76; got {y.shape}."
        )

    gY, g2_value, g3, lambdaH_value = y[:4]
    index = 4
    ye, index = _unpack_complex_matrix(y, index)
    yu, index = _unpack_complex_matrix(y, index)
    yd, index = _unpack_complex_matrix(y, index)
    K, index = _unpack_complex_matrix(y, index)

    return (
        float(gY),
        float(g2_value),
        float(g3),
        float(lambdaH_value),
        ye,
        yu,
        yd,
        K,
    )


def _beta(
    _t: float,
    y: np.ndarray,
) -> np.ndarray:
    """Return d(state-vector)/dln(mu) from the final-EFT RGE model."""

    gY, g2_value, g3, lambdaH_value, ye, yu, yd, K = _unpack(y)

    (
        beta_gY,
        beta_g2,
        beta_g3,
        beta_lambdaH,
        beta_ye,
        beta_yu,
        beta_yd,
        beta_K,
    ) = sm_weinberg_beta(
        gY=gY,
        g2_value=g2_value,
        g3=g3,
        lambdaH_value=lambdaH_value,
        ye=ye,
        yu=yu,
        yd=yd,
        K=K,
    )

    derivative = np.concatenate(
        [
            np.array(
                [beta_gY, beta_g2, beta_g3, beta_lambdaH],
                dtype=float,
            ),
            _pack_complex_matrix(beta_ye),
            _pack_complex_matrix(beta_yu),
            _pack_complex_matrix(beta_yd),
            _pack_complex_matrix(beta_K),
        ]
    )

    return derivative / LOOP


def _integrate(initial, mu_initial, mu_final, *, rtol, atol,
               method="DOP853", t_eval=None, max_step=np.inf):
    """Integrate the full complex flavour state in log(mu)."""
    if not (np.isfinite(mu_initial) and np.isfinite(mu_final)
            and mu_initial > 0 and mu_final > 0):
        raise ValueError("RGE scales must be finite and positive.")
    return solve_ivp(
        _beta, t_span=(np.log(mu_initial), np.log(mu_final)),
        y0=_pack(initial.validated()), method=method, t_eval=t_eval,
        rtol=rtol, atol=atol, max_step=max_step,
    )


def evolve_sm_weinberg(
    initial: SMWeinbergInitialConditions,
    mu_initial: float,
    mu_final: float,
    *,
    rtol: float = 1e-8,
    atol: float = 1e-11,
) -> SMWeinbergEvolutionResult:
    """Numerically evolve the final SM + Weinberg EFT between two scales."""

    solution = _integrate(initial, mu_initial, mu_final, rtol=rtol, atol=atol)

    if not solution.success:
        raise RuntimeError(
            f"Numerical RGE integration failed: {solution.message}"
        )

    (
        gY_value,
        g2_out,
        g3_out,
        lambdaH_out,
        ye_out,
        yu_out,
        yd_out,
        K_out,
    ) = _unpack(solution.y[:, -1])

    K_out = 0.5 * (K_out + K_out.T)

    return SMWeinbergEvolutionResult(
        mu_initial=float(mu_initial),
        mu_final=float(mu_final),
        gY=float(gY_value),
        g2=float(g2_out),
        g3=float(g3_out),
        lambdaH=float(lambdaH_out),
        ye=ye_out.copy(),
        yu=yu_out.copy(),
        yd=yd_out.copy(),
        K=K_out,
        solver_success=bool(solution.success),
        solver_message=str(solution.message),
        nfev=int(solution.nfev),
    )


# Historical type/function aliases retained during migration.
SMInitialConditions = SMWeinbergInitialConditions
NumericalRGEResult = SMWeinbergEvolutionResult
evolve_weinberg = evolve_sm_weinberg


# Saved-grid SMEFT trajectory.


from dataclasses import dataclass

import numpy as np
from Numerical.running.IVP import integrate_log_ivp as solve_ivp

from Numerical.observables.Neutrinos import (
    ScaleDependentNeutrinoPoint,
    charged_lepton_mass_basis_matrix,
    neutrino_mass_from_c5,
    scale_dependent_neutrino_observables,
)


@dataclass(frozen=True)
class WeinbergTrajectoryPoint:
    """One saved SM+Weinberg point."""

    mu_gev: float
    gY: float
    g2: float
    g3: float
    lambdaH: float
    ye: np.ndarray
    yu: np.ndarray
    yd: np.ndarray
    c5: np.ndarray


@dataclass(frozen=True)
class WeinbergTrajectoryResult:
    """Full saved final-SM+Weinberg trajectory."""

    mu_initial_gev: float
    mu_final_gev: float
    t: np.ndarray
    y: np.ndarray
    mu_gev: np.ndarray
    solver_success: bool
    solver_message: str
    nfev: int

    @property
    def n_points(self) -> int:
        return int(self.mu_gev.size)

    def point_at_index(self, index: int) -> WeinbergTrajectoryPoint:
        (
            gY,
            g2,
            g3,
            lambdaH,
            ye,
            yu,
            yd,
            c5,
        ) = _unpack(self.y[:, index])

        return WeinbergTrajectoryPoint(
            mu_gev=float(self.mu_gev[index]),
            gY=float(gY),
            g2=float(g2),
            g3=float(g3),
            lambdaH=float(lambdaH),
            ye=np.asarray(ye, dtype=complex).copy(),
            yu=np.asarray(yu, dtype=complex).copy(),
            yd=np.asarray(yd, dtype=complex).copy(),
            c5=np.asarray(c5, dtype=complex).copy(),
        )

    @property
    def initial_point(self) -> WeinbergTrajectoryPoint:
        return self.point_at_index(0)

    @property
    def final_point(self) -> WeinbergTrajectoryPoint:
        return self.point_at_index(-1)


def _validate_scales(
    mu_initial_gev: float,
    mu_final_gev: float,
) -> tuple[float, float]:
    mu_initial = float(mu_initial_gev)
    mu_final = float(mu_final_gev)

    if not np.isfinite(mu_initial) or not np.isfinite(mu_final):
        raise ValueError("Weinberg trajectory scales must be finite.")

    if mu_initial <= 0.0 or mu_final <= 0.0:
        raise ValueError("Weinberg trajectory scales must be positive.")

    if mu_initial == mu_final:
        raise ValueError(
            "Initial and final Weinberg trajectory scales must be different."
        )

    return mu_initial, mu_final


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
            "Every save scale must lie inside the Weinberg integration interval."
        )

    scales = np.unique(scales)

    if mu_final_gev < mu_initial_gev:
        scales = scales[::-1]

    if scales[0] != mu_initial_gev:
        scales = np.insert(scales, 0, mu_initial_gev)

    if scales[-1] != mu_final_gev:
        scales = np.append(scales, mu_final_gev)

    return np.log(scales), scales.copy()


def run_weinberg_trajectory(
    initial: SMWeinbergInitialConditions,
    mu_initial_gev: float,
    mu_final_gev: float,
    *,
    save_scales_gev: np.ndarray | list[float] | tuple[float, ...] | None = None,
    rtol: float = 1.0e-8,
    atol: float = 1.0e-11,
    method: str = "DOP853",
    max_step_log: float = np.inf,
) -> WeinbergTrajectoryResult:
    """Run the existing SM+Weinberg equations while retaining the trajectory."""

    mu_initial, mu_final = _validate_scales(
        mu_initial_gev,
        mu_final_gev,
    )

    initial = initial.validated()
    y0 = _pack(initial)

    t_eval, exact_save_scales = _prepare_save_scales(
        save_scales_gev,
        mu_initial_gev=mu_initial,
        mu_final_gev=mu_final,
    )

    solution = solve_ivp(
        _beta,
        t_span=(np.log(mu_initial), np.log(mu_final)),
        y0=y0,
        method=method,
        t_eval=t_eval,
        rtol=float(rtol),
        atol=float(atol),
        max_step=float(max_step_log),
    )

    if not solution.success:
        raise RuntimeError(
            "Numerical Weinberg trajectory integration failed: "
            + str(solution.message)
        )

    if exact_save_scales is not None:
        mu_values = exact_save_scales.copy()
    else:
        mu_values = np.asarray(np.exp(solution.t), dtype=float)
        mu_values[0] = mu_initial
        mu_values[-1] = mu_final

    y = np.asarray(solution.y, dtype=float).copy()

    for index in range(y.shape[1]):
        (
            gY,
            g2,
            g3,
            lambdaH,
            ye,
            yu,
            yd,
            c5,
        ) = _unpack(y[:, index])

        c5 = 0.5 * (c5 + c5.T)

        cleaned = SMWeinbergInitialConditions(
            gY=gY,
            g2=g2,
            g3=g3,
            lambdaH=lambdaH,
            ye=ye,
            yu=yu,
            yd=yd,
            K=c5,
        ).validated()

        y[:, index] = _pack(cleaned)

    return WeinbergTrajectoryResult(
        mu_initial_gev=mu_initial,
        mu_final_gev=mu_final,
        t=np.asarray(solution.t, dtype=float),
        y=y,
        mu_gev=mu_values,
        solver_success=bool(solution.success),
        solver_message=str(solution.message),
        nfev=int(solution.nfev),
    )

from Numerical.observables.Neutrinos import numerical_neutrino_mass_matrix as neutrino_mass_matrix
