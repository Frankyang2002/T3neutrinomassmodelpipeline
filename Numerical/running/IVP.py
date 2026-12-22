"""Shared log-scale IVP and scale validation; caller supplies physical RHS."""
from __future__ import annotations

# Common IVP backend
# Single numerical IVP backend; RHS functions use t = ln(mu/GeV).
#
# The caller supplies its physical beta function including the loop factor.
# The caller owns matching, numerical output grids, dtype and solver failure policy.
import numpy as np
from scipy.integrate import solve_ivp as _scipy_solve_ivp


def integrate_log_ivp(fun, t_span, y0, **options):
    """Integrate an arbitrary renormalisable or Wilson state on a log-scale interval.

    Do not rescale beta functions, project mass matrices or alter solver tolerances.
    Both upward reference evolution and downward EFT evolution are supported.
    """
    span = np.asarray(t_span, dtype=float)
    if span.shape != (2,) or not np.isfinite(span).all():
        raise ValueError("Expected two finite logarithmic scales")
    return _scipy_solve_ivp(fun, t_span, y0, **options)


def _validate_scales(mu_initial_gev: float, mu_final_gev: float) -> tuple[float, float]:
    mu_initial = float(mu_initial_gev)
    mu_final = float(mu_final_gev)

    if not np.isfinite(mu_initial) or not np.isfinite(mu_final):
        raise ValueError("RGE scales must be finite.")

    if mu_initial <= 0.0 or mu_final <= 0.0:
        raise ValueError("RGE scales must be positive.")

    if mu_initial == mu_final:
        raise ValueError("Initial and final RGE scales must be different.")

    return mu_initial, mu_final


def _log_save_scales(
    mu_initial_gev: float,
    mu_final_gev: float,
    n_points: int,
) -> np.ndarray:
    count = int(n_points)
    if count < 2:
        raise ValueError("n_scale_points must be at least 2.")

    mu_initial = float(mu_initial_gev)
    mu_final = float(mu_final_gev)

    if (
        not np.isfinite(mu_initial)
        or not np.isfinite(mu_final)
        or mu_initial <= 0.0
        or mu_final <= 0.0
    ):
        raise ValueError("Trajectory scales must be finite and positive.")

    return np.geomspace(mu_initial, mu_final, count)
