"""Scale checks and sampling shared by the UV and scalar EFT runners."""
import numpy as np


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
