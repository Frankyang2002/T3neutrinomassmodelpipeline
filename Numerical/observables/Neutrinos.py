from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import json

import numpy as np


GEV_TO_EV = 1.0e9


@dataclass(frozen=True)
class NeutrinoObservables:
    masses_ev: np.ndarray
    delta_m21_sq_ev2: float
    delta_m31_sq_ev2: float
    pmns_abs: np.ndarray
    takagi_residual: float
    delta_m32_sq_ev2: float = 0.0
    ordering: str = "NO"


def takagi_factorization(
    mass_matrix: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, float]:
    r"""
    Takagi-factorize a complex symmetric Majorana mass matrix.

    Returns U, masses, residual such that

        U.T @ M @ U ~= diag(masses),

    with non-negative masses sorted from smallest to largest.

    Writing M = A + i B and u = x + i y, the Takagi equation

        M u = sigma u*

    is equivalent to the real symmetric eigenproblem

        [[ A, -B],
         [-B, -A]] [x, y]^T = sigma [x, y]^T.

    Solving this problem directly avoids arbitrary singular-vector rotations
    in degenerate or nearly-degenerate singular-value subspaces.
    """

    M = np.asarray(mass_matrix, dtype=complex)

    if M.shape != (3, 3):
        raise ValueError("Neutrino mass matrix must be 3x3.")

    if not np.allclose(M, M.T, rtol=1e-9, atol=1e-18):
        raise ValueError("Neutrino mass matrix must be symmetric.")

    M = 0.5 * (M + M.T)

    A = M.real
    B = M.imag

    realified = np.block(
        [
            [A, -B],
            [-B, -A],
        ]
    )
    realified = 0.5 * (realified + realified.T)

    _, eigenvectors = np.linalg.eigh(realified)

    # eigh returns ascending eigenvalues, in +/- pairs.
    vectors = eigenvectors[:, -3:]
    U = vectors[:3, :] + 1j * vectors[3:, :]

    norms = np.linalg.norm(U, axis=0)
    if np.any(norms <= 0.0):
        raise RuntimeError("Takagi factorization produced a zero eigenvector.")
    U = U / norms

    # In a multidimensional null space, real orthogonality does not imply
    # complex orthogonality. Preserve heavy directions first, then complete
    # their orthogonal complement before fixing the Majorana phases.
    if np.linalg.norm(U.conj().T @ U - np.eye(3)) > 1e-12:
        q, _ = np.linalg.qr(U[:, ::-1])
        U = q[:, ::-1].copy()

    diagonalized = U.T @ M @ U
    for i in range(3):
        value = diagonalized[i, i]
        if abs(value) > 0.0:
            U[:, i] *= np.exp(-0.5j * np.angle(value))

    diagonalized = U.T @ M @ U
    masses = np.abs(np.diag(diagonalized))

    order = np.argsort(masses)
    masses = masses[order]
    U = U[:, order]

    diagonalized = diagonalized[np.ix_(order, order)]
    target = np.diag(masses)

    scale = max(np.linalg.norm(M), 1.0e-30)
    residual = float(np.linalg.norm(diagonalized - target) / scale)

    return U, masses, residual

def _label_mass_eigenstates(
    U: np.ndarray,
    masses: np.ndarray,
    ordering: str,
) -> tuple[np.ndarray, np.ndarray]:
    """Relabel Takagi states into the conventional (m1, m2, m3) order."""

    ordering = ordering.upper()

    if ordering == "NO":
        return U, masses

    if ordering == "IO":
        # Takagi returns ascending masses [m3, m1, m2] for IO.
        # Relabel both masses and PMNS columns to [m1, m2, m3].
        relabel = np.array([1, 2, 0], dtype=int)
        return U[:, relabel], masses[relabel]

    raise ValueError("ordering must be 'NO' or 'IO'")


def calculate_neutrino_observables(
    mass_matrix_gev: np.ndarray,
    ordering: str = "AUTO",
) -> NeutrinoObservables:
    """Return masses, mass splittings and |PMNS| from m_nu."""

    U, masses_gev, residual = takagi_factorization(
        mass_matrix_gev
    )

    if ordering.upper() == "AUTO":
        low_gap = masses_gev[1] ** 2 - masses_gev[0] ** 2
        high_gap = masses_gev[2] ** 2 - masses_gev[1] ** 2
        ordering = "NO" if low_gap < high_gap else "IO"

    U, masses_gev = _label_mass_eigenstates(
        U,
        masses_gev,
        ordering,
    )

    masses_ev = masses_gev * GEV_TO_EV

    delta_m21_sq = float(
        masses_ev[1] ** 2 - masses_ev[0] ** 2
    )
    delta_m31_sq = float(
        masses_ev[2] ** 2 - masses_ev[0] ** 2
    )
    delta_m32_sq = float(
        masses_ev[2] ** 2 - masses_ev[1] ** 2
    )

    return NeutrinoObservables(
        masses_ev=masses_ev,
        delta_m21_sq_ev2=delta_m21_sq,
        delta_m31_sq_ev2=delta_m31_sq,
        pmns_abs=np.abs(U),
        takagi_residual=residual,
        delta_m32_sq_ev2=delta_m32_sq,
        ordering=ordering.upper(),
    )


def numerical_neutrino_mass_matrix(
    c5_matrix,
    *,
    vev_gev: float = 246.22,
):
    """Return numerical m_nu = -(v^2/2) C5 in the project convention."""

    import numpy as np

    c5 = np.asarray(c5_matrix, dtype=complex)

    if c5.shape != (3, 3):
        raise ValueError("C5 must be a 3x3 matrix.")

    vev = float(vev_gev)
    if not np.isfinite(vev) or vev <= 0.0:
        raise ValueError("vev_gev must be finite and positive.")

    return -(vev**2 / 2.0) * c5


def charged_lepton_mass_basis_matrix(
    mass_matrix_gev: np.ndarray,
    ye: np.ndarray,
) -> np.ndarray:
    """Rotate a Majorana neutrino mass matrix to the charged-lepton mass basis."""

    mass_matrix = np.asarray(mass_matrix_gev, dtype=complex)
    ye = np.asarray(ye, dtype=complex)

    if mass_matrix.shape != (3, 3):
        raise ValueError("mass_matrix_gev must be a 3x3 matrix.")
    if ye.shape != (3, 3):
        raise ValueError("ye must be a 3x3 matrix.")

    left, singular_values, _ = np.linalg.svd(ye)
    order = np.argsort(singular_values)
    left = left[:, order]

    rotated = left.T @ mass_matrix @ left
    return 0.5 * (rotated + rotated.T)


from typing import Protocol
class _RunningPoint(Protocol):
    mu_gev: float
    ye: np.ndarray
    c5: np.ndarray


class _Trajectory(Protocol):
    @property
    def n_points(self) -> int: ...

    def point_at_index(self, index: int) -> _RunningPoint: ...


@dataclass(frozen=True)
class ScaleDependentNeutrinoPoint:
    """Neutrino mass matrix and observables at one physical scale."""

    mu_gev: float
    c5: np.ndarray
    mass_matrix_gev: np.ndarray
    observables: NeutrinoObservables


def neutrino_mass_from_c5(
    c5: np.ndarray,
    *,
    vev_gev: float = 246.22,
) -> np.ndarray:
    """Compatibility-named physics wrapper for C5 -> m_nu."""

    return numerical_neutrino_mass_matrix(
        c5,
        vev_gev=vev_gev,
    )


def scale_dependent_neutrino_observables(
    trajectory: _Trajectory,
    *,
    vev_gev: float = 246.22,
    ordering: str = "AUTO",
    max_takagi_residual: float = 1.0e-7,
) -> tuple[ScaleDependentNeutrinoPoint, ...]:
    """Evaluate m_nu(mu) and Takagi observables at every saved scale."""

    points: list[ScaleDependentNeutrinoPoint] = []

    for index in range(trajectory.n_points):
        running = trajectory.point_at_index(index)

        mass_matrix = neutrino_mass_from_c5(
            running.c5,
            vev_gev=vev_gev,
        )

        mass_matrix_flavor = charged_lepton_mass_basis_matrix(
            mass_matrix,
            running.ye,
        )

        observables = calculate_neutrino_observables(
            mass_matrix_flavor,
            ordering=ordering,
        )

        if observables.takagi_residual > max_takagi_residual:
            raise RuntimeError(
                "Takagi decomposition residual is too large at "
                f"mu={running.mu_gev} GeV: "
                f"{observables.takagi_residual}"
            )

        points.append(
            ScaleDependentNeutrinoPoint(
                mu_gev=running.mu_gev,
                c5=running.c5.copy(),
                mass_matrix_gev=mass_matrix,
                observables=observables,
            )
        )

    return tuple(points)


def _complex_matrix_from_file(path: Path) -> np.ndarray:
    payload = json.loads(
        Path(path).read_text(encoding="utf-8")
    )

    real = np.asarray(payload["real"], dtype=float)
    imag = np.asarray(payload["imag"], dtype=float)

    return real + 1j * imag

def run_neutrino_observables_stage(
    mass_matrix_path: Path,
    output_dir: Path,
    ordering: str = "AUTO",
) -> dict:
    """Read the low-scale mass matrix and save neutrino observables."""

    mass_matrix = _complex_matrix_from_file(
        mass_matrix_path
    )

    observables = calculate_neutrino_observables(
        mass_matrix,
        ordering=ordering,
    )

    if observables.takagi_residual > 1.0e-7:
        raise RuntimeError(
            "Takagi decomposition residual is too large: "
            f"{observables.takagi_residual}"
        )

    output_dir = Path(output_dir)
    data_dir = output_dir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    output_path = data_dir / "neutrino_observables.json"

    payload = {
        "NeutrinoObservableStatus": "Success",
        "Ordering": observables.ordering,
        "MassesEV": observables.masses_ev.tolist(),
        "DeltaM21SqEV2": observables.delta_m21_sq_ev2,
        "DeltaM31SqEV2": observables.delta_m31_sq_ev2,
        "DeltaM32SqEV2": observables.delta_m32_sq_ev2,
        "PMNSAbs": observables.pmns_abs.tolist(),
        "TakagiResidual": observables.takagi_residual,
    }

    output_path.write_text(
        json.dumps(payload, indent=2),
        encoding="utf-8",
    )

    return {
        "NeutrinoObservableStatus": "Success",
        "NeutrinoObservablesFile": output_path.relative_to(output_dir).as_posix(),
        **payload,
    }

