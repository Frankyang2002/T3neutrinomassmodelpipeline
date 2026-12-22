"""Heavy fermion mass-basis rotations in the existing source conventions."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from common.T3Model import MIXED, SELF_S1

# Heavy fermion numerical mass eigenbasis.
def diagonalize(model,m,y):
    """M multiplies F^T G Fc, or F^T F/2. Rotate each attached vertex."""
    if model in MIXED:
        if not np.allclose(m,m.T,rtol=1e-11,atol=1e-12):
            raise ValueError('Majorana mass matrix must be symmetric')
        k = len(m)
        block = np.block([[m.real,-m.imag],[-m.imag,-m.real]])
        _,v = np.linalg.eigh(block)
        left = right = v[:k,-k:]+1j*v[k:,-k:]
    else:
        u,_,vh = np.linalg.svd(m)
        left,right = u.conj(),vh.conj().T
    diag = left.T@m@right
    masses = diag.diagonal().real.copy()
    residual = np.linalg.norm(diag-np.diag(masses))/max(np.linalg.norm(m),1.e-100)
    if (np.min(masses)<=0 or residual>1e-10 or
            np.linalg.norm(left.conj().T@left-np.eye(len(m)))>1e-9):
        raise ValueError('Heavy mass diagonalisation failed or singular')
    rotations = [left,right]
    if len(y)==3:
        rotations.append(left if model in SELF_S1 else right)
    return masses,np.stack([a@r for a,r in zip(y,rotations)]),float(residual)

# Checked heavy-flavour rotations for the 3x3 explicit source convention.
from Numerical.State import T3UVState

@dataclass(frozen=True)
class HeavyMassBasisData:
    """Heavy masses and Yukawas expressed in the validated mass basis."""

    masses_gev: np.ndarray
    y1: np.ndarray
    y2: np.ndarray
    rotation: np.ndarray
    takagi_residual: float
    right_rotation: np.ndarray | None = None
    basis_residual: float = 0.0


def _already_diagonal_positive(
    matrix: np.ndarray,
    *,
    offdiagonal_atol: float,
    imaginary_atol: float,
) -> np.ndarray | None:
    """Return positive real diagonal entries when no basis change is needed."""

    diagonal_matrix = np.diag(np.diag(matrix))

    if not np.allclose(
        matrix,
        diagonal_matrix,
        rtol=0.0,
        atol=float(offdiagonal_atol),
    ):
        return None

    diagonal = np.diag(matrix)

    if not np.allclose(
        diagonal.imag,
        0.0,
        rtol=0.0,
        atol=float(imaginary_atol),
    ):
        return None

    masses = np.asarray(diagonal.real, dtype=float)

    if not np.all(np.isfinite(masses)):
        raise ValueError("Heavy-fermion masses must be finite.")

    if np.any(masses <= 0.0):
        return None

    return masses


def _majorana_takagi_mass_basis(
    state: T3UVState,
    *,
    symmetry_atol: float,
    residual_rtol: float,
    residual_atol: float,
) -> HeavyMassBasisData:
    """Takagi-diagonalize Majorana MF and rotate the heavy Yukawa index."""

    matrix = np.asarray(state.MF, dtype=complex)

    if matrix.shape != (3, 3):
        raise ValueError("MF must be a 3x3 matrix.")

    if not np.all(np.isfinite(matrix.real)) or not np.all(
        np.isfinite(matrix.imag)
    ):
        raise ValueError("MF must contain only finite entries.")

    scale = max(1.0, float(np.linalg.norm(matrix, ord=2)))
    symmetry_tolerance = max(
        float(symmetry_atol),
        1.0e-12 * scale,
    )

    if not np.allclose(
        matrix,
        matrix.T,
        rtol=0.0,
        atol=symmetry_tolerance,
    ):
        raise ValueError(
            "Majorana MF must be complex symmetric before Takagi "
            "diagonalization."
        )

    matrix = 0.5 * (matrix + matrix.T)

    _, _, vh = np.linalg.svd(matrix)
    rotation = vh.conj().T

    takagi_matrix = rotation.T @ matrix @ rotation
    diagonal = np.diag(takagi_matrix)

    phase = np.ones(3, dtype=complex)
    nonzero = np.abs(diagonal) > max(float(residual_atol), 1.0e-30)
    phase[nonzero] = np.exp(-0.5j * np.angle(diagonal[nonzero]))
    rotation = rotation @ np.diag(phase)

    takagi_matrix = rotation.T @ matrix @ rotation

    masses = np.asarray(np.real(np.diag(takagi_matrix)), dtype=float)
    order = np.argsort(masses)
    rotation = rotation[:, order]
    takagi_matrix = rotation.T @ matrix @ rotation
    masses = np.asarray(np.real(np.diag(takagi_matrix)), dtype=float)

    offdiagonal = takagi_matrix - np.diag(np.diag(takagi_matrix))
    imaginary_diagonal = np.imag(np.diag(takagi_matrix))

    residual = max(
        float(np.linalg.norm(offdiagonal, ord="fro")),
        float(np.linalg.norm(imaginary_diagonal)),
    )

    allowed = float(residual_atol) + float(residual_rtol) * max(
        1.0,
        float(np.linalg.norm(matrix, ord="fro")),
    )

    if residual > allowed:
        raise RuntimeError(
            "Takagi diagonalization of Majorana MF did not reach the "
            f"requested residual tolerance: residual={residual:.6e}, "
            f"allowed={allowed:.6e}. Near-degenerate heavy masses may require "
            "a dedicated degenerate-subspace treatment."
        )

    if not np.all(np.isfinite(masses)):
        raise ValueError("Takagi heavy masses must be finite.")

    negative_tolerance = float(residual_atol) + float(residual_rtol) * max(
        1.0,
        float(np.max(np.abs(masses))),
    )
    if np.any(masses < -negative_tolerance):
        raise RuntimeError(
            "Takagi diagonalization produced a negative heavy mass beyond "
            "numerical tolerance."
        )
    masses = np.maximum(masses, 0.0)

    if np.any(masses <= 0.0):
        raise ValueError(
            "Final-C5 numerical evaluation requires strictly positive "
            "Majorana heavy masses."
        )

    y1 = np.asarray(state.y1, dtype=complex) @ rotation
    y2 = np.asarray(state.y2, dtype=complex) @ rotation

    return HeavyMassBasisData(
        masses_gev=masses.copy(),
        y1=y1.copy(),
        y2=y2.copy(),
        rotation=rotation.copy(),
        takagi_residual=residual,
    )


def vectorlike_svd_mass_basis(
    matrix: np.ndarray,
    y1: np.ndarray,
    y2: np.ndarray,
    *,
    residual_rtol: float = 1.0e-12,
    residual_atol: float = 1.0e-12,
) -> HeavyMassBasisData:
    """Diagonalize the Weyl bilinear F^T MF Fc and rotate its Yukawa indices."""

    matrix = np.asarray(matrix, dtype=complex)

    if matrix.shape != (3, 3):
        raise ValueError("MF must be a 3x3 matrix.")

    if not np.all(np.isfinite(matrix.real)) or not np.all(
        np.isfinite(matrix.imag)
    ):
        raise ValueError("MF must contain only finite entries.")

    left_rotation, singular_values, vh = np.linalg.svd(matrix)
    right_rotation = vh.conj().T

    order = np.argsort(singular_values)
    masses = np.asarray(singular_values[order], dtype=float)
    left_rotation = left_rotation[:, order]
    right_rotation = right_rotation[:, order]

    diagonalized = left_rotation.conj().T @ matrix @ right_rotation
    target = np.diag(masses)

    mass_residual = float(np.linalg.norm(diagonalized - target, ord="fro"))
    identity = np.eye(3, dtype=complex)
    left_unitarity_residual = float(
        np.linalg.norm(
            left_rotation.conj().T @ left_rotation - identity,
            ord="fro",
        )
    )
    right_unitarity_residual = float(
        np.linalg.norm(
            right_rotation.conj().T @ right_rotation - identity,
            ord="fro",
        )
    )
    residual = max(
        mass_residual,
        left_unitarity_residual,
        right_unitarity_residual,
    )

    mass_allowed = float(residual_atol) + float(residual_rtol) * max(
        1.0,
        float(np.linalg.norm(matrix, ord="fro")),
    )
    unitarity_allowed = float(residual_atol) + float(residual_rtol)

    if mass_residual > mass_allowed:
        raise RuntimeError(
            "SVD diagonalization of vectorlike MF did not reach the requested "
            f"mass residual tolerance: residual={mass_residual:.6e}, "
            f"allowed={mass_allowed:.6e}."
        )

    if left_unitarity_residual > unitarity_allowed:
        raise RuntimeError(
            "Left SVD rotation is not unitary within tolerance: "
            f"residual={left_unitarity_residual:.6e}, "
            f"allowed={unitarity_allowed:.6e}."
        )

    if right_unitarity_residual > unitarity_allowed:
        raise RuntimeError(
            "Right SVD rotation is not unitary within tolerance: "
            f"residual={right_unitarity_residual:.6e}, "
            f"allowed={unitarity_allowed:.6e}."
        )

    if not np.all(np.isfinite(masses)):
        raise ValueError("SVD heavy masses must be finite.")

    if np.any(masses <= 0.0):
        raise ValueError(
            "Final-C5 numerical evaluation requires strictly positive "
            "vectorlike heavy masses."
        )

    # For MF = U D V†, F = U* F_mass and Fc = V Fc_mass.
    y1 = np.asarray(y1, dtype=complex) @ left_rotation.conj()
    y2 = np.asarray(y2, dtype=complex) @ right_rotation

    return HeavyMassBasisData(
        masses_gev=masses.copy(),
        y1=y1.copy(),
        y2=y2.copy(),
        rotation=left_rotation.copy(),
        takagi_residual=0.0,
        right_rotation=right_rotation.copy(),
        basis_residual=residual,
    )


def _heavy_mass_basis_data(
    state: T3UVState,
    *,
    offdiagonal_atol: float,
    imaginary_atol: float,
    takagi_residual_rtol: float,
    takagi_residual_atol: float,
) -> HeavyMassBasisData:
    """Return heavy masses and Yukawas in the basis expected by final C5."""

    matrix = np.asarray(state.MF, dtype=complex)

    if matrix.shape != (3, 3):
        raise ValueError("MF must be a 3x3 matrix.")

    diagonal_positive = _already_diagonal_positive(
        matrix,
        offdiagonal_atol=offdiagonal_atol,
        imaginary_atol=imaginary_atol,
    )

    if diagonal_positive is not None:
        identity = np.eye(3, dtype=complex)
        return HeavyMassBasisData(
            masses_gev=diagonal_positive.copy(),
            y1=np.asarray(state.y1, dtype=complex).copy(),
            y2=np.asarray(state.y2, dtype=complex).copy(),
            rotation=identity,
            takagi_residual=0.0,
        )

    if state.representation.majorana_fermion:
        return _majorana_takagi_mass_basis(
            state,
            symmetry_atol=offdiagonal_atol,
            residual_rtol=takagi_residual_rtol,
            residual_atol=takagi_residual_atol,
        )

    return vectorlike_svd_mass_basis(
        matrix, state.y1, state.y2,
        residual_rtol=takagi_residual_rtol,
        residual_atol=takagi_residual_atol,
    )
