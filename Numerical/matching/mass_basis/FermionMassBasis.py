"""Heavy fermion mass-basis rotations in the existing source conventions."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from common.T3Model import MIXED, SELF_S1

# Heavy fermion numerical mass eigenbasis.
def positive_takagi(matrix, *, symmetry_rtol=1e-11, symmetry_atol=0.,
                    residual_rtol=1e-10, residual_atol=0.):
    """Takagi congruence for a nonsingular complex symmetric heavy mass.

    The positive eigenspace of the realified Takagi operator is unitary,
    including within exactly degenerate positive singular-value subspaces.
    Unlike phase-fixing arbitrary SVD vectors, it does not assume the
    degenerate block is already diagonal. Returns masses, rotation, residual
    (absolute Frobenius mass residual, in the input units).
    """
    m=np.asarray(matrix,dtype=complex)
    if m.ndim!=2 or m.shape[0]!=m.shape[1] or not len(m) or not np.isfinite(m).all():
        raise ValueError('Expected finite nonempty square Majorana mass matrix')
    scale=float(np.max(np.abs(m)))
    if scale<=0:
        raise ValueError('Heavy Majorana mass matrix is singular')
    if np.max(abs(m-m.T))>symmetry_atol+symmetry_rtol*scale:
        raise ValueError('Majorana mass matrix must be symmetric')
    z=(m/scale+m.T/scale)/2
    n=len(z)
    block=np.block([[z.real,-z.imag],[-z.imag,-z.real]])
    vals,vecs=np.linalg.eigh(block)
    rotation=vecs[:n,-n:]+1j*vecs[n:,-n:]
    diag=rotation.T@z@rotation
    masses=diag.diagonal().real*scale
    residual=float(np.linalg.norm(diag-np.diag(masses/scale))*scale)
    unitary=float(np.linalg.norm(rotation.conj().T@rotation-np.eye(n)))
    singular=np.linalg.svd(z,compute_uv=False)[::-1]
    if (np.min(vals[-n:])<=0 or np.min(masses)<=0 or
            np.min(singular)<=np.finfo(float).eps*n*singular[-1] or
            not np.isfinite(masses).all() or
            residual>residual_atol+residual_rtol*float(np.linalg.norm(z))*scale or
            unitary>max(1e-10,10*residual_rtol) or
            not np.allclose(masses/scale,singular,rtol=residual_rtol,atol=1e-14)):
        raise ValueError('Heavy Majorana Takagi diagonalisation failed or singular')
    return masses,rotation,residual


def diagonalize(model,m,y):
    """M multiplies F^T G Fc, or F^T F/2. Rotate each attached vertex."""
    m=np.asarray(m,dtype=complex)
    y=np.asarray(y,dtype=complex)
    if (m.ndim!=2 or m.shape[0]!=m.shape[1] or not len(m) or
            y.ndim!=3 or y.shape[0] not in (2,3) or y.shape[-1]!=len(m) or
            not np.isfinite(m).all() or not np.isfinite(y).all()):
        raise ValueError('Invalid heavy mass or Yukawa dimensions')
    if model in MIXED:
        masses,left,_=positive_takagi(m)
        right=left
    else:
        u,_,vh = np.linalg.svd(m)
        left,right = u.conj(),vh.conj().T
        masses=(left.T@m@right).diagonal().real.copy()
    diag = left.T@m@right
    residual = np.linalg.norm(diag-np.diag(masses))/max(np.linalg.norm(m),1.e-100)
    if (np.min(masses)<=0 or residual>1e-10 or
            any(np.linalg.norm(r.conj().T@r-np.eye(len(m)))>1e-9 for r in (left,right))):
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

    matrix=np.asarray(state.MF,dtype=complex)
    if matrix.shape!=(3,3):
        raise ValueError("MF must be a 3x3 matrix.")
    masses,rotation,residual=positive_takagi(
        matrix,symmetry_rtol=1e-12,symmetry_atol=symmetry_atol,
        residual_rtol=residual_rtol,residual_atol=residual_atol)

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
