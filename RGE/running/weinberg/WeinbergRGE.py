"""SMEFT Weinberg-operator beta functions.

This module defines the one-loop RGE model for the final SM + Weinberg EFT.
It contains beta-function algebra only. Numerical state packing, ODE integration,
trajectory storage, and benchmark substitution live under ``Numerical/``.

Project convention:
    L_EFT contains (1/2) C5 O5 + h.c.
    m_nu = -(v^2/2) C5.
    The left-handed lepton index is the row index of the Dirac Yukawa Ye.
    For L = V L', Ye' = V† Ye and C5' = V^T C5 V.
"""

from __future__ import annotations

import numpy as np
import sympy as sp


g2 = sp.Symbol("g2")
lambdaH = sp.Symbol("lambdaH")
LOOP_FACTOR = 16.0 * np.pi**2


def symbolic_complex_matrix(prefix: str, rows: int, cols: int) -> sp.Matrix:
    """Return a symbolic complex matrix with independent named entries."""
    return sp.Matrix(
        rows,
        cols,
        lambda i, j: sp.Symbol(f"{prefix}{i + 1}{j + 1}"),
    )


def symbolic_symmetric_matrix(prefix: str, size: int) -> sp.Matrix:
    """Return a symbolic symmetric matrix."""
    entries: dict[tuple[int, int], sp.Symbol] = {}
    for i in range(size):
        for j in range(i, size):
            entries[(i, j)] = sp.Symbol(f"{prefix}{i + 1}{j + 1}")
    return sp.Matrix(
        size,
        size,
        lambda i, j: entries[(min(i, j), max(i, j))],
    )


def dagger(matrix: sp.MatrixBase) -> sp.Matrix:
    return sp.conjugate(matrix.T)


def yukawa_trace(
    Ye: sp.MatrixBase,
    Yu: sp.MatrixBase,
    Yd: sp.MatrixBase,
) -> sp.Expr:
    """Return Tr(Ye Ye† + 3 Yu Yu† + 3 Yd Yd†)."""
    return sp.expand(
        sp.trace(Ye * dagger(Ye))
        + 3 * sp.trace(Yu * dagger(Yu))
        + 3 * sp.trace(Yd * dagger(Yd))
    )


def beta_weinberg_matrix(
    K: sp.MatrixBase,
    Ye: sp.MatrixBase,
    Yu: sp.MatrixBase,
    Yd: sp.MatrixBase,
    *,
    higgs_quartic: sp.Expr = lambdaH,
    weak_coupling: sp.Expr = g2,
    expand_result: bool = True,
) -> sp.Matrix:
    """Return 16 pi^2 beta_K for the full three-generation SMEFT."""

    if K.rows != K.cols:
        raise ValueError("K must be square.")

    n = K.rows
    for name, matrix in (("Ye", Ye), ("Yu", Yu), ("Yd", Yd)):
        if matrix.rows != n or matrix.cols != n:
            raise ValueError(f"{name} must be {n}x{n} to match K.")

    T = yukawa_trace(Ye, Yu, Yd)
    YeYeDag = Ye * dagger(Ye)

    beta = (
        (2 * higgs_quartic - 3 * weak_coupling**2 + 2 * T) * K
        - sp.Rational(3, 2)
        * (YeYeDag.T * K + K * YeYeDag)
    )

    if expand_result:
        return beta.applyfunc(sp.expand)
    return beta


def one_generation_reduction() -> sp.Expr:
    """Return the one-generation beta_K/K reduction."""
    kappa = sp.Symbol("kappa")
    ye, yu, yd = sp.symbols("ye yu yd")
    K = sp.Matrix([[kappa]])
    Ye = sp.Matrix([[ye]])
    Yu = sp.Matrix([[yu]])
    Yd = sp.Matrix([[yd]])
    beta = beta_weinberg_matrix(K, Ye, Yu, Yd)[0, 0]
    return sp.factor(sp.simplify(beta / kappa))


# The numerical expression is shared with the compact numerical engine.
from Numerical.running.SMEFT import sm_weinberg_beta
