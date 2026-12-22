from __future__ import annotations

"""Shared sparse quartic-tensor bookkeeping for portal recoupling derivations.

The tensors represented here use sorted zero-based real-scalar index tuples and
the fully symmetric convention

    V4 = (1/4!) lambda_abcd phi_a phi_b phi_c phi_d.

This module contains only generic tensor bookkeeping. It does not define any
portal operator basis, SU(2) generator, gauge normalization, or recoupling
coefficient.
"""

from collections import Counter
from itertools import combinations_with_replacement
from math import factorial

import sympy as sp

from RGE.running.intermediate.tensors.QuarticTensorAdapter import SparseQuarticTensor


def tensor_from_polynomial(expr, variables):
    """Convert a quartic polynomial into a sparse fully symmetric tensor."""
    poly = sp.Poly(sp.expand(expr), *variables)
    entries = {}

    for powers, coefficient in poly.terms():
        if sum(powers) != 4:
            continue

        key = []
        multiplicity = 1
        for index, power in enumerate(powers):
            key.extend([index] * power)
            multiplicity *= factorial(power)

        value = sp.simplify(coefficient * multiplicity)
        if value != 0:
            entries[tuple(sorted(key))] = value

    return entries


def tensor_get(tensor, a, b, c, d):
    """Read one component of a fully symmetric sparse quartic tensor."""
    return tensor.get(tuple(sorted((a, b, c, d))), sp.S.Zero)


def ordered_weight(key):
    """Number of ordered index tuples represented by one sorted quartic key."""
    counts = Counter(key)
    value = factorial(4)
    for count in counts.values():
        value //= factorial(count)
    return value


def tensor_inner(left, right):
    """Hermitian inner product over all ordered quartic-index tuples."""
    return sp.simplify(sum(
        ordered_weight(key)
        * sp.conjugate(left.get(key, 0))
        * right.get(key, 0)
        for key in set(left) | set(right)
    ))


def pair_maps(tensor, dimension):
    """Precompute two-index slices used in scalar-loop quartic contractions."""
    maps = {}

    for a in range(dimension):
        for b in range(a, dimension):
            vector = {}
            for e in range(dimension):
                for f in range(dimension):
                    value = tensor_get(tensor, a, b, e, f)
                    if value != 0:
                        vector[(e, f)] = value
            maps[(a, b)] = vector

    return maps


def sparse_dot(left, right):
    """Sparse bilinear contraction without complex conjugation."""
    if len(left) > len(right):
        left, right = right, left

    return sp.simplify(sum(
        value * right.get(key, 0)
        for key, value in left.items()
    ))


def restrict_sector(
    tensor,
    groups,
    required,
    *,
    reject_unassigned: bool = False,
):
    """Keep entries with the requested number of real legs in each field group."""
    out = {}

    for key, value in tensor.items():
        counts = {name: 0 for name in groups}
        valid = True

        for index in key:
            found = False
            for name, indices in groups.items():
                if index in indices:
                    counts[name] += 1
                    found = True
                    break

            if reject_unassigned and not found:
                valid = False
                break

        if valid and counts == required:
            out[key] = value

    return out


# Typed adapters for the one-based Matchete tensor convention.
def basis_tensor(
    full: SparseQuarticTensor,
    coupling_name: str,
    *,
    identify_conjugate: bool,
) -> SparseQuarticTensor:
    """Extract the coefficient tensor of one coupling from the full tensor.
    So if we have Lambda_abcd = Lambda_a T^a + Lambda_b T_b
    if we do basistensor(...,"lambda_a"), we get T^a"""
    symbol = sp.Symbol(coupling_name)
    conjugate = sp.conjugate(symbol)

    entries: dict[tuple[int, int, int, int], sp.Expr] = {}
    for key, raw in full.nonzero_items():
        expr = sp.expand(raw)
        if identify_conjugate:
            expr = sp.expand(expr.xreplace({conjugate: symbol}))
        coefficient = sp.simplify(expr.coeff(symbol))
        if coefficient != 0:
            entries[key] = coefficient

    return SparseQuarticTensor(entries)


def scalar_dimension(full: SparseQuarticTensor) -> int:
    """get number of real scalars in tensor"""
    return max((max(key) for key in full.entries), default=0)


def tensor_inner_product(
    left: SparseQuarticTensor,
    right: SparseQuarticTensor,
) -> sp.Expr:
    """Defines inner product, <A,B> = sum_abcd A*_abcd B_abcd."""
    return tensor_inner(left.entries, right.entries)


def cross_component(
    t3: SparseQuarticTensor,
    other: SparseQuarticTensor,
    a: int,
    b: int,
    c: int,
    d: int,
    scalar_dimension_value: int,
) -> sp.Expr:
    """
    We sum over (ab)(cd), (ac)(bd), (ad)(bc), summing our internal scalar indices
    This gives us, lambdaT3*lambdaX(T^T3 T^X + T^X T^T3) for each of the pairing (..)(..)
    We get this from expanding lambda*lambda
    Then we can get our coefficient of it
    This is for the RGE of the quartics themselves"""
    total = sp.S.Zero

    pairings = (
        ((a, b), (c, d)),
        ((a, c), (b, d)),
        ((a, d), (b, c)),
    )

    for (p, q), (r, s) in pairings:
        for e in range(1, scalar_dimension_value + 1):
            for f in range(1, scalar_dimension_value + 1):
                total += (
                    t3[p, q, e, f] * other[e, f, r, s]
                    + other[p, q, e, f] * t3[e, f, r, s]
                )

    return sp.simplify(total)


def build_cross_tensor(
    t3: SparseQuarticTensor,
    other: SparseQuarticTensor,
    scalar_dimension_value: int,
) -> SparseQuarticTensor:
    """Build the complete symmetric lambdaT3*X scalar-loop tensor."""
    entries: dict[tuple[int, int, int, int], sp.Expr] = {}

    for key in combinations_with_replacement(
        range(1, scalar_dimension_value + 1),
        4,
    ):
        value = cross_component(
            t3,
            other,
            *key,
            scalar_dimension_value,
        )
        if value != 0:
            entries[key] = value

    return SparseQuarticTensor(entries)


def project_onto_direction(
    generated: SparseQuarticTensor,
    target: SparseQuarticTensor,
) -> tuple[sp.Expr, SparseQuarticTensor, sp.Expr]:
    """We project our tensor onto our target tensor
    c = <T,G>/<T,T>
    We get residuals R=G-cT
    Where if R=0, G=ct and is directly proportional
    If not, then our group factor isnt there, and so we just return the residue
    """
    norm = sp.simplify(tensor_inner_product(target, target))
    if norm == 0:
        raise ValueError("target quartic tensor has zero norm.")

    coefficient = sp.simplify(
        tensor_inner_product(target, generated) / norm
    )

    residual_entries: dict[tuple[int, int, int, int], sp.Expr] = {}
    for key in set(generated.entries) | set(target.entries):
        residual = sp.simplify(
            generated[key] - coefficient * target[key]
        )
        if residual != 0:
            residual_entries[key] = residual

    return coefficient, SparseQuarticTensor(residual_entries), norm
