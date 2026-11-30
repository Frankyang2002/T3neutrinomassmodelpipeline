"""Finite gauge LLSS matching in the native real scalar coordinates."""

from __future__ import annotations

import numpy as np

from Numerical.running.All16ConditionalFullWilsonTrial import original_scalar_generators
from Numerical.running.Aminus4EFT1Couplings import su2_generators
from RGE.running.intermediate.GeneralEFT1SevenTermFlow import gauge_ward_residual
from RGE.running.intermediate.GeneralEFT1SixTermReferenceCandidate import Couplings, six_term_beta_total
from scripts.CheckT3All16LLSSQuartic import native_two_yukawa, sum_heavy
from scripts.CheckT3All16SignedBaselinePortal import (
    HBAR, MASSES, MU_F, REPRESENTATIONS, TOL, insist, original_basis, relative,
)
from scripts.RunT3All16GeneralFixedOrder import numerator


def neutral_reflection(model, name, size):
    """Conjugate the neutral complex scalar, keeping its native CG indices."""
    alpha = int(model.split("_")[1])
    d1, d2, _ = REPRESENTATIONS[model[0]]
    start, stop = (0, 2*d1) if name == "y1Conj" else (2*d1, 2*(d1+d2))
    insist((name, alpha) in {("y1Conj", 0), ("y2Conj", -2)} and stop <= size,
           f"{model}: invalid conjugate scalar channel {name}")
    signs = np.ones(size)
    signs[start+1:stop:2] = -1
    return np.diag(signs)


def finite_gauge_boundary(model, grouped, cgs, y, values, base_tree, tree, sm, *, masses=MASSES, mu_f=MU_F):
    """Compare the archived hard gauge terms with the UV–EFT1 beta difference.

    The gauge loops have exactly two UV Yukawa insertions. At leading power
    the hard loop is independent of the light scalar masses. Conjugating a
    neutral scalar is a symmetry of the gauge kinetic sector and transports
    the full Laurent coefficient, including the scale-independent part.
    """
    extra_name, = set(values) - set(y) or (None,)
    size = tree.shape[-1]
    pure = reflected = None
    if extra_name:
        pure = {**y, extra_name.removesuffix("Conj"): values[extra_name]}
        reflected = neutral_reflection(model, extra_name, size)
        pure_tree, _ = numerator(model, pure, masses=masses)
        tree_check = relative(tree, base_tree + reflected @ pure_tree @ reflected)

    scalar_generators = original_scalar_generators(model)
    fermion_generators = {
        "SU2": tuple(np.kron(np.eye(3), t) for t in su2_generators(2)),
        "U1": (-0.5*np.eye(6),),
    }
    zero_y = np.zeros((6, 6, size))
    zero_q = np.zeros((size,)*4)
    reports = {}
    total = np.zeros_like(tree[0])
    inverse = 1/masses
    log_weights = 2*np.log(mu_f/masses)
    tree_norm = max(np.linalg.norm(sum_heavy(inverse, tree)), 1e-120)
    for symbol, native_symbol, group, casimir in (
        ("g2", "gL", "SU2", 3/4),
        ("gY", "gY", "U1", 1/4),
    ):
        pairs = tuple((t, theta[4:, 4:]) for t, theta in zip(
            fermion_generators[group], scalar_generators[group], strict=True))
        inp = Couplings(zero_y, zero_q, ((1., pairs),))

        def pole_from_betas(tree_component):
            # -3(C_L+C_F) from each Yukawa and -6 C_F from M_F.
            return np.stack([
                (six_term_beta_total(c, inp) + 6*casimir*c)/2 for c in tree_component
            ])

        rows = grouped.get(native_symbol, ())
        basis = original_basis(model)
        native = native_two_yukawa(rows, native_symbol, cgs, basis, y, tree.shape)
        expected = pole_from_betas(tree)
        source = {part: native["PL", part] for part in ("constant", "pole", "log")}
        checks = {
            "baseline_native_pole_vs_beta": float(
                np.linalg.norm(source["pole"] - pole_from_betas(base_tree)) / max(np.linalg.norm(base_tree), 1e-120)),
            "tree_Ward_identity": max(gauge_ward_residual(c, *pair) for c in tree for pair in pairs),
        }
        if reflected is not None:
            checks["pure_conjugate_tree_reflection"] = tree_check
            checks["reflection_commutes_with_gauge_generators"] = max(
                relative(reflected @ theta, theta @ reflected) for _, theta in pairs)
            extra_native = native_two_yukawa(rows, native_symbol, cgs, basis, pure, tree.shape)
            for part in source:
                source[part] = source[part] + reflected @ extra_native["PL", part] @ reflected

        basis_norm = max(np.linalg.norm(tree), 1e-120)
        for part, factor in (("constant", 1/3), ("pole", 1.), ("log", 1.)):
            checks[f"transported_native_{part}_vs_beta"] = float(
                np.linalg.norm(source[part] - factor*expected) / basis_norm
            )
        coefficient = HBAR*(sum_heavy(inverse, source["constant"])
                            + sum_heavy(inverse*log_weights, source["log"]))
        shift = 0.37
        shifted = HBAR*(sum_heavy(inverse, source["constant"])
                        + sum_heavy(inverse*(log_weights+shift), source["log"]))
        expected_shift = shift*HBAR*sum_heavy(inverse, expected)
        checks["finite_scale_variation_vs_gauge_beta"] = float(
            np.linalg.norm(shifted - coefficient - expected_shift) / (HBAR*tree_norm))
        insist(max(checks.values()) < TOL, f"{model}/{symbol}: gauge matching failed {checks}")
        total += sm[symbol]**2 * coefficient
        reports[symbol] = {
            "checks": checks,
            "baseline_native_terms": len(rows),
            "hard_LLSS_over_tree_per_unit_gauge_squared": float(np.linalg.norm(coefficient)/tree_norm),
        }
    return total, reports
