"""Certified-boundary EFT1 -> Weinberg one-loop *source* mixing.

No existing matching/running module is modified.  The master RGE follows
Aebischer--Bresciani--Selimovic, arXiv:2512.16890v1, eq. (4.85), in the
repository's RGE/general/WilsonTensorRGE.py conventions:

 L_5 = C[i,j,a,b] psi_i psi_j phi_a phi_b + h.c.,
 V_4 = lambda[a,b,c,d] phi_a phi_b phi_c phi_d / 4!,
 H^0 = (h_R + i h_I)/sqrt(2),
 L_5^W = (1/2) C5[p,q] (L_p.H)(L_q.H) + h.c.

Consequently C[nu_p,nu_q,h_R,h_R] = C5[p,q]/4.

This is a fixed-overall-one-loop calculation.  The source C^(0) and
renormalizable couplings are frozen at mu_F.  Their one-loop evolution inside
an already-one-loop C5 source starts at two loops.  All seven RGE terms are
kept, including terms that vanish for a particular certified boundary.

The *only* permitted physical input is an explicitly normalized and fully
certified master-tensor boundary.  Legacy Matchete ordered tensors MUST NOT
be passed in directly: their spinor phase/factor is not yet certified.
"""
from __future__ import annotations

from math import log, pi
from typing import Any, Mapping
import numpy as np

from Numerical.sources.MasterBoundary import (
    Context, BoundaryError, load_boundary, encode_matrix, _complex_array,
)

RESULT_FORMAT = "t3-eft1-one-loop-c5-source-v1"
LOOP = 1.0 / (16.0 * pi**2)
TERMS = (
    "yukawa_wavefunction", "scalar_pair", "mixed_yukawa_gauge",
    "crossed_yukawa", "conjugate_coefficient_yukawa",
    "scalar_anomalous_dimension", "fermion_anomalous_dimension",
)


def _collinear(context: Context) -> tuple[np.ndarray, np.ndarray]:
    """Exact repository gamma_c conventions, with real scalars and Weyl fermions."""
    y = context.yukawa
    gs = np.zeros((context.ns, context.ns), dtype=complex)
    gf = np.zeros((context.nf, context.nf), dtype=complex)
    for coupling, generators in context.gauge:
        for f, s in generators:
            gs -= 4 * coupling**2 * (s @ s)
            gf -= 3 * coupling**2 * (f @ f)
    # gamma_s[a,b] = 1/2 sum_ij (y[j,i,a] y*[j,i,b] + y[j,i,b] y*[j,i,a]).
    gram = np.einsum("ija,ijb->ab", y, y.conj(), optimize=True)
    gs += 0.5 * (gram + gram.T)
    gf += 0.5 * np.einsum("ika,jka->ij", y, y.conj(), optimize=True)
    return gs, gf


def calculate_master_beta(context: Context, c: np.ndarray) -> dict[str, np.ndarray]:
    """All seven terms of the current general WilsonTensorRGE, eq. (4.85).

    Returns 16*pi**2 dC/dln(mu) for *every* tensor component.  This also
    exposes non-Weinberg components for the one-loop closure validation.
    """
    y, lam = context.yukawa, context.quartic
    cc = c.conj()
    dst = {}
    ycontract = np.einsum("kld,klab->dab", y.conj(), c, optimize=True)
    dst["yukawa_wavefunction"] = np.einsum("ijd,dab->ijab", y, ycontract, optimize=True)

    s = np.einsum("abcd,ijcd->ijab", lam, c, optimize=True)
    for coupling, generators in context.gauge:
        for _, theta in generators:
            s -= 2 * coupling**2 * np.einsum("ac,bd,ijcd->ijab", theta, theta, c,
                                             optimize=True)
    dst["scalar_pair"] = 0.5 * (s + s.swapaxes(2, 3))

    base = (2 * np.einsum("jkc,klb,ilac->ijab", y, y.conj(), c, optimize=True)
            + np.einsum("jkb,klc,ilac->ijab", y, y.conj(), c, optimize=True))
    for coupling, generators in context.gauge:
        for tf, ts in generators:
            base += 4 * coupling**2 * np.einsum("lj,bc,ilac->ijab", tf, ts, c,
                                                  optimize=True)
    dst["mixed_yukawa_gauge"] = (base + base.swapaxes(0, 1)
                                  + base.swapaxes(2, 3)
                                  + base.swapaxes(0, 1).swapaxes(2, 3))

    crossed = np.einsum("jla,ikc,lkbc->ijab", y, y, c, optimize=True)
    dst["crossed_yukawa"] = crossed + crossed.transpose(1, 0, 3, 2)

    dst["conjugate_coefficient_yukawa"] = (
        2 * np.einsum("ild,jkd,klab->ijab", y, y, cc, optimize=True)
        + np.einsum("ijd,kld,klab->ijab", y, y, cc, optimize=True))

    gamma_s, gamma_f = _collinear(context)
    gam_s = np.einsum("bd,ijad->ijab", gamma_s, c, optimize=True)
    dst["scalar_anomalous_dimension"] = gam_s + gam_s.swapaxes(2, 3)
    gam_f = np.einsum("jk,ikab->ijab", gamma_f, c, optimize=True)
    dst["fermion_anomalous_dimension"] = gam_f + gam_f.swapaxes(0, 1)
    return dst


def _weinberg_template(c5: np.ndarray, context: Context) -> np.ndarray:
    """Master C_ijab equivalent to (1/2) C5_ij (L.H)(L.H) + h.c."""
    n = context.nf
    ns = context.ns
    t = np.zeros((n, n, ns, ns), dtype=complex)
    hp_r, hp_i, h0_r, h0_i = context.higgs
    mapping = {}
    for p, (nu, elec) in enumerate(context.leptons):
        vnu = np.zeros(ns, dtype=complex)
        ve = np.zeros(ns, dtype=complex)
        vnu[h0_r], vnu[h0_i] = 1 / np.sqrt(2), 1j / np.sqrt(2)
        ve[hp_r], ve[hp_i] = -1 / np.sqrt(2), -1j / np.sqrt(2)
        mapping[nu] = (p, vnu)
        mapping[elec] = (p, ve)
    for i, (p, u) in mapping.items():
        for j, (q, v) in mapping.items():
            t[i, j] = 0.25 * c5[p, q] * (np.outer(u, v) + np.outer(v, u))
    return t


def project_c5(beta: np.ndarray, context: Context) -> tuple[np.ndarray, float, float]:
    """Extract complex symmetric C5, validate its entire LLHH SU(2) orbit.

    The projection is only physical when the total beta is Weinberg-shaped.
    Independent individual diagram terms need *not* pass this test.
    """
    hr = context.higgs[2]
    matrix = 4 * np.array([[beta[p[0], q[0], hr, hr]
                             for q in context.leptons] for p in context.leptons])
    symmetric_residual = float(np.max(np.abs(matrix - matrix.T)))
    matrix = 0.5 * (matrix + matrix.T)
    expected = _weinberg_template(matrix, context)
    ext = [i for pair in context.leptons for i in pair]
    hi = list(context.higgs)
    actual = beta[np.ix_(ext, ext, hi, hi)]
    target = expected[np.ix_(ext, ext, hi, hi)]
    residual = float(np.max(np.abs(actual - target)))
    return matrix, residual, symmetric_residual


def solve_boundary(payload: Mapping[str, Any], *, allow_synthetic: bool = False,
                   ward_rtol: float = 2e-9, ward_atol: float = 1e-26,
                   trajectory_points: int = 21) -> dict:
    """Fixed-order one-loop log, retaining every source and every master term.

    Does not include finite simultaneous-scalar matching or claim a neutrino
    prediction without that matching.  No self-running LLSS iterates are made.
    """
    context = load_boundary(payload, allow_synthetic=allow_synthetic)
    if type(trajectory_points) is not int or not 2 <= trajectory_points <= 1001:
        raise BoundaryError("trajectory_points must be integer in 2..1001")
    log_ratio = log(context.mu_s / context.mu_f)
    factor = LOOP * log_ratio
    operator_results = []
    beta_sum = np.zeros((3, 3), dtype=complex)
    beta_tensor_sum = np.zeros((context.nf, context.nf, context.ns, context.ns), dtype=complex)
    per_term_sum = {name: np.zeros((3, 3), dtype=complex) for name in TERMS}
    for source_id, c in context.operators:
        beta_terms = calculate_master_beta(context, c)
        term_matrices = {}
        total_tensor = np.zeros_like(c)
        for name in TERMS:
            b = beta_terms[name]
            if not np.all(np.isfinite(b)):
                raise BoundaryError(f"{source_id}/{name}: nonfinite beta")
            projected, _, _ = project_c5(b, context)
            per_term_sum[name] += projected
            term_matrices[name] = {
                "beta_C5_16pi2": encode_matrix(projected),
                "delta_C5_log_gev_inverse": encode_matrix(factor * projected),
                "order": "tree_D5_times_one_loop_renormalizable_couplings",
            }
            total_tensor += b
        projected, ward, symmetry = project_c5(total_tensor, context)
        term_error = float(np.max(np.abs(projected - sum((
            _complex_array(term_matrices[name]["beta_C5_16pi2"], (3, 3), name)
            for name in TERMS), np.zeros((3, 3), complex)))))
        if term_error > 1e-9 * max(1e-20, float(np.max(abs(projected)))):
            raise RuntimeError("Internal diagram decomposition fails recomposition")
        beta_sum += projected
        beta_tensor_sum += total_tensor
        operator_results.append({
            "source_id": source_id,
            "beta_C5_16pi2": encode_matrix(projected),
            "delta_C5_log_gev_inverse": encode_matrix(factor * projected),
            "weinberg_subspace_absolute_residual": ward,
            "flavour_symmetric_absolute_residual": symmetry,
            "per_rge_term": term_matrices,
        })
    ward_tolerance = ward_atol + ward_rtol * max(float(np.max(abs(beta_sum))), 1e-30)
    total_matrix_again, total_ward_error, total_symmetry_error = project_c5(beta_tensor_sum, context)
    if not np.allclose(beta_sum, total_matrix_again, rtol=1e-12, atol=1e-28):
        raise RuntimeError("Total tensor and per-source projections disagree")
    physical = (context.authority == "certified" and all(context.certificates.values())
                and total_ward_error <= ward_tolerance)
    if context.authority == "certified" and not physical:
        raise BoundaryError("Certified source does not close into gauge-invariant Weinberg tensor; "
                            f"max Ward residual {total_ward_error:g} > {ward_tolerance:g}")
    expected_sum = sum((per_term_sum[name] for name in TERMS), np.zeros((3, 3), complex))
    if not np.allclose(beta_sum, expected_sum, rtol=1e-11, atol=1e-28):
        raise RuntimeError("Summed source and term channels inconsistent")
    return {
        "format": RESULT_FORMAT, "model": context.model,
        "status": "CertifiedLeadingOneLoopLog_RequiresFiniteJointScalarMatching" if physical
                  else "SyntheticDiagnostic_NotPhysicalC5",
        "authority": context.authority,
        "physics_completeness": {
            "psi2phi2_master_anomalous_dimension_terms_implemented": list(TERMS),
            "external_boundary_certificates": context.certificates,
            "physical_eft1_source_verified": physical,
            "joint_two_scalar_finite_matching_included": False,
            "complete_one_loop_neutrino_mass": False,
            "LLSS_self_running_iterated": False,
        },
        "scheme": "MSbar", "scale_convention": "mu*d/dmu = d/dln(mu)",
        "scales_gev": {"mu_F": context.mu_f, "mu_S": context.mu_s},
        "ln_muS_over_muF": log_ratio,
        "one_over_16pi2": LOOP,
        "operator_results": operator_results,
        "summed_by_rge_term_beta_C5_16pi2": {
            name: encode_matrix(per_term_sum[name]) for name in TERMS},
        "total_beta_C5_16pi2": encode_matrix(beta_sum),
        "total_delta_C5_log_gev_inverse": encode_matrix(factor * beta_sum),
        "trajectory": [{
            "mu_gev": float(context.mu_f * np.exp(log_ratio * k / (trajectory_points - 1))),
            "delta_C5_log_gev_inverse": encode_matrix(
                LOOP * (log_ratio * k / (trajectory_points - 1)) * beta_sum),
        } for k in range(trajectory_points)],
        "matching_interface": {
            "EFT1_C5_muS_equals_C5_muF_plus_log_piece": True,
            "d_delta_C5_log_dln_muS": encode_matrix(LOOP * beta_sum),
            "matching_must_subtract_EFT1_IR_log_once": True,
            "finite_joint_scalar_matching_provided_by_this_module": False,
            "finite_matching_scheme": "must use same MSbar master operator conventions",
            "note": "No finite term is reconstructed from the UV amplitude. "
                    "To avoid double-counting, the finite scalar matching provider "
                    "must specify its EFT1 infrared-log subtraction explicitly.",
        },
        "ward_residual_max": total_ward_error,
        "flavour_symmetry_residual_max": total_symmetry_error,
        "ward_validation_tolerance": ward_tolerance,
        "C5_to_neutrino_mass": "m_nu = -(v^2/2) C5",
    }
