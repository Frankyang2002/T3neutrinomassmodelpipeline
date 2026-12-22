"""Match the B(-1)/C(-1) heavy scalar doublets onto renormalisable SMEFT."""

from __future__ import annotations


import argparse
import json
from pathlib import Path

import mpmath as mp
import numpy as np

from research.parallel_t3.background.general_batch1_api import decode_native, encode_native, read_json
from Numerical.matching.ScalarMatching import b0bar, mass_eigenbasis
from research.running.All16ConditionalFullWilsonTrial import higgs_quartic
from research.running.BCScalarEFTBackground import (
    HBAR, Q_IDX, Q_SLOT, beta, gauge_tensors, higgs_lambda, three_pairings,
)
from research.running.GeneralT3SequentialLeadingLog import decode
from RGE.running.weinberg.WeinbergRGE import sm_weinberg_beta
from validation.matching.CheckT3BCMajoranaScalarThreshold import MU_S
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import MODEL_COUNTS, insist, relative, sha
from research.matching.mixed.RunT3BCMajoranaPortalRunning import electroweak


HIGGS = slice(0, 4)
HEAVY = slice(4, 12)
HIGGS_UNIT = higgs_quartic(12)[HIGGS, HIGGS, HIGGS, HIGGS]
SM_NAMES = ("gY", "g2", "g3", "lambdaH", "ye", "yu", "yd")


def scalar_matching(mass2, q, sm, scale):
    """Return the real Higgs quadratic and quartic shifts and g2/gY shifts.

    V = m2_AB h_A h_B / 2 + q_ABCD h_A h_B h_C h_D / 4!.
    On the Z2-even Higgs background the scalar Hessian is block diagonal.
    Its heavy block gives the entire one-loop hard potential contribution.
    """
    squares, rotation = mass_eigenbasis(mass2[HEAVY, HEAVY])
    portal = rotation.T @ q[HIGGS, HIGGS, HEAVY, HEAVY] @ rotation
    log_m = np.log(squares / scale**2)

    # f(x)=x^2(log(x/mu^2)-3/2). The divided difference of f'/2
    # is -B0bar at zero momentum, including when the masses coincide.
    divided = np.array([[-b0bar(a, b, scale) for b in squares] for a in squares])
    dm = .5 * HBAR * np.einsum("ABaa,a->AB", portal, squares * (log_m - 1))
    one_pairing = np.einsum("ABab,CDab,ab->ABCD", portal, portal, divided, optimize=True)
    dq = .5 * HBAR * three_pairings(one_pairing)

    # Each real direction has T_3^2=Y^2=1/4 and scalar beta weight 1/6.
    # Convert ln(m^2/mu^2) to ln(m/mu) before matching g below the threshold.
    gauge = {name: HBAR * sm[name]**3 * log_m.sum() / 48 for name in ("gY", "g2")}
    gauge["g3"] = 0.
    return dm, dq, gauge


def determinant_derivatives(mass2, q, scale):
    """Independent high-precision derivatives of the heavy determinant.

    The coordinate is x=h_0^2. Negative x evaluates the analytic continuation
    of the heavy mass perturbation around the symmetric point.
    """
    with mp.workdps(55):
        matrix = mp.matrix(mass2[HEAVY, HEAVY].tolist())
        insertion = mp.matrix(q[0, 0, HEAVY, HEAVY].tolist()) / 2
        mu2 = mp.mpf(scale)**2

        def potential(x):
            eigenvalues = mp.eigsy(matrix + x * insertion, eigvals_only=True)
            return sum(z*z * (mp.log(z/mu2) - mp.mpf("1.5")) for z in eigenvalues) / (64 * mp.pi**2)

        step = mp.mpf("0.03")
        f = [potential(i * step) for i in (-2, -1, 0, 1, 2)]
        first = (f[0]-8*f[1]+8*f[3]-f[4])/(12*step)
        second = (-f[0]+16*f[1]-30*f[2]+16*f[3]-f[4])/(12*step**2)
        return float(2*first), float(4*second)


def scale_checks(model, sm, mass, q, mu):
    """At fixed couplings, d(delta X)/dln(mu)=beta_low-beta_high to one loop."""
    step = .23
    plus = scalar_matching(mass, q, sm, mu*np.exp(step))
    minus = scalar_matching(mass, q, sm, mu*np.exp(-step))
    dm_dt = (plus[0]-minus[0]) / (2*step)
    dq_dt = (plus[1]-minus[1]) / (2*step)
    dg_dt = (np.array([plus[2][name] for name in ("gY", "g2", "g3")])
             - np.array([minus[2][name] for name in ("gY", "g2", "g3")])) / (2*step)

    high_sm, high_m, high_q = beta(sm, mass, q, gauge_tensors(model))
    low_beta = sm_weinberg_beta(
        gY=sm["gY"], g2_value=sm["g2"], g3=sm["g3"], lambdaH_value=sm["lambdaH"],
        ye=sm["ye"], yu=sm["yu"], yd=sm["yd"], K=np.zeros((3, 3)),
    )
    t = sum(w * np.vdot(sm[k], sm[k]).real for k,w in (("ye", 1), ("yu", 3), ("yd", 3)))
    sm_mass_beta = mass[HIGGS, HIGGS] * (6*sm["lambdaH"] + 2*t - 4.5*sm["g2"]**2 - 1.5*sm["gY"]**2)
    return {
        "mH_squared_scale_derivative": relative(dm_dt, HBAR * (sm_mass_beta - high_m[HIGGS, HIGGS])),
        "lambdaH_scale_derivative": relative(dq_dt, HBAR * (
            low_beta[3]*HIGGS_UNIT - high_q[HIGGS, HIGGS, HIGGS, HIGGS]
        )),
        "gauge_scale_derivative": relative(dg_dt, HBAR * (
            np.asarray(low_beta[:3]) - [high_sm[name] for name in ("gY", "g2", "g3")]
        )),
        "zero_Yukawa_jump_vs_beta_difference": max(
            relative(low, high_sm[name]) for name, low in zip(("ye", "yu", "yd"), low_beta[4:7])
        ),
    }


def controls(mass, q, sm, mu, shifts):
    dm, dq, dg = shifts
    reference_mass, reference_quartic = determinant_derivatives(mass, q, mu)
    rng = np.random.default_rng(291)
    r = np.eye(12)
    r[HEAVY, HEAVY] = np.linalg.qr(rng.normal(size=(8, 8)))[0]
    rotated = scalar_matching(r @ mass @ r.T,
                              np.einsum("ai,bj,ck,dl,ijkl->abcd", r, r, r, r, q, optimize=True), sm, mu)
    equal_mass = mass.copy()
    equal_mass[HEAVY, HEAVY] = mu**2 * np.eye(8)
    equal_dm, equal_dq, equal_dg = scalar_matching(equal_mass, q, sm, mu)
    expected_dm = -.5 * HBAR * mu**2 * np.trace(q[HIGGS, HIGGS, HEAVY, HEAVY], axis1=-2, axis2=-1)
    return {
        "determinant_quadratic": relative(dm[0, 0], reference_mass),
        "determinant_quartic": relative(higgs_lambda(dq), reference_quartic),
        "quadratic_is_isotropic": relative(dm, np.trace(dm)/4*np.eye(4)),
        "quartic_is_SM_invariant": relative(dq, higgs_lambda(dq)*HIGGS_UNIT),
        "quadratic_heavy_rotation": relative(dm, rotated[0]),
        "quartic_heavy_rotation": relative(dq, rotated[1]),
        # The gauge jump vanishes at the geometric mean of the scalar
        # masses. Use the natural one-loop size even when that jump is zero.
        "gauge_heavy_rotation": max(
            abs(dg[k]-rotated[2][k]) / max(HBAR*abs(sm[k])**3, 1e-300) for k in dg
        ),
        "equal_mass_quadratic_constant": relative(equal_dm, expected_dm),
        "equal_mass_quartic_at_matching_scale": float(np.linalg.norm(equal_dq)),
        "equal_mass_gauge_at_matching_scale": max(abs(value) for value in equal_dg.values()),
    }


def match(model, row, mu_s, low_scale):
    endpoint = row["scalar_EFT_endpoint"]
    mass = np.asarray(endpoint["mass_squared_GeV2"], dtype=float)
    components = np.asarray(endpoint["quartic_tensor_independent_components"], dtype=float)
    insist(mass.shape == (12, 12) and np.isfinite(mass).all() and relative(mass, mass.T) < 1e-12
           and np.linalg.norm(mass[HIGGS, HEAVY]) < 1e-11, "Invalid scalar-EFT mass matrix")
    insist(components.shape == (Q_IDX.shape[1],) and np.isfinite(components).all(),
           "Invalid scalar-EFT quartic layout")
    q = components[Q_SLOT]
    sm = {name: decode_native(endpoint["SM"][name]) for name in SM_NAMES}
    for name in ("gY", "g2", "g3", "lambdaH"):
        value = complex(sm[name])
        insist(value.imag == 0. and np.isfinite(value.real), f"Invalid {name} in the scalar-EFT endpoint")
        sm[name] = value.real
    insist(relative(sm["lambdaH"], higgs_lambda(q)) < 1e-12, "Higgs quartic and scalar tensor disagree")

    shifts = scalar_matching(mass, q, sm, mu_s)
    checks = {**controls(mass, q, sm, mu_s, shifts), **scale_checks(model, sm, mass, q, mu_s)}
    insist(max(checks.values()) < 1e-9, f"{model}: finite scalar renormalisable matching failed {checks}")
    dm, dq, dg = shifts
    dm_h = float(np.trace(dm)/4)
    dl = higgs_lambda(dq)
    sm_below = {**sm, **{name: sm[name]+value for name,value in dg.items()}}
    sm_below["lambdaH"] += dl
    c5 = decode(row["C5_at_scalar_threshold_GeVinv"]["coupled_total"])
    low_matched = electroweak(c5, sm_below, low_scale, mu_s=mu_s)
    low_matched["renormalisable_boundary"] = "Finite one-loop heavy-scalar matching in MSbar"
    tree_reference = electroweak(c5, sm, low_scale, mu_s=mu_s)
    tree_reference["renormalisable_boundary"] = "Tree continuity from the evolved scalar-EFT SM couplings"
    old_k = decode_native(tree_reference["C5_low_GeVinv"])
    new_k = decode_native(low_matched["C5_low_GeVinv"])
    return {
        "relative_checks": checks,
        "finite_shifts_below_minus_above": {"mH_squared_GeV2": dm_h, "lambdaH": dl, **dg,
                                            "ye": 0., "yu": 0., "yd": 0.},
        "mH_squared_above_GeV2": float(np.trace(mass[HIGGS, HIGGS])/4),
        "mH_squared_below_GeV2": float(np.trace(mass[HIGGS, HIGGS])/4 + dm_h),
        "SM_below": encode_native(sm_below),
        "C5_low_relative_shift_vs_tree_continuity": float(np.linalg.norm(new_k-old_k)/np.linalg.norm(old_k)),
        "SMEFT_finite_boundary": low_matched,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coupled_report", type=Path, help="Existing coupled_background.json")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = read_json(args.coupled_report)
    insist(report["status"] == "MajoranaPortalCoupledScalarBackgroundBenchmarkPassed" and
           set(report["models"]) == set(MODEL_COUNTS), "Expected a complete coupled B/C report")
    mu_s, low_scale = (float(report["scales_GeV"][key]) for key in ("scalar", "electroweak"))
    insist(mu_s == MU_S and 0 < low_scale <= mu_s, "Unexpected scalar or low matching scale")
    models = {model: match(model, report["models"][model], mu_s, low_scale) for model in MODEL_COUNTS}
    result = {
        "status": "MajoranaFiniteScalarRenormalisableThresholdPassed",
        "input_sha256": sha(args.coupled_report),
        "scales_GeV": report["scales_GeV"],
        "models": models,
        "scope": "One-loop MSbar potential and electroweak gauge matching for the two heavy scalar doublets. "
                 "The BSM scalar doublets have no fermion Yukawa interaction. The same matched C5 is used "
                 "above and below this renormalisable comparison. Low-scale neutrino observables "
                 "use the existing fixed electroweak VEV. The matched Higgs quadratic is reported separately.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for model, row in models.items():
        delta = row["finite_shifts_below_minus_above"]
        print(f"{model}: max threshold checks {max(row['relative_checks'].values()):.3e}; "
              f"delta mH^2 {delta['mH_squared_GeV2']:+.8g} GeV^2; delta lambdaH {delta['lambdaH']:+.8g}")
        print(f"  Low-scale C5 shift vs tree continuity {100*row['C5_low_relative_shift_vs_tree_continuity']:.6f}%")
    print(f"Report: {args.output}")


if __name__ == "__main__":
    main()
