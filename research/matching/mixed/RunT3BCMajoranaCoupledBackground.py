"""Run the coupled B(-1)/C(-1) scalar-EFT background and Wilson benchmark."""

from __future__ import annotations


import argparse
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from Numerical.running import evaluate_inputform_expression
from research.parallel_t3.background.general_batch1_api import decode_native, encode_native, read_json
from research.parallel_t3.complete.two_model_master_wilson_batch13 import sm_yukawa_tensor
from Numerical.matching.ScalarMatching import mass_eigenbasis, scalar_gauge_ward_residuals
from research.running.All16ConditionalFullWilsonTrial import higgs_quartic
from research.running.BCScalarEFTBackground import (
    GAUGE_NAMES, Q_IDX, beta, evolve, gauge_tensors, higgs_lambda,
)
from Numerical.running.WilsonBeta import Couplings
from Numerical.running.Wilson import gauge_ward_residual
from RGE.running.weinberg.WeinbergRGE import sm_weinberg_beta
from validation.matching.CheckT3BCMajoranaScalarThreshold import LAMBDA, MU_S, complex_matrix
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import MODEL_COUNTS, ROOT, insist, relative, sha
from research.matching.mixed.RunT3BCMajoranaPortalRunning import (
    F_LABELS, LEPTON_BLOCK, MU, benchmark_inputs, electroweak, flow, full_couplings,
    reduced_couplings, rotate_quartic, rotated, scalar_match,
)

HIGGS_UNIT = higgs_quartic(12)
MASS_VEV = 246.22


def traces(q, a, b):
    """Extract the norm-product quartic. The adjoint-product part is traceless."""
    return np.mean([q[i, i, j, j] for i in range(a, a+4) for j in range(b, b+4)])


def archive_checks(model, sm, mass, q, gauge):
    path = (ROOT / "output/batch1_general_contract/batch1_native_v1/rgbeta"
            / f"{model[0]}_m1" / "eft1.json")
    archive = read_json(path)
    formulas = archive["report_betas"]
    insist(archive["metadata"]["GeneralScalarModel"] == model, "Wrong model in archived RGEs")
    dsm, dm, dq = beta(sm, mass, q, gauge)
    env = {name: 0. for name in formulas if name not in sm}
    env.update(sm)
    env.update({"mS1Sq": mass[4, 4], "mS2Sq": mass[8, 8], "muT3GeneralS1S2": 0j,
                # Both weak invariants are proportional. The CG norms
                # squared are 4 for Matchete and 3 for RGBeta.
                "lambdaT3": (2 / np.sqrt(3)) * LAMBDA})
    got = {
        **dsm, "lambdaH": higgs_lambda(dq),
        "mS1Sq": dm[4, 4], "mS2Sq": dm[8, 8],
        "lambdaS1": dq[4, 4, 4, 4] / 3, "lambdaS2": dq[8, 8, 8, 8] / 3,
        "lambdaH1": traces(dq, 0, 4), "lambdaH2": traces(dq, 0, 8), "lambda12": traces(dq, 4, 8),
    }
    matched = {name: relative(value, evaluate_inputform_expression(formulas[name], env))
               for name, value in got.items()}
    portal = q - sm["lambdaH"] * HIGGS_UNIT
    lambda_ratio = evaluate_inputform_expression(formulas["lambdaT3"], env) / env["lambdaT3"]
    matched["lambdaT3"] = relative(np.vdot(portal, dq) / np.vdot(portal, portal), lambda_ratio)
    # Independent SM decoupling control at the coupling level.
    sm_beta = sm_weinberg_beta(
        gY=sm["gY"], g2_value=sm["g2"], g3=sm["g3"], lambdaH_value=sm["lambdaH"],
        ye=sm["ye"], yu=sm["yu"], yd=sm["yd"], K=np.zeros((3, 3)),
    )
    _, _, pure_higgs = beta(sm, mass, sm["lambdaH"] * HIGGS_UNIT, gauge)
    matched["SM_limit_lambdaH"] = relative(higgs_lambda(pure_higgs), sm_beta[3])
    # Independent nonzero holomorphic bilinear control. The trial starts
    # at zero in the native basis, so that trajectory alone does not
    # exercise the coefficient of the mixed-mass beta.
    mixed = 17000. + 11000.j
    epsilon = np.array([[0., 1.], [-1., 0.]])
    block = np.kron(epsilon, [[mixed.real, -mixed.imag], [-mixed.imag, -mixed.real]])
    trial_m = mass.copy()
    trial_m[4:8, 8:12], trial_m[8:12, 4:8] = block, block.T
    trial_q = q.copy()
    norm_portal = .17
    for a in range(4, 8):
        for b in range(8, 12):
            for index in set(permutations((a, a, b, b))):
                trial_q[index] += norm_portal
    insist(scalar_gauge_ward_residuals(trial_q, trial_m[4:, 4:], gauge[0])["passed"],
           "Mixed-mass archive control is not gauge invariant")
    _, mixed_beta, _ = beta(sm, trial_m, trial_q, gauge)
    env.update(muT3GeneralS1S2=mixed, lambda12=norm_portal)
    reference = evaluate_inputform_expression(formulas["muT3GeneralS1S2"], env) / mixed
    matched["nonzero_scalar_bilinear"] = relative(mixed_beta[4:8, 8:12], reference * block)
    return matched, sha(path)


def point_function(model, sm_f, q_f, at, *, mu_min=MU_S):
    """Evaluate Wilson backgrounds directly from the dense renormalisable trajectory."""
    full = full_couplings(model, sm_f, q_f)
    initial, _ = reduced_couplings(full)
    sectors = tuple(pairs for _, pairs in initial.gauge)

    def point(t):
        sm, _, q = at(float(np.clip(np.exp(t), mu_min, MU)))
        fy = sm_yukawa_tensor({name: sm[name].conj() for name in ("ye", "yu", "yd")}, tuple(F_LABELS))
        y = fy[LEPTON_BLOCK[:, None], LEPTON_BLOCK]
        gauge = tuple((sm[name], pairs) for name, pairs in zip(GAUGE_NAMES, sectors))
        quark_trace = 3 * sum(np.vdot(sm[name], sm[name]).real for name in ("yu", "yd"))
        quark = np.diag(np.r_[np.full(4, quark_trace), np.zeros(8)])
        return Couplings(y, q, gauge), quark

    return point


def run_background(model, data, mass, r, rtol):
    rotate_mass = np.eye(12)
    rotate_mass[4:, 4:] = r
    q_f = rotate_quartic(data.quartic, r)
    mass_f = rotate_mass @ mass @ rotate_mass.T
    at, n_background = evolve(model, data.sm, mass_f, q_f, MU, MU_S, rtol=rtol)
    w = np.stack([rotated(coeff, r) for coeff in data.pieces.values()])
    point = point_function(model, data.sm, q_f, at)
    evolved, n_wilson = flow(w, point, rtol)
    sm_s, mass_s, q_s = at(MU_S)
    return sm_s, mass_s, q_s, evolved, point(np.log(MU_S))[0], (n_background, n_wilson)


def audit(model, run_dir, low_scale):
    data = benchmark_inputs(model, run_dir)
    # New independent benchmark input for the real Higgs quadratic term.
    mass_f = np.zeros((12, 12))
    mass_f[:4, :4] = -.5 * data.sm["lambdaH"] * MASS_VEV**2 * np.eye(4)
    mass_f[4:, 4:] = data.mass2
    gauge = gauge_tensors(model)
    checks, rgb_sha = archive_checks(model, data.sm, mass_f, data.quartic, gauge)
    ward0 = scalar_gauge_ward_residuals(data.quartic, data.mass2, gauge[0])
    insist(ward0["passed"], "Initial real-scalar basis is inconsistent")

    # Re-use the exact fixed-background solver on the identical starting data.
    initial = np.stack(list(data.pieces.values()))
    fixed_denorm, n_fixed = flow(initial, reduced_couplings(full_couplings(
        model, data.sm, data.quartic)), 1e-9)
    fixed = scalar_match(fixed_denorm.sum(axis=0), data.quartic, data.mass2)

    nat_sm, nat_mass, nat_q, nat_c, _, n_nat = run_background(model, data, mass_f, np.eye(8), 1e-9)
    sm, mass, q, c, final, n_sym = run_background(model, data, mass_f, data.rotation, 1e-9)
    lo_sm, lo_mass, lo_q, lo_c, _, n_coarse = run_background(model, data, mass_f, data.rotation, 2e-7)
    transformed_mass = np.eye(12)
    transformed_mass[4:, 4:] = data.rotation
    checks.update({
        "mass_rotation_covariance": relative(transformed_mass @ nat_mass @ transformed_mass.T, mass),
        "quartic_rotation_covariance": relative(rotate_quartic(nat_q, data.rotation), q),
        "background_SM_rotation_covariance": max(relative(nat_sm[k], sm[k]) for k in sm),
        "mass_solver_convergence": relative(lo_mass, mass),
        "quartic_solver_convergence": relative(lo_q, q),
        "SM_solver_convergence": max(relative(lo_sm[k], sm[k]) for k in sm),
    })
    for name, raw, new, rough in zip(data.pieces, nat_c, c, lo_c):
        checks[f"{name}_basis_covariance"] = relative(rotated(raw, data.rotation), new)
        checks[f"{name}_solver_convergence"] = relative(rough, new)
    mass2 = mass[4:, 4:]
    ward_end = scalar_gauge_ward_residuals(q, mass2, gauge[0])
    insist(ward_end["passed"], f"{model}: running scalar endpoint violates Ward identities")
    checks["running_Wilson_Ward"] = max(
        gauge_ward_residual(c.sum(axis=0), t, theta) for _, group in final.gauge for t, theta in group
    )
    c5 = {name: scalar_match(w, q, mass2) for name, w in zip(data.pieces, c)}
    total = sum(c5.values())
    checks["complete_scalar_match_basis_covariance"] = relative(
        scalar_match(nat_c.sum(axis=0), nat_q, nat_mass[4:, 4:]), total)
    insist(max(checks.values()) < 2e-8, f"{model}: coupled benchmark checks failed: {checks}")

    low = {name: electroweak(coeff, point, low_scale) for name, coeff, point in
           (("coupled", total, sm), ("coupled_without_finite_LLSS", c5["tree_and_hard"], sm),
            ("fixed_background", fixed, data.sm))}
    for name in ("coupled", "coupled_without_finite_LLSS"):
        low[name]["renormalisable_boundary"] = "Tree continuity from the evolved scalar-EFT SM couplings"
    get_k = lambda name: decode_native(low[name]["C5_low_GeVinv"])
    low_base = get_k("coupled_without_finite_LLSS")
    low_total = get_k("coupled")
    masses_sq, _ = mass_eigenbasis(mass2)
    return {
        "relative_checks": checks,
        "strict_fixed_order_uv_residual": data.fixed_report["checks"]["strict_sequential_vs_direct_UV_leading_power"],
        "coupled_vs_fixed_background_C5_relative_at_scalar_threshold": relative(total, fixed),
        "coupled_vs_fixed_background_C5_relative_at_low_scale": relative(low_total, get_k("fixed_background")),
        "finite_LLSS_shift_relative_at_low_scale": float(np.linalg.norm(low_total-low_base)/np.linalg.norm(low_base)),
        "heavy_scalar_masses_GeV": np.sqrt(masses_sq).tolist(),
        "lambdaH_at_scalar_threshold": higgs_lambda(q),
        "generated_higgs_portal_invariants_at_scalar_threshold": {
            "lambdaH1_norm_product": float(traces(q, 0, 4)),
            "lambdaH2_norm_product": float(traces(q, 0, 8)),
            "lambda12_norm_product": float(traces(q, 4, 8)),
        },
        "scalar_EFT_endpoint": {
            "SM": encode_native(sm), "mass_squared_GeV2": mass.tolist(),
            "quartic_tensor_independent_components": q[tuple(Q_IDX)].tolist(),
            "quartic_component_order": "Lexicographic (a,b,c,d) with 0 <= a <= b <= c <= d < 12",
            "real_scalar_order": ["H1R", "H1I", "H2R", "H2I", "S11R", "S11I",
                                  "S12R", "S12I", "S21R", "S21I", "S22R", "S22I"],
        },
        "C5_at_scalar_threshold_GeVinv": {
            name: complex_matrix(value) for name, value in
            {**c5, "coupled_total": total, "fixed_background": fixed}.items()
        },
        "SMEFT": low,
        "evaluations": {"native_background_and_Wilson": n_nat, "symmetric_background_and_Wilson": n_sym,
                        "coarse_background_and_Wilson": n_coarse, "fixed_background_Wilson": n_fixed},
        "source_sha256": {**data.fixed_report["source_sha256"], "B_C_RGBeta_EFT1": rgb_sha,
                          "live_indexed_LLSS": data.indexed_sha},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, help="Directory with both live indexed LLSS exports")
    parser.add_argument("--low-scale", type=float, default=91.1876)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not 0 < args.low_scale <= MU_S:
        parser.error("--low-scale must satisfy 0 < scale <= mu_S")
    results = {model: audit(model, args.run_dir, args.low_scale) for model in MODEL_COUNTS}
    report = {
        "status": "MajoranaPortalCoupledScalarBackgroundBenchmarkPassed",
        "models": results,
        "scales_GeV": {"fermion": MU, "scalar": MU_S, "electroweak": args.low_scale},
        "scope": "One-loop renormalisable scalar-EFT beta functions and Wilson evolution on the "
                 "declared benchmark. Renormalisable threshold inputs use tree continuity with "
                 "the same one-loop scalar basis rotation applied throughout. Running retains all "
                 "generated real scalar tensor components. Finite LLSS insertions include the gauge "
                 "sector and indexed four-Yukawa sector if live exports are supplied.",
        "higgs_quadratic_initial_condition": "m_H^2 = -lambdaH(mu_F) * (246.22 GeV)^2 / 2",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for model, row in results.items():
        print(f"{model}: max checks {max(row['relative_checks'].values()):.3e}; "
              f"coupled versus fixed C5 at muS {100*row['coupled_vs_fixed_background_C5_relative_at_scalar_threshold']:.6f}%")
        print(f"  Net finite LLSS shift at the low scale {100*row['finite_LLSS_shift_relative_at_low_scale']:.6f}%")
        print(f"  Coupled masses [eV]: {', '.join(f'{m:.8g}' for m in row['SMEFT']['coupled']['masses_eV'])}")
    print(f"Report: {args.output}")


if __name__ == "__main__":
    main()
