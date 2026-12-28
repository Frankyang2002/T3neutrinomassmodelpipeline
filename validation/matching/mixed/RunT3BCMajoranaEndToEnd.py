"""Run the B(-1)/C(-1) UV-side benchmark through both finite thresholds."""

from __future__ import annotations


import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from validation.matching.background.general_batch1_api import decode_native, encode_native, read_json
from Numerical.matching.ScalarMatching import mass_eigenbasis, scalar_gauge_ward_residuals
from validation.rge.wilson.coordinates import embed_c5
from validation.rge.All16ConditionalFullWilsonTrial import hhss_full_quartic
from validation.rge.BCScalarEFTBackground import HBAR, Q_IDX, Q_SLOT, evolve, gauge_tensors
from validation.rge.GeneralT3SequentialLeadingLog import decode
from Numerical.running.Wilson import gauge_ward_residual
from validation.matching.bc_majorana_scalar import checkt3bc_majorana_scalar_kinetic_basis_pl_yukawa_block as pl_yukawa_block, checkt3bc_majorana_scalar_kinetic_basis_scalar_pair_action as scalar_pair_action, checkt3bc_majorana_scalar_kinetic_basis_trace_gram as trace_gram
from validation.matching.bc_majorana_scalar import complex_matrix, project_c5, checkt3bc_majorana_scalar_threshold_scalar_bubble as scalar_bubble
from validation.matching.mixed.majorana_eft1 import MASS_VEV, point_function
from validation.matching.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_M_SPLIT as M_SPLIT
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import MODEL_COUNTS, insist, relative, sha
from validation.matching.self_bilinear.RunT3D2LLSSRunningBenchmark import beta_small
from validation.matching.mixed.majorana_eft1 import BASIS, runt3bc_majorana_portal_running_MU as MU, MU_S, runt3bc_majorana_portal_running_benchmark_inputs as benchmark_inputs, runt3bc_majorana_portal_running_flow as flow, runt3bc_majorana_portal_running_full_couplings as full_couplings, heavy_embedding, llhh, runt3bc_majorana_portal_running_reduced_couplings as reduced_couplings, runt3bc_majorana_portal_running_rotate_quartic as rotate_quartic, runt3bc_majorana_portal_running_rotated as rotated, runt3bc_majorana_portal_running_scalar_match as scalar_match
from validation.matching.mixed.majorana_renormalisable_matching import higgs_portal_shift, lepton_kinetic, potential_shift, quartic_leg_shift, weak_shift
from validation.matching.mixed.majorana_renormalisable_matching import match as match_scalar_renormalisable


def verified_fermion_boundary(data, model, row):
    """Load the matched symmetric background and check it against the UV input."""
    insist(data.fixed_report["source_sha256"]["loop"] == row["archive_LLSS_loop_sha256"],
           "Fermion-match source does not match this Wilson benchmark")
    above = np.asarray(row["scalar_mass_squared_above_GeV2"], dtype=float)
    below = np.asarray(row["scalar_mass_squared_below_GeV2"], dtype=float)
    q = np.asarray(row["quartic_tensor_below_independent_components"], dtype=float)[Q_SLOT]
    sm = {name: decode_native(value).item() if np.isscalar(data.sm[name]) else decode_native(value)
          for name, value in row["SM_below"].items()}
    insist(all(complex(sm[name]).imag == 0 for name in ("g2", "g3", "gY", "lambdaH")),
           "Nonreal SM renormalisable boundary")
    sm.update({name: complex(sm[name]).real for name in ("g2", "g3", "gY", "lambdaH")})

    rng = np.random.default_rng(42)
    values = {key: .15*(rng.normal(size=(3,3)) + 1j*rng.normal(size=(3,3)))
              for key in ("y1", "y2")}
    block = pl_yukawa_block(model, values)
    delta_m, delta_q = potential_shift(block, M_SPLIT, MU)
    z_scalar = HBAR * trace_gram(block, .5 + 2*np.log(MU/M_SPLIT))
    z_lepton = lepton_kinetic(block, M_SPLIT, MU)
    generator = np.zeros((12,12))
    generator[4:,4:] = -.5*z_scalar
    q_ref = data.quartic + quartic_leg_shift(data.quartic, generator)
    q_ref += hhss_full_quartic(higgs_portal_shift(block, data.sm["ye"], M_SPLIT, MU))
    q_ref[4:,4:,4:,4:] += delta_q
    sm_ref = {**data.sm, "g2": data.sm["g2"]+weak_shift(model, data.sm["g2"], M_SPLIT, MU),
              "ye": data.sm["ye"] - .5*z_lepton.conj() @ data.sm["ye"]}
    checks = {
        "above_F_masses_same_UV_point": relative(above, data.mass2),
        "below_F_masses_same_UV_point": relative(
            below, data.mass2 + delta_m + scalar_pair_action(data.mass2, -.5*z_scalar)
        ),
        "below_F_quartics_same_UV_point": relative(q, q_ref),
        "below_F_SM_same_UV_point": max(relative(sm[name], sm_ref[name]) for name in sm_ref),
    }
    mass = np.zeros((12,12))
    mass[:4,:4] = -.5*data.sm["lambdaH"]*MASS_VEV**2*np.eye(4)
    mass[4:,4:] = below
    insist(max(checks.values()) < 2e-9, f"{model}: mismatched UV and fermion inputs {checks}")
    return sm, mass, q, checks


def common_scalar_scale(at, lower, *, upper=MU):
    """Use the geometric mean of all running real scalar eigenmasses."""
    def balance(log_mu):
        _, m, _ = at(float(np.clip(np.exp(log_mu), lower, upper)))
        squares, _ = mass_eigenbasis(m[4:,4:])
        return log_mu - .5*np.log(squares).mean()

    log_mu = brentq(balance, np.log(lower), np.log(upper), xtol=1e-12)
    return float(np.exp(log_mu)), abs(float(balance(log_mu)))


def evolve_branch(model, sm, mass, q, initial, rtol):
    floor = min(MU_S, np.sqrt(np.linalg.eigvalsh(mass[4:,4:]).min())/2)
    at, n_background = evolve(model, sm, mass, q, MU, floor, rtol=rtol)
    mu_s, scale_residual = common_scalar_scale(at, floor)
    point = point_function(model, sm, q, at, mu_min=floor)
    c_s, n_wilson = flow(initial, point, rtol, mu_s=mu_s)
    sm_s, mass_s, q_s = at(mu_s)
    return {
        "sm": sm_s, "mass": mass_s, "q": q_s, "C": c_s, "mu_S": mu_s,
        "scale_residual": scale_residual, "counts": [n_background, n_wilson],
        "gauge": point(np.log(mu_s))[0].gauge,
    }


def strict_expansion(model, data, mu_s):
    """Tree masses/couplings and exactly one loop for C5 at the same UV point."""
    fixed_point = reduced_couplings(full_couplings(model, data.sm, data.quartic))
    hard = embed_c5(data.hard, BASIS)
    c_hh = llhh(hard + HBAR*beta_small(heavy_embedding(data.tree), fixed_point)*np.log(mu_s/MU))
    bubble = scalar_bubble(data.tree, data.quartic[:4,:4,4:,4:], data.mass2, mu_s)
    return project_c5(c_hh+bubble)


def handoff(model, run_dir, fermion_row, low_scale):
    data = benchmark_inputs(model, run_dir)
    sm, m, q, checks = verified_fermion_boundary(data, model, fermion_row)
    generators = gauge_tensors(model)[0]
    insist(scalar_gauge_ward_residuals(q, m[4:,4:], generators)["passed"],
           "Fermion-side scalar boundary fails its Ward check")

    # The renormalisable report is already in the symmetric convention.
    # Only the archived native Wilson coefficients need to be rotated into it.
    native_initial = np.stack(list(data.pieces.values()))
    r = data.rotation
    matched_initial = np.stack([rotated(c, r) for c in native_initial])
    sym = evolve_branch(model, sm, m, q, matched_initial, 1e-9)
    coarse = evolve_branch(model, sm, m, q, matched_initial, 2e-7)
    inv = np.eye(12)
    inv[4:,4:] = r.T
    native = evolve_branch(model, sm, inv @ m @ inv.T, rotate_quartic(q, r.T), native_initial, 1e-9)
    mu_s = sym["mu_S"]
    insist(0 < low_scale <= mu_s, f"{model}: low scale must lie at or below muS")
    checks.update({
        "scalar_scale_root": sym["scale_residual"],
        "scalar_scale_under_basis_rotation": relative(mu_s, native["mu_S"]),
        "scalar_scale_under_tolerance_change": relative(mu_s, coarse["mu_S"]),
        "background_quartic_solver_convergence": relative(sym["q"], coarse["q"]),
        "background_mass_solver_convergence": relative(sym["mass"], coarse["mass"]),
        "Wilson_solver_convergence": relative(sym["C"], coarse["C"]),
        "Wilson_basis_covariance": relative(sym["C"], np.stack([rotated(c, r) for c in native["C"]])),
        "evolved_Wilson_gauge_Ward": max(
            gauge_ward_residual(sym["C"].sum(axis=0), t, theta) for _, group in sym["gauge"] for t, theta in group
        ),
    })
    insist(scalar_gauge_ward_residuals(sym["q"], sym["mass"][4:,4:], generators)["passed"],
           "Scalar threshold endpoint fails its Ward check")
    coefficients = {
        name: scalar_match(w, sym["q"], sym["mass"][4:,4:], mu_s=mu_s)
        for name, w in zip(data.pieces, sym["C"])
    }
    c5 = sum(coefficients.values())
    checks["C5_matching_basis_covariance"] = relative(
        c5, scalar_match(native["C"].sum(axis=0), native["q"], native["mass"][4:,4:], mu_s=native["mu_S"])
    )
    strict = strict_expansion(model, data, mu_s)
    direct = decode(data.fixed_report["C5_at_scalar_threshold_GeVinv"]["direct_UV_leading_power"])
    checks["strict_one_loop_same_UV_point"] = relative(strict, direct)
    insist(max(checks.values()) < 2e-8, f"{model}: end-to-end checks failed: {checks}")

    scalar_payload = {
        "scalar_EFT_endpoint": {
            "SM": encode_native(sym["sm"]),
            "mass_squared_GeV2": sym["mass"].tolist(),
            "quartic_tensor_independent_components": sym["q"][tuple(Q_IDX)].tolist(),
        },
        "C5_at_scalar_threshold_GeVinv": {"coupled_total": complex_matrix(c5)},
    }
    scalar_threshold = match_scalar_renormalisable(model, scalar_payload, mu_s, low_scale)
    squares, _ = mass_eigenbasis(sym["mass"][4:,4:])
    return {
        "checks": checks,
        "mu_S_GeV": mu_s,
        "scalar_masses_at_mu_S_GeV": np.sqrt(squares).tolist(),
        "C5_at_scalar_threshold_GeVinv": {
            **{name: complex_matrix(value) for name, value in coefficients.items()},
            "matched_background_total": complex_matrix(c5),
            "strict_one_loop": complex_matrix(strict),
            "direct_UV_leading_power": complex_matrix(direct),
        },
        "resummed_vs_strict_C5_fraction_of_strict_norm": float(np.linalg.norm(c5-strict)/np.linalg.norm(strict)),
        "scalar_threshold_and_low_scale": scalar_threshold,
        "evaluations_background_and_Wilson": {"symmetric": sym["counts"], "native": native["counts"],
                                              "coarse": coarse["counts"]},
        "indexed_LLSS_source_sha256": data.indexed_sha,
        "archive_source_sha256": data.fixed_report["source_sha256"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fermion_report", type=Path)
    parser.add_argument("--run-dir", type=Path, help="Use live indexed B/C exports for the finite four-Yukawa LLSS")
    parser.add_argument("--low-scale", type=float, default=91.1876)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = read_json(args.fermion_report)
    insist(report["status"] == "MajoranaFiniteRenormalisableFermionThresholdBenchmarkPassed" and
           set(report["models"]) == set(MODEL_COUNTS), "Expected both validated fermion-threshold models")
    insist(report["mu_F_GeV"] == MU and relative(report["Majorana_masses_GeV"], M_SPLIT) < 1e-12,
           "Fermion-threshold scale or spectrum differs from the Wilson benchmark")
    models = {model: handoff(model, args.run_dir, report["models"][model], args.low_scale)
              for model in MODEL_COUNTS}
    out = {
        "status": "MajoranaBCFiniteThresholdBenchmarkPassed",
        "fermion_report_sha256": sha(args.fermion_report),
        "mu_F_GeV": MU,
        "electroweak_scale_GeV": args.low_scale,
        "scalar_scale_choice": "Geometric mean of the running scalar eigenmasses, all scalars removed together",
        "starting_point": "Declared UV-side couplings evaluated at mu_F",
        "perturbative_scope": "Strict one-loop C5 is checked against the same-point direct UV leading-power "
                              "result. The matched background includes finite scalar mass shifts and "
                              "one-loop running. Its numerical result resums mass insertions and "
                              "selected higher-order effects. SMEFT observables use a fixed VEV.",
        "models": models,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for model, row in models.items():
        masses = row["scalar_masses_at_mu_S_GeV"][::4]
        sc = row["scalar_threshold_and_low_scale"]
        print(f"{model}: muS {row['mu_S_GeV']:.6f} GeV; scalar masses {masses[0]:.6f}, {masses[1]:.6f} GeV")
        print(f"  Strict C5 vs direct UV residual {row['checks']['strict_one_loop_same_UV_point']:.3e}; "
              f"max checks {max(*row['checks'].values(), *sc['relative_checks'].values()):.3e}")
        print(f"  Matched-background vs strict C5 shift {100*row['resummed_vs_strict_C5_fraction_of_strict_norm']:.6f}%")
        print("  Low-scale masses [eV]: " + ", ".join(f"{x:.8g}" for x in sc["SMEFT_finite_boundary"]["masses_eV"]))
    print(f"Report: {args.output}")


if __name__ == "__main__":
    main()
