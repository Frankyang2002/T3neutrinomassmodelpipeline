"""Independent validation calculations: majorana eft1.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from Numerical.Pipeline import _baseline
from validation.rge.background.contracts import decode_native
from validation.rge.background.contracts import encode_native
from validation.rge.wilson.MasterBoundary import sm_yukawa_tensor
from Numerical.matching.ScalarMatching import scalar_gauge_ward_residuals
from validation.rge.wilson.basis import embed_c5
from validation.rge.background.ScalarTensorReference import higgs_quartic
from validation.rge.background.ScalarTensorReference import original_scalar_generators
from validation.rge.wilson.basis import F_LABELS as runt3bc_majorana_portal_running_F_LABELS
from validation.rge.wilson.basis import fermion_gauge_generators
from Numerical.running.WilsonBeta import Couplings
from Numerical.running.WilsonBeta import collinear
from Numerical.running.Wilson import TensorBasis
from Numerical.running.Wilson import gauge_ward_residual
from validation.rge.wilson.RunT3GeneralWilsonBoundary import decode_ordered_matrix as decode
from RGE.running.weinberg.WeinbergRGE import sm_weinberg_beta
from validation.matching.fermion.bc_majorana_llss import combine
from validation.matching.fermion.bc_majorana_llss import load_archive
from validation.matching.fermion.bc_majorana_llss import load_live
from validation.matching.fermion.bc_majorana_llss import project
from validation.matching.scalar.bc_majorana_scalar import checkt3bc_majorana_scalar_kinetic_basis_mixed_kinetic_bases as mixed_kinetic_bases
from validation.matching.scalar.bc_majorana_scalar import checkt3bc_majorana_scalar_kinetic_basis_pl_yukawa_block as pl_yukawa_block
from validation.matching.scalar.bc_majorana_scalar import checkt3bc_majorana_scalar_kinetic_basis_read_terms as read_terms
from validation.matching.scalar.bc_majorana_scalar import checkt3bc_majorana_scalar_kinetic_basis_trace_gram as trace_gram
from validation.matching.scalar.bc_majorana_scalar import LAMBDA
from validation.matching.scalar.bc_majorana_scalar import MU_S
from validation.matching.scalar.bc_majorana_scalar import SCALAR_SQUARES
from validation.matching.scalar.bc_majorana_scalar import as_master
from validation.matching.scalar.bc_majorana_scalar import audit as audit_fixed_order
from validation.matching.scalar.bc_majorana_scalar import complex_matrix
from validation.matching.scalar.bc_majorana_scalar import portal_tensor
from validation.matching.scalar.bc_majorana_scalar import project_c5
from validation.matching.scalar.bc_majorana_scalar import checkt3bc_majorana_scalar_threshold_scalar_bubble as scalar_bubble
from validation.matching.ReferenceContracts import run_reference_smeft
from validation.matching.fermion.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_CHIRAL as CHIRAL
from validation.matching.fermion.bc_majorana_llss import HBAR
from validation.matching.fermion.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_M_SPLIT as M_SPLIT
from validation.matching.fermion.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_MU as runt3bc_majorana_portal_running_MU
from validation.matching.fermion.bc_majorana_llss import MODEL_COUNTS
from validation.matching.fermion.bc_majorana_llss import TOL
from validation.matching.fermion.bc_majorana_llss import evaluate
from validation.matching.fermion.bc_majorana_llss import flavour_rows
from validation.matching.fermion.bc_majorana_llss import insist
from validation.matching.fermion.bc_majorana_llss import llss
from validation.matching.fermion.bc_majorana_llss import relative
from validation.matching.fermion.bc_majorana_llss import select_part
from validation.matching.fermion.bc_majorana_llss import sha
from itertools import permutations
from Numerical.running import evaluate_inputform_expression
from validation.rge.background.contracts import generalbatch1api__read_json as read_json
from Numerical.matching.ScalarMatching import mass_eigenbasis
from validation.rge.background.ContinuousScalarReference import GAUGE_NAMES
from validation.rge.background.ContinuousScalarReference import Q_IDX
from validation.rge.background.ContinuousScalarReference import beta
from validation.rge.background.ContinuousScalarReference import evolve
from validation.rge.background.ContinuousScalarReference import gauge_tensors
from validation.rge.background.ContinuousScalarReference import higgs_lambda
from validation.matching.fermion.bc_majorana_llss import ROOT

# RunT3BCMajoranaPortalRunning reference
LEPTON_LABELS = tuple(label for label in runt3bc_majorana_portal_running_F_LABELS if label.startswith(("L[", "ec[")))
runt3bc_majorana_portal_running_LEPTON_BLOCK = np.array([runt3bc_majorana_portal_running_F_LABELS.index(label) for label in LEPTON_LABELS])
LEPTONS = tuple(tuple(LEPTON_LABELS.index(f"L[{p},{w}]") for w in (1, 2)) for p in (1, 2, 3))
LI = np.array(LEPTONS).reshape(-1)
BASIS = TensorBasis(len(LEPTON_LABELS), 12, LEPTONS, (0, 1, 2, 3))


def runt3bc_majorana_portal_running_full_couplings(model, sm, quartic):
    # SM inputs are Dirac matrices, with the doublet on the row.
    y = sm_yukawa_tensor({key: sm[key].conj() for key in ("ye", "yu", "yd")}, tuple(runt3bc_majorana_portal_running_F_LABELS))
    fermion = fermion_gauge_generators()
    scalar = original_scalar_generators(model)
    pairs = tuple((sm[name], tuple(zip(fermion[group], scalar[group])))
                  for group, name in (("SU2", "g2"), ("U1", "gY"), ("SU3", "g3")))
    return Couplings(y, quartic, pairs)


def runt3bc_majorana_portal_running_reduced_couplings(full):
    small = Couplings(full.yukawa[runt3bc_majorana_portal_running_LEPTON_BLOCK[:, None], runt3bc_majorana_portal_running_LEPTON_BLOCK], full.quartic, tuple(
        (g, tuple((t[np.ix_(runt3bc_majorana_portal_running_LEPTON_BLOCK, runt3bc_majorana_portal_running_LEPTON_BLOCK)], theta) for t, theta in pairs))
        for g, pairs in full.gauge
    ))
    return small, collinear(full)[0] - collinear(small)[0]


def heavy_embedding(tree):
    result = np.zeros((BASIS.nf, BASIS.nf, 12, 12), dtype=complex)
    result[np.ix_(LI, LI, range(4, 12), range(4, 12))] = tree
    return result


def llhh(c):
    return as_master(c[np.ix_(LI, LI, range(4), range(4))])


def heavy_part(c):
    return c[np.ix_(LI, LI, range(4, 12), range(4, 12))]


def runt3bc_majorana_portal_running_rotated(c, r):
    full = np.eye(12)
    full[4:, 4:] = r
    return full @ c @ full.T


def runt3bc_majorana_portal_running_rotate_quartic(q, r):
    full = np.eye(12)
    full[4:, 4:] = r
    return np.einsum("ai,bj,ck,dl,ijkl->abcd", full, full, full, full, q, optimize=True)


def runt3bc_majorana_portal_running_flow(initial, point, rtol, *, mu_s=MU_S):
    from validation.rge.wilson.workflow import beta_small
    scales = np.linalg.norm(initial.reshape(len(initial), -1), axis=1)
    insist(np.all(scales > 0), "Expected nonzero Wilson seeds")
    scale = scales[:, None, None, None, None]

    def rhs(t, flat):
        from validation.rge.wilson.workflow import beta_small
        inputs = point(t) if callable(point) else point
        return (HBAR * np.stack([beta_small(c, inputs) for c in flat.reshape(initial.shape)])).ravel()

    out = solve_ivp(rhs, (np.log(runt3bc_majorana_portal_running_MU), np.log(mu_s)), (initial / scale).ravel(),
                    rtol=rtol, atol=rtol*1e-4, method="DOP853", max_step=1.)
    insist(out.success and np.isfinite(out.y).all(), "Scalar-EFT Wilson solver failed")
    return out.y[:, -1].reshape(initial.shape) * scale, out.nfev


def gauge_boundary(loop, registry, model, values, sm):
    out = np.zeros((6, 6, 8, 8), dtype=complex)
    for native, name in (("gL", "g2"), ("gY", "gY")):
        rows = [row for row in loop if CHIRAL["PL"] in row and f"Coupling[{native}," in row]
        insist(rows, f"Missing archived {native} LLSS terms")
        grouped = {
            part: [flavour_rows(row, registry, model, i) for i, row in enumerate(rows)
                   if select_part(row) == part]
            for part in ("constant", "log")
        }
        out += HBAR * sm[name]**2 * (
            evaluate(grouped["constant"], values, M_SPLIT, np.ones(3))
            + evaluate(grouped["log"], values, M_SPLIT, 2*np.log(runt3bc_majorana_portal_running_MU/M_SPLIT))
        )
    return out


def runt3bc_majorana_portal_running_scalar_match(c, q, m2, *, mu_s=MU_S):
    return project_c5(llhh(c) + scalar_bubble(heavy_part(c), q[:4, :4, 4:, 4:], m2, mu_s))


def runt3bc_majorana_portal_running_electroweak(c5, sm, low_scale, *, mu_s=MU_S):
    endpoint = {
        "scale_GeV": mu_s, "no_heavy_fermions_active": True,
        "native_eft1_rgbeta_couplings_at_muS": encode_native(sm),
    }
    data = run_reference_smeft(c5, endpoint, low_scale, boundary="B/C signed native Higgs-portal benchmark",
                      status="MajoranaPortalSMEFTBenchmark")
    data["renormalisable_boundary"] = "Tree continuity from the declared fixed-background SM benchmark"
    data["sm_yukawa_convention"] = "Dirac matrices with doublet-row indices"
    pmns = np.asarray(data["PMNS_abs"])
    c13 = np.sqrt(max(0., 1 - pmns[0, 2]**2))
    data["angles_12_13_23_deg"] = list(np.degrees(np.arctan2(
        [pmns[0, 1], pmns[0, 2], pmns[1, 2]], [pmns[0, 0], c13, pmns[2, 2]]
    )))
    return data


@dataclass(frozen=True)
class PortalBenchmark:
    fixed_order: np.ndarray
    hard: np.ndarray
    tree: np.ndarray
    sm: dict
    quartic: np.ndarray
    mass2: np.ndarray
    pieces: dict
    rotation: np.ndarray
    indexed_sha: str | None
    fixed_report: dict


def runt3bc_majorana_portal_running_benchmark_inputs(model, run_dir):
    source, registry, archived_tree, _ = load_archive(model)
    fit = audit_fixed_order(model, None)
    fixed_order = decode(fit["C5_at_scalar_threshold_GeVinv"]["sequential_strict_one_loop"])
    hard = decode(fit["C5_at_scalar_threshold_GeVinv"]["fermion_hard"])
    sm = {name: _baseline(name, mu_f=runt3bc_majorana_portal_running_MU, mu_s=MU_S)
          for name in ("gY", "g2", "g3", "lambdaH", "ye", "yu", "yd")}
    pot = source["tree"].with_name("eft1_after_F_scalar_quartic_seed.json")
    full_quartic = portal_tensor(pot, LAMBDA) + sm["lambdaH"] * higgs_quartic(12)
    m2 = np.diag(np.repeat(SCALAR_SQUARES, 4))

    tree_ops = [flavour_rows(row, registry, model, i) for i, row in enumerate(archived_tree)
                if CHIRAL["PL"] in row]
    rng = np.random.default_rng(42)
    values = {key: .15 * (rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3))) for key in ("y1", "y2")}
    tree = evaluate(tree_ops, values, M_SPLIT, np.ones(3))
    gauge = gauge_boundary(llss(source["loop"], loop=True), registry, model, values, sm)
    pieces = {"tree_and_hard": heavy_embedding(tree) + embed_c5(hard, BASIS),
              "finite_gauge_LLSS": heavy_embedding(gauge)}
    rotation = np.eye(8)
    indexed_sha = None
    if run_dir is not None:
        path = run_dir / model / "indexed_llss.json"
        live_registry, live_tree, live_loop, _ = load_live(path, model)
        live = [
            *read_terms(live_tree, live_registry, model, indexed=True, tree=True),
            *read_terms(live_loop, live_registry, model, indexed=True, tree=False),
        ]
        live_coeff = combine(project(live, values, M_SPLIT, runt3bc_majorana_portal_running_MU))
        insist(relative(live_coeff["PL", "tree"], tree) < TOL, "Indexed tree differs from archive")
        pieces["finite_four_Yukawa_LLSS"] = heavy_embedding(live_coeff["PL", "hard"])
        block = pl_yukawa_block(model, values)
        symmetric, triangular = mixed_kinetic_bases(trace_gram(block, .5 + 2*np.log(runt3bc_majorana_portal_running_MU/M_SPLIT)))
        rotation = expm(.5 * HBAR * (triangular - symmetric))
        indexed_sha = sha(path)

    return PortalBenchmark(fixed_order, hard, tree, sm, full_quartic, m2,
                           pieces, rotation, indexed_sha, fit)


def runt3bc_majorana_portal_running_audit(model, run_dir, low_scale):
    from validation.rge.wilson.workflow import check_reduction
    from validation.rge.wilson.workflow import beta_small
    inputs = runt3bc_majorana_portal_running_benchmark_inputs(model, run_dir)
    fixed_order, hard, tree = inputs.fixed_order, inputs.hard, inputs.tree
    sm, full_quartic, m2 = inputs.sm, inputs.quartic, inputs.mass2
    pieces, rotation = inputs.pieces, inputs.rotation
    indexed_sha, fit = inputs.indexed_sha, inputs.fixed_report
    full = runt3bc_majorana_portal_running_full_couplings(model, sm, full_quartic)
    point = runt3bc_majorana_portal_running_reduced_couplings(full)
    small = point[0]
    ew_generators = np.asarray([theta for _, group in full.gauge[:2] for _, theta in group])
    rotated_q = runt3bc_majorana_portal_running_rotate_quartic(full_quartic, rotation)
    rotated_mass = rotation @ m2 @ rotation.T
    ward = scalar_gauge_ward_residuals(rotated_q, rotated_mass, ew_generators)
    insist(ward["passed"], f"{model}: scalar input violates a gauge Ward identity")

    pure_higgs = runt3bc_majorana_portal_running_reduced_couplings(runt3bc_majorana_portal_running_full_couplings(model, sm, sm["lambdaH"] * higgs_quartic(12)))
    beta_w = sm_weinberg_beta(
        gY=sm["gY"], g2_value=sm["g2"], g3=sm["g3"], lambdaH_value=sm["lambdaH"],
        ye=sm["ye"], yu=sm["yu"], yd=sm["yd"], K=hard,
    )[-1]
    # Keep only terms at the first nonzero loop order in the C5 expansion.
    # Loop corrections to the heavy LLSS coefficient would give a second loop
    # when inserted into the scalar bubble.
    linearized_hh = llhh(embed_c5(hard, BASIS) + HBAR * beta_small(heavy_embedding(tree), point)
                         * np.log(MU_S / runt3bc_majorana_portal_running_MU))
    expanded = project_c5(linearized_hh + scalar_bubble(tree, full_quartic[:4, :4, 4:, 4:], m2, MU_S))
    checks = {
        "strict_expansion_of_full_Wilson_beta": relative(expanded, fixed_order),
        "one_loop_Weinberg_limit": relative(project_c5(llhh(beta_small(embed_c5(hard, BASIS), pure_higgs))),
                                             beta_w),
        "reduced_vs_full_Wilson_beta": check_reduction(sum(pieces.values()), full, point),
    }

    initial = np.stack(list(pieces.values()))
    moved_initial = np.stack([runt3bc_majorana_portal_running_rotated(c, rotation) for c in initial])
    moved_point = runt3bc_majorana_portal_running_reduced_couplings(runt3bc_majorana_portal_running_full_couplings(model, sm, rotated_q))
    evolved, evals = runt3bc_majorana_portal_running_flow(initial, point, 1e-9)
    moved, moved_evals = runt3bc_majorana_portal_running_flow(moved_initial, moved_point, 1e-9)
    coarse, coarse_evals = runt3bc_majorana_portal_running_flow(moved_initial, moved_point, 1e-7)
    for a, b, loose, key in zip(evolved, moved, coarse, pieces):
        checks[f"{key}_rotation_covariance"] = relative(runt3bc_majorana_portal_running_rotated(a, rotation), b)
        checks[f"{key}_solver_convergence"] = relative(loose, b)
    checks["evolved_Wilson_gauge_Ward"] = max(
        gauge_ward_residual(sum(moved), t, theta) for _, group in small.gauge for t, theta in group
    )
    native_match = runt3bc_majorana_portal_running_scalar_match(sum(evolved), full_quartic, m2)
    matrices = {key: runt3bc_majorana_portal_running_scalar_match(c, rotated_q, rotated_mass) for key, c in zip(pieces, moved)}
    matrices["running_total"] = sum(matrices.values())
    matrices["strict_fixed_order"] = fixed_order
    checks["joint_scalar_threshold_basis_covariance"] = relative(matrices["running_total"], native_match)
    insist(max(checks.values()) < 1e-8, f"{model}: Wilson/SMEFT checks failed: {checks}")

    base, total = matrices["tree_and_hard"], matrices["running_total"]
    low = {name: runt3bc_majorana_portal_running_electroweak(c5, sm, low_scale)
           for name, c5 in (("strict_fixed_order", fixed_order), ("running_tree_and_hard", base),
                            ("running_total", total))}
    low_base = decode_native(low["running_tree_and_hard"]["C5_low_GeVinv"])
    low_total = decode_native(low["running_total"]["C5_low_GeVinv"])
    return {
        "checks": checks,
        "scalar_gauge_Ward": ward,
        "Wilson_solver_evaluations": {"native": evals, "symmetric": moved_evals, "coarse": coarse_evals},
        "strict_fixed_order_vs_direct_UV": fit["checks"]["strict_sequential_vs_direct_UV_leading_power"],
        "C5_at_scalar_threshold_GeVinv": {key: complex_matrix(c) for key, c in matrices.items()},
        "running_vs_fixed_order_at_scalar_scale": relative(fixed_order, base),
        "finite_LLSS_shifts_over_running_base_at_scalar_scale": {
            key: float(np.linalg.norm(value) / np.linalg.norm(base))
            for key, value in matrices.items() if key.startswith("finite_")
        },
        "net_finite_LLSS_shift_over_running_base_at_low_scale": float(
            np.linalg.norm(low_total - low_base) / np.linalg.norm(low_base)
        ),
        "SMEFT": low,
        "fixed_SM_background": encode_native(sm),
        "indexed_source_sha256": indexed_sha,
        "archive_source_sha256": fit["source_sha256"],
    }


def runt3bc_majorana_portal_running_main():
    parser = argparse.ArgumentParser(description='Run the B(-1)/C(-1) one-loop Wilson benchmark on a fixed scalar background.')
    parser.add_argument("--run-dir", type=Path, help="Optional B/C live indexed exports for finite four-Yukawa LLSS")
    parser.add_argument("--low-scale", type=float, default=91.1876)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not 0 < args.low_scale <= MU_S:
        parser.error("--low-scale must satisfy 0 < scale <= mu_S")
    models = {model: runt3bc_majorana_portal_running_audit(model, args.run_dir, args.low_scale) for model in MODEL_COUNTS}
    report = {
        "status": "MajoranaPortalFrozenBackgroundWilsonAndSMEFTRunningPassed",
        "models": models,
        "scales_GeV": {"fermion": runt3bc_majorana_portal_running_MU, "scalar": MU_S, "electroweak": args.low_scale},
        "scope": "One-loop six-term Wilson evolution on fixed gauge, Yukawa, scalar mass and quartic "
                 "inputs. The quartics are the SM Higgs self coupling and the benchmark native Higgs "
                 "mixing portal. The finite four-Yukawa insertion uses the indexed exports when supplied. "
                 "Both heavy scalars are removed at one scale. SM plus Weinberg is evolved below that scale.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for model, row in models.items():
        low = row["SMEFT"]["running_total"]
        print(f"{model}: max running checks {max(row['checks'].values()):.3e}; "
              f"EFT1 running C5 shift {100*row['running_vs_fixed_order_at_scalar_scale']:.6f}%")
        print(f"  Net finite LLSS C5 shift at the low scale "
              f"{100*row['net_finite_LLSS_shift_over_running_base_at_low_scale']:.6f}%")
        print(f"  Masses [eV]: {', '.join(f'{mass:.8g}' for mass in low['masses_eV'])}")
        print(f"  Angles [deg]: {', '.join(f'{angle:.8g}' for angle in low['angles_12_13_23_deg'])}")
    print(f"Report: {args.output}")

# RunT3BCMajoranaCoupledBackground reference
runt3bc_majorana_coupled_background_F_LABELS = runt3bc_majorana_portal_running_F_LABELS
runt3bc_majorana_coupled_background_LEPTON_BLOCK = runt3bc_majorana_portal_running_LEPTON_BLOCK
runt3bc_majorana_coupled_background_MU = runt3bc_majorana_portal_running_MU
runt3bc_majorana_coupled_background_benchmark_inputs = runt3bc_majorana_portal_running_benchmark_inputs
runt3bc_majorana_coupled_background_electroweak = runt3bc_majorana_portal_running_electroweak
runt3bc_majorana_coupled_background_flow = runt3bc_majorana_portal_running_flow
runt3bc_majorana_coupled_background_full_couplings = runt3bc_majorana_portal_running_full_couplings
runt3bc_majorana_coupled_background_reduced_couplings = runt3bc_majorana_portal_running_reduced_couplings
runt3bc_majorana_coupled_background_rotate_quartic = runt3bc_majorana_portal_running_rotate_quartic
runt3bc_majorana_coupled_background_rotated = runt3bc_majorana_portal_running_rotated
runt3bc_majorana_coupled_background_scalar_match = runt3bc_majorana_portal_running_scalar_match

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
    full = runt3bc_majorana_coupled_background_full_couplings(model, sm_f, q_f)
    initial, _ = runt3bc_majorana_coupled_background_reduced_couplings(full)
    sectors = tuple(pairs for _, pairs in initial.gauge)

    def point(t):
        sm, _, q = at(float(np.clip(np.exp(t), mu_min, runt3bc_majorana_coupled_background_MU)))
        fy = sm_yukawa_tensor({name: sm[name].conj() for name in ("ye", "yu", "yd")}, tuple(runt3bc_majorana_coupled_background_F_LABELS))
        y = fy[runt3bc_majorana_coupled_background_LEPTON_BLOCK[:, None], runt3bc_majorana_coupled_background_LEPTON_BLOCK]
        gauge = tuple((sm[name], pairs) for name, pairs in zip(GAUGE_NAMES, sectors))
        quark_trace = 3 * sum(np.vdot(sm[name], sm[name]).real for name in ("yu", "yd"))
        quark = np.diag(np.r_[np.full(4, quark_trace), np.zeros(8)])
        return Couplings(y, q, gauge), quark

    return point


def run_background(model, data, mass, r, rtol):
    rotate_mass = np.eye(12)
    rotate_mass[4:, 4:] = r
    q_f = runt3bc_majorana_coupled_background_rotate_quartic(data.quartic, r)
    mass_f = rotate_mass @ mass @ rotate_mass.T
    at, n_background = evolve(model, data.sm, mass_f, q_f, runt3bc_majorana_coupled_background_MU, MU_S, rtol=rtol)
    w = np.stack([runt3bc_majorana_coupled_background_rotated(coeff, r) for coeff in data.pieces.values()])
    point = point_function(model, data.sm, q_f, at)
    evolved, n_wilson = runt3bc_majorana_coupled_background_flow(w, point, rtol)
    sm_s, mass_s, q_s = at(MU_S)
    return sm_s, mass_s, q_s, evolved, point(np.log(MU_S))[0], (n_background, n_wilson)


def runt3bc_majorana_coupled_background_audit(model, run_dir, low_scale):
    data = runt3bc_majorana_coupled_background_benchmark_inputs(model, run_dir)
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
    fixed_denorm, n_fixed = runt3bc_majorana_coupled_background_flow(initial, runt3bc_majorana_coupled_background_reduced_couplings(runt3bc_majorana_coupled_background_full_couplings(
        model, data.sm, data.quartic)), 1e-9)
    fixed = runt3bc_majorana_coupled_background_scalar_match(fixed_denorm.sum(axis=0), data.quartic, data.mass2)

    nat_sm, nat_mass, nat_q, nat_c, _, n_nat = run_background(model, data, mass_f, np.eye(8), 1e-9)
    sm, mass, q, c, final, n_sym = run_background(model, data, mass_f, data.rotation, 1e-9)
    lo_sm, lo_mass, lo_q, lo_c, _, n_coarse = run_background(model, data, mass_f, data.rotation, 2e-7)
    transformed_mass = np.eye(12)
    transformed_mass[4:, 4:] = data.rotation
    checks.update({
        "mass_rotation_covariance": relative(transformed_mass @ nat_mass @ transformed_mass.T, mass),
        "quartic_rotation_covariance": relative(runt3bc_majorana_coupled_background_rotate_quartic(nat_q, data.rotation), q),
        "background_SM_rotation_covariance": max(relative(nat_sm[k], sm[k]) for k in sm),
        "mass_solver_convergence": relative(lo_mass, mass),
        "quartic_solver_convergence": relative(lo_q, q),
        "SM_solver_convergence": max(relative(lo_sm[k], sm[k]) for k in sm),
    })
    for name, raw, new, rough in zip(data.pieces, nat_c, c, lo_c):
        checks[f"{name}_basis_covariance"] = relative(runt3bc_majorana_coupled_background_rotated(raw, data.rotation), new)
        checks[f"{name}_solver_convergence"] = relative(rough, new)
    mass2 = mass[4:, 4:]
    ward_end = scalar_gauge_ward_residuals(q, mass2, gauge[0])
    insist(ward_end["passed"], f"{model}: running scalar endpoint violates Ward identities")
    checks["running_Wilson_Ward"] = max(
        gauge_ward_residual(c.sum(axis=0), t, theta) for _, group in final.gauge for t, theta in group
    )
    c5 = {name: runt3bc_majorana_coupled_background_scalar_match(w, q, mass2) for name, w in zip(data.pieces, c)}
    total = sum(c5.values())
    checks["complete_scalar_match_basis_covariance"] = relative(
        runt3bc_majorana_coupled_background_scalar_match(nat_c.sum(axis=0), nat_q, nat_mass[4:, 4:]), total)
    insist(max(checks.values()) < 2e-8, f"{model}: coupled benchmark checks failed: {checks}")

    low = {name: runt3bc_majorana_coupled_background_electroweak(coeff, point, low_scale) for name, coeff, point in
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


def runt3bc_majorana_coupled_background_main():
    parser = argparse.ArgumentParser(description='Run the coupled B(-1)/C(-1) scalar-EFT background and Wilson benchmark.')
    parser.add_argument("--run-dir", type=Path, help="Directory with both live indexed LLSS exports")
    parser.add_argument("--low-scale", type=float, default=91.1876)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not 0 < args.low_scale <= MU_S:
        parser.error("--low-scale must satisfy 0 < scale <= mu_S")
    results = {model: runt3bc_majorana_coupled_background_audit(model, args.run_dir, args.low_scale) for model in MODEL_COUNTS}
    report = {
        "status": "MajoranaPortalCoupledScalarBackgroundBenchmarkPassed",
        "models": results,
        "scales_GeV": {"fermion": runt3bc_majorana_coupled_background_MU, "scalar": MU_S, "electroweak": args.low_scale},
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


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('RunT3BCMajoranaPortalRunning', 'RunT3BCMajoranaCoupledBackground')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.fermion.majorana_eft1 <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'RunT3BCMajoranaPortalRunning':
        runt3bc_majorana_portal_running_main()
    elif check == 'RunT3BCMajoranaCoupledBackground':
        runt3bc_majorana_coupled_background_main()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
