"""Run the B(-1)/C(-1) one-loop Wilson benchmark on a fixed scalar background."""

from __future__ import annotations


import argparse
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

from Numerical.Pipeline import _baseline
from research.parallel_t3.background.general_batch1_api import decode_native, encode_native
from research.parallel_t3.complete.two_model_master_wilson_batch13 import sm_yukawa_tensor
from Numerical.matching.ScalarMatching import scalar_gauge_ward_residuals
from research.parallel_t3.wilson.coordinates import embed_c5
from research.running.All16ConditionalFullWilsonTrial import higgs_quartic, original_scalar_generators
from research.running.Aminus4EFT1Couplings import F_LABELS, gauge_generators
from Numerical.running.WilsonBeta import Couplings, collinear
from Numerical.running.Wilson import TensorBasis, gauge_ward_residual
from research.running.GeneralT3SequentialLeadingLog import decode
from RGE.running.weinberg.WeinbergRGE import sm_weinberg_beta
from validation.matching.CheckT3BCMajoranaIndexedLLSS import combine, load_archive, load_live, project
from validation.matching.CheckT3BCMajoranaScalarKineticBasis import (
    mixed_kinetic_bases, pl_yukawa_block, read_terms, trace_gram,
)
from validation.matching.CheckT3BCMajoranaScalarThreshold import (
    LAMBDA, MU_S, SCALAR_SQUARES, as_master, audit as audit_fixed_order,
    complex_matrix, portal_tensor, project_c5, scalar_bubble,
)
from research.matching.aminus4.RunT3A4DirectHardSoft import _run_smeft
from validation.matching.RunT3BCMajoranaLLSSGaugeYukawaAudit import CHIRAL, HBAR, M_SPLIT, MU
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import (
    MODEL_COUNTS, TOL, evaluate, flavour_rows, insist, llss, relative, select_part, sha,
)
from research.matching.self_bilinear.RunT3D2LLSSRunningBenchmark import beta_small, check_reduction

LEPTON_LABELS = tuple(label for label in F_LABELS if label.startswith(("L[", "ec[")))
LEPTON_BLOCK = np.array([F_LABELS.index(label) for label in LEPTON_LABELS])
LEPTONS = tuple(tuple(LEPTON_LABELS.index(f"L[{p},{w}]") for w in (1, 2)) for p in (1, 2, 3))
LI = np.array(LEPTONS).reshape(-1)
BASIS = TensorBasis(len(LEPTON_LABELS), 12, LEPTONS, (0, 1, 2, 3))


def full_couplings(model, sm, quartic):
    # SM inputs are Dirac matrices, with the doublet on the row.
    y = sm_yukawa_tensor({key: sm[key].conj() for key in ("ye", "yu", "yd")}, tuple(F_LABELS))
    fermion = gauge_generators()
    scalar = original_scalar_generators(model)
    pairs = tuple((sm[name], tuple(zip(fermion[group]["fermion"], scalar[group])))
                  for group, name in (("SU2", "g2"), ("U1", "gY"), ("SU3", "g3")))
    return Couplings(y, quartic, pairs)


def reduced_couplings(full):
    small = Couplings(full.yukawa[LEPTON_BLOCK[:, None], LEPTON_BLOCK], full.quartic, tuple(
        (g, tuple((t[np.ix_(LEPTON_BLOCK, LEPTON_BLOCK)], theta) for t, theta in pairs))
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


def rotated(c, r):
    full = np.eye(12)
    full[4:, 4:] = r
    return full @ c @ full.T


def rotate_quartic(q, r):
    full = np.eye(12)
    full[4:, 4:] = r
    return np.einsum("ai,bj,ck,dl,ijkl->abcd", full, full, full, full, q, optimize=True)


def flow(initial, point, rtol, *, mu_s=MU_S):
    scales = np.linalg.norm(initial.reshape(len(initial), -1), axis=1)
    insist(np.all(scales > 0), "Expected nonzero Wilson seeds")
    scale = scales[:, None, None, None, None]

    def rhs(t, flat):
        inputs = point(t) if callable(point) else point
        return (HBAR * np.stack([beta_small(c, inputs) for c in flat.reshape(initial.shape)])).ravel()

    out = solve_ivp(rhs, (np.log(MU), np.log(mu_s)), (initial / scale).ravel(),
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
            + evaluate(grouped["log"], values, M_SPLIT, 2*np.log(MU/M_SPLIT))
        )
    return out


def scalar_match(c, q, m2, *, mu_s=MU_S):
    return project_c5(llhh(c) + scalar_bubble(heavy_part(c), q[:4, :4, 4:, 4:], m2, mu_s))


def electroweak(c5, sm, low_scale, *, mu_s=MU_S):
    endpoint = {
        "scale_GeV": mu_s, "no_heavy_fermions_active": True,
        "native_eft1_rgbeta_couplings_at_muS": encode_native(sm),
    }
    data = _run_smeft(c5, endpoint, low_scale, boundary="B/C signed native Higgs-portal benchmark",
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


def benchmark_inputs(model, run_dir):
    source, registry, archived_tree, _ = load_archive(model)
    fit = audit_fixed_order(model, None)
    fixed_order = decode(fit["C5_at_scalar_threshold_GeVinv"]["sequential_strict_one_loop"])
    hard = decode(fit["C5_at_scalar_threshold_GeVinv"]["fermion_hard"])
    sm = {name: _baseline(name, mu_f=MU, mu_s=MU_S)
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
        live_coeff = combine(project(live, values, M_SPLIT, MU))
        insist(relative(live_coeff["PL", "tree"], tree) < TOL, "Indexed tree differs from archive")
        pieces["finite_four_Yukawa_LLSS"] = heavy_embedding(live_coeff["PL", "hard"])
        block = pl_yukawa_block(model, values)
        symmetric, triangular = mixed_kinetic_bases(trace_gram(block, .5 + 2*np.log(MU/M_SPLIT)))
        rotation = expm(.5 * HBAR * (triangular - symmetric))
        indexed_sha = sha(path)

    return PortalBenchmark(fixed_order, hard, tree, sm, full_quartic, m2,
                           pieces, rotation, indexed_sha, fit)


def audit(model, run_dir, low_scale):
    inputs = benchmark_inputs(model, run_dir)
    fixed_order, hard, tree = inputs.fixed_order, inputs.hard, inputs.tree
    sm, full_quartic, m2 = inputs.sm, inputs.quartic, inputs.mass2
    pieces, rotation = inputs.pieces, inputs.rotation
    indexed_sha, fit = inputs.indexed_sha, inputs.fixed_report
    full = full_couplings(model, sm, full_quartic)
    point = reduced_couplings(full)
    small = point[0]
    ew_generators = np.asarray([theta for _, group in full.gauge[:2] for _, theta in group])
    rotated_q = rotate_quartic(full_quartic, rotation)
    rotated_mass = rotation @ m2 @ rotation.T
    ward = scalar_gauge_ward_residuals(rotated_q, rotated_mass, ew_generators)
    insist(ward["passed"], f"{model}: scalar input violates a gauge Ward identity")

    pure_higgs = reduced_couplings(full_couplings(model, sm, sm["lambdaH"] * higgs_quartic(12)))
    beta_w = sm_weinberg_beta(
        gY=sm["gY"], g2_value=sm["g2"], g3=sm["g3"], lambdaH_value=sm["lambdaH"],
        ye=sm["ye"], yu=sm["yu"], yd=sm["yd"], K=hard,
    )[-1]
    # Keep only terms at the first nonzero loop order in the C5 expansion.
    # Loop corrections to the heavy LLSS coefficient would give a second loop
    # when inserted into the scalar bubble.
    linearized_hh = llhh(embed_c5(hard, BASIS) + HBAR * beta_small(heavy_embedding(tree), point)
                         * np.log(MU_S / MU))
    expanded = project_c5(linearized_hh + scalar_bubble(tree, full_quartic[:4, :4, 4:, 4:], m2, MU_S))
    checks = {
        "strict_expansion_of_full_Wilson_beta": relative(expanded, fixed_order),
        "one_loop_Weinberg_limit": relative(project_c5(llhh(beta_small(embed_c5(hard, BASIS), pure_higgs))),
                                             beta_w),
        "reduced_vs_full_Wilson_beta": check_reduction(sum(pieces.values()), full, point),
    }

    initial = np.stack(list(pieces.values()))
    moved_initial = np.stack([rotated(c, rotation) for c in initial])
    moved_point = reduced_couplings(full_couplings(model, sm, rotated_q))
    evolved, evals = flow(initial, point, 1e-9)
    moved, moved_evals = flow(moved_initial, moved_point, 1e-9)
    coarse, coarse_evals = flow(moved_initial, moved_point, 1e-7)
    for a, b, loose, key in zip(evolved, moved, coarse, pieces):
        checks[f"{key}_rotation_covariance"] = relative(rotated(a, rotation), b)
        checks[f"{key}_solver_convergence"] = relative(loose, b)
    checks["evolved_Wilson_gauge_Ward"] = max(
        gauge_ward_residual(sum(moved), t, theta) for _, group in small.gauge for t, theta in group
    )
    native_match = scalar_match(sum(evolved), full_quartic, m2)
    matrices = {key: scalar_match(c, rotated_q, rotated_mass) for key, c in zip(pieces, moved)}
    matrices["running_total"] = sum(matrices.values())
    matrices["strict_fixed_order"] = fixed_order
    checks["joint_scalar_threshold_basis_covariance"] = relative(matrices["running_total"], native_match)
    insist(max(checks.values()) < 1e-8, f"{model}: Wilson/SMEFT checks failed: {checks}")

    base, total = matrices["tree_and_hard"], matrices["running_total"]
    low = {name: electroweak(c5, sm, low_scale)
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, help="Optional B/C live indexed exports for finite four-Yukawa LLSS")
    parser.add_argument("--low-scale", type=float, default=91.1876)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not 0 < args.low_scale <= MU_S:
        parser.error("--low-scale must satisfy 0 < scale <= mu_S")
    models = {model: audit(model, args.run_dir, args.low_scale) for model in MODEL_COUNTS}
    report = {
        "status": "MajoranaPortalFrozenBackgroundWilsonAndSMEFTRunningPassed",
        "models": models,
        "scales_GeV": {"fermion": MU, "scalar": MU_S, "electroweak": args.low_scale},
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


if __name__ == "__main__":
    main()
