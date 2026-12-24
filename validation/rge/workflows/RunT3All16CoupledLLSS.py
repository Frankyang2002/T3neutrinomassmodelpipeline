"""Run baseline one-loop scalar-EFT flow and simultaneous scalar decoupling."""

from __future__ import annotations


import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from Numerical.running import evaluate_inputform_expression
from Numerical.Pipeline import _baseline
from validation.matching.background.general_batch1_api import decode_native, encode_native
from validation.matching.conditional.a4_direct_hard_soft import split_matchete_sum
from validation.matching.conditional.two_model_master_wilson_batch13 import sm_yukawa_tensor
from Numerical.matching.ScalarMatching import bubble_amplitude, extract_lepton_sectors, project_master
from Numerical.matching.ScalarMatching import mass_eigenbasis, scalar_gauge_ward_residuals
from validation.matching.scalar_thresholds.renormalisable import (
    fermion_gauge_matching, fermion_lepton_matching, scalar_threshold_audit,
)
from validation.rge.wilson.coordinates import embed_c5
from validation.rge.All16ConditionalFullWilsonTrial import decode_3, higgs_quartic, original_scalar_generators
from validation.rge.Aminus4EFT1Couplings import F_LABELS, gauge_generators
from validation.rge.BCScalarEFTBackground import beta, evolve, gauge_tensors, higgs_lambda, three_pairings
from Numerical.running.WilsonBeta import Couplings
from Numerical.running.Wilson import TensorBasis, gauge_ward_residual
from Numerical.running.WilsonBeta import six_term_beta_total
from RGE.running.weinberg.WeinbergRGE import sm_weinberg_beta
from validation.rge.CheckT3All16LLSSQuartic import classes, native_two_yukawa, potential_channels, sum_heavy
from validation.matching.CheckT3All16SignedBaselinePortal import (
    ALL_MODELS, HBAR, MASSES, MU_F, MU_S, PORTAL, REPRESENTATIONS, SCALAR_SQUARES, TOL,
    archived_data_dir, encode, insist, model_audit, original_basis, portal_tensor, quartic_tensor,
    read_json, relative, sha, tensor,
)
from validation.matching.aminus4.RunT3A4DirectHardSoft import _run_smeft
from validation.matching.workflows.RunT3All16IndexedLLSS import combine, load_archive, load_live, project, registry
from validation.matching.mixed.RunT3BCMajoranaEndToEnd import common_scalar_scale
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import llss
from validation.matching.self_bilinear.RunT3D2LLSSRunningBenchmark import beta_small
from validation.matching.T3FermionScalarThreshold import match_fermion_scalar

HIGGS = np.arange(4)
ROOT = Path(__file__).resolve().parents[3]
SM_NAMES = ("gY", "g2", "g3", "lambdaH", "ye", "yu", "yd")
LEPTON_LABELS = tuple(label for label in F_LABELS if label.startswith(("L[", "ec[")))
LEPTON_BLOCK = np.array([F_LABELS.index(label) for label in LEPTON_LABELS])
LEPTONS = np.array([[LEPTON_LABELS.index(f"L[{p},{w}]") for w in (1, 2)] for p in (1, 2, 3)])
INIT_QUARTIC = 0.03


def boundary(model, sm, values, indexed_path):
    """Assemble the native tree and all baseline finite Wilson boundary pieces."""
    data = archived_data_dir(model)
    wilson_path = data / "eft1_after_F_wilson_seed.json"
    potential_path = data / "eft1_after_F_scalar_quartic_seed.json"
    tree_path = data / "eft1_after_F_tree_inputform.txt"
    loop_path = data / "eft1_after_F_one_loop_inputform.txt"
    wilson, potential = read_json(wilson_path), read_json(potential_path)
    cgs = registry([*potential["CGRegistry"], *wilson["CGRegistry"]])
    basis = original_basis(model)
    d1, d2, _ = REPRESENTATIONS[model[0]]
    size = basis.total_dimension
    tensor_basis = TensorBasis(len(LEPTON_LABELS), size, tuple(map(tuple, LEPTONS)), tuple(HIGGS))
    heavy = np.arange(4, size)
    lepton_heavy = np.ix_(LEPTONS.ravel(), LEPTONS.ravel(), heavy, heavy)

    tree_by_f = np.zeros((len(MASSES), 6, 6, len(heavy), len(heavy)), complex)
    for row in llss(tree_path, loop=False):
        chirality, coeff = tensor(row, cgs, basis, values, "tree")
        if chirality == "PL":
            tree_by_f += coeff[:, :, :, 4:, 4:]
    tree = sum_heavy(1 / MASSES, tree_by_f)
    reference = model_audit(model, values)
    hard_hh = decode_3(reference["C5_GeVinv"]["F_hard"])
    pieces = {"tree_and_hard_LLHH": embed_c5(hard_hh, tensor_basis)}
    pieces["tree_and_hard_LLHH"][lepton_heavy] = tree

    grouped, _ = classes(llss(loop_path, loop=True))
    q_f = portal_tensor(potential, d1, d2) + sm["lambdaH"] * higgs_quartic(size)
    channels = {"gL": sm["g2"]**2, "gY": sm["gY"]**2}
    for name, rows in potential_channels(potential).items():
        q_f += INIT_QUARTIC * quartic_tensor(potential, rows, d1, d2, name, 1.)
        channels[name] = INIT_QUARTIC
    for name, coupling in channels.items():
        if name not in grouped:
            continue
        coeff = native_two_yukawa(grouped[name], name, cgs, basis, values, tree_by_f.shape)
        kernel = sum_heavy(1 / MASSES, coeff["PL", "constant"])
        kernel += sum_heavy(2 * np.log(MU_F / MASSES) / MASSES, coeff["PL", "log"])
        part = "finite_gauge" if name in ("gL", "gY") else "finite_scalar_quartic"
        if part not in pieces:
            pieces[part] = np.zeros_like(pieces["tree_and_hard_LLHH"])
        pieces[part][lepton_heavy] += HBAR * coupling * kernel

    if indexed_path is None:
        # Internal numerical regression using the common-mass archive.
        live, _ = load_archive(model)
        y4 = combine(project(live, values, np.full_like(MASSES, MU_F), MU_F))
        indexed_tree_residual = None
    else:
        live, _ = load_live(indexed_path, model)
        y4 = combine(project(live, values, MASSES, MU_F))
        indexed_tree_residual = relative(tree, y4["PL", "tree"])
        insist(indexed_tree_residual < TOL, f"{model}: indexed tree and portal reference disagree")
    pieces["finite_four_Yukawa"] = np.zeros_like(pieces["tree_and_hard_LLHH"])
    pieces["finite_four_Yukawa"][lepton_heavy] = y4["PL", "hard"]
    mass = np.diag(np.r_[np.full(4, -0.5 * sm["lambdaH"] * 246.22**2),
                        np.repeat(SCALAR_SQUARES, (2 * d1, 2 * d2))])
    return pieces, q_f, mass, reference, indexed_tree_residual


def coupling_factory(model):
    fermions = gauge_generators()
    scalars = original_scalar_generators(model)
    sectors = {
        name: tuple(zip(fermions[group]["fermion"], scalars[group]))
        for group, name in (("SU2", "g2"), ("U1", "gY"), ("SU3", "g3"))
    }
    reduced = {name: tuple((t[np.ix_(LEPTON_BLOCK, LEPTON_BLOCK)], theta) for t, theta in pairs)
               for name, pairs in sectors.items()}

    def at(sm, q, *, full=False):
        y = sm_yukawa_tensor({key: sm[key].conj() for key in ("ye", "yu", "yd")}, tuple(F_LABELS))
        if len(q) > y.shape[-1]:
            y = np.pad(y, ((0, 0), (0, 0), (0, len(q) - y.shape[-1])))
        if full:
            return Couplings(y, q, tuple((sm[name], pairs) for name, pairs in sectors.items()))
        small = Couplings(y[LEPTON_BLOCK[:, None], LEPTON_BLOCK], q,
                          tuple((sm[name], pairs) for name, pairs in reduced.items()))
        trace = 3 * sum(np.vdot(sm[name], sm[name]).real for name in ("yu", "yd"))
        return small, np.diag(np.r_[np.full(4, trace), np.zeros(len(q) - 4)])

    return at


def lepton_reduction_check(c, point, full):
    size = c.shape[-1]
    indices = np.ix_(LEPTON_BLOCK, LEPTON_BLOCK, range(size), range(size))
    embedded = np.zeros((len(F_LABELS), len(F_LABELS), size, size), complex)
    embedded[indices] = c
    got = six_term_beta_total(embedded, full)
    expected = np.zeros_like(got)
    expected[indices] = beta_small(c, point)
    return relative(expected, got)


def transport(seeds, point, *, rtol, mu_s=MU_S, mu_f=MU_F):
    initial = np.stack(seeds)
    norms = np.linalg.norm(initial.reshape(len(initial), -1), axis=1)
    scale = np.where(norms > 0, norms, 1.)[:, None, None, None, None]

    def rhs(t, flat):
        background = point(t)
        derivative = [beta_small(c, background) for c in flat.reshape(initial.shape)]
        return (HBAR * np.stack(derivative)).ravel()

    out = solve_ivp(rhs, (np.log(mu_f), np.log(mu_s)), (initial / scale).ravel(),
                    rtol=rtol, atol=rtol * 1e-4, method="DOP853", max_step=0.8)
    insist(out.success and np.isfinite(out.y).all(), "Wilson evolution failed")
    return out.y[:, -1].reshape(initial.shape) * scale, out.nfev


def scalar_match(wilson, quartic, mass, *, tree=None, mu_s=MU_S):
    """Match all scalar eigenstates together, using evolved LLSS unless tree is supplied."""
    size = len(mass)
    args = (LEPTONS, HIGGS, np.arange(4, size))
    hh, ss = extract_lepton_sectors(wilson, *args, number_of_real_scalars=size)
    if tree is not None:
        _, ss = extract_lepton_sectors(tree, *args, number_of_real_scalars=size)
    bubble = bubble_amplitude(ss, quartic[:4, :4, 4:, 4:], mass[4:, 4:], mu_s, detailed=False)
    return project_master(hh + bubble["amplitude"], tolerance=1e-9)[0], bubble["masses2"]


def run_smeft(c5, sm, low, *, mu_s=MU_S):
    point = {"scale_GeV": mu_s, "no_heavy_fermions_active": True,
             "native_eft1_rgbeta_couplings_at_muS": encode_native(sm)}
    result = _run_smeft(c5, point, low, boundary="T3 baseline real-scalar component matching",
                        status="All16CoupledScalarEFTBaseline")
    result["renormalisable_boundary"] = "Tree continuity from the evolved scalar-EFT endpoint"
    return result


def rgbeta_scalar_control(model, sm, mass, formulas, gauge):
    """Compare independent scalar beta projections where the archive basis is explicit."""
    d1, _, _ = REPRESENTATIONS[model[0]]
    split = 4 + 2 * d1
    species = np.repeat((0, 1, 2), (4, split - 4, len(mass) - split))
    projectors = [np.diag(species == i).astype(float) for i in (0, 1, 2)]
    control = {
        "lambdaH": (0, 0, sm["lambdaH"]),
        "lambdaS1": (1, 1, 0.07), "lambdaS2": (2, 2, 0.10),
        "lambdaH1": (0, 1, 0.03), "lambdaH2": (0, 2, 0.05), "lambda12": (1, 2, 0.08),
    }
    q = np.zeros((len(mass),) * 4)
    for a, b, value in control.values():
        u, v = projectors[a], projectors[b]
        term = np.einsum("ij,kl->ijkl", u, v)
        q += value * three_pairings(term if a == b else term + term.transpose(2, 3, 0, 1))
    mass = mass.copy()
    mass[:4, :4] = 0.
    env = {**dict.fromkeys(formulas, 0.), **sm, **{key: item[2] for key, item in control.items()},
           "mS1Sq": mass[4, 4], "mS2Sq": mass[split, split]}
    _, d_mass, d_q = beta(sm, mass, q, gauge)
    checks = {f"RGBeta_{name}": relative(value, evaluate_inputform_expression(formulas[name], env))
              for name, value in (("mS1Sq", d_mass[4, 4]), ("mS2Sq", d_mass[split, split]),
                                  ("lambdaH", higgs_lambda(d_q)))}
    potential = read_json(archived_data_dir(model) / "eft1_after_F_scalar_quartic_seed.json")
    portal = portal_tensor(potential, d1, (len(mass) - split) // 2)
    _, _, with_portal = beta(sm, mass, q + portal, gauge)
    expected = evaluate_inputform_expression(formulas["lambdaT3"], {**env, "lambdaT3": PORTAL}) / PORTAL
    got = np.vdot(portal, with_portal - d_q) / np.vdot(portal, portal)
    checks["RGBeta_portal_linear_beta"] = relative(got, expected)
    return checks


def audit(model, indexed_path, low, *, finite_thresholds=False, fermion_scalar=False):
    finite_thresholds = finite_thresholds or fermion_scalar
    sm = {name: _baseline(name, mu_f=MU_F, mu_s=MU_S) for name in SM_NAMES}
    rng = np.random.default_rng(42)
    values = {name: .15 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))) for name in ("y1", "y2")}
    pieces, q_f, mass_f, reference, tree_check = boundary(model, sm, values, indexed_path)
    gauge = gauge_tensors(model)
    rgb_path = archived_data_dir(model) / "eft1_rgbeta_rge.json"
    formulas = read_json(rgb_path)["report_betas"]
    beta_sm, _, _ = beta(sm, mass_f, q_f, gauge)
    checks = {f"RGBeta_{name}": relative(beta_sm[name], evaluate_inputform_expression(formulas[name], sm))
              for name in beta_sm}
    checks.update(rgbeta_scalar_control(model, sm, mass_f, formulas, gauge))
    pure_h = sm["lambdaH"] * higgs_quartic(len(q_f))
    _, _, beta_pure_h = beta(sm, mass_f, pure_h, gauge)
    sm_args = {**{name: sm[name] for name in ("gY", "g3", "ye", "yu", "yd")},
               "g2_value": sm["g2"], "lambdaH_value": sm["lambdaH"]}
    checks["SM_limit_lambdaH"] = relative(higgs_lambda(beta_pure_h),
                                          sm_weinberg_beta(**sm_args, K=np.zeros((3, 3)))[3])

    point = coupling_factory(model)
    inputs = point(sm, q_f)
    initial = list(pieces.values())
    total_initial = sum(initial)
    base = initial[0]
    tree = base.copy()
    tree[:, :, :4, :4] = 0.
    q_uv, mass_uv = q_f, mass_f
    checks["reduced_vs_full_Wilson_beta"] = lepton_reduction_check(total_initial, inputs, point(sm, q_f, full=True))
    only_hh = base - tree
    beta_hh = beta_small(only_hh, point(sm, pure_h))
    hh, _ = extract_lepton_sectors(beta_hh, LEPTONS, HIGGS, np.arange(4, len(q_f)),
                                   number_of_real_scalars=len(q_f))
    checks["SM_limit_Weinberg"] = relative(project_master(hh)[0],
                                           sm_weinberg_beta(**sm_args, K=decode_3(reference["C5_GeVinv"]["F_hard"]))[-1])
    if tree_check is not None:
        checks["live_vs_archive_tree"] = tree_check

    sm_f = sm
    threshold_report = {}
    threshold_sources = {}
    if finite_thresholds:
        data = archived_data_dir(model)
        uv_path = data / "uv_rgbeta_rge.json"
        source = data / "eft1_after_F_one_loop_inputform.txt"
        rows = split_matchete_sum(source.read_text(encoding="utf-8-sig"))
        delta, fermion_checks = fermion_gauge_matching(
            read_json(uv_path), {"report_betas": formulas}, rows,
            sm, MASSES, MU_F,
        )
        checks.update(fermion_checks)
        delta_ye, lepton_checks = fermion_lepton_matching(
            (data / "eft1_after_F_tree_inputform.txt").read_text(encoding="utf-8-sig"),
            rows, sm["ye"], values, MASSES, MU_F,
        )
        checks.update(lepton_checks)
        sm_f = {**sm, **{key: sm[key] + value for key, value in delta.items()}}
        sm_f["ye"] = sm["ye"] + delta_ye
        threshold_report["fermion_gauge_shift_below_minus_above"] = delta
        threshold_report["fermion_Ye_shift_below_minus_above"] = encode(delta_ye)
        threshold_sources[uv_path.name] = sha(uv_path)
    if fermion_scalar:
        scalars = np.arange(4, len(mass_f))
        llss_tree = tree[np.ix_(LEPTONS.ravel(), LEPTONS.ravel(), scalars, scalars)]
        mass_f, q_f, to_symmetric, threshold_checks, sources = match_fermion_scalar(
            ROOT, model, values, sm["ye"], MASSES, MU_F, mass_f, q_f, llss_tree, delta_ye, gauge[0]
        )
        initial = [to_symmetric @ c @ to_symmetric.T for c in initial]
        total_initial = sum(initial)
        threshold_report["fermion_scalar_matching"] = {
            "checks": threshold_checks,
            "scalar_masses_above_mu_F_GeV": np.sqrt(mass_eigenbasis(mass_uv[4:, 4:])[0]).tolist(),
            "scalar_masses_below_mu_F_GeV": np.sqrt(mass_eigenbasis(mass_f[4:, 4:])[0]).tolist(),
            "scalar_quartic_shift_norm": float(np.linalg.norm(q_f - q_uv)),
        }
        threshold_sources.update(sources)

    def solve(rtol, seeds):
        floor = min(MU_S, np.sqrt(mass_eigenbasis(mass_f[4:, 4:])[0].min()) / 2) if fermion_scalar else MU_S
        background, n_bg = evolve(model, sm_f, mass_f, q_f, MU_F, floor, rtol=rtol)
        mu_s, balance = common_scalar_scale(background, floor) if fermion_scalar else (MU_S, 0.)

        def at(t):
            g, _, q = background(float(np.clip(np.exp(t), floor, MU_F)))
            return point(g, q)

        result, n_w = transport(seeds, at, rtol=rtol, mu_s=mu_s)
        return background(mu_s), result, (n_bg, n_w), mu_s, balance

    (sm_s, mass_s, q_s), final, fine_evals, mu_s, balance = solve(1e-9, initial)
    (coarse_sm, coarse_mass, coarse_q), coarse, coarse_evals, coarse_mu_s, _ = solve(2e-7, [*initial, total_initial])
    if fermion_scalar:
        checks["scalar_scale_balance"] = balance
        checks["scalar_scale_solver_convergence"] = relative(coarse_mu_s, mu_s)
    strict = base + HBAR * np.log(mu_s / MU_F) * beta_small(tree, inputs)
    strict_c5, _ = scalar_match(strict, q_uv, mass_uv, tree=tree, mu_s=mu_s)
    checks["strict_vs_direct_UV"] = relative(strict_c5, decode_3(reference["C5_GeVinv"]["UV_radial_leading_power"]))
    checks["mass_solver_convergence"] = relative(coarse_mass, mass_s)
    checks["quartic_solver_convergence"] = relative(coarse_q, q_s)
    checks["SM_solver_convergence"] = max(relative(coarse_sm[key], sm_s[key]) for key in sm_s)
    checks["Wilson_solver_convergence"] = max(relative(a, b) for a, b in zip(coarse, final))
    checks["Wilson_superposition"] = relative(coarse[-1], coarse[:-1].sum(axis=0))
    for label, mass, q in (("initial", mass_f, q_f), ("endpoint", mass_s, q_s)):
        ward = scalar_gauge_ward_residuals(q, mass[4:, 4:], gauge[0])
        insist(ward["passed"], f"{model}: {label} scalar background fails the Ward test")
    total = final.sum(axis=0)
    checks["endpoint_Wilson_Ward"] = max(gauge_ward_residual(total, t, theta)
                                         for _, pairs in inputs[0].gauge[:2] for t, theta in pairs)
    c5, squared = scalar_match(total, q_s, mass_s, mu_s=mu_s)
    by_source = {name: scalar_match(c, q_s, mass_s, mu_s=mu_s)[0] for name, c in zip(pieces, final)}
    checks["scalar_matching_superposition"] = relative(sum(by_source.values()), c5)
    rotation = np.eye(len(mass_s))
    rotation[4:, 4:] = np.linalg.qr(rng.normal(size=mass_s[4:, 4:].shape))[0]
    rotated = np.einsum("ai,bj,ck,dl,ijkl->abcd", rotation, rotation, rotation, rotation, q_s, optimize=True)
    rotated_c5, _ = scalar_match(rotation @ total @ rotation.T, rotated, rotation @ mass_s @ rotation.T,
                                 mu_s=mu_s)
    checks["scalar_threshold_basis_covariance"] = relative(rotated_c5, c5)

    sm_below = sm_s
    if finite_thresholds:
        sm_below, scalar_report, scalar_checks = scalar_threshold_audit(mass_s, q_s, sm_s, gauge, mu_s)
        checks.update(scalar_checks)
        threshold_report["scalar_threshold"] = scalar_report
    insist(max(checks.values()) < 2e-8, f"{model}: running benchmark checks failed {checks}")

    low_all = run_smeft(c5, sm_below, low, mu_s=mu_s)
    low_base = run_smeft(by_source["tree_and_hard_LLHH"], sm_below, low, mu_s=mu_s)
    low_llss_shift = relative(decode_native(low_all["C5_low_GeVinv"]), decode_native(low_base["C5_low_GeVinv"]))
    if finite_thresholds:
        low_all["renormalisable_boundary"] = "Finite one-loop scalar-potential and gauge matching at muS"
        before = run_smeft(c5, sm_s, low, mu_s=mu_s)
        threshold_report["scalar_threshold_effect_on_low_C5"] = relative(
            decode_native(low_all["C5_low_GeVinv"]), decode_native(before["C5_low_GeVinv"])
        )
    return {
        "checks": checks,
        "four_Yukawa_input": "indexed split masses" if indexed_path is not None else "common-mass archive control",
        "low_scale_finite_LLSS_relative_shift": low_llss_shift,
        "running_vs_strict_relative_shift_at_muS": relative(c5, strict_c5),
        **({"mu_S_GeV": mu_s} if fermion_scalar else {}),
        "scalar_masses_GeV_at_muS": np.sqrt(squared).tolist(),
        "SMEFT": low_all,
        **({"renormalisable_thresholds": threshold_report} if finite_thresholds else {}),
        "C5_muS_GeVinv": {"total": encode(c5), "strict": encode(strict_c5),
                           **{key: encode(c) for key, c in by_source.items()}},
        "solver_evaluations": {"fine_background_and_Wilson": fine_evals, "coarse_background_and_Wilson": coarse_evals},
        "source_sha256": {**reference["source_sha256"], **threshold_sources, "eft1_rgbeta_rge.json": sha(rgb_path),
                          **({"indexed_llss.json": sha(indexed_path)} if indexed_path is not None else {})},
    }


def indexed_checksum_matches(source, fingerprint):
    raw = source.read_bytes()
    if sha256(raw).hexdigest() == fingerprint:
        return True
    lf = raw.replace(b"\r\n", b"\n")
    crlf = lf.replace(b"\n", b"\r\n")
    # Git normalises line endings when moving an export between Windows/Linux.
    return raw in (lf, crlf) and any(sha256(version).hexdigest() == fingerprint for version in (lf, crlf))


def indexed_source(model, run_dir, reuse_dirs, validated):
    row = validated["models"].get(model, {})
    insist(row.get("status") == "Passed", f"{model}: indexed threshold validation is pending")
    fingerprint = row["source_sha256"]["indexed_llss.json"]
    for directory in (run_dir, *reuse_dirs):
        path = directory / model / "indexed_llss.json"
        if path.is_file() and indexed_checksum_matches(path, fingerprint):
            return path
    raise FileNotFoundError(f"{model}: missing indexed source matching the validated checksum")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--indexed-run-dir", type=Path, required=True)
    parser.add_argument("--reuse-run-dir", type=Path, action="append", default=[])
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--model", choices=ALL_MODELS, action="append")
    parser.add_argument("--low-scale", type=float, default=91.1876)
    parser.add_argument("--finite-thresholds", action="store_true",
                        help="Apply finite gauge/Ye matching at muF and finite potential/gauge matching at muS")
    parser.add_argument("--fermion-scalar-matching", action="store_true",
                        help="Also match the scalar potential at muF and solve for a common scalar threshold")
    args = parser.parse_args()
    if not 0 < args.low_scale <= (MU_F if args.fermion_scalar_matching else MU_S):
        parser.error("--low-scale must be positive and at or below the matching scale")
    finite_thresholds = args.finite_thresholds or args.fermion_scalar_matching
    validated = read_json(args.indexed_run_dir / "summary.json")
    chosen = dict.fromkeys(args.model or ALL_MODELS)
    results = {}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    for model in chosen:
        try:
            source = indexed_source(model, args.indexed_run_dir, args.reuse_run_dir, validated)
            row = audit(model, source, args.low_scale, finite_thresholds=finite_thresholds,
                        fermion_scalar=args.fermion_scalar_matching)
            row["validated_indexed_source_sha256"] = validated["models"][model]["source_sha256"]["indexed_llss.json"]
            results[model] = {"status": "Passed", **row}
            print(f"{model}: max check {max(row['checks'].values()):.3e}; "
                  f"finite LLSS impact at low scale {100 * row['low_scale_finite_LLSS_relative_shift']:.6f}%", flush=True)
            if finite_thresholds:
                thresholds = row["renormalisable_thresholds"]
                scalar = thresholds["scalar_threshold"]["finite_shift_below_minus_above"]
                print(f"  delta mH^2 {scalar['mH_squared_GeV2']:+.6g} GeV^2; "
                      f"delta lambdaH {scalar['lambdaH']:+.6e}; "
                      f"scalar-threshold low C5 shift {100*thresholds['scalar_threshold_effect_on_low_C5']:.6g}%",
                      flush=True)
            if args.fermion_scalar_matching:
                match = thresholds["fermion_scalar_matching"]
                print(f"  muS {row['mu_S_GeV']:.6g} GeV; fermion–scalar check {max(match['checks'].values()):.3e}; "
                      f"same-point strict UV residual {row['checks']['strict_vs_direct_UV']:.3e}", flush=True)
        except (OSError, ValueError, RuntimeError, KeyError) as error:
            results[model] = {"status": "Failed", "reason": str(error)}
            print(f"{model}: FAILED, {error}", flush=True)
        count_passed = sum(r["status"] == "Passed" for r in results.values())
        report = {
            "requested": len(chosen), "passed": count_passed, "failed": len(results) - count_passed,
            "pending": len(chosen) - len(results), "models": results,
            "mu_F_GeV": MU_F, "mu_S_GeV": None if args.fermion_scalar_matching else MU_S, "low_scale_GeV": args.low_scale,
            "fermion_masses_GeV": MASSES.tolist(), "input_scalar_masses_GeV": np.sqrt(SCALAR_SQUARES).tolist(),
            "input_topology_portal": {"real": PORTAL.real, "imag": PORTAL.imag},
            "initial_archived_heavy_quartic_coefficient": INIT_QUARTIC,
            "finite_thresholds": finite_thresholds,
            "fermion_scalar_matching": args.fermion_scalar_matching,
            "scope": "Baseline y1/y2 and archived scalar directions in native coordinates. "
                     + ("Finite gauge, charged-lepton and scalar-potential matching at muF, followed by "
                        "finite Higgs-potential and gauge matching at the running scalar geometric mean. "
                        if args.fermion_scalar_matching else
                        "Finite gauge and charged-lepton Yukawa matching at muF, and finite Higgs-potential "
                        "and gauge matching at muS. The scalar potential at muF uses tree continuity. "
                        if finite_thresholds else "Renormalisable thresholds use tree continuity. ")
                     + "Low-scale masses use a fixed VEV. "
                     + "Wilson initial conditions use "
                     "finite one-loop matching. Evolved C5 includes the selected higher-order insertions from "
                     "one-loop LLSS evolution and scalar decoupling. The strict UV comparison is first order in loops.",
        }
        temporary = args.output.with_suffix(args.output.suffix + ".tmp")
        temporary.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        temporary.replace(args.output)
    print(f"Report: {args.output}")
    return 0 if count_passed == len(chosen) else 1


if __name__ == "__main__":
    raise SystemExit(main())
