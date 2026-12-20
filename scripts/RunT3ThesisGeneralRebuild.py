"""Rebuild the sequential thesis campaign with complex UV couplings."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from Numerical.core.GeneralCouplingLayout import spec_for
from physics.NeutrinoObservables import takagi_factorization
from scripts import RunT3ThesisSequentialRebuild as thesis
from scripts import T3ThesisSequentialEvaluator as solver
from scripts.RunT3GeneralSymbolicStudy import expected_yukawa


ROOT = thesis.ROOT.with_name("general_rebuild_v1")
REPORTS = thesis.REPORTS.with_name(ROOT.name)
EXTRA_DONOR = "D_-2"
HBAR_CHECK = 2e-8


def decode(values, name):
    return solver.chain.decode_native(values[name])


def encode(values):
    return {name: solver.chain.encode_native(value) for name, value in values.items()}


def relative_matrix(a, b):
    return solver.chain.relative(thesis.donor_plot.matrix(a), thesis.donor_plot.matrix(b))


def expanded_inputs(evaluator, old_fit, args):
    """Keep thesis mass scales and activate independent complex directions."""
    values = {**evaluator.values, **old_fit["fitted_yukawas"]}
    rng = np.random.default_rng(args.seed + thesis.MODELS.index(evaluator.model))

    def texture():
        draw = rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3))
        return draw / np.linalg.norm(draw)

    for name in thesis.YUKAWAS:
        y = decode(values, name)
        values.update(encode({name: y + args.yukawa_perturbation*np.linalg.norm(y)*texture()}))
    extra = expected_yukawa(evaluator.model)
    if extra:
        scale = np.linalg.norm(decode(values, extra.removesuffix("Conj")))
        values.update(encode({extra: args.conjugate_fraction*scale*texture()}))
    scalar_scale = min(values["mS1Sq"], values["mS2Sq"])
    for index, name in enumerate(sorted(evaluator.values)):
        if spec_for(name).kind != "complex":
            continue
        original = decode(values, name).item()
        if name.startswith("muT3General"):
            size = abs(original) or args.bilinear_fraction*scalar_scale
            value = (original or size) + 1j*args.scalar_phase_fraction*size
        else:
            size = abs(original) or 0.01
            sign = (-1)**index
            value = (original or size) + 1j*sign*args.scalar_phase_fraction*size
        values.update(encode({name: np.asarray(value)}))
    return values


def evaluate(evaluator, values, target):
    return solver.observables(evaluator.evaluate(values), target)


def mixing(angles, phase):
    s12, s13, s23 = np.sqrt(angles)
    c12, c13, c23 = np.sqrt(1-np.asarray(angles))
    upper, lower = s13*np.exp(1j*phase), s13*np.exp(-1j*phase)
    return np.array([
        [c12*c13, s12*c13, lower],
        [-s12*c23-c12*s23*upper, c12*c23-s12*s23*upper, s23*c13],
        [s12*s23-c12*c23*upper, -c12*s23-s12*c23*upper, c23*c13],
    ])


def matching_mix(current, angles):
    """Preserve the seed's Dirac phase and align irrelevant flavour row phases."""
    s13 = abs(current[0, 2])
    c13 = np.sqrt(max(1-s13**2, 0.0))
    if c13 < 1e-8:
        return mixing(angles, 0.)
    s12, s23 = abs(current[0, 1])/c13, abs(current[1, 2])/c13
    c12, c23 = np.sqrt(np.maximum(1-np.array([s12, s23])**2, 0.))
    product_sines = c12*s12*c23*s23*s13
    phase = 0.
    if product_sines > 1e-12:
        jarlskog = (current[0, 0]*current[1, 1]*current[0, 1].conjugate()*current[1, 0].conjugate()).imag
        cosine = (abs(current[1, 0])**2 - (s12*c23)**2 - (c12*s23*s13)**2)/(2*product_sines)
        phase = np.arctan2(jarlskog/(product_sines*c13**2), cosine)
    trial = mixing(angles, phase)
    for _ in range(5):
        for axis in (0, 1):
            factors = np.exp(1j*np.angle(np.sum(current*trial.conj(), axis=axis)))
            trial *= factors if axis == 0 else factors[:, None]
    return trial


def flavour_step(record, matrices, target):
    c5 = thesis.donor_plot.matrix(record["C5_low_gev_inv"])
    current, masses, _ = takagi_factorization(c5/np.linalg.norm(c5))
    if min(masses) <= 1e-8*max(masses):
        return matrices
    goals = dict(zip(target.observable_names, target.central_values, strict=True))
    angles = [goals[k] for k in ("sin2_theta12", "sin2_theta13", "sin2_theta23")]
    m1 = min(record["neutrino_masses_ev"])
    desired = np.sqrt(m1**2+np.array([0., goals["delta_m21_sq_ev2"], goals["delta_m3l_sq_ev2"]]))
    scale = np.sqrt(desired/np.sort(record["neutrino_masses_ev"]))
    transform = (matching_mix(current, angles)*scale) @ current.conj().T
    return transform @ matrices


def fit(evaluator, args, target, signature):
    model = evaluator.model
    old_path = args.reference_output/"fits"/f"{thesis.tag(model)}.json"
    signature = {**signature, "reference_fit": solver.chain.sha(old_path), "max_nfev": args.max_nfev}
    path = args.output/"fits"/f"{thesis.tag(model)}.json"
    previous = thesis.matching_record(path, signature)
    if previous is not None:
        return previous
    old = solver.chain.read_json(old_path)
    control = evaluate(evaluator, {**evaluator.values, **old["fitted_yukawas"]}, target)
    replay = relative_matrix(old["C5_low_gev_inv"], control["C5_low_gev_inv"])
    if replay > HBAR_CHECK:
        raise ValueError(f"{model}: thesis control changed by {replay:.3e}")

    values = expanded_inputs(evaluator, old, args)
    names = tuple(name for name in (*thesis.YUKAWAS, expected_yukawa(model)) if name is not None)
    start = np.stack([decode(values, name) for name in names])
    best = None
    calls, rejected = 0, 0

    def objective(matrices):
        nonlocal best, calls, rejected
        calls += 1
        try:
            result = evaluate(evaluator, {**values, **encode(dict(zip(names, matrices, strict=True)))}, target)
        except (ValueError, RuntimeError, np.linalg.LinAlgError, FloatingPointError) as exc:
            if best is None:
                raise
            rejected += 1
            if rejected == 1:
                print(f"{model}: first rejected trial: {exc}", flush=True)
            return np.full(len(target.observable_names), 1e6)
        if best is None or result["chi2"] < best[0]["chi2"]:
            best = result, matrices.copy()
        return np.asarray(result["whitened_residual"])

    objective(start)
    unfitted = best[0]
    for _ in range(4):
        if best[0]["chi2"] < args.polish_chi2:
            break
        previous_chi2 = best[0]["chi2"]
        objective(flavour_step(*best, target))
        if best[0]["chi2"] >= previous_chi2:
            break

    reason = "Full sequential objective after complex lepton flavour updates"
    if best[0]["chi2"] > thesis.CUT:
        start = best[1].copy()
        scales = np.maximum(np.linalg.norm(start, axis=(1, 2))/3, 1e-10)[:, None, None]

        def residual(vector):
            real, imag = vector.reshape(2, len(names), 3, 3)
            return objective((real+1j*imag)*scales)

        scaled = start/scales
        result = least_squares(residual, np.stack((scaled.real, scaled.imag)).ravel(),
                               max_nfev=args.max_nfev, diff_step=3e-4)
        reason = result.message

    data, matrices = best
    if min(np.linalg.norm(matrices, axis=(1, 2))) <= 0:
        raise ValueError(f"{model}: a required Yukawa vanished during the refit")
    fitted = encode(dict(zip(names, matrices, strict=True)))
    extra = expected_yukawa(model)
    off = None
    if extra:
        off = evaluate(evaluator, {**values, **fitted, **encode({extra: np.zeros((3, 3))})}, target)
    record = {
        **data, "model": model, "status": "Refitted", "initial_chi2": unfitted["chi2"],
        "final_chi2": data["chi2"], "accepted": bool(data["chi2"] <= thesis.CUT),
        "fitted_yukawas": fitted, "uv_inputs": {**values, **fitted}, "complex_seed_inputs": values,
        "thesis_control": control, "thesis_control_relative_C5_residual": replay,
        "expanded_before_refit": unfitted, "conjugate_zero_at_fixed_refit": off,
        "function_calls": calls, "rejected_trials": rejected, "optimizer_message": reason,
        "signature": signature,
    }
    thesis.save(path, record)
    return record


def fit_path(args, model):
    return args.output/"fits"/f"{thesis.tag(model)}.json"


def transfer(evaluator, args, target, sig, donor):
    model = evaluator.model
    recipient = thesis.require_fit(fit_path(args, model), args, model)
    source = thesis.require_fit(fit_path(args, donor), args, donor)
    extra = expected_yukawa(model)
    values = {**recipient["uv_inputs"], **{name: source["fitted_yukawas"][name] for name in thesis.YUKAWAS}}
    sig = {**sig, "donor_fit": solver.chain.sha(fit_path(args, donor)),
           "recipient_fit": solver.chain.sha(fit_path(args, model))}
    if extra:
        shared = thesis.require_fit(fit_path(args, EXTRA_DONOR), args, EXTRA_DONOR)
        values[extra] = shared["fitted_yukawas"]["y2Conj"]
        sig["conjugate_donor_fit"] = solver.chain.sha(fit_path(args, EXTRA_DONOR))
    path = thesis.donor_path(args, donor, model)
    if thesis.matching_record(path, sig) is not None:
        return
    cases = {k: solver.observables(v, target) for k, v in evaluator.stage_cases(values).items()}
    thesis.save(path, {"model": model, "donor": donor, "conjugate_donor": EXTRA_DONOR if extra else None,
                       "cases": cases, "signature": sig})


def zee_values(values, model, direction, gamma):
    shifted = thesis.zee_values(values, direction, gamma)
    extra = expected_yukawa(model)
    if extra is not None:
        # Apply the same factor to an ordinary Yukawa and its conjugate-scalar partner.
        powers = {"T1": (-.5, -.5), "T2": (0., -1.), "T3": (1., -1.)}
        power = powers[direction][0 if extra == "y1Conj" else 1]
        shifted.update(encode({extra: decode(values, extra)*gamma**power}))
    return shifted


def scan(evaluator, args, target, gamma, sig):
    model = evaluator.model
    fit = thesis.require_fit(fit_path(args, model), args, model)
    sig = {**sig, "fit": solver.chain.sha(fit_path(args, model)), "gamma_grid": gamma}
    path = args.output/"zee"/"models"/f"{thesis.tag(model)}.json"
    record = thesis.matching_record(path, sig) or {"model": model, "signature": sig, "points": {}}
    for direction, g in product(thesis.zee_format.DIRECTIONS, gamma):
        key = f"{direction}/{g:.16g}"
        if key in record["points"]:
            continue
        prediction = fit if g == 1. else evaluate(evaluator, zee_values(fit["uv_inputs"], model, direction, g), target)
        record["points"][key] = {"model": model, "direction": direction, "gamma": g, "status": "Success",
                                 "chi2": prediction["chi2"], **prediction["prediction"]}
        thesis.save(path, record)
    return len(record["points"])


def initialize(args, gamma):
    global options, grid, coordinates, target
    options, grid = args, gamma
    coordinates = solver.ReferenceCoordinates()
    target = thesis.OscillationFitTarget.from_json(args.target)


def worker(task):
    phase, model = task
    evaluator = solver.Evaluator(model, options, coordinates)
    sig = {**options.study, **evaluator.input_hashes}
    if phase == "fit":
        row = fit(evaluator, options, target, sig)
        print(f"{model}: {row['initial_chi2']:.5g} -> {row['chi2']:.5g}; {row['function_calls']} fit calls; "
              f"thesis C5 replay {row['thesis_control_relative_C5_residual']:.3e}", flush=True)
    elif phase == "transfer":
        for donor in thesis.DONORS:
            transfer(evaluator, options, target, sig, donor)
        print(f"{model}: donor transfers complete", flush=True)
    else:
        count = scan(evaluator, options, target, grid, sig)
        print(f"{model}: {count} sensitivity points complete", flush=True)


def append_report(args, gamma):
    thesis.render(args, gamma)
    summary = []
    for model in thesis.MODELS:
        row = thesis.require_fit(fit_path(args, model), args, model)
        extra = row["conjugate_zero_at_fixed_refit"]
        c5 = row["C5_low_gev_inv"]
        summary.append({"model": model, "accepted": row["accepted"], "thesis_chi2": row["thesis_control"]["chi2"],
                        "expanded_chi2_before_refit": row["initial_chi2"], "expanded_chi2_after_refit": row["chi2"],
                        "thesis_control_C5_residual": row["thesis_control_relative_C5_residual"],
                        "strict_uv_residual": row["strict_relative_residual"], "mu_S_GeV": row["mu_S_GeV"],
                        "m1_eV": row["neutrino_masses_ev"][0], "m2_eV": row["neutrino_masses_ev"][1],
                        "m3_eV": row["neutrino_masses_ev"][2], "extra_yukawa": expected_yukawa(model) or "",
                        "C5_shift_with_conjugate_zero": relative_matrix(c5, extra["C5_low_gev_inv"]) if extra else "",
                        **{k: v for k, v in row["prediction"].items()}})
    thesis.csvwrite(args.report_dir/"tables"/"general_refits.csv", summary)
    path = args.report_dir/"figure_manifest.json"
    manifest = solver.chain.read_json(path)
    manifest.update(physics="Sequential one-loop EFT at 100 GeV with general complex benchmark inputs",
                    general_inputs=args.study["benchmark"],
                    donor_policy="Transfer ordinary A(-4) or D(-2) Yukawas. Use the same fitted D(-2) conjugate matrix "
                                 "for both donor families in every eligible UV convention.",
                    sensitivity_policy="Scale conjugate Yukawa with its ordinary partner in the T1–T3 scan.")
    thesis.save(path, manifest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase", choices=("all", "fit", "transfer", "zee", "render"), default="all")
    parser.add_argument("--model", choices=thesis.MODELS, action="append")
    parser.add_argument("--fit-root", type=Path, default=solver.FIT_ROOT)
    parser.add_argument("--ad-beta-root", type=Path, default=solver.AD_BETAS)
    parser.add_argument("--bc-beta-root", type=Path, default=solver.bc.BETA_ROOT)
    parser.add_argument("--e-beta-root", type=Path, default=solver.e.BETA_ROOT)
    parser.add_argument("--reference-output", type=Path, default=thesis.ROOT)
    parser.add_argument("--output", type=Path, default=ROOT)
    parser.add_argument("--report-dir", type=Path, default=REPORTS)
    parser.add_argument("--target", type=Path, default=thesis.TARGET)
    parser.add_argument("--higgs-mass-squared-uv", type=float, default=-4000.)
    parser.add_argument("--max-nfev", type=int, default=12)
    parser.add_argument("--polish-chi2", type=float, default=1e-5)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--zee-points", type=int, default=11)
    parser.add_argument("--seed", type=int, default=426)
    parser.add_argument("--conjugate-fraction", type=float, default=.2)
    parser.add_argument("--yukawa-perturbation", type=float, default=.1)
    parser.add_argument("--bilinear-fraction", type=float, default=.01)
    parser.add_argument("--scalar-phase-fraction", type=float, default=.2)
    parser.add_argument("--include-poor", action="store_true")
    args = parser.parse_args()
    models = tuple(dict.fromkeys(args.model or thesis.MODELS))
    if args.model and args.phase in ("all", "render"):
        parser.error("A complete rebuild or render requires all 16 models")
    if args.output.resolve() == args.reference_output.resolve() or args.report_dir.resolve() == thesis.REPORTS.resolve():
        parser.error("Use separate output folders for the general rebuild")
    if min(args.jobs, args.max_nfev) < 1 or args.seed < 0:
        parser.error("Use positive job and iteration counts and a nonnegative seed")
    keys = ("seed", "conjugate_fraction", "yukawa_perturbation", "bilinear_fraction", "scalar_phase_fraction", "polish_chi2")
    benchmark = {name: getattr(args, name) for name in keys}
    if not all(np.isfinite(x) and x > 0 for k, x in benchmark.items() if k != "seed"):
        parser.error("Use finite positive benchmark strengths and tolerance")
    if thesis.OscillationFitTarget.from_json(args.target).ordering != "NO":
        parser.error("Use the thesis normal-ordering target")
    gamma = thesis.gamma_grid(.99, 1.01, args.zee_points)
    args.study = {"benchmark": benchmark, "target": solver.chain.sha(args.target),
                  "mh2_uv": args.higgs_mass_squared_uv, "solver": solver.chain.sha(Path(solver.__file__)),
                  "reference_runner": solver.chain.sha(Path(thesis.__file__)), "runner": solver.chain.sha(Path(__file__))}
    if args.phase != "render":
        phases = ("fit", "transfer", "zee") if args.phase == "all" else (args.phase,)
        if args.jobs == 1:
            initialize(args, gamma)
            for task in product(phases, models):
                worker(task)
        else:
            with ProcessPoolExecutor(args.jobs, initializer=initialize, initargs=(args, gamma)) as pool:
                for phase in phases:
                    list(pool.map(worker, product((phase,), models)))
    if args.phase in ("all", "render"):
        append_report(args, gamma)


if __name__ == "__main__":
    main()
