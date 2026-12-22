"""Refit, transfer, scan, and render the thesis with sequential EFT matching."""


import argparse
from itertools import product
import csv
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
from scipy.optimize import least_squares

from Numerical.observables.OscillationLikelihood import OscillationFitTarget
from Reports.studies import PlotT3SequentialThesisRefresh as donor_plot
from Reports.studies import RunT3EFT1LLSSThesisHeatmap as llss_plot
from research.orchestration.fits import RunT3Uniform001ZeeSensitivity as zee_format
from studies.analysis import T3ThesisSequentialEvaluator as solver
from research.orchestration.fits.RunT3GeneralZeeSensitivity import gamma_grid

MODELS = tuple(solver.chain.ALL_MODELS)
DONORS = tuple(donor_plot.DONORS)
ROOT = Path("output/parallel_t3/thesis_new_pipeline/sequential_rebuild_v1")
REPORTS = Path("Reports/output/thesis_new_pipeline/sequential_rebuild_v1")
TARGET = Path("configs/nufit_6_1_ic24_no.json")
CUT = donor_plot.FIT_THRESHOLD
YUKAWAS = ("y1", "y2")
FULL = "U1_E1_S1"


def tag(model):
    return model.replace("-", "m").replace("+", "p")


def encode_yukawas(vector):
    return {key: solver.chain.encode_native(matrix.astype(complex))
            for key, matrix in zip(YUKAWAS, np.asarray(vector).reshape(2, 3, 3), strict=True)}


def read_yukawas(values):
    y = np.stack([solver.chain.decode_native(values[name]) for name in YUKAWAS])
    if y.shape != (2, 3, 3) or np.any(abs(y.imag) > 1e-12):
        raise ValueError("Expected the thesis convention of two real UV Yukawa matrices")
    return y.real.ravel()


def csvwrite(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix+".tmp")
    with temp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def save(path, value):
    zee_format.atomic_json(path, value)


def matching_record(path, signature):
    if path.is_file():
        result = solver.chain.read_json(path)
        if result.get("signature") == signature:
            return result
    return None


def real_mixing_matrix(angles, phase_sign):
    s12, s13, s23 = np.sqrt(angles)
    c12, c13, c23 = np.sqrt(1-np.asarray(angles))
    s13 *= phase_sign
    return np.array([
        [c12*c13, s12*c13, s13],
        [-s12*c23-c12*s23*s13, c12*c23-s12*s23*s13, s23*c13],
        [s12*s23-c12*c23*s13, -c12*s23-s12*c23*s13, c23*c13],
    ])


def flavour_seed(data, vector, target):
    """Propose a real flavour transform. Always score it with full running."""
    c5 = donor_plot.matrix(data["C5_low_gev_inv"])
    pivot = c5.flat[np.argmax(abs(c5))]
    if pivot == 0:
        return None
    rephased = c5*np.exp(-1j*np.angle(pivot))
    if np.linalg.norm(rephased.imag) > 1e-5*np.linalg.norm(rephased.real):
        return None
    signed, current = np.linalg.eigh(rephased.real)
    order = np.argsort(abs(signed))
    current = current[:, order]
    masses = np.asarray(data["neutrino_masses_ev"])
    if min(masses) <= 0 or max(masses)/min(masses) > 1e5:
        return None
    goals = dict(zip(target.observable_names, target.central_values, strict=True))
    angles = [goals[k] for k in ("sin2_theta12", "sin2_theta13", "sin2_theta23")]
    wanted = np.sqrt(masses[0]**2 + np.array([0., goals["delta_m21_sq_ev2"], goals["delta_m3l_sq_ev2"]]))
    signs = tuple(np.asarray(x) for x in product((-1, 1), repeat=3))
    candidates = (row[:, None]*real_mixing_matrix(angles, phase_sign)*col
                  for phase_sign in (-1, 1) for row in signs for col in signs)
    mixing = min(candidates, key=lambda trial: np.linalg.norm(trial-current))
    rotation = (mixing*np.sqrt(wanted/masses)) @ current.T
    return (rotation @ vector.reshape(2, 3, 3)).ravel()


def fit(evaluator, target, args, signature, path):
    signature = {**signature, "max_nfev": args.max_nfev}
    saved = matching_record(path, signature)
    if saved is not None:
        return saved
    initial = read_yukawas(evaluator.values)
    scales = np.repeat(np.maximum(np.linalg.norm(initial.reshape(2, 9), axis=1)/3, 1e-8), 9)
    best = None
    calls, rejected = 0, 0

    def objective(vector):
        nonlocal best, calls, rejected
        calls += 1
        physical = vector*scales
        try:
            data = solver.observables(
                evaluator.evaluate({**evaluator.values, **encode_yukawas(physical)}), target
            )
        except (ValueError, RuntimeError, np.linalg.LinAlgError, FloatingPointError) as exc:
            if best is None:
                raise
            rejected += 1
            if rejected == 1:
                print(f"  first rejected fit trial: {exc}", flush=True)
            return np.full(len(target.observable_names), 1e6+float(np.linalg.norm(vector)))
        if best is None or data["chi2"] < best[0]["chi2"]:
            best = data, physical.copy()
        return np.asarray(data["whitened_residual"])

    objective(initial/scales)
    start_chi2 = best[0]["chi2"]
    if args.max_nfev:
        start_mass = best[0]["prediction"]["delta_m3l_sq_ev2"]
        target_mass = float(target.central_values[target.observable_names.index("delta_m3l_sq_ev2")])
        if start_mass > 0 and target_mass > 0:
            common_scale = (target_mass/start_mass)**0.25
            objective(initial*common_scale/scales)
        for _ in range(3):
            guess = flavour_seed(*best, target)
            if guess is None:
                break
            previous = best[0]["chi2"]
            objective(guess/scales)
            if best[0]["chi2"] <= CUT or best[0]["chi2"] >= previous:
                break
        if best[0]["chi2"] <= CUT:
            reason = "Full-pipeline evaluation of an adjusted Yukawa point met the thesis screening cut"
        else:
            result = least_squares(objective, best[1]/scales, diff_step=3e-4, max_nfev=args.max_nfev)
            reason = result.message
    else:
        reason = "Saved Yukawas evaluated for smoke testing"

    data, vector = best
    out = {
        **data, "model": evaluator.model, "initial_chi2": start_chi2,
        "final_chi2": data["chi2"], "fitted_yukawas": encode_yukawas(vector),
        "status": "Refitted" if args.max_nfev else "SavedYukawas",
        "accepted": bool(args.max_nfev and data["chi2"] <= CUT),
        "function_calls": calls, "rejected_trials": rejected,
        "optimizer_message": reason, "signature": signature,
    }
    save(path, out)
    return out


def refit_record(args, model):
    return solver.chain.read_json(args.output/"fits"/f"{tag(model)}.json")


def require_fit(path, args, model):
    record = solver.chain.read_json(path)
    if record.get("model") != model:
        raise ValueError(f"Wrong fit model in {path}")
    if any(record["signature"].get(k) != v for k, v in args.study.items()):
        raise ValueError(f"{model}: saved fit uses different study inputs")
    if not record.get("accepted") and not args.include_poor:
        raise ValueError(f"{model}: chi2={record['chi2']:.8g}, fit is provisional. "
                         "Increase --max-nfev or pass --include-poor for diagnostic plots.")
    return record


def stage_rows(model, cases):
    full = cases[FULL]["prediction"]
    rows = []
    for stage, case in solver.CASES.items():
        for name, value in full.items():
            frozen = cases[case]["prediction"][name]
            if not frozen:
                raise ValueError(f"{model}: undefined {stage} comparison for {name}")
            rows.append({"model": model, "switch": stage, "observable": name,
                         "full_value": value, "frozen_value": frozen,
                         "relative_change_percent": 100*(value-frozen)/frozen,
                         "comparison_kind": "independently_evolved_running_stage"})
    return rows


def donor_path(args, donor, model):
    return args.output/"transfers"/tag(donor)/f"{tag(model)}.json"


def transfer(evaluator, target, args, signature, donor):
    model = evaluator.model
    fit_path = args.output/"fits"/f"{tag(donor)}.json"
    fit = require_fit(fit_path, args, donor)
    signature = {**signature, "donor_fit": solver.chain.sha(fit_path)}
    path = donor_path(args, donor, model)
    saved = matching_record(path, signature)
    if saved is not None:
        return saved
    values = {**evaluator.values, **fit["fitted_yukawas"]}
    cases = {name: solver.observables(case, target)
             for name, case in evaluator.stage_cases(values).items()}
    result = {"model": model, "donor": donor, "cases": cases, "signature": signature}
    save(path, result)
    return result


def zee_values(values, direction, gamma):
    portal, a, b = {
        "T1": (gamma, gamma**-0.5, gamma**-0.5),
        "T2": (gamma, 1.0, gamma**-1),
        "T3": (1.0, gamma, gamma**-1),
    }[direction]
    lam = solver.chain.decode_native(values["lambdaT3"]).item()
    return {
        **values,
        "lambdaT3": solver.chain.encode_native(lam*portal),
        "y1": solver.chain.encode_native(solver.chain.decode_native(values["y1"])*a),
        "y2": solver.chain.encode_native(solver.chain.decode_native(values["y2"])*b),
    }


def scan(evaluator, target, args, signature, gamma):
    model = evaluator.model
    fit_path = args.output/"fits"/f"{tag(model)}.json"
    fit = require_fit(fit_path, args, model)
    signature = {**signature, "fit": solver.chain.sha(fit_path), "gamma_grid": gamma}
    path = args.output/"zee"/"models"/f"{tag(model)}.json"
    prior = matching_record(path, signature) or {"model": model, "signature": signature, "points": {}}
    points = prior["points"]
    values = {**evaluator.values, **fit["fitted_yukawas"]}
    centre = None
    for direction in zee_format.DIRECTIONS:
        for g in gamma:
            key = f"{direction}/{g:.16g}"
            if key in points:
                continue
            if g == 1.0:
                if centre is None:
                    centre = solver.observables(evaluator.evaluate(values), target)
                    frozen = donor_plot.matrix(fit["C5_low_gev_inv"])
                    if solver.chain.relative(donor_plot.matrix(centre["C5_low_gev_inv"]), frozen) >= 2e-8:
                        raise ValueError(f"{model}: gamma=1 does not reproduce its fit")
                result = centre
            else:
                result = solver.observables(evaluator.evaluate(zee_values(values, direction, g)), target)
            points[key] = {"model": model, "direction": direction, "gamma": g,
                           "status": "Success", "chi2": result["chi2"], **result["prediction"]}
            save(path, prior)
    return prior


def llss_rows(donor, records):
    rows = []
    names = dict(zip(llss_plot.OBSERVABLES, (
        "delta_m21_sq_ev2", "delta_m3l_sq_ev2", "sin2_theta12", "sin2_theta13", "sin2_theta23"
    ), strict=True))
    for record in records:
        cases = record["cases"]
        full, frozen, off = (cases[k]["prediction"] for k in (FULL, "U1_E0_S1", "LLSS_MIXING_OFF"))
        baseline = {k: (full[v], frozen[v], llss_plot.percentage(full[v], frozen[v])) for k, v in names.items()}
        rows.append(llss_plot.make_row(donor, record["model"], baseline,
                                       {k: off[v] for k, v in names.items()}, source="SequentialEFT"))
    return rows


WORKFLOW_MODULES = {'PlotT3GeneralZeeOvals': 'Reports.studies.PlotT3GeneralZeeOvals', 'PlotT3SplitZeeSensitivity': 'Reports.studies.PlotT3SplitZeeSensitivity', 'PlotT3OscillationHeatmaps': 'Reports.studies.PlotT3OscillationHeatmaps'}


def invoke(module, *args):
    subprocess.run([sys.executable, "-X", "utf8", "-m", WORKFLOW_MODULES[module], *map(str, args)], check=True)


def render(args, gamma):
    dst = args.report_dir
    fits = {m: require_fit(args.output/"fits"/f"{tag(m)}.json", args, m) for m in MODELS}
    transfers = {
        d: [solver.chain.read_json(donor_path(args, d, m)) for m in MODELS]
        for d in DONORS
    }
    figures = dst/"figures"
    figures.mkdir(parents=True, exist_ok=True)
    dataset = {"fits": fits, "results": {}}
    for donor, records in transfers.items():
        dataset["results"][donor] = {}
        rows = []
        for record in records:
            model = record["model"]
            if record["signature"]["donor_fit"] != solver.chain.sha(args.output/"fits"/f"{tag(donor)}.json"):
                raise ValueError(f"{donor}/{model}: donor fit has changed since transfer")
            cases = record["cases"]
            case_rows = list(stage_rows(model, cases))
            rows.extend(case_rows)
            adapted = {}
            for name, row in cases.items():
                masses = dict(zip(("m1_ev", "m2_ev", "m3_ev"), row["neutrino_masses_ev"], strict=True))
                adapted[name] = {
                    "observables": {**row["prediction"], **masses, "chi2": row["chi2"]},
                    "C5_at_muLow": row["C5_low_gev_inv"],
                }
            dataset["results"][donor][model] = {"cases": adapted, "stage_effects": {
                stage: {r["observable"]: {"percent": r["relative_change_percent"]}
                        for r in case_rows if r["switch"] == stage}
                for stage in solver.CASES
            }}

        donor_out = dst/"section_5_2"/tag(donor)
        csv_path = donor_out/"csv"/"running_comparisons.csv"
        csvwrite(csv_path, rows)
        invoke("PlotT3OscillationHeatmaps", "--input", csv_path,
               "--plot-dir", donor_out/"plots", "--csv-dir", donor_out/"csv")
        for key, obs in (("5_2", donor_plot.MIXING), ("5_3", donor_plot.SPLITTINGS)):
            donor_plot.draw_heatmap(figures, dataset, donor, obs, key)

        iso = dst/"llss_mixing"/tag(donor)
        iso.mkdir(parents=True, exist_ok=True)
        comparisons = llss_rows(donor, records)
        csvwrite(iso/"thesis_consistent_three_way.csv", comparisons)
        style = llss_plot.style_from_args(SimpleNamespace(
            font_size=14.0, figure_width=21.0, row_height=0.57, dpi=300,
            axis_label_fontsize=None, bottom_tick_fontsize=None, top_tick_fontsize=None,
            y_tick_fontsize=None, cell_fontsize=None, colorbar_fontsize=None,
        ))
        llss_plot.plot_three_way(comparisons, MODELS, iso, style)

    tables = donor_plot.output_tables(dst, dataset)
    for name in ("table_B1_Dm2_observables.tex", "table_B2_Am4_observables.tex"):
        path = dst/"tables"/name
        lines = path.read_text(encoding="utf-8").splitlines()
        if lines[-1].startswith("% Conditional sequential soft-sector fit"):
            lines[-1] = "% Sequential EFT matching, with the reference Yukawas held fixed across models."
            path.write_text("\n".join(lines)+"\n", encoding="utf-8")
    donor_plot.fig_alignment(figures, tables["matrix_rows"])
    donor_plot.fig_fit_quality(figures, fits)

    scan_dir = args.output/"zee"
    rows, summaries = [], []
    for model in MODELS:
        scan_path = scan_dir/"models"/f"{tag(model)}.json"
        record = solver.chain.read_json(scan_path)
        fit_path = args.output/"fits"/f"{tag(model)}.json"
        if record["signature"]["fit"] != solver.chain.sha(fit_path) or record["signature"]["gamma_grid"] != gamma:
            raise ValueError(f"{model}: stale Zee points")
        points = sorted(record["points"].values(), key=lambda r: (r["direction"], r["gamma"]))
        if len(points) != 3*len(gamma):
            raise ValueError(f"{model}: incomplete Zee points")
        rows.extend(points)
        summaries.append({"model": model, "status": "Complete", "failed_points": 0,
                          "computed_points": len(points), "successful_points": len(points),
                          "matching": "Sequential EFT", "baseline_chi2_saved": fits[model]["chi2"]})
    zee_format.atomic_csv(scan_dir/"points.csv", rows)
    save(scan_dir/"summary.json", {
        "schema": "t3-general-zee-compensated-sensitivity-sequential-v1",
        "models": summaries, "model_order": list(MODELS), "gamma_grid": gamma,
        "full_sequential_fermion_then_scalar_matching_performed": True,
    })
    invoke("PlotT3GeneralZeeOvals", "--source", scan_dir, "--nufit", args.target,
           "--output-dir", dst/"section_5_3"/"zee_ovals")
    invoke("PlotT3SplitZeeSensitivity", "--source", scan_dir, "--nufit", args.target,
           "--output-dir", dst/"section_5_3"/"solar_atmospheric")
    for folder in ("zee_ovals", "solar_atmospheric"):
        path = dst/"section_5_3"/folder/"provenance.json"
        provenance = solver.chain.read_json(path)
        provenance["physics_scope"] = "Sequential one-loop EFT with individual refitted UV Yukawas"
        provenance["sequential_scan_summary_sha256"] = solver.chain.sha(scan_dir/"summary.json")
        save(path, provenance)
    thesis_figures = {
        "5.2": "section_5_2/A_m4/plots/oscillation_mixing_heatmap_percent.png",
        "5.3": "section_5_2/A_m4/plots/oscillation_masssq_heatmap_percent.png",
        "5.4": "llss_mixing/A_m4/plots/all16_masssq_heatmap_percent.png",
        "5.5": "section_5_3/solar_atmospheric/zee_focus_solar_atmospheric_B_m1_C_m1_A_m4_experiment.png",
        "B.1": "section_5_2/D_m2/plots/oscillation_mixing_heatmap_percent.png",
        "B.2": "section_5_2/D_m2/plots/oscillation_masssq_heatmap_percent.png",
        "B.3": "llss_mixing/D_m2/plots/all16_masssq_heatmap_percent.png",
        "B.4": "section_5_3/solar_atmospheric/zee_all16_solar_experiment.png",
        "B.5": "section_5_3/solar_atmospheric/zee_all16_atmospheric_experiment.png",
        "B.6": "section_5_3/solar_atmospheric/zee_all16_solar_trajectory.png",
        "B.7": "section_5_3/solar_atmospheric/zee_all16_atmospheric_trajectory.png",
    }
    for relative in thesis_figures.values():
        if not (dst/relative).is_file():
            raise FileNotFoundError(dst/relative)
    save(dst/"figure_manifest.json", {
        "physics": "Sequential one-loop EFT at 100 GeV",
        "thesis_figure_files": thesis_figures,
        "donors": list(DONORS), "models": list(MODELS), "gamma_grid": gamma,
        "provisional_fits": [m for m in MODELS if not fits[m]["accepted"]],
        "inputs": str(args.output.resolve()),
    })
    print(f"Thesis reports: {dst}", flush=True)


def worker_setup(args, gamma):
    global _worker_args, _worker_gamma, _worker_target, _worker_coordinates
    _worker_args, _worker_gamma = args, gamma
    _worker_target = OscillationFitTarget.from_json(args.target)
    _worker_coordinates = solver.ReferenceCoordinates()


def run_task(task):
    phase, model = task
    args, target, gamma = _worker_args, _worker_target, _worker_gamma
    evaluator = solver.Evaluator(model, args, _worker_coordinates)
    signature = {**args.study, **evaluator.input_hashes}
    if phase == "fit":
        record = fit(evaluator, target, args, signature, args.output/"fits"/f"{tag(model)}.json")
        print(f"{model}: {record['status']}; chi2 {record['initial_chi2']:.7g} -> "
              f"{record['final_chi2']:.7g}; calls={record['function_calls']}", flush=True)
    elif phase == "transfer":
        for donor in DONORS:
            transfer(evaluator, target, args, signature, donor)
            print(f"{model}: fixed {donor} Yukawa transfer ready", flush=True)
    else:
        result = scan(evaluator, target, args, signature, gamma)
        print(f"{model}: {len(result['points'])} Zee points ready", flush=True)


def run_phase(phase, models, args, pool):
    tasks = [(phase, model) for model in models]
    list(map(run_task, tasks) if pool is None else pool.map(run_task, tasks))
    if phase == "fit":
        fits = [refit_record(args, model) for model in models]
        print(f"Fit checkpoints: {args.output/'fits'}; "
              f"{sum(record['accepted'] for record in fits)}/{len(fits)} meet chi2 <= {CUT}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase", choices=("all", "fit", "transfer", "zee", "render"), default="all")
    parser.add_argument("--model", choices=MODELS, action="append")
    parser.add_argument("--fit-root", type=Path, default=solver.FIT_ROOT)
    parser.add_argument("--ad-beta-root", type=Path, default=solver.AD_BETAS)
    parser.add_argument("--bc-beta-root", type=Path, default=solver.bc.BETA_ROOT)
    parser.add_argument("--e-beta-root", type=Path, default=solver.e.BETA_ROOT)
    parser.add_argument("--output", type=Path, default=ROOT)
    parser.add_argument("--report-dir", type=Path, default=REPORTS)
    parser.add_argument("--target", type=Path, default=TARGET)
    parser.add_argument("--higgs-mass-squared-uv", type=float, default=-4000.)
    parser.add_argument("--max-nfev", type=int, default=20,
                        help="Optimizer evaluation budget per model; 0 evaluates saved Yukawas for a smoke test")
    parser.add_argument("--zee-points", type=int, default=11)
    parser.add_argument("--jobs", type=int, default=1, help="Parallel model workers")
    parser.add_argument("--include-poor", action="store_true", help="Allow provisional fits in diagnostic figures")
    args = parser.parse_args()
    if args.max_nfev < 0 or args.jobs < 1 or not np.isfinite(args.higgs_mass_squared_uv):
        parser.error("Expected nonnegative max-nfev, positive jobs and finite UV Higgs mass squared")
    models = tuple(dict.fromkeys(args.model or MODELS))
    if args.phase in ("all", "render") and models != MODELS:
        parser.error("Use --model with fit, transfer, or zee")
    gamma = gamma_grid(0.99, 1.01, args.zee_points)
    args.study = {"target": solver.chain.sha(args.target), "mh2_uv": args.higgs_mass_squared_uv,
                  "solver": solver.chain.sha(Path(solver.__file__)),
                  "runner": solver.chain.sha(Path(__file__))}
    if args.phase == "render":
        render(args, gamma)
        return

    target = OscillationFitTarget.from_json(args.target)
    if target.ordering != "NO":
        parser.error("The thesis study uses a normal-ordering target")
    phases = ("fit", "transfer", "zee") if args.phase == "all" else (args.phase,)
    if args.jobs == 1:
        worker_setup(args, gamma)
        for phase in phases:
            run_phase(phase, models, args, None)
    else:
        with ProcessPoolExecutor(max_workers=args.jobs, initializer=worker_setup, initargs=(args, gamma)) as pool:
            for phase in phases:
                run_phase(phase, models, args, pool)
    if args.phase == "all":
        render(args, gamma)


if __name__ == "__main__":
    main()
