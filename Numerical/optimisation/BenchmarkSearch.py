"""Reproducible Sobol benchmark search, refinement and caching."""
from __future__ import annotations

import hashlib
import json
import math
import numpy as np
from Numerical.observables.OscillationLikelihood import OscillationFitTarget, resolve_oscillation_target_path
from Numerical.optimisation.BenchmarkParameters import BenchmarkParameter, _parameters_from_config, _representation_payload, apply_benchmark_parameters, generate_sobol_parameter_points, model_benchmark_key, retarget_payload_to_record
from Numerical.optimisation.Fit import EvaluationRecorder, OptimizerParameter, estimate_local_sensitivities, optimise_reduced_least_squares, unit_vector_from_parameters
from Numerical.optimisation.Scan import build_configured_evaluator
from Numerical.optimisation.ScanConfig import build_uv_state_from_config, bound_cartesian_config
from common.RunRecords import RunRecord
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Callable, Mapping, Sequence

PROJECT_ROOT = Path(__file__).resolve().parents[2]
BENCHMARK_SCHEMA = "t3_sobol_refined_benchmark_v2"
LEGACY_SOBOL_SCHEMA = "t3_sobol_benchmark_v1"


@dataclass(frozen=True)
class BenchmarkResolution:
    """Resolved benchmark payload plus provenance for the numerical pipeline."""

    payload: dict[str, Any]
    metadata: dict[str, Any]
    cache_path: Path | None


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _json_sha256(value: Any) -> str:
    encoded = json.dumps(
        value,
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _effective_seed(base_seed: int, model_key: str) -> int:
    model_hash = hashlib.sha256(model_key.encode("utf-8")).digest()
    model_bits = int.from_bytes(model_hash[:4], "big")
    return int((int(base_seed) ^ model_bits) % (2**32))


def _resolve_target_path(
    payload: Mapping[str, Any],
) -> Path:
    search = payload.get("benchmark_search", {})
    if not isinstance(search, Mapping):
        raise ValueError("benchmark_search must be an object.")

    raw = search.get(
        "oscillation_target",
        "configs/targets/nufit_6_1_ic24_no.json",
    )
    path = resolve_oscillation_target_path(str(raw), PROJECT_ROOT)

    if not path.is_file():
        raise FileNotFoundError(
            f"Benchmark oscillation target does not exist: {path}"
        )

    return path.resolve()


def _compatibility_signature(
    *,
    record: RunRecord,
    payload: Mapping[str, Any],
    parameters: Sequence[BenchmarkParameter],
    target_path: Path,
    uv_rgbeta_path: Path | None = None,
    intermediate_rgbeta_path: Path | None = None,
    final_weinberg_path: Path | None = None,
    n_points: int,
    target_chi2: float,
    effective_seed: int,
) -> dict[str, Any]:
    scales = payload.get("scales")
    if not isinstance(scales, Mapping):
        raise ValueError("Numerical payload requires a scales object.")

    base_state = payload.get("base_state")
    if not isinstance(base_state, Mapping):
        raise ValueError("Numerical payload requires a base_state object.")

    signature = {
        "model": _representation_payload(record),
        "ordering": str(payload.get("ordering", "NO")).upper(),
        "parameter_profile": [
            {
                "name": parameter.name,
                "binding": parameter.binding,
                "low": parameter.low,
                "high": parameter.high,
                "scale": parameter.scale,
            }
            for parameter in parameters
        ],
        "n_points": int(n_points),
        "target_chi2": float(target_chi2),
        "effective_seed": int(effective_seed),
        "base_state_sha256": _json_sha256(base_state),
        "inputs_sha256": {"oscillation_target": _file_sha256(target_path)},
    }
    if payload.get("backend") == "cartesian":
        signature.update(backend="cartesian", scales={"mu_low_gev": float(scales["mu_low_gev"])},
                         numerical=dict(payload.get("numerical", {})),
                         execution_contract="cartesian-endpoint-v1",
                         keep_best=int(payload["benchmark_search"].get("keep_best", 10)))
    else:
        if any(path is None for path in (uv_rgbeta_path, intermediate_rgbeta_path, final_weinberg_path)):
            raise ValueError("Source benchmark requires UV/EFT1 RGBeta and final Weinberg files")
        signature.update({
        "scales": {
            "mu_fermion_threshold_gev": float(
                scales["mu_fermion_threshold_gev"]
            ),
            "mu_scalar_threshold_gev": float(
                scales["mu_scalar_threshold_gev"]
            ),
            "mu_low_gev": float(scales["mu_low_gev"]),
        },
        })
        signature["inputs_sha256"].update(uv_rgbeta=_file_sha256(uv_rgbeta_path),
            intermediate_rgbeta=_file_sha256(intermediate_rgbeta_path),
            final_weinberg=_file_sha256(final_weinberg_path))
    return signature


def _cache_path(
    record: RunRecord,
) -> Path:
    return (
        PROJECT_ROOT
        / "output"
        / "benchmarks"
        / model_benchmark_key(record)
        / "sobol_benchmark.json"
    )


def _atomic_write_json(path: Path, payload: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(
        json.dumps(payload, indent=2),
        encoding="utf-8",
    )
    temporary.replace(path)


def _build_evaluator(
    *,
    payload: Mapping[str, Any],
    parameters: Sequence[BenchmarkParameter],
    uv_rgbeta_path: Path | None = None,
    intermediate_rgbeta_path: Path | None = None,
    final_weinberg_path: Path | None = None,
    target_path: Path,
) -> Callable[[Mapping[str, float]], Any]:
    scales = payload["scales"]
    numerical = payload.get("numerical", {})

    if not isinstance(scales, Mapping):
        raise ValueError("Numerical payload requires a scales object.")
    if not isinstance(numerical, Mapping):
        raise ValueError("numerical must be an object.")

    bindings = {
        parameter.name: parameter.binding
        for parameter in parameters
    }

    config_raw = deepcopy(dict(payload))
    config_raw["scan"] = {
        "bindings": bindings,
    }
    config = SimpleNamespace(raw=config_raw, uv_rgbeta_path=uv_rgbeta_path,
        eft1_rgbeta_path=intermediate_rgbeta_path, final_weinberg_path=final_weinberg_path,
        oscillation_target_path=target_path)
    # Validate coordinates before expensive work, using the same bindings as scans.
    first_point = {parameter.name: (
        math.sqrt(parameter.low * parameter.high) if parameter.scale == "log"
        else 0.5 * (parameter.low + parameter.high)) for parameter in parameters}
    if config_raw.get("backend") == "cartesian":
        bound_cartesian_config(config, first_point)
    else:
        build_uv_state_from_config(config, first_point)
    return build_configured_evaluator(config)


def _sobol_prediction_dict(fit: Any) -> dict[str, float]:
    return {
        str(name): float(value)
        for name, value in zip(
            fit.observable_names,
            fit.prediction,
        )
    }


def _run_search(
    *,
    record: RunRecord,
    payload: Mapping[str, Any],
    definitions: Sequence[BenchmarkParameter],
    evaluator: Callable[[Mapping[str, float]], Any],
    cache_path: Path,
    signature: Mapping[str, Any],
    n_points: int,
    target_chi2: float,
    keep_best: int,
    effective_seed: int,
) -> dict[str, Any]:
    points = generate_sobol_parameter_points(
        definitions,
        n_points,
        seed=effective_seed,
    )

    successful: list[dict[str, Any]] = []
    failed_count = 0
    stopped_early = False

    print(
        f"  {record.name}: no compatible optimized benchmark found; "
        f"starting Sobol search ({n_points} points)...",
        flush=True,
    )

    for index, values in enumerate(points):
        try:
            fit = evaluator(values)
            chi2 = float(fit.chi2)

            if not np.isfinite(chi2):
                raise RuntimeError("Fit returned non-finite chi2.")

            entry = {
                "index": int(index),
                "chi2": chi2,
                "parameters": {
                    name: float(value)
                    for name, value in values.items()
                },
                "ordering": str(fit.ordering),
                "prediction": _sobol_prediction_dict(fit),
                "whitened_residual": np.asarray(
                    fit.whitened_residual,
                    dtype=float,
                ).tolist(),
            }
            successful.append(entry)
            successful.sort(key=lambda item: float(item["chi2"]))
            del successful[max(1, int(keep_best)):]

            if index == 0 or successful[0]["index"] == index:
                print(
                    f"  {record.name}: Sobol point {index + 1}/{n_points} "
                    f"new best chi2={chi2:.8g}",
                    flush=True,
                )

            if chi2 <= target_chi2:
                stopped_early = True
                break

        except Exception as exc:
            failed_count += 1
            if failed_count <= 3:
                message = str(exc).replace("\n", " ")
                if len(message) > 140:
                    message = message[:137] + "..."
                print(
                    f"  {record.name}: Sobol point {index + 1}/{n_points} "
                    f"failed: {message}",
                    flush=True,
                )

    if not successful:
        raise RuntimeError(
            "Sobol benchmark search produced no successful numerical points."
        )

    best = successful[0]
    evaluated_count = int(best["index"]) + 1 if stopped_early else n_points

    result = {
        "kind": BENCHMARK_SCHEMA,
        "status": (
            "Accepted"
            if float(best["chi2"]) <= target_chi2
            else "BestAvailable"
        ),
        "method": "scrambled_sobol",
        "compatibility": dict(signature),
        "evaluated_point_count": int(evaluated_count),
        "failed_point_count": int(failed_count),
        "stopped_early": bool(stopped_early),
        "best": best,
        "retained_best": successful,
    }

    _atomic_write_json(cache_path, result)

    print(
        f"  {record.name}: Sobol benchmark "
        f"{result['status']} chi2={float(best['chi2']):.8g} "
        f"-> {cache_path}",
        flush=True,
    )

    return result


def _local_refinement_config(payload: Mapping[str, Any]) -> dict[str, Any]:
    search = payload.get("benchmark_search", {})
    if not isinstance(search, Mapping):
        raise ValueError("benchmark_search must be an object.")

    raw = search.get("local_refinement", {})
    if not isinstance(raw, Mapping):
        raise ValueError("benchmark_search.local_refinement must be an object.")

    enabled = bool(raw.get("enabled", True))
    seed_count = int(raw.get("seed_count", 5))
    active_counts = tuple(int(x) for x in raw.get("active_counts", [5, 8, 12]))
    max_nfev = tuple(int(x) for x in raw.get("max_nfev", [30, 40, 60]))
    sensitivity_step = float(raw.get("sensitivity_step", 0.02))

    if seed_count <= 0:
        raise ValueError("local_refinement.seed_count must be positive.")
    if not active_counts or any(x <= 0 for x in active_counts):
        raise ValueError("local_refinement.active_counts must be positive.")
    if len(max_nfev) != len(active_counts):
        raise ValueError(
            "local_refinement.max_nfev must match active_counts in length."
        )
    if any(x <= 0 for x in max_nfev):
        raise ValueError("local_refinement.max_nfev values must be positive.")
    if not (0.0 < sensitivity_step <= 0.25):
        raise ValueError(
            "local_refinement.sensitivity_step must satisfy 0 < step <= 0.25."
        )

    return {
        "enabled": enabled,
        "seed_count": seed_count,
        "active_counts": list(active_counts),
        "max_nfev": list(max_nfev),
        "sensitivity_step": sensitivity_step,
    }


def _optimizer_parameters(
    definitions: Sequence[BenchmarkParameter],
) -> tuple[OptimizerParameter, ...]:
    return tuple(
        OptimizerParameter(
            name=parameter.name,
            low=parameter.low,
            high=parameter.high,
            scale=parameter.scale,
        ).validated()
        for parameter in definitions
    )


def _read_json_cache(path: Path) -> dict[str, Any] | None:
    if not path.is_file():
        return None
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None
    return payload if isinstance(payload, dict) else None


def _signature_without_local(signature: Mapping[str, Any]) -> dict[str, Any]:
    result = dict(signature)
    result.pop("local_refinement", None)
    return result


def _completed_cache(
    path: Path,
    signature: Mapping[str, Any],
) -> dict[str, Any] | None:
    payload = _read_json_cache(path)
    if payload is None:
        return None
    if payload.get("kind") != BENCHMARK_SCHEMA:
        return None
    if payload.get("compatibility") != dict(signature):
        return None
    best = payload.get("best")
    if not isinstance(best, dict) or not isinstance(best.get("parameters"), dict):
        return None
    if not isinstance(best.get("chi2"), (int, float)) or not np.isfinite(best["chi2"]):
        return None
    return payload


def _reusable_sobol_phase(
    path: Path,
    base_signature: Mapping[str, Any],
) -> dict[str, Any] | None:
    """Reuse the expensive v1 Sobol sample when only refinement is new."""
    payload = _read_json_cache(path)
    if payload is None:
        return None

    kind = payload.get("kind")
    compatibility = payload.get("compatibility")
    if not isinstance(compatibility, dict):
        return None

    if kind == LEGACY_SOBOL_SCHEMA:
        comparable = compatibility
    elif kind == BENCHMARK_SCHEMA:
        comparable = _signature_without_local(compatibility)
    else:
        return None

    if comparable != dict(base_signature):
        return None

    retained = payload.get("retained_best")
    if not isinstance(retained, list) or not retained:
        sobol = payload.get("sobol")
        if isinstance(sobol, dict):
            retained = sobol.get("retained_best")
    if not isinstance(retained, list) or not retained:
        return None

    return payload


def _optimizer_candidate(best: Mapping[str, Any], source: str) -> dict[str, Any]:
    return {
        "index": None,
        "chi2": float(best["chi2"]),
        "parameters": {
            str(name): float(value)
            for name, value in best["parameters"].items()
        },
        "ordering": best.get("ordering"),
        "prediction": best.get("prediction"),
        "whitened_residual": best.get("whitened_residual"),
        "source": source,
    }


def _run_local_stage(
    *,
    evaluator: Callable[[Mapping[str, float]], Any],
    observable_names: Sequence[str],
    parameters: Sequence[OptimizerParameter],
    seed: Mapping[str, Any],
    active_count: int,
    max_nfev: int,
    sensitivity_step: float,
    label: str,
) -> tuple[dict[str, Any], dict[str, Any]]:
    seed_z = unit_vector_from_parameters(parameters, seed["parameters"])
    recorder = EvaluationRecorder(
        evaluator=evaluator,
        parameters=parameters,
        observable_names=observable_names,
        checkpoint_path=None,
    )
    baseline, sensitivity = estimate_local_sensitivities(
        recorder,
        seed_z,
        step=sensitivity_step,
    )
    solution, active_names = optimise_reduced_least_squares(
        recorder,
        seed_z,
        sensitivity,
        active_count=active_count,
        max_nfev=max_nfev,
    )
    if recorder.best is None:
        raise RuntimeError(f"Local stage {label} produced no successful point.")

    candidate = _optimizer_candidate(recorder.best, label)
    stage = {
        "stage": label,
        "seed_chi2": float(seed["chi2"]),
        "baseline_recomputed_chi2": float(np.dot(baseline, baseline)),
        "active_parameter_count": int(active_count),
        "active_parameters": list(active_names),
        "max_nfev": int(max_nfev),
        "optimizer_nfev": int(solution.nfev),
        "optimizer_success": bool(solution.success),
        "optimizer_message": str(solution.message),
        "pipeline_evaluations": len(recorder.history),
        "best_chi2": float(candidate["chi2"]),
        "sensitivity_ranking": [
            {
                "name": item.name,
                "score": float(item.score),
                "status": item.status,
            }
            for item in sensitivity
        ],
    }
    return candidate, stage


def refine_sobol_candidates(
    *,
    evaluator: Callable[[Mapping[str, float]], Any],
    observable_names: Sequence[str],
    definitions: Sequence[BenchmarkParameter],
    candidates: Sequence[Mapping[str, Any]],
    target_chi2: float,
    seed_count: int,
    active_counts: Sequence[int],
    max_nfev: Sequence[int],
    sensitivity_step: float,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Refine several Sobol seeds cheaply, then deepen only the best branch."""
    ordered = sorted(
        (dict(candidate) for candidate in candidates),
        key=lambda item: float(item["chi2"]),
    )
    if not ordered:
        raise ValueError("At least one Sobol candidate is required.")

    selected = ordered[: min(int(seed_count), len(ordered))]
    params = _optimizer_parameters(definitions)
    counts = tuple(int(x) for x in active_counts)
    budgets = tuple(int(x) for x in max_nfev)
    if not counts or len(counts) != len(budgets):
        raise ValueError("active_counts and max_nfev must be non-empty and aligned.")
    if any(count > len(params) for count in counts):
        raise ValueError("active_count cannot exceed the benchmark parameter count.")

    if float(ordered[0]["chi2"]) <= float(target_chi2):
        return ordered[0], {
            "enabled": True,
            "skipped": True,
            "reason": "Sobol stage already reached target chi2.",
            "seed_count": len(selected),
            "stopped_early": True,
            "stages": [],
            "pipeline_evaluations": 0,
        }

    history: list[dict[str, Any]] = []
    all_candidates = list(ordered)
    first_refined: list[dict[str, Any]] = []

    first_count = counts[0]
    first_budget = budgets[0]
    for rank, seed in enumerate(selected, start=1):
        label = f"multistart_seed_{rank}_active_{first_count}"
        candidate, stage = _run_local_stage(
            evaluator=evaluator,
            observable_names=observable_names,
            parameters=params,
            seed=seed,
            active_count=first_count,
            max_nfev=first_budget,
            sensitivity_step=sensitivity_step,
            label=label,
        )
        first_refined.append(candidate)
        all_candidates.append(candidate)
        history.append(stage)
        print(
            f"    {label}: {float(seed['chi2']):.8g} -> "
            f"{float(candidate['chi2']):.8g}",
            flush=True,
        )
        if float(candidate["chi2"]) <= float(target_chi2):
            best = min(all_candidates, key=lambda x: float(x["chi2"]))
            return best, {
                "enabled": True,
                "skipped": False,
                "seed_count": len(selected),
                "stopped_early": True,
                "stages": history,
                "pipeline_evaluations": sum(
                    int(item["pipeline_evaluations"]) for item in history
                ),
            }

    branch = min(first_refined, key=lambda x: float(x["chi2"]))
    for count, budget in zip(counts[1:], budgets[1:]):
        label = f"best_branch_active_{count}"
        candidate, stage = _run_local_stage(
            evaluator=evaluator,
            observable_names=observable_names,
            parameters=params,
            seed=branch,
            active_count=count,
            max_nfev=budget,
            sensitivity_step=sensitivity_step,
            label=label,
        )
        history.append(stage)
        all_candidates.append(candidate)
        print(
            f"    {label}: {float(branch['chi2']):.8g} -> "
            f"{float(candidate['chi2']):.8g}",
            flush=True,
        )
        if float(candidate["chi2"]) < float(branch["chi2"]):
            branch = candidate
        if float(branch["chi2"]) <= float(target_chi2):
            break

    best = min(all_candidates, key=lambda x: float(x["chi2"]))
    return best, {
        "enabled": True,
        "skipped": False,
        "seed_count": len(selected),
        "stopped_early": float(best["chi2"]) <= float(target_chi2),
        "stages": history,
        "pipeline_evaluations": sum(
            int(item["pipeline_evaluations"]) for item in history
        ),
    }


def resolve_model_benchmark(
    *,
    record: RunRecord,
    payload: Mapping[str, Any],
    uv_rgbeta_path: Path | None = None,
    intermediate_rgbeta_path: Path | None = None,
    final_weinberg_path: Path | None = None,
    cache_path: Path | None = None,
) -> BenchmarkResolution:
    """Load or find one model benchmark using Sobol plus local refinement."""
    cartesian = payload.get("backend") == "cartesian"
    if cartesian:
        from common.T3Model import T3_CLASSES
        from Numerical.matching.mass_basis.ScalarMassBasis import normalize_model
        prepared = deepcopy(dict(payload))
        model = normalize_model(prepared["base_state"]["model"])
        family, alpha = model.split("_")
        if record.shared_scalar or (*T3_CLASSES[family], int(alpha)) != (
                record.d_s1, record.d_s2, record.d_f, record.alpha):
            raise ValueError("Cartesian benchmark model does not match the run record")
        if "finite_fermion_llss_source" in prepared["base_state"]:
            raise ValueError("Cannot reuse a point-bound finite LLSS source in optimisation")
    else:
        prepared = retarget_payload_to_record(record, payload)
    search = prepared.get("benchmark_search", {})
    if not isinstance(search, Mapping):
        raise ValueError("benchmark_search must be an object.")
    if not bool(search.get("enabled", False)):
        return BenchmarkResolution(
            payload=prepared,
            metadata={"status": "Disabled", "method": None},
            cache_path=None,
        )
    if record.shared_scalar and not cartesian:
        raise NotImplementedError(
            "Automatic benchmark search currently supports only the ordinary "
            "split-scalar T3 branch."
        )
    if str(search.get("method", "sobol")).lower() != "sobol":
        raise ValueError("Automatic benchmark search currently supports Sobol only.")

    n_points = int(search.get("n_points", 256))
    target_chi2 = float(search.get("target_chi2", 10.0))
    keep_best = int(search.get("keep_best", 10))
    base_seed = int(search.get("seed", 20260927))
    local = _local_refinement_config(prepared)
    if target_chi2 <= 0.0 or not np.isfinite(target_chi2):
        raise ValueError("benchmark_search.target_chi2 must be positive and finite.")
    if keep_best <= 0:
        raise ValueError("benchmark_search.keep_best must be positive.")
    if int(local["seed_count"]) > keep_best:
        raise ValueError("local_refinement.seed_count cannot exceed keep_best.")

    if cartesian and not search.get("parameters"):
        raise ValueError("Cartesian benchmarks require explicit parameter bindings")
    if cartesian and search.get("use_current_model_representation"):
        raise ValueError("Cartesian benchmark coordinates cannot be retargeted")
    definitions = _parameters_from_config(prepared)
    if len({p.name for p in definitions}) != len(definitions):
        raise ValueError("Duplicate benchmark parameter names")
    if len({p.binding for p in definitions}) != len(definitions):
        raise ValueError("Duplicate benchmark parameter bindings")
    target_path = _resolve_target_path(prepared)
    effective_seed = _effective_seed(base_seed, model_benchmark_key(record))
    base_signature = _compatibility_signature(
        record=record,
        payload=prepared,
        parameters=definitions,
        target_path=target_path,
        uv_rgbeta_path=uv_rgbeta_path,
        intermediate_rgbeta_path=intermediate_rgbeta_path,
        final_weinberg_path=final_weinberg_path,
        n_points=n_points,
        target_chi2=target_chi2,
        effective_seed=effective_seed,
    )
    signature = dict(base_signature)
    signature["local_refinement"] = dict(local)
    if cache_path is None:
        cache_path = _cache_path(record)
        if cartesian:
            cache_path = cache_path.with_name("cartesian_sobol_benchmark.json")
    else:
        cache_path = Path(cache_path)

    completed = _completed_cache(cache_path, signature)
    if completed is not None:
        best = completed["best"]
        resolved = apply_benchmark_parameters(
            prepared, best["parameters"], definitions
        )
        print(
            f"  {record.name}: using cached refined benchmark "
            f"chi2={float(best['chi2']):.8g} -> {cache_path}",
            flush=True,
        )
        return BenchmarkResolution(
            payload=resolved,
            metadata={
                "status": "Cached",
                **({"backend": "cartesian", "complete_native_matching_certified": False} if cartesian else {}),
                "method": "sobol_plus_local_least_squares",
                "chi2": float(best["chi2"]),
                "benchmark_status": str(completed.get("status")),
                "cache_path": str(cache_path),
            },
            cache_path=cache_path,
        )

    evaluator = _build_evaluator(
        payload=prepared,
        parameters=definitions,
        uv_rgbeta_path=uv_rgbeta_path,
        intermediate_rgbeta_path=intermediate_rgbeta_path,
        final_weinberg_path=final_weinberg_path,
        target_path=target_path,
    )
    target = OscillationFitTarget.from_json(target_path)

    reusable = _reusable_sobol_phase(cache_path, base_signature)
    if reusable is not None:
        retained = reusable.get("retained_best")
        if not isinstance(retained, list):
            retained = reusable["sobol"]["retained_best"]
        print(
            f"  {record.name}: reusing existing Sobol phase "
            f"({len(retained)} retained seeds).",
            flush=True,
        )
        sobol = {
            "evaluated_point_count": int(reusable.get("evaluated_point_count", 0)),
            "failed_point_count": int(reusable.get("failed_point_count", 0)),
            "stopped_early": bool(reusable.get("stopped_early", False)),
            "best": dict(retained[0]),
            "retained_best": list(retained),
            "reused_from_cache": True,
        }
    else:
        raw = _run_search(
            record=record,
            payload=prepared,
            definitions=definitions,
            evaluator=evaluator,
            cache_path=cache_path,
            signature=base_signature,
            n_points=n_points,
            target_chi2=target_chi2,
            keep_best=keep_best,
            effective_seed=effective_seed,
        )
        sobol = {
            "evaluated_point_count": int(raw["evaluated_point_count"]),
            "failed_point_count": int(raw["failed_point_count"]),
            "stopped_early": bool(raw["stopped_early"]),
            "best": dict(raw["best"]),
            "retained_best": list(raw["retained_best"]),
            "reused_from_cache": False,
        }

    best = dict(sobol["best"])
    local_result = {
        "enabled": bool(local["enabled"]),
        "skipped": True,
        "reason": "Local refinement disabled.",
        "stages": [],
        "pipeline_evaluations": 0,
    }
    if bool(local["enabled"]) and float(best["chi2"]) > target_chi2:
        print(
            f"  {record.name}: refining top {local['seed_count']} Sobol seeds "
            f"with active counts {local['active_counts']}...",
            flush=True,
        )
        refined, local_result = refine_sobol_candidates(
            evaluator=evaluator,
            observable_names=target.observable_names,
            definitions=definitions,
            candidates=sobol["retained_best"],
            target_chi2=target_chi2,
            seed_count=int(local["seed_count"]),
            active_counts=tuple(local["active_counts"]),
            max_nfev=tuple(local["max_nfev"]),
            sensitivity_step=float(local["sensitivity_step"]),
        )
        if float(refined["chi2"]) < float(best["chi2"]):
            best = refined

    result = {
        "kind": BENCHMARK_SCHEMA,
        "status": "Accepted" if float(best["chi2"]) <= target_chi2 else "BestAvailable",
        "method": "sobol_plus_local_least_squares",
        "compatibility": signature,
        **({"backend": "cartesian", "complete_native_matching_certified": False} if cartesian else {}),
        "sobol": sobol,
        "retained_best": sobol["retained_best"],
        "local_refinement": local_result,
        "best": best,
    }
    _atomic_write_json(cache_path, result)
    print(
        f"  {record.name}: benchmark {result['status']} "
        f"chi2={float(best['chi2']):.8g} -> {cache_path}",
        flush=True,
    )

    resolved = apply_benchmark_parameters(prepared, best["parameters"], definitions)
    return BenchmarkResolution(
        payload=resolved,
        metadata={
            "status": "Searched",
            **({"backend": "cartesian", "complete_native_matching_certified": False} if cartesian else {}),
            "method": "sobol_plus_local_least_squares",
            "chi2": float(best["chi2"]),
            "benchmark_status": str(result["status"]),
            "cache_path": str(cache_path),
            "sobol_reused_from_cache": bool(sobol["reused_from_cache"]),
            "evaluated_point_count": int(sobol["evaluated_point_count"]),
            "failed_point_count": int(sobol["failed_point_count"]),
            "local_pipeline_evaluations": int(
                local_result.get("pipeline_evaluations", 0)
            ),
        },
        cache_path=cache_path,
    )



def main(argv=None):
    """Standalone benchmark search for an explicit Cartesian model."""
    import argparse
    from common.T3Model import T3_CLASSES
    from Numerical.matching.mass_basis.ScalarMassBasis import normalize_model
    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("--out", type=Path, required=True, help="Benchmark cache/result JSON")
    args = parser.parse_args(argv)
    payload = json.loads(args.config.read_text(encoding="utf-8-sig"))
    if payload.get("backend") != "cartesian":
        parser.error("The standalone command requires backend=cartesian")
    model = normalize_model(payload["base_state"]["model"])
    family, alpha = model.split("_")
    record = RunRecord(model, int(alpha), *T3_CLASSES[family], 0, {}, args.out.parent)
    result = resolve_model_benchmark(record=record, payload=payload, cache_path=args.out)
    print(json.dumps(result.metadata, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
