"""Parameter scan and shared numerical point evaluator."""
from __future__ import annotations

import argparse
import json
import numpy as np
from Numerical.Pipeline import T3RenormalisableTrajectory, run_with_endpoint_c5
from Numerical.State import SharedT3UVState, T3UVState
from Numerical.observables.OscillationLikelihood import OscillationFitResult, OscillationFitTarget, evaluate_mass_matrix_fit
from Numerical.optimisation.ScanConfig import ResolvedScanConfig, build_uv_state_from_config, load_scan_config, validate_scan_inputs
from Numerical.running.BetaFunctions import load_rgbeta_payload
from Numerical.interfaces.CoefficientEvaluation import FinalC5TrajectoryEvaluator
from dataclasses import dataclass
from itertools import product
from pathlib import Path
from Numerical.observables.Neutrinos import charged_lepton_mass_basis_matrix, neutrino_mass_from_c5
from typing import Any, Callable, Iterable, Mapping, Sequence

UVState = T3UVState | SharedT3UVState
ParameterPoint = dict[str, float]
PointEvaluator = Callable[[Mapping[str, float]], OscillationFitResult]
ProgressCallback = Callable[[int, int, "ScanPointResult"], None]
CheckpointCallback = Callable[["ParameterScanResult"], None]
UVStateBuilder = Callable[[Mapping[str, float]], UVState]
C5Builder = Callable[
    [Mapping[str, float], T3RenormalisableTrajectory],
    np.ndarray,
]


@dataclass(frozen=True)
class ScanParameter:
    """One random-scan parameter."""

    name: str
    low: float
    high: float
    scale: str = "linear"

    def validated(self) -> "ScanParameter":
        name = str(self.name).strip()
        low = float(self.low)
        high = float(self.high)
        scale = str(self.scale).lower()

        if not name:
            raise ValueError("Scan parameter name cannot be empty.")

        if not np.isfinite(low) or not np.isfinite(high):
            raise ValueError(
                f"Scan bounds for {name} must be finite."
            )

        if not low < high:
            raise ValueError(
                f"Scan parameter {name} requires low < high."
            )

        if scale not in {"linear", "log"}:
            raise ValueError(
                f"Scan parameter {name} scale must be 'linear' or 'log'."
            )

        if scale == "log" and low <= 0.0:
            raise ValueError(
                f"Log-scanned parameter {name} requires low > 0."
            )

        return ScanParameter(
            name=name,
            low=low,
            high=high,
            scale=scale,
        )


@dataclass(frozen=True)
class ScanPointResult:
    """Result of evaluating one parameter point."""

    index: int
    parameters: ParameterPoint
    status: str
    chi2: float | None
    error: str | None
    ordering: str | None
    prediction: dict[str, float] | None

    @property
    def succeeded(self) -> bool:
        return self.status == "Success"


@dataclass(frozen=True)
class ParameterScanResult:
    """Complete scan output."""

    points: tuple[ScanPointResult, ...]
    accepted_chi2_max: float | None = None

    @property
    def successful_points(self) -> tuple[ScanPointResult, ...]:
        return tuple(
            point
            for point in self.points
            if point.succeeded
        )

    @property
    def failed_points(self) -> tuple[ScanPointResult, ...]:
        return tuple(
            point
            for point in self.points
            if not point.succeeded
        )

    @property
    def best_point(self) -> ScanPointResult | None:
        successful = self.successful_points
        if not successful:
            return None
        return min(
            successful,
            key=lambda point: float(point.chi2),
        )

    @property
    def accepted_points(self) -> tuple[ScanPointResult, ...]:
        if self.accepted_chi2_max is None:
            return self.successful_points

        return tuple(
            point
            for point in self.successful_points
            if float(point.chi2) <= self.accepted_chi2_max
        )


def grid_parameter_points(
    values: Mapping[str, Sequence[float]],
) -> tuple[ParameterPoint, ...]:
    """Return the Cartesian product of explicit parameter values."""

    if not values:
        raise ValueError(
            "At least one grid parameter is required."
        )

    names = tuple(values)

    sequences: list[tuple[float, ...]] = []

    for name in names:
        raw = tuple(float(value) for value in values[name])

        if not raw:
            raise ValueError(
                f"Grid parameter {name} has no values."
            )

        if not np.all(np.isfinite(raw)):
            raise ValueError(
                f"Grid parameter {name} contains non-finite values."
            )

        sequences.append(raw)

    return tuple(
        {
            name: float(value)
            for name, value in zip(names, combination)
        }
        for combination in product(*sequences)
    )


def random_parameter_points(
    parameters: Sequence[ScanParameter],
    n_points: int,
    *,
    seed: int | None = None,
) -> tuple[ParameterPoint, ...]:
    """Generate reproducible uniform linear/log parameter points."""

    count = int(n_points)

    if count <= 0:
        raise ValueError("n_points must be positive.")

    validated = tuple(
        parameter.validated()
        for parameter in parameters
    )

    if not validated:
        raise ValueError(
            "At least one random-scan parameter is required."
        )

    names = [parameter.name for parameter in validated]

    if len(set(names)) != len(names):
        raise ValueError(
            "Random-scan parameter names must be unique."
        )

    rng = np.random.default_rng(seed)

    points: list[ParameterPoint] = []

    for _ in range(count):
        point: ParameterPoint = {}

        for parameter in validated:
            u = float(rng.random())

            if parameter.scale == "linear":
                value = parameter.low + u * (
                    parameter.high - parameter.low
                )
            else:
                log_low = np.log(parameter.low)
                log_high = np.log(parameter.high)
                value = float(
                    np.exp(
                        log_low
                        + u * (log_high - log_low)
                    )
                )

            point[parameter.name] = float(value)

        points.append(point)

    return tuple(points)


def _prediction_dict(
    fit_result: OscillationFitResult,
) -> dict[str, float]:
    return {
        name: float(value)
        for name, value in zip(
            fit_result.observable_names,
            fit_result.prediction,
        )
    }


def run_parameter_scan(
    points: Iterable[Mapping[str, float]],
    evaluator: PointEvaluator,
    *,
    accepted_chi2_max: float | None = None,
    fail_fast: bool = False,
    progress_callback: ProgressCallback | None = None,
    checkpoint_callback: CheckpointCallback | None = None,
) -> ParameterScanResult:
    """Evaluate points sequentially with optional live progress/checkpoint hooks."""

    cutoff: float | None

    if accepted_chi2_max is None:
        cutoff = None
    else:
        cutoff = float(accepted_chi2_max)

        if not np.isfinite(cutoff) or cutoff < 0.0:
            raise ValueError(
                "accepted_chi2_max must be finite and non-negative."
            )

    point_sequence = tuple(points)
    total_points = len(point_sequence)
    results: list[ScanPointResult] = []

    for index, raw_parameters in enumerate(point_sequence):
        parameters = {
            str(name): float(value)
            for name, value in raw_parameters.items()
        }

        if not parameters:
            raise ValueError(
                f"Scan point {index} contains no parameters."
            )

        if not np.all(
            np.isfinite(list(parameters.values()))
        ):
            raise ValueError(
                f"Scan point {index} contains non-finite parameters."
            )

        try:
            fit = evaluator(parameters)

            chi2 = float(fit.chi2)

            if not np.isfinite(chi2) or chi2 < 0.0:
                raise RuntimeError(
                    f"Evaluator returned invalid chi2={chi2}."
                )

            results.append(
                ScanPointResult(
                    index=index,
                    parameters=parameters,
                    status="Success",
                    chi2=chi2,
                    error=None,
                    ordering=fit.ordering,
                    prediction=_prediction_dict(fit),
                )
            )

        except Exception as exc:
            if fail_fast:
                raise

            results.append(
                ScanPointResult(
                    index=index,
                    parameters=parameters,
                    status="Failed",
                    chi2=None,
                    error=str(exc),
                    ordering=None,
                    prediction=None,
                )
            )

        partial_result = ParameterScanResult(
            points=tuple(results),
            accepted_chi2_max=cutoff,
        )

        if checkpoint_callback is not None:
            checkpoint_callback(partial_result)

        if progress_callback is not None:
            progress_callback(
                index + 1,
                total_points,
                results[-1],
            )

    return ParameterScanResult(
        points=tuple(results),
        accepted_chi2_max=cutoff,
    )


def make_t3_point_evaluator(
    *,
    uv_state_builder: UVStateBuilder,
    c5_builder: C5Builder,
    uv_rgbeta_payload: Mapping[str, Any],
    eft1_rgbeta_payload: Mapping[str, Any],
    target: OscillationFitTarget,
    mu_fermion_threshold_gev: float,
    mu_scalar_threshold_gev: float,
    mu_low_gev: float,
    vev_gev: float = 246.22,
    rtol: float = 1.0e-8,
    atol: float = 1.0e-11,
) -> PointEvaluator:
    """Build a point evaluator for the complete numerical T3 trajectory.

    ``uv_state_builder(parameters)`` maps scan parameters to a validated UV
    numerical state.

    ``c5_builder(parameters, trajectory)`` must return the physical symmetric
    C5 matrix at the scalar threshold. It is intentionally external because
    the authoritative project matching remains in the existing Matchete/
    symbolic pipeline.
    """

    target = target.validated()
    mu_f = float(mu_fermion_threshold_gev)
    mu_s = float(mu_scalar_threshold_gev)
    mu_low = float(mu_low_gev)
    vev = float(vev_gev)

    def evaluator(
        parameters: Mapping[str, float],
    ) -> OscillationFitResult:
        uv_state = uv_state_builder(
            parameters
        ).validated()

        full = run_with_endpoint_c5(
            uv_state,
            uv_rgbeta_payload,
            eft1_rgbeta_payload,
            mu_f=mu_f,
            mu_s=mu_s,
            mu_low=mu_low,
            c5_at_ms=lambda trajectory: c5_builder(parameters, trajectory),
            rtol=rtol,
            atol=atol,
        )

        mass_matrix = neutrino_mass_from_c5(
            full.weinberg.K,
            vev_gev=vev,
        )

        mass_matrix_flavor = charged_lepton_mass_basis_matrix(
            mass_matrix,
            full.weinberg.ye,
        )

        return evaluate_mass_matrix_fit(
            mass_matrix_flavor,
            target,
        )

    return evaluator


def scan_result_to_json_dict(
    result: ParameterScanResult,
) -> dict[str, Any]:
    """Return a stable JSON-safe scan payload."""

    best = result.best_point

    return {
        "status": (
            "Success"
            if result.successful_points
            else "Failed"
        ),
        "point_count": len(result.points),
        "successful_point_count": len(
            result.successful_points
        ),
        "failed_point_count": len(
            result.failed_points
        ),
        "accepted_chi2_max": result.accepted_chi2_max,
        "accepted_point_count": len(
            result.accepted_points
        ),
        "best_point_index": (
            best.index if best is not None else None
        ),
        "best_chi2": (
            best.chi2 if best is not None else None
        ),
        "points": [
            {
                "index": point.index,
                "parameters": point.parameters,
                "status": point.status,
                "chi2": point.chi2,
                "error": point.error,
                "ordering": point.ordering,
                "prediction": point.prediction,
            }
            for point in result.points
        ],
    }


def write_scan_result(
    result: ParameterScanResult,
    path: Path,
    *, provenance: Mapping[str, Any] | None = None,
) -> Path:
    """Write the complete scan result as JSON."""

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(
        {**scan_result_to_json_dict(result), **({"physics_provenance": dict(provenance)} if provenance is not None else {})},
        indent=2,
    )
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(payload, encoding="utf-8")
    temporary.replace(path)
    return path


def make_cartesian_point_evaluator(config_builder, target, *, mu_low, mode="rge_improved", vev=246.22):
    """Share the actual Cartesian endpoint calculation with fitting and scans.

    No symbolic coefficient is mixed into this route. Results are conditional
    T3 triangle-sector predictions, not certified complete native matching.
    """
    from Numerical.Pipeline import evaluate_cartesian_case
    target = target.validated()
    def evaluator(parameters):
        point = config_builder(parameters)
        if "finite_fermion_llss_source" in point:
            raise ValueError("Cannot reuse a point-bound finite LLSS source in optimisation")
        report, arrays = evaluate_cartesian_case(point, mu_low=mu_low, mode=mode, vev=vev)
        if report["normalization_and_status"]["physical_neutrino_mass_certified"]:
            raise ValueError("Cartesian conditional route must not claim native certification")
        return evaluate_mass_matrix_fit(arrays["C5_smeft_low.npz"]["m_nu_charged_basis_GeV"], target)
    return evaluator


def build_configured_evaluator(config: ResolvedScanConfig) -> PointEvaluator:
    """Build the same physical point evaluator for scans and fits."""
    if config.raw.get("backend") == "cartesian":
        from Numerical.optimisation.ScanConfig import bound_cartesian_config
        target = OscillationFitTarget.from_json(config.oscillation_target_path)
        numerical = config.raw.get("numerical", {})
        return make_cartesian_point_evaluator(
            lambda parameters: bound_cartesian_config(config, parameters), target,
            mu_low=float(config.raw["scales"]["mu_low_gev"]),
            mode=numerical.get("mode", "rge_improved"),
            vev=float(numerical.get("vev_gev", 246.22)))
    uv_payload = load_rgbeta_payload(
        config.uv_rgbeta_path
    )
    eft1_payload = load_rgbeta_payload(
        config.eft1_rgbeta_path
    )
    target = OscillationFitTarget.from_json(
        config.oscillation_target_path
    )

    scales = config.raw["scales"]
    numerical = config.raw.get("numerical", {})
    if not isinstance(numerical, dict):
        raise ValueError("numerical must be an object when supplied.")

    c5_builder = FinalC5TrajectoryEvaluator(
        config.final_weinberg_path
    )

    return make_t3_point_evaluator(
        uv_state_builder=lambda parameters: build_uv_state_from_config(
            config,
            parameters,
        ),
        c5_builder=c5_builder,
        uv_rgbeta_payload=uv_payload,
        eft1_rgbeta_payload=eft1_payload,
        target=target,
        mu_fermion_threshold_gev=float(
            scales["mu_fermion_threshold_gev"]
        ),
        mu_scalar_threshold_gev=float(
            scales["mu_scalar_threshold_gev"]
        ),
        mu_low_gev=float(scales["mu_low_gev"]),
        vev_gev=float(
            numerical.get("vev_gev", 246.22)
        ),
        rtol=float(numerical.get("rtol", 1.0e-8)),
        atol=float(numerical.get("atol", 1.0e-11)),
    )



def cartesian_fit_provenance(config):
    if config.raw.get("backend") != "cartesian":
        return None
    return {"backend": "cartesian", "complete_native_matching_certified": False,
            "synthetic_or_conditional": True,
            "mode": config.raw.get("numerical", {}).get("mode", "rge_improved"),
            "model": config.raw["base_state"]["model"]}


def execute_scan(config: ResolvedScanConfig) -> ParameterScanResult:
    """Execute the configured end-to-end ordinary-T3 numerical scan."""
    points = validate_scan_inputs(config)
    evaluator = build_configured_evaluator(config)
    scan = config.raw["scan"]
    provenance = cartesian_fit_provenance(config)

    def checkpoint_callback(partial: ParameterScanResult) -> None:
        write_scan_result(
            partial,
            config.checkpoint_path, provenance=provenance,
        )

    def progress_callback(
        completed: int,
        total: int,
        point,
    ) -> None:
        if point.succeeded:
            detail = f"chi2={point.chi2:.6g}"
        else:
            message = (point.error or "unknown error").replace("\n", " ")
            if len(message) > 140:
                message = message[:137] + "..."
            detail = f"FAILED: {message}"

        print(
            f"[{completed}/{total}] point={point.index} "
            f"{point.status} {detail}",
            flush=True,
        )

    result = run_parameter_scan(
        points,
        evaluator,
        accepted_chi2_max=(
            None
            if scan.get("accepted_chi2_max") is None
            else float(scan["accepted_chi2_max"])
        ),
        fail_fast=bool(scan.get("fail_fast", False)),
        progress_callback=progress_callback,
        checkpoint_callback=checkpoint_callback,
    )

    write_scan_result(
        result,
        config.output_path, provenance=provenance,
    )

    return result


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Run the numerical ordinary-T3 parameter scan from one JSON "
            "configuration file."
        )
    )
    parser.add_argument(
        "config",
        type=Path,
        help="Path to scan JSON configuration.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help=(
            "Validate paths, state construction, parameter bindings and "
            "external JSON contracts without running the RGEs."
        ),
    )
    return parser


def main() -> int:
    args = _build_parser().parse_args()

    try:
        config = load_scan_config(args.config)
        points = validate_scan_inputs(config)

        if args.dry_run:
            print(
                json.dumps(
                    {
                        "status": "Validated",
                        "config": str(config.source_path),
                        "point_count": len(points),
                        "output": str(config.output_path),
                        "checkpoint": str(config.checkpoint_path),
                    },
                    indent=2,
                )
            )
            return 0

        result = execute_scan(config)
        best = result.best_point

        print(
            json.dumps(
                {
                    "status": (
                        "Success"
                        if result.successful_points
                        else "Failed"
                    ),
                    "point_count": len(result.points),
                    "successful_point_count": len(
                        result.successful_points
                    ),
                    "failed_point_count": len(
                        result.failed_points
                    ),
                    "accepted_point_count": len(
                        result.accepted_points
                    ),
                    "best_point_index": (
                        None if best is None else best.index
                    ),
                    "best_chi2": (
                        None if best is None else best.chi2
                    ),
                    "output": str(config.output_path),
                    "checkpoint": str(config.checkpoint_path),
                },
                indent=2,
            )
        )

        return 0 if result.successful_points else 1

    except Exception as exc:
        print(
            json.dumps(
                {
                    "status": "Failed",
                    "error": str(exc),
                },
                indent=2,
            )
        )
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
