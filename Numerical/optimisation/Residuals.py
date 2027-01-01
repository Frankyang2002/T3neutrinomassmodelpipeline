"""Bounded optimisation coordinates and shared pipeline residual recorder."""
from __future__ import annotations
import json
import math
import numpy as np
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

ResidualEvaluator = Callable[[Mapping[str, float]], Any]


@dataclass(frozen=True)
class OptimizerParameter:
    """One bounded optimisation parameter."""

    name: str
    low: float
    high: float
    scale: str = "linear"

    def validated(self) -> "OptimizerParameter":
        name = str(self.name).strip()
        low = float(self.low)
        high = float(self.high)
        scale = str(self.scale).lower()

        if not name:
            raise ValueError("Optimizer parameter name cannot be empty.")
        if not np.isfinite(low) or not np.isfinite(high):
            raise ValueError(f"Bounds for {name} must be finite.")
        if not low < high:
            raise ValueError(f"Parameter {name} requires low < high.")
        if scale not in {"linear", "log"}:
            raise ValueError(
                f"Parameter {name} scale must be 'linear' or 'log'."
            )
        if scale == "log" and low <= 0.0:
            raise ValueError(
                f"Log-scaled parameter {name} requires low > 0."
            )

        return OptimizerParameter(
            name=name,
            low=low,
            high=high,
            scale=scale,
        )

    def to_unit(self, value: float) -> float:
        """Map a physical value to z in [0, 1]."""

        parameter = self.validated()
        value = float(value)

        if parameter.scale == "linear":
            z = (value - parameter.low) / (
                parameter.high - parameter.low
            )
        else:
            z = (
                math.log(value) - math.log(parameter.low)
            ) / (
                math.log(parameter.high)
                - math.log(parameter.low)
            )

        return float(z)

    def from_unit(self, z: float) -> float:
        """Map z in [0, 1] back to the physical parameter."""

        parameter = self.validated()
        z = float(z)

        if parameter.scale == "linear":
            return float(
                parameter.low
                + z * (parameter.high - parameter.low)
            )

        log_value = (
            math.log(parameter.low)
            + z
            * (
                math.log(parameter.high)
                - math.log(parameter.low)
            )
        )
        return float(math.exp(log_value))


@dataclass(frozen=True)
class SensitivityResult:
    """Local residual sensitivity for one parameter."""

    name: str
    score: float
    derivative: tuple[float, ...]
    step_low: float
    step_high: float
    status: str
    error: str | None = None


class EvaluationRecorder:
    """Evaluate the expensive pipeline while retaining/checkpointing progress."""

    def __init__(
        self,
        *,
        evaluator: ResidualEvaluator,
        parameters: Sequence[OptimizerParameter],
        observable_names: Sequence[str],
        checkpoint_path: Path | None = None,
        failure_residual: float = 1.0e4,
    ) -> None:
        self.evaluator = evaluator
        self.parameters = tuple(
            parameter.validated()
            for parameter in parameters
        )
        self.observable_names = tuple(str(x) for x in observable_names)
        self.checkpoint_path = (
            None
            if checkpoint_path is None
            else Path(checkpoint_path)
        )
        self.failure_residual = float(failure_residual)

        if not np.isfinite(self.failure_residual):
            raise ValueError("failure_residual must be finite.")
        if self.failure_residual <= 0.0:
            raise ValueError("failure_residual must be positive.")

        self.history: list[dict[str, Any]] = []
        self.best: dict[str, Any] | None = None
        self.phase: str = "initialisation"

    def physical_from_unit(
        self,
        z: Sequence[float],
    ) -> dict[str, float]:
        values = np.asarray(z, dtype=float)
        if values.shape != (len(self.parameters),):
            raise ValueError(
                f"Expected unit vector shape ({len(self.parameters)},), "
                f"got {values.shape}."
            )

        return {
            parameter.name: parameter.from_unit(float(value))
            for parameter, value in zip(self.parameters, values)
        }

    def _write_checkpoint(self) -> None:
        if self.checkpoint_path is None:
            return

        payload = {
            "status": "Running",
            "phase": self.phase,
            "total_pipeline_evaluations": len(self.history),
            "best": self.best,
            "history": self.history,
        }

        path = self.checkpoint_path
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_name(path.name + ".tmp")
        temporary.write_text(
            json.dumps(payload, indent=2),
            encoding="utf-8",
        )
        temporary.replace(path)

    def evaluate_unit(
        self,
        z: Sequence[float],
    ) -> np.ndarray:
        """Return whitened residuals, converting failures into a large penalty."""

        parameters = self.physical_from_unit(z)
        record: dict[str, Any] = {
            "evaluation": len(self.history),
            "phase": self.phase,
            "parameters": parameters,
        }

        try:
            fit = self.evaluator(parameters)
            residual = np.asarray(
                fit.whitened_residual,
                dtype=float,
            )

            if residual.shape != (len(self.observable_names),):
                raise RuntimeError(
                    "Evaluator returned whitened residual with unexpected "
                    f"shape {residual.shape}; expected "
                    f"({len(self.observable_names)},)."
                )
            if not np.all(np.isfinite(residual)):
                raise RuntimeError(
                    "Evaluator returned non-finite whitened residuals."
                )

            chi2 = float(np.dot(residual, residual))
            prediction = {
                name: float(value)
                for name, value in zip(
                    fit.observable_names,
                    fit.prediction,
                )
            }

            record.update(
                {
                    "status": "Success",
                    "chi2": chi2,
                    "ordering": str(fit.ordering),
                    "prediction": prediction,
                    "whitened_residual": residual.tolist(),
                    "error": None,
                }
            )

            if (
                self.best is None
                or chi2 < float(self.best["chi2"])
            ):
                self.best = {
                    "chi2": chi2,
                    "parameters": parameters,
                    "ordering": str(fit.ordering),
                    "prediction": prediction,
                    "observable_names": list(fit.observable_names),
                    "whitened_residual": residual.tolist(),
                }

        except Exception as exc:
            residual = np.full(
                len(self.observable_names),
                self.failure_residual,
                dtype=float,
            )
            record.update(
                {
                    "status": "Failed",
                    "chi2": None,
                    "ordering": None,
                    "prediction": None,
                    "whitened_residual": None,
                    "error": str(exc),
                }
            )

        self.history.append(record)
        self._write_checkpoint()

        if record["status"] == "Success":
            print(
                f"[eval {record['evaluation']}] "
                f"{self.phase} chi2={record['chi2']:.8g}",
                flush=True,
            )
        else:
            message = str(record["error"]).replace("\n", " ")
            if len(message) > 140:
                message = message[:137] + "..."
            print(
                f"[eval {record['evaluation']}] "
                f"{self.phase} FAILED: {message}",
                flush=True,
            )

        return residual


