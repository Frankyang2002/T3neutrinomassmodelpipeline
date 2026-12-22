"""Benchmark parameter definitions, sampling and model retargeting."""
from __future__ import annotations

import math
import numpy as np
from common.RunRecords import RunRecord
from copy import deepcopy
from dataclasses import dataclass
from scipy.stats import qmc
from typing import Any, Mapping, Sequence

@dataclass(frozen=True)
class BenchmarkParameter:
    """One bounded real parameter in the automatic benchmark search."""

    name: str
    binding: str
    low: float
    high: float
    scale: str = "linear"

    def validated(self) -> "BenchmarkParameter":
        name = str(self.name).strip()
        binding = str(self.binding).strip()
        low = float(self.low)
        high = float(self.high)
        scale = str(self.scale).lower()

        if not name:
            raise ValueError("Benchmark parameter name cannot be empty.")
        if not binding:
            raise ValueError(f"Benchmark parameter {name} requires a binding.")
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

        return BenchmarkParameter(
            name=name,
            binding=binding,
            low=low,
            high=high,
            scale=scale,
        )

    def from_unit(self, value: float) -> float:
        """Map one Sobol coordinate in [0,1) to the physical parameter."""

        parameter = self.validated()
        z = float(value)

        if not 0.0 <= z < 1.0:
            raise ValueError(
                f"Sobol coordinate for {parameter.name} must satisfy 0 <= z < 1."
            )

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


def default_ordinary_t3_parameters() -> tuple[BenchmarkParameter, ...]:
    """Return the canonical first-pass real-flavor benchmark search profile."""

    parameters: list[BenchmarkParameter] = [
        BenchmarkParameter(
            name="lambdaT3_real",
            binding="ordinary.lambdaT3.real",
            low=1.0e-3,
            high=3.0e-1,
            scale="log",
        )
    ]

    for yukawa in ("y1", "y2"):
        for i in range(3):
            for j in range(3):
                parameters.append(
                    BenchmarkParameter(
                        name=f"{yukawa}_{i+1}{j+1}",
                        binding=f"ordinary.{yukawa}.real.{i}.{j}",
                        low=-5.0e-1,
                        high=5.0e-1,
                        scale="linear",
                    )
                )

    return tuple(parameter.validated() for parameter in parameters)


def _parameters_from_config(
    payload: Mapping[str, Any],
) -> tuple[BenchmarkParameter, ...]:
    search = payload.get("benchmark_search", {})
    if not isinstance(search, Mapping):
        raise ValueError("benchmark_search must be an object.")

    raw_parameters = search.get("parameters")
    if raw_parameters is None:
        return default_ordinary_t3_parameters()

    if not isinstance(raw_parameters, list) or not raw_parameters:
        raise ValueError(
            "benchmark_search.parameters must be a non-empty list when supplied."
        )

    return tuple(
        BenchmarkParameter(
            name=str(item["name"]),
            binding=str(item["binding"]),
            low=float(item["low"]),
            high=float(item["high"]),
            scale=str(item.get("scale", "linear")),
        ).validated()
        for item in raw_parameters
    )


def _is_power_of_two(value: int) -> bool:
    return value > 0 and value & (value - 1) == 0


def generate_sobol_parameter_points(
    parameters: Sequence[BenchmarkParameter],
    n_points: int,
    *,
    seed: int,
) -> tuple[dict[str, float], ...]:
    """Generate a scrambled reproducible Sobol sample in physical coordinates."""

    validated = tuple(parameter.validated() for parameter in parameters)
    count = int(n_points)

    if not validated:
        raise ValueError("At least one Sobol parameter is required.")
    if not _is_power_of_two(count):
        raise ValueError(
            "Sobol benchmark n_points must be a positive power of two "
            "(for example 64, 128, 256 or 512)."
        )

    sampler = qmc.Sobol(
        d=len(validated),
        scramble=True,
        seed=int(seed),
    )
    unit_points = sampler.random_base2(
        m=int(math.log2(count))
    )

    return tuple(
        {
            parameter.name: parameter.from_unit(float(z))
            for parameter, z in zip(validated, row)
        }
        for row in unit_points
    )


def _representation_payload(record: RunRecord) -> dict[str, Any]:
    return {
        "d_s1": int(record.d_s1),
        "d_s2": int(record.d_s2),
        "d_f": int(record.d_f),
        "alpha": int(record.alpha),
        "shared_scalar": bool(record.shared_scalar),
    }


def model_benchmark_key(record: RunRecord) -> str:
    """Return a stable filesystem-safe identity for one T3 representation."""

    if record.shared_scalar:
        return (
            f"T3_shared_dS_{record.d_s1}_dF_{record.d_f}"
            f"_alpha_{record.alpha:+d}"
        ).replace("+", "p").replace("-", "m")

    return (
        f"T3_dS1_{record.d_s1}_dS2_{record.d_s2}_dF_{record.d_f}"
        f"_alpha_{record.alpha:+d}"
    ).replace("+", "p").replace("-", "m")


def retarget_payload_to_record(
    record: RunRecord,
    payload: Mapping[str, Any],
) -> dict[str, Any]:
    """Retarget a numerical template to the current model when explicitly enabled."""

    result = deepcopy(dict(payload))
    search = result.get("benchmark_search", {})

    if (
        isinstance(search, Mapping)
        and bool(search.get("enabled", False))
        and bool(search.get("use_current_model_representation", False))
    ):
        result["representation"] = _representation_payload(record)

    return result


def _set_nested_value(
    root: dict[str, Any],
    binding: str,
    value: float,
) -> None:
    """Set a dotted dictionary/list path relative to base_state."""

    parts = [part for part in str(binding).split(".") if part]
    if not parts:
        raise ValueError("Empty benchmark parameter binding.")

    current: Any = root

    for part in parts[:-1]:
        if isinstance(current, list):
            current = current[int(part)]
        elif isinstance(current, dict):
            current = current[part]
        else:
            raise TypeError(
                f"Cannot traverse benchmark binding {binding!r} through "
                f"{type(current).__name__}."
            )

    final = parts[-1]
    if isinstance(current, list):
        current[int(final)] = float(value)
    elif isinstance(current, dict):
        current[final] = float(value)
    else:
        raise TypeError(
            f"Cannot assign benchmark binding {binding!r} through "
            f"{type(current).__name__}."
        )


def apply_benchmark_parameters(
    payload: Mapping[str, Any],
    parameters: Mapping[str, float],
    definitions: Sequence[BenchmarkParameter],
) -> dict[str, Any]:
    """Return a copy of a numerical payload with benchmark values applied."""

    result = deepcopy(dict(payload))
    base_state = result.get("base_state")

    if not isinstance(base_state, dict):
        raise ValueError("Numerical payload requires a base_state object.")

    by_name = {
        parameter.name: parameter.validated()
        for parameter in definitions
    }

    missing = set(parameters) - set(by_name)
    if missing:
        raise KeyError(
            "Unknown benchmark parameter(s): "
            + ", ".join(sorted(missing))
        )

    for name, value in parameters.items():
        _set_nested_value(
            base_state,
            by_name[name].binding,
            float(value),
        )

    return result
