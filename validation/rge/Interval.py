"""Generic post-production validation dispatch for intermediate EFT regions.

Validation is separate from the production calculation.  This module selects an
independent validation backend from the physical EFT content and records the
result; with the scalar-only regression below.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
from pathlib import Path
from typing import Any
import sys

import sympy as sp

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from common.EFT import EFTRunningInterval
from common.RunRecords import EFTStageRecord, RunRecord
from RGE.running.IntermediateEFTRunning import (
    SCALAR_ONLY_AFTER_FERMION_BACKEND,
    intermediate_running_backend,
)

from Lagrangian.matching.coefficients.MatchingAssembly import normalize_pole_rge_consistency
from RGE.running.intermediate.tensors.WilsonTensorAdapter import load_and_build_scalar_only_wilson_tensor

SCALAR_ONLY_AFTER_FERMION_VALIDATION = "scalar_only_after_fermion_d5_validation"

@dataclass(frozen=True, slots=True)
class IntermediateEFTValidationOutcome:
    """Result of validating one completed production EFT interval."""

    attempted: bool
    success: bool
    backend: str | None
    status: str

    def __post_init__(self) -> None:
        if not self.attempted and not self.success:
            raise ValueError(
                "An unattempted validation interval cannot be marked failed."
            )
        if self.attempted and self.backend is None:
            raise ValueError(
                "An attempted validation interval must identify its backend."
            )


def intermediate_validation_backend(
    record: RunRecord,
    interval: EFTRunningInterval,
) -> str | None:
    """Return the validation backend corresponding to production support."""
    production_backend = intermediate_running_backend(record, interval)
    if production_backend == SCALAR_ONLY_AFTER_FERMION_BACKEND:
        return SCALAR_ONLY_AFTER_FERMION_VALIDATION
    return None


def run_intermediate_eft_validation(
    record: RunRecord,
    stage: EFTStageRecord,
    interval: EFTRunningInterval,
) -> IntermediateEFTValidationOutcome:
    """Validate one completed intermediate EFT interval.

    Validation may read production artifacts and write diagnostic artifacts, but
    it must not construct or replace the production EFT result.
    """
    backend = intermediate_validation_backend(record, interval)

    if backend is None:
        status = "NotImplementedForFieldContent"
        stage.summary.setdefault("IntermediateValidationStatus", status)
        stage.summary.setdefault("IntermediateValidationBackend", None)
        return IntermediateEFTValidationOutcome(
            attempted=False,
            success=True,
            backend=None,
            status=status,
        )

    stage.summary["IntermediateValidationBackend"] = backend
    stage.summary["IntermediateValidationStatus"] = "Running"
    record.summary["IntermediateEFTValidationBackend"] = backend
    record.summary["IntermediateEFTValidationStatus"] = "Running"

    if backend == SCALAR_ONLY_AFTER_FERMION_VALIDATION:
        success = run_scalar_only_after_fermion_validation(
            record,
            stage,
            interval,
        )
    else:  # Defensive guard for future validation registry edits.
        raise RuntimeError(f"No validation runner registered for backend {backend!r}.")

    status = "Success" if success else "Failed"
    stage.summary["IntermediateValidationStatus"] = status
    record.summary["IntermediateEFTValidationStatus"] = status

    return IntermediateEFTValidationOutcome(
        attempted=True,
        success=success,
        backend=backend,
        status=status,
    )

# Scalar-only independent post-production checks.
def _run_component_transport_regression(
    record: RunRecord,
    stage: EFTStageRecord,
    *,
    mu_high: str | float,
    mu_low: str | float,
) -> bool:
    """Run the historical one-generation Wilson-transport regression.

    This calculation is not used to construct the authoritative full-flavor
    one-loop C5.  It is retained as an independent compact check of the
    component RGE and fixed-order leading-log transport.
    """
    summary = record.summary

    if summary.get("EFT1WilsonRGEStatus") != "Success":
        summary["EFT1WilsonTransportStatus"] = "NotRun"
        return False

    data_dir = record.output_dir / "data"
    wilson_seed_path = data_dir / "eft1_after_F_wilson_seed.json"
    wilson_rge_path = data_dir / "eft1_wilson_rge.json"
    rgbeta_path = data_dir / "eft1_rgbeta_rge.json"
    output_path = data_dir / "eft1_wilson_at_S_threshold.json"

    required_inputs = (
        wilson_seed_path,
        wilson_rge_path,
        rgbeta_path,
    )
    missing = [path for path in required_inputs if not path.is_file()]
    if missing:
        summary["EFT1WilsonTransportStatus"] = "Failed"
        summary["EFT1WilsonTransportError"] = (
            "Missing EFT1 Wilson-transport validation input(s): "
            + ", ".join(
                path.relative_to(record.output_dir).as_posix()
                for path in missing
            )
        )
        print(
            f"  {record.name}: Wilson-transport validation failed: "
            f"{summary['EFT1WilsonTransportError']}"
        )
        return False

    print(
        f"  {record.name}: validating one-generation Wilson transport "
        f"{mu_high} -> {mu_low}...",
        flush=True,
    )

    try:
        result = run_component_wilson_transport(
            wilson_seed_path=wilson_seed_path,
            wilson_rge_path=wilson_rge_path,
            rgbeta_path=rgbeta_path,
            mu_high=mu_high,
            mu_low=mu_low,
            output_path=output_path,
        )
    except Exception as exc:
        summary["EFT1WilsonTransportStatus"] = "Failed"
        summary["EFT1WilsonTransportError"] = str(exc)
        print(
            f"  {record.name}: Wilson-transport validation failed: {exc}"
        )
        return False

    summary["EFT1WilsonTransportStatus"] = result.get("status", "Unknown")
    summary["EFT1WilsonTransportFile"] = (
        output_path.relative_to(record.output_dir).as_posix()
    )
    summary["EFT1WilsonTransportMuHigh"] = mu_high
    summary["EFT1WilsonTransportMuLow"] = mu_low
    summary["EFT1WilsonTransportLogRatio"] = (
        result.get("scales", {}).get("log_ratio", "")
    )
    summary["EFT1WilsonTransportCorrectionCount"] = result.get(
        "running_correction_component_count",
        0,
    )
    summary["EFT1WilsonTransportGeneratedCount"] = result.get(
        "generated_by_running_component_count",
        0,
    )
    summary["EFT1WilsonTransportEqualScaleCheck"] = result.get(
        "equal_scale_running_vanishes"
    )

    stage.summary.update(
        {
            "WilsonTransportStatus": summary["EFT1WilsonTransportStatus"],
            "WilsonTransportFile": summary["EFT1WilsonTransportFile"],
            "WilsonTransportMuHigh": mu_high,
            "WilsonTransportMuLow": mu_low,
            "WilsonTransportLogRatio": summary[
                "EFT1WilsonTransportLogRatio"
            ],
            "WilsonTransportCorrectionCount": summary[
                "EFT1WilsonTransportCorrectionCount"
            ],
            "WilsonTransportGeneratedCount": summary[
                "EFT1WilsonTransportGeneratedCount"
            ],
            "WilsonTransportEqualScaleCheck": summary[
                "EFT1WilsonTransportEqualScaleCheck"
            ],
        }
    )

    return bool(
        summary["EFT1WilsonTransportStatus"] == "Success"
        and summary["EFT1WilsonTransportEqualScaleCheck"] is True
    )


def _load_json_diagnostic(
    path: Path,
    *,
    label: str,
    failures: list[str],
) -> dict[str, Any] | None:
    """Load one production JSON artifact for independent validation."""
    if not path.is_file():
        failures.append(f"{label} payload is missing")
        return None

    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        failures.append(f"{label} payload is invalid: {exc}")
        return None

    if not isinstance(payload, dict):
        failures.append(f"{label} payload is not a JSON object")
        return None

    return payload


def _validate_production_diagnostics(
    record: RunRecord,
    stage: EFTStageRecord,
    failures: list[str],
) -> None:
    """Interpret diagnostic metadata emitted by production calculations.

    The production backend writes the raw RGE/flavor artifacts because they are
    required for the calculation.  Whether their diagnostic reductions pass is
    a scientific cross-check and is recorded here.  Historical summary keys are
    filled here so existing reports remain unchanged.
    """
    summary = record.summary
    data_dir = record.output_dir / "data"

    component_rge = _load_json_diagnostic(
        data_dir / "eft1_wilson_rge.json",
        label="component Wilson RGE",
        failures=failures,
    )
    if component_rge is not None:
        projection = component_rge.get("weinberg_subspace_validation") or {}
        subspace_ok = projection.get("matches_weinberg_subspace") is True
        beta_kappa = projection.get("beta_kappa_16pi2", "")
        summary["EFT1WilsonRGEWeinbergSubspaceValid"] = subspace_ok
        summary["EFT1WilsonRGEWeinbergBeta"] = beta_kappa
        stage.summary["WeinbergSubspaceValid"] = subspace_ok
        stage.summary["WeinbergBeta16Pi2"] = beta_kappa
        if not subspace_ok:
            failures.append("component RGE does not lie in the Weinberg subspace")

    flavor_seed = _load_json_diagnostic(
        data_dir / "eft1_wilson_flavor_seed.json",
        label="full-flavor Wilson boundary",
        failures=failures,
    )
    if flavor_seed is not None:
        one_generation_ok = (
            flavor_seed.get("one_generation_reduction_matches") is True
        )
        summary["EFT1FlavorSeedOneGenerationCheck"] = one_generation_ok
        if not one_generation_ok:
            failures.append("full-flavor seed fails the one-generation reduction")

    flavor_transport = _load_json_diagnostic(
        data_dir / "eft1_wilson_flavor_at_S_threshold.json",
        label="direct Weinberg running",
        failures=failures,
    )
    if flavor_transport is not None:
        equal_scale_ok = (
            flavor_transport.get("equal_scale_running_vanishes") is True
        )
        summary["EFT1FlavorTransportEqualScaleCheck"] = equal_scale_ok
        if not equal_scale_ok:
            failures.append(
                "full-flavor direct running does not vanish at equal scales"
            )


def _validate_consistency_metadata(
    record: RunRecord,
    stage: EFTStageRecord,
) -> bool:
    """Validate independent consistency metadata from production outputs."""
    summary = record.summary
    failures: list[str] = []

    _validate_production_diagnostics(record, stage, failures)

    pole_path = record.output_dir / "data" / "c5_pole_rge_consistency.json"
    if not pole_path.is_file():
        failures.append("pole/RGE consistency payload is missing")
        pole_payload = None
    else:
        try:
            pole_payload = normalize_pole_rge_consistency(pole_path)
        except Exception as exc:
            failures.append(f"pole/RGE consistency payload is invalid: {exc}")
            pole_payload = None

    if pole_payload is not None:
        summary["PoleRGEConsistencyValidated"] = pole_payload.get(
            "ConsistencyValidated"
        )
        summary["PoleRGEConsistencyReason"] = pole_payload.get(
            "ConsistencyReason"
        )
        summary["PoleRGEConsistencyRatio"] = pole_payload.get(
            "DirectLogToPoleRatioOneGenerationInputForm"
        )
        if pole_payload.get("ConsistencyValidated") is not True:
            failures.append(
                "direct-running log coefficient is not twice the hard pole residue"
            )

    final_c5_path = record.output_dir / "data" / "final_weinberg_coefficient.json"
    if not final_c5_path.is_file():
        failures.append("authoritative final C5 payload is missing")

    success = not failures
    status = "Success" if success else "Failed"
    summary["IntermediateEFTValidationStatus"] = status
    summary["IntermediateEFTValidationFailures"] = failures
    stage.summary["IntermediateValidationStatus"] = status
    stage.summary["IntermediateValidationFailures"] = failures

    if failures:
        print(
            f"  {record.name}: intermediate EFT validation failed: "
            + "; ".join(failures)
        )

    return success


def run_scalar_only_after_fermion_validation(
    record: RunRecord,
    stage: EFTStageRecord,
    interval: EFTRunningInterval,
) -> bool:
    """Run all independent checks for the verified scalar-only interval."""
    transport_ok = _run_component_transport_regression(
        record,
        stage,
        mu_high=interval.high_scale,
        mu_low=interval.low_scale,
    )
    metadata_ok = _validate_consistency_metadata(record, stage)
    return transport_ok and metadata_ok


# Fixed-order component transport diagnostic (not the production C5).

HBAR = sp.Symbol("hbar")


def _expr(raw: str | int | float | sp.Expr) -> sp.Expr:
    """Parse expressions stored by the symbolic RGE pipeline."""
    if isinstance(raw, sp.Expr):
        return raw
    return sp.sympify(
        str(raw),
        locals={
            "conjugate": sp.conjugate,
            "sqrt": sp.sqrt,
            "log": sp.log,
            "I": sp.I,
            "pi": sp.pi,
        },
    )


def _component_key(component: tuple[int, int, int, int]) -> str:
    return ",".join(str(index) for index in component)


def _parse_component_key(key: str) -> tuple[int, int, int, int]:
    pieces = tuple(int(piece) for piece in key.split(","))
    if len(pieces) != 4:
        raise ValueError(f"Invalid Wilson component key: {key!r}")
    return pieces


def _canonical_component(
    component: tuple[int, int, int, int],
) -> tuple[int, int, int, int]:
    i, j, a, b = component
    if i > j:
        i, j = j, i
    if a > b:
        a, b = b, a
    return i, j, a, b


def _text(expression: sp.Expr) -> str:
    return sp.sstr(sp.factor(sp.simplify(expression)))


def _load_rge_payload(path: Path) -> dict[str, Any]:
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    if payload.get("status") != "Success":
        raise ValueError(
            "Scalar-only Wilson-RGE payload is not successful: "
            f"{payload.get('status')!r}"
        )
    if "betas" not in payload:
        raise ValueError("Scalar-only Wilson-RGE payload contains no beta functions.")
    return payload


def _tree_boundary_components(
    wilson_seed_path: Path,
    rgbeta_path: Path,
) -> dict[tuple[int, int, int, int], sp.Expr]:
    """Reconstruct the projected C^(0) tensor used at the threshold boundary."""
    tensor = load_and_build_scalar_only_wilson_tensor(
        wilson_seed_path,
        rgbeta_path,
        chirality="PL",
        project_operator_symmetry=True,
    )

    result: dict[tuple[int, int, int, int], sp.Expr] = {}
    for component, value in tensor.nonzero_items():
        canonical = _canonical_component(component)
        result[canonical] = sp.simplify(
            result.get(canonical, sp.S.Zero) + value
        )

    return {
        component: sp.simplify(value)
        for component, value in result.items()
        if sp.simplify(value) != 0
    }


def _beta_components(
    rge_payload: dict[str, Any],
) -> dict[tuple[int, int, int, int], sp.Expr]:
    """Read the serialized component beta functions."""
    result: dict[tuple[int, int, int, int], sp.Expr] = {}

    for key, entry in rge_payload["betas"].items():
        if not isinstance(entry, dict) or "total" not in entry:
            continue

        component = _canonical_component(_parse_component_key(key))
        value = sp.simplify(_expr(entry["total"]))
        if value == 0:
            continue

        result[component] = sp.simplify(
            result.get(component, sp.S.Zero) + value
        )

    return result


def run_component_wilson_transport(
    wilson_seed_path: Path,
    wilson_rge_path: Path,
    rgbeta_path: Path,
    mu_high: str | sp.Expr,
    mu_low: str | sp.Expr,
    output_path: Path | None = None,
) -> dict[str, Any]:
    """Transport scalar-only Wilson coefficients between thresholds at O(hbar).

    With hbar = 1/(16*pi^2) and

        16*pi^2 dC/dln(mu) = beta^(1)[C^(0)],

    the interval is kept perturbatively separated as

        C(mu_low) = C^(0)
                    + hbar * log(mu_low/mu_high) * beta^(1)[C^(0)]
                    + O(hbar^2).

    The boundary tensor C^(0) is never overwritten. This is required so the
    lower threshold can distinguish tree matching, hard one-loop matching and
    inherited one-loop running.
    """

    mu_high_expr = sp.simplify(_expr(mu_high))
    mu_low_expr = sp.simplify(_expr(mu_low))

    if mu_high_expr == 0 or mu_low_expr == 0:
        raise ValueError("Threshold scales must be nonzero.")

    rge_payload = _load_rge_payload(wilson_rge_path)
    tree = _tree_boundary_components(wilson_seed_path, rgbeta_path)
    beta = _beta_components(rge_payload)

    log_ratio = sp.log(mu_low_expr / mu_high_expr)

    components = sorted(set(tree) | set(beta))

    running_one_loop: dict[tuple[int, int, int, int], sp.Expr] = {}
    full_fixed_order: dict[tuple[int, int, int, int], sp.Expr] = {}

    for component in components:
        c0 = sp.simplify(tree.get(component, sp.S.Zero))
        b1 = sp.simplify(beta.get(component, sp.S.Zero))
        c1_run = sp.simplify(log_ratio * b1)
        full = sp.simplify(c0 + HBAR * c1_run)

        if c1_run != 0:
            running_one_loop[component] = c1_run
        if full != 0:
            full_fixed_order[component] = full

    generated_by_running = sorted(
        component
        for component, value in running_one_loop.items()
        if component not in tree and sp.simplify(value) != 0
    )

    zero_log_check = all(
        sp.simplify(value.subs(mu_low_expr, mu_high_expr)) == 0
        if mu_low_expr != mu_high_expr
        else sp.simplify(value) == 0
        for value in running_one_loop.values()
    )

    payload: dict[str, Any] = {
        "status": "Success",
        "theory": rge_payload.get(
            "theory",
            "SM + S1 + S2 + tree-generated dimension-5 psi2phi2",
        ),
        "order": "fixed overall one loop",
        "convention": {
            "hbar": "1/(16*pi^2)",
            "rge": "16*pi^2*dC/dln(mu)=beta^(1)",
            "transport": (
                "C(mu_low)=C^(0)+hbar*log(mu_low/mu_high)"
                "*beta^(1)[C^(0)]+O(hbar^2)"
            ),
        },
        "scales": {
            "mu_high": _text(mu_high_expr),
            "mu_low": _text(mu_low_expr),
            "log_ratio": _text(log_ratio),
        },
        "metadata": rge_payload.get("metadata", {}),
        "tree_boundary_component_count": len(tree),
        "beta_component_count": len(beta),
        "running_correction_component_count": len(running_one_loop),
        "generated_by_running_component_count": len(generated_by_running),
        "generated_by_running_components": [
            list(component) for component in generated_by_running
        ],
        "equal_scale_running_vanishes": zero_log_check,
        "tree_boundary_components": {
            _component_key(component): _text(value)
            for component, value in sorted(tree.items())
        },
        "one_loop_running_components": {
            _component_key(component): _text(value)
            for component, value in sorted(running_one_loop.items())
        },
        "full_fixed_order_components": {
            _component_key(component): _text(value)
            for component, value in sorted(full_fixed_order.items())
        },
        "weinberg_subspace_validation": rge_payload.get(
            "weinberg_subspace_validation"
        ),
    }

    if output_path is not None:
        output_path = Path(output_path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(
            json.dumps(payload, indent=2),
            encoding="utf-8",
        )

    return payload


def run_transport_cli() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Transport tree-generated scalar-only dimension-five Wilson "
            "coefficients between two thresholds at fixed one-loop order."
        )
    )
    parser.add_argument("wilson_seed_json", type=Path)
    parser.add_argument("wilson_rge_json", type=Path)
    parser.add_argument("rgbeta_json", type=Path)
    parser.add_argument(
        "--mu-high",
        required=True,
        help="Upper threshold scale, e.g. MF or 1e10.",
    )
    parser.add_argument(
        "--mu-low",
        required=True,
        help="Lower threshold scale, e.g. MS or 1e8.",
    )
    parser.add_argument("--output", type=Path)

    args = parser.parse_args()

    payload = run_component_wilson_transport(
        wilson_seed_path=args.wilson_seed_json,
        wilson_rge_path=args.wilson_rge_json,
        rgbeta_path=args.rgbeta_json,
        mu_high=args.mu_high,
        mu_low=args.mu_low,
        output_path=args.output,
    )

    summary = {
        "status": payload["status"],
        "mu_high": payload["scales"]["mu_high"],
        "mu_low": payload["scales"]["mu_low"],
        "log_ratio": payload["scales"]["log_ratio"],
        "tree_boundary_component_count": payload[
            "tree_boundary_component_count"
        ],
        "beta_component_count": payload["beta_component_count"],
        "running_correction_component_count": payload[
            "running_correction_component_count"
        ],
        "generated_by_running_component_count": payload[
            "generated_by_running_component_count"
        ],
        "equal_scale_running_vanishes": payload[
            "equal_scale_running_vanishes"
        ],
    }
    print(json.dumps(summary, indent=2))

    return 0



if __name__ == "__main__":
    raise SystemExit(run_transport_cli())
