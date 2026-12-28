"""Construct the authoritative hierarchical final Weinberg coefficient.

This module belongs to the matching boundary rather than RGE evolution.  It
combines the renormalized hard threshold contribution with the already-computed
direct running contribution, validates pole/RGE consistency and flavor
symmetry, and serializes the final coefficient used downstream.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

if __package__:
    from .WeinbergCoefficient import (
        _normalise_expression,
        _strip_outer_quotes,
        _looks_flavor_indexed,
        _contains_uv_pole,
        _drop_wolfram_epsilon_terms,
        _set_matchete_matching_scale_to_mf,
        _build_msbar_hard_at_mf,
        _swap_matchete_external_flavor_indices,
        _build_physical_majorana_hard,
        _swap_generic_pq,
        _direct_running_is_manifestly_symmetric,
        _contains_explicit_hbar,
        _contains_unexpanded_c12,
        _expand_boundary_tensors,
        _matchete_threshold_flavor_info,
    )
else:  # Direct script execution
    from WeinbergCoefficient import (
        _normalise_expression,
        _strip_outer_quotes,
        _looks_flavor_indexed,
        _contains_uv_pole,
        _drop_wolfram_epsilon_terms,
        _set_matchete_matching_scale_to_mf,
        _build_msbar_hard_at_mf,
        _swap_matchete_external_flavor_indices,
        _build_physical_majorana_hard,
        _swap_generic_pq,
        _direct_running_is_manifestly_symmetric,
        _contains_explicit_hbar,
        _contains_unexpanded_c12,
        _expand_boundary_tensors,
        _matchete_threshold_flavor_info,
    )


WEINBERG_KEYS = (
    "Weinberg",
    "weinberg",
    "weinberg_coefficient",
    "weinberg_running_coefficient",
    "direct_weinberg",
    "generated_weinberg",
)


# ---------------------------------------------------------------------------
# Pole/RGE consistency payload normalization
# Consolidated from the former standalone helper module.
# ---------------------------------------------------------------------------

def normalize_pole_rge_consistency(path: Path) -> dict[str, Any]:
    """Normalize and validate the independent hard-pole/RGE diagnostic."""
    path = Path(path)
    payload = json.loads(path.read_text(encoding="utf-8"))

    if payload.get("Status") != "Success":
        raise ValueError("Pole/RGE diagnostic itself is not successful.")

    validated = bool(
        payload.get("DirectLogEqualsTwicePoleResidueOneGeneration", False)
    )

    payload["ConsistencyConvention"] = "strict_one_generation_direct_vs_hard"
    payload["ConsistencyValidated"] = validated
    payload["ConsistencyReason"] = (
        "Validated: direct running log coefficient = 2 x hard pole residue"
        if validated
        else
        "Failed strict regression: direct running log coefficient != "
        "2 x hard pole residue. No normalization fallback was applied."
    )

    for key in (
        "OriginalDirectLogEqualsTwicePoleResidueOneGeneration",
        "DirectFlavorOrientationCount",
        "HardPoleFlavorOrientationCount",
        "FlavorOrientationMultiplicity",
        "OrientationResolvedDirectLogToPoleRatio",
        "OrientationResolvedDirectLogEqualsTwicePoleResidue",
    ):
        payload.pop(key, None)

    path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return payload


def _read_text(path: Path) -> str:
    text = path.read_text(encoding="utf-8").strip()
    if not text:
        raise ValueError(f"Empty coefficient file: {path}")
    return text


def _read_json(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"Expected a JSON object in {path}")
    return payload


def _find_direct_weinberg(
    payload: Any,
    path: tuple[str, ...] = (),
) -> tuple[str, str] | None:
    """Find the direct-running Weinberg correction in a transport payload."""
    if isinstance(payload, dict):
        corrections = payload.get("running_corrections")
        if isinstance(corrections, dict):
            weinberg = corrections.get("Weinberg")
            if isinstance(weinberg, dict):
                for key in (
                    "running_tensor_text",
                    "running_tensor_wolfram",
                    "expression",
                    "coefficient",
                ):
                    expr = _normalise_expression(weinberg.get(key))
                    if expr is not None:
                        return (
                            expr,
                            f"running_corrections.Weinberg.{key}",
                        )

        for key, value in payload.items():
            key_text = str(key)
            lower = key_text.lower()
            if "weinberg" in lower:
                expr = _normalise_expression(value)
                if expr is not None:
                    return expr, ".".join((*path, key_text))
                if isinstance(value, dict):
                    for child_key in (
                        "running_tensor_text",
                        "running_tensor_wolfram",
                        "expression",
                        "coefficient",
                        "value",
                    ):
                        expr = _normalise_expression(value.get(child_key))
                        if expr is not None:
                            return (
                                expr,
                                ".".join((*path, key_text, child_key)),
                            )

        for key, value in payload.items():
            result = _find_direct_weinberg(value, (*path, str(key)))
            if result is not None:
                return result

    elif isinstance(payload, list):
        for index, value in enumerate(payload):
            result = _find_direct_weinberg(value, (*path, str(index)))
            if result is not None:
                return result

    return None


def _find_scalar_metadata(payload: Any, key_name: str) -> Any | None:
    if isinstance(payload, dict):
        if key_name in payload:
            return payload[key_name]
        for value in payload.values():
            found = _find_scalar_metadata(value, key_name)
            if found is not None:
                return found
    elif isinstance(payload, list):
        for value in payload:
            found = _find_scalar_metadata(value, key_name)
            if found is not None:
                return found
    return None


def _load_pole_rge_consistency(
    threshold_c5_path: Path,
    explicit_path: Path | None = None,
) -> tuple[dict[str, Any] | None, Path | None]:
    candidate = (
        Path(explicit_path)
        if explicit_path is not None
        else threshold_c5_path.parent / "c5_pole_rge_consistency.json"
    )

    if not candidate.exists():
        return None, candidate

    payload = _read_json(candidate)
    return payload, candidate


def _pole_rge_validation_status(
    payload: dict[str, Any] | None,
) -> tuple[bool, str]:
    if payload is None:
        return False, "Pole/RGE consistency diagnostic is missing"

    status = str(payload.get("Status", payload.get("status", ""))).lower()
    if status and status != "success":
        return False, "Pole/RGE consistency diagnostic did not succeed"

    relation = payload.get(
        "DirectLogEqualsTwicePoleResidueOneGeneration",
        payload.get("direct_log_equals_twice_pole_residue_one_generation"),
    )
    ratio = payload.get(
        "DirectLogToPoleRatioOneGenerationInputForm",
        payload.get("direct_log_to_pole_ratio_one_generation"),
    )

    if relation is not True:
        return (
            False,
            "Direct-running log coefficient was not validated as twice the "
            "hard UV-pole residue",
        )

    if ratio is not None and str(ratio).strip() not in {"2", "2.0"}:
        return (
            False,
            "Pole/RGE diagnostic reported a non-2 direct-log/pole ratio",
        )

    return True, "Validated: direct running log coefficient = 2 x hard pole residue"


def _prepare_final_weinberg_state(
    *,
    threshold_c5_path: Path,
    flavor_transport_path: Path,
    pole_rge_consistency_path: Path | None,
) -> dict[str, Any]:
    threshold_c5_path = Path(threshold_c5_path)
    flavor_transport_path = Path(flavor_transport_path)

    threshold_expr = _strip_outer_quotes(_read_text(threshold_c5_path))
    transport = _read_json(flavor_transport_path)

    pole_rge_payload, resolved_pole_rge_path = _load_pole_rge_consistency(
        threshold_c5_path,
        pole_rge_consistency_path,
    )
    pole_rge_validated, pole_rge_reason = _pole_rge_validation_status(
        pole_rge_payload
    )

    found = _find_direct_weinberg(transport)
    if found is None:
        raise ValueError(
            "Could not find the direct Weinberg running correction in "
            f"{flavor_transport_path}. Expected "
            "running_corrections['Weinberg']['running_tensor_text']."
        )

    direct_expr_raw, direct_source = found
    direct_expr, boundary_replacements = _expand_boundary_tensors(
        direct_expr_raw,
        transport,
    )

    log_ratio = _find_scalar_metadata(transport, "log_ratio")
    equal_scale = _find_scalar_metadata(
        transport, "equal_scale_running_vanishes"
    )
    one_gen_matches = _find_scalar_metadata(
        transport, "one_generation_reduction_matches"
    )

    direct_is_flavor_indexed = _looks_flavor_indexed(direct_expr)
    threshold_info = _matchete_threshold_flavor_info(threshold_expr)

    threshold_has_uv_pole = _contains_uv_pole(threshold_expr)
    threshold_has_explicit_hbar = _contains_explicit_hbar(threshold_expr)
    direct_has_explicit_hbar = _contains_explicit_hbar(direct_expr)
    direct_requires_hbar = not direct_has_explicit_hbar
    c12_boundary_expanded = not _contains_unexpanded_c12(direct_expr)

    renormalized_hard = _build_msbar_hard_at_mf(
        threshold_expr,
        validation_ok=pole_rge_validated,
    )
    renormalized_hard_expr = renormalized_hard.get("expression")
    renormalized_hard_ok = (
        renormalized_hard.get("status") == "Success"
        and isinstance(renormalized_hard_expr, str)
        and not _contains_uv_pole(renormalized_hard_expr)
    )

    physical_hard = _build_physical_majorana_hard(
        renormalized_hard_expr,
        threshold_info,
    )
    physical_hard_expr = physical_hard.get("expression")
    physical_hard_ok = (
        physical_hard.get("status") == "Success"
        and isinstance(physical_hard_expr, str)
    )
    direct_running_symmetric = _direct_running_is_manifestly_symmetric(
        direct_expr
    )
    physical_direct_expr = (
        f"2*({direct_expr})" if direct_running_symmetric else None
    )

    threshold_flavor_status = (
        "explicit_full_flavor_matchete"
        if threshold_info["explicit_full_flavor"]
        else "stripped_scalar_coefficient"
    )
    direct_flavor_status = (
        "explicit_full_flavor"
        if direct_is_flavor_indexed
        else "flavor_kernel_or_symbolic_expression"
    )

    formal_threshold = "C5HardMSbarAtMF[p,q]"
    formal_direct = "DeltaC5RunDirect1[p,q]"
    formal_combined = f"{formal_threshold} + hbar*{formal_direct}"

    actual_combined_ordered = (
        f"({renormalized_hard_expr}) + hbar*({direct_expr})"
        if renormalized_hard_ok
        else None
    )
    actual_combined_physical = (
        f"({physical_hard_expr}) + hbar*({physical_direct_expr})"
        if physical_hard_ok and physical_direct_expr is not None
        else None
    )

    structurally_full_flavor = bool(
        threshold_info["explicit_full_flavor"]
        and direct_is_flavor_indexed
    )
    ready_for_ordered_full_flavor_numerics = bool(
        structurally_full_flavor
        and c12_boundary_expanded
        and pole_rge_validated
        and renormalized_hard_ok
    )
    ready_for_physical_majorana_numerics = bool(
        ready_for_ordered_full_flavor_numerics
        and physical_hard_ok
        and direct_running_symmetric
    )

    return locals()


def _physical_majorana_block_reason(state: dict[str, Any]) -> str | None:
    if state["ready_for_physical_majorana_numerics"]:
        return None

    reasons = []
    if not state["physical_hard_ok"]:
        reasons.append(
            state["physical_hard"].get("reason")
            or "Physical Majorana hard coefficient unavailable"
        )
    if not state["direct_running_symmetric"]:
        reasons.append(
            "Direct running contribution is not manifestly symmetric under p<->q"
        )
    return "; ".join(reasons)


def _ordered_full_flavor_block_reason(state: dict[str, Any]) -> str | None:
    if state["ready_for_ordered_full_flavor_numerics"]:
        return None

    reasons = []
    if not state["structurally_full_flavor"]:
        reasons.append(
            "At least one contribution does not expose explicit p,q flavor structure"
        )
    if not state["pole_rge_validated"]:
        reasons.append(state["pole_rge_reason"])
    if not state["renormalized_hard_ok"]:
        reasons.append(
            state["renormalized_hard"].get("reason")
            or "Renormalized hard threshold was not constructed"
        )
    if not state["c12_boundary_expanded"]:
        reasons.append(
            "Direct running still contains symbolic C12[p,q] instead of the "
            "expanded y1/y2 flavor kernel"
        )
    return "; ".join(reasons)


def _build_final_weinberg_payload(state: dict[str, Any]) -> dict[str, Any]:
    threshold_info = state["threshold_info"]
    renormalized_hard = state["renormalized_hard"]
    physical_hard = state["physical_hard"]

    result: dict[str, Any] = {
        "status": "Success",
        "scheme": "fixed_order_one_loop_MSbar_hierarchical",
        "formula": (
            "C5_final[p,q](MS) = C5_hard_MSbar[p,q](MF) "
            "+ hbar*DeltaC5_run_direct^(1)[p,q](MF->MS)"
        ),
        "bookkeeping": {
            "threshold_expression_already_contains_hbar": (
                state["threshold_has_explicit_hbar"]
            ),
            "direct_running_expression_already_contains_hbar": (
                state["direct_has_explicit_hbar"]
            ),
            "direct_running_requires_hbar": state["direct_requires_hbar"],
            "direct_running_object_order": "one_loop_order_one_coefficient",
        },
        "threshold_contribution_raw": {
            "source": str(state["threshold_c5_path"]),
            "expression": state["threshold_expr"],
            "contains_uv_pole": state["threshold_has_uv_pole"],
            "role": "unrenormalized Matchete hard-region diagnostic",
            "flavor_status": state["threshold_flavor_status"],
            "external_flavor_indices": threshold_info["external_flavor_indices"],
            "internal_nflavor_indices": threshold_info["internal_nflavor_indices"],
            "normalised_full_flavor_expression": threshold_info["normalised_expression"],
        },
        "renormalized_hard_threshold": {
            **renormalized_hard,
            "source": str(state["threshold_c5_path"]),
            "full_flavor_symbol": state["formal_threshold"],
            "flavor_status": state["threshold_flavor_status"],
        },
        "physical_majorana_hard_threshold": {
            **physical_hard,
            "source": str(state["threshold_c5_path"]),
            "flavor_status": (
                "explicit_full_flavor_symmetric"
                if state["physical_hard_ok"]
                else "blocked"
            ),
        },
        "direct_running_contribution": {
            "source": str(state["flavor_transport_path"]),
            "source_location": state["direct_source"],
            "raw_expression": state["direct_expr_raw"],
            "expression": state["direct_expr"],
            "physical_majorana_expression": state["physical_direct_expr"],
            "physical_majorana_conversion_factor": 2,
            "boundary_tensor_replacements": state["boundary_replacements"],
            "flavor_status": state["direct_flavor_status"],
            "full_flavor_symbol": state["formal_direct"],
            "manifestly_symmetric_under_pq": state["direct_running_symmetric"],
        },
        "combined": {
            "full_flavor_expression": state["formal_combined"],
            "ordered_expression": state["actual_combined_ordered"],
            "physical_majorana_expression": state["actual_combined_physical"],
            "structurally_full_flavor": state["structurally_full_flavor"],
            "ready_for_ordered_full_flavor_numerics": (
                state["ready_for_ordered_full_flavor_numerics"]
            ),
            "ready_for_full_flavor_numerics": (
                state["ready_for_physical_majorana_numerics"]
            ),
            "ready_for_physical_majorana_numerics": (
                state["ready_for_physical_majorana_numerics"]
            ),
            "physical_majorana_reason": _physical_majorana_block_reason(state),
            "reason": _ordered_full_flavor_block_reason(state),
        },
        "diagnostics": {
            "threshold_has_uv_pole": state["threshold_has_uv_pole"],
            "raw_threshold_preserved": True,
            "pole_rge_consistency_source": (
                str(state["resolved_pole_rge_path"])
                if state["resolved_pole_rge_path"] is not None
                else None
            ),
            "pole_rge_consistency_validated": state["pole_rge_validated"],
            "pole_rge_consistency_reason": state["pole_rge_reason"],
            "pole_rge_consistency_payload": state["pole_rge_payload"],
            "renormalized_hard_threshold_constructed": state["renormalized_hard_ok"],
            "physical_majorana_hard_constructed": state["physical_hard_ok"],
            "direct_running_manifestly_symmetric": state["direct_running_symmetric"],
            "direct_running_requires_hbar": state["direct_requires_hbar"],
            "c12_boundary_expanded": state["c12_boundary_expanded"],
            "c12_symmetry_convention_resolved": True,
        },
        "checks": {
            "equal_scale_running_vanishes": state["equal_scale"],
            "one_generation_reduction_matches": state["one_gen_matches"],
            "log_ratio": state["log_ratio"],
        },
    }

    result["one_generation_combined_expression"] = (
        f"({state['physical_hard_expr']}) + hbar*({state['physical_direct_expr']})"
        if state["physical_hard_ok"] and state["physical_direct_expr"] is not None
        else None
    )
    return result


def _write_final_weinberg_payload(
    result: dict[str, Any],
    output_path: Path | None,
) -> None:
    if output_path is None:
        return

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(result, indent=2), encoding="utf-8")


def build_final_weinberg_coefficient(
    *,
    threshold_c5_path: Path,
    flavor_transport_path: Path,
    output_path: Path | None = None,
    pole_rge_consistency_path: Path | None = None,
) -> dict[str, Any]:
    """Build the authoritative final-C5 bookkeeping object.

    Renormalized hierarchical fixed-order structure:

        C5_final^{pq}(MS)
          = C5_hard,MSbar^{pq}(MF)
          + hbar * Delta C5_run,direct^(1),pq(MF -> MS).
    """
    state = _prepare_final_weinberg_state(
        threshold_c5_path=threshold_c5_path,
        flavor_transport_path=flavor_transport_path,
        pole_rge_consistency_path=pole_rge_consistency_path,
    )
    result = _build_final_weinberg_payload(state)
    _write_final_weinberg_payload(result, output_path)
    return result


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Combine the threshold-generated Weinberg coefficient with the "
            "direct scalar-EFT running-generated Weinberg contribution."
        )
    )
    parser.add_argument(
        "threshold_c5",
        type=Path,
        help="Final threshold Matchete c5_coefficient.txt",
    )
    parser.add_argument(
        "flavor_transport",
        type=Path,
        help="Scalar-EFT full-flavor transport JSON",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("final_weinberg_coefficient.json"),
        help="Output JSON path",
    )
    parser.add_argument(
        "--pole-rge-consistency",
        type=Path,
        default=None,
        help=(
            "Optional c5_pole_rge_consistency.json. If omitted, the file is "
            "auto-discovered next to the threshold C5."
        ),
    )
    return parser


def main() -> int:
    args = _parser().parse_args()

    try:
        result = build_final_weinberg_coefficient(
            threshold_c5_path=args.threshold_c5,
            flavor_transport_path=args.flavor_transport,
            output_path=args.output,
            pole_rge_consistency_path=args.pole_rge_consistency,
        )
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

    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
