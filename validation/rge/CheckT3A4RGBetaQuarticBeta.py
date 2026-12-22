"""Compare the native A(-4) EFT1 quartic betas with a real-component reference.

Uses the declared RGBeta reference potential and the three-family SM
Yukawas. Requires the globally projected A(-4) EFT1 RGBeta JSON.
"""
from __future__ import annotations


import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from Numerical.running import evaluate_inputform_expression
from research.running import Aminus4EFT1Couplings as eft
from research.running.Aminus4EFT1Audit import (
    SCALAR_NAMES, _scalar_coordinate_columns, scalar_beta_tensor,
)
from research.running.Aminus4QuarticHessianIdentities import beta_monomials_exact
from research.matching.aminus4.RunAminus4FreshIndexCausalBatch import inspect_polynomial
from research.matching.aminus4.RunAminus4FreshIndexProductionBatch import compatible_native
from validation.rge.VerifyAminus4GlobalQuarticProjection import unit_point

GAUGES = {"g2": "SU2", "gY": "U1", "g3": "SU3"}
YUKAWAS = {"yu": 3, "yd": 3, "ye": 1}
TOLERANCE = 1e-10


def leg_sum(values: np.ndarray) -> np.ndarray:
    return (values[:, None, None, None] + values[None, :, None, None]
            + values[None, None, :, None] + values[None, None, None, :])


def gauge_tensor(point: dict, quartic: np.ndarray, scalar_generators: dict) -> np.ndarray:
    """Compute the gauge contribution to 16 pi² beta of the 1/4! tensor."""
    generators = np.concatenate([
        point[name] * np.asarray(scalar_generators[group]["scalar"])
        for name, group in GAUGES.items()
    ])
    casimir = np.sum(generators @ generators, axis=0).diagonal()
    pair = generators[:, None] @ generators[None, :]
    anticommutator = (pair + pair.swapaxes(0, 1)).reshape(-1, *generators.shape[1:])
    direct = np.einsum("kab,kcd->abcd", anticommutator, anticommutator, optimize=True)
    three_channels = direct + direct.transpose(0, 2, 1, 3) + direct.transpose(0, 2, 3, 1)
    return -3 * leg_sum(casimir) * quartic + 3 * three_channels


def yukawa_tensor(point: dict, quartic: np.ndarray, higgs_self: np.ndarray) -> np.ndarray:
    """Only H has renormalisable Yukawa vertices after removing heavy fermions."""
    grams = {name: point[name].conj().T @ point[name] for name in YUKAWAS}
    higgs_trace = sum(colour * np.trace(grams[name]).real for name, colour in YUKAWAS.items())
    higgs_box = -4 * sum(
        colour * np.trace(grams[name] @ grams[name]).real for name, colour in YUKAWAS.items()
    )
    higgs_mask = np.array([label.startswith("H[") for label in eft.S_LABELS])
    return leg_sum(higgs_trace * higgs_mask) * quartic + higgs_box * higgs_self


def native_vector(point: dict, expressions: dict) -> np.ndarray:
    values = np.array([
        evaluate_inputform_expression(expressions[name], point)
        for name in (*SCALAR_NAMES[:8], "lambdaT3")
    ], dtype=complex)
    if not np.isfinite(values).all() or np.max(np.abs(values[:-1].imag)) > TOLERANCE:
        raise ValueError("Invalid native quartic beta vector")
    return np.r_[values.real, values[-1].imag]


def check(payload: dict) -> dict:
    scalar = inspect_polynomial(payload, beta_monomials_exact())
    columns = _scalar_coordinate_columns()
    higgs_self = eft.quartic_columns()["lambdaH"]
    generators = eft.gauge_generators()
    expressions = payload["report_betas"]
    quartic_inputs = [(), *((name,) for name in SCALAR_NAMES)]
    zero = unit_point(())
    rng = np.random.default_rng(154)
    yukawas = {
        name: .2 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        for name in YUKAWAS
    }
    probes = {"gauge": [], "SM_Yukawa": [], "mixed": []}

    def compare(category: str, label: str, inputs: dict) -> None:
        point = eft._point(inputs)
        quartic = eft.quartic_tensor(point)
        total = (scalar_beta_tensor(quartic) + gauge_tensor(point, quartic, generators)
                 + yukawa_tensor(point, quartic, higgs_self)).ravel()
        predicted = np.linalg.lstsq(columns, total.real, rcond=1e-13)[0]
        actual = native_vector(point, expressions)
        difference = np.abs(actual - predicted)
        coordinate = int(np.argmax(difference))
        scale = max(1., float(np.linalg.norm(total)))
        closure = float(np.linalg.norm(columns @ predicted - total) / scale)
        probes[category].append({
            "point": label,
            "largest_difference_coordinate": SCALAR_NAMES[coordinate],
            "native": float(actual[coordinate]),
            "reference": float(predicted[coordinate]),
            "max_abs_difference": float(difference[coordinate]),
            "relative_reference_tensor_closure": closure,
        })

    for gauge in GAUGES:
        for names in quartic_inputs:
            compare("gauge", "+".join((gauge, *names)), {**unit_point(names), gauge: 1.})
    for active in (*combinations(GAUGES, 2), tuple(GAUGES)):
        compare("gauge", "+".join(active), {**zero, **dict.fromkeys(active, 1.)})
    for active in (*((name,) for name in YUKAWAS), tuple(YUKAWAS)):
        selected = {name: yukawas[name] for name in active}
        for names in quartic_inputs:
            compare("SM_Yukawa", "+".join((*active, *names)), {**unit_point(names), **selected})
    for i in range(5):
        point = {**zero, **{name: rng.uniform(.2, .9) for name in GAUGES}, **yukawas}
        point.update({name: rng.uniform(-.4, .4) for name in SCALAR_NAMES[:8]})
        point["lambdaT3"] = complex(*rng.uniform(-.4, .4, size=2))
        compare("mixed", f"mixed_{i + 1}", point)

    rows = [row for category in probes.values() for row in category]
    max_difference = max(row["max_abs_difference"] for row in rows)
    max_closure = max(row["relative_reference_tensor_closure"] for row in rows)
    passed = (scalar["native_vs_exact_hessian_failing_probes"] == 0
              and scalar["discrepant_monomial_count"] == 0
              and max(max_difference, max_closure) <= TOLERANCE)
    return {
        "format": "t3-a-minus4-eft1-quartic-beta-reference-audit-v1",
        "model": "A_-4",
        "passed": passed,
        "convention": eft.SIGN_CONVENTION,
        "scalar_only_probes": len(scalar["all_55_probe_details"]),
        "scalar_only_probe_failures": scalar["native_vs_exact_hessian_failing_probes"],
        "scalar_only_discrepant_monomials": scalar["discrepant_monomial_count"],
        "additional_probe_counts": {name: len(group) for name, group in probes.items()},
        "max_abs_difference_16pi2_beta": max_difference,
        "max_relative_reference_tensor_closure": max_closure,
        "tolerance": TOLERANCE,
        "probes": probes,
        "native_Matchete_to_RGBeta_component_map_certified": False,
        "physical_C5_certified": False,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("eft1_export", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error(f"Output exists: {args.output}")
    source = args.eft1_export.read_bytes()
    report = check(compatible_native(json.loads(source.decode("utf-8-sig"))))
    report["native_beta_export_sha256"] = sha256(source).hexdigest()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write("\n")
    counts = report["additional_probe_counts"]
    print(f"A(-4) quartic beta checks: {report['scalar_only_probes']} scalar-only, "
          f"{counts['gauge']} gauge, {counts['SM_Yukawa']} SM Yukawa, {counts['mixed']} mixed")
    print(f"Max gauge/Yukawa/mixed difference in 16 pi^2 beta: "
          f"{report['max_abs_difference_16pi2_beta']:.3e}")
    print("PASSED" if report["passed"] else "FAILED", args.output)
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
