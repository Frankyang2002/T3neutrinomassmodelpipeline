"""Charges regression checks."""
from __future__ import annotations

# T3 charge channels

from validation.direct_uv.charge_basis import auditt3_charge_channels_audit as audit, charge_channels


def case(f, s1, s2):
    return {"model": {"dS1": 2, "dS2": 2, "dF": 1, "alpha": -1},
            "fields": {k: {"weights_and_charges": [{"Q": str(q)} for q in vals]}
                       for k, vals in {"F": f, "S1": s1, "S2": s2}.items()}}


def test_single_intersection():
    row = charge_channels(case([0], [0, -1], [0, 1]))
    assert row["internal_charge_channels"] == ["0"]
    assert row["charge_allowed_channel_count"] == 1
    assert row["verified_loop_multiplicity"] is None


def test_two_intersections_preserve_no_compensation():
    row = charge_channels(case([0, -1], [0, -1, -2], [1, 0, -1]))
    assert row["internal_charge_channels"] == ["-1", "0"]
    assert row["charge_allowed_channel_count"] == 2
    assert row["compensation_factor"] is None


def test_empty_intersection():
    assert audit({"models": [case([1], [2], [3])]})["models"][0]["charge_allowed_channel_count"] == 0

# T3 charge resolved weights

"""Regression checks for charge-basis T3 loop coefficients.

Generated Matchete audits are optional integration fixtures, not source files.
"""

import json
import os
from pathlib import Path

import pytest
import sympy as sp

from validation.direct_uv.charge_basis import run, transformed, rotations

FIXTURES = Path(os.environ.get(
    "T3_MULTIPLICITY_INPUT_DIR",
    str(Path(__file__).resolve().parents[2] / "Reports/output/full/multiplicity"),
))


def load(name: str):
    path = FIXTURES / name
    if not path.is_file():
        pytest.skip(f"Generated charge-resolved multiplicity fixture unavailable: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def t3_charge_resolved_weights_audit():
    return run(load("component_support_audit.json"),
               load("matchete_generator_analysis.json"),
               load("cg_covariance_audit.json"),
               load("charge_channels.json"))


def test_16_models_weights():
    models = t3_charge_resolved_weights_audit()["models"]
    assert len(models) == 16
    expected = {
        "A": (-2 * sp.sqrt(3) / 3, 1),
        "B": (-2 * sp.sqrt(3) / 3, 1),
        "C": (sp.Rational(2, 3), 1),
        "D": (-2 * sp.sqrt(3) / 3, 1),
        "E": (2 * sp.sqrt(6) / 3, 2),
    }
    for rec in models:
        total, count = expected[rec["class"]]
        assert sp.simplify(sp.sympify(rec["total_group_coefficient"]) - total) == 0
        assert rec["nonzero_weight_count"] == count
        assert rec["equal_nonzero_weights"]
        assert rec["verified_physical_loop_multiplicity"] is None
        assert rec["compensation_factor"] is None


def test_E_charge_channel_weights():
    for rec in t3_charge_resolved_weights_audit()["models"]:
        if rec["class"] != "E":
            continue
        assert len(rec["channels"]) == 2
        for channel in rec["channels"]:
            assert sp.simplify(sp.sympify(channel["complex_weight"]) - sp.sqrt(6) / 3) == 0


def test_transforms_are_unitary_and_preserve_norm():
    us = rotations(load("matchete_generator_analysis.json"))
    case = load("component_support_audit.json")["cases"][0]
    for name, flags in [
        ("T3Y1CG", (True, True, False)),
        ("T3Y2CG", (True, False, True)),
        ("T3MixCG", (False, False, False, True)),
    ]:
        vertex = case["vertices"][name]
        rotated = transformed(vertex, flags, us)
        old_norm = sum(sp.sympify(c["cg_abs_squared"]) for c in vertex["components"])
        new_norm = sum(sp.conjugate(x) * x for x in rotated.values())
        assert sp.simplify(old_norm - new_norm) == 0

# T3 charge spectrum audit

"""Exact charge-spectrum regression tests."""
from fractions import Fraction
from validation.direct_uv.charge_basis import auditt3_charge_spectrum_audit as t3_charge_spectrum_audit_audit, charge_spectrum


def test_doublet_and_triplet_charges():
    assert [x['Q'] for x in charge_spectrum(2, Fraction(1, 2))] == ['1', '0']
    assert [x['Q'] for x in charge_spectrum(3, Fraction(0))] == ['1', '0', '-1']
    assert [x['Q'] for x in charge_spectrum(1, Fraction(-1))] == ['-1']


def test_audit_preserves_unknown_multiplicity():
    item = {'model': {'dS1': 2, 'dS2': 2, 'dF': 1, 'alpha': -1},
            'vertices': {'T3Y1CG': {'nonzero_component_count': 2}}}
    result = t3_charge_spectrum_audit_audit({'cases': [item]})
    assert result['models'][0]['fields']['F']['weights_and_charges'][0]['Q'] == '0'
    assert result['models'][0]['verified_loop_multiplicity'] is None
    assert result['models'][0]['compensation_factor'] is None

# T3 cg covariance

"""CG covariance audit tests; generated Matchete fixtures are optional."""

import json
import os
from pathlib import Path

import pytest

from validation.direct_uv.charge_basis import audit as t3_cg_covariance_audit, generators, tensor_residual

DATA = Path(os.environ.get(
    "T3_MULTIPLICITY_INPUT_DIR",
    str(Path(__file__).resolve().parents[2] / "Reports/output/full/multiplicity"),
))


def t3_cg_covariance_load(name: str):
    path = DATA / name
    if not path.is_file():
        pytest.skip(f"Generated Matchete multiplicity fixture unavailable: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def test_generator_algebra():
    gs = generators(t3_cg_covariance_load("matchete_generator_probe.json"))
    assert set(gs) == {1, 2, 3}


def test_all_exported_cg_tensors_are_covariant():
    component = t3_cg_covariance_load("component_support_audit.json")
    probe = t3_cg_covariance_load("matchete_generator_probe.json")
    result = t3_cg_covariance_audit(component, probe)
    assert result["count"] == 16
    assert all(x["all_covariant"] for x in result["models"])
    assert all(x["verified_loop_multiplicity"] is None for x in result["models"])


def test_corrupt_tensor_is_not_covariant():
    component = t3_cg_covariance_load("component_support_audit.json")
    probe = t3_cg_covariance_load("matchete_generator_probe.json")
    t = dict(component["cases"][0]["vertices"]["T3MixCG"])
    t["components"] = [dict(x) for x in t["components"]]
    t["components"][0]["cg"] = "99"
    assert tensor_residual(t, (False, False, False, True), generators(probe))
