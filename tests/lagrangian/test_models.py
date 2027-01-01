"""Models regression checks."""
from __future__ import annotations

# T3 field content

"""Physical field-identity tests for ordinary and shared-scalar T3 models."""


from pathlib import Path

import pytest

from common.PipelinePlan import PipelinePlan
from common.RunRecords import RunRecord
from common.T3Fields import (
    FORMAL_SCALAR_FIELDS,
    ORDINARY_T3_FIELDS,
    SHARED_SCALAR_T3_FIELDS,
    t3_heavy_field_scheme,
)
from common.Thresholds import normalise_threshold_field, threshold_plan_for_wolfram


def test_ordinary_scheme_has_three_distinct_physical_heavy_fields() -> None:
    scheme = ORDINARY_T3_FIELDS
    assert scheme.heavy_fields == ("F", "S1", "S2")
    assert scheme.scalar_fields == ("S1", "S2")
    assert scheme.scalar_field_set == frozenset({"S1", "S2"})


def test_shared_scheme_has_one_physical_scalar() -> None:
    scheme = SHARED_SCALAR_T3_FIELDS
    assert scheme.heavy_fields == ("F", "S")
    assert scheme.scalar_fields == ("S",)
    assert scheme.scalar_field_set == frozenset({"S"})


def test_shared_physical_scalar_expands_only_at_formal_matching_boundary() -> None:
    scheme = SHARED_SCALAR_T3_FIELDS
    assert FORMAL_SCALAR_FIELDS == ("S1", "S2")
    assert scheme.formal_roles_for("S") == ("S1", "S2")
    assert scheme.formal_roles_for("F") == ("F",)

    plan = (("F",), ("S",))
    assert threshold_plan_for_wolfram(plan, shared_scalar=True) == (
        ("F",),
        ("S1", "S2"),
    )


def test_shared_cli_aliases_resolve_to_physical_s() -> None:
    for alias in ("S", "scalar", "S1", "S2", "scalar_1", "scalar_2"):
        assert normalise_threshold_field(alias, shared_scalar=True) == "S"

    with pytest.raises(ValueError, match="F or S"):
        normalise_threshold_field("X", shared_scalar=True)


def test_ordinary_scheme_does_not_invent_shared_s_alias() -> None:
    with pytest.raises(ValueError, match="F, S1, or S2"):
        normalise_threshold_field("S", shared_scalar=False)


def test_pipeline_plan_and_run_record_share_one_field_scheme() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["F"], ["S"]],
        ["MF", "MS"],
        shared_scalar=True,
    )
    record = RunRecord(
        name="shared",
        alpha=-1,
        d_s1=2,
        d_s2=2,
        d_f=1,
        return_code=0,
        summary={},
        output_dir=Path("output/shared"),
        shared_scalar=True,
    )

    assert plan.field_scheme is t3_heavy_field_scheme(shared_scalar=True)
    assert record.field_scheme is plan.field_scheme
    assert record.physical_heavy_fields == ("F", "S")
    assert record.physical_scalar_fields == frozenset({"S"})


def test_ordinary_plan_uses_same_central_scalar_identity() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["F"], ["S1", "S2"]],
        ["MF", "MS"],
    )
    assert plan.field_scheme is t3_heavy_field_scheme(shared_scalar=False)
    assert plan.initial_content.active_heavy_fields == frozenset({"F", "S1", "S2"})

# T3 model names

import pytest
from common.T3Model import model_label, shorten, long_name


def test_classes():
    cases = {'A':(1,3,2),'B':(2,2,1),'C':(2,2,3),'D':(3,1,2),'E':(3,3,2)}
    for label, dims in cases.items():
        for alpha in (-4,-2,-1,0,1,2):
            short = model_label(*dims,alpha)
            assert short == f'T3-{label}-' + ('m' if alpha<0 else 'p') + str(abs(alpha))
            assert shorten(long_name(short)) == short


def test_unknown_dimensions():
    with pytest.raises(ValueError):
        model_label(1,1,1,-1)

# T3 model selection

import pytest

from common.T3Model import (
    T3_CLASSES,
    neutral_t3_class_points,
    t3_has_neutral_bsm_component,
    t3_neutral_component_fields,
    valid_t3_dimensions,
    valid_t3_topology_dimensions,
)


EXPECTED_NEUTRAL_POINTS = (
    ("A", -4),
    ("A", -2),
    ("A", 0),
    ("B", -3),
    ("B", -1),
    ("B", 1),
    ("C", -3),
    ("C", -1),
    ("C", 1),
    ("D", -2),
    ("D", 0),
    ("D", 2),
    ("E", -4),
    ("E", -2),
    ("E", 0),
    ("E", 2),
)


def test_alpha_minus4_to_2_scan_has_expected_16_neutral_points() -> None:
    points = neutral_t3_class_points(range(-4, 3))
    assert points == EXPECTED_NEUTRAL_POINTS
    assert len(points) == 16


@pytest.mark.parametrize("model_class,alpha", EXPECTED_NEUTRAL_POINTS)
def test_selected_scan_points_really_contain_a_neutral_bsm_state(
    model_class: str,
    alpha: int,
) -> None:
    dims = T3_CLASSES[model_class]
    assert t3_has_neutral_bsm_component(*dims, alpha)
    assert t3_neutral_component_fields(*dims, alpha)


def test_non_neutral_benchmark_point_is_rejected_by_neutrality_predicate() -> None:
    assert not t3_has_neutral_bsm_component(*T3_CLASSES["B"], 0)


def test_force_topology_validator_extends_dimension_scope_without_relaxing_t3() -> None:
    # (4, 4, 3) lies outside current d<=3 production support but satisfies
    # dS=dF+1 for both scalars and 4⊗4 contains the triplet.
    assert not valid_t3_dimensions(4, 4, 3)
    assert valid_t3_topology_dimensions(4, 4, 3)

    # Positive dimensions alone are not enough: this violates the T3 Yukawa
    # representation condition and must remain forbidden even in forced mode.
    assert not valid_t3_topology_dimensions(5, 5, 1)

# Former research

"""Regression contract for the removal of the parallel research namespace."""
import ast
import json
from pathlib import Path
import unittest

from common import T3Model

ROOT = Path(__file__).resolve().parents[2]


class FormerResearchTests(unittest.TestCase):

    def test_model_name_registry_and_output_label_roundtrip(self):
        self.assertIs(T3Model.CLASS_DIMS, T3Model.T3_CLASSES)
        for family, dims in T3Model.T3_CLASSES.items():
            for alpha in (-4,-2,-1,0,1,2):
                label = T3Model.model_label(*dims, alpha)
                self.assertEqual(label, f"T3-{family}-{T3Model.encode_alpha(alpha)}")
                self.assertEqual(T3Model.shorten(T3Model.long_name(label)), label)
        with self.assertRaises(ValueError):
            T3Model.model_label(1, 1, 1, -1)

    def test_no_old_python_namespace_imports(self):
        for path in ROOT.rglob("*.py"):
            if {"output", "audit", ".git", ".venv", "__pycache__", ".pytest_cache"}.intersection(path.relative_to(ROOT).parts):
                continue
            for node in ast.walk(ast.parse(path.read_text(encoding="utf-8-sig"))):
                if isinstance(node, ast.ImportFrom) and node.module:
                    self.assertNotEqual(node.module.split(".")[0], "research", path)
                elif isinstance(node, ast.Import):
                    for name in node.names:
                        self.assertNotEqual(name.name.split(".")[0], "research", path)
