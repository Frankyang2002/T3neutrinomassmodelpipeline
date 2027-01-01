"""Thresholds regression checks."""
from __future__ import annotations

# Eft foundations

from itertools import permutations
from pathlib import Path

import pytest

from common.EFT import DEFAULT_EFT_TRUNCATION, EFTTruncation, ThresholdStep
from common.RunRecords import RunRecord
from common.Thresholds import (
    build_eft_stage_records,
    build_threshold_steps,
    threshold_plan_for_wolfram,
    threshold_plan_label,
    validate_threshold_plan,
)


def test_default_eft_truncation_is_explicitly_dimension_five() -> None:
    assert DEFAULT_EFT_TRUNCATION.max_operator_dimension == 5
    assert DEFAULT_EFT_TRUNCATION.label == "d<=5"
    assert DEFAULT_EFT_TRUNCATION.keeps(4)
    assert DEFAULT_EFT_TRUNCATION.keeps(5)
    assert not DEFAULT_EFT_TRUNCATION.keeps(6)


def test_invalid_operator_truncation_is_rejected() -> None:
    with pytest.raises(ValueError, match="positive"):
        EFTTruncation(max_operator_dimension=0)


def test_threshold_step_is_model_independent() -> None:
    step = ThresholdStep(fields_to_integrate=("S1", "F"), scale="M_S1F")
    assert step.fields_to_integrate == ("S1", "F")
    assert step.scale == "M_S1F"
    assert step.label == "(S1,F)"


def test_every_single_field_threshold_order_is_valid() -> None:
    for order in permutations(("F", "S1", "S2")):
        plan = validate_threshold_plan([[field] for field in order])
        assert tuple(group[0] for group in plan) == order


def test_grouped_scalar_first_plan_is_valid() -> None:
    plan = validate_threshold_plan([["S1", "S2"], ["F"]])
    assert plan == (("S1", "S2"), ("F",))
    assert threshold_plan_label(plan) == "(S1,S2) -> F"


def test_threshold_steps_preserve_order_and_scale() -> None:
    plan = validate_threshold_plan([["S1"], ["F"], ["S2"]])
    steps = build_threshold_steps(plan, ["MS1", "MF", "MS2"])

    assert [step.fields_to_integrate for step in steps] == [
        ("S1",),
        ("F",),
        ("S2",),
    ]
    assert [step.scale for step in steps] == ["MS1", "MF", "MS2"]


def test_threshold_step_count_must_match_scale_count() -> None:
    plan = validate_threshold_plan([["F"], ["S1", "S2"]])
    with pytest.raises(ValueError, match="once for each threshold group"):
        build_threshold_steps(plan, ["MF"])


def test_scalar_first_stage_metadata_tracks_physical_content() -> None:
    plan = validate_threshold_plan([["S1"], ["F"], ["S2"]])
    stages = build_eft_stage_records(plan)

    assert stages[0].label == "UV"
    assert stages[0].active_heavy_fields == ("F", "S1", "S2")

    assert stages[1].label == "EFT_1_after_S1"
    assert stages[1].integrated_fields == ("S1",)
    assert stages[1].active_field_set == frozenset({"F", "S2"})

    assert stages[2].label == "EFT_2_after_F"
    assert stages[2].integrated_fields == ("F",)
    assert stages[2].active_field_set == frozenset({"S2"})

    assert stages[3].label == "EFT_3_after_S2"
    assert stages[3].integrated_fields == ("S2",)
    assert stages[3].active_field_set == frozenset()


def test_run_record_can_find_stages_by_physical_content() -> None:
    plan = validate_threshold_plan([["S1"], ["F"], ["S2"]])
    stages = build_eft_stage_records(plan)
    record = RunRecord(
        name="test",
        alpha=0,
        d_s1=1,
        d_s2=3,
        d_f=2,
        return_code=0,
        summary={},
        output_dir=Path("output/test"),
        eft_stages=stages,
    )

    assert record.uv_stage.label == "UV"
    assert record.stage_after_integrating("S1").label == "EFT_1_after_S1"
    assert record.stage_with_active_fields("S2").label == "EFT_2_after_F"
    assert record.final_eft_stage.label == "EFT_3_after_S2"


def test_existing_first_eft_stage_property_is_preserved() -> None:
    plan = validate_threshold_plan([["F"], ["S1", "S2"]])
    record = RunRecord(
        name="test",
        alpha=-1,
        d_s1=2,
        d_s2=2,
        d_f=1,
        return_code=0,
        summary={},
        output_dir=Path("output/test"),
        eft_stages=build_eft_stage_records(plan),
    )

    assert record.first_eft_stage.label == "EFT_1_after_F"


def test_shared_scalar_plan_uses_physical_S_but_wolfram_gets_formal_roles() -> None:
    plan = validate_threshold_plan([["S"], ["F"]], shared_scalar=True)
    assert plan == (("S",), ("F",))
    assert threshold_plan_for_wolfram(plan, shared_scalar=True) == (
        ("S1", "S2"),
        ("F",),
    )

    stages = build_eft_stage_records(plan, shared_scalar=True)
    assert stages[0].active_field_set == frozenset({"F", "S"})
    assert stages[1].active_field_set == frozenset({"F"})
    assert stages[2].active_field_set == frozenset()

# Eft transitions

import pytest

from common.EFT import EFTContent, EFTTransition, EFTTruncation, ThresholdStep
from common.PipelinePlan import PipelinePlan


def test_eft_content_is_identified_by_physical_active_fields() -> None:
    content = EFTContent.from_fields(["S2", "F"])

    assert content.active_heavy_fields == frozenset({"F", "S2"})
    assert content.has_exactly("F", "S2")
    assert not content.has_exactly("F", "S1")
    assert content.heavy_field_label == "F, S2"


def test_integrating_out_field_returns_new_content_without_stage_number() -> None:
    before = EFTContent.from_fields(["F", "S1", "S2"])
    after = before.after_integrating(["S1"])

    assert after.has_exactly("F", "S2")
    assert before.has_exactly("F", "S1", "S2")


def test_cannot_integrate_out_inactive_field() -> None:
    content = EFTContent.from_fields(["F", "S2"])

    with pytest.raises(ValueError, match="not active"):
        content.after_integrating(["S1"])


def test_scalar_first_pipeline_transitions_follow_physical_content() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["S1"], ["F"], ["S2"]]
    )

    transitions = plan.transitions

    assert transitions[0].before.has_exactly("F", "S1", "S2")
    assert transitions[0].fields_to_integrate == ("S1",)
    assert transitions[0].after.has_exactly("F", "S2")

    assert transitions[1].before.has_exactly("F", "S2")
    assert transitions[1].fields_to_integrate == ("F",)
    assert transitions[1].after.has_exactly("S2")

    assert transitions[2].before.has_exactly("S2")
    assert transitions[2].fields_to_integrate == ("S2",)
    assert transitions[2].after.is_fully_decoupled


def test_fermion_first_uses_same_transition_type() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["F"], ["S1", "S2"]]
    )

    first, second = plan.transitions

    assert isinstance(first, EFTTransition)
    assert first.before.has_exactly("F", "S1", "S2")
    assert first.after.has_exactly("S1", "S2")
    assert second.after.is_fully_decoupled


def test_grouped_scalar_first_transition_is_supported() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["S1", "S2"], ["F"]]
    )

    first = plan.transitions[0]
    assert first.fields_to_integrate == ("S1", "S2")
    assert first.after.has_exactly("F")


def test_shared_scalar_transitions_use_physical_S() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["S"], ["F"]],
        shared_scalar=True,
    )

    first, second = plan.transitions
    assert first.before.has_exactly("F", "S")
    assert first.after.has_exactly("F")
    assert second.after.is_fully_decoupled


def test_truncation_is_carried_through_every_transition() -> None:
    truncation = EFTTruncation(max_operator_dimension=5)
    plan = PipelinePlan.from_threshold_configuration(
        [["S2"], ["F"], ["S1"]],
        truncation=truncation,
    )

    assert plan.initial_content.truncation == truncation
    for transition in plan.transitions:
        assert transition.before.truncation == truncation
        assert transition.after.truncation == truncation


def test_transition_rejects_inconsistent_after_content() -> None:
    before = EFTContent.from_fields(["F", "S1", "S2"])
    wrong_after = EFTContent.from_fields(["S1", "S2"])

    with pytest.raises(ValueError, match="does not match"):
        EFTTransition(
            index=1,
            step=ThresholdStep(("S1",), "MS1"),
            before=before,
            after=wrong_after,
        )


def test_final_content_is_fully_decoupled_for_every_valid_plan() -> None:
    plans = (
        [["F", "S1", "S2"]],
        [["F"], ["S1", "S2"]],
        [["S1"], ["F"], ["S2"]],
        [["S2"], ["S1"], ["F"]],
        [["S1", "S2"], ["F"]],
    )

    for threshold_groups in plans:
        plan = PipelinePlan.from_threshold_configuration(threshold_groups)
        assert plan.final_content.is_fully_decoupled

# Eft running intervals

import pytest

from common.EFT import EFTRunningInterval
from common.PipelinePlan import PipelinePlan


def test_common_threshold_has_no_intermediate_running_interval() -> None:
    plan = PipelinePlan.from_threshold_configuration([["F", "S1", "S2"]])

    assert plan.running_intervals == ()


def test_fermion_first_interval_is_scalar_only() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["F"], ["S1", "S2"]],
        ["MF", "MS"],
    )

    (interval,) = plan.running_intervals

    assert isinstance(interval, EFTRunningInterval)
    assert interval.has_exactly("S1", "S2")
    assert interval.high_scale == "MF"
    assert interval.low_scale == "MS"
    assert interval.entered_by.fields_to_integrate == ("F",)
    assert interval.exited_by.fields_to_integrate == ("S1", "S2")


def test_scalar_first_plan_exposes_each_running_region() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["S1"], ["F"], ["S2"]],
        ["MS1", "MF", "MS2"],
    )

    first, second = plan.running_intervals

    assert first.has_exactly("F", "S2")
    assert first.high_scale == "MS1"
    assert first.low_scale == "MF"

    assert second.has_exactly("S2")
    assert second.high_scale == "MF"
    assert second.low_scale == "MS2"


def test_shared_scalar_plan_uses_physical_scalar_content() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["F"], ["S"]],
        ["MF", "MS"],
        shared_scalar=True,
    )

    (interval,) = plan.running_intervals
    assert interval.has_exactly("S")


def test_running_interval_rejects_non_adjacent_thresholds() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["S1"], ["F"], ["S2"]],
    )
    first, second, third = plan.transitions

    with pytest.raises(ValueError, match="adjacent"):
        EFTRunningInterval(
            index=first.index,
            content=first.after,
            high_scale=first.scale,
            low_scale=third.scale,
            entered_by=first,
            exited_by=third,
        )

# Shared scales

import pytest
import numpy as np
from Numerical.running import _validate_scales, _log_save_scales


@pytest.mark.parametrize("end", [0, -1, 10, np.nan, np.inf])
def test_bad_scales(end):
    with pytest.raises(ValueError):
        _validate_scales(10, end)


def test_log_grid():
    np.testing.assert_allclose(_log_save_scales(1e5, 1e3, 3), [1e5, 1e4, 1e3])
    assert _validate_scales(1e5, 1e3) == (1e5, 1e3)

# Shared scalar mode

from pathlib import Path
import sys
import tempfile

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from common.T3Model import (
    shared_scalar_formal_dimensions,
    valid_shared_scalar_dimensions,
)
from common.Thresholds import (
    build_eft_stage_records,
    threshold_plan_for_wolfram,
    validate_threshold_plan,
)


def test_shared_scalar_dimensions():
    assert valid_shared_scalar_dimensions(2, 1)
    assert valid_shared_scalar_dimensions(2, 3)
    assert not valid_shared_scalar_dimensions(2, 2)
    assert shared_scalar_formal_dimensions(2, 1) == (2, 2, 1)


def test_shared_threshold_plan_is_physical_but_expands_for_matchete(tmp_path: Path):
    plan = validate_threshold_plan([["F"], ["S"]], shared_scalar=True)
    assert plan == (("F",), ("S",))
    assert threshold_plan_for_wolfram(plan, shared_scalar=True) == (
        ("F",),
        ("S1", "S2"),
    )

    stages = build_eft_stage_records(
        plan,
        tmp_path,
        shared_scalar=True,
    )
    assert stages[0].active_heavy_fields == ("F", "S")
    assert stages[1].label == "EFT_1_after_F"
    assert stages[1].active_heavy_fields == ("S",)
    assert stages[2].label == "EFT_2_after_S"
    assert stages[2].active_heavy_fields == ()


def test_shared_rge_model_counts_one_scalar_block():
    import sympy as sp
    from RGE.running.intermediate.tensors.FieldBasis import ScalarBasis

    model = ScalarBasis.t3_shared(2, sp.Rational(1, 2), include_higgs=True)
    assert tuple(model.blocks) == ("H", "S")
    assert model.total_real_scalar_dimension == 8
    assert tuple(model.block("S").indices) == (5, 6, 7, 8)


def main() -> None:
    print("=" * 72)
    print("SHARED-SCALAR MODE REGRESSION")
    print("=" * 72)

    test_shared_scalar_dimensions()
    print("PASS: shared-scalar dimensions")

    with tempfile.TemporaryDirectory() as directory:
        test_shared_threshold_plan_is_physical_but_expands_for_matchete(
            Path(directory)
        )
    print("PASS: shared-scalar threshold plan")

    test_shared_rge_model_counts_one_scalar_block()
    print("PASS: one physical scalar block")

    print("PASS: shared-scalar mode")
