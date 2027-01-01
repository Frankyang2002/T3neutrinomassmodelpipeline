"""Pipeline regression checks."""
from __future__ import annotations

# Pipeline plan

from pathlib import Path

import pytest

from common.EFT import EFTTruncation
from common.PipelinePlan import PipelinePlan
from common.Thresholds import (
    default_threshold_scale,
    resolve_threshold_scales,
)


def test_default_is_fermion_first_and_common_reference_remains_explicit() -> None:
    sequential = PipelinePlan.from_threshold_configuration(None)
    assert sequential.threshold_plan == (("F",), ("S1", "S2"))
    assert sequential.threshold_scales == ("MF", "MS")
    plan = PipelinePlan.from_threshold_configuration([["F", "S1", "S2"]])

    assert plan.threshold_plan == (("F", "S1", "S2"),)
    assert plan.threshold_scales == ("M_F_S1_S2",)
    assert plan.label == "(F,S1,S2)"
    assert plan.is_common_threshold is True
    assert plan.is_supported_production_order is True


def test_fermion_first_plan_retains_existing_default_scales() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["F"], ["S1", "S2"]]
    )

    assert plan.threshold_plan == (("F",), ("S1", "S2"))
    assert plan.threshold_scales == ("MF", "MS")
    assert plan.label == "F -> (S1,S2)"
    assert plan.is_verified_fermion_first_hierarchy is True
    assert plan.is_supported_production_order is True


def test_scalar_first_plan_remains_representable_but_is_outside_production_scope() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["S1"], ["F"], ["S2"]]
    )

    assert plan.threshold_plan == (("S1",), ("F",), ("S2",))
    assert plan.threshold_scales == ("MS1", "MF", "MS2")
    assert plan.is_supported_production_order is False
    assert "above dimension five" in plan.production_scope_error()

    lines = plan.description_lines()
    assert lines[0] == "EFT truncation: d<=5"
    assert lines[1] == "Threshold plan: S1 -> F -> S2"
    assert "active heavy fields: F, S2" in lines[3]
    assert lines[-1].endswith("active heavy fields: none")


def test_split_scalar_fermion_first_plan_is_outside_production_scope() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["F"], ["S1"], ["S2"]]
    )
    assert plan.is_supported_production_order is False


def test_explicit_threshold_scales_are_preserved() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["S2"], ["S1"], ["F"]],
        [3.0e10, "MS1_running", 1.0e8],
    )

    assert plan.threshold_scales == (3.0e10, "MS1_running", 1.0e8)


def test_pipeline_plan_exposes_dimension_five_truncation_in_summary_metadata() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["F"], ["S1", "S2"]]
    )

    metadata = plan.summary_metadata()

    # Historical threshold keys are retained for report/output compatibility.
    assert metadata["ThresholdPlan"] == [["F"], ["S1", "S2"]]
    assert metadata["ThresholdPlanLabel"] == "F -> (S1,S2)"
    assert metadata["ThresholdScales"] == ["MF", "MS"]

    # The production approximation remains explicit metadata.
    assert metadata["EFTTruncation"] == {
        "MaxOperatorDimension": 5,
        "Label": "d<=5",
    }
    assert "ThresholdOrderingPhysics" not in metadata


def test_pipeline_plan_rejects_nonproduction_operator_truncation() -> None:
    with pytest.raises(ValueError, match="supports only the d<=5 EFT truncation"):
        PipelinePlan.from_threshold_configuration(
            [["F"], ["S1", "S2"]],
            truncation=EFTTruncation(max_operator_dimension=6),
        )


def test_stage_records_preserve_historical_report_labels() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["S1"], ["F"], ["S2"]]
    )
    stages = plan.build_stage_records(Path("output/model"))

    assert [stage.label for stage in stages] == [
        "UV",
        "EFT_1_after_S1",
        "EFT_2_after_F",
        "EFT_3_after_S2",
    ]
    assert stages[1].output_dir == Path("output/model/stages/EFT_1_after_S1")
    assert stages[-1].active_field_set == frozenset()


def test_shared_scalar_plan_uses_physical_scalar_name() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["F"], ["S"]],
        shared_scalar=True,
    )

    assert plan.threshold_plan == (("F",), ("S",))
    assert plan.threshold_scales == ("MF", "MS")
    assert plan.is_verified_fermion_first_hierarchy is True
    stages = plan.build_stage_records()
    assert stages[0].active_field_set == frozenset({"F", "S"})
    assert stages[1].active_field_set == frozenset({"S"})


def test_pipeline_plan_rejects_missing_heavy_field_even_when_constructed_directly() -> None:
    from common.EFT import ThresholdStep

    with pytest.raises(ValueError, match="missing field"):
        PipelinePlan(
            threshold_steps=(
                ThresholdStep(("S1",), "MS1"),
                ThresholdStep(("F",), "MF"),
            )
        )


def test_scale_count_mismatch_is_rejected_before_execution() -> None:
    with pytest.raises(ValueError, match="once for each threshold group"):
        PipelinePlan.from_threshold_configuration(
            [["F"], ["S1", "S2"]],
            ["MF"],
        )


def test_default_threshold_scale_matches_existing_named_cases() -> None:
    assert default_threshold_scale(("F",)) == "MF"
    assert default_threshold_scale(("S",)) == "MS"
    assert default_threshold_scale(("S1",)) == "MS1"
    assert default_threshold_scale(("S2",)) == "MS2"
    assert default_threshold_scale(("S1", "S2")) == "MS"
    assert default_threshold_scale(("F", "S1")) == "M_F_S1"


def test_resolve_threshold_scales_preserves_explicit_values() -> None:
    resolved = resolve_threshold_scales(
        (("S1",), ("F",), ("S2",)),
        (1.0e9, "MF_running", 5.0e7),
    )
    assert resolved == (1.0e9, "MF_running", 5.0e7)

# Pipeline backbone

"""Architecture regression checks for the central pipeline backbone.

``pipeline.py`` coordinates the run, while CLI parsing, model selection,
numerical configuration, running, low-energy physics, validation, and reports
are delegated to specialised modules. These tests check source structure
rather than historical comment wording.
"""


import ast
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
PIPELINE_PATH = PROJECT_ROOT / "pipeline.py"


def _pipeline_source() -> str:
    return PIPELINE_PATH.read_text(encoding="utf-8")


def _pipeline_tree() -> ast.Module:
    return ast.parse(_pipeline_source())


def _function(tree: ast.Module, name: str) -> ast.FunctionDef:
    matches = [
        node
        for node in tree.body
        if isinstance(node, ast.FunctionDef) and node.name == name
    ]
    assert len(matches) == 1, f"expected exactly one {name}()"
    return matches[0]


def _called_names(node: ast.AST) -> set[str]:
    names: set[str] = set()
    for child in ast.walk(node):
        if isinstance(child, ast.Call) and isinstance(child.func, ast.Name):
            names.add(child.func.id)
    return names


def test_pipeline_remains_compact_central_backbone() -> None:
    source = _pipeline_source()
    tree = _pipeline_tree()
    assert len(source.splitlines()) < 500
    defined = {
        node.name for node in tree.body if isinstance(node, ast.FunctionDef)
    }
    assert {
        "main",
        "_attach_threshold_metadata",
        "_run_intermediate_eft_stages",
        "finish_runs",
    } <= defined


def test_pipeline_imports_configuration_helpers_instead_of_implementing_them() -> None:
    tree = _pipeline_tree()
    imports = [
        node
        for node in tree.body
        if isinstance(node, ast.ImportFrom) and node.module == "common.PipelineCLI"
    ]

    assert len(imports) == 1
    assert {(item.name, item.asname) for item in imports[0].names} == {
        ("build_argument_parser", "_build_argument_parser"),
        ("resolve_model_mode", "_resolve_model_mode"),
        ("resolve_pipeline_plan", "_resolve_pipeline_plan"),
        ("study_name", "_study_name"),
    }

    numerical_config_imports = [
        node
        for node in tree.body
        if isinstance(node, ast.ImportFrom)
        and node.module == "Numerical.Config"
    ]
    assert len(numerical_config_imports) == 1
    assert {(item.name, item.asname) for item in numerical_config_imports[0].names} == {
        ("prepare_model_numerical_config", "_prepare_model_numerical_config"),
        ("freeze_resolved_benchmark_config", "_freeze_resolved_benchmark_config"),
    }

    function_names = {
        node.name for node in tree.body if isinstance(node, ast.FunctionDef)
    }
    assert "_build_argument_parser" not in function_names
    assert "_resolve_model_mode" not in function_names
    assert "_resolve_pipeline_plan" not in function_names
    assert "_study_name" not in function_names
    assert "_build_run_records" not in function_names
    assert "_select_study_models" not in function_names
    assert "_build_and_match_t3_models" not in function_names
    assert "_prepare_model_numerical_config" not in function_names
    assert "_freeze_resolved_benchmark_config" not in function_names


def test_main_keeps_complete_calculation_order_explicit() -> None:
    tree = _pipeline_tree()
    main = _function(tree, "main")
    source = ast.get_source_segment(_pipeline_source(), main)
    assert source is not None

    ordered_calls = (
        "_build_argument_parser",
        "_resolve_model_mode",
        "_resolve_pipeline_plan",
        "_select_study_models",
        "_build_and_match_t3_models",
        "_attach_threshold_metadata",
        "organise_matched_weinberg_coefficient",
        "_run_intermediate_eft_stages",
        "_run_low_energy_neutrino_stages",
        "finish_runs",
    )
    positions = [source.index(name) for name in ordered_calls]
    assert positions == sorted(positions)


def test_main_uses_one_pipeline_plan_for_threshold_configuration() -> None:
    tree = _pipeline_tree()
    main = _function(tree, "main")
    called = _called_names(main)

    assert "_resolve_pipeline_plan" in called
    assert "_select_study_models" in called
    assert "_build_and_match_t3_models" in called
    assert "_attach_threshold_metadata" in called
    assert "_run_intermediate_eft_stages" in called

    source = ast.get_source_segment(_pipeline_source(), main)
    assert source is not None
    assert "pipeline_plan=pipeline_plan" in source


def test_metadata_attachment_delegates_to_pipeline_plan() -> None:
    tree = _pipeline_tree()
    attach = _function(tree, "_attach_threshold_metadata")
    source = ast.get_source_segment(_pipeline_source(), attach)
    assert source is not None

    assert "pipeline_plan.summary_metadata()" in source
    assert "pipeline_plan.build_stage_records(record.output_dir)" in source


def test_intermediate_dispatch_uses_physical_running_intervals() -> None:
    tree = _pipeline_tree()
    runner = _function(tree, "_run_intermediate_eft_stages")
    source = ast.get_source_segment(_pipeline_source(), runner)
    assert source is not None

    assert "pipeline_plan.running_intervals" in source
    assert "_stage_for_running_interval" in source
    assert "run_intermediate_eft_interval" in source
    assert "run_intermediate_eft_validation" in source


def test_pipeline_has_no_eft1_specific_dispatch() -> None:
    source = _pipeline_source()

    assert "from RGE.running.eft1" not in source
    assert "run_eft1_" not in source
    assert "record.first_eft_stage" not in source
    assert "_has_f_first_eft_stage" not in source
    assert "_is_f_then_s1_s2_plan" not in source
    assert "_is_f_then_scalar_threshold_plan" not in source


def test_full_study_orchestration_is_outside_the_single_study_backbone() -> None:
    source = _pipeline_source()
    tree = _pipeline_tree()

    imports = [
        node
        for node in tree.body
        if isinstance(node, ast.ImportFrom) and node.module == "Numerical.optimisation.FullStudy"
    ]
    assert len(imports) == 1
    assert {(item.name, item.asname) for item in imports[0].names} == {
        ("run_full_study", None),
    }

    function_names = {
        node.name for node in tree.body if isinstance(node, ast.FunctionDef)
    }
    assert "run_full_study" not in function_names
    assert "_forward_common_cli_args" not in function_names
    assert "import subprocess" not in source
    assert "import json" not in source
    assert "import time" not in source


def test_unsupported_intermediate_content_blocks_authoritative_low_energy_path() -> None:
    source = _pipeline_source()
    runner = _function(_pipeline_tree(), "_run_intermediate_eft_stages")
    runner_source = ast.get_source_segment(source, runner)
    assert runner_source is not None

    assert "IncompleteUnsupportedFieldContent" in runner_source
    assert "IntermediateEFTUnsupportedIntervals" in runner_source
    assert "if not outcome.attempted" in runner_source
    assert "physics_failed = True" in runner_source

    readiness = _function(_pipeline_tree(), "_ready_for_low_energy_neutrino_stages")
    readiness_source = ast.get_source_segment(source, readiness)
    assert readiness_source is not None
    assert "IntermediateEFTProductionStatus" in readiness_source
    assert "IncompleteUnsupportedFieldContent" in readiness_source

# Pipeline cli

"""Regression tests for the pipeline command-line configuration boundary."""


from pathlib import Path

import pytest

from common.PipelineCLI import (
    DEFAULT_NUMERICAL_CONFIG,
    build_argument_parser,
    resolve_model_mode,
    resolve_pipeline_plan,
    study_name,
)


def test_three_field_mode_keeps_alpha_zero_default() -> None:
    parser = build_argument_parser()
    args = parser.parse_args(["--dims", "2", "2", "1"])

    shared = resolve_model_mode(parser, args)

    assert shared is False
    assert args.alpha == 0
    assert study_name(args) == "single"


def test_shared_scalar_mode_fixes_alpha_minus_one() -> None:
    parser = build_argument_parser()
    args = parser.parse_args(["--dims", "2", "1"])

    shared = resolve_model_mode(parser, args)

    assert shared is True
    assert args.alpha == -1


def test_shared_scalar_mode_rejects_other_alpha() -> None:
    parser = build_argument_parser()
    args = parser.parse_args(["--dims", "2", "1", "--alpha", "0"])

    with pytest.raises(SystemExit) as exc_info:
        resolve_model_mode(parser, args)

    assert exc_info.value.code == 2


def test_verified_fermion_first_plan_is_accepted() -> None:
    parser = build_argument_parser()
    args = parser.parse_args(
        [
            "--dims", "2", "2", "1",
            "--threshold", "F",
            "--threshold", "S1", "S2",
        ]
    )
    shared = resolve_model_mode(parser, args)
    plan = resolve_pipeline_plan(parser, args, shared_scalar_mode=shared)

    assert plan.threshold_plan == (("F",), ("S1", "S2"))
    assert plan.threshold_scales == ("MF", "MS")
    assert plan.is_verified_fermion_first_hierarchy is True
    assert plan.is_supported_production_order is True


def test_scalar_first_threshold_plan_is_rejected_for_production() -> None:
    parser = build_argument_parser()
    args = parser.parse_args(
        [
            "--dims", "2", "2", "1",
            "--threshold", "S1",
            "--threshold", "F", "S2",
        ]
    )
    shared = resolve_model_mode(parser, args)

    with pytest.raises(SystemExit) as exc_info:
        resolve_pipeline_plan(parser, args, shared_scalar_mode=shared)

    assert exc_info.value.code == 2


def test_partially_split_scalar_hierarchy_is_rejected_for_production() -> None:
    parser = build_argument_parser()
    args = parser.parse_args(
        [
            "--dims", "2", "2", "1",
            "--threshold", "F",
            "--threshold", "S1",
            "--threshold", "S2",
        ]
    )
    shared = resolve_model_mode(parser, args)

    with pytest.raises(SystemExit) as exc_info:
        resolve_pipeline_plan(parser, args, shared_scalar_mode=shared)

    assert exc_info.value.code == 2


def test_retired_scalar_first_cli_options_are_absent() -> None:
    parser = build_argument_parser()
    assert "--eft-max-dimension" not in parser._option_string_actions
    assert "--allow-truncated-scalar-first" not in parser._option_string_actions


def test_study_name_preserves_nested_full_study_path() -> None:
    parser = build_argument_parser()
    args = parser.parse_args(["--smoke", "--study", "full/my study"])

    assert study_name(args) == "full/my_study"


def test_existing_primary_cli_modes_remain_mutually_exclusive() -> None:
    parser = build_argument_parser()

    with pytest.raises(SystemExit) as exc_info:
        parser.parse_args(["--smoke", "--dimension-comparison"])

    assert exc_info.value.code == 2


def test_bare_numerical_uses_default_pipeline_config() -> None:
    parser = build_argument_parser()
    args = parser.parse_args(
        ["--dims", "2", "2", "1", "--numerical"]
    )

    assert args.numerical == DEFAULT_NUMERICAL_CONFIG


def test_explicit_numerical_path_remains_supported() -> None:
    parser = build_argument_parser()
    args = parser.parse_args(
        [
            "--dims", "2", "2", "1",
            "--numerical", "configs/custom.json",
        ]
    )

    assert args.numerical == Path("configs/custom.json")

# Scalar first safety

"""Production-scope checks for scalar-first threshold ordering.

Scalar-first matching can require leading intermediate operators above the
project's dimension-five production truncation. The current honours-project
pipeline therefore keeps the generic threshold data model but rejects
scalar-first execution before launching matching/RGE production.
"""


from pathlib import Path

import pytest

from common.PipelineCLI import (
    build_argument_parser,
    resolve_model_mode,
    resolve_pipeline_plan,
)
from common.PipelinePlan import PipelinePlan


PROJECT_ROOT = Path(__file__).resolve().parents[2]


def test_fermion_first_d5_remains_supported_production() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["F"], ["S1", "S2"]],
        ["MF", "MS"],
    )

    assert plan.is_verified_fermion_first_hierarchy is True
    assert plan.is_supported_production_order is True
    assert plan.truncation.max_operator_dimension == 5




def test_generic_plan_can_describe_scalar_first_without_authorising_production() -> None:
    plan = PipelinePlan.from_threshold_configuration(
        [["S1"], ["F", "S2"]],
        ["MS1", "M_F_S2"],
    )

    assert plan.threshold_plan == (("S1",), ("F", "S2"))
    assert plan.is_supported_production_order is False
    assert "Scalar-first" in plan.production_scope_error()


def test_retired_scalar_first_experimental_modules_are_absent() -> None:
    retired = (
        PROJECT_ROOT / "RGE" / "general" / "Psi2Phi3RGE.py",
        PROJECT_ROOT / "RGE" / "running" / "intermediate" / "ScalarFirstDimensionSixSeed.py",
        PROJECT_ROOT / "tests" / "test_psi2phi3_rge.py",
        PROJECT_ROOT / "tests" / "test_scalar_first_dimension_six_foundation.py",
    )

    assert all(not path.exists() for path in retired)
