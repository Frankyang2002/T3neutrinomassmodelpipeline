from common.MatchingSource import matching_source
from pathlib import Path
import hashlib
import json
import re

ROOT = Path(__file__).resolve().parents[1]

def workflow_destination(path):
    for filename in ("NUMERICAL_RETIREMENTS", "NUMERICAL_FINAL_MOVES", "NUMERICAL_RESEARCH_MOVES", "MATCHING_MOVES"):
        prior = json.loads((ROOT / "docs" / (filename + ".json")).read_text())
        candidate = prior.get(path, path)
        if isinstance(candidate, dict):
            candidate = candidate.get("replacement")
        if candidate is None:
            return None
        if isinstance(candidate, str):
            path = candidate
    from tests.test_workflow_layout import current_destination
    return current_destination(path)



def test_saved_aligned_geometry_hashes():
    folder = ROOT / "output/general_t3_stage22"
    expected = json.loads((folder / "stage22_aligned_geometry_diagnostics.json").read_bytes())["input_sha256"]
    for name in ("matchete_tensors.json", "rgbeta_native_declarations.json", "rgbeta_native_invariants.json"):
        assert hashlib.sha256((folder / name).read_bytes()).hexdigest() == expected[name]


def test_dminus2_launch_targets():
    from validation.matching.self_bilinear.phase_resolved.RunGeneralDMinus2SequentialMatching import native_stage_command
    from validation.matching.self_bilinear.phase_resolved.RunGeneralDMinus2Stage1 import WOLFRAM_SCRIPT
    from validation.matching.self_bilinear.phase_resolved.RunGeneralDMinus2ScalarThreshold import SCRIPT, make_command
    assert SCRIPT == WOLFRAM_SCRIPT == ROOT / "Lagrangian/matching/Thresholds.wl"
    assert native_stage_command("scalar_hard_one_loop", ["out", "running", "90"], "wolframscript")[3] == "scalar-real-singlet"
    assert make_command(ROOT, ROOT / "insertion.wl")[3] == "scalar-real-singlet-profile"
    for mode in ("fermion-real-singlet", "scalar-real-singlet", "scalar-real-singlet-profile"):
        assert f"(* BEGIN_BODY_{mode} *)" in matching_source(SCRIPT)


def test_relocated_research_scripts():
    moves = json.loads((ROOT / "docs/SCRIPT_MOVES.json").read_text())
    assert moves
    assert len(set(moves.values())) == len(moves)
    for old, new in moves.items():
        assert not (ROOT / old).exists(), old
        final = workflow_destination(new)
        if final is None:
            assert not (ROOT / new).exists(), new
            continue
        target = ROOT / final
        assert target.is_file(), new
        text = target.read_text(encoding="utf-8")
        from tests.test_workflow_layout import RETIRED, CURRENT_MOVES, LEDGER
        before = LEDGER["moves"].get(new, new)
        if before not in RETIRED and before not in CURRENT_MOVES:
            assert f"parents[{len(target.relative_to(ROOT).parts)-1}]" in text, new
        compile(text, new, "exec")


def test_common_native_threshold_routes():
    from collections import Counter
    from common.T3Model import neutral_t3_class_points
    from Lagrangian.matching.Runner import native_scalar_basis, native_threshold_route
    models = [f"{cls}_{alpha:+d}" for cls, alpha in neutral_t3_class_points(range(-4, 3))]
    assert len(models) == 16
    assert Counter(map(native_scalar_basis, models)) == {
        "ordinary": 8, "self-bilinear": 6, "mixed-complex": 2
    }
    for model in models:
        basis = native_scalar_basis(model)
        for order in (0, 1):
            route = native_threshold_route(model, "fermion", loop_order=order)
            assert (ROOT / route.driver).is_file()
            assert route.stage == "fermion"
        if basis == "self-bilinear":
            try:
                native_threshold_route(model, "scalar")
            except NotImplementedError:
                pass
            else:
                raise AssertionError(f"{model}: incompatible generic scalar basis accepted")
        else:
            route = native_threshold_route(model, "scalar")
            assert route.mode == ("joint" if basis == "mixed-complex" else "scalar-ordinary")
            assert (ROOT / route.driver).is_file()
    assert native_threshold_route("D_-2", "scalar", phase_resolved_singlet=True).mode == "scalar-real-singlet"
    assert native_threshold_route("D_-2", "fermion", phase_resolved_singlet=True).mode == "fermion-real-singlet"


def test_lagrangian_validation_moves():
    moves = json.loads((ROOT / "docs/LAGRANGIAN_VALIDATION_MOVES.json").read_text())
    for old, new in moves.items():
        assert not (ROOT / old).exists(), old
        final = workflow_destination(new)
        if final is not None:
            assert (ROOT / final).is_file(), new



def test_matching_layout_and_study_retirement():
    assert not list((ROOT / "Lagrangian").glob("*.wl"))
    assert not list((ROOT / "Lagrangian").glob("*.py"))
    moves = json.loads((ROOT / "docs/LAGRANGIAN_MATCHING_MOVES.json").read_text())
    for old, new in moves.items():
        assert not (ROOT / old).exists(), old
        final = workflow_destination(new)
        if final is not None:
            assert (ROOT / final).is_file(), new
    for retired in json.loads((ROOT / "docs/RETIRED_MATCHING_STUDIES.json").read_text()):
        assert not (ROOT / retired).exists(), retired
    from Lagrangian.matching.Runner import RUN_MODEL_SCRIPT
    assert RUN_MODEL_SCRIPT == ROOT / "Lagrangian/matching/RunModel.wl"
