"""Regression contracts for the streamlined native entry points.

These static checks do not certify live Matchete matching. The optional numeric
Wolfram evaluator regression runs without Matchete when wolframscript exists.
"""
from pathlib import Path
import json
import shutil
import subprocess

import pytest

ROOT = Path(__file__).resolve().parents[1]
LAG = ROOT / "Lagrangian"

def test_merged_native_sources_have_distinct_modes():
    mixed = (LAG / "MixedMassBasis.wl").read_text(encoding="utf-8")
    assert 'fermionFirst = MemberQ[{"fermion-tree","fermion-loop"}, matchingMode];' in mixed
    assert mixed.count("T3MEPerform[] := Module[") == 1
    assert mixed.count("T3MEBuildNativeTopology[] := Module[") == 1
    assert 'Mass->{Light,MSX}' in mixed and 'Mass->{Light,MSY}' in mixed
    assert 'Mass->{Heavy,MSX}' in mixed and 'Mass->{Heavy,MSY}' in mixed
    assert 'If[matchingMode === "basis",' in mixed
    assert 'If[matchingMode === "fermion-tree",' in mixed
    assert 'matchingResult["EOMEFT"]' in mixed
    diagnostic = (LAG / "MixedScalarThresholdDiagnostics.wl").read_text(encoding="utf-8")
    assert diagnostic.count("T3MEScalarThresholdPerform[] := Module[") == 1
    assert 'If[diagnosticMode === "fresh-x",' in diagnostic
    assert 'If[diagnosticMode === "xy",' in diagnostic
    assert 'If[diagnosticMode === "native-cg",' in diagnostic
    assert 'If[MemberQ[{"residual","native-cg","fresh-x"}, diagnosticMode]' in diagnostic
    assert 'DiagnosticModeUnexpectedlyReachedYMatching' in diagnostic
    assert 'physical_sequential_matching_certified"->False' in diagnostic

def test_unified_fresh_child_gate():
    from scripts.RunT3EFT1WilsonTensorBatch import preflight
    result = preflight(ROOT, verify_real=False)
    assert result["status"] == "EFT1WilsonTensorSourceGatePassed"
    assert result["hard_one_loop_and_eft1_wilson_running_certified"] is False
    launcher = (LAG / "RunMatching.wl").read_text(encoding="utf-8")
    assert launcher.count('RunFreshThresholdStage[\n') >= 1
    child = (LAG / "RunThresholdStage.wl").read_text(encoding="utf-8")
    assert child.count('DefineCoupling[T3EFT1W12, Indices -> {Flavor, Flavor}') == 1
    assert 'If[contractedWilsonMode,' in child

def test_generated_y_only_source_is_reproducible():
    from Numerical.experimental.T3BCYOnlyMatcheteBuilder import adapt
    source = (LAG / "RunGeneralT3EFT1ScalarThresholdProbe.wl").read_text(encoding="utf-8-sig")
    generated = adapt(source)
    import hashlib
    # The tracked generated copy was byte-identical before retirement.
    assert hashlib.sha256(generated.encode("utf-8")).hexdigest() == "f0364a59b73b4f6cefc5e737f611b167946650367ac8e771a999e11d66dd3ead"
    assert 'Mass->{Light,MSX}' in generated and 'Mass->{Heavy,MSY}' in generated

@pytest.mark.skipif(shutil.which("wolframscript") is None, reason="Wolfram kernel unavailable")
def test_single_c5_evaluator_both_modes(tmp_path):
    expr = tmp_path / "c5.txt"
    expr.write_text("2 Coupling[y1] Coupling[y2] + 3 Coupling[y1] Coupling[y2Conj]", encoding="utf-8")
    for mode, points in (
        ("selected", [{"index": 0, "channel": channel, "couplings": {}} for channel in ("y2", "y2Conj")]),
        ("all", [{"index": 0, "couplings": {}}]),
    ):
        inp = tmp_path / f"{mode}.json"
        out = tmp_path / f"{mode}_result.json"
        inp.write_text(json.dumps({"points": points, "hbar_value": 1.0, "evaluation_mode": mode}))
        proc = subprocess.run(["wolframscript", "-file", str(LAG / "EvaluateC5.wl"),
                               str(expr), str(inp), str(out)], capture_output=True, text=True,
                              timeout=120, cwd=ROOT)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        result = json.loads(out.read_text())
        assert all(item["ok"] for item in result["results"])
        assert sorted(complex(item["real"], item["imag"]).real for item in result["results"]) == [2.0, 3.0]
