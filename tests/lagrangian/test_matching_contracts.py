"""Matching contracts regression checks."""
from __future__ import annotations

import pytest
from tests.fixtures.artifacts import require_saved_artifacts

# Matching layout

"""Matching structure, preserved sources and physical-default regression checks."""
import ast
from hashlib import sha256
import json
from pathlib import Path
import re
import tempfile
import unittest
import numpy as np

from common.MatchingSource import matching_source, matching_source_digest, matching_source_files
from common.PipelinePlan import PipelinePlan
from Lagrangian.matching.Runner import native_scalar_basis, native_threshold_route
from common.T3Model import ALL_MODELS
from Numerical.matching.ScalarMatching import b0bar, master_weinberg_template
from validation.matching.scalar.joint_scalar_source import b0bar as reference_b0bar
from validation.matching.scalar.joint_scalar_source import weinberg_tensor

ROOT = Path(__file__).resolve().parents[2]

def balanced_wolfram(text):
    """Lexical check only; nested comments and quoted strings are opaque."""
    opening = {"[": "]", "(": ")", "{": "}"}
    stack = []
    comment = 0
    string = False
    i = 0
    while i < len(text):
        double = text[i:i+2]
        char = text[i]
        if comment:
            if double == "(*": comment += 1; i += 2; continue
            if double == "*)": comment -= 1; i += 2; continue
        elif string:
            if char == "\\": i += 2; continue
            if char == '"': string = False
        elif double == "(*":
            comment = 1; i += 2; continue
        elif char == '"':
            string = True
        elif char in opening:
            stack.append(opening[char])
        elif char in opening.values():
            if not stack or stack.pop() != char:
                return False
        i += 1
    return not (stack or comment or string)

class MatchingLayoutTests(unittest.TestCase):


    def test_wolfram_invocation_preserves_argument_order(self):
        from Lagrangian.matching.Runner import wolfram_script_command
        self.assertEqual(wolfram_script_command(Path("a b.wl"), [Path("x y"), "fermion", "1"],
                                              executable="custom"),
                         ["custom", "-file", "a b.wl", "x y", "fermion", "1"])

    def test_source_digest_includes_dependencies(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            child = root / "body.wl"
            driver = root / "driver.wl"
            child.write_text("test[x_] := x;\n")
            driver.write_text('Get[FileNameJoin[{root, "body.wl"}]]; (* T3_INCLUDE body.wl *)\n')
            first = matching_source_digest(driver)
            child.write_text("test[x_] := x+1;\n")
            self.assertNotEqual(first, matching_source_digest(driver))
            child.unlink()
            with self.assertRaises(FileNotFoundError):
                matching_source_digest(driver)


    def test_production_default_and_explicit_reference(self):
        for shared in (False, True):
            scalars = ("S",) if shared else ("S1", "S2")
            p = PipelinePlan.from_threshold_configuration(None, shared_scalar=shared)
            self.assertEqual(p.threshold_plan, (("F",), scalars))
            self.assertEqual(p.threshold_scales, ("MF", "MS"))
            p = PipelinePlan.from_threshold_configuration([["F", *scalars]], shared_scalar=shared)
            self.assertTrue(p.is_common_threshold)
        self.assertIn('Return[{{"F"}, {"S1", "S2"}}]', (ROOT/"Lagrangian/matching/RunModel.wl").read_text())

    def test_native_batch_plan_and_failed_stage_is_not_certified(self):
        from Lagrangian.matching.Runner import native_batch_plan,execute_native_batch
        from unittest.mock import patch,MagicMock
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)
            plan=native_batch_plan(ROOT,ALL_MODELS,d/'runs')
            self.assertEqual(len(plan),16)
            self.assertEqual(sum(r['status']=='Ready' for r in plan),14)
            self.assertEqual(sum('scalar-split-real' in r.get('scalar',[]) for r in plan),6)
            self.assertEqual(sum('scalar-ordinary' in r.get('scalar',[]) for r in plan),8)
            for r in plan:self.assertFalse(r['complete_C5_certified'])
            # A failed F process must not trigger an S process or claim success.
            p=MagicMock();p.wait.return_value=5
            with patch('Lagrangian.matching.Runner.shutil.which',return_value='fake'),patch(
                'Lagrangian.matching.Runner.subprocess.Popen',return_value=p) as launch:
                out=execute_native_batch(ROOT,['D_-2','B_-1'],d/'runs')
                self.assertEqual(launch.call_count,1)
                self.assertEqual([r['status'] for r in out['models']],
                    ['BlockedNativeStage','BlockedMissingMixedInput'])
                self.assertFalse(out['full_sequential_C5_certified'])

    def test_native_routing_preserves_all_existing_capabilities(self):
        counts = {}
        for model in ALL_MODELS:
            basis = native_scalar_basis(model)
            counts[basis] = counts.get(basis, 0) + 1
            route = native_threshold_route(model, "fermion")
            self.assertTrue((ROOT/route.driver).is_file())
            if basis == "self-bilinear":
                with self.assertRaises(NotImplementedError): native_threshold_route(model, "scalar")
            else:
                self.assertEqual(native_threshold_route(model, "scalar").mode,
                                 "joint" if basis=="mixed-complex" else "scalar-ordinary")
        self.assertEqual(counts, {"ordinary":8, "mixed-complex":2, "self-bilinear":6})
        self.assertEqual(native_threshold_route("D_-2","scalar",phase_resolved_singlet=True).mode,"scalar-real-singlet")

    def test_experimental_split_real_route_is_explicit_and_basis_checked(self):
        from Lagrangian.matching.Runner import native_threshold_command
        from common.T3Model import encode_alpha
        count = 0
        for model in ALL_MODELS:
            basis = native_scalar_basis(model)
            cls, alpha = model.split("_")
            args = [cls, encode_alpha(int(alpha)), "F/data", "S", "90", "extended"]
            if basis == "self-bilinear":
                count += 1
                route = native_threshold_route(model, "scalar", experimental_split_real=True)
                self.assertEqual((route.mode, route.mass_basis), ("scalar-split-real", "split-real"))
                command = native_threshold_command(ROOT, model, "scalar", args,
                                                   experimental_split_real=True)
                self.assertEqual(command[3:], ["scalar-split-real", *args])
                with self.assertRaises(ValueError):
                    native_threshold_command(ROOT, model, "scalar", args[:-1],
                                             experimental_split_real=True)
                with self.assertRaises(ValueError):
                    native_threshold_command(ROOT, model, "scalar", [*args[:-1], "baseline"],
                                             experimental_split_real=True)
                with self.assertRaises(NotImplementedError):
                    native_threshold_route(model, "scalar")
                with self.assertRaises(ValueError):
                    native_threshold_route(model, "scalar", loop_order=0, experimental_split_real=True)
                with self.assertRaises(ValueError):
                    native_threshold_route(model, "scalar", experimental_split_real=True,
                                           phase_resolved_singlet=True)
            else:
                with self.assertRaises(ValueError):
                    native_threshold_route(model, "scalar", experimental_split_real=True)
        self.assertEqual(count, 6)
        native = ROOT / "Lagrangian/matching/native"
        fermion = (native / "FermionMatching.wl").read_text()
        scalar = (native / "ScalarMatching.wl").read_text()
        self.assertIn("eft1_after_F_split_quartic_inventory.json", fermion)
        self.assertIn("TreeSourceSHA256", fermion)
        self.assertIn("Split-real seed term inventory differs from the complete saved EFT1", scalar)
        self.assertIn("NativeSplitRealPhysicalCertification", scalar)
        self.assertIn('"FullSequentialC5Certified" -> False', scalar)

    def test_native_field_polynomial_degree_with_inert_wolfram(self):
        import shutil
        import subprocess
        if not shutil.which("wolframscript"):
            self.skipTest("Wolfram kernel unavailable")
        native = ROOT / "Lagrangian/matching/native"
        engine = (native / "MatcheteMatching.wl").read_text()
        export = (native / "EFTExport.wl").read_text()
        # Only actual helpers, with inert Field/CG/GammaCC objects.
        helpers = engine[engine.index("ClearAll[T3NativeExpandedTerms"):]
        helpers += export[export.index("ClearAll[T3NativeScalarSectors"):]
        checks = """
a=Field[T3Scalar1Minus,Scalar,{},{}];
b=OtherContext`Field[NewScalar2,OtherContext`Scalar,{},{}];
h=Field[H,Scalar,{},{}];
If[T3NativeFieldDegree[Bar[a]^2 b,{"T3Scalar1Minus"}]=!=2,Exit[1]];
If[T3NativeFieldDegree[a^3 b,{"T3Scalar1Minus","NewScalar2"}]=!=4,Exit[2]];
w=GammaCC[0] a^2;
q=h^2 a^2;
r=h^2 b^2;
inv=T3NativeScalarSectors[w+q+r+h^2,{{"T3Scalar1Minus"},{"NewScalar2"}}];
If[Length[inv["Wilson"]]=!=1 || Length[inv["Quartics"]]=!=2,Exit[3]];
Exit[0];
"""
        with tempfile.TemporaryDirectory() as d:
            script = Path(d) / "inert.wl"
            script.write_text(helpers + checks)
            proc = subprocess.run(["wolframscript", "-file", str(script)],
                                  capture_output=True, text=True, timeout=120)
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)

    def test_independent_bubble_reference_and_normalisation(self):
        for a,b,mu in [(1.,1.,2.), (1.,1.0000001,1.), (1.,3.,0.6), (1e6,1e8,250.)]:
            np.testing.assert_allclose(b0bar(a,b,mu),reference_b0bar(a,b,mu),rtol=2e-13,atol=2e-13)
        np.testing.assert_allclose(master_weinberg_template()*2, weinberg_tensor(),rtol=0,atol=1e-16)

    def test_native_scope_and_relocated_reference_contracts(self):
        """Static gates for native source that cannot be run without Wolfram."""
        native=ROOT/"Lagrangian/matching/native"
        expected={"EFTExport.wl","FixedOrderMatching.wl","MatcheteMatching.wl",
                  "SequentialMatching.wl","ThresholdRegistry.wl",
                  "FermionMatching.wl","ScalarMatching.wl"}
        self.assertEqual({p.relative_to(native).as_posix() for p in native.rglob("*") if p.is_file()},expected)
        r=ROOT/"validation/native/rgbeta"
        uv=(r/"ExportGeneralUVBetas.wl").read_text()
        self.assertIn('"stage30-A-p0-coupled-uv-rgbeta-betas-v1"',uv)
        self.assertIn('"stage31-multi-model-coupled-uv-rgbeta-betas-v1"',uv)
        self.assertIn('Length[all]=!=16',uv)
        self.assertIn('dims=!={1,3,2} || alpha=!=0 || Length[names]=!=5',uv)
        self.assertEqual(uv.count('nativeResult=BetaTerm[Quartic,1]'),1)
        self.assertIn('projectedBase=Association@Table',uv)
        self.assertIn('T3GeneralQuarticReusedCount',uv)
        eft=(r/"ExportGeneralEFT1Betas.wl").read_text()
        for fmt in ('stage34-ordinary-t3-eft1-projected-rgbeta-v1',
                    't3-bulk-general-scalar-eft1-rgbeta-v1',
                    'batch20-b-p1-coupled-eft1-rgbeta-betas-v1'):
            self.assertIn(fmt,eft)
        self.assertEqual(eft.count('raw=RGBeta`BetaTerm[RGBeta`Quartic,1]'),1)
        self.assertEqual(eft.count('projection=T3EFT1ProjectQuartics[]'),2)
        self.assertIn('new_stage29_quartics_integrated" -> False',eft)
        self.assertIn('physical_coupling_mapping_certified',eft)
        witness=(ROOT/"validation/native/matchete/RunMixedMajoranaScalarQuadratic.wl").read_text()
        for check in ('B_-1','C_-1','BMEqual[cs1[[1,1]],1]',
                      'BMEqual[cs2[[1,2]],1]','BMEqual[cs1[[1,2,1]],3^(-1/4)]',
                      'BMEqual[cs2[[1,2,2]],-3^(-1/4)]','triplet_mass_metric_in_weight_basis_verified_by_live_native'):
            self.assertIn(check,witness)
        self.assertIn('"physical_source_certified"->False',witness)

    def test_shared_bounded_operations_preserve_backend_specific_routes(self):
        native=ROOT/"Lagrangian/matching/native"
        engine=(native/"MatcheteMatching.wl").read_text()
        self.assertIn("SetAttributes[T3NativeBounded,HoldFirst]",engine)
        self.assertIn("CheckAbort[UsingFrontEnd[operation],$Aborted],seconds,$TimedOut]",engine)
        scalar = (native/"ScalarMatching.wl").read_text()
        for mode in ("scalar-ordinary", "scalar-real-singlet"):
            source=scalar.split("(* BEGIN_BODY_"+mode+" *)",1)[1].split("(* END_BODY_"+mode+" *)",1)[0]
            self.assertIn("T3NativeBounded[CheckLagrangian[matchInput], limit]",source)
            self.assertIn("T3NativeBounded[Match[matchInput, EFTOrder -> 5, LoopOrder -> 1], limit]",source)
            self.assertIn("T3NativeScalarReduction[",source)
        self.assertEqual(scalar.count("T3NativeAlphaIndexKey[term,"),2)
        for op in ("GreensSimplify","EOMSimplify","EvaluateLoopFunctions","ReplaceEffectiveCouplings"):
            self.assertIn('"'+op+'", '+op+'[expr]',engine)
        self.assertIn('RunT3Matching[scalarEFT,5,1]',scalar)

    def test_consolidated_lagrangian_ownership_and_shared_checks(self):
        from Lagrangian.model.SymbolicStudy import audit
        report = audit()
        self.assertEqual((report["models_checked"],report["quadratic_slots"]), (16,8))
        self.assertEqual((report["neutral_self_bilinear_slots"],
                          report["opposite_hypercharge_doublet_mixing_slots"]), (6,2))
        self.assertFalse(report["mass_threshold_matching_completed"])
        self.assertFalse((ROOT/"Lagrangian/model/QuadraticInventory.py").exists())
        basis = (ROOT/"Lagrangian/matching/MassBasis.wl").read_text()
        self.assertTrue(balanced_wolfram(basis))
        self.assertEqual(basis.count("T3MESeparateSourceInteractions["),7)
        self.assertEqual(basis.count("T3MEExactTensorProjection["),4)
        driver = matching_source(ROOT/"Lagrangian/matching/RunMatching.wl")
        self.assertNotIn("T3ContractTreeWilson[",driver)
        diagnostic = (ROOT/"validation/matching/self_bilinear/PartialHardSoftMatching.wl").read_text()
        self.assertIn("T3ContractTreeWilson[expr_,extraSpecies_Integer,fail_]",diagnostic)
        exporter = ROOT/"validation/conventions/group_theory/ExportUVCGRegistry.wl"
        self.assertTrue(exporter.is_file())
        self.assertTrue(balanced_wolfram(exporter.read_text()))
        self.assertFalse((ROOT/"Lagrangian/interactions/ExportUVCGRegistry.wl").exists())
        resume = (ROOT/"Lagrangian/matching/ScalarThresholdMatching.py").read_text()
        self.assertIn('default=Path(__file__).resolve().with_name("RunThresholdStage.wl")',resume)

    def test_symbolic_workflow_and_optional_diagnostic_ownership(self):
        from Lagrangian.model import SymbolicStudy as symbolic
        self.assertFalse((ROOT/"Lagrangian/model/ScalarInventory.py").exists())
        self.assertEqual(symbolic.audit()["quadratic_slots"],8)
        self.assertIn("Lagrangian/model/SymbolicStudy.py",symbolic.fingerprint())
        self.assertNotIn("Lagrangian/model/ScalarInventory.py",symbolic.fingerprint())
        native=ROOT/"Lagrangian/matching/native"
        diagnostic=ROOT/"validation/matching/ThresholdDiagnostics.wl"
        text=diagnostic.read_text()
        self.assertTrue(balanced_wolfram(text))
        for file,name in [("ThresholdRegistry.wl","T3DiagnoseInheritedPole"),
                          ("FixedOrderMatching.wl","T3DiagnoseLocalLoop"),
                          ("FixedOrderMatching.wl","T3DiagnoseInheritedRunning")]:
            source=(native/file).read_text()
            self.assertEqual(source.count(name+"[];"),1)
            self.assertIn(name+"[] := (",text)
        reports=(ROOT/"Lagrangian/matching/coefficients/ThresholdCoefficientReports.wl").read_text()
        self.assertIn("T3ExportThresholdProvenance[];",reports)
        self.assertIn("c5PoleRGEConsistency",reports)
        self.assertIn("T3ExportThresholdProvenance[] := (",text)
        fixed=(native/"FixedOrderMatching.wl").read_text()
        self.assertIn("nextLoop = Expand[localLoopCorrection + inheritedLoopCorrection]",fixed)
        self.assertNotIn("C5PieceDiagnostic[",fixed)
        self.assertIn(diagnostic,matching_source_files(ROOT/"Lagrangian/matching/RunThresholdStage.wl"))

    def test_native_process_group_cleanup(self):
        from unittest.mock import Mock, patch
        import subprocess
        from Lagrangian.matching import Runner
        process=Mock(pid=123,poll=Mock(return_value=None))
        with patch.object(Runner.os,"name","posix"), patch.object(Runner.os,"killpg") as killpg:
            process.wait.side_effect=[subprocess.TimeoutExpired("native",5),None]
            Runner.terminate_native_process_tree(process,term_timeout=5,final_timeout=10)
            self.assertEqual([call.args for call in killpg.call_args_list],
                             [(123,Runner.signal.SIGTERM),(123,Runner.signal.SIGKILL)])
            self.assertEqual([call.kwargs for call in process.wait.call_args_list],
                             [{"timeout":5},{"timeout":10}])
        process.reset_mock();process.wait.side_effect=None
        with patch.object(Runner.os,"name","nt"),patch.object(Runner.subprocess,"run") as run:
            Runner.terminate_native_process_tree(process)
            self.assertEqual(run.call_args.args[0],["taskkill","/PID","123","/T","/F"])
            process.wait.assert_called_once_with(timeout=8)

# Main layout

from common.MatchingSource import matching_source
from pathlib import Path
import hashlib
import json
import re

ROOT = Path(__file__).resolve().parents[2]




@pytest.mark.artifact
def test_saved_aligned_geometry_hashes():
    folder = ROOT / "output/general_t3_stage22"
    require_saved_artifacts(folder/"stage22_aligned_geometry_diagnostics.json", folder/"matchete_tensors.json", folder/"rgbeta_native_declarations.json", folder/"rgbeta_native_invariants.json")
    expected = json.loads((folder / "stage22_aligned_geometry_diagnostics.json").read_bytes())["input_sha256"]
    for name in ("matchete_tensors.json", "rgbeta_native_declarations.json", "rgbeta_native_invariants.json"):
        assert hashlib.sha256((folder / name).read_bytes()).hexdigest() == expected[name]


def test_dminus2_launch_targets():
    from validation.matching.scalar.RunGeneralDMinus2SequentialMatching import native_stage_command
    from validation.matching.scalar.RunGeneralDMinus2ScalarThreshold import WOLFRAM_SCRIPT
    from validation.matching.scalar.RunGeneralDMinus2ScalarThreshold import SCRIPT, make_command
    assert SCRIPT == WOLFRAM_SCRIPT == ROOT / "Lagrangian/matching/Thresholds.wl"
    assert native_stage_command("scalar_hard_one_loop", ["out", "running", "90"], "wolframscript")[3] == "scalar-real-singlet"
    assert make_command(ROOT, ROOT / "insertion.wl")[3] == "scalar-real-singlet-profile"
    for mode in ("fermion-real-singlet", "scalar-real-singlet", "scalar-real-singlet-profile"):
        assert f"(* BEGIN_BODY_{mode} *)" in matching_source(SCRIPT)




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

# Lagrangian consolidation

"""Regression contracts for the streamlined native entry points.

These static checks do not certify live Matchete matching. The optional numeric
Wolfram evaluator regression runs without Matchete when wolframscript exists.
"""
from common.MatchingSource import matching_source, matching_source_digest
from pathlib import Path
import json
import shutil
import subprocess

import pytest

ROOT = Path(__file__).resolve().parents[2]
LAG = ROOT / "Lagrangian" / "matching"

def test_merged_native_sources_have_distinct_modes():
    mixed = matching_source(LAG / "Thresholds.wl") + (LAG / "MassBasis.wl").read_text(encoding="utf-8")
    assert 'fermionFirst = MemberQ[{"fermion-tree","fermion-loop"}, matchingMode];' in mixed
    assert mixed.count("T3MEPerform[] := Module[") == 1
    assert mixed.count("T3MEBuildNativeTopology[] := Module[") == 1
    assert 'Mass->{Light,MSX}' in mixed and 'Mass->{Light,MSY}' in mixed
    assert 'Mass->{Heavy,MSX}' in mixed and 'Mass->{Heavy,MSY}' in mixed
    assert 'If[matchingMode === "basis",' in mixed
    assert 'If[matchingMode === "fermion-tree",' in mixed
    assert 'matchingResult["EOMEFT"]' in mixed
    diagnostic = mixed + (ROOT / "validation/lagrangian/MixedThresholdDiagnostics.wl").read_text(encoding="utf-8")
    assert diagnostic.count("T3MEScalarThresholdPerform[] := Module[") == 2
    assert diagnostic.count("T3MEBuildNativeTopology[] := Module[") == 1
    assert 'matchingMode === "joint",' in diagnostic
    assert 'If[diagnosticMode === "fresh-x",' in diagnostic
    assert 'If[diagnosticMode === "xy",' in diagnostic
    assert 'If[diagnosticMode === "native-cg",' in diagnostic
    assert 'If[MemberQ[{"residual","native-cg","fresh-x"}, diagnosticMode]' in diagnostic
    assert 'DiagnosticModeUnexpectedlyReachedYMatching' in diagnostic
    assert 'physical_sequential_matching_certified"->False' in diagnostic

def test_unified_fresh_child_gate():
    # The old pilot-specific source gate was retired with that study.
    # Keep the generic fresh-kernel transport and contraction checks.
    launcher = matching_source(LAG / "RunMatching.wl")
    assert launcher.count('RunFreshThresholdStage[\n') >= 1
    child = matching_source(LAG / "RunThresholdStage.wl")
    assert child.count('DefineCoupling[T3EFT1W12, Indices -> {Flavor, Flavor}') == 1
    assert 'If[contractedWilsonMode,' in child
    assert 'T3ContractTreeWilson[expr_,extraSpecies_Integer,fail_]' not in launcher
    diag = (ROOT / 'validation/matching/self_bilinear/PartialHardSoftMatching.wl').read_text()
    assert 'T3ContractTreeWilson[expr_,extraSpecies_Integer,fail_]' in diag
    assert '$T3MatchingSourceDirectory' in launcher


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
        proc = subprocess.run(["wolframscript", "-file", str(ROOT / "validation" / "native" / "matchete" / "EvaluateC5.wl"),
                               str(expr), str(inp), str(out)], capture_output=True, text=True,
                              timeout=120, cwd=ROOT)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        result = json.loads(out.read_text())
        assert all(item["ok"] for item in result["results"])
        assert sorted(complex(item["real"], item["imag"]).real for item in result["results"]) == [2.0, 3.0]


@pytest.mark.skipif(shutil.which("wolframscript") is None, reason="Wolfram kernel unavailable")
def test_common_mass_and_wilson_algebra(tmp_path):
    """Use inert native-style heads to test the extracted Wolfram rules."""
    basis = (LAG / "MassBasis.wl").read_text(encoding="utf-8")
    source = (ROOT / "validation/matching/self_bilinear/PartialHardSoftMatching.wl").read_text()
    helper = source.split("(* Common exact tree-level indexed-F flavour contraction.",1)[1].split("(* END_TREE_WILSON_CONTRACTION *)",1)[0]
    helper = "(* Common exact tree-level indexed-F flavour contraction." + helper
    script = tmp_path / "common_algebra.wl"
    script.write_text(basis + "\n" + helper + r'''
r=Index[r0,NFlavor]; p=Index[p0,Flavor]; q=Index[q0,Flavor];
base=3 Coupling[y1,{p,r},0] Coupling[y2,{q,r},0]/Coupling[MF,{r},0];
extra=5 Coupling[y1,{p,r},0] Coupling[y2Conj,{q,r},0]/Coupling[MF,{r},0];
got=T3ContractTreeWilson[base+extra,2,Function[msg,Print[msg];Exit[2]]];
expected=3 Coupling[T3EFT1W12,{p,q},0]+5 Coupling[T3EFT1WExtra,{p,q},0];
If[got["expression"]=!=expected || got["counts"]=!=<|"baseline"->1,"extra"->1|>,Exit[3]];
If[T3ContractTreeWilson[extra,0,Function[msg,Null]]=!= $Failed,Exit[4]];
old=Field[NewScalar2,Scalar,{Index[i,T3BSMd3]},{}];
expectedRotation=(Field[T3Scalar2Minus,Scalar,{Index[i,T3BSMd3]},{}]+
 I Field[T3Scalar2Plus,Scalar,{Index[i,T3BSMd3]},{}])/Sqrt[2];
If[(old /. T3SelfBasisRotationRules[2]) =!= expectedRotation,Exit[5]];
part=T3MESeparateSourceInteractions[2 y1[]+3 y2[]+4 z[],{y1,y2}];
If[part["Selected"]=!=2 y1[]+3 y2[] || part["RemainingInteractions"]=!=4 z[] || part["SourceTermCount"]=!=2,Exit[6]];
If[T3MESeparateSourceInteractions[2 y1[],{y1,y2}]=!=$Failed,Exit[7]];
If[T3MESeparateSourceInteractions[2 y1[],{y1},True]=!=$Failed,Exit[8]];
project=T3MEExactTensorProjection[{{0,2},{-2,0}},{{0,1},{-1,0}}];
If[project["Factor"]=!=2 || !TrueQ[project["Exact"]],Exit[9]];
If[T3MEExactTensorProjection[{{1,0},{0,1}},{{0,0},{0,0}}]=!=$Failed,Exit[10]];
If[TrueQ[T3MEExactTensorProjection[{{1,0},{0,1}},{{0,1},{-1,0}}]["Exact"]],Exit[11]];
Print["Common native-style inert algebra passed"];Exit[0];
''', encoding="utf-8")
    proc = subprocess.run(["wolframscript", "-file", str(script)],
                          cwd=ROOT, capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stdout + proc.stderr


def test_common_scalar_threshold_reconstruction_contracts():
    helper = (LAG / "MassBasis.wl").read_text(encoding="utf-8")
    threshold = matching_source(LAG / "Thresholds.wl")
    full = threshold.split("(* BEGIN_NATIVE_SOFT_DRIVER *)",1)[1].split("(* END_NATIVE_SOFT_DRIVER *)",1)[0]
    threshold = threshold.replace(full,"")
    assert helper.count("T3RestoreScalarThresholdRegistry[mdl_Association") == 1
    assert helper.count("T3ScalarMassOrder[expr_,masses_List") == 1
    assert 'T3RestoreRealSingletRegistry[' not in threshold
    assert threshold.count('T3RestoreScalarThresholdRegistry[model,"phase-resolved-singlet"') == 2
    assert threshold.count('T3RestoreScalarThresholdRegistry[model,basisKind') == 1
    assert full.count('T3RestoreScalarThresholdRegistry[') == 2
    assert full.count('T3RestoreSeedCGs[') == 1
    assert threshold.count('T3RestoreSeedCGs[') == 3
    assert 'T3MissingCGNames[{tree,transitionTree}]' in threshold
    assert 'T3MissingCGNames[{transitionTree,transitionFull}]' in threshold
    assert 'T3MissingCGNames[{tree}]' in threshold
    assert 'T3MissingCGNames[{t3DTree}]' in full
    assert 'T3MissingCGNames[{t3ATree}]' in full
    assert 'MassBasis.wl' in full
    # Mixed-complex eigen-doublet code and unsupported generic split-real
    # boundary routing stay independent.
    assert 'T3ScalarBasisKind[mdl_Association]' in helper
    assert '"phase-resolved-singlet"' in helper and '"split-real"' in helper


@pytest.mark.skipif(shutil.which("wolframscript") is None, reason="Wolfram kernel unavailable")
def test_scalar_threshold_shared_algebra_and_registry_stub(tmp_path):
    """Executable inert-head checks. Does not require Matchete or certify it."""
    catalog = (ROOT / "Lagrangian/model/T3ModelCatalog.wl").read_text(encoding="utf-8")
    basis = (LAG / "MassBasis.wl").read_text(encoding="utf-8")
    source = tmp_path / "scalar_reconstruction.wl"
    source.write_text(catalog + "\n" + basis + r'''
ordinary={{"A",-4},{"B",-3},{"B",1},{"C",-3},{"C",1},{"D",2},{"E",-4},{"E",2}};
split={{"A",-2},{"A",0},{"D",-2},{"D",0},{"E",-2},{"E",0}};
Do[spec=T3ScalarThresholdSpec[T3ModelFromClass@@point,"ordinary"];
 If[!AssociationQ[spec] || spec["masses"]=!={MS1,MS2},Exit[10]],{point,ordinary}];
Do[m=T3ModelFromClass@@point;spec=T3ScalarThresholdSpec[m,"split-real"];
 If[!AssociationQ[spec] || Length[spec["masses"]]=!=3 ||
  T3ScalarThresholdSpec[m,"ordinary"]=!=$Failed,Exit[11]],{point,split}];
Do[If[T3ScalarThresholdSpec[T3ModelFromClass[family,-1],"ordinary"]=!=$Failed ||
 T3ScalarThresholdSpec[T3ModelFromClass[family,-1],"split-real"]=!=$Failed,Exit[12]],{family,{"B","C"}}];
d=T3ModelFromClass["D",-2];
real=T3ScalarThresholdSpec[d,"phase-resolved-singlet"];
splitD=T3ScalarThresholdSpec[d,"split-real"];
If[real["masses"]=!={MS1,T3S2RMass,T3S2IMass} ||
 splitD["masses"]=!={MS1,T32MinusMass,T32PlusMass},Exit[13]];
If[T3ScalarThresholdSpec[T3ModelFromClass["E",-2],"phase-resolved-singlet"]=!=$Failed,Exit[14]];
(* Stub the registration API: record fields and heavy flag, leave
  existing coupling/CG data untouched. Test both explicit D schemas. *)
SetT3HeavyFields[labels_]:=True;
RemoveField[name_]:=(fieldRegistry=KeyDrop[fieldRegistry,name];Null);
DefineT3FieldObjects[mdl_,flavour_,active_]:=(Do[
 With[{f=If[label==="S1",NewScalar1,NewScalar2]},
  AssociateTo[fieldRegistry,f-><|Heavy->True|>]],{label,active}];True);
DefineField[field_,type_,opts___Rule]:=(AssociateTo[fieldRegistry,field-><|Heavy->True|>];Null);
GetFields[]:=fieldRegistry;
GetCouplings[]:=couplingRegistry;
DefineCoupling[name_,opts___Rule]:=(AssociateTo[couplingRegistry,name->True];Null);
PreserveIntegratedT3MassCouplings[active_]:=True;
ReclassifyT3Fields[mdl_,heavies_,active_]:=(fieldRegistry=<||>;DefineT3FieldObjects[mdl,False,active]);
BSMIndexType[3]:=TripletIndex;
fail=Function[{},Exit[19]];
Do[
 fieldRegistry=<|NewFermion-><|Heavy->True|>,NewScalar1-><|Heavy->False|>,NewScalar2-><|Heavy->False|>|>;
 couplingRegistry=<||>;
 spec=T3RestoreScalarThresholdRegistry[T3ModelFromClass@@point,"ordinary",fail,fail];
 If[Sort[Keys[fieldRegistry]]=!=Sort[spec["fields"]],Exit[20]],{point,ordinary}];
Do[
 fieldRegistry=<|NewFermion-><|Heavy->True|>,NewScalar1-><|Heavy->False|>,NewScalar2-><|Heavy->False|>|>;
 couplingRegistry=<||>;
 spec=T3RestoreScalarThresholdRegistry[T3ModelFromClass@@point,"split-real",fail,fail];
 If[Sort[Keys[fieldRegistry]]=!=Sort[spec["fields"]] || KeyExistsQ[couplingRegistry,T3S2Phase],Exit[21]],{point,split}];
fieldRegistry=<|NewFermion-><||>,NewScalar1-><||>,NewScalar2-><||>|>;couplingRegistry=<||>;
spec=T3RestoreScalarThresholdRegistry[d,"phase-resolved-singlet",fail,fail];
If[Sort[Keys[fieldRegistry]]=!=Sort[real["fields"]] || !KeyExistsQ[couplingRegistry,T3S2Phase],Exit[22]];
src=Matchete`Coupling[MS1,{},1]^2+Matchete`Coupling[T32PlusMass,{},1]+
 Matchete`Coupling[T32MinusMass,{},1]+Matchete`Coupling[MF,{},1]+
 Matchete`Coupling[MS1,{p},1]+Matchete`Coupling[T3S2IMass,{},1];
got=T3ScalarMassOrder[src,splitD["masses"],1,0];
expected=Matchete`Coupling[MS1,{},0]^2+Matchete`Coupling[T32PlusMass,{},0]+
 Matchete`Coupling[T32MinusMass,{},0]+Matchete`Coupling[MF,{},1]+
 Matchete`Coupling[MS1,{p},1]+Matchete`Coupling[T3S2IMass,{},1];
If[got=!=expected || T3ScalarMassOrder[got,splitD["masses"],0,1]=!=src,Exit[15]];
Matchete`PackageScope`$CGproperties[known,Indices]={dummy};
Matchete`PackageScope`$CGproperties[unknown,Indices]=Missing["Unknown"];
Matchete`PackageScope`$CGproperties[restored,Indices]=Missing["Unknown"];
DefineCG[name_,reps_,tensor_]:=(Matchete`PackageScope`$CGproperties[name,Indices]=reps);
tree=CG[known,p]+CG[Bar[unknown],q]+CG[restored,r];
If[Sort[T3MissingCGNames[{tree}]]=!=Sort[{unknown,restored}],Exit[16]];
seed=<|"CGRegistry"->{<|"Name"->"restored","RepsInputForm"->"{dummy}","TensorInputForm"->"{1}"|>}|>;
If[T3RestoreSeedCGs[{seed,seed},Function[item,Exit[17]]]=!=1 ||
  T3MissingCGNames[{tree}]=!={unknown},Exit[18]];
Print["Scalar threshold basis and mass promotion checks passed"];Exit[0];
''', encoding="utf-8")
    proc = subprocess.run(["wolframscript", "-file", str(source)],
                          cwd=ROOT, capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stdout + proc.stderr


def test_scalar_multiplicity_shifted_polynomial_all16():
    from collections import Counter
    from itertools import combinations_with_replacement, product
    from validation.lagrangian import UVScalarValidation as reference

    catalog = reference.parse_wolfram_manifest(reference.CLOSURE_CATALOG)
    models = [(family, alpha) for family, alphas in
              {"A":(-4,-2,0), "B":(-3,-1,1), "C":(-3,-1,1),
               "D":(-2,0,2), "E":(-4,-2,0,2)}.items() for alpha in alphas]
    total = 0
    for family, alpha in models:
        d1,d2,_ = reference.DIMS[family]
        dims = (2,2,d1,d1,d2,d2)
        hyper = (1,-1,alpha,-alpha,alpha+2,-alpha-2)
        extra = {}
        for counts in product(range(5),repeat=6):
            if (sum(counts)!=4 or not sum(counts[2:]) or sum(counts[2:])%2
                    or sum(n*y for n,y in zip(counts,hyper))
                    or counts!=reference.canonical(counts) or counts in reference.BASELINE_KEYS):
                continue
            poly = Counter({0:1})
            shift = sum(n*(d-1) for d,n in zip(dims,counts))
            for d,n in zip(dims,counts):
                powers = Counter(sum(p) for p in combinations_with_replacement(range(0,2*d,2),n))
                new = Counter()
                for p,a in poly.items():
                    for q,b in powers.items():
                        new[p+q] += a*b
                poly = new
            multiplicity = poly[shift]-poly[shift+2]
            assert multiplicity >= 0
            if multiplicity:
                extra[counts] = multiplicity
        assert extra == catalog[f"{d1}_{d2}_{alpha}"]
        total += sum(extra.values())
    assert total == 50
    potential = (ROOT / "Lagrangian/interactions/ScalarPotential.wl").read_text()
    assert 'Coefficient[poly,z,shift]-Coefficient[poly,z,shift+2]' in potential
    assert 'GeneralScalarVerifiedQuartics.wl' not in potential
    assert not any((ROOT/"Lagrangian").rglob("GeneralScalarVerifiedQuartics.wl"))
    assert not any((ROOT/"Lagrangian").rglob("GeneralScalarOperators.wl"))


@pytest.mark.skipif(shutil.which("wolframscript") is None, reason="Wolfram kernel unavailable")
def test_live_scalar_multiplicities_against_fixture():
    proc = subprocess.run(["wolframscript", "-file",
                           str(ROOT/"tests/wolfram/CheckScalarOperatorEnumeration.wl")],
                          cwd=ROOT, capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stdout + proc.stderr
