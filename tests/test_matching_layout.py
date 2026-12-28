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
from validation.matching.joint_scalar.core import b0bar as reference_b0bar, weinberg_tensor

ROOT = Path(__file__).resolve().parents[1]
LEDGER = json.loads((ROOT / "docs/MATCHING_SOURCE_PARITY.json").read_text())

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
    def test_native_source_reconstruction_and_lexical_fragments(self):
        for rel, row in LEDGER["wolfram"].items():
            path = ROOT / rel
            expanded = matching_source(path)
            self.assertEqual(sha256(expanded.encode()).hexdigest(), row["expanded_sha256"], rel)
            self.assertEqual([p.relative_to(ROOT).as_posix() for p in matching_source_files(path)[1:]], row["includes"])
            for file in matching_source_files(path):
                self.assertTrue(balanced_wolfram(file.read_text()), file)

    def test_native_mode_bodies_preserved(self):
        for begin, row in LEDGER["native_mode_body_sha256"].items():
            source = (ROOT / row["file"]).read_text()
            end = begin.replace("BEGIN_", "END_", 1)
            body = source.split("(* " + begin + " *)", 1)[1].split("(* " + end + " *)", 1)[0]
            self.assertEqual(sha256(body.encode()).hexdigest(), row["sha256"], begin)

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

    def test_moved_python_functions_identical(self):
        for path, entries in LEDGER["python_function_ast_sha256"].items():
            tree = ast.parse((ROOT/path).read_text())
            actual = {n.name:sha256(ast.dump(n, include_attributes=False).encode()).hexdigest()
                      for n in tree.body if isinstance(n,(ast.FunctionDef,ast.ClassDef))}
            for name, digest in entries.items():
                self.assertEqual(actual[name], digest, (path,name))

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
        from tests.test_workflow_layout import NATIVE_MATCHING, current_destination
        for old,row in NATIVE_MATCHING.items():
            self.assertFalse((ROOT/old).exists(),old)
            target=current_destination(old)
            if target is not None and target.endswith(".wl"):
                self.assertTrue(balanced_wolfram((ROOT/target).read_text()),target)
        r=ROOT/"validation/rge/native_reference"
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
        witness=(ROOT/"validation/lagrangian/native/RunMixedMajoranaScalarQuadratic.wl").read_text()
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
        exporter = ROOT/"validation/conventions/group_factors/ExportUVCGRegistry.wl"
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

    def test_matching_commands_only(self):
        expected = {"AdaptCertifiedEFT1Boundary.py","BridgeT3JointScalarEFT1.py",
                    "RunIntegratedEFT1JointScalarBridge.py","RunT3GeneralScalarThreshold.py"}
        self.assertFalse((ROOT/"scripts").exists())
        moves = json.loads((ROOT/"docs/WORKFLOW_MOVES.json").read_text())["moves"]
        from tests.test_workflow_layout import current_destination
        for name in expected:
            destination = current_destination(moves["scripts/matching/"+name])
            self.assertIsNotNone(destination, name)
            self.assertTrue((ROOT/destination).is_file(), name)

if __name__ == "__main__":
    unittest.main()
