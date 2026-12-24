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

    def test_independent_bubble_reference_and_normalisation(self):
        for a,b,mu in [(1.,1.,2.), (1.,1.0000001,1.), (1.,3.,0.6), (1e6,1e8,250.)]:
            np.testing.assert_allclose(b0bar(a,b,mu),reference_b0bar(a,b,mu),rtol=2e-13,atol=2e-13)
        np.testing.assert_allclose(master_weinberg_template()*2, weinberg_tensor(),rtol=0,atol=1e-16)

    def test_matching_commands_only(self):
        expected = {"AdaptCertifiedEFT1Boundary.py","BridgeT3JointScalarEFT1.py",
                    "RunIntegratedEFT1JointScalarBridge.py","RunT3All16UVToSMEFT.py","RunT3GeneralScalarThreshold.py"}
        self.assertFalse((ROOT/"scripts").exists())
        moves = json.loads((ROOT/"docs/WORKFLOW_MOVES.json").read_text())["moves"]
        from tests.test_workflow_layout import current_destination
        for name in expected:
            destination = current_destination(moves["scripts/matching/"+name])
            self.assertIsNotNone(destination, name)
            self.assertTrue((ROOT/destination).is_file(), name)

if __name__ == "__main__":
    unittest.main()
