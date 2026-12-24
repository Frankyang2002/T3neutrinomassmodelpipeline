"""Regression for the source-consolidation boundaries; no native backend required."""
import ast
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


class StreamlineTests(unittest.TestCase):
    def test_report_functions_preserved(self):
        parity = json.loads((ROOT/'docs/REPORT_FUNCTION_PARITY.json').read_text())
        self.assertEqual(sum(map(len, parity.values())), 90)
        for file, entries in parity.items():
            tree = ast.parse((ROOT/file).read_text())
            actual = {}
            for node in tree.body:
                if isinstance(node, ast.FunctionDef):
                    name = node.name
                elif isinstance(node, ast.AnnAssign):
                    name = node.target.id
                elif isinstance(node, ast.Assign):
                    name = node.targets[0].id
                else:
                    continue
                actual[name] = hashlib.sha256(ast.dump(node, include_attributes=False).encode()).hexdigest()
            for name, digest in entries.items():
                self.assertEqual(actual[name], digest, (file,name))
        from Reports import ReportGeneration as report
        from Reports.latex import Formatting
        self.assertIs(report.normalise_physics_latex, Formatting.normalise_physics_latex)
        self.assertEqual(report.paper_symbol_latex('lambdaT3'), r'\lambda_5')

    def test_canonical_workflow_entrypoints(self):
        from Lagrangian.model import SymbolicStudy, ScalarInventory
        from Numerical.optimisation import FullStudy
        self.assertEqual(SymbolicStudy.ROOT, ROOT)
        self.assertTrue(ScalarInventory.REGISTRY.is_file())
        self.assertTrue(FullStudy.PIPELINE_SCRIPT.is_file())
        self.assertFalse((ROOT/'studies/RunT3GeneralSymbolicStudy.py').exists())
