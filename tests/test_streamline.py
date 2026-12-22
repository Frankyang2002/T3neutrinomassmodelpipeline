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

    def test_refit_presets_and_strategy(self):
        from research.orchestration import LambdaRefit as refit
        self.addCleanup(refit.configure, '5e-9')
        self.assertEqual(refit.ACTIVE, refit.PRESETS['5e-9'])
        for key, normal, bound, strategy in [('1e-9',1e-9,2.,'adaptive'),('5e-9',5e-9,4.,'original'),('5e-10',5e-10,4.,'original')]:
            spec = refit.configure(key)
            self.assertEqual(spec.strategy, strategy)
            self.assertEqual(spec.bound, bound)
            self.assertEqual(refit.LAMBDA, {'normal':normal,'E':normal/2})
            with patch.object(refit,'fit_original',return_value='original'), patch.object(refit,'fit_adaptive',return_value='adaptive'):
                self.assertEqual(refit.fit(None),strategy)
        self.assertEqual(refit.OLD, refit.PRESETS['5e-9'].output)
        self.assertEqual(refit.STUDY_KEY,'lambda_5e9_study')

    def test_refit_preparation_keeps_coupling_times_yukawa_product(self):
        from research.orchestration import LambdaRefit as refit
        self.addCleanup(refit.configure,'5e-9')
        original_refit = refit.base
        # This preparation test exercises the original seed rescaling, not a
        # claim of fitted physical equivalence.
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            prior = root/'prior'; dest = root/'next'
            (prior/'fitted').mkdir(parents=True)
            rep = {'d_s1':1,'d_s2':3,'d_f':2,'alpha':-4}
            y = np.arange(1,10,dtype=float).reshape(3,3)*.01
            encoded = {'real':y.tolist(),'imag':np.zeros((3,3)).tolist()}
            cfg = {'representation':rep,'base_state':{'ordinary':{'y1':encoded,'y2':encoded,'lambdaT3':{'real':1e-7,'imag':0.}}}}
            original_refit.save(prior/'fitted'/'A_-4.json', cfg)
            for preset in refit.PRESETS:
                refit.configure(preset)
                with patch.object(refit,'OUT',dest/preset),patch.object(refit,'OLD',prior),patch.object(original_refit,'ROOT',root),patch.object(original_refit,'original_rows',return_value=[{'model':'A_-4','representation':rep}]):
                    refit.prepare()
                new_cfg=original_refit.load(dest/preset/'prepared'/'A_-4.json')
                ordinary=new_cfg['base_state']['ordinary']
                val=ordinary['lambdaT3']['real']
                np.testing.assert_allclose(val*original_refit.matr(ordinary['y1'])*original_refit.matr(ordinary['y2']),1e-7*y*y)
                self.assertIn(refit.STUDY_KEY,new_cfg)
                self.assertFalse(new_cfg['benchmark_search']['enabled'])

    def test_canonical_workflow_entrypoints(self):
        from model import SymbolicStudy, ScalarInventory, FullStudy
        self.assertEqual(SymbolicStudy.ROOT, ROOT)
        self.assertTrue(ScalarInventory.REGISTRY.is_file())
        self.assertTrue(FullStudy.PIPELINE_SCRIPT.is_file())
        self.assertFalse((ROOT/'studies/RunT3GeneralSymbolicStudy.py').exists())
