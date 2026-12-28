"""Regression tests for the organised numerical package and relocated data."""
import ast
import hashlib
import json
from pathlib import Path
import unittest

from common.T3Model import ALL_MODELS, identify_t3_class
from Numerical import Pipeline, running as Running, Config
from Numerical.optimisation import BenchmarkSearch
from Numerical.matching import FermionMatching
from Numerical.running import Wilson
from Numerical.optimisation.FullStudy import _load_models
from examples.NumericalDemo import example

ROOT = Path(__file__).resolve().parents[1]


class FinalNumericalLayoutTests(unittest.TestCase):
    def test_organised_layout_and_retirements(self):
        expected = {'__init__.py', 'Config.py', 'sources/EvaluateC5.wl', 'sources/EvaluateNativeC5.wl',
                    'matching/FermionMatching.py', 'optimisation/Fit.py', 'matching/mass_basis/__init__.py', 'matching/mass_basis/ScalarMassBasis.py', 'matching/mass_basis/FermionMassBasis.py', 'observables/Neutrinos.py',
                    'Pipeline.py', 'matching/ScalarMatching.py', 'matching/__init__.py', 'observables/__init__.py',
                    'sources/__init__.py', 'sources/OperatorBasis.py', 'sources/CouplingMap.py',
                    'sources/CoefficientEvaluation.py', 'sources/NativeCoefficients.py',
                    'sources/Endpoint.py', 'sources/WilsonContracts.py', 'sources/MasterBoundary.py', 'sources/CartesianInputs.py', 'sources/RGBetaInputs.py', 'running/__init__.py',
                    'running/IVP.py', 'running/BetaFunctions.py', 'running/Renormalisable.py',
                    'running/Cartesian.py', 'running/WilsonBeta.py', 'running/SMEFT.py',
                    'optimisation/Scan.py', 'State.py', 'running/Wilson.py',
                    'optimisation/__init__.py', 'optimisation/ScanConfig.py',
                    'optimisation/BenchmarkParameters.py', 'optimisation/BenchmarkSearch.py',
                    'observables/OscillationLikelihood.py', 'observables/NeutrinoMass.py',
                    'observables/LowEnergyNeutrino.py', 'optimisation/FullStudy.py',
                    'optimisation/BenchmarkSensitivity.py', 'optimisation/YukawaGrouping.py'}
        actual = {p.relative_to(ROOT/'Numerical').as_posix() for p in (ROOT/'Numerical').rglob('*')
                  if p.is_file() and '__pycache__' not in p.parts}
        from tests.test_workflow_layout import VALIDATION_FINAL, current_destination
        migrated = {dest.removeprefix('Numerical/')
                    for row in VALIDATION_FINAL.values() if row['replacement']
                    for dest in [current_destination(row['replacement'])]
                    if dest and dest.startswith('Numerical/')}
        self.assertEqual(actual, expected | migrated)
        # No default core entry point may import the opt-in experimental numerical routes.
        for rel in expected:
            if not rel.endswith('.py'):
                continue
            tree = ast.parse((ROOT/'Numerical'/rel).read_text(encoding='utf-8-sig'))
            for n in ast.walk(tree):
                if isinstance(n, ast.ImportFrom) and n.module:
                    self.assertFalse(n.module.startswith('Numerical.') and '.conditional' in n.module, rel)
        ledger = json.loads((ROOT/'docs/NUMERICAL_FINAL_MOVES.json').read_text())
        for old, rec in ledger.items():
            self.assertFalse((ROOT/old).exists(), old)
            if rec['replacement']:
                from tests.test_workflow_layout import assert_current_destination
                assert_current_destination(rec['replacement'])

    def test_single_ivp_backend_and_workflow_ownership(self):
        # Only IVP imports the SciPy IVP backend. Other modules call it.
        for p in (ROOT/'Numerical').rglob('*.py'):
            imports = [n for n in ast.walk(ast.parse(p.read_text())) if isinstance(n, ast.ImportFrom)
                       and n.module == 'scipy.integrate' and any(a.name == 'solve_ivp' for a in n.names)]
            self.assertEqual(len(imports), int(p.name == 'IVP.py'), str(p))
        self.assertIs(Wilson.solve_ivp, Running.integrate_log_ivp)
        self.assertEqual(Pipeline.prepare.__module__, 'Numerical.sources.CartesianInputs')
        self.assertEqual(example.__module__, 'examples.NumericalDemo')
        self.assertEqual(FermionMatching.assemble_fermion_boundary.__module__, 'Numerical.matching.FermionMatching')

    def test_preserved_frozen_inputs_and_project_paths(self):
        manifest = json.loads((ROOT/'configs/benchmarks/benchmark_manifest.json').read_text())
        rows = _load_models()
        self.assertEqual({f"{identify_t3_class(*dims[:3])}_{dims[3]:+d}" for _, dims, _ in rows}, set(ALL_MODELS))
        for row in manifest['models']:
            p = ROOT/row['config_path']
            self.assertEqual(hashlib.sha256(p.read_bytes()).hexdigest(), row['sha256'])
        self.assertEqual(Config.GENERATED_NUMERICAL_CONFIG_DIR, ROOT/'output/configs/numerical_generated')
        self.assertEqual(BenchmarkSearch._resolve_target_path({}), ROOT/'configs/targets/nufit_6_1_ic24_no.json')


if __name__ == '__main__':
    unittest.main()
