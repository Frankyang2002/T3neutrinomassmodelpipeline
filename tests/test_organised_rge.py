"""Source ownership and all three conditional Wilson modes after RGE cleanup."""
from pathlib import Path
import ast
import hashlib
import json
import unittest

import numpy as np

from Numerical.running import Wilson, WilsonBeta
from Numerical.running.IVP import integrate_log_ivp
from Numerical.sources import WilsonContracts
from Lagrangian.matching.coefficients import WeinbergCoefficient as WeinbergFlavor, MatchingAssembly as FinalWeinbergCoefficient
from Lagrangian.matching import ScalarThresholdMatching
from RGE.general import WeinbergTensorAdapter
from RGE.running import IntermediateEFTRunning as ScalarOnlyAfterFermion
from RGE.running.intermediate import ScalarOnlyWilsonTensorRGE, ScalarOnlyWilsonFlow
from RGE.running.rgbeta import RGBetaT3Running
from tests.test_general_eft1_seven_term_flow import synthetic
from tests import test_intermediate_running_interfaces, test_low_energy_neutrino_architecture

ROOT = Path(__file__).resolve().parents[1]

from tests.test_workflow_layout import assert_current_destination



class OrganisedRGETests(unittest.TestCase):
    def test_no_obsolete_core_paths_or_second_ivp(self):
        ledger = json.loads((ROOT/'docs/RGE_PHASE_1_3_MOVES.json').read_text())
        for old, rec in ledger.items():
            self.assertFalse((ROOT/old).exists(), old)
            if rec['replacement']:
                destination = json.loads((ROOT/'docs/MATCHING_MOVES.json').read_text()).get(rec['replacement'], rec['replacement'])
                for path in ([destination] if isinstance(destination, str) else destination):
                    assert_current_destination(path)
        self.assertFalse((ROOT/'RGE/matching').exists())
        for p in (ROOT/'RGE').rglob('*.py'):
            for node in ast.walk(ast.parse(p.read_text(encoding='utf-8-sig'))):
                self.assertFalse(isinstance(node, ast.ImportFrom) and node.module == 'scipy.integrate'
                                 and any(a.name == 'solve_ivp' for a in node.names), str(p))
        self.assertIs(Wilson.solve_ivp, integrate_log_ivp)
        self.assertIs(WilsonContracts.evolve, Wilson.evolve)
        self.assertIs(Wilson.master_beta, WilsonBeta.master_beta)

    def test_symbolic_production_stage_uses_owning_functions(self):
        self.assertIs(ScalarOnlyAfterFermion.run_rgbeta_t3_scalar_only, RGBetaT3Running.run_rgbeta_t3_scalar_only)
        self.assertIs(ScalarOnlyAfterFermion.run_scalar_only_wilson_rge, ScalarOnlyWilsonTensorRGE.run_scalar_only_wilson_rge)
        self.assertIs(ScalarOnlyAfterFermion.export_full_flavor_wilson_boundary, ScalarOnlyWilsonFlow.export_full_flavor_wilson_boundary)
        self.assertIs(ScalarOnlyAfterFermion.resume_scalar_threshold_with_running,
                      ScalarThresholdMatching.resume_scalar_threshold_with_running)
        self.assertIs(ScalarOnlyAfterFermion.build_final_weinberg_coefficient,
                      FinalWeinbergCoefficient.build_final_weinberg_coefficient)
        self.assertEqual(WeinbergFlavor.load_hierarchical_majorana_c5.__module__, 'Lagrangian.matching.coefficients.WeinbergCoefficient')
        self.assertEqual(WeinbergTensorAdapter.build_weinberg_wilson_tensor.__module__, 'RGE.general.WeinbergTensorAdapter')

    def test_all_three_modes_preserve_synthetic_baseline_and_status(self):
        basis, c, scales, samples = synthetic()
        # Endpoint norms captured from original GeneralEFT1SevenTermFlow.py
        # before consolidation. Synthetic inputs only; these are not physical C5.
        expected = {
            'source_v1_unstarred': 5.166454770372417e-11,
            'ward_covariant_candidate': 5.166032312979067e-11,
            'fonseca_eq22_six_term': 5.1674275341427386e-11,
        }
        for mode, norm in expected.items():
            with self.subTest(mode=mode):
                result = Wilson.evolve(basis, c, 1e5, 2e3, scales, samples, points=5, beta_mode=mode)
                self.assertFalse(result['beta_physics_certified'])
                self.assertEqual(result['beta_mode'], mode)
                self.assertEqual(result['anti_linear_term_names'],
                                 ['crossed_yukawa','conjugate_coefficient_yukawa']
                                 if mode == 'ward_covariant_candidate'
                                 else ['conjugate_coefficient_yukawa'])
                np.testing.assert_allclose(np.linalg.norm(result['final']), norm, rtol=1e-8, atol=1e-23)
                if mode == 'fonseca_eq22_six_term':
                    np.testing.assert_array_equal(result['beta_final']['crossed_yukawa'], 0)
        with self.assertRaisesRegex(ValueError, 'Unknown beta_mode'):
            Wilson.evolve(basis, c, 1e5, 2e3, scales, samples, beta_mode='unverified_new_mode')

    def test_moved_matching_sources_preserve_implementations(self):
        ledger = json.loads((ROOT/'docs/RGE_PHASE_1_3_MOVES.json').read_text())
        old = ledger['RGE/matching/FinalWeinbergCoefficient.py']
        target = ROOT/'Lagrangian/matching/coefficients/MatchingAssembly.py'
        self.assertEqual(len(old['sha256']), 64)  # historical original provenance
        self.assertTrue(target.is_file())
        # Parser merged into WeinbergCoefficient, resume launcher now shares
        # Runner's process primitive; exact unchanged function ASTs are pinned.
        parity = json.loads((ROOT/'docs/MATCHING_SOURCE_PARITY.json').read_text())['python_function_ast_sha256']
        for rel in ('Lagrangian/matching/coefficients/MatchingAssembly.py',
                    'Lagrangian/matching/coefficients/WeinbergCoefficient.py',
                    'Lagrangian/matching/ScalarThresholdMatching.py'):
            actual = {n.name: hashlib.sha256(ast.dump(n, include_attributes=False).encode()).hexdigest()
                      for n in ast.parse((ROOT/rel).read_text()).body
                      if isinstance(n, (ast.FunctionDef, ast.ClassDef))}
            for name, expected in parity[rel].items():
                self.assertEqual(actual[name], expected, name)

    def test_existing_symbolic_architecture_contracts(self):
        # The original standalone tests require no pytest fixtures.
        for module in (test_intermediate_running_interfaces, test_low_energy_neutrino_architecture):
            for name in sorted(dir(module)):
                if name.startswith('test_'):
                    with self.subTest(module=module.__name__, test=name):
                        getattr(module, name)()


if __name__ == '__main__':
    unittest.main()
