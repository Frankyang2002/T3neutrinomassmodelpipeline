"""Optimisation contracts regression checks."""
from __future__ import annotations

# Organised optimisation

"""Verify the common controller and unchanged Gaussian fit results."""
from dataclasses import replace
from types import SimpleNamespace
from pathlib import Path
from unittest.mock import patch
import json
import unittest

import numpy as np

from Numerical import Pipeline
from Numerical.optimisation import Fit, Scan, ScanConfig
from Numerical.observables.OscillationLikelihood import OscillationFitTarget, evaluate_mass_matrix_fit
from Numerical.observables.Neutrinos import neutrino_mass_from_c5, charged_lepton_mass_basis_matrix
from Numerical.optimisation.FullStudy import _load_models
from Numerical.optimisation.SensitivityScan import gamma_grid, leading_prefactor_scale
from tests.lagrangian.test_threshold_physics import make_payload, ROOT
from tests.numerical import test_benchmark_search as sobol


class OrganisedOptimisationTests(unittest.TestCase):
    def test_all16_point_evaluators_match_old_sequence(self):
        target = OscillationFitTarget.from_json(ROOT / 'configs/targets/nufit_6_1_ic24_no.json')
        families = {(1,3,2):'A',(2,2,1):'B',(2,2,3):'C',(3,1,2):'D',(3,3,2):'E'}
        # Synthetic physical-dimension coefficient, not a claim of native matching.
        c5 = 1e-15 * np.array([[1, 0.2j, 0.1], [0.2j, 2, 0.3], [0.1, 0.3, 3]])
        for _, dims, path in _load_models():
            model = f'{families[dims[:3]]}_{dims[3]:+d}'
            with self.subTest(model=model):
                raw = json.loads(path.read_text())
                raw.setdefault('scan', {'bindings': {}})
                state = ScanConfig.build_uv_state_from_config(SimpleNamespace(raw=raw), {}).validated()
                start = state.mu_gev
                mf, ms, low = start/10, start/100, start/200
                eft = Pipeline.build_intermediate_scalar_boundary(replace(state, mu_gev=mf))
                uv_beta = make_payload(state, 'UV', model)
                eft_beta = make_payload(eft, 'EFT1', model)
                calls = []

                def coefficient(params, trajectory):
                    calls.append((params, trajectory.mu_scalar_threshold_gev))
                    return c5

                evaluate = Scan.make_t3_point_evaluator(
                    uv_state_builder=lambda _: state, c5_builder=coefficient,
                    uv_rgbeta_payload=uv_beta, eft1_rgbeta_payload=eft_beta, target=target,
                    mu_fermion_threshold_gev=mf, mu_scalar_threshold_gev=ms, mu_low_gev=low)
                actual = evaluate({'x': 1.0})
                old = Pipeline.run_renormalisable_t3_trajectory(
                    state, uv_beta, eft_beta, mu_fermion_threshold_gev=mf, mu_scalar_threshold_gev=ms)
                full = Pipeline.continue_with_weinberg_running(old, c5, low)
                mass = charged_lepton_mass_basis_matrix(neutrino_mass_from_c5(full.weinberg.K), full.weinberg.ye)
                expected = evaluate_mass_matrix_fit(mass, target)
                self.assertEqual(calls, [({'x': 1.0}, ms)])
                self.assertEqual(actual.chi2, expected.chi2)
                np.testing.assert_array_equal(actual.prediction, expected.prediction)
                np.testing.assert_array_equal(actual.whitened_residual, expected.whitened_residual)

    def test_fit_reuses_configured_scan_factory(self):
        config = SimpleNamespace()
        with patch.object(ScanConfig, 'load_scan_config', return_value=config), \
             patch.object(ScanConfig, 'validate_scan_inputs') as validate, \
             patch.object(Scan, 'build_configured_evaluator') as factory:
            self.assertEqual(Fit._build_project_evaluator(Path('scan.json')), (config, factory.return_value))
            validate.assert_called_once_with(config)
            factory.assert_called_once_with(config)

    def test_sobol_search_and_refinement(self):
        # These existing regression functions do not require pytest fixtures.
        for name in sorted(dir(sobol)):
            if name.startswith('test_'):
                with self.subTest(test=name):
                    getattr(sobol, name)()

    def test_sensitivity_directions(self):
        np.testing.assert_array_equal(gamma_grid(0.5, 2.0, 3), [0.5, 1.0, 2.0])
        for d in ('T1','T2','T3'):
            self.assertAlmostEqual(leading_prefactor_scale(d, 2.3), 1.0)
