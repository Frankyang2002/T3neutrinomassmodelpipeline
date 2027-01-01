"""Wilson contracts regression checks."""
from __future__ import annotations

# Organised rge

"""Source ownership and all three conditional Wilson modes after RGE cleanup."""
from pathlib import Path
import ast
import hashlib
import json
import unittest

import numpy as np

from Numerical.running import Wilson, WilsonBeta
from Numerical.running.IVP import integrate_log_ivp
from validation.rge.wilson import WilsonContracts
from Lagrangian.matching.coefficients import WeinbergCoefficient as WeinbergFlavor, MatchingAssembly as FinalWeinbergCoefficient
from Lagrangian.matching import ScalarThresholdMatching
from RGE.running.intermediate.tensors import SMTensorBasis as WeinbergTensorAdapter
from RGE.running import IntermediateEFTRunning as ScalarOnlyAfterFermion
from RGE.running.intermediate import WilsonRGEConstruction, WilsonFlavorBoundary
from RGE.running.rgbeta import RGBetaT3Running
from tests.rge.test_wilson_seven_term import synthetic

ROOT = Path(__file__).resolve().parents[2]




class OrganisedRGETests(unittest.TestCase):

    def test_symbolic_production_stage_uses_owning_functions(self):
        self.assertIs(ScalarOnlyAfterFermion.run_rgbeta_t3_scalar_only, RGBetaT3Running.run_rgbeta_t3_scalar_only)
        self.assertIs(ScalarOnlyAfterFermion.run_scalar_only_wilson_rge, WilsonRGEConstruction.run_scalar_only_wilson_rge)
        self.assertIs(ScalarOnlyAfterFermion.export_full_flavor_wilson_boundary, WilsonFlavorBoundary.export_full_flavor_wilson_boundary)
        self.assertIs(ScalarOnlyAfterFermion.resume_scalar_threshold_with_running,
                      ScalarThresholdMatching.resume_scalar_threshold_with_running)
        self.assertIs(ScalarOnlyAfterFermion.build_final_weinberg_coefficient,
                      FinalWeinbergCoefficient.build_final_weinberg_coefficient)
        self.assertEqual(WeinbergFlavor.load_hierarchical_majorana_c5.__module__, 'Lagrangian.matching.coefficients.WeinbergCoefficient')
        self.assertEqual(WeinbergTensorAdapter.build_weinberg_wilson_tensor.__module__, 'RGE.running.intermediate.tensors.SMTensorBasis')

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


    def test_intermediate_source_ownership_and_general_reference(self):
        from validation.rge.wilson import Aminus4EFT1Couplings as a4
        from validation.rge.wilson import basis
        from validation.rge import Interval as diagnostics
        from Reports.plotting import LLSSWilsonRunningReport as report
        self.assertTrue(ScalarOnlyAfterFermion.RUN_THRESHOLD_STAGE_SCRIPT.is_file())
        self.assertEqual(ScalarOnlyAfterFermion.RUN_THRESHOLD_STAGE_SCRIPT,
                         ROOT/'Lagrangian/matching/RunThresholdStage.wl')
        self.assertIs(report.run_component_wilson_transport,
                      diagnostics.run_component_wilson_transport)
        self.assertFalse(hasattr(WilsonFlavorBoundary, 'run_component_wilson_transport'))
        self.assertEqual(len(basis.ALL_MODELS), 16)
        universal = basis.fermion_gauge_generators()
        rng = np.random.default_rng(42)
        y = [rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)) for _ in range(3)]
        point = {name: 0. for name in a4.BETA_NAMES}
        point.update(zip(('yu','yd','ye'), y))
        expected = a4.yukawa_tensor(point)
        for model in basis.ALL_MODELS:
            m = basis.build_basis(model)
            for group, pairs in m.generators().items():
                for (f, sc), ref in zip(pairs, universal[group]):
                    np.testing.assert_array_equal(f, ref)
                    self.assertEqual(sc.shape, (m.ns,m.ns))
            yy = basis.sm_yukawa_tensor(*y, nscalar=m.ns)
            np.testing.assert_array_equal(yy[:,:,:4], expected[:,:,:4])
            np.testing.assert_array_equal(yy[:,:,4:], 0)

    def test_shared_cg_parser_and_tensor_boundaries(self):
        import sympy as sp
        import tempfile
        from RGE.running.intermediate.tensors import QuarticTensorAdapter as q, WilsonTensorAdapter as w
        from validation.rge.Interval import run_component_wilson_transport
        cg = {'Name':'testCG','RepsInputForm':'{SU2L[fund],SU2L[fund]}',
              'TensorInputForm':'SparseArray[Automatic, {2, 2}, 0, {1, {{0, 1, 2}, {{2}, {1}}}, {I, -I}}]'}
        self.assertIs(q._find_cg_calls, w._find_wilson_cg_calls)
        self.assertIs(q._cg_value, w._wilson_cg_value)
        self.assertIs(q.load_cg_registry, w.load_wilson_cg_registry)
        registry = w.load_wilson_cg_registry({'CGRegistry':[cg]})
        self.assertIs(registry['testCG'].matrix, registry['testCG'].tensor)
        s1 = 'Field[NewScalar1, Scalar, {}, {}]'
        s2 = 'Field[NewScalar2, Scalar, {}, {}]'
        quad = '-Coupling[lam, {}, 0]*'+s1+'*Bar['+s1+']*'+s2+'*Bar['+s2+']'
        qseed = {'CGRegistry':[cg],'ScalarQuarticTerms':[{'TermInputForm':quad}]}
        lam = sp.Symbol('lam')
        self.assertEqual(q.build_eft1_quartic_tensor(qseed,d_s1=1,d_s2=1).entries,
                         {(5,5,7,7):lam,(5,5,8,8):lam,(6,6,7,7):lam,(6,6,8,8):lam})
        self.assertEqual(q.build_eft1_quartic_tensor(qseed,d_s1=1,d_s2=1,shared_scalar=True).entries,
                         {(5,5,5,5):6*lam,(5,5,6,6):2*lam,(6,6,6,6):6*lam})
        y1 = 'Bar[Coupling[y1, {Index[p, Flavor], Index[r, NFlavor]}, 0]]'
        y2 = 'Bar[Coupling[y2, {Index[q, Flavor], Index[r, NFlavor]}, 0]]'
        l1 = 'Field[l, Fermion, {Index[i, SU2L[fund]]}, {}]'
        l2 = 'Field[l, Fermion, {Index[j, SU2L[fund]]}, {}]'
        term = '*'.join([y1,y2,s1,s2,l1,l2,'CG[Bar[testCG], {Index[i, SU2L[fund]], Index[j, SU2L[fund]]}]'])+'/Coupling[MF, {}, 0]'
        wseed = {'CGRegistry':[cg],'TreeWilsonTerms':[{'Index':1,'Chirality':'PL','TermInputForm':term,'CGNames':['testCG']}]}
        t = w.build_eft1_wilson_tensor(wseed,d_s1=1,d_s2=1)
        expected = -sp.I*sp.conjugate(sp.Symbol('y1'))*sp.conjugate(sp.Symbol('y2'))/(2*sp.Symbol('MF',nonzero=True))
        self.assertEqual(len(t.entries),8)
        self.assertEqual(t[1,2,5,7],expected)
        self.assertEqual(t[2,1,5,7],-expected)
        with tempfile.TemporaryDirectory() as folder:
            paths = [Path(folder)/f'{name}.json' for name in ('seed','rge','rgbeta')]
            for path,payload in zip(paths,[wseed,{'status':'Success','betas':{'1,2,5,7':{'total':'2'}}},{'metadata':{'dS1':1,'dS2':1}}]):
                path.write_text(json.dumps(payload))
            flavor = WilsonFlavorBoundary.export_full_flavor_wilson_boundary(paths[0])
            self.assertEqual(flavor['status'],'Success')
            self.assertEqual(flavor['terms'][0]['flavor_label'],'C12')
            result = run_component_wilson_transport(*paths,'MF','MS')
            self.assertEqual(result['status'],'Success')
            self.assertEqual(result['running_correction_component_count'],1)
            self.assertTrue(result['equal_scale_running_vanishes'])
