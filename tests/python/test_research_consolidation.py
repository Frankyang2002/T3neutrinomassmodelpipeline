"""Regression gates for consolidating conditional research entrypoints.

These checks use mock workflow orchestration and synthetic native tensors, not
fresh native Matchete/RGBeta evidence or claims of full physical matching.
"""
from __future__ import annotations

import contextlib
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from validation.rge.native_reference import RunSourceAuditedBenchmark as batch
from validation.matching import ReviewNativeMajoranaLoop as majorana


def encoded(array):
    value = np.asarray(array, dtype=complex)
    return {'shape': list(value.shape), 'real_flat': value.real.ravel().tolist(),
            'imag_flat': value.imag.ravel().tolist()}


def native_fixture(spec):
    # Exact full-index portal identity with two independent invariants.
    unit = np.einsum('ij,ab->ijab', np.eye(2), np.eye(2))
    p = np.einsum('ib,ja->ijab', np.eye(2), np.eye(2))
    q = (unit - p / 2) / (np.sqrt(3) / 2)
    shape = (2, 3, 2) if spec.d_f == 3 else (2, 2)
    y1, y2 = np.zeros(shape), np.zeros(shape)
    if spec.d_f == 3:
        y1[0, 1, 0] = 3 ** (-.25)
        y2[0, 1, 1] = -3 ** (-.25)
    else:
        y1[0, 0] = y2[0, 1] = 1
    mix = np.zeros((2,)*4)
    mix[1, 1, 0, 1] = -2 / np.sqrt(3)
    tensors = {'T3Y1CG': y1, 'T3Y2CG': y2, 'T3MixCG': mix}
    projections = {'mixing_S1_S2bar': mix[1, 1]}
    for k in ('1', '2'):
        for j, tensor in [('1', p), ('2', q)]:
            tensors['T3HiggsPortal'+k+'CGInv'+j] = tensor
            projections['S'+k+'Inv'+j] = tensor[1, 1]
    return {'format': spec.native_format, 'model': spec.model,
            'status': spec.native_status, 'native_lagrangian_validated': True,
            'physical_source_certified': False,
            'native_checks': {str(i): True for i in range(8)},
            'native_mass_term': {'coefficients': ['-1/2'],
                                 'terms_inputform': ['T3BSMd3']},
            'native_action_terms': {key: {'coefficients': ['1']} for key in
                ('S1Inv1','S1Inv2','S2Inv1','S2Inv2','mixing','mixing_hc','y1','y2','y1_hc','y2_hc')},
            'restricted_environment': {'effective': {key: '0' for key in
                ('T3_EXPERIMENTAL_GENERAL_FERMIONS','T3_EXPERIMENTAL_GENERAL_QUADRATICS',
                 'T3_EXPERIMENTAL_GENERAL_QUARTICS','T3_EXPERIMENTAL_FLAVOR_MASSES')}},
            'source_sha256': {},
            'native_tensors': {key: encoded(value) for key, value in tensors.items()},
            'native_H0_projection': {key: encoded(value) for key, value in projections.items()},
            'exact_native_identity_portal_map': {'full_four_index_proof': True,
                'Inv1_coefficient': '1/2', 'Inv2_coefficient': 'Sqrt[3]/2'}}


class NativeLoopTests(unittest.TestCase):
    def test_native_portals_and_cg_by_model(self):
        for spec in majorana.SPECS.values():
            with self.subTest(model=spec.model):
                native = native_fixture(spec)
                a, b, mix, info = majorana.verify_source(native, Path('.'), spec=spec)
                self.assertAlmostEqual(mix.real, -2/np.sqrt(3))
                self.assertAlmostEqual(a.real, 1 if spec.d_f == 1 else 3**(-.25))
                self.assertAlmostEqual(b.real, 1 if spec.d_f == 1 else -3**(-.25))
                self.assertAlmostEqual(info['portal_identity_map']['S1']['Inv1'], .5)
                native['exact_native_identity_portal_map']['Inv1_coefficient'] = '1'
                with self.assertRaisesRegex(ValueError, 'portal identity'):
                    majorana.verify_source(native, Path('.'), spec=spec)

    def test_triplet_requires_adjoint_mass_and_neutral_axis(self):
        spec = majorana.SPECS['C_-1']
        native = native_fixture(spec)
        native['native_mass_term']['terms_inputform'] = ['wrong']
        with self.assertRaisesRegex(ValueError, 'adjoint'):
            majorana.verify_source(native, Path('.'), spec=spec)
        native = native_fixture(spec)
        native['native_tensors']['T3Y1CG']['real_flat'][0] = 1
        with self.assertRaisesRegex(ValueError, 'Cartesian'):
            majorana.verify_source(native, Path('.'), spec=spec)

    def test_report_shape_and_conditional_status(self):
        for spec in majorana.SPECS.values():
            with self.subTest(model=spec.model):
                a,b,mix,info = majorana.verify_source(native_fixture(spec), Path('.'), spec=spec)
                source = majorana.read_json(Path(spec.frozen))
                result = majorana.evaluate(source,(a,b,mix),portal='benchmark-identity',
                    masses='benchmark-diagonal',portal_map=info['portal_identity_map'],spec=spec)
                self.assertFalse(result['physical_source_certified'])
                self.assertEqual('physical_charged_triplet_loop_channels' in result, spec.d_f==3)
                mass = majorana.decode(result['neutrino_mass_matrix_eV'])
                np.testing.assert_allclose(mass, mass.T)
                self.assertGreater(np.linalg.norm(mass),0)


class SourceBenchmarkTests(unittest.TestCase):
    def test_run_ids_formats_and_resume_isolation(self):
        with TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            root=Path(tmp)
            builder=root/'validation/matching/rough_inputs/builder.py'
            builder.parent.mkdir(parents=True)
            builder.touch()
            for mode in batch.MODES.values():
                with self.subTest(mode=mode.run_id):
                    def stub(project,out,model,**kw):
                        self.assertIs(kw['mode'],mode)
                        return {'status':mode.complete_status}
                    with patch.object(batch,'run_one',side_effect=stub) as call:
                        report=batch.execute(root,mode=mode,models=['A_-4'])
                        self.assertEqual(report['format'],mode.format)
                        self.assertEqual(report['complete_count'],1)
                        self.assertFalse(report['candidate_ADM_certified'])
                        self.assertEqual('hard_fermion_triangle_one_loop_subset_included' in report,mode.hard_triangle)
                        self.assertEqual('comparison_to_v2' in report,mode.hard_triangle)
                        batch.execute(root,mode=mode,models=['A_-4'],resume=True)
                        self.assertEqual(call.call_count,1)
                    other=batch.MODES['hard-triangle' if not mode.hard_triangle else 'source-audited']
                    with self.assertRaises(FileExistsError):
                        batch.execute(root,mode=other,output=mode.output,models=['A_-4'],resume=True)

    def test_hard_boundary_injected_only_in_triangle_mode(self):
        for mode in batch.MODES.values():
            with self.subTest(mode=mode.run_id), TemporaryDirectory() as tmp:
                root=Path(tmp)
                with patch.object(batch.builder,'build_model',return_value={'status':'synthetic'}),                      patch.object(batch,'_update_boundary',return_value=({}, {'ward':{}})),                      patch.object(batch,'_update_mass',return_value={}),                      patch.object(batch,'install_hard_boundary',return_value={}) as hard,                      patch.object(batch,'assert_source_rgbeta_definition',return_value={}),                      patch.object(batch,'_preflight_source_case',return_value=(None,{'MF_quartic_Ward':{},'MS_quartic_Ward':{}})) as pre:
                    result=batch.run_one(root,root,'A_-4',mode=mode,tol=1e-7,
                        steps=2,rtol=1e-6,atol=1e-21,gamma_factor=1,skip_ode=True)
                    self.assertEqual(result['status'],'BOUNDARY_ONLY')
                    self.assertEqual(hard.call_count,int(mode.hard_triangle))
                    self.assertIs(pre.call_args.kwargs['mode'],mode)


if __name__=='__main__':
    unittest.main()
