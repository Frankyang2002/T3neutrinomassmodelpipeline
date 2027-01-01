"""Scalar potential regression checks."""
from __future__ import annotations

# T3 general scalar background

import unittest
import numpy as np
from validation.rge.background.ScalarTensorReference import MODEL_DIMS, t3_general_scalar_background_AffineTensor as AffineTensor, construct_affine, t3_general_scalar_background_build_scalar_background as build_scalar_background, replace_source_hhss

class Tests(unittest.TestCase):
    def setUp(self):
        self.state={'q':0.3,'m':1000.0,'k':{'real':3.,'imag':4.}}
        self.Q=np.zeros((12,)*4)
        self.Q[4,4,4,4]=24.
        self.M=np.zeros((12,12))
        self.M[4:,4:]=np.eye(8)*1e6
        self.M[4,4]=1e6+6.; self.M[5,5]=1e6-6.; self.M[4,5]=self.M[5,4]=-8.
        self.q=AffineTensor(self.state,(('q','real'),),self.Q,np.zeros((1,)+(12,)*4),4)
        self.m=AffineTensor(self.state,(('m','real'),('k','real'),('k','imag')),self.M,np.zeros((3,12,12)),2)

    def test_16_model_count(self): self.assertEqual(len(MODEL_DIMS),16)
    def test_mass_eigenbasis(self):
        b=build_scalar_background('D_-2',1000,self.state,self.q,self.m,
                                  expected_quartic_names={'q'},expected_quadratic_names={'m','k'})
        self.assertEqual(b.q_fixed.shape,(12,)*4)
        self.assertTrue(np.allclose(b.scalar_rotation.T@b.scalar_mass_matrix@b.scalar_rotation,
                                    np.diag(b.eigenvalues_gev2)))
        self.assertTrue(np.allclose(b.eigenvalues_gev2[:2],[1e6-10.,1e6+10.]))
    def test_mixed_requires_basis(self):
        with self.assertRaisesRegex(ValueError,'dedicated basis_rotation'):
            build_scalar_background('B_-1',1000,self.state,self.q,self.m,
                 expected_quartic_names={'q'},expected_quadratic_names={'m','k'})
        build_scalar_background('B_-1',1000,self.state,self.q,self.m,
             expected_quartic_names={'q'},expected_quadratic_names={'m','k'},basis_rotation=np.eye(8))
    def test_missing_inventory(self):
        with self.assertRaisesRegex(ValueError,'inventory mismatch'):
            build_scalar_background('A_-4',1000,self.state,self.q,self.m,
                 expected_quartic_names={'q','additional'},expected_quadratic_names={'m','k'})
    def test_source_hhss(self):
        h=np.ones((4,4,8,8))*.4
        q=replace_source_hhss(self.Q,h)
        self.assertEqual(q[1,4,3,5],.4)
        self.assertEqual(q[4,4,4,4],24.)
    def test_affine_complex(self):
        ref={'z':{'real':0.,'imag':0.}}
        def direct(x):
            t=np.zeros((12,12)); t[4,4]=2*x['z']['real']-3*x['z']['imag']; return t
        response=construct_affine(ref,('z',),frozenset({'z'}),direct,2)
        self.assertAlmostEqual(response.evaluate({'z':{'real':2.,'imag':1.}})[4,4],1.)

# T3 exploratory full quartic

"""Synthetic structural tests for provisional Matchete overlay."""

import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
from validation.rge.quartic_beta_reference import build_overlay, ExploratoryQuarticError

class TestOverlay(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        p=Path(self.tmp.name)
        self.registry=p/'registry.json';self.candidates=p/'candidates.json'
        self.registry.write_text(json.dumps({'models':{'A_+0':{
            'new_rgbeta_symbols':[
                {'name':'lambdaExtraX','counts':[0,0,2,2,0,0]},
                {'name':'lambdaExtraH','counts':[1,1,1,1,0,0]}],
            'preexisting_rgbeta_symbols':[], 'total_additional_quartics':2}}}))
        def rec(name, entries):
            return {'symbol':name,'cartesian_dimensions':12,
                'responses':[{'component':'real','entries':entries},
                             {'component':'imag','entries':[]}]}
        records=[rec('lambdaT3ExtraQ002200I1',
                      [{'indices':[4,4,5,5], 'lambda_abcd':'8'}]),
                 rec('lambdaT3ExtraQ111100I1',
                      [{'indices':[0,0,4,4], 'lambda_abcd':'7'}])]
        self.candidates.write_text(json.dumps({
            'format':'t3-matchete-candidate-cartesian-quartics-v1',
            'rgbeta_mapping_certified':False,
            'models':{'A_+0':{'records':records}}}))
        self.hhss=lambda state: np.zeros((4,4,8,8))
        self.baseline=lambda model,state,h: np.zeros((12,)*4)
    def tearDown(self): self.tmp.cleanup()
    def build(self):
        return build_overlay('A_+0',self.candidates,self.registry,
                             self.baseline,self.hhss,
                             required_quartics=('lambdaExtraX','lambdaExtraH'))
    def test_nonhhss_changes_with_running(self):
        basis=self.build()
        a=basis.evaluate({'lambdaExtraX':0.3,'lambdaExtraH':2.})
        b=basis.evaluate({'lambdaExtraX':0.6,'lambdaExtraH':2.})
        self.assertAlmostEqual(a[4,4,5,5],2.4)
        self.assertAlmostEqual(b[4,4,5,5],4.8)
    def test_hhss_not_double_counted(self):
        basis=self.build()
        a=basis.evaluate({'lambdaExtraX':1.,'lambdaExtraH':5.})
        self.assertEqual(a[0,0,4,4],0.)
        self.assertEqual(basis.validate_hhss({'lambdaExtraX':1.,'lambdaExtraH':5.},
                                                self.hhss({})),0.)
    def test_mixed_snapshot_nested_complex_running(self):
        basis=self.build()
        z={'lambdaExtraX':{'real':0.3,'imag':0.25},
           'lambdaExtraH':{'real':2.0,'imag':0.0}}
        one=basis.evaluate(z)
        self.assertAlmostEqual(one[4,4,5,5],2.4)
        z['lambdaExtraX']={'real':0.7,'imag':0.25}
        two=basis.evaluate(z)
        self.assertAlmostEqual(two[4,4,5,5],5.6)

    def test_malformed_nested_complex_fails(self):
        basis=self.build()
        with self.assertRaises(ExploratoryQuarticError):
            basis.evaluate({'lambdaExtraX':{'real':1},
                            'lambdaExtraH':2.})

    def test_fails_missing_running_coupling(self):
        with self.assertRaises(ExploratoryQuarticError):
            self.build().evaluate({'lambdaExtraH':1.})
    def test_fails_ambiguous_basis(self):
        x=json.loads(self.candidates.read_text())
        x['models']['A_+0']['records'][0]['symbol']='lambdaT3ExtraQ002200I2'
        self.candidates.write_text(json.dumps(x))
        with self.assertRaises(ExploratoryQuarticError):self.build()
    def test_refuses_certified_mislabel(self):
        x=json.loads(self.candidates.read_text());x['rgbeta_mapping_certified']=True
        self.candidates.write_text(json.dumps(x))
        with self.assertRaises(ExploratoryQuarticError):self.build()

# T3 quartic production gate

"""Synthetic evidence tests: successful binding and all critical failure gates."""

import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import audit_gate
from validation.rge.quartic_beta_reference import QuarticEvidenceError
import numpy as np


def payload():
    n = 12
    a = np.zeros((n,)*4)
    b = np.zeros((n,)*4)
    a[4,4,4,4] = 24.
    return dict(format='t3-running-real-quartic-response-v1',
                model='A_-4',
                convention='V4=lambda_abcd phi_a phi_b phi_c phi_d/4!',
                basis='fixed-original-Cartesian',source='synthetic-test-only',
                constant=np.zeros((n,)*4).tolist(),
                responses=[
                    {'symbol':'lambdaS1','component':'real','tensor':a.tolist()},
                    {'symbol':'lambdaH1','component':'real','tensor':b.tolist()}])


def save(p, data):
    p.write_text(json.dumps(data), encoding='utf8')
    return hashlib.sha256(p.read_bytes()).hexdigest()


class TestProductionGate(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        d=Path(self.tmp.name)
        self.registry=d/'reg.json'
        self.stage=d/'stage.json'
        self.response=d/'response.json'
        self.binding=d/'binding.json'
        self.model='A_-4'
        self.reg={'models':{'A_-4':{'new_rgbeta_symbols':[],
                                  'preexisting_rgbeta_symbols':[],
                                  'total_additional_quartics':0}}}
        self.cert={'normalisation_certified':True,
                   'certification_status':'ExactTensorAndExplicitPrefactorAlgebraPassed',
                   'certification':{'models':{'A_-4':{
                       'status':'ExactAlgebraPassed','slots':0,'blocks':[]}}}}
        self.resp=payload()
        self._write()

    def _write(self):
        h1=save(self.registry,self.reg)
        h2=save(self.stage,self.cert)
        h3=save(self.response,self.resp)
        self.bind={'format':'t3-quartic-response-certificate-binding-v1',
                   'model':'A_-4','status':'IndependentlyVerifiedResponseMapping',
                   'registry_sha256':h1,'stage22_sha256':h2,
                   'response_sha256':h3,'checks':{
                       'field_component_alignment':True,
                       'potential_prefactors':True,
                       'rgbeta_to_real_cartesian':True,
                       'coupling_direction_completeness':True}}
        save(self.binding,self.bind)

    def check(self):
        return audit_gate(self.registry,self.stage,self.response,self.binding,
                          self.model,{'lambdaS1','lambdaH1'})

    def test_bound_synthetic_evidence(self):
        self.assertEqual(self.check()['coupling_count'],2)

    def test_uncertified_stage22(self):
        self.cert['normalisation_certified']=False
        self._write()
        with self.assertRaises(QuarticEvidenceError): self.check()

    def test_response_tampering(self):
        self.response.write_bytes(self.response.read_bytes()+b' ')
        with self.assertRaises(QuarticEvidenceError): self.check()

    def test_registry_tampering(self):
        self.registry.write_bytes(self.registry.read_bytes()+b' ')
        with self.assertRaises(QuarticEvidenceError): self.check()

    def test_binding_false_claim(self):
        self.bind['checks']['rgbeta_to_real_cartesian']=False
        save(self.binding,self.bind)
        with self.assertRaises(QuarticEvidenceError): self.check()

    def test_missing_quartic(self):
        self.reg['models']['A_-4']['new_rgbeta_symbols']=[{'name':'lambdaExtra'}]
        self.reg['models']['A_-4']['total_additional_quartics']=1
        self.cert['certification']['models']['A_-4']['slots']=1
        self._write()
        with self.assertRaises(QuarticEvidenceError): self.check()
