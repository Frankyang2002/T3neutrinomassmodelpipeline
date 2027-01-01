"""Quartic tensors regression checks."""
from __future__ import annotations

# T3 running quartic tensor

"""Unit tests for running scalar quartic response reconstruction."""

import unittest
import numpy as np
from validation.rge.quartic_beta_reference import RunningQuarticBasis, QuarticEvidenceError


def payload(model='A_-4'):
    n = 12
    t = np.zeros((n,)*4)
    t[4,4,4,4] = 24.
    h = np.zeros((n,)*4)
    for a in range(4):
        for b in range(4, n):
            for perm in set(__import__('itertools').permutations((a,a,b,b))):
                h[perm] = 2.
    return dict(format='t3-running-real-quartic-response-v1',
                model=model,
                convention='V4=lambda_abcd phi_a phi_b phi_c phi_d/4!',
                basis='fixed-original-Cartesian',
                source='synthetic-test-only',
                constant=np.zeros((n,)*4).tolist(),
                responses=[
                    dict(symbol='lambdaS1',component='real',tensor=t.tolist()),
                    dict(symbol='lambdaH1',component='real',tensor=h.tolist()),
                ])


class TestRunningQuartic(unittest.TestCase):
    def test_linear_running_and_hhss(self):
        model = RunningQuarticBasis.from_payload(
            payload(), {'lambdaS1','lambdaH1'})
        one = model.evaluate({'lambdaS1':0.3,'lambdaH1':0.2})
        two = model.evaluate({'lambdaS1':0.9,'lambdaH1':0.4})
        self.assertAlmostEqual(one[4,4,4,4], 7.2)
        self.assertAlmostEqual(two[4,4,4,4], 21.6)
        self.assertAlmostEqual(one[0,0,4,4], 0.4)
        self.assertAlmostEqual(two[0,0,4,4], 0.8)
        self.assertAlmostEqual(model.validate_hhss(
            {'lambdaS1':0.3,'lambdaH1':0.2},one[:4,:4,4:,4:]),0.)

    def test_missing_direction_fails(self):
        x = payload()
        x['responses'].pop()
        with self.assertRaises(QuarticEvidenceError):
            RunningQuarticBasis.from_payload(x, {'lambdaS1','lambdaH1'})

    def test_wrong_convention_fails(self):
        x = payload()
        x['convention'] = 'unknown'
        with self.assertRaises(QuarticEvidenceError):
            RunningQuarticBasis.from_payload(x, {'lambdaS1','lambdaH1'})

    def test_complex_imaginary_direction(self):
        x = payload()
        x['responses'][0]['component'] = 'imag'
        x['responses'].append(dict(
            symbol='lambdaS1', component='real',
            tensor=np.zeros((12,)*4).tolist()))
        b = RunningQuarticBasis.from_payload(x, {'lambdaS1','lambdaH1'})
        out = b.evaluate({'lambdaS1':{'real':0.2,'imag':0.6},
                          'lambdaH1':0.})
        self.assertAlmostEqual(out[4,4,4,4],14.4)

    def test_bad_basis_fails(self):
        x = payload()
        x['basis'] = 'moving-mass-basis'
        with self.assertRaises(QuarticEvidenceError):
            RunningQuarticBasis.from_payload(x, {'lambdaS1','lambdaH1'})

# T3 quartic wilson bridge

"""Standalone regression tests for explicit running quartic -> seven-term Wilson coupling."""

import unittest
from dataclasses import replace
import numpy as np

from validation.rge.quartic_beta_reference import RunningQuarticBasis, QuarticEvidenceError
from validation.rge.quartic_beta_reference import running_context
from validation.rge.quartic_beta_reference import running_seven_term_beta
from validation.rge.wilson.MasterBoundary import Context
from validation.rge.wilson.FixedOrderWilsonReference import calculate_master_beta, TERMS


def fixture():
    n = 12  # A_-4: H(4) + S1(2) + S2(6) Cartesian components
    q = np.zeros((n, n, n, n))
    q[4, 4, 4, 4] = 24.0
    hhss = np.zeros_like(q)
    for k in set(__import__('itertools').permutations((0, 0, 4, 4))):
        hhss[k] = 2.0
    payload = {
        'format': 't3-running-real-quartic-response-v1',
        'model': 'A_-4',
        'convention': 'V4=lambda_abcd phi_a phi_b phi_c phi_d/4!',
        'basis': 'fixed-original-Cartesian',
        'source': 'SYNTHETIC-UNIT-TEST-NOT-PHYSICAL-EVIDENCE',
        'constant': np.zeros_like(q).tolist(),
        'responses': [
            {'symbol': 'lambdaS1', 'component': 'real', 'tensor': q.tolist()},
            {'symbol': 'lambdaH1', 'component': 'real', 'tensor': hhss.tolist()},
        ],
    }
    basis = RunningQuarticBasis.from_payload(payload, {'lambdaS1', 'lambdaH1'})
    c = np.zeros((9,9,n,n), complex)
    c[0,0,4,4] = 0.7 + 0.2j
    ctx = Context(
        model='A_-4', nf=9, ns=n, leptons=((0,1),(2,3),(4,5)),
        higgs=(0,1,2,3), mu_f=1e5, mu_s=1e3,
        yukawa=np.zeros((9,9,n), complex),
        quartic=np.zeros_like(q), gauge=(), operators=(('synthetic',c),),
        authority='synthetic', certificates={},
    )
    return ctx, c, basis


class TestBridge(unittest.TestCase):
    def test_preserves_every_term_and_matches_direct(self):
        ctx,c,basis=fixture()
        state={'lambdaS1':0.2,'lambdaH1':0.3}
        got,terms=running_seven_term_beta(ctx,c,state,basis)
        direct=calculate_master_beta(replace(ctx,quartic=basis.evaluate(state)),c)
        self.assertEqual(set(terms),set(TERMS))
        np.testing.assert_allclose(got,sum(direct.values()))

    def test_scaling_is_instantaneous(self):
        ctx,c,basis=fixture()
        a,_=running_seven_term_beta(ctx,c,{'lambdaS1':0.2,'lambdaH1':0},basis)
        b,_=running_seven_term_beta(ctx,c,{'lambdaS1':0.4,'lambdaH1':0},basis)
        self.assertAlmostEqual((b-a)[0,0,4,4].real,a[0,0,4,4].real)
        self.assertNotEqual(a[0,0,4,4],0)

    def test_hhss_parity_passes_and_fails(self):
        ctx,c,basis=fixture()
        state={'lambdaS1':0.2,'lambdaH1':0.3}
        hhss=basis.evaluate(state)[:4,:4,4:,4:]
        running_context(ctx,state,basis,expected_hhss=hhss)
        with self.assertRaises(QuarticEvidenceError):
            running_context(ctx,state,basis,expected_hhss=hhss+1)

    def test_model_mismatch_fails(self):
        ctx,c,basis=fixture()
        with self.assertRaises(QuarticEvidenceError):
            running_context(replace(ctx,model='C_-1'),{'lambdaS1':0.2,'lambdaH1':0.3},basis)

    def test_missing_running_state_fails(self):
        ctx,c,basis=fixture()
        with self.assertRaises(QuarticEvidenceError):
            running_seven_term_beta(ctx,c,{'lambdaS1':0.2},basis)

    def test_additional_gamma_contribution(self):
        ctx,c,basis=fixture()
        state={'lambdaS1':0.2,'lambdaH1':0.3}
        bare,_=running_seven_term_beta(ctx,c,state,basis)
        gamma=np.zeros((12,12))
        gamma[4,4]=0.17
        modified,_=running_seven_term_beta(
            ctx,c,state,basis,extra_scalar_anomalous_dimension=gamma)
        self.assertAlmostEqual((modified-bare)[0,0,4,4].real,2*0.17*c[0,0,4,4].real)
