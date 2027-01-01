"""Wilson evolution regression checks."""
from __future__ import annotations

# T3 general wilson evolution

"""Tests for all-model ordered tensor handoff; synthetic Gamma is NEVER physics."""

import json
import math
from pathlib import Path
import tempfile
import unittest

import numpy as np

from Numerical.interfaces.OperatorBasis import scalar_basis
from Numerical.running.Wilson import (
    FORMAT, STATUS, MODELS, GAMMA_FORMAT, tag, boundary_coordinates, digest,
    save_json, verify_batch, extend_to_gamma_basis, aggregate_source_coordinates, evolve_given_gamma,
)
from validation.rge.wilson.TransportReference import runt3_general_wilson_evolution_main as main


def fake_tensor(model, source_index=1):
    basis=scalar_basis(model)
    arr=np.zeros((3,3));arr[0,0]=1
    component={'lepton_su2':[1,2], 'scalar_real':[5,5],
               'ordered_flavour_coefficient_gev_inv':{'real':arr.tolist(),
                                                       'imag':np.zeros((3,3)).tolist()}}
    operator={'source_index':source_index,'basis_scalar_fields':dict(basis.dimensions),
              'real_scalar_dimension_including_higgs':basis.total_dimension,
              'ordered_not_canonical_symmetrized':True,'component_count':1,
              'components':[component]}
    return {'model':model,
            'format':FORMAT if model not in ('B_-1','C_-1') else 't3-mixed-native-matchete-ordered-tensor-v1',
            'status':STATUS,'mu_F_gev':1e5,'scalar_basis_explicit':True,
            'matchete_cg_contractions_retained':True,
            'external_three_family_flavour_order_not_symmetrized':True,
            'canonical_C_ijab_normalization_certified':False,
            'tree_operator_count_PL':1,'total_ordered_real_component_count':1,
            'operators':[operator]}


def fake_gamma(model, boundary, sha, closure=True):
    labels,_,_ = boundary_coordinates(boundary,model)
    coords, values = aggregate_source_coordinates(labels, np.zeros(len(labels),dtype=complex))
    coords=coords+['closure:Z']
    n=len(coords)
    G=np.zeros((n,n));G[-1,0]=1
    return {'format':GAMMA_FORMAT,'model':model,'ordered_tensor_sha256':sha,
            'coordinates':coords,'closure_includes_zero_boundary_components':closure,
            'basis':'ordered_Matchete_real_components_with_flavour',
            'equation':'16pi2*dC/dlnmu=Gamma(mu)@C',
            'mu_F_gev':1e5,'mu_S_gev':1e3,
            'samples':[{'mu_gev':m,'gamma':{'real':G.tolist(),
                                          'imag':np.zeros((n,n)).tolist()}}
                       for m in (1e3,1e5)]}


class WilsonEvolutionTests(unittest.TestCase):
    def test_all16_basis_inventory(self):
        self.assertEqual(len(MODELS),16)
        for model in MODELS:
            labels,vector,report=boundary_coordinates(fake_tensor(model),model)
            self.assertEqual(len(labels),9)
            self.assertEqual(len(set(labels)),9)
            self.assertEqual(vector[0],1)
            self.assertEqual(report['mu_F_gev'],1e5)

    def test_no_automatic_symmetrization(self):
        source=fake_tensor('A_-4')
        source['operators'].append(dict(source['operators'][0],source_index=2))
        source['tree_operator_count_PL']=2
        source['total_ordered_real_component_count']=2
        labels,values,_=boundary_coordinates(source,'A_-4')
        self.assertEqual(len(labels),18)
        self.assertEqual(sum(labels[0] in {l} for l in labels),1)
        self.assertEqual(np.count_nonzero(values),2)
        combined,combined_values=aggregate_source_coordinates(labels,values)
        self.assertEqual(len(combined),9)
        self.assertEqual(combined_values[0],2)

    def test_wrong_scalar_basis_rejected(self):
        src=fake_tensor('A_-4')
        src['operators'][0]['real_scalar_dimension_including_higgs']=99
        with self.assertRaisesRegex(ValueError,'basis mismatch'):
            boundary_coordinates(src,'A_-4')

    def test_duplicate_operator_rejected(self):
        src=fake_tensor('A_-4')
        src['operators'].append(src['operators'][0]);src['tree_operator_count_PL']=2
        src['total_ordered_real_component_count']=2
        with self.assertRaisesRegex(ValueError,'duplicate source'):
            boundary_coordinates(src,'A_-4')

    def test_gamma_can_generate_initially_zero_closure(self):
        model='B_-1';raw=fake_tensor(model)
        out=evolve_given_gamma(raw,model,'f'*64,
                               fake_gamma(model,raw,'f'*64),npoints=5)
        self.assertEqual(out['status'],'ConditionalExplicitGammaNumericalTransport')
        self.assertEqual(out['closure_zero_initial_coordinates'],1)
        self.assertEqual(out['trajectory_real'][0][-1],0)
        predicted=math.log(1e3/1e5)/(16*math.pi**2)
        self.assertAlmostEqual(out['trajectory_real'][-1][-1],predicted,places=9)
        self.assertFalse(out['physical_eft1_wilson_rge_certified'])

    def test_incomplete_gamma_rejected(self):
        model='C_-1';raw=fake_tensor(model)
        bad=fake_gamma(model,raw,'a'*64)
        bad['coordinates']=bad['coordinates'][1:]
        with self.assertRaisesRegex(ValueError,'omits source'):
            evolve_given_gamma(raw,model,'a'*64,bad)

    def test_missing_closure_declaration_rejected(self):
        raw=fake_tensor('E_+2')
        g=fake_gamma('E_+2',raw,'c'*64,False)
        with self.assertRaisesRegex(ValueError,'closure inventory'):
            evolve_given_gamma(raw,'E_+2','c'*64,g)

    def test_stale_gamma_rejected(self):
        raw=fake_tensor('A_-4')
        with self.assertRaisesRegex(ValueError,'SHA-256'):
            evolve_given_gamma(raw,'A_-4','0'*64,fake_gamma('A_-4',raw,'1'*64))

    def test_cli_preflight_reads_all16_without_gamma(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)/'input';out=Path(tmp)/'result'
            rows=[]
            for model in MODELS:
                path=root/tag(model)/'ordered_tensor.json'
                save_json(path,fake_tensor(model))
                rows.append({'model':model,'status':STATUS,
                             'tree_operator_count_PL':1,'real_component_count':1,
                             'tensor_sha256':digest(path)})
            save_json(root/'summary.json',{'format':FORMAT,'results':rows,
                                       'ordered_real_tensor_count':16,'blocked_count':0})
            self.assertEqual(len(verify_batch(root)),16)
            self.assertEqual(main(['--all','--mode','preflight',
                                  '--boundary-root',str(root),
                                  '--output-root',str(out),
                                  '--emit-coordinates']),0)
            summary=json.loads((out/'summary.json').read_text())
            self.assertEqual(summary['selected_model_count'],16)
            self.assertEqual(summary['conditional_gamma_evolved_count'],0)
            self.assertFalse(summary['physical_eft1_wilson_running_certified'])
            self.assertTrue((out/'B_m1'/'gamma_basis_requirements.json').is_file())
            self.assertTrue((out/'B_m1'/'summed_ordered_boundary.json').is_file())

    def test_cli_one_model_explicit_gamma_with_closure(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)/'input';out=Path(tmp)/'evolved';gamma_root=Path(tmp)/'gamma'
            rows=[]
            for model in MODELS:
                path=root/tag(model)/'ordered_tensor.json'
                save_json(path,fake_tensor(model))
                rows.append({'model':model,'status':STATUS,
                             'tree_operator_count_PL':1,'real_component_count':1,
                             'tensor_sha256':digest(path)})
            save_json(root/'summary.json',{'format':FORMAT,'results':rows,
                                           'ordered_real_tensor_count':16,'blocked_count':0})
            model='A_-4'
            tensor=root/tag(model)/'ordered_tensor.json'
            save_json(gamma_root/tag(model)/'gamma.json',
                      fake_gamma(model,fake_tensor(model),digest(tensor)))
            self.assertEqual(main(['--model',model,'--mode','evolve',
                                   '--boundary-root',str(root),
                                   '--gamma-root',str(gamma_root),
                                   '--output-root',str(out),
                                   '--points','5']),0)
            result=json.loads((out/tag(model)/'conditional_gamma_running.json').read_text())
            self.assertEqual(len(result['scales_gev']),5)
            self.assertEqual(result['closure_zero_initial_coordinates'],1)
            self.assertFalse(result['physical_eft1_wilson_rge_certified'])

    def test_summary_digest_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            rows=[]
            for model in MODELS:
                save_json(root/tag(model)/'ordered_tensor.json',fake_tensor(model))
                rows.append({'model':model,'status':STATUS,'tree_operator_count_PL':1,
                             'real_component_count':1,'tensor_sha256':'a'*64})
            save_json(root/'summary.json',{'format':FORMAT,'results':rows,
                                       'ordered_real_tensor_count':16,'blocked_count':0})
            with self.assertRaisesRegex(ValueError,'digest changed'):
                verify_batch(root)

# T3 eft1 wilson ode transport

"""Synthetic ODE implementation tests; NOT physical T3 certification."""

import math
import sys
import types
import unittest
from unittest.mock import patch

import numpy as np

from validation.rge.wilson.TransportReference import A4_LOOP as LOOP, SourceBridgeError, integrate_master_tensor


class MasterODETests(unittest.TestCase):
    def test_coupled_running_and_zero_boundary_generated_c5(self):
        stub = types.ModuleType('validation.rge.wilson.FixedOrderWilsonReference')

        def fake_master_beta(ctx, C):
            # Seven toy terms: LLSS self-running and LLSS -> HH mixing.
            one = ctx['gamma'] * C
            one = one.copy()
            one[0, 0, 2, 2] += ctx['lambda'] * C[0, 0, 4, 4]
            return {'term'+str(i): one if i == 0 else np.zeros_like(C)
                    for i in range(7)}

        stub.calculate_master_beta = fake_master_beta
        C0 = np.zeros((2, 2, 6, 6), dtype=complex)
        C0[0, 0, 4, 4] = 1e-7 + 2e-8j
        mf, ms = 1e5, 1e3
        grid = []
        def running(mu):
            grid.append(mu)
            return {'gamma': 0.2 + 0.03*math.log(mu/mf),
                    'lambda': 0.04 + 0.002*math.log(mu/mf)}

        with patch.dict(sys.modules, {'validation.rge.wilson.FixedOrderWilsonReference':stub}):
            C, info = integrate_master_tensor(C0, running, mf, ms,
                                               rtol=2e-10, atol=1e-22)
        self.assertGreater(len(grid), 5)
        self.assertEqual(info['one_loop_beta_terms'], 7)
        self.assertNotEqual(C[0, 0, 2, 2], 0)
        self.assertNotEqual(C[0, 0, 4, 4], C0[0, 0, 4, 4])
        # Leading log in scalar-only source: O(1 loop) sign from t_s < t_f.
        leading = LOOP * 0.04 * math.log(ms/mf) * C0[0, 0, 4, 4]
        self.assertLess(abs((C[0, 0, 2, 2] - leading)/leading), 0.3)
        self.assertTrue(np.isfinite(C).all())

    def test_bad_scales_rejected(self):
        with self.assertRaises(SourceBridgeError):
            integrate_master_tensor(np.zeros((2,2,6,6)), lambda _:None,
                                    100, 100)

# Master wilson ode

"""Quick synthetic numerical regression for the master-basis Wilson solver.

No T3 physical claim: the tiny test has two dynamical spectator scalar blocks,
vanishing gauge/Yukawa couplings, and explicitly chosen scalar quartics.
Run from repository root:
    python -B -m unittest tests.rge.test_wilson_evolution
"""


from copy import deepcopy
import numpy as np

from validation.rge.wilson.TransportReference import solve_coupled_wilson


def boundary() -> dict:
    return {
        "format": "t3-eft1-certified-master-weyl-v1",
        "model": "D_-2", "authority": "synthetic", "certificates": {},
        "scheme": "MSbar",
        "master_lagrangian_convention": "C_ijab psi_i psi_j phi_a phi_b + hc",
        "weinberg_lagrangian_convention": "(1/2) C5_ij (L_i.H)(L_j.H) + hc",
        "n_fermions": 6, "n_real_scalars": 6,
        "lepton_components": [[1,2],[3,4],[5,6]],
        "higgs_real_components": [1,2,3,4],
        "scalar_field_blocks": [
            {"name":"H","role":"Higgs","indices":[1,2,3,4]},
            {"name":"S1","role":"heavy","indices":[5]},
            {"name":"S2","role":"heavy","indices":[6]},
        ],
        "mu_F_gev": 1e5, "mu_S_gev": 1e3,
        "yukawa_components":[], "gauge_sectors":[],
        "quartic_components": [
            {"indices":[3,3,5,5],"value":0.10},
            {"indices":[5,5,5,5],"value":0.20},
        ],
        "operators": [{"source_id":"LLS1S1", "components":[
            {"indices":[1,1,5,5],"value":1e-5}]}],
    }


def master_wilson_ode_main() -> int:
    b = boundary()
    a = deepcopy(b); a["mu_gev"] = 1e5
    z = deepcopy(b); z["mu_gev"] = 1e3
    res = solve_coupled_wilson(b, [a,z], allow_synthetic=True,
                               rtol=1e-9, atol=1e-19, max_step_log=0.1)
    assert res["solver"]["success"]
    assert res["operator_shape"] == [6,6,6,6]
    assert res["wilson_pair_symmetry_residual"] < 1e-17
    assert res["flavour_symmetry_residual"] < 1e-17
    c5 = res["C5_at_muS_component_gev_inverse"]
    num = np.array(c5["real"]) + 1j*np.array(c5["imag"])
    ll = res["C5_fixed_couplings_leading_log_gev_inverse"]
    lead = np.array(ll["real"]) + 1j*np.array(ll["imag"])
    assert np.isfinite(num).all() and np.isfinite(lead).all()
    assert abs(num[0,0]) > 0 and np.linalg.norm(num[1:,:]) < 1e-17
    # The integrated equation reduces to the fixed-order LL in small-log
    # expansion; self running creates higher-order logarithmic corrections.
    assert np.linalg.norm(num-lead)/np.linalg.norm(lead) < 0.05
    print("Synthetic master-basis solver PASS")
    print(f"C5[0,0] numerical = {num[0,0]:.12e} GeV^-1")
    print(f"C5[0,0] leading log = {lead[0,0]:.12e} GeV^-1")
    print(f"nfev = {res['solver']['nfev']}")
    return 0



import unittest

class RegressionTests(unittest.TestCase):
    def test_regression(self):
        master_wilson_ode_main()


class SharedReferenceTests(unittest.TestCase):
    def test_variable_scalar_dimension_and_spectator_correction(self):
        from Numerical.running.WilsonBeta import Couplings, collinear
        from validation.rge.wilson.workflow import check_reduction
        for ns in (2, 4):
            y = np.zeros((3, 3, ns), complex)
            y[2, 2, 0] = .2 + .1j
            y[2, 2, 1] = -.1j
            q = np.zeros((ns,) * 4)
            q[0, 0, 0, 0] = .3
            big, small = Couplings(y, q, ()), Couplings(y[:2,:2], q, ())
            correction = collinear(big)[0] - collinear(small)[0]
            c = np.zeros((2, 2, ns, ns), complex)
            c[0, 0, 0, 0] = .2 + .3j
            self.assertLess(check_reduction(c, big, (small, correction), lepton_block=[0,1]), 1e-10)
            with self.assertRaisesRegex(ValueError, 'disagrees'):
                check_reduction(c, big, (small, np.zeros_like(correction)), lepton_block=[0,1])
            with self.assertRaisesRegex(ValueError, 'embedding'):
                check_reduction(c, big, (small, correction), lepton_block=[0,0])

    def test_reference_json_contract(self):
        from validation.matching.ReferenceContracts import load
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / 'source.json'
            with self.assertRaisesRegex(ValueError, 'missing'):
                load(path)
            path.write_text('{"source":1}', encoding='utf-8-sig')
            self.assertEqual(load(path), {'source':1})
            path.write_text('[]', encoding='utf-8')
            with self.assertRaisesRegex(ValueError, 'not JSON object'):
                load(path)

    def test_benchmark_fingerprint(self):
        from validation.conventions.spinor.complex_three_models import _benchmark_fingerprint
        from hashlib import sha256
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / 'native.json'
            path.write_bytes(b'{}')
            self.assertEqual(_benchmark_fingerprint(path), sha256(b'{}').hexdigest())

    def test_strict_full_endpoint_excludes_running_hard(self):
        from types import SimpleNamespace
        from validation.rge.wilson.workflow import synthetic_case, construct_strict_eft1, first_order_endpoint
        from validation.rge.wilson.basis import project_c5
        basis, c, bg, _ = synthetic_case()
        hard, _ = project_c5(c, basis)
        data, manifest = construct_strict_eft1(
            SimpleNamespace(initial=c, basis=basis, mf=1e5, ms=1e3, background=bg), hard)
        np.testing.assert_allclose(data['C5_EFT1_MS_strict'],
            hard + data['C5_EFT1_strict_running_delta'], rtol=1e-10, atol=1e-23)
        self.assertTrue(manifest['F_hard_not_evolved_as_order_zero'])
        self.assertFalse(manifest['physical_C5_certified'])
        with self.assertRaisesRegex(ValueError, 'descending'):
            first_order_endpoint(c, c, {'scalar_pair': c}, 1.)

    def test_conditional_triangle_counterterm_scale_closure(self):
        from validation.matching.fermion.hard_matching import (
            triangle_soft_ledger, source_scalar_counterterm, analytic_ct_from_soft, SCALE_FACTORS)
        from Numerical.matching.ScalarMatching import master_weinberg_template
        n = 8
        C = np.zeros((3, 3, 3, 2, 2, n, n), complex)
        q = np.zeros((4, 4, n, n))
        C[..., :4, :4] = np.einsum('k,fg,ijab->kfgijab', np.array([1.,2.,3.])*1e-9,
                                   np.eye(3), master_weinberg_template())
        I = np.eye(4)
        q[..., :4, :4] = .05*(np.einsum('Aa,Bb->ABab', I, I) + np.einsum('Ab,Ba->ABab', I, I))
        r = triangle_soft_ledger(C, np.array([1e5,1.1e5,1.2e5]), q, np.eye(n)*1e6)
        ct = source_scalar_counterterm(C, q[None,...], ['synthetic'])
        slope = analytic_ct_from_soft({k:v['EFT1_soft_finite'] for k,v in r['scales'].items()}, SCALE_FACTORS)
        np.testing.assert_allclose(slope, ct['CT_scalar_LLHH'], rtol=1e-9, atol=1e-22)
        self.assertLess(r['matching_scale_cancellation_relative'], 1e-9)
        self.assertFalse(r['full_one_loop_matching_certified'])

    def test_native_soft_laurent_grammar_and_pole(self):
        from validation.matching.NativeExpressionChecks import parse_laurent, evaluate_soft, combine_native, HBAR
        source = ('hbar*Coupling[T3EFT1W12, {Index[d$$1, Flavor], Index[d$$2, Flavor]}, 0]'
                  '*Coupling[lambdaT3,{},0]*(1/ϵ+Log[μbar2/Coupling[MS1,{},0]^2])')
        r, p = parse_laurent(source, 'A_-4')
        W = np.diag([1+1j, 2., 3.])
        finite, pole = evaluate_soft(r,p,w12=W,wextra=W*0,lam=.02+.03j,extra=0,m1=1000,m2=1200,
                                    mminus=1200,mplus=1200,mu_bar=2000)
        np.testing.assert_allclose(pole, HBAR*(.02+.03j)*W, rtol=1e-12)
        np.testing.assert_allclose(finite, pole*np.log(4), rtol=1e-12)
        res = combine_native(finite,-pole,finite,pole,1e5,1e3)
        self.assertEqual(res['source_pole_closure_relative'], 0.)
        with self.assertRaisesRegex(ValueError, 'unrecognised'):
            parse_laurent(source.replace('lambdaT3','unsupported'), 'A_-4')

    def test_source_antisymmetry_and_certification_gate(self):
        from validation.matching.fermion.NativeLaurent import source_cancellation_ledger, certify_matching
        z = np.eye(3,dtype=complex)
        a = np.array([[0,1j,0],[-1j,0,0],[0,0,0]],complex)
        r = source_cancellation_ledger(np.stack([z+a,z-a]), ['a','b'], 2*z,label='synthetic')
        self.assertEqual(r['antisymmetric_cancellation_fraction'],1.)
        self.assertTrue(r['source_matrices_preserved_unsymmetrised'])
        with self.assertRaisesRegex(ValueError, 'reassembly'):
            source_cancellation_ledger(np.stack([z+a,z+a]), ['a','b'], 2*z,label='synthetic')
        self.assertFalse(certify_matching()['complete_matching_claim_allowed'])


    def test_joint_real_scalar_scale(self):
        from validation.rge.background.GeneralT3ScalarRGState import common_scalar_scale
        masses = np.array([1000., 1200., 1500., 2000.])
        m2 = np.diag(np.r_[np.ones(4), masses**2])
        scale, residual = common_scalar_scale(lambda _: ({}, m2, None), 500., upper=1e5)
        self.assertAlmostEqual(scale, np.exp(np.log(masses).mean()), places=8)
        self.assertLess(residual, 1e-11)
