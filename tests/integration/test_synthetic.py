"""Synthetic regression checks."""
from __future__ import annotations

# Completion stack synthetic

#!/usr/bin/env python3
"""End-to-end 16-model synthetic integration test in a temporary directory.

Uses shape-correct, U(1)-covariant analytic toy beta functions. This exercises
all state, metadata, zero-control and ODE orchestration without the user's
Wolfram JSON artifacts. It is NOT a test of real RGBeta beta expressions.
"""

import json
from pathlib import Path
import sys
import tempfile

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from validation.rge.background.GeneralT3CoupledUV import SPECS
from validation.rge.background.GeneralT3CoupledUV import EXTRAS
from validation.rge.background.GeneralT3CoupledUV import REAL
from validation.rge.background.GeneralT3CoupledUV import MATRIX
from validation.rge.background.GeneralT3CoupledUV import BETA_CONVENTION
from validation.rge.background.GeneralT3CoupledUV import run_model
from validation.rge.background.GeneralT3CoupledUV import require
from validation.conventions.convention_ledger import test_rephase_covariance as check_rephase_covariance


def fake_beta(expressions,environment):
    # Scalar/matrix beta with the same U(1) weight as its corresponding field.
    # Rephasing covariance, dimension and integration are real checked invariants.
    return {k:0.03*environment[k] for k in expressions}


def fixture(model:str, report_dir:Path, config_dir:Path):
    d1,d2,df,alpha=SPECS[model]
    report_dir.mkdir(parents=True,exist_ok=True)
    config_dir.mkdir(parents=True,exist_ok=True)
    keys=['gY','g2','g3','yu','yd','ye','lambdaH','y1','y2','MF',
          'mS1Sq','mS2Sq','lambdaS1','lambdaS2','lambdaH1','lambdaH2','lambda12',
          'lambdaT3','lambdaT3GeneralQsynthetic']
    if model in EXTRAS:keys.append(EXTRAS[model])
    formulas={k:f'DUMMY[{k}]' for k in keys}
    report={
        'status':'Success',
        'metadata':{
            'dS1':d1,'dS2':d2,'dF':df,'alpha':alpha,'SharedScalar':False,
            'MajoranaFermion':alpha==-1,'GeneralScalarStage':'UV',
            'GeneralScalarQuarticBetaBasis':'RGBetaFullQuarticProjection',
            'ReportBetaConvention':BETA_CONVENTION},
        'report_betas':formulas,'betas':formulas,
    }
    (report_dir/(model+'.json')).write_text(json.dumps(report))
    diag={'real':np.eye(3,dtype=float).tolist(),
          'imag':np.zeros((3,3)).tolist()}
    heavy={'real':(1e5*np.eye(3,dtype=float)).tolist(),
           'imag':np.zeros((3,3)).tolist()}
    state={
        'representation':{'d_s1':d1,'d_s2':d2,'d_f':df,'alpha':alpha,'shared_scalar':False},
        'base_state':{
            'mu_gev':1e7,
            'sm':{'gY':.3,'g2':.6,'g3':.8,'lambdaH':.2,
                  'yu':diag,'yd':diag,'ye':diag},
            'ordinary':{'y1':diag,'y2':diag,'MF':heavy,'mS1Sq':1e6,
                'mS2Sq':1e6,'lambdaS1':.1,'lambdaS2':.12,
                'lambdaH1':.01,'lambdaH2':.01,'lambda12':.04,
                'lambdaT3':{'real':.1,'imag':0.}},
        },
        'scales':{'mu_fermion_threshold_gev':1e5},
    }
    short=f'T3_dS1_{d1}_dS2_{d2}_dF_{df}_alpha_'+(
        f'm{-alpha}' if alpha<0 else f'p{alpha}')
    (config_dir/(short+'.json')).write_text(json.dumps(state))
    return report


def main()->int:
    with tempfile.TemporaryDirectory(prefix='t3_completion_synthetic_') as tmp:
        work=Path(tmp)
        rd=work/'native'
        cd=work/'reference'
        out=work/'trajectories'
        passed=[];phase_passed=[]
        for name in SPECS:
            report=fixture(name,rd,cd)
            output=out/(name+'.json')
            run=run_model(name,n_save=5,report_dir=rd,config_dir=cd,
                          output=output,evaluator=fake_beta)
            assert output.is_file()
            assert run['status']=='CoupledGeneralYukawaRGBetaOnlyUVPassed'
            assert run['extra_yukawa']==EXTRAS.get(name)
            assert run['endpoint_above_evolved_heavy_mass']
            if name in EXTRAS:
                assert run['seeded_vs_zero_control'] is not None
                assert run['seeded_vs_zero_control']['extra_final_zero_seed_frobenius'] < 1e-10
            else:assert run['seeded_vs_zero_control'] is None
            if SPECS[name][3]!=-1:
                p=check_rephase_covariance(report['report_betas'],
                     {k:(np.eye(3,dtype=complex) if k in MATRIX else 1.)
                      for k in report['report_betas']},evaluator=fake_beta)
                assert p['status']=='RGBetaVectorlikeFieldRephaseCovariant'
                phase_passed.append(name)
            passed.append(name)
        require(len(passed)==16 and len([x for x in passed if x in EXTRAS])==6,
                'Sixteen-model synthetic integration incomplete')
        require(len(phase_passed)==14,'Expected 14 charged Dirac models, excluding B/C(-1)')
        print('PASS: 16/16 synthetic full coupled UV models, 6/6 seed-vs-zero controls, 14/14 charged-Dirac phase tests')
        print('SYNTHETIC ONLY: live Wolfram RGBeta report integration requires a separate local run')
    return 0


import unittest

class RegressionTests(unittest.TestCase):
    def test_regression(self):
        main()

# Rg assisted extended c5

#!/usr/bin/env python3
"""Synthetic regression tests for the declared UV->Matchete hypothesis bridge.

Tests are NOT evidence for cross-package physical action normalization.
"""
import json
import math
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from validation.matching import NativeExpressionChecks as B
from validation.matching import NativeExpressionChecks as C


def fixture_scenario():
    return B.read_scenario({
        'format':B.SCHEMA,'basis_hypothesis':'complex-linear-unverified-source-components',
        'physical_coupling_dictionary_certified':False,
        'hierarchical_threshold_matching_certified':False,
        'matchete_from_rgbeta':{name:{'real':-1.,'imag':0.}
                                for name in ('y1','y2','extra_yukawa','lambdaT3','extra_quartic')},
        'extra_quartic_relative_phase_radians':[0.,math.pi],
        'endpoint_buffer':1.5,'seed_factor':0.3,'n_save':5,
    })


def synthetic_uv(model:str, *,extra_zero:bool=False):
    extra=B.UV.EXTRAS[model];rg=B.EXTRA_QUARTIC[model][1]
    y1=np.array([[.004,.002,-.001],[.001,.002,.003],[.002,-.001,.006]],complex)
    y2=np.array([[.003,-.001,.001],[.001,.004,.002],[.002,.002,.003]],complex)
    u={
        'MF':np.array([[1.3e5,2e3,0],[0,1.65e5,3e3],[0,0,2.1e5]],complex),
        'mS1Sq':float(1.3e4**2),'mS2Sq':float(1.5e4**2),
        'y1':y1,'y2':y2,'lambdaT3':complex(.001,.0002),
        rg:complex(.0005,-.0001),
        'ye':np.diag([2.9e-6,.0006,.01]).astype(complex),
        extra:np.zeros((3,3),complex) if extra_zero else .12*y1*(1+.2j),
    }
    return u


def self_test()->None:
    B.t3rgassistedextendedc5__self_test()
    scenario=fixture_scenario()
    for model in B.EXTRA_QUARTIC:
        a=synthetic_uv(model)
        b=synthetic_uv(model,extra_zero=True)
        converted=B.to_matchete_inputs(model,a,scenario)
        assert converted['parameters'][B.EXTRA_QUARTIC[model][0]]['real'] != []
        basis=B.vectorlike_basis(a['MF'])
        assert basis.residual<1e-12
        assert np.allclose(basis.left.conj().T@a['MF']@basis.right,np.diag(basis.masses))
        # Independent formula regression only. The two evaluators have
        # different provenance contracts; a Matchete-only object is constructed
        # here expressly for algebra comparison, not for live RGBeta transport.
        old=dict(converted,basis_declaration='explicit-matchete-source-couplings-no-rgbeta-transport')
        reference=C.evaluate_conditional_c5(model,old)
        hypothetical=B.evaluate_hypothetically_transported_c5(model,converted)
        assert np.allclose(B.from_json(reference['C5_total_gev_inverse']),
                           B.from_json(hypothetical['C5_total_gev_inverse']),rtol=2e-12,atol=1e-30)
        output=B.compare_solution(model,a,b,scenario,1e6)
        assert output['n_phases']==2
        rows=output['scenarios']
        assert abs(rows[0]['extra_relative_phase_radians'])<1e-9
        for row in rows:
            masses=row['conditional_observables']['masses_ev']
            assert len(masses)==3 and all(np.isfinite(masses))
            assert row['frobenius_C5_total_gev_inverse']>0
            assert row['frobenius_C5_extra_gev_inverse']>0
        assert abs(rows[0]['frobenius_C5_total_gev_inverse'] -
                   rows[1]['frobenius_C5_total_gev_inverse'])>1e-24
        # Turning off extra coupling suppresses the direct term exactly.
        z=B.to_matchete_inputs(model,b,scenario)
        direct=B.evaluate_hypothetically_transported_c5(model,z)['C5_extra_gev_inverse']
        assert np.max(np.abs(B.from_json(direct)))==0.
    with tempfile.TemporaryDirectory() as t:
        root=Path(t)
        for model in B.EXTRA_QUARTIC:
            _,rg=B.EXTRA_QUARTIC[model]
            alpha=B.UV.SPECS[model][3]
            src=root/'RGE/general/generated'/f'{model[0]}_{alpha:+d}_extra_quartics.wl'
            src.parent.mkdir(parents=True,exist_ok=True)
            fields='{Bar @ H, Bar @ H, S1, S2}' if alpha==0 else '{Bar @ H, Bar @ H, Bar @ S1, Bar @ S2}'
            src.write_text(f'AddQuartic[{rg},\n  {fields},\n GroupInvariant -> (1 &),\n SelfConjugate -> False];')
            payload={'report_betas':{key:'x' for key in ('y1','y2',B.UV.EXTRAS[model],
                           'MF','mS1Sq','mS2Sq','lambdaT3',rg)}}
            result=B.check_rgbeta_quartic(model,root,payload)
            assert result['rgbeta_name']==rg
            src.write_text(src.read_text().replace('Bar @ H, Bar @ H','H, Bar @ H'))
            try:B.check_rgbeta_quartic(model,root,payload)
            except ValueError:pass
            else:raise AssertionError('Wrong RGBeta monomial accepted')
    # End-to-end orchestration with the REAL SciPy solver but a zero-beta
    # fake payload. No synthetic result is confused with the native exports.
    real_integrate=B.UV.integrate
    with tempfile.TemporaryDirectory() as t:
        root=Path(t)
        model='A_p0'
        _,rgb=B.EXTRA_QUARTIC[model]
        path=root/'RGE/general/generated/A_+0_extra_quartics.wl'
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_text(f'AddQuartic[{rgb}, {{Bar @ H, Bar @ H, S1, S2}}, '
                        'GroupInvariant -> (1 &), SelfConjugate -> False];')
        state=synthetic_uv(model)
        payload={'report_betas':{k:'synthetic_unused' for k in state}}
        def fake_integrate(source,initial,start,end,*,n_save,**kwargs):
            return real_integrate(source,initial,start,end,n_save=n_save,
                                  evaluator=lambda eq,st: {name:0*st[name] for name in eq})
        evidence={'status':'ExactNativeOneStepOrderedCoefficientReduced',
                  'exact_reduction_of_all_three_sectors_after_identification':True,
                  'source_sha256':{'full_C5':'synthetic_fake'}}
        with patch.object(B.C5,'verify_model',return_value=evidence), \
             patch.object(B.UV,'load_case',return_value=(payload,{})), \
             patch.object(B.UV,'prepare_state',return_value=state), \
             patch.object(B.UV,'endpoint_for',return_value=(1e6,4e5)), \
             patch.object(B.UV,'integrate',side_effect=fake_integrate):
            outcome=B.run_model(model,scenario,root=root)
            assert outcome['status']==B.STATUS
            assert outcome['uv_rhs_evaluations']>0
            assert outcome['uv_control_rhs_evaluations']>0
            assert outcome['phase_scan']['n_phases']==2
            assert outcome['absolute_physical_matchete_rgbeta_dictionary_certified'] is False
            assert outcome['sequential_threshold_matching_performed'] is False
    try:B.validate_endpoint('A_p0',synthetic_uv('A_p0'),1e5)
    except ValueError:pass
    else:raise AssertionError('Premature heavy threshold crossing accepted')
    print('PASS: six-model synthetic UV-to-one-step C5, SVD, phase branches, controls and source-monomial tamper')
    print('SYNTHETIC ONLY: native coupling sign/phase dictionary and hierarchical matching remain uncertified')



import unittest

class rg_assisted_extended_c5_RegressionTests(unittest.TestCase):
    def test_regression(self):
        self_test()

# Cached scalar wilson

"""Fast hermetic tests for candidate tensor insertion and Wilson pair mixing.

Run: python -B -m unittest tests.integration.test_synthetic
No fitted model files or Wolfram installation required.
"""



import numpy as np
from scipy.integrate import solve_ivp

from validation.rge.quartic_beta_reference import CandidateQuarticContext
from validation.rge.quartic_beta_reference import _put_hhss
from validation.rge.quartic_beta_reference import t3_coupled_quartic_context_symmetry_residual as symmetry_residual


def run():
    h = np.zeros((4, 4, 8, 8))
    h[2, 2, 0, 0] = 0.40
    full = np.zeros((12,) * 4)
    full[4, 4, 4, 4] = 0.7
    full[5, 5, 5, 5] = -0.3
    column = np.zeros_like(full)
    column[4, 4, 4, 4] = 0.6
    c = CandidateQuarticContext(
        'A_-4', {'g': 0.15}, (('g','real'),), full,
        np.stack([column]), {}, 'synthetic',
    )
    s0 = {'g':0.15}
    s1 = {'g':0.83}
    q0 = c.tensor(s0, h)
    q1 = c.tensor(s1, h)
    assert abs(q1[4,4,4,4] - q0[4,4,4,4] - .6 * (.83-.15)) < 1e-12
    assert q1[2,2,4,4] == h[2,2,0,0]
    assert q1[4,4,2,2] == h[2,2,0,0]
    assert abs(q1[5,5,5,5] + .3) < 1e-12
    assert symmetry_residual(q1) < 1e-15
    assert c.number_of_calls == 2

    # Real symmetric quartic mixes scalar Wilson sectors via
    # beta_ijab[scalar_pair] = lambda_abcd C_ijcd.  A full tensor changes
    # C_SS self-running even when the LLSS->LLHH portal is unchanged.
    # Reduce the source to (C_HH, C_SS) = (H, S), and evolve downward.
    t0, t1 = np.log(1e5), np.log(1e3)
    loop = 1 / (16 * np.pi**2)
    def solve(self_quartic):
        def rhs(_, vec):
            hcoef, scoef = vec
            return [loop*.4*scoef, loop*(.4*hcoef+self_quartic*scoef)]
        sol=solve_ivp(rhs,(t0,t1),[0.,1.],method='DOP853',rtol=1e-12,atol=1e-14)
        assert sol.success
        return sol.y[:,-1]
    old = solve(q0[4,4,4,4]); new=solve(q1[4,4,4,4])
    assert abs(new[1]-old[1]) > 1e-6
    assert abs(new[0]-old[0]) > 1e-8
    assert np.isfinite(new).all()
    print('PASS: cached 12^4 coupling dependence and exact HHSS override')
    print('PASS: non-HHSS scalar self-coupling changes coupled Wilson IVP at second order')



import unittest

class cached_scalar_wilson_RegressionTests(unittest.TestCase):
    def test_regression(self):
        run()
