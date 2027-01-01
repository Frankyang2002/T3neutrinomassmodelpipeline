"""Mixed wilson regression checks."""
from __future__ import annotations

# T3 bc coupled wilson

"""Numerical Wilson master and strict interface regression tests."""
from dataclasses import dataclass
from types import SimpleNamespace
import numpy as np
import pytest
import sympy as sp

from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import PAIRS
from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import flavor_pairs
from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import independent_tensor
from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import rhs_master
from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import interpolate_kernels
from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import integrate_coupled
from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import flavor_to_matrix
from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import _symmetric_lookup
from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import _sympy_expression_lambdas
from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import weinberg_projection
from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import matchete_from_rgbeta


def symseed():
    a,b,m=sp.symbols('y1 y2 MF')
    items={(1,1,5,5):sp.conjugate(a)**2/m,
           (2,2,7,7):sp.conjugate(b)**2/m,
           (1,2,5,7):2*sp.conjugate(a)*sp.conjugate(b)/m}
    for i,j,a,b in list(items):
        for ii,jj,aa,bb in ((j,i,a,b),(i,j,b,a),(j,i,b,a)):
            items[(ii,jj,aa,bb)]=items[(i,j,a,b)]
    return SimpleNamespace(nonzero_items=lambda:items.items())


def test_physical_flavor_matrices_symmetric():
    y1=np.arange(9).reshape(3,3)*(.03+.01j)
    y2=np.arange(9).reshape(3,3)*(.02-.005j)
    f=flavor_pairs(np.array([1500.,2000.,2700.]),y1,y2)
    assert f.shape==(3,6)
    assert np.allclose(flavor_to_matrix(f[1]),flavor_to_matrix(f[1]).T)


@pytest.mark.parametrize('bad',[[1,2],[1,-2,3],[1,2,float('nan')]])
def test_invalid_masses_rejected(bad):
    with pytest.raises(ValueError):flavor_pairs(np.asarray(bad),np.ones((3,3)),np.ones((3,3)))


def test_mixed_majorana_flavor_lift_uses_ordered_sum_not_average():
    """Regression: the previous cross-sector average halved the saved direct beta."""
    m=np.array([1600.0,2350.0,3100.0])
    y1=np.array([[.11+.04j,.02-.03j,.06+.01j],
                 [.03+.02j,.09+.01j,-.01+.03j],
                 [.02-.01j,.06+.03j,.07+.02j]])
    y2=np.array([[.07-.02j,.05+.02j,.03-.01j],
                 [-.01+.04j,.04+.05j,.08-.02j],
                 [.02+.02j,.01-.03j,.09+.01j]])
    f11,f12,f22=flavor_pairs(m,y1,y2)
    a=np.conjugate(y1);b=np.conjugate(y2)
    # This is exactly the two-orientation formula in the existing production
    # WeinbergFlavorMatching/RunT3DirectWilsonSequential full-flavor lift.
    expected_cross=(a/m[None,:])@b.T+(b/m[None,:])@a.T
    np.testing.assert_allclose(flavor_to_matrix(f12),expected_cross,rtol=1e-14,atol=1e-20)
    np.testing.assert_allclose(flavor_to_matrix(f11),(a/m[None,:])@a.T,rtol=1e-14,atol=1e-20)
    np.testing.assert_allclose(flavor_to_matrix(f22),(b/m[None,:])@b.T,rtol=1e-14,atol=1e-20)
    assert np.linalg.norm(f12)>0
    # Avoid a vacuous symmetrical-only check that would also pass an average.
    assert np.linalg.norm(flavor_to_matrix(f12)-expected_cross/2)>0.4*np.linalg.norm(expected_cross)


def test_cross_sector_tree_lift_matches_majorana_two_orientation_boundary():
    """The tree mixed symbol is lifted to F12, not F12/2."""
    m=np.array([1400.0,1900.0,2300.0])
    y1=np.array([[.01,.02,.03],[.04,.05,.06],[.07,.08,.09]],dtype=complex)
    y2=np.array([[.03,.02,.01],[.06,.05,.04],[.09,.08,.07]],dtype=complex)
    factors=flavor_pairs(m,y1,y2)
    y1s,y2s=sp.symbols('y1 y2')
    mf=sp.Symbol('MF',nonzero=True)
    mixed=sp.conjugate(y1s)*sp.conjugate(y2s)/mf
    terms={(1,2,5,7):mixed,(2,1,5,7):mixed,
           (1,2,7,5):mixed,(2,1,7,5):mixed}
    seed=SimpleNamespace(nonzero_items=lambda:terms.items())
    c=independent_tensor(seed,factors)
    expected=(np.conjugate(y1)/m[None,:])@np.conjugate(y2).T+ (np.conjugate(y2)/m[None,:])@np.conjugate(y1).T
    np.testing.assert_allclose(flavor_to_matrix(c[0,1,4,6,:]),expected,rtol=1e-14,atol=1e-20)


def test_seed_lift_and_mixed_symmetrization():
    f=np.array([[1,2,3,4,5,6],[2,3,4,5,6,7],[4,5,6,7,8,9]],dtype=complex)
    C=independent_tensor(symseed(),f)
    assert C.shape==(3,3,12,12,6)
    assert np.allclose(C[0,0,4,4,:],f[0])
    assert np.allclose(C[1,1,6,6,:],f[2])
    assert np.allclose(C[0,1,4,6,:],2*f[1])
    assert np.allclose(C,C.swapaxes(0,1))


def test_seed_lift_handles_matchete_nonzero_mass_symbol():
    # Production ScalarOnlyTensorAdapters._term_prefactor constructs
    # sp.Symbol("MF", nonzero=True), not the unassumed Symbol("MF").
    y1,y2=sp.symbols('y1 y2')
    mf=sp.Symbol('MF', nonzero=True)
    terms={(1,1,5,5):sp.I*sp.conjugate(y1)**2/(8*mf),
           (1,2,5,7):sp.conjugate(y1)*sp.conjugate(y2)/(3*mf)}
    for (i,j,a,b),x in list(terms.items()):
        for key in ((j,i,a,b),(i,j,b,a),(j,i,b,a)):
            terms[key]=x
    seed=SimpleNamespace(nonzero_items=lambda:terms.items())
    factors=np.asarray([[2,3,4,5,6,7],[8,9,10,11,12,13],[14,15,16,17,18,19]],dtype=complex)
    result=independent_tensor(seed,factors)
    np.testing.assert_allclose(result[0,0,4,4,:],1j*factors[0]/8)
    np.testing.assert_allclose(result[0,1,4,6,:],factors[1]/3)
    assert np.isfinite(result).all()


def test_seed_lift_rejects_ambiguous_mass_assumptions():
    y=sp.Symbol('y1')
    unassumed=sp.Symbol('MF')
    nonzero=sp.Symbol('MF',nonzero=True)
    expr=y*y*(1/unassumed+1/nonzero)
    seed=SimpleNamespace(nonzero_items=lambda:[((1,1,5,5),expr)])
    with pytest.raises(ValueError,match='ambiguous symbolic assumptions'):
        independent_tensor(seed,np.ones((3,6)))


def test_seed_lift_rejects_missing_symbols():
    seed=SimpleNamespace(nonzero_items=lambda:[((1,1,1,1),sp.Symbol('unknown')+1)])
    with pytest.raises(ValueError,match='unresolved'):independent_tensor(seed,np.ones((3,6)))


def fake_kernels(quartic=0.,gauge=0.,yukawa=0.,gamma=0.):
    q=np.zeros((12,12,12,12),dtype=complex)
    for a in range(12):q[a,a,a,a]=quartic
    sg=np.zeros_like(q)
    sg[0,0,0,0]=gauge
    y=np.zeros((3,3,12),dtype=complex)
    y[0,2,0]=yukawa;y[2,0,0]=yukawa
    gs=np.eye(12,dtype=complex)*gamma
    gf=np.eye(3,dtype=complex)*gamma
    return {'y':y,'quartic':q,'scalarg':sg,
            'mixed':np.zeros((3,3,12,12),dtype=complex),
            'gammas':gs,'gammaf':gf}


def test_zero_rhs_exact():
    c=np.ones((3,3,12,12,6),dtype=complex)*1e-8
    assert np.max(abs(rhs_master(c,fake_kernels())))==0


def test_scalar_pair_index_and_normalization():
    c=np.zeros((3,3,12,12,6),dtype=complex)
    c[0,0,0,0,0]=2.
    r=rhs_master(c,fake_kernels(quartic=3.))
    assert r[0,0,0,0,0]==6.
    rg=rhs_master(c,fake_kernels(gauge=4.))
    assert rg[0,0,0,0,0]==-8.


def test_gamma_scalar_and_fermion_permutations():
    c=np.zeros((3,3,12,12,6),dtype=complex)
    c[0,0,0,0,0]=2.
    r=rhs_master(c,fake_kernels(gamma=3.))
    assert r[0,0,0,0,0]==24.  # 2 scalar + 2 fermion gamma factors


def test_conjugate_coefficient_term_is_present():
    c=np.zeros((3,3,12,12,6),dtype=complex)
    c[2,2,0,0,0]=1+2j
    r=rhs_master(c,fake_kernels(yukawa=.2))
    # Nonzero generation into LL/eC channels from C* and Yukawa mixing.
    assert np.max(abs(r))>0


def test_source_basis_stays_symmetric_under_master():
    rng=np.random.default_rng(3)
    c=rng.normal(size=(3,3,12,12,2))+1j*rng.normal(size=(3,3,12,12,2))
    c=(c+c.swapaxes(0,1)+c.swapaxes(2,3)+c.swapaxes(0,1).swapaxes(2,3))/4
    r=rhs_master(c,fake_kernels(yukawa=.2,gamma=.3))
    assert np.allclose(r,r.swapaxes(0,1))
    assert np.allclose(r,r.swapaxes(2,3))


def test_quartic_lookup_is_fully_permutation_symmetric():
    a=_symmetric_lookup({(1,1,2,3):3+0j})
    assert a[0,0,1,2]==3 and a[2,0,1,0]==3
    assert np.count_nonzero(a)==12


def test_quartic_symbol_guard():
    with pytest.raises(ValueError,match='unmapped'):
        _sympy_expression_lambdas({(1,1,1,1):sp.Symbol('unknownNewCoupling')})


def test_analytic_projection_full_components():
    c=np.zeros((3,3,12,12,6),dtype=complex)
    template={(1,1,3,3):.5,(1,1,3,4):.25j,(1,1,4,4):-.5,
              (2,2,1,1):.5,(2,2,1,2):.25j,(2,2,2,2):-.5,
              (1,2,1,3):-.25,(1,2,1,4):-.25j,(1,2,2,3):-.25j}
    vals=np.arange(1,7,dtype=float)*(.005+.003j)
    for (i,j,a,b),factor in template.items():
        for ii,jj in ((i,j),(j,i)):
            for aa,bb in ((a,b),(b,a)):
                c[ii-1,jj-1,aa-1,bb-1,:]=factor*vals
    projected,res=weinberg_projection(c,template,np.array([0,1,2]))
    assert res<1e-12
    assert np.allclose(projected,vals)


def test_projection_refuses_non_weinberg_support():
    template={(1,1,3,3):.5,(1,1,3,4):.25j,(1,1,4,4):-.5,
              (2,2,1,1):.5,(2,2,1,2):.25j,(2,2,2,2):-.5,
              (1,2,1,3):-.25,(1,2,1,4):-.25j,(1,2,2,3):-.25j}
    c=np.zeros((3,3,12,12,6),dtype=complex)
    c[0,0,2,2,:]=1
    c[0,1,0,2,:]=2
    c[0,1,0,3,:]=3
    with pytest.raises(ValueError,match='not a pure Weinberg'):
        weinberg_projection(c,template,np.array([0,1,2]))


def test_interpolation_and_grid_range():
    t=np.exp(np.linspace(np.log(1e5),np.log(1e3),17))
    k=[fake_kernels(quartic=float(i)) for i in range(len(t))]
    middle=interpolate_kernels(np.log(t),k,(np.log(t[0])+np.log(t[1]))/2)
    assert np.isclose(middle['quartic'][0,0,0,0],.5)
    with pytest.raises(ValueError,match='outside EFT1'):
        interpolate_kernels(np.log(t),k,np.log(t[0])+1)


def test_closed_system_zero_coupling_identity():
    mu=np.geomspace(1e5,1e3,17)
    initial=np.zeros((3,3,12,12,1),dtype=complex);initial[0,0,0,0,0]=1e-11
    trajectory,sol=integrate_coupled(initial,mu,[fake_kernels() for _ in mu])
    assert sol.success
    assert np.allclose(trajectory[...,-1],initial,rtol=1e-9,atol=1e-20)


def test_stage29_matrix_inverse_is_not_assumed_diagonal():
    h={'format':'stage29-conditional-uv-quartic-handoff-v1',
       'physical_coupling_mapping_certified':False,
       'models':{'B_-1':{'blocks':[{'rgbeta_symbols':['lambdaT3GeneralQ110101I1','lambdaHHdagS1barS2barCross'],
               'matchete_symbols':['mat1','mat2'],
               'signed_map_exact':[['0','2*sqrt(3)/3'],['-1','-sqrt(3)/3']]}]}}}
    state=SimpleNamespace(extra={'lambdaT3GeneralQ110101I1':2*np.sqrt(3)/3},
                          baseline=SimpleNamespace(lambdaHHdagS1barS2barCross=-1-np.sqrt(3)/3))
    mapped=matchete_from_rgbeta('B_-1',h,state)
    assert np.isclose(mapped['mat1'],1) and np.isclose(mapped['mat2'],1)


def test_stage29_requires_unverified_status():
    h={'format':'stage29-conditional-uv-quartic-handoff-v1',
       'physical_coupling_mapping_certified':True,'models':{}}
    with pytest.raises(ValueError,match='certification changed'):
        matchete_from_rgbeta('B_-1',h,None)


def test_context_source_paths_if_repo_present():
    from pathlib import Path
    root=Path(__file__).resolve().parents[2]
    f=root/'output/general_t3_stage22/matchete_tensors.json'
    if not f.is_file():pytest.skip('full public repository not available in isolated container')
    import json
    from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import extra_matchete_templates
    data=json.loads(f.read_text(encoding='utf-8'))
    for model in ('B_-1','C_-1'):
        templates=extra_matchete_templates(data,model)
        assert len(templates)==7


def brute_component(C,k,i,j,a,b,f):
    """Independent index-loop transcription of the project's seven equations."""
    y=k['y'];quartic=k['quartic'];sg=k['scalarg'];mixed=k['mixed']
    gs=k['gammas'];gf=k['gammaf'];n=3;s=12
    v=0j
    for kk in range(n):
        for ll in range(n):
            for d in range(s):
                v+=y[i,j,d]*np.conj(y[kk,ll,d])*C[kk,ll,a,b,f]
                v+=(2*y[i,ll,d]*y[j,kk,d]+y[i,j,d]*y[kk,ll,d])*np.conj(C[kk,ll,a,b,f])
    for aa,bb in ((a,b),(b,a)):
        for c in range(s):
            for d in range(s):
                v+=.5*(quartic[aa,bb,c,d]-sg[aa,bb,c,d])*C[i,j,c,d,f]
    for aa,bb in ((a,b),(b,a)):
        for ii,jj in ((i,j),(j,i)):
            for ll in range(n):
                for c in range(s):
                    v+=mixed[jj,ll,bb,c]*C[ii,ll,aa,c,f]
    for aa,bb,ii,jj in ((a,b,i,j),(b,a,j,i)):
        for kk in range(n):
            for ll in range(n):
                for c in range(s):
                    v+=y[jj,ll,aa]*y[ii,kk,c]*C[ll,kk,bb,c,f]
    for aa,bb in ((a,b),(b,a)):
        for d in range(s):v+=gs[bb,d]*C[i,j,aa,d,f]
    for ii,jj in ((i,j),(j,i)):
        for kk in range(n):v+=gf[jj,kk]*C[ii,kk,a,b,f]
    return v


@pytest.mark.parametrize('a,b,i,j',[(0,0,0,0),(0,1,0,1),(1,2,1,2)])
def test_seven_term_numeric_contractions_against_explicit_index_loops(a,b,i,j):
    rng=np.random.default_rng(34)
    C=(rng.normal(size=(3,3,12,12,1))+1j*rng.normal(size=(3,3,12,12,1)))*1e-5
    C=(C+C.swapaxes(0,1)+C.swapaxes(2,3)+C.swapaxes(0,1).swapaxes(2,3))/4
    y=(rng.normal(size=(3,3,12))+1j*rng.normal(size=(3,3,12)))*.05
    y=(y+y.swapaxes(0,1))/2
    s=(rng.normal(size=(12,12,12,12))*.001)
    s=(s+s.swapaxes(0,1)+s.swapaxes(2,3)+s.swapaxes(0,1).swapaxes(2,3))/4
    gamma_s=np.diag(rng.normal(size=12)*.1)
    gamma_f=np.diag(rng.normal(size=3)*.1)
    mixed=(rng.normal(size=(3,3,12,12))+1j*rng.normal(size=(3,3,12,12)))*.02
    k={'y':y,'quartic':s,'scalarg':s*.3,'mixed':mixed,
       'gammas':gamma_s,'gammaf':gamma_f}
    expected=brute_component(C,k,i,j,a,b,0)
    got=rhs_master(C,k)[i,j,a,b,0]
    assert np.isclose(expected,got,rtol=1e-11,atol=2e-16)

# T3 bc extra wilson sequential

"""Regression/contract tests for the B/C selected extra Wilson source batch."""

from copy import deepcopy
import json
from pathlib import Path
from types import ModuleType, SimpleNamespace
import sys

import numpy as np
import pytest
import sympy as sp

from validation.rge.wilson import GeneralT3ExtraWilsonTransport as new
TEMPLATE = {(1,3):-sp.Rational(1,4),(1,4):-sp.I/4,
            (2,3):-sp.I/4,(2,4):sp.Rational(1,4)}


def source_fixture(model='B_-1'):
    stage = new.STAGE_NAMES[model]
    f = sp.Symbol('MF')
    lam1,lam2 = sp.symbols('lambdaHHdagS1barS1bar lambdaHHdagS2S2')
    y1,y2 = sp.symbols('y1 y2')
    factor=sp.Integer(2) if model=='B_-1' else 2*sp.sqrt(3)/3
    beta=factor*(sp.conjugate(lam1)*sp.conjugate(y1)**2+
                 sp.conjugate(lam2)*sp.conjugate(y2)**2)/f
    stage17={
        'model':stage,'status':'ExtraEFT1ScalarPairMixingDerived',
        'source_convention':'lambda_Matchete=-lambda_RGBeta, same named scalar field basis',
        'full_eft1_wilson_running_implemented':False,
        'nonzero_weinberg_real_components':4,
        'components':[{'higgs_real_indices':list(pair),
                       'beta_16pi2_expression':sp.sstr(beta*v)}
                      for pair,v in TEMPLATE.items()],
    }
    cert={'status':'FullExtraWeinbergTensorProjectionVerified',
          'model':stage,'independent_components_verified':30,
          'mixed_components_matched_to_stage17':4,
          'all_component_residuals_zero':True,
          'beta_kappa_16pi2_expression':sp.sstr(beta)}
    norm={'status':'ProductionDirectC5NormalizationVerified',
          'direct_running_log_coefficient_equals_beta_kappa':True,
          'beta_kappa_16pi2':'4*lambdaT3*conjugate(y1)*conjugate(y2)/(3*MF)'}
    stage19={'model':stage,'status':'SelectedExtraWeinbergSourceTransported',
             'full_coupled_eft1_wilson_evolution_implemented':False,
             'finite_scalar_matching_implemented':False,'complete_two_loop_result':False,
             'projection_certificate':cert,'normalization_certificate':norm}
    seed={'Level':1,'IntegratedFields':['F'],'ActiveHeavyFields':['S1','S2']}
    wilson={'status':'Success'}; matched={'status':'Success'}
    return stage17,stage19,seed,wilson,matched


@pytest.fixture
def projection_stubs(monkeypatch):
    from validation.rge.wilson import GeneralT3ExtraWilsonTransport as mod
    monkeypatch.setattr(mod, '_analytic_mixed_template',
                        lambda: {key:complex(v) for key,v in TEMPLATE.items()})
    monkeypatch.setattr(mod, 'verify_production_c5_normalization', lambda wilson,match: {
       'status':'ProductionDirectC5NormalizationVerified',
       'beta_kappa_16pi2':'4*lambdaT3*conjugate(y1)*conjugate(y2)/(3*MF)'})
    return mod


@pytest.mark.parametrize('model',['B_-1','C_-1'])
def test_exact_saved_stage17_matches_saved_stage19_and_current_normalization(projection_stubs,model):
    stage17,stage19,seed,rge,match=source_fixture(model)
    cert,norm=new.certify_saved_selected_source(model,stage17,stage19,seed,rge,match)
    assert cert['independent_components_verified']==30
    assert norm['status']=='ProductionDirectC5NormalizationVerified'


@pytest.mark.parametrize('pair',[(1,3),(1,4),(2,3),(2,4)])
def test_tampered_stage17_component_fails_closed(projection_stubs,pair):
    s,h,seed,rge,match=source_fixture()
    row=next(x for x in s['components'] if x['higgs_real_indices']==list(pair))
    row['beta_16pi2_expression']='2*('+row['beta_16pi2_expression']+')'
    with pytest.raises(ValueError,match='differs from certified full tensor'):
        new.certify_saved_selected_source('B_-1',s,h,seed,rge,match)


def test_duplicate_higgs_support_rejected(projection_stubs):
    s,h,seed,rge,match=source_fixture()
    s['components'][1]['higgs_real_indices']=[1,3]
    with pytest.raises(ValueError,match='Stage17 Higgs-real tensor support|repeated'):
        new.certify_saved_selected_source('B_-1',s,h,seed,rge,match)


def test_missing_full_tensor_certificate_rejected(projection_stubs):
    s,h,seed,rge,match=source_fixture()
    h['projection_certificate']['independent_components_verified']=4
    with pytest.raises(ValueError,match=r'full SU\(2\) projection certificate'):
        new.certify_saved_selected_source('B_-1',s,h,seed,rge,match)


def test_changed_source_convention_rejected(projection_stubs):
    s,h,seed,rge,match=source_fixture()
    s['source_convention']='different sign'
    with pytest.raises(ValueError,match='Stage17 scalar-pair source'):
        new.certify_saved_selected_source('B_-1',s,h,seed,rge,match)


def test_saved_direct_normalization_mismatch_rejected(projection_stubs):
    s,h,seed,rge,match=source_fixture()
    h['normalization_certificate']['beta_kappa_16pi2']='3*lambdaT3*conjugate(y1)*conjugate(y2)/MF'
    with pytest.raises(ValueError,match='direct normalization do not agree'):
        new.certify_saved_selected_source('B_-1',s,h,seed,rge,match)


def test_historical_stage19_completeness_guard(projection_stubs):
    s,h,seed,rge,match=source_fixture()
    h['complete_two_loop_result']=True
    with pytest.raises(ValueError,match='Stage19 source status'):
        new.certify_saved_selected_source('B_-1',s,h,seed,rge,match)


def test_source_paths_are_BC_only():
    assert new.sources('B_-1')['stage17'].as_posix().endswith('/B_m1_extra_eft1_scalar_pair_beta.json')
    assert new.sources('C_-1')['seed'].as_posix().endswith('T3_C_alpha_m1/data/eft1_after_F_wilson_seed.json')
    with pytest.raises(ValueError,match='only B_-1'):
        new.sources('A_+0')


def test_frozen_selected_source_has_negative_log_sign(monkeypatch):
    from validation.rge.wilson import GeneralT3ExtraWilsonTransport as trans
    from validation.rge.wilson import GeneralT3ExtraWilsonTransport as proj
    class Comp:
        def __init__(self,key):self.higgs_pair=key
        def evaluate(self,l2,l1,f1,f2):return complex(TEMPLATE[self.higgs_pair])*(2*(np.conj(l1)*f1+np.conj(l2)*f2))
    monkeypatch.setattr(trans,'compile_stage17_sources',lambda *a,**k:tuple(Comp(key) for key in TEMPLATE))
    monkeypatch.setattr(trans,'frozen_seed_flavor_contractions',lambda m,a,b:(a,a))
    monkeypatch.setattr(proj,'_analytic_mixed_template',lambda:{k:complex(v) for k,v in TEMPLATE.items()},raising=False)
    view=new.EFT1TrajectoryView(np.array([1e5,1e3]),(SimpleNamespace(
        lambdaHHdagS2S2=.03,lambdaHHdagS1barS1bar=.02),None))
    a=np.eye(3,dtype=complex)
    got=new.frozen_selected_source('B_-1',{}, {},{},view,np.array([2e5]*3),a,a)
    expected=2*(.02+.03)*np.log(1e3/1e5)/new.LOOP_FACTOR*a
    assert np.allclose(got,expected,rtol=1e-13,atol=1e-17)
    assert np.diag(got).real.max()<0


def test_frozen_selected_source_vanishes_at_zero_portal(monkeypatch):
    from validation.rge.wilson import GeneralT3ExtraWilsonTransport as trans
    from validation.rge.wilson import GeneralT3ExtraWilsonTransport as proj
    class Comp:
        def __init__(self,key):self.higgs_pair=key
        def evaluate(self,l2,l1,f1,f2):return complex(TEMPLATE[self.higgs_pair])*(l1*f1+l2*f2)
    monkeypatch.setattr(trans,'compile_stage17_sources',lambda *a,**k:tuple(Comp(k) for k in TEMPLATE))
    monkeypatch.setattr(trans,'frozen_seed_flavor_contractions',lambda m,a,b:(a,a))
    monkeypatch.setattr(proj,'_analytic_mixed_template',lambda:{k:complex(v) for k,v in TEMPLATE.items()},raising=False)
    view=new.EFT1TrajectoryView(np.array([1e5,1e3]),(SimpleNamespace(
        lambdaHHdagS2S2=0,lambdaHHdagS1barS1bar=0),None))
    assert np.linalg.norm(new.frozen_selected_source('B_-1',{},{},{},view,
                         np.ones(3),np.eye(3),np.eye(3)))==0






def test_trajectory_view_exposes_saved_states():
    fake=(SimpleNamespace(mu_gev=1e5),SimpleNamespace(mu_gev=1e3))
    x=new.EFT1TrajectoryView(np.array([1e5,1e3]),fake)
    assert x.state_at_index(1).mu_gev==1e3


@pytest.mark.parametrize('model',['B_-1','C_-1'])
def test_repository_source_artifacts_if_present(model):
    """Source-level verification is performed against local checkout when present."""
    ps=new.sources(model)
    if any(not ps[k].is_file() for k in ('stage17','stage19','seed','wilson_rge','matching')):
        pytest.skip('full repository source artifacts not present in isolated environment')
    from validation.rge.wilson.GeneralT3ExtraWilsonTransport import (
        verify_production_c5_normalization,)
    objects={key:json.loads(ps[key].read_text(encoding='utf-8-sig'))
             for key in ('stage17','stage19','seed','wilson_rge','matching')}
    cert,norm=new.certify_saved_selected_source(model,
        objects['stage17'],objects['stage19'],objects['seed'],
        objects['wilson_rge'],objects['matching'])
    assert cert['independent_components_verified']==30
    assert norm['status']=='ProductionDirectC5NormalizationVerified'












