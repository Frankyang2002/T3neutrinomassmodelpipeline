"""Mixed matching regression checks."""
from __future__ import annotations

# T3 bc matching conventions

"""Offline arithmetic, signed-map, data-provenance and output-isolation tests."""

import copy
import json
from pathlib import Path

import numpy as np
import pytest

from validation.matching.scalar import bc_mass_checks as m



def evidence(*,wrong_sign=False, certified=False):
    blocks=[]
    for model in m.MODELS:
        for i,(rgb,mat) in enumerate(m.DIRECT.items()):
            blocks.append({'model':model,'block':('020020','020200')[i],
                           'rgbeta_couplings':[rgb], 'matchete_couplings':[mat],
                           'r_in_m':[['1']],
                           'lambda_rgbeta_from_lambda_matchete_if_assumptions_hold':
                              [['1' if wrong_sign else '-1']],
                           'assumed_relative_potential_sign':'-1',
                           'component_prefactor_one_ordered_orientation':'1/4',
                           'geometry_class':'DirectGeometryCandidate',
                           'physical_mapping_certified':False})
    p23={'format':'stage23-exact-source-prefactors-conditional-signed-maps-v1',
         'source_prefactors_verified':True, 'global_su2_component_basis_verified':False,
         'signed_physical_coupling_map_certified':certified,
         'totals':{'slots':50,'blocks':46},'blocks':blocks}
    p26={'format':'stage26-conditional-quartic-action-polynomials-v1',
         'source_relative_action_sign_supported':True,
         'signed_polynomial_identity_conditional_verified':True,
         'physical_coupling_mapping_certified':False,
         'models_checked':16,'slots_checked':50}
    return p23,p26


def make_scene(m1=1.3e6,m2=1e6,mu=0,lam=.1,qr=.01, name='general_quartics'):
    return {'scenario':name,
            'eft1_end':{'mu_gev':1e3,'mS1Sq_gev2':m1,'mS2Sq_gev2':m2,
                        'quadratic_mu2_gev2':m.complex_json(mu),
                        'lambdaT3':m.complex_json(lam),
                        'reused_quartics':{k:m.complex_json(qr) for k in m.DIRECT}}}


def mock_eval(scene,quartics,*,sign,unmixed):
    # Symmetric, nonlinear test function with mass, mixing, quartic and cross terms.
    q=sum(sign*complex(v) for v in quartics.values())
    mix=0 if unmixed else scene['mu']/1e6
    dmass=(scene['m1']-1.3e6)/1e6
    c=(1+dmass+scene['lambdaT3']*.1+mix+q+3*q*mix)
    return np.array([[c,.1*c,0],[.1*c,2*c,0],[0,0,.5*c]],dtype=complex)


def test_map_both_direct_BC():
    a,b=evidence()
    result=m.check_convention_evidence(a,b,models=m.MODELS)
    assert set(result['direct_blocks'])==set(m.MODELS)
    assert result['physical_mapping_certified'] is False
    assert all(block['matchete_from_rgbeta_conditional']=='-1'
               for model in result['direct_blocks'].values() for block in model.values())


def test_map_wrong_sign_rejected():
    a,b=evidence(wrong_sign=True)
    with pytest.raises(ValueError,match='conditional geometry/sign'):
        m.check_convention_evidence(a,b,models=('B_-1',))


def test_map_certification_drift_rejected():
    a,b=evidence(certified=True)
    with pytest.raises(ValueError,match='Stage23'):
        m.check_convention_evidence(a,b,models=('B_-1',))


def test_map_wrong_orientation_rejected():
    a,b=evidence()
    a['blocks'][0]['r_in_m']=[['-1']]
    with pytest.raises(ValueError,match='conditional geometry/sign'):
        m.check_convention_evidence(a,b,models=('B_-1',))


def test_map_missing_coupling_rejected():
    a,b=evidence()
    a['blocks']=a['blocks'][1:]
    with pytest.raises(ValueError,match='missing/ambiguous'):
        m.check_convention_evidence(a,b,models=('B_-1',))


def test_map_block_duplicate_rejected():
    a,b=evidence()
    a['blocks'].append(copy.deepcopy(a['blocks'][0]))
    with pytest.raises(ValueError,match='missing/ambiguous'):
        m.check_convention_evidence(a,b,models=('B_-1',))


def test_map_stage26_sign_drift_rejected():
    a,b=evidence()
    b['source_relative_action_sign_supported']=False
    with pytest.raises(ValueError,match='Stage26'):
        m.check_convention_evidence(a,b,models=('B_-1',))


def test_map_stage26_physical_cert_drift_rejected():
    a,b=evidence()
    b['physical_coupling_mapping_certified']=True
    with pytest.raises(ValueError,match='Stage26'):
        m.check_convention_evidence(a,b,models=('C_-1',))


def test_zero_matrix_rejected():
    with pytest.raises(ValueError,match='zero'):
        m.relative(np.zeros((3,3)), np.eye(3))


def test_decomposition_exact_closure_and_interference():
    z=make_scene(name='restricted_zero',qr=0)
    q=make_scene(m1=1.31e6,mu=1e4,qr=.02)
    e0=m.endpoint(z);e1=m.endpoint(q)
    no={k:0j for k in m.DIRECT}
    a=mock_eval(e0,no,sign=+1,unmixed=True)
    b=mock_eval(e1,no,sign=+1,unmixed=True)
    c=mock_eval(e1,no,sign=+1,unmixed=False)
    d=mock_eval(e1,e1['quartics'],sign=+1,unmixed=True)
    e=mock_eval(e1,e1['quartics'],sign=+1,unmixed=False)
    out=m.decompose_effects(a,b,c,d,e)
    assert out['telescoping_residual_relative']<1e-12
    assert out['relative_mixing_at_zero_direct_quartics']>0
    assert out['relative_quartic_mass_mixing_interference']>0
    assert out['relative_total']>0
    assert out['relative_terms_are_norms_not_additive'] is True


def test_decomposition_nonsymmetric_rejected():
    x=np.eye(3,dtype=complex)
    broken=x.copy();broken[0,1]=.1
    with pytest.raises(ValueError,match='symmetric'):
        m.decompose_effects(x,broken,x,x,x)


def test_endpoints_preserve_mixed_mass():
    scene=make_scene(mu=10000+20000j)
    e=m.endpoint(scene)
    assert e['mu']==10000+20000j
    assert e['quartics']['lambdaHHdagS2S2']==.01


def test_endpoints_bad_scale_rejected():
    scene=make_scene()
    scene['eft1_end']['mu_gev']=100
    with pytest.raises(ValueError,match='1 TeV'):
        m.endpoint(scene)


def test_model_output_nonzero_mixing_and_minus_map():
    zero=make_scene(qr=0,name='restricted_zero')
    quartic=make_scene(mu=20500,m1=1.301e6,qr=.02)
    source={'chi2':1,'fit_accepted':True,'uv_on':False}
    report={'scenarios':{'restricted_zero':zero,'general_quartics':quartic}}
    result=m.model_output('B_-1',report,source,mock_eval)
    assert result['general_endpoint_mu2_over_min_m2']>0
    assert result['mappings']['identity_prior_preview']['effects']['relative_total']!=\
           result['mappings']['stage23_conditional_minus']['effects']['relative_total']
    assert result['physical_mixed_C5_certified'] is False
    assert result['sequential_eft1_general_C5_performed'] is False


def test_model_output_previous_preview_crosscheck():
    zero=make_scene(qr=0,name='restricted_zero')
    quartic=make_scene(mu=100,m1=1.3e6,qr=.01)
    source={'chi2':1,'fit_accepted':True,'uv_on':False}
    report={'scenarios':{'restricted_zero':zero,'general_quartics':quartic},
            'C5_preview':{'epsilon_C5_frobenius_uncertified':0.777}}
    with pytest.raises(ValueError,match='did not reproduce'):
        m.model_output('C_-1',report,source,mock_eval)


def test_model_output_rejects_nonzero_reference_mixing():
    zero=make_scene(qr=0,mu=1,name='restricted_zero')
    quartic=make_scene(mu=100,m1=1.3e6,qr=.01)
    source={'chi2':1,'fit_accepted':True,'uv_on':False}
    with pytest.raises(ValueError,match='restricted mixed'):
        m.model_output('B_-1',{'scenarios':{'restricted_zero':zero,
                                     'general_quartics':quartic}},source,mock_eval)


def test_model_output_optional_input_mixing():
    zero=make_scene(qr=0,name='restricted_zero')
    quartic=make_scene(mu=100,qr=.01)
    explicit=make_scene(mu=10000,qr=.01,name='general_quartics_and_mixing')
    source={'chi2':1,'fit_accepted':True,'uv_on':False}
    result=m.model_output('C_-1',{'scenarios':{'restricted_zero':zero,
                    'general_quartics':quartic}},source,mock_eval,mixing_scenario=explicit)
    assert result['explicit_mixing_scenario']['mapping_results'][
        'stage23_conditional_minus']['relative_change_from_quartic_only_endpoint']>0


def test_new_run_ids_only(tmp_path):
    dest=m.check_output('small_uv_running_5e-9','clean_v1',root=tmp_path)
    dest.mkdir(parents=True)
    with pytest.raises(ValueError,match='already exists'):
        m.check_output('small_uv_running_5e-9','clean_v1',root=tmp_path)
    with pytest.raises(ValueError,match='run ID'):
        m.check_output('small_uv_running_5e-9','../unsafe',root=tmp_path)


def test_run_id_path_stays_in_general_scalar(tmp_path):
    p=m.pilot_path('small_uv_frozen_5e-9','saved_v1','B_-1',root=tmp_path)
    assert p==tmp_path/'output/studies/general_scalar_extended/small_uv_frozen_5e-9/saved_v1/B_m1_paired_pilot.json'


def test_summary_only_reports_conditional():
    zero=make_scene(qr=0,name='restricted_zero')
    quartic=make_scene(mu=100,qr=.01)
    result=m.model_output('B_-1',{'scenarios':{'restricted_zero':zero,
                    'general_quartics':quartic}},
                    {'chi2':11,'fit_accepted':False,'uv_on':False},mock_eval)
    s=m.format_summary('large_uv_frozen_0p5','new',{'B_-1':result},mixed_run=False)
    assert 'Not a physical' in s
    assert 'NO' in s
    assert 'conditional' in s.lower()


def test_mass_matrix_json_roundtrip():
    z=np.eye(3,dtype=complex)+2j*np.eye(3,dtype=complex)
    p=m.matrix_json(z)
    assert np.allclose(np.asarray(p['real'])+1j*np.asarray(p['imag']),z)


def test_one_scale_eval_uses_actual_complex_mass_rotation(tmp_path, monkeypatch):
    """Numerical plumbing integration with a simple test expression, not Matchete physics."""
    import sys
    import types
    from types import SimpleNamespace

    top=types.ModuleType('Numerical')
    top.__path__=[]
    module=types.ModuleType('Numerical.matching.mass_basis.ScalarMassBasis')

    class FakeMassBasis:
        @staticmethod
        def build(model,m1,m2,mu):
            matrix=np.array([[m1,mu],[np.conjugate(mu),m2]],dtype=complex)
            eig,U=np.linalg.eigh(matrix)
            return SimpleNamespace(eigenvalues_sq=eig,U=U,degenerate=False)

    module.MixedDoubletMassBasis=FakeMassBasis
    cp=types.ModuleType('validation.matching.NativeCoefficients')
    cp.compile_coefficient=lambda expression:compile(expression,'<test symbolic>','eval')
    monkeypatch.setitem(sys.modules,'Numerical',top)
    monkeypatch.setitem(sys.modules,'Numerical.matching.mass_basis.ScalarMassBasis',module)
    monkeypatch.setitem(sys.modules,'validation.matching.NativeCoefficients',cp)
    coeff=tmp_path/'synthetic_coefficient.inputform.txt'
    coeff.write_text(
        'hbar*(y1a*y2b+y1b*y2a)*(lambdaT3 + '
        'lambdaT3ExtraQ020020I1 + lambdaT3ExtraQ020200I1 + '
        'T3MEU11*T3MEU22 + MSX/MSY)/MF',encoding='utf-8')
    y=np.eye(3,dtype=complex)
    monkeypatch.setattr(m,'historical_yukawa_fermion',lambda source:
                        (np.array([1e5,1.1e5,1.2e5]),y,y))
    ev=m.make_matchete_evaluator('B_-1',{},coeff)
    scene={'m1':1.3e6,'m2':1e6,'mu':1e4+2e4j,'lambdaT3':.1+0j}
    q={k:.01+0j for k in m.DIRECT}
    mixed_plus=ev(scene,q,sign=+1,unmixed=False)
    unmixed=ev(scene,q,sign=+1,unmixed=True)
    mixed_minus=ev(scene,q,sign=-1,unmixed=False)
    assert mixed_plus.shape==(3,3)
    assert np.isfinite(mixed_plus).all()
    assert np.linalg.norm(mixed_plus-unmixed)>0
    assert np.linalg.norm(mixed_plus-mixed_minus)>0
    assert np.allclose(mixed_plus,mixed_plus.T)

# T3 bc mass eigen yukawa c5 handoff

"""Fail-closed B/C mass-eigenstate Yukawa and saved one-scale C5 checks."""

import json
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from validation.matching.scalar import MassBasisValidation as gate


def matchete(model):
    return {'native_yukawa1_tensor':{
                'OldInvariantCount':1,'NewInvariantCount':1,
                'ExactTensorProjectionVerified':True,
                'NativeCG':'T3MENativeY1CG',
                'FermionSU2Dimension':1 if model=='B_-1' else 3,
                'OldToNewCGFactor':'1',
                'PhysicalCouplingMapCertified':False},
            'native_yukawa2_epsilon_tensor':{
                'OldInvariantCount':1,'NewInvariantCount':1,
                'ExactTensorProjectionVerified':True,
                'NativeCG':'T3MENativeY2CG',
                'FermionSU2Dimension':1 if model=='B_-1' else 3,
                'OldTimesEpsilonCGFactor':'-1' if model=='B_-1' else '1',
                'PhysicalCouplingMapCertified':False}}


def U_example():
    theta=0.16
    return np.array([[np.cos(theta),np.sin(theta)],
                     [-np.sin(theta),np.cos(theta)]],dtype=complex)


def test_yukawa_phase_b_vs_c():
    u=U_example()
    w_b=gate.yukawa_weights('B_-1',u,matchete('B_-1'))
    w_c=gate.yukawa_weights('C_-1',u,matchete('C_-1'))
    np.testing.assert_allclose(w_b['y1'],u[0],atol=1e-14)
    np.testing.assert_allclose(w_c['y1'],u[0],atol=1e-14)
    np.testing.assert_allclose(w_b['y2'],u[1],atol=1e-14)
    np.testing.assert_allclose(w_c['y2'],-u[1],atol=1e-14)
    assert w_b['y2_source_field_substitution_minus_sign']==-1
    assert w_c['y2_epsilon_CG_factor']==+1


@pytest.mark.parametrize('model',gate.MODELS)
def test_orthogonality_and_norm(model):
    u=U_example()
    w=gate.yukawa_weights(model,u,matchete(model))
    assert abs(np.vdot(w['y1'],w['y2']))<1e-14
    assert np.isclose(np.vdot(w['y1'],w['y1']),1)
    assert np.isclose(np.vdot(w['y2'],w['y2']),1)


def test_reject_wrong_epsilon_sign():
    doc=matchete('B_-1')
    doc['native_yukawa2_epsilon_tensor']['OldTimesEpsilonCGFactor']='1'
    with pytest.raises(ValueError,match='epsilon CG factor'):
        gate.yukawa_weights('B_-1',U_example(),doc)


def test_reject_not_verified_native_tensor():
    doc=matchete('C_-1')
    doc['native_yukawa1_tensor']['ExactTensorProjectionVerified']=False
    with pytest.raises(ValueError,match='projection unverified'):
        gate.yukawa_weights('C_-1',U_example(),doc)


def test_reject_wrong_fermion_representation():
    doc=matchete('B_-1')
    doc['native_yukawa1_tensor']['FermionSU2Dimension']=3
    with pytest.raises(ValueError,match='dimension changed'):
        gate.yukawa_weights('B_-1',U_example(),doc)


def test_reject_nonunitary_u():
    u=U_example();u[0,0]*=1.01
    with pytest.raises(ValueError,match='unitary'):
        gate.yukawa_weights('B_-1',u,matchete('B_-1'))


def endpoint_example(model='B_-1'):
    m0=np.array([[0.05,0.002,0],[0.002,0.01,0],[0,0,0.001]],dtype=complex)
    m1=m0+np.diag([0.005,0.004,0.0001])
    payload=lambda m:gate.pairing_matrix(m)
    return {'status':'ConditionalEFT1ScalarEndpointOneScaleC5NotPhysicalSequential',
            'model':model,'endpoint':'final',
            'physical_matchete_rgbeta_mapping_certified':False,
            'scalar_threshold_matching_performed':False,
            'sequential_EFT1_wilson_running_performed':False,
            'yukawas_evolved_with_candidate_scalar_background':False,
            'physical_neutrino_mass_prediction':False,
            'baseline_one_scale_mnu_ev':payload(m0),
            'candidate_one_scale_mnu_ev':payload(m1),
            'baseline_takagi_masses_ev_descending':np.linalg.svd(m0,compute_uv=False).tolist(),
            'candidate_takagi_masses_ev_descending':np.linalg.svd(m1,compute_uv=False).tolist(),
            'delta_mnu_frobenius_ev':float(np.linalg.norm(m1-m0)),
            'relative_delta_mnu_frobenius':float(np.linalg.norm(m1-m0)/np.linalg.norm(m0))}


def test_saved_candidate_one_scale_matrix_spectra():
    row=gate.check_one_scale(endpoint_example(),'B_-1')
    assert len(row['masses'])==3 and row['relative']>0


def test_reject_inconsistent_saved_spectrum():
    ep=endpoint_example();ep['candidate_takagi_masses_ev_descending'][1]*=1.1
    with pytest.raises(ValueError,match='Takagi mass spectrum mismatch'):
        gate.check_one_scale(ep,'B_-1')


def test_reject_wrong_saved_mnu_response():
    ep=endpoint_example();ep['relative_delta_mnu_frobenius']*=1.2
    with pytest.raises(ValueError,match='response norm mismatch'):
        gate.check_one_scale(ep,'B_-1')


def test_reject_false_physical_certification():
    ep=endpoint_example();ep['physical_neutrino_mass_prediction']=True
    with pytest.raises(ValueError,match='unexpectedly certified'):
        gate.check_one_scale(ep,'B_-1')


def cg_example():
    return {'format':'t3-bc-live-registered-cg-110101-cross-tool-identity-v1',
            'status':'LiveMatcheteRegisteredCGExactWithGatedRGBetaIdentityNoEFTMatching',
            'live_registered_matchete_components_compared':64,
            'signed_direct_and_conjugate_coefficients_compared':128,
            'live_matchete_registered_cg_component_identity_verified':True,
            'cross_tool_signed_component_identity_verified_in_exported_su2_basis':True,
            'physical_coupling_mapping_certified':False,
            'mass_basis_matching_certified':False,
            'sequential_eft_matching_certified':False,
            'direct_live_matchete_action_subtraction_performed':False,
            'models':[{'model':model,
                       'live_registered_components_equal_native_stage22_exact':32,
                       'live_matchete_registered_cg_direct_and_hc_coefficients_checked':64,
                       'exact_registered_component_disagreements':0} for model in gate.MODELS]}


def test_saved_live_quartic_gate():
    gate.check_live_cg(cg_example())


def test_reject_missing_live_quartic_component():
    row=cg_example();row['models'][0]['live_registered_components_equal_native_stage22_exact']=31
    with pytest.raises(ValueError,match='model check failed'):
        gate.check_live_cg(row)


def test_reject_claimed_live_matchete_action_subtraction():
    row=cg_example();row['direct_live_matchete_action_subtraction_performed']=True
    with pytest.raises(ValueError,match='overclaims certification'):
        gate.check_live_cg(row)


def test_complex_matrix_roundtrip():
    z=np.array([[1+2j,3-4j],[2j,-1j]])
    np.testing.assert_allclose(gate.complex_matrix(gate.pairing_matrix(z),'z'),z)


def test_reject_malformed_complex_pair():
    with pytest.raises(ValueError,match='missing complex pair'):
        gate.pair({'real':2},'z')


def test_no_overwrite_existing_run(tmp_path):
    # Even a valid in-memory report cannot reuse an existing output folder.
    # The live CG file is independently checked before any writing occurs.
    directory=tmp_path/'output/audits/t3_bc_matchete_registered_cg/bc_live_registered_cg_v1'
    directory.mkdir(parents=True)
    (directory/'summary.json').write_text(json.dumps(cg_example()))
    out=tmp_path/'existing';out.mkdir()
    with pytest.raises(ValueError):
        gate.run(tmp_path,out,(),recompute=False)


def test_only_existing_candidate_no_matching_flag():
    assert gate.runt3bcmasseigenyukawac5handoff__STATUS=='ExistingNativeYukawaMassBasisAndConditionalOneScaleC5Checked'
    # This stage must not claim a new physical prediction.
    assert 'Matching' not in gate.runt3bcmasseigenyukawac5handoff__STATUS


def test_full_readonly_handoff_synthetic_files(tmp_path, monkeypatch):
    """Exercise both files, U alignment, frozen flavour, and complete writer."""
    import types
    from hashlib import sha256
    from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis

    def write(p,data):
        p.parent.mkdir(parents=True,exist_ok=True)
        p.write_text(json.dumps(data),encoding='utf-8')
    input_paths={}
    for model in gate.MODELS:
        tag=model.replace('-','m')
        base=tmp_path/model
        input_paths[model]={k:base/f'{k}.json' for k in
              ('matchete','parameters','one_loop','endpoint','mass_basis','frozen','frozen_manifest')}
        input_paths[model]['one_loop_expression']=base/'source.txt'
        p=input_paths[model]
        b=MixedDoubletMassBasis.build(model,1.15e6,1.38e6,60000.)
        U=b.U
        # The fixture source is generated independently of the handoff.
        p['mass_basis'].parent.mkdir(parents=True,exist_ok=True)
        p['mass_basis'].write_text('{"fixture":1}')
        p['one_loop_expression'].write_text('simple-matchete-expression')
        p['frozen'].write_text('{"fixture":2}')
        write(p['frozen_manifest'],{'models':[]})
        para={'format':'t3-experimental-mass-eigen-matchete-parameters-v1',
              'model':model,'endpoint':'final','quartic_source_count':17,
              'yukawa_source_count':2,
              'unitary_U':{'real':U.real.tolist(),'imag':U.imag.tolist()},
              'original_mass_squared_A_gev2':{'real':b.A.real.tolist(),
                                                'imag':b.A.imag.tolist()},
              'heavy_masses_gev':np.sqrt(b.eigenvalues_sq).tolist(),
              'source_eft1_scale_gev':1000.,
              'source_sha256':sha256(p['mass_basis'].read_bytes()).hexdigest()}
        mat=dict(matchete(model),
                 status='MatcheteMassEigenHeavyBasisPassedPhysicalMatchingNotPerformed',
                 model=model,mass_basis_ordinary_check_passed=True,
                 heavy_mass_basis_detailed_check_passed=True,
                 both_yukawa_interactions_present=True,
                 all_old_scalar_fields_removed=True,all_17_quartics_present=True,
                 physical_matching_performed=False,
                 rotation_spurion_values_from_numerical_U={
                   f'T3MEU{i+1}{j+1}':{'real':U[i,j].real,'imag':U[i,j].imag}
                   for i in range(2) for j in range(2)})
        one={'model':model,
             'status':'OneLoopDirectSymbolicWeinbergProbePassedNumericalC5Pending',
             'one_loop_match_stage_completed':True,
             'physical_matching_performed':False,
             'production_sequential_matching_performed':False}
        ep=endpoint_example(model)
        ep.update({'scalar_masses_gev':np.sqrt(b.eigenvalues_sq).tolist(),
                   'one_scale_expression_sha256':sha256(p['one_loop_expression'].read_bytes()).hexdigest(),
                   'frozen_yukawa_source_sha256':sha256(p['frozen'].read_bytes()).hexdigest()})
        write(p['parameters'],para);write(p['matchete'],mat)
        write(p['one_loop'],one);write(p['endpoint'],ep)
    monkeypatch.setattr(gate,'paths',lambda root,model:input_paths[model])
    mod=types.ModuleType('validation.matching.fixed_order_references')
    mod.run_generalt3_referencec5_make_transfer=lambda *args:{'y1':gate.pairing_matrix(np.ones((3,1))),
                                   'y2':gate.pairing_matrix(2*np.ones((3,1))),
                                   'vev_gev':246.22}
    monkeypatch.setitem(sys.modules,'validation.matching.fixed_order_references',mod)
    loc=tmp_path/'output/audits/t3_bc_matchete_registered_cg/bc_live_registered_cg_v1'
    write(loc/'summary.json',cg_example())
    out=tmp_path/'handoff_v1'
    summary=gate.run(tmp_path,out,gate.MODELS)
    assert summary['models_checked']==2
    for model in gate.MODELS:
        output=json.loads((out/(model.replace('-','m')+'_yukawa_c5.json')).read_text())
        assert output['full_physical_neutrino_mass_prediction_certified'] is False
        assert output['Matchete_one_loop_coefficient_numerically_recomputed'] is False
        assert len(output['frozen_flavour_yukawa_matrices_mass_eigenbasis']['X']['y1_CConjF'])==3
        assert output['native_epsilon_projection_factor_y2']==gate.EXPECTED_Y2_CG[model]
    with pytest.raises(ValueError,match='refusing to overwrite'):
        gate.run(tmp_path,out,gate.MODELS)

# T3 bc native lam 110101 coefficients

"""Schema regressions, NOT a substitute for a live wolframscript run."""

from copy import deepcopy
from pathlib import Path
import pytest

from validation.lagrangian.bc_registered_cg import verifyt3bc_native_lam110101_coefficients_FORMAT as FORMAT
from validation.lagrangian.bc_registered_cg import verifyt3bc_native_lam110101_coefficients_MODELS as MODELS
from validation.lagrangian.bc_registered_cg import bcnativeaction__STATUS as STATUS
from validation.lagrangian.bc_registered_cg import SYMBOLS
from validation.lagrangian.bc_registered_cg import verifyt3bc_native_lam110101_coefficients_verify as verify


def fixture():
    return {
        'format': FORMAT,
        'status':'LiveLam110101SourceCoefficientComponentAudit',
        'source':'installed RGBeta`PackageScope`Lam',
        'action_level_matchete_independently_evaluated':False,
        'physical_coupling_mapping_certified':False,
        'physical_matching_certified':False,
        'models':{
            model:{
                'model':model,'status':STATUS,
                'live_native_lam_called':True,
                'symbol':'RGBeta`PackageScope`Lam',
                'source_symbols':list(SYMBOLS),
                'source_scalar_field_positions':[[1,2,4,6],[2,1,3,5]],
                'registered_complex_quartic_normalization':'6*Matrix[...]',
                'unique_arrangements_per_coupling':24,
                'component_tests':64,'expected_component_tests':64,
                'expected_lam_over_registered_invariant':'1/4',
                'coefficient_extraction':'symbolic Coefficient on evaluated native Lam',
                'native_evaluated_coupling_forms':[
                    {'orientation':orientation, 'coupling':symbol,
                     'evaluated_coupling_form':(
                        'Bar['+symbol+']' if orientation=='conjugate' else symbol)}
                    for orientation in ('direct','conjugate') for symbol in SYMBOLS
                ],
                'failed_component_count':0,
                'first_mismatches':[],
                'maximum_absolute_component_residual':0.,
                'matchete_runtime_evaluated':False,
                'physical_coupling_mapping_certified':False,
                'physical_matching_certified':False,
            } for model in MODELS
        }
    }


def test_valid_fixture():
    result=verify(fixture())
    assert result['total_components_checked']==128
    assert result['physical_coupling_mapping_certified'] is False


@pytest.mark.parametrize('change',[
    lambda x: x['models']['B_-1'].update(status='LiveLam110101SourceComponentCoefficientsMismatch'),
    lambda x: x['models']['B_-1'].update(component_tests=32),
    lambda x: x['models']['B_-1'].update(failed_component_count=1),
    lambda x: x['models']['B_-1'].update(maximum_absolute_component_residual=1e-7),
    lambda x: x['models']['B_-1'].update(registered_complex_quartic_normalization='24*Matrix[...]'),
    lambda x: x['models']['C_-1'].update(unique_arrangements_per_coupling=12),
    lambda x: x['models']['C_-1'].update(expected_lam_over_registered_invariant='6'),
    lambda x: x['models']['C_-1'].update(physical_coupling_mapping_certified=True),
    lambda x: x.update(action_level_matchete_independently_evaluated=True),
    lambda x: x['models']['C_-1'].update(live_native_lam_called=False),
    lambda x: x['models']['C_-1'].update(coefficient_extraction='unverified text search'),
    lambda x: x['models']['B_-1'].update(native_evaluated_coupling_forms=[]),
])
def test_reject_bad_or_overclaimed_evidence(change):
    d=deepcopy(fixture());change(d)
    with pytest.raises(ValueError):verify(d)


def test_script_uses_live_lambda_and_component_checks():
    root=Path(__file__).resolve().parents[2]
    path=root/'validation/native/rgbeta/NativeComponentProbes.wl'
    script=path.read_text(encoding='utf-8')
    for text in ('RGBeta`PackageScope`Lam','T3BCSelectCoupling',
                 'Extract[array,positions[[slot]]]','T3BCComponent',
                 't3a,t3b,t3c,t3d','"physical_matching_certified"->False',
                 '"failed_component_count"->Length[failures]'):
        assert text in script
    assert 'If[FileExistsQ[outFile]' in script


def test_source_runtime_extraction_v2_is_fail_closed_and_saves_diagnostics():
    script=(Path(__file__).resolve().parents[2]/'validation/native/rgbeta/NativeComponentProbes.wl').read_text(encoding='utf-8')
    assert 'T3BCLookupDiagnostic' in script
    assert '"requested_entry_inputform"->T3BCTruncate[entry,4000]' in script
    assert '"coupling_bearing_sparse_rules_excerpt"' in script
    assert '"matrix_symbol_names"->Names["*`Matrix"]' in script
    assert 'Coefficient[Expand[expression],#,1]' in script
    assert 'T3BCSelectCoupling[entry,symbols[[k]],conjFlag]' in script
    assert 'Expand[entry-Total[selectedTerms]] == 0' in script
    assert '"status"->"BlockedNativeLamComponentExtraction"' in script
    assert 'Catch[T3BCProbeModel[spec[[1]],spec[[2]]],"T3BCCoeff"]' in script
    assert 'Export[outFile,result,"RawJSON"]' in script
    assert 'Exit[7]' in script
    assert '"physical_coupling_mapping_certified"->False' in script
    assert '"physical_matching_certified"->False' in script


def test_source_extracts_live_bare_coefficients_and_enforces_hc():
    script=(Path(__file__).resolve().parents[2]/'validation/native/rgbeta/NativeComponentProbes.wl').read_text(encoding='utf-8')
    assert 'Coefficient[Expand[expression],#,1]' in script
    assert '{Bar[target],Conjugate[target]}' in script
    assert 'Length[which] =!= 1' in script
    assert 'native_evaluated_coupling_forms' in script
    assert 'Native Lam selected entry has extra/nonlinear coupling terms' in script
    assert '"physical_matching_certified"->False' in script


def test_wolfram_outer_do_iterator_is_an_argument_not_separate_statement():
    """Catch the actual v3 failure: `; {slot,1,2}` leaves slot$ unbound."""
    import re
    script=(Path(__file__).resolve().parents[2]/'validation/native/rgbeta/NativeComponentProbes.wl').read_text(encoding='utf-8')
    assert 'Do[\n    conjFlag=(slot==2);' in script
    assert re.search(r'\]\],\s*\{slot,1,2\}\]',script), (
        'The outer Do body MUST end in a comma before its iterator. '
        'A semicolon leaves slot symbolic in positions[[slot]] and Extract.'
    )
    assert not re.search(r';\s*\{slot,1,2\}\]',script)
    assert 'entry=Extract[array,positions[[slot]]]' in script
    assert 'ok=(count==64 && failures=={})' in script

# T3 bc full scalar mass closure

"""Independent synthetic controls for opt-in B/C Higgs mass runner.

Synthetic inputs do not certify installed RGBeta; run the live Wolfram
export and VerifyT3BCFullScalarMassClosure to do that.
"""

import json
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from validation.matching.scalar import bc_mass_checks as audit


def sample(model='B_-1',stage='EFT1'):
    return {
        'format':audit.FORMAT, 'status':audit.verifyt3bc_full_scalar_mass_closure_STATUS,
        'model':model,'stage':stage,
        'registered_mass_symbols':list(audit.NAMES),
        'physical_mapping_certified':False,
        'mass_eigenstate_threshold_matching_performed':False,
        'metadata':{
            'SharedScalar':False,'dS1':2,'dS2':2,
            'dF':1 if model=='B_-1' else 3,'alpha':-1,
            'GeneralScalarModel':model,'GeneralScalarStage':stage,
            'HiggsScalarMassSymbol':'mHSq','RegisteredQuarticCount':7,
            'MassBetaParameters':list(audit.NAMES),
            'ReportBetaConvention':audit.CONVENTION,
            'PhysicalMatcheteRGBetaMassBasisCertified':False,
            'DimensionlessCouplingsRunInThisReport':False,
            'FullRenormalizableMassSectorClosed':'PendingIndependentVerification',
        },
        'report_betas':{
            'mHSq':'mHSq + mS1Sq + mS2Sq',
            'mS1Sq':'mS1Sq + mHSq',
            'mS2Sq':'mS2Sq + mHSq',
            'muT3GeneralS1S2':'muT3GeneralS1S2',
        }
    }


def toy_evaluator(expr,env):
    g2=env['g2']; gy=env['gY']; yh=env['yu']; yd=env['yd']; ye=env['ye']
    hcoef=(6*env['lambdaH']-4.5*g2*g2-1.5*gy*gy
           +6*np.real(np.trace(yh@yh.conj().T))
           +6*np.real(np.trace(yd@yd.conj().T))
           +2*np.real(np.trace(ye@ye.conj().T)))
    mu=env[audit.NAMES[-1]]
    q=env['lambdaT3GeneralQ110101I1']
    h=hcoef*env['mHSq']+4*env['lambdaH1']*env['mS1Sq']+4*env['lambdaH2']*env['mS2Sq']
    h+=2*(q*mu.conjugate()).real
    if expr=='h':return h
    if expr=='s1':
        return (4*env['lambdaH1']*env['mHSq']
                +(-4.5*g2*g2-1.5*gy*gy+6*env['lambdaS1'])*env['mS1Sq']
                +4*env['lambda12']*env['mS2Sq']
                +12*(mu*env['lambdaS1S1bar2S2bar'].conjugate()).real)
    if expr=='s2':
        return (4*env['lambdaH2']*env['mHSq']
                +(-4.5*g2*g2-1.5*gy*gy+6*env['lambdaS2'])*env['mS2Sq']
                +4*env['lambda12']*env['mS1Sq']
                +12*(mu*env['lambdaS1barS2S2bar2'].conjugate()).real)
    if expr=='mu':
        return (6*env['lambdaS1S1bar2S2bar']*env['mS1Sq']
                +6*env['lambdaS1barS2S2bar2']*env['mS2Sq']
                +2*q*env['mHSq']
                +(-4.5*g2*g2-1.5*gy*gy+2*env['lambda12']
                  -1.5*env['lambda12Adj'])*mu
                +12*env['lambdaS1bar2S2bar2']*mu.conjugate())
    raise AssertionError('bad synthetic expression')


def synthetic_env(model='B_-1',stage='EFT1'):
    e=audit.benchmark_environment(model,stage)
    return e


def synthetic_betas():
    return dict(zip(audit.NAMES,['h','s1','s2','mu']))


def test_native_runner_is_opt_in_and_reports_all_mass_betas():
    src=(Path(__file__).resolve().parents[2]/'validation/rge/RunT3BCFullScalarMassRGBeta.wl').read_text()
    assert 'Length[$ScriptCommandLine] =!= 4' in src
    assert 'AddScalarMass[mHSq,{Bar@H,H}' in src
    assert 'AddScalarMass[muT3GeneralS1S2,{Bar@S1,Bar@S2}' in src
    assert 'T3RGBetaBuildEFT1[2,2,dF,-1]' in src
    assert 'T3RGBetaBuild[2,2,dF,-1]' in src
    assert 'Get[extension]' in src
    assert 'BetaTerm[sym,1]' in src
    assert 'T3RGBetaModel.wl' in src


@pytest.mark.parametrize('model',audit.MODELS)
@pytest.mark.parametrize('stage',audit.STAGES)
def test_four_live_report_contracts(model,stage):
    data=sample(model,stage)
    assert set(audit.check_payload(data,model,stage))==set(audit.NAMES)


def test_higgs_mass_absence_rejected():
    d=sample(); del d['report_betas']['mHSq']
    with pytest.raises(ValueError,match='incomplete mass beta'):
        audit.check_payload(d,'B_-1','EFT1')


def test_wrong_stage_rejected():
    d=sample(stage='UV')
    with pytest.raises(ValueError,match='model or stage'):
        audit.check_payload(d,'B_-1','EFT1')


def test_false_physical_certificate_rejected():
    d=sample(); d['physical_mapping_certified']=True
    with pytest.raises(ValueError,match='physical certification'):
        audit.check_payload(d,'B_-1','EFT1')


def test_portal_missing_rejected():
    d=sample(); d['report_betas']['mS1Sq']='mS1Sq+lambdaH1'
    with pytest.raises(ValueError,match='back-reaction'):
        audit.check_payload(d,'B_-1','EFT1')


@pytest.mark.parametrize('model',audit.MODELS)
@pytest.mark.parametrize('stage',audit.STAGES)
def test_five_real_mass_closure(model,stage):
    env=synthetic_env(model,stage)
    result=audit.affine_mass_closure(synthetic_betas(),env,toy_evaluator)
    assert len(result['affine_beta_matrix_5_by_5'])==5
    assert max(abs(x) for x in result['beta_mass_vector_gev2_per_16pi2'])>0
    assert result['affine_residual_max']<1e-5
    assert result['mass_only_frozen_dimensionless_step']['dimensionless_running_included'] is False


def test_incorrect_higgs_portal_rejected():
    def broken(expr,env):
        z=toy_evaluator(expr,env)
        if expr=='h':z+= env['mS1Sq'] * env['lambdaH1']
        return z
    with pytest.raises(ValueError,match='Higgs-doublet portal coefficient mismatch'):
        audit.affine_mass_closure(synthetic_betas(),synthetic_env(),broken)


def test_missing_standard_model_higgs_mass_beta_rejected():
    def broken(expr,env):
        z=toy_evaluator(expr,env)
        if expr=='h':z+=0.5*env['mHSq']
        return z
    with pytest.raises(ValueError,match=r'SM\+two-doublet Higgs beta fails'):
        audit.affine_mass_closure(synthetic_betas(),synthetic_env(),broken)


def test_nonaffine_mass_flow_rejected():
    def broken(expr,env):
        z=toy_evaluator(expr,env)
        if expr=='h':z+=env['mHSq']**2/1e4
        return z
    with pytest.raises(ValueError,match='non-affine'):
        audit.affine_mass_closure(synthetic_betas(),synthetic_env(),broken)


def test_nonreal_diagonal_mass_beta_rejected():
    def broken(expr,env):
        z=toy_evaluator(expr,env)
        return z+1j*100 if expr=='h' else z
    with pytest.raises(ValueError,match='nonreal'):
        audit.affine_mass_closure(synthetic_betas(),synthetic_env(),broken)


def test_missing_output_rejected(tmp_path):
    with pytest.raises(ValueError,match='missing live beta export'):
        audit.audit(tmp_path,toy_evaluator)


def test_end_to_end_synthetic_reports(tmp_path):
    for model in audit.MODELS:
        for stage in audit.STAGES:
            p=tmp_path/f"{model.replace('_-','_m')}_{stage.lower()}_full_mass_v1.json"
            d=sample(model,stage)
            d['report_betas']=synthetic_betas()
            # The live contract requires strings with mass symbols; use a
            # separate accepted key phrase, and have synthetic evaluator map it.
            d['report_betas']={
              'mHSq':'h mHSq mS1Sq mS2Sq',
              'mS1Sq':'s1 mHSq mS1Sq',
              'mS2Sq':'s2 mHSq mS2Sq',
              'muT3GeneralS1S2':'mu',
            }
            p.write_text(json.dumps(d),encoding='utf8')
    def eval_with_prefix(expr,env):
        return toy_evaluator(expr.split(' ')[0],env)
    result=audit.audit(tmp_path,eval_with_prefix)
    assert set(result['models'])==set(audit.MODELS)
    assert result['five_real_mass_components'] is True
    assert result['physical_matchete_rgbeta_phase_certified'] is False
