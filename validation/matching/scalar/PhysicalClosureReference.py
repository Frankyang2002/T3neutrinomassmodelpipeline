"""Batch 14: source-based physical closure investigation, A(-4) and D(-2).

This audits THREE independent requirements together, using existing local outputs:
(1) an independent Matchete GammaCC -> physical Weinberg operator anchor;
(2) completeness and finite subtraction of the FULL F/soft matching source;
(3) gauge covariance, seven-term ADM and scalar coupling basis maps.

A passing internal Laurent or Ward test is NOT a certificate of those
independent requirements. No uncertified matrix is renamed physical C5.
Only existing files are read; this module produces a new, separate output.
"""
from __future__ import annotations
import sys as _v59_sys

from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import math
import re
from typing import Any

import numpy as np

MODELS=('A_-4','D_-2')
FORMAT='t3-a4-d2-physical-three-gate-closure-audit-batch14-v1'
B1=Path('output/parallel_t3/full_general_batch1/thesis_full_general_batch1_v1')
B2=Path('output/parallel_t3/full_general_batch2/thesis_full_general_batch2_raw_v1')
B9=Path('output/parallel_t3/thesis_full_general_joint_scalar_batch9_v1')
B11=Path('output/parallel_t3/thesis_native_laurent_batch11_v1')
B13=Path('output/parallel_t3/thesis_master_wilson_batch13_cgfix_v3')
SOFT={
 'A_-4':Path('output/parallel_t3/full_general_final_one_batch/thesis_a4_fresh_f_v3/A_-4/A_scalar_soft_only_unrenormalized.txt'),
 'D_-2':Path('output/parallel_t3/full_general_final_one_batch/thesis_physical_scalar_continuation_v1/D_-2/D_scalar_soft_only_unrenormalized.txt'),
}


def insist(condition:bool,message:str)->None:
    if not condition: raise ValueError('Batch14: '+message)


def read_obj(p:Path)->dict:
    insist(p.is_file(),'missing required saved file '+str(p))
    obj=json.loads(p.read_text(encoding='utf-8-sig'))
    insist(isinstance(obj,dict),'expected JSON object '+str(p))
    return obj


def hash_file(p:Path)->str:
    insist(p.is_file(),'missing '+str(p))
    h=sha256()
    with p.open('rb') as stream:
        for b in iter(lambda:stream.read(1<<20),b''):h.update(b)
    return h.hexdigest()


def decoded_matrix(v:Any)->np.ndarray:
    if isinstance(v,dict) and set(v)=={'real','imag'}:
        z=np.asarray(v['real'],dtype=float)+1j*np.asarray(v['imag'],dtype=float)
    else:
        z=np.asarray(v,dtype=complex)
    insist(z.shape==(3,3) and np.isfinite(z).all(),'invalid complex 3x3 source matrix')
    return z


def relative(a:np.ndarray,b:np.ndarray)->float:
    a=np.asarray(a,complex);b=np.asarray(b,complex)
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(a),np.linalg.norm(b),1e-100))


def inferred_real_normalization(master:np.ndarray,native:np.ndarray)->dict:
    """Projection of native onto master; no physical sign inferred.

    A common rescaling of the external LNV operator changes both sides, so
    this measurement CANNOT certify the GammaCC/Weyl sign or absolute factor.
    """
    m=np.asarray(master,complex).reshape(-1)
    n=np.asarray(native,complex).reshape(-1)
    insist(m.shape==n.shape and m.size>0 and np.isfinite(m).all()
           and np.isfinite(n).all(),'invalid log arrays')
    denom=float(np.vdot(m,m).real)
    if denom <= 1e-100:
        return {'status':'Unidentifiable_ZeroMasterLog','factor':None,'residual':None}
    coefficient=float(np.vdot(m,n).real/denom)
    residual=relative(coefficient*m,n)
    return {'status':'EmpiricalRelativeLogFactorOnly_NotGammaCCCertificate',
            'factor':coefficient,'residual':residual,
            'imaginary_projection_ratio':float(np.vdot(m,n).imag/denom),
            'absolute_gamma_CC_to_Weyl_factor_certified':False}


def audit_normalization(ledger:dict, b13:dict)->dict:
    """Verify native H/Hdag spinor structure, never assign its physical sign."""
    ll=[x for x in ledger['terms'] if x['sector']=='CandidateLeptonNumberViolatingLLHH']
    chiral=Counter()
    for row in ll:
        t=row['raw_inputform']
        insist(t.count('GammaCC')==1 and t.count('NCM[')==1,
               'changed native GammaCC LLHH field structure')
        assert 'Proj[1]' in t or 'Proj[-1]' in t
        p='PR' if 'Proj[1]' in t and 'Proj[-1]' not in t else 'PL' if 'Proj[-1]' in t and 'Proj[1]' not in t else None
        insist(p is not None,'ambiguous chiral LLHH native source')
        chiral[p]+=1
    expected=3 if b13['model']=='A_-4' else 6
    insist(chiral==Counter({'PL':expected,'PR':expected}),
           'native LLHH chirality or operator count changed')
    fit=inferred_real_normalization(
        decoded_matrix(b13['master_candidate_EFT1_log_GeVinv']),
        decoded_matrix(b13['native_B11_pole_derived_EFT1_log_GeVinv']))
    return {
        'native_GammaCC_operator_chiralities':dict(chiral),
        'relative_native_master_log_coefficient':fit,
        'absolute_native_GammaCC_to_physical_Weyl_operator_anchored':False,
        'independent_explicit_spinor_amplitude_available':False,
        'independent_source_operator_sign_and_symmetry_factor_fixed':False,
        'reason':'Relative logs and pole residues are invariant under a COMMON operator rescaling. '
                 'An independent normalized on-shell spinor amplitude or a verified '
                 'Matchete basis-operator mapping is required.',
        'gate_passed':False,
    }


def audit_matching(ledger:dict,b11:dict,soft_status:dict,model:str,soft_text:str)->dict:
    """Full archived F operator inventory; distinguish isolated LLHH from all operators."""
    expected={'A_-4':{'OtherEFT1Operator':81,
                       'CandidateLeptonNumberViolatingLLScalarScalar':48,
                       'CandidateLeptonNumberViolatingLLHH':6},
              'D_-2':{'OtherEFT1Operator':836,
                       'CandidateLeptonNumberViolatingLLScalarScalar':352,
                       'CandidateLeptonNumberViolatingLLHH':12}}[model]
    insist(ledger['status']=='UnrenormalisedOneLoopTermsEnumerated'
           and len(ledger['terms'])==sum(expected.values()),'raw F source inventory changed')
    counts=dict(Counter(x['sector'] for x in ledger['terms']))
    insist(counts==expected and ledger['sector_counts']==expected,
           'one-loop sector inventory incomplete or changed')
    pole=decoded_matrix(b11['source_hard_symmetric_pole_GeVinv'])+decoded_matrix(
         b11['source_soft_symmetric_pole_GeVinv'])
    hard=decoded_matrix(b11['source_hard_symmetric_pole_GeVinv'])
    soft=decoded_matrix(b11['source_soft_symmetric_pole_GeVinv'])
    cancellation=float(np.linalg.norm(pole)/max(np.linalg.norm(hard),np.linalg.norm(soft),1e-100))
    insist(cancellation<2e-7,'saved native hard/soft source-sector poles do not cancel')
    match_txt=soft_text.replace(' ','').replace('\n','')
    for token in ('hbar','ϵ','μbar2','T3EFT1W12'):
        insist(token in match_txt,'soft source missing '+token)
    target=10 if model=='A_-4' else 68
    nterms=soft_status.get('A_physical_scalar_soft_Weinberg_terms',
                           soft_status.get('physical_scalar_soft_Weinberg_terms'))
    insist(nterms==target,'native two-scalar soft term inventory changed')
    native_log=decoded_matrix(b11['source_EFT1_scale_partition_log_GeVinv'])
    source_fin=decoded_matrix(b11['source_finite_sector_candidate_GeVinv'])
    hard_reg=decoded_matrix(b11['source_hard_symmetric_regular_GeVinv'])
    soft_reg=decoded_matrix(b11['source_soft_symmetric_regular_GeVinv'])
    insist(relative(hard_reg+soft_reg+native_log,source_fin)<1e-10,
           'native hard + soft + EFT1 log recomposition failed')
    return {
       'full_F_one_loop_operator_count':len(ledger['terms']),
       'full_F_sector_counts':counts,
       'F_LNV_LLSS_one_loop_operator_count_not_dropped_from_ledger':expected['CandidateLeptonNumberViolatingLLScalarScalar'],
       'native_simultaneous_scalar_soft_terms':target,
       'source_channel_hard_soft_pole_residual_relative':cancellation,
       'source_native_one_loop_log_identity_relative':float(b11['native_pole_log_identity_relative']),
       'source_scale_partition_invariance_relative':float(b11['source_scale_partition_invariance_relative']),
       'source_sector_finite_reconstruction_passed':True,
       'other_F_operators_matched_into_complete_EFT1_counterterm_basis':False,
       'finite_MSbar_subtractions_for_all_relevant_operators_certified':False,
       'evanescent_and_FieldRedefinition_scheme_complete':False,
       'gate_passed':False,
       'reason':'Hard/soft LLHH source-sector closure passes, but the full one-loop '
                'renormalized Wilson boundary including counterterms and all '
                'operator mixings is not independently established.',
    }


def operator_ward(c:np.ndarray,t:np.ndarray,theta:np.ndarray)->float:
    """Gauge variation t^T on both Weyl and theta^T on both real scalars."""
    c=np.asarray(c,complex)
    t=np.asarray(t,complex);theta=np.asarray(theta,complex)
    insist(c.ndim==4 and c.shape[0]==c.shape[1] and c.shape[2]==c.shape[3]
           and t.shape==(c.shape[0],)*2 and theta.shape==(c.shape[2],)*2,
           'Ward tensor/generator dimensions incompatible')
    # Algebraically equivalent to Numerical.running.Wilson.gauge_ward_residual.
    d=(np.einsum('ki,kjab->ijab',t,c,optimize=True)
       +np.einsum('kj,ikab->ijab',t,c,optimize=True)
       +np.einsum('ca,ijcb->ijab',theta,c,optimize=True)
       +np.einsum('cb,ijac->ijab',theta,c,optimize=True))
    return float(np.max(abs(d))/max(float(np.max(abs(c))),1e-100))


def scalar_quartic_ward(lam:np.ndarray,theta:np.ndarray)->float:
    lam=np.asarray(lam,complex)
    theta=np.asarray(theta,complex)
    insist(lam.ndim==4 and len(set(lam.shape))==1 and
           theta.shape==(lam.shape[0],)*2,'quartic Ward shape invalid')
    d=(np.einsum('ea,ebcd->abcd',theta,lam,optimize=True)
       +np.einsum('eb,aecd->abcd',theta,lam,optimize=True)
       +np.einsum('ec,abed->abcd',theta,lam,optimize=True)
       +np.einsum('ed,abce->abcd',theta,lam,optimize=True))
    return float(np.max(abs(d))/max(float(np.max(abs(lam))),1e-100))


def yukawa_ward(y:np.ndarray,t:np.ndarray,theta:np.ndarray)->float:
    y=np.asarray(y,complex);t=np.asarray(t,complex);theta=np.asarray(theta,complex)
    insist(y.ndim==3 and y.shape[0]==y.shape[1] and
           t.shape==(y.shape[0],)*2 and theta.shape==(y.shape[2],)*2,
           'Yukawa Ward shape invalid')
    d=(np.einsum('ki,kja->ija',t,y,optimize=True)
       +np.einsum('kj,ika->ija',t,y,optimize=True)
       +np.einsum('ba,ijb->ija',theta,y,optimize=True))
    return float(np.max(abs(d))/max(float(np.max(abs(y))),1e-100))


def audit_gauge(root:Path,model:str,npz:Path,b13:dict,*,full_ward:bool=True)->dict:
    """Source-driven full tensor gauge Ward checks; never implies ADM proof."""
    with np.load(npz,allow_pickle=False) as rows:
        required={'C_tree_muF','delta_candidate_total'}
        insist(required<=set(rows.files),'Batch13 full tensor data missing')
        c=np.asarray(rows['C_tree_muF'],complex)
        delta=np.asarray(rows['delta_candidate_total'],complex)
        require_shape=(45,45,12,12)
        insist(c.shape==delta.shape==require_shape,'Batch13 full tensor shape changed')
        channels={k:np.asarray(rows['delta_'+k],complex)
                  for k in ('yukawa_wavefunction','scalar_pair','mixed_yukawa_gauge',
                            'crossed_yukawa','conjugate_coefficient_yukawa',
                            'scalar_anomalous_dimension','fermion_anomalous_dimension')}
    insist(relative(sum(channels.values(),np.zeros_like(delta)),delta)<1e-10,
           'Batch13 seven-term beta failed recomposition')
    from validation.matching.scalar.joint_scalar_source import two_model_joint_scalar_batch9_load_snapshot as load_snapshot
    from validation.rge.wilson.MasterBoundary import (
        gauge_sectors, sm_yukawa_tensor, scalar_quartic_from_matchete,
        add_d2_extra_hhss,add_d2_extra_scalar_only,projection)
    from validation.rge.wilson.basis import F_LABELS
    snap=load_snapshot(root,model)
    fstate=snap.trajectory.at_fermion_threshold()
    basis=np.eye(8)
    if model=='D_-2':
        from validation.rge.wilson.RunT3GeneralWilsonBoundary import (
            uv_from_json, nonmixed_boundary)
        from validation.matching.scalar.benchmark_inputs import build_special_basis
        from validation.matching.scalar.joint_scalar_source import build_source_channels
        uv=uv_from_json(model,snap.uv_values,mu_f=snap.running.mu_f)
        source,_=nonmixed_boundary(model,uv,repo_root=root,mu_f=snap.running.mu_f)
        source_ch=build_source_channels(snap.quartic_seed,model)
        basis=np.asarray(build_special_basis(model,snap.running,source)[
            'R_original_from_boundary'],dtype=float)
    sectors=gauge_sectors(fstate,model,basis)
    Y=sm_yukawa_tensor(fstate,tuple(F_LABELS))
    seed=read_obj(snap.quartic_seed)
    from validation.matching.scalar.PhysicalClosureReference import heavy_source_from_reference
    # Source-only topology terms use native Cartesian triplet; independent
    # RGBeta reference quartic columns use spherical spin-1 coordinates.
    native_R,basis_info=heavy_source_from_reference(model,seed)
    Q,info=scalar_quartic_from_matchete(seed,fstate,model,basis,
                                        native_source_from_reference=native_R)
    if model=='D_-2':
        add_d2_extra_hhss(Q,root,fstate,basis)
        add_d2_extra_scalar_only(Q,fstate,basis)
    ward={}
    for name,(g,gens) in zip(('SU2','U1','SU3'),sectors):
        records=[]
        for a,(tf,ts) in enumerate(gens):
            row={'generator':a+1,
                 'tree_Weinberg_parent':operator_ward(c,tf,ts),
                 'candidate_ADM_delta':operator_ward(delta,tf,ts),
                 'SM_Yukawa':yukawa_ward(Y,tf,ts),
                 'scalar_potential':scalar_quartic_ward(Q,ts)}
            records.append(row)
        ward[name]=records
    maxima={field:max(row[field] for rows in ward.values() for row in rows)
            for field in ('tree_Weinberg_parent','candidate_ADM_delta',
                          'SM_Yukawa','scalar_potential')}
    src_projection=projection(delta,tuple(F_LABELS))
    require_p=decoded_matrix(b13['master_candidate_EFT1_log_GeVinv'])
    insist(relative(src_projection,require_p)<1e-10,
           'full master NPZ and reported LLHH projection disagree')
    # A ward test requires the boundary as well as the beta to be invariant.
    # This cannot by itself establish the correct physical ADM coefficients.
    # Independent controlled limit: remove all BSM scalar interactions and
    # embed a gauge-invariant SM Weinberg operator. Compare the candidate
    # generic psi^2 phi^2 beta to the *separate* WeinbergRGE implementation.
    # This tests the fermion/scalar factors and gauge coefficient in a
    # nontrivial 3-generation limit; it cannot certify arbitrary BSM ADM.
    from validation.rge.wilson.basis import build_basis
    from validation.rge.wilson.basis import embed_c5
    from validation.rge.wilson.workflow import beta
    from RGE.running.weinberg.WeinbergRGE import sm_weinberg_beta
    from validation.rge.wilson.MasterBoundary import decode_complex
    K=np.array([[.83+.02j,.12+.14j,-.04+.03j],
                [.12+.14j,.37-.05j,.06-.08j],
                [-.04+.03j,.06-.08j,.15+.09j]],complex)
    toy_basis=build_basis(model)
    cw=embed_c5(K,toy_basis)
    lh=float(np.real(decode_complex(fstate['lambdaH']).item()))
    qSM=lh*_baseline_reference_columns(model)['lambdaH']
    variant=b13.get('candidate_ADM','fonseca_eq22_six_term')
    components,infoSM=beta(cw,Y,qSM,sectors,variant=variant)
    numerator=sum(components.values(),np.zeros_like(cw))
    predicted=projection(numerator,tuple(F_LABELS))
    real=lambda k:float(decode_complex(fstate[k]).real)
    expected=sm_weinberg_beta(
        gY=real('gY'),g2_value=real('g2'),g3=real('g3'),
        lambdaH_value=lh,ye=np.asarray(decode_complex(fstate['ye']),complex),
        yu=np.asarray(decode_complex(fstate['yu']),complex),
        yd=np.asarray(decode_complex(fstate['yd']),complex),K=K)[-1]
    sm_limit_residual=relative(predicted,expected)
    sm_weinberg_limit={
        'candidate_vs_independent_SM_Weinberg_beta_relative':sm_limit_residual,
        'tested_operator':'Full 3-generation LLHH embedded with Higgs potential only',
        'reference':'RGE.running.weinberg.WeinbergRGE.sm_weinberg_beta',
        'candidate_backend':infoSM,
        'SM_limit_numerically_consistent':sm_limit_residual<1e-8,
        'full_general_ADM_certified_by_SM_limit':False,
    }
    threshold=1e-8
    passed=all(float(v)<=threshold for v in maxima.values())
    return {
        'source':'saved complete Batch13 C(muF), seven delta channels; '
                 'fresh source-based full SM gauge generators and quartic/Yukawa tensors',
        'max_relative_Ward_residuals':maxima,
        'all_generators':ward if full_ward else {},
        'candidate_ADM_variant':b13.get('candidate_ADM'),
        'source_CG_triplet_basis_info':basis_info,
        'SM_Weinberg_independent_limit':sm_weinberg_limit,
        'full_tensor_candidate_invariance_passed':passed,
        'tree_and_beta_separately_gauge_invariant_at_this_point':passed,
        'independent_gauge_complete_ADM_derivation_or_general_representation_proof':False,
        'full_operator_ADM_certified':False,
        'gate_passed':False,
        'reason':'Gauge covariance at one benchmark is a necessary, not a sufficient, '
                 'condition for the correct seven-term anomalous dimensions.',
    }


def _baseline_reference_columns(model:str)->dict[str,np.ndarray]:
    """Independent RGBeta-potential *candidate* reference, not native CG data."""
    from validation.rge.wilson.basis import quartic_product as _quartic_product
    from validation.rge.wilson.basis import spin_generators as su2_generators
    from validation.rge.wilson.Aminus4EFT1Couplings import quartic_columns
    if model=='A_-4': return quartic_columns()
    assert model=='D_-2'
    def block(t:np.ndarray,offset:int)->np.ndarray:
        d=t.shape[0]
        out=np.zeros((12,12),float)
        for p in range(d):
            for q in range(d):
                x,y=t[p,q].real,t[p,q].imag
                out[offset+2*p:offset+2*p+2,offset+2*q:offset+2*q+2]=[[x,-y],[y,x]]
        return out
    h=block(np.eye(2),0);s1=block(np.eye(3),4);s2=block(np.eye(1),10)
    adjh=[block(z,0) for z in su2_generators(2)]
    adj1=[block(z,4) for z in su2_generators(3)]
    return {
      'lambdaH':.5*_quartic_product(h,h),
      'lambdaS1':.5*_quartic_product(s1,s1),
      'lambdaS2':.5*_quartic_product(s2,s2),
      'lambdaH1':_quartic_product(h,s1),
      'lambdaH2':_quartic_product(h,s2),
      'lambda12':_quartic_product(s1,s2),
      'lambdaS1Adj':sum((.5*_quartic_product(x,x) for x in adj1),np.zeros((12,)*4)),
      'lambdaH1Adj':sum((_quartic_product(a,b) for a,b in zip(adjh,adj1)),np.zeros((12,)*4)),
    }


def numeric_quartic_source_channel(seed:dict,items:list[dict],model:str,
                                    coupling_name:str)->np.ndarray:
    """Exactly evaluate a native Matchete CG channel with real unit coupling."""
    from RGE.running.intermediate.tensors.QuarticTensorAdapter import build_eft1_quartic_tensor
    import sympy as sp
    dims={'A_-4':(1,3),'D_-2':(3,1)}[model]
    part={'CGRegistry':seed['CGRegistry'],'ScalarQuarticTerms':items}
    tensor=build_eft1_quartic_tensor(part,d_s1=dims[0],d_s2=dims[1],
                                    shared_scalar=False)
    arr=np.zeros((12,)*4,float)
    x=sp.Symbol(coupling_name)
    from itertools import permutations
    for indices,formula in tensor.nonzero_items():
        z=complex(sp.N(formula.subs({x:1}),18))
        insist(abs(z.imag)<1e-9*max(1.,abs(z.real)),
               'native coupling unit tensor is not real for '+coupling_name)
        for idx in set(permutations(tuple(int(v)-1 for v in indices))):
            arr[idx]=z.real
    return arr


def native_quartic_map_audit(seed:dict,model:str)->dict:
    """Compare archived native CG tensors with independent RGBeta candidate columns.

    This detects normalization/sign differences. Even exact agreement of the
    sampled *archived* channels does not establish the missing D quartics or
    the full RG beta basis transformation.
    """
    from validation.rge.wilson.MasterBoundary import (
        CANDIDATE_SOURCE_ALIASES)
    cols=_baseline_reference_columns(model)
    from validation.matching.scalar.PhysicalClosureReference import heavy_source_from_reference
    native_R,basis_meta=heavy_source_from_reference(model,seed)
    full_R=np.eye(12);full_R[4:,4:]=native_R
    grouped={}
    for row in seed['ScalarQuarticTerms']:
        found=re.findall(r'Coupling\[([^,\]]+),',row['TermInputForm'])
        insist(len(found)==1,'source quartic monomial contains multiple couplings')
        grouped.setdefault(found[0],[]).append(row)
    candidates={}
    for name,terms in sorted(grouped.items()):
        alias=CANDIDATE_SOURCE_ALIASES.get(name)
        if alias is None:
            candidates[name]={'status':'NoIndependentlyIdentifiedRGBetaCoordinate'}
            continue
        if alias not in cols:
            candidates[name]={'status':'RGBetaReferenceTopologyNotIndependent',
                              'candidate_alias':alias}
            continue
        src=numeric_quartic_source_channel(seed,terms,model,name)
        # This input is Matchete CARTESIAN T3BSMd3; the independent RGBeta
        # comparison column is already highest-weight SPHERICAL spin-1.
        src=np.einsum('abcd,aA,bB,cC,dD->ABCD',src,
                      full_R,full_R,full_R,full_R,optimize=True)
        ref=np.asarray(cols[alias],complex)
        nr=float(np.vdot(ref,ref).real)
        insist(nr>0,'reference quartic channel unexpectedly empty')
        factor=float(np.vdot(ref,src).real/nr)
        fit=float(np.linalg.norm(src-factor*ref)/max(np.linalg.norm(src),1e-100))
        candidates[name]={'status':'NativeVersusRGBetaPotentialDirectionMeasured',
                          'candidate_alias':alias,'native_over_reference_scale':factor,
                          'relative_direction_residual':fit,
                          'one_real_unit_coupling_only':True,
                          'coordinate_normalization_certified':False}
    return {'archived_native_channel_comparison':candidates,
            'source_cartesian_to_spherical_CG_intertwiner':basis_meta,
            'D2_missing_extra_HHSS_reference_basis_certified':False if model=='D_-2' else None,
            'all_complex_coupling_phases_and_orientations_verified':False,
            'matchete_to_RGBeta_complete_coordinate_map_certified':False,
            'gate_passed':False}


# ScalarCoordinateReference independent reference
scalarcoordinatereference__doc = 'Batch 16: source-CG -> reference-quartic span analysis for A(-4), D(-2).\n\nThis is a CONDITIONAL coordinate audit and re-evolution, not a demonstration\nthat RGBeta generator conventions, complex phase orientations, the full EFT1\nADM or finite matching have been independently established.\n\nThe archived Matchete quartic inventory is incomplete for the RG-closed\npotential. Only reference directions lying in the archived native span are\nreconstructed; all missing directions remain explicitly reference-generated.\nThe F threshold is not recomputed and the original Batch 13 files are read-only.\n'

from Numerical.observables.OscillationLikelihood import resolve_oscillation_target_path

from collections import OrderedDict
from itertools import permutations
from pathlib import Path
from typing import Any, Mapping
import json
import math
from hashlib import sha256

import numpy as np

MODELS = ('A_-4', 'D_-2')
scalarcoordinatereference__FORMAT = 't3-native-rgbeta-scalar-coordinate-span-batch16-v1'
ROOT_B13 = Path('output/parallel_t3/thesis_master_wilson_batch13_cgfix_v3')
LOOP = 1. / (16 * math.pi**2)
GROUP_REFERENCES = OrderedDict([
    ('H4', ('lambdaH',)),
    ('S1_4', ('lambdaS1', 'lambdaS1Adj')),
    ('S2_4', ('lambdaS2', 'lambdaS2Adj')),
    ('H2S1_2', ('lambdaH1', 'lambdaH1Adj')),
    ('H2S2_2', ('lambdaH2', 'lambdaH2Adj')),
    ('S1_2S2_2', ('lambda12', 'lambda12Adj')),
])


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError('Batch16: ' + message)


def scalarcoordinatereference__relative(a: Any, b: Any) -> float:
    x = np.asarray(a, complex)
    y = np.asarray(b, complex)
    return float(np.linalg.norm(x-y)/max(np.linalg.norm(x), np.linalg.norm(y), 1e-100))


def _real(tensor: Any, name: str) -> np.ndarray:
    z = np.asarray(tensor, complex)
    require(z.size > 0 and np.isfinite(z).all(), f'{name}: nonfinite or empty tensor')
    require(np.max(np.abs(z.imag)) < 1e-10*max(np.max(np.abs(z.real)), 1e-100),
            f'{name}: expected a real, Hermitian potential tensor')
    return z.real.astype(float)


def _rank(a: np.ndarray, *, rtol: float=1e-10) -> int:
    s = np.linalg.svd(a, compute_uv=False)
    return int(np.count_nonzero(s > (max(s) * rtol if s.size else 0)))


def fit_sector(reference: Mapping[str, Any], native: Mapping[str, Any],
               *, tolerance: float=1e-8) -> dict:
    """Linear coordinate map R A=N, plus inverse representability check.

    R columns are *potential* fourth-derivative tensors from the RGBeta
    reference definition; N columns are from native Matchete CGs. A converts
    native monomial coefficients to reference monomial coefficients. An
    inverse exists uniquely only for complete, equal-rank square bases.
    """
    require(bool(reference), 'sector has no reference directions')
    ref_names = list(reference)
    native_names = list(native)
    arrays = [_real(reference[k], k) for k in ref_names]
    shape = arrays[0].shape
    require(all(x.shape == shape for x in arrays), 'incompatible reference shapes')
    natives = [_real(native[k], k) for k in native_names]
    require(all(x.shape == shape for x in natives), 'incompatible native shapes')
    R = np.column_stack([x.ravel() for x in arrays])
    N = (np.column_stack([x.ravel() for x in natives]) if natives
         else np.zeros((R.shape[0], 0), float))
    rr = _rank(R)
    nr = _rank(N)
    # A is defined even for non-square or non-unique maps, but that does not
    # imply the reference vectors can all be expressed using the archive.
    A = np.linalg.lstsq(R, N, rcond=1e-12)[0]
    native_fit = (float(np.linalg.norm(R@A-N) / max(np.linalg.norm(N),1e-100))
                  if native_names else None)
    if native_names:
        B = np.linalg.lstsq(N, R, rcond=1e-12)[0]
        reference_fit = float(np.linalg.norm(N@B-R)/max(np.linalg.norm(R),1e-100))
    else:
        B = np.zeros((0,len(ref_names)),float)
        reference_fit = 1.
    native_individual = {
        name:float(np.linalg.norm(R@A[:,i]-N[:,i]) /
                   max(np.linalg.norm(N[:,i]),1e-100))
        for i,name in enumerate(native_names)}
    reference_individual = {
        name:float(np.linalg.norm(N@B[:,i]-R[:,i]) /
                   max(np.linalg.norm(R[:,i]),1e-100))
        for i,name in enumerate(ref_names)}
    native_in_ref = bool(native_names and native_fit <= tolerance)
    ref_in_native = bool(native_names and reference_fit <= tolerance)
    unique = (native_in_ref and ref_in_native and
              len(ref_names)==len(native_names)==rr==nr)
    return {
        'reference_names':ref_names,'native_names':native_names,
        'reference_rank':rr,'native_rank':nr,
        'native_in_reference_span':native_in_ref,
        'reference_in_native_span':ref_in_native,
        'unique_bijective_coordinate_map':unique,
        'native_to_reference_coefficients':A.tolist(),
        'reference_to_native_coefficients':B.tolist() if ref_in_native else None,
        'native_direction_fit_relative':native_fit,
        'native_direction_individual_fit_relative':native_individual,
        'reference_direction_fit_relative':reference_fit,
        'reference_direction_individual_fit_relative':reference_individual,
        'archived_native_columns_missing':max(rr-nr,0),
        'reference_coordinate_provenance':'Aminus4EFT1Couplings RGBeta candidate V4 basis',
        'absolute_matchete_to_rgbeta_generator_normalization_certified':False,
    }


def _group(name: str) -> str | None:
    if name == 'λ': return 'H4'
    if name.startswith('lambdaS1Inv'): return 'S1_4'
    if name.startswith('lambdaS2Inv'): return 'S2_4'
    if name.startswith('lambdaH1Inv'): return 'H2S1_2'
    if name.startswith('lambdaH2Inv'): return 'H2S2_2'
    if name.startswith('lambda12Inv'): return 'S1_2S2_2'
    return None


def _native_phase_tensor(seed: dict, terms: list[dict], model: str,
                         name: str, value: complex) -> np.ndarray:
    """Expand an EXACT Matchete unit topology coupling, including its Bar term.

    Called for real and imaginary orientations; no guessed h.c. sign.
    """
    import sympy as sp
    from RGE.running.intermediate.tensors.QuarticTensorAdapter import build_eft1_quartic_tensor
    d1,d2={'A_-4':(1,3),'D_-2':(3,1)}[model]
    raw=build_eft1_quartic_tensor(
        {'CGRegistry':seed['CGRegistry'],'ScalarQuarticTerms':terms},
        d_s1=d1,d_s2=d2,shared_scalar=False)
    out=np.zeros((12,)*4, float)
    for key,expression in raw.nonzero_items():
        symbols=[s for s in expression.free_symbols if str(s)==name]
        require(len(symbols)<=1, 'ambiguous topology coupling symbol')
        z=expression.subs({symbols[0]:sp.sympify(value)} if symbols else {})
        z=complex(sp.N(z,16))
        require(math.isfinite(z.real) and math.isfinite(z.imag) and
                abs(z.imag)<1e-9*max(abs(z.real),1.),
                'topology potential has non-real component after conjugation')
        for index in set(permutations(tuple(int(i)-1 for i in key))):
            out[index]=z.real
    return out


def transform_tensor(tensor: np.ndarray, U: np.ndarray) -> np.ndarray:
    t=np.asarray(tensor,float)
    u=np.asarray(U,float)
    require(t.shape==(12,)*4 and u.shape==(12,12), 'quartic transform dimension')
    require(np.allclose(u.T@u,np.eye(12),atol=1e-10),'non-orthogonal quartic transform')
    return np.einsum('abcd,aA,bB,cC,dD->ABCD',t,u,u,u,u,optimize=True)


def _phase_audit(seed: dict, grouped: Mapping[str,list[dict]], model:str,
                 native_R: np.ndarray)->dict:
    """Internal real-linearity of the source topology under complex phases.

    Not an *independent* cross-code phase-normalization certificate.
    """
    if 'lambdaT3' not in grouped:
        return {'status':'Blocked_MissingNativeTopology'}
    full_R=np.eye(12)
    full_R[4:,4:]=native_R
    terms=grouped['lambdaT3']
    t_re=transform_tensor(_native_phase_tensor(seed,terms,model,'lambdaT3',1.),full_R)
    t_im=transform_tensor(_native_phase_tensor(seed,terms,model,'lambdaT3',1j),full_R)
    a,b=0.37,-0.61
    mixed=transform_tensor(_native_phase_tensor(seed,terms,model,'lambdaT3',a+1j*b),full_R)
    linearity=scalarcoordinatereference__relative(mixed,a*t_re+b*t_im)
    norm_re=float(np.linalg.norm(t_re)); norm_im=float(np.linalg.norm(t_im))
    require(norm_re>0 and norm_im>0 and linearity<1e-8,
            'native topology real/imaginary source check fails')
    return {
        'status':'ExactNativeTopologyRealImaginaryLinearityVerified_Only',
        'source_real_norm':norm_re,'source_imaginary_norm':norm_im,
        'linear_combination_relative_residual':linearity,
        'real_imaginary_directions_independent':_rank(np.column_stack((
            t_re.ravel(),t_im.ravel())))==2,
        'independent_RGBeta_topology_phase_normalization_certified':False,
    }


def _input_coupling(couplings: Mapping[str,Any], key: str) -> float:
    require(key in couplings, 'missing native RGBeta value '+key)
    value=couplings[key]
    if isinstance(value,Mapping) and {'real','imag'} <= set(value):
        val=np.asarray(value['real'],float)+1j*np.asarray(value['imag'],float)
    else:
        val=np.asarray(value,complex)
    require(val.shape==() and abs(val.imag)<1e-11*max(1.,abs(val.real)),
            'non-real baseline quartic '+key)
    return float(val.real)


def build_map(seed:dict,model:str,*,tolerance:float=1e-8)->tuple[dict,dict,dict]:
    """Build source-exact archived columns and all candidate reference groups.

    Returns (audit, sector objects [in RAM only], physical basis metadata).
    """
    from validation.matching.scalar.PhysicalClosureReference import (
        _baseline_reference_columns, numeric_quartic_source_channel)
    from validation.matching.scalar.PhysicalClosureReference import heavy_source_from_reference
    import re
    require(model in MODELS,'unsupported model')
    require(seed.get('ScalarQuarticTermCount')==len(seed.get('ScalarQuarticTerms',[])),
            'native quartic seed count inconsistent')
    native_R,basis_meta=heavy_source_from_reference(model,seed)
    full_R=np.eye(12);full_R[4:,4:]=native_R
    grouped:dict[str,list[dict]]={}
    for row in seed['ScalarQuarticTerms']:
        names=re.findall(r'Coupling\[([^,\]]+),',row['TermInputForm'])
        require(len(names)==1,'native scalar monomial has ambiguous coupling')
        grouped.setdefault(names[0],[]).append(row)
    refs=_baseline_reference_columns(model)
    sectors={}
    diagnostics={}
    handled=set()
    for group,candidates in GROUP_REFERENCES.items():
        r={k:np.asarray(refs[k],float) for k in candidates if k in refs}
        if not r:continue
        n={}
        for name,rows in grouped.items():
            if _group(name)!=group:continue
            raw=numeric_quartic_source_channel(seed,rows,model,name)
            n[name]=transform_tensor(raw,full_R)
            handled.add(name)
        info=fit_sector(r,n,tolerance=tolerance)
        sectors[group]={'reference':r,'native':n,'fit':info}
        diagnostics[group]=info
    unhandled=sorted(set(grouped)-handled-{'lambdaT3'})
    diagnostics['source_names_without_reference_sector']=unhandled
    require(not unhandled, 'unhandled archived native quartic channels: '+str(unhandled))
    diagnostics['topology_real_imaginary']=_phase_audit(seed,grouped,model,native_R)
    diagnostics['source_CG_triplet_basis']=basis_meta
    diagnostics['matchete_topology_source_present']='lambdaT3' in grouped
    diagnostics['reference_directions_with_no_archived_span']=[
        name for info in diagnostics.values() if isinstance(info,dict)
        and 'reference_direction_individual_fit_relative' in info
        for name,residual in info['reference_direction_individual_fit_relative'].items()
        if residual>tolerance]
    diagnostics['all_archived_native_channels_fit_reference_span']=all(
        x['native_in_reference_span'] for x in diagnostics.values()
        if isinstance(x,dict) and 'native_in_reference_span' in x
        and x['native_names'])
    diagnostics['all_reference_directions_in_archived_native_span']=all(
        x['reference_in_native_span'] for x in diagnostics.values()
        if isinstance(x,dict) and 'reference_in_native_span' in x)
    diagnostics['complete_independent_native_RGBeta_basis_certified']=False
    return diagnostics,sectors,{'native_R':native_R}


def rebuilt_quartic_delta(sectors: Mapping[str,dict],couplings:Mapping[str,Any]
                          )->tuple[np.ndarray,dict]:
    """Use native source columns only where they SPAN the reference sector.

    If an archive omits a reference direction, retain that reference column;
    never fabricate a Matchete source operator or silently drop a coupling.
    """
    correction=np.zeros((12,)*4,float)
    audit={}
    for group,sector in sectors.items():
        info=sector['fit']
        r=sector['reference'];n=sector['native']
        if not info['reference_in_native_span'] or not info['native_in_reference_span']:
            audit[group]={'mode':'RetainRGBetaReference_BasisIncomplete',
                          'reference_span_in_archive':False}
            continue
        native_names=list(n);ref_names=list(r)
        g=np.array([_input_coupling(couplings,k) for k in ref_names])
        B=np.asarray(info['reference_to_native_coefficients'],float)
        native_coeff=B@g
        native_tensor=sum((native_coeff[i]*n[name] for i,name in enumerate(native_names)),
                          np.zeros((12,)*4,float))
        ref_tensor=sum((g[i]*r[name] for i,name in enumerate(ref_names)),
                       np.zeros((12,)*4,float))
        residual=scalarcoordinatereference__relative(native_tensor,ref_tensor)
        require(residual<1e-8,
                f'{group}: source-native reconstruction differs from reference')
        correction+=native_tensor-ref_tensor
        audit[group]={'mode':'SourceNativeReconstructionOfRGBetaReference',
                      'reference_span_in_archive':True,
                      'native_coefficients_in_archive_order':native_coeff.tolist(),
                      'reconstruction_relative_residual':residual,
                      'native_unique':info['unique_bijective_coordinate_map']}
    return correction,audit


def _enc(value:Any)->dict:
    from validation.rge.wilson.MasterBoundary import encode_complex
    return encode_complex(value)

# Source-exact native triplet basis for the scalar coordinate calculation
# Source-exact Matchete T3MixCG triplet -> highest-weight spin-1 basis.
# 
# Matchete's T3BSMd3 source components in the verified A(-4)/D(-2) CG
# are Cartesian-like.  The reference master ADM and RGBeta columns use
# SU(2) spin-1 |m=+1,0,-1> components.  This module derives the unitary
# change of basis from the *saved* CG, never from a guessed permutation.
# 
# The source tensor C and all Matchete source quartics must be transformed
# with this map. RGBeta reference quartics already in highest-weight basis
# must NOT be transformed again.  This SU2 basis result does not certify
# Matchete-Weyl spinor normalization or full finite matching.

def _require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError('Batch15 SU2 basis: '+message)


def fundamental() -> tuple[np.ndarray,...]:
    return (np.array([[0,.5],[.5,0]],complex),
            np.array([[0,-.5j],[.5j,0]],complex),
            np.diag([.5,-.5]).astype(complex))


def spherical_spin_one() -> tuple[np.ndarray,...]:
    tp=np.zeros((3,3),complex)
    tp[0,1]=tp[1,2]=math.sqrt(2)
    return ((tp+tp.conj().T)/2,(tp-tp.conj().T)/(2j),
            np.diag([1,0,-1]).astype(complex))


def triplet_cg_from_seed(seed: Mapping[str,Any]) -> np.ndarray:
    """Use the actual Matchete SparseArray parser; no hardcoded CG values."""
    from RGE.running.intermediate.tensors.WilsonTensorAdapter import load_wilson_cg_registry
    reg=load_wilson_cg_registry({'CGRegistry':seed.get('CGRegistry',[])})
    _require('T3MixCG' in reg,'T3MixCG not found in native source')
    obj=reg['T3MixCG']
    _require(tuple(obj.reps)==('SU2L[fund]','SU2L[fund]','T3BSMd3') or
             tuple(obj.reps)==('Bar[SU2L[fund]]','Bar[SU2L[fund]]','T3BSMd3'),
             'unexpected T3MixCG representation labels')
    cg=np.asarray(obj.matrix.tolist(),dtype=np.complex128)
    _require(cg.shape==(2,2,3) and np.isfinite(cg).all(),
             'expected finite rank-three 2x2x3 native CG')
    return cg


def generators_from_cg(cg: np.ndarray) -> tuple[np.ndarray,...]:
    """Solve (t⊗1+1⊗t) CG + CG.T_source = 0 for source triplet T.

    The source has two *dual* fundamental slots and one fundamental triplet
    slot. This equation follows from covariance of the exact invariant CG.
    """
    x=np.asarray(cg,complex)
    _require(x.shape==(2,2,3) and np.isfinite(x).all(),
             'native triplet CG must be complex 2x2x3')
    a=x.reshape(4,3)
    _require(np.linalg.matrix_rank(a)==3,'CG does not span a triplet')
    out=[]
    for t in fundamental():
        b=np.einsum('ki,kjm->ijm',t,x)+np.einsum('kj,ikm->ijm',t,x)
        trip=np.linalg.lstsq(a,-b.reshape(4,3),rcond=None)[0]
        err=np.linalg.norm(a@trip+b.reshape(4,3)) / max(np.linalg.norm(b),1e-100)
        _require(err<1e-10,'native CG fails triplet intertwining identity')
        _require(np.linalg.norm(trip-trip.conj().T)<1e-10,
                 'CG-derived triplet generator not Hermitian')
        out.append(trip)
    t1,t2,t3=out
    _require(np.linalg.norm(t1@t2-t2@t1-1j*t3)<1e-10,
             'native CG-derived generators do not close su(2)')
    _require(np.linalg.norm(t2@t3-t3@t2-1j*t1)<1e-10 and
             np.linalg.norm(t3@t1-t1@t3-1j*t2)<1e-10,
             'native triplet generator su(2) axes inconsistent')
    return tuple(out)


def source_from_spherical(cg: np.ndarray) -> tuple[np.ndarray,dict]:
    """Return U with z_source = U z_spherical, U^dagger T_source U = T_spin1.

    Fix the otherwise arbitrary eigenvector phases by demanding positive
    spin-1 raising matrix elements for (+1,0) and (0,-1).
    """
    gens=generators_from_cg(cg)
    eig,vec=np.linalg.eigh(gens[2])
    order=np.argsort(eig)[::-1]
    eig=eig[order]; vec=vec[:,order]
    _require(np.max(abs(eig-np.array([1.,0.,-1.])))<1e-10,
             'native triplet has wrong T3 eigenvalues')
    tp=vec.conj().T@(gens[0]+1j*gens[1])@vec
    _require(abs(tp[0,1])>1e-12 and abs(tp[1,2])>1e-12,
             'triplet raising operator basis degenerate')
    p1=-np.angle(tp[0,1]);p2=p1-np.angle(tp[1,2])
    U=vec@np.diag(np.exp(1j*np.asarray([0.,p1,p2])))
    errs=[float(np.linalg.norm(U.conj().T @ a @ U - b))
          for a,b in zip(gens,spherical_spin_one())]
    _require(max(errs)<1e-10 and
             np.linalg.norm(U.conj().T@U-np.eye(3))<1e-10,
             'native/spherical SU2 unitary intertwiner failed')
    return U,{'cg_triplet_spherical_intertwining_residual_max':max(errs),
              'native_source_triplet_generator_type':'Cartesian-like Matchete T3BSMd3',
              'target_triplet_generator_type':'SU2 highest-weight spin-1 m=+1,0,-1',
              'source_CG_intertwiner_unique_up_to_global_complex_phase':True,
              'native_to_RGBeta_quartic_normalization_certified':False}


def complex_to_interleaved_real(U: np.ndarray) -> np.ndarray:
    """z_source=U z_spherical -> phi_source=R phi_spherical (interleaved R,I)."""
    z=np.asarray(U,complex)
    _require(z.shape==(3,3) and np.linalg.norm(z.conj().T@z-np.eye(3))<1e-10,
             'expected unitary 3x3 complex basis transform')
    R=np.zeros((6,6),float)
    for i in range(3):
        for j in range(3):
            a,b=z[i,j].real,z[i,j].imag
            R[2*i:2*i+2,2*j:2*j+2]=[[a,-b],[b,a]]
    _require(np.linalg.norm(R.T@R-np.eye(6))<1e-10,
             'native-to-spherical real transform not orthogonal')
    return R


def heavy_source_from_reference(model: str, seed: Mapping[str,Any]) -> tuple[np.ndarray,dict]:
    """Heavy source -> canonical spherical reference, in 8 real coordinates.

    A: (S1 singlet 2, S2 triplet 6).
    D: (S1 triplet 6, S2 complex singlet 2), before the D singlet split.
    """
    _require(model in ('A_-4','D_-2'),'only A(-4) and D(-2) supported')
    U,meta=source_from_spherical(triplet_cg_from_seed(seed))
    R=complex_to_interleaved_real(U)
    out=np.eye(8)
    offset=2 if model=='A_-4' else 0
    out[offset:offset+6,offset:offset+6]=R
    return out,meta


def relative_operator_ward(c:np.ndarray,t:np.ndarray,theta:np.ndarray) -> float:
    """Variation of C_ijab psi_i psi_j phi_a phi_b in the selected basis."""
    v=(np.einsum('ki,kjab->ijab',t,c,optimize=True)
       +np.einsum('kj,ikab->ijab',t,c,optimize=True)
       +np.einsum('ca,ijcb->ijab',theta,c,optimize=True)
       +np.einsum('cb,ijac->ijab',theta,c,optimize=True))
    return float(np.max(abs(v))/max(np.max(abs(c)),1e-100))


# D(-2) geometry in the original interleaved complex triplet frame.
def triplet_rotation():
    s=1/np.sqrt(2)
    U=np.array([[s,0,-1j*s],[0,-1,0],[-s,0,-1j*s]],complex)
    O=np.zeros((6,6),float)
    for a in range(3):
        for b in range(3):
            z=U[a,b]
            O[2*a:2*a+2,2*b:2*b+2]=((z.real,-z.imag),(z.imag,z.real))
    assert np.linalg.norm(O.T@O-np.eye(6))<1e-12
    R=np.eye(8);R[:6,:6]=O.T
    return R


def corrected_portal(ns):
    from validation.matching.scalar import benchmark_inputs as builder
    G=builder._cg()
    J=np.array([[0,0,1],[0,-1,0],[1,0,0]],float)
    invariant=np.einsum('aij,ak->ijk',G,J,optimize=True)
    portal=np.zeros((ns,)*4,complex)
    for i,j,k in np.argwhere(np.abs(invariant)>1e-14):
        portal+=invariant[i,j,k]*builder._monomial(
            builder._u(ns,0,int(i)),builder._u(ns,0,int(j)),
            builder._u(ns,4,int(k)),builder._u(ns,10,0,True))
    return portal

