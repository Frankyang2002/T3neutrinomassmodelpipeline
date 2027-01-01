"""Full 45-Weyl, (4+2dS1+2dS2)-real-component coupled Wilson evolution.

No separate C5 ODE: C5 is an injection/projection of the SAME C tensor.
All fermions F were integrated out before the supplied EFT1 background.
"""
from __future__ import annotations
from pathlib import Path
from dataclasses import dataclass
from typing import Mapping
import hashlib,json,math
import numpy as np
from Numerical.running import integrate_log_ivp as solve_ivp
from validation.rge.wilson.basis import ModelBasis,build_basis
from validation.rge.wilson.basis import embed_c5,project_c5,symmetrize,symmetry_residual
from validation.rge.wilson.WilsonContracts import Background,BlockedInput,sha256,load_background,load_boundary,FORMAT,BASIS_ID

# Candidate ADM adapter: maintained Numerical WilsonBeta kernels; no physical certification.
SYMMETRIC_TERMS=("yukawa_wavefunction","scalar_pair","mixed_yukawa_gauge",
                 "crossed_yukawa","conjugate_coefficient_yukawa",
                 "scalar_anomalous_dimension","fermion_anomalous_dimension")
VARIANTS=('fonseca_eq22_six_term','ward_covariant_candidate','source_v1_unstarred')


def gauge_ward_residual(c:np.ndarray, t:np.ndarray, theta:np.ndarray) -> float:
    var=(np.einsum('ki,kjab->ijab',t,c,optimize=True)
         +np.einsum('kj,ikab->ijab',t,c,optimize=True)
         +np.einsum('ca,ijcb->ijab',theta,c,optimize=True)
         +np.einsum('cb,ijac->ijab',theta,c,optimize=True))
    return float(np.max(np.abs(var))/max(1e-300,np.max(np.abs(c))))


def beta(c:np.ndarray, y:np.ndarray, lam:np.ndarray,
         gauge:tuple=(), *, variant:str='fonseca_eq22_six_term') -> tuple[dict[str,np.ndarray],str]:
    """Return (seven named channels, execution_backend), each 16*pi^2 dC/dlnmu.

    'source_v1_unstarred' is known to fail covariance in general bases.
    'ward_covariant_candidate' has a C* crossed channel, unverified loop factor.
    'fonseca_eq22_six_term' matches independent gaugeless Eq.(22), but full
    gauge completion has not been separately validated. NO variant is certified.
    """
    if variant not in VARIANTS: raise ValueError('Unsupported ADM candidate')
    c=np.asarray(c,np.complex128)
    y=np.asarray(y,np.complex128)
    lam=np.asarray(lam,float)
    nf,ns=y.shape[0],y.shape[2]
    if c.shape!=(nf,nf,ns,ns) or y.shape!=(nf,nf,ns) or lam.shape!=(ns,)*4:
        raise ValueError('ADM tensor shape mismatch')
    if not all(np.isfinite(a).all() for a in (c,y,lam)):
        raise ValueError('Nonfinite ADM inputs')
    if symmetry_residual(c)>max(1e-24,1e-10*np.max(np.abs(c))):
        raise ValueError('Wilson violates pair exchange symmetry')
    if not np.allclose(y,y.swapaxes(0,1),atol=1e-12):
        raise ValueError('Yukawa must be fermion-symmetric')
    if any(not np.allclose(lam,lam.swapaxes(0,k),atol=1e-12) for k in (1,2,3)):
        raise ValueError('Quartic must be fully symmetric')
    from Numerical.running.WilsonBeta import Couplings, master_beta, candidate_beta, six_term_beta
    obj=Couplings(y,lam,tuple(gauge))
    if variant=='source_v1_unstarred':
        result=master_beta(c,obj)
    elif variant=='ward_covariant_candidate':
        result=candidate_beta(c,obj)
    else:
        result=six_term_beta(c,obj)
    tag='existing_repository_matrix_free_engine'
    if set(result)!=set(SYMMETRIC_TERMS): raise RuntimeError('Beta channel set changed')
    if not all(np.isfinite(a).all() for a in result.values()):
        raise FloatingPointError('Nonfinite Wilson beta')
    return result,tag


def total_beta(channels:dict) -> np.ndarray:
    return sum((channels[k] for k in SYMMETRIC_TERMS),
               np.zeros_like(channels[SYMMETRIC_TERMS[0]]))


LOOP=1/(16*math.pi**2)


def _save(path:Path,**payload)->None:
    if path.exists():raise BlockedInput('Blocked_OutputExists: '+str(path))
    path.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(path,**payload)


def _summary(x:np.ndarray)->float:return float(np.linalg.norm(x))


def run_wilson(basis:ModelBasis,initial:np.ndarray,background:Background,
               mf:float,ms:float,*,adm_variant:str='fonseca_eq22_six_term',
               solver:str='RK2',steps:int=4,rtol:float=1e-6,atol:float=1e-21):
    """Return endpoints and diagnostics, numerically operational but not physical.

    'RK2': midpoint with steps in ln(mu), cheap qualitative survey.
    'DOP853': adaptive SciPy solve_ivp, recommended once B data are available.
    Both run ALL independent full-tensor coordinates at once, including
    generated LLHH, reverse mixing, self-running and non-LL components.
    """
    shape=(basis.nf,basis.nf,basis.ns,basis.ns)
    c=np.asarray(initial,np.complex128).copy()
    if c.shape!=shape or not np.isfinite(c).all():raise BlockedInput('Blocked_InitialTensor')
    if not 0<ms<mf:raise BlockedInput('Blocked_ThresholdOrderingMFgtMS')
    if adm_variant not in VARIANTS:raise BlockedInput('Blocked_ADMVariantNotSupported')
    if background.basis!=basis:raise BlockedInput('Blocked_BackgroundBasisMismatch')
    if not (steps>0 and 0<rtol<1 and 0<atol<1):raise ValueError('Invalid ODE controls')
    if abs(background.t[0]-math.log(ms))>1e-8 or abs(background.t[-1]-math.log(mf))>1e-8:
        raise BlockedInput('Blocked_InterpolationEndpoints')
    if symmetry_residual(c)>max(1e-24,1e-10*np.max(np.abs(c))):
        raise BlockedInput('Blocked_InitialPairSymmetry')
    t0,t1=math.log(mf),math.log(ms)
    counts={'calls':0,'backends':set()}
    def deriv(t,x):
        y,lam,gauge=background.at(t)
        channels,tag=beta(x,y,lam,gauge,variant=adm_variant)
        counts['calls']+=1;counts['backends'].add(tag)
        out=LOOP*total_beta(channels)
        if not np.isfinite(out).all():raise FloatingPointError('Nonfinite Wilson derivative')
        return out
    times=np.linspace(t0,t1,steps+1)
    projection=[]
    def record(t,x):
        c5,res=project_c5(x,basis)
        projection.append({'mu_gev':float(math.exp(t)),
                           'C5_frobenius_gev_inverse':_summary(c5),
                           'C5_projection_absolute_residual':res,
                           'C_full_frobenius_gev_inverse':_summary(x)})
    record(t0,c)
    if solver=='RK2':
        for lo,hi in zip(times[:-1],times[1:]):
            h=hi-lo;k1=deriv(lo,c);k2=deriv((lo+hi)/2,c+h*k1/2)
            c=symmetrize(c+h*k2)
            record(hi,c)
        nfev=counts['calls']
    elif solver=='DOP853':
        size=c.size
        def func(t,v):return deriv(t,v.reshape(shape)).reshape(-1)
        sol=solve_ivp(func,(t0,t1),c.reshape(-1),method='DOP853',t_eval=times,
                      rtol=rtol,atol=atol, max_step=max(abs(t1-t0)/steps,1e-6))
        if not sol.success:raise RuntimeError('Wilson integration failed: '+sol.message)
        for ix in range(1,len(sol.t)):
            record(float(sol.t[ix]),sol.y[:,ix].reshape(shape))
        c=symmetrize(sol.y[:,-1].reshape(shape));nfev=int(sol.nfev)
    else:raise ValueError('Unknown ODE solver')
    c5_initial,res_initial=project_c5(initial,basis)
    c5_final,res_final=project_c5(c,basis)
    b0,_=beta(initial,*background.at(t0),variant=adm_variant)
    b_end,_=beta(c,*background.at(t1),variant=adm_variant)
    beta_start=total_beta(b0)
    est=c5_initial+LOOP*(t1-t0)*project_c5(beta_start,basis)[0]
    return {
        'C_initial':np.asarray(initial,np.complex128), 'C_final':c,
        'C5_initial':c5_initial,'C5_final':c5_final,
        'C_LLSS_at_MS':c[np.ix_([f for p in basis.leptons for f in p],
                                  [f for p in basis.leptons for f in p],
                                  range(4,basis.ns),range(4,basis.ns))],
        'beta_at_MF':beta_start,'beta_at_MS':total_beta(b_end),
        'beta_channels_at_MF':b0,'beta_channels_at_MS':b_end,
        'leading_log_C5_linearized':est,
        'metadata':{
           'status':'Candidate_Qualitative', 'physical_certified':False,
           'adm_variant':adm_variant,
           'source_v1_unstarred_known_covariance_failure':adm_variant=='source_v1_unstarred',
           'loop_order':'conditional_one_loop_RGE_improved_not_physical_matching',
           'MF_gev':float(mf),'MS_gev':float(ms),
           'source_ODE':'16pi2*dC/dln(mu)=beta(C,C_conjugate)',
           'solver':solver,'steps':steps,'rhs_evaluations':nfev,
           'execution_backends':sorted(counts['backends']),
           'C5_at_MF_norm':_summary(c5_initial),'C5_at_MS_norm':_summary(c5_final),
           'C5_boundary_projection_residual':res_initial,
           'C5_final_projection_residual':res_final,
           'fermion_pair_symmetry_residual':symmetry_residual(c),
           'linearized_leading_log_C5_relative_difference':float(
              np.linalg.norm(est-c5_final)/max(np.linalg.norm(c5_final),1e-300)),
           'C5_mutual_mixing_present':True,
           'no_posthoc_fixed_order_leading_log':True,
           'full_psi2phi2_operators_active':True,
           'all_F_integrated_out_at_MF':True,
           'both_S1_S2_remain_until_MS':True,
           'other_dim5_classes':'symmetry_forbidden_in_T3_Z2_EFT1_under_3family_SM_Weyl_assumption',
           'other_dim5_exclusion_basis':{
               'phi5':'Z2 even forces even heavy fields; odd H doublet count, non-singlet SU2 center',
               'phi_F2':'no Z2-even gauge-singlet scalar (H is a doublet)',
               'psi2_F':'no two-SM-left-Weyl gauge-singlet bilinear without H'
           },
           'other_operator_closure_automated_native_certified':False,
           'warnings': ['six-vs-seven formula and gauge completion not certified',
                        'GammaCC/Weyl signed map not certified',
                        'complete Matchete/RGBeta scalar tensor map not certified',
                        'MS simultaneous scalar threshold belongs to C',
                        'one-loop hard fermion matching belongs to B'],
           'projections':projection}}


def write_results(result:dict,basis:ModelBasis,output:Path,provenance:dict):
    if output.exists() and any(output.iterdir()):
        raise BlockedInput('Blocked_OutputDirectoryNonempty: '+str(output))
    output.mkdir(parents=True,exist_ok=True)
    ini=output/'canonical_wilson_MF.npz'; end=output/'wilson_at_MS.npz'
    _save(ini,C_full=result['C_initial'],C5_EFT1_MF=result['C5_initial'],
          beta_C_at_MF_16pi2=result['beta_at_MF'])
    _save(end,C_full=result['C_final'],C5_EFT1_MS=result['C5_final'],
          C_LLSS_at_MS=result['C_LLSS_at_MS'],
          C5_EFT1_MF=result['C5_initial'],
          C5_linearized_leading_log_diagnostic=result['leading_log_C5_linearized'],
          beta_C_at_MS_16pi2=result['beta_at_MS'])
    meta={'format':'t3-parallel-a-wilson-output-v1',**result['metadata'],
          'basis':basis.to_json(), 'provenance':provenance,
          'outputs':{'canonical_wilson_MF.npz':sha256(ini),
                     'wilson_at_MS.npz':sha256(end)},
          'C5_projection_definition':'C5[p,q]=4*C[L[p,1],L[q,1],H[2,R],H[2,R]]',
          'C5_not_smeft_after_scalar_matching':True,
          'blocked_physics':['Blocked_ADM_PhysicalNormalization',
                             'Blocked_GammaCCWeylSignedNormalization',
                             'Blocked_MatcheteRGBetaCompleteQuarticMap',
                             'Blocked_NativeOneLoopFHardMatching',
                             'Blocked_FullMassAndScalarEigenbasisForSpecialModels']}
    (output/'manifest.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return meta


def run_from_files(root:Path,model:str,background_npz:Path,background_json:Path,
                   boundary_npz:Path,boundary_json:Path,output:Path,*,
                   adm_variant='fonseca_eq22_six_term',solver='RK2',steps=4,
                   assume_formal_identity=False):
    root=Path(root);basis=build_basis(model)
    back=load_background(root,basis,Path(background_npz),Path(background_json))
    ini,src=load_boundary(root,basis,Path(boundary_npz),Path(boundary_json),
                          assume_formal_identity=assume_formal_identity)
    bm=json.loads(Path(background_json).read_text(encoding='utf-8-sig'))
    sm=json.loads(Path(boundary_json).read_text(encoding='utf-8-sig'))
    if abs(float(bm['MF_gev'])-float(sm['MF_gev']))>1e-8:
        raise BlockedInput('Blocked_BoundaryMFBackgroundMFDisagree')
    if sm.get('model')!=bm.get('model'):raise BlockedInput('Blocked_MultiModelInputs')
    out=run_wilson(basis,ini,back,float(bm['MF_gev']),float(bm['MS_gev']),
                   adm_variant=adm_variant,solver=solver,steps=steps)
    return write_results(out,basis,Path(output),{'input_boundary':src, 'input_background':back.provenance,
        'assume_formal_identity_used':assume_formal_identity,
        'source_repository':'Frankyang2002/T3neutrinomassmodelpipeline',
        'verified_public_main':'a944e0030b8ef24b23342d99e0d8f33cef3cffd5'})


def synthetic_case(model='A_-4',mf=1e5,ms=1e3,*, portal=0.02):
    """Self-contained FIxTURE, not a physical UV/RGBeta or Matchete boundary.

    All 16 carry an exact SU2xU1 gauge-invariant synthetic LLSS, a
    conjugate portal and an independently nonzero hard C5. These are
    algebraic fixtures, NOT source-normalized matched couplings.
    """
    basis=build_basis(model)
    c5=np.array([[1.5e-16+0.4e-16j,0.3e-16-0.2e-16j,0.1e-16],
                 [0.3e-16-0.2e-16j,1.7e-16+0.1e-16j,0.2e-16+0.1e-16j],
                 [0.1e-16,0.2e-16+0.1e-16j,1.3e-16-0.2e-16j]],complex)
    c=embed_c5(c5,basis)
    lam=np.zeros((basis.ns,)*4,float)
    from validation.rge.wilson.ward_and_synthetic import synthetic_invariants_synthetic_llss as synthetic_llss, synthetic_portal
    x=np.array([[2e-10+1e-10j,1e-10,0],[1e-10,3e-10,0],[0,0,2e-10-1e-10j]],complex)
    c+=synthetic_llss(basis,x)
    lam=synthetic_portal(basis,portal)
    # In the synthetic case gauge strengths are zero by choice, to isolate the
    # explicit quartic mixing; it is NOT an RGBeta running background.
    t=np.log([ms,mf]);y=np.zeros((2,basis.nf,basis.nf,basis.ns),complex)
    L=np.stack([lam,lam]);g=np.zeros((2,3))
    back=Background(basis,t,y,L,g,basis.generators(),
                    {'status':'SYNTHETIC_NoUVBInput','synthetic':True})
    return basis,c,back,{'MF_gev':mf,'MS_gev':ms,'C5_hard_nonzero':True,
                          'S1_S2_both_active':True,'not_physical':True}


def beta_small(c, point):
    """Six-term candidate ADM on a reduced lepton block with the omitted
    spectator contribution to scalar collinear running restored.
    Returns 16*pi^2 dC/dln(mu); no new certification."""
    from Numerical.running.WilsonBeta import six_term_beta_total
    small, correction = point
    scalar = np.einsum("bd,ijad->ijab", correction, c, optimize=True)
    return six_term_beta_total(c, small) + scalar + scalar.swapaxes(2, 3)


def check_reduction(c, full, small_point, *, lepton_block=None):
    """Compare the embedded reduced Wilson beta to its full-space derivative.

    The default map is the existing 45-Weyl SM ordering; a caller may supply
    explicit lepton indices for another basis. The real scalar dimension comes
    from the input tensor rather than the D(-2) 12-component benchmark.
    """
    from validation.rge.wilson.basis import F_LABELS
    from validation.matching.scalar.joint_scalar_source import two_model_joint_scalar_batch9_insist as insist
    from Numerical.running.WilsonBeta import six_term_beta_total
    if lepton_block is None:
        lepton_block = [i for i,label in enumerate(F_LABELS)
                        if label.startswith(("L[", "ec["))]
    block = np.asarray(lepton_block, dtype=int)
    nf, nf2, ns = np.asarray(full.yukawa).shape
    if (nf != nf2 or block.ndim != 1 or len(set(block)) != len(block)
            or np.any(block < 0) or np.any(block >= nf)
            or np.asarray(c).shape != (len(block), len(block), ns, ns)):
        raise ValueError("Incompatible reduced Wilson tensor / embedding")
    indices = np.ix_(block, block, np.arange(ns), np.arange(ns))
    full_c = np.zeros((nf, nf, ns, ns), complex)
    full_c[indices] = c
    derivative = six_term_beta_total(full_c, full)
    closure = np.zeros_like(derivative)
    closure[indices] = beta_small(c, small_point)
    scale = max(np.linalg.norm(closure), np.linalg.norm(derivative), 1e-300)
    err = float(np.linalg.norm(closure - derivative) / scale)
    insist(err < 1e-10, f"Reduced lepton block disagrees with full beta: {err:.3e}")
    return err

# strict_one_loop_batch2 reference
strict_one_loop_batch2_LOOP = 16.0 * math.pi**2
DEFAULT_ADM = 'fonseca_eq22_six_term'
SCOPE = 'strict_one_loop_included_topologies_not_complete_physical_matching'


def first_order_endpoint(tree: np.ndarray, hard: np.ndarray,
                         beta_channels: Mapping[str,np.ndarray], log_ratio: float
                         ) -> tuple[np.ndarray,dict[str,np.ndarray]]:
    """Pure full-tensor O(hbar) composition; never evolve O(hbar) hard once more.

    beta_channels are 16*pi**2*dC/dln(mu) evaluated ONLY at tree level.
    All arrays have the same tensor shape; no operator is projected/discarded.
    """
    tree=np.asarray(tree,complex)
    hard=np.asarray(hard,complex)
    if tree.ndim != 4 or tree.shape!=hard.shape or tree.shape[0]!=tree.shape[1] or tree.shape[2]!=tree.shape[3]:
        raise ValueError('Expected matching full psi2phi2 tree and hard tensors')
    if not np.isfinite(log_ratio) or not log_ratio < 0:
        raise ValueError('Need finite descending EFT1 logarithm ln(MS/MF)<0')
    if not np.isfinite(tree).all() or not np.isfinite(hard).all():
        raise ValueError('Nonfinite tree or hard Wilson')
    if not beta_channels:
        raise ValueError('Missing the complete candidate ADM channel inventory')
    changes={}
    for name, arr in beta_channels.items():
        if not isinstance(name,str) or not name or name in changes:
            raise ValueError('Invalid/duplicate beta channel name')
        beta=np.asarray(arr,complex)
        if beta.shape!=tree.shape or not np.isfinite(beta).all():
            raise ValueError(f'Incorrect ADM channel {name}')
        changes[name]=(log_ratio/strict_one_loop_batch2_LOOP)*beta
    total=sum(changes.values(), np.zeros_like(tree))
    strict=tree+hard+total
    if not np.isfinite(strict).all():
        raise FloatingPointError('Nonfinite strict one-loop Wilson')
    return strict,changes


def _norm(x:np.ndarray)->float:
    return float(np.linalg.norm(x))


def construct_strict_eft1(case, hard_c5:np.ndarray, *,
                          adm_variant:str=DEFAULT_ADM) -> tuple[dict,dict]:
    """Construct the one-loop-truncated full EFT1 Wilson endpoint.

    case is the *actual* Batch-1 MF input with its sourced hard triangle.
    The tree-level coefficient is reconstructed by removing ONLY its known
    Weinberg seed, leaving every LLSS component unchanged.
    """
    from validation.rge.wilson.basis import (
        embed_c5, project_c5, symmetry_residual)
    from validation.rge.wilson.ward_and_synthetic import _gauge_norm

    m_f=float(case.mf)
    m_s=float(case.ms)
    if not 0<m_s<m_f:
        raise ValueError('Incorrect EFT order MF>MS')
    hard_c5=np.asarray(hard_c5,complex)
    if hard_c5.shape!=(3,3) or not np.isfinite(hard_c5).all():
        raise ValueError('Hard MF contribution must be finite 3x3')
    if not np.allclose(hard_c5,hard_c5.T,rtol=1e-10,atol=1e-25):
        raise ValueError('Hard Weinberg coefficient must be complex symmetric')
    c_f=np.asarray(case.initial,complex)
    h=embed_c5(hard_c5,case.basis)
    c0=c_f-h
    c5_before,_=project_c5(c_f,case.basis)
    c5_tree,_=project_c5(c0,case.basis)
    if _norm(c5_before-hard_c5)>max(1e-23,1e-9*_norm(hard_c5)):
        raise ValueError('Batch-1 input MF hard boundary does not match stored hard C5')
    if _norm(c5_tree)>max(1e-23,1e-9*_norm(hard_c5)):
        raise ValueError('Reconstructed MF tree has a separate unrecognized Weinberg seed')
    if symmetry_residual(c0)>max(1e-24,1e-10*np.max(abs(c0))):
        raise ValueError('Reconstructed tree violates Wilson exchange symmetry')
    args=case.background.at(math.log(m_f))
    parts,backend=beta(c0,*args,variant=adm_variant)
    if set(parts)!=set(SYMMETRIC_TERMS):
        raise ValueError('ADM channel inventory changed')
    strict,changes=first_order_endpoint(c0,h,parts,math.log(m_s/m_f))
    gauges=_gauge_norm(strict,case.basis)
    if max(gauges.values())>1e-7:
        raise ValueError('Strict first-order endpoint violates gauge Ward identity '+str(gauges))
    c5_run=np.zeros((3,3),complex)
    channels={}
    for key in SYMMETRIC_TERMS:
        value,_res=project_c5(changes[key],case.basis)
        channels[key]=value
        c5_run+=value
    c5_strict,projection_residual=project_c5(strict,case.basis)
    c5_pred=c5_tree+hard_c5+c5_run
    if _norm(c5_strict-c5_pred)>max(1e-23,1e-9*_norm(c5_strict)):
        raise ValueError('Strict one-loop projection differs from hard + seven-channel running')
    data={'C_psi2phi2_tree0_mf':c0,
          'C_psi2phi2_hard_one_loop_mf':h,
          'C_psi2phi2_ms_strict_1loop':strict,
          'C5_MF_hard_fermion_triangle':hard_c5,
          'C5_MF_tree0':c5_tree,
          'C5_EFT1_strict_running_delta':c5_run,
          'C5_EFT1_MS_strict':c5_strict}
    for key,val in channels.items():
        data['C5_EFT1_strict_running_'+key]=val
    manifest={
        'mode':'strict_one_loop', 'scope':SCOPE,
        'mf_gev':m_f,'ms_gev':m_s,'log_ms_over_mf':math.log(m_s/m_f),
        'beta_model':adm_variant,'beta_backend':backend,
        'formula':'C0_MF + C_hard1_MF + log(MS/MF)/(16pi2)*beta(C0_MF)',
        'C0_is_MF_LLSS_from_B_without_one_loop_hard':True,
        'F_hard_C5_included_once':True,
        'F_hard_not_evolved_as_order_zero':True,
        'EFT1_renormalisable_running_background_order':'MF_frozen_for_strict_first_order_Wilson',
        'SMEFT_running_after_scalar_threshold':'existing_RGE_improved_SM_Weinberg',
        'C5_strict_vs_explicit_terms_relative':_norm(c5_strict-c5_pred)/max(_norm(c5_strict),1e-100),
        'C5_projection_residual':float(projection_residual),
        'ward_relative':gauges,
        'C5_norms':{k:_norm(data[k]) for k in (
            'C5_MF_hard_fermion_triangle','C5_EFT1_strict_running_delta','C5_EFT1_MS_strict')},
        'incomplete_finite_F_matching':True,'incomplete_finite_S_matching':True,
        'unverified_full_ADM':True,'physical_C5_certified':False}
    return data,manifest
