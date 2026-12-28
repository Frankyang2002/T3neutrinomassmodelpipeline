"""Independent validation calculations: joint threshold state.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import hashlib
import json
import math
from pathlib import Path
from typing import Any
from typing import Callable
import numpy as np
from Numerical.running import integrate_log_ivp as solve_ivp
from scipy.optimize import brentq
import re

# bc_joint_scalar_scale_v28 reference
bc_joint_scalar_scale_v28_MODELS = ("B_-1", "C_-1")
bc_joint_scalar_scale_v28_FORMAT = 't3-parallel-a-bc-joint-scalar-eft1-threshold-state-v28'
bc_joint_scalar_scale_v28_STATUS = 'CandidateEFT1BothScalarsRunningAtOneCommonScale_NoPhysicalScalarMatching'
bc_joint_scalar_scale_v28_ORDER = 'UV -> integrate out ALL fermions -> integrate out ALL scalars -> SMEFT'

class JointScaleBlocked(ValueError):
    pass


def bc_joint_scalar_scale_v28_need(cond: Any, message: str) -> None:
    if not bool(cond):
        raise JointScaleBlocked('Workstream A v28: ' + message)


def bc_joint_scalar_scale_v28_sha(path: Path) -> str:
    bc_joint_scalar_scale_v28_need(path.is_file(), 'missing source file: '+str(path))
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bc_joint_scalar_scale_v28_read(path: Path) -> dict:
    bc_joint_scalar_scale_v28_need(path.is_file(), 'missing input file: '+str(path))
    result = json.loads(path.read_text(encoding='utf-8-sig'), parse_constant=lambda s: (_ for _ in ()).throw(JointScaleBlocked('nonfinite JSON '+s)))
    bc_joint_scalar_scale_v28_need(isinstance(result, dict), 'JSON object required')
    return result


def bc_joint_scalar_scale_v28_checked_complex(x: Any, name: str) -> complex:
    bc_joint_scalar_scale_v28_need(isinstance(x, dict) and set(x)=={'real','imag'}, 'bad complex pair '+name)
    z=complex(float(x['real']),float(x['imag']))
    bc_joint_scalar_scale_v28_need(math.isfinite(z.real) and math.isfinite(z.imag),'nonfinite '+name)
    return z


def joint_scale_from_running(t_low: float, t_high: float,
                             eigenvalues: Callable[[float], np.ndarray],
                             *, scheme: str = 'geometric', samples: int = 81) -> dict:
    """Locate mu_S = sqrt(mX(mu_S)*mY(mu_S)) (or mY, when requested).

    Require one isolated, bracketed sign crossing. The "upper" prescription
    matches both scalars simultaneously at the Y mass; no intermediate EFT2.
    """
    bc_joint_scalar_scale_v28_need(scheme in ('geometric','upper'),'unknown joint scalar scale prescription')
    bc_joint_scalar_scale_v28_need(math.isfinite(t_low) and math.isfinite(t_high) and t_high > t_low,
         'invalid EFT1 logarithmic scale interval')
    bc_joint_scalar_scale_v28_need(11<=samples<=1001,'invalid root bracket sampling')
    evaluation_count=0
    def evaluate(t:float)->tuple[float,np.ndarray]:
        nonlocal evaluation_count
        evaluation_count+=1
        eig=np.asarray(eigenvalues(t),dtype=float)
        bc_joint_scalar_scale_v28_need(eig.shape==(2,) and np.isfinite(eig).all() and np.all(eig>0)
             and eig[0]<=eig[1],'tachyonic, nonfinite or unordered mixed-scalar eigenvalues')
        log_masses=.5*np.log(eig)
        target=.5*(log_masses[0]+log_masses[1]) if scheme=='geometric' else log_masses[1]
        return t-target,eig
    grid=np.linspace(t_low,t_high,samples)
    values=np.asarray([evaluate(float(t))[0] for t in grid])
    crosses=np.flatnonzero(values[:-1]*values[1:]<0)
    zeros=np.flatnonzero(np.abs(values)<1e-12)
    bc_joint_scalar_scale_v28_need(len(crosses)+len(zeros)==1, 'matching-scale root missing or non-unique in EFT1 interval')
    if len(zeros)==1:
        tstar=float(grid[zeros[0]])
    else:
        i=int(crosses[0]);tstar=brentq(lambda t:evaluate(float(t))[0],float(grid[i]),float(grid[i+1]),xtol=2e-13,rtol=1e-13)
    residual,eig=evaluate(tstar)
    mu=math.exp(tstar)
    mx,my=np.sqrt(eig)
    bc_joint_scalar_scale_v28_need(abs(residual)<1e-10 and t_low<=tstar<=t_high,'joint root residual/interval invalid')
    return {'matching_scale_gev':mu,'scheme':scheme,
            'self_consistent_root_log_residual':abs(residual),
            'mX_gev':float(mx),'mY_gev':float(my),
            'scalar_mass_squared_eigenvalues_gev2':eig.tolist(),
            'log_mu_over_mX':math.log(mu/mx),
            'log_mu_over_mY':math.log(mu/my),
            'log_mY_over_mX':math.log(my/mx),
            'max_absolute_scalar_matching_log':max(abs(math.log(mu/mx)),abs(math.log(mu/my))),
            'sample_count':samples,'function_evaluations':evaluation_count,
            'two_scalar_eigenstates_both_retained_in_EFT1_until_matching':True,
            'intermediate_single_scalar_EFT2_used':False}


def compare_endpoint(actual: np.ndarray, reference: np.ndarray, *, tol:float=2e-6)->float:
    a=np.asarray(actual,dtype=float);b=np.asarray(reference,dtype=float)
    bc_joint_scalar_scale_v28_need(a.shape==b.shape and a.ndim==1 and np.isfinite(a).all() and np.isfinite(b).all(),
         'saved EFT1 endpoint array invalid')
    err=float(np.linalg.norm(a-b)/max(1.,np.linalg.norm(b)))
    bc_joint_scalar_scale_v28_need(err<tol, 'replayed EFT1 1 TeV endpoint does not match saved candidate result')
    return err


def _imports():
    from validation.rge.workflows import RunGeneralT3QuadraticEFT1 as qeft
    from validation.matching.mixed import RunT3BCFullScalarMassEFT1 as full
    from validation.rge.legacy import IntermediateEFTRunning as s34
    from validation.rge.legacy import FermionThresholdHandoff as s33
    from validation.matching import bc_mass_checks as closure
    from Numerical.running.conditional.GeneralT3ScalarRGState import (
        GeneralT3ScalarRGState,load_registry,pack_general_scalar_state,
        registry_model,unpack_general_scalar_state)
    from Numerical.matching.mass_basis.ScalarMassBasis import load_manifest, quadratic_kind, quadratic_mass_hessian
    from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis, verify_su2_covariance
    return (qeft,full,s34,s33,closure,GeneralT3ScalarRGState,load_registry,
            pack_general_scalar_state,registry_model,unpack_general_scalar_state,
            load_manifest,quadratic_kind,quadratic_mass_hessian,MixedDoubletMassBasis,verify_su2_covariance)


def verify_saved_beta_sources(saved: dict, files: dict[str,Path]) -> None:
    """Recheck live beta/registry/manifest hashes recorded by older Windows/POSIX qeft.

    Compare full normalized paths; unlike a basename lookup, collisions and
    unrelated source with the same filename cannot pass this check.
    """
    recorded=saved.get('input_sha256')
    bc_joint_scalar_scale_v28_need(isinstance(recorded,dict),'missing saved quadratic EFT1 source hashes')
    normalized={}
    for key,value in recorded.items():
        bc_joint_scalar_scale_v28_need(isinstance(key,str) and isinstance(value,str) and len(value)==64 and
             all(c in '0123456789abcdef' for c in value),
             'invalid saved EFT1 source digest')
        canonical=key.replace('\\','/').casefold()
        bc_joint_scalar_scale_v28_need(canonical not in normalized,'duplicate normalized source hash paths')
        normalized[canonical]=value
    for name,path in files.items():
        key=str(path).replace('\\','/').casefold()
        bc_joint_scalar_scale_v28_need(normalized.get(key)==bc_joint_scalar_scale_v28_sha(Path(path)),
             'saved quadratic EFT1 source changed: '+name)


def _stage33_or_saved_qeft(model: str, backend: str, root: Path, *,
                           stage33_dir: Path, qeft_dir: Path,
                           mass_dir: Path, higgs_mass_squared:float,
                           mu2_fraction:float, mu2_phase:float):
    (qeft,full,s34,s33,closure,GeneralState,load_registry,pack,reg_model,unpack,
     load_manifest,quadratic_kind,hessian,Basis,gauge_check)=_imports()
    registry=load_registry(qeft.REGISTRY)
    manifest=load_manifest(qeft.MANIFEST)
    sources={'registry':Path(qeft.REGISTRY),'manifest':Path(qeft.MANIFEST)}
    tag=s34.safe_model(model)
    beta_q=Path(qeft_dir)/f'{tag}_eft1_quadratic_live_rgbeta.json'
    sources['native_full_quartic_quadratic_beta']=beta_q
    if backend=='five_mass':
        _,baseline,sidecar,reused,hashes=s34.verify_boundary(model,stage33_dir)
        info=reg_model(registry,baseline.representation)
        bc_joint_scalar_scale_v28_need(quadratic_kind(manifest,model)=='mixed', 'five_mass B/C quadratic kind changed')
        bc_joint_scalar_scale_v28_need(set(sidecar)=={x['name'] for x in info['new_rgbeta_symbols']}
             and set(reused)=={x['existing_name'] for x in info['preexisting_rgbeta_symbols']},
             'incomplete Stage33 quartic couplings')
        state=GeneralState(baseline,{k:qeft.decode_complex(z,k) for k,z in sidecar.items()}).validated(registry)
        ybase,layout=pack(state,registry)
        bc_joint_scalar_scale_v28_need(min(baseline.mS1Sq,baseline.mS2Sq)>0,'nonpositive Stage33 scalar masses')
        mu2=mu2_fraction*min(baseline.mS1Sq,baseline.mS2Sq)*complex(math.cos(mu2_phase),math.sin(mu2_phase))
        y0=np.r_[ybase,mu2.real,mu2.imag,higgs_mass_squared]
        report=qeft.checked_payload(model,baseline.representation,'mixed',layout,registry,beta_q)
        mass_file=Path(mass_dir)/f'{tag}_eft1_full_mass_v1.json'
        sources['native_five_scalar_mass_betas']=mass_file
        mass_payload=closure.read_payload(mass_file)
        betas=full.merge_beta_reports(report,closure.check_payload(mass_payload,model,'EFT1'),layout.names)
        rhs=lambda t,y:full.beta_derivative(np.asarray(y),mu_gev=math.exp(t),layout=layout,registry=registry,betas=betas)
        saved=None
        mu_start=float(baseline.mu_gev)
    elif backend=='quadratic_only':
        savedfile=Path(qeft_dir)/f'{tag}_eft1_quadratic_running.json'
        sources['saved_candidate_quadratic_run']=savedfile
        saved=bc_joint_scalar_scale_v28_read(savedfile)
        bc_joint_scalar_scale_v28_need(saved.get('format')==qeft.FORMAT and
             saved.get('status')=='CandidateQuadraticAndFullQuarticEFT1Integrated' and
             saved.get('model')==model and saved.get('quadratic_kind')=='mixed' and
             saved.get('physical_matchete_rgbeta_mapping_certified') is False and
             saved.get('scalar_mass_threshold_matching_performed') is False and
             saved.get('wilson_coefficient_matching_performed') is False,
             'saved quadratic EFT1 evidence incompatible or overclaimed')
        baseline=s34.decode_intermediate_state(saved['initial_baseline'])
        state=GeneralState(baseline,{k:qeft.decode_complex(z,k) for k,z in saved['initial_new_quartics'].items()}).validated(registry)
        ybase,layout=pack(state,registry)
        mu2=bc_joint_scalar_scale_v28_checked_complex(saved['mu2_initial_gev2'],'mu2_initial_gev2')
        y0=np.r_[ybase,mu2.real,mu2.imag]
        report=qeft.checked_payload(model,baseline.representation,'mixed',layout,registry,beta_q)
        bc_joint_scalar_scale_v28_need(set(saved.get('beta_keys',[]))==set(report),'saved beta inventory differs from current native RGBeta')
        verify_saved_beta_sources(saved,{'native_beta':beta_q, 'registry':Path(qeft.REGISTRY),
                                         'manifest':Path(qeft.MANIFEST)})
        rhs=lambda t,y:qeft.derivative(np.asarray(y),scale_gev=math.exp(t),layout=layout,kind='mixed',registry=registry,report=report)
        mu_start=float(baseline.mu_gev)
    else:
        raise JointScaleBlocked('unknown backend')
    bc_joint_scalar_scale_v28_need(abs(mu_start-1e5)/1e5<1e-12, 'fermion threshold must be 1e5 GeV for this Stage33 candidate')
    return locals()


def run_model(root:Path, model:str, *,backend:str='auto',scheme:str='geometric',
              qeft_dir:Path|None=None,mass_dir:Path|None=None,stage33_dir:Path|None=None,
              higgs_mass_squared:float=-7800.,mu2_fraction:float=.01,mu2_phase:float=.6,
              rtol:float=1e-8,atol:float=1e-11)->dict:
    root=Path(root).resolve()
    bc_joint_scalar_scale_v28_need(model in bc_joint_scalar_scale_v28_MODELS,'only B_-1 and C_-1 supported')
    bc_joint_scalar_scale_v28_need(backend in ('auto','five_mass','quadratic_only'),'unknown RGE backend')
    bc_joint_scalar_scale_v28_need(math.isfinite(higgs_mass_squared) and math.isfinite(mu2_fraction)
         and 0<=mu2_fraction<=.45 and math.isfinite(mu2_phase),'invalid mass benchmark')
    bc_joint_scalar_scale_v28_need(0<rtol<=1e-6 and 0<atol<=1e-7,'unsupported integration tolerances')
    qeft_dir=Path(qeft_dir or root/'output/general_t3_quadratic_eft1')
    mass_dir=Path(mass_dir or root/'output/audits/workstream_b_bc_full_mass')
    # The Stage33 DATA directory is defined by the installed repository,
    # rather than guessed from old and potentially stale report filenames.
    if stage33_dir is None:
        from validation.rge.legacy import IntermediateEFTRunning as s34
        stage33_dir=Path(s34.DATA)
    else:stage33_dir=Path(stage33_dir)
    tag=model.replace('-','m').replace('+','p')
    mass_path=mass_dir/f'{tag}_eft1_full_mass_v1.json'
    qrun_path=qeft_dir/f'{tag}_eft1_quadratic_running.json'
    if backend=='auto':
        backend='five_mass' if mass_path.is_file() else 'quadratic_only'
    bc_joint_scalar_scale_v28_need(backend!='five_mass' or mass_path.is_file(),
         f'missing native full-mass beta {mass_path}; run existing Workstream B export or use --backend quadratic_only')
    bc_joint_scalar_scale_v28_need(backend!='quadratic_only' or qrun_path.is_file(),
         f'missing saved candidate quadratic EFT1 {qrun_path}; generate via validation.rge.workflows.RunGeneralT3QuadraticEFT1')
    ctx=_stage33_or_saved_qeft(model,backend,root,stage33_dir=stage33_dir,
                               qeft_dir=qeft_dir,mass_dir=mass_dir,
                               higgs_mass_squared=higgs_mass_squared,
                               mu2_fraction=mu2_fraction,mu2_phase=mu2_phase)
    rhs=ctx['rhs'];y0=ctx['y0'];layout=ctx['layout'];registry=ctx['registry']
    unpack=ctx['unpack'];Basis=ctx['Basis'];gauge_check=ctx['gauge_check'];hessian=ctx['hessian']
    s34=ctx['s34'];manifest=ctx['manifest'];sources=ctx['sources'];qeft=ctx['qeft']
    stop=float(s34.STOP)
    mu0=ctx['mu_start']
    bc_joint_scalar_scale_v28_need(0<stop<mu0,'invalid candidate EFT1 integration scale interval')
    sol=solve_ivp(rhs,(math.log(mu0),math.log(stop)),y0,method='DOP853',
                  rtol=rtol,atol=atol,dense_output=True)
    bc_joint_scalar_scale_v28_need(sol.success and sol.sol is not None and np.isfinite(sol.y).all(),
         'candidate EFT1 RG integration failed: '+str(sol.message))
    def state_at(t:float):
        z=np.asarray(sol.sol(t),dtype=float)
        bc_joint_scalar_scale_v28_need(z.shape==y0.shape and np.isfinite(z).all(),'invalid dense EFT1 state')
        st=unpack(z[:layout.size],layout,registry,uv=False,mu_gev=math.exp(t))
        mix=complex(z[layout.size],z[layout.size+1])
        basis=Basis.build(model,float(st.baseline.mS1Sq),float(st.baseline.mS2Sq),mix)
        bc_joint_scalar_scale_v28_need(not basis.tachyonic,'tachyon at sampled EFT1 scale')
        return z,st,basis
    # Existing candidate endpoint is verified only in the backend that shares
    # its four-mass-coordinate beta system. The 5-mass benchmark is independent.
    qsaved=ctx['saved']
    endpoint_residual=None
    if qsaved is not None:
        z,st,be=state_at(math.log(stop))
        endpoint_residual=compare_endpoint(np.array([st.baseline.mS1Sq,st.baseline.mS2Sq,
                              be.mu_sq.real,be.mu_sq.imag]),
                       np.array([qsaved['final_baseline']['mS1Sq'],
                                 qsaved['final_baseline']['mS2Sq'],
                                 bc_joint_scalar_scale_v28_checked_complex(qsaved['mu2_final_gev2'],'final_mu').real,
                                 bc_joint_scalar_scale_v28_checked_complex(qsaved['mu2_final_gev2'],'final_mu').imag]))
        for name,zval in st.extra.items():
            bc_joint_scalar_scale_v28_need(name in qsaved['final_new_quartics'],'missing saved new quartic: '+name)
            ref=bc_joint_scalar_scale_v28_checked_complex(qsaved['final_new_quartics'][name],name)
            bc_joint_scalar_scale_v28_need(abs(zval-ref)<2e-6*max(1.,abs(ref)),
                 'saved new-quartic endpoint mismatch: '+name)
    joint=joint_scale_from_running(math.log(stop),math.log(mu0),
           lambda t:state_at(t)[2].eigenvalues_sq,scheme=scheme)
    other_scheme='upper' if scheme=='geometric' else 'geometric'
    other_joint=joint_scale_from_running(math.log(stop),math.log(mu0),
           lambda t:state_at(t)[2].eigenvalues_sq,scheme=other_scheme)
    bc_joint_scalar_scale_v28_need(other_joint['matching_scale_gev'] >= joint['matching_scale_gev'] if scheme=='geometric'
         else other_joint['matching_scale_gev'] <= joint['matching_scale_gev'],
         'common-scale scheme ordering inconsistent')
    mu=joint['matching_scale_gev']
    _,st,basis=state_at(math.log(mu))
    bc_joint_scalar_scale_v28_need(mu<mu0 and mu>stop, 'common scale outside usable interval')
    gauge_error=float(gauge_check(basis,trials=20,seed=2812))
    independent=hessian(manifest,model,basis.m_s1_sq,basis.m_s2_sq,basis.mu_sq)
    reference=np.repeat(basis.eigenvalues_sq,4)
    eig=np.asarray(independent['mass_squared_eigenvalues_gev2'],dtype=float)
    bc_joint_scalar_scale_v28_need(eig.shape==(8,) and np.allclose(eig,reference,rtol=3e-11,atol=4e-6),
         'independent Cartesian-real scalar Hessian disagrees with complex mass basis')
    U=np.asarray(basis.U,dtype=complex)
    projectors=[np.outer(U[:,i],U[:,i].conj()) for i in range(2)]
    bc_joint_scalar_scale_v28_need(np.allclose(sum(projectors),np.eye(2),atol=2e-12) and
         np.allclose(projectors[0]@projectors[1],np.zeros((2,2)),atol=2e-12),
         'joint scalar eigenprojectors incomplete')
    from validation.rge.legacy import FermionThresholdHandoff as s33
    quartics={k:s33.json_state(z) for k,z in st.extra.items()}
    result={'format':bc_joint_scalar_scale_v28_FORMAT,'status':bc_joint_scalar_scale_v28_STATUS,'model':model,'backend':backend,
       'backend_full_higgs_mass_beta':backend=='five_mass',
       'source_mass_parameters_at_start':{'mu2_fraction':mu2_fraction,'mu2_phase':mu2_phase,
                                          'mHSq_gev2':higgs_mass_squared} if backend=='five_mass'
                      else {'taken_from_saved_candidate_quadratic_eft1':True},
       'different_benchmark_from_v21_v27_possible':True,
       'EFT_order':bc_joint_scalar_scale_v28_ORDER,'mu_fermion_first_gev':mu0,
       'mu_saved_candidate_endpoint_gev':stop,
       'common_scalar_matching_scale':joint,
       'other_joint_scale_scheme':other_joint,
       'state_at_common_scale':{'mu_gev':mu,'base':s33.json_state(st.baseline),
                    'extra_quartics':quartics,
                    'muT3GeneralS1S2_gev2':s33.json_state(basis.mu_sq),
                    'mHSq_gev2':float(sol.sol(math.log(mu))[layout.size+2]) if backend=='five_mass' else None,
                    'mass_basis':basis.info()},
       'native_scalar_component_tensor_transport_repeated_here':False,
       'independent_real_hessian_spectrum_verified':True,
       'epsilon_SU2_covariance_max_absolute_error':gauge_error,
       'scalar_eigenprojectors_complete':True,
       'saved_quadratic_endpoint_relative_residual':endpoint_residual,
       'one_loop_beta_convention':'16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g',
       'rge_solver':'scipy solve_ivp DOP853 dense_output',
       'rge_nfev':int(sol.nfev),'rge_rtol':rtol,'rge_atol':atol,
       'source_sha256':{k:bc_joint_scalar_scale_v28_sha(v) for k,v in sources.items()},
       'source_files':{k:Path(v).resolve().relative_to(root).as_posix() for k,v in sources.items()},
       'certification':{'all_two_scalar_eigenstates_retained_to_common_matching_scale':True,
         'physical_Matchete_RGBeta_coupling_dictionary':False,
         'fermion_threshold_Wilson_boundary_computed':False,
         'signed_GammaCC_to_Weyl':False,'full_one_loop_dim5_ADM':False,
         'joint_two_scalar_threshold_Wilson_matching_performed':False,
         'physical_SMEFT_C5_generated':False,'physical_Wilson_evolution_authorized':False}}
    return result

# bc_joint_scalar_scale_audit_v29 reference
F28 = bc_joint_scalar_scale_v28_FORMAT
S28 = bc_joint_scalar_scale_v28_STATUS
bc_joint_scalar_scale_audit_v29_ORDER = bc_joint_scalar_scale_v28_ORDER
bc_joint_scalar_scale_audit_v29_MODELS = bc_joint_scalar_scale_v28_MODELS
bc_joint_scalar_scale_audit_v29_need = bc_joint_scalar_scale_v28_need
bc_joint_scalar_scale_audit_v29_sha = bc_joint_scalar_scale_v28_sha
bc_joint_scalar_scale_audit_v29_read = bc_joint_scalar_scale_v28_read
bc_joint_scalar_scale_audit_v29_checked_complex = bc_joint_scalar_scale_v28_checked_complex

bc_joint_scalar_scale_audit_v29_FORMAT='t3-parallel-a-bc-joint-threshold-state-readiness-v29'
bc_joint_scalar_scale_audit_v29_STATUS='TwoScalarCommonEFT1ScaleStatesReauthenticated_C5AndScalarMatchingBlocked'


def source_paths(root: Path, report: dict)->dict[str,Path]:
    root=Path(root).resolve()
    paths=report.get('source_files');hashes=report.get('source_sha256')
    bc_joint_scalar_scale_audit_v29_need(isinstance(paths,dict) and set(paths)==set(hashes or {}) and len(paths)>=3,
         'missing source path/digest inventory')
    result={}
    for key,value in paths.items():
        bc_joint_scalar_scale_audit_v29_need(isinstance(key,str) and isinstance(value,str)
             and len(value)<350 and '\\' not in value and ':' not in value,
             'invalid provenance source path')
        parts=value.split('/')
        bc_joint_scalar_scale_audit_v29_need(all(part not in ('','.','..') for part in parts) and not value.startswith('/'),
             'source escapes repository')
        path=(root / Path(*parts)).resolve()
        bc_joint_scalar_scale_audit_v29_need(path.is_relative_to(root), 'source path resolves outside repository')
        recorded=hashes.get(key)
        bc_joint_scalar_scale_audit_v29_need(isinstance(recorded,str) and bool(re.fullmatch('[0-9a-f]{64}',recorded)) and
             bc_joint_scalar_scale_audit_v29_sha(path)==recorded,'stale source hash: '+value)
        result[key]=path
    return result


def audit_model(root:Path,report:dict)->dict:
    model=report.get('model')
    bc_joint_scalar_scale_audit_v29_need(report.get('format')==F28 and report.get('status')==S28 and
         model in bc_joint_scalar_scale_audit_v29_MODELS and report.get('EFT_order')==bc_joint_scalar_scale_audit_v29_ORDER,
         'unknown or incorrect EFT1 source report')
    certification=report.get('certification')
    for field in ('physical_Matchete_RGBeta_coupling_dictionary',
                  'fermion_threshold_Wilson_boundary_computed',
                  'signed_GammaCC_to_Weyl','full_one_loop_dim5_ADM',
                  'joint_two_scalar_threshold_Wilson_matching_performed',
                  'physical_SMEFT_C5_generated','physical_Wilson_evolution_authorized'):
        bc_joint_scalar_scale_audit_v29_need(isinstance(certification,dict) and certification.get(field) is False,
             'unsupported physics authorization: '+field)
    bc_joint_scalar_scale_audit_v29_need(certification.get('all_two_scalar_eigenstates_retained_to_common_matching_scale') is True and
         report.get('native_scalar_component_tensor_transport_repeated_here') is False and
         report.get('independent_real_hessian_spectrum_verified') is True and
         report.get('scalar_eigenprojectors_complete') is True,
         'missing full-scalar source-frame checks')
    bc_joint_scalar_scale_audit_v29_need(report.get('backend') in ('five_mass','quadratic_only') and
         report.get('backend_full_higgs_mass_beta') is (report['backend']=='five_mass'),
         'incorrect beta backend class')
    if report['backend']=='quadratic_only':
        bc_joint_scalar_scale_audit_v29_need(report.get('state_at_common_scale',{}).get('mHSq_gev2') is None,
             'quadratic-only audit pretends to evolve Higgs mass')
        bc_joint_scalar_scale_audit_v29_need(report.get('saved_quadratic_endpoint_relative_residual') is not None and
             0<=report['saved_quadratic_endpoint_relative_residual']<2e-6,
             'missing saved quadratic endpoint replay check')
    else:
        bc_joint_scalar_scale_audit_v29_need(math.isfinite(report.get('state_at_common_scale',{}).get('mHSq_gev2',float('nan'))),
             'full Higgs mass beta missing from five-mass state')
    muF=float(report['mu_fermion_first_gev']);mu0=float(report['mu_saved_candidate_endpoint_gev'])
    bc_joint_scalar_scale_audit_v29_need(muF>mu0>0 and muF==1e5 and mu0==1e3,'candidate EFT1 scale hierarchy changed')
    data=report.get('common_scalar_matching_scale');other=report.get('other_joint_scale_scheme')
    bc_joint_scalar_scale_audit_v29_need(isinstance(data,dict) and isinstance(other,dict) and
         {data.get('scheme'),other.get('scheme')}=={'geometric','upper'},
         'both common-scale prescriptions must be sampled')
    for item in (data,other):
        mu=float(item.get('matching_scale_gev',float('nan')))
        mx=float(item.get('mX_gev',float('nan')))
        my=float(item.get('mY_gev',float('nan')))
        bc_joint_scalar_scale_audit_v29_need(all(math.isfinite(x) and x>0 for x in (mu,mx,my)) and
             mu0<mu<muF and mx<=my,'nonpositive/unordered scalar spectrum')
        bc_joint_scalar_scale_audit_v29_need(abs(float(item['self_consistent_root_log_residual']))<1e-9 and
             abs(math.log(mu/mx)-item['log_mu_over_mX'])<1e-10 and
             abs(math.log(mu/my)-item['log_mu_over_mY'])<1e-10,
             'joint crossing logs inconsistent')
        if item['scheme']=='geometric':
            bc_joint_scalar_scale_audit_v29_need(abs(math.log(mu)-.5*(math.log(mx)+math.log(my)))<1e-9,
                 'geometric common scale fails self-consistency')
        else:
            bc_joint_scalar_scale_audit_v29_need(abs(math.log(mu/my))<1e-9,'upper common scale fails self-consistency')
        bc_joint_scalar_scale_audit_v29_need(item.get('two_scalar_eigenstates_both_retained_in_EFT1_until_matching') is True and
             item.get('intermediate_single_scalar_EFT2_used') is False,
             'invalid EFT scalar decoupling order')
    actual=report.get('state_at_common_scale',{})
    bc_joint_scalar_scale_audit_v29_need(abs(actual.get('mu_gev',-1)-data['matching_scale_gev'])<2e-8*data['matching_scale_gev'],
         'state at wrong RGE scale')
    basis=actual.get('mass_basis',{})
    eig=np.asarray(basis.get('masses_squared_gev2',[]),float)
    u=basis.get('unitary_flavour_rotation_U',{})
    bc_joint_scalar_scale_audit_v29_need(eig.shape==(2,) and np.isfinite(eig).all() and np.all(eig>0),
         'mass basis eigenvalues invalid')
    bc_joint_scalar_scale_audit_v29_need(np.allclose(eig,data['scalar_mass_squared_eigenvalues_gev2'],rtol=2e-11,atol=3e-7),
         'mass basis eigenvalues differ from self-consistent crossing')
    bc_joint_scalar_scale_audit_v29_need(basis.get('matchete_field_redefinition_installed') is False and
         basis.get('threshold_matching_performed') is False,
         'new matching falsely reported')
    bc_joint_scalar_scale_audit_v29_need(isinstance(u,dict) and set(u)=={'real','imag'},'invalid eigenbasis U representation')
    U=np.asarray(u['real'],float)+1j*np.asarray(u['imag'],float)
    bc_joint_scalar_scale_audit_v29_need(U.shape==(2,2) and np.isfinite(U).all() and
         np.allclose(U.conj().T@U,np.eye(2),atol=3e-12),
         'joint scalar mass basis U not unitary')
    A=basis['mass_squared_flavour_matrix_gev2']
    amat=np.asarray(A['real'],float)+1j*np.asarray(A['imag'],float)
    bc_joint_scalar_scale_audit_v29_need(amat.shape==(2,2) and np.isfinite(amat).all() and
         np.allclose(U.conj().T@amat@U,np.diag(eig),atol=5e-5,rtol=2e-11),
         'joint eigenbasis does not diagonalise saved mass matrix')
    bc_joint_scalar_scale_audit_v29_need(float(report['epsilon_SU2_covariance_max_absolute_error'])<3e-12,
         'SU2 epsilon covariance failed')
    paths=source_paths(root,report)
    return {'model':model,'backend':report['backend'],
        'common_muS_gev':data['matching_scale_gev'],
        'scalar_masses_gev':[data['mX_gev'],data['mY_gev']],
        'max_log':data['max_absolute_scalar_matching_log'],
        'upper_muS_gev':other['matching_scale_gev'],
        'source_file_count':len(paths),
        'candidate_renormalizable_EFT1_state_revalidated':True,
        'physical_C5_boundary_missing':True}


def audit(root:Path,a:dict,b:dict)->dict:
    bc_joint_scalar_scale_audit_v29_need({a.get('model'),b.get('model')}==set(bc_joint_scalar_scale_audit_v29_MODELS),'need B_-1 and C_-1 jointly')
    results={d['model']:audit_model(root,d) for d in (a,b)}
    return {'format':bc_joint_scalar_scale_audit_v29_FORMAT,'status':bc_joint_scalar_scale_audit_v29_STATUS,'models':results,'models_checked':2,
            'single_joint_scalar_threshold_for_each_model':True,
            'intermediate_single_eigenstate_EFT2_not_used':True,
            'certification':{'EFT_order':bc_joint_scalar_scale_audit_v29_ORDER,'physical_fermion_Wilson_boundary':False,
                'full_one_loop_Wilson_ADM':False,'signed_Weyl_normalization':False,
                'all_scalar_matching_done':False,'SMEFT_C5_generated':False,
                'physical_Wilson_evolution_authorized':False}}
