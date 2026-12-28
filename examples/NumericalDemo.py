"""Deterministic synthetic algebra fixtures. NOT native A/B physics results.

Generates a full, nontrivial real quartic, complex full flavour Wilson,
non-degenerate scalar mass eigenvalues, explicit special-state phases,
and exact Weinberg-template contraction by an engineered synthetic HHSS
channel. This is a test of numerical plumbing, NOT gauge completeness.
"""
from __future__ import annotations
from hashlib import sha256
from pathlib import Path
from itertools import permutations
import json
import numpy as np
from Numerical.matching.mass_basis.ScalarMassBasis import ALL_MODELS, from_parameters, normalize_model, n_real, scalar_labels
from Numerical.matching.ScalarMatching import master_weinberg_template, b0bar, _assign_hhss_full
from Numerical.sources.Endpoint import W_FORMAT,B_FORMAT,W_CONVENTION,Q_CONVENTION, _write_npz


def _sha(path:Path)->str:return sha256(path.read_bytes()).hexdigest()


def _quartic_sectors(n:int)->np.ndarray:
    """Small extra HHHH, SSSS, S1/S2 terms, all real symmetric."""
    size=n+4
    q=np.zeros((size,)*4)
    eye=np.eye(size)
    # Synthetic O(N) invariant quartic; all internal cross-scalar channels kept.
    for a in range(size):
        for b in range(size):
            for c in range(size):
                for d in range(size):
                    q[a,b,c,d]=.008*(eye[a,b]*eye[c,d]+eye[a,c]*eye[b,d]+eye[a,d]*eye[b,c])
    return q


def make_fixture(model:str, directory:Path, *, mu_f:float=100000.,
                 mu_s:float=1000.) -> tuple[Path,Path]:
    """Make A/B-like full inputs that are coherently PROVEN synthetic only."""
    model=normalize_model(model)
    n=n_real(model)
    special=model in ('B_-1','C_-1','A_-2','A_+0','D_-2','D_+0','E_-2','E_+0')
    mu=(1.1e5 + 0.7e5j) if special else None
    mass=from_parameters(model,1.8e6,2.5e6,mu_sq=mu)
    M=mass.mass2_canonical_gev2
    ev,U=np.linalg.eigh(M)
    if len(ev)<4:raise RuntimeError('Need >=4 real heavy fields')
    B=np.array([[b0bar(ev[a],ev[b],mu_s) for b in range(4)] for a in range(4)])
    if np.any(abs(B)<1e-10):raise RuntimeError('Synthetic sample accidental B0 zero')
    T=master_weinberg_template()
    Kheavy=np.array([[.72+.11j,.17-.08j,.05+.02j],
                     [.17-.08j,.55-.09j,.09+.04j],
                     [.05+.02j,.09+.04j,.48+.03j]])*1e-12
    Kevolved=Kheavy*(1.03+.02j)
    Cmass=np.zeros((3,3,2,2,n,n),complex)
    Cmass_tree=np.zeros_like(Cmass)
    Cmass[..., :4,:4]=np.einsum('fg,ijab->fgijab',Kevolved,T)
    Cmass_tree[..., :4,:4]=np.einsum('fg,ijab->fgijab',Kheavy,T)
    # Rotating the two scalar legs to the background real-field basis.
    Cback=np.einsum('fgijab,ka,lb->fgijkl',Cmass,U,U,optimize=True)
    Cback_tree=np.einsum('fgijab,ka,lb->fgijkl',Cmass_tree,U,U,optimize=True)
    # A source for special models uses named native coordinates. B is Cartesian.
    R=mass.R_canonical_from_native.T
    Csrc=np.einsum('fgijab,ka,lb->fgijkl',Cback,R,R,optimize=True)
    Csrc_tree=np.einsum('fgijab,ka,lb->fgijkl',Cback_tree,R,R,optimize=True)
    # Engineer a B0-weighted synthetic quartic to give EXACT Weinberg shape.
    qmass=np.zeros((4,4,n,n))
    strength=.19
    for A in range(4):
        for Bidx in range(4):
            for a in range(4):
                for b in range(4):
                    qmass[A,Bidx,a,b]=strength*((A==a and Bidx==b)+(A==b and Bidx==a))/(2*B[a,b])
    qback=np.einsum('ABab,ka,lb->ABkl',qmass,U,U,optimize=True)
    portal=np.zeros((4+n,)*4)
    _assign_hhss_full(portal,qback)
    baseline=_quartic_sectors(n)
    fullq=portal+baseline
    # Extra baseline q_ABab is flavour-blind and adds to the bubble only
    # via a trace. It cannot violate the Higgs/SU2 tensor projection of
    # this synthetically chosen Cmass (its scalar-trace picks T_ijaa).
    # Remove this baseline HHSS to keep the SU2 residual exactly zero.
    baseline[:4,:4,4:,4:]=0
    baseline[:4,4:,:4,4:]=0
    baseline[:4,4:,4:,:4]=0
    baseline[4:,:4,:4,4:]=0
    baseline[4:,:4,4:,:4]=0
    baseline[4:,4:,:4,:4]=0
    fullq=portal+baseline
    nferm=8
    Cfull=np.zeros((nferm,nferm,4+n,4+n),complex)
    Ctree=np.zeros_like(Cfull)
    K5=np.array([[1.1+.12j,.14-.07j,.065+.025j],
                 [.14-.07j,.96+.05j,.12-.03j],
                 [.065+.025j,.12-.03j,.81-.04j]])*1e-15
    W=np.einsum('fg,ijAB->fgijAB',K5,T)
    for f in range(3):
        for g in range(3):
            for i in range(2):
                for j in range(2):
                    Cfull[2*f+i,2*g+j,:4,:4]=W[f,g,i,j]
                    Ctree[2*f+i,2*g+j,:4,:4]=W[f,g,i,j]*.95
                    Cfull[2*f+i,2*g+j,4:,4:]=Csrc[f,g,i,j]
                    Ctree[2*f+i,2*g+j,4:,4:]=Csrc_tree[f,g,i,j]
    # Other Wilson components still reside in the full tensor (not truncated).
    Cfull[6,6,0,0]=2.3e-16+1j*.4e-16
    Ctree[6,6,0,0]=Cfull[6,6,0,0]
    yc=np.diag([2.9e-6,6.1e-4,1.02e-2]).astype(complex)
    yu=np.diag([1.1e-5,6.4e-3,0.91]).astype(complex)
    yd=np.diag([2.7e-5,5.4e-4,2.0e-2]).astype(complex)
    base=Path(directory)
    slug=model.replace('_-','_m').replace('_+','_p')
    loc=base/slug
    label=f'fixture:synthetic-state:{model}:v1'
    model_basis=f'{model}:native_named' if special else f'{model}:canonical_interleaved'
    wmeta={'format':W_FORMAT,'tensor_npz':'wilson_at_MS.npz','model':model,
           'matching_context_id':label,'matched_seed_id':label,
           'lagrangian_source_id':'SYNTHETIC_NOT_ACTUAL_LAGRANGIAN',
           'mu_f_gev':mu_f,'mu_s_gev':mu_s,'units':'GeV','scheme':'MSbar',
           'canonical_wilson_convention':W_CONVENTION,
           'wilson_evolved_to_ms':True,'includes_eft1_weinberg':True,
           'legacy_direct_llss_to_c5_log_added':False,
           'scalar_basis_id':model_basis,'scalar_source_real_labels':list(mass.native_labels),
           'lepton_indices':[[0,1],[2,3],[4,5]],
           'higgs_source_indices':[0,1,2,3],
           'heavy_source_indices':list(range(4,4+n)),
           'synthetic_fixture':True,'wilson_adm_certified':False,
           'signed_GammaCC_to_Weyl_certified':False,
           'wilson_dim5_closure_certified':False,
           'strict_1loop_endpoint_at_ms':True,
           'strict_1loop_origin':'SYNTHETIC_A_full_one_loop_truncated_EFT1_at_MS'}
    bmeta={'format':B_FORMAT,'tensor_npz':'background.npz','model':model,
           'matching_context_id':label,'matched_seed_id':label,
           'lagrangian_source_id':'SYNTHETIC_NOT_ACTUAL_LAGRANGIAN',
           'mu_f_gev':mu_f,'mu_s_gev':mu_s,'units':'GeV','scheme':'MSbar',
           'quartic_potential_convention':Q_CONVENTION,'quartic_inventory_status':'full_tensor',
           'wilson_scalar_basis_id':model_basis,
           'background_scalar_basis_id':f'{model}:canonical_interleaved',
           'scalar_background_real_labels':scalar_labels(model),
           'single_common_scalar_threshold':True,'synthetic_fixture':True,
           'scalar_mass_origin':'synthetic_algebra_only',
           'scalar_operator_inventory_certified':False,
           'native_matchete_rgbeta_normalization_certified':False,
           'quartic_channel_names':['synthetic_hhss','synthetic_other_quartics'],
           'sm_couplings_at_ms':{'gY':.359,'g2':.646,'g3':1.08,'lambdaH':.256},
           'mass_parameter_info':mass.extra}
    _write_npz(loc/'wilson.json',wmeta,{
        'C_psi2phi2_ms':Cfull,'C_psi2phi2_tree_mf':Ctree,
        'C_psi2phi2_ms_strict_1loop':Cfull.copy(),
        'C5_EFT1_ms':K5})
    _write_npz(loc/'background.json',bmeta,{
        'mass_squared_gev2_ms':M,
        'R_wilson_from_background':R,
        'quartic_real_full_ms':fullq,
        'quartic_real_channels_ms':np.stack([portal,baseline]),
        'ye':yc,'yu':yu,'yd':yd})
    return loc/'wilson.json',loc/'background.json'


def make_all_fixtures(directory:Path) -> dict[str,tuple[Path,Path]]:
    return {model:make_fixture(model,directory) for model in ALL_MODELS}

def example(model, directory, native=False, matched=False, light=False, dynamic=False, uv=False, general_quartics=False):
    """Generate one reproducible diagnostic from the shared mass/flavour point."""
    from importlib.resources import files
    from common.T3Model import SPECIAL, MIXED, SELF_S1, SELF_S2
    from Numerical.matching.mass_basis.ScalarMassBasis import dimensions
    from Numerical.matching.FermionMatching import portal_names, NATIVE_HHSS
    from Numerical.sources.CartesianInputs import prepare
    cfg = json.loads(files('examples').joinpath('numerical_example.json').read_text(encoding='utf8'))
    cfg.update(model=model, format='T3-cartesian-quartic-v1')
    if model not in SPECIAL:
        cfg['scalar_mixing_gev2'] = [0,0]
    if model not in MIXED:
        cfg['dirac_masses_gev'] = cfg.pop('majorana_masses_gev')
        if dimensions(model)[0] == 2:
            cfg['lambda5'] = dict(real=[[0,.08],[.08,0]],imag=[[0,.01],[.01,0]])
        else:
            del cfg['lambda5']
            cfg['lambdaT3'] = [.08,.01]
    if native:
        cfg.pop('lambda5',None)
        cfg.pop('lambdaT3',None)
        values = {k:0.01*i for i,k in enumerate(portal_names(model),1)}
        cfg.update(format=NATIVE_HHSS,native_portal=dict(values,lambdaT3=[.08,.01]))
    if light:
        cfg['eft1_flow'] = 'light_sm'
    if dynamic:
        cfg.update(eft1_flow='dynamic_scalar',scalar_self_ms=[.12,.10,.03],
                   higgs_mass2_mf_gev2=-7800.)
    if matched:
        cfg['fermion_matching'] = 't3_triangle'
    if uv:
        from Numerical.running import FORMAT
        cfg.update(format=FORMAT,mu_uv_gev=1e6,sm_at_uv=cfg.pop('sm_at_ms'),
                   scalar_self_uv=cfg.pop('scalar_self_ms'),
                   higgs_mass2_uv_gev2=cfg.pop('higgs_mass2_mf_gev2'))
        key = 'majorana_masses_gev' if model in MIXED else 'dirac_masses_gev'
        cfg[key] = [8e4,1e5,1.2e5]
        if model in SELF_S1|SELF_S2:
            cfg['YConj'] = {k:(.25*np.array(v[0])).tolist() for k,v in cfg['Y'].items()}
    if general_quartics:
        if not uv or native: raise ValueError('General quartic demo requires Cartesian UV mode')
        from Numerical.running.Cartesian import quartic_singlet_count,QUARTIC_BASIS_VERSION
        from common.T3Model import ALL_MODELS
        rng=np.random.default_rng(420+ALL_MODELS.index(model))
        for key in ('lambda5','lambdaT3','scalar_self_uv'):cfg.pop(key,None)
        cfg['quartic_basis_coefficients']={'version':QUARTIC_BASIS_VERSION,
            'HHSS':rng.uniform(-.08,.08,quartic_singlet_count(model,2)).tolist(),
            'SSSS':rng.uniform(-.08,.08,quartic_singlet_count(model,0)).tolist()}
        # Diagnostic points, not a boundedness or phenomenology claim.
    directory.mkdir(parents=True,exist_ok=True)
    path = directory/'fermion.json'
    path.write_text(json.dumps(cfg,indent=2)+'\n')
    return prepare(path,directory)


