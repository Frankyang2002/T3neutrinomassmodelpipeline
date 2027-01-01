"""Restricted T3 fermion matching and formal-source boundary assembly.
Cartesian SU(2) convention. Optional leading-power T3 hard term. No UV running.
"""
import json
from pathlib import Path
import numpy as np
from Numerical.running.Wilson import (TensorBasis, Couplings, evolve, c5_projection, light_beta, light_flow)
from Numerical.running.Cartesian import matrix, PAULI, H, O4, scalar_maps, vertex, scalar_indices, eft1_gauge_shifts, scalar_gauge_data, scalar_legs, quartic_beta, mass_beta, radial_tensor, scalar_boundary, scalar_coordinates, scalar_flow
from common.T3Model import MIXED, SPECIAL, SELF_S1, SELF_S2, ALL_MODELS
from Numerical.matching.mass_basis.ScalarMassBasis import _mixed_rotation, EPS, from_parameters, scalar_labels, dimensions, normalize_model
from Numerical.matching.ScalarMatching import _assign_hhss_full, mass_eigenbasis


def portal(d1,d2,lam):
    """Fourth derivative of the selected HHSS potential in real components."""
    if len(d1) == 2:
        B = np.einsum('iA,ria->rAa',H.conj(),np.stack([d1,d2]))
        q = np.einsum('rs,rAa,sBb->ABab',lam,B,B)
        return 2*(q+q.swapaxes(2,3)).real
    h = np.einsum('iA,tij,jB->tAB',H.conj(),PAULI @ EPS,H.conj())
    if len(d1)==1:
        x = np.einsum('a,tb->tab',d1[0],d2)
    elif len(d2)==1:
        x = np.einsum('ta,b->tab',d1,d2[0])
    else:
        x = 1j*np.cross(d1.T[:,None,:],d2.T[None,:,:]).transpose(2,0,1)
    q = lam*np.einsum('tAB,tab->ABab',h,x)
    return 2*(q+q.swapaxes(2,3)).real


def tensors(y, masses, lam, model='B_-1'):
    """Eliminate all heavy mass eigenstates together in the given CG frame."""
    a,b,df = dimensions(model)
    n = 2*(a+b)
    d = scalar_maps(a,b)
    v = [np.einsum('pk,ita->pikta',yr,vertex(dr,df)).reshape(6,len(masses),df,n)
         for yr,dr in zip(y,d)]
    if model in MIXED:
        raw = np.einsum('ikta,jktb,k->ijab',v[0]+v[1],v[0]+v[1],1/masses)
    else:
        # Mass term -M F^T G Fc. The inverse off-diagonal block is G/M.
        metric = EPS if df == 2 else np.eye(df)
        one = np.einsum('ikta,tu,jkub,k->ijab',v[0],metric,v[1],1/masses,optimize=True)
        raw = one + one.transpose(1,0,3,2)
    tree = np.zeros((6,6,n+4,n+4),complex)
    tree[:,:,4:,4:] = (raw+raw.swapaxes(2,3))/4
    quartic = np.zeros((n+4,)*4)
    _assign_hhss_full(quartic,portal(*d,lam))
    return tree, quartic


NATIVE_TREE = 'T3-native-PL-cartesian-portal-v1'


def native_tree_factor(model):
    """Native PL coefficient in Cartesian coordinates per conjugated-Y tree."""
    if model not in ALL_MODELS:
        raise ValueError('Unknown T3 model')
    if model == 'B_-1':
        return 1.
    t = np.sqrt(2/np.sqrt(3))
    return dict(A=-t, B=-1., C=t*t, D=t, E=-t*t)[model[0]]


def native_to_cartesian(tree, model, U=None):
    """Rotate native LLSS axes from named real fields or mixed X,Y doublets."""
    native_tree_factor(model)
    if model in MIXED:
        U = np.asarray(U)
        if U.shape != (2,2) or not np.allclose(U.conj().T@U,np.eye(2),rtol=0,atol=1e-12):
            raise ValueError('Expected unitary 2x2 mixed rotation')
        R = _mixed_rotation(U)
    else:
        if U is not None:
            raise ValueError('Mixing matrix only applies to mixed doublets')
        p = []
        for d,sector in zip(dimensions(model)[:2],(SELF_S1,SELF_S2)):
            offset = len(p)
            for i in ([0,2,1] if d == 3 else range(d)):
                pair = (i,i+d) if model in sector else (2*i,2*i+1)
                p.extend(offset+j for j in pair)
        R = np.eye(len(p))[p]
    if tree.shape != (6,6,len(R),len(R)):
        raise ValueError('Unexpected native LLSS shape')
    return R@tree@R.T


def boundary(y, masses, lam, model, native=False, extra=None):
    """The potential stays Cartesian. Extra denotes the independent self vertex."""
    if extra is not None and (model not in SELF_S1|SELF_S2 or extra.shape != y.shape[1:]):
        raise ValueError('YConj requires a self sector and shape (3,K)')
    vertices = y.conj() if native else y
    if native and model == 'B_-1':
        # Relative sign from the mixed PL y1*y2 terms. Leave input untouched.
        vertices = vertices.copy()
        vertices[1] *= -1
    tree,q = tensors(vertices,masses,lam,model)
    if extra is not None:
        index = 0 if model in SELF_S1 else 1
        alt = vertices.copy()
        alt[index] = extra.conj() if native else extra
        term = tensors(alt,masses,lam,model)[0]
        # Conjugate only the self scalar by reversing its imaginary coordinates.
        split = 4+2*dimensions(model)[0]
        signs = np.ones(tree.shape[-1])
        signs[5:split:2] = -1 if index == 0 else 1
        signs[split+1::2] = -1 if index == 1 else 1
        tree += term*signs[:,None]*signs
    return (native_tree_factor(model)*tree if native else tree),q


NATIVE_HHSS = 'T3-native-PL-HHSS-v1'


def portal_names(model):
    """Original-field full16_symbolic HHSS inventory, excluding lambdaT3."""
    return tuple(f'lambdaH{i}Inv{j}' for i,d in enumerate(dimensions(model)[:2],1)
                 for j in ((1,2) if d==2 else (1,) if d==1 else (2,)))


def real_bilinear_phase_coordinates(model, mu_sq, y, extra, quartic):
    """Exact canonical-Cartesian rephasing to a nonnegative real bilinear.

    Phi_original = R Phi_rephased; all scalar and Yukawa vertices rotate
    together. Mixed doublets use a phase on S1; neutral self models use a
    half-phase on the neutral species. This is NOT a native CG dictionary.
    """
    phase=np.angle(complex(mu_sq))
    if not np.isfinite([complex(mu_sq).real,complex(mu_sq).imag]).all():
        raise ValueError('Invalid complex bilinear')
    d1,d2,_=dimensions(model)
    n=4+2*(d1+d2)
    if model in MIXED: phases=(phase,0.)
    elif model in SELF_S1: phases=(phase/2,0.)
    elif model in SELF_S2: phases=(0.,phase/2)
    else:
        if mu_sq!=0: raise ValueError('Forbidden ordinary scalar bilinear')
        phases=(0.,0.)
    r=np.eye(n)
    start=4
    for d,phi in zip((d1,d2),phases):
        co,si=np.cos(phi),np.sin(phi)
        r[start:start+2*d,start:start+2*d]=np.kron(np.eye(d),[[co,-si],[si,co]])
        start+=2*d
    y=np.asarray(y,complex)
    if y.ndim!=3 or y.shape[:2]!=(2,3) or not np.isfinite(y).all():
        raise ValueError('Invalid Yukawa array')
    factors=np.exp(1j*np.array([-phases[0],phases[1]]))
    rotated=y*factors[:,None,None]
    if extra is not None:
        if model not in SELF_S1|SELF_S2 or np.shape(extra)!=y.shape[1:]:
            raise ValueError('YConj requires neutral self sector')
        extra=np.asarray(extra,complex)*factors[0 if model in SELF_S1 else 1].conjugate()
    q=np.asarray(quartic,float)
    if q.shape!=(n,)*4:raise ValueError('Quartic tensor dimension mismatch')
    qr=np.einsum('abcd,ai,bj,ck,dl->ijkl',q,r,r,r,r,optimize=True)
    return {'mu_sq_real':float(abs(mu_sq)),'Y':rotated,'YConj':extra,'quartic':qr,
            'original_from_rephased':r,'phases':phases,'native_dictionary_certified':False}


def native_portal(model, values):
    """Fourth derivative of V in canonical real coordinates, axes H,H,S,S."""
    names = portal_names(model)
    if not isinstance(values,dict) or set(values) != {'lambdaT3',*names}:
        raise ValueError(f'Expected lambdaT3 and {names} in native_portal')
    def real(x):
        if type(x) not in (int,float) or not np.isfinite(float(x)):
            raise ValueError('Expected finite real portal component')
        return float(x)
    pair = values['lambdaT3']
    if not isinstance(pair,list) or len(pair)!=2:
        raise ValueError('Native lambdaT3 requires [real,imag]')
    z = complex(*map(real,pair)).conjugate()
    a,b,_ = dimensions(model)
    if a==2:
        lam = (-2/np.sqrt(3))*z*np.array([[0,1],[1,0]])
    else:
        lam = (-np.sqrt(2) if a==b else 2/3**.25)*z
    q = portal(*scalar_maps(a,b),lam)
    # Hessians of H^dagger sigma_i H / 2 in interleaved real fields.
    generators = (np.kron(PAULI.real,np.eye(2))-np.kron(PAULI.imag,EPS.real))/2
    for i,d,offset in [(1,a,0),(2,b,2*a)]:
        name = f'lambdaH{i}Inv'
        if d==2:
            u,v = real(values[name+'1']),real(values[name+'2'])
            singlet = -(u+np.sqrt(3)*v)/2
            adjoint = -2*u+2*v/np.sqrt(3)
        else:
            singlet = -real(values[name+('1' if d==1 else '2')])
            adjoint = 0.
        sl = slice(offset,offset+2*d)
        q[:,:,sl,sl] += singlet*np.einsum('ij,ab->ijab',np.eye(4),np.eye(2*d))
        if adjoint:
            q[:,:,sl,sl] += adjoint*np.einsum('kij,kab->ijab',generators,generators)
    return q


def triangle_reference(r, s):
    """Dimensionless Euclidean UV loop and leading-power limit, r,s=m²/M²."""
    from scipy.integrate import quad
    from scipy.special import expit
    if not np.isfinite([r,s]).all() or min(r,s)<=0:
        raise ValueError('Triangle mass-squared ratios must be finite and positive')
    lo,hi = sorted((np.log(r),np.log(s)))
    # u=log(k_E²/M²). Split at each propagator scale, retaining both tails.
    def integrand(u):
        return -expit(-u)*expit(u-lo)*expit(u-hi)
    edges = sorted(set([-np.inf,lo,hi,0.,np.inf]))
    exact = sum(quad(integrand,l,h,epsabs=2e-13,epsrel=2e-13)[0]
                for l,h in zip(edges,edges[1:]) if h>l)
    gap = hi-lo
    leading = hi + (1. if gap==0 else gap*np.exp(-gap)/(-np.expm1(-gap)))
    return exact,leading


def match_triangle(y,masses,model,native,extra,q,mass2,mf,*,hard_only=False):
    """One-loop LLHH hard region and separate direct-loop diagnostics."""
    from functools import lru_cache
    kernel = lru_cache(None)(triangle_reference)
    d,u = mass_eigenbasis(mass2)
    n = len(d)
    hard = np.zeros((6,6,4,4),complex)
    uv = np.zeros((2,3,3),complex)
    vertex = q[:4,:4,4:,4:]
    neutral = u.T@vertex[2,2]@u
    zero = np.zeros((2,2)) if dimensions(model)[0]==2 else 0.
    for k,m in enumerate(masses):
        col = slice(k,k+1)
        alt = None if extra is None else extra[:,col]
        c = boundary(y[:,:,col],masses[col],zero,model,native,alt)[0][:,:,4:,4:]
        hard += (1+2*np.log(mf/m))*np.einsum('ijab,ABab->ijAB',c,vertex)/(32*np.pi**2)
        if hard_only:
            continue
        # Independent radial integration using the same tree vertices and portal.
        weights = np.empty((2,n,n))
        for i in range(n):
            for j in range(i+1):
                weights[:,i,j] = weights[:,j,i] = kernel(d[i]/m**2,d[j]/m**2)
        ll = u.T@c[::2,::2]@u
        uv += np.einsum('ijab,ab,kab->kij',ll,neutral,weights)/(8*np.pi**2)
    return hard,uv


def triangle_threshold_parts(y,masses,model,native,extra,q,mass2,mu_f,mu_s):
    """Fixed-background O(Y² quartic/16pi²) hard, RG, soft and full UV terms.

    All heavy fermion eigenvalues are summed at one F threshold, and all
    scalar mass pairs at one S threshold. These are projected *after* summing
    complete SU(2) component multiplets. Counterterms for other one-loop
    topologies and native spinor normalisation are NOT established here.
    Components are kept per fermion eigenvalue for diagnostic purposes.
    """
    from Numerical.matching.ScalarMatching import b0bar, project_master
    from functools import lru_cache
    mf,ms=float(mu_f),float(mu_s)
    masses=np.asarray(masses,float)
    if (not np.isfinite([mf,ms]).all() or not mf>ms>0 or
            masses.ndim!=1 or not len(masses) or not np.isfinite(masses).all() or
            min(masses)<=0):
        raise ValueError('Require positive common F>S scales and positive heavy masses')
    d,u=mass_eigenbasis(mass2)
    n=len(d)
    if d[-1]>=min(masses)**2:
        raise ValueError('Triangle EFT diagnostic requires all scalar masses below all fermions')
    q=np.asarray(q)
    if q.shape!=(n+4,)*4:
        raise ValueError('Full scalar quartic dimension differs from mass basis')
    portal_mass=np.einsum('ABab,ai,bj->ABij',q[:4,:4,4:,4:],u,u,optimize=True)
    b=np.array([[b0bar(i,j,ms) for j in d] for i in d])
    kernel=lru_cache(None)(triangle_reference)
    zero=np.zeros((2,2)) if dimensions(model)[0]==2 else 0.
    data={key:[] for key in ('hard','running','scalar','exact','leading')}
    for k,m in enumerate(masses):
        sl=slice(k,k+1)
        add=None if extra is None else extra[:,sl]
        c=boundary(y[:,:,sl],masses[sl],zero,model,native,add)[0][:,:,4:,4:]
        cm=np.einsum('ijab,ak,bl->ijkl',c,u,u,optimize=True)
        def amp(weights):
            return np.einsum('ijab,ABab,ab->ijAB',cm,portal_mass,weights,optimize=True)/(32*np.pi**2)
        def project(value):
            return project_master(value.reshape(3,2,3,2,4,4).transpose(0,2,1,3,4,5))[0]
        unit=np.ones((n,n))
        weights=np.array([[kernel(i/m**2,j/m**2) for j in d] for i in d])
        for key,w in (('hard',(1+2*np.log(mf/m))*unit),
                      ('running',2*np.log(ms/mf)*unit),('scalar',-b),
                      ('exact',weights[:,:,0]),('leading',weights[:,:,1])):
            data[key].append(project(amp(w)))
    per={key:np.stack(value) for key,value in data.items()}
    total={key:value.sum(axis=0) for key,value in per.items()}
    total['sequential']=total['hard']+total['running']+total['scalar']
    total['power_remainder']=total['exact']-total['leading']
    norm=lambda x:float(np.linalg.norm(x))
    scale=max(sum(norm(total[key]) for key in ('hard','running','scalar')),norm(total['leading']),1e-100)
    return dict(per_fermion=per,total=total,
                closure_residual=norm(total['sequential']-total['leading'])/scale,
                power_remainder_relative=norm(total['power_remainder'])/max(norm(total['exact']),1e-100),
                max_scalar_to_fermion_mass_ratio=float(np.sqrt(d[-1])/min(masses)),
                complete_matching_certified=False)


# Source-backed matching boundary and formal coordinate translation.
from dataclasses import dataclass
from typing import Any, Mapping, Sequence


# Worker A: safe, separately inspectable EFT1 fermion matching boundary.
# 
# This module does NOT calculate UV-minus-EFT1 matching. A finite one-loop
# coefficient must be supplied from an independently renormalised, soft-subtracted
# source. Raw Matchete Laurent-regular expressions are explicitly forbidden.
# 
# No production solver is changed by importing this module.
class UncertifiedMatchingError(ValueError):
    """Finite one-loop boundary has not been established."""


@dataclass(frozen=True)
class FermionBoundaryParts:
    model: str
    matching_scale_gev: float
    tree: np.ndarray
    finite_one_loop: np.ndarray | None
    provenance: dict[str, Any]

    @property
    def complete_one_loop(self) -> bool:
        return self.finite_one_loop is not None

    @property
    def total(self) -> np.ndarray:
        if self.finite_one_loop is None:
            raise UncertifiedMatchingError(
                'One-loop boundary unavailable: do not substitute zero or raw Laurent regular terms.')
        return self.tree + self.finite_one_loop


def _tensor(raw: Any, name: str, shape: tuple[int, ...] | None = None) -> np.ndarray:
    arr = np.asarray(raw, dtype=np.complex128)
    if arr.ndim != 6 or arr.shape[:4] != (3, 3, 2, 2):
        raise ValueError(f'{name}: required axis order (3,3,2,2,n_scalar,n_scalar)')
    if arr.shape[4] != arr.shape[5] or arr.shape[4] <= 0:
        raise ValueError(f'{name}: scalar dimensions must be equal and positive')
    if shape is not None and arr.shape != shape:
        raise ValueError(f'{name}: mismatching tree/loop tensor shapes')
    if not np.all(np.isfinite(arr)):
        raise ValueError(f'{name}: contains non-finite numbers')
    if not np.allclose(arr, arr.transpose(1, 0, 3, 2, 4, 5), rtol=1e-12, atol=1e-30):
        raise ValueError(f'{name}: failed simultaneous lepton exchange')
    if not np.allclose(arr, arr.swapaxes(4, 5), rtol=1e-12, atol=1e-30):
        raise ValueError(f'{name}: failed scalar exchange')
    frozen = arr.copy()
    frozen.setflags(write=False)
    return frozen


def assemble_fermion_boundary(
    model: str,
    tree: Any,
    *,
    matching_scale_gev: float = 1e5,
    finite_one_loop: Any | None = None,
    provenance: Mapping[str, Any] | None = None,
) -> FermionBoundaryParts:
    """Store tree C5 and separately certified finite 1L C5, never add raw terms.

    This is the same six-axis convention as GeneralT3DynamicFermionWilson:
    [lepton generation, lepton generation, SU2, SU2, real scalar, real scalar].
    No field-basis conversion or GammaCC normalisation is performed here.

    Certification metadata is a *caller assertion*, not independent proof.
    Requiring it prevents accidental promotion of known raw results, but a
    human/source audit remains essential before production use.
    """
    if not model or not isinstance(model, str):
        raise ValueError('model must be a non-empty label')
    mu = float(matching_scale_gev)
    if not np.isfinite(mu) or mu <= 0:
        raise ValueError('matching scale must be finite and positive')
    a = _tensor(tree, 'tree')
    info = dict(provenance or {})
    b = None
    if finite_one_loop is not None:
        required = {
            'status': 'FiniteRenormalisedUVMinusEFT1',
            'all_heavy_fermions_integrated_together': True,
            'both_scalar_multiplets_retained': True,
            'eft1_soft_subtraction_complete': True,
            'counterterms_included': True,
            'operator_normalization_verified': True,
            'restricted_y1_y2_only': True,
            'conjugate_scalar_yukawas_absent': True,
        }
        problems = [key for key, expected in required.items() if info.get(key) != expected]
        if not isinstance(info.get('source_sha256'), str) or len(info['source_sha256']) != 64:
            problems.append('source_sha256')
        if problems:
            raise UncertifiedMatchingError('Finite matching provenance missing/invalid: '
                                            + ', '.join(problems))
        if info.get('source_type') in {'raw_matchete_laurent', 'unsubtracted_regular',
                                       'candidate_hard_source'}:
            raise UncertifiedMatchingError('Raw source is not a finite matching coefficient')
        b = _tensor(finite_one_loop, 'finite_one_loop', a.shape)
    return FermionBoundaryParts(model, mu, a, b, info)


def subtract_llss_regions(tree, uv_pole, uv_finite, eft_pole, eft_finite,
                          counterterm_pole, counterterm_finite, *, tolerance=1e-9):
    """Assemble UV-EFT+counterterm in identical full Weyl LLSS coordinates.

    Inputs are actual evaluated one-loop coefficients including 1/(16pi²),
    with UV and EFT poles in the same regulator convention. This checks the
    arithmetic cancellation, not whether the supplied diagrams/counterterms
    constitute a complete calculation. No pole is silently dropped.
    """
    tree=_tensor(tree,'tree')
    names=('uv_pole','uv_finite','eft_pole','eft_finite','counterterm_pole','counterterm_finite')
    values=[_tensor(v,k,tree.shape) for k,v in zip(names,(uv_pole,uv_finite,
            eft_pole,eft_finite,counterterm_pole,counterterm_finite))]
    up,uf,ep,ef,cp,cf=values
    residue=up-ep+cp
    size=max(np.linalg.norm(up)+np.linalg.norm(ep)+np.linalg.norm(cp),1e-100)
    residual=float(np.linalg.norm(residue)/size)
    if not np.isfinite(residual) or residual>tolerance:
        raise UncertifiedMatchingError(f'UV-EFT+counterterm pole cancellation failed: {residual:g}')
    return uf-ef+cf,residual


def load_llss_loop_boundary(path, model, tree, mu_f, scalar_labels, *, has_extra=False):
    """Read a source-bound numerical UV-minus-EFT LLSS boundary, fail closed.

    This uses separate Laurent pieces, NOT native raw regular terms. An
    external declaration of completeness is not independent certification.
    Tree equality binds the loop correction to its source tree; callers must
    also provide and verify the renormalisable input fingerprint.
    """
    from hashlib import sha256
    path=Path(path)
    info=json.loads(path.read_text(encoding='utf-8-sig'))
    required={'format':'t3-llss-renormalised-regions-v1','model':model,
        'scheme':'MSbar','canonical_weyl_normalization':True,
        'loop_factor_included':True,'all_heavy_fermions_integrated_together':True,
        'both_scalar_multiplets_retained':True,'eft1_soft_subtraction_complete':True,
        'counterterms_included':True,'operator_normalization_verified':True,
        'yukawa_inventory':'y1_y2_yconj' if has_extra else 'y1_y2'}
    if any(info.get(k)!=v for k,v in required.items()) or info.get('scalar_labels')!=list(scalar_labels):
        raise UncertifiedMatchingError('Incomplete or incompatible declared LLSS loop source')
    if abs(float(info['mu_f_gev'])/mu_f-1)>1e-12:
        raise UncertifiedMatchingError('LLSS source matching scale mismatch')
    filename=info.get('tensor_npz')
    if not isinstance(filename,str) or Path(filename).name!=filename or not filename.endswith('.npz'):
        raise ValueError('Expected sibling LLSS NPZ')
    npz=path.parent/filename
    if sha256(npz.read_bytes()).hexdigest()!=info.get('tensor_npz_sha256'):
        raise UncertifiedMatchingError('LLSS source artifact fingerprint mismatch')
    with np.load(npz,allow_pickle=False) as z:
        seed=_tensor(z['tree'],'source tree',tree.shape)
        if np.linalg.norm(seed-tree)>1e-10*max(np.linalg.norm(tree),1e-100):
            raise UncertifiedMatchingError('LLSS source tree differs from the current tree')
        finite,residual=subtract_llss_regions(tree,*(z[k] for k in (
            'uv_pole','uv_finite','eft_pole','eft_finite','counterterm_pole','counterterm_finite')))
    return finite,{'status':'ExternalDeclaredRenormalisedLLSS_ArithmeticChecked',
        'pole_residual':residual,'source_sha256':sha256(path.read_bytes()).hexdigest(),
        'renormalisable_input_sha256':info.get('renormalisable_input_sha256'),
        'complete_native_matching_certified':False}


# Explicit T3 fermion-threshold LLSS -> master-Weyl coordinate bridge.
# 
# The input is the *formal* polynomial in the project's SourceBoundary layout:
#     (flavour_p, flavour_q, L-SU2_i, L-SU2_j, heavy_real_a, heavy_real_b)
# This is NOT a certified Matchete GammaCC -> two-component Weyl coefficient.
# No scalar-basis identification or spinor factor is silently inserted.
# 
# Use an external, independently justified real basis change and signed spinor
# factor before treating the result as a physical Wilson coefficient.
class SourceBridgeError(ValueError):
    pass


@dataclass(frozen=True)
class FormalSource:
    model: str
    raw: np.ndarray
    mu_f_gev: float
    metadata: dict
    npz_path: Path


def load_formal_source(path: str | Path, model: str | None = None) -> FormalSource:
    """Read exact `write_provisional_source` files, without certifying them."""
    p = Path(path)
    meta_path = p.with_suffix('.json')
    metadata = json.loads(meta_path.read_text(encoding='utf-8-sig'))
    if metadata.get('status') != 'FormalLLSSExported_PhysicalNormalizationUncertified':
        raise SourceBridgeError('Require formal original SourceBoundary export')
    if metadata.get('gamma_cc_weyl_normalization_certified') is not False:
        raise SourceBridgeError('Source normalization status is not the expected unresolved status')
    found = metadata.get('model')
    if model is not None and found != model:
        raise SourceBridgeError(f'Model mismatch: expected {model}, source is {found}')
    with np.load(p, allow_pickle=False) as data:
        if 'C_LLSS_formal_muF' not in data:
            raise SourceBridgeError('Missing formal source tensor')
        raw = np.array(data['C_LLSS_formal_muF'], dtype=np.complex128, copy=True)
    if raw.ndim != 6 or raw.shape[:4] != (3, 3, 2, 2):
        raise SourceBridgeError(f'Invalid source axes: {raw.shape}')
    n = raw.shape[-1]
    if raw.shape[-2] != n or metadata.get('n_heavy_real') != n:
        raise SourceBridgeError('Heavy scalar axis or metadata mismatch')
    if len(metadata.get('source_scalar_real_labels', [])) != n:
        raise SourceBridgeError('Source labels do not cover the heavy real scalar axes')
    mu = float(metadata['mu_f_gev'])
    if not np.isfinite(mu) or mu <= 0 or not np.isfinite(raw).all():
        raise SourceBridgeError('Non-finite source tensor or invalid matching scale')
    _validate_source_orbits(raw)
    return FormalSource(str(found), raw, mu, metadata, p)


def _validate_source_orbits(raw: np.ndarray, *, rtol: float = 1e-10,
                            atol: float = 1e-28) -> None:
    if not np.allclose(raw, raw.transpose(1, 0, 3, 2, 4, 5), rtol=rtol, atol=atol):
        raise SourceBridgeError('Lepton-field interchange symmetry fails')
    if not np.allclose(raw, raw.swapaxes(4, 5), rtol=rtol, atol=atol):
        raise SourceBridgeError('Scalar interchange symmetry fails')


def embed_formal_source(
    raw: np.ndarray, *, model: str, fermion_labels: Sequence[str],
    scalar_labels: Sequence[str], heavy_source_from_target: np.ndarray | None = None,
    spinor_signed_factor: float | None = None,
) -> tuple[np.ndarray, dict]:
    """Return C[nf,nf,ns,ns] in the EXPLICIT target coordinates.

    `heavy_source_from_target[a,A]`: phi_source[a] = R[a,A] phi_target[A].
    If R is omitted, the identity is used only as a *formal coordinate test*.
    A supplied factor does not constitute independent normalization evidence.

    For source coefficient P = sum raw[p,q,i,j,a,b] L[p,i] L[q,j]
    phi_source[a] phi_source[b], map coordinates without combinatoric factors.
    """
    raw = np.asarray(raw, dtype=np.complex128)
    if raw.ndim != 6 or raw.shape[:4] != (3, 3, 2, 2):
        raise SourceBridgeError('Expected source axes (3,3,2,2,n,n)')
    n = raw.shape[-1]
    if raw.shape[-2] != n or not np.isfinite(raw).all():
        raise SourceBridgeError('Invalid/nonfinite source')
    _validate_source_orbits(raw)
    from Numerical.interfaces.OperatorBasis import scalar_basis
    basis = scalar_basis(model)
    ns = int(basis.total_dimension)
    if ns != 4+n or len(scalar_labels) != ns:
        raise SourceBridgeError('Real-scalar dimension differs from source or target basis')
    if len(set(scalar_labels)) != ns or len(set(fermion_labels)) != len(fermion_labels):
        raise SourceBridgeError('Duplicate target basis labels')
    higgs = ('H[1,R]', 'H[1,I]', 'H[2,R]', 'H[2,I]')
    if tuple(scalar_labels[:4]) != higgs:
        raise SourceBridgeError('Target Higgs real-coordinate ordering differs')
    fmap = {label: i for i, label in enumerate(fermion_labels)}
    required = [f'L[{p},{i}]' for p in (1, 2, 3) for i in (1, 2)]
    if any(key not in fmap for key in required):
        raise SourceBridgeError('Missing explicit three-family SU(2) lepton components')
    leptons = [fmap[k] for k in required]
    if len(set(leptons)) != 6:
        raise SourceBridgeError('Repeated target lepton component')

    if heavy_source_from_target is None:
        R = np.eye(n)
        map_status = 'IDENTITY_ASSUMED_FORMAL_ONLY'
    else:
        R = np.asarray(heavy_source_from_target, dtype=float)
        if R.shape != (n, n) or not np.isfinite(R).all():
            raise SourceBridgeError('Heavy scalar basis map must be finite real n x n')
        if not np.allclose(R @ R.T, np.eye(n), atol=1e-10, rtol=1e-10):
            raise SourceBridgeError('Heavy scalar basis map is not orthogonal')
        map_status = 'EXTERNAL_MATRIX_UNCERTIFIED'
    if spinor_signed_factor is None:
        factor = 1.0
        spin_status = 'UNIT_FORMAL_POLYNOMIAL_NOT_WEYL_NORMALIZATION'
    else:
        if isinstance(spinor_signed_factor, (bool, np.bool_)) or not np.isfinite(spinor_signed_factor) or spinor_signed_factor == 0:
            raise SourceBridgeError('Invalid signed spinor factor')
        factor = float(spinor_signed_factor)
        spin_status = 'EXTERNAL_FACTOR_UNCERTIFIED'

    # Change REAL scalar coordinates, not complex multiplet components.
    transformed = np.einsum('pqijab,aA,bB->pqijAB', raw, R, R, optimize=True)
    ordered = transformed.transpose(0, 2, 1, 3, 4, 5).reshape(6, 6, n, n)
    result = np.zeros((len(fermion_labels), len(fermion_labels), ns, ns),
                      dtype=np.complex128)
    heavy = np.arange(4, ns)
    result[np.ix_(leptons, leptons, heavy, heavy)] = factor * ordered
    if not np.allclose(result, result.swapaxes(0, 1), rtol=1e-10, atol=1e-28):
        raise SourceBridgeError('Embedded master fermion pair not symmetric')
    if not np.allclose(result, result.swapaxes(2, 3), rtol=1e-10, atol=1e-28):
        raise SourceBridgeError('Embedded master scalar pair not symmetric')
    details = {
        'model': model, 'dimensions': list(result.shape),
        'fermion_external_label_order': list(fermion_labels),
        'scalar_external_label_order': list(scalar_labels),
        'lepton_indices_zero_based': leptons,
        'heavy_scalar_indices_zero_based': heavy.tolist(),
        'scalar_coordinate_map_status': map_status,
        'spinor_normalization_status': spin_status,
        'claimed_physical_master_boundary': False,
        'note': 'No double-counted symmetry/orbit factor. No certificate supplied by this conversion.',
    }
    return result, details

# Independent UV triangle propagator comparison.
def direct_triangle(v,y,m,q,ms2):
    """Numerical UV propagators in the original heavy flavour and scalar bases.

    No tree Wilson coefficient, heavy diagonalization, eigenvalue kernel or
    EFT running is used inside this integral. External vertices are shared.
    """
    from scipy.integrate import quad_vec
    mass = v.mass(m)
    dagger = mass.conj().T
    square = dagger@mass
    n = len(mass)
    vertex_nu = v.expand(y)[:,::2,:].transpose(1,0,2)
    neutral = q[2,2,4:,4:]
    eye_f,eye_s = np.eye(n),np.eye(len(ms2))
    def integrand(u):
        # t = Euclidean k². The two scaled scalar propagators absorb t².
        t = np.exp(u)
        fermion = np.linalg.solve(t*eye_f+square,dagger)
        scalar = np.linalg.solve(eye_s+ms2/t,eye_s)
        left = scalar@vertex_nu
        a = (left@fermion).reshape(3,-1)
        b = (neutral@left).reshape(3,-1)
        return -(a@b.T)/(16*np.pi**2)
    lo = np.log(np.min(np.linalg.eigvalsh(ms2)))
    hi = np.log(np.linalg.norm(square))
    value,error = quad_vec(integrand,lo-40,hi+40,points=[lo,hi],
                           epsrel=2e-10,epsabs=1e-35,limit=100)
    if not np.isfinite(value).all() or not np.isfinite(error):
        raise ValueError('Nonfinite UV propagator integral')
    return value,float(error)


