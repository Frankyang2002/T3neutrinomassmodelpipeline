"""Independent validation calculations: ward and synthetic.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from itertools import permutations
import math
import numpy as np
from validation.rge.wilson.basis import ModelBasis
from validation.rge.wilson.basis import spin_generators
from validation.rge.wilson.coordinates import symmetrize
import hashlib
from pathlib import Path
from validation.rge.wilson.basis import build_basis
from validation.rge.wilson.coordinates import symmetry_residual

# synthetic_invariants reference
def invariant_two_doublets(d1:int,d2:int,*,bar_first:bool=False,
                           bar_second:bool=False)->np.ndarray:
    """Return invariant T_{ijab} for 2x2xd1xd2, symmetric in i,j.

    The first two axes are identical SU2 doublets, with both *unbarred*.
    The last two axes have the requested anti-representations. The nullspace
    is determined by the generator Ward identities and exchange symmetry;
    non-unique/null topology fails rather than selecting a guessed CG.
    """
    dims=(2,2,d1,d2);n=math.prod(dims)
    gs=spin_generators(2)
    a=spin_generators(d1);b=spin_generators(d2)
    mat=[]
    for g in range(3):
        ta=(-a[g].conj() if bar_first else a[g])
        tb=(-b[g].conj() if bar_second else b[g])
        cols=[]
        for col in range(n):
            x=np.zeros(n,complex);x[col]=1;x=x.reshape(dims)
            y=(np.einsum('ki,kjab->ijab',gs[g],x,optimize=True)
               +np.einsum('kj,ikab->ijab',gs[g],x,optimize=True)
               +np.einsum('ca,ijcb->ijab',ta,x,optimize=True)
               +np.einsum('cb,ijac->ijab',tb,x,optimize=True))
            cols.append(y.ravel())
        mat.append(np.stack(cols,axis=1))
    cols=[]
    for col in range(n):
        x=np.zeros(n,complex);x[col]=1;x=x.reshape(dims)
        cols.append((x-x.swapaxes(0,1)).ravel())
    mat.append(np.stack(cols,axis=1))
    A=np.concatenate(mat,axis=0)
    _,ss,vh=np.linalg.svd(A,full_matrices=False)
    rank=int(np.count_nonzero(ss>max(ss[0],1)*1e-10))
    if rank!=n-1:raise RuntimeError(f'Blocked_NonuniqueSyntheticInvariant: dims {dims}, nullity {n-rank}')
    z=vh.conj().T[:,-1].reshape(dims)
    z/=np.linalg.norm(z)
    if np.max(abs(A@z.ravel()))>1e-9:raise RuntimeError('Blocked_SyntheticInvariantWard')
    # Fix a deterministic convention, not a physical source phase.
    pivot=np.argmax(np.abs(z))
    z=z*np.exp(-1j*np.angle(z.ravel()[pivot]))
    return z


def _complex_real_map(d:int,*,conjugated:bool)->np.ndarray:
    """Map one complex species to its 2*d real components."""
    out=np.zeros((d,2*d),complex)
    for j in range(d):
        out[j,2*j]=1/math.sqrt(2)
        out[j,2*j+1]=(-1j if conjugated else 1j)/math.sqrt(2)
    return out


def synthetic_invariants_synthetic_llss(basis:ModelBasis,flavour:np.ndarray)->np.ndarray:
    """Gauge-singlet LL S1† S2 source in real-scalars, all 3x3 flavours."""
    if np.shape(flavour)!=(3,3) or not np.allclose(flavour,np.asarray(flavour).T):
        raise ValueError('Require symmetric three-family seed')
    d1,d2,_=basis.dims
    T=invariant_two_doublets(d1,d2,bar_first=True)
    A=_complex_real_map(d1,conjugated=True)
    B=_complex_real_map(d2,conjugated=False)
    pair=np.einsum('ijab,aA,bB->ijAB',T,A,B,optimize=True)
    c=np.zeros((basis.nf,basis.nf,basis.ns,basis.ns),complex)
    for p in range(3):
        for q in range(3):
            for i in range(2):
                for j in range(2):
                    f,h=basis.leptons[p][i],basis.leptons[q][j]
                    c[f,h,4:4+2*d1,4+2*d1:]+=flavour[p,q]*pair[i,j]
    return symmetrize(c)


def synthetic_portal(basis:ModelBasis,strength:float)->np.ndarray:
    """Real quartic for gauge singlet H H S1 S2† + h.c., 4! convention."""
    d1,d2,_=basis.dims
    T=invariant_two_doublets(d1,d2,bar_second=True)
    H=_complex_real_map(2,conjugated=False)
    A=_complex_real_map(d1,conjugated=False)
    B=_complex_real_map(d2,conjugated=True)
    L=np.einsum('ijab,iI,jJ,aA,bB->IJAB',T,H,H,A,B,optimize=True)
    raw=np.zeros((basis.ns,)*4,complex)
    raw[:4,:4,4:4+2*d1,4+2*d1:]=float(strength)*L
    lam=np.zeros_like(raw)
    for p in permutations(range(4)):
        lam+=raw.transpose(p)+raw.conj().transpose(p)
    if np.max(abs(lam.imag))>1e-10:raise RuntimeError('Blocked_PortalNotReal')
    return lam.real

# ward_singlet_v7 reference
ward_singlet_v7_synthetic_llss = synthetic_invariants_synthetic_llss

STATUS='WardProjectedBoundaryDiagnosticOnly'


def sha256(path: Path) -> str:
    hasher=hashlib.sha256()
    with Path(path).open('rb') as fh:
        for block in iter(lambda:fh.read(1024*1024),b''):
            hasher.update(block)
    return hasher.hexdigest()


def _gauge_norm(c:np.ndarray,basis) -> dict[str,float]:
    """Max Frobenius Ward numerator / Frobenius tensor norm per group."""
    denom=float(np.linalg.norm(c))
    if denom<=1e-100:
        return {key:0. for key in ('SU2','U1','SU3')}
    out={}
    for name,gens in basis.generators().items():
        val=0.
        for tf,ts in gens:
            ward=(np.einsum('ki,kjab->ijab',tf,c,optimize=True)
                 +np.einsum('kj,ikab->ijab',tf,c,optimize=True)
                 +np.einsum('ca,ijcb->ijab',ts,c,optimize=True)
                 +np.einsum('cb,ijac->ijab',ts,c,optimize=True))
            val=max(val,float(np.linalg.norm(ward))/denom)
        out[name]=val
    return out


def project_a4_boundary(initial:np.ndarray, *, model:str='A_-4',
                        min_kept_fraction:float=1e-8) -> tuple[np.ndarray,dict]:
    """Orthogonal projection ONLY of the LLSS block of A(-4).

    Invariant template basis: six symmetric flavour combinations, each with
    unique SU(2) coupling for the A singlet-triplet scalar representations.
    Projection coefficients may depend on the unknown native basis; results
    are explicitly diagnostic and must never be counted as genuine SMEFT.
    """
    if model!='A_-4':
        raise ValueError('v7 projection authorised only for A_-4; other source maps unresolved')
    basis=build_basis(model)
    c=np.asarray(initial,np.complex128)
    shape=(basis.nf,basis.nf,basis.ns,basis.ns)
    if c.shape!=shape or not np.isfinite(c).all():
        raise ValueError('Bad canonical full Wilson boundary geometry/nonfinite input')
    if symmetry_residual(c)>max(1e-24,1e-9*float(np.max(np.abs(c)))):
        raise ValueError('Input lacks declared fermion/scalar exchange symmetry')
    ls=[i for pair in basis.leptons for i in pair]
    hs=list(range(4,basis.ns))
    ix=np.ix_(ls,ls,hs,hs)
    source=np.asarray(c[ix],complex)
    norm=float(np.linalg.norm(source))
    if norm<1e-100:
        raise ValueError('Zero LLSS source: cannot infer nontrivial Ward projection')
    # Use the established synthetic invariant *as an algebraic basis*, not as
    # a replacement source or as a physical coupling normalization.
    modes=[]
    for p in range(3):
        for q in range(p,3):
            flavour=np.zeros((3,3),complex)
            flavour[p,q]=flavour[q,p]=1.
            t=ward_singlet_v7_synthetic_llss(basis,flavour)
            modes.append((p,q,np.asarray(t[ix],complex)))
    replacement=np.zeros_like(source)
    components=[]
    for p,q,t in modes:
        tnorm=float(np.vdot(t,t).real)
        if tnorm<=1e-80: raise RuntimeError('Invariant template has zero norm')
        coef=np.vdot(t,source)/tnorm
        replacement+=coef*t
        components.append({'flavour_pair':[p+1,q+1],
                           'template_coefficient':{'real':float(coef.real),'imag':float(coef.imag)},
                           'contribution_norm':float(abs(coef)*np.sqrt(tnorm))})
    kept=float(np.linalg.norm(replacement))
    removed=float(np.linalg.norm(source-replacement))
    fraction=kept/norm
    if fraction<min_kept_fraction:
        raise ValueError(f'Ward invariant projection nearly zero: kept_fraction={fraction:.4g}')
    result=c.copy();result[ix]=replacement
    # Only the original LLSS block is replaced; all other fermion and
    # scalar sectors, including independently present hard C5, are unchanged.
    outside=c.copy();outside[ix]=0
    other_norm=float(np.linalg.norm(outside))
    restored_ward=_gauge_norm(result,basis)
    if max(restored_ward.values())>1e-9:
        raise ValueError('Projected boundary still violates a gauge Ward identity; '
                         f'other_blocks_norm={other_norm:.6g}; ward={restored_ward}')
    proj_check=0.
    for _,_,t in modes:
        proj_check=max(proj_check,float(abs(np.vdot(t,source-replacement))
                                     /max(np.linalg.norm(t)*norm,1e-100)))
    if proj_check>1e-10:raise RuntimeError('Projection is not orthogonal to template span')
    after=result.copy();after[ix]=0
    outside_unchanged=bool(np.array_equal(outside,after))
    return result,{
        'format':'t3-ward-projected-A4-boundary-diagnostic-v7',
        'status':STATUS,'model':model,
        'unverified_Matchete_RGBeta_native_scalar_basis_map':True,
        'synthetic_invariant_used_only_as_normalised_linear_basis':True,
        'original_full_tensor_norm':float(np.linalg.norm(c)),
        'original_LLSS_norm':norm,'projected_LLSS_norm':kept,
        'discarded_LLSS_norm':removed,
        'kept_LLSS_frobenius_fraction':fraction,
        'discarded_LLSS_frobenius_fraction':removed/norm,
        'original_Ward':_gauge_norm(c,basis),
        'projected_Ward':restored_ward,
        'orthogonal_projection_residual':proj_check,
        'non_LLSS_tensor_unchanged':outside_unchanged,
        'projection_components':components,
        'not_physical_matching':True,
        'all_fermions_integrated_at_MF':True,
        'both_scalars_remain_active_to_MS':True,
    }
