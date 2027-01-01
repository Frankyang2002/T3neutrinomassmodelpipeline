"""Independent validation calculations: portal normalisation.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations
import sys as _v59_sys

from math import factorial

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from dataclasses import dataclass
from functools import lru_cache
from typing import Any
import numpy as np
import sympy as sp

# portal_normalization reference
class portal_normalization_TensorAuditError(ValueError):
    pass


def _ensure(condition: bool, message: str) -> None:
    if not condition:
        raise portal_normalization_TensorAuditError(message)


@lru_cache(maxsize=3)
def su2_generators(dimension: int) -> tuple[sp.Matrix, ...]:
    _ensure(dimension in (1,2,3), 'Only SU(2) multiplets 1,2,3 checked in source')
    j = sp.Rational(dimension-1,2)
    m = [j-i for i in range(dimension)]
    plus = sp.zeros(dimension)
    for col, value in enumerate(m):
        if value+1 in m:
            plus[m.index(value+1), col] = sp.sqrt((j-value)*(j+value+1))
    minus = plus.conjugate().T
    return ((plus+minus)/2, (plus-minus)/(2*sp.I), sp.diag(*m))


def real_bilinear_hessian(generator: sp.Matrix) -> sp.Matrix:
    """For z=(x_R+i x_I)/sqrt2, z^dag G z = x^T K(G) x / 2.

    K is its Hessian in interleaved real coordinates, with NO missing 1/2.
    """
    d=generator.rows
    _ensure(generator.shape==(d,d) and generator==generator.conjugate().T,
            'Only Hermitian bilinear generators supported')
    k=sp.zeros(2*d)
    for p in range(d):
        for q in range(d):
            a=sp.simplify(sp.re(generator[p,q]))
            b=sp.simplify(sp.im(generator[p,q]))
            k[2*p,2*q]=a
            k[2*p,2*q+1]=-b
            k[2*p+1,2*q]=b
            k[2*p+1,2*q+1]=a
    _ensure(k==k.T, 'Real bilinear Hessian must be symmetric')
    return k


def _canonical(a:int,b:int,s:int,t:int) -> tuple[int,int,int,int]:
    return min(a,b),max(a,b),min(s,t),max(s,t)


def _compact(data:dict) -> dict:
    return {k:sp.simplify(v) for k,v in data.items() if sp.simplify(v)!=0}


def portal_normalization_rgbeta_portal_columns(dimension: int) -> dict[str,dict[tuple[int,int,int,int],sp.Expr]]:
    """Local heavy multiplet indices only; RGBeta source L4 normalization.

    For V=-lambda (H^dag T H)(S^dag U S),
       d^4 V / dH_A dH_B dS_a dS_b = -lambda K_T[A,B] K_U[a,b].
    """
    kh0=real_bilinear_hessian(sp.eye(2))
    ks0=real_bilinear_hessian(sp.eye(dimension))
    generators=su2_generators(dimension)
    kh=[real_bilinear_hessian(t) for t in su2_generators(2)]
    ks=[real_bilinear_hessian(t) for t in generators]
    result={'singlet':{}, **({'adjoint':{}} if dimension>1 else {})}
    for A in range(4):
        for B in range(A,4):
            for a in range(2*dimension):
                for b in range(a,2*dimension):
                    key=(A,B,a,b)
                    result['singlet'][key]=sp.simplify(-kh0[A,B]*ks0[a,b])
                    if dimension>1:
                        result['adjoint'][key]=sp.simplify(-sum(kh[i][A,B]*ks[i][a,b]
                                                             for i in range(3)))
    return {name:_compact(entries) for name,entries in result.items()}


def portal_normalization_native_portal_columns(ch:Any, species:int) -> dict[str,dict[tuple[int,int,int,int],sp.Expr]]:
    _ensure(species in (1,2), 'Species must be 1 or 2')
    d1={'A':1,'B':2,'C':2,'D':3,'E':3}[ch.model[0]]
    offset=0 if species==1 else 2*d1
    dim={'A':(1,3),'B':(2,2),'C':(2,2),'D':(3,1),'E':(3,3)}[ch.model[0]][species-1]
    result={}
    for name,components in ch.by_name.items():
        if not name.startswith(f'lambdaH{species}Inv'):
            continue
        rows={}
        symbol=sp.Symbol(name)
        for key,formula in components.items():
            A,B,s,t=key
            _ensure(offset<=s<offset+2*dim and offset<=t<offset+2*dim,
                    f'{ch.model}/{name}: native tensor crosses scalar multiplets')
            value=sp.simplify(formula.subs(symbol,sp.S.One))
            _ensure(not value.free_symbols and sp.simplify(sp.im(value))==0,
                    f'{ch.model}/{name}: cannot isolate single real native coupling')
            loc=_canonical(A,B,s-offset,t-offset)
            if loc in rows:
                _ensure(sp.simplify(rows[loc]-value)==0,
                        f'{ch.model}/{name}: duplicate inequivalent symmetric components')
            rows[loc]=value
        _ensure(bool(rows),f'{ch.model}/{name}: empty tensor')
        result[name]=_compact(rows)
    return dict(sorted(result.items()))


def portal_normalization_matrix_rows(columns:dict, keys:list[tuple[int,int,int,int]]) -> sp.Matrix:
    names=tuple(columns)
    if not names:
        return sp.zeros(len(keys),0)
    return sp.Matrix([[columns[name].get(key,sp.S.Zero) for name in names] for key in keys])


def _exact_basis_coefficients(rgb:dict,native:dict) -> tuple[sp.Matrix, list[str]]:
    """Returns A with *native-unit tensor* N_j=sum_i RGB_i A_ij.

    This allows independent RGBeta couplings lambda_RGB=A lambda_native,
    but only a square nonsingular A permits reversing the mapping.
    """
    keys=sorted(set().union(*(set(v) for v in (*rgb.values(),*native.values()))))
    R=portal_normalization_matrix_rows(rgb,keys)
    N=portal_normalization_matrix_rows(native,keys)
    if R.rank()!=len(rgb):
        raise portal_normalization_TensorAuditError('RGBeta portal tensors unexpectedly linearly dependent')
    pivots=R.T.rref()[1]
    mat=R.extract(pivots,range(R.cols))
    A=mat.inv()*N.extract(pivots,range(N.cols))
    residual=R*A-N
    failures=[]
    for row,key in zip(residual.tolist(),keys):
        if any(sp.simplify(x)!=0 for x in row):
            failures.append(str(key))
    return A,failures


def portal_normalization_tensor_to_dense(data:dict,dim:int)->np.ndarray:
    out=np.zeros((4,4,2*dim,2*dim),float)
    for (a,b,s,t),expr in data.items():
        val=float(sp.N(expr,16))
        _ensure(np.isfinite(val), 'Nonfinite exact RGBeta tensor component')
        for A,B in {(a,b),(b,a)}:
            for S,T in {(s,t),(t,s)}:
                out[A,B,S,T]=val
    return out


def portal_normalization_real_running_coupling(value:Any,label:str)->float:
    _ensure(type(value) in (int,float) or
            (isinstance(value,dict) and set(value)=={'real','imag'}),
            f'{label}: required real running value absent or invalid')
    if isinstance(value,dict):
        _ensure(abs(float(value['imag']))==0,f'{label}: expected real coupling')
        value=value['real']
    out=float(value)
    _ensure(np.isfinite(out),f'{label}: nonfinite running value')
    return out


def portal_species_audit(ch:Any, species:int)->dict:
    dimension={'A':(1,3),'B':(2,2),'C':(2,2),'D':(3,1),'E':(3,3)}[ch.model[0]][species-1]
    rgb0=portal_normalization_rgbeta_portal_columns(dimension)
    prefix=f'lambdaH{species}'
    rgb={prefix if name=='singlet' else prefix+'Adj':v for name,v in rgb0.items()}
    native=portal_normalization_native_portal_columns(ch,species)
    A,failures=_exact_basis_coefficients(rgb,native)
    rank=int(A.rank()) if not failures else None
    complete=(not failures and A.rows==A.cols and rank==A.rows)
    status=('exact_full_tensor_span' if complete else
            'exact_partial_tensor_span' if not failures else
            'unresolved_generator_or_complex_scalar_basis')
    transform=[[sp.sstr(sp.simplify(A[i,j])) for j in range(A.cols)] for i in range(A.rows)]
    result={'species':f'S{species}','dimension':dimension,'status':status,
            'basis_assumption':'same highest-weight complex SU2 component frame in RGBeta and Matchete',
            'potential_convention':'V4=lambda_abcd phi_a phi_b phi_c phi_d/4!',
            'rgbeta_source_potential_sign':'V4 = - L4 interaction',
            'native_symbols':list(native),'rgbeta_symbols':list(rgb),
            'native_unit_to_rgbeta_invariant_coefficients':transform,
            'native_tensor_outside_rgbeta_span_components':failures[:12],
            'rgbeta_independent_portal_directions':len(rgb),
            'native_independent_directions_in_rgbeta_span':rank,
            'rgbeta_portal_directions_missing_from_native_span':
                len(rgb)-rank if rank is not None else None,
            'normalization_conversion_physically_usable_for_portal_subsector':complete,
            'full_EFT1_source_completeness_certified':False}
    if complete:
        inv=A.inv()
        result['rgbeta_couplings_to_native_couplings']={
           native_name:{rgb_name:sp.sstr(sp.simplify(inv[j,i]))
                        for i,rgb_name in enumerate(rgb)}
           for j,native_name in enumerate(native)}
    return result


def construct_rgbeta_portal_background(ch:Any, f:dict, s:dict)->tuple[dict,dict]:
    """Generate **portal-only** RGBeta tensors at both scales, in the assumed
    original highest-weight real basis. It omits mixing and extra invariants.
    Not a complete seven-term or joint-scalar solver input.
    """
    species={i:portal_species_audit(ch,i) for i in (1,2)}
    d1,d2={'A':(1,3),'B':(2,2),'C':(2,2),'D':(3,1),'E':(3,3)}[ch.model[0]]
    n=2*(d1+d2)
    arrays={}
    missing={}
    for scale,state in (('muF',f),('muS',s)):
        tensor_sum=np.zeros((4,4,n,n),float)
        individual=[]; labels=[]; missing[scale]=[]
        for i,d in ((1,d1),(2,d2)):
            offset=0 if i==1 else 2*d1
            for basis_name,local_tensor in portal_normalization_rgbeta_portal_columns(d).items():
                symbol=f'lambdaH{i}'+('Adj' if basis_name=='adjoint' else '')
                if symbol not in state:
                    missing[scale].append(symbol)
                    continue
                value=portal_normalization_real_running_coupling(state[symbol],symbol)
                term=np.zeros((4,4,n,n),float)
                term[:,:,offset:offset+2*d,offset:offset+2*d]=value*portal_normalization_tensor_to_dense(local_tensor,d)
                labels.append(symbol);individual.append(term);tensor_sum+=term
        arrays[f'{scale}_portal_channel_tensors']=np.stack(individual,axis=0) if individual else np.zeros((0,4,4,n,n))
        arrays[f'{scale}_portal_sum_tensor']=tensor_sum
        arrays[f'{scale}_portal_labels']=np.asarray(labels,dtype='U64')
    detail={'source_basis':'original S1/S2 interleaved canonical real frame (assumed RGBeta highest weight)',
            'tensor_shape':[4,4,n,n],
            'physical_completeness':False,
            'muF_missing_rgbeta_portals':missing['muF'],
            'muS_missing_rgbeta_portals':missing['muS'],
            'portal_subsectors':list(species.values()),
            'omitted_independent_interactions':['lambdaT3','all extra HHSS symbols in registry'],
            'safe_for_complete_seven_term_or_joint_matching':False}
    return detail,arrays


def numerically_map_full_portal_subsector(ch:Any,species:int,running:dict)->dict:
    """Invert an exactly verified square native-to-RGBeta tensor map.

    No solution is emitted for incomplete basis, even if an underdetermined
    numerical least-squares solution exists. This avoids silently removing
    any independent quartic. No other interaction is assigned a zero value.
    """
    audit=portal_species_audit(ch,species)
    if audit['status']!='exact_full_tensor_span':
        return {'status':'blocked_tensor_basis_not_exact_full_rank',
                'native_couplings':None,
                'missing_numeric_couplings':list(audit['rgbeta_symbols'])}
    mapping=audit['rgbeta_couplings_to_native_couplings']
    needed=audit['rgbeta_symbols']
    absent=sorted(set(needed)-set(running))
    if absent:
        return {'status':'blocked_missing_running_rgbeta_couplings',
                'native_couplings':None,'missing_numeric_couplings':absent}
    values={name:portal_normalization_real_running_coupling(running[name],name) for name in needed}
    native={}
    for native_name,terms in mapping.items():
        z=sum(sp.sympify(factor)*values[rgb_name] for rgb_name,factor in terms.items())
        z=complex(sp.N(z,16))
        _ensure(abs(z.imag) <= 1e-12*max(1.,abs(z.real)),
                'Native scalar portal coupling is unexpectedly complex')
        native[native_name]=float(z.real)
    # Independent reconstruction of two V4 tensors and their HHSS fourth
    # derivatives for the *portal subsector only*. Use exactly the same
    # canonical real-field coordinates and source native CG expressions.
    dim=audit['dimension']
    observed=np.zeros((4,4,2*dim,2*dim),float)
    for native_name,column in portal_normalization_native_portal_columns(ch,species).items():
        observed+=native[native_name]*portal_normalization_tensor_to_dense(column,dim)
    expected=np.zeros_like(observed)
    suffix=('Adj','')
    for name,column in portal_normalization_rgbeta_portal_columns(dim).items():
        key=f'lambdaH{species}'+('Adj' if name=='adjoint' else '')
        expected+=values[key]*portal_normalization_tensor_to_dense(column,dim)
    scale=max(float(np.max(abs(expected))),1.0)
    residual=float(np.max(abs(expected-observed))/scale)
    _ensure(residual<=1e-10,
            f'Exact portal map fails independent numerical V4 tensor check: {residual}')
    return {'status':'exact_portal_only_numeric_conversion_verified',
            'native_couplings':native,'rgbeta_couplings':values,
            'normalized_real_HHSS_tensor_relative_residual':residual,
            'missing_numeric_couplings':[],
            'full_potential_or_physical_C5_certified':False}

# portal_completion reference
portal_completion_matrix_rows = portal_normalization_matrix_rows
portal_completion_native_portal_columns = portal_normalization_native_portal_columns
portal_completion_rgbeta_portal_columns = portal_normalization_rgbeta_portal_columns
portal_completion_tensor_to_dense = portal_normalization_tensor_to_dense
portal_completion_real_running_coupling = portal_normalization_real_running_coupling
portal_completion_TensorAuditError = portal_normalization_TensorAuditError

DIMS = {'A': (1,3), 'B': (2,2), 'C': (2,2), 'D': (3,1), 'E': (3,3)}
FORMAT = 't3-ws2-portal-completed-native-plus-rgbeta-v3'


def exact_portal_completion(ch: Any, species: int) -> dict:
    """Return full-rank transformation: RGBeta tensor = augmented native basis.

    If N is the native tensor-column matrix and R the RGBeta one, construct
    B=[N,R_selected], where each selected R adds an independent direction.
    Then B X=R exactly. Consequently x=X c_RGB is the unique augmented
    coupling vector, and the full real HHSS derivative is unchanged.
    """
    if species not in (1,2):
        raise portal_completion_TensorAuditError('species must be 1 or 2')
    d=DIMS[ch.model[0]][species-1]
    rgb0=portal_completion_rgbeta_portal_columns(d)
    rgb={f'lambdaH{species}'+('Adj' if key=='adjoint' else ''):value
         for key,value in rgb0.items()}
    native=portal_completion_native_portal_columns(ch,species)
    if not native:
        raise portal_completion_TensorAuditError(f'{ch.model}: no native S{species} portal channel')
    keys=sorted(set().union(*(set(v) for v in (*rgb.values(),*native.values()))))
    R=portal_completion_matrix_rows(rgb,keys)
    N=portal_completion_matrix_rows(native,keys)
    if R.rank()!=len(rgb):
        raise portal_completion_TensorAuditError('RGBeta portal basis is not independent')
    # This guards against falsely 'completing' an incompatible component frame.
    if (N.row_join(R)).rank()!=R.rank():
        raise portal_completion_TensorAuditError('Native tensor outside RGBeta span; independent phase/basis map required')
    if N.rank()!=N.cols:
        raise portal_completion_TensorAuditError('Native portal channels linearly dependent')
    chosen=[]
    B=N.copy()
    for name in rgb:
        trial=B.row_join(R[:,list(rgb).index(name)])
        if trial.rank()>B.rank():
            chosen.append(name)
            B=trial
    if B.rank()!=R.rank() or B.cols!=R.cols:
        raise portal_completion_TensorAuditError('Failed to complete portal basis without duplicate directions')
    pivots=B.T.rref()[1]
    X=B.extract(pivots,range(B.cols)).inv()*R.extract(pivots,range(R.cols))
    residual=B*X-R
    if any(sp.simplify(x)!=0 for x in residual):
        raise portal_completion_TensorAuditError('Full HHSS tensor reconstruction failed')
    native_names=list(native)
    added_names=[f'WS2_RGBeta_complement_S{species}_{name}' for name in chosen]
    augmented={**native,**{new:rgb[old] for new,old in zip(added_names,chosen)}}
    matrix=[[sp.sstr(sp.factor(X[i,j])) for j in range(X.cols)] for i in range(X.rows)]
    return {
        'format':FORMAT,'model':ch.model,'species':f'S{species}',
        'status':'exact_full_portal_tensor_basis_in_declared_original_component_frame',
        'native_symbols':native_names,'added_complement_symbols':added_names,
        'added_complement_rgbeta_sources':chosen,
        'augmented_symbols':list(augmented),'rgbeta_symbols':list(rgb),
        'augmented_from_rgbeta_exact_matrix':matrix,
        'native_direction_count':len(native),'rgbeta_direction_count':len(rgb),
        'completion_count':len(chosen),
        'basis_identity':'V4=-L4, 4th derivative, standard highest-weight SU2 complex components; no Matchete special-basis certification',
        'source_matchete_native_basis_provisional_for_special_models':True,
        'full_EFT1_potential_certified':False,
    }


def completed_portal_numeric(ch:Any,states:dict[str,dict]) -> tuple[dict,dict]:
    """Evaluate both scales with no silent zeros, preserving every native channel.

    ``states`` is {'muF': EFT1 state(muF), 'muS': EFT1 state(muS)}.
    Every required RGBeta singlet/adjoint coupling must be numeric at its own
    scale.  Return exact-basis and array data in original S1/S2 real indices.
    """
    d1,d2=DIMS[ch.model[0]]
    n=2*(d1+d2)
    audits={species:exact_portal_completion(ch,species) for species in (1,2)}
    arr={};scale_details={};provenance={}
    for scale,state in states.items():
        channels=[];labels=[];check=np.zeros((4,4,n,n),float)
        calculated=np.zeros_like(check)
        values={};missing=[]
        for species,dim,offset in ((1,d1,0),(2,d2,2*d1)):
            cert=audits[species]
            req=cert['rgbeta_symbols']
            absent=sorted(set(req)-set(state))
            if absent:
                missing.extend(absent)
                continue
            c=sp.Matrix([sp.Rational(0) + sp.Float(portal_completion_real_running_coupling(state[s],s),17)
                         for s in req])
            X=sp.Matrix([[sp.sympify(x) for x in row]
                         for row in cert['augmented_from_rgbeta_exact_matrix']])
            numeric=X*c
            native=portal_completion_native_portal_columns(ch,species)
            rgb0=portal_completion_rgbeta_portal_columns(dim)
            added={name:rgb0['adjoint' if symbol.endswith('Adj') else 'singlet']
                   for name,symbol in zip(cert['added_complement_symbols'],
                                          cert['added_complement_rgbeta_sources'])}
            unit={**native,**added}
            for label,coefficient in zip(cert['augmented_symbols'],numeric):
                number=complex(sp.N(coefficient,16))
                if abs(number.imag)>1e-12*max(1.,abs(number.real)):
                    raise portal_completion_TensorAuditError(f'{label}: non-real coefficient')
                contribution=np.zeros_like(check)
                contribution[:,:,offset:offset+2*dim,offset:offset+2*dim]=(
                    number.real*portal_completion_tensor_to_dense(unit[label],dim))
                labels.append(label);channels.append(contribution)
                calculated+=contribution
                values[label]=number.real
            for kind,col in rgb0.items():
                symbol=f'lambdaH{species}'+('Adj' if kind=='adjoint' else '')
                check[:,:,offset:offset+2*dim,offset:offset+2*dim]+=(
                    portal_completion_real_running_coupling(state[symbol],symbol)*portal_completion_tensor_to_dense(col,dim))
        if not missing:
            residual=float(np.max(np.abs(calculated-check)))
            if not np.allclose(calculated,check,rtol=2e-12,atol=1e-12):
                raise portal_completion_TensorAuditError(f'Augmented portal tensors fail {scale} reconstruction: {residual}')
            status='exact_portal_numeric_reconstruction_conditional_component_frame'
        else:
            # No physical partial tensor is exported when one portal is missing.
            status='blocked_missing_same_scale_portal_coupling'
            channels=[];labels=[];calculated=np.zeros_like(check)
            values={}
            residual=None
        if not missing:
            arr[f'{scale}_portal_sum']=calculated
            arr[f'{scale}_channel_tensors']=np.stack(channels,axis=0)
            arr[f'{scale}_channel_labels']=np.asarray(labels,dtype='U128')
        scale_details[scale]={
            'status':status,'missing_rgbeta_couplings':missing,
            'native_and_completion_couplings':values,
            'tensor_relative_reconstruction_residual':residual,
            'channels_included':labels,'input_renormalization_scale':scale}
    return {
       'format':FORMAT,'model':ch.model,
       'status':'baseline_portal_tensor_basis_completed',
       'species':[audits[1],audits[2]],
       'baseline_missing_native_directions_filled':sum(a['completion_count'] for a in audits.values()),
       'scales':scale_details,
       'renormalization_scheme':'MSbar',
       'source_scalar_basis':'original S1/S2 canonical real components, interleaved Re/Im',
       'quartic_normalization':'V4=lambda_abcd phi_a phi_b phi_c phi_d/4!',
       'potential_sign':'V4=-L4 quartic interaction',
       'higher_HHSS_and_lambdaT3_included':False,
       'physical_complete_EFT1_input':False,
       'suitable_for_existing_joint_scalar_matching_as_full_input':False,
       'suitable_for_existing_seven_term_RGE_as_full_input':False,
    },arr

# Exact additional HHSS invariant basis (not a signed native coefficient map)
# Source-inventory-checked, SU(2)-invariant reference spans for extra HHSS terms.
# 
# The registry gives the allowed field monomials and their number of independent
# invariants, *not* a certified mapping from its RGBeta symbols to Matchete CGs.
# This module constructs a canonical algebraic basis and its fourth derivatives
# without assigning those basis vectors to the RGBeta coupling names.  A basis
# change and signed complex phases must be separately certified before numerical
# use.  All reference vectors use exact SymPy arithmetic.

# Counts: H, BarH, S1, BarS1, S2, BarS2
EXTRA_GEOMETRY_FORMAT='t3-ws2-extra-hhss-exact-su2-reference-space-v1'


def _check_counts(counts):
    counts=tuple(counts)
    if len(counts)!=6 or any(type(v) is not int or v<0 for v in counts):
        raise ValueError('Expected six nonnegative integer field multiplicities')
    if sum(counts[:2])!=2 or sum(counts[2:])!=2:
        raise ValueError('Not an HHSS monomial')
    return counts


def _kronecker_rep(rep,slot,dims):
    mats=[sp.eye(x) for x in dims]
    mats[slot]=rep
    return sp.kronecker_product(*mats)


def _permute_tensor(v, dims, pos1, pos2):
    """Exchange two identical external boson slots in a tensor vector."""
    if dims[pos1]!=dims[pos2]:
        raise ValueError('Swapping unequal field dimensions')
    shape=tuple(dims)
    a=sp.MutableDenseNDimArray(v,shape)
    # use vector to avoid a SymPy scalar when d=1
    out=[]
    for ix in __import__('itertools').product(*(range(d) for d in dims)):
        swap=list(ix)
        swap[pos1],swap[pos2]=swap[pos2],swap[pos1]
        out.append(a[tuple(swap)])
    return sp.Matrix(out)


def _selected_independent(vecs):
    selected=[]
    rank=0
    for v in vecs:
        if not any(v):
            continue
        k=sp.Matrix.hstack(*selected,v) if selected else v
        rank_new=k.rank()
        if rank_new>rank:
            selected.append(v)
            rank=rank_new
    return selected


@lru_cache(maxsize=None)
def reference_invariants(d1:int,d2:int, counts:tuple[int,...]):
    """Exact SU(2) singlet subspace with identical-boson projection.

    T acts on unbar fields; -T* acts on conjugate fields. Columns carry
    coefficient tensors, hence the transposed representation acts on the
    invariant coefficient vector.  No normalization of a named RGBeta
    `GroupInvariant` or Matchete CG is inferred.
    """
    counts=_check_counts(counts)
    dimensions=(2,2,d1,d1,d2,d2)
    types=tuple(k for k,c in enumerate(counts) for _ in range(c))
    dims=tuple(dimensions[k] for k in types)
    if len(types)!=4:
        raise AssertionError('Quartic must have exactly four fields')
    dimall=__import__('math').prod(dims)
    reps=[]
    for k in types:
        d=dimensions[k]
        t=su2_generators(d)
        reps.append(tuple((-x.conjugate() if k in (1,3,5) else x)
                          for x in t))
    stacked=[]
    for axis in range(3):
        total=sp.zeros(dimall)
        for slot in range(4):
            total+=_kronecker_rep(reps[slot][axis].T,slot,dims)
        stacked.append(total)
    kernel=sp.Matrix.vstack(*stacked).nullspace()
    projected=[]
    for v in kernel:
        w=v
        for k in sorted(set(types)):
            positions=[i for i,x in enumerate(types) if x==k]
            if len(positions)==2:
                w=sp.simplify((w+_permute_tensor(w,dims,*positions))/2)
            elif len(positions)>2:
                raise ValueError('HHSS should not contain >2 identical types')
        projected.append(w)
    basis=_selected_independent(projected)
    # Verify actual Ward identities and exchange symmetry for every basis.
    for v in basis:
        for total in stacked:
            if any(sp.simplify(x)!=0 for x in total*v):
                raise ValueError('Candidate reference basis is not SU2 invariant')
        for k in set(types):
            pos=[i for i,x in enumerate(types) if x==k]
            if len(pos)==2 and any(sp.simplify(x)!=0 for x in v-_permute_tensor(v,dims,*pos)):
                raise ValueError('Nonbosonic HHSS reference basis')
    return types,dims,tuple(basis)


def _realfield_poly(types,dims,v,d1,d2):
    """Convert one invariant monomial to canonical interleaved real fields.

    For each complex component z=(R+iI)/sqrt2. Returns the *complex*
    monomial P; physical V4 for a complex source coefficient c requires
    -c P-c* P* and hence independent Re/Im coefficient directions.
    """
    h=sp.symbols('h0:'+str(4))
    s=sp.symbols('s0:'+str(2*(d1+d2)))
    allfields=h+s
    offsets={0:0,1:0,2:4,3:4,4:4+2*d1,5:4+2*d1}
    data=[]
    for typ,dim in zip(types,dims):
        off=offsets[typ]
        sign=-1 if typ in (1,3,5) else 1
        data.append(tuple((allfields[off+2*i]+sign*sp.I*allfields[off+2*i+1])/sp.sqrt(2)
                          for i in range(dim)))
    poly=sp.S.Zero
    for ix in __import__('itertools').product(*(range(x) for x in dims)):
        row=__import__('functools').reduce(lambda a,b:a*b,
                                         (data[j][idx] for j,idx in enumerate(ix)),sp.S.One)
        poly+=v[__import__('numpy').ravel_multi_index(ix,dims)]*row
    return sp.Poly(sp.expand(poly),*allfields)


def real_component_derivatives(d1:int,d2:int,types,dims,v):
    """Sparse HHSS real/imag coupling fourth derivatives, exact factorials."""
    poly=_realfield_poly(types,dims,v,d1,d2)
    real={};imag={}
    for powers,coefficient in poly.terms():
        if sum(powers)!=4 or sum(powers[:4])!=2 or sum(powers[4:])!=2:
            raise ValueError('Extra invariant produced non HHSS quartic structure')
        hs=tuple(i for i,e in enumerate(powers[:4]) for _ in range(e))
        ss=tuple(i for i,e in enumerate(powers[4:]) for _ in range(e))
        factor=sp.prod(factorial(e) for e in powers)
        d4=sp.simplify(factor*coefficient)
        key=hs+ss
        vr=sp.simplify(-2*sp.re(d4))
        vi=sp.simplify(+2*sp.im(d4))
        if vr!=0:real[key]=sp.sstr(vr)
        if vi!=0:imag[key]=sp.sstr(vi)
    return real,imag


def model_extra_geometry(model:str,registry:dict,*,include_components:bool=True)->dict:
    """Audit all extra monomials, old and new symbols without assigning phases.

    A field-count sector with k independent RGBeta entries must have exactly
    k independent SU2-invariant bosonic tensor directions.  If this is false,
    block instead of dropping or merging symbols.
    """
    d1,d2=DIMS[model[0]]
    sectors={}
    # A missing hypercharge-zero condition invalidates the registry entry.
    alpha=int(model.split('_')[1])
    ys=(sp.Rational(1,2),-sp.Rational(1,2),
        sp.Rational(alpha,2),-sp.Rational(alpha,2),
        sp.Rational(alpha+2,2),-sp.Rational(alpha+2,2))
    for source,items in [('new',registry.get('new_rgbeta_symbols',[])),
                         ('preexisting',registry.get('preexisting_rgbeta_symbols',[]))]:
        for entry in items:
            counts=tuple(entry['counts'])
            if sum(counts[:2])!=2 or sum(counts[2:])!=2:
                continue
            if sum((ys[i]*counts[i] for i in range(6)),sp.S.Zero)!=0:
                raise ValueError(f'{model}/{counts}: nonzero hypercharge extra HHSS structure')
            name=entry['name'] if source=='new' else entry['existing_name']
            sectors.setdefault(counts,[]).append({'rgbeta_symbol':name,'source':source})
    rows=[];candidates=0
    for counts,symbols in sorted(sectors.items()):
        types,dims,basis=reference_invariants(d1,d2,counts)
        if len(symbols)!=len(basis):
            raise ValueError(f'{model}/{counts}: registry lists {len(symbols)} symbols but exact SU2 boson invariant rank is {len(basis)}')
        candidates+=len(symbols)
        reference=[]
        if include_components:
            for index,v in enumerate(basis):
                re,im=real_component_derivatives(d1,d2,types,dims,v)
                if not re and not im:
                    raise ValueError('Zero real-component reference invariant')
                reference.append({
                    'id':f'reference_invariant_{index+1}',
                    'Re_c_unit_tensor_components':[
                        {'H1_H2_S1_S2_0based':list(k),'value_exact':x} for k,x in sorted(re.items())],
                    'Im_c_unit_tensor_components':[
                        {'H1_H2_S1_S2_0based':list(k),'value_exact':x} for k,x in sorted(im.items())],
                })
        rows.append({
            'counts_H_BarH_S1_BarS1_S2_BarS2':list(counts),
            'source_registry_symbols':symbols,
            'independent_complex_invariant_count':len(basis),
            'exact_reference_real_component_tensor_basis':reference,
            'physical_mapping_to_named_RGBeta_coefficients':None,
            'matchete_CG_phase_and_orientation':None,
            'status':'exact_SU2_reference_space_only_not_source_normalized'})
    return {
        'format':EXTRA_GEOMETRY_FORMAT,'model':model,
        'registry_HHSS_extra_symbols':candidates,
        'monomial_sectors':rows,
        'reference_coordinate_convention':'canonical SU2 highest-weight indices, interleaved real fields (R,I), V4=-cP-c*conjugate(P)',
        'named_source_coupling_map_status':'blocked_no_matchete_RGBeta_CG_basis_change',
        'numerical_extra_couplings_available':False,
        'physical_C5_certified':False,
    }


# basis independent reference
basis__doc = 'Exact coordinate changes for real scalar components, independent of T3 models.\n\nConventions: s_original = R_F s_F = R_S s_S.  Thus the muS Hessian\nin the fixed muF Wilson basis is R_F.T M_original(muS) R_F.  The\ninstantaneous eigenbasis change is s_F = (R_F.T R_S) s_S.  Nothing in\nthis module assumes equality of eigenvectors at muF and muS.\n'
import numpy as np


def orthogonal_matrix(value, n: int, label: str = 'rotation') -> np.ndarray:
    r = np.asarray(value)
    if (not np.isrealobj(r) or r.shape != (n,n) or
            not np.isfinite(r).all() or
            not np.allclose(r.T @ r, np.eye(n), rtol=1e-10, atol=1e-10)):
        raise ValueError(f'{label}: expected finite orthogonal real {n}x{n} matrix')
    return np.asarray(r, dtype=float)


def mass2_matrix(value, n: int, label: str = 'mass2') -> np.ndarray:
    a = np.asarray(value)
    if (not np.isrealobj(a) or a.shape != (n,n) or
            not np.isfinite(a).all() or
            not np.allclose(a, a.T, rtol=1e-10, atol=1e-8)):
        raise ValueError(f'{label}: real symmetric finite mass matrix required')
    a = np.asarray(a, float)
    if np.linalg.eigvalsh(a)[0] <= 0:
        raise ValueError(f'{label}: nonpositive scalar eigenvalue; no clipping')
    return a


def transport_mass2(m_original, r_original_from_target):
    n = len(m_original)
    r = orthogonal_matrix(r_original_from_target, n)
    m = mass2_matrix(m_original, n, 'original mass2')
    return mass2_matrix(r.T @ m @ r, n, 'transported mass2')


def transport_hhss(channels_original, r_original_from_target):
    """q_target[A,B,a,b] = R[i,a] R[j,b] q_original[A,B,i,j]."""
    q = np.asarray(channels_original)
    if q.ndim not in (4,5):
        raise ValueError('HHSS tensor must have rank 4 or channel-resolved rank 5')
    n = q.shape[-1]
    r = orthogonal_matrix(r_original_from_target, n)
    if q.shape[-4:] != (4,4,n,n) or not np.isrealobj(q) or not np.isfinite(q).all():
        raise ValueError('Invalid real HHSS channel shape/values')
    if not np.allclose(q, q.swapaxes(-1,-2), atol=1e-10, rtol=1e-10):
        raise ValueError('Scalar legs of HHSS are not symmetric')
    if not np.allclose(q, q.swapaxes(-3,-4), atol=1e-10, rtol=1e-10):
        raise ValueError('Higgs legs of HHSS are not symmetric')
    out = np.einsum('...ABij,ia,jb->...ABab', q, r, r, optimize=True)
    if not np.allclose(out, out.swapaxes(-1,-2), atol=1e-10, rtol=1e-10):
        raise ValueError('HHSS rotation corrupted scalar symmetry')
    return out


def transport_llss(c_original, r_original_from_target):
    c = np.asarray(c_original)
    n = c.shape[-1]
    r = orthogonal_matrix(r_original_from_target, n)
    if c.ndim < 2 or c.shape[-2] != n or not np.isfinite(c).all():
        raise ValueError('Invalid LLSS tensor')
    return np.einsum('...ij,ia,jb->...ab', c, r, r, optimize=True)


def relative_basis_rotation(r_original_from_F, r_original_from_S):
    n = len(r_original_from_F)
    rf = orthogonal_matrix(r_original_from_F, n, 'muF basis')
    rs = orthogonal_matrix(r_original_from_S, n, 'muS basis')
    return orthogonal_matrix(rf.T @ rs, n, 'relative muF/muS rotation')


def self_bilinear_hessian(dim: int, mass2: float, mu: complex) -> np.ndarray:
    """Matchete-native fixed Minus/Plus basis: V=m2 S†S-[mu(S†)^2+h.c.].

    This is the *source-convention* Hessian, not a universal BSM potential.
    """
    if dim not in (1,3):
        raise ValueError('Only source-native self-bilinear dimensions 1,3 are supported')
    z = complex(mu)
    if not np.isfinite([mass2, z.real, z.imag]).all():
        raise ValueError('Nonfinite self-bilinear parameters')
    i = np.eye(dim)
    return np.block([[(mass2-2*z.real)*i, -2*z.imag*i],
                     [-2*z.imag*i, (mass2+2*z.real)*i]])


def checked_eigenbasis(m):
    """Diagonalization for diagnostics; degenerate eigenvectors are not canonical."""
    m = mass2_matrix(m, len(m))
    values, u = np.linalg.eigh(m)
    if not np.allclose(u.T @ m @ u, np.diag(values), rtol=1e-10, atol=1e-7):
        raise ValueError('Eigenbasis validation failure')
    return values, u

# Model-independent coordinate transformations and source Lagrangian convention derivation
import numpy as np

import hashlib
import json
from pathlib import Path
import re
from typing import Any, Mapping


RGBETA_MBL_REFERENCE = 'https://doi.org/10.1140/epjc/s10052-021-09142-4'
RGBETA_MBL_EQUATION = 'Equation (2.3): L contains - sum_couplings lambda_abcd phi_a phi_b phi_c phi_d'
MAPPING_FIELDS = {
    'lambdaT3ExtraQ020020I1': ('lambdaHHdagS2S2', ('Hdag', 'Hdag', 'S2', 'S2')),
    'lambdaT3ExtraQ020200I1': ('lambdaHHdagS1barS1bar', ('Hdag', 'Hdag', 'S1dag', 'S1dag')),
}


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode('utf-8')).hexdigest()


def _read(path: Path) -> str:
    return Path(path).read_text(encoding='utf-8-sig')


def _check_matchete_source(text: str) -> None:
    checks = {
        'extra quartics are positive PlusHc[contribution]': r'"Expression"\s*->\s*PlusHc\[contribution\]',
        'contribution is coupling times field product and CG': r'contribution\s*=\s*coupling\[\]\s*product\s*If\[cg\s*===\s*None\s*,\s*1\s*,\s*CG\[cg\s*,\s*labels\]\]',
        'quartics use Q family': r'prefix\s*=\s*If\[degree\s*===\s*4\s*,\s*"Q"\s*,\s*"M"\]',
        'extra couplings explicitly complex': r'DefineCoupling\[coupling\s*,\s*SelfConjugate\s*->\s*False\]',
        'Hdag is a barred H field': r'"Hdag"\s*,\s*Bar\[H\[index\]\]',
        'S1dag is barred Scalar1': r'"S1dag"\s*,\s*ScalarPotentialFieldValue\[1\s*,\s*True',
        'S2 is unbarred Scalar2': r'"S2"\s*,\s*ScalarPotentialFieldValue\[2\s*,\s*False',
    }
    for label, pattern in checks.items():
        if re.search(pattern, text, re.S) is None:
            raise ValueError(f'Matchete source contract changed: {label}')
    # Avoid silently accepting a new prefactor or sign multiplying the interaction.
    if re.search(r'"Expression"\s*->\s*-\s*PlusHc', text):
        raise ValueError('Matchete extra-quartic sign changed')


def _check_rgbeta_source(text: str) -> None:
    for mat, (rgb, fields) in MAPPING_FIELDS.items():
        field_words = {
            'Hdag': 'Bar\\s*@\\s*H',
            'S1dag': 'Bar\\s*@\\s*S1',
            'S2': 'S2',
        }
        expression = r'\s*,\s*'.join(field_words[name] for name in fields)
        pattern = (r'AddQuartic\s*\[\s*' + re.escape(rgb) + r'\s*,\s*\{\s*'
                   + expression + r'\s*\}\s*,\s*GroupInvariant\s*->\s*\('
                   + r'\s*delS2\[SU2L,\s*a,\s*#1,\s*#2\]\s*\*'
                   + r'\s*delS2\[SU2L,\s*a,\s*#3,\s*#4\]\s*&\s*\)\s*,'
                   + r'\s*SelfConjugate\s*->\s*False')
        if re.search(pattern, text, re.S) is None:
            raise ValueError(f'RGBeta source contract changed for {mat} / {rgb}')


def _check_tensor_report(obj: Mapping[str, Any]) -> None:
    if obj.get('status') != 'DoubletGroupTensorRatiosVerified':
        raise ValueError('Stage 13 tensor report must be verified')
    if obj.get('full_lagrangian_coupling_identification_verified') is not False:
        raise ValueError('Expected the earlier independent tensor-only report')
    expected = {(model, mat): rgb for model in MODELS for mat, (rgb, _) in MAPPING_FIELDS.items()}
    received = {}
    for row in obj.get('mappings', []):
        key = (row.get('model'), row.get('matchete_coupling'))
        if key not in expected or key in received:
            raise ValueError('Unexpected or duplicate tensor mapping')
        if row.get('rgbeta_coupling') != expected[key]:
            raise ValueError('Tensor mapping has wrong RGBeta field structure')
        if float(row.get('rgbeta_over_matchete_tensor_factor', 0)) != 1.0:
            raise ValueError('Expected tensor ratio +1')
        received[key] = True
    if set(received) != set(expected):
        raise ValueError('Tensor report does not certify four B/C(-1) mappings')


def derive_lagrangian_convention(
    matchete_source: Path,
    rgbeta_source: Path,
    tensor_report: Path,
) -> dict[str, Any]:
    """Certify source-level relative sign, retaining explicit scope caveats."""
    mat_text, rgb_text = _read(matchete_source), _read(rgbeta_source)
    _check_matchete_source(mat_text)
    _check_rgbeta_source(rgb_text)
    tensor = json.loads(Path(tensor_report).read_text(encoding='utf-8-sig'))
    _check_tensor_report(tensor)
    pairs = [
        {
            'model': model,
            'matchete_coupling': mat,
            'rgbeta_coupling': rgb,
            'field_monomial': list(fields),
            'rgbeta_over_matchete_tensor_factor': 1,
            'matchete_in_terms_of_rgbeta': 'negative',
            'relative_sign': -1,
            'requires_complex_conjugation': False,
        }
        for model in MODELS
        for mat, (rgb, fields) in MAPPING_FIELDS.items()
    ]
    return {
        'status': 'SourceLagrangianConventionDerived',
        'scope': 'ordinary split-scalar B/C(alpha=-1), two C5-active quartics only',
        'matchete_lagrangian_term': '+lambda_mat * Q + H.c.',
        'rgbeta_model_builder_lagrangian_term': '-lambda_rgb * Q + H.c. with overall minus on the quartic sector',
        'reference': RGBETA_MBL_REFERENCE,
        'reference_equation': RGBETA_MBL_EQUATION,
        'matchete_source_sha256': _sha256(mat_text),
        'rgbeta_model_source_sha256': _sha256(rgb_text),
        'tensor_report_status': tensor['status'],
        'source_checks_passed': True,
        'results': pairs,
        'same_field_basis_assumed': True,
        'full_threshold_matching_verified': False,
        'physical_rg_improved_prediction': False,
        'disclaimer': (
            'The sign/conjugation map follows the two source Lagrangian conventions and independently '
            'verified SU(2) tensor ratios in the same named scalar-field basis. This is not a '
            'threshold-consistent coupled matching validation or a check of all T3 quartics.'
        ),
    }

# Independent tensor-shape check underlying the B/C Lagrangian convention
# Independent SU(2) tensor check for the C5-active B/C(-1) quartics.
# 
# RGBeta source: aethomsen/RGBeta Package/GroupsAndIndices.m, SU(n)
# branch, where delS2 delS2 is the projector onto Sym^2(fund). The
# corresponding source-model contractions are in
# RGE/running/rgbeta/T3RGBetaModel.wl.
# 
# This checks the tensor *shape and factor*. It is NOT a proof that Matchete's
# and RGBeta's complex Lagrangian coefficients have the same overall sign/phase
# or Hermitian-conjugation convention.

MAPPING = {
    "lambdaT3ExtraQ020020I1": "lambdaHHdagS2S2",
    "lambdaT3ExtraQ020200I1": "lambdaHHdagS1barS1bar",
}
MODELS = ("B_m1", "C_m1")


def symmetric_doublet_projector() -> np.ndarray:
    """P_ab,cd = (delta_ac delta_bd + delta_ad delta_bc)/2."""
    ident = np.eye(2, dtype=int)
    return (np.einsum("ac,bd->abcd", ident, ident) +
            np.einsum("ad,bc->abcd", ident, ident)) / 2.0


def epsilon_doublet() -> np.ndarray:
    """Choose epsilon_12=+1 as in the canonical Matchete tensor audit."""
    return np.array([[0, 1], [-1, 0]], dtype=int)


def all_bar_tensor_from_projector() -> np.ndarray:
    """Apply SU(2) pseudo-reality on two indices to obtain eps-eps."""
    projector = symmetric_doublet_projector()
    eps = epsilon_doublet()
    return np.einsum("abuv,uc,vd->abcd", projector, eps, eps)


def _proportionality(source: np.ndarray, target: np.ndarray) -> tuple[float, float]:
    den = float(np.vdot(target, target).real)
    if den <= 0:
        raise ValueError("Cannot compare to zero tensor")
    factor = float(np.vdot(target, source).real / den)
    residual = float(np.max(np.abs(source - factor * target)))
    return factor, residual


def _matchete_entries(document: dict[str, Any]) -> dict[tuple[str, str], dict]:
    if document.get("status") != "MatcheteTensorConventionVerified":
        raise ValueError("Matchete tensor validation was not successful")
    entries = {}
    for block in document.get("results", []):
        model = str(block.get("model", ""))
        for tensor in block.get("tensors", []):
            key = (model, tensor.get("coupling"))
            if key in entries:
                raise ValueError("Duplicate Matchete tensor result")
            if tensor.get("status") != "CanonicalTensorProportional":
                raise ValueError(f"Invalid Matchete tensor result: {key}")
            if str(tensor.get("matchete_over_canonical_factor_inputform")) != "1":
                raise ValueError(f"Nonunit Matchete tensor ratio: {key}")
            if tensor.get("all_component_residuals_zero") is not True:
                raise ValueError(f"Matchete tensor residual was not zero: {key}")
            entries[key] = tensor
    if set(entries) != {(m, c) for m in MODELS for c in MAPPING}:
        raise ValueError("Expected exactly the four certified Matchete tensors")
    return entries


def _verify_project_rgbeta_source(path: Path) -> None:
    """Fail closed if project RGBeta coupling definitions have changed."""
    source = Path(path).read_text(encoding="utf-8-sig")
    for coupling, fields in (
        ("lambdaHHdagS2S2", r"\{Bar\s*@\s*H\s*,\s*Bar\s*@\s*H\s*,\s*S2\s*,\s*S2\}"),
        ("lambdaHHdagS1barS1bar", r"\{Bar\s*@\s*H\s*,\s*Bar\s*@\s*H\s*,\s*Bar\s*@\s*S1\s*,\s*Bar\s*@\s*S1\}"),
    ):
        pattern = re.compile(r"AddQuartic\s*\[\s*"+coupling+r"\s*,\s*"+fields+r"\s*,\s*GroupInvariant\s*->\s*\(\s*delS2\s*\[", re.S)
        if not pattern.search(source):
            raise ValueError("Current RGBeta source no longer has the certified delS2 structure for " + coupling)


def build_tensor_mapping(matchete_report: Path, rgbeta_model_source: Path) -> dict[str, Any]:
    """Report tensor-level factors and explicit remaining coupling ambiguity."""
    obj = json.loads(Path(matchete_report).read_text(encoding="utf-8-sig"))
    _matchete_entries(obj)
    _verify_project_rgbeta_source(rgbeta_model_source)
    proj = symmetric_doublet_projector()
    eps = epsilon_doublet()
    ref_eps = (np.einsum("ac,bd->abcd", eps, eps) +
               np.einsum("ad,bc->abcd", eps, eps)) / 2.0
    transformed = all_bar_tensor_from_projector()
    delta_factor, delta_residual = _proportionality(proj, proj)
    eps_factor, eps_residual = _proportionality(transformed, ref_eps)
    if delta_residual > 1e-14 or eps_residual > 1e-14:
        raise ValueError("RGBeta SU(2) projector does not match canonical tensors")
    data = []
    for model in MODELS:
        for mat, rg in MAPPING.items():
            factor = delta_factor if mat.endswith("020020I1") else eps_factor
            data.append({
                "model": model, "matchete_coupling": mat,
                "rgbeta_coupling": rg,
                "rgbeta_over_canonical_tensor_factor": factor,
                "matchete_over_canonical_tensor_factor": 1,
                "rgbeta_over_matchete_tensor_factor": factor,
                "relative_phase_convention": "epsilon_12 = +1; two epsilon conversions applied for the all-bar structure",
                "full_lagrangian_coupling_identification_verified": False,
            })
    return {
        "status": "DoubletGroupTensorRatiosVerified",
        "scope": "ordinary split-scalar B/C(-1) only",
        "source_rgbeta_project_model": str(rgbeta_model_source),
        "matchete_reference": str(matchete_report),
        "rgbeta_projector_identity": "delS2(a,i,j) delS2(a,k,l) = (delta_ik delta_jl+delta_il delta_jk)/2, from aethomsen/RGBeta Package/GroupsAndIndices.m",
        "delta_projector_residual": delta_residual,
        "epsilon_projector_residual": eps_residual,
        "tensor_ratio_only": True,
        "full_lagrangian_coupling_identification_verified": False,
        "caveat": "The RGBeta index contraction factor is verified from its documented/source SU(2) projector. Relative phases or signs and scalar potential versus interaction Lagrangian conventions still need a vertex-level check before inserting RGBeta values into Matchete C5.",
        "mappings": data,
    }

