"""Batch 16: source-CG -> reference-quartic span analysis for A(-4), D(-2).

This is a CONDITIONAL coordinate audit and re-evolution, not a demonstration
that RGBeta generator conventions, complex phase orientations, the full EFT1
ADM or finite matching have been independently established.

The archived Matchete quartic inventory is incomplete for the RG-closed
potential. Only reference directions lying in the archived native span are
reconstructed; all missing directions remain explicitly reference-generated.
The F threshold is not recomputed and the original Batch 13 files are read-only.
"""
from __future__ import annotations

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
FORMAT = 't3-native-rgbeta-scalar-coordinate-span-batch16-v1'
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


def relative(a: Any, b: Any) -> float:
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
    linearity=relative(mixed,a*t_re+b*t_im)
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
    from validation.matching.conditional.two_model_physical_closure_batch14 import (
        _baseline_reference_columns, numeric_quartic_source_channel)
    from validation.matching.conditional.native_triplet_basis_batch15 import (
        heavy_source_from_reference)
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
        residual=relative(native_tensor,ref_tensor)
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
    from validation.matching.conditional.two_model_master_wilson_batch13 import encode_complex
    return encode_complex(value)
