"""Source-preserving Weinberg-purity and SU(2)xU(1) Ward diagnostics.

This is *not* a repaired EFT1 beta function or a new matching prescription.
Only read the full evolved Wilson coefficient; do not replace its LLHH entries.
Every candidate reindexing is diagnostic ONLY and may not be applied without an
independently established field map/provenance.
"""
from __future__ import annotations

from hashlib import sha256
from typing import Any
from Numerical.matching.ScalarMatching import extract_lepton_sectors, master_weinberg_template
from Numerical.matching.mass_basis.ScalarMassBasis import n_real, normalize_model
from Numerical.Pipeline import _load_pair, W_FORMAT

import json
import math
from validation.rge.wilson.basis import build_basis
from validation.rge.wilson.workflow import beta, total_beta
from pathlib import Path
import numpy as np


FORMAT = 't3-rough-llhh-source-projection-diagnostic-v1'
HIGGS = ('H[1,R]', 'H[1,I]', 'H[2,R]', 'H[2,I]')


def _complex(x: np.ndarray | complex) -> dict:
    a = np.asarray(x, dtype=np.complex128)
    return {'real': a.real.tolist(), 'imag': a.imag.tolist()}


def _weyl_doublet_generators() -> dict[str, np.ndarray]:
    return {
        'SU2_T1': np.array([[0., .5], [.5, 0.]], complex),
        'SU2_T2': np.array([[0., -.5j], [.5j, 0.]], complex),
        'SU2_T3': np.diag([.5, -.5]).astype(complex),
        'U1_Y': -.5*np.eye(2, dtype=complex),
    }


def _real_higgs_generator(generator: np.ndarray) -> np.ndarray:
    """Same interleaved-real convention as wilson.basis.real_scalar_generator."""
    g = np.zeros((4, 4), dtype=np.complex128)
    for i in range(2):
        for j in range(2):
            a, b = generator[i,j].real, generator[i,j].imag
            g[2*i:2*i+2, 2*j:2*j+2] = 1j*np.array([[b,a],[-a,b]])
    return g


def _ward(a: np.ndarray, f: np.ndarray, s: np.ndarray) -> np.ndarray:
    """Coefficient variation, with C_ijAB psi_i psi_j H_A H_B (all sums)."""
    return (np.einsum('ki,pqkjAB->pqijAB', f, a, optimize=True)
          + np.einsum('kj,pqikAB->pqijAB', f, a, optimize=True)
          + np.einsum('CA,pqijCB->pqijAB', s, a, optimize=True)
          + np.einsum('CB,pqijAC->pqijAB', s, a, optimize=True))


def _project(a: np.ndarray, template: np.ndarray) -> tuple[np.ndarray, float, np.ndarray]:
    c5 = np.einsum('pqijAB,ijAB->pq', a, template.conj(), optimize=True) / np.vdot(template,template)
    c5 = (c5 + c5.T) / 2
    reconstructed = np.einsum('pq,ijAB->pqijAB',c5,template,optimize=True)
    error = a - reconstructed
    return c5, float(np.linalg.norm(error)/max(float(np.linalg.norm(a)),1e-100)), error


def diagnose_llhh(a: np.ndarray, template: np.ndarray, *,
                  declared_c5: np.ndarray | None=None,
                  top_components: int=12) -> dict:
    """Quantify the exact C Weinberg-template residual before any projection.

    a[p,q,weak_i,weak_j,H_A,H_B] has shape (3,3,2,2,4,4).
    The caller must extract a from the full *actual* A tensor using its
    explicit lepton/Higgs indices (not a newly assumed position list).
    """
    a = np.asarray(a, dtype=np.complex128)
    template = np.asarray(template, dtype=np.complex128)
    if a.shape != (3,3,2,2,4,4) or template.shape != (2,2,4,4):
        raise ValueError('Expected source LLHH (3,3,2,2,4,4) and C template (2,2,4,4)')
    if not np.isfinite(a).all() or not np.isfinite(template).all() or not np.linalg.norm(template):
        raise ValueError('Nonfinite/zero source or template')
    if not np.allclose(a,a.transpose(1,0,3,2,4,5),rtol=1e-9,atol=1e-100):
        # The existing C preflight owns hard rejection of inconsistent tensors.
        raise ValueError('Full LLHH Weyl-pair symmetry violated')
    if not np.allclose(a,a.swapaxes(-1,-2),rtol=1e-9,atol=1e-100):
        raise ValueError('Full LLHH real-scalar-pair symmetry violated')
    c5,residual,error = _project(a,template)
    c5_component = 4*a[:,:,0,0,2,2]
    norm = float(np.linalg.norm(a))
    strength = float(np.linalg.norm(c5))
    template_norm = float(np.linalg.norm(template))
    wards = {}
    for name, gl in _weyl_doublet_generators().items():
        gs = _real_higgs_generator(.5*np.eye(2) if name=='U1_Y' else gl)
        ward = _ward(a,gl,gs)
        wards[name] = {'relative_to_LLHH':float(np.linalg.norm(ward)/max(norm,1e-100)),
                       'absolute_gev_inverse':float(np.linalg.norm(ward))}
    # These are NOT permitted field transformations: they are ranked solely
    # to identify a systematic index/sign convention discrepancy for review.
    weak_flip = [1,0]
    h_flip = [2,3,0,1]
    imag_flip = np.array([1,-1,1,-1],float)
    t_weak = np.take(np.take(template,weak_flip,axis=0),weak_flip,axis=1)
    t_higgs = np.take(np.take(template,h_flip,axis=2),h_flip,axis=3)
    alternatives = {
        'declared_C_Weinberg_template':template,
        'H_imaginary_components_conjugated':(template*imag_flip[None,None,:,None]*imag_flip[None,None,None,:]),
        'both_lepton_weak_components_swapped':t_weak,
        'H_doublet_components_swapped':t_higgs,
        'lepton_and_H_doublet_components_swapped':np.take(np.take(t_weak,h_flip,axis=2),h_flip,axis=3),
    }
    trials = sorted(({'hypothesis_only':name, 'relative_residual':_project(a,t)[1]}
                     for name,t in alternatives.items()),key=lambda d:d['relative_residual'])
    most=[]
    for flat in np.argsort(np.abs(error).ravel())[::-1][:max(0,int(top_components))]:
        p,q,i,j,A,B = (int(v) for v in np.unravel_index(int(flat),a.shape))
        v = a[p,q,i,j,A,B]
        diff = error[p,q,i,j,A,B]
        most.append({'flavours_zero_based':[p,q], 'weak_one_based':[i+1,j+1],
                     'higgs_real_labels':[HIGGS[A],HIGGS[B]],
                     'source_coefficient_gev_inverse':_complex(v),
                     'difference_from_Weinberg_gev_inverse':_complex(diff),
                     'absolute_difference_gev_inverse':float(abs(diff))})
    ans = {
        'format':FORMAT,
        'status':'SOURCE_DIAGNOSTIC_NOT_MATCHING',
        'source_LLHH_norm_gev_inverse':norm,
        'source_LLHH_maxabs_gev_inverse':float(np.max(abs(a))),
        'projected_C5_norm_gev_inverse':strength,
        'fitted_Weinberg_component_norm_gev_inverse':strength*template_norm,
        'residual_absolute_norm_gev_inverse':float(np.linalg.norm(error)),
        'relative_Weinberg_purity_residual':residual,
        'pure_Weinberg_at_tolerance_1e-8':bool(residual <= 1e-8),
        'C5_least_squares_projection_gev_inverse':_complex(c5),
        'C5_neutrino_neutral_component_gev_inverse':_complex(c5_component),
        'C5_component_vs_LS_relative_to_larger':float(np.linalg.norm(c5_component-c5)/max(
            strength,float(np.linalg.norm(c5_component)),1e-100)),
        'ward_SU2xU1':wards,
        'alternative_coordinate_hypotheses_DO_NOT_APPLY':trials,
        'largest_nonWeinberg_components':most,
        'interpretation':(
            'A large residual can indicate field-index conventions or an EFT1 tensor '
            'that is not gauge-invariant in the stated basis. Alternative hypotheses '
            'are diagnostics only. Do not drop non-Weinberg components silently.'),
    }
    if declared_c5 is not None:
        supplied = np.asarray(declared_c5,dtype=np.complex128)
        if supplied.shape != (3,3) or not np.isfinite(supplied).all():
            raise ValueError('Supplied C5_EFT1_ms is not a finite 3x3 matrix')
        ans['stream2_separately_declared_C5'] = {
            'matrix_gev_inverse':_complex(supplied),
            'relative_to_C_projector':float(np.linalg.norm(supplied-c5)/max(
                float(np.linalg.norm(supplied)),strength,1e-100)),
            'relative_to_neutral_component':float(np.linalg.norm(supplied-c5_component)/max(
                float(np.linalg.norm(supplied)),float(np.linalg.norm(c5_component)),1e-100))}
    return ans


def diagnose_pair(wilson_manifest:Path, *, output:Path, model:str) -> dict:
    """Inspect adapted genuine A endpoint without changing a single coefficient."""
    from Numerical.matching.ScalarMatching import extract_lepton_sectors,master_weinberg_template
    from Numerical.matching.mass_basis.ScalarMassBasis import n_real, normalize_model
    from Numerical.Pipeline import _load_pair,W_FORMAT

    model = normalize_model(model)
    w,wa,_,_ = _load_pair(Path(wilson_manifest),W_FORMAT)
    if normalize_model(w.get('model','')) != model:
        raise ValueError('Mismatch between diagnostic model and A source model')
    hh,_ = extract_lepton_sectors(wa['C_psi2phi2_ms'],
        np.asarray(w['lepton_indices'],dtype=int),
        np.asarray(w['higgs_source_indices'],dtype=int),
        np.asarray(w['heavy_source_indices'],dtype=int),
        number_of_real_scalars=n_real(model)+4)
    result = diagnose_llhh(hh, master_weinberg_template(),
                           declared_c5=wa.get('C5_EFT1_ms'))
    # Source-available order-zero MF comparison: this is NOT a new LLSS log
    # and is not a substitute for the full one-loop beta history.
    mf_full = wa.get('C_psi2phi2_tree_mf')
    if mf_full is None:
        result['source_MF_orderzero_witness'] = {
            'availability':'not_in_Stream2_endpoint',
            'interpretation':'Cannot localise when Weinberg purity was lost from MS data alone'}
    else:
        mf_hh, _ = extract_lepton_sectors(mf_full,
            np.asarray(w['lepton_indices'],dtype=int),
            np.asarray(w['higgs_source_indices'],dtype=int),
            np.asarray(w['heavy_source_indices'],dtype=int),
            number_of_real_scalars=n_real(model)+4)
        mf = diagnose_llhh(mf_hh, master_weinberg_template())
        mf_norm = mf['source_LLHH_norm_gev_inverse']
        result['source_MF_orderzero_witness'] = {
            'availability':'C_psi2phi2_tree_mf',
            'source_LLHH_norm_gev_inverse':mf_norm,
            'zero_source_no_relative_purity_information':mf_norm<1e-100,
            'relative_Weinberg_purity_residual':mf['relative_Weinberg_purity_residual'] if mf_norm>=1e-100 else None,
            'ward_SU2xU1':mf['ward_SU2xU1'] if mf_norm>=1e-100 else None,
            'interpretation':'Order-zero boundary witness only; cannot certify the one-loop ADM'}
    wards = result['ward_SU2xU1']
    maximum_ward = max(x['relative_to_LLHH'] for x in wards.values())
    best = result['alternative_coordinate_hypotheses_DO_NOT_APPLY'][0]
    mf = result['source_MF_orderzero_witness']
    if result['relative_Weinberg_purity_residual'] < 1e-8 and maximum_ward<1e-8:
        hint = 'pure_Weinberg_in_declared_basis'
    elif best['relative_residual']<1e-7 and best['hypothesis_only']!='declared_C_Weinberg_template':
        hint = 'possible_component_frame_discrepancy_verify_actual_source_map'
    elif maximum_ward>1e-7:
        hint = 'source_LLHH_breaks_gauge_Ward_in_declared_basis_or_basis_map_wrong'
    else:
        hint = 'invariant_but_not_projected_check_operator_conventions'
    result['diagnostic_summary'] = {
        'weinberg_purity_relative':result['relative_Weinberg_purity_residual'],
        'SU2_T1_relative':wards['SU2_T1']['relative_to_LLHH'],
        'SU2_T2_relative':wards['SU2_T2']['relative_to_LLHH'],
        'SU2_T3_relative':wards['SU2_T3']['relative_to_LLHH'],
        'U1_Y_relative':wards['U1_Y']['relative_to_LLHH'],
        'max_gauge_ward_relative':maximum_ward,
        'best_diagnostic_template':best['hypothesis_only'],
        'best_diagnostic_template_residual':best['relative_residual'],
        'source_MF_witness_status':mf['availability'],
        'source_MF_relative_residual':mf.get('relative_Weinberg_purity_residual'),
        'first_investigation_hint_NOT_A_REPAIR':hint}
    result.update(model=model, source_manifest=str(wilson_manifest),
                  source_C5_status='evolved_EFT1_at_MS_not_recomputed',
                  scalar_threshold_matching_performed=False)
    path=Path(output)
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return result

# Source-charge diagnostic and origin tracing
# Trace actual Stream-2 LLHH Ward failure to charge sectors / saved endpoints.
# 
# Diagnostic only: neither Wilson sources nor SMEFT matching are modified.
# Reference scalar convention: H=(h_R + i*h_I)/sqrt(2), interleaved.
# The real-to-(H,H*) transform is unitary, so squared Frobenius norms
# partition exactly into HH, HHbar + HbarH, and HbarHbar sectors.

ORIGIN_FORMAT = 't3-rough-llhh-ward-origin-v5'


def complex_higgs_coordinate_map() -> np.ndarray:
    """Real Higgs phi_A = M[A,k] (H1,H2,H1*,H2*)[k]."""
    r = np.zeros((4, 4), complex)
    for j in range(2):
        r[2*j,j] = r[2*j,j+2] = 1 / np.sqrt(2)
        r[2*j+1,j] = -1j / np.sqrt(2)
        r[2*j+1,j+2] = 1j / np.sqrt(2)
    return r


def real_to_complex_llhh(a: np.ndarray) -> np.ndarray:
    """Convert BOTH real Higgs legs, not just their numerical names."""
    a = np.asarray(a, complex)
    if a.shape != (3,3,2,2,4,4) or not np.isfinite(a).all():
        raise ValueError('Expected finite LLHH [3,3,2,2,4,4]')
    M=complex_higgs_coordinate_map()
    if not np.allclose(M.conj().T @ M, np.eye(4), atol=1e-14):
        raise RuntimeError('Real/complex Higgs map is not unitary')
    return np.einsum('pqijAB,Ak,Bl->pqijkl',a,M,M,optimize=True)


def complex_to_real_llhh(a: np.ndarray) -> np.ndarray:
    """Inverse complex component conversion; tests can verify roundtrip."""
    a=np.asarray(a,complex)
    if a.shape!=(3,3,2,2,4,4):
        raise ValueError('Expected [3,3,2,2,4,4] holomorphic-coordinate LLHH')
    M=complex_higgs_coordinate_map()
    return np.einsum('pqijkl,Ak,Bl->pqijAB',a,M.conj(),M.conj(),optimize=True)


def _weak_ward_hh(hh: np.ndarray) -> dict[str,float]:
    # Same SU(2) convention as existing wilson.basis.spin_generators(2).
    gens={
        'T1':np.array([[0,.5],[.5,0]],complex),
        'T2':np.array([[0,-.5j],[.5j,0]],complex),
        'T3':np.diag([.5,-.5]).astype(complex),
    }
    n=max(float(np.linalg.norm(hh)),1e-100)
    result={}
    for name,g in gens.items():
        v=(np.einsum('ki,pqkjab->pqijab',g,hh,optimize=True)
           +np.einsum('kj,pqikab->pqijab',g,hh,optimize=True)
           +np.einsum('ca,pqijcb->pqijab',g,hh,optimize=True)
           +np.einsum('cb,pqijac->pqijab',g,hh,optimize=True))
        result[name]=float(np.linalg.norm(v)/n)
    return result


def source_charge_analysis(a: np.ndarray) -> dict[str,Any]:
    """Unitary decomposition and independent SU(2)/U(1) identities.

    Only the HH sector carries the Weinberg operator for two ordinary
    hypercharge -1/2 lepton doublets.  U(1) total charges of HH, H H*,
    H*H* are respectively 0, -1, -2.  These are tensor conventions, not
    new finite matching terms and not a projection applied to the source.
    """
    a=np.asarray(a,complex)
    z=real_to_complex_llhh(a)
    norm=float(np.linalg.norm(z))
    h=z[..., :2,:2]
    hb=z[..., :2,2:]
    bh=z[..., 2:,:2]
    bb=z[..., 2:,2:]
    h_norm=float(np.linalg.norm(h))
    hb_norm=float(np.sqrt(np.linalg.norm(hb)**2 + np.linalg.norm(bh)**2))
    bb_norm=float(np.linalg.norm(bb))
    reconstructed=float(np.sqrt(h_norm**2+hb_norm**2+bb_norm**2))
    if abs(reconstructed-norm)>1e-10*max(norm,1e-100):
        raise RuntimeError('Higgs charge sector norms do not reconstruct original LLHH')
    Tz=real_to_complex_llhh(np.einsum('pq,ijAB->pqijAB',np.eye(3),master_weinberg_template()))
    t=Tz[0,0,...,:2,:2]
    c5=np.einsum('pqijab,ijab->pq',h,t.conj(),optimize=True)/np.vdot(t,t)
    c5=(c5+c5.T)/2
    mismatch=float(np.linalg.norm(h-np.einsum('pq,ijab->pqijab',c5,t,optimize=True)))
    u1=_ward(a,_weyl_doublet_generators()['U1_Y'],
             _real_higgs_generator(.5*np.eye(2)))
    actual_u1=float(np.linalg.norm(u1)/max(norm,1e-100))
    expected_u1=float(np.sqrt(hb_norm**2+4*bb_norm**2)/max(norm,1e-100))
    if abs(actual_u1-expected_u1)>1e-9*max(1.,actual_u1,expected_u1):
        raise RuntimeError(f'Hypercharge sector decomposition inconsistent with direct Ward ({actual_u1}, {expected_u1})')
    # Since real/complex rotation is unitary, source and transformed norms agree.
    if abs(norm-np.linalg.norm(a))>1e-9*max(norm,1e-100):
        raise RuntimeError('Wrong real-to-complex tensor normalization')
    if norm<1e-100:
        disposition='zero_LLHH_no_relative_source_information'
    elif hb_norm/norm>1e-8 or bb_norm/norm>1e-8:
        disposition='wrong_hypercharge_sector_in_LLHH'
    elif mismatch/max(h_norm,1e-100)>1e-8:
        disposition='correct_HH_hypercharge_but_broken_SU2_tensor'
    else:
        disposition='consistent_with_unique_Weinberg_singlet'
    return {
        'status':disposition,
        'full_real_LLHH_norm_gev_inverse':norm,
        'full_complex_LLHH_norm_gev_inverse':norm,
        'charge_sector_norms_gev_inverse':{'HH':h_norm,'H_Hbar_plus_Hbar_H':hb_norm,'Hbar_Hbar':bb_norm},
        'charge_sector_fractions':{'HH':h_norm/max(norm,1e-100),
                                   'H_Hbar_plus_Hbar_H':hb_norm/max(norm,1e-100),
                                   'Hbar_Hbar':bb_norm/max(norm,1e-100)},
        'independently_reconstructed_U1_Ward_relative':expected_u1,
        'direct_U1_Ward_relative':actual_u1,
        'allowed_HH_SU2_Ward_relative':_weak_ward_hh(h),
        'allowed_HH_singlet_residual_relative':mismatch/max(h_norm,1e-100),
        'projected_C5_from_allowed_HH':{'real':c5.real.tolist(),'imag':c5.imag.tolist()},
        'NO_auto_repair':True,
    }


def _get_llhh(c:np.ndarray, meta:dict, model:str)->np.ndarray:
    h,_=extract_lepton_sectors(c,np.asarray(meta['lepton_indices'],int),
         np.asarray(meta['higgs_source_indices'],int),
         np.asarray(meta['heavy_source_indices'],int),
         number_of_real_scalars=4+n_real(model))
    return h


def audit_pair(manifest:Path, *, model:str) -> dict:
    """Audit a C-owned adapted Stream-2 endpoint with checksum validation.

    No guessed MF boundary: order-zero MF is examined only if actually saved.
    If only an order-zero boundary is present it cannot certify the actual
    one-loop F-threshold or pinpoint which RGE term caused MS contamination.
    """
    manifest=Path(manifest)
    name=normalize_model(model)
    meta,arrays,meta_sha,npz_sha=_load_pair(manifest,W_FORMAT)
    if normalize_model(meta.get('model',''))!=name:
        raise ValueError('Source model mismatch')
    w=_get_llhh(arrays['C_psi2phi2_ms'],meta,name)
    evolved=source_charge_analysis(w)
    purity=diagnose_llhh(w,master_weinberg_template())
    boundary=arrays.get('C_psi2phi2_tree_mf')
    if boundary is None:
        mf={'availability':'missing'}
        inferred='missing_MF_witness_cannot_localise'
    else:
        x=_get_llhh(boundary,meta,name)
        mf={'availability':'C_psi2phi2_tree_mf',**source_charge_analysis(x)}
        if mf['full_real_LLHH_norm_gev_inverse']<1e-100:
            inferred='tree_MF_LLHH_zero;_MS_source_requires_beta_or_hard_boundary_audit'
        elif mf['status']=='consistent_with_unique_Weinberg_singlet':
            inferred='tree_MF_LLHH_singlet;_MS_source_noninvariance_arose_after_saved_tree_endpoint'
        else:
            inferred='tree_MF_LLHH_already_noninvariant;_check_boundary_embedding_or_map'
    if evolved['status']=='consistent_with_unique_Weinberg_singlet':
        inferred='MS_LLHH_singlet;_no_source_Ward_blocker'
    return {'format':ORIGIN_FORMAT,'model':name,
            'status':'SourceWardOriginDiagnosticOnly',
            'source_manifest':str(manifest),
            'source_sha256':{'manifest':meta_sha,'npz':npz_sha},
            'source_scalar_basis_id':meta.get('scalar_basis_id'),
            'source_lepton_indices':meta.get('lepton_indices'),
            'source_higgs_indices':meta.get('higgs_source_indices'),
            'synthetic_fixture':bool(meta.get('synthetic_fixture')),
            'available_NPZ_keys':sorted(arrays),
            'MS_full_evolved_LLHH':evolved,
            'MS_Weinberg_purity_relative':purity['relative_Weinberg_purity_residual'],
            'MF_orderzero_LLHH':mf,
            'origin_interpretation_NOT_proof':inferred,
            'does_not_alter_existing_C_preflight':True,
            'no_scalar_matching_or_SMEFT_running_performed':True,
            'omitted_independent_matching_terms_not_inferred':True}


# First-cause full-state Ward gate, distinct from the LLHH projection.
GATE_FORMAT='t3-rough-stream3-first-cause-ward-gate-v6'
GAUGES=('SU2','U1','SU3')
GATE_TOLERANCE=1e-8


def file_sha(path:Path)->str:
    return sha256(Path(path).read_bytes()).hexdigest()


def _nonzero_norm(a):
    return float(np.linalg.norm(np.asarray(a)))


def ward_numerator(tensor:np.ndarray, tf:np.ndarray | None,
                   ts:np.ndarray)->np.ndarray:
    """Covariant variation of Y_ija, C_ijab, or lambda_abcd.

    Source convention: all tensor indices co-transform with the same signed
    Hermitian generators used by Wilson ADM. Do not conjugate C or Y here.
    """
    x=np.asarray(tensor)
    s=np.asarray(ts)
    if x.ndim==3:
        if tf is None or x.shape[:2]!=(len(tf),len(tf)) or x.shape[2]!=len(s):
            raise ValueError('Yukawa axes must be [nW,nW,nReal]')
        return (np.einsum('ki,kja->ija',tf,x,optimize=True)
                +np.einsum('kj,ika->ija',tf,x,optimize=True)
                +np.einsum('ca,ijc->ija',s,x,optimize=True))
    if x.ndim==4 and tf is not None:
        if x.shape[:2]!=(len(tf),len(tf)) or x.shape[2:]!=(len(s),len(s)):
            raise ValueError('Wilson axes must be [nW,nW,nReal,nReal]')
        return (np.einsum('ki,kjab->ijab',tf,x,optimize=True)
                +np.einsum('kj,ikab->ijab',tf,x,optimize=True)
                +np.einsum('ca,ijcb->ijab',s,x,optimize=True)
                +np.einsum('cb,ijac->ijab',s,x,optimize=True))
    if x.ndim==4 and tf is None:
        if x.shape!=(len(s),)*4:raise ValueError('Quartic axes must be [nReal]^4')
        return (np.einsum('ka,kbcd->abcd',s,x,optimize=True)
                +np.einsum('kb,akcd->abcd',s,x,optimize=True)
                +np.einsum('kc,abkd->abcd',s,x,optimize=True)
                +np.einsum('kd,abck->abcd',s,x,optimize=True))
    raise ValueError('Supported tensors: 3-index Y, 4-index Wilson, 4-index quartic')


def gauge_ward_report(x:np.ndarray, basis, *, sector:str)->dict:
    """Full tensor Frobenius Ward residuals; zero tensors remain uninformative."""
    norm=_nonzero_norm(x)
    out={'tensor_norm':norm,'status':'zero_tensor' if norm<1e-100 else 'checked',
         'ward_relative':{}, 'ward_absolute':{}}
    if sector not in ('wilson','yukawa','quartic'):raise ValueError('Unknown sector')
    for name in GAUGES:
        measurements=[]
        for tf,ts in basis.generators()[name]:
            value=ward_numerator(x,tf if sector!='quartic' else None,ts)
            measurements.append(_nonzero_norm(value))
        # Report max generator (not RMS), consistent with prior Ward table.
        absolute=max(measurements,default=0.)
        out['ward_relative'][name]=None if norm<1e-100 else absolute/norm
        out['ward_absolute'][name]=absolute
    out['max_relative']=None if norm<1e-100 else max(out['ward_relative'].values())
    out['passed']=None if norm<1e-100 else out['max_relative']<GATE_TOLERANCE
    return out


def read_background(npz:Path, meta:Path, basis, *, source_sha:str | None=None)->dict:
    npz,meta=Path(npz),Path(meta)
    document=json.loads(meta.read_text(encoding='utf-8-sig'))
    digest=file_sha(npz)
    if document.get('model')!=basis.model:
        raise ValueError('Stream1 canonical background model mismatch')
    if document.get('npz_sha256')!=digest and document.get('tensor_npz_sha256')!=digest:
        raise ValueError('Stream1 canonical background NPZ checksum differs from manifest')
    if source_sha is not None and digest!=source_sha:
        raise ValueError('Stream1 background no longer matches the background used by Stream2')
    if tuple(document.get('fermion_labels',())) != basis.fermion_labels or \
       tuple(document.get('scalar_labels',())) != basis.scalar_labels:
        raise ValueError('Stream1 background basis labels differ from current Wilson basis')
    with np.load(npz,allow_pickle=False) as d:
        arrays={key:np.asarray(d[key]).copy() for key in d.files}
    mu=np.asarray(arrays['mu_gev'],float)
    n=len(mu)
    expected=(n,basis.nf,basis.nf,basis.ns)
    if n<2 or arrays['Y'].shape!=expected or arrays['lambda4'].shape!=(n,)+(basis.ns,)*4:
        raise ValueError('Canonical Stream1 background shape mismatch')
    if not np.isfinite(mu).all() or len(np.unique(mu))!=n or np.any(mu<=0):
        raise ValueError('Stream1 background scales are invalid')
    for name in ('Y','lambda4','g2','gY','g3'):
        if not np.isfinite(arrays[name]).all():raise ValueError('Nonfinite '+name)
    iMF=int(np.argmax(mu));iMS=int(np.argmin(mu))
    if not np.isclose(mu[iMF],1e5,rtol=1e-9) or not np.isclose(mu[iMS],1e3,rtol=1e-9):
        raise ValueError('This rough benchmark expects canonical endpoints MF=1e5,MS=1e3 GeV')
    return {'meta':document,'sha256':digest,'arrays':arrays,'iMF':iMF,'iMS':iMS}


def _llhh(c,model:str,basis):
    indices=np.asarray([list(pair) for pair in basis.leptons],int)
    h,s=extract_lepton_sectors(c,indices,np.arange(4,dtype=int),
        np.arange(4,basis.ns,dtype=int),number_of_real_scalars=basis.ns)
    return source_charge_analysis(h)


def _origin_flags(c0,y0,q0,b0, *, tol=GATE_TOLERANCE)->list[str]:
    bad=[]
    for label,item in (('MF_wilson_boundary',c0),('MF_SM_Yukawa',y0),('MF_full_quartic',q0),
                       ('MF_full_beta',b0)):
        if item is None:continue
        ward=item['ward_relative']
        for group in GAUGES:
            residual=ward[group]
            if residual is not None and residual>tol:
                bad.append(f'{label}_{group}_WardViolation')
    return bad


def check_portal_units(model:str,basis=None)->dict:
    """Independently check source-coded, conditional Stream1 quartic units.

    No attempt to replace their Clebsch tensors or fix the native dictionary.
    For a complex portal test two real combinations (phase=1 and i).
    """
    from validation.matching.scalar.benchmark_inputs import quartic_unit_tensors
    basis=basis or build_basis(model)
    source=quartic_unit_tensors(model)
    results={}
    for name,val in source.items():
        v=np.asarray(val)
        phases=(('real',1.),('imaginary',1j)) if np.max(abs(v.imag))>1e-14 else (('real',1.),)
        part={}
        for phase_label,phase in phases:
            realtensor=np.asarray(np.real(phase*v),float)
            if _nonzero_norm(realtensor)<1e-100: continue
            part[phase_label]=gauge_ward_report(realtensor,basis,sector='quartic')
        results[name]=part
    bad=[name for name,parts in results.items() if any(
        part['passed'] is False for part in parts.values())]
    return {'status':'SourceNativeCGWardTestNotNormalizationCertification',
            'quartic_component_units':results,'noninvariant_unit_names':bad,
            'lambdaT3_present':'lambdaT3' in results}


def audit_model(root:Path,model:str,*,with_beta:bool=False,with_units:bool=True,
                input_run_id:str='rough_fermion_first_v1')->dict:
    root=Path(root)
    model=normalize_model(model)
    slug=model.replace('_-','_m').replace('_+','_p')
    basis=build_basis(model)
    wpath=root/'output/parallel_t3/rough_wilson'/input_run_id/slug/'wilson.json'
    bpath=root/'output/parallel_t3/rough_inputs'/input_run_id/'a'/slug/'background.json'
    w,wa,wjsonsha,wnpzsha=_load_pair(wpath,W_FORMAT)
    if w.get('model')!=model:raise ValueError('Wilson manifest model mismatch')
    c0=np.asarray(wa['C_psi2phi2_tree_mf'],complex)
    cMS=np.asarray(wa['C_psi2phi2_ms'],complex)
    expected=(basis.nf,basis.nf,basis.ns,basis.ns)
    if c0.shape!=expected or cMS.shape!=expected:
        raise ValueError('Stream2 full Wilson shape/basis mismatch')
    src_ref=(w.get('input',{}).get('file_sha256',{}).get('background_npz',{})
             .get('sha256'))
    bg=read_background(bpath.with_suffix('.npz'),bpath,basis,source_sha=src_ref)
    arr=bg['arrays']
    a=arr['Y'];lam=arr['lambda4']
    i0,i1=bg['iMF'],bg['iMS']
    if with_units:
        # Unit inventory exposes source-code CG failure independently of
        # the values/zeros used in the saved benchmark.
        units=check_portal_units(model,basis)
    else:units={'status':'not_requested'}
    mf={'Wilson':gauge_ward_report(c0,basis,sector='wilson'),
        'Yukawa':gauge_ward_report(a[i0],basis,sector='yukawa'),
        'quartic':gauge_ward_report(lam[i0],basis,sector='quartic')}
    ms={'Wilson':gauge_ward_report(cMS,basis,sector='wilson'),
        'Yukawa':gauge_ward_report(a[i1],basis,sector='yukawa'),
        'quartic':gauge_ward_report(lam[i1],basis,sector='quartic')}
    beta_saved = (gauge_ward_report(np.asarray(wa['beta_C_at_MF_16pi2']),basis,
                                    sector='wilson') if 'beta_C_at_MF_16pi2' in wa else None)
    beta_saved_ms = (gauge_ward_report(np.asarray(wa['beta_C_at_MS_16pi2']),basis,
                                       sector='wilson') if 'beta_C_at_MS_16pi2' in wa else None)
    beta_info=None
    if with_beta:
        couplings=tuple((float(np.real(arr[name][i0])),basis.generators()[group])
                        for name,group in [('g2','SU2'),('gY','U1'),('g3','SU3')])
        channels,backend=beta(c0,a[i0],lam[i0],couplings,
            variant=w.get('adm_variant','fonseca_eq22_six_term'))
        summed=total_beta(channels)
        prior=np.asarray(wa['beta_C_at_MF_16pi2'])
        mismatch=float(np.linalg.norm(summed-prior)/max(np.linalg.norm(prior),
                    np.linalg.norm(summed),1e-100))
        beta_info={'backend':backend,'variant':w.get('adm_variant'),
                   'stored_beta_relative_disagreement':mismatch,
                   'total':gauge_ward_report(summed,basis,sector='wilson'),
                   'total_LLHH':_llhh(summed,model,basis),
                   'by_channel':{key:{'full_Ward':gauge_ward_report(value,basis,sector='wilson'),
                          'LLHH':_llhh(value,model,basis)} for key,value in channels.items()}}
    flags=_origin_flags(mf['Wilson'],mf['Yukawa'],mf['quartic'],
                        beta_info['total'] if beta_info else beta_saved)
    # Note that even perfect MF Ward identities do not certify the native
    # Matchete <-> RGBeta dictionary. They only identify this failure stage.
    return {'format':GATE_FORMAT,'model':model,'status':'SourceWardFirstCauseDiagnosticOnly',
       'source_sha256':{'Stream2_manifest':wjsonsha,'Stream2_full_wilson':wnpzsha,
                        'Stream1_background':bg['sha256']},
       'Stream1_matching_provenance':{k:w.get(k) for k in
                       ('matching_context_id','matched_seed_id','lagrangian_source_id','scalar_basis_id')},
       'MF':mf,'MS':ms,'MF_LLHH':_llhh(c0,model,basis),
       'MS_LLHH':_llhh(cMS,model,basis),
       'saved_candidate_beta_MF':beta_saved,'saved_candidate_beta_MS':beta_saved_ms,
       'candidate_beta_MF':beta_info,'source_quartic_units':units,
       'first_cause_candidates':flags,
       'not_a_proof_of_native_source_normalization':True,
       'no_source_arrays_or_code_modified':True,
       'all_fermions_out_before_both_scalars':True}
