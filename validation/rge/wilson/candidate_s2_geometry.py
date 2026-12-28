"""Independent validation calculations: candidate s2 geometry.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from hashlib import sha256
import json
from pathlib import Path
from typing import Any
import numpy as np

# s2_intertwiner_v7 reference
s2_intertwiner_v7_FORMAT = 't3-parallel-a-native-s2-frame-intertwiner-audit-v7'
STATUS = 'CanonicalS2RepresentationAndMatcheteComparisonVerified_NativeRGBetaS2FrameUnspecifiedConditional'
TOL = 2.0e-10
EXPECTED_TRIPLETS = 14


class s2_intertwiner_v7_S2EvidenceError(ValueError):
    pass


def s2_intertwiner_v7_require(ok: bool, message: str) -> None:
    if not ok:
        raise s2_intertwiner_v7_S2EvidenceError('Workstream A v7: ' + message)


def s2_intertwiner_v7_read_json(path: Path) -> dict:
    try:
        data = json.loads(path.read_text(encoding='utf-8-sig'))
    except (OSError, ValueError) as exc:
        raise s2_intertwiner_v7_S2EvidenceError(f'Cannot read {path}: {exc}') from exc
    s2_intertwiner_v7_require(isinstance(data, dict), f'{path}: object expected')
    return data


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def s2_intertwiner_v7_rel(a: Any, b: Any) -> float:
    a, b = np.asarray(a), np.asarray(b)
    return float(np.linalg.norm(a-b)/max(1.,np.linalg.norm(a),np.linalg.norm(b)))


def pauli_half() -> np.ndarray:
    return np.asarray(([[0., .5], [.5, 0.]],
                       [[0., -.5j], [.5j, 0.]],
                       [[.5, 0.], [0., -.5]]),dtype=np.complex128)


def symmetric_square_cg() -> np.ndarray:
    """A CHOSEN basis, not a measurement of RGBeta's delS2 coordinates."""
    c=np.zeros((3,2,2),dtype=np.complex128)
    c[0,0,0]=1.
    c[1,0,1]=c[1,1,0]=1/np.sqrt(2)
    c[2,1,1]=1.
    return c


def induced_s2_generators(c: np.ndarray) -> np.ndarray:
    s2_intertwiner_v7_require(c.shape==(3,2,2), 'S2 CG shape must be (3,2,2)')
    return np.asarray([
        np.einsum('uij,ik,vkj->uv',c.conj(),t,c) +
        np.einsum('uij,jk,vik->uv',c.conj(),t,c)
        for t in pauli_half()], dtype=np.complex128)


def generator_checks(g: np.ndarray) -> dict[str,float]:
    s2_intertwiner_v7_require(g.shape==(3,3,3), 'triplet generator shape must be (3,3,3)')
    gram=np.asarray([[np.trace(a@b) for b in g] for a in g])
    bracket=max(s2_intertwiner_v7_rel(g[a]@g[b]-g[b]@g[a],1j*g[c])
                for a,b,c in ((0,1,2),(1,2,0),(2,0,1)))
    out={
        'hermiticity':max(s2_intertwiner_v7_rel(a,a.conj().T) for a in g),
        'tracelessness':max(float(abs(np.trace(a))) for a in g),
        'trace_normalization':s2_intertwiner_v7_rel(gram,2*np.eye(3)),
        'casimir':s2_intertwiner_v7_rel(sum(a@a for a in g),2*np.eye(3)),
        'lie_bracket':bracket,
    }
    out['maximum']=max(out.values())
    return out


def canonical_checks() -> tuple[np.ndarray,np.ndarray,dict]:
    c=symmetric_square_cg()
    g=induced_s2_generators(c)
    sym=np.zeros((2,2,2,2),dtype=float)
    for i in range(2):
        for j in range(2):
            for k in range(2):
                for l in range(2):
                    sym[i,j,k,l]=(int(i==k and j==l)+int(i==l and j==k))/2
    gram=s2_intertwiner_v7_rel(np.einsum('aij,bij->ab',c.conj(),c),np.eye(3))
    projector=s2_intertwiner_v7_rel(np.einsum('aij,akl->ijkl',c.conj(),c),sym)
    symmetry=s2_intertwiner_v7_rel(c,c.transpose(0,2,1))
    equiv=max(s2_intertwiner_v7_rel(np.einsum('vu,vij->uij',g[a],c),
                  np.einsum('ik,ukj->uij',pauli_half()[a],c)+
                  np.einsum('jk,uik->uij',pauli_half()[a],c))
              for a in range(3))
    # The equality uses the transpose on the triplet CG row index.  This is
    # not a claim that RGBeta uses this particular numerical CG frame.
    info={'S2_isometry':gram,'symmetric_projector':projector,
          'CG_exchange_symmetry':symmetry,'fundamental_induced_action':equiv,
          'generators':generator_checks(g)}
    info['maximum']=max(gram,projector,symmetry,equiv,info['generators']['maximum'])
    s2_intertwiner_v7_require(info['maximum']<TOL,'Declared S2 frame fails its exact identities')
    return c,g,info


def adjoint_tensor(g: np.ndarray) -> np.ndarray:
    return np.einsum('aij,auv->ijuv',pauli_half(),g)


def intertwiner_from_generators(g_target:np.ndarray,g_source:np.ndarray)->tuple[np.ndarray,dict]:
    """Solve G_target^a U = U G_source^a, without using portal coefficients.

    Important: if g_target itself was derived from a Matchete portal CG,
    the result is a Matchete comparison, not an independent RGBeta witness.
    """
    s2_intertwiner_v7_require(g_target.shape==(3,3,3) and g_source.shape==(3,3,3),
            'Generator dimensions incorrect')
    system=np.concatenate([
        np.kron(np.eye(3),g_target[a])-
        np.kron(g_source[a].T,np.eye(3)) for a in range(3)],axis=0)
    _,s,vh=np.linalg.svd(system,full_matrices=False)
    s2_intertwiner_v7_require(s[-1]<TOL and s[-2]>1.e-5,
            'SU(2) intertwiner nullspace is not one dimensional')
    u=vh[-1].conj().reshape(3,3,order='F')
    u*=np.sqrt(3.)/np.linalg.norm(u)
    # Global phase is arbitrary; select a deterministic *reporting* convention.
    pivot=np.unravel_index(np.abs(u).argmax(),u.shape)
    u*=np.exp(-1j*np.angle(u[pivot]))
    checks={'intertwining':max(s2_intertwiner_v7_rel(g_target[a]@u,u@g_source[a]) for a in range(3)),
            'unitarity':s2_intertwiner_v7_rel(u.conj().T@u,np.eye(3)),
            'nullspace_gap':float(s[-2]),
            'smallest_singular_value':float(s[-1])}
    s2_intertwiner_v7_require(max(checks['intertwining'],checks['unitarity'])<TOL,
            'Computed comparison intertwiner not unitary/covariant')
    return u,checks


def frame_ambiguity(g_c:np.ndarray,c:np.ndarray,u:np.ndarray,g_m:np.ndarray)->dict:
    """Two distinguishable frames satisfy all native abstract S2 normalizations."""
    phases=np.exp(1j*np.asarray([0.37,-0.61,1.07]))
    w=np.diag(phases)
    g_rot=np.einsum('ux,axy,vy->auv',w,g_c,w.conj())
    c_rot=np.einsum('ux,xij->uij',w,c)
    u_rot=u@w.conj().T
    checks={
        'rotated_cg_isometry':s2_intertwiner_v7_rel(np.einsum('aij,bij->ab',c_rot.conj(),c_rot),np.eye(3)),
        'rotated_generator_algebra':generator_checks(g_rot)['maximum'],
        'rotated_intertwining':max(s2_intertwiner_v7_rel(g_m[a]@u_rot,u_rot@g_rot[a]) for a in range(3)),
        'distinct_generator_frame_distance':s2_intertwiner_v7_rel(g_c,g_rot),
        'transported_adjoint_tensor_invariance':s2_intertwiner_v7_rel(
            np.einsum('ux,ijxy,vy->ijuv',u_rot,adjoint_tensor(g_rot),u_rot.conj()),
            np.einsum('ux,ijxy,vy->ijuv',u,adjoint_tensor(g_c),u.conj()))}
    s2_intertwiner_v7_require(max(v for k,v in checks.items() if k!='distinct_generator_frame_distance')<TOL,
            'Unitary change of S2 frame did not preserve abstract identities')
    s2_intertwiner_v7_require(checks['distinct_generator_frame_distance']>0.01,
            'Nontrivial S2 alternative frame unexpectedly identical')
    return checks


def _complex_matrix(m:np.ndarray)->list[list[list[float]]]:
    return [[[float(v.real),float(v.imag)] for v in row] for row in m]


def conditional_sector(c:np.ndarray,g_c:np.ndarray,mat_portals:list[dict],
                       v6_sector:dict,which:int,model:str)->dict:
    """Compare with Matchete portal-derived generators; never call them RGBeta-native."""
    from validation.rge.wilson.portal_projector_geometry import _identity, _projected_portals, _extract_triplet_generators
    mat_portals=sorted((r for r in mat_portals if r.get('which')==which),
                       key=lambda r:r['invariant'])
    projected=_projected_portals(mat_portals,which,3)
    # v6 triplet sectors use this key. The similar '...native_matchete...'
    # name belongs to the v5 sector schema and must not be used here.
    s2_intertwiner_v7_require(v6_sector.get('sector')=='triplet',
            f'{model}/S{which}: expected a v6 triplet sector')
    s2_intertwiner_v7_require('candidate_rgbeta_from_matchete_real_matrix' in v6_sector,
            f'{model}/S{which}: v6 triplet coupling matrix missing')
    a=np.asarray(v6_sector['candidate_rgbeta_from_matchete_real_matrix'],float)
    s2_intertwiner_v7_require(len(projected)==2 and a.shape==(2,2),f'{model}/S{which}: triplet columns missing')
    ident=_identity(3)
    adj=[]
    for j in range(2):
        if abs(a[1,j])>1.e-8:
            adj.append((projected[j]-a[0,j]*ident)/a[1,j])
    s2_intertwiner_v7_require(len(adj)>0,f'{model}/S{which}: no adjoint direction')
    k=adj[0]
    span=max([s2_intertwiner_v7_rel(k,z) for z in adj]+[
        s2_intertwiner_v7_rel(projected[j],a[0,j]*ident+a[1,j]*k) for j in range(2)])
    s2_intertwiner_v7_require(span<TOL,f'{model}/S{which}: v6 Matchete portal reconstruction changed')
    g_m=_extract_triplet_generators(k)
    g_check=generator_checks(g_m)
    s2_intertwiner_v7_require(g_check['maximum']<TOL,f'{model}/S{which}: portal generators do not close SU2')
    s2_intertwiner_v7_require(s2_intertwiner_v7_rel(k,adjoint_tensor(g_m))<TOL,
            f'{model}/S{which}: generator reconstruction not inverse to K')
    u,uc=intertwiner_from_generators(g_m,g_c)
    transported=np.einsum('ux,ijxy,vy->ijuv',u,adjoint_tensor(g_c),u.conj())
    component=s2_intertwiner_v7_rel(k,transported)
    s2_intertwiner_v7_require(component<TOL,f'{model}/S{which}: SU2 transport fails')
    alternate=frame_ambiguity(g_c,c,u,g_m)
    return {'model':model,'which':which,
            'comparison_basis':'Matchete-native registered portal CG axes',
            'source_generator_origin':'RECONSTRUCTED_FROM_MATCHEte_PORTAL_CG_NOT_INDEPENDENT',
            'canonical_S2_basis_origin':'DECLARED_HIGHEST_WEIGHT_NOT_NATIVE_RGBeta',
            'intertwiner_can_to_matchete_real_imag':_complex_matrix(u),
            'intertwiner_checks':uc,
            'matchete_portal_generator_checks':g_check,
            'matchete_generator_from_portal_T3_real_imag':_complex_matrix(g_m[2]),
            'adjoint_tensor_transport_residual':component,
            'v6_component_span_residual':span,
            'alternative_frame_checks':alternate,
            'independent_native_RGBeta_to_Matchete_intertwiner_certified':False}


def s2_intertwiner_v7_audit(mat:dict,v6:dict, native_rgbeta:dict|None=None,
          generator_candidate:dict|None=None)->dict:
    from validation.rge.wilson.portal_projector_geometry import portal_orientation_v6_STATUS as V6_STATUS
    s2_intertwiner_v7_require(v6.get('status')==V6_STATUS and
            v6.get('triplet_sectors_Pauli_algebra_conditional')==14,
            'v6 all-16 conditional evidence missing')
    s2_intertwiner_v7_require(v6.get('scope',{}).get('native_RGBeta_triplet_intertwiner_certified') is False,
            'v6 native S2 claim contradicts original evidence')
    c,g,canonical=canonical_checks()
    if native_rgbeta is not None:
        s2_intertwiner_v7_require(native_rgbeta.get('status')==
                'NATIVE_SYMBOLIC_GENERATOR_RULES_CAPTURED_NUMERIC_AXES_PENDING',
                'Native RGBeta witness status changed: requires NEW verification')
        for k in ('RGBeta_numeric_eps_components_certified',
                  'RGBeta_numeric_delS2_components_certified',
                  'RGBeta_to_Matchete_basis_identified',
                  'physical_coupling_dictionary_certified'):
            s2_intertwiner_v7_require(native_rgbeta.get(k) is False,
                    f'Native RGBeta witness {k} unexpectedly changed')
    if generator_candidate is not None:
        s2_intertwiner_v7_require(generator_candidate.get('generator_basis_is_live_export') is False and
                generator_candidate.get('status')==
                'candidate_from_repository_test_fixtures_not_live_export',
                'Unknown generator candidate provenance: cannot use as native')
    models={};num=0;worst=0.
    for tag in sorted(v6['models']):
        s2_intertwiner_v7_require(tag in mat.get('models',{}),f'{tag}: missing native Matchete CG inventory')
        rows=[]
        for sector in v6['models'][tag]['sectors']:
            if sector['sector']!='triplet':continue
            which=sector['which']
            row=conditional_sector(c,g,mat['models'][tag]['portals'],sector,which,tag)
            rows.append(row);num+=1
            worst=max(worst,row['adjoint_tensor_transport_residual'],
                      row['v6_component_span_residual'],
                      row['matchete_portal_generator_checks']['maximum'],
                      row['intertwiner_checks']['intertwining'],
                      row['intertwiner_checks']['unitarity'])
        models[tag]=rows
    s2_intertwiner_v7_require(num==EXPECTED_TRIPLETS,'Triplet census is not 14')
    return {
        'format':s2_intertwiner_v7_FORMAT,'status':STATUS,
        'triplet_sectors_conditional_comparison_verified':num,
        'canonical_symmetric_square':canonical,
        'maximum_comparison_residual':worst,
        'native_RGBeta_current_S2_numeric_component_frame_exposed':False,
        'independent_native_RGBeta_S2_to_Matchete_intertwiner_certified':False,
        'matchete_generator_fixture_is_live_native':False,
        'native_witness_status':native_rgbeta.get('status') if native_rgbeta else 'not_provided',
        'native_witness_is_historical_diagnostic_only':native_rgbeta is not None,
        'matchete_candidate_status':generator_candidate.get('status') if generator_candidate else 'not_provided',
        'models':models,
        'limitations':{
            'comparison_intertwiner_used_Matchete_portal_CG':True,
            'comparison_does_not_measure_RGBeta_triplet_frame':True,
            'native_RGBeta_S2_frame_is_abstract':True,
            'unitary_S2_basis_ambiguity_demonstrated':True,
            'complete_scalar_potential_normalization_certified':False,
            'BCminus1_mixed_scalar_mass_diagonalization_certified':False,
            'signed_GammaCC_to_Weyl_certified':False,
            'physical_Wilson_evolution_authorized':False,
            'physical_EFT_order':'UV -> all fermions -> all scalars -> SMEFT',
        },
    }


def s2_intertwiner_v7_audit_from_paths(mat_path:Path,rgb_path:Path,v5_path:Path,fierz_path:Path,
                     v6_path:Path,root:Path,
                     native_rgbeta_path:Path|None=None,
                     generator_candidate_path:Path|None=None)->dict:
    from validation.rge.wilson.portal_projector_geometry import portal_orientation_v6_audit_from_paths as recheck_v6
    original=s2_intertwiner_v7_read_json(v6_path)
    fresh=recheck_v6(mat_path,rgb_path,v5_path,fierz_path,root)
    s2_intertwiner_v7_require(original.get('format')==fresh['format'] and
            original.get('status')==fresh['status'] and
            original.get('input_sha256')==fresh['input_sha256'],
            'Saved v6 does not match freshly revalidated v5/v6 source evidence')
    s2_intertwiner_v7_require(set(original.get('models',{}))==set(fresh['models']),
            'Saved v6 model inventory changed')
    for model in fresh['models']:
        saved_sectors=original['models'][model]['sectors']
        verified_sectors=fresh['models'][model]['sectors']
        s2_intertwiner_v7_require(len(saved_sectors)==len(verified_sectors),
                f'{model}: saved v6 sector count changed')
        for old, new in zip(saved_sectors,verified_sectors):
            s2_intertwiner_v7_require(old.get('sector')==new['sector'] and
                    old.get('which')==new['which'],
                    f'{model}: saved v6 sector identity changed')
            # The triplet matrix's canonical field name in the *v6* result
            # drops "native"; v5's similar name is NOT a v6 field.
            key=('candidate_rgbeta_from_matchete_real_matrix'
                 if new['sector']=='triplet' else
                 'rgbeta_from_matchete_real_matrix')
            s2_intertwiner_v7_require(key in old and key in new,
                    f'{model}: saved v6 coupling map field missing ({key})')
            s2_intertwiner_v7_require(s2_intertwiner_v7_rel(np.asarray(old[key]),np.asarray(new[key]))<TOL,
                    f'{model}: saved v6 coupling map differs from native recheck')
    other=s2_intertwiner_v7_read_json(native_rgbeta_path) if native_rgbeta_path else None
    candidate=s2_intertwiner_v7_read_json(generator_candidate_path) if generator_candidate_path else None
    report=s2_intertwiner_v7_audit(s2_intertwiner_v7_read_json(mat_path),fresh,other,candidate)
    report['input_sha256']={
        'matchete_v5':digest(mat_path),'rgbeta_v5':digest(rgb_path),
        'portal_dictionary_v5':digest(v5_path),
        'native_fierz_v6':digest(fierz_path),'portal_orientation_v6':digest(v6_path)}
    if native_rgbeta_path:report['input_sha256']['historical_native_symbolic_witness']=digest(native_rgbeta_path)
    if generator_candidate_path:report['input_sha256']['fixture_generator_candidate']=digest(generator_candidate_path)
    return report

# s2_spectral_v8 reference
s2_spectral_v8_S2EvidenceError = s2_intertwiner_v7_S2EvidenceError
s2_spectral_v8_read_json = s2_intertwiner_v7_read_json
s2_spectral_v8_rel = s2_intertwiner_v7_rel
v7_revalidate = s2_intertwiner_v7_audit_from_paths
V7_STATUS = STATUS

s2_spectral_v8_FORMAT = 't3-parallel-a-native-s2-reduction-and-basis-invariant-spectrum-v8'
STATUS_REDUCED = ('S2BasisInvariantSpectrum14of14_NativeRGBetaFormalReductionObserved_'
                  'NumericalS2FrameStillUnspecifiedConditional')
STATUS_UNEXPOSED = ('S2BasisInvariantSpectrum14of14_NativeRGBetaFormalReductionUnobserved_'
                    'NumericalS2FrameStillUnspecifiedConditional')
NATIVE_FORMAT = 't3-parallel-a-native-rgbeta-s2-reduction-probe-v8'
NATIVE_REDUCED = 'NativeRGBetaS2SymbolicReductionObserved_NumericalFrameUnspecified'
NATIVE_UNEXPOSED = 'NativeRGBetaS2SymbolicReductionNotExposed_NumericalFrameUnspecified'
SOURCE_FILES = ('RGE/running/rgbeta/T3RGBetaModel.wl',
                'validation/rge/native_reference/RunT3ParallelAProbeNativeS2ReductionV8.wl')
TRIPLET_COUNT = 14
EXPECTED_EIGENVALUES = np.array([-1.,-1.,.5,.5,.5,.5],dtype=float)


def _identity(d: int) -> np.ndarray:
    return np.einsum('ij,ab->ijab',np.eye(2),np.eye(d)).astype(complex)


def s2_spectral_v8_require(yes: bool, message: str) -> None:
    if not yes:
        raise s2_spectral_v8_S2EvidenceError('Workstream A v8: '+message)


_sha = digest


def _spectral(k: np.ndarray) -> dict:
    s2_spectral_v8_require(k.shape == (2,2,3,3), 'S2 portal tensor must be (2,2,3,3)')
    # (bar H_i, H_j, bar S_u, S_v) -> H_i S_u | H_j S_v
    km=k.transpose(0,2,1,3).reshape(6,6)
    herm=s2_spectral_v8_rel(km,km.conj().T)
    hermitian=(km+km.conj().T)/2
    eig=np.linalg.eigvalsh(hermitian)
    identity=np.eye(6,dtype=complex)
    poly=s2_spectral_v8_rel(km@km+.5*km-.5*identity,np.zeros((6,6)))
    out={
        'eigenvalues':eig.tolist(),
        'hermiticity_residual':herm,
        'spectrum_residual':s2_spectral_v8_rel(eig,EXPECTED_EIGENVALUES),
        'minimal_polynomial_residual':poly,
        'trace_residual':float(abs(np.trace(km))),
        'trace_square_residual':float(abs(np.trace(km@km)-3.)),
        'operator_norm':float(np.linalg.norm(km)),
    }
    out['max_residual']=max(out[x] for x in (
        'hermiticity_residual','spectrum_residual','minimal_polynomial_residual',
        'trace_residual','trace_square_residual'))
    return out


def select_spectral_sign(raw: list[np.ndarray]) -> tuple[np.ndarray, dict]:
    """Determine adjoint sign using only Matchete native CG and SU2 Casimirs.

    Crucially, v6's selected adjoint coefficient is NOT used to select sign.
    """
    s2_spectral_v8_require(len(raw)==2,'Triplet must have two independent Matchete portal CGs')
    ident=_identity(3)
    v=[]
    for t in raw:
        s2_spectral_v8_require(t.shape==(2,2,3,3),'Unexpected Matchete portal CG dimensions')
        coeff=np.vdot(ident,t)/np.vdot(ident,ident)
        s2_spectral_v8_require(abs(coeff.imag)<TOL,'Matchete singlet projection complex')
        v.append(t-coeff.real*ident)
    pivot=next((a for a in v if np.linalg.norm(a)>1.e-9),None)
    s2_spectral_v8_require(pivot is not None,'Missing Matchete triplet adjoint direction')
    # Frobenius norm: sum_a Tr[tH^a tH^a] Tr[tS2^a tS2^a] = 3.
    cand=pivot*np.sqrt(3.)/np.linalg.norm(pivot)
    plus=_spectral(cand)
    minus=_spectral(-cand)
    passing=[sign for sign,x in ((1,plus),(-1,minus)) if x['max_residual']<TOL]
    s2_spectral_v8_require(len(passing)==1,
            'No unique sign passes the independent S2 total-Casimir spectrum')
    selected=passing[0]
    checks=plus if selected==1 else minus
    rejected=minus if selected==1 else plus
    s2_spectral_v8_require(rejected['spectrum_residual']>.1 and
            rejected['minimal_polynomial_residual']>.1,
            'Opposite sign unexpectedly passes S2 spectral negative control')
    # Both CGs must live in the rank-two singlet/adjoint span.
    worst=0.
    for t in raw:
        a=np.vdot(ident,t)/np.vdot(ident,ident)
        b=np.vdot(selected*cand,t)/np.vdot(cand,cand)
        s2_spectral_v8_require(max(abs(a.imag),abs(b.imag))<TOL,
                'Complex coefficient in Hermitian portal span')
        worst=max(worst,s2_spectral_v8_rel(t,a.real*ident+b.real*selected*cand))
    s2_spectral_v8_require(worst<TOL,'Portal CGs fail independent spectral-singlet span')
    return selected*cand, {
        'sign_relative_to_first_native_traceless_CG':selected,
        'selected_spectral_checks':checks,
        'opposite_sign_spectrum_residual':rejected['spectrum_residual'],
        'opposite_sign_polynomial_residual':rejected['minimal_polynomial_residual'],
        'native_Matchete_portal_span_residual':worst,
    }


def _v6_adjoint(raw: list[np.ndarray], sector: dict) -> np.ndarray:
    """Read v6 after sign selected independently; use only for cross-check."""
    s2_spectral_v8_require(sector.get('sector')=='triplet', 'Expected v6 triplet sector')
    key='candidate_rgbeta_from_matchete_real_matrix'  # v6 (NOT v5 key)
    s2_spectral_v8_require(key in sector,'v6 triplet coupling map missing')
    coeff=np.asarray(sector[key],float)
    s2_spectral_v8_require(coeff.shape==(2,2),'v6 triplet coupling map wrong shape')
    ident=_identity(3)
    candidates=[]
    for j in range(2):
        if abs(coeff[1,j])>1.e-9:
            candidates.append((raw[j]-coeff[0,j]*ident)/coeff[1,j])
    s2_spectral_v8_require(candidates,'v6 triplet map has no adjoint coefficient')
    s2_spectral_v8_require(max(s2_spectral_v8_rel(x,candidates[0]) for x in candidates)<TOL,
            'v6 triplet map inconsistent across CGs')
    s2_spectral_v8_require(max(s2_spectral_v8_rel(raw[j],coeff[0,j]*ident+coeff[1,j]*candidates[0])
                for j in range(2))<TOL,
            'v6 triplet map does not reconstruct native CGs')
    return candidates[0]


def inspect_witness(witness:dict, root:Path|None=None)->dict:
    s2_spectral_v8_require(witness.get('format')==NATIVE_FORMAT,'Unrecognized native v8 format')
    status=witness.get('status')
    s2_spectral_v8_require(status in (NATIVE_REDUCED,NATIVE_UNEXPOSED),
            'Unknown native v8 reduction result')
    checks=['fundamental_dimension_and_trace_valid',
            'S2_dimension_trace_and_casimir_valid',
            'native_s2_generator_still_symbolic',
            'native_delS2_still_symbolic',
            'native_S2_symmetric_isometry_valid']
    s2_spectral_v8_require(all(witness.get(k) is True for k in checks),
            'Missing required native representation identity')
    reduction=(witness.get('native_s2_generator_reduction_observed') is True and
               witness.get('native_delS2_reduction_observed') is True)
    s2_spectral_v8_require((status==NATIVE_REDUCED)==reduction,
            'Native reduction status contradicts measured witness flags')
    forbidden=['native_s2_numeric_components_exposed',
               'native_s2_numeric_frame_certified',
               'native_s2_to_matchete_intertwiner_certified',
               'physical_coupling_dictionary_certified',
               'physical_wilson_evolution_authorized']
    s2_spectral_v8_require(all(witness.get(k) is False for k in forbidden),
            'Native v8 claims unsupported numeric/physical certification')
    s2_spectral_v8_require(isinstance(witness.get('native_s2_generator_refined_inputform'),str) and
            isinstance(witness.get('native_delS2_refined_inputform'),str),
            'Missing native symbolic refinement records')
    if root is not None:
        hashes=witness.get('source_sha256')
        s2_spectral_v8_require(isinstance(hashes,dict) and set(hashes)==set(SOURCE_FILES),
                'Native v8 source hash inventory missing')
        for src in SOURCE_FILES:
            fp=root/src
            s2_spectral_v8_require(fp.is_file() and hashes[src]==_sha(fp),
                    'Stale native v8 source: '+src)
    return {'status':status,'symbolic_reduction_observed':reduction,
            'numeric_s2_frame_exposed':False}


def s2_spectral_v8_audit(mat:dict, v6:dict, native:dict)->dict:
    from validation.rge.wilson.portal_projector_geometry import portal_orientation_v6_STATUS as V6_STATUS, _projected_portals
    s2_spectral_v8_require(v6.get('status')==V6_STATUS,'v6 status not verified')
    s2_spectral_v8_require(v6.get('triplet_sectors_Pauli_algebra_conditional')==TRIPLET_COUNT,
            'v6 triplet inventory incomplete')
    s2_spectral_v8_require(v6.get('scope',{}).get('native_RGBeta_triplet_intertwiner_certified') is False,
            'v6 claims native intertwiner')
    w=inspect_witness(native)
    models={};count=0;worst=0.
    for tag in sorted(v6.get('models',{})):
        s2_spectral_v8_require(tag in mat.get('models',{}),'Missing Matchete source model '+tag)
        sectors=[]
        for vs in v6['models'][tag]['sectors']:
            if vs.get('sector')!='triplet':continue
            which=vs.get('which')
            source=sorted((p for p in mat['models'][tag]['portals']
                           if p.get('which')==which),key=lambda p:p['invariant'])
            raw=_projected_portals(source,which,3)
            selected,checks=select_spectral_sign(raw)
            from_v6=_v6_adjoint(raw,vs)
            v6agreement=s2_spectral_v8_rel(selected,from_v6)
            s2_spectral_v8_require(v6agreement<TOL,
                    f'{tag}/S{which}: basis-independent spectrum contradicts v6')
            sector={
                'model':tag,'which':which,
                'test':'total_SU2_Casimir_spectrum_NO_Matchete_fitted_intertwiner',
                'source_CG_sign_selected_without_using_v6_map':True,
                'comparison_to_v6_selected_adjoint_residual':v6agreement,
                'basis_independent_eigenvalues_expected':EXPECTED_EIGENVALUES.tolist(),
                **checks,
                'RGBeta_numeric_triplet_frame_certified':False,
            }
            worst=max(worst,v6agreement,checks['selected_spectral_checks']['max_residual'],
                      checks['native_Matchete_portal_span_residual'])
            count+=1
            sectors.append(sector)
        models[tag]=sectors
    s2_spectral_v8_require(len(models)==16 and count==TRIPLET_COUNT,
            'Expected 16 models and 14 triplet sectors')
    s2_spectral_v8_require(worst<TOL,'Unacceptable basis-independent portal spectral residual')
    return {
        'format':s2_spectral_v8_FORMAT,
        'status':STATUS_REDUCED if w['symbolic_reduction_observed'] else STATUS_UNEXPOSED,
        'native_RGBeta_source_reduction':w,
        'triplet_sectors_basis_invariant_spectrum_verified':count,
        'maximum_spectral_and_v6_comparison_residual':worst,
        'model_sectors':models,
        'certification':{
            'S2_total_Casimir_eigenvalue_pattern_source_grounded':True,
            'native_RGBeta_symbolic_reduction_directly_measured':w['symbolic_reduction_observed'],
            'native_RGBeta_numerical_S2_frame_certified':False,
            'independent_native_RGBeta_to_Matchete_intertwiner_certified':False,
            'physical_complete_scalar_potential_normalization_certified':False,
            'BCminus1_mixed_scalar_mass_diagonalization_certified':False,
            'signed_GammaCC_to_Weyl_certified':False,
            'physical_Wilson_evolution_authorized':False,
            'EFT_order':'UV -> integrate out all fermions -> integrate out all scalars -> SMEFT'
        },
    }


def s2_spectral_v8_audit_from_paths(mat_path:Path,rgb_path:Path,v5_path:Path,
                     fierz_path:Path,v6_path:Path,v7_path:Path,
                     native_v8_path:Path,root:Path)->dict:
    """Revalidate live v5-v7 provenance; compare saved v7 before v8."""
    stored_v7=s2_spectral_v8_read_json(v7_path)
    s2_spectral_v8_require(stored_v7.get('status')==V7_STATUS and
            stored_v7.get('triplet_sectors_conditional_comparison_verified')==14,
            'Saved v7 is not the completed conditional 14-sector audit')
    s2_spectral_v8_require(stored_v7.get('independent_native_RGBeta_S2_to_Matchete_intertwiner_certified') is False,
            'Saved v7 promotes unproven native S2 frame')
    v7fresh=v7_revalidate(mat_path,rgb_path,v5_path,fierz_path,v6_path,root)
    s2_spectral_v8_require(v7fresh['status']==stored_v7['status'] and
            s2_spectral_v8_rel(v7fresh['maximum_comparison_residual'],stored_v7['maximum_comparison_residual'])<TOL and
            set(v7fresh['models'])==set(stored_v7['models']),
            'Saved v7 differs from live source recheck')
    for tag in v7fresh['models']:
        old=stored_v7['models'][tag];new=v7fresh['models'][tag]
        s2_spectral_v8_require(len(old)==len(new),'Saved v7 sectors changed '+tag)
        for a,b in zip(old,new):
            s2_spectral_v8_require(a.get('which')==b['which'] and
                    s2_spectral_v8_rel(a['adjoint_tensor_transport_residual'],b['adjoint_tensor_transport_residual'])<TOL,
                    'Saved v7 sector changed '+tag)
    native=s2_spectral_v8_read_json(native_v8_path)
    inspect_witness(native,root)
    # v7 revalidation does not output source Matchete itself: reread native data.
    result=s2_spectral_v8_audit(s2_spectral_v8_read_json(mat_path),s2_spectral_v8_read_json(v6_path),native)
    result['input_sha256']={name:_sha(path) for name,path in (
        ('matchete_native_v5',mat_path),('rgbeta_native_v5',rgb_path),
        ('portal_dictionary_v5',v5_path),('native_fierz_v6',fierz_path),
        ('portal_orientation_v6',v6_path),('s2_intertwiner_v7',v7_path),
        ('native_s2_reduction_v8',native_v8_path))}
    return result
