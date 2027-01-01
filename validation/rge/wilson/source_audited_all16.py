"""Source-audited conditional T3 tensor bridge, for the 16-model rough benchmark.

Only CG frame changes derived from the tracked Matchete native tensors are
applied to the *Wilson* boundary. Quartics are built in a canonical SU(2)
representation from the explicitly registered RGBeta invariant structures.
Their native coefficient normalisations remain CONDITIONAL, not certified.
No Ward-singlet projection is performed. No UV/SMEFT dynamics are redefined.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np

from validation.matching.scalar import benchmark_inputs as builder
from validation.rge.wilson.basis import ALL_MODELS, build_basis, spin_generators
from Numerical.matching.mass_basis.ScalarMassBasis import MIXED, SELF_S1, SELF_S2, _mixed_rotation
from validation.rge.wilson.basis import embed_formal_llss
from validation.rge.wilson.ward_and_synthetic import _gauge_norm
from validation.matching.scalar.WardDiagnostics import gauge_ward_report

# The native E-family CG was inspected at GitHub main 9e50ca77e64e9d5fb37079f325bc2b8cab5112e9.
# Source-basis indices are first/second lepton, S1, S2, respectively.
_E_INDICES = (
    (1,1,1,2),(1,1,2,1),(1,1,2,3),(1,1,3,2),
    (1,2,1,3),(1,2,3,1),(2,1,1,3),(2,1,3,1),
    (2,2,1,2),(2,2,2,1),(2,2,2,3),(2,2,3,2),
)
_E_VALUES = (1,-1,-1j,1j,-1j,1j,-1j,1j,1,-1,1j,-1j)
_E_SPARSE = (
    'SparseArray[Automatic,{2,2,3,3},0,{1,{{0,6,12},'
    '{{1,1,2},{1,2,1},{1,2,3},{1,3,2},{2,1,3},{2,3,1},'
    '{1,1,3},{1,3,1},{2,1,2},{2,2,1},{2,2,3},{2,3,2}}},'
    '{1/Sqrt[2],-(1/Sqrt[2]),(-I)/Sqrt[2],I/Sqrt[2],'
    '(-I)/Sqrt[2],I/Sqrt[2],(-I)/Sqrt[2],I/Sqrt[2],'
    '1/Sqrt[2],-(1/Sqrt[2]),I/Sqrt[2],(-I)/Sqrt[2]}}]'
)
_E_REPS = '{Bar[SU2L[fund]],Bar[SU2L[fund]],T3BSMd3,T3BSMd3}'
_BASE_QUARTIC_UNITS = builder.quartic_unit_tensors


def _compact(s: Any) -> str:
    return ''.join(str(s).split())


def hash_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def _cg_record(seed: dict, name: str) -> dict:
    records = [r for r in seed.get('CGRegistry', []) if r.get('Name') == name]
    if len(records) != 1:
        raise ValueError(f'Expected one Matchete {name} source CG; got {len(records)}')
    return records[0]


def _e_native_cg() -> np.ndarray:
    g = np.zeros((2, 2, 3, 3), complex)
    for ijab, value in zip(_E_INDICES, _E_VALUES):
        g[tuple(k-1 for k in ijab)] = value / np.sqrt(2)
    return g


def _su2_variation(t: np.ndarray, d1: int, d2: int,
                   *, first_conjugated: bool) -> float:
    """Complex-component SU2 Ward check on LL S1* S2 (or HH S1 S2*)."""
    scale = max(float(np.linalg.norm(t)), 1e-100)
    residual = 0.
    for th, t1, t2 in zip(spin_generators(2), spin_generators(d1), spin_generators(d2)):
        z = (np.einsum('ix,xjab->ijab', th, t)
             + np.einsum('jx,ixab->ijab', th, t))
        if first_conjugated:
            z -= np.einsum('xa,ijxb->ijab', t1, t)
            z += np.einsum('bx,ijax->ijab', t2, t)
        else:
            z += np.einsum('ax,ijxb->ijab', t1, t)
            z -= np.einsum('xb,ijax->ijab', t2, t)
        residual = max(residual, float(np.linalg.norm(z)) / scale)
    return residual


def _triplet_unitary(root: Path) -> tuple[np.ndarray, dict]:
    from validation.rge.wilson.source_audited_all16 import source_cg, derive_triplet_unitary
    anchor = Path(root) / SOURCE_REL
    g, evidence = source_cg(anchor)
    u, scale = derive_triplet_unitary(g)
    evidence['CG_normalisation_comparison_only'] = scale
    evidence['triplet_map_anchor'] = SOURCE_REL
    return u, evidence


def _self_named_from_interleaved(dim: int) -> np.ndarray:
    """GeneralT3OrderedTensor.scalar_basis packs Minus[all], Plus[all].

    The canonical code uses (Re1, Im1, Re2, Im2, ...). No projection.
    """
    P = np.zeros((2*dim, 2*dim))
    for k in range(dim):
        P[k,2*k] = 1.
        P[dim+k,2*k+1] = 1.
    return P


def _complex_json_matrix(payload: dict) -> np.ndarray:
    return np.asarray(payload['real'],float)+1j*np.asarray(payload['imag'],float)


def _mixed_f_source_rotation(root: Path, model: str, source: dict) -> tuple[np.ndarray,dict]:
    """For B/C(-1) use the exact same-run B source's MF mixing U.

    GeneralT3MassEigenMatchete.wl defines
      (S1, eps conj(S2)) = U (NewScalarX, NewScalarY).
    The B fermion boundary (NOT the old standalone Matchete seed) is already
    expressed in the X/Y basis and stores the U that produced its coefficients.
    """
    if (source.get('format')!='t3-mixed-factorised-LLSS-source-v1'
            or source.get('model')!=model or not source.get('operator_terms')):
        raise ValueError('B/C mixed source is not the archived X/Y ordered source')
    from validation.rge.background.contracts import tag
    base = root/'output/parallel_t3/background/B_all16_qualitative_v1'/tag(model)
    meta = json.loads((base/'fermion_boundary_manifest.json').read_text(encoding='utf-8-sig'))
    if (meta.get('model')!=model or meta.get('source_matchete_seed_sha256')
            !=hash_file(root/meta['source_matchete_seed'].replace('\\','/'))
            or meta.get('mixed_scalar_mass_matrix_scale')!='MF'):
        raise ValueError('Mixed X/Y same-run B source or MF mass-basis provenance mismatch')
    diag=meta.get('mixed_native_diagnostics',{})
    U=_complex_json_matrix(diag['mixing_U_muS'])
    if U.shape!=(2,2) or not np.isfinite(U).all() or not np.allclose(U.conj().T@U,np.eye(2),atol=5e-9):
        raise ValueError('B/C source mixing U is not a unitary 2x2 matrix')
    # models._mixed_rotation: canonical real S1/S2 = R @ native real X/Y.
    # Wilson source index mapping uses native = R.T @ canonical.
    R=_mixed_rotation(U).T
    return R, {'basis':'(S1,epsilon conjugate(S2))=U@(X,Y)',
               'mixing_scale':'MF', 'mixing_U_real':U.real.tolist(),
               'mixing_U_imag':U.imag.tolist(),
               'B_fermion_manifest_sha256':hash_file(base/'fermion_boundary_manifest.json'),
               'epsilon':[[0,1],[-1,0]],
               'original_XY_source_sha256':meta['source_matchete_seed_sha256']}


def source_scalar_map(root: Path, model: str, seed_path: Path) -> tuple[np.ndarray, dict]:
    """Use source-anchored orthogonal Matchete-native -> canonical scalar maps.

    In the six self-bilinear cases, source real slots use a grouped real
    (Minus[1..d],Plus[1..d]) representation, which is NOT interleaved.
    B(-1)/C(-1) use the full same-run mixed scalar U and epsilon intertwiner.
    """
    basis = build_basis(model)
    d1,d2,_ = basis.dims
    p=Path(seed_path); root=Path(root)
    seed=json.loads(p.read_text(encoding='utf-8-sig'))
    R=np.eye(2*d1+2*d2)
    fam=model.split('_')[0]
    evidence:dict[str,Any]={
        'model':model, 'Matchete_source':str(p), 'Matchete_sha256':hash_file(p),
        'source_CG_names':[r.get('Name') for r in seed.get('CGRegistry',[])],
        'definition':'phi_Matchete_native = R @ phi_canonical',
        'source_CG_orientation_verified':False, 'no_Wilson_projection':True,
    }
    if model in MIXED:
        R,mix=_mixed_f_source_rotation(root,model,seed)
        evidence.update(mix)
        evidence['source_CG_orientation_verified']='same_run_MF_XY_unitary_and_epsilon'
    else:
        if seed.get('IntegratedFields')!=['F'] or seed.get('ActiveHeavyFields')!=['S1','S2']:
            raise ValueError('Incorrect source EFT ordering: require ALL F out, BOTH S active')
        if fam in ('B','C'):
            if not seed.get('CGRegistry'):
                raise ValueError('Missing B/C native CG registry')
            reps=[_compact(x.get('RepsInputForm')) for x in seed['CGRegistry']]
            if not any('T3BSMd2' in x for x in reps) or any('T3BSMd3' in x for x in reps):
                raise ValueError('B/C native scalar representation inconsistent')
            evidence['source_CG_orientation_verified']='identity_if_full_Ward_passes'
        else:
            u,anchor=_triplet_unitary(root)
            evidence['triplet_anchor']=anchor
            record=_cg_record(seed,'T3MixCG')
            if fam in ('A','D'):
                if (_compact(record.get('TensorInputForm'))!=SOURCE_SPARSE
                        or _compact(record.get('RepsInputForm'))!=_compact(SOURCE_REPS)):
                    raise ValueError('A/D native triplet CG differs from exact source anchor')
                if fam=='A':R[2*d1:,2*d1:]=realify_complex_unitary(u)
                else:R[:2*d1,:2*d1]=realify_complex_unitary(u)
                evidence['source_CG_orientation_verified']='exact_A4_CG_triplet_representation'
            elif fam=='E':
                if (_compact(record.get('TensorInputForm'))!=_E_SPARSE
                        or _compact(record.get('RepsInputForm'))!=_E_REPS):
                    raise ValueError('E native two-triplet CG differs from archived source')
                g=_e_native_cg()
                canon=np.einsum('ijkl,ka,lb->ijab',g,u.conj(),u)
                residual=_su2_variation(canon,3,3,first_conjugated=True)
                if residual>1e-11:
                    raise ValueError(f'E source CG not SU2 covariant: {residual}')
                R[:6,:6]=realify_complex_unitary(u)
                R[6:,6:]=realify_complex_unitary(u)
                evidence['E_native_CG_canonical_SU2_residual']=residual
                evidence['source_CG_orientation_verified']='two_triplet_CG_exact_check'
            else:
                raise ValueError('Unknown T3 family')
        if model in SELF_S1 or model in SELF_S2:
            neutral_s1=model in SELF_S1
            dim=d1 if neutral_s1 else d2
            start=0 if neutral_s1 else 2*d1
            P=_self_named_from_interleaved(dim)
            R[start:start+2*dim,:] = P@R[start:start+2*dim,:]
            evidence['source_self_bilinear_field_packing']='Minus_all_then_Plus_all'
            evidence['self_bilinear_native_slot_reordering']=P.tolist()
            evidence['self_bilinear_species']='S1' if neutral_s1 else 'S2'
    if np.linalg.norm(R.T@R-np.eye(len(R)))>1e-10:
        raise ValueError('Nonorthogonal source scalar frame map')
    evidence['orthogonality_residual']=float(np.linalg.norm(R.T@R-np.eye(len(R))))
    evidence['map_sha256']=hashlib.sha256(R.tobytes()).hexdigest()
    return R,evidence


def covariance_corrected_mass(root:Path,model:str,original:np.ndarray
                               ) -> tuple[np.ndarray,dict]:
    """Preserve the entire source mass spectrum and the neutral-triplet
    complex bilinear, converting the *Cartesian* self-irrep metric into the
    canonical spherical-frame metric U.T@U. No fit to Wilson data.

    The v1 scalar adapter used three independent real/imag 2x2 blocks for a
    self-conjugate triplet, equivalent to a Cartesian delta. Transforming
    that scalar quadratic to the same canonical spin-1 frame as quartics
    requires the invariant metric U.T@U; the eigenvalues are unchanged.
    """
    b=build_basis(model);d1,d2,_=b.dims
    m=np.asarray(original,float).copy()
    if m.shape!=(2*(d1+d2),)*2 or not np.allclose(m,m.T,atol=1e-7):
        raise ValueError('Invalid original source scalar mass matrix')
    details={'original_mass_eigenvalues_sq_gev2':np.linalg.eigvalsh(m).tolist(),
             'corrected':False}
    if model in SELF_S1 or model in SELF_S2:
        dim=d1 if model in SELF_S1 else d2
        start=0 if model in SELF_S1 else 2*d1
        if dim==3:
            u,anchor=_triplet_unitary(root)
            metric=u.T@u
            if np.linalg.norm(metric.imag)>1e-10:
                raise ValueError('Matchete native spin-1 self-metric is not real')
            metric=metric.real
            old=m[start:start+6,start:start+6].copy()
            if not np.allclose(old,np.kron(np.eye(3),old[:2,:2]),rtol=1e-11,atol=1e-6):
                raise ValueError('Source triplet mass not in expected Cartesian self form')
            avg=float(np.trace(old[:2,:2])/2)
            k=old[:2,:2]-avg*np.eye(2)
            m[start:start+6,start:start+6]=avg*np.eye(6)+np.kron(metric,k)
            details.update({'corrected':True,'species':'S1' if model in SELF_S1 else 'S2',
                           'metric_source':'A(-4) original Matchete Cartesian triplet',
                           'source_CG_sha256':anchor['source_sha256'],
                           'spherical_symmetric_metric':metric.tolist()})
    ev0=np.linalg.eigvalsh(original)
    ev1=np.linalg.eigvalsh(m)
    if not np.allclose(ev0,ev1,atol=1e-6,rtol=1e-10):
        raise ValueError('Mass correction changed scalar eigenvalues')
    w=mass_ward_report(m,b)
    if max(w.values())>1e-9:
        raise ValueError('Canonical source mass is not gauge invariant: '+repr(w))
    details['corrected_mass_eigenvalues_sq_gev2']=ev1.tolist()
    details['corrected_mass_Ward']=w
    return m,details


def canonical_mix_tensor(d1: int, d2: int) -> np.ndarray:
    """Unique HH S1 S2* spin-singlet, using explicit invariant eps/generator CGs.

    This is the SU2-covariant *conditional component* of the RGBeta delS2
    registration, not a certified native RGBeta coefficient calibration.
    """
    g = builder._cg()
    eps = np.array([[0., 1.], [-1., 0.]])
    j = np.array([[0., 0., 1.], [0., -1., 0.], [1., 0., 0.]])
    if (d1,d2) == (1,3):
        t = g.transpose(1,2,0).reshape(2,2,1,3)
    elif (d1,d2) == (3,1):
        t = np.einsum('mij,ma->ija', g, j).reshape(2,2,3,1)
    elif (d1,d2) == (2,2):
        t = (np.einsum('ik,jl->ijkl',eps,np.eye(2))
             + np.einsum('jk,il->ijkl',eps,np.eye(2))) / 2
    elif (d1,d2) == (3,3):
        g2, g3 = spin_generators(2), spin_generators(3)
        t = sum(np.einsum('ij,ba->ijab',eps@g2[k],g3[k]) for k in range(3))
        # The original conditional RGBeta delS2 triple contraction has this
        # invariant's norm: this relative factor is only a convention choice.
        old = np.einsum('mij,mab->ijab',g,builder._triple(g),optimize=True)
        t = t * (np.linalg.norm(old) / np.linalg.norm(t))
    else:
        raise ValueError(f'Unsupported SU2 scalar pair {d1,d2}')
    err = _su2_variation(t,d1,d2,first_conjugated=False)
    if err > 1e-11:
        raise ValueError(f'Canonical lambdaT3 invariant construction failed: {err}')
    return np.asarray(t,complex)


def _holomorphic_bilinear(ns: int, offset_a: int, offset_b: int,
                          matrix: np.ndarray) -> np.ndarray:
    b = np.zeros((ns,ns),complex)
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            if matrix[i,j] != 0:
                b += matrix[i,j]*np.outer(
                    builder._u(ns,offset_a,i),builder._u(ns,offset_b,j))
    return (b+b.T)/2


def source_invariant_units(model: str) -> dict[str, np.ndarray]:
    """Replace only the known noncovariant conditional RGBeta components."""
    basis = build_basis(model)
    d1,d2,_ = basis.dims
    units = _BASE_QUARTIC_UNITS(model)
    if (d1,d2) != (1,3):
        t = canonical_mix_tensor(d1,d2)
        lam = np.zeros((basis.ns,)*4,complex)
        for i,j,k,l in np.argwhere(np.abs(t)>1e-14):
            lam += t[i,j,k,l] * builder._monomial(
                builder._u(basis.ns,0,int(i)),builder._u(basis.ns,0,int(j)),
                builder._u(basis.ns,4,int(k)),
                builder._u(basis.ns,4+2*d1,int(l),True))
        units['lambdaT3'] = lam
    if (d1,d2) == (3,3):
        # RGBeta source: delta[Bar S1,Bar S2]delta[S1,S2]
        # + delta[Bar S1,S2]delta[S1,Bar S2]. The same-variance
        # spin-1 contraction is J, NOT ordinary identity in spherical axes.
        j = np.array([[0.,0.,1.],[0.,-1.,0.],[1.,0.,0.]])
        a = _holomorphic_bilinear(basis.ns,4,10,j)
        b = builder._bilinear(basis.ns,4,10,np.eye(3))
        units['lambda12Cross'] = (
            builder._product(a,a.conj()) + builder._product(b,b.conj())).real
    return units


def assert_source_rgbeta_definition(root: Path) -> dict:
    """Reject a changed source invariant declaration rather than trusting formulas."""
    rel = 'RGE/running/rgbeta/T3RGBetaModel.wl'
    source = (Path(root)/rel).read_text(encoding='utf-8-sig')
    stripped = _compact(source)
    for phrase in (
        'T3RGBetaMixInvariant[1,3]:=',
        'T3RGBetaMixInvariant[3,1]:=',
        'T3RGBetaMixInvariant[2,2]:=',
        'T3RGBetaMixInvariant[3,3]:=',
        '{H,H,S1,Bar@S2}',
        'del[SU2L@S2,#1,#3]*del[SU2L@S2,#2,#4]+'
        'del[SU2L@S2,#1,#4]*del[SU2L@S2,#2,#3]',
    ):
        if phrase not in stripped:
            raise ValueError('Unrecognized native RGBeta source definition: '+phrase)
    return {'RGBeta_source_path':rel,'RGBeta_source_sha256':hash_file(Path(root)/rel),
            'component_frame':'explicit conditional highest-weight SU2; not native-normalisation-certified'}


def mass_ward_report(mass2: np.ndarray, basis) -> dict[str,float]:
    m = np.asarray(mass2,float)
    nh = basis.ns-4
    if m.shape != (nh,nh) or not np.isfinite(m).all() or not np.allclose(m,m.T,atol=1e-8):
        raise ValueError('Mass matrix must be real, symmetric, and heavy-only')
    values = {}
    for name, pairs in basis.generators().items():
        nr = []
        for _,s in pairs:
            s = s[4:,4:]
            nr.append(float(np.linalg.norm(m@s-s@m)) /
                      max(float(np.linalg.norm(m)*np.linalg.norm(s)),1e-100))
        values[name] = max(nr,default=0.)
    return values


def validated_wilson_map(basis, initial: np.ndarray, raw: np.ndarray,
                         factor: complex, r: np.ndarray, tol: float) -> tuple[np.ndarray,dict]:
    """Orthogonal source frame conversion of the complete LLSS, no projection."""
    ident = embed_formal_llss(raw,basis,np.eye(len(r)),factor)
    mapped = embed_formal_llss(raw,basis,r,factor)
    # Preserve any original hard operator, including complete HH polynomial.
    extra = np.asarray(initial,complex)-ident
    f=[i for pair in basis.leptons for i in pair]
    heav=range(4,basis.ns)
    ix=np.ix_(f,f,heav,heav)
    n=float(np.linalg.norm(ident[ix]))
    if n < 1e-100:
        raise ValueError('Empty original Matchete LLSS boundary')
    if np.linalg.norm(extra[ix]) > 1e-8*n:
        raise ValueError('Native boundary differs from source formal LLSS; cannot transform safely')
    result=mapped+extra
    delta=float(abs(np.linalg.norm(mapped[ix])-n)/n)
    if delta > 1e-10:
        raise ValueError('Source CG conversion lost LLSS tensor norm')
    old=initial.copy(); new=result.copy()
    old[ix]=0;new[ix]=0
    if not np.allclose(old,new,atol=1e-24,rtol=1e-13):
        raise ValueError('Source conversion modified non-LLSS Wilson operators')
    ward=_gauge_norm(result,basis)
    if max(ward.values()) > tol:
        raise ValueError(f'Boundary gauge Ward failed {ward}; coordinate convention unresolved')
    return result, {'norm_ratio':float(np.linalg.norm(mapped[ix])/n),
                    'norm_relative_change':delta,'ward':ward,
                    'non_LLSS_unchanged':True, 'not_a_Ward_projection':True}


# Shared isolated boundary and mass artifact writers for conditional study runners.
def _json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(data,indent=2,allow_nan=False,sort_keys=True)+'\n',encoding='utf-8')


def _npz(path: Path, **arrays) -> None:
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix('.partial.npz')
    np.savez_compressed(tmp,**arrays)
    tmp.replace(path)


def _load_npz(path: Path) -> dict:
    with np.load(path,allow_pickle=False) as d:
        return {k:np.array(d[k]) for k in d.files}


def _update_boundary(project: Path, folder: Path, model: str,
                     tol: float) -> tuple[dict,dict]:
    """Build source-CG map, norm-check source LLSS, atomically save new input."""
    from validation.rge.wilson.WilsonContracts import load_canonical
    from validation.rge.wilson.source_audited_all16 import convert_a4_boundary
    old = load_canonical(project, folder, model, c5_boundary='zero')
    bp=folder/'boundary.json'; npz=folder/'boundary.npz'
    meta=json.loads(bp.read_text(encoding='utf-8-sig'))
    raw_data=_load_npz(npz)
    raw=raw_data['C_LLSS_formal_muF']
    native=meta.get('native_source_path','').replace('\\','/')
    if not native or Path(native).is_absolute() or '..' in Path(native).parts:
        raise ValueError('Missing/unsafe original Matchete source path')
    source=project/native
    if meta.get('source_sha256',{}).get(native) != hash_file(source):
        raise ValueError('Original Matchete source changed relative to Stream1 manifest')
    r, evidence=source_scalar_map(project, model, source)
    fac=meta.get('gamma_cc_to_weyl_signed_factor')
    if fac is None:
        raise ValueError('Missing explicit signed GammaCC-to-Weyl benchmark factor')
    if isinstance(fac,dict):
        fac=complex(fac['real'],fac['imag'])
    c, report=validated_wilson_map(old.basis,old.initial,raw,complex(fac),r,tol)
    if model == 'A_-4':
        # Actual regression to v8 source-CG conversion, not merely its expected mass.
        if native != SOURCE_REL:
            raise ValueError('A(-4) source differs from proven v8 native seed')
        v8, v8_report=convert_a4_boundary(old.initial,raw,complex(fac),r,
                                         ward_tolerance=tol)
        if not np.allclose(c,v8,atol=1e-24,rtol=1e-12):
            raise ValueError('A(-4) source bridge deviated from verified v8 tensor')
        report['A4_v8_regression']={
            'source_LLSS_fraction_retained':v8_report['LLSS_norm_fraction_retained'],
            'source_cg_mapped_ward':v8_report['source_cg_mapped_ward']}
    # The source-referenced Matchete formal LLSS stays UNCHANGED. Only its
    # explicit real orthogonal map and the clearly labelled spare are replaced.
    if not np.allclose(raw_data['heavy_source_from_canonical'],
                       np.eye(len(r)),atol=1e-12):
        raise ValueError('New isolated Stream1 source unexpectedly non-identity')
    raw_data['heavy_source_from_canonical']=r
    raw_data['C_full_provisional']=c
    _npz(npz,**raw_data)
    meta['npz_sha256']=hash_file(npz)
    meta['source_audited_heavy_map']=evidence
    meta['source_audited_orthogonal_not_projected']=True
    meta['Matchete_RGBeta_scalar_map_certified']=False
    _json(bp,meta)
    # This input has been rebuilt from native source and *conditionally* correct
    # scalar components. Scalar mass and quartic are already in the canonical
    # highest-weight frame -- never apply r a second time to these tensors.
    assumptions=folder/'assumptions.json'
    assumptions_doc=json.loads(assumptions.read_text(encoding='utf-8-sig'))
    assumptions_doc.update({
        'source_CG_Wilson_map':evidence,
        'corrected_lambdaT3_source_registered_invariant':True,
        'corrected_E_lambda12Cross_same_variance_triplet_metric':True,
        'native_RGBeta_coefficient_normalisations_certified':False,
        'scalar_mass_background_already_canonical_and_NOT_double_rotated':True,
    })
    _json(assumptions,assumptions_doc)
    return evidence, report


def _update_mass(project:Path,model:str, input_dir:Path)->dict:
    """Correct only the canonical scalar mass input for the common MS gate.

    Source B trajectories and existing old C inputs stay unchanged; this
    updates the isolated v1-run copy in place with updated SHA256 manifest.
    """
    from validation.rge.background.contracts import tag
    folder=project/input_dir/'c'/tag(model)
    source=folder/'background.npz'
    meta_path=folder/'background.json'
    arrays=_load_npz(source)
    original=np.asarray(arrays['mass_squared_gev2_ms'],float)
    converted,report=covariance_corrected_mass(project,model,original)
    arrays['mass_squared_gev2_ms']=converted
    _npz(source,**arrays)
    meta=json.loads(meta_path.read_text(encoding='utf-8-sig'))
    meta['tensor_npz_sha256']=hash_file(source)
    meta['source_audited_mass_transform']=report
    meta['scalar_eigenvalues_squared_gev2']=report['corrected_mass_eigenvalues_sq_gev2']
    meta['gauge_ward_certified']=False
    _json(meta_path,meta)
    return report

# Native A(-4) CG map underlying the all-model source bridge
# A(-4) exact-source Matchete T3MixCG triplet frame -> canonical SU(2) spin-1 frame.
# 
# A fixed, *unitary* basis transformation obtained from the archived Matchete CG,
# not a fit to the Wilson boundary and not a Ward-singlet projection. The input
# Matchete PL term contains (L L) S1* S2, with NewScalar2 in the native 3-basis.
# The initial rough Stream1 export erroneously identifies this native basis with
# the canonical spherical spin-1 coordinates. This module only corrects that
# explicit scalar index map; it does not certify GammaCC/Weyl normalization,
# additional UV hard operators, or the complete scalar coupling dictionary.

MODEL = 'A_-4'
CLASSIFICATION = 'SourceCGMappedA4NumericalCandidateNotCertified'
SOURCE_REL = ('output/general_observable/fermion_first_hermitian_portal_v1/'
              'A_m4/data/eft1_after_F_wilson_seed.json')
# Exact six-entry sparse Mathematica CGRegistry from this source (whitespace removed).
SOURCE_SPARSE = (
    'SparseArray[Automatic,{2,2,3},0,{1,{{0,3,6},'
    '{{1,1},{1,3},{2,2},{1,2},{2,1},{2,3}}},'
    '{3^(-1/4),I/3^(1/4),-3^(-1/4),-3^(-1/4),'
    '-3^(-1/4),I/3^(1/4)}}]'
)
SOURCE_REPS = '{Bar[SU2L[fund]],Bar[SU2L[fund]],T3BSMd3}'


def sha256(path:Path) -> str:
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()


def source_cg(seed_path:Path) -> tuple[np.ndarray,dict]:
    """Read the source file and fail closed unless its exact CG is recognised."""
    path=Path(seed_path)
    data=json.loads(path.read_text(encoding='utf-8-sig'))
    if data.get('IntegratedFields')!=['F'] or data.get('ActiveHeavyFields')!=['S1','S2']:
        raise ValueError('Matchete source does not integrate ALL F with BOTH S active')
    terms=data.get('TreeWilsonTerms',[])
    if len(terms)!=2 or not any(
        t.get('Chirality')=='PL' and 'CG[T3MixCG' in t.get('TermInputForm','')
        and 'Bar[Field[NewScalar1' in t.get('TermInputForm','')
        and 'Field[NewScalar2' in t.get('TermInputForm','')
        for t in terms):
        raise ValueError('Expected Matchete A(-4) PL LL S1* S2 source term is absent')
    matches=[r for r in data.get('CGRegistry',[]) if r.get('Name')=='T3MixCG']
    if len(matches)!=1:
        raise ValueError('Require exactly one native T3MixCG registry entry')
    record=matches[0]
    compact=lambda s: ''.join(str(s).split())
    if compact(record.get('TensorInputForm'))!=SOURCE_SPARSE or \
       compact(record.get('RepsInputForm'))!=SOURCE_REPS:
        raise ValueError('Native T3MixCG changed: cannot reuse source-derived triplet map')
    # SparseArray[Automatic,{2,2,3},0,{1,{{0,3,6},...},values}]:
    # first index=lepton_1, inner pairs=(lepton_2, native_triplet_slot).
    z=3**(-.25)
    g=np.zeros((2,2,3),complex)
    g[0,0,0]=z;g[0,0,2]=1j*z;g[0,1,1]=-z
    g[1,0,1]=-z;g[1,1,0]=-z;g[1,1,2]=1j*z
    return g,{'source_path':str(path),'source_sha256':sha256(path),
              'registry':'T3MixCG','native_reps':record['RepsInputForm'],
              'source_chirality_used':'PL','source_scalar_term':'LL S1_conjugate S2'}


def canonical_singlet_cg() -> np.ndarray:
    """Canonical L L S2(spin-1) invariant, unit Frobenius norm."""
    t=np.zeros((2,2,3),complex)
    t[0,0,2]=1/np.sqrt(3)
    t[0,1,1]=t[1,0,1]=-1/np.sqrt(6)
    t[1,1,0]=1/np.sqrt(3)
    return t


def derive_triplet_unitary(g:np.ndarray) -> tuple[np.ndarray,float]:
    """Solve G_native @ U_native_from_canonical = c * T_spherical.

    This solves for a *unique* 3x3 unitary from the source CG, not from any
    user's numerical LLSS tensor. Requires all of the original CG norm.
    """
    g=np.asarray(g,complex)
    t=canonical_singlet_cg()
    if g.shape!=(2,2,3) or not np.isfinite(g).all():
        raise ValueError('Invalid Matchete T3MixCG tensor')
    coeff,_,rank,_=np.linalg.lstsq(g.reshape(4,3),t.reshape(4,3),rcond=None)
    if rank!=3:
        raise ValueError('Native triplet CG rank is not three')
    left,_,right=np.linalg.svd(coeff)
    u=left@right
    overlap=np.vdot(t,g.reshape(4,3)@u)
    u*=np.exp(-1j*np.angle(overlap))
    scale=float(abs(overlap)/np.vdot(t,t).real)
    rel=float(np.linalg.norm(g.reshape(4,3)@u-scale*t.reshape(4,3)) /
              max(np.linalg.norm(g),1e-100))
    if np.linalg.norm(u.conj().T@u-np.eye(3))>1e-12 or rel>1e-12:
        raise ValueError(f'Source CG not unitarily equivalent to canonical triplet: {rel}')
    return u,scale


def realify_complex_unitary(u:np.ndarray) -> np.ndarray:
    """Real, interleaved R/I action for z_native=U z_canonical."""
    u=np.asarray(u,complex)
    if u.ndim!=2 or u.shape[0]!=u.shape[1] or not np.isfinite(u).all():
        raise ValueError('Expected square finite complex unitary')
    if not np.allclose(u.conj().T@u,np.eye(len(u)),atol=1e-12):
        raise ValueError('Nonunitary source scalar map')
    d=len(u);r=np.zeros((2*d,2*d),float)
    for i in range(d):
        for j in range(d):
            x,y=u[i,j].real,u[i,j].imag
            r[2*i:2*i+2,2*j:2*j+2]=[[x,-y],[y,x]]
    if np.linalg.norm(r.T@r-np.eye(2*d))>1e-11:
        raise ValueError('Native complex U does not realify to an orthogonal map')
    return r


def source_heavy_from_canonical(seed_path:Path) -> tuple[np.ndarray,dict]:
    g,source=source_cg(seed_path)
    u,scale=derive_triplet_unitary(g)
    r=np.eye(8)
    r[2:,2:]=realify_complex_unitary(u)
    source.update({
        'map_definition':'phi_native[a]=sum_A R[a,A] phi_canonical[A]',
        'singlet_S1_real_pair':'identity',
        'triplet_S2_native_from_canonical_U_real':u.real.tolist(),
        'triplet_S2_native_from_canonical_U_imag':u.imag.tolist(),
        'source_CG_to_canonical_scalar_factor':scale,
        'map_orthogonality_error':float(np.linalg.norm(r.T@r-np.eye(8))),
        'reconstruction_relative_error':float(np.linalg.norm(
            g.reshape(4,3)@u-scale*canonical_singlet_cg().reshape(4,3)) /
            np.linalg.norm(g)),
        'no_coefficient_projection':True,
        'no_norm_discarded':True,
    })
    return r,source


def convert_a4_boundary(initial:np.ndarray, raw:np.ndarray, factor:complex,
                        r:np.ndarray, *, ward_tolerance:float=1e-9
                        ) -> tuple[np.ndarray,dict]:
    """Apply the source-derived orthogonal map to *all* native LLSS slots.

    Preserves any original hard C5/non-LLSS blocks; rejects any mismatched
    baseline and does not substitute an invariant template for source data.
    """
    b=build_basis(MODEL)
    c=np.asarray(initial,complex)
    s=np.asarray(raw,complex)
    if c.shape!=(b.nf,b.nf,b.ns,b.ns) or s.shape!=(3,3,2,2,8,8):
        raise ValueError('Incorrect original A(-4) Wilson/formal tensor shapes')
    if np.shape(r)!=(8,8) or np.linalg.norm(np.asarray(r).T@r-np.eye(8))>1e-10:
        raise ValueError('Invalid A(-4) source-to-canonical R')
    identity=embed_formal_llss(s,b,np.eye(8),factor)
    updated=embed_formal_llss(s,b,r,factor)
    ls=[i for pair in b.leptons for i in pair]
    heavy=list(range(4,b.ns))
    ix=np.ix_(ls,ls,heavy,heavy)
    in_norm=float(np.linalg.norm(identity[ix]))
    if in_norm<=1e-100:raise ValueError('Zero A(-4) LLSS boundary')
    discrepancy=float(np.linalg.norm(c[ix]-identity[ix])/in_norm)
    if discrepancy>1e-8:
        raise ValueError(f'Original Stream2 boundary does not match saved Matchete formal LLSS: {discrepancy:g}')
    remainder=c-identity
    if np.linalg.norm(remainder[ix])>1e-8*in_norm:
        raise ValueError('Unexpected extra LLSS terms cannot be silently transformed')
    mapped=updated+remainder
    # This operation is an orthogonal change of scalar frame, not a projection.
    out_norm=float(np.linalg.norm(mapped[ix]))
    norm_delta=abs(out_norm-in_norm)/in_norm
    if norm_delta>1e-10:raise ValueError('Triplet map lost original Wilson tensor norm')
    original_outside=c.copy();original_outside[ix]=0
    mapped_outside=mapped.copy();mapped_outside[ix]=0
    if not np.array_equal(original_outside,mapped_outside):
        raise ValueError('Source map changed a non-LLSS operator')
    original_ward=_gauge_norm(c,b)
    mapped_ward=_gauge_norm(mapped,b)
    if max(mapped_ward.values())>ward_tolerance:
        raise ValueError('Source-CG map does not restore the full gauge Ward identity: '
                         +repr(mapped_ward))
    return mapped,{
        'model':MODEL,'input_identity_ward':original_ward,
        'source_cg_mapped_ward':mapped_ward,
        'source_LLSS_norm_GeV_inverse':in_norm,
        'mapped_LLSS_norm_GeV_inverse':out_norm,
        'LLSS_norm_relative_change':norm_delta,
        'LLSS_norm_fraction_retained':out_norm/in_norm,
        'original_stream2_boundary_reconstruction_error':discrepancy,
        'outside_LLSS_unchanged':True,
        'no_Ward_singlet_projection':True,
        'classification':CLASSIFICATION,
        'signed_GammaCC_to_Weyl_not_independently_certified':True,
    }
