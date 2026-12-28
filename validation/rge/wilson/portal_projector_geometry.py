"""Independent validation calculations: portal projector geometry.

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
import re
import numpy as np
from validation.rge.wilson.matchete_rgbeta_dictionary import ALL16
from validation.rge.wilson.matchete_rgbeta_dictionary import DictionaryEvidenceError
from validation.rge.wilson.matchete_rgbeta_dictionary import matchete_number
import argparse
import sys
from typing import Any

# portal_tensor_audit reference
portal_tensor_audit_MAT_FORMAT = 't3-parallel-a-native-matchete-portal-cg-phases-v5'
portal_tensor_audit_RGB_FORMAT = 't3-parallel-a-native-rgbeta-portal-registrations-v5'
OUT_FORMAT = 't3-parallel-a-native-portal-singlet-adjoint-conditional-v5'
portal_tensor_audit_STATUS = 'NativeMatchetePortalPhasesAndFullRank_Verified_RGBetaAdjointOrientationUncertified'
portal_tensor_audit_REP = {
    'A': (1, 3, 2, (-4, -2, 0)),
    'B': (2, 2, 1, (-3, -1, 1)),
    'C': (2, 2, 3, (-3, -1, 1)),
    'D': (3, 1, 2, (-2, 0, 2)),
    'E': (3, 3, 2, (-4, -2, 0, 2)),
}
SOURCE_MAT = ('Lagrangian/model/T3ModelCatalog.wl',
              'Lagrangian/model/LagrangianBuilder.wl',
              'Lagrangian/model/SU2Invariants.wl',
              'Lagrangian/model/T3Fields.wl',
              'Lagrangian/interactions/T3Topology.wl',
              'Lagrangian/interactions/ScalarPotential.wl',
              'Lagrangian/interactions/ScalarPotential.wl')
SOURCE_RGB = ('RGE/running/rgbeta/T3RGBetaModel.wl',
              'RGE/general/wolfram/RGBetaNativeAccess.wl')


def portal_tensor_audit_require(condition: bool, message: str) -> None:
    if not condition:
        raise DictionaryEvidenceError('Portal v5: ' + message)


def _clean(s: str) -> str:
    portal_tensor_audit_require(isinstance(s, str), 'Missing RGBeta InputForm')
    return re.sub(r'\s+', '', s)


def _sha_files(root: Path, evidence: dict, files: tuple[str, ...]) -> dict:
    hashes = evidence.get('source_sha256')
    portal_tensor_audit_require(isinstance(hashes, dict) and set(hashes) == set(files),
             'Incomplete native source-hash inventory')
    out = {}
    for path in files:
        src = root / path
        portal_tensor_audit_require(src.is_file(), f'Missing live source {path}')
        h = sha256(src.read_bytes()).hexdigest()
        portal_tensor_audit_require(hashes[path] == h, f'Stale source evidence: {path}')
        out[path] = h
    return out


def portal_tensor_audit_component_tensor(rec: dict, which: int, dim: int, number: int) -> np.ndarray:
    portal_tensor_audit_require(rec.get('which') == which and rec.get('invariant') == number,
             'Matchete portal order or numbering changed')
    portal_tensor_audit_require(rec.get('coupling') == f'lambdaH{which}Inv{number}',
             'Matchete portal coupling does not match native operator')
    portal_tensor_audit_require(rec.get('cg') == f'T3HiggsPortal{which}CGInv{number}',
             'Unexpected native Matchete CG symbol')
    portal_tensor_audit_require(rec.get('native_tensor_accessor') == 'Matchete`GetCGTensor' and
             rec.get('assembled_lagrangian_contains_cg_and_coupling') is True,
             'Missing native registered CG/operator evidence')
    portal_tensor_audit_require(rec.get('dimensions') == [2, 2, dim, dim],
             'Matchete four-index portal dimensions changed')
    portal_tensor_audit_require(rec.get('native_dimensions') == ([2, 2, dim, dim] if dim > 1 else [2, 2]),
             'Matchete native singleton axis contract changed')
    entries = rec.get('components_inputform')
    portal_tensor_audit_require(isinstance(entries, list) and len(entries) == 4*dim*dim,
             'Incomplete registered native CG components')
    tensor = np.array([matchete_number(v) for v in entries],
                      dtype=np.complex128).reshape(2, 2, dim, dim)
    portal_tensor_audit_require(float(np.linalg.norm(tensor)) > 1e-12, 'Zero native portal tensor')
    hc = tensor.conj().transpose(1, 0, 3, 2)
    scale = max(1., float(np.linalg.norm(tensor)))
    is_herm = np.linalg.norm(tensor-hc) < 1e-10*scale
    is_anti = np.linalg.norm(tensor+hc) < 1e-10*scale
    portal_tensor_audit_require(is_herm != is_anti, 'Native CG is neither pure Hermitian nor anti-Hermitian')
    expected_phase = '1' if is_herm else 'I'
    portal_tensor_audit_require(rec.get('phase_inside_plus_hc') == expected_phase,
             f'Incorrect PlusHc phase for H{which}Inv{number}: need {expected_phase}')
    portal_tensor_audit_require(rec.get('native_hermiticity') ==
             ('Hermitian' if is_herm else 'AntiHermitian'),
             'Native Hermiticity metadata disagrees with components')
    return tensor


def _native_rgbeta(rec: dict, which: int, dim: int, kind: str) -> dict:
    symbol = f'lambdaH{which}' + ('Adj' if kind == 'adjoint' else '')
    portal_tensor_audit_require(rec.get('symbol') == symbol and rec.get('which') == which and
             rec.get('kind') == kind, 'Unexpected RGBeta portal coupling')
    portal_tensor_audit_require(rec.get('dimensions') == [2, 2, dim, dim],
             'RGBeta portal field dimensions changed')
    expected = f'{{Bar[H],H,Bar[S{which}],S{which}}}'
    portal_tensor_audit_require(_clean(rec.get('fields_inputform')) == expected,
             f'RGBeta portal field order changed: {symbol}')
    coup = _clean(rec.get('native_coupling_inputform'))
    portal_tensor_audit_require(re.fullmatch(r'6\*Matrix\['+symbol+r'\]\[##1\]&', coup) is not None,
             f'RGBeta native quartic coupling prefactor changed: {symbol}')
    portal_tensor_audit_require(rec.get('native_self_conjugate') is True,
             f'RGBeta {symbol} unexpectedly complex')
    inv = _clean(rec.get('native_invariant_inputform'))
    portal_tensor_audit_require('tGen[' in inv if kind == 'adjoint' else 'del[' in inv,
             f'RGBeta {symbol} registered invariant changed')
    portal_tensor_audit_require(rec.get('native_permutation_count', 0) in range(1, 25),
             'Invalid RGBeta permutation count')
    return {'symbol': symbol,
            'registered_invariant_inputform': rec['native_invariant_inputform'],
            'native_coupling_inputform': rec['native_coupling_inputform'],
            'native_permutation_count': rec['native_permutation_count'],
            'native_generator_components_numerically_certified': False}


def _relative_error(left: np.ndarray | complex, right: np.ndarray | complex) -> float:
    diff = float(np.linalg.norm(np.asarray(left)-np.asarray(right)))
    return diff/max(1.,float(np.linalg.norm(left)),float(np.linalg.norm(right)))


def _portal_model_sector(model: str, which: int, d: int,
                         mrecords: list[dict], rrecords: list[dict],
                         rng: np.random.Generator, samples: int) -> dict:
    n = 1 if d == 1 else 2
    portal_tensor_audit_require(len(mrecords) == n and len(rrecords) == n,
             f'{model}/S{which}: incomplete portal invariant sector')
    raw = [portal_tensor_audit_component_tensor(rec, which, d, k)
           for k, rec in enumerate(mrecords, 1)]
    native = [_native_rgbeta(rec, which, d, kind)
              for rec, kind in zip(rrecords,
                                   (['singlet'] if d == 1 else ['singlet', 'adjoint']))]
    # A *real* lambda multiplies 1/2 PlusHc[phase * CG * (Hbar H)(Sbar S)].
    # This source factor is represented by the Hermitian projection.
    phases = [1j if rec['phase_inside_plus_hc'] == 'I' else 1.
              for rec in mrecords]
    projected = []
    raw_vectors = []
    for t, phase in zip(raw, phases):
        v = phase*t
        t_hc = v.conj().transpose(1,0,3,2)
        projected.append((v+t_hc)/2)
        raw_vectors.append(t.reshape(-1))
    raw_rank = int(np.linalg.matrix_rank(np.stack(raw_vectors,axis=1),tol=1e-10))
    portal_tensor_audit_require(raw_rank == n, f'{model}/S{which}: registered raw CG rank {raw_rank}/{n}')
    mat = np.stack([np.r_[h.real.reshape(-1),h.imag.reshape(-1)]
                    for h in projected], axis=1)
    projected_rank = int(np.linalg.matrix_rank(mat,tol=1e-10))
    portal_tensor_audit_require(projected_rank == n,
             f'{model}/S{which}: corrected real-Hermitian portal rank {projected_rank}/{n}; '
             'source phase or operator basis may be stale')
    ident = np.einsum('ij,ab->ijab',np.eye(2),np.eye(d))
    den = float(np.vdot(ident,ident).real)
    singlet = np.asarray([np.vdot(ident,t)/den for t in projected])
    portal_tensor_audit_require(max(abs(singlet.imag)) < 1e-10, f'{model}/S{which}: complex singlet coefficients')
    singlet = singlet.real
    orth = [t-x*ident for t,x in zip(projected,singlet)]
    # A traceless SU(2) adjoint bilinear cannot contribute to either partial
    # trace. This checks the invariant decomposition independently of the fit.
    worst_trace = 0.
    for t in orth:
        tr_h = np.einsum('iiab->ab',t)
        tr_s = np.einsum('ijaa->ij',t)
        rel = max(_relative_error(tr_h,np.zeros_like(tr_h)),
                  _relative_error(tr_s,np.zeros_like(tr_s)))
        worst_trace = max(worst_trace, rel)
        portal_tensor_audit_require(rel < 1e-10, f'{model}/S{which}: nontraceless adjoint remainder')
    if d == 1:
        oriented_adj = None
        transform = singlet.reshape(1,-1)
        target_symbol = [f'lambdaH{which}']
        adj_norm = None
        pivot = None
    else:
        pivot = next((i for i,t in enumerate(orth) if np.linalg.norm(t)>1e-10),None)
        portal_tensor_audit_require(pivot is not None, f'{model}/S{which}: missing independent adjoint')
        # SU(2): tr(T_H^a T_H^b)=1/2 delta_ab; tr(T_S^a T_S^b)=
        # T(R) delta_ab, with T(2)=1/2 and T(3)=2. Thus the exact physical
        # source-defined RGBeta adjoint tensor norm is sqrt(3*T(H)*T(S)).
        adj_norm = float(np.sqrt(3*.5*({2:.5,3:2.}[d])))
        oriented_adj = adj_norm*orth[pivot]/float(np.linalg.norm(orth[pivot]))
        portal_tensor_audit_require(_relative_error(np.vdot(ident,oriented_adj),0) < 1e-10,
                 f'{model}/S{which}: singlet-adjoint overlap')
        adj_row = []
        for t in orth:
            v = np.vdot(oriented_adj,t)/adj_norm**2
            portal_tensor_audit_require(abs(v.imag)<1e-10,
                     f'{model}/S{which}: complex real-coupling adjoint coefficient')
            adj_row.append(float(v.real))
        transform=np.stack([singlet,np.asarray(adj_row)],axis=0)
        target_symbol=[f'lambdaH{which}',f'lambdaH{which}Adj_MatcheteOriented']
    worst=0.
    for k,t in enumerate(projected):
        reconstruct = transform[0,k]*ident
        if oriented_adj is not None:
            reconstruct=reconstruct+transform[1,k]*oriented_adj
        residual=_relative_error(t,reconstruct)
        worst=max(worst,residual)
        portal_tensor_audit_require(residual < 1e-10, f'{model}/S{which}: portal tensor not in singlet+adjoint span')
    for _ in range(samples):
        h = rng.normal(size=2)+1j*rng.normal(size=2)
        s = rng.normal(size=d)+1j*rng.normal(size=d)
        coefficients = rng.normal(size=n)  # real Matchete native couplings
        actual=sum(z*np.einsum('ijab,i,j,a,b->',t,h.conj(),h,s.conj(),s)
                   for z,t in zip(coefficients,projected))
        as_rgb=transform@coefficients
        expect=as_rgb[0]*np.vdot(h,h)*np.vdot(s,s)
        if oriented_adj is not None:
            expect+=as_rgb[1]*np.einsum('ijab,i,j,a,b->',
                                       oriented_adj,h.conj(),h,s.conj(),s)
        worst=max(worst,_relative_error(actual,expect))
        portal_tensor_audit_require(_relative_error(actual,expect)<1e-10,
                 f'{model}/S{which}: complex-field real-action holdout failed')
    return {
        'which': which, 'scalar_dimension':d,'raw_CG_rank':raw_rank,
        'corrected_real_Hermitian_rank':projected_rank,
        'native_matchete_coupling_order':[r['coupling'] for r in mrecords],
        'candidate_rgbeta_coupling_order':target_symbol,
        'candidate_rgbeta_from_native_matchete_real_matrix':transform.tolist(),
        'native_matchete_phases_inside_half_PlusHc':[r['phase_inside_plus_hc']
                                                      for r in mrecords],
        'traceless_adjoint_partial_trace_relative_residual':worst_trace,
        'expected_RGBeta_adjoint_generator_tensor_frobenius_norm':adj_norm,
        'matchete_oriented_adjoint_reference_pivot_1based':None if pivot is None else pivot+1,
        'native_rgbeta_registered_quartics':native,
        'max_tensor_and_real_complex_potential_relative_residual':worst,
        'candidate_orientation_sign_relative_to_native_RGBeta_tGen':
            None if d == 1 else 'UNDETERMINED_PLUS_OR_MINUS',
        'native_RGBeta_component_generators_extracted':False,
        'physical_coupling_dictionary_certified':False,
    }


def _matchete_build_status(model: str, row: dict) -> dict:
    """Allow B/C(-1) *symbolic* CG evidence, not unrotated mass-basis matching.

    The native builder explicitly labels these two general-quadratic models
    RequiresMixedScalarMassDiagonalization. Never relabel them as Success.
    All other unsuccessful native builds remain hard errors.
    """
    status = row.get('native_build_status')
    full = row.get('full_lagrangian_validation')
    ready = row.get('matching_mass_basis_ready')
    mixed = row.get('mixed_scalar_mass_basis_blocked')
    blocked = row.get('additional_quadratics_heavy_mass_basis_blocked')
    inventory = row.get('portal_cg_operator_inventory_verified')
    portal_tensor_audit_require(inventory is True, f'{model}: native portal assembly not verified')
    if status == 'Success':
        portal_tensor_audit_require(full is True and ready is True and mixed is False and
                 blocked == 0,
                 f'{model}: Success but mass-basis/full-validation metadata inconsistent')
    elif status == 'RequiresMixedScalarMassDiagonalization':
        portal_tensor_audit_require(model in {'B_-1','C_-1'} and full is False and
                 ready is False and mixed is True and blocked == 1,
                 f'{model}: unsupported mixed-mass tensor-only exception')
    else:
        portal_tensor_audit_require(False, f'{model}: native Lagrangian status {status!r} is blocked')
    return {
        'native_build_status': status,
        'full_lagrangian_validation': full,
        'matching_mass_basis_ready': ready,
        'additional_quadratics_heavy_mass_basis_blocked': blocked,
        'portal_CG_extraction_only': status != 'Success',
    }


def portal_tensor_audit_audit(mdoc: dict, rdoc: dict, *, sha_m: str, sha_r: str,
          seed: int=5261, samples: int=5) -> dict:
    portal_tensor_audit_require(mdoc.get('format') == portal_tensor_audit_MAT_FORMAT and rdoc.get('format') == portal_tensor_audit_RGB_FORMAT,
             'Unexpected native-portal evidence format')
    portal_tensor_audit_require(set(mdoc.get('models',{}))==ALL16 and set(rdoc.get('models',{}))==ALL16,
             'Missing 16-model evidence')
    portal_tensor_audit_require(isinstance(samples,int) and 1<=samples<=25, 'Invalid sample count')
    rng = np.random.default_rng(seed)
    models={};total=0;worst=0.;anti=0
    mixed_models=[]
    for model in sorted(ALL16):
        cls = model[0]; d1,d2,df,alphas=portal_tensor_audit_REP[cls]
        alpha = int(model.split('_')[1])
        portal_tensor_audit_require(alpha in alphas, 'Invalid model alpha')
        mr = mdoc['models'][model]; rr=rdoc['models'][model]
        build = _matchete_build_status(model, mr)
        if build['portal_CG_extraction_only']:
            mixed_models.append(model)
        portal_tensor_audit_require(mr.get('dimensions')==[d1,d2,df] and
                 rr.get('dimensions')==[d1,d2,df] and
                 mr.get('alpha')==alpha and rr.get('alpha')==alpha,
                 f'{model}: native exporter representation mismatch')
        mrecords=mr.get('portals');rrecords=rr.get('portals')
        portal_tensor_audit_require(isinstance(mrecords,list) and isinstance(rrecords,list),
                 f'{model}: absent portal lists')
        rows=[]
        for which,d in ((1,d1),(2,d2)):
            m=[t for t in mrecords if t.get('which')==which]
            r=[t for t in rrecords if t.get('which')==which]
            n=1 if d==1 else 2
            portal_tensor_audit_require(len(m)==n and len(r)==n, f'{model}/S{which}: portal cardinality')
            m.sort(key=lambda x:x.get('invariant',-1))
            r.sort(key=lambda x:0 if x.get('kind')=='singlet' else 1)
            if model=='A_-4' and which==2:
                portal_tensor_audit_require(m[0].get('phase_inside_plus_hc')=='I',
                         'A_-4 anti-Hermitian portal correction absent')
            row=_portal_model_sector(model,which,d,m,r,rng,samples)
            rows.append(row); total+=n
            anti+=sum(rec.get('phase_inside_plus_hc')=='I' for rec in m)
            worst=max(worst,row['max_tensor_and_real_complex_potential_relative_residual'])
        portal_tensor_audit_require(len(mrecords)==sum(1 if d==1 else 2 for d in (d1,d2)) and
                 len(rrecords)==len(mrecords),f'{model}: extra unexpected portal')
        models[model]={'dimensions':[d1,d2,df],'alpha':alpha,
                       'matchete_native_build_validation':build,'sectors':rows}
    portal_tensor_audit_require(total==58,'Expected 58 all-model Matchete portal coupling slots')
    portal_tensor_audit_require(sorted(mdoc.get('models_requiring_mixed_scalar_mass_diagonalization',[]))
             ==sorted(mixed_models),
             'Native mixed-mass status inventory disagrees with model evidence')
    portal_tensor_audit_require(mdoc.get('mixed_scalar_mass_basis_matching_authorized') is False,
             'Native mixed-mass matching unexpectedly authorized')
    return {
        'format':OUT_FORMAT, 'status':portal_tensor_audit_STATUS,
        'model_count':16,'portal_coupling_slots':total,
        'models_requiring_mixed_scalar_mass_diagonalization':mixed_models,
        'mixed_scalar_mass_basis_matching_authorized':False,
        'native_anti_Hermitian_CGs_given_I_inside_PlusHc':anti,
        'max_relative_tensor_and_potential_residual':worst,
        'models':models,
        'input_sha256':{'matchete_portals':sha_m,'rgbeta_portals':sha_r},
        'source_normalization':{
            'Matchete':'real lambdaH{which}InvN /2 PlusHc[phase*CG*Hbar H Sbar S]',
            'RGBeta':'AddQuartic[lambdaH{which} or Adj, {Bar H,H,Bar S,S}], '
                     'self-conjugate; Lam/24 and native 6*Matrix coefficient',
            'RGBeta_source_SU2_generator_trace_indices':{'fund':.5,'S2':2.},
        },
        'scope':{
            'native_registered_Matchete_portal_CGs_and_source_Hermitian_phase':True,
            'RGBeta_native_registered_symbolic_portal_functions':True,
            'real_coupling_subspace_and_conditional_generator_norm':True,
            'physical_RGBeta_adjoint_orientation_sign_certified':False,
            'native_RGBeta_numeric_generator_components_extracted':False,
            'native_RGBeta_real_scalar_coordinate_intertwiner_certified':False,
            'all_scalar_quartic_families_certified':False,
            'GammaCC_to_Weyl_normalization_certified':False,
            'Wilson_physical_inputs_certified':False,
            'B_C_minus1_mixed_scalar_mass_diagonalization_completed':False,
            'mixed_mass_model_portal_tensors_are_not_matching_certificates':True,
        },
    }


def portal_tensor_audit_audit_from_paths(mat: Path, rgb: Path, root: Path, **options) -> dict:
    mp=mat.read_bytes();rp=rgb.read_bytes()
    mdoc=json.loads(mp.decode('utf-8-sig'))
    rdoc=json.loads(rp.decode('utf-8-sig'))
    _sha_files(root, mdoc, SOURCE_MAT)
    _sha_files(root, rdoc, SOURCE_RGB)
    return portal_tensor_audit_audit(mdoc,rdoc,sha_m=sha256(mp).hexdigest(),
                 sha_r=sha256(rp).hexdigest(),**options)

# Command-line entry point for this implementation.



def portal_tensor_audit_main(argv: list[str] | None = None) -> int:
    p=argparse.ArgumentParser(description='Audit 16-model native portal CG phases and conditional Matchete/RGBeta map.\n\nRuns after BOTH v5 native Wolfram exporters; refuses stale source hashes,\nmissing A(-4) I phases, rank-deficient potentials, and output overwrites.')
    p.add_argument('--matchete',type=Path,required=True)
    p.add_argument('--rgbeta',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--project-root',type=Path,default=Path.cwd())
    p.add_argument('--samples',type=int,default=5)
    a=p.parse_args(argv)
    try:
        if a.output.exists():
            raise DictionaryEvidenceError(f'Refusing to overwrite {a.output}')
        result=portal_tensor_audit_audit_from_paths(a.matchete,a.rgbeta,a.project_root,samples=a.samples)
        a.output.parent.mkdir(parents=True,exist_ok=True)
        a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
        print(f"{result['portal_coupling_slots']}/58 source portal operators, "
              f"{result['model_count']}/16 models, "
              f"{result['native_anti_Hermitian_CGs_given_I_inside_PlusHc']} "
              f"anti-Hermitian phases; residual="
              f"{result['max_relative_tensor_and_potential_residual']:.3e}")
        print(f"{result['status']} -> {a.output}")
        print('NOT a physically certified RGBeta generator orientation or scalar dictionary.')
        return 0
    except (DictionaryEvidenceError,OSError,ValueError,KeyError,TypeError,
            json.JSONDecodeError) as exc:
        print(f'Portal v5 BLOCKED: {exc}',file=sys.stderr)
        return 2

# portal_orientation_v6 reference
portal_orientation_v6_MAT_FORMAT = portal_tensor_audit_MAT_FORMAT
portal_orientation_v6_RGB_FORMAT = portal_tensor_audit_RGB_FORMAT
V5_FORMAT = OUT_FORMAT
V5_STATUS = portal_tensor_audit_STATUS
portal_orientation_v6_REP = portal_tensor_audit_REP
portal_orientation_v6_component_tensor = portal_tensor_audit_component_tensor
v5_audit_from_paths = portal_tensor_audit_audit_from_paths

FORMAT = 't3-parallel-a-portal-orientation-fierz-lie-v6'
portal_orientation_v6_STATUS = ('DoubletNativeRGBetaFierzFixed_TripletPauliLieSignFixedConditional_'
          'NativeS2IntertwinerUnverified')
FIERZ_FORMAT = 't3-parallel-a-native-rgbeta-fierz-witness-v6'
FIERZ_STATUS = 'NativeSU2FundamentalFierzExact_S2GeneratorsStillAbstract'
SOURCES_FIERZ = ('RGE/running/rgbeta/T3RGBetaModel.wl',
                 'validation/rge/native_reference/RunT3ParallelAExportNativeFierz.wl')
TOL = 2.e-10


def portal_orientation_v6_require(ok: bool, why: str) -> None:
    if not ok:
        raise DictionaryEvidenceError('Portal v6: ' + why)


def _sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _read(path: Path) -> dict:
    obj = json.loads(path.read_text(encoding='utf-8-sig'))
    portal_orientation_v6_require(isinstance(obj, dict), f'{path}: JSON is not an object')
    return obj


def _rel(left: np.ndarray | float | complex,
         right: np.ndarray | float | complex) -> float:
    a = np.asarray(left)
    b = np.asarray(right)
    return float(np.linalg.norm(a-b)/max(1., np.linalg.norm(a), np.linalg.norm(b)))


def _pauli() -> np.ndarray:
    return np.asarray(([[0., .5], [.5, 0.]],
                       [[0., -.5j], [.5j, 0.]],
                       [[.5, 0.], [0., -.5]]), dtype=complex)


def _identity(d: int) -> np.ndarray:
    return np.einsum('ij,ab->ijab', np.eye(2), np.eye(d)).astype(complex)


def _fundamental_fierz() -> np.ndarray:
    """RGBeta SU(2) Fierz: 1/2(delta_il delta_kj - delta_ij delta_kl/2).

    Axes: {Hbar_i,H_j,Sbar_k,S_l}; both H and S transform as SU2L[fund].
    """
    return np.asarray([
        .5*(int(i == b and a == j) - .5*int(i == j and a == b))
        for i in range(2) for j in range(2)
        for a in range(2) for b in range(2)
    ], dtype=complex).reshape(2,2,2,2)


def _projected_portals(records: list[dict], which: int, d: int) -> list[np.ndarray]:
    out = []
    for index, r in enumerate(records, 1):
        raw = portal_orientation_v6_component_tensor(r, which, d, index)
        phase = 1j if r['phase_inside_plus_hc'] == 'I' else 1.
        value = phase*raw
        out.append((value + value.conj().transpose(1,0,3,2))/2)
    return out


def _doublet_sector(projected: list[np.ndarray], v5: dict, model: str,
                    which: int, rng: np.random.Generator) -> dict:
    portal_orientation_v6_require(len(projected) == 2, f'{model}/S{which}: wrong doublet portal count')
    ident = _identity(2)
    k = _fundamental_fierz()
    pauli = _pauli()
    direct = np.einsum('aij,akl->ijkl',pauli,pauli)
    portal_orientation_v6_require(_rel(k,direct)<TOL, 'Fundamental Fierz differs from Pauli completeness')
    portal_orientation_v6_require(_rel(np.vdot(ident,k),0) < TOL, 'Fierz tensor not traceless')
    portal_orientation_v6_require(_rel(np.vdot(k,k).real,.75)<TOL, 'Fierz generator normalization changed')
    transform = np.zeros((2,2),dtype=float)
    worst = 0.
    for col,t in enumerate(projected):
        a = np.vdot(ident,t)/np.vdot(ident,ident)
        b = np.vdot(k,t)/np.vdot(k,k)
        portal_orientation_v6_require(max(abs(a.imag),abs(b.imag))<TOL,
                 f'{model}/S{which}: non-real doublet coupling coefficients')
        transform[:,col] = [a.real,b.real]
        residual=_rel(t,a.real*ident+b.real*k)
        portal_orientation_v6_require(residual<TOL,f'{model}/S{which}: Fierz does not span native portals')
        worst=max(worst,residual)
    portal_orientation_v6_require(np.linalg.matrix_rank(transform,tol=1.e-10)==2,
             f'{model}/S{which}: singular Fierz mapping')
    old = np.asarray(v5['candidate_rgbeta_from_native_matchete_real_matrix'],float)
    portal_orientation_v6_require(old.shape==(2,2) and _rel(transform[0],old[0])<TOL,
             f'{model}/S{which}: previous singlet map changed')
    plus=_rel(transform[1],old[1]);minus=_rel(transform[1],-old[1])
    portal_orientation_v6_require(min(plus,minus)<TOL,
             f'{model}/S{which}: v5 oriented adjoint differs from native Fierz')
    sign=1 if plus<minus else -1
    for _ in range(9):
        h=rng.normal(size=2)+1j*rng.normal(size=2)
        s=rng.normal(size=2)+1j*rng.normal(size=2)
        l=rng.normal(size=2)
        raw=sum(c*np.einsum('ijab,i,j,a,b->',t,h.conj(),h,s.conj(),s)
                for c,t in zip(l,projected))
        rhs=transform@l
        expectation=rhs[0]*np.vdot(h,h)*np.vdot(s,s)+rhs[1]*sum(
            (h.conj() @ g @ h)*(s.conj() @ g @ s) for g in pauli)
        worst=max(worst,_rel(raw,expectation))
        portal_orientation_v6_require(_rel(raw,expectation)<TOL,
                 f'{model}/S{which}: doublet potential holdout failed')
    return {
        'sector':'doublet', 'model':model, 'which':which,
        'native_generator_orientation':'SU2L[fund]_Fierz_same_component_axes',
        'matchete_source_couplings':v5['native_matchete_coupling_order'],
        'rgbeta_coupling_order':[f'lambdaH{which}',f'lambdaH{which}Adj'],
        'rgbeta_from_matchete_real_matrix':transform.tolist(),
        'orientation_relative_to_v5_maybe_oriented_adjoint':sign,
        'max_relative_component_and_potential_residual':worst,
        'native_RGBeta_fundamental_fierz_verified':True,
        'relative_doublet_component_frame_assumption':
            'Matchete H and S doublets use common native SU2L[fund] indices',
        'native_RGBeta_complex_scalar_coordinate_bridge_certified':False,
        'physical_complete_potential_map_certified':False,
    }


def _extract_triplet_generators(k: np.ndarray) -> np.ndarray:
    # Since Tr(T_H^a T_H^b)=delta_ab/2, multiplying by 2 gives G_R^a.
    # Matrix index orientation is crucial: trace contracts T_H^a[j,i] K[i,j,a,b].
    return np.asarray([2*np.einsum('ji,ijab->ab',g,k) for g in _pauli()])


def _triplet_sign_checks(k: np.ndarray) -> dict:
    """Orientation check in an EXPLICIT Pauli frame, not native RGBeta S2.

    A shared adjoint index A is used for both H and R. Reversing sign on only
    the R generator violates [G1,G2]=iG3, while leaving Casimir unchanged.
    """
    g=_extract_triplet_generators(k)
    ident=np.eye(3,dtype=complex)
    herm=max(_rel(x,x.conj().T) for x in g)
    traces=max(abs(np.trace(x)) for x in g)
    gram=np.asarray([[np.trace(x@y) for y in g] for x in g])
    index=_rel(gram,2*np.eye(3))
    cas=_rel(sum(x@x for x in g),2*ident)
    comm=max(_rel(g[a]@g[b]-g[b]@g[a],1j*sum(
        (1 if (a,b,c) in ((0,1,2),(1,2,0),(2,0,1)) else
         -1 if (a,b,c) in ((1,0,2),(2,1,0),(0,2,1)) else 0)*g[c]
        for c in range(3))) for a,b in ((0,1),(1,2),(2,0)))
    k_matrix=k.transpose(0,2,1,3).reshape(6,6)
    covariance=0.0
    for a in range(3):
        total=np.kron(_pauli()[a],ident)+np.kron(np.eye(2),g[a])
        covariance=max(covariance,_rel(total@k_matrix,k_matrix@total))
    return {'generators':g, 'hermiticity_residual':herm,
            'trace_residual':float(traces), 'trace_normalization_residual':index,
            'quadratic_casimir_residual':cas,'lie_bracket_residual':comm,
            'simultaneous_SU2_covariance_residual':covariance,
            'max_residual':max(herm,traces,index,cas,comm,covariance)}


def _triplet_sector(projected: list[np.ndarray],v5: dict, model: str,
                    which: int,rng:np.random.Generator) -> dict:
    portal_orientation_v6_require(len(projected)==2, f'{model}/S{which}: wrong triplet count')
    old=np.asarray(v5['candidate_rgbeta_from_native_matchete_real_matrix'],float)
    portal_orientation_v6_require(old.shape==(2,2),f'{model}/S{which}: v5 map incorrect dimensions')
    ident=_identity(3)
    ortho=[]
    singlet=[]
    for t in projected:
        x=np.vdot(ident,t)/np.vdot(ident,ident)
        portal_orientation_v6_require(abs(x.imag)<TOL,f'{model}/S{which}: complex triplet singlet')
        singlet.append(float(x.real))
        ortho.append(t-x.real*ident)
    pivot=next((x for x in ortho if np.linalg.norm(x)>1.e-10),None)
    portal_orientation_v6_require(pivot is not None, f'{model}/S{which}: absent adjoint')
    # SU2L[S2] has trace index T(S2)=2: ||K_HR||^2=3*(1/2)*2=3.
    candidate=(3.**.5)*pivot/np.linalg.norm(pivot)
    yes=_triplet_sign_checks(candidate)
    no=_triplet_sign_checks(-candidate)
    portal_orientation_v6_require(min(yes['max_residual'],no['max_residual'])<TOL,
             f'{model}/S{which}: neither triplet orientation closes SU2')
    portal_orientation_v6_require(max(yes['lie_bracket_residual'],no['lie_bracket_residual'])>1.e-4,
             f'{model}/S{which}: ambiguous triplet SU2 bracket orientation')
    sign=1 if yes['max_residual']<no['max_residual'] else -1
    selected=candidate*sign
    check=yes if sign==1 else no
    portal_orientation_v6_require(check['max_residual']<TOL,
             f'{model}/S{which}: selected triplet algebra/covariance failed')
    target=np.zeros((2,2),dtype=float)
    worst=0.0
    for col,t in enumerate(projected):
        a=np.vdot(ident,t)/np.vdot(ident,ident)
        b=np.vdot(selected,t)/np.vdot(selected,selected)
        portal_orientation_v6_require(abs(a.imag)<TOL and abs(b.imag)<TOL,
                 f'{model}/S{which}: complex triplet projection')
        target[:,col]=[a.real,b.real]
        worst=max(worst,_rel(t,target[0,col]*ident+target[1,col]*selected))
    portal_orientation_v6_require(_rel(target[0],old[0])<TOL and
             min(_rel(target[1],old[1]),_rel(target[1],-old[1]))<TOL,
             f'{model}/S{which}: v5 triplet map changed')
    gen=_extract_triplet_generators(selected)
    pauli=_pauli()
    for _ in range(9):
        h=rng.normal(size=2)+1j*rng.normal(size=2)
        s=rng.normal(size=3)+1j*rng.normal(size=3)
        l=rng.normal(size=2)
        action=sum(c*np.einsum('ijab,i,j,a,b->',t,h.conj(),h,s.conj(),s)
                   for c,t in zip(l,projected))
        mapped=target@l
        expectation=mapped[0]*np.vdot(h,h)*np.vdot(s,s)+mapped[1]*sum(
            (h.conj() @ x @ h)*(s.conj() @ y @ s)
            for x,y in zip(pauli,gen))
        worst=max(worst,_rel(action,expectation))
        portal_orientation_v6_require(_rel(action,expectation)<TOL,
                 f'{model}/S{which}: triplet potential holdout failed')
    return {
        'sector':'triplet','model':model,'which':which,
        'matchete_source_couplings':v5['native_matchete_coupling_order'],
        'candidate_rgbeta_coupling_order':[f'lambdaH{which}',
                                          f'lambdaH{which}Adj_PauliFrameConditional'],
        'candidate_rgbeta_from_matchete_real_matrix':target.tolist(),
        'selected_Pauli_frame_sign_relative_to_v5_adjoint':sign,
        'selected_generator_checks':{k:v for k,v in check.items() if k!='generators'},
        'wrong_sign_lie_bracket_residual':float((no if sign==1 else yes)['lie_bracket_residual']),
        'max_relative_component_and_potential_residual':worst,
        'component_frame':'H Pauli/2; R reconstructed in registered Matchete Cartesian CG axes',
        'native_RGBeta_S2_intertwiner_certified':False,
        'native_RGBeta_symbolic_tGen_component_matrix_extracted':False,
        'physical_complete_potential_map_certified':False,
    }


def _check_fierz_witness(root:Path, witness:dict) -> dict:
    portal_orientation_v6_require(witness.get('format')==FIERZ_FORMAT and
             witness.get('status')==FIERZ_STATUS,
             'Invalid native RGBeta Fierz witness format/status')
    flags=('native_fundamental_Fierz_exact','native_symmetric_S2_rep_dimension_three',
           'native_S2_trace_normalization_two','native_triplet_generators_symbolic',
           'native_barred_generator_minus_transpose')
    portal_orientation_v6_require(all(witness.get(f) is True for f in flags),
             'Incomplete native Fierz/Casimir/conjugation check')
    portal_orientation_v6_require(witness.get('native_S2_component_intertwiner_certified') is False,
             'Unsupported native S2 certification claim')
    hashes=witness.get('source_sha256')
    portal_orientation_v6_require(isinstance(hashes,dict) and set(hashes)==set(SOURCES_FIERZ),
             'Missing native Fierz source hashes')
    for name in SOURCES_FIERZ:
        portal_orientation_v6_require((root/name).is_file() and hashes[name]==_sha(root/name),
                 f'Native RGBeta Fierz witness stale against {name}')
    return {'format':witness['format'],'status':witness['status'],
            'source_sha256':hashes}


def portal_orientation_v6_audit(mat:dict,rgb:dict,v5:dict,witness:dict,root:Path,
          *,input_sha256:dict[str,str]) -> dict:
    _check_fierz_witness(root,witness)
    portal_orientation_v6_require(mat.get('format')==portal_orientation_v6_MAT_FORMAT and rgb.get('format')==portal_orientation_v6_RGB_FORMAT,
             'Wrong native v5 exporter schema')
    portal_orientation_v6_require(v5.get('format')==V5_FORMAT and v5.get('status')==V5_STATUS,
             'Wrong v5 result schema/status')
    portal_orientation_v6_require(v5.get('input_sha256')=={
        'matchete_portals':input_sha256['matchete'],
        'rgbeta_portals':input_sha256['rgbeta']},
        'v5 result not derived from THESE exact native portal exports')
    portal_orientation_v6_require(v5.get('portal_coupling_slots')==58 and
             v5.get('native_anti_Hermitian_CGs_given_I_inside_PlusHc')==14,
             'Missing v5 58 slots or 14 anti-Hermitian corrections')
    rng=np.random.default_rng(66117)
    models={};doublet=triplet=singlet=0;worst=0.0
    for tag in sorted(v5['models']):
        cls=tag[0];d1,d2,df,alphas=portal_orientation_v6_REP[cls]
        portal_orientation_v6_require(tag in mat['models'] and tag in rgb['models'] and
                 int(tag.split('_')[1]) in alphas,
                 f'{tag}: mismatched native source model')
        sectors=[]
        for which,d in ((1,d1),(2,d2)):
            v5sector=v5['models'][tag]['sectors'][which-1]
            source=sorted([r for r in mat['models'][tag]['portals']
                          if r.get('which')==which],key=lambda r:r['invariant'])
            projected=_projected_portals(source,which,d)
            if d==2:
                row=_doublet_sector(projected,v5sector,tag,which,rng)
                doublet+=1
            elif d==3:
                row=_triplet_sector(projected,v5sector,tag,which,rng)
                triplet+=1
            else:
                portal_orientation_v6_require(len(projected)==1 and
                         _rel(projected[0],_identity(1))<TOL,
                         f'{tag}/S{which}: singlet identity changed')
                row={'sector':'singlet','model':tag,'which':which,
                     'rgbeta_from_matchete_real_matrix':[[1.]],
                     'orientation_sign':'not_applicable'}
                singlet+=1
            worst=max(worst,row.get('max_relative_component_and_potential_residual',0.))
            sectors.append(row)
        models[tag]={'dimensions':[d1,d2,df],'sectors':sectors,
                     'matching_mass_basis_ready':v5['models'][tag][
                         'matchete_native_build_validation']['matching_mass_basis_ready']}
    portal_orientation_v6_require(set(models)==set(v5['models']) and (doublet,triplet,singlet)==(12,14,6),
             'Unexpected all-16 SU2 portal representation census')
    portal_orientation_v6_require(worst<TOL,'Large portal orientation reconstruction error')
    return {'format':FORMAT,'status':portal_orientation_v6_STATUS,
            'input_sha256':input_sha256,
            'native_fierz_witness':witness['status'],
            'doublet_sectors_Fierz_verified':doublet,
            'triplet_sectors_Pauli_algebra_conditional':triplet,
            'singlet_sectors':singlet,
            'original_matchete_portal_slots':58,
            'max_relative_component_and_potential_residual':worst,
            'models':models,
            'convention':{
                'doublet_Fierz':'sum_A tFund[A,i,j] tFund[A,k,l] = '
                                  '(delta[i,l]delta[k,j] - delta[i,j]delta[k,l]/2)/2',
                'Pauli_frame':'tH=(sigma1,sigma2,sigma3)/2, '
                              '[tR1,tR2]=i tR3, Tr[tR^a tR^b]=T(R)delta_ab',
                'triplet':'Matchete registered Cartesian CG axes; native RGBeta '
                          'S2 basis is abstract and has NOT been rotated into these axes'},
            'scope':{
                'native_RGBeta_doublet_Fierz_identity_verified':True,
                'doublet_relative_adjoint_sign_fixed_in_common_fundamental_axes':True,
                'triplet_sign_fixed_only_in_explicit_Pauli_Matchete_frame':True,
                'native_RGBeta_triplet_intertwiner_certified':False,
                'physical_complete_scalar_coupling_dictionary_certified':False,
                'BCminus1_mixed_scalar_mass_diagonalization_done':False,
                'fermion_GammaCC_to_Weyl_normalization_certified':False,
                'physical_Wilson_background_certified':False,
            }}


def portal_orientation_v6_audit_from_paths(mat_path:Path,rgb_path:Path,v5_path:Path,
                     fierz_path:Path,root:Path)->dict:
    mat=_read(mat_path);rgb=_read(rgb_path);v5=_read(v5_path)
    witness=_read(fierz_path)
    evidence={
        'matchete':_sha(mat_path),'rgbeta':_sha(rgb_path),
        'v5_audit':_sha(v5_path),'native_fierz':_sha(fierz_path)}
    # Revalidate all source hashes, built-model statuses and the v5 tensor
    # identities independently; no trust in a stale/edited v5 JSON.
    fresh=audit_from_paths_v5(mat_path,rgb_path,root)
    portal_orientation_v6_require(_rel(fresh['max_relative_tensor_and_potential_residual'],
                  v5.get('max_relative_tensor_and_potential_residual',-1))<TOL,
             'Previous v5 audit residual is inconsistent')
    portal_orientation_v6_require(fresh['models_requiring_mixed_scalar_mass_diagonalization']==
             v5.get('models_requiring_mixed_scalar_mass_diagonalization'),
             'Previous v5 mixed-mass inventory is inconsistent')
    for model,entry in fresh['models'].items():
        portal_orientation_v6_require(model in v5.get('models',{}),'Previous v5 model missing')
        for a,b in zip(entry['sectors'],v5['models'][model]['sectors']):
            portal_orientation_v6_require(_rel(np.asarray(a['candidate_rgbeta_from_native_matchete_real_matrix']),
                          np.asarray(b['candidate_rgbeta_from_native_matchete_real_matrix']))<TOL,
                     f'Previous v5 coefficients edited for {model}')
    return portal_orientation_v6_audit(mat,rgb,v5,witness,root,input_sha256=evidence)


def audit_from_paths_v5(mat_path:Path,rgb_path:Path,root:Path)->dict:
    return v5_audit_from_paths(mat_path,rgb_path,root)


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('portal_tensor_audit',)
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.wilson.portal_projector_geometry <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'portal_tensor_audit':
        raise SystemExit(portal_tensor_audit_main())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
