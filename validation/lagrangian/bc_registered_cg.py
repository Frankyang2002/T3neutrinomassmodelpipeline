"""Independent validation calculations: bc registered cg.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations
import sys as _v59_sys

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from hashlib import sha256
from pathlib import Path
import json
import re
import numpy as np
import sympy as sp
from validation.rge.VerifyT3BCSU2Basis import native_tensors
from validation.rge.VerifyT3BCSU2Basis import load_basis
from validation.rge.VerifyT3BCSU2Basis import rotate_tensor

# AuditT3BC110101MassBasisMap reference
auditt3bc110101_mass_basis_map_ROOT = Path(__file__).resolve().parents[2]
auditt3bc110101_mass_basis_map_NATIVE = auditt3bc110101_mass_basis_map_ROOT / 'output/general_t3_stage22/matchete_tensors.json'
auditt3bc110101_mass_basis_map_RGB_NATIVE = auditt3bc110101_mass_basis_map_ROOT / 'output/general_t3_stage22/rgbeta_native_invariants.json'
auditt3bc110101_mass_basis_map_RGB_LIVE = auditt3bc110101_mass_basis_map_ROOT / 'output/general_t3_stage22/stage22_110101_wolfram_native_covariance.json'
MASS_BASIS = auditt3bc110101_mass_basis_map_ROOT / 'output/general_t3_mass_basis'
OUTPUT = auditt3bc110101_mass_basis_map_ROOT / 'output/audits/t3_bc_110101_mass_basis_map'
auditt3bc110101_mass_basis_map_MODELS = ('B_-1', 'C_-1')
auditt3bc110101_mass_basis_map_MAT = ('lambdaT3ExtraQ110101I1', 'lambdaT3ExtraQ110101I2')
RGB = ('lambdaT3GeneralQ110101I1', 'lambdaHHdagS1barS2barCross')
SPECIES = ('H', 'Hdag', 'S1dag', 'S2dag')
EXPR = (
    'del[SU2L[fund],t3i1,t3i4]*eps[SU2L[fund],t3i2,t3i3]',
    'del[SU2L[fund],t3i1,t3i3]*eps[SU2L[fund],t3i2,t3i4]',
)


def auditt3bc110101_mass_basis_map_require(ok: bool, msg: str) -> None:
    if not ok:
        raise ValueError('B/C live RGBeta-Matchete 110101 mass-basis map: ' + msg)


def auditt3bc110101_mass_basis_map_load(path: Path) -> dict:
    auditt3bc110101_mass_basis_map_require(path.is_file(), 'missing source ' + str(path))
    data = json.loads(path.read_text(encoding='utf-8-sig'))
    auditt3bc110101_mass_basis_map_require(isinstance(data, dict), 'JSON object required: '+str(path))
    return data


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def auditt3bc110101_mass_basis_map_exact_number(raw: str) -> sp.Expr:
    auditt3bc110101_mass_basis_map_require(isinstance(raw,str) and re.fullmatch(r'[0-9+\-*/^()\[\]Sqrt\s]+',raw) is not None,
            'not a restricted native exact component: '+repr(raw))
    s=raw.replace('Sqrt[','sqrt(').replace(']',')').replace('^','**')
    x=sp.sympify(s,locals={'sqrt':sp.sqrt})
    auditt3bc110101_mass_basis_map_require(not x.free_symbols and x.is_finite is True,
            'not an exact finite numeric component')
    return sp.simplify(x)


def source_tensor(i: int) -> np.ndarray:
    """Independently evaluate the two exact live del-epsilon expressions.

    Component convention: delta_ij, eps_01=+1, eps_10=-1.
    The expressions and field order must also match the live Wolfram export.
    """
    delta=np.eye(2,dtype=int)
    eps=np.array([[0,1],[-1,0]],dtype=int)
    t=np.zeros((2,)*4,dtype=int)
    for a in range(2):
        for b in range(2):
            for c in range(2):
                for d in range(2):
                    t[a,b,c,d]=(delta[a,d]*eps[b,c] if i==0
                                  else delta[a,c]*eps[b,d])
    return t


def auditt3bc110101_mass_basis_map_check_live(live: dict, invariants: dict, model: str) -> tuple[np.ndarray,np.ndarray]:
    auditt3bc110101_mass_basis_map_require(live.get('format')=='stage22-live-rgbeta-su2-covariance-v1' and
            live.get('status')=='NativeWolframSourceCovarianceDiagnosticNotPhysicalCouplingCertificate' and
            live.get('potential_prefactors_verified') is False and
            live.get('physical_coupling_mapping_certified') is False and
            set(live.get('models',{}))==set(auditt3bc110101_mass_basis_map_MODELS),
            'live native RGBeta covariance evidence has changed or claims physical certification')
    auditt3bc110101_mass_basis_map_require(invariants.get('format')=='stage22-native-rgbeta-invariants-v1' and
            invariants.get('source')=='RGBetaRegisteredQuarticInvariantFunctions' and
            invariants.get('native_potential_prefactors_verified') is False and
            invariants.get('native_invariant_component_alignment_verified') is False,
            'saved RGBeta registered-invariant provenance or certification changed')
    row=live['models'][model]
    auditt3bc110101_mass_basis_map_require(row.get('native_registered_symbols')==list(RGB),
            model+': unexpected native RGBeta couplings')
    observed=row.get('native_expression_inputform')
    auditt3bc110101_mass_basis_map_require(isinstance(observed,list) and len(observed)==2 and
            [''.join(x.split()) for x in observed]==list(EXPR),
            model+': live registered invariant expression changed')
    nat=invariants.get('models',{}).get(model,{}).get('invariants',[])
    auditt3bc110101_mass_basis_map_require(isinstance(nat,list),'missing native registered RGBeta invariants')
    pair={r['symbol']:r for r in nat if r.get('symbol') in RGB}
    auditt3bc110101_mass_basis_map_require(set(pair)==set(RGB) and len(pair)==2,model+': missing or duplicate native entries')
    result=[]
    for i,name in enumerate(RGB):
        ref=pair[name]
        auditt3bc110101_mass_basis_map_require(ref.get('native_fields_inputform')=='{H, Bar[H], Bar[S1], Bar[S2]}' and
                ''.join(ref.get('native_invariant_expression_inputform','').split())==EXPR[i] and
                ''.join(ref.get('native_coupling_function_inputform','').split())==
                    f'6*Matrix[{name}][##1]&' and
                ref.get('component_tensor_exported') is False and
                ref.get('verified_potential_prefactor') is None,
                model+'/'+name+': changed native expression/potential metadata')
        audit=row.get('native_covariance_audits',[])
        auditt3bc110101_mass_basis_map_require(len(audit)==2 and audit[i].get('su2_covariant') is True and
                audit[i].get('nonzero_residual_components_by_generator')==[0,0,0],
                model+'/'+name+': native SU2 covariance failed')
        tensor=source_tensor(i)
        auditt3bc110101_mass_basis_map_require(audit[i].get('component_tensor_flat_inputform')==
                [str(int(z)) for z in tensor.ravel()],
                model+'/'+name+': exported live RGBeta components differ from del-epsilon identity')
        result.append(tensor.astype(complex))
    return result[0],result[1]


def auditt3bc110101_mass_basis_map_original_matchete_records(native: dict, model: str) -> tuple[list[str],list[str]]:
    """The exact unrounded InputForm values from native Matchete export."""
    records=native.get('models',{}).get(model,{}).get('tensors',[])
    auditt3bc110101_mass_basis_map_require(isinstance(records,list),'missing Matchete native tensor records')
    rec={r['symbol']:r for r in records if r.get('symbol') in auditt3bc110101_mass_basis_map_MAT}
    auditt3bc110101_mass_basis_map_require(set(rec)==set(auditt3bc110101_mass_basis_map_MAT) and len(rec)==2,'missing Matchete 110101 doublet pair')
    out=[]
    for name in auditt3bc110101_mass_basis_map_MAT:
        row=rec[name]
        auditt3bc110101_mass_basis_map_require(tuple(row.get('species',[]))==SPECIES and
                row.get('dimensions')==[2]*4 and
                row.get('potential_prefactor')=='1' and
                len(row.get('components',[]))==16,
                model+'/'+name+': invalid native Matchete tensor contract')
        for value in row['components']:
            auditt3bc110101_mass_basis_map_exact_number(value)
        out.append(list(row['components']))
    return out[0],out[1]


def auditt3bc110101_mass_basis_map_exact_map(native:dict, model:str, rgb_tensors:tuple[np.ndarray,np.ndarray]) -> sp.Matrix:
    """Find A such that R_i = sum_j M_j A[j,i] with unrounded native inputs.

    Exact SymPy expressions are parsed DIRECTLY from saved Matchete InputForm
    strings. No numerical inference, nsimplify, or tolerance establishes the
    tensor-basis map. Numeric rotation tests happen only after this proof.
    """
    records=auditt3bc110101_mass_basis_map_original_matchete_records(native,model)
    M=sp.Matrix.hstack(*[sp.Matrix([auditt3bc110101_mass_basis_map_exact_number(x) for x in row])
                           for row in records])
    auditt3bc110101_mass_basis_map_require(all(np.max(np.abs(np.imag(t))) < 1e-14 and
                np.max(np.abs(np.real(t)-np.rint(np.real(t)))) < 1e-14
                for t in rgb_tensors),
            'native RGBeta components must be exact integers')
    R=sp.Matrix.hstack(*[sp.Matrix([sp.Integer(int(np.real(x))) for x in np.ravel(t)])
                           for t in rgb_tensors])
    auditt3bc110101_mass_basis_map_require(M.rank()==2 and R.rank()==2,'expected two independent tensors in each basis')
    A=(M.T*M).inv()*M.T*R
    auditt3bc110101_mass_basis_map_require(all(sp.simplify(z)==0 for z in M*A-R),
            'RGBeta native invariant not exactly in Matchete tensor span')
    auditt3bc110101_mass_basis_map_require(sp.simplify(A.det())!=0,'noninvertible native contraction map')
    return A.applyfunc(sp.simplify)


def original_matchete_exact(native: dict, model: str) -> tuple[np.ndarray,np.ndarray]:
    records=auditt3bc110101_mass_basis_map_original_matchete_records(native,model)
    return tuple(np.asarray([complex(sp.N(auditt3bc110101_mass_basis_map_exact_number(x),35)) for x in row],
                            dtype=complex).reshape((2,)*4) for row in records)


def compare_rotations(mat:tuple[np.ndarray,np.ndarray], rgb:tuple[np.ndarray,np.ndarray],
                      A:sp.Matrix, U:np.ndarray, trials:int=12) -> dict:
    """Independently rotate M and R; compare every transformed component."""
    mm=[rotate_tensor(t,SPECIES,U) for t in mat]
    rr=[rotate_tensor(t,SPECIES,U) for t in rgb]
    auditt3bc110101_mass_basis_map_require(all(set(t)==set(mm[0]) for t in mm+rr),
            'native rotations produce inconsistent mass-eigenstate field terms')
    max_component=0.
    numeric=np.asarray([[complex(sp.N(A[i,j],35)) for j in range(2)] for i in range(2)])
    for j in range(2):
        for fields,actual in rr[j].items():
            expected=sum(numeric[i,j]*mm[i][fields] for i in range(2))
            error=np.max(abs(actual-expected))/max(1.,np.max(abs(actual)),np.max(abs(expected)))
            max_component=max(max_component,float(error))
    auditt3bc110101_mass_basis_map_require(max_component < 2e-12,'rotated native RGBeta and Matchete tensors fail exact geometry')
    rng=np.random.default_rng(2201)
    max_polynomial=0.
    for _ in range(trials):
        random=lambda: rng.normal(size=2)+1j*rng.normal(size=2)
        h,x,y=random(),random(),random()
        s1=U[0,0]*x+U[0,1]*y
        tilde=U[1,0]*x+U[1,1]*y
        eps=np.array([[0,1],[-1,0]])
        s2=-eps@tilde.conjugate()
        old={'H':h,'Hdag':h.conjugate(),'S1dag':s1.conjugate(),'S2dag':s2.conjugate()}
        new={'H':h,'Hdag':h.conjugate(),'X':x,'Xdag':x.conjugate(),
             'Y':y,'Ydag':y.conjugate()}
        for j in range(2):
            pre=np.einsum('abcd,a,b,c,d->',rgb[j],*(old[f] for f in SPECIES))
            post=sum(np.einsum('abcd,a,b,c,d->',t,*(new[f] for f in fields))
                     for fields,t in rr[j].items())
            err=abs(pre-post)/max(1.,abs(pre),abs(post))
            max_polynomial=max(max_polynomial,float(err))
    auditt3bc110101_mass_basis_map_require(max_polynomial<2e-12,'native RGBeta polynomial not conserved by mass rotation')
    return {'mass_basis_rotated_component_max_relative_error':max_component,
            'rgbeta_original_vs_rotated_polynomial_max_relative_error':max_polynomial,
            'mass_basis_monomial_terms_per_rgbeta_invariant':len(rr[0]),
            'exact_mass_basis_tensor_map_verified':True}


def run_one(model: str, *, mat_source:dict, live:dict, inv:dict,
            mass_root:Path=MASS_BASIS) -> dict:
    auditt3bc110101_mass_basis_map_require(model in auditt3bc110101_mass_basis_map_MODELS,'unsupported model')
    native=native_tensors(mat_source,model)
    auditt3bc110101_mass_basis_map_require(set(auditt3bc110101_mass_basis_map_MAT)<=set(native),'Matchete source missing independent 110101 basis')
    mat=original_matchete_exact(mat_source,model)
    rgb=auditt3bc110101_mass_basis_map_check_live(live,inv,model)
    A=auditt3bc110101_mass_basis_map_exact_map(mat_source,model,rgb)
    expected=sp.Matrix([[sp.Rational(1,2),sp.Integer(1)],[-sp.sqrt(3)/2,sp.Integer(0)]])
    auditt3bc110101_mass_basis_map_require(all(sp.simplify(z)==0 for z in A-expected),
            model+': source-native exact 110101 map changed; inspect field convention')
    tag=model.replace('-','m')
    basis=load_basis(mass_root/f'{tag}_final_mass_basis.json',model)
    result=compare_rotations(mat,rgb,A,basis.U)
    return {'model':model,'status':'Native110101TensorMapMassBasisChecked',
            'native_matchete_symbols':list(auditt3bc110101_mass_basis_map_MAT),
            'native_rgbeta_symbols':list(RGB),
            'rgbeta_in_matchete_exact_columns':[[str(A[i,j]) for j in range(2)] for i in range(2)],
            'basis_convention':'H U, Bar[H/S1/S2] conjugate(U), epsilon_12=+1',
            'scalar_mass_squared_eigenvalues_gev2':basis.eigenvalues_sq.tolist(),
            **result,
            'verified_native_rgbeta_coupling_prefactors':False,
            'verified_native_rgbeta_matchete_lagrangian_sign':False,
            'physical_coupling_basis_map_certified':False,
            'full_mass_eigenstate_Matchete_matching_performed':False,
            'sequential_EFT_matching_performed':False}


def auditt3bc110101_mass_basis_map_main(argv:list[str]|None=None) -> int:
    p=argparse.ArgumentParser(description='Source-native B/C(-1) two-contraction 110101 tensor map in mass basis.\n\nUses live Wolfram RGBeta SU(2) covariance evidence, saved Matchete native\ncomponents and the existing B/C scalar basis. Resolves the *tensor geometry*\nonly. No RGBeta potential prefactor, Lagrangian sign, Yukawa map, or Matchete\none-loop physical matching is certified.\n\npython -u -X utf8 -m validation.lagrangian.bc_registered_cg AuditT3BC110101MassBasisMap --all --run-id bc_110101_map_v1\n')
    s=p.add_mutually_exclusive_group(required=True)
    s.add_argument('--all',action='store_true')
    s.add_argument('--model',choices=auditt3bc110101_mass_basis_map_MODELS)
    p.add_argument('--run-id',required=True)
    p.add_argument('--output-root',type=Path,default=OUTPUT)
    args=p.parse_args(argv)
    auditt3bc110101_mass_basis_map_require(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,63}',args.run_id) is not None,
            'unsafe --run-id')
    src=(auditt3bc110101_mass_basis_map_NATIVE,auditt3bc110101_mass_basis_map_RGB_NATIVE,auditt3bc110101_mass_basis_map_RGB_LIVE)
    for path in src:auditt3bc110101_mass_basis_map_require(path.is_file(),'missing source '+str(path))
    data=[auditt3bc110101_mass_basis_map_load(path) for path in src]
    folder=args.output_root/args.run_id
    auditt3bc110101_mass_basis_map_require(not folder.exists(),'output already exists: choose a new --run-id')
    folder.mkdir(parents=True)
    rows=[];errors=[]
    for model in auditt3bc110101_mass_basis_map_MODELS if args.all else (args.model,):
        try:
            result=run_one(model,mat_source=data[0],inv=data[1],live=data[2])
            tag=model.replace('-','m')
            result['source_sha256']={str(f.relative_to(auditt3bc110101_mass_basis_map_ROOT)):digest(f) for f in src}
            result['mass_basis_report_sha256']=digest(MASS_BASIS/f'{tag}_final_mass_basis.json')
            (folder/f'{tag}.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
            rows.append({'model':model,'status':result['status'],
                        'map':result['rgbeta_in_matchete_exact_columns'],
                        'rotated_component_residual':result['mass_basis_rotated_component_max_relative_error'],
                        'rotated_polynomial_residual':result['rgbeta_original_vs_rotated_polynomial_max_relative_error']})
            print(model+': exact 110101 rank-2 map checked; mass-basis residual=',
                  f'{result["mass_basis_rotated_component_max_relative_error"]:.3e}',flush=True)
        except (ValueError,KeyError,TypeError,OSError,RuntimeError) as e:
            errors.append({'model':model,'error':f'{type(e).__name__}: {e}'})
            print(model+': BLOCKED '+str(e),flush=True)
    summary={'format':'t3-bc-native-110101-mass-basis-tensor-map-v1',
             'status':'NativeTensorGeometryChecked' if not errors else 'IncompleteOrFailed',
             'models_requested':2 if args.all else 1,
             'models_passed':len(rows),'results':rows,'errors':errors,
             'source_files_sha256':{str(f.relative_to(auditt3bc110101_mass_basis_map_ROOT)):digest(f) for f in src},
             'physical_coupling_mapping_certified':False,
             'sequential_EFT_matching_performed':False}
    (folder/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('Summary:',folder/'summary.json',flush=True)
    return 2 if errors else 0

# VerifyT3BCMatchete110101RegisteredCG reference
verifyt3bc_matchete110101_registeredcg_MODELS = auditt3bc110101_mass_basis_map_MODELS
verifyt3bc_matchete110101_registeredcg_MAT = auditt3bc110101_mass_basis_map_MAT
verifyt3bc_matchete110101_registeredcg_NATIVE = auditt3bc110101_mass_basis_map_NATIVE
verifyt3bc_matchete110101_registeredcg_RGB_NATIVE = auditt3bc110101_mass_basis_map_RGB_NATIVE
verifyt3bc_matchete110101_registeredcg_RGB_LIVE = auditt3bc110101_mass_basis_map_RGB_LIVE
verifyt3bc_matchete110101_registeredcg_ROOT = auditt3bc110101_mass_basis_map_ROOT
verifyt3bc_matchete110101_registeredcg_check_live = auditt3bc110101_mass_basis_map_check_live
verifyt3bc_matchete110101_registeredcg_exact_map = auditt3bc110101_mass_basis_map_exact_map
verifyt3bc_matchete110101_registeredcg_exact_number = auditt3bc110101_mass_basis_map_exact_number
verifyt3bc_matchete110101_registeredcg_load = auditt3bc110101_mass_basis_map_load
verifyt3bc_matchete110101_registeredcg_original_matchete_records = auditt3bc110101_mass_basis_map_original_matchete_records




FORMAT = 't3-bc-live-matchete-110101-registered-cg-v1'
STATUS = 'LiveRegisteredCGExtractionPendingIndependentComparison'
SOURCE = 'installed Matchete GetCGTensor called after T3ExtendedBuildExtraQuarticCandidates'
CG_NAMES = ('T3ExtraCGQ110101I1', 'T3ExtraCGQ110101I2')
MAT_LIVE = verifyt3bc_matchete110101_registeredcg_ROOT / 'output/audits/t3_bc_matchete_action/matchete_110101_v2.json'
RGB_LIVE_LAM = verifyt3bc_matchete110101_registeredcg_ROOT / 'output/audits/t3_bc_native_lam/native_lam_coeff_v4.json'
BRIDGE = verifyt3bc_matchete110101_registeredcg_ROOT / 'output/audits/t3_bc_110101_live_action_bridge/bc_live_action_bridge_v1/summary.json'
MAT_SOURCE = verifyt3bc_matchete110101_registeredcg_ROOT / 'Lagrangian/interactions/ScalarPotential.wl'
OUT = verifyt3bc_matchete110101_registeredcg_ROOT / 'output/audits/t3_bc_matchete_registered_cg'


def verifyt3bc_matchete110101_registeredcg_require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError('B/C live Matchete registered CG audit: ' + message)


hash_bytes = digest


def validate_probe(doc: dict) -> dict:
    verifyt3bc_matchete110101_registeredcg_require(isinstance(doc, dict) and doc.get('format') == FORMAT and
            doc.get('status') == STATUS and doc.get('source') == SOURCE,
            'unexpected native Matchete CG probe format/status/source')
    for key in ('source_basis_tensors_substituted',
                'direct_live_cross_tool_action_identity_verified',
                'physical_coupling_mapping_certified',
                'mass_basis_matching_certified', 'sequential_eft_matching_certified',
                'production_modified'):
        verifyt3bc_matchete110101_registeredcg_require(doc.get(key) is False, 'unwarranted probe claim: ' + key)
    models = doc.get('models')
    verifyt3bc_matchete110101_registeredcg_require(isinstance(models, dict) and set(models) == set(verifyt3bc_matchete110101_registeredcg_MODELS),
            'expected B_-1 and C_-1')
    for model in verifyt3bc_matchete110101_registeredcg_MODELS:
        row = models[model]
        verifyt3bc_matchete110101_registeredcg_require(isinstance(row, dict) and row.get('model') == model and
                row.get('status') == 'LiveRegisteredMatcheteCGComponentsCaptured' and
                row.get('extra_quartic_inventory') == 7 and
                row.get('registered_cg_components_extracted') == 32,
                model + ': blocked or incomplete registered CG extraction')
        for key in ('live_registered_cg_components_verified',
                    'direct_live_cross_tool_action_identity_verified',
                    'physical_matching_certified'):
            verifyt3bc_matchete110101_registeredcg_require(row.get(key) is False, model + ': unwarranted CG claim ' + key)
        rows = row.get('registered_tensors')
        verifyt3bc_matchete110101_registeredcg_require(isinstance(rows, list) and len(rows) == 2,
                model + ': expected two registered CG tensors')
        for i, record in enumerate(rows):
            verifyt3bc_matchete110101_registeredcg_require(isinstance(record, dict) and
                    record.get('symbol') == CG_NAMES[i] and
                    record.get('matchete_coupling') == verifyt3bc_matchete110101_registeredcg_MAT[i] and
                    record.get('term_name') == f'T3ExtraQ_1_1_0_1_0_1_{i+1}' and
                    record.get('cg_present_in_native_plus_hc_interaction') is True and
                    record.get('tensor_accessor') == 'Matchete`GetCGTensor' and
                    record.get('dimensions') == [2, 2, 2, 2] and
                    record.get('component_count') == 16 and
                    isinstance(record.get('components'), list) and
                    len(record['components']) == 16,
                    model + f': invalid registered CG {i+1} metadata')
            verifyt3bc_matchete110101_registeredcg_require(record.get('returned_head') in ('List', 'SparseArray'),
                    model + ': unexpected tensor return head')
            for value in record['components']:
                verifyt3bc_matchete110101_registeredcg_exact_number(value)
    return models


def verify_bridge(doc: dict, source_paths: dict) -> None:
    verifyt3bc_matchete110101_registeredcg_require(doc.get('format') == 't3-bc-live-evidence-gated-110101-action-identity-v1' and
            doc.get('status') == 'ExactExportedComponentActionIdentityWithSeparateLiveGates' and
            doc.get('total_direct_and_hc_coefficients_checked') == 128 and
            doc.get('live_matchete_interactions_checked') == 4 and
            doc.get('live_rgbeta_lam_coefficients_checked') == 128 and
            doc.get('direct_live_matchete_cg_component_equality_verified') is False and
            doc.get('physical_coupling_mapping_certified') is False,
            'previous exported action bridge is missing or not approved')
    rows = doc.get('models')
    verifyt3bc_matchete110101_registeredcg_require(isinstance(rows, list) and len(rows) == 2 and
            [r.get('model') for r in rows] == list(verifyt3bc_matchete110101_registeredcg_MODELS) and
            all(r.get('exact_action_identity_in_exported_su2_component_basis') is True and
                r.get('matchete_live_cg_numerical_components_independently_extracted') is False
                for r in rows),
            'previous bridge did not establish exact exported component identity')
    source_hashes = doc.get('source_sha256')
    verifyt3bc_matchete110101_registeredcg_require(isinstance(source_hashes, dict), 'previous bridge input hashes missing')
    for label, path in source_paths.items():
        verifyt3bc_matchete110101_registeredcg_require(source_hashes.get(str(path.resolve())) == hash_bytes(path),
                'stale previous bridge source ' + label)


def compare_one(model: str, probe: dict, native: dict, invariants: dict,
                covariance: dict) -> dict:
    from validation.lagrangian.bc_registered_cg import exact_action_identity
    reference = verifyt3bc_matchete110101_registeredcg_original_matchete_records(native, model)
    actual = probe[model]['registered_tensors']
    m_columns = []
    for i, record in enumerate(actual):
        observed = [verifyt3bc_matchete110101_registeredcg_exact_number(z) for z in record['components']]
        expected = [verifyt3bc_matchete110101_registeredcg_exact_number(z) for z in reference[i]]
        residuals = [sp.simplify(a-b) for a,b in zip(observed,expected)]
        verifyt3bc_matchete110101_registeredcg_require(all(x == 0 for x in residuals),
                model + '/' + CG_NAMES[i] + ': live registered CG differs from Stage22 native tensor')
        m_columns.append(sp.Matrix(observed))
    M = sp.Matrix.hstack(*m_columns)
    rgb_tensors = verifyt3bc_matchete110101_registeredcg_check_live(covariance, invariants, model)
    A = verifyt3bc_matchete110101_registeredcg_exact_map(native, model, rgb_tensors)
    R = sp.Matrix.hstack(*(
        sp.Matrix([sp.Integer(int(round(float(np.real(z))))) for z in t.flat])
        for t in rgb_tensors
    ))
    action = exact_action_identity(M, R, A)
    verifyt3bc_matchete110101_registeredcg_require(action['exact_nonzero_component_residuals'] == 0 and
            action['incorrect_sign_rejected'] is True and
            action['spurious_extra_quarter_rejected'] is True,
            model + ': action coefficients/control check failed')
    return {
        'model': model,
        'status': 'ExactLiveMatcheteRegisteredCGAndRGBetaExportedInvariantIdentity',
        'live_matchete_registered_tensors_checked': 2,
        'live_registered_components_equal_native_stage22_exact': 32,
        'live_matchete_registered_cg_direct_and_hc_coefficients_checked': 64,
        'exact_registered_component_disagreements': 0,
        'signed_cross_tool_component_identity_verified': True,
        'live_matchete_registered_cg_extraction_passed': True,
        'native_rgbeta_lam_previously_verified': True,
        'matchete_live_interaction_validation_previously_verified': True,
        'direct_live_matchete_action_subtraction_performed': False,
        'mass_basis_matching_certified': False,
        'sequential_eft_matching_certified': False,
        'physical_coupling_mapping_certified': False,
        **action,
    }


def run(probe_path: Path, mat_live_path: Path, rgb_lam_path: Path,
        bridge_path: Path, native_path: Path, invariant_path: Path,
        covariance_path: Path, mat_source_path: Path) -> dict:
    from validation.lagrangian.bc_registered_cg import verify_source as verify_matchete_source
    from validation.lagrangian.bc_registered_cg import verifyt3bc_matchete110101_action_verify as verify_matchete
    from validation.lagrangian.bc_registered_cg import verifyt3bc_native_lam110101_coefficients_verify as verify_lam
    inputs = {'probe': probe_path,'mat_live': mat_live_path,
              'rgb_lam': rgb_lam_path,'bridge': bridge_path,
              'native':native_path,'invariants': invariant_path,
              'covariance':covariance_path,'mat_source':mat_source_path}
    for name, path in inputs.items():
        verifyt3bc_matchete110101_registeredcg_require(path.is_file(), 'missing input ' + name + ': ' + str(path))
    verify_matchete_source(mat_source_path)
    vm = verify_matchete(verifyt3bc_matchete110101_registeredcg_load(mat_live_path))
    vr = verify_lam(verifyt3bc_matchete110101_registeredcg_load(rgb_lam_path))
    verifyt3bc_matchete110101_registeredcg_require(vm['matchete_native_terms_validated'] == 4 and
            vm['matchete_combined_checks_passed'] == 2 and
            vr['total_components_checked'] == 128,
            'live Matchete or RGBeta prerequisite gate failed')
    bridge_sources = {k: inputs[k] for k in
                      ('mat_live','rgb_lam','native','invariants','covariance','mat_source')}
    verify_bridge(verifyt3bc_matchete110101_registeredcg_load(bridge_path), bridge_sources)
    probe = validate_probe(verifyt3bc_matchete110101_registeredcg_load(probe_path))
    native, invariants, covariance = (verifyt3bc_matchete110101_registeredcg_load(inputs[x]) for x in
                                    ('native','invariants','covariance'))
    rows = [compare_one(model, probe, native, invariants, covariance)
            for model in verifyt3bc_matchete110101_registeredcg_MODELS]
    return {
        'format': 't3-bc-live-registered-cg-110101-cross-tool-identity-v1',
        'status': 'LiveMatcheteRegisteredCGExactWithGatedRGBetaIdentityNoEFTMatching',
        'input_sha256': {name: hash_bytes(path) for name,path in inputs.items()},
        'models': rows,
        'live_registered_cg_tensors_checked': 4,
        'live_registered_matchete_components_compared': 64,
        'signed_direct_and_conjugate_coefficients_compared': 128,
        'live_matchete_registered_cg_component_identity_verified': True,
        'cross_tool_signed_component_identity_verified_in_exported_su2_basis': True,
        'direct_live_matchete_action_subtraction_performed': False,
        'mass_basis_matching_certified': False,
        'sequential_eft_matching_certified': False,
        'physical_coupling_mapping_certified': False,
        'production_modified': False,
    }


def verifyt3bc_matchete110101_registeredcg_main() -> int:
    p = argparse.ArgumentParser(description='Compare *registered* live Matchete B/C 110101 CG components to Stage22.\n\nThis completes the missing live-CG component gate after the separately\nverified Matchete action and RGBeta Lam reports.  It verifies exact component\nidentity and the signed L_M=-V_RGBeta polynomial in the same exported SU(2)\ncomponent basis, not physical mass-basis EFT matching or a live action\nsubtraction in one combined Mathematica session.\n\nRun from the repository root:\n python -u -X utf8 -m validation.lagrangian.bc_registered_cg VerifyT3BCMatchete110101RegisteredCG   --input output/audits/t3_bc_matchete_registered_cg/live_registered_cg_v1.json   --run-id bc_live_registered_cg_v1\n')
    p.add_argument('--input', type=Path, required=True)
    p.add_argument('--matchete-live', type=Path, default=MAT_LIVE)
    p.add_argument('--rgbeta-live', type=Path, default=RGB_LIVE_LAM)
    p.add_argument('--bridge', type=Path, default=BRIDGE)
    p.add_argument('--matchete-native', type=Path, default=verifyt3bc_matchete110101_registeredcg_NATIVE)
    p.add_argument('--rgbeta-invariants', type=Path, default=verifyt3bc_matchete110101_registeredcg_RGB_NATIVE)
    p.add_argument('--rgbeta-covariance', type=Path, default=verifyt3bc_matchete110101_registeredcg_RGB_LIVE)
    p.add_argument('--matchete-source', type=Path, default=MAT_SOURCE)
    p.add_argument('--run-id', required=True)
    p.add_argument('--output-root', type=Path, default=OUT)
    args = p.parse_args()
    verifyt3bc_matchete110101_registeredcg_require(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,63}', args.run_id) is not None,
            'invalid run ID')
    output = args.output_root / args.run_id / 'summary.json'
    verifyt3bc_matchete110101_registeredcg_require(not output.exists(), 'refusing to overwrite ' + str(output))
    result = run(args.input, args.matchete_live, args.rgbeta_live,
                 args.bridge, args.matchete_native, args.rgbeta_invariants,
                 args.rgbeta_covariance, args.matchete_source)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    for row in result['models']:
        print(f"{row['model']}: registered Matchete CG components 32/32 exact; "
              'signed direct+h.c. coefficients 64/64')
    print('Direct live Matchete action subtraction and physical EFT matching: NOT CERTIFIED')
    print('Summary:',output)
    return 0


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('AuditT3BC110101MassBasisMap', 'VerifyT3BCMatchete110101RegisteredCG')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.lagrangian.bc_registered_cg <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'AuditT3BC110101MassBasisMap':
        raise SystemExit(auditt3bc110101_mass_basis_map_main())
    elif check == 'VerifyT3BCMatchete110101RegisteredCG':
        raise SystemExit(verifyt3bc_matchete110101_registeredcg_main())
    return 0




# bc_native_action independent reference
bcnativeaction__doc = 'Independent validation calculations: bc native action.\n\nOriginal source-specific checks and their acceptance gates remain distinct.\n'

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any
from hashlib import sha256
import re
import sympy as sp
import numpy as np
auditt3bc_live110101_action_bridge_MODELS = auditt3bc110101_mass_basis_map_MODELS
MAT = auditt3bc110101_mass_basis_map_MAT

NATIVE = auditt3bc110101_mass_basis_map_NATIVE
RGB_NATIVE = auditt3bc110101_mass_basis_map_RGB_NATIVE
RGB_LIVE = auditt3bc110101_mass_basis_map_RGB_LIVE
ROOT = auditt3bc110101_mass_basis_map_ROOT
check_live = auditt3bc110101_mass_basis_map_check_live
exact_map = auditt3bc110101_mass_basis_map_exact_map
exact_number = auditt3bc110101_mass_basis_map_exact_number
load = auditt3bc110101_mass_basis_map_load
original_matchete_records = auditt3bc110101_mass_basis_map_original_matchete_records

# VerifyT3BCMatchete110101Action reference
verifyt3bc_matchete110101_action_MODELS = ('B_-1', 'C_-1')
verifyt3bc_matchete110101_action_FORMAT = 't3-bc-live-matchete-110101-action-terms-v1'
bcnativeaction__SOURCE = 'Matchete live T3ExtendedBuildExtraQuarticCandidates and CheckLagrangian'
EXPECTED = (
    ('T3ExtraQ_1_1_0_1_0_1_1', 'lambdaT3ExtraQ110101I1'),
    ('T3ExtraQ_1_1_0_1_0_1_2', 'lambdaT3ExtraQ110101I2'),
)
SOURCE_MARKERS = (
    '"Class" -> If[degree === 4, "ExtraQuartic", "ExtraQuadratic"]',
    '"Expression" -> PlusHc[contribution]',
    'contribution = coupling[] product If[cg === None, 1, CG[cg, labels]]',
)


def verifyt3bc_matchete110101_action_require(ok: bool, msg: str) -> None:
    if not ok:
        raise ValueError('Matchete B/C 110101 action evidence: ' + msg)


def verify_source(path: Path) -> None:
    raw = path.read_text(encoding='utf-8-sig')
    compact = ''.join(raw.split())
    for marker in SOURCE_MARKERS:
        verifyt3bc_matchete110101_action_require(''.join(marker.split()) in compact,
                'Matchete source-plus-h.c. convention changed: ' + marker)


def verifyt3bc_matchete110101_action_verify(doc: dict[str, Any]) -> dict[str, Any]:
    verifyt3bc_matchete110101_action_require(isinstance(doc, dict) and doc.get('format') == verifyt3bc_matchete110101_action_FORMAT, 'unexpected format')
    verifyt3bc_matchete110101_action_require(doc.get('status') == 'NativeMatcheteInteractionConstructionDiagnostic',
            'unexpected stage status')
    verifyt3bc_matchete110101_action_require(doc.get('source') == bcnativeaction__SOURCE, 'unexpected evidence source')
    for flag in ('matchete_scalar_off_diagonal_mass_included',
                 'cross_tool_action_equality_verified',
                 'physical_coupling_mapping_certified', 'physical_matching_certified'):
        verifyt3bc_matchete110101_action_require(doc.get(flag) is False, 'unexpected claim: ' + flag)
    models = doc.get('models')
    verifyt3bc_matchete110101_action_require(isinstance(models, dict) and set(models) == set(verifyt3bc_matchete110101_action_MODELS),
            'expected precisely B_-1 and C_-1')
    results = []
    for name in verifyt3bc_matchete110101_action_MODELS:
        rec = models[name]
        verifyt3bc_matchete110101_action_require(isinstance(rec, dict) and rec.get('model') == name,
                name + ': missing/incorrect model')
        verifyt3bc_matchete110101_action_require(rec.get('status') == 'LiveMatchete110101ActionTermsValidated' and
                rec.get('matchete_action_validated') is True and
                rec.get('native_model_built') is True,
                name + ': live Matchete action not validated')
        verifyt3bc_matchete110101_action_require(rec.get('scalar_extra_quartics_count') == 7 and
                rec.get('selected_110101_couplings_count') == 2 and
                rec.get('combined_check_lagrangian_passed') is True and
                rec.get('combined_check_lagrangian_return_inputform') == 'True',
                name + ': incomplete quartic inventory or failed combined check')
        for flag in ('cross_tool_action_equality_verified',
                     'physical_coupling_mapping_certified', 'physical_matching_certified'):
            verifyt3bc_matchete110101_action_require(rec.get(flag) is False, name + ': unexpected physical claim')
        verifyt3bc_matchete110101_action_require(rec.get('source_operator_uses_plus_hc') ==
                'verified separately from ScalarPotential.wl',
                name + ': undocumented plus-h.c. source')
        terms = rec.get('selected_terms')
        verifyt3bc_matchete110101_action_require(isinstance(terms, list) and len(terms) == 2,
                name + ': expected two native terms')
        for row, (term_name, coupling) in zip(terms, EXPECTED):
            verifyt3bc_matchete110101_action_require(isinstance(row, dict) and row.get('name') == term_name and
                    row.get('coupling') == coupling,
                    name + ': incorrect native coupling name')
            verifyt3bc_matchete110101_action_require(row.get('coupling_present_in_native_expression') is True and
                    row.get('check_lagrangian_passed') is True and
                    row.get('check_lagrangian_return_inputform') == 'True',
                    name + '/' + coupling + ': failed native single-term validation')
            expr = row.get('native_expression_inputform')
            verifyt3bc_matchete110101_action_require(isinstance(expr, str) and coupling in expr and len(expr) < 24001,
                    name + '/' + coupling + ': missing native expression')
        results.append({'model': name, 'validated_terms': 2,
                        'individual_checks_passed': 2, 'combined_check_passed': True})
    return {
        'format': 't3-bc-matchete-110101-action-term-verification-v1',
        'status': 'LiveMatchete110101ActionTermsVerifiedCrossToolEqualityPending',
        'results': results,
        'matchete_native_terms_validated': 4,
        'matchete_combined_checks_passed': 2,
        'cross_tool_action_equality_verified': False,
        'physical_coupling_mapping_certified': False,
        'physical_matching_certified': False,
    }


def verifyt3bc_matchete110101_action_main() -> int:
    ap = argparse.ArgumentParser(description='Fail-closed verifier for live Matchete B/C 110101 action-term evidence.\n\nThis verifies native term construction and CheckLagrangian in the original\nscalar basis. It does not compare Matchete with RGBeta or certify matching.\n')
    ap.add_argument('--input', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--matchete-source', type=Path,
                    default=Path('Lagrangian/interactions/ScalarPotential.wl'))
    args = ap.parse_args()
    verifyt3bc_matchete110101_action_require(args.input.is_file(), 'missing probe output: ' + str(args.input))
    verifyt3bc_matchete110101_action_require(not args.output.exists(), 'refusing to overwrite ' + str(args.output))
    verify_source(args.matchete_source)
    data = json.loads(args.input.read_text(encoding='utf-8-sig'))
    result = verifyt3bc_matchete110101_action_verify(data)
    result['input_file'] = args.input.as_posix()
    result['input_sha256'] = hashlib.sha256(args.input.read_bytes()).hexdigest()
    result['matchete_operator_source_sha256'] = hashlib.sha256(
        args.matchete_source.read_bytes()).hexdigest()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n',
                           encoding='utf-8')
    for row in result['results']:
        print(f"{row['model']}: live Matchete 110101 individual 2/2; combined CheckLagrangian=True")
    print('Cross-tool action/potential equality and physical matching: NOT CERTIFIED')
    print('Summary:', args.output)
    return 0

# VerifyT3BCNativeLam110101Coefficients reference
verifyt3bc_native_lam110101_coefficients_FORMAT = 't3-bc-native-rgbeta-lam-110101-component-coefficients-v1'
verifyt3bc_native_lam110101_coefficients_MODELS = ('B_-1', 'C_-1')
SYMBOLS = ('lambdaT3GeneralQ110101I1', 'lambdaHHdagS1barS2barCross')
bcnativeaction__STATUS = 'LiveLam110101SourceComponentCoefficientsPassed'


def verifyt3bc_native_lam110101_coefficients_require(test: bool, message: str) -> None:
    if not test:
        raise ValueError('Live RGBeta Lam source coefficient audit: ' + message)


def verifyt3bc_native_lam110101_coefficients_verify(document: dict[str, Any]) -> dict[str, Any]:
    verifyt3bc_native_lam110101_coefficients_require(isinstance(document, dict) and document.get('format') == verifyt3bc_native_lam110101_coefficients_FORMAT,
            'wrong source evidence format')
    verifyt3bc_native_lam110101_coefficients_require(document.get('status') == 'LiveLam110101SourceCoefficientComponentAudit',
            'wrong native stage status')
    verifyt3bc_native_lam110101_coefficients_require(document.get('source') == 'installed RGBeta`PackageScope`Lam',
            'not independent runtime Lam')
    for key in ('action_level_matchete_independently_evaluated',
                'physical_coupling_mapping_certified', 'physical_matching_certified'):
        verifyt3bc_native_lam110101_coefficients_require(document.get(key) is False, 'unexpected global certification: '+key)
    models = document.get('models')
    verifyt3bc_native_lam110101_coefficients_require(isinstance(models, dict) and set(models) == set(verifyt3bc_native_lam110101_coefficients_MODELS),
            'missing/extra B/C cases')
    rows = []
    for model in verifyt3bc_native_lam110101_coefficients_MODELS:
        row = models[model]
        verifyt3bc_native_lam110101_coefficients_require(isinstance(row,dict) and row.get('model')==model,model+': wrong model')
        verifyt3bc_native_lam110101_coefficients_require(row.get('status') == bcnativeaction__STATUS, model+': native source coefficient check failed')
        verifyt3bc_native_lam110101_coefficients_require(row.get('live_native_lam_called') is True and
                row.get('symbol') == 'RGBeta`PackageScope`Lam',
                model+': native package function not called')
        verifyt3bc_native_lam110101_coefficients_require(row.get('source_symbols') == list(SYMBOLS),
                model+': selected 110101 quartics changed')
        verifyt3bc_native_lam110101_coefficients_require(row.get('registered_complex_quartic_normalization') == '6*Matrix[...]' and
                row.get('unique_arrangements_per_coupling') == 24,
                model+': source normalization/arrangement discrepancy')
        verifyt3bc_native_lam110101_coefficients_require(row.get('expected_lam_over_registered_invariant') == '1/4',
                model+': wrong expected native coefficient')
        verifyt3bc_native_lam110101_coefficients_require(row.get('coefficient_extraction') ==
                'symbolic Coefficient on evaluated native Lam',
                model+': did not use native evaluated coupling coefficients')
        forms=row.get('native_evaluated_coupling_forms')
        verifyt3bc_native_lam110101_coefficients_require(isinstance(forms,list) and len(forms)==4,
                model+': four direct/conjugate coefficient forms required')
        expected_pairs={(orientation,symbol) for orientation in ('direct','conjugate')
                        for symbol in SYMBOLS}
        verifyt3bc_native_lam110101_coefficients_require({(x.get('orientation'),x.get('coupling')) for x in forms
                 if isinstance(x,dict)} == expected_pairs,
                model+': incomplete extracted form inventory')
        verifyt3bc_native_lam110101_coefficients_require(all(isinstance(x,dict) and isinstance(x.get('evaluated_coupling_form'),str)
                    and x['evaluated_coupling_form'] for x in forms),
                model+': missing native coefficient form')
        verifyt3bc_native_lam110101_coefficients_require(row.get('component_tests') == 64 and
                row.get('expected_component_tests') == 64 and
                row.get('failed_component_count') == 0 and
                row.get('first_mismatches') == [],
                model+': incomplete or failed component comparison')
        positions = row.get('source_scalar_field_positions')
        verifyt3bc_native_lam110101_coefficients_require(isinstance(positions,list) and len(positions)==2 and
                all(isinstance(r,list) and len(r)==4 and
                    all(type(v)==int and v>0 for v in r) for r in positions),
                model+': native scalar positions missing')
        residual=row.get('maximum_absolute_component_residual')
        verifyt3bc_native_lam110101_coefficients_require(isinstance(residual,(int,float)) and 0 <= residual < 1e-12,
                model+': coefficient residual too large')
        for key in ('matchete_runtime_evaluated','physical_coupling_mapping_certified',
                    'physical_matching_certified'):
            verifyt3bc_native_lam110101_coefficients_require(row.get(key) is False,model+': unexpected physical certification '+key)
        rows.append({'model':model,'status':bcnativeaction__STATUS,
                     'component_tests':64,'max_residual':float(residual)})
    return {
        'format':'t3-bc-native-lam-110101-component-verification-v1',
        'status':'NativeLam110101ComponentCoefficientsVerifiedNotPhysicalMapping',
        'results':rows,
        'total_components_checked':128,
        'physical_coupling_mapping_certified':False,
        'matchete_runtime_evaluated':False,
        'physical_matching_certified':False,
    }


def verifyt3bc_native_lam110101_coefficients_main() -> int:
    parser=argparse.ArgumentParser(description='Validate live RGBeta Lam 110101 component evidence, never promote physical matching.\n\nRun from project root after the Wolfram probe:\npython -m validation.lagrangian.bc_registered_cg VerifyT3BCNativeLam110101Coefficients --input output/audits/t3_bc_native_lam/native_lam_coeff_v1.json\n')
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    source=args.input
    if not source.is_file():
        raise FileNotFoundError(source)
    payload=json.loads(source.read_text(encoding='utf-8-sig'))
    result=verifyt3bc_native_lam110101_coefficients_verify(payload)
    result['input_file']=source.as_posix()
    result['input_sha256']=sha256(source.read_bytes()).hexdigest()
    if args.output:
        if args.output.exists():
            raise FileExistsError('Refusing to overwrite '+str(args.output))
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    for row in result['results']:
        print(f"{row['model']}: live Lam component coefficients {row['component_tests']}/64; "
              f"max residual={row['max_residual']:.3e}")
    print('Native component coefficients: PASSED; full physical matching: NOT CERTIFIED')
    if args.output:
        print('Summary:',args.output)
    return 0

# AuditT3BCLive110101ActionBridge reference
verify_lam = verifyt3bc_native_lam110101_coefficients_verify
verify_matchete = verifyt3bc_matchete110101_action_verify
verify_matchete_source = verify_source

bcnativeaction__MAT_LIVE = ROOT / 'output/audits/t3_bc_matchete_action/matchete_110101_v2.json'
RGB_LAM_LIVE = ROOT / 'output/audits/t3_bc_native_lam/native_lam_coeff_v4.json'
bcnativeaction__MAT_SOURCE = ROOT / 'Lagrangian/interactions/ScalarPotential.wl'
bcnativeaction__OUT = ROOT / 'output/audits/t3_bc_110101_live_action_bridge'
EXPECTED_A = sp.Matrix([[sp.Rational(1, 2), 1], [-sp.sqrt(3)/2, 0]])


def auditt3bc_live110101_action_bridge_require(cond: bool, explanation: str) -> None:
    if not cond:
        raise ValueError('B/C 110101 live-evidence action bridge: ' + explanation)


def bcnativeaction__digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def exact_action_identity(m: sp.Matrix, r: sp.Matrix, A: sp.Matrix) -> dict:
    """Exact direct and h.c. coefficient identity; reject wrong sign/factor.

    Columns of m,r are the two independent native contractions; each has
    16 ordered SU(2) components in H,Hdag,S1dag,S2dag order.
    R = M*A; L_M = -V_R means h=-A*g, including h.c.
    """
    auditt3bc_live110101_action_bridge_require(m.shape == (16, 2) and r.shape == (16, 2),
            'expected 16 components, two contractions in both bases')
    auditt3bc_live110101_action_bridge_require(A == EXPECTED_A and sp.simplify(A.det()) != 0,
            'unexpected exact two-invariant basis map')
    auditt3bc_live110101_action_bridge_require(m.rank() == 2 and r.rank() == 2,
            'both sets of 110101 tensors must be linearly independent')
    signed = -A
    identity_direct = m*signed + r
    identity_conjugate = m.conjugate()*signed.conjugate() + r.conjugate()
    direct_residuals = [sp.simplify(x) for x in identity_direct]
    hc_residuals = [sp.simplify(x) for x in identity_conjugate]
    auditt3bc_live110101_action_bridge_require(all(x == 0 for x in direct_residuals + hc_residuals),
            'exact signed action identity fails for direct or h.c. components')
    # Nontrivial negative controls: changing sign, retaining spurious /4,
    # or swapping the two Matchete contractions must fail the full action.
    controls = {
        'wrong_potential_sign': m*A + r,
        'spurious_extra_quarter': m*(signed/4) + r,
        'swapped_matchete_contractions': m*sp.Matrix([[0, 1], [1, 0]])*signed + r,
    }
    for name, matrix in controls.items():
        auditt3bc_live110101_action_bridge_require(any(sp.simplify(x) != 0 for x in matrix),
                'negative control unexpectedly passed: ' + name)
    # A formal complex interaction has independent holomorphic coefficients
    # and their conjugates; the equalities above cover both orientations.
    return {
        'signed_matchete_lagrangian_from_rgbeta_potential': [
            [str(signed[i, j]) for j in range(2)] for i in range(2)],
        'rgbeta_in_matchete_invariant_basis': [
            [str(A[i, j]) for j in range(2)] for i in range(2)],
        'direct_component_coefficients_compared': 32,
        'hermitian_conjugate_component_coefficients_compared': 32,
        'exact_nonzero_component_residuals': 0,
        'exact_action_identity_in_exported_su2_component_basis': True,
        'incorrect_sign_rejected': True,
        'spurious_extra_quarter_rejected': True,
        'swapped_contractions_rejected': True,
    }


def bcnativeaction__run_one(model: str, native: dict, invariants: dict, covariance: dict) -> dict:
    auditt3bc_live110101_action_bridge_require(model in auditt3bc_live110101_action_bridge_MODELS, 'not B/C(-1)')
    rg_tensors = check_live(covariance, invariants, model)
    A = exact_map(native, model, rg_tensors)
    mats = original_matchete_records(native, model)
    m = sp.Matrix.hstack(*(sp.Matrix([exact_number(s) for s in record]) for record in mats))
    r = sp.Matrix.hstack(*(sp.Matrix([sp.Integer(int(round(float(np.real(v))))) for v in t.flat])
                           for t in rg_tensors))
    checks = exact_action_identity(m, r, A)
    return {
        'model': model,
        'status': 'LiveEvidenceGatedExactExportedBasisActionIdentity',
        'matchete_couplings': list(MAT),
        'rgbeta_couplings': list(RGB),
        'matchete_live_individual_checks_passed': 2,
        'matchete_live_combined_check_passed': True,
        'rgbeta_live_lam_component_tests_passed': 64,
        'matchete_live_cg_numerical_components_independently_extracted': False,
        'direct_live_cross_tool_action_subtraction_evaluated': False,
        'physical_coupling_mapping_certified': False,
        'mass_eigenstate_matchete_matching_certified': False,
        'sequential_eft_matching_certified': False,
        **checks,
    }


def bcnativeaction__run(mat_live_path: Path, rgb_live_path: Path, native_path: Path,
        invariants_path: Path, covariance_path: Path, source_path: Path) -> dict:
    sources = [mat_live_path, rgb_live_path, native_path, invariants_path,
               covariance_path, source_path]
    for path in sources:
        auditt3bc_live110101_action_bridge_require(path.is_file(), 'missing source ' + str(path))
    verify_matchete_source(source_path)
    verified_m = verify_matchete(load(mat_live_path))
    verified_r = verify_lam(load(rgb_live_path))
    auditt3bc_live110101_action_bridge_require(verified_m['matchete_native_terms_validated'] == 4 and
            verified_m['matchete_combined_checks_passed'] == 2 and
            verified_r['total_components_checked'] == 128,
            'live prerequisite reports incomplete')
    native, invariants, covariance = (load(x) for x in sources[2:5])
    models = [bcnativeaction__run_one(model, native, invariants, covariance) for model in auditt3bc_live110101_action_bridge_MODELS]
    return {
        'format': 't3-bc-live-evidence-gated-110101-action-identity-v1',
        'status': 'ExactExportedComponentActionIdentityWithSeparateLiveGates',
        'source_sha256': {str(path.resolve()): bcnativeaction__digest(path) for path in sources},
        'models': models,
        'total_direct_and_hc_coefficients_checked': 128,
        'live_matchete_interactions_checked': 4,
        'live_rgbeta_lam_coefficients_checked': 128,
        'direct_live_matchete_cg_component_equality_verified': False,
        'direct_cross_tool_action_subtraction_in_live_matchete_verified': False,
        'physical_coupling_mapping_certified': False,
        'full_mass_basis_matchete_matching_certified': False,
        'sequential_eft_matching_certified': False,
        'production_modified': False,
    }


def auditt3bc_live110101_action_bridge_main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="B/C(-1) 110101: exact cross-tool quartic action identity, gated by live evidence.\n\nInputs are (i) verified live Matchete CheckLagrangian expressions,\n(ii) verified live RGBeta Lam 64/model coefficients, and (iii) independent\nnative Stage22 Matchete/RGBeta component tensors.  Proves the signed\npolynomial identity IN THE EXPORTED SU(2) COMPONENT BASIS.  Does not evaluate\nMatchete's live CG numerically here, check off-diagonal heavy masses, or Match[].\n\nRun from project root:\n python -u -X utf8 -m validation.lagrangian.bc_registered_cg AuditT3BCLive110101ActionBridge \\\n  --run-id bc_live_action_bridge_v1\n")
    p.add_argument('--matchete-live', type=Path, default=bcnativeaction__MAT_LIVE)
    p.add_argument('--rgbeta-live', type=Path, default=RGB_LAM_LIVE)
    p.add_argument('--matchete-native', type=Path, default=NATIVE)
    p.add_argument('--rgbeta-invariants', type=Path, default=RGB_NATIVE)
    p.add_argument('--rgbeta-covariance', type=Path, default=RGB_LIVE)
    p.add_argument('--matchete-source', type=Path, default=bcnativeaction__MAT_SOURCE)
    p.add_argument('--run-id', required=True)
    p.add_argument('--output-root', type=Path, default=bcnativeaction__OUT)
    args = p.parse_args(argv)
    auditt3bc_live110101_action_bridge_require(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,63}',args.run_id) is not None,
            'invalid run ID')
    output=args.output_root/args.run_id/'summary.json'
    auditt3bc_live110101_action_bridge_require(not output.exists(), 'refusing to overwrite ' + str(output))
    result=bcnativeaction__run(args.matchete_live,args.rgbeta_live,args.matchete_native,
               args.rgbeta_invariants,args.rgbeta_covariance,args.matchete_source)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    for row in result['models']:
        print(f"{row['model']}: exact exported-basis action coefficients 64/64; "
              'sign and factor controls rejected',flush=True)
    print('Separate live Matchete and RGBeta gates passed; direct live CG/action equality NOT certified')
    print('Summary:',output)
    return 0


def bcnativeaction__main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('VerifyT3BCMatchete110101Action', 'VerifyT3BCNativeLam110101Coefficients', 'AuditT3BCLive110101ActionBridge')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.lagrangian.bc_registered_cg <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'VerifyT3BCMatchete110101Action':
        raise SystemExit(verifyt3bc_matchete110101_action_main())
    elif check == 'VerifyT3BCNativeLam110101Coefficients':
        raise SystemExit(verifyt3bc_native_lam110101_coefficients_main())
    elif check == 'AuditT3BCLive110101ActionBridge':
        raise SystemExit(auditt3bc_live110101_action_bridge_main())
    return 0



def _v59_entry_bc_native_action():
    raise SystemExit(bcnativeaction__main())


if __name__ == "__main__":
    raise SystemExit(main())

