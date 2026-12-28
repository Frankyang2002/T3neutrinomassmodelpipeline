"""Independent validation calculations: portal and mixing.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import hashlib
import json
from pathlib import Path
from typing import Any
import numpy as np
import sympy as sp
from hashlib import sha256
import re
from sympy.parsing.mathematica import parse_mathematica

# native_mixing_dictionary reference
native_mixing_dictionary_FORMAT = 't3-ws4-native-mixing-to-frozen-scalar-A-v1'
native_mixing_dictionary_NATIVE_FORMAT = 't3-ws4-native-mixing-tensor-five-classes-v1'
SOURCE_FILES = (
    'Lagrangian/model/T3ModelCatalog.wl',
    'Lagrangian/model/LagrangianBuilder.wl',
    'Lagrangian/model/SU2Invariants.wl',
    'Lagrangian/model/T3Fields.wl',
    'Lagrangian/interactions/T3Topology.wl',
    'validation/direct_one_loop/BuildT3DirectOneLoopInputs.py',
)
CLASSES = {
    'A': (1, 3, 2, (-4, -2, 0)),
    'B': (2, 2, 1, (-3, -1, 1)),
    'C': (2, 2, 3, (-3, -1, 1)),
    'D': (3, 1, 2, (-2, 0, 2)),
    'E': (3, 3, 2, (-4, -2, 0, 2)),
}
REPRESENTATIVES = {'A': 0, 'B': -1, 'C': -1, 'D': 0, 'E': 0}
FLAGS = (False, False, False, True)  # source T3MixCG field order H,H,S1,Bar[S2]
# The actual committed audit tree used by the frozen input builder.
AUDIT_DIR = Path('output/general_observable/lo_direct_one_loop/source_audits')


class MixingAuditError(ValueError):
    pass


def native_mixing_dictionary_require(ok: bool, msg: str) -> None:
    if not ok:
        raise MixingAuditError(msg)


def native_mixing_dictionary_read(path: Path) -> dict:
    native_mixing_dictionary_require(path.is_file(), f'Missing required file: {path}')
    data = json.loads(path.read_text(encoding='utf-8-sig'))
    native_mixing_dictionary_require(isinstance(data, dict), f'Expected JSON object: {path}')
    return data


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def complex_number(value: Any, *, real: bool = False) -> complex:
    if isinstance(value, dict):
        value = complex(value['real'], value['imag'])
    z = complex(value)
    native_mixing_dictionary_require(np.isfinite(z.real) and np.isfinite(z.imag), 'Non-finite numerical coupling')
    if real:
        native_mixing_dictionary_require(abs(z.imag) < 1e-12, 'Expected real scalar parameter')
    return z


def complex_matrix(value: Any, shape: tuple[int, ...] | None = None) -> np.ndarray:
    if isinstance(value, dict):
        value = np.asarray(value['real'], dtype=float) + 1j*np.asarray(value['imag'], dtype=float)
    arr = np.asarray(value, dtype=complex)
    if shape is not None:
        native_mixing_dictionary_require(arr.shape == shape, f'Tensor shape {arr.shape} rather than {shape}')
    native_mixing_dictionary_require(bool(np.isfinite(arr).all()), 'Non-finite input tensor')
    return arr


def source_guard(root: Path, report: dict) -> dict:
    native_hashes = report.get('native_source_sha256')
    native_mixing_dictionary_require(isinstance(native_hashes, dict), 'Native source digest map missing')
    sha = {}
    for rel in SOURCE_FILES:
        path = root / rel
        native_mixing_dictionary_require(path.is_file(), f'Native guarded source missing: {rel}')
        actual = digest(path)
        native_mixing_dictionary_require(actual == native_hashes.get(rel), f'Source changed since native export: {rel}')
        sha[rel] = actual
    topology = (root / 'Lagrangian/interactions/T3Topology.wl').read_text(encoding='utf-8')
    builder = (root / 'validation/direct_one_loop/BuildT3DirectOneLoopInputs.py').read_text(encoding='utf-8')
    group = (root / 'Lagrangian/model/SU2Invariants.wl').read_text(encoding='utf-8')
    for token in (
        'lambdaT3[] H[i] H[j] s1 s2 CG[T3MixCG, labels]',
        '"Expression" -> PlusHc[',
    ):
        native_mixing_dictionary_require(token in topology, f'Mixing source operator changed: {token}')
    for token in ('{2, 2, d1, d2}', '{False, False, False, True}', '{1, 2}'):
        native_mixing_dictionary_require(token in group, f'Mixing group CG flags changed: {token}')
    for token in (
        "cg['T3MixCG'][1,1,s,t]",
        "Vcoeff=-lam*v*v*cg['T3MixCG'][1,1,s,t]/2",
        'A[ds1+t,s]+=Vcoeff',
        'A[s,ds1+t]+=Vcoeff.conjugate()',
    ):
        native_mixing_dictionary_require(token in builder, f'Frozen source mass-construction convention changed: {token}')
    return {'source_sha256': sha, 'source_forms_verified': True,
            'native_export_sha_matches_current_sources': True}


def models():
    for cls, (d1, d2, df, alphas) in CLASSES.items():
        for alpha in alphas:
            name = f'{cls}_{alpha:+d}'
            key = f'T3_dS1_{d1}_dS2_{d2}_dF_{df}_alpha_{"m" if alpha < 0 else "p"}{abs(alpha)}'
            yield name, key, (d1, d2, df, alpha)


def native_tensor(row: dict, cls: str) -> np.ndarray:
    d1, d2, df, _alphas = CLASSES[cls]
    alpha = REPRESENTATIVES[cls]
    native_mixing_dictionary_require(row.get('class') == cls and row.get('model') == f'{cls}_{alpha:+d}' and
            row.get('alpha') == alpha and
            (row.get('dS1'), row.get('dS2'), row.get('dF')) == (d1, d2, df),
            f'{cls}: incorrect native representative metadata')
    native_mixing_dictionary_require(row.get('native_build_status') == 'Success' and
            row.get('native_full_lagrangian_validation') is True and
            row.get('mixing_operator_name') == 'T3ScalarMix_GenericCG' and
            row.get('mixing_coupling') == 'lambdaT3' and
            row.get('native_nonhc_operator_present') is True and
            row.get('native_hc_operator_present') is True and
            row.get('Higgs_fields_in_nonhc_operator') == 'H H' and
            row.get('scalar_fields_in_nonhc_operator') == 'S1 Bar[S2]' and
            row.get('native_nonhc_LInt_coefficient') == '+lambdaT3 * T3MixCG (no 1/2)' and
            row.get('physical_source_to_Weyl_certified') is False,
            f'{cls}: native LInt operator orientation/metadata not verified')
    rec = row.get('native_cg') or {}
    native_shape = tuple(d for d in (2, 2, d1, d2) if d > 1)
    native_mixing_dictionary_require(rec.get('tensor_accessor') == 'Matchete`GetCGTensor' and
            rec.get('registered_in_assembled_interaction') is True and
            rec.get('symbol') == 'T3MixCG' and
            rec.get('dimensions') == list(native_shape) and
            rec.get('full_dimensions_including_singlets') == [2, 2, d1, d2],
            f'{cls}: tensor is not an expected registered native mixing CG')
    exact = rec.get('components_inputform')
    re = rec.get('components_real')
    im = rec.get('components_imag')
    count = int(np.prod(native_shape))
    native_mixing_dictionary_require(all(isinstance(v, list) and len(v) == count for v in (exact, re, im)),
            f'{cls}: native mixing CG component count/fields mismatch')
    native_mixing_dictionary_require(all(isinstance(x, str) and x for x in exact), 'Missing exact native CG source expressions')
    flat = np.asarray(re, dtype=float) + 1j*np.asarray(im, dtype=float)
    tensor = complex_matrix(flat.reshape((2, 2, d1, d2)))
    scale = np.linalg.norm(tensor)
    native_mixing_dictionary_require(scale > 1e-12, f'{cls}: identically zero registered mixing CG')
    native_mixing_dictionary_require(np.linalg.norm(tensor - tensor.swapaxes(0, 1)) < 1e-12 * scale,
            f'{cls}: Higgs Bose exchange symmetry broken')
    return tensor


def native_models(report: dict) -> dict[str, np.ndarray]:
    native_mixing_dictionary_require(report.get('format') == native_mixing_dictionary_NATIVE_FORMAT and
            report.get('status') == 'five_classes_native_registered_mixing_tensors_extracted' and
            report.get('matching_or_running_performed') is False and
            report.get('native_rgbeta_mixing_coupling_dictionary_certified') is False and
            report.get('native_spinor_and_mass_dictionary_certified') is False,
            'Native mixing export format/status/certification inconsistent')
    env = report.get('restricted_environment') or {}
    native_mixing_dictionary_require(env.get('isolated_to_wolframscript_process') is True and
            all(env.get('effective', {}).get(key) == '0' for key in (
                'T3_EXPERIMENTAL_GENERAL_FERMIONS',
                'T3_EXPERIMENTAL_GENERAL_QUADRATICS',
                'T3_EXPERIMENTAL_GENERAL_QUARTICS',
                'T3_EXPERIMENTAL_FLAVOR_MASSES',
            )), 'Native mixing export used nonrestricted Lagrangian')
    rows = report.get('models')
    native_mixing_dictionary_require(isinstance(rows, list) and len(rows) == 5, 'Expected 5 native mixing rows')
    output = {}
    for row in rows:
        cls = row.get('class')
        native_mixing_dictionary_require(cls in CLASSES and cls not in output, f'Unknown/repeated native class: {cls}')
        output[cls] = native_tensor(row, cls)
    native_mixing_dictionary_require(set(output) == set(CLASSES), 'Not all five classes exported')
    return output


def source_tensor(case: dict, dims: tuple[int, int, int, int]) -> np.ndarray:
    d1, d2, _df, _a = dims
    vertex = case['vertices']['T3MixCG']
    full = (2, 2, d1, d2)
    native_mixing_dictionary_require(tuple(vertex['dimensions']) == full, 'Legacy CG audit dimensions differ')
    out = np.zeros(full, dtype=complex)
    for component in vertex['components']:
        indices = tuple(int(i)-1 for i in component['indices'])
        native_mixing_dictionary_require(len(indices) == 4 and all(0 <= v < d for v, d in zip(indices, full)),
                'Legacy CG component indices invalid')
        expr = sp.sympify(component['cg'], locals={'I': sp.I})
        native_mixing_dictionary_require(bool(expr.is_number), 'Legacy source CG contains non-numeric symbolic component')
        out[indices] += complex(sp.N(expr, 18))
    native_mixing_dictionary_require(np.linalg.norm(out) > 1e-12, 'Empty legacy native mixing CG')
    return out


def generator_rotations(data: dict) -> dict[int, np.ndarray]:
    rotations: dict[int, np.ndarray] = {1: np.ones((1, 1), dtype=complex)}
    native_mixing_dictionary_require(data.get('status') in (
        'generator_algebra_verified_CG_basis_unverified', 'generator_algebra_verified',
        'all_representations_verified', None), 'Unknown generator-audit status')
    for row in data['representations']:
        native_mixing_dictionary_require(row.get('status') == 'generator_algebra_verified', 'Generator representation unverified')
        d = int(row['dimension'])
        matrix = row['U_columns_are_weight_eigenvectors']
        u = np.asarray([[complex(sp.N(sp.sympify(z, locals={'I': sp.I}), 18))
                         for z in line] for line in matrix], dtype=complex)
        native_mixing_dictionary_require(u.shape == (d, d) and np.linalg.norm(u.conj().T@u-np.eye(d)) < 1e-10,
                f'Nonunitary SU2 generator rotation d={d}')
        rotations[d] = u
    native_mixing_dictionary_require(set(rotations) == {1, 2, 3}, 'Expected weight-axis rotations for d=1,2,3')
    return rotations


def rotated_tensor(source: np.ndarray, U: dict[int, np.ndarray], d1: int, d2: int) -> np.ndarray:
    # Independent of the production builder's _tensor() implementation.
    return np.einsum('abcd,ai,bj,ck,dl->ijkl',source,
                     U[2], U[2], U[d1], U[d2].conj(), optimize=True)


def charge(d: int, y: float, index: int) -> float:
    return (d-1)/2-index+y


def finite_hessian(A: np.ndarray) -> tuple[np.ndarray, float]:
    """Independent Cartesian finite differences of the scalar action V2=phi†A phi.

    Tests the -LInt -> V conversion and the complex off-diagonal Hessian;
    numerical differentiation is independent of the direct_one_loop engine.
    """
    n = len(A)
    def v(x):
        phi = (x[:n] + 1j*x[n:])/np.sqrt(2.)
        return np.vdot(phi,A@phi).real
    H = np.empty((2*n,2*n))
    eye = np.eye(2*n)
    for i in range(2*n):
        for j in range(2*n):
            H[i,j] = (v(eye[i]+eye[j])-v(eye[i]-eye[j]))/2.
    target = np.block([[A.real,-A.imag],[A.imag,A.real]])
    residual = np.linalg.norm(H-target)/max(1.,np.linalg.norm(target))
    return H, float(residual)


def mixing_block(tensor: np.ndarray, lam: complex, vev: float) -> np.ndarray:
    native_mixing_dictionary_require(vev > 0 and np.isfinite(vev), 'Invalid Higgs vev')
    return -lam * vev**2/2. * tensor[1, 1, :, :].T


def all_sixteen(root: Path, native: dict[str, np.ndarray]) -> dict:
    audit_path = root / AUDIT_DIR / 'component_support_audit.json'
    gen_path = root / AUDIT_DIR / 'matchete_generator_analysis.json'
    cov_path = root / AUDIT_DIR / 'cg_covariance_audit.json'
    cases = native_mixing_dictionary_read(audit_path)
    gen = native_mixing_dictionary_read(gen_path)
    cov = native_mixing_dictionary_read(cov_path)
    native_mixing_dictionary_require(not cases.get('errors') and len(cases.get('cases', [])) == 16,
            'Legacy native component support audit is not complete for 16 models')
    native_mixing_dictionary_require(cov.get('status') == 'cg_generator_covariance_verified',
            'CG covariance audit is not verified')
    covariance = {(int(r['model']['dS1']),int(r['model']['dS2']),
                   int(r['model']['dF']),int(r['model']['alpha'])):r['all_covariant']
                  for r in cov['models']}
    lookup = {(int(row['model']['dS1']),int(row['model']['dS2']),
               int(row['model']['dF']),int(row['model']['alpha'])):row
              for row in cases['cases']}
    # These JSONs are not arbitrary replacements for the original CG audit:
    # the frozen inputs record the exact SHA256 bytes that generated them.
    audit_sha = digest(audit_path)
    generator_sha = digest(gen_path)
    rows=[]
    U = generator_rotations(gen)
    for model,key,dims in models():
        d1,d2,df,alpha = dims
        cls = model[0]
        native_mixing_dictionary_require(covariance.get(dims) is True and dims in lookup,
                f'{model}: missing verified source CG / covariance audit')
        old = source_tensor(lookup[dims],dims)
        live = native[cls]
        cg_err = np.linalg.norm(old-live)/max(np.linalg.norm(live),1e-30)
        native_mixing_dictionary_require(cg_err < 2e-11,
                f'{model}: newly registered Matchete mixing CG differs from old source component audit ({cg_err:.4g})')
        weight = rotated_tensor(live,U,d1,d2)
        weight_old = rotated_tensor(old,U,d1,d2)
        native_mixing_dictionary_require(np.linalg.norm(weight-weight_old)/max(np.linalg.norm(weight),1e-30) < 2e-11,
                f'{model}: weight basis transport disagrees')
        # For neutral H index 1, the scalar electric charges must match.
        for s in range(d1):
            for t in range(d2):
                if abs(weight[1,1,s,t]) < 1e-12:continue
                native_mixing_dictionary_require(abs(charge(d1,alpha/2,s)-charge(d2,(alpha+2)/2,t)) < 1e-10,
                        f'{model}: native mixing violates U(1)em charge')
        benchmark_path = root / 'configs/benchmarks'/(key+'.json')
        inp_path = root/'output/general_observable/lo_direct_one_loop/provisional_inputs'/(model+'.json')
        bench, frozen = native_mixing_dictionary_read(benchmark_path), native_mixing_dictionary_read(inp_path)
        native_mixing_dictionary_require(frozen.get('model') == model, f'{model}: frozen input label mismatch')
        provenance = frozen.get('provenance') or {}
        def canonical_source_path(raw: Any) -> str:
            # Input provenance was generated on Windows; normalise separators.
            native_mixing_dictionary_require(isinstance(raw, str), f'{model}: missing source-audit provenance path')
            return raw.replace('\\', '/')
        native_mixing_dictionary_require(canonical_source_path(provenance.get('cg_support_path')) ==
                (AUDIT_DIR / 'component_support_audit.json').as_posix(),
                f'{model}: frozen CG provenance points to a different source-audit directory')
        native_mixing_dictionary_require(canonical_source_path(provenance.get('generator_analysis_path')) ==
                (AUDIT_DIR / 'matchete_generator_analysis.json').as_posix(),
                f'{model}: frozen generator provenance points to a different source-audit directory')
        native_mixing_dictionary_require(provenance.get('cg_support_sha256') == audit_sha and
                provenance.get('generator_analysis_sha256') == generator_sha,
                f'{model}: source CG/generator audit SHA256 differs from frozen input provenance')
        native_mixing_dictionary_require(provenance.get('benchmark_sha256') == digest(benchmark_path),
                f'{model}: frozen benchmark SHA256 does not match provenance')
        rep = bench['representation']
        native_mixing_dictionary_require((rep['d_s1'],rep['d_s2'],rep['d_f'],rep['alpha']) == dims,
                f'{model}: benchmark metadata mismatch')
        ordinary = bench['base_state']['ordinary']
        vev = complex_number(bench['numerical']['vev_gev'],real=True).real
        lam = complex_number(ordinary['lambdaT3'])
        A = complex_matrix(frozen['scalar_A_gev2'], (d1+d2,d1+d2))
        B = complex_matrix(frozen['scalar_B_gev2'], (d1+d2,d1+d2))
        native_mixing_dictionary_require(np.linalg.norm(A-A.conj().T) < 1e-11 * max(1.,np.linalg.norm(A)),
                f'{model}: frozen scalar-A not Hermitian')
        native_mixing_dictionary_require(np.linalg.norm(B) < 1e-13 * max(1.,np.linalg.norm(A)),
                f'{model}: nonzero scalar B not supported in restricted mixing audit')
        actual = A[d1:, :d1]
        expected = mixing_block(weight,lam,vev)
        scale = max(float(np.linalg.norm(expected)),1e-50)
        err = float(np.linalg.norm(actual-expected)/scale)
        native_mixing_dictionary_require(err < 3e-10, f'{model}: native mixing-to-scalar-A mismatch: relative {err:.5g}')
        expected_A = np.zeros_like(A)
        expected_A[d1:, :d1] = expected
        expected_A[:d1,d1:] = expected.conj().T
        _, cartesian_err = finite_hessian(expected_A)
        native_mixing_dictionary_require(cartesian_err < 1e-11, f'{model}: independent real scalar Hessian mismatch')
        rows.append({
            'model':model,'native_class':cls,
            'benchmark_sha256':digest(benchmark_path),
            'frozen_input_sha256':digest(inp_path),
            'original_source_cg_relative_residual':float(cg_err),
            'relative_complex_scalar_A_mixing_block_residual':err,
            'independent_Cartesian_Hessian_relative_residual':cartesian_err,
            'scalar_mixing_block_gev2':{'real':actual.real.tolist(),'imag':actual.imag.tolist()},
            'mass_mixing_normalization_under_identified_lambdaT3':'-lambdaT3*v^2/2 * CG[H0,H0,S1,Bar[S2]]',
            'native_RGBeta_lambdaT3_normalization_certified':False,
            'physical_source_to_Weyl_certified':False,
        })
    return {'models_checked':len(rows),
        'component_support_audit_path': AUDIT_DIR.as_posix() + '/component_support_audit.json',
        'component_support_audit_sha256': audit_sha,
        'generator_analysis_audit_sha256': generator_sha,
        'frozen_input_provenance_sha256_verified': True,
        'all_native_CG_components_match_legacy_source_audit':True,
        'all_frozen_mixing_blocks_match_conditional_native_action':True,
        'max_native_CG_relative_residual':max(r['original_source_cg_relative_residual'] for r in rows),
        'max_scalar_A_mixing_relative_residual':max(r['relative_complex_scalar_A_mixing_block_residual'] for r in rows),
        'max_independent_Cartesian_Hessian_residual':max(r['independent_Cartesian_Hessian_relative_residual'] for r in rows),
        'models':rows}


def native_mixing_dictionary_audit(root: Path, native_json: Path, *, check_frozen: bool = True) -> dict:
    native_report = native_mixing_dictionary_read(native_json)
    tensors = native_models(native_report)
    source = source_guard(root,native_report)
    frozen = all_sixteen(root,tensors) if check_frozen else None
    return {
        'format':native_mixing_dictionary_FORMAT,
        'status':'native_lambdaT3_mixing_CG_and_restricted_scalar_A_checked_conditional_physical_dictionary',
        'native_report_sha256':digest(native_json),
        'source_contract':source,
        'native_registered_mixing_classes_checked':5,
        'native_CG_tensors_symmetric_under_H_exchange':True,
        'source_LInt_has_lambdaT3_HH_S1_BarS2_and_HC':True,
        'Higgs_neutral_weight_index':1,
        'Higgs_vev_convention':'H0=v/sqrt(2)',
        'conditional_scalar_A_lower_left_block':'A[S2_t,S1_s]=-lambdaT3*v^2/2*C[H0,H0,S1_s,BarS2_t]',
        'no_identical_H_factor_two':'H0*H0=v^2/2; no extra factor two in the potential',
        'actual_frozen_inputs':frozen,
        'physical_Matchete_RGBeta_lambdaT3_coupling_map_certified':False,
        'physical_y1_y2_MF_GammaCC_and_SU2_mass_dictionary_certified':False,
        'full_physical_source_to_Weyl_certified_models':0,
        'remaining_native_tasks':[
            'Fix RGBeta delS2 topology mixing invariant components and coupling normalization in common Matchete weight axes',
            'Derive signed MF and y1,y2 Feynman-rule dictionary using native GammaCC and epsilon in one left-Weyl basis',
            'Measure scalar free-mass sign and normalization against full native quadratic action',
            'Treat six optional symmetry-allowed conjugate-scalar Yukawas as zero only in the restricted benchmark',
            'One-loop hard matching: integrate ALL heavy BSM fermions at muF=1e5 GeV while keeping both BSM scalars and SM fermions',
            'Integrate BOTH BSM scalars at muS=1e3 GeV into SMEFT',
        ],
        'EFT_order':'UV -> integrate all fermions -> EFT1 (both BSM scalars + SM fermions) -> integrate both scalars -> SMEFT',
        'one_loop_or_EFT_matching_performed':False,
    }

# native_portal_dictionary reference
# Independently reproduce the already source-verified class inventory. Importing
# the production numerical engine here would defeat independent auditing.
CLASSES = {
    "A": (1,3,2,(-4,-2,0)),"B": (2,2,1,(-3,-1,1)),
    "C": (2,2,3,(-3,-1,1)),"D": (3,1,2,(-2,0,2)),
    "E": (3,3,2,(-4,-2,0,2)),
}


def all_models():
    for cls,(d1,d2,df,alphas) in CLASSES.items():
        for a in alphas:
            yield f"{cls}_{a:+d}", (
                f"T3_dS1_{d1}_dS2_{d2}_dF_{df}_alpha_{'m' if a<0 else 'p'}{abs(a)}")


def decode_matrix(obj:Any,name:str)->np.ndarray:
    try:
        if isinstance(obj,dict):
            a=np.asarray(obj['real'],dtype=float)+1j*np.asarray(obj['imag'],dtype=float)
        else:
            a=np.asarray(obj,dtype=complex)
    except (KeyError,TypeError,ValueError) as exc:
        raise PortalDictionaryError(f"Invalid complex matrix {name}") from exc
    native_portal_dictionary_require(a.ndim==2 and a.shape[0]==a.shape[1] and np.all(np.isfinite(a)),
            f"Not a finite square matrix: {name}")
    return a

native_portal_dictionary_NATIVE_FORMAT = "t3-ws4-native-portal-registered-tensors-five-classes-v1"
native_portal_dictionary_FORMAT = "t3-ws4-registered-native-portal-singlet-dictionary-v2"
FIVE = {"A": (1,3,2,0),"B": (2,2,1,-1),"C": (2,2,3,-1),
        "D": (3,1,2,0),"E": (3,3,2,0)}
SOURCE_REL = (
    "Lagrangian/model/T3ModelCatalog.wl",
    "Lagrangian/model/LagrangianBuilder.wl",
    "Lagrangian/model/SU2Invariants.wl",
    "Lagrangian/model/T3Fields.wl",
    "Lagrangian/interactions/T3Topology.wl",
    "Lagrangian/interactions/ScalarPotential.wl",
)


class PortalDictionaryError(ValueError):
    pass


def native_portal_dictionary_require(ok: bool, why: str) -> None:
    if not ok:
        raise PortalDictionaryError(why)


def native_portal_dictionary_read(path: Path) -> dict:
    obj = json.loads(path.read_text(encoding="utf-8-sig"))
    native_portal_dictionary_require(isinstance(obj,dict),f"Not a JSON object: {path}")
    return obj


def hashfile(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def source_contract(root: Path, native: dict) -> dict:
    """Require matching native source bytes and independently inspect RGBeta.

    Guards check exact relevant source operators. They are not a full parser.
    """
    imported = native.get("native_source_sha256")
    native_portal_dictionary_require(isinstance(imported,dict) and set(imported)==set(SOURCE_REL),
            "Native JSON lacks complete source SHA256 evidence")
    hashes = {}
    for name in SOURCE_REL:
        p=root/name
        native_portal_dictionary_require(p.is_file(),f"Source missing: {p}")
        h=hashfile(p)
        native_portal_dictionary_require(re.fullmatch(r"[0-9a-fA-F]{64}",str(imported[name])) is not None and
                str(imported[name]).lower()==h,
                f"Native registered CG JSON is stale against {name}; re-export")
        hashes[name]=h
    rgbpath=root/"RGE/running/rgbeta/T3RGBetaModel.wl"
    buildpath=root/"validation/direct_one_loop/BuildT3DirectOneLoopInputs.py"
    for p in (rgbpath,buildpath):
        native_portal_dictionary_require(p.is_file(),f"Missing source: {p}")
    rgb=rgbpath.read_text(encoding="utf-8")
    src=(root/SOURCE_REL[-1]).read_text(encoding="utf-8")
    builder=buildpath.read_text(encoding="utf-8")
    squash=lambda s:re.sub(r"\s+","",s)
    rb=squash(rgb);sc=squash(src);bu=squash(builder)
    for needle in (
        "T3RGBetaPairInvariant[1,i_,j_]:=1;",
        "T3RGBetaPairInvariant[2,i_,j_]:=del[SU2L@fund,i,j];",
        "T3RGBetaPairInvariant[3,i_,j_]:=del[SU2L@S2,i,j];",
        "AddQuartic[lambdaH1,{Bar@H,H,Bar@S1,S1},GroupInvariant->(del[SU2L@fund,#1,#2]*T3RGBetaPairInvariant[dS1,#3,#4]&)",
        "AddQuartic[lambdaH2,{Bar@H,H,Bar@S2,S2},GroupInvariant->(del[SU2L@fund,#1,#2]*T3RGBetaPairInvariant[dS2,#3,#4]&)",
    ):
        native_portal_dictionary_require(needle in rb,f"RGBeta source operator guard changed: {needle[:70]}")
    native_portal_dictionary_require("1/2PlusHc[coupling[]fieldProductIf[cg===None,1,CG[cg,labels]]]" in sc,
            "Matchete source portal 1/2 PlusHc convention changed")
    for needle in ("-float(o['lambdaH1'])*v*v/2","-float(o['lambdaH2'])*v*v/2"):
        native_portal_dictionary_require(needle in bu,f"Provisional input portal sign changed: {needle}")
    hashes[str(rgbpath.relative_to(root))]=hashfile(rgbpath)
    hashes[str(buildpath.relative_to(root))]=hashfile(buildpath)
    return {"status":"native_source_bytes_match_and_portal_forms_guarded",
            "source_sha256":hashes,
            "signed_portal_Lagrangian_source":"+lambdaHiInvN (Hdag H)(Si dag Si) times native CG (1/2 PlusHc)",
            "RGBeta_basic_portal_group_invariant":"delta(Hbar,H) delta(Sbar,S)"}


def parse_exact(x: str) -> sp.Expr:
    native_portal_dictionary_require(isinstance(x,str) and len(x)<=500,"Invalid native CG component literal")
    try:
        e=sp.simplify(parse_mathematica(x))
    except Exception as exc:
        raise PortalDictionaryError(f"Cannot parse Mathematica CG number {x!r}: {exc}") from exc
    native_portal_dictionary_require(not e.free_symbols and not e.atoms(sp.Function) and
            not e.atoms(sp.Float) and
            bool(e.is_number) and bool(e.is_finite),
            f"CG component is not a finite exact number: {x}")
    return e


def portal_tensor(record: dict,d: int,which: int,index: int) -> sp.Matrix:
    expected=[2,2]+([d,d] if d>1 else [])
    native_portal_dictionary_require(record.get("dimensions")==expected,
            f"Unexpected registered portal tensor dims for H{which}Inv{index}")
    native_portal_dictionary_require(record.get("scalar")==which and record.get("invariant")==index and
            record.get("coupling")==f"lambdaH{which}Inv{index}" and
            record.get("name")==f"HiggsPortal{which}Inv{index}" and
            record.get("cg_symbol")==f"T3HiggsPortal{which}CGInv{index}" and
            record.get("tensor_accessor")=="Matchete`GetCGTensor" and
            record.get("registered_in_assembled_interaction") is True,
            f"Native portal registration evidence invalid for H{which}Inv{index}")
    values=record.get("components_inputform")
    native_portal_dictionary_require(isinstance(values,list) and len(values)==4*d*d,
            f"Incorrect number of CG elements for H{which}Inv{index}")
    entries=[parse_exact(v) for v in values]
    # Flat tensor uses Mathematica row-major Flatten[{hBar,h,sBar,s}].
    # Rows are (hBar,h); columns are (sBar,s); works also when d=1.
    out=sp.Matrix(4,d*d,entries)
    native_portal_dictionary_require(out!=sp.zeros(4,d*d),"Native registered tensor is identically zero")
    return out


def identity_tensor(d: int) -> sp.Matrix:
    return sp.Matrix(4,d*d,[int(i==j and a==b)
        for i in range(2) for j in range(2)
        for a in range(d) for b in range(d)])


def hermitian_portal_tensor(tensor: sp.Matrix, d: int) -> sp.Matrix:
    """Effective tensor of +1/2 PlusHc[lambda*CG*Hbar H Sbar S].

    Hermitian conjugation swaps barred/unbarred component positions. This
    cannot be ignored when an invariant CG basis is not itself Hermitian.
    """
    return sp.Matrix(4,d*d,[sp.simplify((tensor[2*i+j,d*a+b] +
        sp.conjugate(tensor[2*j+i,d*b+a]))/2)
        for i in range(2) for j in range(2)
        for a in range(d) for b in range(d)])


def solve_singlet_basis(tensors: list[sp.Matrix], d: int, *,
                        label: str = "unlabelled") -> dict:
    """Embed the RGBeta singlet in the REAL Hermitian native portal span.

    Native ScalarPotential.wl defines *real* lambdaHiInvN and includes
    1/2 PlusHc. Consequently independently registered raw complex CGs need
    not remain independent after Hermitian projection. Rank deficiency is
    not evidence of a unique coupling dictionary. In that case, retain the
    exact nullspace, and give a deterministic pivot-column representative
    while explicitly marking its coefficients NON-UNIQUE.

    Never accept a rank-deficient RAW registered basis, a missing RGBeta
    singlet, complex coefficients for real couplings, or an inexact identity.
    """
    native_portal_dictionary_require(1 <= len(tensors) <= 2,
            f"{label}: unexpected native portal basis size")
    native_portal_dictionary_require(all(t.shape == (4, d*d) for t in tensors),
            f"{label}: inconsistent native portal tensor dimensions")
    n = len(tensors)
    raw = sp.Matrix.hstack(*[sp.Matrix(t).reshape(4*d*d, 1)
                              for t in tensors])
    raw_rank = raw.rank()
    native_portal_dictionary_require(raw_rank == n,
            f"{label}: RAW Matchete registered CG tensors already dependent "
            f"(raw_rank={raw_rank}, count={n}); cannot trust native basis")

    projected = [hermitian_portal_tensor(t, d) for t in tensors]
    complex_matrix = sp.Matrix.hstack(*[
        sp.Matrix(t).reshape(4*d*d, 1) for t in projected])
    target = sp.Matrix(identity_tensor(d)).reshape(4*d*d, 1)

    # Couplings are real (DefineDynamicRealCoupling), so the identity must
    # hold over real coefficients, not just over the complex-number field.
    real_matrix = complex_matrix.applyfunc(lambda z: sp.simplify(sp.re(z)))
    imaginary_matrix = complex_matrix.applyfunc(lambda z: sp.simplify(sp.im(z)))
    system = real_matrix.col_join(imaginary_matrix)
    rhs = target.applyfunc(lambda z: sp.simplify(sp.re(z))).col_join(
        target.applyfunc(lambda z: sp.simplify(sp.im(z))))
    rank = system.rank()
    augmented_rank = system.row_join(rhs).rank()
    zero_projected = [k + 1 for k in range(n)
        if all(sp.simplify(v) == 0 for v in system[:, k])]
    native_portal_dictionary_require(rank > 0,
            f"{label}: all native real-coupling Hermitian portal operators "
            f"vanish (raw_rank={raw_rank}, projected_rank=0, count={n})")
    native_portal_dictionary_require(augmented_rank == rank,
            f"{label}: RGBeta basic singlet is OUTSIDE native real-Hermitian "
            f"portal span (raw_rank={raw_rank}, projected_rank={rank}, "
            f"augmented_rank={augmented_rank}, count={n}, "
            f"zero_projected_indices={zero_projected}). "
            "Do not infer a source coupling dictionary; inspect native "
            "tensor axes and PlusHc conjugation")

    # Pivot columns are an exact independent subfamily. Setting all other
    # coefficients to zero is a reproducible representative of the affine
    # solution space, NOT a unique physical dictionary in the degenerate case.
    pivots = tuple(system.rref()[1])
    native_portal_dictionary_require(len(pivots) == rank,
            f"{label}: inconsistent exact pivot rank")
    reduced = system[:, list(pivots)]
    chosen, free = reduced.gauss_jordan_solve(rhs)
    native_portal_dictionary_require(len(free) == 0,
            f"{label}: independent pivot solve retained an unexpected freedom")
    coefficients = [sp.Integer(0)] * n
    for col, value in zip(pivots, chosen):
        coefficients[col] = sp.simplify(value)
    native_portal_dictionary_require(all(z.is_real is True for z in coefficients),
            f"{label}: real native coupling basis yielded a non-real coefficient")
    residual = complex_matrix * sp.Matrix(coefficients) - target
    native_portal_dictionary_require(all(sp.simplify(z) == 0 for z in residual),
            f"{label}: exact native vs RGBeta operator residual is nonzero")

    null_vectors = system.nullspace()
    native_portal_dictionary_require(len(null_vectors) == n - rank,
            f"{label}: exact nullspace rank inconsistent")
    for v in null_vectors:
        native_portal_dictionary_require(all(sp.simplify(z) == 0 for z in system*v),
                f"{label}: native nullspace witness failed")
    unique = (rank == n)
    return {
        "status": ("exact_full_four_index_operator_identity_unique" if unique
                   else "exact_full_four_index_operator_identity_nonunique"),
        "label": label,
        "dimension": d,
        "raw_registered_CG_rank_over_complex": raw_rank,
        "real_Hermitian_operator_rank": rank,
        "native_invariant_count": n,
        "rank": rank,
        "augmented_real_rank": augmented_rank,
        "unique_coupling_dictionary": unique,
        "free_real_coupling_directions": n-rank,
        "native_invariant_redundancy_after_PlusHc": not unique,
        "identically_zero_Hermitian_projection_indices_one_based": zero_projected,
        "independent_pivot_indices_one_based": [k+1 for k in pivots],
        "nullspace_basis_real_coupling_shifts": [
            [str(sp.simplify(z)) for z in vec] for vec in null_vectors],
        "coefficients_native_lambdaHiInvN_per_RGBeta_lambdaHi": [
            str(z) for z in coefficients],
        "coefficient_approx": [float(sp.N(z, 17)) for z in coefficients],
        "coefficient_interpretation": (
            "unique exact operator identity" if unique else
            "ONE canonical pivot-column representative; infinitely many "
            "equivalent native real-coupling assignments, related by nullspace"),
        "symbolic_identity_residual_zero": True,
        "tensor_relation": (
            "sum_k c[k]*HermitianPart(T_native[k])[Hbar,H,Sbar,S]="
            "delta_H*delta_S; c[k] real"),
        "hermitian_conjugate_included": True,
        "potential_shift_at_H0_v_over_sqrt2":
            "-lambdaHi*v^2/2 * identity (conditional on source convention)",
        "not_certified": "RGBeta internal physical action normalisation, "
            "scalar free-mass convention, full source-to-Weyl dictionary",
    }


def validate_native_models(native:dict) -> dict:
    native_portal_dictionary_require(native.get("format")==native_portal_dictionary_NATIVE_FORMAT and
            native.get("status")=="five_classes_native_registered_portal_tensors_extracted",
            "Unexpected native portal CG report schema/status")
    env=native.get("restricted_environment",{})
    native_portal_dictionary_require(env.get("isolated_to_wolframscript_process") is True and
            all(env.get("effective",{}).get(n)=="0" for n in (
                "T3_EXPERIMENTAL_GENERAL_FERMIONS",
                "T3_EXPERIMENTAL_GENERAL_QUADRATICS",
                "T3_EXPERIMENTAL_GENERAL_QUARTICS",
                "T3_EXPERIMENTAL_FLAVOR_MASSES")),
            "Native Matchete build was not restricted")
    native_portal_dictionary_require(native.get("native_rgbeta_portal_map_certified") is False and
            native.get("matching_or_running_performed") is False,
            "Unexpected source report certification or matching status")
    rows=native.get("models")
    native_portal_dictionary_require(isinstance(rows,list) and len(rows)==5,"Expected five native classes")
    results={}
    for row in rows:
        cls=row.get("class")
        native_portal_dictionary_require(cls in FIVE and cls not in results,f"Missing or repeated native class {cls}")
        d1,d2,df,alpha=FIVE[cls]
        native_portal_dictionary_require(all(row.get(name)==v for name,v in (
                ("model",f"{cls}_{alpha:+d}"),("alpha",alpha),("dS1",d1),
                ("dS2",d2),("dF",df),("native_build_status","Success"),
                ("native_full_lagrangian_validation",True))),
                f"Native model metadata mismatch: {cls}")
        portals=row.get("portals")
        native_portal_dictionary_require(isinstance(portals,list) and len(portals) in (2,3,4),
                f"Malformed portal list: {cls}")
        results[cls]={}
        for which,d in ((1,d1),(2,d2)):
            selected=[r for r in portals if r.get("scalar")==which]
            native_portal_dictionary_require(len(selected)==(1 if d==1 else 2),
                    f"Wrong native portal count: {cls}, S{which}")
            ordered=sorted(selected,key=lambda r:r.get("invariant",-1))
            matrices=[portal_tensor(rec,d,which,k)
                      for k,rec in enumerate(ordered,1)]
            results[cls][f"S{which}"]=solve_singlet_basis(
                matrices,d,label=f"{cls}_{alpha:+d}/S{which}")
        native_portal_dictionary_require(sum(len([r for r in portals if r.get("scalar")==i])
                    for i in (1,2))==len(portals),"Unexpected portal record")
    native_portal_dictionary_require(set(results)==set(FIVE),"Five class portal export incomplete")
    return results


def _as_real(z:Any,name:str)->float:
    if isinstance(z,dict):
        z=complex(z["real"],z["imag"])
    c=complex(z)
    native_portal_dictionary_require(np.isfinite(c.real) and np.isfinite(c.imag) and abs(c.imag)<1e-12,
            f"{name} is not finite real")
    return float(c.real)


def frozen_inputs(root:Path,dictionary:dict) -> dict:
    """Verify all 16 unchanged provisional scalar blocks vs RGBeta singlet.

    Does NOT recompute UV one-loop matrices or assert physical matching.
    """
    rows=[]
    for model,key in all_models():
        cls=model[0]
        d1,d2,df,alphas=CLASSES[cls]
        inp_path=root/"output/general_observable/lo_direct_one_loop/provisional_inputs"/f"{model}.json"
        bench_path=root/"configs/benchmarks"/f"{key}.json"
        native_portal_dictionary_require(inp_path.is_file(),f"Frozen provisional input missing: {inp_path}")
        native_portal_dictionary_require(bench_path.is_file(),f"Frozen reference missing: {bench_path}")
        inp=native_portal_dictionary_read(inp_path)
        bench=native_portal_dictionary_read(bench_path)
        native_portal_dictionary_require(inp.get("model")==model,f"Input model mismatch: {model}")
        rep=bench["representation"]
        native_portal_dictionary_require(all(rep[k]==v for k,v in (
            ("d_s1",d1),("d_s2",d2),("d_f",df),("alpha",int(model[2:])))),
            f"Frozen benchmark representation mismatch: {model}")
        ordinary=bench["base_state"]["ordinary"]
        v=_as_real(bench["numerical"]["vev_gev"],"vev")
        A=decode_matrix(inp["scalar_A_gev2"],"scalar_A")
        native_portal_dictionary_require(A.shape==(d1+d2,d1+d2),f"Scalar A dimension mismatch: {model}")
        norm=float(np.linalg.norm(A))
        err=[]
        for which,d,offset in ((1,d1,0),(2,d2,d1)):
            lam=_as_real(ordinary[f"lambdaH{which}"],f"lambdaH{which}")
            mass=_as_real(ordinary[f"mS{which}Sq"],f"mS{which}Sq")
            target=np.eye(d,dtype=complex)*(mass-lam*v*v/2)
            block=A[offset:offset+d,offset:offset+d]
            residual=float(np.linalg.norm(block-target)/max(1.,norm))
            native_portal_dictionary_require(residual<1e-11,
                    f"{model}: frozen diagonal scalar A disagrees with source basic portal")
            err.append(residual)
        rows.append({"model":model,"input_sha256":hashfile(inp_path),
            "benchmark_sha256":hashfile(bench_path),"scalar_block_residuals":err,
            "source_basic_portal_blocks_verified":True,
            "native_portal_dictionary_class":cls,
            "physical_source_to_Weyl_certified":False})
    return {"status":"all_16_restricted_basic_portal_blocks_agree_with_source_builder",
            "models_checked":len(rows),"max_relative_block_residual":max(max(r["scalar_block_residuals"]) for r in rows),
            "models":rows}


def native_portal_dictionary_audit(root:Path,native_path:Path,check_frozen:bool=True) -> dict:
    native=native_portal_dictionary_read(native_path)
    src=source_contract(root,native)
    dictionaries=validate_native_models(native)
    frozen=frozen_inputs(root,dictionaries) if check_frozen else None
    all_unique = all(
        row["unique_coupling_dictionary"]
        for cls in dictionaries.values() for row in cls.values())
    degeneracies = [{"class": cls, "scalar": scalar,
                     "native_invariant_count": row["native_invariant_count"],
                     "real_Hermitian_rank": row["real_Hermitian_operator_rank"],
                     "zero_projected_indices": row[
                         "identically_zero_Hermitian_projection_indices_one_based"]}
                    for cls,entries in dictionaries.items()
                    for scalar,row in entries.items()
                    if not row["unique_coupling_dictionary"]]
    return {"format":native_portal_dictionary_FORMAT,
        "status": ("native_portal_operator_identity_unique_conditional_physical" if all_unique
                   else "native_portal_operator_identity_exact_but_dictionary_nonunique"),
        "source_evidence":src,"native_report_sha256":hashfile(native_path),
        "native_portal_representation_classes_checked":5,
        "portal_operator_identity_solved_for_five_classes":True,
        "models_covered_by_class_transfer":16,
        "portal_dictionary_by_class":dictionaries,
        "frozen_input_audit":frozen,
        "scope":"Restricted basic Higgs portals only, not opt-in adjoint or holomorphic scalar operators",
        "basic_RGBeta_to_Matchete_operator_dictionary_verified":True,
        "exact_operator_embedding_verified":True,
        "unique_basic_portal_coupling_dictionary_verified":all_unique,
        "nonunique_operator_subspaces":degeneracies,
        "native_RGBeta_quantum_action_prefactors_independently_certified":False,
        "physical_source_to_Weyl_model_certified":0,
        "still_missing":[
            "native RGBeta internal scalar action prefactor vs Matchete physical fields",
            "Matchete GammaCC and RGBeta heavy fermion epsilon phase with both Yukawas and MF",
            "T3 scalar mixing CG coefficient and Higgs vev sign in common components",
            "mass-free-sector scalar quadratic action and all omitted allowed couplings",
            "hard one-loop matching of ALL heavy BSM fermions at muF",
            "integration of BOTH BSM scalars at muS into SMEFT"],
        "EFT_sequence":"UV -> all heavy fermions -> EFT1 (both BSM scalars and SM fermions) -> both scalars -> SMEFT",
        "matching_or_running_performed":False}
