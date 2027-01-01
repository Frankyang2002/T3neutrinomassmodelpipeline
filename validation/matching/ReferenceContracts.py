"""Saved reference complex-matrix and Majorana C5 validation contracts."""
from __future__ import annotations
import sys as _v59_sys
import sys as _v59_sys


import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from common.T3Model import ALL_MODELS

ROOT = Path(__file__).resolve().parents[2]
# Preserve the historical reference ordering (smallest absolute hypercharge first).
MODELS = tuple(sorted(ALL_MODELS, key=lambda m: (m[0], abs(int(m[2:])), -int(m[2:]))))
SOURCE_ROOT = ROOT / 'output/studies/general_scalar_extended/continuous_full_scalar'
FORMAT = 't3-full-scalar-continuous-neutrino-candidate-v1'
LOW_SCALE = 100.0
SCALAR_SCALE = 1000.0
MIXED = frozenset(('B_-1', 'C_-1'))
SELF = frozenset(('A_+0','A_-2','D_+0','D_-2','E_+0','E_-2'))


def require(value: bool, message: str) -> None:
    if not value:
        raise ValueError('Continuous T3 neutrino: ' + message)


def load(path: Path) -> dict:
    """Read the original strict reference JSON object, including UTF-8 BOM."""
    require(path.is_file(), 'missing '+str(path))
    data = json.loads(path.read_text(encoding='utf-8-sig'))
    require(isinstance(data, dict), 'not JSON object '+str(path))
    return data


def complex_pair(raw: Any, label: str) -> complex:
    require(isinstance(raw,dict) and set(raw)=={'real','imag'}, label+': missing complex real/imag')
    z=complex(float(raw['real']),float(raw['imag']))
    require(math.isfinite(z.real) and math.isfinite(z.imag), label+': nonfinite')
    return z


def complex_matrix(raw: Any, label: str) -> np.ndarray:
    require(isinstance(raw,dict) and set(raw)=={'real','imag'},label+': invalid complex matrix')
    matrix=np.asarray(raw['real'],dtype=float)+1j*np.asarray(raw['imag'],dtype=float)
    require(matrix.shape==(3,3) and np.isfinite(matrix.real).all() and
            np.isfinite(matrix.imag).all(),label+': expected finite 3x3')
    return matrix


def matrix_payload(matrix: np.ndarray) -> dict:
    m=np.asarray(matrix,dtype=complex)
    require(m.shape==(3,3) and np.isfinite(m.real).all() and np.isfinite(m.imag).all(),
            'nonfinite 3x3 matrix')
    return {'real':m.real.tolist(),'imag':m.imag.tolist()}


def validated_c5(matrix: Any) -> np.ndarray:
    k=np.asarray(matrix,dtype=complex)
    require(k.shape==(3,3) and np.isfinite(k.real).all() and np.isfinite(k.imag).all(),
            'C5 requires finite 3x3 matrix')
    require(np.allclose(k,k.T,rtol=1e-10,atol=1e-18),
            'C5 must be flavour symmetric')
    return 0.5*(k+k.T)


def run_reference_smeft(c5: np.ndarray, scalar_endpoint: dict, mu_low_gev: float,
               *, boundary: str, status: str) -> dict:
    """Reuse a saved scalar-only endpoint; no independent matching claim."""
    from validation.matching.NativeExpressionChecks import _require
    from validation.rge.background.contracts import decode_native
    from validation.rge.background.contracts import encode_native
    from Numerical.running.SMEFT import SMWeinbergInitialConditions, evolve_sm_weinberg
    from Numerical.observables.Neutrinos import (
        calculate_neutrino_observables, charged_lepton_mass_basis_matrix, neutrino_mass_from_c5,
    )
    mu_s = float(scalar_endpoint['scale_GeV'])
    _require(0 < mu_low_gev <= mu_s, 'SMEFT scale must satisfy 0 < mu_low <= muS')
    _require(scalar_endpoint.get('no_heavy_fermions_active') is True,
             'SMEFT handoff requires the scalar-only EFT endpoint')
    values = scalar_endpoint['native_eft1_rgbeta_couplings_at_muS']
    sm = {}
    for name in ('gY', 'g2', 'g3', 'lambdaH'):
        value = complex(decode_native(values[name]).item())
        _require(np.isfinite(value) and value.imag == 0, f'{name} must be finite and real')
        sm[name] = value.real

    # In the signed A(-4) frame the scalar-EFT tensor uses conjugated archive
    # entries on left-Weyl bilinears. The SMEFT solver uses Dirac matrices.
    yukawas = {name: decode_native(values[name]) for name in ('ye', 'yu', 'yd')}
    initial = SMWeinbergInitialConditions(**sm, **yukawas, K=c5)
    low = evolve_sm_weinberg(initial, mu_s, mu_low_gev, rtol=1e-9, atol=1e-25)
    vev_gev = 246.22
    mass = neutrino_mass_from_c5(low.K, vev_gev=vev_gev)
    mass_flavour = charged_lepton_mass_basis_matrix(mass, low.ye)
    obs = calculate_neutrino_observables(mass_flavour)
    _require(obs.takagi_residual < 1e-10, 'Low-scale Takagi diagonalisation failed')
    return {
        'status': status,
        'boundary': boundary,
        'renormalisable_boundary': 'Tree continuity from the archived scalar EFT endpoint',
        'sm_yukawa_convention': 'Archived SM Yukawas used as Dirac matrices with doublet-row indices',
        'muS_GeV': low.mu_initial,
        'mu_low_GeV': low.mu_final,
        'vev_GeV': vev_gev,
        'solver_evaluations': low.nfev,
        'C5_low_GeVinv': encode_native(low.K),
        'm_nu_low_GeV': encode_native(mass),
        'masses_eV': obs.masses_ev.tolist(),
        'delta_m21_sq_eV2': obs.delta_m21_sq_ev2,
        'delta_m31_sq_eV2': obs.delta_m31_sq_ev2,
        'delta_m32_sq_eV2': obs.delta_m32_sq_ev2,
        'ordering': obs.ordering,
        'PMNS_abs': obs.pmns_abs.tolist(),
        'takagi_relative_residual': obs.takagi_residual,
    }

# Conditional scalar-threshold reference outputs and SMEFT comparison
from hashlib import sha256
from pathlib import Path
import json
import math
import shutil
import numpy as np

from Numerical.Pipeline import _load_pair, B_FORMAT, run_case
from validation.matching.scalar.rough_adapter import PreparedPair

STATUS='RoughNumericalBenchmark'
PROJECTED_STATUS='NonWeinbergProjectedDiagnostic'
OMITTED=(
    'Independent finite one-loop scalar threshold diagrams beyond full-tensor two-scalar bubble',
    'Finite scalar wavefunction and field-normalisation/EOM matching',
    'Independently unavailable fermion-hard and other dimension-five hard matching',
    'Two-loop and higher scalar/SMEFT corrections',
    'Pole-neutrino masses and electroweak matching corrections',
)


def _digest(path:Path)->str:
    return sha256(path.read_bytes()).hexdigest()


def _json(path:Path, obj:dict)->None:
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def _serialized_complex(x:np.ndarray)->dict:
    return {'real':np.asarray(x).real.tolist(), 'imag':np.asarray(x).imag.tolist()}


def neutrino_observables(m_gev:np.ndarray, ye_ms:np.ndarray) -> tuple[dict,dict]:
    """Sorted Takagi eigenmasses, and PMNS if mass and Ye bases are nondegenerate.

    SM one-loop beta(Ye) = a Ye + (3/2) Ye Ye† Ye. It preserves Ye's left
    singular vectors from MS to 173 GeV. Therefore Ye(MS) is enough to define
    the charged-lepton basis of an already-evolved m_nu(173 GeV).

    Sorting by absolute mass is NOT a physical normal/inverted relabelling.
    """
    m=np.asarray(m_gev,dtype=np.complex128)
    y=np.asarray(ye_ms,dtype=np.complex128)
    if m.shape!=(3,3) or y.shape!=(3,3) or not np.isfinite(m).all() or not np.isfinite(y).all():
        raise ValueError('Nonfinite 3x3 mass/Yukawa matrices')
    if not np.allclose(m,m.T,rtol=1e-9,atol=1e-18):
        raise ValueError('Majorana mass matrix must be symmetric, NOT Hermitian')
    ms=np.sort(np.linalg.svd(m,compute_uv=False))*1e9
    diffs=[float(ms[1]**2-ms[0]**2),float(ms[2]**2-ms[0]**2),
           float(ms[2]**2-ms[1]**2)]
    values={'mass_order':'ascending_Takagi_not_physical_ordering_assignment',
            'masses_eV':ms.tolist(), 'dm21_sq_eV2':diffs[0],
            'dm31_sq_eV2':diffs[1], 'dm32_sq_eV2':diffs[2],
            'sum_masses_eV':float(sum(ms)),
            'm_beta_beta_eV':float(abs(m[0,0])*1e9) if np.linalg.norm(y-np.diag(np.diag(y))) <= 1e-12*max(float(np.linalg.norm(y)),1e-40) else None,
            'm_beta_beta_note':'Only flavour m_ee if charged leptons are already diagonal; otherwise unreported',
            'mixing_defined':False,'mixing_blocker':None,
            'sin2_theta12':None, 'sin2_theta13':None,'sin2_theta23':None,
            'theta12_deg':None,'theta13_deg':None,'theta23_deg':None,
            'J_CP':None,'delta_CP_deg':None}
    matrices={}
    # Singular squared masses in GeV²; no precision-losing subtraction of
    # almost-zero entries in the mass matrix itself.
    e2,Ue=np.linalg.eigh(y@y.conj().T)
    n2,Un=np.linalg.eigh(m.conj().T@m)
    e=np.sqrt(np.maximum(e2,0))
    n=np.sqrt(np.maximum(n2,0))
    scale=max(float(np.max(n)),1e-60)
    escale=max(float(np.max(e)),1e-60)
    if (min(np.diff(n)) < 1e-8*scale or min(np.diff(e)) < 1e-8*escale):
        values['mixing_blocker']='Degenerate/near-degenerate neutrino or charged-lepton singular vectors'
        return values,matrices
    D=Un.T@m@Un
    residual=float(np.linalg.norm(D-np.diag(np.diag(D)))/max(np.linalg.norm(m),1e-100))
    if residual>1e-7:
        values['mixing_blocker']=f'Takagi numerical diagonalisation residual {residual:.3e}'
        return values,matrices
    for j in range(3):
        if abs(D[j,j])>0:
            Un[:,j]*=np.exp(-.5j*np.angle(D[j,j]))
    U=Ue.conj().T@Un
    s13=abs(U[0,2])**2
    c13=max(0.,1-s13)
    if c13<1e-12:
        values['mixing_blocker']='theta13=90 degrees, conventional theta12 undefined'
        return values,matrices
    s12=float(np.clip(abs(U[0,1])**2/c13,0,1))
    s23=float(np.clip(abs(U[1,2])**2/c13,0,1))
    s13=float(np.clip(s13,0,1))
    angles=[math.degrees(math.asin(math.sqrt(s))) for s in (s12,s13,s23)]
    J=float(np.imag(U[0,0]*U[1,1]*np.conj(U[0,1])*np.conj(U[1,0])))
    s12r,s13r,s23r=np.sqrt([s12,s13,s23])
    c12r,c13r,c23r=np.sqrt([1-s12,1-s13,1-s23])
    factor=s12r*c12r*s23r*c23r*s13r
    delta=None
    if factor>1e-10:
        sin_delta=J/(factor*c13r**2)
        cos_delta=(abs(U[1,0])**2-s12*c23r**2-c12r**2*s23*s13)/(2*factor)
        delta=float(math.degrees(math.atan2(sin_delta,cos_delta))%360)
    values.update(mixing_defined=True,mixing_blocker=None,
                  sin2_theta12=s12,sin2_theta13=s13,sin2_theta23=s23,
                  theta12_deg=angles[0],theta13_deg=angles[1],theta23_deg=angles[2],
                  J_CP=J,delta_CP_deg=delta,
                  Takagi_relative_residual=residual,
                  PMNS_ordering='columns_in_sorted_Takagi_mass_order')
    matrices={'Takagi_U':Un,'charged_lepton_left_U':Ue,'PMNS_U':U}
    return values,matrices


def run_rough_case(model: str, pair:PreparedPair, output_dir:Path, *,
                   mu_low:float=173.,vev:float=246.22,overwrite:bool=False,
                   allow_synthetic:bool=False,
                   allow_projection_residual:bool=False) -> dict:
    """Existing Workstream C common-MS calculation + reproducible observables."""
    output_dir=Path(output_dir)
    bmeta,barray,_,_=_load_pair(pair.background,B_FORMAT)
    if bmeta.get('synthetic_fixture',False) and not allow_synthetic:
        raise ValueError('Synthetic C fixture must not enter the genuine rough-results tree')
    if output_dir.exists() and any(output_dir.iterdir()) and not overwrite:
        raise FileExistsError(f'Existing Stream3 result; use --overwrite: {output_dir}')
    stage=output_dir.with_name(output_dir.name+'.partial')
    if stage.exists():shutil.rmtree(stage)
    stage.mkdir(parents=True)
    try:
        # The only physical matching/RGE calculation is the existing C runner.
        result=run_case(wilson_manifest=pair.wilson,background_manifest=pair.background,
                        output_dir=stage,mode='rge_improved',mu_low=mu_low,vev=vev,
                        match_only=False,overwrite=False,
                        allow_projection_residual=allow_projection_residual)
        if result['SMEFT_running']['success'] is not True:
            raise RuntimeError('Existing SM+Weinberg numerical RGE did not return success')
        with np.load(stage/'C5_smeft_low.npz',allow_pickle=False) as d:
            low={name:np.asarray(d[name]).copy() for name in d.files}
        obs,matrix=neutrino_observables(low['m_nu_GeV'],barray['ye'])
        if not np.allclose(low['mass_singular_values_eV'],obs['masses_eV'],rtol=1e-8,atol=1e-13):
            raise RuntimeError('Independent sorted masses disagree with original C SVD')
        # The observable basis diagnostics are appended without altering C5.
        np.savez_compressed(stage/'C5_smeft_low.npz',**low,**matrix)
        source_residuals=result['matching_residuals']
        max_residual=max(float(source_residuals['already_evolved_C5']),
                         float(source_residuals['finite_scalar_bubble']))
        is_nonweinberg=max_residual>1e-8
        if is_nonweinberg and not allow_projection_residual:
            raise RuntimeError('Non-Weinberg projection prohibited: residual='+str(max_residual))
        output_status=(PROJECTED_STATUS if is_nonweinberg
                       else 'SyntheticFixtureSmokeTest' if bmeta['synthetic_fixture'] else STATUS)
        obs.update(format='t3-rough-stream3-observables-v1',
                   status=output_status,
                   nonweinberg_projection_diagnostic_only=bool(is_nonweinberg),
                   source_Weinberg_relative_projection_residual=float(source_residuals['already_evolved_C5']),
                   scalar_bubble_Weinberg_relative_projection_residual=float(source_residuals['finite_scalar_bubble']),
                   not_a_gauge_invariant_SMEFT_C5_if_nonweinberg=bool(is_nonweinberg),
                   model=model,mu_low_gev=float(mu_low),vev_gev=float(vev),
                   mass_convention='m_nu=-(v^2/2)*C5_low_GeV^-1',
                   charged_lepton_rotation='Left eigenvectors of ye(MS) ye(MS)^dagger; invariant at one-loop in SM',
                   m_nu_GeV=_serialized_complex(low['m_nu_GeV']))
        _json(stage/'observables.json',obs)
        result['repository_main_inspected_readonly']='25eb5e13d09dd2f138176d4e36c4fc65edfa4bb6'
        result['underlying_C_status']=result['status']
        result['status']=obs['status']
        result['classification']=obs['status']
        result['input_producer_sha256']=pair.provenance
        result['benchmark_approximation']={
            'mode':'rge_improved',
            'other_independently_unavailable_finite_terms_assumed_zero':True,
            'terms_omitted':list(OMITTED),
            'one_common_MF_all_fermions':True,'one_common_MS_all_scalars':True,
            'C5_EFT1_already_evolved_and_retained':True,
            'direct_LLSS_to_LLHH_log_readded':False,
            'not_independently_certified':True,
            'allow_nonweinberg_projection_residual':bool(allow_projection_residual),
            'gauge_invariant_Weinberg_purity_below_1e_minus8':not is_nonweinberg,
            'max_relative_nonWeinberg_projection_residual':max_residual,
            'nonweinberg_prediction_not_valid_SMEFT':bool(is_nonweinberg)}
        if is_nonweinberg:
            result['unresolved'].append(
                'Large non-Weinberg tensor components were discarded by diagnostic projection;'
                ' this is not a valid gauge-invariant SMEFT Wilson prediction')
        result['observables_file']='observables.json'
        result['scalar_matching_status']='FullTensorPairBubbleOnly'
        result['output_npz_sha256']={filename:_digest(stage/filename) for filename in
            ('C5_smeft_at_MS.npz','C5_smeft_low.npz','scalar_mass_basis.npz')}
        _json(stage/'manifest.json',result)
        if output_dir.exists():
            shutil.rmtree(output_dir)
        stage.rename(output_dir)
        return {'model':model,'status':obs['status'],'masses_eV':obs['masses_eV'],
                'dm21_sq_eV2':obs['dm21_sq_eV2'],'dm31_sq_eV2':obs['dm31_sq_eV2'],
                'dm32_sq_eV2':obs['dm32_sq_eV2'],
                'mixing_defined':obs['mixing_defined'],
                'sin2_theta12':obs['sin2_theta12'],
                'sin2_theta13':obs['sin2_theta13'],
                'sin2_theta23':obs['sin2_theta23'],
                'mu_f_gev':result['mu_f_gev'],'mu_s_gev':result['mu_s_gev'],
                'mu_low_gev':result['mu_low_gev'],'output_manifest':str(output_dir/'manifest.json'),
                'scalar_mass_kind':result['scalar_mass_kind'],
                'scalar_eigenstates_integrated_out':result['scalar_eigenstates_integrated_out'],
                'omitted_terms':list(OMITTED)}
    except Exception:
        if stage.exists():shutil.rmtree(stage)
        raise



# T3SequentialBatchNumerics independent reference
t3sequentialbatchnumerics__doc = 'Source-traceable, *conditional* all-16 T3 sequential LLSS numerical handoff.\n\nPhysics retained here: UV -> all F -> EFT1(S1,S2), direct LLSS-to-Weinberg\none-loop logarithm, simultaneous all-scalar finite bubble, optional SMEFT RGE.\nThe independent one-loop hard matching is NOT calculated in this module.\n\nThis module deliberately does not infer an unknown Matchete GammaCC/Weyl factor,\nconvert conditional coefficients into physically certified masses, or supply\nmissing operators. It validates both freshly computed and archived outputs.\n'

from dataclasses import dataclass
from hashlib import sha256
import json
import math
from pathlib import Path
from typing import Any, Mapping

import numpy as np

ALPHAS: dict[str, tuple[int, ...]] = {
    "A": (-4, -2, 0), "B": (-3, -1, 1), "C": (-3, -1, 1),
    "D": (-2, 0, 2), "E": (-4, -2, 0, 2),
}
MODEL_DIMENSIONS = {"A": (1, 3, 2), "B": (2, 2, 1),
                    "C": (2, 2, 3), "D": (3, 1, 2), "E": (3, 3, 2)}
t3sequentialbatchnumerics__MODELS = tuple(f"{family}_{alpha:+d}" for family, numbers in ALPHAS.items()
               for alpha in numbers)
DEFAULT_MODELS = ("D_+2", "A_-4", "B_-1")
MIXED = frozenset(("B_-1", "C_-1"))
t3sequentialbatchnumerics__SELF = frozenset(("A_-2", "A_+0", "D_-2", "D_+0", "E_-2", "E_+0"))
ARCHIVED_REL = Path("output/general_observable/lo_joint_scalar_matching/") / (
    "exploratory_all16_v6/C5_per_unknown_NGamma_exploratory")
EXPECTED_ARCHIVED_FORMAT = "t3-conditional-c5-per-unknown-gammacc-mixed-split-v6"
t3sequentialbatchnumerics__FORMAT = "t3-first-batch-conditional-sequential-llss-v1"


class PhysicsInputError(ValueError):
    """Missing/invalid source evidence; never substitute a synthetic result."""


def normalize_model(model: str) -> str:
    text = model.strip()
    if "_" not in text:
        raise PhysicsInputError(f"Invalid model name: {model}")
    family, suffix = text.split("_", 1)
    if family not in ALPHAS:
        raise PhysicsInputError(f"Invalid model family: {family}")
    if suffix.startswith("m"):
        suffix = "-" + suffix[1:]
    elif suffix.startswith("p"):
        suffix = "+" + suffix[1:]
    try:
        result = f"{family}_{int(suffix):+d}"
    except ValueError as exc:
        raise PhysicsInputError(f"Invalid alpha: {model}") from exc
    if result not in t3sequentialbatchnumerics__MODELS:
        raise PhysicsInputError(f"Not one of the 16 T3 models: {result}")
    return result


def model_tag(model: str) -> str:
    return normalize_model(model).replace("+", "p").replace("-", "m")


def mass_class(model: str) -> str:
    model = normalize_model(model)
    return "mixed" if model in MIXED else "self_bilinear" if model in t3sequentialbatchnumerics__SELF else "ordinary"


def read_json(path: Path) -> dict[str, Any]:
    path = Path(path)
    if not path.is_file():
        raise PhysicsInputError(f"Required source missing: {path}")
    try:
        obj = json.loads(path.read_text(encoding="utf-8-sig"))
    except (OSError, UnicodeError, ValueError) as exc:
        raise PhysicsInputError(f"Invalid source JSON {path}: {exc}") from exc
    if not isinstance(obj, dict):
        raise PhysicsInputError(f"JSON object expected: {path}")
    return obj


def fingerprint(path: Path) -> str:
    h = sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def matrix(raw: Any, label: str) -> np.ndarray:
    if not isinstance(raw, Mapping) or not {"real", "imag"} <= raw.keys():
        raise PhysicsInputError(f"{label}: missing complex real/imag representation")
    try:
        a = np.asarray(raw["real"], dtype=float)
        b = np.asarray(raw["imag"], dtype=float)
    except (TypeError, ValueError) as exc:
        raise PhysicsInputError(f"{label}: invalid complex entries") from exc
    if a.shape != (3, 3) or b.shape != (3, 3):
        raise PhysicsInputError(f"{label}: C5 must have 3x3 flavour axes")
    c = a + 1j * b
    if not np.isfinite(c).all():
        raise PhysicsInputError(f"{label}: nonfinite C5")
    return c


def encoded(z: np.ndarray) -> dict[str, Any]:
    return {"real": z.real.tolist(), "imag": z.imag.tolist()}


def _real_quantity(raw: Any, label: str) -> float:
    if isinstance(raw, bool) or raw is None:
        raise PhysicsInputError(f"{label}: numerical value required")
    try:
        x = float(raw)
    except (TypeError, ValueError) as exc:
        raise PhysicsInputError(f"{label}: invalid number") from exc
    if not math.isfinite(x):
        raise PhysicsInputError(f"{label}: nonfinite number")
    return x


def assemble_llss(*, model: str, leading_raw: dict, bubble_raw: dict,
                  total_raw: dict, projection_residual: Any,
                  scale_residual: Any, vev_gev: float = 246.22,
                  normalization_factor: float = 1.0) -> dict[str, Any]:
    """Reassemble and check LLSS sector; no independent hard C5 is inferred.

    ``normalization_factor`` is an *explicit choice*. By default the stored
    convention is per unit unknown signed N_GammaCC.
    """
    model = normalize_model(model)
    vev = _real_quantity(vev_gev, "vev_gev")
    factor = _real_quantity(normalization_factor, "normalization_factor")
    if vev <= 0 or factor == 0:
        raise PhysicsInputError("vev must be positive and factor nonzero")
    leading = matrix(leading_raw, "LLSS direct logarithm")
    bubble = matrix(bubble_raw, "LLSS scalar bubble")
    total = matrix(total_raw, "LLSS total")
    den = max(float(np.linalg.norm(total)), 1e-40)
    closure = float(np.linalg.norm(total - leading - bubble) / den)
    symmetry = float(np.linalg.norm(total - total.T) / den)
    if closure > 1e-8 or symmetry > 1e-8:
        raise PhysicsInputError(f"{model}: C5 invalid (closure={closure}, symmetry={symmetry})")
    projection = _real_quantity(projection_residual, "projection_residual")
    scale = _real_quantity(scale_residual, "scale_residual")
    if projection < 0 or scale < 0 or projection > 1e-8 or scale > 1e-7:
        raise PhysicsInputError(f"{model}: Ward/scale check failed: {projection}, {scale}")
    z = total * factor
    # Singular values are Takagi magnitudes for symmetric complex matrices.
    masses = np.sort(np.linalg.svd(z, compute_uv=False) * vev**2 / 2 * 1e9)
    return {
        "model": model, "mass_class": mass_class(model),
        "status": "ConditionalLLSSContributionComputed",
        "C5_LLSS_total_GeV_inverse": encoded(z),
        "C5_LLSS_direct_log_GeV_inverse": encoded(leading * factor),
        "C5_LLSS_joint_scalar_bubble_GeV_inverse": encoded(bubble * factor),
        "C5_LLSS_frobenius_GeV_inverse": float(np.linalg.norm(z)),
        "masses_eV_per_abs_unknown_NGamma": masses.tolist(),
        "vev_GeV": vev,
        "explicit_assumed_spinor_factor": factor,
        "C5_relative_closure_residual": closure,
        "C5_relative_symmetry_residual": symmetry,
        "SU2_Weinberg_projection_residual": projection,
        "matching_scale_cancellation_residual": scale,
        "all_heavy_fermions_integrated_before_scalars": True,
        "both_scalar_multiplets_integrated_together_in_LLSS_bubble": True,
        "hard_one_loop_matching_independently_computed": False,
        "complete_C5": False,
        "model_specific_absolute_SU2_and_spinor_normalization_certified": False,
        "physical_neutrino_masses_certified": False,
    }


def from_archived_v6(path: Path, *, expected_model: str,
                     vev_gev: float, normalization_factor: float) -> dict[str, Any]:
    """Re-evaluate existing source-backed v6 matrices; never rerun matching."""
    obj = read_json(path)
    model = normalize_model(expected_model)
    if obj.get("model") != model or obj.get("format") != EXPECTED_ARCHIVED_FORMAT:
        raise PhysicsInputError(f"{model}: incorrect archived model/format")
    if obj.get("complete_one_loop_C5_certified") is not False or (
            obj.get("physical_C5_certified") is not False):
        raise PhysicsInputError(f"{model}: unexpected archive certification state")
    response = obj.get("response")
    if not isinstance(response, dict) or response.get("model_source_boundary_sha256") is None:
        raise PhysicsInputError(f"{model}: missing source provenance")
    if response.get("status") != "ConditionalOneLoopLLSSResponse_PerUnitUncertifiedSpinorNormalization":
        raise PhysicsInputError(f"{model}: wrong LLSS response status")
    for key in ("mu_f_gev", "mu_s_gev"):
        _real_quantity(response.get(key), key)
    if not float(response["mu_f_gev"]) > float(response["mu_s_gev"]) > 0:
        raise PhysicsInputError(f"{model}: inconsistent matching scale ordering")
    row = assemble_llss(
        model=model,
        leading_raw=response["C5_EFT1_induced_leading_log_per_N_gev_inverse"],
        bubble_raw=response["C5_joint_scalar_finite_bubble_per_N_gev_inverse"],
        total_raw=response["C5_LLSS_total_one_loop_per_N_gev_inverse"],
        projection_residual=max(response["weinberg_beta_projection_residual"],
                                response["weinberg_bubble_projection_residual"]),
        scale_residual=response["relative_matching_scale_cancellation_residual"],
        vev_gev=vev_gev, normalization_factor=normalization_factor,
    )
    row.update({
        "source_mode": "archived_v6_provisional_LLSS_revalidated_no_new_matching",
        "model_source_boundary_sha256": response["model_source_boundary_sha256"],
        "source_json_sha256": fingerprint(path),
        "mu_F_GeV": float(response["mu_f_gev"]),
        "mu_S_GeV": float(response["mu_s_gev"]),
        "scalar_basis_certified": False,
        "matchete_to_RGBeta_quartic_map_certified": False,
    })
    reference = obj.get("numerical_metrics", {}).get(
        "conditional_neutrino_mass_singular_values_eV_per_abs_N")
    if reference is not None and vev_gev == 246.22 and normalization_factor == 1:
        a = np.sort(np.asarray(reference, dtype=float))
        b = np.asarray(row["masses_eV_per_abs_unknown_NGamma"])
        if a.shape != (3,) or not np.allclose(a, b, rtol=1e-10, atol=1e-15):
            raise PhysicsInputError(f"{model}: archived numerical metrics differ from recomputed Takagi magnitudes")
    return row


def from_dynamic_case(result: dict[str, Any], *, model: str,
                      vev_gev: float, normalization_factor: float,
                      with_smeft: bool) -> dict[str, Any]:
    """Consume a compatible saved conditional leading-log evaluation.

    The EFT1-on, Wilson-on, SMEFT-off case is always ``110``. SMEFT running
    is optional and is reported separately from the C5 scalar threshold.
    """
    if result.get("model") != normalize_model(model) or (
            result.get("status") != "ExploratoryGeneralLLSSComputed"):
        raise PhysicsInputError(f"{model}: invalid source-backed dynamic LLSS result")
    cases = result.get("cases")
    if not isinstance(cases, dict) or "110" not in cases:
        raise PhysicsInputError(f"{model}: missing EFT1-on/Wilson-on case 110")
    case = cases["110"]
    c5 = case.get("c5_at_scalar_threshold")
    row = assemble_llss(
        model=model,
        leading_raw=case["c5_eft1_leading_log"],
        bubble_raw=case["c5_scalar_finite_bubble"],
        total_raw=c5,
        projection_residual=case["weinberg_projection_residual"],
        scale_residual=case["matching_scale_cancellation_residual"],
        vev_gev=vev_gev, normalization_factor=normalization_factor,
    )
    row.update({
        "source_mode": "fresh_python_full_general_LLSS_source_matched_to_reference",
        "source_boundary_sha256": result.get("source_boundary_sha256"),
        "running_state_sha256": result.get("running_state_sha256"),
        "scalar_basis_certified": False,
        "matchete_to_RGBeta_quartic_map_certified": False,
    })
    if with_smeft:
        low = cases.get("111")
        if not isinstance(low, dict) or not low.get("smeft_running_on"):
            raise PhysicsInputError(f"{model}: SMEFT-on case 111 missing")
        low_masses = low.get("masses_ev_ascending")
        if low_masses is None:
            raise PhysicsInputError(f"{model}: low scale masses missing")
        vals = np.asarray(low_masses, dtype=float)
        if vals.shape != (3,) or not np.isfinite(vals).all() or (vals < 0).any():
            raise PhysicsInputError(f"{model}: invalid low-scale masses")
        row["smeft_evolved_masses_eV_per_abs_unknown_NGamma"] = (
            np.sort(vals * abs(normalization_factor)).tolist())
    return row


def dminus2_existing_reference(path: Path) -> dict[str, Any]:
    """Read-only status of the LOCAL completed reference; never changes it."""
    if not path.is_file():
        return {"status": "NotPresentOnThisMachine", "manifest": str(path)}
    doc = read_json(path)
    fields = ("scalar_one_loop_matched", "fixed_order_c5_candidate_assembled",
              "nf1_simple_pole_cancellation_verified", "boundary_hashes_unchanged")
    good = doc.get("model") == "D_-2" and (
        doc.get("status") == "SequentialC5BenchmarkReproduced_ProvisionalNormalization") and (
        all(doc.get(name) is True for name in fields))
    masses = doc.get("neutrino_masses_eV")
    if good:
        good = (isinstance(masses, list) and len(masses) == 3 and
                all(isinstance(x, (int, float)) and math.isfinite(x) and x >= 0 for x in masses))
    return {"status": "PassedLocalDMinus2Reference" if good else "NotVerified",
            "manifest": str(path), "sha256": fingerprint(path),
            "neutrino_masses_eV": masses if good else None}


# RunGeneralT3Observable independent reference
rungeneralt3observable__doc = 'All-16 general-T3 numerical observable orchestration (conditional one-scale C5).\n\nRun from project root:\n\n    python -X utf8 -m validation.matching.ReferenceContracts --all       --canonical-run-id full16_general_v1       --generate-symbolic --generate-matching       --output-root output/general_observable/all16_v1\n\nThe general model inventory and beta functions come from the existing canonical\nfull-general symbolic exports. The UV and EFT1 RGEs use the existing numerical\nrunners, and the Matchete one-scale C5 uses GeneralT3FlavourC5. This module\nadds no new beta functions or matching formulas.\n\nIMPORTANT: The C5 is *conditional direct one-scale* matching. It is NOT\nfermion-first EFT1 Wilson matching, Wilson evolution, a full renormalized\nsequential scalar threshold, or a certified Matchete/RGBeta coupling map.\nB_-1 and C_-1 reuse their archived one-scale mass-eigenstate Matchete\ncoefficient with a CONDITIONAL signed quartic dictionary.  Their physical\nMatchete/RGBeta normalization is NOT certified.\n'


import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys
import traceback
from typing import Any, Mapping

import numpy as np

from validation.matching.fermion.reference_kernels import ALL as rungeneralt3observable__MODELS
from validation.matching.fermion.reference_kernels import MIXED as rungeneralt3observable__MIXED
from validation.matching.fermion.reference_kernels import runt3generalmatchetematching__tag as tag

ROOT = Path(__file__).resolve().parents[2]
rungeneralt3observable__FORMAT = "t3-general-all16-numerical-observables-v1"
C5_STATUS = "ProvisionalDirectMatching_NotFullEFT1"
SM_NAMES = ("gY", "g2", "g3", "lambdaH")


def json_load(path: Path) -> dict[str, Any]:
    obj = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(obj, dict):
        raise ValueError(f"Expected JSON object: {path}")
    return obj


def json_save(path: Path, value: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def source_hash(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def encode(obj: Any) -> Any:
    if isinstance(obj, np.ndarray):
        return encode(obj.tolist())
    if isinstance(obj, np.generic):
        return encode(obj.item())
    if isinstance(obj, complex):
        return {"real": float(obj.real), "imag": float(obj.imag)}
    if isinstance(obj, (tuple, list)):
        return [encode(x) for x in obj]
    if isinstance(obj, Mapping):
        return {str(k): encode(v) for k, v in obj.items()}
    return obj


def rungeneralt3observable__complex_matrix(matrix: np.ndarray) -> list[list[dict[str, float]]]:
    array = np.asarray(matrix, dtype=complex)
    if array.shape != (3, 3) or not np.isfinite(array).all():
        raise ValueError("Expected finite complex 3x3 matrix")
    return encode(array)


def flatten_parameter(name: str, value: Any):
    """Long-form CSV rows: parameter key, real value, imaginary value."""
    if isinstance(value, Mapping) and set(value) == {"real", "imag"}:
        re, im = value["real"], value["imag"]
        if not isinstance(re, (int, float)) or not isinstance(im, (int, float)):
            raise ValueError(f"Non-scalar complex value in {name}")
        yield name, float(re), float(im)
    elif isinstance(value, (list, tuple)):
        for i, entry in enumerate(value, start=1):
            yield from flatten_parameter(f"{name}[{i}]", entry)
    elif isinstance(value, (float, int)):
        yield name, float(value), 0.0
    else:
        raise ValueError(f"Unexpected serialized parameter {name}: {type(value)}")


def save_samples(path: Path, result: Any, state_values: Any) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.writer(output)
        writer.writerow(["mu_gev", "parameter", "real", "imag"])
        for i, mu in enumerate(result.mu_gev):
            values = state_values(result.state_at_index(i))
            for name, value in sorted(values.items()):
                for entry, re, im in flatten_parameter(name, value):
                    if not np.isfinite((re, im)).all():
                        raise ValueError(f"Nonfinite running parameter {entry} at mu={mu}")
                    writer.writerow([float(mu), entry, re, im])
                    count += 1
    return count


def diagonal(values: tuple[float, float, float]) -> list[list[float]]:
    return [[float(values[i]) if i == j else 0.0 for j in range(3)]
            for i in range(3)]


def illustrative_overrides(uv_payload: Mapping[str, Any], mu_f: float,
                           mu_s: float) -> dict[str, Any]:
    """Controlled CP-real benchmark; all allowed UV parameter keys still exist.

    Only explicit starting values are chosen here. No interaction is removed
    from the symbolic inventory or from the RGEs. The CP-real subspace does
    not validate complex self-bilinear matching.
    """
    from Numerical.State import spec_for

    betas = uv_payload.get("report_betas")
    if not isinstance(betas, Mapping):
        raise ValueError("Missing UV coupling registry")
    ans: dict[str, Any] = {
        "g3": 0.765492,
        "yu": diagonal((1e-5, 0.003, 0.5)),
        "y1": diagonal((0.0004, 0.0004, 0.0004)),
        "y2": diagonal((0.0004, 0.0004, 0.0004)),
        "MF": diagonal((1.5 * mu_f, 1.8 * mu_f, 2.0 * mu_f)),
    }
    for name in betas:
        if name in ("y1Conj", "y2Conj"):
            ans[name] = diagonal((0.0004, 0.0004, 0.0004))
        elif name.startswith("muT3General"):
            ans[name] = 0.02 * mu_s ** 2
        elif (spec_for(name).kind == "complex"
              and name not in ans):
            ans[name] = 0.01
    return {key: val for key, val in ans.items() if key in betas}


def user_overrides(path: Path | None, model: str) -> dict[str, Any]:
    if path is None:
        return {}
    obj = json_load(path)
    if "shared" not in obj and "models" not in obj:
        return obj
    if set(obj) - {"shared", "models"}:
        raise ValueError("Override file with shared/models has unknown top-level keys")
    shared = obj.get("shared", {})
    models = obj.get("models", {})
    if not isinstance(shared, dict) or not isinstance(models, dict):
        raise ValueError("shared and models must be JSON objects")
    if set(models) - set(rungeneralt3observable__MODELS):
        raise ValueError("Unknown model override keys: " + str(set(models) - set(rungeneralt3observable__MODELS)))
    local = models.get(model, {})
    if not isinstance(local, dict):
        raise ValueError(f"Overrides for {model} must be an object")
    return {**shared, **local}


def hierarchy_diagnostics(uv_at_f: Any, eft_at_s: Any,
                          mu_f: float, mu_s: float) -> dict[str, Any]:
    masses = np.sort(np.linalg.svd(np.asarray(uv_at_f.MF, dtype=complex),
                                   compute_uv=False))
    scalar_sq = (float(eft_at_s.mS1Sq), float(eft_at_s.mS2Sq))
    scalar_mass = [float(np.sqrt(v)) if v > 0 else None for v in scalar_sq]
    return {
        "grouped_fermion_matching_scale_gev": mu_f,
        "heavy_fermion_singular_masses_at_F_gev": masses.tolist(),
        "all_fermion_masses_above_mu_F": bool(np.all(masses > mu_f)),
        "scalar_matching_scale_gev": mu_s,
        "unbroken_scalar_mass_parameters_at_S_gev": scalar_mass,
        "all_unsplit_scalar_masses_above_mu_S": bool(all(
            v is not None and v > mu_s for v in scalar_mass)),
        "scalar_mixed_or_self_bilinear_mass_basis_checked": False,
        "note": "Scalar masses are unbroken unsplit parameters, not all physical eigenmasses",
    }


def coefficient_path(model: str, matching_dir: Path, generate: bool,
                     wolframscript: str) -> Path:
    folder = matching_dir / tag(model)
    candidate = folder / "c5_coefficient.txt"
    status_path = folder / "general_matching_status.json"

    def ready() -> bool:
        if not status_path.is_file() or not candidate.is_file() or candidate.stat().st_size == 0:
            return False
        state = json_load(status_path)
        return (state.get("model") == model and state.get("status") == "Matched"
                and state.get("matching_scheme") in
                ("FullGeneralUnsplitMatcheteOneScaleCandidate",
                 "FullGeneralSelfBilinearRealMassEigenfieldsOneScaleCandidate"))

    if not ready() and generate:
        from validation.matching.fermion.reference_kernels import run_model
        run_model(model, matching_dir, wolframscript, reuse=False)
    if not ready():
        raise FileNotFoundError(f"{model}: no validated general one-scale Matchete result at {candidate}; "
                                "use --generate-matching or --matching-dir")
    return candidate


def run_one(model: str, args: argparse.Namespace) -> dict[str, Any]:
    """Execute UV, EFT1, conditional direct C5, and SM running in one pass."""
    from Numerical.Pipeline import (
        _state_values, initial_state, load_canonical_general_exports,
    )
    from Numerical.running import run_uv_segment
    from Numerical.Pipeline import build_intermediate_scalar_boundary
    from Numerical.running import run_intermediate_scalar_segment
    from Numerical.State import pack_intermediate_scalar_state

    folder = args.output_root / tag(model)
    folder.mkdir(parents=True, exist_ok=True)
    row: dict[str, Any] = {"model": model, "output_folder": str(folder),
                           "rge_status": "NotRun", "c5_status": "NotRun"}
    stage = "load_general_symbolic_RGE"
    try:
        uv_data, eft_data, provenance = load_canonical_general_exports(
            model, args.canonical_run_id, generate=args.generate_symbolic,
            wolframscript=args.wolframscript,
        )
        benchmark = (illustrative_overrides(uv_data, args.mu_f, args.mu_s)
                     if args.benchmark == "illustrative-real" else {})
        benchmark.update(user_overrides(args.initial_json, model))
        stage = "UV_initial_state"
        _, initial = initial_state(uv_data, mu_uv=args.mu_uv,
                                   mu_f=args.mu_f, mu_s=args.mu_s,
                                   overrides=benchmark)
        stage = "UV_numerical_RGE"
        uv = run_uv_segment(initial, uv_data, args.mu_f,
                            save_scales_gev=np.geomspace(args.mu_uv, args.mu_f, args.uv_points),
                            rtol=args.rtol, atol=args.atol)
        stage = "fermion_boundary_renormalisable_only"
        boundary = build_intermediate_scalar_boundary(uv.final_state)
        _, layout = pack_intermediate_scalar_state(boundary)
        beta_names = set(eft_data.get("report_betas", {}))
        if beta_names != set(layout.names):
            raise ValueError("EFT1 RGE/state mismatch: missing="
                             + repr(sorted(beta_names - set(layout.names)))
                             + ", extra=" + repr(sorted(set(layout.names) - beta_names)))
        stage = "EFT1_numerical_renormalisable_RGE"
        eft = run_intermediate_scalar_segment(
            boundary, eft_data, args.mu_s,
            save_scales_gev=np.geomspace(args.mu_f, args.mu_s, args.eft1_points),
            rtol=args.rtol, atol=args.atol)
        diag = hierarchy_diagnostics(uv.final_state, eft.final_state,
                                     args.mu_f, args.mu_s)
        running = {
            "model": model,
            "status": "NumericalRenormalisableRunningOnly",
            "general_matching_performed": False,
            "scales_gev": {"UV": args.mu_uv, "F": args.mu_f, "S": args.mu_s},
            "uv_solver": {"success": uv.solver_success, "nfev": uv.nfev},
            "eft1_solver": {"success": eft.solver_success, "nfev": eft.nfev},
            "uv_initial": _state_values(uv.initial_state),
            "uv_at_fermion_threshold": _state_values(uv.final_state),
            "eft1_at_fermion_threshold": _state_values(boundary),
            "eft1_at_scalar_threshold": _state_values(eft.final_state),
            "symbolic_provenance": provenance,
            "physical_mass_parameters_available": False,
            "basis_mapping_required_for_physical_interpretation": True,
            "illustrative_benchmark": args.benchmark == "illustrative-real",
            "input_override_keys": sorted(benchmark),
            "hierarchy_diagnostics": diag,
            "eft1_wilson_running_performed": False,
        }
        json_save(folder / "running.json", running)
        row["uv_trajectory_entries"] = save_samples(folder / "uv_running.csv", uv, _state_values)
        row["eft1_trajectory_entries"] = save_samples(folder / "eft1_running.csv", eft, _state_values)
        row["rge_status"] = "Success"
        row["rge_output"] = str(folder / "running.json")
        row["uv_coupling_names"] = len(uv_data["report_betas"])
        row["eft1_coupling_names"] = len(eft_data["report_betas"])
        row["hierarchy"] = diag
        json_save(folder / "inventory.json", {
            "model": model, "format": rungeneralt3observable__FORMAT,
            "uv_coupling_keys": sorted(uv_data["report_betas"]),
            "eft1_coupling_keys": sorted(eft_data["report_betas"]),
            "source_provenance": provenance,
            "benchmark": args.benchmark,
            "override_keys": sorted(benchmark),
            "physical_Matchete_RGBeta_parameter_map_certified": False,
            "general_symmetry_basis_certification": False,
        })
    except Exception as exc:
        row["rge_status"] = "Failed"
        row["c5_status"] = "NotRun_RGEFailed"
        row["failure_stage"] = stage
        row["error"] = f"{type(exc).__name__}: {exc}"
        row["traceback"] = traceback.format_exc(limit=7)
        json_save(folder / "status.json", row)
        return row

    if args.no_c5:
        row["c5_status"] = "NotRequested"
        json_save(folder / "status.json", row)
        return row
    stage = "Matchete_general_one_scale_matching"
    try:
        from validation.matching.NativeCoefficients import GeneralT3FlavourC5
        from Lagrangian.model.SymbolicStudy import expected_yukawa
        from Numerical.Pipeline import (
            build_final_sm_boundary, build_sm_weinberg_initial_conditions,
        )
        from Numerical.running.SMEFT import evolve_sm_weinberg
        from Numerical.observables.Neutrinos import numerical_neutrino_mass_matrix
        from Numerical.observables.Neutrinos import charged_lepton_mass_basis_matrix
        from Numerical.observables.Neutrinos import calculate_neutrino_observables

        if model in rungeneralt3observable__MIXED:
            from validation.matching.NativeCoefficients import GeneralT3MixedFlavourC5
            matcher = GeneralT3MixedFlavourC5(model, source_dir=args.mixed_source_dir)
            coeff = matcher.coefficient_path
        else:
            coeff = coefficient_path(model, args.matching_dir,
                                     args.generate_matching, args.wolframscript)
            matcher = GeneralT3FlavourC5(model, coeff, wolframscript=args.wolframscript)
            expected = expected_yukawa(model)
            if expected and expected not in matcher.required_yukawas:
                raise RuntimeError(f"{model}: symbolic C5 omits allowed conjugate Yukawa {expected}")
        c5 = np.asarray(matcher.evaluate(uv.final_state, eft.final_state), dtype=complex)
        if c5.shape != (3, 3) or not np.isfinite(c5).all():
            raise ValueError("Matchete result is not a finite 3x3 C5")
        if not np.allclose(c5, c5.T, rtol=1e-10, atol=1e-25):
            raise ValueError("Matchete C5 fails Majorana symmetry")
        sm_boundary = build_final_sm_boundary(eft.final_state)
        initial_sm = build_sm_weinberg_initial_conditions(sm_boundary, c5)
        matched: dict[str, Any] = {
            "model": model, "status": C5_STATUS,
            "matching_kind": matcher.last_diagnostics.get(
                "matching_kind", "general-Matchete-one-scale-flavour-C5"),
            "running_input": str(folder / "running.json"),
            "coefficient": str(coeff),
            "coefficient_sha256": source_hash(coeff),
            "hbar_value": float(matcher.hbar_value),
            "C5_at_scalar_threshold": rungeneralt3observable__complex_matrix(c5),
            "c5_norm_at_scalar_gev_inv": float(np.linalg.norm(c5)),
            "general_c5_diagnostics": matcher.last_diagnostics,
            "coupling_mapping_assumptions": matcher.last_diagnostics.get(
                "quartic_basis_mapping_assumptions", []),
            "physical_general_c5_certified": False,
            "sequential_eft_wilson_matching_performed": False,
            "eft1_wilson_running_performed": False,
            "scalar_threshold_sequential_matching_performed": False,
            "low_energy_rge_status": "NotRun",
            "low_energy_rge_errors": [],
        }
        json_save(folder / "c5_conditional.json", matched)
        row["c5_status"] = "ThresholdC5Available"
        row["c5_output"] = str(folder / "c5_conditional.json")

        stage = "SM_Weinberg_low_energy_RGE"
        try:
            evolved = evolve_sm_weinberg(initial_sm, args.mu_s, args.mu_low,
                                         rtol=args.sm_rtol, atol=args.sm_atol)
            mass_matrix = numerical_neutrino_mass_matrix(evolved.K, vev_gev=args.vev)
            lepton_basis_mass = charged_lepton_mass_basis_matrix(mass_matrix, evolved.ye)
            obs = calculate_neutrino_observables(lepton_basis_mass,
                                                 ordering=args.ordering)
            if obs.takagi_residual > 1e-7:
                raise RuntimeError("Unacceptable Takagi residual: " + str(obs.takagi_residual))
            matched.update({
                "low_energy_rge_status": "Success",
                "low_energy_rge_errors": [],
                "observables_scale_gev": float(args.mu_low),
                "C5_at_low_scale": rungeneralt3observable__complex_matrix(evolved.K),
                "neutrino_masses_ev": obs.masses_ev.tolist(),
                "delta_m21_sq_ev2": obs.delta_m21_sq_ev2,
                "delta_m31_sq_ev2": obs.delta_m31_sq_ev2,
                "delta_m32_sq_ev2": obs.delta_m32_sq_ev2,
                "pmns_abs": obs.pmns_abs.tolist(),
                "takagi_residual": obs.takagi_residual,
                "charged_lepton_basis_used": True,
            })
            json_save(folder / "c5_conditional.json", matched)
            row["c5_status"] = "ConditionalC5AndSMRunningSuccess"
            row["neutrino_masses_ev"] = obs.masses_ev.tolist()
        except (ValueError, RuntimeError, FloatingPointError, OverflowError) as exc:
            matched.update({"low_energy_rge_status": "LowEnergyRGEFailed_ThresholdOnly",
                            "low_energy_rge_errors": [f"{type(exc).__name__}: {exc}"],
                            "observables_scale_gev": float(args.mu_s),
                            "C5_at_low_scale": None})
            json_save(folder / "c5_conditional.json", matched)
            row["c5_status"] = "ThresholdC5Available_LowRunningFailed"
            row["low_energy_error"] = str(exc)

        if row["c5_status"] == "ConditionalC5AndSMRunningSuccess" and not args.no_plots:
            stage = "sample_C5_trajectory_and_plots"
            from Reports.plotting.PlotGeneralT3C5Running import run as plot_running
            plot_args = argparse.Namespace(
                running_json=folder / "running.json",
                c5_json=folder / "c5_conditional.json",
                output_dir=folder / "c5_trajectory",
                points=args.sm_points, mu_low=args.mu_low,
                vev=args.vev, rtol=args.sm_rtol, atol=args.sm_atol,
            )
            plot_summary = plot_running(plot_args)
            row["c5_trajectory_csv"] = str(folder / "c5_trajectory" / "c5_running.csv")
            row["c5_endpoint_relative_check"] = plot_summary.get(
                "sampled_vs_public_endpoint_rel")
    except Exception as exc:
        row["failure_stage"] = stage
        row["c5_error"] = f"{type(exc).__name__}: {exc}"
        row["traceback"] = traceback.format_exc(limit=9)
        if row["c5_status"] in ("NotRun", "ThresholdC5Available"):
            row["c5_status"] = "C5StageFailed"
        elif stage == "sample_C5_trajectory_and_plots":
            row["c5_status"] = "C5AndSMRunningSuccess_PlotFailed"
    json_save(folder / "status.json", row)
    return row


def select_models(args: argparse.Namespace) -> tuple[str, ...]:
    if args.model:
        result = (args.model,)
    elif args.models:
        result = tuple(dict.fromkeys(x.strip() for x in args.models.split(",") if x.strip()))
    else:
        result = tuple(rungeneralt3observable__MODELS)
    bad = set(result) - set(rungeneralt3observable__MODELS)
    if not result or bad:
        raise ValueError("Invalid model selection; unknown model(s): " + repr(sorted(bad)))
    return result


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=rungeneralt3observable__doc)
    select = p.add_mutually_exclusive_group()
    select.add_argument("--model", choices=rungeneralt3observable__MODELS)
    select.add_argument("--models", help="Comma-separated model names (default all 16)")
    select.add_argument("--all", action="store_true", help="Explicitly select all 16")
    p.add_argument("--list-models", action="store_true")
    p.add_argument("--canonical-run-id", default="full16_general_v1")
    p.add_argument("--generate-symbolic", action="store_true")
    p.add_argument("--generate-matching", action="store_true")
    p.add_argument("--matching-dir", type=Path, default=ROOT / "output/general_matchete_matching")
    p.add_argument("--mixed-source-dir", type=Path,
                   default=ROOT / "output/general_t3_mass_eigen_matchete/one_loop_probe",
                   help="Archived B(-1)/C(-1) mass-eigenstate Matchete C5 sources")
    p.add_argument("--output-root", type=Path,
                   default=ROOT / "output/general_observable/all16_v1")
    p.add_argument("--initial-json", type=Path,
                   help="Plain shared overrides, or {shared:{},models:{MODEL:{}}}; values override benchmark")
    p.add_argument("--benchmark", choices=("illustrative-real", "raw"),
                   default="illustrative-real",
                   help="Explicit CP-real illustrative inputs, or original runner baseline")
    p.add_argument("--mu-uv", type=float, default=1e7)
    p.add_argument("--mu-f", type=float, default=1e5)
    p.add_argument("--mu-s", type=float, default=1e3)
    p.add_argument("--mu-low", type=float, default=91.1876)
    p.add_argument("--uv-points", type=int, default=13)
    p.add_argument("--eft1-points", type=int, default=13)
    p.add_argument("--sm-points", type=int, default=41)
    p.add_argument("--rtol", type=float, default=1e-7)
    p.add_argument("--atol", type=float, default=1e-10)
    p.add_argument("--sm-rtol", type=float, default=1e-9)
    p.add_argument("--sm-atol", type=float, default=1e-21)
    p.add_argument("--vev", type=float, default=246.22)
    p.add_argument("--ordering", choices=("AUTO", "NO", "IO"), default="AUTO")
    p.add_argument("--wolframscript", default="wolframscript")
    p.add_argument("--no-c5", action="store_true")
    p.add_argument("--no-plots", action="store_true")
    return p


def main(argv: list[str] | None = None) -> int:
    p = build_parser()
    args = p.parse_args(argv)
    if args.list_models:
        print(" ".join(rungeneralt3observable__MODELS))
        return 0
    if not (np.isfinite([args.mu_uv, args.mu_f, args.mu_s, args.mu_low]).all()
            and args.mu_uv > args.mu_f > args.mu_s > args.mu_low > 0):
        p.error("Require finite mu_UV > mu_F > mu_S > mu_low > 0")
    if min(args.uv_points, args.eft1_points, args.sm_points) < 3:
        p.error("Each trajectory must have at least 3 sample points")
    if min(args.rtol, args.atol, args.sm_rtol, args.sm_atol) <= 0:
        p.error("ODE tolerances must be positive")
    try:
        models = select_models(args)
    except ValueError as exc:
        p.error(str(exc))
    args.output_root.mkdir(parents=True, exist_ok=True)
    rows = []
    for i, model in enumerate(models, start=1):
        print(f"[{i}/{len(models)}] {model}: running general UV/EFT1", flush=True)
        result = run_one(model, args)
        rows.append(result)
        print(f"    RGE: {result['rge_status']}; C5: {result['c5_status']}", flush=True)
        if result.get("error") or result.get("c5_error"):
            print("    " + str(result.get("error", result.get("c5_error"))), flush=True)
        json_save(args.output_root / "summary.json", {
            "format": rungeneralt3observable__FORMAT,
            "canonical_run_id": args.canonical_run_id,
            "benchmark": args.benchmark,
            "scales_gev": {"UV": args.mu_uv, "F": args.mu_f,
                           "S": args.mu_s, "low": args.mu_low},
            "selected_models": models,
            "rge_success_count": sum(x["rge_status"] == "Success" for x in rows),
            "conditional_c5_low_success_count": sum(
                x["c5_status"] in ("ConditionalC5AndSMRunningSuccess",
                                    "C5AndSMRunningSuccess_PlotFailed") for x in rows),
            "mixed_model_conditional_c5_count": sum(
                x["model"] in rungeneralt3observable__MIXED and x["c5_status"] in
                ("ConditionalC5AndSMRunningSuccess", "C5AndSMRunningSuccess_PlotFailed")
                for x in rows),
            "physically_certified_sequential_eft_count": 0,
            "matchete_rgbeta_coupling_dictionary_certified": False,
            "results": rows,
        })
    count = sum(x["rge_status"] == "Success" for x in rows)
    c5count = sum(x["c5_status"] in ("ConditionalC5AndSMRunningSuccess",
                                         "C5AndSMRunningSuccess_PlotFailed") for x in rows)
    print(f"General UV/EFT1: {count}/{len(models)}. Conditional C5+SM: "
          f"{c5count}/{len(models)}. Sequential EFT: 0 certified.", flush=True)
    # B/C(-1) missing generic C5 adapter is a known scoped limitation, not an RGE failure.
    failures = [x for x in rows if (x["rge_status"] != "Success" or
        (not args.no_c5 and x["model"] not in rungeneralt3observable__MIXED and
         x["c5_status"] != "ConditionalC5AndSMRunningSuccess"))]
    return 1 if failures else 0



def _v59_entry_RunGeneralT3Observable():
    sys.exit(main())

