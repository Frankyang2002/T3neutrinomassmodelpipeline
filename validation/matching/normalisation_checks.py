"""Independent validation calculations: normalisation checks.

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
from dataclasses import dataclass
import hashlib
import json
import re
import subprocess
import tempfile
from typing import Any, Mapping
import math
from pathlib import Path
import numpy as np
CHANNEL_FACTORS = {
    'native:lambdaT3': math.sqrt(3.0),
    'general:lambdaHHdagS2S2': 2.0,
    'general:lambdaHHdagS1barS1bar': 2.0,
}
import sys
from Numerical.running.Wilson import MODELS as runt3_general_wilson_normalization_audit_MODELS
from Numerical.running.Wilson import tag
from Numerical.running.Wilson import verify_batch
from Numerical.running.Wilson import read_json as runt3_general_wilson_normalization_audit_read_json
from Numerical.running.Wilson import save_json
from Numerical.running.Wilson import digest
from validation.rge.wilson.TransportReference import verified_source_path

# Source polynomial/chirality conventions (not an absolute spinor normalization).
from common.MatchingSource import matching_source, matching_source_digest

from collections import Counter
from hashlib import sha256
import math
from pathlib import Path
import re
from typing import Any, Mapping

import numpy as np

from validation.rge.mixed_wilson_tensors import generalt3wilsonpolynomialbatch__FORMAT as BRIDGE_FORMAT
from validation.rge.mixed_wilson_tensors import STATUS as BRIDGE_STATUS
from validation.rge.mixed_wilson_tensors import canonical_key
from validation.rge.mixed_wilson_tensors import distinct_orbit
from validation.rge.mixed_wilson_tensors import build_polynomial_bridge
from validation.rge.mixed_wilson_tensors import master_weinberg_polynomial_check

FORMAT = 't3-16-matchete-to-master-normalization-audit-v1'
STATUS = 'PolynomialAndPLStructureVerified_SpinorNormalizationOpen'
PL = re.compile(r'Proj\s*\[\s*-1\s*\]')
PR = re.compile(r'Proj\s*\[\s*1\s*\]')
TRANSPOSE_PLAIN = re.compile(r'Transp\s*\[\s*Field\s*\[\s*l\s*,\s*Fermion')
TRANSPOSE_BAR = re.compile(r'Transp\s*\[\s*Bar\s*\[\s*Field\s*\[\s*l\s*,\s*Fermion')


def _require(ok: bool, why: str) -> None:
    if not ok:
        raise ValueError(why)


def _master_source_digest(path: Path) -> str:
    return sha256(Path(path).read_bytes()).hexdigest()


def identify_chirality(text: str) -> str:
    """Validate physical PL/PR bilinear against the native RunMatching.wl rule."""
    _require(isinstance(text, str) and 'GammaCC' in text,
             'Term lacks Matchete charge-conjugation bilinear')
    pl = bool(PL.search(text))
    pr = bool(PR.search(text))
    _require(pl != pr, 'Term has missing/ambiguous native chirality projector')
    if pl:
        _require(bool(TRANSPOSE_PLAIN.search(text)) and
                 not bool(TRANSPOSE_BAR.search(text)),
                 'Proj[-1] term is not the plain L-transpose Majorana operator')
        return 'PL'
    _require(bool(TRANSPOSE_BAR.search(text)) and
             not bool(TRANSPOSE_PLAIN.search(text)),
             'Proj[1] term is not the conjugate barred-lepton operator')
    return 'PR'


def verify_native_convention(wolfram_source: str) -> dict:
    """Check exact declared Matchete chirality/C5 rules; NOT GammaCC matrix."""
    text = str(wolfram_source)
    _require(re.search(r'"Proj\[-1\]"\]\s*,\s*"PL"', text) is not None,
             'RunMatching.wl no longer maps Proj[-1] to PL')
    _require(re.search(r'"Proj\[1\]"\]\s*,\s*"PR"', text) is not None,
             'RunMatching.wl no longer maps Proj[1] to PR')
    _require('"L_EFT superset (1/2) C5^(ij) O_ij' in text and
             'C5^(ij) = A5^(ij) + A5^(ji)' in text,
             'Expected reported Weinberg C5 convention absent or changed')
    return {
        'matchete_pl_projector':'Proj[-1]',
        'matchete_pr_conjugate_projector':'Proj[1]',
        'reported_weinberg_coefficient':'L_EFT contains (1/2) C5^(ij) O_ij + h.c.',
        'reported_ordered_A5_to_C5':'C5^(ij)=A5^(ij)+A5^(ji)',
        'the_reported_C5_rule_is_not_assumed_for_LLSS':True,
        'GammaCC_to_two_component_spinor_phase_certified':False,
    }


def verify_source_chiralities(model: str, ordered: Mapping[str,Any],
                              source: Mapping[str,Any]) -> dict:
    terms = source.get('operator_terms')
    _require(isinstance(terms, list) and bool(terms),
             f'{model}: missing matched Matchete source term inventory')
    counts = Counter()
    problems = []
    for t in terms:
        raw = t.get('source_term_inputform')
        if not isinstance(raw,str):
            problems.append('source term '+str(t.get('source_index'))+' lacks exact InputForm')
            continue
        actual = identify_chirality(raw)
        declared = t.get('chirality', 'PL' if model not in ('B_-1','C_-1') else None)
        if declared != actual:
            problems.append(f"source term {t.get('source_index')} tagged {declared}, native Matchete is {actual}")
        counts[actual] += 1
        _require('Coupling[MF,' in raw,
                 f'{model}: matched tree term lacks its heavy mass source')
    _require(not problems, f'{model}: native chirality selection mismatch: '+ '; '.join(problems[:6]))
    expect = int(ordered['tree_operator_count_PL'])
    _require(counts['PL'] == expect, f'{model}: PL count does not match tensor')
    if model in ('B_-1','C_-1'):
        _require(counts['PR'] == expect,
                 f'{model}: incomplete native PL/PR Hermitian-conjugate inventory')
    else:
        _require(counts['PR'] == 0, f'{model}: unexpected PR source term in PL boundary')
    return {
        'native_PL_matched_term_count':counts['PL'],
        'native_PR_conjugate_term_count':counts['PR'],
        'selected_tensor_is_holomorphic_PL':True,
        'Hermitian_conjugate_not_summed_into_PL_twice':True,
        'native_chirality_structure_verified':True,
    }


def verify_saved_polynomial(model: str, ordered: Mapping[str,Any],
                            source: Mapping[str,Any], bridge: Mapping[str,Any]) -> dict:
    _require(bridge.get('format')==BRIDGE_FORMAT and bridge.get('status')==BRIDGE_STATUS
             and bridge.get('model')==model, f'{model}: invalid polynomial bridge')
    _require(bridge.get('overall_matchete_spinor_normalization_certified') is False,
             f'{model}: unexpected source spinor normalization claim')
    regenerated = build_polynomial_bridge(model,ordered,source)
    actual = bridge.get('independent_symmetric_coordinates')
    expected = regenerated['independent_symmetric_coordinates']
    _require(isinstance(actual,list) and len(actual)==len(expected),
             f'{model}: symmetric coordinate inventory changed')
    orbit_hist = Counter()
    for row, calculated in zip(actual,expected):
        _require(row['coordinate']==calculated['coordinate'] and
                 row['orbit_size']==calculated['orbit_size'],
                 f'{model}: coordinate/orbit mismatch')
        _require(row['orbit_size']==len(distinct_orbit(tuple(row['coordinate']))),
                 f'{model}: incorrect scalar/fermion identical-field multiplicity')
        x=complex(row['coefficient_real'],row['coefficient_imag'])
        y=complex(calculated['coefficient_real'],calculated['coefficient_imag'])
        _require(all(map(math.isfinite,(x.real,x.imag))) and
                 abs(x-y)<=1e-12*max(abs(y),1e-30),
                 f'{model}: normalized polynomial coefficient differs from regenerated source')
        orbit_hist[str(row['orbit_size'])]+=1
    _require(regenerated['polynomial_identity']['preserved_to_numerical_precision'],
             f'{model}: source/symmetric polynomial reconstruction failed')
    return {
        'independent_symmetric_coordinate_count':len(actual),
        'distinct_permutation_orbit_histogram':dict(sorted(orbit_hist.items())),
        'full_symmetric_tensor_requires_no_extra_combinatorial_factor':True,
        'formal_polynomial_reconstruction_residual':
            regenerated['polynomial_identity']['relative_monomial_difference'],
        'master_two_component_spinor_identification_certified':False,
    }


def audit_model(model: str, ordered: Mapping[str,Any],
                source: Mapping[str,Any], bridge: Mapping[str,Any]) -> dict:
    chirality = verify_source_chiralities(model, ordered,source)
    polynomial=verify_saved_polynomial(model,ordered,source,bridge)
    return {
        'format':FORMAT,'model':model,'status':STATUS,
        'mu_F_gev':bridge['mu_F_gev'],
        'native_matchete_chirality':chirality,
        'master_polynomial_coordinate_check':polynomial,
        'normalization_findings':{
            'symmetric_orbit_division_already_applied':True,
            'do_not_multiply_by_scalar_identical_field_factor_again':True,
            'do_not_add_the_PR_Hermitian_conjugate_to_the_PL_boundary':True,
            'absolute_matchete_GammaCC_to_master_Weyl_bilinear_factor':'UNRESOLVED',
            'absolute_matchete_GammaCC_to_master_Weyl_bilinear_sign':'UNRESOLVED',
            'matchete_to_master_spinor_normalization_certified':False,
            'physical_master_rge_dictionary_certified':False,
            'three_family_gamma_A_B_constructed':False,
            'physical_eft1_wilson_running_performed':False,
        },
    }


def master_evidence(root: Path) -> dict:
    repo = Path(root)
    files={
        'matchete_matching':'Lagrangian/matching/RunMatching.wl',
        'master_weinberg_adapter':'RGE/running/intermediate/tensors/SMTensorBasis.py',
        'master_wilson_rge':'RGE/running/intermediate/tensors/WilsonTensorRGE.py',
    }
    results={}
    for label,rel in files.items():
        path=repo/rel
        _require(path.is_file(),f'Missing repository convention file {rel}')
        results[label]={'project_path':rel,'sha256':matching_source_digest(path) if label == 'matchete_matching' else _master_source_digest(path)}
    conventions=verify_native_convention(matching_source(repo/files['matchete_matching']))
    master=master_weinberg_polynomial_check()
    return {'files':results,'source_declared_conventions':conventions,
            'internal_master_polynomial_example':master,
            'physical_spinor_normalization_certified':False}


# Independent common-mass-log spurion audit (no physical normalization claimed).
LOG_RATIO = re.compile(
    r"\s*Coupling\[MF,\s*\{\},\s*0\]\^2\s*/\s*"
    r"Coupling\[(MS1|MS2|MSX|MSY|T3[12](?:Minus|Plus)Mass),\s*\{\},\s*0\]\^2\s*"
)
LOG_AUDIT_MODELS = tuple(f'{f}_{a:+d}' for f, alphas in {
    'A':(-4,-2,0), 'B':(-3,-1,1), 'C':(-3,-1,1),
    'D':(-2,0,2), 'E':(-4,-2,0,2)}.items() for a in alphas)
MIXED = frozenset(('B_-1','C_-1'))
LOG_AUDIT_FORMAT = 't3-general-matchete-independent-common-log-audit-v1'


def _log_audit_require(value: Any, message: str) -> None:
    if not bool(value):
        raise ValueError('T3 independent Matchete log audit: '+message)


def checkt3bc_fixed_normalization_read_json(path: Path) -> dict:
    doc=json.loads(Path(path).read_text(encoding='utf-8-sig'))
    _log_audit_require(isinstance(doc,dict),f'{path}: JSON object required')
    return doc


def sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def replace_common_mass_logs(source: str, *, multiplier: int = 2) -> tuple[str, dict]:
    """Replace only FULL-THEORY heavy/scalar mass-ratio logs; reject all others.

    For a one-loop expression *linear* in its logarithms, the finite difference
    (C5_shifted-C5_original)/log(multiplier) is the exact coefficient of a
    simultaneous additive shift of all explicitly present mass-ratio logs.
    This does NOT rescale MF, the scalar masses, Yukawas, or physical scales.
    """
    _log_audit_require(multiplier >= 2 and isinstance(multiplier,int),
            'log spurion multiplier must be an integer >= 2')
    _log_audit_require(isinstance(source,str) and 0 < len(source) <= 2_000_000,
            'missing or oversized Matchete coefficient')
    output=[]; i=0; n=0; counts={}
    while True:
        at=source.find('Log[',i)
        if at < 0:
            output.append(source[i:]); break
        output.append(source[i:at])
        start=at+4
        j=start; depth=1
        while j < len(source) and depth:
            if source[j] == '[': depth+=1
            elif source[j] == ']': depth-=1
            j+=1
        _log_audit_require(depth==0,'unbalanced Log[...] in Matchete coefficient')
        argument=source[start:j-1]
        m=LOG_RATIO.fullmatch(argument)
        _log_audit_require(m is not None,
                'non-heavy/scalar mass ratio Log[...] encountered: '+argument[:180])
        scalar=m.group(1)
        counts[scalar]=counts.get(scalar,0)+1
        output.append(f'Log[{multiplier}*({argument})]')
        i=j; n+=1
    _log_audit_require(n>0,'Matchete C5 contains no recognised heavy/scalar ratio logarithms')
    transformed=''.join(output)
    return transformed, {'log_occurrences':n,'scalar_mass_symbols':counts,
                         'common_log_multiplier':multiplier,
                         'additive_log_shift':math.log(multiplier),
                         'every_original_log_is_MF_over_scalar_mass':True}


def decode_matrix(raw: Any) -> np.ndarray:
    from validation.rge.wilson.RunT3GeneralWilsonBoundary import decode_ordered_matrix as decode
    arr=np.asarray(decode(raw),complex)
    _log_audit_require(arr.shape==(3,3) and np.isfinite(arr).all(),
            'expected finite complex 3x3 C5 matrix')
    return arr


def encode_matrix(arr: np.ndarray) -> dict:
    from validation.rge.wilson.RunT3GeneralWilsonBoundary import encode
    arr=np.asarray(arr,complex)
    _log_audit_require(arr.shape==(3,3) and np.isfinite(arr).all(),
            'invalid complex 3x3 matrix')
    return encode(arr)


def compare_coefficients(matchete_derivative: np.ndarray,
                         eft_one_log_coefficient: np.ndarray) -> dict:
    """Direct factor-1 check plus best-fit complex signed normalisation.

    The fitted factor is DIAGNOSTIC, not an allowed automatic correction.
    A small best-fit residual with factor far from 1 diagnoses normalization;
    a large residual diagnoses a missing or basis-mismatched matrix component.
    """
    x=np.asarray(eft_one_log_coefficient,complex)
    y=np.asarray(matchete_derivative,complex)
    _log_audit_require(x.shape==y.shape==(3,3) and np.isfinite(x).all() and
            np.isfinite(y).all(),'both log coefficients must be finite 3x3')
    xx=float(np.vdot(x,x).real)
    yn=float(np.linalg.norm(y))
    xn=float(np.linalg.norm(x))
    _log_audit_require(xx>1e-75 and yn>1e-38,'zero or tiny log coefficient: no normalization determined')
    factor=complex(np.vdot(x,y)/xx)
    return {
        'matchete_spurion_frobenius_gev_inverse':yn,
        'eft_spurion_frobenius_gev_inverse':xn,
        'matchete_over_eft_norm':yn/xn,
        'best_fit_complex_factor':{'real':float(factor.real),'imag':float(factor.imag)},
        'best_fit_factor_phase_rad':float(np.angle(factor)),
        'relative_matrix_difference_at_assumed_factor_1':float(np.linalg.norm(y-x)/yn),
        'relative_matrix_residual_after_best_fit_factor':float(np.linalg.norm(y-factor*x)/yn),
    }


def original_one_scale_parity(original: np.ndarray, anchored: np.ndarray) -> float:
    a=np.asarray(original,complex);b=np.asarray(anchored,complex)
    _log_audit_require(a.shape==b.shape==(3,3) and np.isfinite(a).all() and
            np.isfinite(b).all(),'one-scale matrix parity shape/finite')
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-38))


def saved_case_input(path: Path, model: str) -> dict:
    doc=checkt3bc_fixed_normalization_read_json(path)
    _log_audit_require(doc.get('model')==model and doc.get('status')=='Computed',
            f'{model}: expected completed general_seq case record')
    cases=doc.get('cases')
    _log_audit_require(isinstance(cases,dict) and len(cases)==16 and '1111' in cases,
            f'{model}: need all 16 saved ablation configurations')
    point=cases['1111']
    _log_audit_require(point.get('case')=='1111' and
            all(point.get(k) is True for k in
                ('uv_on','eft1_on','wilson_log_on','smeft_on')),
            'saved full-running reference flags differ')
    full=decode_matrix(point['c5_matching_anchored_reference'])
    eft=decode_matrix(point['c5_induced_wilson_log'])
    mu_f=1e5; mu_s=1e3
    log_range=math.log(mu_f/mu_s)
    _log_audit_require(log_range>0, 'invalid EFT scale ratio')
    return {'full':full,'eft_spurion':eft/(2*log_range),
            'eft_log':eft,'mu_f_gev':mu_f,'mu_s_gev':mu_s,
            'log_range':log_range,
            'saved_spinor_factor':point.get('spinor_normalization_assumption',None),
            'case_record_sha256':sha256_file(path)}


def _nonmixed_parameter_data(model: str, fit: dict, coefficient: Path):
    """Use saved fit's ACTUAL muF UV and muS EFT1 endpoints; no new RGE run."""
    from validation.matching.NativeCoefficients import COUPLING_PATTERN, YUK, kernel_parameters
    from validation.matching.NativeCoefficients import prepare_heavy_flavour, validate_real_self_bilinear, signed_real_mass_basis_parameters, SELF
    from validation.rge.wilson.RunT3GeneralWilsonBoundary import uv_from_json
    details=fit.get('numerical_details',{})
    _log_audit_require(isinstance(details,dict) and 'uv_at_fermion_threshold' in details
            and 'eft1_at_scalar_threshold' in details,
            f'{model}: fitted result lacks actual muF/muS state snapshots')
    uv=details['uv_at_fermion_threshold']
    eft=details['eft1_at_scalar_threshold']
    source=coefficient.read_text(encoding='utf-8-sig')
    symbols=set(COUPLING_PATTERN.findall(source))
    required=symbols&YUK
    _log_audit_require({'y1','y2'}<=required,'source lacks topology Yukawas')
    masses,yukawas,basis_diag=prepare_heavy_flavour(uv_from_json(model,uv),required)
    kappa=None
    if model in SELF:
        species='2' if model.endswith('-2') else '1'
        raw=eft.get('muT3GeneralS'+species+'Sq')
        _log_audit_require(raw is not None,f'{model}: missing self-scalar bilinear')
        kappa=complex(raw['real'],raw['imag']) if isinstance(raw,dict) else complex(raw)
        kappa=validate_real_self_bilinear(model,kappa)
    points=[]; mapping=[]
    for i, mass in enumerate(masses):
        couplings,notes=kernel_parameters(symbols,model,uv,eft,float(mass),
                                         kappa_override=kappa,strict_mapping=False)
        if model in SELF:
            couplings=signed_real_mass_basis_parameters(model,couplings,kappa,
                                                        coefficient_symbols=symbols)
        points.append({'index':i,'couplings':couplings})
        mapping.extend(notes)
    _log_audit_require(len(points)==3,'expected three heavy fermion matching eigenstates')
    return source,points,yukawas,sorted(set(mapping)),basis_diag


def _run_wolfram_channels(coefficient: Path,points: list[dict],
                          yukawas: Mapping[str,np.ndarray],*,
                          wolframscript: str, timeout_sec: int) -> np.ndarray:
    from validation.matching.NativeCoefficients import EVALUATOR_WL, flavour_c5_from_channels
    payload={'points':points,'hbar_value':1/(16*math.pi**2)}
    with tempfile.TemporaryDirectory(prefix='t3_matchete_log_spurion_') as temp:
        inputs=Path(temp)/'points.json';outputs=Path(temp)/'channels.json'
        inputs.write_text(json.dumps(payload,allow_nan=False),encoding='utf-8')
        command=[wolframscript,'-file',str(EVALUATOR_WL),
                 str(coefficient),str(inputs),str(outputs)]
        proc=subprocess.run(command,cwd=EVALUATOR_WL.parents[1],text=True,
                            capture_output=True,timeout=timeout_sec,check=False)
        _log_audit_require(proc.returncode==0 and outputs.is_file(),
                'Wolfram Matchete channel evaluation failed ('+
                str(proc.returncode)+'): '+(proc.stdout+proc.stderr)[-2500:])
        result=checkt3bc_fixed_normalization_read_json(outputs)
        return flavour_c5_from_channels(result['results'],yukawas,result['channels'])


def independent_nonmixed(model: str,fit: dict,coefficient: Path,*,
                         wolframscript: str,timeout_sec: int,
                         hierarchy_factors: tuple[int,...]) -> tuple[list[dict],dict]:
    """Evaluate original/shifted exact one-scale expression at each hierarchy."""
    source,points,yukawas,mappings,basis=_nonmixed_parameter_data(model,fit,coefficient)
    shifted, log_inventory=replace_common_mass_logs(source)
    results=[]
    with tempfile.TemporaryDirectory(prefix='t3_matchete_shifted_coefficient_') as temp:
        alternative=Path(temp)/'shifted_c5_coefficient.txt'
        alternative.write_text(shifted,encoding='utf-8')
        for scale in hierarchy_factors:
            scaled=[{'index':p['index'],'couplings':dict(p['couplings'],
                           MF=float(p['couplings']['MF'])*scale)} for p in points]
            a=_run_wolfram_channels(coefficient,scaled,yukawas,
                     wolframscript=wolframscript,timeout_sec=timeout_sec)
            b=_run_wolfram_channels(alternative,scaled,yukawas,
                     wolframscript=wolframscript,timeout_sec=timeout_sec)
            results.append({'factor':scale,'original':a,
                            'spurion':(b-a)/math.log(2),
                            'delta_2_multiplier':b-a})
    return results,{'one_scale_source_sha256':sha256_file(coefficient),
                   'one_scale_path':str(coefficient),
                   'log_inventory':log_inventory,
                   'yukawa_channel_basis':'same GeneralT3FlavourC5 channel assembly as fitted one-scale',
                   'candidate_parameter_mappings':mappings,
                   'heavy_basis_diagnostics':basis,
                   'heavy_fermion_masses_gev':[float(p['couplings']['MF']) for p in points]}








# CheckT3BCFixedNormalization reference
checkt3bc_fixed_normalization_ROOT = Path(__file__).resolve().parents[2]
CASE_ROOT = checkt3bc_fixed_normalization_ROOT / 'output/studies/general_scalar_extended/general_sequential_rge_ablation'
AUDIT_ROOT = checkt3bc_fixed_normalization_ROOT / 'output/studies/general_scalar_extended/general_log_coefficient_audit'
checkt3bc_fixed_normalization_MODELS = ('B_-1', 'C_-1')


def require(value: bool, message: str) -> None:
    if not value:
        raise ValueError('B/C fixed-channel log check: ' + message)


def fixed_spurion_from_signed_case(record: dict, model: str) -> np.ndarray:
    """Build common-log derivative with NO fitted or per-model normalizations."""
    require(record.get('model') == model and record.get('status') == 'Computed',
            'expected signed B/C model record')
    case = record['cases']['1111']
    provenance = case.get('quartic_provenance', {})
    require(provenance.get('bc_direct_quartic_channel_signs') == {
        'general:lambdaHHdagS2S2': -1,
        'general:lambdaHHdagS1barS1bar': -1,
    }, 'input ablation is not the signed direct-quartic calculation')
    require('bc_channel_normalization_factors' not in provenance,
            'input ablation is already channel-normalized; use the OLD signed run')
    channels = [x for x in case['per_general_interaction']
                if x.get('category') == 'quartic_decomposition']
    names = [x['name'] for x in channels]
    require(len(names) == len(set(names)) and all(names.count(x) == 1 for x in CHANNEL_FACTORS),
            'missing/duplicate expected quartic channel')
    converted = {row['name']: decode_matrix(row['c5_leading_log']) for row in channels}
    unweighted_total = sum(converted.values(), np.zeros((3, 3), complex))
    saved_total = decode_matrix(case['c5_induced_wilson_log'])
    rel = np.linalg.norm(unweighted_total-saved_total) / max(np.linalg.norm(saved_total), 1e-300)
    require(rel < 1e-8, f'{model}: stored EFT1 channel sum mismatch ({rel:.3g})')
    other_channels = {name: mat for name, mat in converted.items()
                      if name not in CHANNEL_FACTORS}
    other_norm = np.linalg.norm(sum(other_channels.values(),np.zeros((3,3),complex)))
    require(other_norm < 1e-8 * max(np.linalg.norm(saved_total), 1e-300),
            f'{model}: additional nonzero HHSS channels require individual audit')
    corrected_log = sum((factor*converted[name] for name,factor in CHANNEL_FACTORS.items()),
                        np.zeros((3, 3), complex))
    return corrected_log / (2 * math.log(1e5 / 1e3))


def compare_fixed(candidate: np.ndarray, matchete: np.ndarray) -> dict:
    a = np.asarray(candidate, dtype=complex)
    m = np.asarray(matchete, dtype=complex)
    require(a.shape == m.shape == (3,3) and np.isfinite(a).all() and
            np.isfinite(m).all() and np.linalg.norm(a) > 0 and
            np.linalg.norm(m) > 0, 'invalid nonzero finite C5 derivatives')
    best = np.vdot(a, m) / np.vdot(a, a)
    den = np.linalg.norm(m)
    return {'fixed_relative_difference': float(np.linalg.norm(m-a)/den),
            'best_fit_real_diagnostic_only': float(best.real),
            'best_fit_imag_diagnostic_only': float(best.imag),
            'best_fit_matrix_residual_diagnostic_only':
                float(np.linalg.norm(m-best*a)/den)}


def verify_model(model: str, signed_path: Path, audit_path: Path, *,
                 max_relative_difference: float) -> list[dict]:
    require(model in checkt3bc_fixed_normalization_MODELS, 'only B_-1/C_-1 supported')
    signed, audit = checkt3bc_fixed_normalization_read_json(signed_path), checkt3bc_fixed_normalization_read_json(audit_path)
    require(audit['model'] == model and audit['status'] == 'Computed',
            'wrong Matchete reference log audit')
    require(audit['one_scale_reproduction_relative_residual'] < 1e-4,
            'Matchete one-scale baseline failed its parity audit')
    candidate = fixed_spurion_from_signed_case(signed, model)
    results = []
    for item in audit['hierarchy_scan']:
        h = item['heavy_mass_scale_factor']
        require(isinstance(h, int) and h >= 1,
                'invalid fermion mass scaling in Matchete audit')
        actual = decode_matrix(item['matchete_common_log_coefficient'])
        comparison = compare_fixed(candidate/h, actual)
        result = {'model':model,'heavy_mass_factor':h,**comparison}
        results.append(result)
        print(f"{model:4} MF x{h:<2} fixed_diff="
              f"{100*comparison['fixed_relative_difference']:.6f}% "
              f"best_fit={comparison['best_fit_real_diagnostic_only']:.8f} "
              f"shape={100*comparison['best_fit_matrix_residual_diagnostic_only']:.6f}%",
              flush=True)
        require(comparison['fixed_relative_difference'] < max_relative_difference,
                f'{model} MF x{h}: fixed factors do not reproduce common log '
                f'(relative difference {comparison["fixed_relative_difference"]:.6g})')
    return results


def checkt3bc_fixed_normalization_main(argv=None) -> int:
    parser = argparse.ArgumentParser(description='Read-only B/C check of FIXED sqrt(3),2,2 EFT1 channel normalizations.\n\nUses the previous signed B/C sequential ablation and independent Matchete\ncommon-log audit. No fitted parameters, RGEs, or saved reports are modified.\nThis tests numerical consistency only, not physical coupling-map certification.\n\nFrom the repository root:\n python -X utf8 -m validation.matching.normalisation_checks CheckT3BCFixedNormalization\n')
    parser.add_argument('--case-run',default='general_seq_bc_signed_01')
    parser.add_argument('--reference-audit',default='log_bc_signed_01')
    parser.add_argument('--max-relative-difference',type=float,default=0.001)
    args = parser.parse_args(argv)
    require(math.isfinite(args.max_relative_difference) and
            0 < args.max_relative_difference < 1,
            'invalid comparison tolerance')
    for model in checkt3bc_fixed_normalization_MODELS:
        tag = model.replace('-','m')
        case=CASE_ROOT/args.case_run/tag/'cases.json'
        audit=AUDIT_ROOT/args.reference_audit/tag/'log_audit.json'
        require(case.is_file() and audit.is_file(),
                f'{model}: missing old signed run or reference audit')
        verify_model(model,case,audit,
                     max_relative_difference=args.max_relative_difference)
    print('B/C FIXED factor comparison PASSED (numerical convention check only)')
    return 0

# RunT3GeneralWilsonNormalizationAudit reference
runt3_general_wilson_normalization_audit_ROOT=Path(__file__).resolve().parents[2]
DEFAULT_BOUNDARY=Path('output/general_observable/ordered_wilson_tensor_v4')
DEFAULT_POLYNOMIAL=Path('output/general_observable/general_wilson_polynomial_batch_v2')
DEFAULT_OUTPUT=Path('output/general_observable/general_wilson_normalization_audit_v1')


def absolute(path: Path) -> Path:
    return path.resolve() if path.is_absolute() else (runt3_general_wilson_normalization_audit_ROOT/path).resolve()


def runt3_general_wilson_normalization_audit_main(argv: list[str] | None = None) -> int:
    parser=argparse.ArgumentParser(description='Read-only 16-model LLSS chirality/normalization audit.\n\nRequires corrected B/C PL tensors, not the earlier Proj[1] selection.\nDoes not invent the undetermined GammaCC -> Weyl bilinear sign/factor.\n')
    sel=parser.add_mutually_exclusive_group(required=True)
    sel.add_argument('--all',action='store_true')
    sel.add_argument('--models',help='Comma-separated subset, still verifies all-16 boundary')
    parser.add_argument('--boundary-root',type=Path,default=DEFAULT_BOUNDARY)
    parser.add_argument('--polynomial-root',type=Path,default=DEFAULT_POLYNOMIAL)
    parser.add_argument('--output-root',type=Path,default=DEFAULT_OUTPUT)
    args=parser.parse_args(argv)
    models=runt3_general_wilson_normalization_audit_MODELS if args.all else tuple(x.strip() for x in args.models.split(',') if x.strip())
    if not models or len(set(models))!=len(models) or not set(models)<=set(runt3_general_wilson_normalization_audit_MODELS):
        parser.error('Unknown/duplicate model selection')
    boundary=absolute(args.boundary_root)
    polynomials=absolute(args.polynomial_root)
    output=absolute(args.output_root)
    if len({boundary,polynomials,output})!=3 or any(
        a in b.parents for a in (boundary,polynomials,output)
        for b in (boundary,polynomials,output) if a!=b):
        parser.error('Input/output directories must be distinct and non-nested')
    try:
        checked=verify_batch(boundary)
        conventions=master_evidence(runt3_general_wilson_normalization_audit_ROOT)
    except (OSError,ValueError,KeyError,RuntimeError,ImportError) as exc:
        print(f'BLOCKED: {type(exc).__name__}: {exc}',file=sys.stderr)
        return 2
    reports=[]
    for model in models:
        try:
            ordered_path=boundary/tag(model)/'ordered_tensor.json'
            polynomial_path=polynomials/tag(model)/'polynomial_bridge.json'
            ordered=runt3_general_wilson_normalization_audit_read_json(ordered_path)
            bridge=runt3_general_wilson_normalization_audit_read_json(polynomial_path)
            source_path=verified_source_path(model,ordered,boundary)
            source=runt3_general_wilson_normalization_audit_read_json(source_path)
            if bridge.get('ordered_boundary_sha256')!=digest(ordered_path):
                raise ValueError('Polynomial bridge was built from another tensor version')
            if bridge.get('operator_source_sha256')!=digest(source_path):
                raise ValueError('Polynomial bridge source checksum mismatch')
            report=audit_model(model,ordered,source,bridge)
            report.update({
                'ordered_tensor_sha256':digest(ordered_path),
                'polynomial_bridge_sha256':digest(polynomial_path),
                'matchete_operator_source_sha256':digest(source_path),
            })
            dest=output/tag(model)/'normalization_audit.json'
            save_json(dest,report)
            row={'model':model,'status':report['status'],
                 'PL_terms':report['native_matchete_chirality']['native_PL_matched_term_count'],
                 'PR_terms_ignored':report['native_matchete_chirality']['native_PR_conjugate_term_count'],
                 'independent_coordinates':report['master_polynomial_coordinate_check']['independent_symmetric_coordinate_count'],
                 'report':str(dest)}
        except (OSError,ValueError,TypeError,KeyError,RuntimeError,IndexError,ImportError) as exc:
            row={'model':model,'status':'Blocked','reason':f'{type(exc).__name__}: {exc}'}
            save_json(output/tag(model)/'error.json',row)
        reports.append(row)
        print(f'{model}: {row["status"]}' +
              ('; '+row['reason'] if 'reason' in row else ''),flush=True)
        save_json(output/'summary.json',{
            'format':FORMAT,
            'status':'AllRequestedPLAndPolynomialStructureVerified_SpinorNormalizationOpen'
                      if len(reports)==len(models) and all(x['status']==STATUS for x in reports)
                      else 'PartialOrBlocked',
            'models_requested':len(models),
            'models_structure_verified':sum(x['status']==STATUS for x in reports),
            'models_blocked':sum(x['status']=='Blocked' for x in reports),
            'full_16_model_batch':args.all,
            'master_and_matchete_source_conventions':conventions,
            'absolute_spinor_normalization_certified':False,
            'physical_eft1_wilson_running_computed':False,
            'results':reports,
        })
    good=sum(x['status']==STATUS for x in reports)
    print(f'PL/polynomial normalization structure: {good}/{len(models)}; '
          'absolute GammaCC/Weyl normalization: NOT CERTIFIED; EFT1 running: NOT CERTIFIED')
    return 0 if good==len(models) else 2


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('CheckT3BCFixedNormalization', 'RunT3GeneralWilsonNormalizationAudit')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.normalisation_checks <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'CheckT3BCFixedNormalization':
        raise SystemExit(checkt3bc_fixed_normalization_main())
    elif check == 'RunT3GeneralWilsonNormalizationAudit':
        raise SystemExit(runt3_general_wilson_normalization_audit_main())
    return 0




# AuditT3SavedStudyScalarBoundaries independent reference
auditt3savedstudyscalarboundaries__doc = 'Read-only 3-study/16-model scalar-boundary audit; no fitting or RG integration.\n\n    python -m validation.matching.normalisation_checks\n\nThe original study trees are read-only inputs. Outputs are confined to a new\noutput/studies/scalar_potential_boundary_audit/ directory. A distinct\noutput/studies/general_scalar_extended/ directory is reserved for later runs.\n'


import csv
from hashlib import sha256
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REGISTRY = Path('RGE/running/rgbeta/QuarticRegistry.json')
OUTPUT = Path('output/studies/scalar_potential_boundary_audit')
# Case labels are deliberately explicit: UV-on and fermion-start are different
# numerical experiments, even when their fitted lambdaT3 values agree.
STUDIES = {
    'small_uv_running_5e-9': {
        'root': Path('output/studies/lambda_5e-9_refit'),
        'case': None, 'lambda_ad': 5e-9, 'boundary_scale_gev': 1e7,
        'uv_running': True,
    },
    'small_uv_frozen_5e-9': {
        'root': Path('output/studies/fermion_start_lambda_comparison/5e-9'),
        'case': '5e-9', 'lambda_ad': 5e-9, 'boundary_scale_gev': 1e5,
        'uv_running': False,
    },
    'large_uv_frozen_0p5': {
        'root': Path('output/studies/fermion_start_lambda_comparison/0p5'),
        'case': '0p5', 'lambda_ad': 0.5, 'boundary_scale_gev': 1e5,
        'uv_running': False,
    },
}
MODEL_NAMES = (
    'A_+0', 'A_-2', 'A_-4', 'B_+1', 'B_-1', 'B_-3',
    'C_+1', 'C_-1', 'C_-3', 'D_+0', 'D_+2', 'D_-2',
    'E_+0', 'E_+2', 'E_-2', 'E_-4',
)
REQUIRED_TOTALS = {
    'matchete_extra_quartics': 50,
    'rgbeta_preexisting_structural': 12,
    'rgbeta_new_vertices': 38,
    'quadratic_couplings_blocked': 8,
}
FIT_SCREEN = 5.86


def fail(message: str):
    raise ValueError('T3 saved-study scalar-boundary audit: ' + message)


def source(root: Path, rel: Path, hashes: dict) -> dict:
    file = root / rel
    if not file.is_file():
        fail('Missing saved source: ' + rel.as_posix())
    raw = file.read_bytes()
    hashes[rel.as_posix()] = sha256(raw).hexdigest()
    try:
        result = json.loads(raw.decode('utf-8-sig'))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        fail('Invalid JSON: ' + rel.as_posix() + ': ' + str(exc))
    if not isinstance(result, dict):
        fail('Expected JSON object: ' + rel.as_posix())
    return result


def finite_number(v, label: str) -> float:
    if type(v) not in (float, int) or not math.isfinite(float(v)):
        fail('Expected finite numerical ' + label)
    return float(v)


def complex_scalar(value, name: str) -> complex:
    if not isinstance(value, dict) or set(value) != {'real', 'imag'}:
        fail(name + ': expected real/imag scalar')
    return complex(finite_number(value['real'], name + '.real'),
                   finite_number(value['imag'], name + '.imag'))


def close_to(x, y, label: str, *, rel=1e-10, abs_tol=1e-14):
    if not math.isclose(finite_number(x, label), finite_number(y, label),
                        rel_tol=rel, abs_tol=abs_tol):
        fail(label + ': mismatch: ' + repr(x) + ' != ' + repr(y))


def model_file(entry: dict) -> str:
    dims = entry.get('dimensions')
    a = entry.get('alpha')
    if (not isinstance(dims, list) or len(dims) != 3 or
            any(type(x) is not int or x not in (1, 2, 3) for x in dims) or
            type(a) is not int):
        fail('Invalid registry representation')
    d1, d2, df = dims
    token = ('m' if a < 0 else 'p') + str(abs(a))
    return f'T3_dS1_{d1}_dS2_{d2}_dF_{df}_alpha_{token}.json'


def registry_inventory(registry: dict):
    if (registry.get('status') != 'GeneratedCandidateBasisNotWolframVerified'
            or any(registry.get('totals', {}).get(k) != v
                   for k, v in REQUIRED_TOTALS.items())
            or set(registry.get('models', {})) != set(MODEL_NAMES)):
        fail('Unexpected general scalar registry/version/coverage')
    inventory = {}
    names_seen = set()
    total_reused = total_new = total_quadratics = 0
    for name in MODEL_NAMES:
        entry = registry['models'][name]
        if not isinstance(entry, dict) or entry.get('model') != name:
            fail(name + ': registry model mismatch')
        new = tuple(x['name'] for x in entry['new_rgbeta_symbols'])
        reused = tuple(x['existing_name'] for x in entry['preexisting_rgbeta_symbols'])
        nquad = entry.get('quadratics_not_implemented')
        if (len(set(new + reused)) != len(new + reused) or
                len(new + reused) != entry.get('total_additional_quartics') or
                any(not x.startswith('lambdaT3GeneralQ') for x in new) or
                type(nquad) is not int or nquad not in (0, 1)):
            fail(name + ': malformed general scalar inventory')
        stem = model_file(entry)
        if stem in names_seen:
            fail('Duplicate registered fitted file stem: ' + stem)
        names_seen.add(stem)
        inventory[name] = (entry, stem, new, reused, nquad)
        total_new += len(new)
        total_reused += len(reused)
        total_quadratics += nquad
    if (total_new, total_reused, total_quadratics) != (38, 12, 8):
        fail('Incorrect global operator inventory')
    return inventory


def check_case(root: Path, study_name: str, spec: dict, inventory: dict, hashes: dict):
    directory = spec['root']
    comparison = None
    if spec['case'] is not None:
        comparison = source(root, directory / 'comparison/optimised/summary.json', hashes)
        if (comparison.get('mode') != 'optimised' or
                comparison.get('case') != spec['case'] or
                comparison.get('uv_running') is not False or
                comparison.get('start_scale') != 'mu_F' or
                not isinstance(comparison.get('models'), list) or
                len(comparison['models']) != 16):
            fail(study_name + ': invalid frozen comparison summary')
        by_name = {row.get('model'): row for row in comparison['models']}
        if len(by_name) != 16:
            fail(study_name + ': duplicate comparison model entries')
    else:
        by_name = {}
    records = []
    for short_name in MODEL_NAMES:
        entry, stem, new, reused, nquad = inventory[short_name]
        model = stem.removesuffix('.json')
        config_rel = directory / 'fitted' / stem
        fit_rel = directory / 'fits' / stem
        config = source(root, config_rel, hashes)
        fit = source(root, fit_rel, hashes)
        rep = config.get('representation')
        d1, d2, df = entry['dimensions']
        if rep != {'d_s1': d1, 'd_s2': d2, 'd_f': df,
                   'alpha': entry['alpha'], 'shared_scalar': False}:
            fail(study_name + '/' + model + ': fitted representation differs from registry')
        original = config.get('base_state')
        if not isinstance(original, dict) or not isinstance(original.get('ordinary'), dict):
            fail(model + ': missing ordinary fitted state')
        if finite_number(original.get('mu_gev'), model + '.mu_gev') != 1e7:
            fail(model + ': unexpected stored UV reference scale')
        scales = config.get('scales', {})
        for field, scale in [('mu_fermion_threshold_gev', 1e5),
                             ('mu_scalar_threshold_gev', 1e3), ('mu_low_gev', 1e2)]:
            close_to(scales.get(field), scale, model + '.' + field)
        values = original['ordinary']
        lam = complex_scalar(values.get('lambdaT3'), model + '.lambdaT3')
        expected = spec['lambda_ad'] * (0.5 if short_name[0] == 'E' else 1.0)
        close_to(lam.real, expected, model + '.lambdaT3', rel=1e-10, abs_tol=0)
        if lam.imag != 0.0:
            fail(model + ': unexpected complex phase of topology quartic')
        if (fit.get('model') != model or
                fit.get('status') not in {'Success', 'PoorFit'}):
            fail(study_name + '/' + model + ': fit record mismatch/unknown status')
        close_to(fit.get('lambdaT3'), expected, model + '.fit.lambdaT3', abs_tol=0)
        chi2 = finite_number(fit.get('chi2_fit'), model + '.chi2_fit')
        if chi2 < 0:
            fail(model + ': negative fit chi2')
        passed = fit['status'] == 'Success' and chi2 <= FIT_SCREEN
        if spec['case'] is None:
            if config.get('fermion_start_study') is not None or not isinstance(config.get('lambda_5e9_study'), dict):
                fail(model + ': expected UV-on fitting provenance')
        else:
            meta = config.get('fermion_start_study')
            if (not isinstance(meta, dict) or meta.get('case') != spec['case'] or
                    not isinstance(meta.get('boundary_definition'), str) or
                    'UV RGEs disabled' not in meta['boundary_definition']):
                fail(model + ': expected frozen fermion-start provenance')
            close_to(meta.get('lambdaT3'), expected, model + '.metadata.lambdaT3', abs_tol=0)
            row = by_name.get(model)
            if not isinstance(row, dict):
                fail(model + ': missing frozen optimised comparison row')
            close_to(row.get('lambdaT3'), expected, model + '.comparison.lambdaT3', abs_tol=0)
            if row.get('chi2') is not None:
                close_to(row['chi2'], chi2, model + '.comparison.chi2', rel=1e-7, abs_tol=1e-6)
        # Original EFT state contains some extra quartics (the reused 12 model
        # slots). The 38 new quartic slots are not represented in these old
        # input files: absence is NOT an explicitly stored zero boundary.
        explicit_zeros = []
        nonzero = []
        for field in reused:
            if field not in values:
                fail(study_name + '/' + model + ': missing represented extra quartic ' + field)
            v = complex_scalar(values[field], model + '.' + field)
            (explicit_zeros if v == 0 else nonzero).append(field)
        unexpected_new = sorted(set(new) & set(values))
        if unexpected_new:
            fail(model + ': new general quartic appears in legacy fitted state: ' + ','.join(unexpected_new))
        # Do not silently certify zero for an unrepresented bilinear.
        unexpected_mass = sorted(k for k in values if k.startswith('muT3General'))
        if unexpected_mass:
            fail(model + ': candidate general quadratic appears in legacy state: ' + ','.join(unexpected_mass))
        records.append({
            'study': study_name, 'model': short_name, 'fitted_model': model,
            'lambdaT3': lam.real, 'boundary_scale_gev': spec['boundary_scale_gev'],
            'uv_running': spec['uv_running'],
            'fit_status': fit['status'], 'chi2_fit': chi2,
            'passes_chi2_screen': passed,
            'extra_quartic_slots': len(new) + len(reused),
            'explicitly_zero_reused_count': len(explicit_zeros),
            'explicitly_zero_reused_names': explicit_zeros,
            'nonzero_reused_names': nonzero,
            'new_quartics_unrepresented_count': len(new),
            'new_quartics_unrepresented_names': list(new),
            'quadratic_slots_unrepresented': nquad,
            'fitted_config_path': config_rel.as_posix(),
            'fit_record_path': fit_rel.as_posix(),
        })
    return records


def build_audit(root: Path) -> dict:
    root = Path(root)
    hashes = {}
    registry = source(root, REGISTRY, hashes)
    inventory = registry_inventory(registry)
    cases = {}
    for name, spec in STUDIES.items():
        rows = check_case(root, name, spec, inventory, hashes)
        cases[name] = {
            'boundary_scale_gev': spec['boundary_scale_gev'],
            'uv_running': spec['uv_running'],
            'lambdaT3_A_to_D': spec['lambda_ad'],
            'lambdaT3_E': spec['lambda_ad'] / 2,
            'models_checked': len(rows),
            'passes_chi2_screen': sum(r['passes_chi2_screen'] for r in rows),
            'explicit_zero_reused_slots': sum(r['explicitly_zero_reused_count'] for r in rows),
            'new_slots_unrepresented': sum(r['new_quartics_unrepresented_count'] for r in rows),
            'quadratic_slots_unrepresented': sum(r['quadratic_slots_unrepresented'] for r in rows),
            'nonzero_reused_slots': sum(len(r['nonzero_reused_names']) for r in rows),
            'models': rows,
        }
    if len(cases) != 3 or any(v['models_checked'] != 16 or
                              v['explicit_zero_reused_slots'] + v['nonzero_reused_slots'] != 12 or
                              v['new_slots_unrepresented'] != 38 or
                              v['quadratic_slots_unrepresented'] != 8
                              for v in cases.values()):
        fail('Incomplete three-study operator inventory')
    return {'format': 't3-restricted-three-study-scalar-boundary-audit-v1',
            'scope': 'Saved restricted fitted inputs; no numerical rerun',
            'status': ('ExplicitReusedQuarticsZeroAcrossAllCases'
                       if all(v['nonzero_reused_slots'] == 0 for v in cases.values())
                       else 'NonzeroReusedQuarticsFound'),
            'historical_source_files_modified': False,
            'new_general_scalar_quartics_explicitly_certified_zero': False,
            'missing_general_scalar_mass_parameters_explicitly_certified_zero': False,
            'physical_matchete_rgbeta_mapping_certified': False,
            'cases': cases, 'source_sha256': hashes}


def summary_md(report: dict) -> str:
    lines = [
        '# Three historical T3 studies — scalar boundary audit', '',
        'Read-only inspection of saved fitted configurations and fit records. '
        'No fits, RGBeta integrations, Matchete matching or historical outputs were rerun.', '',
        '| Study | lambdaT3 A–D (E) | Input boundary | Models | Chi2 <= 5.86 and fit Success | Explicit reused quartics zero | New quartics absent | Quadratics absent |',
        '|---|---:|---|---:|---:|---:|---:|---:|',
    ]
    for name, c in report['cases'].items():
        interpretation = ('mu_UV=1e7 GeV (UV on)' if c['uv_running']
                          else 'mu_F=1e5 GeV (UV frozen)')
        lines.append(f"| `{name}` | {c['lambdaT3_A_to_D']:.8g} ({c['lambdaT3_E']:.8g}) | "
                     f"{interpretation} | {c['models_checked']} | {c['passes_chi2_screen']} | "
                     f"{c['explicit_zero_reused_slots']} / 12 | "
                     f"{c['new_slots_unrepresented']} / 38 | "
                     f"{c['quadratic_slots_unrepresented']} / 8 |")
    lines.extend(['',
        '## Meaning of the checks', '',
        '- **Explicitly zero:** one of the 12 model-slots of additional quartics already represented in the old fitted input state, recorded as exactly zero real and imaginary parts.',
        '- **Absent / unrepresented:** one of the 38 newer quartic slots or eight additional bilinears is not a parameter in the saved fitted input. It is **not** an independently checked zero-valued coefficient in a general-potential model.',
        '- UV-frozen fitted inputs retain `base_state.mu_gev=1e7` metadata, but their numerical values are **imposed at mu_F=1e5**; UV equations were not integrated.',
        '- Failed / poor-fitting cases remain in the output, identified by the fit record and chi2 threshold. Matching/fit success and operator completeness are different tests.',
        '', '## Scope of the scalar-potential conclusion', '',
        'The original restricted scalar potential remains a well-defined fixed-order leading-one-loop benchmark when absent additional terms are **assumed zero by model restriction**. The audit does not reconstruct a fully general scalar potential or certify quantum corrections, nonzero coupling maps or scalar vacuum stability.',
        '', '## Separate future general-scalar numerical studies', '',
        'Store new results only under `output/studies/general_scalar_extended/` with distinct run identifiers, input hashes, RG/matching scope and original-comparison references. **Never write to** `output/studies/lambda_5e-9_refit/`, `output/studies/fermion_start_lambda_comparison/` or the saved Stage 36 / Batch 7–8 output trees. See `docs/T3_GENERAL_SCALAR_STUDY_SEPARATION.md`.',
        '', '## Reproducibility', '',
        f"- Source JSON files fingerprinted: **{len(report['source_sha256'])}** (SHA-256 keys use portable `/` separators).",
        f"- Audit status: `{report['status']}`.",
        '- A separate CSV contains the 48 model-study records, including every poor-fit status and the distinction between explicit zero and absent parameters.',
        ''])
    return '\n'.join(lines)


def write_audit(root: Path, report: dict):
    root = Path(root)
    out = root / OUTPUT
    # The audit may overwrite its OWN regenerated summary, never source cases.
    if not (out.resolve().is_relative_to((root / 'output/studies').resolve()) and
            out.resolve() != (root / 'output/studies').resolve()):
        fail('Audit output is outside dedicated study namespace')
    out.mkdir(parents=True, exist_ok=True)
    (out / 'restricted_input_audit.json').write_text(
        json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    (out / 'restricted_input_audit.md').write_text(summary_md(report), encoding='utf-8')
    with (out / 'restricted_input_audit.csv').open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle)
        writer.writerow(['study', 'model', 'lambdaT3', 'boundary_scale_gev', 'uv_running',
                         'fit_status', 'chi2_fit', 'passes_chi2_screen',
                         'extra_quartic_slots', 'explicitly_zero_reused_count',
                         'new_quartics_unrepresented_count',
                         'quadratic_slots_unrepresented', 'nonzero_reused_names',
                         'fitted_config_path', 'fit_record_path'])
        for case in report['cases'].values():
            for row in case['models']:
                writer.writerow([row[k] if k != 'nonzero_reused_names' else
                                 ';'.join(row[k]) for k in
                                 ('study', 'model', 'lambdaT3', 'boundary_scale_gev',
                                  'uv_running', 'fit_status', 'chi2_fit',
                                  'passes_chi2_screen', 'extra_quartic_slots',
                                  'explicitly_zero_reused_count',
                                  'new_quartics_unrepresented_count',
                                  'quadratic_slots_unrepresented', 'nonzero_reused_names',
                                  'fitted_config_path', 'fit_record_path')])
    return out


def auditt3savedstudyscalarboundaries__main():
    import argparse
    parser = argparse.ArgumentParser(description=auditt3savedstudyscalarboundaries__doc)
    parser.add_argument('--root', type=Path, default=ROOT,
                        help='Local repository root (default: this script parent)')
    ns = parser.parse_args()
    try:
        report = build_audit(ns.root)
        out = write_audit(ns.root, report)
    except (OSError, ValueError) as exc:
        parser.exit(2, str(exc) + '\n')
    print('Three-study scalar audit: 48 model-case configurations; '
          + str(len(report['source_sha256'])) + ' source files SHA-256 fingerprinted')
    for name, case in report['cases'].items():
        print(name + ': ' + str(case['explicit_zero_reused_slots']) + '/12 explicit reused zeros, '
              + str(case['new_slots_unrepresented']) + '/38 new quartics absent, '
              + str(case['quadratic_slots_unrepresented']) + '/8 quadratic slots absent; '
              + str(case['passes_chi2_screen']) + '/16 pass fit screen')
    print('Output:', out / 'restricted_input_audit.md')
    if report['status'] != 'ExplicitReusedQuarticsZeroAcrossAllCases':
        parser.exit(2, 'NONZERO additional represented quartic(s) found: inspect report.\n')



def _v59_entry_AuditT3SavedStudyScalarBoundaries():
    auditt3savedstudyscalarboundaries__main()


if __name__ == "__main__":
    raise SystemExit(main())

