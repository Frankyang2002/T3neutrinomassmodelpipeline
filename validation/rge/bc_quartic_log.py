"""Independent validation calculations: bc quartic log.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

from copy import deepcopy
import math
import re
from typing import Any
from typing import Mapping
import numpy as np
import argparse
import csv
import json
from pathlib import Path
import traceback
from validation.rge.GeneralT3MatcheteLogCoefficientAudit import read_json
from validation.rge.GeneralT3MatcheteLogCoefficientAudit import sha256_file
from validation.rge.GeneralT3MatcheteLogCoefficientAudit import decode_matrix
from validation.rge.GeneralT3MatcheteLogCoefficientAudit import replace_common_mass_logs
from validation.rge.GeneralT3MatcheteLogCoefficientAudit import _mixed_running_endpoint

# GeneralT3BCQuarticChannelLogAudit reference
generalt3bc_quartic_channel_log_audit_MODELS = ('B_-1', 'C_-1')
generalt3bc_quartic_channel_log_audit_CHANNELS = (
    ('lambdaT3', 'lambdaT3', 'native:lambdaT3'),
    ('lambdaHHdagS2S2', 'lambdaT3ExtraQ020020I1',
     'general:lambdaHHdagS2S2'),
    ('lambdaHHdagS1barS1bar', 'lambdaT3ExtraQ020200I1',
     'general:lambdaHHdagS1barS1bar'),
)
generalt3bc_quartic_channel_log_audit_FORMAT = 't3-bc-independent-three-quartic-log-audit-v1'
_DIRECT = frozenset((generalt3bc_quartic_channel_log_audit_CHANNELS[1][0], generalt3bc_quartic_channel_log_audit_CHANNELS[2][0]))
CHANNEL_BY_EFT = {eft: key for key, _symbol, eft in generalt3bc_quartic_channel_log_audit_CHANNELS}


def generalt3bc_quartic_channel_log_audit_require(ok: Any, message: str) -> None:
    if not bool(ok):
        raise ValueError('BC quartic-channel audit: ' + message)


def generalt3bc_quartic_channel_log_audit_validate_source_inventory(source: str) -> dict[str, int]:
    """Fail closed if the one-scale source's scalar coupling set has changed."""
    generalt3bc_quartic_channel_log_audit_require(isinstance(source, str) and source.strip(),
            'Matchete coefficient source is missing')
    found: dict[str, int] = {}
    for name in re.findall(r'Coupling\[(lambda[A-Za-z0-9]+),\s*\{\},\s*0\]', source):
        found[name] = found.get(name, 0) + 1
    required = {symbol for _key, symbol, _eft in generalt3bc_quartic_channel_log_audit_CHANNELS}
    generalt3bc_quartic_channel_log_audit_require(set(found) == required and all(found[s] > 0 for s in required),
            f'expected precisely three Matchete quartics {sorted(required)}, '
            f'observed {sorted(found)}')
    return found


def masked_endpoint(endpoint: Mapping[str, Any], active: str) -> dict:
    """Isolate one quartic in a deep copy; never touch running state in place."""
    generalt3bc_quartic_channel_log_audit_require(active in {item[0] for item in generalt3bc_quartic_channel_log_audit_CHANNELS},
            'unknown one-scale scalar quartic')
    generalt3bc_quartic_channel_log_audit_require(isinstance(endpoint, Mapping) and
            'lambdaT3' in endpoint and isinstance(endpoint.get('reused_quartics'), Mapping),
            'saved EFT1 endpoint lacks B/C direct quartic inventory')
    generalt3bc_quartic_channel_log_audit_require(all(name in endpoint['reused_quartics'] for name in _DIRECT),
            'missing a B/C direct quartic in EFT1 endpoint')
    out = deepcopy(dict(endpoint))
    zero = {'real': 0.0, 'imag': 0.0}
    if active != 'lambdaT3':
        out['lambdaT3'] = dict(zero)
    for name in _DIRECT:
        if active != name:
            out['reused_quartics'][name] = dict(zero)
    return out


def relative_error(a: np.ndarray, reference: np.ndarray) -> float:
    a = np.asarray(a, complex)
    ref = np.asarray(reference, complex)
    generalt3bc_quartic_channel_log_audit_require(a.shape == ref.shape == (3, 3) and np.isfinite(a).all() and
            np.isfinite(ref).all(), 'nonfinite or wrong-shaped C5')
    return float(np.linalg.norm(a-ref) / max(float(np.linalg.norm(ref)), 1e-38))


def eft_quartic_channels(case: Mapping[str, Any]) -> tuple[dict[str, np.ndarray], np.ndarray, dict]:
    """Read signed, *saved* EFT1 decomposition; never recompute or fit it."""
    from validation.rge.GeneralT3MatcheteLogCoefficientAudit import decode_matrix
    generalt3bc_quartic_channel_log_audit_require(case.get('case') == '1111', 'need U=E=W=S=1 saved ablation case')
    p = case.get('quartic_provenance')
    generalt3bc_quartic_channel_log_audit_require(isinstance(p, Mapping), 'missing saved quartic provenance')
    signs = p.get('bc_direct_quartic_channel_signs')
    generalt3bc_quartic_channel_log_audit_require(isinstance(signs, Mapping) and all(
            signs.get('general:'+name) == -1 for name in _DIRECT),
            'saved case lacks the TWO required conditional B/C sign flips')
    generalt3bc_quartic_channel_log_audit_require(p.get('bc_direct_quartic_map_physically_certified') is False,
            'unexpectedly certified B/C conditional sign map')
    entries = case.get('per_general_interaction')
    generalt3bc_quartic_channel_log_audit_require(isinstance(entries, list), 'missing EFT1 per-channel decomposition')
    rows = [x for x in entries if x.get('category') == 'quartic_decomposition']
    counts = [x.get('name') for x in rows]
    generalt3bc_quartic_channel_log_audit_require(len(counts) == len(set(counts)), 'duplicate EFT1 quartic channel')
    generalt3bc_quartic_channel_log_audit_require(all(counts.count(channel) == 1 for channel in CHANNEL_BY_EFT),
            'missing or duplicate B/C quartic in EFT1 decomposition')
    log_mu = math.log(1e5/1e3)
    channels = {name: decode_matrix(next(x['c5_leading_log'] for x in rows
                       if x['name'] == name))/(2*log_mu)
                for name in CHANNEL_BY_EFT}
    total = decode_matrix(case['c5_induced_wilson_log'])/(2*log_mu)
    sum_of_all = sum((decode_matrix(x['c5_leading_log'])/(2*log_mu)
                      for x in rows), np.zeros((3, 3), complex))
    all_residual = relative_error(sum_of_all, total)
    relevant_sum = sum(channels.values(), np.zeros((3, 3), complex))
    three_residual = relative_error(relevant_sum, total)
    generalt3bc_quartic_channel_log_audit_require(all_residual < 1e-8,
            f'EFT1 quartic decomposition does not close (error={all_residual:.3g})')
    generalt3bc_quartic_channel_log_audit_require(three_residual < 1e-8,
            f'additional nonzero EFT1 HHSS channels detected (error={three_residual:.3g})')
    return channels, total, {
        'all_eft1_quartics_sum_relative_error': all_residual,
        'three_selected_eft1_quartics_sum_relative_error': three_residual,
        'all_eft1_channel_names': counts,
        'direct_quartics_have_conditional_negative_sign': True,
        'spinor_normalization_certified': False,
    }


def generalt3bc_quartic_channel_log_audit_run_channel_comparison(model: str, *, case: dict, endpoint: dict,
                           heavy: tuple, coefficient_text: str,
                           original_compiled: Any, shifted_compiled: Any,
                           prior_matchete: np.ndarray,
                           hierarchy_factors: tuple[int, ...] = (1,)) -> dict:
    """Run independent one-scale channel toggles and saved-EFT1 comparisons."""
    from Numerical.optimisation.conditional import RunT3GeneralScalarBCExploratoryFit as bc
    from validation.rge.GeneralT3MatcheteLogCoefficientAudit import (
        compare_coefficients, encode_matrix, decode_matrix,
    )
    generalt3bc_quartic_channel_log_audit_require(model in generalt3bc_quartic_channel_log_audit_MODELS, 'only B_-1 and C_-1 are supported')
    generalt3bc_quartic_channel_log_audit_require(hierarchy_factors and hierarchy_factors[0] == 1 and
            len(set(hierarchy_factors)) == len(hierarchy_factors) and
            all(type(x) is int and x >= 1 for x in hierarchy_factors),
            'hierarchy factors must be unique positive integers beginning with 1')
    symbols = generalt3bc_quartic_channel_log_audit_validate_source_inventory(coefficient_text)
    eft, eft_total, eft_audit = eft_quartic_channels(case)
    expected_one_scale = decode_matrix(case['c5_matching_anchored_reference'])
    prior = np.asarray(prior_matchete, complex)
    generalt3bc_quartic_channel_log_audit_require(prior.shape == (3, 3) and np.isfinite(prior).all(),
            'prior independent Matchete derivative must be a finite 3x3 matrix')
    scans = []
    for hierarchy in hierarchy_factors:
        mass = np.asarray(heavy[0], float)*hierarchy
        current_heavy = (mass, heavy[1], heavy[2], heavy[3])
        full_original = bc.c5_at_endpoint(model,endpoint,current_heavy,original_compiled)
        full_shifted = bc.c5_at_endpoint(model,endpoint,current_heavy,shifted_compiled)
        full_derivative = (full_shifted-full_original)/math.log(2)
        one_scale_by_channel: dict[str, np.ndarray] = {}
        derivatives: dict[str, np.ndarray] = {}
        output_channels = []
        for key, symbol, eft_name in generalt3bc_quartic_channel_log_audit_CHANNELS:
            masked = masked_endpoint(endpoint,key)
            original = bc.c5_at_endpoint(model,masked,current_heavy,original_compiled)
            shifted = bc.c5_at_endpoint(model,masked,current_heavy,shifted_compiled)
            matchete = (shifted-original)/math.log(2)
            eft1 = eft[eft_name]/hierarchy
            comparison = compare_coefficients(matchete, eft1)
            one_scale_by_channel[key] = original
            derivatives[key] = matchete
            output_channels.append({
                'quartic': key,
                'matchete_symbol': symbol,
                'eft1_channel': eft_name,
                'matchete_common_log_coefficient': encode_matrix(matchete),
                'eft1_common_log_coefficient': encode_matrix(eft1),
                'comparison': comparison,
            })
        sum_original = sum(one_scale_by_channel.values(), np.zeros((3,3), complex))
        sum_derivative = sum(derivatives.values(), np.zeros((3,3), complex))
        closure = {
            'matchete_original_three_channel_closure': relative_error(sum_original, full_original),
            'matchete_log_three_channel_closure': relative_error(sum_derivative, full_derivative),
            'matchete_vs_prior_independent_log': (relative_error(full_derivative,prior)
                                                 if hierarchy == 1 else None),
            'matchete_original_vs_signed_ablation_anchor': (
                relative_error(full_original,expected_one_scale)
                if hierarchy == 1 else None),
            'eft1_log_three_channel_closure': eft_audit['three_selected_eft1_quartics_sum_relative_error'],
        }
        generalt3bc_quartic_channel_log_audit_require(closure['matchete_original_three_channel_closure'] < 1e-8 and
                closure['matchete_log_three_channel_closure'] < 1e-8,
                f'{model}: three Matchete quartics do not reproduce full one-scale C5')
        if hierarchy == 1:
            generalt3bc_quartic_channel_log_audit_require(closure['matchete_vs_prior_independent_log'] < 1e-5 and
                    closure['matchete_original_vs_signed_ablation_anchor'] < 1e-5,
                    f'{model}: full one-scale result differs from saved signed audit')
        full_compare = compare_coefficients(full_derivative,eft_total/hierarchy)
        scans.append({
            'heavy_mass_scale_factor': hierarchy,
            'channels': output_channels,
            'total_comparison': full_compare,
            'checks': closure,
        })
    return {
        'format': generalt3bc_quartic_channel_log_audit_FORMAT,
        'model': model,
        'status': 'Computed',
        'coupling_occurrences_in_one_scale_source': symbols,
        'hierarchy_scan': scans,
        'eft1_source_channel_diagnostics': eft_audit,
        'matchete_direct_quartic_map': 'lambda_Matchete=-lambda_RGBeta (conditional)',
        'normalization_factors_are_diagnostics_only': True,
        'independent_hard_matching_computed': False,
        'spinor_and_quartic_mapping_certified': False,
    }

# RunT3BCQuarticChannelLogAudit reference
runt3bc_quartic_channel_log_audit_MODELS = generalt3bc_quartic_channel_log_audit_MODELS
runt3bc_quartic_channel_log_audit_CHANNELS = generalt3bc_quartic_channel_log_audit_CHANNELS
runt3bc_quartic_channel_log_audit_FORMAT = generalt3bc_quartic_channel_log_audit_FORMAT
runt3bc_quartic_channel_log_audit_require = generalt3bc_quartic_channel_log_audit_require
runt3bc_quartic_channel_log_audit_run_channel_comparison = generalt3bc_quartic_channel_log_audit_run_channel_comparison
runt3bc_quartic_channel_log_audit_validate_source_inventory = generalt3bc_quartic_channel_log_audit_validate_source_inventory


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'output/studies/general_scalar_extended'
FIT_ROOT = BASE/'thesis_general_all16'
CASE_ROOT = BASE/'general_sequential_rge_ablation'
LOG_ROOT = BASE/'general_log_coefficient_audit'
OUTPUT_ROOT = BASE/'general_bc_quartic_channel_log_audit'
COEFF_ROOT = ROOT/'output/general_t3_mass_eigen_matchete/one_loop_probe'


def tag(model: str) -> str:
    return model.replace('-','m')


def inputs(model: str, args: argparse.Namespace) -> dict:
    runt3bc_quartic_channel_log_audit_require(model in runt3bc_quartic_channel_log_audit_MODELS,'unknown B/C model')
    fit = FIT_ROOT/args.source_run/tag(model)
    case = CASE_ROOT/args.case_run/tag(model)/'cases.json'
    log = LOG_ROOT/args.reference_audit/tag(model)/'log_audit.json'
    coeff = COEFF_ROOT/(tag(model)+'_final_one_loop_probe_weinberg_ordered_coefficient.inputform.txt')
    paths = {'fit_result':fit/'result.json', 'fitted_config':fit/'fitted_config.json',
             'signed_cases':case,'reference_log_audit':log,'one_scale_matchete':coeff}
    problems = [f'{key}: {p}' for key,p in paths.items() if not p.is_file()]
    if not problems:
        try:
            runt3bc_quartic_channel_log_audit_validate_source_inventory(coeff.read_text(encoding='utf-8-sig'))
            data = read_json(case)
            runt3bc_quartic_channel_log_audit_require(data.get('model') == model and data.get('status') == 'Computed'
                    and data.get('cases',{}).get('1111',{}).get('case') == '1111',
                    'saved signed U=E=W=S=1 ablation missing')
            p = data['cases']['1111']['quartic_provenance']
            runt3bc_quartic_channel_log_audit_require(all(p.get('bc_direct_quartic_channel_signs',{}).get(
                        'general:'+q) == -1 for q in
                        ('lambdaHHdagS2S2','lambdaHHdagS1barS1bar')),
                    'signed EFT1 quartic map missing from case')
            old = read_json(log)
            runt3bc_quartic_channel_log_audit_require(old.get('model') == model and old.get('status') == 'Computed',
                    'reference independent Matchete log absent')
            runt3bc_quartic_channel_log_audit_require(old.get('saved_case_record_sha256') == sha256_file(case) and
                    old.get('saved_fit_result_sha256') == sha256_file(fit/'result.json') and
                    old.get('saved_fitted_config_sha256') == sha256_file(fit/'fitted_config.json'),
                    'reference log audit was computed from DIFFERENT fitted/signed files')
        except Exception as exc:
            problems.append(f'failed source validation: {exc}')
    return {'model':model,'ready':not problems,'errors':problems,'paths':paths}


def _save(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n', encoding='utf-8')


def _row(model: str, factor: int, ch: dict) -> dict:
    c = ch['comparison']
    return {'model':model,'mf_scale':factor,
            'quartic':ch['quartic'],'matchete_symbol':ch['matchete_symbol'],
            'matchete_norm':c['matchete_spurion_frobenius_gev_inverse'],
            'eft1_norm':c['eft_spurion_frobenius_gev_inverse'],
            'matchete_over_eft_norm':c['matchete_over_eft_norm'],
            'best_fit_factor_real':c['best_fit_complex_factor']['real'],
            'best_fit_factor_imag':c['best_fit_complex_factor']['imag'],
            'matrix_residual_after_factor':c['relative_matrix_residual_after_best_fit_factor'],
            'relative_difference_factor1':c['relative_matrix_difference_at_assumed_factor_1']}


def parse_args(argv=None):
    p=argparse.ArgumentParser(description='B(-1)/C(-1) three-quartic Matchete log vs signed EFT1 decomposition.\n\nRead-only use of the EXISTING thesis16_merged_v1 fitted endpoints, signed B/C\nablation cases, and independent common-log audit. No refit or RGE change.\n\n  python -X utf8 -m validation.rge.bc_quartic_log RunT3BCQuarticChannelLogAudit --check-only\n  python -X utf8 -m validation.rge.bc_quartic_log RunT3BCQuarticChannelLogAudit --run-id bc_channel_log_01\n')
    p.add_argument('--source-run',default='thesis16_merged_v1')
    p.add_argument('--case-run',default='general_seq_bc_signed_01')
    p.add_argument('--reference-audit',default='log_bc_signed_01')
    p.add_argument('--run-id',default='bc_channel_log_01')
    p.add_argument('--models',default='B_-1,C_-1')
    p.add_argument('--hierarchy-factors',default='1',
                   help='Optional MF scaling, e.g. 1,2,4; default only 1')
    p.add_argument('--check-only',action='store_true')
    return p.parse_args(argv)


def runt3bc_quartic_channel_log_audit_main(argv=None) -> int:
    args=parse_args(argv)
    for s in (args.source_run,args.case_run,args.reference_audit,args.run_id):
        runt3bc_quartic_channel_log_audit_require(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,63}',s) is not None,
                f'invalid safe run-id: {s}')
    models=tuple(x.strip() for x in args.models.split(',') if x.strip())
    runt3bc_quartic_channel_log_audit_require(models and len(models) == len(set(models)) and set(models)<=set(runt3bc_quartic_channel_log_audit_MODELS),
            'expected B_-1 and/or C_-1 without duplicates')
    try:
        scales=tuple(int(s.strip()) for s in args.hierarchy_factors.split(','))
    except ValueError as exc:
        raise ValueError('hierarchy factors must be integers') from exc
    runt3bc_quartic_channel_log_audit_require(scales and scales[0] == 1 and len(set(scales)) == len(scales) and
            all(k>0 for k in scales), 'hierarchy factors must start at 1')
    checks=[inputs(m,args) for m in models]
    for chk in checks:
        print(chk['model'],'Ready' if chk['ready'] else 'Blocked',
              '; '.join(chk['errors']),flush=True)
    if args.check_only:
        return 0 if all(chk['ready'] for chk in checks) else 2
    dest=OUTPUT_ROOT/args.run_id
    runt3bc_quartic_channel_log_audit_require(not dest.exists(),f'refusing to overwrite output: {dest}')
    dest.mkdir(parents=True)
    results=[]; rows=[]
    for chk in checks:
        model=chk['model']
        if not chk['ready']:
            result={'model':model,'status':'Blocked','error':'; '.join(chk['errors'])}
        else:
            try:
                from Numerical.optimisation.conditional import RunT3GeneralScalarBCExploratoryFit as bc
                from Numerical.sources.NativeCoefficients import compile_coefficient
                fit=chk['paths']['fit_result'].parent
                case=read_json(chk['paths']['signed_cases'])['cases']['1111']
                prior=read_json(chk['paths']['reference_log_audit'])
                source=chk['paths']['one_scale_matchete'].read_text(encoding='utf-8-sig')
                shifted,log_inventory=replace_common_mass_logs(source)
                original_compiled=compile_coefficient(source)
                shifted_compiled=compile_coefficient(shifted)
                endpoint,heavy,endpoint_info=_mixed_running_endpoint(model,fit)
                result=runt3bc_quartic_channel_log_audit_run_channel_comparison(model,case=case,endpoint=endpoint,
                    heavy=heavy,coefficient_text=source,
                    original_compiled=original_compiled,shifted_compiled=shifted_compiled,
                    prior_matchete=decode_matrix(
                        prior['hierarchy_scan'][0]['matchete_common_log_coefficient']),
                    hierarchy_factors=scales)
                result['provenance']={
                    'fit_result_sha256':sha256_file(chk['paths']['fit_result']),
                    'fitted_config_sha256':sha256_file(chk['paths']['fitted_config']),
                    'signed_cases_sha256':sha256_file(chk['paths']['signed_cases']),
                    'prior_log_audit_sha256':sha256_file(chk['paths']['reference_log_audit']),
                    'one_scale_source_sha256':sha256_file(chk['paths']['one_scale_matchete']),
                    'endpoint_reconstruction':endpoint_info,
                    'log_shift_inventory':log_inventory,
                    'no_existing_outputs_modified':True,
                }
                _save(dest/tag(model)/'channel_audit.json',result)
                for scan in result['hierarchy_scan']:
                    for channel in scan['channels']:
                        rows.append(_row(model,scan['heavy_mass_scale_factor'],channel))
                for channel in result['hierarchy_scan'][0]['channels']:
                    c=channel['comparison']
                    print(f'{model:4s} {channel["quartic"]:28s} '
                          f'factor={c["best_fit_complex_factor"]["real"]:.6g} '
                          f'residual={100*c["relative_matrix_residual_after_best_fit_factor"]:.4f}%',
                          flush=True)
            except Exception as exc:
                result={'model':model,'status':'Blocked','error':f'{type(exc).__name__}: {exc}',
                        'traceback':traceback.format_exc(limit=9)}
                _save(dest/tag(model)/'error.json',result)
                print(model,'Blocked',result['error'],flush=True)
        results.append(result)
        summary={'format':runt3bc_quartic_channel_log_audit_FORMAT,'source_run':args.source_run,
                 'case_run':args.case_run,'reference_audit':args.reference_audit,
                 'requested_models':list(models),
                 'computed':sum(x['status']=='Computed' for x in results),
                 'model_rows':[{'model':x['model'],'status':x['status'],
                      'error':x.get('error',''),
                      'total_at_MF':(x['hierarchy_scan'][0]['total_comparison']
                          if x['status']=='Computed' else None),
                      'closure_at_MF':(x['hierarchy_scan'][0]['checks']
                          if x['status']=='Computed' else None)} for x in results],
                 'conditional_quartic_sign_map_certified':False,
                 'hard_matching_independently_calculated':False}
        _save(dest/'summary.json',summary)
    if rows:
        cols=list(rows[0]);out=dest/'summary.csv'
        with out.open('w',newline='',encoding='utf-8') as fh:
            writer=csv.DictWriter(fh,fieldnames=cols)
            writer.writeheader();writer.writerows(rows)
    print('Output:',dest/'summary.json')
    return 0 if all(x['status']=='Computed' for x in results) else 2


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('RunT3BCQuarticChannelLogAudit',)
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.bc_quartic_log <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'RunT3BCQuarticChannelLogAudit':
        raise SystemExit(runt3bc_quartic_channel_log_audit_main())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
