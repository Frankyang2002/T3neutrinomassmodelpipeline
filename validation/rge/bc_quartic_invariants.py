"""Independent validation calculations: bc quartic invariants.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import json
from itertools import product
from pathlib import Path
import sympy as sp
from validation.conventions.group_factors.bc_quartic_covariance import bc_quartic_remainder_covariance_PROPOSED as verify_generalt3bc_quartic_covariance_correction_PROPOSED
from validation.conventions.group_factors.bc_quartic_covariance import bc_quartic_remainder_covariance_FIELDS as FIELDS
from validation.conventions.group_factors.bc_quartic_covariance import MODELS
from validation.conventions.group_factors.bc_quartic_covariance import bc_quartic_remainder_covariance_components as verify_generalt3bc_quartic_covariance_correction_components
from validation.conventions.group_factors.bc_quartic_covariance import group_blocks
from validation.conventions.group_factors.quartic_basis_algebra import solve_basis
from validation.conventions.group_factors.quartic_basis_algebra import exact
from validation.conventions.group_factors.bc_quartic_covariance import bc_quartic_remainder_covariance_PROPOSED as verify_generalt3bc_quartic_native_invariants_PROPOSED
from validation.conventions.group_factors.bc_quartic_covariance import OLD
from validation.conventions.group_factors.bc_quartic_covariance import bc_quartic_remainder_covariance_components as verify_generalt3bc_quartic_native_invariants_components
from validation.conventions.group_factors.bc_quartic_covariance import run as run_python
from validation.conventions.group_factors.bc_quartic_covariance import rg_beta110101_covariance_covariance as covariance
from validation.conventions.group_factors.bc_quartic_covariance import ORIGINAL_FIRST
from validation.conventions.group_factors.bc_quartic_covariance import ORIGINAL_REUSED
from validation.conventions.group_factors.bc_quartic_covariance import EXPECTED
from validation.conventions.group_factors.bc_quartic_covariance import rg_beta110101_covariance_PROPOSED as verify_generalt3su2_tensor110101_correction_PROPOSED
from validation.conventions.group_factors.bc_quartic_covariance import rg_beta110101_covariance_components as verify_generalt3su2_tensor110101_correction_components
from validation.conventions.group_factors.bc_quartic_covariance import INDEX_GRID

# VerifyGeneralT3BCQuarticCovarianceCorrection reference
ROOT = Path('output/general_t3_stage22')
FORMAT = 'stage24-live-rgbeta-bc-postfix-covariance-v1'


def verify_generalt3bc_quartic_covariance_correction_verify(wl: dict, matchete: dict) -> dict:
    if wl.get('format') != FORMAT or wl.get('physical_coupling_mapping_certified') is not False:
        raise ValueError('Wrong Stage24 post-fix Wolfram source phase or certification status')
    if wl.get('native_non_covariant_slots') != 0 or wl.get('native_covariant_slots') != 8:
        raise ValueError('Native Stage24 covariance inventory incomplete')
    if set(wl.get('models', {})) != set(MODELS):
        raise ValueError('Expected B_-1 and C_-1 post-fix native models')
    if not isinstance(matchete, dict) or any(m not in matchete.get('models',{}) for m in MODELS):
        raise ValueError('Matchete models missing')
    n = 0
    for model in MODELS:
        records = wl['models'][model]
        if set(records) != set(verify_generalt3bc_quartic_covariance_correction_PROPOSED):
            raise ValueError(model+': incomplete native quartic symbol inventory')
        mt = matchete['models'][model]['tensors']
        bycount = {}
        for row in mt:
            k = ''.join(str(v) for v in row['counts'])
            bycount.setdefault(k, []).append(row)
        for symbol, entry in records.items():
            ref = [verify_generalt3bc_quartic_covariance_correction_components(verify_generalt3bc_quartic_covariance_correction_PROPOSED[symbol])[idx]
                   for idx in product(range(2), repeat=4)]
            for tag in ('native', 'proposed'):
                audit = entry.get(tag, {})
                if audit.get('su2_covariant') is not True or audit.get('nonzero_residual_components_by_generator') != [0,0,0]:
                    raise ValueError(model+'/'+symbol+': noncovariant registered '+tag)
                actual = audit.get('component_tensor_flat_inputform')
                if not isinstance(actual,list) or len(actual) != len(ref):
                    raise ValueError(model+'/'+symbol+': incomplete '+tag+' components')
                if any(sp.simplify(exact(v) - wanted) != 0 for v,wanted in zip(actual,ref)):
                    raise ValueError(model+'/'+symbol+': incorrect native '+tag+' tensor')
            key = ''.join(str(FIELDS[symbol].count(f)) for f in ('H','Hdag','S1','S1dag','S2','S2dag'))
            mats = bycount.get(key,[])
            if len(mats)!=1 or mats[0]['species'] != FIELDS[symbol]:
                raise ValueError(model+'/'+symbol+': Matchete reference field order or rank changed')
            candidate = {
                'counts': mats[0]['counts'], 'dimensions': mats[0]['dimensions'],
                'species': mats[0]['species'], 'symbol': symbol,
                'components': entry['native']['component_tensor_flat_inputform']
            }
            geom = solve_basis(mats,[candidate])
            if geom.get('r_in_m') != [['1']] or geom.get('maximum_exact_component_residual') != '0':
                raise ValueError(model+'/'+symbol+': exact native Matchete geometry changed')
            n += 1
    if n!=8:
        raise ValueError('Wrong post-fix slot count')
    return {'models_verified':2,'native_su2_pass':8,
            'native_exact_matchete_tensor_matches':8,
            'global_field_component_basis_certified':False,
            'physical_coupling_mapping_certified':False}


def verify_generalt3bc_quartic_covariance_correction_main():
    p=argparse.ArgumentParser(description='Fail-closed Stage24 local post-fix live RGBeta SU(2) comparison.\n\nThis verifies 8 registered native quartic contractions against independently\nspecified component tensors and the original Matchete quartic tensor basis.\nIt is NOT a physical coupling-normalisation certificate.\n\npython -m validation.rge.bc_quartic_invariants VerifyGeneralT3BCQuarticCovarianceCorrection\n')
    p.add_argument('--input-dir',type=Path,default=ROOT)
    p.add_argument('--wolfram-export',type=Path,
                   default=ROOT/'stage24_bc_postfix_wolfram_native_covariance.json')
    a=p.parse_args()
    try:
        wl=json.loads(a.wolfram_export.read_text(encoding='utf-8-sig'))
        m=json.loads((a.input_dir/'matchete_tensors.json').read_text(encoding='utf-8-sig'))
        status=verify_generalt3bc_quartic_covariance_correction_verify(wl,m)
    except (ValueError,KeyError,TypeError,IndexError,OSError) as exc:
        p.exit(2,'Stage24 post-fix verification FAILED: '+str(exc)+'\n')
    print('Stage24 post-fix live registered RGBeta verification:',status)
    print('Physical coupling normalisation: UNCERTIFIED')

# VerifyGeneralT3BCQuarticNativeInvariants reference
DEFAULT=Path('output/general_t3_stage22')


def verify_generalt3bc_quartic_native_invariants_verify(py, wl):
    if py.get('totals',{}).get('old_non_covariant_slots')!=8 or py.get('physical_coupling_mapping_certified') is not False:
        raise ValueError('Invalid Stage24 Python evidence')
    if wl.get('format')!='stage24-live-rgbeta-bc-other-quartic-covariance-v1' or wl.get('physical_coupling_mapping_certified') is not False:
        raise ValueError('Invalid Wolfram Stage24 export')
    if set(wl.get('models',{})) != set(MODELS):raise ValueError('B/C live model count mismatch')
    n=0
    for model in MODELS:
        w=wl['models'][model]
        if set(w)!=set(verify_generalt3bc_quartic_native_invariants_PROPOSED):raise ValueError('Unexpected B/C live quartic name inventory')
        for sym,item in w.items():
            expected_new=[verify_generalt3bc_quartic_native_invariants_components(verify_generalt3bc_quartic_native_invariants_PROPOSED[sym])[i] for i in product(range(2),repeat=4)]
            expected_old=[verify_generalt3bc_quartic_native_invariants_components(OLD[sym])[i] for i in product(range(2),repeat=4)]
            for key,values,flag in [('native',expected_old,False),('proposed',expected_new,True)]:
                audit=item[key]
                if audit.get('su2_covariant') is not flag or len(audit.get('nonzero_residual_components_by_generator',[]))!=3:
                    raise ValueError(model+'/'+sym+': unexpected live generator result')
                residuals=audit['nonzero_residual_components_by_generator']
                if (residuals==[0,0,0]) is not flag:
                    raise ValueError(model+'/'+sym+': live residual counts incoherent')
                actual=audit.get('component_tensor_flat_inputform')
                if not isinstance(actual,list) or len(actual)!=16 or any(sp.simplify(exact(v)-e)!=0 for v,e in zip(actual,values)):
                    raise ValueError(model+'/'+sym+': Wolfram/Python component tensor mismatch: '+key)
            n+=1
    return {'models_verified':2,'native_failed_expected':n,'proposed_su2_pass':n,
            'exact_python_wolfram_components_agree':True,
            'physical_coupling_mapping_certified':False}


def verify_generalt3bc_quartic_native_invariants_main():
    p=argparse.ArgumentParser(description='Fail-closed comparison of independent Stage24 Wolfram and Python B/C audits.\n\npython -m validation.rge.bc_quartic_invariants VerifyGeneralT3BCQuarticNativeInvariants\n')
    p.add_argument('--input-dir',type=Path,default=DEFAULT)
    p.add_argument('--wolfram-export',type=Path,default=DEFAULT/'stage24_bc_wolfram_native_covariance.json')
    args=p.parse_args()
    try:
        if not args.wolfram_export.is_file():raise ValueError('Missing live Wolfram Stage24 export')
        py=run_python(args.input_dir)
        wl=json.loads(args.wolfram_export.read_text(encoding='utf-8-sig'))
        result=verify_generalt3bc_quartic_native_invariants_verify(py,wl)
    except (ValueError,KeyError,TypeError,IndexError,OSError) as exc:
        p.exit(2,'Stage24 live check FAILED: '+str(exc)+'\n')
    print('Stage24 live B/C proposed invariant check:',result)
    print('Physical coupling mapping: UNCERTIFIED; production unchanged')

# VerifyGeneralT3SU2Tensor110101Correction reference
def check(data: dict) -> dict:
    if data.get('format') != 'stage22-live-rgbeta-su2-covariance-v1':
        raise ValueError('Unrecognised live Wolfram covariance evidence format')
    if data.get('physical_coupling_mapping_certified') is not False or data.get('potential_prefactors_verified') is not False:
        raise ValueError('Unexpected physical certification in live diagnostic')
    if set(data.get('models',{})) != {'B_-1','C_-1'}:
        raise ValueError('Expected exactly B_-1/C_-1')
    for label in ('B_-1','C_-1'):
        m=data['models'][label]
        if m.get('native_registered_symbols') != [ORIGINAL_FIRST,ORIGINAL_REUSED]:
            raise ValueError(f'{label}: unexpected registered coupling inventory')
        expr=m.get('native_expression_inputform')
        if not isinstance(expr,list) or len(expr)!=2:
            raise ValueError(f'{label}: missing two native invariant expressions')
        e=[''.join(s.split()) for s in expr]
        if e != [EXPECTED[ORIGINAL_FIRST],verify_generalt3su2_tensor110101_correction_PROPOSED]:
            raise ValueError(f'{label}: corrected native expressions not registered')
        audits=m.get('native_covariance_audits')
        if not isinstance(audits,list) or len(audits)!=2:
            raise ValueError(f'{label}: missing native covariance tests')
        for i,expression in enumerate(expr):
            audit=audits[i]
            if audit.get('su2_covariant') is not True or audit.get('nonzero_residual_components_by_generator') != [0,0,0]:
                raise ValueError(f'{label}: native invariant {i} is not SU(2)-covariant')
            expected=[str(verify_generalt3su2_tensor110101_correction_components(expression)[idx]) for idx in INDEX_GRID]
            if audit.get('component_tensor_flat_inputform') != expected:
                raise ValueError(f'{label}: live component tensor differs from the exact Python tensor')
    return {'models_verified':2,'registered_symbols_verified':4,
            'all_native_generator_residuals_zero':True,
            'physical_coupling_mapping_certified':False}


def verify_generalt3su2_tensor110101_correction_main():
    parser=argparse.ArgumentParser(description='Verify the new live Wolfram registered 110101 quartic invariants in B_-1/C_-1.\n\nRun the pre-existing ExportGeneralT3SU2NativeCovariance.wl after installing\nT3RGBetaModel.wl. This checker accepts ONLY post-fix live source evidence.\nGeometry is not a physical coupling-normalisation certificate.\n')
    parser.add_argument('--input',type=Path,default=Path('output/general_t3_stage22/stage22_110101_wolfram_native_covariance.json'))
    args=parser.parse_args()
    result=check(json.loads(args.input.read_text(encoding='utf-8-sig')))
    print('Stage22 live B/C corrected SU(2) invariant check:',result)
    print('Physical coupling normalisation: UNCERTIFIED')


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('VerifyGeneralT3BCQuarticCovarianceCorrection', 'VerifyGeneralT3BCQuarticNativeInvariants', 'VerifyGeneralT3SU2Tensor110101Correction')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.bc_quartic_invariants <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'VerifyGeneralT3BCQuarticCovarianceCorrection':
        verify_generalt3bc_quartic_covariance_correction_main()
    elif check == 'VerifyGeneralT3BCQuarticNativeInvariants':
        verify_generalt3bc_quartic_native_invariants_main()
    elif check == 'VerifyGeneralT3SU2Tensor110101Correction':
        verify_generalt3su2_tensor110101_correction_main()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
