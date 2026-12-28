"""Independent validation calculations: bc native action.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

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
from validation.lagrangian.bc_registered_cg import auditt3bc110101_mass_basis_map_MODELS as auditt3bc_live110101_action_bridge_MODELS
from validation.lagrangian.bc_registered_cg import auditt3bc110101_mass_basis_map_MAT as MAT
from validation.lagrangian.bc_registered_cg import RGB
from validation.lagrangian.bc_registered_cg import auditt3bc110101_mass_basis_map_NATIVE as NATIVE
from validation.lagrangian.bc_registered_cg import auditt3bc110101_mass_basis_map_RGB_NATIVE as RGB_NATIVE
from validation.lagrangian.bc_registered_cg import auditt3bc110101_mass_basis_map_RGB_LIVE as RGB_LIVE
from validation.lagrangian.bc_registered_cg import auditt3bc110101_mass_basis_map_ROOT as ROOT
from validation.lagrangian.bc_registered_cg import auditt3bc110101_mass_basis_map_check_live as check_live
from validation.lagrangian.bc_registered_cg import auditt3bc110101_mass_basis_map_exact_map as exact_map
from validation.lagrangian.bc_registered_cg import auditt3bc110101_mass_basis_map_exact_number as exact_number
from validation.lagrangian.bc_registered_cg import auditt3bc110101_mass_basis_map_load as load
from validation.lagrangian.bc_registered_cg import auditt3bc110101_mass_basis_map_original_matchete_records as original_matchete_records

# VerifyT3BCMatchete110101Action reference
verifyt3bc_matchete110101_action_MODELS = ('B_-1', 'C_-1')
verifyt3bc_matchete110101_action_FORMAT = 't3-bc-live-matchete-110101-action-terms-v1'
SOURCE = 'Matchete live T3ExtendedBuildExtraQuarticCandidates and CheckLagrangian'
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
    verifyt3bc_matchete110101_action_require(doc.get('source') == SOURCE, 'unexpected evidence source')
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
STATUS = 'LiveLam110101SourceComponentCoefficientsPassed'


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
        verifyt3bc_native_lam110101_coefficients_require(row.get('status') == STATUS, model+': native source coefficient check failed')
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
        rows.append({'model':model,'status':STATUS,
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
    parser=argparse.ArgumentParser(description='Validate live RGBeta Lam 110101 component evidence, never promote physical matching.\n\nRun from project root after the Wolfram probe:\npython -m validation.matching.bc_native_action VerifyT3BCNativeLam110101Coefficients --input output/audits/t3_bc_native_lam/native_lam_coeff_v1.json\n')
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

MAT_LIVE = ROOT / 'output/audits/t3_bc_matchete_action/matchete_110101_v2.json'
RGB_LAM_LIVE = ROOT / 'output/audits/t3_bc_native_lam/native_lam_coeff_v4.json'
MAT_SOURCE = ROOT / 'Lagrangian/interactions/ScalarPotential.wl'
OUT = ROOT / 'output/audits/t3_bc_110101_live_action_bridge'
EXPECTED_A = sp.Matrix([[sp.Rational(1, 2), 1], [-sp.sqrt(3)/2, 0]])


def auditt3bc_live110101_action_bridge_require(cond: bool, explanation: str) -> None:
    if not cond:
        raise ValueError('B/C 110101 live-evidence action bridge: ' + explanation)


def digest(path: Path) -> str:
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


def run_one(model: str, native: dict, invariants: dict, covariance: dict) -> dict:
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


def run(mat_live_path: Path, rgb_live_path: Path, native_path: Path,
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
    models = [run_one(model, native, invariants, covariance) for model in auditt3bc_live110101_action_bridge_MODELS]
    return {
        'format': 't3-bc-live-evidence-gated-110101-action-identity-v1',
        'status': 'ExactExportedComponentActionIdentityWithSeparateLiveGates',
        'source_sha256': {str(path.resolve()): digest(path) for path in sources},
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
    p = argparse.ArgumentParser(description="B/C(-1) 110101: exact cross-tool quartic action identity, gated by live evidence.\n\nInputs are (i) verified live Matchete CheckLagrangian expressions,\n(ii) verified live RGBeta Lam 64/model coefficients, and (iii) independent\nnative Stage22 Matchete/RGBeta component tensors.  Proves the signed\npolynomial identity IN THE EXPORTED SU(2) COMPONENT BASIS.  Does not evaluate\nMatchete's live CG numerically here, check off-diagonal heavy masses, or Match[].\n\nRun from project root:\n python -u -X utf8 -m validation.matching.bc_native_action AuditT3BCLive110101ActionBridge \\\n  --run-id bc_live_action_bridge_v1\n")
    p.add_argument('--matchete-live', type=Path, default=MAT_LIVE)
    p.add_argument('--rgbeta-live', type=Path, default=RGB_LAM_LIVE)
    p.add_argument('--matchete-native', type=Path, default=NATIVE)
    p.add_argument('--rgbeta-invariants', type=Path, default=RGB_NATIVE)
    p.add_argument('--rgbeta-covariance', type=Path, default=RGB_LIVE)
    p.add_argument('--matchete-source', type=Path, default=MAT_SOURCE)
    p.add_argument('--run-id', required=True)
    p.add_argument('--output-root', type=Path, default=OUT)
    args = p.parse_args(argv)
    auditt3bc_live110101_action_bridge_require(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,63}',args.run_id) is not None,
            'invalid run ID')
    output=args.output_root/args.run_id/'summary.json'
    auditt3bc_live110101_action_bridge_require(not output.exists(), 'refusing to overwrite ' + str(output))
    result=run(args.matchete_live,args.rgbeta_live,args.matchete_native,
               args.rgbeta_invariants,args.rgbeta_covariance,args.matchete_source)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    for row in result['models']:
        print(f"{row['model']}: exact exported-basis action coefficients 64/64; "
              'sign and factor controls rejected',flush=True)
    print('Separate live Matchete and RGBeta gates passed; direct live CG/action equality NOT certified')
    print('Summary:',output)
    return 0


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('VerifyT3BCMatchete110101Action', 'VerifyT3BCNativeLam110101Coefficients', 'AuditT3BCLive110101ActionBridge')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.bc_native_action <check> [options]")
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


if __name__ == "__main__":
    raise SystemExit(main())
