"""Independent validation calculations: normalisation checks.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import math
from pathlib import Path
import numpy as np
from validation.rge.GeneralT3ConditionalBCQuarticNormalization import CHANNEL_FACTORS
from validation.rge.GeneralT3MatcheteLogCoefficientAudit import read_json as checkt3bc_fixed_normalization_read_json
from validation.rge.GeneralT3MatcheteLogCoefficientAudit import decode_matrix
import sys
from Numerical.running.Wilson import MODELS as runt3_general_wilson_normalization_audit_MODELS
from Numerical.running.Wilson import tag
from Numerical.running.Wilson import verify_batch
from Numerical.running.Wilson import read_json as runt3_general_wilson_normalization_audit_read_json
from Numerical.running.Wilson import save_json
from Numerical.running.Wilson import digest
from validation.rge.GeneralT3WilsonNormalizationAudit import FORMAT
from validation.rge.GeneralT3WilsonNormalizationAudit import STATUS
from validation.rge.GeneralT3WilsonNormalizationAudit import audit_model
from validation.rge.GeneralT3WilsonNormalizationAudit import master_evidence
from validation.rge.workflows.wilson_evolution import verified_source_path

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


if __name__ == "__main__":
    raise SystemExit(main())
