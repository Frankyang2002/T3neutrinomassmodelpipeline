"""Independent validation calculations: quartic projection checks.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys
import numpy as np
from RGE.general.GenerateGeneralT3RGBetaBasis import quartic_declaration_source
from RGE.running.intermediate import Aminus4EFT1Couplings as eft
from validation.rge import Aminus4EFT1Audit as audit
import hashlib
from itertools import product
import sympy as sp
from validation.conventions.group_factors.TripletIntertwiner import ALL
from validation.conventions.group_factors.TripletIntertwiner import EPS
from validation.conventions.group_factors.TripletIntertwiner import run as stage27_run
from validation.conventions.group_factors.TripletIntertwiner import zero

# VerifyAminus4GlobalQuarticProjection reference
ROOT = Path(__file__).resolve().parents[2]







QUARTICS = frozenset({
    'lambdaH', 'lambdaS1', 'lambdaS2', 'lambdaS2Adj',
    'lambdaH1', 'lambdaH2', 'lambdaH2Adj', 'lambda12', 'lambdaT3',
})
NONQUARTICS = eft.BETA_NAMES - QUARTICS
COORDINATES = audit.SCALAR_NAMES


class ProjectionError(ValueError):
    """Unverified native export, source change or incompatible beta input."""


def require(condition, reason: str) -> None:
    if not condition:
        raise ProjectionError(reason)


def read_json(path: Path) -> dict:
    payload = json.loads(path.read_text(encoding='utf-8-sig'))
    require(isinstance(payload, dict), f'{path}: expected JSON object')
    return payload


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_source(root: Path) -> dict:
    paths = (
        'RGE/running/rgbeta/RunBetaFunctions.wl',
        'RGE/running/rgbeta/T3RGBetaModel.wl',
    )
    src = {}
    for rel in paths:
        p = root / rel
        require(p.is_file(), f'Missing executable source: {rel}')
        src[rel] = p.read_text(encoding='utf-8-sig')
    general, model = (src[p] for p in paths)
    _,extra,registration_hashes = quartic_declaration_source(root,'A_-4',allow_legacy_archive=True)
    require('BetaTerm[Quartic,1]' in general.replace(' ','') and
            'GeneralScalarQuarticBetaBasis' in general and
            'RGBetaFullQuarticProjection' in general,
            'Global quartic projection source has changed')
    require('T3RGBetaEFT1OneLoopBetas[]' in general and
            'T3RGBetaBuildEFT1[dS1,dS2,dF,alpha]' in general,
            'Native A(-4) EFT1 build path has changed')
    require('T3RGBetaAddRGClosedQuartics[dS1, dS2, dF, alpha]' in model and
            'T3RGBetaAddBasicQuartics[dS1, dS2]' in model,
            'Native A(-4) scalar potential build path has changed')
    require('T3GeneralQuarticExpectedCount = 0;' in extra and
            'T3GeneralQuarticReusedCount = 0;' in extra,
            'A(-4) additional quartic inventory changed; do not assume zero')
    return {**{p: sha(root / p) for p in paths}, **registration_hashes}


def validate_native(original: dict, projected: dict) -> dict:
    """Validate source stage and full inventory independently of status names."""
    eft.validate_beta_payload(original)
    require(projected.get('status') == 'Success', 'Global RGBeta export did not succeed')
    meta = projected.get('metadata')
    require(isinstance(meta, dict), 'Missing global projection metadata')
    baseline = original['metadata']
    for key in ('SharedScalar', 'dS1', 'dS2', 'dF', 'alpha', 'YS1', 'YS2',
                'ReportBetaConvention'):
        require(meta.get(key) == baseline.get(key), f'Metadata changed: {key}')
    require(meta.get('GeneralScalarStage') == 'EFT1' and
            meta.get('GeneralScalarModel') == eft.MODEL and
            meta.get('GeneralScalarQuarticBetaBasis') == 'RGBetaFullQuarticProjection',
            'Not the native A(-4) global EFT1 quartic projection')
    require(meta.get('GeneralScalarAdditionalQuartics') == 0 and
            meta.get('GeneralScalarExistingStructuralCount') == 0 and
            meta.get('GeneralScalarNewBetaKeys') == [],
            'A(-4) does not permit extra quartic symbols in this exporter')
    projected_keys = meta.get('GeneralScalarExistingQuarticBetasProjected')
    require(isinstance(projected_keys, list) and
            set(projected_keys) == QUARTICS and
            len(projected_keys) == len(QUARTICS),
            'Global projection did not cover all nine complex/real quartic symbols')
    beta = projected.get('report_betas')
    require(isinstance(beta, dict) and set(beta) == eft.BETA_NAMES,
            'Global RGBeta beta inventory must exactly equal all 17 active EFT1 parameters')
    require(all(isinstance(v,str) and v.strip() and '$Failed' not in v and
                'BetaTerm[' not in v for v in beta.values()),
            'Projected beta export contains unresolved expressions')
    require(all(original['report_betas'][name].replace(' ', '') ==
                beta[name].replace(' ', '') for name in NONQUARTICS),
            'Global projection unexpectedly changed gauge, SM Yukawa or scalar mass betas')
    require(not (set(beta) & {'MF', 'y1', 'y2', 'y1Conj', 'y2Conj'}),
            'Integrated-out heavy fermion retained in EFT1')
    return {
        'quartic_symbols': sorted(QUARTICS),
        'nonquartic_symbols_unchanged': sorted(NONQUARTICS),
        'changed_quartic_expressions': sorted(n for n in QUARTICS
            if original['report_betas'][n].replace(' ','') != beta[n].replace(' ','')),
    }


def compatibility_payload(projected: dict) -> dict:
    """Add only existing EFT1 stage metadata required by the old solver.

    This is NOT a tensor-basis conversion or physical Matchete certificate.
    """
    out = dict(projected)
    out['metadata'] = dict(projected['metadata'])
    out['metadata']['IntegratedField'] = 'F'
    out['metadata']['ActiveBSMFields'] = ['S1','S2']
    # Do not set 'format': this is the repository's standard 17-entry EFT1
    # state layout, not the experimental quadratic-mass extension.
    eft.validate_beta_payload(out)
    return out


def unit_point(names: tuple[str,...]) -> dict:
    p = {
        'gY': 0., 'g2': 0., 'g3': 0.,
        'yu': np.zeros((3,3), dtype=complex),
        'yd': np.zeros((3,3), dtype=complex),
        'ye': np.zeros((3,3), dtype=complex),
        'mS1Sq': 1.0e6, 'mS2Sq': 1.0e6,
    }
    p.update({k:(0j if k=='lambdaT3' else 0.) for k in eft.SCALAR_COUPLINGS})
    for name in names:
        if name == 'lambdaT3.real':p['lambdaT3'] += 1.
        elif name == 'lambdaT3.imag':p['lambdaT3'] += 1j
        else:p[name] += 1.
    return p


def quadratic_probes() -> list[tuple[str,...]]:
    """Ten squares plus 45 distinct cross terms determine a quadratic map."""
    require(len(COORDINATES) == 10 and len(set(COORDINATES)) == 10,
            'Changed scalar tensor coordinates')
    return [(name,) for name in COORDINATES] + list(combinations(COORDINATES,2))


def verify_scalar_polynomial(payload: dict, *, comparison=None) -> dict:
    if comparison is None:
        comparison = audit.scalar_beta_comparison
    failures = []
    max_closure = 0.
    for probe in quadratic_probes():
        row = comparison(unit_point(probe), payload)
        closure = row['scalar_loop_projection_closure_relative']
        max_closure = max(max_closure, float(closure))
        if (not row['reference_and_native_scalar_loop_match'] or
                closure >= 1.e-9):
            failures.append({
                'nonzero_unit_couplings': list(probe),
                'mismatched_betas': row['mismatched_coupling_betas'],
                'closure_relative': float(closure),
                'components': {name: row['coupling_beta_comparison'][name]
                               for name in row['mismatched_coupling_betas']},
            })
    return {
        'test': 'all 10 real-coupling squares and 45 pair cross terms',
        'scalar_quadratic_probe_count': 55,
        'maximum_reference_projection_closure_relative': max_closure,
        'failures': failures,
        'native_and_reference_scalar_quadratic_polynomials_agree':not failures,
    }


def evaluate(*, root: Path, old_path: Path, projected_path: Path,
             report_path: Path, compatible_path: Path) -> dict:
    report_path = report_path.resolve()
    compatible_path = compatible_path.resolve()
    for target in (report_path,compatible_path):
        require(target not in (old_path.resolve(),projected_path.resolve()),
                'Refusing to overwrite a native RGBeta source input')
    require(report_path != compatible_path, 'Distinct report/compatible paths required')
    source_hashes = check_source(root)
    original = read_json(old_path)
    projected = read_json(projected_path)
    inventory = validate_native(original, projected)
    compatible = compatibility_payload(projected)
    scalar = verify_scalar_polynomial(compatible)
    report = {
        'model': eft.MODEL,
        'format': 'a-m4-global-rgbeta-quartic-projection-audit-v1',
        'status': 'AllScalarPolynomialsAgree' if scalar[
            'native_and_reference_scalar_quadratic_polynomials_agree'] else
            'ProjectedScalarPolynomialsStillDisagree',
        'native_global_projection_source_sha256': source_hashes,
        'old_individual_beta_export_sha256': sha(old_path),
        'new_global_beta_export_sha256': sha(projected_path),
        'inventory': inventory,
        'scalar': scalar,
        'compatible_beta_file_created':bool(not scalar['failures']),
        'matchete_to_rgbeta_scalar_basis_certified':False,
        'full_seven_term_Wilson_running_certified':False,
        'beta_export_interpretation':
            'No fitted factors; global RGBeta quartic projection checked against '
            'reference 12-real-scalar one-loop scalar-only polynomial, not '
            'the native Matchete invariant tensor or full gauge/Yukawa quartic beta.',
    }
    report_path.parent.mkdir(parents=True,exist_ok=True)
    report_path.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    if not scalar['failures']:
        compatible_path.parent.mkdir(parents=True,exist_ok=True)
        compatible_path.write_text(json.dumps(compatible,indent=2)+'\n',encoding='utf-8')
    print('Global quartic beta expressions changed:',
          ', '.join(inventory['changed_quartic_expressions']) or '(none)')
    print('Independent scalar polynomial probes:', 55)
    print('Disagreeing probes:', len(scalar['failures']))
    if scalar['failures']:
        for item in scalar['failures'][:8]:
            print('  ', '+'.join(item['nonzero_unit_couplings']),
                  ':', ', '.join(item['mismatched_betas']))
        print('No compatible beta file written: investigate native projection.')
    else:
        print('Scalar-loop polynomial agrees with reference in all ten directions.')
        print('Compatible beta file:', compatible_path)
    print('Report:',report_path)
    print('Matchete-to-RGBeta invariant map certified: NO')
    return report


def verify_aminus4_global_quartic_projection_main(argv=None) -> int:
    parser = argparse.ArgumentParser(description='Audit A(-4) global RGBeta quartic projection before using it in EFT1.\n\nSOURCE: RGE/running/rgbeta/RunBetaFunctions.wl GENERAL EFT1 1 3 2 m4 A_-4\n\nThe general runner uses BetaTerm[Quartic,1], unlike the production\nT3RGBetaEFT1OneLoopBetas individual-coupling extractions. A_-4 has no\nextra quartics, but two *existing* quartics have four S2 legs and\nmust be projected together.  A successful status flag is not a certificate:\nall 55 unit/pair quadratic scalar beta polynomials are tested against the\nindependent real-scalar fourth-derivative contraction before any compatible\nbeta input is emitted.  No physical Matchete coupling map is implied.\n\nThis file never changes the native RGBeta sources, earlier beta exports,\nexisting ODE results, Matchete/Wilson inputs, or threshold matching.\n')
    parser.add_argument('--original-beta',type=Path,required=True)
    parser.add_argument('--projected-beta',type=Path,required=True)
    parser.add_argument('--audit-output',type=Path,required=True)
    parser.add_argument('--compatible-output',type=Path,required=True)
    args=parser.parse_args(argv)
    report=evaluate(root=ROOT,old_path=args.original_beta,
                    projected_path=args.projected_beta,
                    report_path=args.audit_output,
                    compatible_path=args.compatible_output)
    return 0 if report['compatible_beta_file_created'] else 1

# RGBetaTripletNativeStructureAudit reference
DATA = Path('output/general_t3_stage22')
EXPECTED = {
    'A_+0': ((1, 3), ('S2',)), 'A_-2': ((1, 3), ('S2',)),
    'D_+0': ((3, 1), ('S1',)), 'D_-2': ((3, 1), ('S1',)),
    'E_+0': ((3, 3), ('S1', 'S2')), 'E_-2': ((3, 3), ('S1', 'S2')),
}


def fail(msg):
    raise ValueError('Stage28 fail-closed: ' + msg)


def scalar(expr):
    """Input is source-controlled Stage 27 expression strings, not user Python."""
    if not isinstance(expr, str) or len(expr) > 120:
        fail('Malformed Stage27 exact scalar')
    try:
        return sp.sympify(expr, locals={'I': sp.I, 'sqrt': sp.sqrt}, evaluate=True)
    except (sp.SympifyError, ValueError, SyntaxError) as exc:
        fail('Cannot read Stage27 scalar: ' + str(exc))


def mat3(rows):
    if not isinstance(rows, list) or len(rows) != 3 or any(
        not isinstance(row, list) or len(row) != 3 for row in rows
    ):
        fail('Expected three-by-three exact matrix')
    return sp.Matrix([[scalar(x) for x in row] for row in rows])


def report_for(stage27: dict, live: dict) -> dict:
    if not isinstance(stage27, dict) or not isinstance(live, dict):
        fail('Missing Stage27 or live Stage28 report')
    if stage27.get('source_native_matchete_tensor_count') != 6 or \
       stage27.get('global_matchete_rgbeta_cartesian_basis_certified') is not False or \
       stage27.get('physical_coupling_mapping_certified') is not False:
        fail('Stage27 record incomplete or unexpectedly certified')
    if stage27.get('models_triplet_checked') != list(ALL):
        fail('Stage27 six triplet labels changed')
    if live.get('format') != 'stage28-live-rgbeta-s2-structure-v1' or \
       live.get('models_checked') != 6 or \
       live.get('all_group_representation_checks_passed') is not True or \
       live.get('all_native_barred_generator_rules_passed') is not True or \
       live.get('all_native_delS2_contractions_passed') is not True or \
       live.get('native_numerical_triplet_generators_available') is not False or \
       live.get('physical_cross_package_component_basis_certified') is not False or \
       live.get('physical_coupling_mapping_certified') is not False:
        fail('Live RGBeta source structure absent or falsely certified')
    rows = live.get('models')
    if not isinstance(rows, list) or len(rows) != 6:
        fail('Native six-case structure list missing')
    got = {}
    for row in rows:
        if not isinstance(row, dict):
            fail('Malformed native model entry')
        label = row.get('model')
        if label not in EXPECTED or label in got:
            fail('Unexpected or repeated native triplet model')
        dims, fields = EXPECTED[label]
        if row.get('scalar_su2_dimensions') != list(dims) or \
           row.get('triplet_fields') != list(fields) or \
           row.get('native_S2_representation') != 'SU2L[S2]':
            fail('Native triplet field assignment mismatch: ' + label)
        if any(row.get(key) != val for key, val in {
            'dimension': 3,
            'quadratic_casimir': 2,
            'trace_normalisation': 2,
            'native_generator_is_symbolic': True,
            'native_conjugate_generator_minus_transpose': True,
            'native_delS2_orthogonality': True,
            'native_complex_conjugate_metric_two': True,
            'native_numerical_generator_components_exported': False,
        }.items()):
            fail('Native S2 algebra/metric probe failed: ' + label)
        if 'tGen[' not in row.get('native_generator_inputform', '') or \
           'S2' not in row['native_generator_inputform'] or \
           't28A' not in row['native_generator_inputform']:
            fail('Native generator is not an abstract tGen: ' + label)
        got[label] = row
    if set(got) != set(ALL):
        fail('Incomplete native triplet model set')

    source_cg = stage27.get('triplet_cg_component_basis')
    if not isinstance(source_cg, list) or len(source_cg) != 3 or any(
        not isinstance(q, list) or len(q) != 2 or any(
            not isinstance(r, list) or len(r) != 2 for r in q
        ) for q in source_cg
    ):
        fail('Stage27 Matchete CG array malformed')
    cg = [sp.Matrix([[scalar(z) for z in row] for row in q]) for q in source_cg]
    metric = sp.Matrix(3, 3, lambda a, b: sp.simplify(sum(
        cg[a][i, j] * cg[b][k, l] * EPS[i, k] * EPS[j, l]
        for i, j, k, l in product(range(2), repeat=4))))
    if not zero(metric + sp.eye(3)):
        fail('Stage27 Matchete triplet epsilon metric no longer equals -I_3')
    if metric.det() == 0 or not zero(metric.T - metric):
        fail('Derived triplet invariant metric degenerate or nonsymmetric')

    u = mat3(stage27['reference_weight_to_matchete_unitary_U'])
    gm = [mat3(g) for g in stage27['matchete_triplet_candidate_generators']]
    if not zero(u * u.H - sp.eye(3)) or not zero(u * u.T - sp.diag(1, 1, -1)):
        fail('Stage27 witness not consistent with the expected conjugation diagnostic')
    for gen in gm:
        # Invariant quadratic form satisfies T^T g + g T = 0. This identifies
        # an abstract self-dual real SU(2) representation in Matchete's basis,
        # NOT a native RGBeta numerical matrix or physical Bar transformation.
        if not zero(gen.T * metric + metric * gen):
            fail('Generator does not preserve Matchete triplet epsilon metric')
        if not zero(gen.H - gen):
            fail('Triplet Hermiticity lost')
    if any(not zero(gm[i]*gm[j]-gm[j]*gm[i]-sp.I*gm[k])
           for i,j,k in ((0,1,2),(1,2,0),(2,0,1))):
        fail('SU2 commutator check lost')
    if not zero(sum((g*g for g in gm),sp.zeros(3))-2*sp.eye(3)):
        fail('Triplet Casimir check lost')

    return {
        'format': 'stage28-triplet-native-structural-audit-v1',
        'status': 'RGBetaNativeAbstractS2AndMatcheteInvariantMetricVerifiedPhysicalBasisUncertified',
        'models_checked': 6,
        'triplet_slots_from_stage27': 6,
        'native_triplet_fields_in_six_models': sum(len(EXPECTED[x][1]) for x in ALL),
        'rgbeta_s2_dimension': 3,
        'rgbeta_s2_casimir': 2,
        'rgbeta_s2_trace_normalisation': 2,
        'rgbeta_barred_generator_minus_transpose_verified': True,
        'rgbeta_delS2_orthogonality_verified': True,
        'rgbeta_complex_field_contraction_metric_two_verified': True,
        'matchete_triplet_epsilon_invariant_metric':
            [[str(metric[i,j]) for j in range(3)] for i in range(3)],
        'matchete_triplet_invariant_metric_and_generators_exact': True,
        'native_rgbeta_numerical_triplet_generators_exported': False,
        'native_matchete_numerical_triplet_generators_independently_exported': False,
        'rgbeta_abstract_generator_does_not_select_numerical_coordinates': True,
        'barred_triplet_component_intertwiner_physically_certified': False,
        'global_matchete_rgbeta_cartesian_basis_certified': False,
        'physical_coupling_mapping_certified': False,
        'production_modified': False,
        'remaining_blocker': 'RGBeta tGen[S2] is an abstract representation. Need an independently fixed numerical basis AND the physical triplet Bar/conjugation map on both sides before certifying inter-package couplings.',
    }


def run(folder: Path = DATA, output: Path | None = None, *, check_stage27: bool = True):
    source = folder / 'stage28_live_rgbeta_triplet_structure.json'
    if not source.is_file():
        fail('Missing native Stage28 JSON; run its Wolfram exporter first')
    witness = folder / 'stage27_triplet_generator_witness.json'
    if not witness.is_file():
        fail('Missing Stage27 witness; rerun Stage27')
    if check_stage27:
        fresh = stage27_run(folder, None, check_stage26=True)
        saved = json.loads(witness.read_text(encoding='utf-8-sig'))
        if fresh != saved:
            fail('Stale Stage27 report: rerun Stage27')
    else:
        fresh = json.loads(witness.read_text(encoding='utf-8-sig'))
    native = json.loads(source.read_text(encoding='utf-8-sig'))
    result = report_for(fresh, native)
    result['stage27_fresh_evidence_checked'] = check_stage27
    result['input_sha256'] = {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (source, witness)
    }
    if output is not None:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    return result


def rg_beta_triplet_native_structure_audit_main():
    parser = argparse.ArgumentParser(description='Stage 28: live RGBeta symbolic S2 structure and Matchete triplet metric.\n\nUses six live RGBeta representation probes and freshly recomputed Stage 27\nMatchete CG witness. An abstract tGen[S2] is not an independent numeric\ncomponent generator; the physical cross-package basis therefore stays blocked.\n\n    python -m validation.rge.quartic_projection_checks RGBetaTripletNativeStructureAudit\n')
    parser.add_argument('--input-dir', type=Path, default=DATA)
    parser.add_argument('--output', type=Path,
                        default=DATA/'stage28_triplet_native_structure_audit.json')
    ns = parser.parse_args()
    try:
        result = run(ns.input_dir, ns.output)
    except (ValueError, KeyError, TypeError, OSError, json.JSONDecodeError, sp.SympifyError) as exc:
        parser.exit(2, str(exc)+'\n')
    print('Stage28 RGBeta native abstract S2 structure: 6/6 models')
    print('Dimension 3, C2=2, T(S2)=2, Bar generator, delS2 and scalar metric: VERIFIED')
    print('Matchete triplet epsilon metric: -I_3; generator invariance: EXACT')
    print('Native numerical RGBeta generator coordinates: NOT DEFINED by the abstract package')
    print('Physical cross-package component basis and coupling map: UNCERTIFIED')
    print('Report:', ns.output)


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('VerifyAminus4GlobalQuarticProjection', 'RGBetaTripletNativeStructureAudit')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.quartic_projection_checks <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'VerifyAminus4GlobalQuarticProjection':
        raise SystemExit(verify_aminus4_global_quartic_projection_main())
    elif check == 'RGBetaTripletNativeStructureAudit':
        rg_beta_triplet_native_structure_audit_main()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
