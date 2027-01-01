"""Independent B/C(-1) numerical scalar rotation and native Matchete handoff.

Consumes the existing *final or initial* EFT1 mixed-doublet rotation JSON
and supplies a numerical U and positive physical masses to a new Matchete
UV interaction-basis validation. The original 16-model production Lagrangian
and threshold matchers remain untouched.

python -m validation.matching.scalar.MassBasisValidation matchete --all
python -m validation.matching.scalar.MassBasisValidation matchete --all --prepare-only
"""
from __future__ import annotations
import sys as _v59_sys



import argparse
from collections import Counter
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
from typing import Any, Mapping

import numpy as np

from Numerical.matching.mass_basis.ScalarMassBasis import (EPS, MIXED_MODELS, MixedDoubletMassBasis, SPECIES,
    cjson, transport_operator, verify_su2_covariance, verify_tensor_transport,
    quadratic_mass_tensor_transport, quadratic_mass_hessian)

ROOT = Path(__file__).resolve().parents[3]
INPUT = ROOT / 'output/general_t3_mass_basis'
OUTPUT = ROOT / 'output/general_t3_mass_eigen_matchete'
WOLFRAM = ROOT / 'Lagrangian/matching/Thresholds.wl'
FORMAT = 't3-experimental-mass-eigen-matchete-parameters-v1'
STATUS_PREPARED = 'NumericMassEigenstateBoundaryPreparedMatcheteNotRun'
STATUS_PASSED = 'MatcheteMassEigenHeavyBasisPassedPhysicalMatchingNotPerformed'
MODEL_INFO = {'B_-1': (2, 2, 1, -1), 'C_-1': (2, 2, 3, -1)}


def fail(message: str) -> None:
    raise ValueError('T3 Matchete mass-eigenstate fail-closed: ' + message)


def _read_json(path: Path) -> dict:
    if not path.is_file():
        fail(f'Missing {path}; first run validation.matching.scalar.MassBasisValidation rotate --all')
    obj = json.loads(path.read_text(encoding='utf-8'))
    if not isinstance(obj, dict):
        fail(f'Not a JSON object: {path}')
    return obj


def _complex_matrix(value: Any, label: str, n: int) -> np.ndarray:
    if not isinstance(value, dict) or set(value) != {'real', 'imag'}:
        fail(label + ': expected real/imag matrix')
    try:
        a = np.asarray(value['real'], dtype=float)
        b = np.asarray(value['imag'], dtype=float)
    except (ValueError, TypeError) as exc:
        fail(label + ': malformed matrix: ' + str(exc))
    if a.shape != (n, n) or b.shape != (n, n) or not (np.isfinite(a).all() and np.isfinite(b).all()):
        fail(label + f': expected finite {n}x{n} complex matrix')
    return a + 1j*b


def _encode_matrix(a: np.ndarray) -> dict:
    return {'real': np.asarray(a.real).tolist(), 'imag': np.asarray(a.imag).tolist()}


def _require_close(a: Any, b: Any, msg: str, *, rtol: float=3e-10, atol: float=1e-8) -> None:
    if not np.allclose(a, b, rtol=rtol, atol=atol):
        fail(msg)


def _normalised_source_hashes(value: Any) -> dict[str, str]:
    """Read provenance created on Windows or POSIX without weakening SHA checks.

    The numerical rotation originally serialized ``str(Path.relative_to(ROOT))``;
    Windows therefore produced ``RGE\\general\\...`` keys, whereas the
    consumer used POSIX-style literal keys. Reject collisions so different
    spellings cannot silently shadow distinct source records.
    """
    if not isinstance(value, dict):
        fail('Mass-basis source hashes missing')
    result: dict[str, str] = {}
    for raw_key, digest in value.items():
        if not isinstance(raw_key, str):
            fail('Non-string mass-basis provenance path')
        key = raw_key.replace('\\', '/')
        parts = key.split('/')
        if (not key or key.startswith('/') or ':' in key or
                any(part in ('', '.', '..') for part in parts)):
            fail('Malformed mass-basis provenance path: ' + repr(raw_key))
        if key in result:
            fail('Duplicate cross-platform provenance path: ' + key)
        if (not isinstance(digest, str) or len(digest) != 64 or
                any(ch not in '0123456789abcdef' for ch in digest)):
            fail('Malformed SHA-256 provenance digest: ' + key)
        result[key] = digest
    return result


def _model_file(model: str, which: str) -> str:
    if model not in MODEL_INFO or which not in ('final', 'initial'):
        fail(f'Unsupported model/endpoint {model}, {which}')
    return model.replace('+','p').replace('-','m') + '_' + which + '_mass_basis.json'


def prepare_model(model: str, *, which: str='final', folder: Path=INPUT,
                  outdir: Path=OUTPUT) -> dict:
    source = folder / _model_file(model, which)
    original = _read_json(source)
    if (original.get('format') != 't3-mixed-doublet-mass-basis-transport-v1' or
        original.get('status') != 'ExperimentalMassBasisTensorTransportNoPhysicalMatching' or
        original.get('model') != model or original.get('endpoint') != which or
        original.get('source_quartic_count') != 17 or
        original.get('source_new_quartics') != 1 or
        original.get('source_reused_quartics') != 6 or
        original.get('MatcheteRGBetaPhysicalCouplingMapVerified') is not False or
        original.get('physical_mass_matching_performed') is not False):
        fail('Unexpected numerical transport schema/certification: ' + model)
    quartics = original.get('quartics')
    expected_quartics = {
        'lambdaH','lambdaS1','lambdaS2','lambdaH1','lambdaH2','lambda12',
        'lambdaT3','lambdaH1Adj','lambdaH2Adj','lambda12Adj',
        'lambdaHHdagS2S2','lambdaHHdagS1barS1bar','lambdaS1bar2S2bar2',
        'lambdaS1barS2S2bar2','lambdaS1S1bar2S2bar',
        'lambdaHHdagS1barS2barCross','lambdaT3GeneralQ110101I1',
    }
    if not isinstance(quartics, dict) or set(quartics) != expected_quartics:
        fail('Mass-basis source quartic dictionary incomplete or changed')
    yukawa = original.get('yukawa_scalar_leg_transforms')
    if not isinstance(yukawa, dict) or set(yukawa) != {'y1','y2'}:
        fail('Both Yukawa scalar-leg transports are required')
    b = original.get('basis')
    if not isinstance(b, dict) or b.get('matchete_field_redefinition_installed') is not False:
        fail('Input mass basis certification unexpectedly changed')
    U = _complex_matrix(b.get('unitary_flavour_rotation_U'), 'unitary U', 2)
    A = _complex_matrix(b.get('mass_squared_flavour_matrix_gev2'), 'mass matrix A', 2)
    values = np.asarray(b.get('masses_squared_gev2'),dtype=float)
    masses = np.asarray(b.get('masses_gev'),dtype=float)
    if values.shape != (2,) or masses.shape != (2,) or not np.isfinite(values).all() or not np.isfinite(masses).all():
        fail('Missing finite two-eigenstate scalar mass data')
    if np.any(values<=0) or np.any(masses<=0):
        fail('Cannot introduce heavy scalar fields with nonpositive benchmark squared masses')
    if abs(A[0,0].imag)>1e-8 or abs(A[1,1].imag)>1e-8:
        fail('Original squared-mass diagonals not real')
    computed = MixedDoubletMassBasis.build(model,float(A[0,0].real),float(A[1,1].real),complex(A[0,1]))
    _require_close(A,A.conj().T,'Squared-mass matrix non-Hermitian')
    _require_close(U.conj().T@U, np.eye(2), 'U is nonunitary',atol=4e-12,rtol=4e-12)
    _require_close(U.conj().T@A@U, np.diag(values), 'U does not diagonalize saved mass matrix')
    _require_close(values, computed.eigenvalues_sq, 'Eigenvalues do not match independent diagonalization')
    _require_close(masses**2, values, 'Masses not square roots of eigenvalues')
    err=float(original.get('max_source_tensor_transport_relative_error',float('nan')))
    if not math.isfinite(err) or err>3e-12:
        fail('Input source tensor transport identity not verified')
    if original.get('quadratic_hessian_agreement') is not True:
        fail('Input eight-real-mode quadratic Hessian not verified')
    scale=float(original.get('scale_gev',float('nan')))
    if not math.isfinite(scale) or scale<=0:
        fail('Invalid EFT1 scale')
    # The 2 heavy complex doublets carry Y=-1/2 after the epsilon map.
    # The fermion is the UV T3 fermion. This is a mathematical UV
    # interaction-basis check, not a claim that EFT1 contains active Yukawas.
    source_sha = _normalised_source_hashes(original.get('source_sha256'))
    for relative in ('RGE/running/rgbeta/QuarticRegistry.json',
                     'docs/general_scalar_trial_operator_manifest.json'):
        path = ROOT / relative
        if not path.is_file() or source_sha.get(relative) != sha256(path.read_bytes()).hexdigest():
            fail('Upstream source manifest changed since numerical rotation: ' + relative)
    payload = {
        'format': FORMAT, 'status': STATUS_PREPARED, 'model':model,
        'dimensions_alpha': list(MODEL_INFO[model]),
        'endpoint':which, 'source_eft1_scale_gev':scale,
        'unitary_U':_encode_matrix(U), 'original_mass_squared_A_gev2':_encode_matrix(A),
        'heavy_mass_squared_gev2':values.tolist(),
        'heavy_masses_gev':masses.tolist(),
        'threshold_plan': {
            'decreasing_scale_order':['NewScalarY','NewScalarX'],
            'mass_scales_gev':[float(masses[1]),float(masses[0])],
            'scale_ratio':float(masses[1]/masses[0]),
            'log_separation':float(np.log(masses[1]/masses[0])),
            'existing_eft1_endpoint_below_both_mass_thresholds':bool(scale < masses[0]),
            'numerical_eft1_state_must_be_evaluated_at_each_threshold':True,
            'sequential_matching_performed':False,
        },
        'epsilon':EPS.real.tolist(),
        'heavy_scalar_fields': ['NewScalarX','NewScalarY'],
        'heavy_scalar_hypercharge':-0.5,
        'quartic_source_count':17,'yukawa_source_count':2,
        'verified_eight_real_mode_hessian':True,
        'verified_17_tensor_rotation':True,
        'source_sha256':sha256(source.read_bytes()).hexdigest(),
        'source_path':source.relative_to(ROOT).as_posix() if source.is_relative_to(ROOT) else str(source),
        'matchete_mass_basis_verified':False,
        'physical_matching_performed':False,
        'matchete_rgbeta_component_map_certified':False,
        'coefficient_map_certified':False,
        'matching_next_actions': [
            'Certify native Matchete epsilon/CG tensor phases against numerical spherical basis',
            'Transform exact source Matchete quartic tensor coefficients to eigenbasis',
            'Match both non-degenerate scalar eigenfields and Wilson coefficients',
        ],
    }
    dest = outdir / (model.replace('+','p').replace('-','m') + '_' + which + '_parameters.json')
    dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(payload, indent=2, allow_nan=False)+'\n',encoding='utf-8')
    return {'model':model,'parameters':dest, 'input':source,
            'eigenvalues':values,'masses':masses,'payload':payload}


def validate_wolfram_output(payload: Mapping[str, Any], expected_model: str,
                            expected_unitary: Any = None) -> None:
    if not isinstance(payload, Mapping) or payload.get('status') != STATUS_PASSED:
        fail(f'Matchete did not pass heavy eigenbasis for {expected_model}: '
             + str(payload.get('status') if isinstance(payload,Mapping) else payload))
    if (payload.get('model') != expected_model or
        payload.get('mass_basis_ordinary_check_passed') is not True or
        payload.get('heavy_mass_basis_detailed_check_passed') is not True):
        fail('Matchete result lacks actual heavy mass-basis validation')
    if payload.get('all_old_scalar_fields_removed') is not True or payload.get('all_17_quartics_present') is not True:
        fail('Matchete result lacks full interaction inventory')
    if payload.get('both_yukawa_interactions_present') is not True:
        fail('Matchete result omits Yukawa source vertices')
    native = payload.get('native_topology_epsilon_tensor')
    if (not isinstance(native, Mapping) or
        native.get('OriginalTimesEpsilonTensorExact') is not True or
        native.get('SymmetricMassScalarCG') is not True or
        native.get('OriginalHHScalarContractions') != 1 or
        native.get('NativeMassScalarContractions') != 1 or
        native.get('MappedRGBetaQuarticNormalizationCertified') is not False or
        native.get('InvariantCG') != 'T3MENativeHHMassCG'):
        fail('Matchete topology tensor rotation lacks an exact native invariant certificate')
    portals = payload.get('native_H2_portal_epsilon_tensors')
    if (not isinstance(portals, Mapping) or
        portals.get('OldInvariantCount') != 2 or
        portals.get('NewInvariantCount') != 2 or
        portals.get('TransportedRank') != 2 or
        portals.get('CombinedBasisRank') != 2 or
        portals.get('ExactTensorProjectionVerified') is not True or
        portals.get('PhysicalCouplingMapCertified') is not False):
        fail('Matchete H2 portal tensor transport lacks an exact native invariant certificate')
    for label, count in (('native_cross_scalar_epsilon_tensors', 2),
                         ('native_S2_self_epsilon_tensor', 1)):
        cert = payload.get(label)
        if (not isinstance(cert, Mapping) or
            cert.get('OldInvariantCount') != count or
            cert.get('NewInvariantCount') != count or
            cert.get('TransportedRank') != count or
            cert.get('CombinedBasisRank') != count or
            cert.get('ExactTensorProjectionVerified') is not True or
            cert.get('PhysicalCouplingMapCertified') is not False):
            fail('Matchete S2 scalar-quartic tensor transport certificate invalid: ' + label)
    native_y2 = payload.get('native_yukawa2_epsilon_tensor')
    if (not isinstance(native_y2, Mapping) or
        native_y2.get('OldInvariantCount') != 1 or
        native_y2.get('NewInvariantCount') != 1 or
        native_y2.get('ExactTensorProjectionVerified') is not True or
        native_y2.get('FermionSU2Dimension') != MODEL_INFO[expected_model][2] or
        native_y2.get('NativeCG') != 'T3MENativeY2CG' or
        native_y2.get('PhysicalCouplingMapCertified') is not False or
        not isinstance(native_y2.get('OldTimesEpsilonCGFactor'), str) or
        not native_y2['OldTimesEpsilonCGFactor']):
        fail('Matchete Yukawa2 tensor transport certificate invalid')
    native_y1 = payload.get('native_yukawa1_tensor')
    if (not isinstance(native_y1, Mapping) or
        native_y1.get('OldInvariantCount') != 1 or
        native_y1.get('NewInvariantCount') != 1 or
        native_y1.get('ExactTensorProjectionVerified') is not True or
        native_y1.get('FermionSU2Dimension') != MODEL_INFO[expected_model][2] or
        native_y1.get('NativeCG') != 'T3MENativeY1CG' or
        native_y1.get('PhysicalCouplingMapCertified') is not False or
        not isinstance(native_y1.get('OldToNewCGFactor'), str) or
        not native_y1['OldToNewCGFactor']):
        fail('Matchete Yukawa1 tensor certificate invalid')
    extra = payload.get('native_additional_quartic_tensors')
    if (not isinstance(extra, Mapping) or
        extra.get('SourceOperatorCount') != 7 or
        extra.get('RecoupledOperatorCount') != 7 or
        extra.get('AllProjectedTensorsInvariant') is not True or
        extra.get('PhysicalCouplingMapCertified') is not False):
        fail('Matchete native additional-quartic inventory certificate invalid')
    certs = extra.get('Certificates')
    expected_extra = {
        'T3ExtraQ_0_0_0_1_1_2_1': (0,0,0,1,1,2,1),
        'T3ExtraQ_0_0_0_2_0_2_1': (0,0,0,2,0,2,1),
        'T3ExtraQ_0_0_1_2_0_1_1': (0,0,1,2,0,1,1),
        'T3ExtraQ_0_2_0_0_2_0_1': (0,2,0,0,2,0,1),
        'T3ExtraQ_0_2_0_2_0_0_1': (0,2,0,2,0,0,1),
        'T3ExtraQ_1_1_0_1_0_1_1': (1,1,0,1,0,1,1),
        'T3ExtraQ_1_1_0_1_0_1_2': (1,1,0,1,0,1,2),
    }
    if not isinstance(certs, Mapping) or set(certs) != set(expected_extra):
        fail('Matchete native additional-quartic operator list incomplete')
    for label, info in expected_extra.items():
        cert = certs[label]
        counts = info[:6]
        tensor_index = info[6]
        digits = ''.join(map(str, counts))
        expected_cg = f'T3MENativeExtraQ{digits}I{tensor_index}CG'
        expected_coupling = f'lambdaT3ExtraQ{digits}I{tensor_index}'
        if (not isinstance(cert, Mapping) or
            cert.get('SourceCoupling') != expected_coupling or
            cert.get('SourceCounts') != list(counts) or
            cert.get('SourceTensorIndex') != tensor_index or
            cert.get('NativeCG') != expected_cg or
            cert.get('S2EpsilonProjectedLegs') != counts[4] + counts[5] or
            cert.get('ExactTensorProjectionVerified') is not True or
            cert.get('NativeInvariantSpanRank') != 2 or
            cert.get('CombinedBasisRank') != 2):
            fail('Matchete additional-quartic tensor certificate invalid: ' + label)
    if payload.get('matchete_rotation_uses_exact_symbolic_spurions') is not True:
        fail('Matchete mass-basis result did not use symbolic mixing couplings')
    numerical_map = payload.get('rotation_spurion_values_from_numerical_U')
    expected_labels = ('T3MEU11', 'T3MEU12', 'T3MEU21', 'T3MEU22')
    if not isinstance(numerical_map, Mapping) or set(numerical_map) != set(expected_labels):
        fail('Matchete symbolic mixing couplings lack a complete numerical U map')
    try:
        mapped = np.asarray([
            [complex(float(numerical_map[f'T3MEU{i}{j}']['real']),
                     float(numerical_map[f'T3MEU{i}{j}']['imag']))
             for j in (1, 2)]
            for i in (1, 2)
        ], dtype=np.complex128)
    except (KeyError, TypeError, ValueError, OverflowError) as exc:
        fail('Malformed symbolic mixing U map: ' + str(exc))
    if not (np.isfinite(mapped.real).all() and np.isfinite(mapped.imag).all()):
        fail('Nonfinite numerical map for symbolic mixing couplings')
    if expected_unitary is not None:
        expected = _complex_matrix(expected_unitary, 'prepared numeric unitary U', 2)
        if not np.allclose(mapped, expected, atol=0.0, rtol=0.0):
            fail('Wolfram symbolic mixing map does not match prepared numerical U')
    for key in ('epsilon_bridge_BB','epsilon_bridge_UU'):
        bridge=payload.get(key)
        if not isinstance(bridge,Mapping) or bridge.get('phase_relative_to_matchete_component_epsilon_verified') is not True:
            fail('Missing Matchete-native epsilon phase alignment: '+key)
    if payload.get('physical_matching_performed') is not False or payload.get('component_basis_map_certified') is not False:
        fail('Matchete output claims an unsupported matching or normalization certification')


def run_model(model: str, *, which: str='final', folder:Path=INPUT,
              outdir:Path=OUTPUT, wolframscript:str='wolframscript',
              prepare_only:bool=False, timeout_sec:int=1800) -> dict:
    result = prepare_model(model,which=which,folder=folder,outdir=outdir)
    if prepare_only:
        return dict(result,status=STATUS_PREPARED)
    if not shutil.which(wolframscript) and not Path(wolframscript).is_file():
        fail('wolframscript unavailable; run --prepare-only or install Wolfram command line')
    if not WOLFRAM.is_file():
        fail('Missing project file ' + str(WOLFRAM))
    name=model.replace('+','p').replace('-','m')+'_'+which
    target=outdir/(name+'_matchete.json')
    log=outdir/(name+'_matchete.log')
    progress = target.with_name(target.stem + '.progress.json')
    # Never report a checkpoint left by a previous run as the current result.
    for stale in (target, progress):
        if stale.exists():
            stale.unlink()
    # Do not inherit experimental general-quartic opt-in: duplicates the
    # explicitly registered seven source quartics in the fresh builder.
    env=dict(os.environ)
    env.pop('T3_EXPERIMENTAL_GENERAL_QUARTICS', None)
    command=[wolframscript,'-file',str(WOLFRAM), 'basis',str(result['parameters']),str(target)]
    proc=subprocess.run(command,cwd=ROOT,env=env,capture_output=True,text=True,
                        timeout=timeout_sec,check=False)
    log.write_text('command: '+' '.join(command)+'\nreturncode: '+str(proc.returncode)
                   +'\nstdout:\n'+proc.stdout+'\nstderr:\n'+proc.stderr,encoding='utf-8')
    progress_report = None
    if progress.is_file():
        try:
            progress_report = _read_json(progress)
        except (ValueError, OSError, json.JSONDecodeError):
            progress_report = {'last_stage': 'unreadable-progress-json'}
    last_stage = (progress_report or {}).get('last_stage', 'no-stage-checkpoint')
    log_tail = (proc.stdout + '\n' + proc.stderr)[-4200:]
    if not target.is_file():
        fail(f'{model}: Wolfram produced no JSON result (exit={proc.returncode}); '
             f'last stage={last_stage}; see {log} and {progress}\n'
             + log_tail)
    report=_read_json(target)
    if proc.returncode:
        fail(f'{model}: Matchete check failed (exit={proc.returncode}); '
             f'last stage={report.get("last_stage",last_stage)}; '
             f'see {log} and {progress}\n'
             + str(report.get('status')) + ': ' + str(report.get('diagnostic',''))[-1100:]
             + '\nLive Wolfram output tail:\n' + log_tail)
    validate_wolfram_output(report,model,result['payload']['unitary_U'])
    return dict(result,status=STATUS_PASSED,wolfram_report=report,log=log)


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    selector=parser.add_mutually_exclusive_group(required=True)
    selector.add_argument('--model',choices=MIXED_MODELS)
    selector.add_argument('--all',action='store_true')
    parser.add_argument('--which',choices=['initial','final'],default='final')
    parser.add_argument('--input-dir',type=Path,default=INPUT)
    parser.add_argument('--output-dir',type=Path,default=OUTPUT)
    parser.add_argument('--wolframscript',default='wolframscript')
    parser.add_argument('--prepare-only',action='store_true')
    parser.add_argument('--timeout-sec',type=int,default=1800)
    args=parser.parse_args()
    if args.timeout_sec<=0:parser.error('timeout-sec must be positive')
    chosen=MIXED_MODELS if args.all else (args.model,)
    successes=[]
    for name in chosen:
        r=run_model(name,which=args.which,folder=args.input_dir,
                    outdir=args.output_dir,wolframscript=args.wolframscript,
                    prepare_only=args.prepare_only,timeout_sec=args.timeout_sec)
        masses=r['masses']
        print(f'{name}: heavy eigen-doublet masses {masses[0]:.6f}, {masses[1]:.6f} GeV; '
              + ('Matchete not run' if args.prepare_only else 'Matchete HeavyMassBasis passed')
              + '; physical matching NOT performed',flush=True)
        successes.append(r)
    summary={'format':'t3-mass-eigen-matchete-batch-v1',
             'status':('ParametersPreparedOnly' if args.prepare_only else 'MassEigenHeavyBasisPassed'),
             'models':[r['model'] for r in successes],
             'count':len(successes),
             'physical_matching_performed':False,
             'component_map_certified':False}
    path=args.output_dir/('summary_'+args.which+'.json')
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
    print('Summary:',path)

# Independent RGBeta numerical rotation and tensor transport, before Matchete handoff.
ROTATION_INPUT = ROOT / 'output/general_t3_quadratic_eft1'
ROTATION_OUTPUT = ROOT / 'output/general_t3_mass_basis'
MANIFEST = ROOT / 'docs/general_scalar_trial_operator_manifest.json'
REGISTRY = ROOT / 'RGE/running/rgbeta/QuarticRegistry.json'
STATUS = 'ExperimentalMassBasisTensorTransportNoPhysicalMatching'

# Exact field order from T3RGBetaModel.wl (both B/C alpha=-1):
BASE_QUARTICS = {
    'lambdaH':('Hdag','H','Hdag','H'),
    'lambdaS1':('S1dag','S1','S1dag','S1'),
    'lambdaS2':('S2dag','S2','S2dag','S2'),
    'lambdaH1':('Hdag','H','S1dag','S1'),
    'lambdaH2':('Hdag','H','S2dag','S2'),
    'lambda12':('S1dag','S1','S2dag','S2'),
    'lambdaT3':('H','H','S1','S2dag'),
    'lambdaH1Adj':('Hdag','H','S1dag','S1'),
    'lambdaH2Adj':('Hdag','H','S2dag','S2'),
    'lambda12Adj':('S1dag','S1','S2dag','S2'),
}
# The B/C(-1) reused operators' RGBeta order is verified from T3RGBetaModel.wl.
REUSED_QUARTICS = {
    'lambdaHHdagS2S2':('Hdag','Hdag','S2','S2'),
    'lambdaHHdagS1barS1bar':('Hdag','Hdag','S1dag','S1dag'),
    'lambdaS1bar2S2bar2':('S1dag','S1dag','S2dag','S2dag'),
    'lambdaS1barS2S2bar2':('S1dag','S2','S2dag','S2dag'),
    'lambdaS1S1bar2S2bar':('S1','S1dag','S1dag','S2dag'),
    'lambdaHHdagS1barS2barCross':('H','Hdag','S1dag','S2dag'),
}
# Yukawa scalar legs from T3RGBetaAddT3Yukawas: other CG slots (l,F)
# are not altered numerically; their SU(2) tensor must be supplied separately.
YUKAWA_SCALAR_LEGS = {'y1':'S1dag', 'y2':'S2'}
REAL_QUARTICS = frozenset(BASE_QUARTICS)-{'lambdaT3'}


def rotation_fail(message: str) -> None:
    raise ValueError('T3 mixed scalar mass-basis check: '+message)


def _read_rotation_json(path: Path) -> dict:
    if not path.is_file():
        rotation_fail(f'Missing {path}. Run RunGeneralT3QuadraticEFT1 first.')
    obj=json.loads(path.read_text(encoding='utf-8'))
    if not isinstance(obj,dict):
        rotation_fail('Expected JSON object in '+str(path))
    return obj


def _pair(obj: Any, label: str) -> complex:
    if not isinstance(obj,dict) or set(obj)!={'real','imag'}:
        rotation_fail(label+': expected {real,imag}')
    try:
        z=complex(float(obj['real']),float(obj['imag']))
    except (TypeError,ValueError) as ex:
        rotation_fail(label+': invalid complex pair: '+str(ex))
    if not np.isfinite([z.real,z.imag]).all():
        rotation_fail(label+': nonfinite complex value')
    return z


def _coupling(raw: Any, name: str, *, real: bool) -> complex:
    z=(_pair(raw,name) if isinstance(raw,dict) else complex(raw))
    if not np.isfinite([z.real,z.imag]).all():
        rotation_fail(name+': nonfinite coupling')
    if real and abs(z.imag)>1e-12*max(1,abs(z)):
        rotation_fail(name+': source real scalar quartic has nonzero imaginary component')
    return z


def _fields_from_counts(counts: list[int]) -> list[str]:
    if not isinstance(counts,list) or len(counts)!=6 or any(type(x)!=int or x<0 for x in counts):
        rotation_fail('Malformed registry/manifest field counts')
    return [f for f,k in zip(SPECIES,counts) for _ in range(k)]


def _field_counts(fields) -> tuple[int,...]:
    counter=Counter(fields)
    return tuple(counter.get(k,0) for k in SPECIES)


def _rgbeta_fields(fields: list[str]) -> list[str]:
    normal={'H':'H','Bar @ H':'Hdag','S1':'S1','Bar @ S1':'S1dag',
            'S2':'S2','Bar @ S2':'S2dag'}
    try:
        return [normal[x] for x in fields]
    except KeyError as exc:
        rotation_fail('Unrecognized RGBeta field: '+repr(exc))


def quartic_operators(manifest:dict, registry:dict, model:str) -> dict[str,tuple[str,...]]:
    if model not in MIXED_MODELS or model not in manifest.get('models',{}) or \
            model not in registry.get('models',{}):
        rotation_fail('Missing B/C(-1) source operator manifest')
    m=manifest['models'][model]
    r=registry['models'][model]
    if registry.get('totals',{}).get('matchete_extra_quartics')!=50 or \
            registry.get('totals',{}).get('rgbeta_new_vertices')!=38 or \
            registry.get('totals',{}).get('rgbeta_preexisting_structural')!=12:
        rotation_fail('General quartic registry global inventory changed')
    if m.get('extra_quartic_complex_couplings')!=7 or \
            m.get('quadratic_complex_couplings_not_enabled')!=1 or \
            r.get('total_additional_quartics')!=7 or \
            r.get('quadratics_not_implemented')!=1 or \
            r.get('dimensions')!=[2,2,1 if model.startswith('B') else 3] or \
            r.get('alpha')!=-1:
        rotation_fail(model+': unexpected manifest/registry model structure')
    if len(r.get('new_rgbeta_symbols',[]))!=1 or \
            set(x['existing_name'] for x in r.get('preexisting_rgbeta_symbols',[])) != set(REUSED_QUARTICS):
        rotation_fail(model+': missing/changed reused or new quartic registry')
    if Counter({tuple(x['counts']):x['invariants'] for x in m['extra_quartic_structures']}) != \
            Counter({tuple(x['counts']):1 for x in r['preexisting_rgbeta_symbols']} |
                    {tuple(x['counts']):2 for x in r['new_rgbeta_symbols']}):
        rotation_fail(model+': independent Matchete operator multiplicities differ from RGBeta slots')
    operators=dict(BASE_QUARTICS)
    operators.update(REUSED_QUARTICS)
    for item in r['preexisting_rgbeta_symbols']:
        name=item['existing_name']
        if _field_counts(operators[name])!=tuple(item['counts']):
            rotation_fail(name+': registered field-content mismatch')
    for item in r['new_rgbeta_symbols']:
        name=item['name']
        fields=tuple(_rgbeta_fields(item['fields']))
        if fields!=('H','Hdag','S1dag','S2dag') or \
                _field_counts(fields)!=tuple(item['counts']) or \
                name!='lambdaT3GeneralQ110101I1' or name in operators:
            rotation_fail(model+': unexpected new independent quartic structure')
        operators[name]=fields
    if len(operators)!=17 or len([k for k in operators if k.startswith('lambdaT3General')])!=1:
        rotation_fail('Expected all 10 ordinary + 6 reused + 1 new quartic operators')
    return operators


def _state_value(state: dict, name: str, sidecar: dict) -> complex:
    if name in sidecar:
        return _coupling(sidecar[name],name,real=False)
    if name=='lambdaH':
        raw=state.get('sm')
        if not isinstance(raw,dict): rotation_fail('Missing nested SM state')
        if 'lambdaH' not in raw: rotation_fail('Missing SM Higgs quartic')
        return _coupling(raw['lambdaH'],name,real=True)
    if name not in state or state[name] is None:
        rotation_fail('Missing EFT1 source quartic: '+name)
    return _coupling(state[name],name,real=(name in REAL_QUARTICS))


def run_rotation(model: str, *, folder: Path=ROTATION_INPUT, output: Path=ROTATION_OUTPUT,
              which: str='final', trials: int=4) -> dict:
    if model not in MIXED_MODELS:
        rotation_fail('Only B_-1 and C_-1 contain off-diagonal doublet bilinears')
    if which not in ('initial','final') or not (1<=trials<=100):
        rotation_fail('Invalid stage or trial count')
    input_file=folder/f'{model.replace("-","m").replace("+","p")}_eft1_quadratic_running.json'
    data=_read_rotation_json(input_file)
    if data.get('format')!='general-t3-candidate-quadratic-eft1-v1' or \
            data.get('status')!='CandidateQuadraticAndFullQuarticEFT1Integrated' or \
            data.get('model')!=model or data.get('quadratic_kind')!='mixed' or \
            data.get('mu2_beta_included') is not True or \
            data.get('physical_matchete_rgbeta_mapping_certified') is not False or \
            data.get('scalar_mass_threshold_matching_performed') is not False:
        rotation_fail('Incompatible candidate EFT1 report or physical certification flags')
    manifest=_read_rotation_json(MANIFEST)
    registry=_read_rotation_json(REGISTRY)
    operators=quartic_operators(manifest,registry,model)
    state=data.get(which+'_baseline')
    extra=data.get(which+'_new_quartics')
    if not isinstance(state,dict) or not isinstance(extra,dict):
        rotation_fail('Missing complete quadratic EFT1 endpoint state')
    mu=_pair(data.get('mu2_'+which+'_gev2'), 'mu2_'+which)
    basis=MixedDoubletMassBasis.build(model,state['mS1Sq'],state['mS2Sq'],mu)
    prototype=quadratic_mass_hessian(manifest,model,basis.m_s1_sq,basis.m_s2_sq,mu)
    expected=np.repeat(basis.eigenvalues_sq,4)
    masses=np.asarray(prototype['mass_squared_eigenvalues_gev2'],dtype=float)
    if masses.shape!=(8,) or not np.allclose(masses,expected,rtol=2e-11,atol=1e-5):
        rotation_fail(model+': 8-real-mode Hessian disagrees with complex-doublet eigenvalues')
    saved=data.get(which+'_scalar_mass_spectrum',{})
    old=np.asarray(saved.get('mass_squared_eigenvalues_gev2',[]),dtype=float)
    if old.shape!=(8,) or not np.allclose(old,expected,rtol=1e-9,atol=1e-5):
        rotation_fail(model+': previously saved numerical Hessian spectrum disagrees')
    U=basis.U
    gauge_error=verify_su2_covariance(basis)
    result={'format':'t3-mixed-doublet-mass-basis-transport-v1',
            'status':STATUS,'model':model,'endpoint':which,
            'scale_gev':data['mu_'+('final' if which=='final' else 'initial')+'_gev'],
            'basis':basis.info(),'quadratic_hessian_agreement':True,
            'exact_quadratic_tensor_transport':quadratic_mass_tensor_transport(basis),
            'max_su2_covariance_absolute_error':gauge_error,
            'source_quartic_count':17,'source_new_quartics':1,
            'source_reused_quartics':6,'source_baseline_quartics':10,
            'quartics':{},'yukawa_scalar_leg_transforms':{},
            'physical_mass_matching_performed':False,
            'MatcheteRGBetaPhysicalCouplingMapVerified':False,
            'MatcheteHeavyMassBasisCheckOnRedefinedLagrangian':False,
            'source_eft1_dirac_yukawas_active':False,
            'source_sha256':{
                p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest()
                for p in (input_file,MANIFEST,REGISTRY) if p.is_relative_to(ROOT)},
           }
    max_error=0.
    for name,fields in operators.items():
        z=_state_value(state,name,extra)
        residual=verify_tensor_transport(fields,U,trials=trials)
        max_error=max(max_error,residual)
        result['quartics'][name]={
            'source_rgbeta_fields':list(fields),'source_rgbeta_coupling':cjson(z),
            'independent_tensor_preserved':True,
            'source_invariant_component_tensor_supplied':False,
            'coefficient_normalization_certified':False,
            'rotation_terms':transport_operator(fields,U),
            'transport_identity_max_relative_error':residual,
        }
    for name,field in YUKAWA_SCALAR_LEGS.items():
        max_error=max(max_error,verify_tensor_transport((field,),U,trials=trials))
        result['yukawa_scalar_leg_transforms'][name]={
            'rgbeta_source_scalar_field':field,
            'non_scalar_indices_and_original_cg_unchanged':True,
            'yukawa_numerical_value_not_defined_in_eft1':True,
            'rotation_terms':transport_operator((field,),U),
        }
    if max_error>3e-12: rotation_fail('Tensor transport failed numerical identity')
    result['max_source_tensor_transport_relative_error']=max_error
    path=output/f'{model.replace("-","m").replace("+","p")}_{which}_mass_basis.json'
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return result


def rotation_main() -> None:
    p=argparse.ArgumentParser(description=__doc__)
    sel=p.add_mutually_exclusive_group(required=True)
    sel.add_argument('--model',choices=MIXED_MODELS)
    sel.add_argument('--all',action='store_true')
    p.add_argument('--which',choices=['initial','final'],default='final')
    p.add_argument('--input-dir',type=Path,default=ROTATION_INPUT)
    p.add_argument('--output-dir',type=Path,default=ROTATION_OUTPUT)
    p.add_argument('--trials',type=int,default=4)
    a=p.parse_args()
    for name in MIXED_MODELS if a.all else (a.model,):
        result=run_rotation(name,folder=a.input_dir,output=a.output_dir,
                         which=a.which,trials=a.trials)
        masses=result['basis']['masses_gev']
        print(f'{name}: rotated all 17 quartic tensors + 2 Yukawa legs; '
              f'mass eigenvalues [GeV]={masses}; '
              f'identity error={result["max_source_tensor_transport_relative_error"]:.2e}; '
              'physical matching NOT performed',flush=True)
    print('Mass-basis tensor transport: experimental only; Matchete/RGBeta map UNCERTIFIED')

def dispatch(argv=None):
    import sys
    if argv is None:
        argv = sys.argv[1:]
    if not argv or argv[0] in ("-h", "--help"):
        print("Usage: python -m validation.matching.scalar.MassBasisValidation rotate|matchete [options]")
        return 0 if argv else 2
    mode = argv[0]
    if mode not in ('rotate', 'matchete'):
        print("Unknown validation mode: " + mode, file=sys.stderr)
        return 2
    sys.argv[1:] = list(argv[1:])
    if mode == 'rotate': return rotation_main()
    if mode == 'matchete': return main()



# RunT3BCMassEigenYukawaC5Handoff independent reference
runt3bcmasseigenyukawac5handoff__doc = 'Read-only B_-1/C_-1 mass-eigenstate Yukawa -> conditional one-scale C5 handoff.\n\nUses *existing* successful Matchete heavy-mass-basis/Yukawa certificates,\nregistered 110101 CG evidence, a saved Matchete one-loop ordered C5 expression,\nand the saved conditional scalar EFT1 endpoint. It does not perform matching.\n\nRun from repository root:\n  python -m validation.matching.scalar.MassBasisValidation --all --run-id bc_yukawa_c5_v1\n  python -m validation.matching.scalar.MassBasisValidation --all --run-id bc_yukawa_c5_replay_v1 --recompute-c5\n\nThe optional replay calls the existing one-scale numerical evaluator on the\nsaved Matchete expression; it does not compute a new one-loop diagram.\n'


import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
from typing import Any

import numpy as np
import mpmath as mp
from validation.matching.NativeCoefficients import compile_coefficient
from validation.matching.NativeCoefficients import matrix_values

from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis

runt3bcmasseigenyukawac5handoff__ROOT = Path(__file__).resolve().parents[3]
MODELS = ('B_-1', 'C_-1')
OUT = runt3bcmasseigenyukawac5handoff__ROOT / 'output/audits/t3_bc_mass_eigen_yukawa_c5'
CG_SUMMARY = runt3bcmasseigenyukawac5handoff__ROOT / ('output/audits/t3_bc_matchete_registered_cg/'
                     'bc_live_registered_cg_v1/summary.json')
runt3bcmasseigenyukawac5handoff__FORMAT = 't3-bc-native-yukawa-mass-eigen-one-scale-handoff-v1'
runt3bcmasseigenyukawac5handoff__STATUS = 'ExistingNativeYukawaMassBasisAndConditionalOneScaleC5Checked'
EXPECTED_Y2_CG = {'B_-1': -1, 'C_-1': 1}


# Independent saved-source one-scale replay.
QUARTIC_MAP = {'lambdaT3ExtraQ020020I1':'lambdaHHdagS2S2',
               'lambdaT3ExtraQ020200I1':'lambdaHHdagS1barS1bar'}

def _endpoint_require(condition, message):
    if not condition:
        raise ValueError('Quadratic endpoint C5: ' + message)

def numerical_c5(expression, config, basis, quartics):
    mp.mp.dps=55
    code=compile_coefficient(expression)
    u=basis.U
    env={f'T3MEU{i+1}{j+1}':mp.mpc(str(u[i,j].real),str(u[i,j].imag))
         for i in range(2) for j in range(2)}
    env.update({'MSX':mp.mpf(str(np.sqrt(basis.eigenvalues_sq[0]))),
                'MSY':mp.mpf(str(np.sqrt(basis.eigenvalues_sq[1]))),
                'hbar':1/(16*mp.pi**2), 'conj':mp.conj,'sqrt':mp.sqrt,'log':mp.log})
    for name,z in quartics.items():
        env[name]=mp.mpc(str(z.real),str(z.imag))
    y1=matrix_values(config['y1'],'y1',rows=3)
    y2=matrix_values(config['y2'],'y2',rows=3)
    _endpoint_require(len(y1[0])==len(y2[0])>=1,'Yukawa columns inconsistent')
    masses=config.get('fermion_masses_gev')
    _endpoint_require(isinstance(masses,list) and len(masses)==len(y1[0]), 'missing reference fermion masses')
    mass=[mp.mpf(str(v)) for v in masses]
    _endpoint_require(all(mp.isfinite(v) and v>0 for v in mass),'invalid fermion masses')
    ordered=[[mp.mpc(0) for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for k,mf in enumerate(mass):
                local=dict(env,MF=mf,y1a=y1[i][k],y1b=y1[j][k],
                           y2a=y2[i][k],y2b=y2[j][k])
                val=eval(code,{'__builtins__':{}},local)
                _endpoint_require(mp.isfinite(mp.re(val)) and mp.isfinite(mp.im(val)), 'nonfinite coefficient')
                ordered[i][j]+=val
    c5=np.array([[complex(ordered[i][j]+ordered[j][i]) for j in range(3)]
                 for i in range(3)],dtype=complex)
    _endpoint_require(np.isfinite(c5).all() and np.allclose(c5,c5.T,rtol=1e-12,atol=1e-24),
            'non-symmetric or nonfinite C5')
    vev=float(config['vev_gev'])
    _endpoint_require(np.isfinite(vev) and vev>0,'invalid vev')
    mnu=-vev**2/2*c5*1e9
    masses_ev=np.linalg.svd(mnu,compute_uv=False)
    return c5,mnu,masses_ev

def require(condition: bool, reason: str) -> None:
    if not condition:
        raise ValueError('B/C mass-eigen Yukawa handoff: ' + reason)


def read_json(path: Path) -> dict:
    require(path.is_file(), 'missing file: ' + str(path))
    data = json.loads(path.read_text(encoding='utf-8-sig'))
    require(isinstance(data, dict), 'not a JSON object: ' + str(path))
    return data


def digest(path: Path) -> str:
    require(path.is_file(), 'missing hash input: ' + str(path))
    return sha256(path.read_bytes()).hexdigest()


def pair(raw: Any, field: str) -> complex:
    require(isinstance(raw, dict) and set(raw) == {'real', 'imag'}, field + ': missing complex pair')
    try:
        z = complex(float(raw['real']), float(raw['imag']))
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(field + ': invalid complex number') from exc
    require(np.isfinite([z.real, z.imag]).all(), field + ': nonfinite complex number')
    return z


def complex_matrix(raw: Any, name: str, *, shape: tuple[int, ...] | None = None) -> np.ndarray:
    require(isinstance(raw, list) and bool(raw) and all(isinstance(row, list) for row in raw),
            name + ': malformed complex matrix')
    require(len(set(map(len, raw))) == 1 and len(raw[0]) > 0, name + ': ragged matrix')
    arr = np.asarray([[pair(x, name) for x in row] for row in raw], dtype=np.complex128)
    require(arr.ndim == 2 and (shape is None or arr.shape == shape), name + ': unexpected shape')
    return arr


def split_matrix(raw: Any, name: str, n: int) -> np.ndarray:
    require(isinstance(raw, dict) and set(raw) == {'real', 'imag'}, name + ': no real/imag matrix')
    try:
        x = np.asarray(raw['real'], dtype=float)
        y = np.asarray(raw['imag'], dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(name + ': nonnumeric matrix') from exc
    require(x.shape == (n, n) and y.shape == (n, n) and
            np.isfinite(x).all() and np.isfinite(y).all(), name + ': invalid matrix')
    return x + 1j * y


def pairing_matrix(a: np.ndarray) -> list[list[dict[str, float]]]:
    return [[{'real':float(complex(v).real),'imag':float(complex(v).imag)} for v in row]
            for row in np.asarray(a, dtype=np.complex128)]


def yukawa_weights(model: str, U: np.ndarray, matchete: dict) -> dict:
    """Exact source native-CG factors; y2=-alpha2*U[1] (epsilon sign).

    Does NOT merge y1/y2 spinor structures: y1 uses CConj[F], y2 uses F.
    """
    require(model in MODELS and U.shape == (2, 2), 'unsupported model or U')
    require(np.allclose(U.conj().T @ U, np.eye(2), atol=1e-12, rtol=0), 'U not unitary')
    y1 = matchete.get('native_yukawa1_tensor')
    y2 = matchete.get('native_yukawa2_epsilon_tensor')
    require(isinstance(y1, dict) and isinstance(y2, dict), 'missing native Yukawa tensors')
    require(y1.get('ExactTensorProjectionVerified') is True and
            y2.get('ExactTensorProjectionVerified') is True, 'native tensor projection unverified')
    require(y1.get('OldInvariantCount') == y1.get('NewInvariantCount') == 1 and
            y2.get('OldInvariantCount') == y2.get('NewInvariantCount') == 1,
            'incorrect native Yukawa invariant count')
    require(y1.get('NativeCG') == 'T3MENativeY1CG' and
            y2.get('NativeCG') == 'T3MENativeY2CG', 'unknown native Yukawa CG')
    require(y1.get('PhysicalCouplingMapCertified') is False and
            y2.get('PhysicalCouplingMapCertified') is False,
            'unexpected upstream coupling certification')
    dF = 1 if model == 'B_-1' else 3
    require(y1.get('FermionSU2Dimension') == dF and
            y2.get('FermionSU2Dimension') == dF, 'Yukawa fermion dimension changed')
    # Source-derived *verified for these two models only*. These are exact
    # native tensor factors, not freely selected overall physical phases.
    require(y1.get('OldToNewCGFactor') == '1', 'native y1 CG factor changed')
    require(y2.get('OldTimesEpsilonCGFactor') == str(EXPECTED_Y2_CG[model]),
            'native y2 epsilon CG factor changed')
    w1 = U[0].copy()
    w2 = -EXPECTED_Y2_CG[model] * U[1].copy()
    require(abs(np.vdot(w1, w2)) < 3e-12, 'rotated source scalar row orthogonality failed')
    require(np.isclose(np.vdot(w1, w1), 1, atol=1e-12) and
            np.isclose(np.vdot(w2, w2), 1, atol=1e-12),
            'source Yukawa coefficient norm not preserved')
    return {'y1':w1, 'y2':w2, 'y2_epsilon_CG_factor':EXPECTED_Y2_CG[model],
            'y2_source_field_substitution_minus_sign':-1}


def check_live_cg(record: dict) -> None:
    require(record.get('format') == 't3-bc-live-registered-cg-110101-cross-tool-identity-v1' and
            record.get('status') == 'LiveMatcheteRegisteredCGExactWithGatedRGBetaIdentityNoEFTMatching',
            'live registered CG report incompatible')
    require(record.get('live_registered_matchete_components_compared') == 64 and
            record.get('signed_direct_and_conjugate_coefficients_compared') == 128 and
            record.get('live_matchete_registered_cg_component_identity_verified') is True and
            record.get('cross_tool_signed_component_identity_verified_in_exported_su2_basis') is True,
            'live CG / cross-tool coefficient gate not passed')
    for key in ('physical_coupling_mapping_certified','mass_basis_matching_certified',
                'sequential_eft_matching_certified','direct_live_matchete_action_subtraction_performed'):
        require(record.get(key) is False, 'live CG overclaims certification: '+key)
    rows = record.get('models')
    require(isinstance(rows, list) and len(rows) == 2 and
            {x.get('model') for x in rows} == set(MODELS), 'missing live CG models')
    for row in rows:
        require(row.get('live_registered_components_equal_native_stage22_exact') == 32 and
                row.get('live_matchete_registered_cg_direct_and_hc_coefficients_checked') == 64 and
                row.get('exact_registered_component_disagreements') == 0,
                'registered Matchete CG model check failed')


def check_one_scale(endpoint: dict, model: str) -> dict:
    require(endpoint.get('status') == 'ConditionalEFT1ScalarEndpointOneScaleC5NotPhysicalSequential' and
            endpoint.get('model') == model and endpoint.get('endpoint') == 'final',
            'wrong candidate one-scale record')
    for key in ('physical_matchete_rgbeta_mapping_certified',
                'scalar_threshold_matching_performed',
                'sequential_EFT1_wilson_running_performed',
                'yukawas_evolved_with_candidate_scalar_background',
                'physical_neutrino_mass_prediction'):
        require(endpoint.get(key) is False, 'one-scale status unexpectedly certified: '+key)
    candidate = complex_matrix(endpoint.get('candidate_one_scale_mnu_ev'), 'candidate mnu', shape=(3,3))
    baseline = complex_matrix(endpoint.get('baseline_one_scale_mnu_ev'), 'baseline mnu', shape=(3,3))
    for name,m in [('candidate',candidate),('baseline',baseline)]:
        require(np.allclose(m,m.T,atol=1e-14,rtol=1e-12), name + ' mnu not symmetric')
    eigs = sorted(np.linalg.svd(candidate,compute_uv=False).tolist(),reverse=True)
    old = sorted(np.linalg.svd(baseline,compute_uv=False).tolist(),reverse=True)
    for label,got in [('candidate',eigs),('baseline',old)]:
        src = endpoint.get(label+'_takagi_masses_ev_descending')
        require(isinstance(src,list) and len(src)==3 and
                np.allclose(got,src,rtol=2e-10,atol=1e-12),
                label + ': Takagi mass spectrum mismatch')
    diff = float(np.linalg.norm(candidate-baseline))
    relative = diff / float(np.linalg.norm(baseline))
    require(np.isfinite(relative) and
            np.isclose(diff,endpoint.get('delta_mnu_frobenius_ev'),rtol=2e-9,atol=1e-15) and
            np.isclose(relative,endpoint.get('relative_delta_mnu_frobenius'),rtol=2e-9,atol=1e-12),
            'C5 response norm mismatch')
    return {'candidate':candidate,'baseline':baseline,'masses':eigs,
            'relative':relative,'baseline_masses':old}


def paths(root: Path, model: str) -> dict[str, Path]:
    require(model in MODELS, 'unsupported model')
    tag = model.replace('-','m')
    base = root/'output/general_t3_mass_eigen_matchete'
    from validation.matching.fixed_order_references import run_generalt3_referencec5_REFERENCE_ID as REFERENCE_ID
    return {
        'matchete':base/f'{tag}_final_matchete.json',
        'parameters':base/f'{tag}_final_parameters.json',
        'one_loop':base/'one_loop_probe'/f'{tag}_final_one_loop_probe.json',
        'one_loop_expression':base/'one_loop_probe'/f'{tag}_final_one_loop_probe_weinberg_ordered_coefficient.inputform.txt',
        'endpoint':root/'output/studies/general_scalar_extended/quadratic_endpoint_c5'/f'{tag}_final_endpoint_one_scale.json',
        'frozen':root/'configs/benchmarks'/f'{REFERENCE_ID[model][0]}.json',
        'frozen_manifest':root/'configs/benchmarks/benchmark_manifest.json',
        'mass_basis':root/'output/general_t3_mass_basis'/f'{tag}_final_mass_basis.json',
    }


def prepare_one(model: str, root: Path, cg: dict, *, recompute: bool=False) -> dict:
    p = paths(root,model)
    mat = read_json(p['matchete'])
    params = read_json(p['parameters'])
    one_loop = read_json(p['one_loop'])
    ep = read_json(p['endpoint'])
    require(mat.get('status') == 'MatcheteMassEigenHeavyBasisPassedPhysicalMatchingNotPerformed' and
            mat.get('model') == model and
            mat.get('mass_basis_ordinary_check_passed') is True and
            mat.get('heavy_mass_basis_detailed_check_passed') is True and
            mat.get('both_yukawa_interactions_present') is True and
            mat.get('all_old_scalar_fields_removed') is True and
            mat.get('all_17_quartics_present') is True and
            mat.get('physical_matching_performed') is False,
            'native heavy-mass-basis Matchete gate failed')
    require(params.get('format') == 't3-experimental-mass-eigen-matchete-parameters-v1' and
            params.get('model') == model and params.get('endpoint') == 'final' and
            params.get('quartic_source_count') == 17 and params.get('yukawa_source_count') == 2,
            'prepared native mass-eigen inputs incompatible')
    require(one_loop.get('model') == model and
            one_loop.get('status') == 'OneLoopDirectSymbolicWeinbergProbePassedNumericalC5Pending' and
            one_loop.get('one_loop_match_stage_completed') is True and
            one_loop.get('physical_matching_performed') is False and
            one_loop.get('production_sequential_matching_performed') is False,
            'one-loop Matchete expression not validated')
    require(digest(p['one_loop_expression']) == ep.get('one_scale_expression_sha256'),
            'saved Matchete one-loop expression differs from candidate numerical run')
    mass_basis = p['mass_basis']
    require(digest(mass_basis) == params.get('source_sha256'),
            'prepared Matchete mass-basis source changed')
    U = split_matrix(params.get('unitary_U'), 'mass eigen U', 2)
    A = split_matrix(params.get('original_mass_squared_A_gev2'), 'mass matrix A', 2)
    masses = np.asarray(params.get('heavy_masses_gev'), dtype=float)
    require(masses.shape == (2,) and np.isfinite(masses).all() and np.all(masses > 0) and
            masses[0] < masses[1], 'nonpositive or unordered scalar eigenmasses')
    basis = MixedDoubletMassBasis.build(model,float(A[0,0].real),float(A[1,1].real),complex(A[0,1]))
    require(np.allclose(U.conj().T@A@U,np.diag(masses**2),atol=1e-5,rtol=1e-10) and
            np.allclose(masses**2,basis.eigenvalues_sq,atol=1e-5,rtol=1e-10),
            'mass diagonalization disagrees with source eigenmasses')
    for i in (1,2):
        for j in (1,2):
            z = pair(mat.get('rotation_spurion_values_from_numerical_U',{}).get(f'T3MEU{i}{j}'),
                     f'T3MEU{i}{j}')
            require(abs(z-U[i-1,j-1]) < 1e-12, 'saved Matchete spurion U differs')
    weights = yukawa_weights(model,U,mat)
    require(np.allclose(masses, ep.get('scalar_masses_gev'),rtol=1e-10,atol=1e-6),
            'one-scale endpoint uses different scalar masses')
    result = check_one_scale(ep,model)
    require(digest(p['frozen']) == ep.get('frozen_yukawa_source_sha256'),
            'frozen Yukawa data changed since numerical C5')
    from validation.matching.fixed_order_references import run_generalt3_referencec5_make_transfer as make_transfer
    config = make_transfer(model,read_json(p['frozen_manifest']),p['frozen'],p['parameters'])
    yy1 = complex_matrix(config['y1'], 'frozen y1',shape=None)
    yy2 = complex_matrix(config['y2'], 'frozen y2',shape=None)
    require(yy1.shape==yy2.shape and yy1.shape[0]==3,
            'frozen Yukawa matrices have incompatible flavour indices')
    # y1 and y2 carry DIFFERENT heavy-fermion conjugations; preserve distinct
    # vertex matrices. Never add the two matrix structures as one vertex.
    vertices = {
        'X':{'y1_CConjF':pairing_matrix(weights['y1'][0]*yy1),
             'y2_F':pairing_matrix(weights['y2'][0]*yy2)},
        'Y':{'y1_CConjF':pairing_matrix(weights['y1'][1]*yy1),
             'y2_F':pairing_matrix(weights['y2'][1]*yy2)},
    }
    recomputed = False
    error = 0.0
    if recompute:
        source = p['one_loop_expression'].read_text(encoding='utf-8')
        mapped = {name:pair(val,name) for name,val in ep['matchete_quartics_used'].items()}
        require(set(mapped) == {'lambdaT3',*QUARTIC_MAP},
                'numerical Matchete quartic input set changed')
        zeros = dict(mapped)
        for name in QUARTIC_MAP: zeros[name] = 0j
        zero_c5,zero_mnu,zero_masses = numerical_c5(source,config,basis,zeros)
        cand_c5,cand_mnu,cand_masses = numerical_c5(source,config,basis,mapped)
        error = float(max(np.max(np.abs(cand_mnu-result['candidate'])),
                          np.max(np.abs(zero_mnu-result['baseline']))))
        scale = max(1.,float(np.max(abs(result['candidate']))),float(np.max(abs(result['baseline']))))
        require(error <= scale*5e-8 and
                np.allclose(cand_masses,result['masses'],rtol=2e-8,atol=1e-10) and
                np.allclose(zero_masses,result['baseline_masses'],rtol=2e-8,atol=1e-10),
                'Matchete one-loop numerical replay differs from saved C5')
        recomputed = True
    # This reconstructs C5 solely from the saved mnu and vev. When --recompute
    # is enabled, that saved matrix is independently re-evaluated above.
    vev = float(config['vev_gev'])
    require(np.isfinite(vev) and vev > 0,'invalid reference electroweak vev')
    c5_from_saved = -2 * result['candidate']/(vev**2*1e9)
    return {
        'format':runt3bcmasseigenyukawac5handoff__FORMAT, 'status':runt3bcmasseigenyukawac5handoff__STATUS, 'model':model,
        'source':'existing native Matchete mass eigenstate Lagrangian and saved one-scale expression',
        'heavy_scalar_masses_gev':masses.tolist(),
        'scalar_U':{'real':U.real.tolist(), 'imag':U.imag.tolist()},
        'yukawa_scalar_weights':{k:[{'real':float(v.real),'imag':float(v.imag)} for v in weights[k]]
                                 for k in ('y1','y2')},
        'native_CG_factor_y1':1,
        'native_epsilon_projection_factor_y2':weights['y2_epsilon_CG_factor'],
        'y2_field_substitution_sign':weights['y2_source_field_substitution_minus_sign'],
        'fermion_spinor_structures_distinct':True,
        'frozen_flavour_yukawa_matrices_mass_eigenbasis':vertices,
        'source_U_unitarity_and_scalar_mass_diagonalization_verified':True,
        'native_yukawa_CG_factors_checked_against_live_Matchete_certificate':True,
        'original_two_yukawa_scalar_rows_norms_preserved':True,
        'one_scale_candidate_mnu_ev':pairing_matrix(result['candidate']),
        'one_scale_candidate_C5_gev_inverse_from_saved_mnu':pairing_matrix(c5_from_saved),
        'one_scale_candidate_takagi_masses_ev_descending':result['masses'],
        'one_scale_baseline_takagi_masses_ev_descending':result['baseline_masses'],
        'relative_extra_quartic_mnu_response':result['relative'],
        'Matchete_one_loop_coefficient_numerically_recomputed':recomputed,
        'max_recomputed_one_scale_mnu_absolute_error_ev':error if recomputed else None,
        'original_Matchete_mass_eigenbasis_validated':True,
        'live_registered_110101_CG_and_RGBeta_identity_previously_verified':True,
        'input_sha256':{key:digest(path) for key,path in p.items()},
        'source_eft1_scalar_endpoint_scale_gev':float(params['source_eft1_scale_gev']),
        'Yukawa_running_on_candidate_scalar_background_performed':False,
        'fermion_first_EFT1_threshold_matching_performed':False,
        'individual_scalar_mass_threshold_matching_performed':False,
        'full_physical_neutrino_mass_prediction_certified':False,
        'production_modified':False,
    }


def run(root: Path, out: Path, models: tuple[str, ...], *, recompute: bool=False) -> dict:
    cg_path = root/'output/audits/t3_bc_matchete_registered_cg/bc_live_registered_cg_v1/summary.json'
    check_live_cg(read_json(cg_path))
    payloads = [prepare_one(model,root,read_json(cg_path),recompute=recompute)
                for model in models]
    require(not out.exists(), 'refusing to overwrite an existing run folder: '+str(out))
    out.mkdir(parents=True,exist_ok=False)
    for x in payloads:
        name=x['model'].replace('-','m')+'_yukawa_c5.json'
        (out/name).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    summary={'format':runt3bcmasseigenyukawac5handoff__FORMAT,'status':runt3bcmasseigenyukawac5handoff__STATUS,'models_checked':len(payloads),
             'model_results':[{'model':x['model'],
                'scalar_masses_gev':x['heavy_scalar_masses_gev'],
                'yukawa2_CG_factor':x['native_epsilon_projection_factor_y2'],
                'takagi_masses_ev_descending':x['one_scale_candidate_takagi_masses_ev_descending'],
                'relative_extra_quartic_mnu_response':x['relative_extra_quartic_mnu_response'],
                'Matchete_one_loop_coefficient_numerically_recomputed':x['Matchete_one_loop_coefficient_numerically_recomputed']}
                 for x in payloads],
             'native_eigenstate_yukawa_coefficients_checked':True,
             'live_registered_quartic_CG_gate_passed':True,
             'full_physical_neutrino_mass_prediction_certified':False,
             'sequential_matching_performed':False,
             'output_directory':str(out)}
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return summary


def runt3bcmasseigenyukawac5handoff__main() -> int:
    parser=argparse.ArgumentParser(description=runt3bcmasseigenyukawac5handoff__doc)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--all',action='store_true')
    mode.add_argument('--model',choices=MODELS)
    parser.add_argument('--run-id',required=True)
    parser.add_argument('--recompute-c5',action='store_true',
                        help='Re-evaluate the existing large Matchete expression (slower)')
    parser.add_argument('--root',type=Path,default=runt3bcmasseigenyukawac5handoff__ROOT)
    parser.add_argument('--output-root',type=Path,default=None)
    args=parser.parse_args()
    require(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,63}',args.run_id) is not None,
            'unsafe run ID')
    root=args.root.resolve()
    outroot=(args.output_root or root/'output/audits/t3_bc_mass_eigen_yukawa_c5')
    report=run(root,outroot/args.run_id,MODELS if args.all else (args.model,),
               recompute=args.recompute_c5)
    for row in report['model_results']:
        print(f"{row['model']}: y2 native CG={row['yukawa2_CG_factor']:+d}; "
              f"mX,mY={row['scalar_masses_gev']} GeV; "
              f"conditional mnu={row['takagi_masses_ev_descending']} eV; "
              f"C5 replay={row['Matchete_one_loop_coefficient_numerically_recomputed']}",flush=True)
    print('Physical sequential matching: NOT CERTIFIED')
    print('Summary:',outroot/args.run_id/'summary.json')
    return 0



def _v59_entry_RunT3BCMassEigenYukawaC5Handoff():
    raise SystemExit(runt3bcmasseigenyukawac5handoff__main())


if __name__ == "__main__":
    raise SystemExit(dispatch())

