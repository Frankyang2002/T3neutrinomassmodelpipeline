"""Stage 34: run supported post-fermion scalar-only EFT1 RGEs for all 16 T3 models.

Inputs: Stage 33 *individual* complete renormalisable boundaries and
Stage 34 live scalar-only RGBeta exports. Existing numerical EFT1 integrator.

No Wilson matching and no RGE or matching for the Stage 29 *new* quartic
sidecars: those interactions are outside the current EFT1 state/beta inventory.

  python -m validation.rge.background.IntermediateEFTRunning --model A_+0
  python -m validation.rge.background.IntermediateEFTRunning --all
  python -m validation.rge.background.IntermediateEFTRunning --summary
"""
from __future__ import annotations

import sys as _v59_sys
fermionthresholdhandoff__doc = 'Stage 33: reconstruct the genuine Stage 30/31 fermion-threshold UV endpoint.\n\nThe Stage 30/31 compact reports contain no complete evolved Yukawa/mass state.\nReplay their *same* coupled RGBeta ODE from the hashed sources, verify EVERY\nsaved compact point, and project the reconstructed canonical state to the\nexisting scalar-only renormalisable EFT boundary at mu_F = 1e5 GeV.\n\nThis performs NO Wilson-coefficient matching or intermediate-EFT running.\nNew general quartics remain an explicit unprojected sidecar, not silently\nidentified with couplings in the existing intermediate state.\n\n  python -m validation.rge.background.IntermediateEFTRunning --model A_+0\n  python -m validation.rge.background.IntermediateEFTRunning --all\n'



import argparse
from dataclasses import fields, is_dataclass
from hashlib import sha256
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from validation.rge.background import coupled_uv_reference as s30
from validation.rge.background import coupled_uv_reference as s31

fermionthresholdhandoff__ROOT = s30.coupleda0uv_running_ROOT
fermionthresholdhandoff__DATA = s30.coupleda0uv_running_DATA
fermionthresholdhandoff__MODELS = (s31.BASELINE,) + s31.MODELS
fermionthresholdhandoff__FORMAT = 'stage33-t3-fermion-threshold-handoff-v1'


def fermionthresholdhandoff__fail(message: str) -> None:
    raise ValueError('Stage33 fail-closed: ' + message)


def _must_close(actual: Any, expected: Any, label: str, *, rtol: float = 5e-8,
                atol: float = 2e-10) -> None:
    try:
        a, b = float(actual), float(expected)
    except (TypeError, ValueError, OverflowError) as exc:
        fermionthresholdhandoff__fail(f'{label}: cannot compare numbers: {exc}')
    if not (math.isfinite(a) and math.isfinite(b) and
            math.isclose(a, b, rel_tol=rtol, abs_tol=atol)):
        fermionthresholdhandoff__fail(f'{label}: replay={a!r} recorded={b!r}')


def json_state(value: Any) -> Any:
    """Lossless-for-double-precision JSON schema for canonical dataclass states.

    Matrix and scalar complex values use explicit real/imag parts; None stays
    null for absent representation-dependent couplings.
    """
    if is_dataclass(value) and not isinstance(value, type):
        return {f.name: json_state(getattr(value, f.name)) for f in fields(value)}
    if isinstance(value, np.ndarray):
        if value.ndim != 2:
            fermionthresholdhandoff__fail('Unexpected numerical-state array rank')
        arr = np.asarray(value, dtype=np.complex128)
        if not np.all(np.isfinite(arr.real)) or not np.all(np.isfinite(arr.imag)):
            fermionthresholdhandoff__fail('Nonfinite numerical-state matrix')
        return {'real': arr.real.tolist(), 'imag': arr.imag.tolist()}
    if isinstance(value, (complex, np.complexfloating)):
        z = complex(value)
        if not (math.isfinite(z.real) and math.isfinite(z.imag)):
            fermionthresholdhandoff__fail('Nonfinite complex numerical-state scalar')
        return {'real': z.real, 'imag': z.imag}
    if isinstance(value, (float, np.floating)):
        v = float(value)
        if not math.isfinite(v):
            fermionthresholdhandoff__fail('Nonfinite numerical-state real scalar')
        return v
    if isinstance(value, (int, np.integer)) and not isinstance(value, bool):
        return int(value)
    if value is None or isinstance(value, (bool, str)):
        return value
    fermionthresholdhandoff__fail('Unexpected canonical-state field type: ' + type(value).__name__)


def _recorded_path(raw: str) -> Path:
    if not isinstance(raw, str) or not raw.strip():
        fermionthresholdhandoff__fail('Malformed recorded source path')
    path = Path(raw.replace('\\', '/'))
    if not path.is_absolute():
        if len(raw) >= 2 and raw[1] == ':':
            fermionthresholdhandoff__fail('Windows absolute path on non-Windows host: ' + raw)
        path = fermionthresholdhandoff__ROOT / path
    # Provenance never needs traversal outside repository except absolute
    # source keys already explicitly recorded by Stage 30/31.
    return path


def verify_sources(record: dict) -> None:
    mapping = record.get('input_sha256')
    if not isinstance(mapping, dict) or len(mapping) < 5:
        fermionthresholdhandoff__fail('Missing original Stage30/31 source hash inventory')
    for raw_path, expected in mapping.items():
        if not isinstance(expected, str) or len(expected) != 64:
            fermionthresholdhandoff__fail('Malformed original SHA-256 record')
        actual = s30.coupleda0uv_running_file_hash(_recorded_path(raw_path))
        if actual != expected:
            fermionthresholdhandoff__fail('Original running input changed since integration: ' + raw_path)


def verify_saved_trajectory(record: dict, solved: Any, layout: Any,
                            names: tuple[str, ...], reused: tuple[str, ...]) -> None:
    """Verify all stored UV sample points, including optional/reused quartics."""
    from Numerical.State import unpack_uv_state

    rows = record.get('trajectory')
    if not isinstance(rows, list) or len(rows) < 3 or len(rows) != solved.y.shape[1]:
        fermionthresholdhandoff__fail('Saved trajectory sampling differs from replay')
    if solved.y.shape[0] != layout.size + 2 * len(names):
        fermionthresholdhandoff__fail('Replayed ODE state has incorrect dimension')
    if record.get('n_saved_points') != len(rows):
        fermionthresholdhandoff__fail('Saved trajectory point count inconsistent')
    for i, row in enumerate(rows):
        if not isinstance(row, dict):
            fermionthresholdhandoff__fail('Invalid Stage30/31 compact trajectory point')
        _must_close(math.exp(float(solved.t[i])), row.get('mu_gev'), f'scale[{i}]',
                    rtol=2e-11, atol=1e-6)
        st = unpack_uv_state(solved.y[:layout.size, i], layout,
                             mu_gev=math.exp(float(solved.t[i])))
        for key in ('gY', 'g2', 'g3', 'lambdaH'):
            _must_close(getattr(st.sm, key), row.get(key), f'{key}[{i}]')
        saved_new = row.get('extra_quartics')
        if not isinstance(saved_new, dict) or set(saved_new) != set(names):
            fermionthresholdhandoff__fail('Saved general quartic set differs from replay')
        for j, name in enumerate(names):
            obj = saved_new[name]
            if not isinstance(obj, dict):
                fermionthresholdhandoff__fail('Malformed saved new quartic: ' + name)
            _must_close(solved.y[layout.size+2*j, i], obj.get('real'), name + '.real')
            _must_close(solved.y[layout.size+2*j+1, i], obj.get('imag'), name + '.imag')
        if reused:
            saved_reused = row.get('reused_quartics')
            if not isinstance(saved_reused, dict) or set(saved_reused) != set(reused):
                fermionthresholdhandoff__fail('Saved reused quartics differ from replay')
            for name in reused:
                z = complex(getattr(st, name))
                _must_close(z.real, saved_reused[name].get('real'), name + '.real')
                _must_close(z.imag, saved_reused[name].get('imag'), name + '.imag')
    if record.get('nfev') != solved.nfev:
        fermionthresholdhandoff__fail('Solver evaluation count differs from original integration')


def _verify_report(record: dict, model: str, names: tuple[str, ...],
                   reused: tuple[str, ...]) -> None:
    if record.get('model') != model or \
       record.get('status') != 'SuccessOneModelNumericalUVRunning' or \
       record.get('one_loop_beta_evolution_performed') is not True or \
       record.get('full_coupled_uv_beta_system_evolved') is not True or \
       record.get('physical_coupling_mapping_certified') is not False or \
       record.get('mu_initial_gev') != s30.coupleda0uv_running_START or \
       record.get('mu_final_gev') != s30.coupleda0uv_running_STOP or \
       record.get('source_one_loop_beta_convention') != s30.coupleda0uv_running_BETA_CONVENTION or \
       record.get('new_quartic_couplings_evolved') != len(names) or \
       record.get('sidecar_extra_real_dimensions') != 2 * len(names):
        fermionthresholdhandoff__fail('Original UV report header changed: ' + model)
    if model != s31.BASELINE:
        if record.get('reused_quartic_couplings_evolved') != len(reused) or \
           set(record.get('new_quartic_symbols', [])) != set(names) or \
           set(record.get('reused_quartic_symbols', [])) != set(reused):
            fermionthresholdhandoff__fail('Stage31 reused/new quartic inventory changed: ' + model)


def _verify_summary(summary: dict, model: str, original: Path) -> None:
    if summary.get('format') != 'stage31-16-model-uv-summary-v1' or \
       summary.get('status') != 'Success16ModelConditionalUVRunning' or \
       summary.get('total_models') != 16 or \
       (summary.get('new_quartic_slots_total'),
        summary.get('reused_quartic_slots_total')) != (38, 12) or \
       summary.get('physical_coupling_mapping_certified') is not False:
        fermionthresholdhandoff__fail('Stage31 combined summary is missing or inconsistent')
    key = 'baseline_stage30_sha256' if model == s31.BASELINE else None
    digest = (summary.get(key) if key else
              summary.get('stage31_sha256', {}).get(model))
    if digest != s30.coupleda0uv_running_file_hash(original):
        fermionthresholdhandoff__fail('Original UV trajectory hash differs from Stage31 summary: ' + model)


def _replay(model: str, folder: Path, record: dict):
    """Replay original 16-model ODE, no production UV machinery modified."""
    registry = s30.coupleda0uv_running_read_json(s30.coupleda0uv_running_REGISTRY)
    stage29 = s30.coupleda0uv_running_read_json(folder / 'stage29_convention_uv_handoff.json')
    s30.coupleda0uv_running_verify_stage29_registry_provenance(stage29)
    if model == s31.BASELINE:
        names = s30.quartic_names(registry)
        reused = ()
        boundary = s30.uv_quartics(stage29, registry)
        config = s30.coupleda0uv_running_read_json(s30.CONFIG)
        _st, base_vec, layout = s30.benchmark_state(config)
        export = s30.coupleda0uv_running_read_json(folder / 'stage30_A_p0_full_uv_betas.json')
        betas = s30.coupleda0uv_running_validate_export(export, names, layout.names)
    else:
        entry, names, reused = s31.inventories(registry, model)
        values = s31.stage29_values(stage29, entry, names, reused)
        conf = s31.coupleduv_running_read_json(s31.config_path(entry))
        base_vec, layout = s31.prepare_state(conf, entry, reused, values)
        boundary = {name: values[name] for name in names}
        safe = model.replace('+', 'p').replace('-', 'm')
        export = s30.coupleda0uv_running_read_json(folder / f'stage31_{safe}_full_uv_betas.json')
        betas = s31.coupleduv_running_validate_export(export, entry, names, reused, layout.names)

    if record.get('baseline_real_dimensions') != layout.size:
        fermionthresholdhandoff__fail('Original UV vector size differs from reconstructed layout')
    y0 = np.concatenate((base_vec, np.asarray(
        [x for name in names for x in (boundary[name].real, boundary[name].imag)],
        dtype=float)))
    rhs = lambda t, y: s30.coupleda0uv_running_combined_rhs(t, y, layout=layout,
                                       names=names, betas=betas)
    _ = rhs(math.log(s30.coupleda0uv_running_START), y0)
    solved = s30.coupleda0uv_running_integrate_vector(
        y0, rhs, n_points=record['n_saved_points'],
        rtol=float(record['rtol']), atol=float(record['atol']))
    verify_saved_trajectory(record, solved, layout, names, reused)
    from Numerical.State import unpack_uv_state
    uv_final = unpack_uv_state(solved.y[:layout.size, -1], layout,
                               mu_gev=s30.coupleda0uv_running_STOP).validated()
    extra_final = {
        name: complex(float(solved.y[layout.size+2*j, -1]),
                      float(solved.y[layout.size+2*j+1, -1]))
        for j, name in enumerate(names)}
    return uv_final, extra_final, reused, solved


def handoff(model: str, *, folder: Path = fermionthresholdhandoff__DATA, output: Path | None = None) -> dict:
    if model not in fermionthresholdhandoff__MODELS:
        fermionthresholdhandoff__fail('Unknown ordinary T3 model: ' + model)
    safe = model.replace('+', 'p').replace('-', 'm')
    report_path = folder / (f'stage30_A_p0_coupled_uv_running.json' if model ==
                            s31.BASELINE else f'stage31_{safe}_coupled_uv_running.json')
    report = s30.coupleda0uv_running_read_json(report_path)
    summary_path = folder / 'stage31_16_model_uv_summary.json'
    summary = s30.coupleda0uv_running_read_json(summary_path)
    _verify_summary(summary, model, report_path)
    registry = s30.coupleda0uv_running_read_json(s30.coupleda0uv_running_REGISTRY)
    if model == s31.BASELINE:
        new, reused = s30.quartic_names(registry), ()
    else:
        _, new, reused = s31.inventories(registry, model)
    _verify_report(report, model, new, reused)
    verify_sources(report)
    uv_state, extra_final, reused, solved = _replay(model, folder, report)

    from Numerical.Pipeline import (
        fermion_threshold_masses, build_intermediate_scalar_boundary)
    fermion = fermion_threshold_masses(uv_state)
    intermediate = build_intermediate_scalar_boundary(
        uv_state, matching_scale_gev=s30.coupleda0uv_running_STOP)
    for name in reused:
        _must_close(complex(getattr(uv_state, name)).real,
                    complex(getattr(intermediate, name)).real,
                    name + ' reused threshold real')
        _must_close(complex(getattr(uv_state, name)).imag,
                    complex(getattr(intermediate, name)).imag,
                    name + ' reused threshold imag')
    payload = {
        'format': fermionthresholdhandoff__FORMAT,
        'status': 'SuccessRenormalisableFermionThresholdProjection',
        'model': model,
        'mu_fermion_threshold_gev': s30.coupleda0uv_running_STOP,
        'uv_running_replayed_and_trajectory_verified': True,
        'nfev_replay': int(solved.nfev),
        'fermion_threshold_method': 'no-finite-renormalisable-correction; remove F/y1/y2/MF',
        'heavy_fermion_singular_masses_gev': fermion.masses_gev.tolist(),
        'uv_threshold_state': json_state(uv_state),
        'intermediate_scalar_boundary': json_state(intermediate),
        'new_quartic_sidecar_at_threshold': {
            name: json_state(value) for name, value in extra_final.items()},
        'reused_quartics_in_intermediate_state': list(reused),
        'new_quartics_integrated_into_intermediate_eft': False,
        'wilson_coefficient_matching_performed': False,
        'intermediate_eft_running_performed': False,
        'physical_coupling_mapping_certified': False,
        'source_report': report_path.relative_to(folder).as_posix(),
        'source_report_sha256': s30.coupleda0uv_running_file_hash(report_path),
        'source_summary_sha256': s30.coupleda0uv_running_file_hash(summary_path),
        'limitations': [
            'Renormalisable threshold projection only; no C5/C12 Wilson matching',
            'New quartic sidecar has no representation in the existing scalar-only EFT state',
            'No intermediate-EFT running or neutrino-observable calculation',
            'Matchete/RGBeta quartic component mapping UNCERTIFIED',
            'Stage29 illustrative quartic boundary values, not refitted data',
        ],
    }
    if output is None:
        output = folder / f'stage33_{safe}_fermion_threshold_handoff.json'
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(payload, indent=2, allow_nan=False) + '\n',
                      encoding='utf-8')
    return payload


def fermionthresholdhandoff__main() -> None:
    parser = argparse.ArgumentParser(description=fermionthresholdhandoff__doc)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--model', choices=fermionthresholdhandoff__MODELS)
    group.add_argument('--all', action='store_true')
    parser.add_argument('--input-dir', type=Path, default=fermionthresholdhandoff__DATA)
    ns = parser.parse_args()
    try:
        targets = fermionthresholdhandoff__MODELS if ns.all else (ns.model,)
        result = {}
        for model in targets:
            data = handoff(model, folder=ns.input_dir)
            masses = data['heavy_fermion_singular_masses_gev']
            result[model] = {'status': data['status'],
                             'report_sha256': data['source_report_sha256'],
                             'heavy_fermion_singular_masses_gev': masses,
                             'new_sidecar_count': len(data['new_quartic_sidecar_at_threshold']),
                             'reused_count': len(data['reused_quartics_in_intermediate_state'])}
            print(f'Stage33 {model}: threshold projection PASSED; '
                  f'MF singular values = {masses}; Wilson matching = NOT PERFORMED',
                  flush=True)
        if ns.all:
            combined = {'format': 'stage33-16-model-fermion-threshold-handoff-v1',
                        'status': 'Success16RenormalisableThresholdProjections',
                        'models': result, 'models_checked': len(result),
                        'physical_coupling_mapping_certified': False,
                        'wilson_coefficient_matching_performed': False}
            out = ns.input_dir / 'stage33_16_model_fermion_threshold_summary.json'
            out.write_text(json.dumps(combined, indent=2) + '\n', encoding='utf-8')
            print('Stage33 16/16 threshold projections:', out)
    except (ValueError, KeyError, TypeError, OSError, RuntimeError,
            OverflowError, json.JSONDecodeError) as exc:
        parser.exit(2, str(exc) + '\n')




# IntermediateEFTRunning original reference

if __name__ == "__main__" and not __package__:
    import sys as _t3_cli_sys
    from pathlib import Path as _t3_cli_path
    _t3_cli_sys.path.insert(0, str(_t3_cli_path(__file__).resolve().parents[3]))
    _t3_cli_sys.dont_write_bytecode = True


import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
from typing import Any, Mapping

import numpy as np

s33 = _v59_sys.modules[__name__]

ROOT = s33.fermionthresholdhandoff__ROOT
DATA = s33.fermionthresholdhandoff__DATA
MODELS = s33.fermionthresholdhandoff__MODELS
FORMAT = 'stage34-ordinary-t3-supported-intermediate-running-v1'
BETA_FORMAT = 'stage34-ordinary-t3-eft1-projected-rgbeta-v1'
START = 1.0e5
STOP = 1.0e3
POINTS = 24
REUSED_NAMES = s33.s31.COMPLEX_REUSED


def fail(message: str) -> None:
    raise ValueError('Stage34 fail-closed: ' + message)


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def read_json(path: Path) -> dict[str, Any]:
    obj = json.loads(path.read_text(encoding='utf-8'))
    if not isinstance(obj, dict):
        fail(f'Not a JSON object: {path}')
    return obj


def safe_model(model: str) -> str:
    if model not in MODELS:
        fail(f'Unknown ordinary T3 model: {model!r}')
    return model.replace('+', 'p').replace('-', 'm')


def _check_sha(actual: str, expected: Any, label: str) -> None:
    if not isinstance(expected, str) or len(expected) != 64 or actual != expected:
        fail('SHA-256 mismatch: ' + label)


def _complex(obj: Any, name: str) -> complex:
    if not isinstance(obj, dict) or set(obj) != {'real', 'imag'}:
        fail(name + ': complex value requires real/imag')
    try:
        value = complex(float(obj['real']), float(obj['imag']))
    except (ValueError, TypeError) as exc:
        fail(name + ': invalid complex value: ' + str(exc))
    if not (math.isfinite(value.real) and math.isfinite(value.imag)):
        fail(name + ': nonfinite complex value')
    return value


def _matrix(obj: Any, name: str) -> np.ndarray:
    if not isinstance(obj, dict) or set(obj) != {'real', 'imag'}:
        fail(name + ': complex matrix requires real/imag')
    try:
        a = np.asarray(obj['real'], dtype=float)
        b = np.asarray(obj['imag'], dtype=float)
    except (TypeError, ValueError) as exc:
        fail(name + ': invalid matrix: ' + str(exc))
    if a.shape != (3, 3) or b.shape != (3, 3) or not (
            np.isfinite(a).all() and np.isfinite(b).all()):
        fail(name + ': expected finite 3x3 real/imag matrices')
    return a + 1j * b


def _scalar(value: Any, name: str) -> float:
    if type(value) not in (float, int):
        fail(name + ': expected real number')
    v = float(value)
    if not math.isfinite(v):
        fail(name + ': nonfinite real number')
    return v


def decode_intermediate_state(raw: Any):
    """Reconstruct/validate canonical EFT1 state from Stage33's JSON schema."""
    from Numerical.State import T3Representation, SMNumericalState
    from Numerical.State import T3IntermediateScalarState

    if not isinstance(raw, dict) or set(raw) != set(T3IntermediateScalarState.__dataclass_fields__):
        fail('Stage33 intermediate scalar state has unexpected/missing fields')
    rep = raw.get('representation')
    sm = raw.get('sm')
    if not isinstance(rep, dict) or not isinstance(sm, dict):
        fail('Stage33 boundary representation/SM state absent')
    if set(rep) != set(T3Representation.__dataclass_fields__) or (
            rep.get('shared_scalar') is not False):
        fail('Stage33 boundary representation is not ordinary T3')
    # The numeric constructor will further validate representation consistency.
    repr_state = T3Representation(**rep).validated()
    if set(sm) != set(SMNumericalState.__dataclass_fields__):
        fail('Stage33 SM field inventory changed')
    sm_state = SMNumericalState(
        gY=_scalar(sm['gY'], 'sm.gY'),
        g2=_scalar(sm['g2'], 'sm.g2'),
        g3=_scalar(sm['g3'], 'sm.g3'),
        lambdaH=_scalar(sm['lambdaH'], 'sm.lambdaH'),
        yu=_matrix(sm['yu'], 'sm.yu'),
        yd=_matrix(sm['yd'], 'sm.yd'),
        ye=_matrix(sm['ye'], 'sm.ye')).validated()
    scalars = {}
    complex_names = {'lambdaT3'} | set(REUSED_NAMES)
    for name in T3IntermediateScalarState.__dataclass_fields__:
        if name in ('mu_gev', 'representation', 'sm'):
            continue
        val = raw[name]
        scalars[name] = (None if val is None else
                         _complex(val, name) if name in complex_names else
                         _scalar(val, name))
    state = T3IntermediateScalarState(mu_gev=_scalar(raw['mu_gev'], 'mu_gev'),
                                      representation=repr_state, sm=sm_state,
                                      **scalars).validated()
    if not math.isclose(state.mu_gev, START, rel_tol=1e-12):
        fail('Stage33 EFT1 boundary is not at the 1e5 GeV matching scale')
    return state


def verify_boundary(model: str, folder: Path) -> tuple[dict, Any, dict, tuple[str, ...], dict]:
    """Validate Stage33 summary, UV hashes, and scalar-only state for one model."""
    tag = safe_model(model)
    single_path = folder / f'stage33_{tag}_fermion_threshold_handoff.json'
    summary_path = folder / 'stage33_16_model_fermion_threshold_summary.json'
    uv_summary_path = folder / 'stage31_16_model_uv_summary.json'
    single, summary = read_json(single_path), read_json(summary_path)
    if (summary.get('format') != 'stage33-16-model-fermion-threshold-handoff-v1' or
            summary.get('status') != 'Success16RenormalisableThresholdProjections' or
            summary.get('models_checked') != 16 or
            summary.get('physical_coupling_mapping_certified') is not False or
            summary.get('wilson_coefficient_matching_performed') is not False or
            set(summary.get('models', {})) != set(MODELS)):
        fail('Stage33 combined summary is missing/inconsistent')
    if (single.get('format') != s33.fermionthresholdhandoff__FORMAT or
            single.get('status') != 'SuccessRenormalisableFermionThresholdProjection' or
            single.get('model') != model or
            single.get('uv_running_replayed_and_trajectory_verified') is not True or
            single.get('new_quartics_integrated_into_intermediate_eft') is not False or
            single.get('wilson_coefficient_matching_performed') is not False or
            single.get('intermediate_eft_running_performed') is not False or
            single.get('physical_coupling_mapping_certified') is not False or
            single.get('mu_fermion_threshold_gev') != START):
        fail('Stage33 individual handoff is missing/inconsistent')
    row = summary['models'][model]
    if row.get('status') != single['status'] or (
            row.get('report_sha256') != single.get('source_report_sha256')):
        fail('Stage33 individual result and summary disagree')
    mass_a = np.asarray(row.get('heavy_fermion_singular_masses_gev'), dtype=float)
    mass_b = np.asarray(single.get('heavy_fermion_singular_masses_gev'), dtype=float)
    if mass_a.shape != (3,) or mass_b.shape != (3,) or not np.allclose(
            mass_a, mass_b, rtol=1e-12, atol=1e-7):
        fail('Stage33 fermion mass diagnostics disagree')
    source_name = ('stage30_A_p0_coupled_uv_running.json' if model == 'A_+0'
                   else f'stage31_{tag}_coupled_uv_running.json')
    if single.get('source_report') != source_name:
        fail('Stage33 source UV report path is unexpected')
    uv_report_path = folder / source_name
    _check_sha(sha(uv_report_path), single.get('source_report_sha256'),
               'original UV running: ' + model)
    _check_sha(sha(uv_summary_path), single.get('source_summary_sha256'),
               'Stage31 UV summary: ' + model)
    uv_summary = read_json(uv_summary_path)
    s33._verify_summary(uv_summary, model, uv_report_path)

    extra = single.get('new_quartic_sidecar_at_threshold')
    reused = single.get('reused_quartics_in_intermediate_state')
    if not isinstance(extra, dict) or not isinstance(reused, list) or len(set(reused)) != len(reused):
        fail('Stage33 sidecar or reused quartic inventory invalid')
    if (len(extra) != row.get('new_sidecar_count') or
            len(reused) != row.get('reused_count') or
            not set(reused).issubset(REUSED_NAMES) or
            any(not name.startswith('lambdaT3GeneralQ') for name in extra)):
        fail('Stage33 quartic inventory does not match combined summary')
    for name, value in extra.items():
        _complex(value, 'new sidecar '+name)
    state = decode_intermediate_state(single.get('intermediate_scalar_boundary'))
    for key in reused:
        if getattr(state, key) is None:
            fail('Reused quartic missing from scalar-only EFT1 state: ' + key)
    return single, state, extra, tuple(reused), {
        str(single_path): sha(single_path), str(summary_path): sha(summary_path),
        str(uv_report_path): sha(uv_report_path),
        str(uv_summary_path): sha(uv_summary_path),
    }


def validate_beta_payload(payload: dict, state: Any) -> tuple[str, ...]:
    """Precheck exact EFT1 inventory before calling production evaluator."""
    from Numerical.State import pack_intermediate_scalar_state
    from Numerical.running import EXPECTED_CONVENTION
    vector, layout = pack_intermediate_scalar_state(state)
    rep = state.representation
    expected = {'SharedScalar': False, 'dS1': rep.d_s1,
                'dS2': rep.d_s2, 'dF': rep.d_f, 'alpha': rep.alpha,
                'IntegratedField': 'F', 'ActiveBSMFields': ['S1', 'S2'],
                'ReportBetaConvention': EXPECTED_CONVENTION}
    meta = payload.get('metadata')
    if (payload.get('format') != BETA_FORMAT or payload.get('status') != 'Success' or
            payload.get('physical_coupling_mapping_certified') is not False or
            payload.get('new_stage29_quartics_integrated') is not False or
            not isinstance(meta, dict) or
            any(meta.get(k) != v for k, v in expected.items())):
        fail('Stage34 scalar-only RGBeta beta export/metadata mismatch')
    betas = payload.get('report_betas')
    if (not isinstance(betas, dict) or set(betas) != set(layout.names) or
            set(payload.get('beta_symbols', ())) != set(layout.names) or
            any(not isinstance(expr, str) or not expr.strip() or
                any(x in expr for x in ('BetaTerm[', 'Missing[', '$Aborted', '$Failed'))
                for expr in betas.values())):
        fail('Stage34 scalar-only RGBeta beta symbol inventory mismatch')
    if not np.all(np.isfinite(vector)):
        fail('Nonfinite EFT1 initial vector')
    return tuple(layout.names)


def _snapshot(state: Any, reused: tuple[str, ...]) -> dict:
    result = {'mu_gev': state.mu_gev, 'gY': state.sm.gY, 'g2': state.sm.g2,
              'g3': state.sm.g3, 'lambdaH': state.sm.lambdaH,
              'mS1Sq': state.mS1Sq, 'mS2Sq': state.mS2Sq,
              'lambdaS1': state.lambdaS1, 'lambdaS2': state.lambdaS2,
              'lambdaH1': state.lambdaH1, 'lambdaH2': state.lambdaH2,
              'lambda12': state.lambda12,
              'lambdaT3': s33.json_state(state.lambdaT3),
              'reused_quartics': {x: s33.json_state(getattr(state, x)) for x in reused}}
    return result


def run_model(model: str, *, folder: Path = DATA, output: Path | None = None,
              points: int = POINTS) -> dict:
    from Numerical.running import run_intermediate_scalar_segment
    from Numerical.State import pack_intermediate_scalar_state
    single, state, extra, reused, hashes = verify_boundary(model, folder)
    tag = safe_model(model)
    export_path = folder / f'stage34_{tag}_eft1_full_betas.json'
    payload = read_json(export_path)
    names = validate_beta_payload(payload, state)
    if type(points) is not int or points < 3 or points > 1000:
        fail('Requested trajectory point count must be integer in [3,1000]')
    grid = np.geomspace(START, STOP, points)
    trajectory = run_intermediate_scalar_segment(
        state, payload, STOP, save_scales_gev=grid,
        rtol=1e-8, atol=1e-11, method='DOP853')
    if not trajectory.solver_success or trajectory.mu_gev.size != points:
        fail('Scalar-only intermediate solver did not complete expected trajectory')
    if not np.all(np.isfinite(trajectory.y)) or not np.all(
            np.diff(trajectory.mu_gev) < 0):
        fail('Intermediate EFT trajectory contains nonfinite/incorrect scales')
    # Equality of input boundary and first solver point is required, not inferred.
    initial_vec, _layout = pack_intermediate_scalar_state(state)
    if not np.allclose(trajectory.initial_vector, initial_vec, rtol=1e-11, atol=1e-12):
        fail('EFT1 solver initial state differs from Stage33 threshold boundary')
    last = trajectory.final_state.validated()
    if not math.isclose(last.mu_gev, STOP, rel_tol=1e-12):
        fail('EFT1 solver endpoint differs from scalar threshold')
    from Numerical.Pipeline import scalar_threshold_masses
    scalar_masses = scalar_threshold_masses(last)
    rows = [_snapshot(trajectory.state_at_index(i), reused) for i in range(points)]
    report = {
        'format': FORMAT,
        'status': 'SuccessSupportedRenormalisableIntermediateRunning',
        'model': model,
        'mu_initial_gev': START, 'mu_final_gev': STOP,
        'one_loop_scalar_only_rgbeta_evolution_performed': True,
        'native_quartic_class_projected': True,
        'eft1_field_content': ['SM', 'S1', 'S2'],
        'active_wilson_operator_running_performed': False,
        'fermion_wilson_matching_performed': False,
        'physical_coupling_mapping_certified': False,
        'new_stage29_quartics_evolved_in_eft1': False,
        'truncated_new_quartic_beta_system': bool(extra),
        'excluded_new_quartic_symbols': list(extra),
        'new_quartic_sidecar_at_mu_f_only': single['new_quartic_sidecar_at_threshold'],
        'reused_quartics_evolved_in_eft1': list(reused),
        'beta_symbol_count': len(names), 'beta_symbols': list(names),
        'solver': 'scipy.solve_ivp/DOP853',
        'solver_nfev': int(trajectory.nfev),
        'n_saved_points': points,
        'rtol': 1e-8, 'atol': 1e-11,
        'intermediate_initial_state': s33.json_state(state),
        'intermediate_final_state': s33.json_state(last),
        'scalar_threshold_singular_masses_gev': [float(m) for m in scalar_masses.masses_gev],
        'trajectory': rows,
        'input_sha256': {**hashes, str(export_path): sha(export_path)},
        'limitations': [
            'Supported renormalisable EFT1 subsystem only; no C5/C12 Wilson matching/running',
            'Stage29 new quartic sidecars not evolved below mu_F: no certified EFT1 map or beta system',
            'Stage33 no-finite-renormalisable-correction boundary convention retained',
            'Physical Matchete/RGBeta quartic map uncertified',
            'No final scalar matching or neutrino observable calculation',
        ],
    }
    if output is None:
        output = folder / f'stage34_{tag}_intermediate_eft_running.json'
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    return report


def write_summary(*, folder: Path = DATA) -> dict:
    """Aggregate only validated 16-model Stage34 artifacts and source hashes."""
    rows = {}
    for model in MODELS:
        tag = safe_model(model)
        path = folder / f'stage34_{tag}_intermediate_eft_running.json'
        report = read_json(path)
        if (report.get('format') != FORMAT or
                report.get('status') != 'SuccessSupportedRenormalisableIntermediateRunning' or
                report.get('model') != model or
                report.get('mu_initial_gev') != START or
                report.get('mu_final_gev') != STOP or
                report.get('physical_coupling_mapping_certified') is not False or
                report.get('new_stage29_quartics_evolved_in_eft1') is not False or
                report.get('fermion_wilson_matching_performed') is not False or
                report.get('active_wilson_operator_running_performed') is not False):
            fail('Stage34 per-model numerical report invalid: ' + model)
        src = report.get('input_sha256', {})
        if not isinstance(src, dict) or not src or any(
                sha(Path(p)) != digest for p, digest in src.items()):
            fail('Stage34 numerical input provenance stale: ' + model)
        initial, final = report['intermediate_initial_state'], report['intermediate_final_state']
        rows[model] = {'report_sha256': sha(path),
                       'new_quartics_unmatched': len(report['excluded_new_quartic_symbols']),
                       'reused_quartics_evolved': len(report['reused_quartics_evolved_in_eft1']),
                       'lambdaH_initial': initial['sm']['lambdaH'],
                       'lambdaH_final': final['sm']['lambdaH'],
                       'solver_nfev': report['solver_nfev']}
    if len(rows) != 16 or sum(v['new_quartics_unmatched'] for v in rows.values()) != 38 or \
            sum(v['reused_quartics_evolved'] for v in rows.values()) != 12:
        fail('Stage34 global registry coverage totals differ from 38 new/12 reused')
    summary = {'format': 'stage34-16-model-supported-intermediate-running-v1',
               'status': 'Success16SupportedIntermediateSegments',
               'models_checked': 16, 'mu_initial_gev': START, 'mu_final_gev': STOP,
               'new_quartics_not_in_intermediate_eft': 38,
               'reused_quartics_evolved': 12,
               'physical_coupling_mapping_certified': False,
               'wilson_coefficient_matching_performed': False,
               'models': rows}
    output = folder / 'stage34_16_model_intermediate_eft_summary.json'
    output.write_text(json.dumps(summary, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--model', choices=MODELS)
    group.add_argument('--all', action='store_true')
    group.add_argument('--summary', action='store_true')
    ap.add_argument('--input-dir', type=Path, default=DATA)
    args = ap.parse_args()
    try:
        if args.summary:
            data = write_summary(folder=args.input_dir)
            print(f"Stage34 {data['models_checked']}/16 intermediate EFT segments: "
                  f"{args.input_dir / 'stage34_16_model_intermediate_eft_summary.json'}")
            return
        for model in (MODELS if args.all else (args.model,)):
            data = run_model(model, folder=args.input_dir)
            print(f"Stage34 {model}: supported EFT1 running PASSED; "
                  f"beta couplings={data['beta_symbol_count']}, "
                  f"nfev={data['solver_nfev']}, "
                  f"new quartics unmatched={len(data['excluded_new_quartic_symbols'])}; "
                  'Wilson matching = NOT PERFORMED', flush=True)
        if args.all:
            write_summary(folder=args.input_dir)
            print('Stage34 combined summary: '
                  + str(args.input_dir / 'stage34_16_model_intermediate_eft_summary.json'))
    except (ValueError, KeyError, TypeError, OSError, RuntimeError,
            OverflowError, json.JSONDecodeError) as exc:
        ap.exit(2, str(exc)+'\n')



def _v59_entry_FermionThresholdHandoff():
    fermionthresholdhandoff__main()


if __name__ == '__main__':
    main()

