"""Independent validation calculations: coupled uv reference.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
from types import SimpleNamespace
from typing import Any
from typing import Callable
from typing import Mapping
import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp
from copy import deepcopy

# CoupledA0UVRunning reference
coupleda0uv_running_ROOT = Path(__file__).resolve().parents[3]
coupleda0uv_running_DATA = Path('output/general_t3_stage22')
MODEL = 'A_+0'
CONFIG = coupleda0uv_running_ROOT / 'configs/benchmarks/T3_dS1_1_dS2_3_dF_2_alpha_p0.json'
coupleda0uv_running_REGISTRY = coupleda0uv_running_ROOT / 'RGE/running/rgbeta/QuarticRegistry.json'
BETA_SOURCE = coupleda0uv_running_ROOT / 'validation/native/rgbeta/ExportGeneralUVBetas.wl'
coupleda0uv_running_WL_MODEL = coupleda0uv_running_ROOT / 'RGE/running/rgbeta/T3RGBetaModel.wl'
WL_EXTRA = coupleda0uv_running_ROOT / 'RGE/running/rgbeta/GeneralQuartics.wl'
coupleda0uv_running_START = 1e7
coupleda0uv_running_STOP = 1e5
coupleda0uv_running_BETA_CONVENTION = '16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g'


def coupleda0uv_running_fail(message: str) -> None:
    raise ValueError('Stage30 fail-closed: ' + message)


def coupleda0uv_running_read_json(path: Path) -> dict:
    if not path.is_file():
        coupleda0uv_running_fail('Missing input ' + str(path))
    result = json.loads(path.read_text(encoding='utf-8-sig'))
    if not isinstance(result, dict):
        coupleda0uv_running_fail('Input is not a JSON object: ' + str(path))
    return result


def coupleda0uv_running_file_hash(path: Path) -> str:
    if not path.is_file():
        coupleda0uv_running_fail('Missing provenance file: ' + str(path))
    return sha256(path.read_bytes()).hexdigest()



def coupleda0uv_running_verify_stage29_registry_provenance(stage29: dict, registry_file: Path = coupleda0uv_running_REGISTRY) -> None:
    """Compare a Stage29 source digest using platform-independent path keys.

    Stage29 serializes str(Path.relative_to(root)), which uses backslashes on
    Windows and slashes on POSIX. Require one unambiguous matching key and the
    actual SHA-256 digest; do not accept a missing key as a changed file.
    """
    recorded = stage29.get('input_sha256')
    if not isinstance(recorded, dict):
        coupleda0uv_running_fail('Stage29 provenance hashes missing')
    canonical = 'RGE/running/rgbeta/QuarticRegistry.json'
    matching = [key for key in recorded if isinstance(key, str) and
                key.replace('\\', '/') in (canonical, 'RGE/general/generated/general_rgbeta_quartic_registry.json')]
    if len(matching) != 1:
        coupleda0uv_running_fail('Stage29 registry provenance key absent or ambiguous (Windows/POSIX path)')
    claimed = recorded[matching[0]]
    actual = coupleda0uv_running_file_hash(registry_file)
    if not isinstance(claimed, str) or claimed != actual:
        coupleda0uv_running_fail('Stage29 registry source changed: regenerate Stage29 handoff')


def quartic_names(registry: dict) -> tuple[str, ...]:
    totals = registry.get('totals', {})
    if totals.get('rgbeta_new_vertices') != 38 or totals.get('matchete_extra_quartics') != 50:
        coupleda0uv_running_fail('Unexpected global quartic registry inventory')
    entry = registry.get('models', {}).get(MODEL)
    if not isinstance(entry, dict) or entry.get('total_additional_quartics') != 5 or \
            entry.get('preexisting_rgbeta_symbols') != []:
        coupleda0uv_running_fail('A_+0 registry is not 5 new/0 reused')
    names = tuple(x['name'] for x in entry['new_rgbeta_symbols'])
    if len(names) != 5 or len(set(names)) != 5 or \
            any(not n.startswith('lambdaT3GeneralQ') for n in names):
        coupleda0uv_running_fail('Invalid A_+0 new quartic symbols')
    return names


def uv_quartics(stage29: dict, registry: dict) -> dict[str, complex]:
    names = quartic_names(registry)
    if stage29.get('status') != 'NumericalBoundaryCandidatesOnlyNoRGEIntegration' or \
            (stage29.get('models_checked'), stage29.get('slots_checked'),
             stage29.get('blocks_checked')) != (16, 50, 46) or \
            stage29.get('physical_coupling_mapping_certified') is not False or \
            stage29.get('rge_evolution_performed') is not False or \
            stage29.get('benchmark_scale_gev') != coupleda0uv_running_START:
        coupleda0uv_running_fail('Stage29 numerical boundary evidence missing or unexpectedly certified')
    values = stage29.get('models', {}).get(MODEL, {}).get('rgbeta_quartics')
    if not isinstance(values, dict) or set(values) != set(names):
        coupleda0uv_running_fail('A_+0 Stage29 boundary coverage differs from exact registry')
    out = {}
    for name in names:
        value = values[name]
        if value.get('registry_class') != 'new':
            coupleda0uv_running_fail('Stage29 A_+0 slot is not a new quartic: ' + name)
        exact = sp.sympify(value['exact'])
        if exact.free_symbols or sp.simplify(sp.im(exact)) != 0:
            coupleda0uv_running_fail('Stage29 extra boundary is not an exact real number: ' + name)
        number = float(sp.N(exact, 17))
        if not math.isfinite(number) or not math.isclose(number, value['float'], rel_tol=1e-12, abs_tol=1e-15):
            coupleda0uv_running_fail('Stage29 exact and float boundaries disagree: ' + name)
        out[name] = complex(number)
    return out


def coupleda0uv_running_validate_export(export: dict, expected_new: tuple[str, ...], base_names: tuple[str, ...]) -> dict[str, str]:
    if export.get('format') != 'stage30-A-p0-coupled-uv-rgbeta-betas-v1' or \
            export.get('status') != 'Success' or export.get('model') != MODEL or \
            export.get('physical_coupling_mapping_certified') is not False:
        coupleda0uv_running_fail('Missing/invalid live Stage30 one-loop beta export')
    meta = export.get('metadata', {})
    if not isinstance(meta, dict) or any(meta.get(k) != v for k, v in {
        'SharedScalar': False, 'dS1': 1, 'dS2': 3, 'dF': 2, 'alpha': 0,
        'ReportBetaConvention': coupleda0uv_running_BETA_CONVENTION,
    }.items()):
        coupleda0uv_running_fail('RGBeta export model or gauge-beta convention changed')
    if not isinstance(export.get('new_quartic_symbols'), list) or \
            set(export['new_quartic_symbols']) != set(expected_new) or \
            len(export['new_quartic_symbols']) != len(expected_new):
        coupleda0uv_running_fail('Exported five-coupling inventory differs from Stage29')
    if not isinstance(export.get('base_beta_symbols'), list) or \
            set(export['base_beta_symbols']) != set(base_names) or \
            len(export['base_beta_symbols']) != len(base_names):
        coupleda0uv_running_fail('Full production UV beta inventory differs from packed numerical state')
    betas = export.get('report_betas')
    if not isinstance(betas, dict) or set(betas) != set(expected_new) | set(base_names) or \
            len(betas) != len(expected_new) + len(base_names) or \
            any(not isinstance(v, str) or not v.strip() for v in betas.values()):
        coupleda0uv_running_fail('Incomplete coupled one-loop beta dictionary')
    if any('BetaTerm[' in v or '$Failed' in v or 'Missing[' in v for v in betas.values()):
        coupleda0uv_running_fail('Unresolved RGBeta function or failure leaked into beta expressions')
    return betas


def coupleda0uv_running_combined_rhs(t: float, y: np.ndarray, *, layout: Any, names: tuple[str, ...],
                 betas: Mapping[str, str]) -> np.ndarray:
    """Evaluate all coupled one-loop betas using production RGBeta arithmetic."""
    from Numerical.State import unpack_uv_state
    from Numerical.running import evaluate_inputform_expression, state_environment
    from Numerical.State import beta_values_to_derivative

    base_size = layout.size
    if y.shape != (base_size + 2*len(names),):
        coupleda0uv_running_fail('Extended UV solver vector has an unexpected shape')
    if not np.all(np.isfinite(y)):
        coupleda0uv_running_fail('Nonfinite extended numerical state')
    mu = float(np.exp(t))
    state = unpack_uv_state(y[:base_size], layout, mu_gev=mu)
    env = state_environment(state)
    env.update({name: complex(y[base_size+2*i], y[base_size+2*i+1])
                for i, name in enumerate(names)})
    evaluated = {name: evaluate_inputform_expression(expr, env)
                 for name, expr in betas.items()}
    base = beta_values_to_derivative(
        {name: evaluated[name] for name in layout.names}, layout,
        divide_by_loop_factor=True)
    extra = np.empty(2*len(names), dtype=float)
    for i, name in enumerate(names):
        value = evaluated[name]
        if isinstance(value, np.ndarray):
            coupleda0uv_running_fail('New scalar-quartic beta unexpectedly became matrix-valued: ' + name)
        try:
            z = complex(value)
        except (TypeError, ValueError, OverflowError) as exc:
            coupleda0uv_running_fail('New scalar beta not numeric: ' + name + ': ' + str(exc))
        if not (math.isfinite(z.real) and math.isfinite(z.imag)):
            coupleda0uv_running_fail('Nonfinite quartic beta: ' + name)
        extra[2*i] = z.real / (16.0*math.pi**2)
        extra[2*i+1] = z.imag / (16.0*math.pi**2)
    result = np.concatenate((base, extra))
    if not np.all(np.isfinite(result)):
        coupleda0uv_running_fail('Nonfinite full coupled beta vector')
    return result


def coupleda0uv_running_integrate_vector(y0: np.ndarray, rhs: Callable[[float, np.ndarray], np.ndarray],
                     *, n_points: int = 24, rtol: float = 1e-8, atol: float = 1e-11):
    """Small deterministic ODE kernel; actual betas are passed from RGBeta."""
    if not (np.ndim(y0) == 1 and len(y0) > 0 and np.all(np.isfinite(y0))):
        coupleda0uv_running_fail('Initial ODE vector is not finite and one-dimensional')
    if n_points < 3 or n_points > 200 or rtol <= 0 or atol <= 0:
        coupleda0uv_running_fail('Invalid ODE sampling or tolerances')
    t0, t1 = math.log(coupleda0uv_running_START), math.log(coupleda0uv_running_STOP)
    result = solve_ivp(rhs, (t0, t1), np.asarray(y0, dtype=float),
                       method='DOP853', rtol=rtol, atol=atol,
                       t_eval=np.linspace(t0,t1,n_points), max_step=0.35)
    if not result.success or result.y.shape != (len(y0),n_points) or \
            not np.all(np.isfinite(result.y)):
        coupleda0uv_running_fail('Full one-loop integration failed: ' + result.message)
    return result


def benchmark_state(config: dict):
    from Numerical.optimisation.ScanConfig import build_uv_state_from_config
    from Numerical.State import pack_uv_state
    if config.get('representation') != {
            'd_s1': 1, 'd_s2': 3, 'd_f': 2, 'alpha': 0, 'shared_scalar': False}:
        coupleda0uv_running_fail('Fitted benchmark representation changed; expected A_+0')
    raw = dict(config)
    raw.setdefault('scan', {'bindings': {}})
    initial = build_uv_state_from_config(SimpleNamespace(raw=raw), {}).validated()
    if initial.mu_gev != coupleda0uv_running_START:
        coupleda0uv_running_fail('Fitted benchmark UV scale does not match Stage29 handoff')
    vec, layout = pack_uv_state(initial)
    return initial, vec, layout


def run(*, folder: Path = coupleda0uv_running_DATA, output: Path | None = None,
        export_file: Path | None = None, config_file: Path = CONFIG,
        n_points: int = 24, rtol: float = 1e-8, atol: float = 1e-11) -> dict:
    stage29_file = folder / 'stage29_convention_uv_handoff.json'
    beta_file = export_file or (folder / 'stage30_A_p0_full_uv_betas.json')
    registry = coupleda0uv_running_read_json(coupleda0uv_running_REGISTRY)
    stage29 = coupleda0uv_running_read_json(stage29_file)
    export = coupleda0uv_running_read_json(beta_file)
    config = coupleda0uv_running_read_json(config_file)
    names = quartic_names(registry)
    boundary = uv_quartics(stage29, registry)
    coupleda0uv_running_verify_stage29_registry_provenance(stage29)
    initial, base_vec, layout = benchmark_state(config)
    betas = coupleda0uv_running_validate_export(export, names, layout.names)
    y0 = np.concatenate((base_vec,np.array([v for name in names for v in
                (boundary[name].real,boundary[name].imag)],dtype=float)))
    def rhs(t, y):
        return coupleda0uv_running_combined_rhs(t, y, layout=layout, names=names, betas=betas)
    # Independent start-of-interval evaluation catches unsupported expression
    # heads or stale parameter names before invoking the numerical integrator.
    start_derivative = rhs(math.log(coupleda0uv_running_START), y0)
    result = coupleda0uv_running_integrate_vector(y0, rhs, n_points=n_points, rtol=rtol, atol=atol)
    rows = []
    from Numerical.State import unpack_uv_state
    for col in range(result.y.shape[1]):
        vec = result.y[:,col]
        scale = float(math.exp(result.t[col]))
        sm = unpack_uv_state(vec[:layout.size],layout,mu_gev=scale).sm
        values = {name: {'real': float(vec[layout.size+2*i]),
                          'imag': float(vec[layout.size+2*i+1])}
                  for i, name in enumerate(names)}
        rows.append({'mu_gev': scale, 'gY': float(sm.gY), 'g2': float(sm.g2),
                     'g3': float(sm.g3), 'lambdaH': float(sm.lambdaH),
                     'extra_quartics': values})
    initial_values = rows[0]['extra_quartics']
    final_values = rows[-1]['extra_quartics']
    changes = {}
    for name in names:
        u = complex(initial_values[name]['real'],initial_values[name]['imag'])
        v = complex(final_values[name]['real'],final_values[name]['imag'])
        changes[name] = {'start_real':u.real,'start_imag':u.imag,
                         'final_real':v.real,'final_imag':v.imag,
                         'delta_abs':abs(v-u),'final_abs':abs(v)}
    inputs = [stage29_file,beta_file,config_file,coupleda0uv_running_REGISTRY,BETA_SOURCE,coupleda0uv_running_WL_MODEL,WL_EXTRA]
    report = {
        'format':'stage30-A-p0-coupled-one-loop-running-v1',
        'status':'SuccessOneModelNumericalUVRunning',
        'model':MODEL, 'mu_initial_gev':coupleda0uv_running_START,'mu_final_gev':coupleda0uv_running_STOP,
        'one_loop_beta_evolution_performed':True,
        'full_coupled_uv_beta_system_evolved':True,
        'new_quartic_couplings_evolved':5,
        'production_uv_state_extended':False,
        'sidecar_extra_real_dimensions':10,
        'baseline_real_dimensions':layout.size,
        'source_one_loop_beta_convention': coupleda0uv_running_BETA_CONVENTION,
        'numerical_solver':'scipy.solve_ivp/DOP853',
        'n_saved_points':len(rows), 'nfev':result.nfev,
        'rtol':rtol,'atol':atol,
        'initial_rhs_max_abs':float(np.max(np.abs(start_derivative))),
        'conditional_uv_mapping':True,
        'physical_coupling_mapping_certified':False,
        'barred_triplet_component_intertwiner_certified':False,
        'model_input': 'configs/benchmarks/T3_dS1_1_dS2_3_dF_2_alpha_p0.json',
        'fit_input_used_without_refitting':True,
        'input_sha256':{str(p):coupleda0uv_running_file_hash(p) for p in inputs},
        'new_quartic_changes':changes,
        'trajectory':rows,
        'limitations':[ 'A_+0 only, UV interval only; no fermion/scalar threshold matching',
            'Extra quartic Matchete/RGBeta map depends on provisional component convention',
            'Illustrative additional quartics from Stage29, not an independent physical fit',
            'Production ODE state and RGBeta source are unchanged',
            'No neutrino-mass calculation or oscillation validation'],
    }
    if output is not None:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    return report


def coupleda0uv_running_main():
    p = argparse.ArgumentParser(description='Stage 30: isolated, coupled one-loop UV integration for A_+0 + 5 new quartics.\n\nRequires an actual fresh RGBeta export after registering the generated A_+0\nquartics. Uses the existing production UV state, parser, beta packer and\nbenchmark config unchanged. New quartics live only in an additional 10-real\ncoordinate sidecar, so both standard and new beta functions backreact.\n\n  python -m validation.rge.background.coupled_uv_reference CoupledA0UVRunning\n')
    p.add_argument('--input-dir',type=Path,default=coupleda0uv_running_DATA)
    p.add_argument('--betas',type=Path,default=None)
    p.add_argument('--config',type=Path,default=CONFIG)
    p.add_argument('--output',type=Path,
        default=coupleda0uv_running_DATA/'stage30_A_p0_coupled_uv_running.json')
    p.add_argument('--n-points',type=int,default=24)
    ns=p.parse_args()
    try:
        r=run(folder=ns.input_dir,output=ns.output,export_file=ns.betas,
              config_file=ns.config,n_points=ns.n_points)
    except (ValueError,KeyError,RuntimeError,OverflowError,OSError,
            json.JSONDecodeError,sp.SympifyError) as exc:
        p.exit(2,str(exc)+'\n')
    print('Stage30 A_+0 coupled one-loop running: 5/5 new quartics +',
          r['baseline_real_dimensions'],'baseline real ODE coordinates')
    print('Scale: 1e7 -> 1e5 GeV; DOP853; nfev:',r['nfev'])
    for name,item in r['new_quartic_changes'].items():
        print(name+':',format(item['start_real'],'.8g'),'->',
              format(item['final_real'],'.8g'),
              'Im(final)=',format(item['final_imag'],'.4g'))
    print('Physical coupling map: UNCERTIFIED (convention-labelled)')
    print('Report:',ns.output)

# CoupledUVRunning reference
coupleduv_running_ROOT = coupleda0uv_running_ROOT
coupleduv_running_DATA = coupleda0uv_running_DATA
coupleduv_running_REGISTRY = coupleda0uv_running_REGISTRY
coupleduv_running_START = coupleda0uv_running_START
coupleduv_running_STOP = coupleda0uv_running_STOP
coupleduv_running_BETA_CONVENTION = coupleda0uv_running_BETA_CONVENTION
coupleduv_running_combined_rhs = coupleda0uv_running_combined_rhs
coupleduv_running_integrate_vector = coupleda0uv_running_integrate_vector
coupleduv_running_file_hash = coupleda0uv_running_file_hash
coupleduv_running_read_json = coupleda0uv_running_read_json
coupleduv_running_verify_stage29_registry_provenance = coupleda0uv_running_verify_stage29_registry_provenance

MODELS = ('A_-2', 'A_-4', 'B_+1', 'B_-1', 'B_-3',
          'C_+1', 'C_-1', 'C_-3', 'D_+0', 'D_+2', 'D_-2',
          'E_+0', 'E_+2', 'E_-2', 'E_-4')
BASELINE = 'A_+0'
EXPORT_SOURCE = coupleduv_running_ROOT / 'validation/native/rgbeta/ExportGeneralUVBetas.wl'
coupleduv_running_WL_MODEL = coupleduv_running_ROOT / 'RGE/running/rgbeta/T3RGBetaModel.wl'
COMPLEX_REUSED = frozenset({
    'lambdaHHdagS2S2', 'lambdaHHdagS1barS1bar',
    'lambdaS1bar2S2bar2', 'lambdaS1barS2S2bar2',
    'lambdaS1S1bar2S2bar', 'lambdaHHdagS1barS2barCross',
})


def coupleduv_running_fail(message: str) -> None:
    raise ValueError('Stage31 fail-closed: ' + message)


def inventories(registry: dict, model: str) -> tuple[dict, tuple[str, ...], tuple[str, ...]]:
    totals = registry.get('totals', {})
    if any(totals.get(k) != v for k, v in {
            'matchete_extra_quartics': 50,
            'rgbeta_new_vertices': 38,
            'rgbeta_preexisting_structural': 12}.items()):
        coupleduv_running_fail('Global registry totals changed')
    models = registry.get('models')
    if not isinstance(models, dict) or len(models) != 16 or model not in MODELS:
        coupleduv_running_fail('Unexpected model selection or registry model count')
    entry = models.get(model)
    if not isinstance(entry, dict) or entry.get('model') != model:
        coupleduv_running_fail('Registry model entry missing or inconsistent')
    new = tuple(x['name'] for x in entry.get('new_rgbeta_symbols', []))
    reused = tuple(x['existing_name'] for x in entry.get('preexisting_rgbeta_symbols', []))
    if len(new) + len(reused) != entry.get('total_additional_quartics') or \
            len(set(new + reused)) != len(new) + len(reused) or \
            any(not n.startswith('lambdaT3GeneralQ') for n in new) or \
            any(n not in COMPLEX_REUSED for n in reused):
        coupleduv_running_fail('Unexpected new/reused quartic inventory for ' + model)
    dimensions = entry.get('dimensions')
    if not isinstance(dimensions, list) or len(dimensions) != 3 or \
            any(type(n) is not int or n not in (1, 2, 3) for n in dimensions) or \
            type(entry.get('alpha')) is not int:
        coupleduv_running_fail('Invalid registry representation')
    return entry, new, reused


def stage29_values(stage29: dict, entry: dict, new: tuple[str, ...],
                   reused: tuple[str, ...]) -> dict[str, complex]:
    if stage29.get('status') != 'NumericalBoundaryCandidatesOnlyNoRGEIntegration' or \
            (stage29.get('models_checked'), stage29.get('slots_checked'),
             stage29.get('blocks_checked')) != (16, 50, 46) or \
            stage29.get('physical_coupling_mapping_certified') is not False or \
            stage29.get('rge_evolution_performed') is not False or \
            stage29.get('benchmark_scale_gev') != coupleduv_running_START:
        coupleduv_running_fail('Stage29 conditional benchmark evidence inconsistent')
    row = stage29.get('models', {}).get(entry['model'], {})
    quartics = row.get('rgbeta_quartics')
    if not isinstance(quartics, dict) or set(quartics) != set(new + reused):
        coupleduv_running_fail('Stage29 quartic boundary coverage inconsistent for ' + entry['model'])
    result = {}
    for symbol in new + reused:
        obj = quartics[symbol]
        if not isinstance(obj, dict) or obj.get('registry_class') != ('new' if symbol in new else 'reused'):
            coupleduv_running_fail('Stage29 new/reused classification altered: ' + symbol)
        exact = sp.sympify(obj['exact'])
        if exact.free_symbols or sp.simplify(sp.im(exact)) != 0:
            coupleduv_running_fail('Stage29 UV value not exactly real: ' + symbol)
        v = float(sp.N(exact, 17))
        if not math.isfinite(v) or not math.isclose(v, obj.get('float', float('nan')),
                                                    rel_tol=1e-12, abs_tol=1e-15):
            coupleduv_running_fail('Stage29 UV exact/float mismatch: ' + symbol)
        result[symbol] = complex(v)
    return result


def config_path(entry: dict) -> Path:
    d1, d2, df = entry['dimensions']
    alpha = entry['alpha']
    token = ('m' if alpha < 0 else 'p') + str(abs(alpha))
    return coupleduv_running_ROOT / 'configs/benchmarks' / (
        f'T3_dS1_{d1}_dS2_{d2}_dF_{df}_alpha_{token}.json')


def prepare_state(config: dict, entry: dict, reused: tuple[str, ...],
                  values: dict[str, complex]):
    """Override only reused quartics in an in-memory copy of existing UV input."""
    from Numerical.optimisation.ScanConfig import build_uv_state_from_config
    from Numerical.State import pack_uv_state
    d1, d2, df = entry['dimensions']
    rep = {'d_s1': d1, 'd_s2': d2, 'd_f': df,
           'alpha': entry['alpha'], 'shared_scalar': False}
    if config.get('representation') != rep:
        coupleduv_running_fail('Fitted benchmark representation differs from registry')
    copied = deepcopy(config)
    ordinary = copied.get('base_state', {}).get('ordinary')
    if not isinstance(ordinary, dict):
        coupleduv_running_fail('Missing ordinary base-state configuration')
    for symbol in reused:
        if symbol not in ordinary:
            coupleduv_running_fail('Reused quartic not in benchmark UV state: ' + symbol)
        value = values[symbol]
        if symbol in COMPLEX_REUSED:
            ordinary[symbol] = {'real': value.real, 'imag': value.imag}
        else:
            if value.imag != 0:
                coupleduv_running_fail('Complex boundary for real reused quartic: ' + symbol)
            ordinary[symbol] = value.real
    copied.setdefault('scan', {'bindings': {}})
    state = build_uv_state_from_config(SimpleNamespace(raw=copied), {}).validated()
    if state.mu_gev != coupleduv_running_START:
        coupleduv_running_fail('Fitted benchmark UV scale changed')
    vec, layout = pack_uv_state(state)
    if not set(reused).issubset(layout.names):
        coupleduv_running_fail('Reused quartics not represented by production numerical state')
    return vec, layout


def coupleduv_running_validate_export(export: dict, entry: dict, new: tuple[str, ...],
                    reused: tuple[str, ...], base_names: tuple[str, ...]) -> dict[str, str]:
    d1, d2, df = entry['dimensions']
    if export.get('format') != 'stage31-multi-model-coupled-uv-rgbeta-betas-v1' or \
       export.get('status') != 'Success' or export.get('model') != entry['model'] or \
       export.get('physical_coupling_mapping_certified') is not False:
        coupleduv_running_fail('Invalid live Stage31 beta export')
    meta = export.get('metadata')
    if not isinstance(meta, dict) or any(meta.get(k) != v for k, v in {
          'SharedScalar': False, 'dS1': d1, 'dS2': d2, 'dF': df,
          'alpha': entry['alpha'], 'ReportBetaConvention': coupleduv_running_BETA_CONVENTION}.items()):
        coupleduv_running_fail('Live RGBeta export representation or one-loop convention changed')
    for field, expected in (('new_quartic_symbols', new),
                            ('reused_quartic_symbols', reused),
                            ('base_beta_symbols', base_names)):
        actual = export.get(field)
        if not isinstance(actual, list) or len(actual) != len(expected) or set(actual) != set(expected):
            coupleduv_running_fail('Live RGBeta beta inventory mismatch: ' + field)
    if not set(reused).issubset(base_names) or set(new) & set(base_names):
        coupleduv_running_fail('Reused/new couplings overlap wrong numerical blocks')
    betas = export.get('report_betas')
    if not isinstance(betas, dict) or set(betas) != set(new) | set(base_names) or \
            any(not isinstance(v, str) or not v.strip() or
                any(t in v for t in ('BetaTerm[', 'Missing[', '$Failed', '$Aborted'))
                for v in betas.values()):
        coupleduv_running_fail('Live full one-loop beta equations absent or unresolved')
    return betas


def run_model(model: str, *, folder: Path = coupleduv_running_DATA, output: Path | None = None,
              n_points: int = 24) -> dict:
    if model not in MODELS:
        coupleduv_running_fail('Select one of the 15 remaining models')
    registry = coupleduv_running_read_json(coupleduv_running_REGISTRY)
    entry, new, reused = inventories(registry, model)
    stage29_file = folder / 'stage29_convention_uv_handoff.json'
    stage29 = coupleduv_running_read_json(stage29_file)
    coupleduv_running_verify_stage29_registry_provenance(stage29)
    values = stage29_values(stage29, entry, new, reused)
    conf_path = config_path(entry)
    config = coupleduv_running_read_json(conf_path)
    base_vec, layout = prepare_state(config, entry, reused, values)
    safe_name = model.replace('+', 'p').replace('-', 'm')
    beta_file = folder / f'stage31_{safe_name}_full_uv_betas.json'
    export = coupleduv_running_read_json(beta_file)
    betas = coupleduv_running_validate_export(export, entry, new, reused, layout.names)
    y0 = np.concatenate((base_vec, np.array([
        part for name in new for part in (values[name].real, values[name].imag)], dtype=float)))

    def rhs(t, y):
        return coupleduv_running_combined_rhs(t, y, layout=layout, names=new, betas=betas)

    initial_rhs = rhs(math.log(coupleduv_running_START), y0)
    solved = coupleduv_running_integrate_vector(y0, rhs, n_points=n_points)
    rows = []
    from Numerical.State import unpack_uv_state
    for i in range(solved.y.shape[1]):
        vec = solved.y[:, i]
        mu = float(math.exp(solved.t[i]))
        state = unpack_uv_state(vec[:layout.size], layout, mu_gev=mu)
        extra = {name: {'real': float(vec[layout.size+2*j]),
                        'imag': float(vec[layout.size+2*j+1])}
                 for j, name in enumerate(new)}
        reused_rows = {name: {'real': complex(getattr(state, name)).real,
                              'imag': complex(getattr(state, name)).imag}
                       for name in reused}
        rows.append({'mu_gev': mu, 'gY': float(state.sm.gY),
                     'g2': float(state.sm.g2), 'g3': float(state.sm.g3),
                     'lambdaH': float(state.sm.lambdaH),
                     'extra_quartics': extra, 'reused_quartics': reused_rows})
    changes = {}
    for kind, group in (('new', new), ('reused', reused)):
        key = 'extra_quartics' if kind == 'new' else 'reused_quartics'
        for name in group:
            start = complex(**{'real': rows[0][key][name]['real'],
                               'imag': rows[0][key][name]['imag']})
            finish = complex(**{'real': rows[-1][key][name]['real'],
                                'imag': rows[-1][key][name]['imag']})
            changes[name] = {'registry_class': kind,
                             'start_real': start.real, 'start_imag': start.imag,
                             'final_real': finish.real, 'final_imag': finish.imag,
                             'delta_abs': abs(finish-start), 'final_abs': abs(finish)}
    wl_extension = coupleduv_running_ROOT / 'RGE/running/rgbeta/GeneralQuartics.wl'
    inputs = (stage29_file, beta_file, conf_path, coupleduv_running_REGISTRY,
              EXPORT_SOURCE, coupleduv_running_WL_MODEL, wl_extension)
    report = {
        'format': 'stage31-coupled-ordinary-t3-uv-running-v1',
        'status': 'SuccessOneModelNumericalUVRunning',
        'model': model, 'mu_initial_gev': coupleduv_running_START, 'mu_final_gev': coupleduv_running_STOP,
        'one_loop_beta_evolution_performed': True,
        'full_coupled_uv_beta_system_evolved': True,
        'new_quartic_couplings_evolved': len(new),
        'reused_quartic_couplings_evolved': len(reused),
        'new_quartic_symbols': list(new), 'reused_quartic_symbols': list(reused),
        'sidecar_extra_real_dimensions': 2 * len(new),
        'baseline_real_dimensions': layout.size,
        'production_uv_state_extended': False,
        'source_one_loop_beta_convention': coupleduv_running_BETA_CONVENTION,
        'numerical_solver': 'scipy.solve_ivp/DOP853',
        'n_saved_points': len(rows), 'nfev': solved.nfev,
        'rtol': 1e-8, 'atol': 1e-11,
        'initial_rhs_max_abs': float(np.max(np.abs(initial_rhs))),
        'conditional_uv_mapping': True,
        'physical_coupling_mapping_certified': False,
        'barred_triplet_component_intertwiner_certified': False,
        'model_input': conf_path.relative_to(coupleduv_running_ROOT).as_posix(),
        'fit_input_used_without_refitting': True,
        'reused_quartics_set_from_stage29_boundary': len(reused),
        'input_sha256': {str(p): coupleduv_running_file_hash(p) for p in inputs},
        'quartic_changes': changes, 'trajectory': rows,
        'limitations': ['UV interval only; no threshold matching',
                        'Conventional cross-package quartic map UNCERTIFIED',
                        'Stage29 illustrative extra quartics, no independent fit',
                        'Existing production UV state/source unchanged',
                        'No neutrino mass or oscillation validation'],
    }
    if output is None:
        output = folder / f'stage31_{safe_name}_coupled_uv_running.json'
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    return report


def summarize(*, folder: Path = coupleduv_running_DATA, output: Path | None = None) -> dict:
    registry = coupleduv_running_read_json(coupleduv_running_REGISTRY)
    report_paths = {}
    for model in MODELS:
        safe_name = model.replace('+', 'p').replace('-', 'm')
        report_paths[model] = folder / f'stage31_{safe_name}_coupled_uv_running.json'
    baseline_path = folder / 'stage30_A_p0_coupled_uv_running.json'
    baseline = coupleduv_running_read_json(baseline_path)
    if baseline.get('status') != 'SuccessOneModelNumericalUVRunning' or \
            baseline.get('model') != BASELINE or \
            baseline.get('new_quartic_couplings_evolved') != 5 or \
            baseline.get('physical_coupling_mapping_certified') is not False:
        coupleduv_running_fail('Stage30 A_+0 baseline missing or inconsistent')
    entries = {}
    count_new = 0
    count_reused = 0
    for model in MODELS:
        entry, new, reused = inventories(registry, model)
        data = coupleduv_running_read_json(report_paths[model])
        if data.get('status') != 'SuccessOneModelNumericalUVRunning' or \
                data.get('model') != model or \
                data.get('one_loop_beta_evolution_performed') is not True or \
                data.get('physical_coupling_mapping_certified') is not False or \
                data.get('mu_initial_gev') != coupleduv_running_START or \
                data.get('mu_final_gev') != coupleduv_running_STOP or \
                data.get('new_quartic_couplings_evolved') != len(new) or \
                data.get('reused_quartic_couplings_evolved') != len(reused) or \
                set(data.get('quartic_changes', {})) != set(new + reused):
            coupleduv_running_fail('Stage31 summary contains inconsistent model: ' + model)
        count_new += len(new)
        count_reused += len(reused)
        entries[model] = {'new': len(new), 'reused': len(reused),
                          'nfev': data['nfev'],
                          'higgs_quartic_final': data['trajectory'][-1]['lambdaH'],
                          'max_extra_quartic_final_abs': max(
                              [v['final_abs'] for v in data['quartic_changes'].values()],
                              default=None)}
    if (count_new, count_reused) != (33, 12):
        coupleduv_running_fail('Remaining quartic inventory is not 33 new + 12 reused')
    summary = {'format': 'stage31-16-model-uv-summary-v1',
               'status': 'Success16ModelConditionalUVRunning',
               'stage31_models': 15, 'stage30_baseline_models': 1,
               'total_models': 16, 'new_quartic_slots_total': count_new + 5,
               'reused_quartic_slots_total': count_reused,
               'total_additional_quartic_slots': count_new + 5 + count_reused,
               'mu_initial_gev': coupleduv_running_START, 'mu_final_gev': coupleduv_running_STOP,
               'physical_coupling_mapping_certified': False,
               'baseline_stage30_sha256': coupleduv_running_file_hash(baseline_path),
               'stage31_sha256': {k: coupleduv_running_file_hash(v) for k, v in report_paths.items()},
               'models': entries,
               'limitations': ['UV running only, no threshold matching',
                               'Physical Matchete/RGBeta component map UNCERTIFIED']}
    if output is None:
        output = folder / 'stage31_16_model_uv_summary.json'
    output.write_text(json.dumps(summary, indent=2) + '\n', encoding='utf-8')
    return summary


def coupleduv_running_main():
    p = argparse.ArgumentParser(description='Stage 31: genuine coupled one-loop UV running for 15 ordinary T3 models.\n\nUses the production numerical state and evaluator WITHOUT modifying either.\nNew quartic parameters use a complex sidecar, reused quartics overwrite a\ncopied fitted benchmark UV state. No cross-package physical basis certificate.\n\n    python -m validation.rge.background.coupled_uv_reference CoupledUVRunning --model A_-2\n    python -m validation.rge.background.coupled_uv_reference CoupledUVRunning --summary\n')
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument('--model', choices=MODELS)
    group.add_argument('--summary', action='store_true')
    p.add_argument('--input-dir', type=Path, default=coupleduv_running_DATA)
    p.add_argument('--n-points', type=int, default=24)
    ns = p.parse_args()
    try:
        if ns.summary:
            result = summarize(folder=ns.input_dir)
            print('Stage31 full UV benchmark: 16/16 models, 38 new + 12 reused slots')
            print('Summary:', ns.input_dir / 'stage31_16_model_uv_summary.json')
        else:
            result = run_model(ns.model, folder=ns.input_dir, n_points=ns.n_points)
            print('Stage31', ns.model, ': one-loop UV integration PASSED;',
                  result['new_quartic_couplings_evolved'], 'new,',
                  result['reused_quartic_couplings_evolved'], 'reused;',
                  'nfev=', result['nfev'])
            print('Physical coupling mapping: UNCERTIFIED')
            safe_name = ns.model.replace('+', 'p').replace('-', 'm')
            print('Report:', ns.input_dir / f'stage31_{safe_name}_coupled_uv_running.json')
    except (ValueError, KeyError, TypeError, OSError, OverflowError,
            json.JSONDecodeError, sp.SympifyError) as exc:
        p.exit(2, str(exc) + '\n')


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('CoupledA0UVRunning', 'CoupledUVRunning')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.background.coupled_uv_reference <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'CoupledA0UVRunning':
        coupleda0uv_running_main()
    elif check == 'CoupledUVRunning':
        coupleduv_running_main()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
