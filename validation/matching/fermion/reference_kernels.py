"""Conditional reference kernels from existing symbolic C5 artifacts.

This is the original historical hierarchical/legacy reference evaluation, not a
new production sequential matching implementation or a physical certificate.
"""
from __future__ import annotations
import sys as _v59_sys

from copy import deepcopy

import json
from pathlib import Path
from types import SimpleNamespace
from typing import Any
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
REFERENCE_SCALAR_SCALE_GEV = 1e3  # Original Batch20 MU_S; reference comparison only.

def require(condition: bool, reason: str) -> None:
    if not condition:
        raise ValueError('Conditional hierarchical C5 reference: '+reason)


def fail(msg):
    raise ValueError('Conditional C5 reference: ' + str(msg))


def verify_hierarchical_artifact(path: Path) -> None:
    """Retain the historical artifact readiness gate; not a new certificate."""
    record = json.loads(Path(path).read_text(encoding='utf-8'))
    def field(section, key):
        value = record.get(section, {}) if isinstance(record, dict) else {}
        return value.get(key) if isinstance(value, dict) else None
    if (not isinstance(record, dict)
            or record.get('status') != 'Success'
            or record.get('scheme') != 'fixed_order_one_loop_MSbar_hierarchical'
            or field('renormalized_hard_threshold', 'status') != 'Success'
            or field('combined', 'ready_for_physical_majorana_numerics') is not True
            or field('direct_running_contribution', 'manifestly_symmetric_under_pq') is not True):
        fail('Hierarchical C5 matching artifact not validated/ready: ' + str(path))


class MatchedKernel:
    """Fast evaluation of a source-verified Stage36 hard + direct kernel.

    Build from the verified model-specific symbolic matching source. Compare
    numerically against Stage36 at the historical seed (once per study).
    """
    def __init__(self,path:Path):
        import sympy as sp
        from Lagrangian.matching.coefficients.WeinbergCoefficient import load_hierarchical_majorana_c5
        verify_hierarchical_artifact(path)
        symbolic=load_hierarchical_majorana_c5(path,n_lepton=3,n_heavy=3)
        expr=sp.simplify(symbolic['hard_kernel']+symbolic['running_kernel'])
        self.names=('MF','MS1','MS2','MS','lambdaT3','hbar')
        symbols=[sp.Symbol(x) for x in self.names]
        require(expr.free_symbols<=set(symbols),
                'C5 matching kernel contains an unexpected symbolic coupling')
        self.fun=sp.lambdify(symbols,expr,modules='numpy',cse=True)
        self.path=path

    def evaluate(self,uv:Any,eft:Any) -> np.ndarray:
        from Numerical.interfaces.CoefficientEvaluation import extract_final_c5_inputs
        view=SimpleNamespace(uv_threshold_state=uv,eft1_threshold_state=eft,
                             mu_scalar_threshold_gev=REFERENCE_SCALAR_SCALE_GEV)
        inp=extract_final_c5_inputs(view)
        args=inp.as_config()['t3']
        mf=np.asarray(args['MF'],dtype=float)
        weights=np.asarray([complex(self.fun(float(m),args['MS1'],args['MS2'],
                    args['MS'],args['lambdaT3'],args['hbar'])) for m in mf],dtype=complex)
        require(weights.shape==(3,) and np.isfinite(weights.real).all() and
                np.isfinite(weights.imag).all(), 'nonfinite matched hierarchical C5 kernel')
        y1=np.asarray(inp.y1,dtype=complex).conj()
        y2=np.asarray(inp.y2,dtype=complex).conj()
        c5=(y1*weights)@y2.T+(y2*weights)@y1.T
        require(c5.shape==(3,3) and np.isfinite(c5.real).all() and
                np.allclose(c5,c5.T,rtol=1e-10,atol=1e-17),
                'matched C5 nonfinite or not symmetric')
        return c5

    def parity_check(self,uv:Any,eft:Any) -> float:
        from Numerical.interfaces.CoefficientEvaluation import extract_final_c5_inputs
        from Numerical.interfaces.CoefficientEvaluation import evaluate_final_weinberg_json
        view=SimpleNamespace(uv_threshold_state=uv,eft1_threshold_state=eft,
                             mu_scalar_threshold_gev=REFERENCE_SCALAR_SCALE_GEV)
        official=evaluate_final_weinberg_json(self.path,
                         extract_final_c5_inputs(view).as_config())
        fast=self.evaluate(uv,eft)
        error=float(np.max(abs(fast-official))/max(1e-30,float(np.max(abs(official)))))
        require(error<3e-8,'fast model-specific kernel differs from Stage36 evaluator')
        return error


class LegacyKernel(MatchedKernel):
    """Explicit older one-scale approximation for four extreme hypercharges."""
    def __init__(self,path):
        import sympy as sp
        from Lagrangian.matching.coefficients.WeinbergCoefficient import parse_matchete_c5
        from Lagrangian.matching.coefficients.WeinbergCoefficient import extract_one_generation_loop_kernel
        expr=extract_one_generation_loop_kernel(parse_matchete_c5(Path(path).read_text(encoding='utf-8')))
        self.names=('MF','MS1','MS2','MS','lambdaT3','hbar')
        syms=[sp.Symbol(n) for n in self.names]
        if not expr.free_symbols<=set(syms):fail('Legacy C5 has unresolved non-standard symbols')
        self.fun=sp.lambdify(syms,expr,modules='numpy',cse=True)
        self.path=Path(path)

    def parity_check(self,uv,eft):
        from Numerical.interfaces.CoefficientEvaluation import extract_final_c5_inputs
        from Numerical.interfaces.CoefficientEvaluation import evaluate_symbolic_c5
        view=SimpleNamespace(uv_threshold_state=uv,eft1_threshold_state=eft,
                              mu_scalar_threshold_gev=1e3)
        exact=evaluate_symbolic_c5(self.path,extract_final_c5_inputs(view).as_config())
        rapid=self.evaluate(uv,eft)
        err=float(np.max(abs(exact-rapid))/max(float(np.max(abs(exact))),1e-30))
        if err>3e-8:fail('Legacy fast C5 numerical parity failed')
        return err


def matching(model):
    group,alpha=model.split('_')
    token=('m' if alpha.startswith('-') else 'p')+alpha[1:]
    p=ROOT/f'output/full/hypercharge/T3_{group}_alpha_{token}/data/final_weinberg_coefficient.json'
    if p.is_file():return MatchedKernel(p),p,'hierarchical-hard-plus-direct'
    legacy=ROOT/f'output/hypercharge/T3_{group}_alpha_{token}/data/c5_coefficient.txt'
    if legacy.is_file():return LegacyKernel(legacy),legacy,'legacy-common-scale'
    fail(model+': neither own hierarchical nor legacy matching artifact found')

# Source-bound inputs for conditional reference kernels
# Source-gated conditional one-scale C5 input adapters.
# 
# The historical all16 one-scale fitter is archived. This module only selects
# and verifies sources or transforms existing reference inputs. Its C5 is not
# a replacement for sequential EFT matching.

OUTPUT = ROOT / 'output' / 'studies' / 'general_scalar_extended' / 'thesis_general_all16'
SELF = {'A_-2', 'A_+0', 'D_-2', 'D_+0', 'E_-2', 'E_+0'}

def tag(model: str) -> str:
    return model.replace('-', 'm').replace('+', 'p')

def read(path: Path) -> dict:
    if not path.is_file():
        raise FileNotFoundError(str(path))
    obj = json.loads(path.read_text(encoding='utf-8-sig'))
    if not isinstance(obj, dict):
        raise ValueError(f'Expected JSON object in {path}')
    return obj

def general_coefficient_path(model: str) -> Path:
    return (ROOT / 'output' / 'general_matchete_matching' / tag(model) /
            'c5_coefficient.txt')

def general_coefficient_status(model: str) -> Path:
    return general_coefficient_path(model).with_name('general_matching_status.json')

def ensure_general_matching(model: str, *, generate: bool, wolframscript: str) -> Path:
    """Never substitute restricted production's final_weinberg_coefficient.json."""
    path = general_coefficient_path(model)
    state = general_coefficient_status(model)
    def ready():
        if not path.is_file() or path.stat().st_size == 0 or not state.is_file():
            return False
        status = read(state)
        from validation.matching.fermion.reference_kernels import source_spec
        _runner, expected_scheme = source_spec(model)
        return (status.get('model') == model and status.get('status') == 'Matched'
                and status.get('model_selection_verified') is True
                and (status.get('matching_scheme') == expected_scheme
                     or (model not in SELF and status.get('matching_scheme') is None)))
    if ready():
        return path
    if not generate:
        raise FileNotFoundError(f'{model}: full-GENERAL Matchete C5 absent: {path}. '
                                'Use --generate-general-c5, not --restricted-production.')
    from validation.matching.fermion.reference_kernels import run_model
    row = run_model(model, ROOT / 'output' / 'general_matchete_matching',
                    wolframscript, reuse=False)
    if not ready():
        raise RuntimeError(f'{model}: general Matchete matching unavailable: '
                           f'{row}. Inspect {path.parent / "general_matching.log"}')
    return path

def nonmixed_inputs(model: str, canonical_run_id: str, *,
                    generate_general_c5: bool = False,
                    wolframscript: str = 'wolframscript') -> tuple[dict, dict, dict, Any, Path, str]:
    from Numerical.Pipeline import load_canonical_general_exports
    from validation.matching.NativeCoefficients import GeneralT3FlavourC5
    from Lagrangian.model.SymbolicStudy import expected_yukawa
    uv, eft, provenance = load_canonical_general_exports(model, canonical_run_id)
    source = ensure_general_matching(model, generate=generate_general_c5,
                                     wolframscript=wolframscript)
    kernel = GeneralT3FlavourC5(model, source, wolframscript=wolframscript)
    expected = expected_yukawa(model)
    if expected and expected not in kernel.required_yukawas:
        raise ValueError(f'{model}: general Matchete C5 is missing allowed '
                         f'Yukawa flavour channel {expected}; refusing partial matching')
    return uv, eft, provenance, kernel, source, 'full-general-matchete-one-scale-channels'

def _shared_a2_require(test: bool, message: str) -> None:
    if not test:
        raise ValueError('Shared A(-2) general16: ' + message)

def reference_with_lambda(reference: dict, scale: float) -> dict:
    cfg = deepcopy(reference)
    old = cfg['base_state']['ordinary']['lambdaT3']
    _shared_a2_require(abs(float(old.get('imag', 0.0))) < 1e-13,
            'only real lambdaT3 used by this exploratory scan')
    old['real'] = float(old['real']) * scale
    return cfg


# RunT3GeneralMatcheteMatching independent reference
runt3generalmatchetematching__doc = 'Generate source-derived full-general one-scale Matchete C5 for the 16 T3 models.\n\nSelf-bilinear A/D/E (-2/0) models are FIRST rotated to two self-conjugate\nscalar mass eigenfields, retaining the full extra-Yukawa and quartic basis.\nThis pilot uses real positive self-bilinears. Complex phase-dependent general\nmatching, sequential Wilson matching, and physical basis certification are\nNOT claimed. B/C(-1) mixed-doublet masses use their separate existing code.\n'

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
STANDARD = ROOT / 'Lagrangian' / 'matching' / 'RunModel.wl'
SELF_RUNNER = ROOT / 'Lagrangian' / 'matching' / 'Thresholds.wl'
# Derive the classification from the shared catalogue, not independent lists.
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from common.T3Model import neutral_t3_class_points
from Lagrangian.matching.Runner import native_scalar_basis

MODELS = {}
for family, alpha in neutral_t3_class_points(range(-4,3)):
    MODELS.setdefault(family, []).append(alpha)
MODELS = {family: tuple(alphas) for family, alphas in MODELS.items()}
ALL = tuple(f'{family}_{alpha:+d}' for family, alphas in MODELS.items()
            for alpha in alphas)
MIXED = frozenset(model for model in ALL if native_scalar_basis(model) == 'mixed-complex')
runt3generalmatchetematching__SELF = frozenset(model for model in ALL if native_scalar_basis(model) == 'self-bilinear')
SCHEME_SELF = 'FullGeneralSelfBilinearRealMassEigenfieldsOneScaleCandidate'
SCHEME_NORMAL = 'FullGeneralUnsplitMatcheteOneScaleCandidate'


def runt3generalmatchetematching__tag(model: str) -> str:
    return model.replace('+', 'p').replace('-', 'm')


def source_spec(model: str) -> tuple[Path, str]:
    if model in MIXED:
        raise ValueError('B/C(-1) needs separate mixed-scalar one-scale matching')
    return (SELF_RUNNER, SCHEME_SELF) if model in runt3generalmatchetematching__SELF else (STANDARD, SCHEME_NORMAL)


def _write(path: Path, record: dict) -> None:
    path.write_text(json.dumps(record, indent=2) + '\n', encoding='utf-8')


def run_model(model: str, root: Path, executable: str, *, reuse: bool) -> dict:
    if model not in ALL:
        raise ValueError('Unknown T3 model: ' + model)
    output = Path(root) / runt3generalmatchetematching__tag(model)
    output.mkdir(parents=True, exist_ok=True)
    logfile = output / 'general_matching.log'
    recordfile = output / 'general_matching_status.json'
    if model in MIXED:
        result = {'model': model, 'status': 'BlockedMixedScalarMassBasis',
                  'reason': 'Use the existing B/C(-1) mixed scalar one-scale C5'}
        _write(recordfile, result)
        return result
    runner, scheme = source_spec(model)
    if reuse and recordfile.is_file():
        prev = json.loads(recordfile.read_text(encoding='utf-8'))
        coeff = output / 'c5_coefficient.txt'
        if (prev.get('model') == model and prev.get('status') == 'Matched' and
                prev.get('matching_scheme') == scheme and coeff.is_file() and
                coeff.stat().st_size > 0):
            return prev
    family, alpha = model.split('_')
    alpha_cli = 'm'+alpha[1:] if alpha.startswith('-') else 'p'+alpha[1:]
    candidate = output / 'c5_coefficient.txt'
    candidate.unlink(missing_ok=True)  # never report stale C5 as newly generated
    if model in runt3generalmatchetematching__SELF:
        command = [executable, '-file', str(runner), 'direct-self', str(output), family, alpha_cli]
    else:
        command = [executable, '-file', str(runner), str(output),
                   '5', '1', family, alpha_cli]
    env = os.environ.copy()
    env.update({'T3_EXPERIMENTAL_GENERAL_FERMIONS': '1',
                'T3_EXPERIMENTAL_GENERAL_QUADRATICS': '1',
                'T3_EXPERIMENTAL_GENERAL_QUARTICS': '1'})
    try:
        p = subprocess.run(command, cwd=ROOT, env=env,
                           capture_output=True, text=True, check=False)
        logfile.write_text(p.stdout + '\n' + p.stderr,
                           encoding='utf-8', errors='replace')
        if model in runt3generalmatchetematching__SELF:
            model_ok = 'GENERAL SELF-BILINEAR MASS-BASIS C5: SUCCESS' in p.stdout
            metadata = output / 'self_mass_basis_metadata.json'
            try:
                recorded = json.loads(metadata.read_text(encoding='utf-8'))
                metadata_ok = (recorded.get('model') == model and
                               recorded.get('self_bilinear_nonzero_by_mass_splitting') is True and
                               recorded.get('complex_bilinear_phase_supported') is False)
            except (ValueError, OSError, KeyError):
                metadata_ok = False
            model_ok = model_ok and metadata_ok
        else:
            model_ok = f'Model: T3-{family}, alpha = {int(alpha)}' in p.stdout
        success = (p.returncode == 0 and model_ok and candidate.is_file() and
                   candidate.stat().st_size > 0)
        result = {'model': model, 'status': 'Matched' if success else 'Failed',
                  'exit_code': p.returncode, 'model_selection_verified': model_ok,
                  'wolfram_alpha_argument': alpha_cli,
                  'matching_scheme': scheme,
                  'self_bilinear_in_mass_eigenvalues': model in runt3generalmatchetematching__SELF,
                  'complex_bilinear_phase_supported': model not in runt3generalmatchetematching__SELF,
                  'c5_coefficient_file': str(candidate) if candidate.is_file() else None,
                  'log': str(logfile)}
    except OSError as exc:
        result = {'model': model, 'status': 'Failed',
                  'matching_scheme': scheme, 'error': str(exc), 'log': str(logfile)}
    _write(recordfile, result)
    return result


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=runt3generalmatchetematching__doc)
    ap.add_argument('--model', choices=ALL)
    ap.add_argument('--output-dir', type=Path,
                    default=ROOT / 'output' / 'general_matchete_matching')
    ap.add_argument('--wolframscript', default='wolframscript')
    ap.add_argument('--reuse-success', action='store_true')
    ap.add_argument('--list', action='store_true')
    args = ap.parse_args(argv)
    selected = (args.model,) if args.model else ALL
    if args.list:
        for m in selected:
            print(m, '(mixed-scalar separate)' if m in MIXED else
                  '(self-bilinear mass eigenbasis)' if m in runt3generalmatchetematching__SELF else '')
        return 0
    if not STANDARD.is_file() or not SELF_RUNNER.is_file():
        ap.error('Missing general Matchete source: ' + str(SELF_RUNNER))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for i, model in enumerate(selected, 1):
        result = run_model(model, args.output_dir, args.wolframscript,
                           reuse=args.reuse_success)
        rows.append(result)
        print(f'[{i}/{len(selected)}] {model}: {result["status"]}', flush=True)
        _write(args.output_dir / 'summary.json', {
            'models': rows,
            'matched_count': sum(r['status'] == 'Matched' for r in rows),
            'blocked_count': sum(r['status'].startswith('Blocked') for r in rows),
            'general_numerical_c5_implemented': False,
            'self_bilinear_real_mass_basis_candidate': True})
    return int(any(r['status'] == 'Failed' for r in rows))



def _v59_entry_RunT3GeneralMatcheteMatching():
    sys.exit(main())

