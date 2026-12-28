"""Source-gated conditional one-scale C5 input adapters.

The historical all16 one-scale fitter is archived. This module only selects
and verifies sources or transforms existing reference inputs. Its C5 is not
a replacement for sequential EFT matching.
"""
from __future__ import annotations
from copy import deepcopy
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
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
        from validation.matching.workflows.RunT3GeneralMatcheteMatching import source_spec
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
    from validation.matching.workflows.RunT3GeneralMatcheteMatching import run_model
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
    from Numerical.sources.NativeCoefficients import GeneralT3FlavourC5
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
