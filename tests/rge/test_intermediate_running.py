"""Intermediate running regression checks."""
from __future__ import annotations

# Intermediate running interfaces

"""Architecture checks for the physical intermediate-EFT running implementation."""


import ast
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
INTERMEDIATE_DIR = PROJECT_ROOT / "RGE" / "running" / "intermediate"
BACKEND_PATH = (
    PROJECT_ROOT
    / "RGE"
    / "running"
    / "IntermediateEFTRunning.py"
)


def _source(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def _function(path: Path, name: str) -> ast.FunctionDef:
    tree = ast.parse(_source(path))
    matches = [
        node
        for node in tree.body
        if isinstance(node, ast.FunctionDef) and node.name == name
    ]
    assert len(matches) == 1, f"expected exactly one {name}() in {path}"
    return matches[0]


def test_scalar_only_public_interfaces_use_physical_names() -> None:
    expected = {
        "RGE/running/rgbeta/RGBetaT3Running.py": "run_rgbeta_t3_scalar_only",
        "RGE/running/intermediate/WilsonRGEConstruction.py": "run_scalar_only_wilson_rge",
        "RGE/running/intermediate/WilsonFlavorBoundary.py": "export_full_flavor_wilson_boundary",
        "RGE/running/intermediate/DirectWeinbergRunning.py": "build_direct_weinberg_running",
        "Lagrangian/matching/ScalarThresholdMatching.py": "resume_scalar_threshold_with_running",
    }

    for filename, public_name in expected.items():
        path = PROJECT_ROOT / filename
        assert path.is_file()
        _function(path, public_name)
        assert "LegacyEFT1Compatibility" not in _source(path)
        assert "from RGE.running.eft1" not in _source(path)


def test_direct_weinberg_module_owns_insertion_export() -> None:
    path = INTERMEDIATE_DIR / "DirectWeinbergRunning.py"
    _function(path, "export_direct_weinberg_insertion")
    source = _source(path)
    assert "mathematica_code" in source
    assert "LegacyEFT1Compatibility" not in source


def test_scalar_threshold_module_owns_resume_implementation() -> None:
    path = PROJECT_ROOT / "Lagrangian/matching/ScalarThresholdMatching.py"
    source = _source(path)
    _function(path, "resume_scalar_threshold_with_running")
    assert "from Lagrangian.matching.Runner import _stream_process" in source
    assert "subprocess.Popen" in _source(PROJECT_ROOT / "Lagrangian/matching/Runner.py")
    assert "ScalarThresholdContinuation" in source


def test_dimension_five_rge_module_owns_tensor_calculation() -> None:
    path = INTERMEDIATE_DIR / "WilsonRGEConstruction.py"
    source = _source(path)
    _function(path, "run_scalar_only_wilson_rge")
    assert "calculate_complete_wilson_tensor_rge" in source
    assert "ScalarOnlyRGEContext" in source


def test_production_backend_uses_physical_intermediate_interfaces() -> None:
    backend = _source(BACKEND_PATH)

    assert "from RGE.running.eft1" not in backend
    assert "LegacyEFT1Compatibility" not in backend

    for public_name in (
        "run_rgbeta_t3_scalar_only",
        "run_scalar_only_wilson_rge",
        "export_full_flavor_wilson_boundary",
        "build_direct_weinberg_running",
        "export_direct_weinberg_insertion",
        "resume_scalar_threshold_with_running",
    ):
        assert public_name in backend


def test_historical_output_contract_remains_serialized_compatibility_only() -> None:
    backend = _source(BACKEND_PATH)

    for key in (
        "EFT1RenormalisableRGEStatus",
        "EFT1WilsonRGEStatus",
        "EFT1FlavorSeedStatus",
        "EFT1FullFlavorBridgeStatus",
    ):
        assert key in backend

    for filename in (
        "eft1_rgbeta_rge.json",
        "eft1_wilson_rge.json",
        "eft1_wilson_flavor_seed.json",
        "eft1_wilson_flavor_at_S_threshold.json",
    ):
        assert filename in backend

# General eft1 integration

"""Offline UV-to-scalar-EFT state and general RGBeta coverage checks.

Synthetic coefficients test interfaces; they do not certify physical matching.
"""
import numpy as np
import pytest
from Numerical.State import SMNumericalState, T3Representation, T3UVState
from Numerical.Pipeline import build_intermediate_scalar_boundary
from Numerical.State import (
    pack_intermediate_scalar_state, unpack_intermediate_scalar_state,
)
from Numerical.running import (
    evaluate_intermediate_scalar_rgbeta_payload,
)


def sample():
    rep = T3Representation(1, 3, 2, -2)
    zeros = np.zeros((3, 3), complex)
    sm = SMNumericalState(.36, .65, 1.17, .13, zeros, zeros, zeros)
    return T3UVState(
        mu_gev=1e6, representation=rep, sm=sm, y1=zeros, y2=zeros,
        MF=np.eye(3) * 1e5, mS1Sq=1e6, mS2Sq=2e6,
        lambdaS1=.1, lambdaS2=.2, lambdaH1=.03, lambdaH2=.04,
        lambda12=.05, lambdaT3=.01+.02j, lambdaH2Adj=.01,
        lambdaS2Adj=.02,
        general_couplings={
            'lambdaT3GeneralQ000004I1': .12+.3j,
            'muT3GeneralS2Sq': 500+100j,
        },
    )


def test_projection_preserves_bilinear_and_quartic():
    uv = sample().validated()
    eft = build_intermediate_scalar_boundary(uv)
    assert eft.general_couplings['muT3GeneralS2Sq'] == 500+100j
    vector, layout = pack_intermediate_scalar_state(eft)
    reconstructed = unpack_intermediate_scalar_state(vector, layout)
    assert reconstructed.general_couplings == eft.general_couplings
    assert len(vector) > 0 and 'y1' not in layout.names


def test_stage_and_complete_coverage():
    eft = build_intermediate_scalar_boundary(sample())
    _, layout = pack_intermediate_scalar_state(eft)
    rep = eft.representation
    metadata = {
        'SharedScalar': False, 'dS1': rep.d_s1, 'dS2': rep.d_s2,
        'dF': rep.d_f, 'alpha': rep.alpha,
        # The current general EFT1 evaluator validates this model identity.
        'GeneralScalarModel': 'A_-2',
        'IntegratedField': 'F', 'ActiveBSMFields': ['S1', 'S2'],
        'GeneralScalarStage': 'EFT1',
        'ReportBetaConvention':
            '16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g',
    }
    payload = {
        'status': 'SuccessCandidateMassBeta',
        'format': 'general-t3-quadratic-rgbeta-experimental-v1',
        'metadata': metadata,
        'report_betas': {name: '0' for name in layout.names},
    }
    result = evaluate_intermediate_scalar_rgbeta_payload(payload, eft)
    assert result['muT3GeneralS2Sq'] == 0
    payload['report_betas'].pop('muT3GeneralS2Sq')
    with pytest.raises(ValueError, match='missing'):
        evaluate_intermediate_scalar_rgbeta_payload(payload, eft)
    payload['metadata']['GeneralScalarStage'] = 'UV'
    with pytest.raises(ValueError, match='stage'):
        evaluate_intermediate_scalar_rgbeta_payload(payload, eft)

# General t3 intermediate eft running

"""Stage 34 offline contracts. Live RGBeta/production EFT1 are run on Windows."""

from dataclasses import dataclass, field
import json
from pathlib import Path
from hashlib import sha256
from types import SimpleNamespace
import sys
import types

import numpy as np
import pytest

from validation.rge.background import IntermediateEFTRunning as stage


@dataclass
class DummyRep:
    d_s1: int = 1
    d_s2: int = 3
    d_f: int = 2
    alpha: int = 0
    shared_scalar: bool = False


@dataclass
class DummySM:
    gY: float = 0.37
    g2: float = 0.60
    g3: float = 0.89
    lambdaH: float = 0.28


@dataclass
class DummyState:
    mu_gev: float = 1e5
    representation: DummyRep = field(default_factory=DummyRep)
    sm: DummySM = field(default_factory=DummySM)
    mS1Sq: float = 1.4e6
    mS2Sq: float = 1.1e6
    lambdaS1: float = 0.1
    lambdaS2: float = 0.12
    lambdaH1: float = 0.02
    lambdaH2: float = 0.03
    lambda12: float = 0.01
    lambdaT3: complex = 0.1+0j
    lambdaHHdagS2S2: complex | None = None

    def validated(self):
        return self


def _beta(keys=('gY', 'g2')):
    return {
        'format': stage.BETA_FORMAT,
        'status': 'Success',
        'physical_coupling_mapping_certified': False,
        'new_stage29_quartics_integrated': False,
        'metadata': {'SharedScalar': False, 'dS1': 1, 'dS2': 3,
                     'dF': 2, 'alpha': 0, 'IntegratedField': 'F',
                     'ActiveBSMFields': ['S1', 'S2'],
                     'ReportBetaConvention':
                     '16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g'},
        'report_betas': {k: '1' for k in keys},
        'beta_symbols': list(keys),
    }


def _stub_numerical(monkeypatch, *, lambda_error=False):
    vecmod = types.ModuleType('Numerical.State')
    vecmod.pack_intermediate_scalar_state = lambda state: (np.array([0.4, 0.5]), SimpleNamespace(names=('gY', 'g2')))
    evalmod = types.ModuleType('Numerical.running')
    evalmod.EXPECTED_CONVENTION = '16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g'
    monkeypatch.setitem(sys.modules, 'Numerical.State', vecmod)
    monkeypatch.setitem(sys.modules, 'Numerical.running', evalmod)


def test_stage34_inventory_and_scales():
    assert len(stage.MODELS) == 16
    assert set(stage.MODELS) == set(stage.s33.MODELS)
    assert stage.START == 100_000
    assert stage.STOP == 1_000
    assert stage.POINTS == 24
    assert stage.safe_model('A_+0') == 'A_p0'
    assert stage.safe_model('B_-1') == 'B_m1'
    with pytest.raises(ValueError, match='Unknown'):
        stage.safe_model('../A_+0')


def test_complex_scalar_and_matrix_validation():
    assert stage._complex({'real': -0.01, 'imag': 0.02}, 'x') == -.01+.02j
    assert np.all(stage._matrix({'real': np.eye(3).tolist(),
                                 'imag': np.zeros((3,3)).tolist()}, 'm') == np.eye(3))
    for raw in [{'real': 1}, {'real': float('nan'), 'imag': 0},
                {'real': 0, 'imag': float('inf')}]:
        with pytest.raises(ValueError, match='Stage34'):
            stage._complex(raw, 'bad')
    with pytest.raises(ValueError, match='expected finite 3x3'):
        stage._matrix({'real': [[1]], 'imag': [[0]]}, 'bad')
    with pytest.raises(ValueError, match='expected real'):
        stage._scalar(True, 'bad')


def test_beta_inventory_validation_passes(monkeypatch):
    _stub_numerical(monkeypatch)
    assert stage.validate_beta_payload(_beta(), DummyState()) == ('gY', 'g2')


@pytest.mark.parametrize('change', [
    {'status': 'Failed'},
    {'physical_coupling_mapping_certified': True},
    {'new_stage29_quartics_integrated': True},
    {'beta_symbols': ['gY']},
    {'report_betas': {'gY': '1'}},
])
def test_beta_inventory_rejects_inconsistent_payload(monkeypatch, change):
    _stub_numerical(monkeypatch)
    with pytest.raises(ValueError, match='Stage34'):
        stage.validate_beta_payload(dict(_beta(), **change), DummyState())


def test_bad_eft_beta_convention_and_representation(monkeypatch):
    _stub_numerical(monkeypatch)
    for key, value in [('alpha', -2), ('ReportBetaConvention', 'wrong'),
                       ('ActiveBSMFields', ['S1', 'S2', 'F'])]:
        obj = _beta()
        obj['metadata'][key] = value
        with pytest.raises(ValueError, match='metadata mismatch'):
            stage.validate_beta_payload(obj, DummyState())


def test_unresolved_beta_is_rejected(monkeypatch):
    _stub_numerical(monkeypatch)
    obj = _beta()
    obj['report_betas']['gY'] = 'BetaTerm[gY,1]'
    with pytest.raises(ValueError, match='beta symbol inventory mismatch'):
        stage.validate_beta_payload(obj, DummyState())


def test_boundary_hash_provenance_fail_closed(tmp_path, monkeypatch):
    # Use a deliberately fake but internally consistent 16-model summary.
    m='A_+0'; t='A_p0'
    uv=(tmp_path/'stage30_A_p0_coupled_uv_running.json'); uv.write_text('uv')
    us=(tmp_path/'stage31_16_model_uv_summary.json'); us.write_text('{}')
    uvsha=stage.sha(uv)
    raw={'format':stage.s33.FORMAT,
         'status':'SuccessRenormalisableFermionThresholdProjection',
         'model':m,'uv_running_replayed_and_trajectory_verified':True,
         'new_quartics_integrated_into_intermediate_eft':False,
         'wilson_coefficient_matching_performed':False,
         'intermediate_eft_running_performed':False,
         'physical_coupling_mapping_certified':False,
         'mu_fermion_threshold_gev':1e5,
         'source_report':'stage30_A_p0_coupled_uv_running.json',
         'source_report_sha256':uvsha,
         'source_summary_sha256':stage.sha(us),
         'heavy_fermion_singular_masses_gev':[1e5,1.1e5,1.2e5],
         'new_quartic_sidecar_at_threshold':{'lambdaT3GeneralQ000211I1':{'real':-.01,'imag':0}},
         'reused_quartics_in_intermediate_state':[],
         'intermediate_scalar_boundary':{'faked':True}}
    (tmp_path/f'stage33_{t}_fermion_threshold_handoff.json').write_text(json.dumps(raw))
    rows={n:{'status':raw['status'], 'report_sha256':uvsha,
             'heavy_fermion_singular_masses_gev':raw['heavy_fermion_singular_masses_gev'],
             'new_sidecar_count':1,'reused_count':0} for n in stage.MODELS}
    ss={'format':'stage33-16-model-fermion-threshold-handoff-v1',
        'status':'Success16RenormalisableThresholdProjections','models_checked':16,
        'physical_coupling_mapping_certified':False,
        'wilson_coefficient_matching_performed':False,'models':rows}
    (tmp_path/'stage33_16_model_fermion_threshold_summary.json').write_text(json.dumps(ss))
    monkeypatch.setattr(stage.s33, '_verify_summary', lambda *args: None)
    monkeypatch.setattr(stage, 'decode_intermediate_state', lambda x: DummyState())
    individual,state,extras,reused,hashes=stage.verify_boundary(m,tmp_path)
    assert len(extras) == 1 and reused == ()
    assert isinstance(state,DummyState)
    assert len(hashes) == 4
    uv.write_text('tampered')
    with pytest.raises(ValueError, match='SHA-256 mismatch'):
        stage.verify_boundary(m,tmp_path)
    uv.write_text('uv')
    raw['source_report'] = '../../untrusted.json'
    (tmp_path/f'stage33_{t}_fermion_threshold_handoff.json').write_text(json.dumps(raw))
    with pytest.raises(ValueError, match='source UV report path'):
        stage.verify_boundary(m,tmp_path)


def test_running_uses_native_intermediate_runner(monkeypatch,tmp_path):
    _stub_numerical(monkeypatch)
    state=DummyState()
    extras={'lambdaT3GeneralQ000211I1':{'real':-.01,'imag':0}}
    monkeypatch.setattr(stage, 'verify_boundary', lambda m, f: (
        {'new_quartic_sidecar_at_threshold':extras}, state,extras,(),{'src':'0'*64}))
    report_file=tmp_path/'stage34_A_p0_eft1_full_betas.json'
    report_file.write_text(json.dumps(_beta()))
    calls=[]
    runner=types.ModuleType('Numerical.running')
    class Solved:
        solver_success=True
        nfev=200
        mu_gev=np.geomspace(1e5,1e3,24)
        y=np.array([[.4]*24,[.5]*24])
        initial_vector=np.array([.4,.5])
        final_state=DummyState(mu_gev=1e3)
        def state_at_index(self, i):
            return DummyState(mu_gev=float(self.mu_gev[i]))
    def run(x,payload,mu_final_gev,**opts):
        calls.append((x,payload,mu_final_gev,opts))
        return Solved()
    runner.EXPECTED_CONVENTION = _beta()["metadata"]["ReportBetaConvention"]
    runner.run_intermediate_scalar_segment=run
    monkeypatch.setitem(sys.modules,'Numerical.running',runner)
    mod=types.ModuleType('Numerical.Pipeline')
    mod.scalar_threshold_masses=lambda st:SimpleNamespace(masses_gev=(1100.,1000.))
    monkeypatch.setitem(sys.modules,'Numerical.Pipeline',mod)
    # s33.json_state accepts dataclasses but DummyRep, DummySM must remain simple.
    result=stage.run_model('A_+0',folder=tmp_path)
    assert calls and calls[0][2] == 1e3
    assert result['n_saved_points']==24
    assert result['new_stage29_quartics_evolved_in_eft1'] is False
    assert result['truncated_new_quartic_beta_system'] is True
    assert result['excluded_new_quartic_symbols'] == list(extras)
    assert result['active_wilson_operator_running_performed'] is False
    assert result['solver_nfev']==200
    assert (tmp_path/'stage34_A_p0_intermediate_eft_running.json').exists()


def test_wolfram_exporter_integrity():
    root=Path(__file__).resolve().parents[2]
    src=(root/'validation/native/rgbeta/ExportGeneralEFT1Betas.wl').read_text()
    assert 'RGBeta`BetaTerm[RGBeta`Quartic,1]' in src
    assert 'T3RGBetaBuildEFT1[' in src
    assert 'new_stage29_quartics_integrated' in src
    assert 'Check[Catch' not in src
    assert 'T3RGBetaWriteJSON' in src
    from validation.__main__ import background_commands
    commands=background_commands("eft1", ("A_-4",), root/"output/general_t3_stage22")
    assert "ExportGeneralEFT1Betas.wl" in commands[0][2]
    assert commands[0][3:7] == ("1", "3", "2", "m4")
    assert "validation.rge.background.IntermediateEFTRunning" in commands[1]


def test_summary_rejects_missing_reports(tmp_path):
    with pytest.raises(FileNotFoundError):
        stage.write_summary(folder=tmp_path)

# General two stage running

"""Synthetic UV -> fermion threshold -> scalar EFT ODE regression.

Checks the production state interfaces, not physical RGBeta coefficients.
"""

import numpy as np
import pytest
from Numerical.State import SMNumericalState, T3Representation, T3UVState
from Numerical.State import pack_uv_state
from Numerical.running import run_uv_segment
from Numerical.Pipeline import build_intermediate_scalar_boundary
from Numerical.running import run_intermediate_scalar_segment
from Numerical.State import pack_intermediate_scalar_state

CONVENTION = '16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g'
Q = 'lambdaT3GeneralQ000004I1'
M = 'muT3GeneralS2Sq'


def initial_state():
    ident = np.eye(3, dtype=complex)
    sm = SMNumericalState(
        gY=.35, g2=.64, g3=1.05, lambdaH=.13,
        yu=.3*ident, yd=.02*ident, ye=.01*ident,
    )
    return T3UVState(
        mu_gev=1e7, representation=T3Representation(1, 3, 2, -2),
        sm=sm, y1=.08*ident, y2=.09*ident, MF=1e5*ident,
        mS1Sq=1e6, mS2Sq=2e6,
        lambdaS1=.2, lambdaS2=.3, lambdaH1=.04,
        lambdaH2=.05, lambda12=.06, lambdaT3=.01+.02j,
        lambdaH2Adj=.01, lambdaS2Adj=.01,
        general_couplings={Q: .02+.03j, M: 100+25j},
    ).validated()


def payload(state, stage):
    if stage == 'UV':
        _, layout = pack_uv_state(state)
    else:
        _, layout = pack_intermediate_scalar_state(state)
    betas = {name: f'0*{name}' for name in layout.names}
    betas[Q] = f'0.5*{Q}'
    betas[M] = f'0.25*{M}'
    rep = state.representation
    meta = {
        'SharedScalar': False, 'dS1': rep.d_s1, 'dS2': rep.d_s2,
        'dF': rep.d_f, 'alpha': rep.alpha,
        'ReportBetaConvention': CONVENTION,
        'GeneralScalarStage': stage,
    }
    if stage == 'EFT1':
        meta.update(
            GeneralScalarModel='A_-2',
            IntegratedField='F', ActiveBSMFields=['S1', 'S2'],
        )
    return {
        'format': 'general-t3-quadratic-rgbeta-experimental-v1',
        'status': 'SuccessCandidateMassBeta',
        'metadata': meta, 'report_betas': betas,
    }


def test_general_couplings_survive_uv_eft1_numerical_running():
    uv0 = initial_state()
    uv = run_uv_segment(uv0, payload(uv0, 'UV'), 1e5)
    assert uv.solver_success
    eft0 = build_intermediate_scalar_boundary(uv.final_state)
    assert set(eft0.general_couplings) == {Q, M}
    for name in (Q, M):
        assert eft0.general_couplings[name] == uv.final_state.general_couplings[name]
    eft = run_intermediate_scalar_segment(eft0, payload(eft0, 'EFT1'), 1e3)
    assert eft.solver_success
    final = eft.final_state
    span = np.log(1e3 / 1e7)
    assert np.allclose(
        final.general_couplings[Q],
        uv0.general_couplings[Q] * np.exp(.5*span/(16*np.pi**2)),
        rtol=1e-7,
    )
    assert np.allclose(
        final.general_couplings[M],
        uv0.general_couplings[M] * np.exp(.25*span/(16*np.pi**2)),
        rtol=1e-7,
    )
    assert np.allclose(final.sm.yu, uv0.sm.yu)
    assert np.allclose(final.mS1Sq, uv0.mS1Sq)


def test_missing_general_beta_fails_closed():
    uv0 = initial_state()
    bad = payload(uv0, 'UV')
    del bad['report_betas'][Q]
    with pytest.raises(ValueError, match='missing|Missing|mismatch|coverage'):
        run_uv_segment(uv0, bad, 1e5)


def test_wrong_stage_is_rejected():
    uv0 = initial_state()
    wrong = payload(uv0, 'EFT1')
    with pytest.raises(ValueError, match='UV|stage'):
        run_uv_segment(uv0, wrong, 1e5)

# Intermediate wilson coupling validation

from validation.rge.one_loop_reference import validate, symbols_in_matrix

def test_unknown_symbol_fails_closed():
    v={'anomalous_dimension_matrix':{'gamma_5_5':'2*λ+x'}}
    result=validate(v,{'ScalarQuarticTerms':[]},{'report_betas':{'lambdaH':'0'}})
    assert result['status']=='NeedsMappingReview'
    assert set(result['unknown_symbol_names'])=={'λ','x'}

def test_preserves_raw_matchete_symbol_and_evidence():
    v={'anomalous_dimension_matrix':{'gamma_5_5':'2*λ'}}
    quartic={'ScalarQuarticTerms':[{'Name':'SM','TermInputForm':'Coupling[λ, {}, 0]*Field[H, Scalar, {}]^4'}]}
    result=validate(v,quartic,{'report_betas':{'lambdaH':'0'}})
    assert result['candidate_mapping']=={'λ':'lambdaH'}
    assert result['status']=='CandidateMappingNeedsNormalizationCheck'
