"""Uv native regression checks."""
from __future__ import annotations

# Rgbeta t3 running

import sys
from pathlib import Path

import sympy as sp

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from RGE.running.rgbeta.RGBetaT3Running import run_rgbeta_t3


MODELS = [
    ("A", 1, 3, 2, 0),
    ("B", 2, 2, 1, -1),
    ("C", 2, 2, 3, -1),
    ("D", 3, 1, 2, -2),
    ("E", 3, 3, 2, 0),
]


def main() -> None:
    required = {
        "gY",
        "g2",
        "g3",
        "yu",
        "yd",
        "ye",
        "y1",
        "y2",
        "MF",
        "mS1Sq",
        "mS2Sq",
        "lambdaH",
        "lambdaS1",
        "lambdaS2",
        "lambdaH1",
        "lambdaH2",
        "lambda12",
        "lambdaT3",
    }

    for label, d_s1, d_s2, d_f, alpha in MODELS:
        result = run_rgbeta_t3(d_s1, d_s2, d_f, alpha)

        missing = required.difference(result.betas)

        print(
            f"T3-{label}: status={result.status}, "
            f"betas={len(result.betas)}, missing={sorted(missing)}"
        )

        if missing:
            raise AssertionError(f"T3-{label} is missing beta functions: {missing}")

    shared = run_rgbeta_t3(2, 2, 1, -1, shared_scalar=True)
    shared_required = {
        "gY", "g2", "g3", "yu", "yd", "ye", "h", "MF",
        "mSSq", "lambdaH", "lambdaS", "lambda3", "lambda4", "lambda5",
    }
    shared_missing = shared_required.difference(shared.betas)
    print(
        f"shared dS=2,dF=1: status={shared.status}, "
        f"betas={len(shared.betas)}, missing={sorted(shared_missing)}"
    )
    if shared_missing:
        raise AssertionError(
            f"Shared-scalar scotogenic model is missing beta functions: {shared_missing}"
        )

    def parse_report_beta(text: str):
        return sp.sympify(
            str(text).replace("^", "**"),
            locals={"gY": sp.Symbol("gY"), "g2": sp.Symbol("g2"), "g3": sp.Symbol("g3")},
        )

    gY, g2, g3 = sp.symbols("gY g2 g3")
    assert sp.simplify(parse_report_beta(shared.report_betas["gY"]) - 7 * gY**3) == 0
    assert sp.simplify(parse_report_beta(shared.report_betas["g2"]) + 3 * g2**3) == 0
    assert sp.simplify(parse_report_beta(shared.report_betas["g3"]) + 7 * g3**3) == 0

    print("RGBeta Python integration smoke test: PASS")

# General t3 coupled uv running

"""Stage31 exact inventory, reuse, projection-contract and ODE regression tests.

Native Wolfram export is tested on the user's RGBeta installation, not mocked
as a successful physical result by this test module.
"""

from copy import deepcopy
import json
import math
from pathlib import Path
import sys
import types

import numpy as np
import pytest

from validation.rge.background.coupled_uv_reference import MODELS as general_t3_coupled_uv_running_MODELS, coupleduv_running_START as START, coupleduv_running_STOP as STOP, coupleduv_running_BETA_CONVENTION as BETA_CONVENTION, COMPLEX_REUSED, inventories, stage29_values, config_path, prepare_state, coupleduv_running_validate_export as validate_export, summarize
from validation.rge.background.coupled_uv_reference import coupleda0uv_running_integrate_vector as integrate_vector

COUNTS = {'A_-2': (5, 0), 'A_-4': (0, 0), 'B_+1': (1, 0),
          'B_-1': (1, 6), 'B_-3': (1, 0), 'C_+1': (1, 0),
          'C_-1': (1, 6), 'C_-3': (1, 0), 'D_+0': (5, 0),
          'D_+2': (0, 0), 'D_-2': (5, 0), 'E_+0': (6, 0),
          'E_+2': (0, 0), 'E_-2': (6, 0), 'E_-4': (0, 0)}
REUSED = tuple(sorted(COMPLEX_REUSED))


def make_registry():
    reps = {'A': (1, 3, 2), 'B': (2, 2, 1), 'C': (2, 2, 3),
            'D': (3, 1, 2), 'E': (3, 3, 2)}
    models = {}
    for model, (n, r) in COUNTS.items():
        cls, alpha = model.split('_')
        symbols = [f'lambdaT3GeneralQ{i:06d}I1' for i in range(n)]
        models[model] = {'model': model, 'dimensions': list(reps[cls]),
                         'alpha': int(alpha),
                         'total_additional_quartics': n+r,
                         'new_rgbeta_symbols': [{'name': x} for x in symbols],
                         'preexisting_rgbeta_symbols': [
                             {'existing_name': s} for s in REUSED[:r]]}
    models['A_+0'] = {'model': 'A_+0', 'dimensions': [1,3,2],
                       'alpha': 0, 'total_additional_quartics': 5,
                       'new_rgbeta_symbols': [{'name': f'lambdaT3GeneralQ{i:06d}I1'} for i in range(5)],
                       'preexisting_rgbeta_symbols': []}
    return {'totals': {'matchete_extra_quartics': 50,
                       'rgbeta_new_vertices': 38,
                       'rgbeta_preexisting_structural': 12},
            'models': models}


def make_s29(model, new, reused):
    values = {}
    for sym in new + reused:
        values[sym] = {'registry_class': 'new' if sym in new else 'reused',
                       'exact': '-1/100', 'float': -0.01}
    return {'status': 'NumericalBoundaryCandidatesOnlyNoRGEIntegration',
            'models_checked': 16, 'slots_checked': 50, 'blocks_checked': 46,
            'benchmark_scale_gev': START,
            'physical_coupling_mapping_certified': False,
            'rge_evolution_performed': False,
            'models': {model: {'rgbeta_quartics': values}}}


def make_export(entry, new, reused, base_names):
    d1,d2,df = entry['dimensions']
    return {'format': 'stage31-multi-model-coupled-uv-rgbeta-betas-v1',
            'status': 'Success', 'model': entry['model'],
            'physical_coupling_mapping_certified': False,
            'metadata': {'SharedScalar': False,
                         'dS1': d1, 'dS2': d2, 'dF': df,
                         'alpha': entry['alpha'],
                         'ReportBetaConvention': BETA_CONVENTION},
            'new_quartic_symbols': list(new),
            'reused_quartic_symbols': list(reused),
            'base_beta_symbols': list(base_names),
            'report_betas': {k: '0' for k in base_names + new}}


def test_inventory_complete_and_disjoint():
    reg = make_registry()
    assert len(general_t3_coupled_uv_running_MODELS) == 15
    counts = [inventories(reg, name) for name in general_t3_coupled_uv_running_MODELS]
    assert sum(len(new) for _, new, _ in counts) == 33
    assert sum(len(reused) for _, _, reused in counts) == 12
    assert sum(e['total_additional_quartics'] for e,_,_ in counts) == 45
    assert sum(not new and not reused for _,new,reused in counts) == 4


@pytest.mark.parametrize('model', general_t3_coupled_uv_running_MODELS)
def test_each_registered_model_inventory_and_config_path(model):
    entry, new, reused = inventories(make_registry(), model)
    assert (len(new), len(reused)) == COUNTS[model]
    path = config_path(entry).name
    assert 'T3_dS1_' in path and path.endswith('.json')
    assert f"alpha_{'m' if entry['alpha'] < 0 else 'p'}{abs(entry['alpha'])}" in path


@pytest.mark.parametrize('model', ['A_-4', 'D_+2', 'E_+2', 'E_-4'])
def test_zero_extra_models_require_real_base_running(model):
    entry, new, reused = inventories(make_registry(),model)
    vals = stage29_values(make_s29(model,new,reused),entry,new,reused)
    assert vals == {} and new == reused == ()
    assert validate_export(make_export(entry,new,reused,('gY','lambdaH')),
                           entry,new,reused,('gY','lambdaH')) == {'gY':'0','lambdaH':'0'}


@pytest.mark.parametrize('model', ['B_-1','C_-1'])
def test_reused_quartics_are_separate_from_one_new_slot(model):
    entry,new,reused = inventories(make_registry(),model)
    values = stage29_values(make_s29(model,new,reused),entry,new,reused)
    assert len(values)==7 and len(new)==1 and len(reused)==6
    assert all(values[k] == -0.01+0j for k in values)
    bases=('gY','lambdaH') + reused
    assert set(validate_export(make_export(entry,new,reused,bases),entry,new,reused,bases)) == set(bases+new)


@pytest.mark.parametrize('mutator,pattern', [
    (lambda x: x['models'].pop('A_-4'), 'model selection'),
    (lambda x: x['totals'].update(rgbeta_new_vertices=37), 'totals'),
    (lambda x: x['models']['B_-1']['new_rgbeta_symbols'].append({'name':'lambdaX'}), 'inventory'),
    (lambda x: x['models']['B_-1']['preexisting_rgbeta_symbols'][0].update(existing_name='lambdaUnknown'), 'inventory'),
])
def test_reject_tampered_registry(mutator,pattern):
    reg=make_registry();mutator(reg)
    with pytest.raises(ValueError,match=pattern): inventories(reg,'A_-4' if pattern=='model selection' else 'B_-1')


def test_reject_bad_stage29_exact_or_certification():
    entry,new,reused=inventories(make_registry(),'E_+0')
    stage=make_s29('E_+0',new,reused)
    stage['models']['E_+0']['rgbeta_quartics'][new[0]]['exact']='some_symbol'
    with pytest.raises(ValueError,match='exactly real'):
        stage29_values(stage,entry,new,reused)
    stage=make_s29('E_+0',new,reused)
    stage['physical_coupling_mapping_certified']=True
    with pytest.raises(ValueError,match='Stage29'):
        stage29_values(stage,entry,new,reused)


@pytest.mark.parametrize('field,change', [
    ('metadata',lambda x: x['metadata'].update(dF=3)),
    ('source',lambda x: x['report_betas'].update(gY='BetaTerm[gY,1]')),
    ('inventory',lambda x: x['new_quartic_symbols'].clear()),
    ('certification',lambda x: x.update(physical_coupling_mapping_certified=True)),
    ('reused',lambda x: x['reused_quartic_symbols'].pop()),
])
def test_reject_corrupt_live_rgbeta_export(field,change):
    entry,new,reused=inventories(make_registry(),'B_-1')
    base=('gY','lambdaH')+reused
    exp=make_export(entry,new,reused,base)
    change(exp)
    with pytest.raises(ValueError,match='Stage31 fail-closed'):
        validate_export(exp,entry,new,reused,base)


def test_both_reused_benchmark_values_are_overwritten_in_memory(monkeypatch):
    import validation.rge.background.coupled_uv_reference as module
    entry,new,reused=inventories(make_registry(),'B_-1')
    original={'representation':{'d_s1':2,'d_s2':2,'d_f':1,'alpha':-1,'shared_scalar':False},
              'base_state':{'mu_gev':START,'ordinary':{
                  name:{'real':0.0,'imag':0.0} for name in reused}}}
    values={name:complex(-0.015,0) for name in reused}
    captured=[]
    fake_scan=types.ModuleType('Numerical.optimisation.ScanConfig')
    fake_vector=types.ModuleType('Numerical.State')
    def make_state(ns,params):
        captured.append(ns.raw)
        return types.SimpleNamespace(mu_gev=START,validated=lambda:types.SimpleNamespace(mu_gev=START))
    fake_scan.build_uv_state_from_config=make_state
    fake_vector.pack_uv_state=lambda st: (np.array([0.]),types.SimpleNamespace(names=reused))
    monkeypatch.setitem(sys.modules,'Numerical',types.ModuleType('Numerical'))
    monkeypatch.setitem(sys.modules,'Numerical.optimisation',types.ModuleType('Numerical.optimisation'))
    monkeypatch.setitem(sys.modules,'Numerical.optimisation.ScanConfig',fake_scan)
    monkeypatch.setitem(sys.modules,'Numerical.State',fake_vector)
    module.prepare_state(original,entry,reused,values)
    assert captured[0]['base_state']['ordinary'][reused[0]]=={'real':-0.015,'imag':0.0}
    assert original['base_state']['ordinary'][reused[0]]=={'real':0.0,'imag':0.0}


def test_backward_integrator_for_zero_and_six_new_complex_slots():
    for n in (0,6):
        vec=np.array([0.35,0.5] + [-0.01,0.0]*n)
        solution=integrate_vector(vec,lambda t,y:0.18*y,n_points=8)
        assert solution.success
        np.testing.assert_allclose(solution.y[:,-1],vec*(STOP/START)**0.18,rtol=1e-8,atol=1e-10)


def test_wolfram_export_uses_projected_native_quartic_betas_without_headless_check():
    path=Path(__file__).resolve().parents[2]/'validation/native/rgbeta/ExportGeneralUVBetas.wl'
    s=path.read_text(encoding='utf-8')
    assert s.index('Needs["RGBeta`"]') < s.index('T3S31Export[] :=')
    assert 'BetaTerm[Quartic,1]' in s
    assert 'projectedBase=Association@Table' in s
    assert 'T3RGBetaOneLoopBetas[]' in s
    assert 'Check[Catch[T3S31Export[]' not in s
    assert 'T3GeneralQuarticReusedCount' in s


def test_native_background_dispatch_targets_all_16_without_fake_completion():
    from validation.__main__ import background_commands
    from common.T3Model import ALL_MODELS
    commands = background_commands("uv", tuple(ALL_MODELS), Path("output/general_t3_stage22"), summary=True)
    assert len(commands) == 33
    assert sum("ExportGeneralUVBetas.wl" in c[2] for c in commands if c[0] == "wolframscript") == 16
    assert any("CoupledA0UVRunning" in c for c in commands)
    assert commands[-1][-3] == "--summary"
    with pytest.raises(ValueError, match="all 16"):
        background_commands("uv", ("A_-4",), Path("output"), summary=True)


def test_summary_fails_closed_without_saved_results(tmp_path,monkeypatch):
    from validation.rge.background import coupled_uv_reference as module
    reg=make_registry()
    fake_registry=tmp_path/'registry.json'
    fake_registry.write_text(json.dumps(reg),encoding='utf-8')
    monkeypatch.setattr(module,'coupleduv_running_REGISTRY',fake_registry)
    with pytest.raises(ValueError, match='Missing input'):
        summarize(folder=tmp_path)


def test_stage30_user_uploaded_beta_export_matches_input_convention_if_available():
    # Optional local fixture; tests cannot substitute for live native RGBeta.
    path=Path('/mnt/data/stage30_A_p0_full_uv_betas.json')
    if not path.is_file(): pytest.skip('No user-provided Stage30 native beta export')
    d=json.loads(path.read_text(encoding='utf-8'))
    assert d['status']=='Success'
    assert len(d['new_quartic_symbols'])==5
    assert len(d['base_beta_symbols'])==20
    assert d['metadata']['ReportBetaConvention']==BETA_CONVENTION


def test_wolfram_registry_empty_symbol_lists_preserved():
    """Wolfram Lookup[{},key] yields Missing, not the expected empty list.

    Class A_-2 has five new couplings but no reused couplings; A_-4 has
    neither. Both symbol lists must be mapped record-by-record.
    """
    path = Path(__file__).resolve().parents[2] / 'validation/native/rgbeta/ExportGeneralUVBetas.wl'
    source = path.read_text(encoding='utf-8')
    assert 'newRows=Lookup[entry,"new_rgbeta_symbols",Missing["new_rgbeta_symbols"]]' in source
    assert 'reusedRows=Lookup[entry,"preexisting_rgbeta_symbols",Missing["preexisting_rgbeta_symbols"]]' in source
    assert 'names=(Lookup[#,"name",Missing["name"]]& /@ newRows)' in source
    assert 'reused=(Lookup[#,"existing_name",Missing["existing_name"]]& /@ reusedRows)' in source
    assert '!ListQ[newRows]||!ListQ[reusedRows]' in source
    assert '!AllTrue[Join[newRows,reusedRows],AssociationQ]' in source
    assert '!AllTrue[Join[names,reused],StringQ]' in source
    assert 'Lookup[Lookup[entry,"new_rgbeta_symbols",{}],"name"]' not in source
    assert 'Lookup[Lookup[entry,"preexisting_rgbeta_symbols",{}],"existing_name"]' not in source


def test_stage31_empty_inventory_models_are_in_real_registry():
    """Read the actual project registry when present; no mock of Wolfram runs."""
    source = Path(__file__).resolve().parents[2] / 'RGE/running/rgbeta/QuarticRegistry.json'
    if not source.exists():
        pytest.skip('Current repository registry is not available in this test tree')
    models = json.loads(source.read_text(encoding='utf-8'))['models']
    for name in ('A_-2', 'A_-4', 'D_+2', 'E_-4'):
        assert models[name]['preexisting_rgbeta_symbols'] == []
    for name in ('A_-4', 'D_+2', 'E_-4'):
        assert models[name]['new_rgbeta_symbols'] == []

# Uv validation consolidation

"""Regression checks for consolidated UV diagnostics (not native certification)."""
from pathlib import Path
import subprocess
import sys

import pytest

from validation.lagrangian import UVScalarValidation as scalar
from validation.lagrangian import UVNativeValidation as native
from validation.lagrangian import YukawaValidation as yukawa

ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize("check", [
    scalar.closure_self_test, scalar.evidence_self_test, scalar.exact_self_test,
    native.cg_self_test, native.triplet_self_test, native.symbolic_self_test,
    native.dirac_mass_self_test,
    yukawa.ward_self_test, yukawa.normalization_self_test,
    yukawa.action_self_test, yukawa.spinor_self_test,
], ids=lambda f: f.__module__.split(".")[-1] + "." + f.__name__)
def test_retained_validation_self_tests(check):
    check()


@pytest.mark.parametrize("module,mode", [
    ("UVScalarValidation", "closure"), ("UVScalarValidation", "exact"),
    ("UVNativeValidation", "cg"), ("UVNativeValidation", "dirac-mass"),
    ("YukawaValidation", "ward"), ("YukawaValidation", "normalization"),
])
def test_validation_cli_dispatch(module, mode):
    command = [sys.executable, str(ROOT / "validation" / "lagrangian" / (module + ".py")),
               mode, "--help"]
    result = subprocess.run(command, cwd=ROOT, text=True, capture_output=True, timeout=60)
    assert result.returncode == 0, result.stderr
    assert "--self-test" in result.stdout
    assert "--all" in result.stdout


def test_current_native_registry_does_not_need_retired_report(tmp_path):
    expected = "eps[SU2L[fund], t3ry2, t3ry3]"
    probe = {
        "extra_registration_source": "T3RGBetaAddGeneralFermionYukawas",
        "registered_yukawas_before": 5, "registered_yukawas_after": 6,
        "native_extra_same_invariant_as_baseline": True,
        "rgbeta_native_ward_invoked": False,
    }
    checked = [{"invariant_inputform": expected}, {"invariant_inputform": expected}]
    yukawa.verify_action_registry(tmp_path, probe, checked)
    for field, value in [
        ("registered_yukawas_after", 5),
        ("native_extra_same_invariant_as_baseline", False),
        ("rgbeta_native_ward_invoked", True),
    ]:
        with pytest.raises(yukawa.BridgeError):
            yukawa.verify_action_registry(tmp_path, dict(probe, **{field: value}), checked)
    with pytest.raises(yukawa.BridgeError):
        yukawa.verify_action_registry(tmp_path, probe,
                                      [checked[0], {"invariant_inputform": "wrong"}])
    # A legacy prefactor-only file cannot satisfy the registry check alone.
    with pytest.raises(yukawa.BridgeError, match="Missing prior native evidence"):
        yukawa.verify_action_registry(tmp_path, {}, checked)


def test_native_modes_keep_package_initialization_before_symbol_use():
    lag = ROOT / "validation" / "lagrangian"
    uv = (lag / "NativeUVValidation.wl").read_text(encoding="utf-8")
    rg = (lag / "NativeRGBetaValidation.wl").read_text(encoding="utf-8")
    assert uv.count('Needs["Matchete`"]') == 1
    assert uv.index('Needs["Matchete`"]') < uv.index("GetCGTensor[name]")
    for mode in ("cg", "extra-cg", "z2", "spinor"):
        assert f'If[$T3DiagnosticMode==="{mode}",' in uv
    assert uv.count("T3DiagnosticCG[name_Symbol") == 1
    assert rg.count('Needs["RGBeta`"]') == 1
    assert rg.index('Needs["RGBeta`"]') < rg.index("NOne[sym_Symbol")
    for mode in ("normalization", "triplet", "dirac-mass"):
        assert f'If[$T3DiagnosticMode==="{mode}",' in rg
    assert "T3RGBetaAddGeneralFermionYukawas[d1,d2,df,yF]" in rg
    assert "AddYukawa[extra" not in rg
