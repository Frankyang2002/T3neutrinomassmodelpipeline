"""Dispatch regression checks."""
from __future__ import annotations

# Pipeline numerical default

import json
from pathlib import Path

from Reports.NumericalResults import (
    PIPELINE_NUMERICAL_CONFIG_KIND,
    is_pipeline_numerical_results_config,
)


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = (
    PROJECT_ROOT / "configs" / "defaults" / "t3_numerical_default_B_alpha_m1.json"
)


def test_default_config_uses_pipeline_numerical_schema() -> None:
    payload = json.loads(DEFAULT_CONFIG.read_text(encoding="utf-8"))

    assert payload["kind"] == PIPELINE_NUMERICAL_CONFIG_KIND
    assert payload["representation"] == {
        "d_s1": 2,
        "d_s2": 2,
        "d_f": 1,
        "alpha": -1,
        "shared_scalar": False,
    }
    assert payload["base_state"]["mu_gev"] == 1.0e7
    assert payload["scales"]["mu_fermion_threshold_gev"] == 1.0e5
    assert payload["scales"]["mu_scalar_threshold_gev"] == 1.0e3
    assert payload["scales"]["mu_low_gev"] == 1.0e2
    assert payload["numerical"]["n_scale_points"] >= 2


def test_default_config_is_detected_as_integrated_results_config() -> None:
    assert is_pipeline_numerical_results_config(DEFAULT_CONFIG)


def test_legacy_or_unrelated_json_is_not_detected(tmp_path: Path) -> None:
    path = tmp_path / "legacy.json"
    path.write_text(
        json.dumps({"mu_initial_gev": 1.0e5}),
        encoding="utf-8",
    )

    assert not is_pipeline_numerical_results_config(path)


def test_default_config_enables_automatic_sobol_benchmark_search() -> None:
    payload = json.loads(DEFAULT_CONFIG.read_text(encoding="utf-8"))
    search = payload["benchmark_search"]

    assert search["enabled"] is True
    assert search["method"] == "sobol"
    assert search["use_current_model_representation"] is True
    assert search["n_points"] == 256
    assert search["target_chi2"] == 10.0
    assert search["oscillation_target"].endswith(
        "nufit_6_1_ic24_no.json"
    )
    local = search["local_refinement"]
    assert local["enabled"] is True
    assert local["seed_count"] == 5
    assert local["active_counts"] == [5, 8, 12]
    assert local["max_nfev"] == [30, 40, 60]


def test_default_config_enables_controlled_sensitivity_scan() -> None:
    payload = json.loads(DEFAULT_CONFIG.read_text(encoding="utf-8"))
    sensitivity = payload["sensitivity"]

    assert sensitivity["enabled"] is True
    assert sensitivity["gamma_min"] == 0.95
    assert sensitivity["gamma_max"] == 1.05
    assert sensitivity["n_points"] == 11
    assert sensitivity["oscillation_target"].endswith(
        "nufit_6_1_ic24_no.json"
    )

# Pipeline general symbolic dispatch

"""Offline pipeline routing tests; no Matchete, RGBeta or physical matching."""

import argparse
import ast
from pathlib import Path
from types import SimpleNamespace, ModuleType
import sys

SOURCE = Path(__file__).resolve().parents[2] / 'pipeline.py'


def funcs():
    tree = ast.parse(SOURCE.read_text(encoding='utf8'))
    chosen = [node for node in tree.body if isinstance(node, ast.FunctionDef)
              and node.name in {'_use_general_symbolic', '_run_general_symbolic'}]
    code = compile(ast.Module(body=chosen, type_ignores=[]), str(SOURCE), 'exec')
    ns = {'argparse': argparse}
    exec(code, ns)
    return ns


def args(**updates):
    values = dict(
        general_symbolic=False, restricted_production=False,
        reports_only=False, hypercharge_comparison=True,
        numerical=None, full=False, dims=None, force=False,
        reset_numerical_configs=False, study=None,
        threshold=None, threshold_scale=None, debug_reports=False,
    )
    values.update(updates)
    return argparse.Namespace(**values)


def test_16_model_default_routes_general():
    assert funcs()['_use_general_symbolic'](args(), argparse.ArgumentParser())


def test_explicit_legacy_preserved():
    assert not funcs()['_use_general_symbolic'](
        args(restricted_production=True), argparse.ArgumentParser())


def test_numerical_uses_legacy():
    assert not funcs()['_use_general_symbolic'](
        args(numerical=Path('benchmark.json')), argparse.ArgumentParser())


def test_reports_only_routes_general():
    assert funcs()['_use_general_symbolic'](
        args(reports_only=True), argparse.ArgumentParser())


def test_bad_combination_fails():
    try:
        funcs()['_use_general_symbolic'](
            args(general_symbolic=True, restricted_production=True),
            argparse.ArgumentParser())
    except SystemExit as exc:
        assert exc.code == 2
    else:
        raise AssertionError('Conflicting modes were accepted')


def test_delegation_uses_same_study_name(monkeypatch):
    # The real pipeline delegates to both symbolic generation and PDF rendering.
    # Mock BOTH dependencies: the old test intercepted only the symbolic stage
    # and incorrectly invoked a real adapter with an incomplete fake module.
    symbolic = ModuleType('Lagrangian.model.SymbolicStudy')
    reports = ModuleType('Reports.GeneralSymbolicAdapter')
    calls = []
    symbolic.main = lambda argv: calls.append(('symbolic', argv)) or 0
    reports.render = lambda *, study: calls.append(('render', study)) or []
    monkeypatch.setitem(sys.modules, symbolic.__name__, symbolic)
    monkeypatch.setitem(sys.modules, reports.__name__, reports)
    ns = funcs()
    ns['_run_general_symbolic'].__globals__['__builtins__'] = __builtins__
    assert ns['_run_general_symbolic'](
        args(study='my_study', reports_only=True)) == 0
    assert calls == [
        ('symbolic', ['--study', 'my_study', '--reports-only']),
        ('render', 'my_study'),
    ]

# Pipeline numerical output roots

"""Prevent recurrence of the Numerical/output vs repository/output mistake."""
from pathlib import Path
from types import SimpleNamespace

from Reports import NumericalResults as pipeline


def test_repo_output_roots():
    repository = Path(__file__).resolve().parents[2]
    assert pipeline.PROJECT_ROOT.resolve() == repository.resolve()
    assert pipeline.RAW_OUTPUT_ROOT.resolve() == (repository / "output").resolve()
    assert pipeline.REPORT_OUTPUT_ROOT.resolve() == (repository / "Reports" / "output").resolve()


def test_report_figures_mirror_raw_tree():
    case = pipeline.RAW_OUTPUT_ROOT / "full" / "comparison" / "scenario" / "model" / "run"
    expected = pipeline.REPORT_OUTPUT_ROOT / "full" / "comparison" / "scenario" / "model" / "run" / "figures"
    assert pipeline._report_figure_dir(SimpleNamespace(output_dir=case)) == expected

# Run general t3 observable

"""Unit tests for the all-16 orchestration's interface and serialization.

Run: python -X utf8 -m unittest discover -s tests -p test_run_general_t3_observable.py
These tests do not claim to validate RGBeta, Matchete or the physical coupling map.
"""
import argparse
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from validation.matching import ReferenceContracts as m


class GeneralObservableHelperTests(unittest.TestCase):
    def test_model_catalogue_and_mixed_exceptions(self):
        self.assertEqual(len(m.rungeneralt3observable__MODELS), 16)
        self.assertEqual(set(m.rungeneralt3observable__MIXED), {"B_-1", "C_-1"})
        self.assertEqual(m.select_models(argparse.Namespace(model=None,
                              models="A_-2,B_-1,A_-2", all=False)), ("A_-2", "B_-1"))
        self.assertEqual(m.select_models(argparse.Namespace(model=None,
                              models=None, all=True)), tuple(m.rungeneralt3observable__MODELS))

    def test_component_csv_flatten_and_complex_encoding(self):
        arr = np.array([[1+2j, 0, 0], [0, 3, 0], [0, 0, 4]], dtype=complex)
        vals = list(m.flatten_parameter("MF", m.encode(arr)))
        self.assertEqual(len(vals), 9)
        self.assertEqual(vals[0], ("MF[1][1]", 1., 2.))

    def test_flatten_entries(self):
        rows = list(m.flatten_parameter("y", [[{"real": 1.0, "imag": 2.0}, 0], [0, 3]]))
        self.assertEqual(rows, [("y[1][1]", 1.0, 2.0),
                                ("y[1][2]", 0.0, 0.0),
                                ("y[2][1]", 0.0, 0.0),
                                ("y[2][2]", 3.0, 0.0)])

    def test_per_model_override_precedence(self):
        with tempfile.TemporaryDirectory() as temp:
            p = Path(temp) / "values.json"
            p.write_text(json.dumps({"shared": {"g3": 0.75, "y1": 1},
                "models": {"B_+1": {"g3": 0.76}}}), encoding="utf-8")
            self.assertEqual(m.user_overrides(p, "B_+1"), {"g3": 0.76, "y1": 1})
            self.assertEqual(m.user_overrides(p, "A_-2"), {"g3": 0.75, "y1": 1})

    def test_hierarchy_checks_running_not_initial_masses(self):
        class UV: pass
        class EFT: pass
        uv, eft = UV(), EFT()
        uv.MF = np.diag([1.5e5, 1.8e5, 2e5])
        eft.mS1Sq, eft.mS2Sq = (1300.0)**2, (1500.0)**2
        d = m.hierarchy_diagnostics(uv, eft, 1e5, 1e3)
        self.assertTrue(d["all_fermion_masses_above_mu_F"])
        self.assertTrue(d["all_unsplit_scalar_masses_above_mu_S"])
        uv.MF = np.diag([9e4, 1.8e5, 2e5])
        self.assertFalse(m.hierarchy_diagnostics(uv, eft, 1e5, 1e3)["all_fermion_masses_above_mu_F"])

    def test_json_record_preserves_explicit_false_certificates(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "status.json"
            m.json_save(path, {"model": "B_+1", "C5": m.encode(np.eye(3)*1j),
                "physical_matching_certified": False})
            result = m.json_load(path)
            self.assertIs(result["physical_matching_certified"], False)
            self.assertEqual(result["C5"][1][1], {"real": 0., "imag": 1.})

# Standalone solve

import json
import numpy as np
import pytest
from solve import main


def test_demo_and_replay(tmp_path):
    out = tmp_path/'first'
    main(['--demo','B_-1','--out',str(out)])
    folder = out/'B_-1'
    meta = json.loads((folder/'manifest.json').read_text())
    assert meta['normalization_and_status']['synthetic_fixture']
    assert meta['executed_stages'] == ['joint_scalar_bubble','SMEFT_running','observables']
    assert meta['observables']['scale_gev'] == 91.1876
    with np.load(folder/'C5_smeft_low.npz') as data:
        left = np.linalg.svd(data['ye'])[0][:,::-1]
        rotated = left.T @ data['m_nu_GeV'] @ left
        np.testing.assert_allclose(rotated, data['m_nu_charged_basis_GeV'], rtol=1e-12, atol=1e-29)
        np.testing.assert_allclose((data['pmns_abs']**2).sum(axis=0), 1., atol=1e-12, rtol=0)
    inputs = folder/'inputs'
    args = ['--wilson',str(inputs/'wilson.json'),'--background',str(inputs/'background.json')]
    replay = tmp_path/'second'
    main(args+['--out',str(replay)])
    assert (replay/'summary.json').read_bytes() == (out/'summary.json').read_bytes()
    with pytest.raises(SystemExit):
        main(args+['--out',str(replay)])
    background = inputs/'background.json'
    raw = json.loads(background.read_text())
    raw['matched_seed_id'] = 'other'
    background.write_text(json.dumps(raw))
    with pytest.raises(ValueError, match='matched_seed_id'):
        main(args+['--out',str(tmp_path/'rejected')])
    assert not (tmp_path/'rejected').exists()


def test_running_lepton_basis(tmp_path):
    from examples.NumericalDemo import make_fixture
    from Numerical.Pipeline import digest
    w, b = make_fixture('A_-4',tmp_path)
    path = b.parent/'background.npz'
    with np.load(path) as f:
        a = dict(f)
    a['ye'][0,1] = .002j
    a['ye'][1,2] = .003
    np.savez_compressed(path, **a)
    obj = json.loads(b.read_text())
    obj['tensor_npz_sha256'] = digest(path)
    b.write_text(json.dumps(obj))
    main(['--wilson',str(w),'--background',str(b),'--out',str(tmp_path/'out')])
    with np.load(tmp_path/'out/A_-4/C5_smeft_low.npz') as data:
        assert not np.array_equal(data['ye'], a['ye'])
        left = np.linalg.svd(data['ye'])[0][:,::-1]
        rotated = left.T @ data['m_nu_GeV'] @ left
        np.testing.assert_allclose(rotated, data['m_nu_charged_basis_GeV'], rtol=1e-12, atol=1e-29)


def test_uv_replay_and_threshold_order(tmp_path):
    output = tmp_path/'first'
    main(['--uv-demo','E_-2','--out',str(output),'--compare'])
    folder = output/'E_-2'
    meta = json.loads((folder/'manifest.json').read_text())
    stages = meta['executed_stages']
    assert stages[:4] == ['UV_one_loop_running','Dirac_tree_at_MF',
                           'T3_hard_LLHH_at_MF','dynamic_scalar_EFT1_running']
    assert stages[4:] == ['joint_scalar_bubble','SMEFT_running','observables']
    final = tmp_path/'replay'
    src = folder/'inputs'
    main(['--wilson',str(src/'wilson.json'),'--background',str(src/'background.json'),
          '--out',str(final),'--compare','--summary-only'])
    assert (final/'summary.json').read_bytes()==(output/'summary.json').read_bytes()


def test_portable_app(tmp_path):
    import subprocess
    import sys
    app = tmp_path/'T3.pyz'
    main(['--build-app',str(app)])
    options = ['--uv-demo','A_-4','--compare','--summary-only']
    main(options+['--out',str(tmp_path/'source')])
    subprocess.run([sys.executable,'-I',str(app),*options,'--out','portable'],
                   cwd=tmp_path,check=True)
    for name in ('summary.csv','summary.json'):
        assert (tmp_path/'source'/name).read_bytes()==(tmp_path/'portable'/name).read_bytes()
