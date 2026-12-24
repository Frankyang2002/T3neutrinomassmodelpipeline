"""Structural and synthetic regression checks for the core/study cleanup."""
from pathlib import Path
from tempfile import TemporaryDirectory
import ast
import json
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


class CoreStudyLayoutTests(unittest.TestCase):
    def test_removed_namespaces_and_imports(self):
        removed = {"model", "physics", "t3", "studies"}
        for folder in (*removed, "Reports/studies", "studies/lo_patterns_16",
                       "studies/analysis/comparisons", "studies/analysis/archive_candidates"):
            self.assertFalse((ROOT / folder).exists(), folder)
        for p in ROOT.rglob("*.py"):
            if set(p.relative_to(ROOT).parts) & {"output", "audit", ".git", ".venv", "__pycache__"}:
                continue
            for node in ast.walk(ast.parse(p.read_text(encoding="utf-8-sig"))):
                if isinstance(node, ast.ImportFrom) and node.module and not node.level:
                    self.assertNotIn(node.module.split(".")[0], removed, p)
                elif isinstance(node, ast.Import):
                    for alias in node.names:
                        self.assertNotIn(alias.name.split(".")[0], removed, p)

    def test_merged_observable_stage(self):
        from Numerical.observables.Neutrinos import (calculate_neutrino_observables,
            run_neutrino_observables_stage)
        mass = np.diag([1e-12, 8e-12, 5e-11])
        with TemporaryDirectory() as temp:
            root = Path(temp)
            f = root / "mass.json"
            f.write_text(json.dumps({"real": mass.tolist(), "imag": np.zeros((3,3)).tolist()}))
            result = run_neutrino_observables_stage(f, root, ordering="NO")
            ref = calculate_neutrino_observables(mass, ordering="NO")
            np.testing.assert_array_equal(result["MassesEV"], ref.masses_ev)
            self.assertTrue((root / result["NeutrinoObservablesFile"]).is_file())

    def test_extracted_fit_reference(self):
        from validation.matching.conditional.all16_rough_yukawa_fit import load_reference, YUKAWA_SCALE
        from validation.matching.conditional.RunT3GeneralAll16FromReference import reference_with_lambda
        with TemporaryDirectory() as temp:
            base = Path(temp)
            for name, score, passed in (("a", 2, True), ("b", 1, True), ("c", 0, False)):
                folder = base / name / "A_-4"
                folder.mkdir(parents=True)
                (folder / "result.json").write_text(json.dumps({
                    "best": {"chi2": score, "UV_y1": np.eye(3).tolist(), "UV_y2": np.eye(3).tolist()},
                    "verification": {"passed": passed}}))
            best = load_reference("A_-4", [base / x for x in ("a","b","c")])
            self.assertEqual(best["original_chi2"], 1)
            np.testing.assert_array_equal(best["x"], np.tile(np.eye(3).ravel(), 2) / YUKAWA_SCALE)
        cfg = {"base_state": {"ordinary": {"lambdaT3": {"real": 3.0, "imag": 0.0}}}}
        result = reference_with_lambda(cfg, 2.0)
        self.assertEqual(result["base_state"]["ordinary"]["lambdaT3"]["real"], 6.0)
        self.assertEqual(cfg["base_state"]["ordinary"]["lambdaT3"]["real"], 3.0)

    def test_relocated_direct_uv_model_inventory(self):
        from validation.direct_one_loop.RunT3DirectOneLoop import ROOT as runner_root, models
        from validation.direct_one_loop.BuildT3DirectOneLoopInputs import ROOT as builder_root
        self.assertEqual(runner_root, ROOT)
        self.assertEqual(builder_root, ROOT)
        entries = list(models())
        self.assertEqual(len(entries), 16)
        self.assertEqual(len({short for short, _ in entries}), 16)
        for _, key in entries:
            self.assertTrue((ROOT / 'configs' / 'benchmarks' / 'fitted_reference' / (key + '.json')).is_file())

    def test_retained_pilot_benchmark_interface(self):
        from validation.matching.background.general_batch1_api import read_benchmark, real_yukawas, encode_matrix
        from Numerical.observables.OscillationLikelihood import resolve_oscillation_target_path
        cfg = read_benchmark(ROOT / 'validation' / 'inputs' / 't3_thesis_A4_Dm2_pilot.json')
        for model in ('A_-4', 'D_-2'):
            for matrix, key in zip(real_yukawas(cfg, model), ('y1_UV_times_1e4', 'y2_UV_times_1e4')):
                np.testing.assert_array_equal(matrix, np.asarray(cfg['models'][model][key]) * 1e-4)
                self.assertEqual(encode_matrix(matrix)[0][0], {'real': matrix[0, 0], 'imag': 0.})
        target = resolve_oscillation_target_path(cfg['fitting']['target'], ROOT)
        self.assertEqual(target, ROOT / 'configs' / 'targets' / 'nufit_6_1_ic24_no.json')
        self.assertTrue(target.is_file())
