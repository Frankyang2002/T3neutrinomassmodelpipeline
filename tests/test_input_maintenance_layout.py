"""Local input ownership and replay regression tests."""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib
import json
import unittest
from unittest.mock import patch

from common.RunRecords import RunRecord
from Numerical import Config
from Numerical.observables.OscillationLikelihood import resolve_oscillation_target_path

ROOT = Path(__file__).resolve().parents[1]


class InputMaintenanceTests(unittest.TestCase):
    def test_source_namespaces_removed(self):
        for path in ("tools", "audit", "benchmarks", "configs/generated_models",
                     "configs/generated_model_sets", "configs/numerical_generated",
                     "configs/thesis_numerics", "configs/general_t3", "configs/numerical_studies"):
            self.assertFalse((ROOT / path).exists(), path)
        self.assertEqual({p.name for p in (ROOT / "configs").iterdir()},
                         {"defaults", "targets", "benchmarks"})
        self.assertTrue((ROOT / "tests/RunTests.ps1").is_file())

    def test_frozen_benchmarks_relocated_with_identical_bytes(self):
        ledger = json.loads((ROOT / "docs/INPUT_MAINTENANCE_RETIREMENTS.json").read_text())
        manifest = json.loads((ROOT / "configs/benchmarks/benchmark_manifest.json").read_text())
        self.assertEqual(len(manifest["models"]), 16)
        for row in manifest["models"]:
            path = ROOT / row["config_path"]
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            self.assertEqual(digest, row["sha256"])
            self.assertEqual(digest, ledger["benchmarks/fitted_reference/" + path.name]["sha256"])

    def test_benchmark_directory_has_only_frozen_inputs(self):
        directory = ROOT / "configs/benchmarks"
        manifest = json.loads((directory / "benchmark_manifest.json").read_text())
        expected = {"README.md", "benchmark_manifest.json"} | {
            Path(row["config_path"]).name for row in manifest["models"]
        }
        self.assertEqual({p.name for p in directory.iterdir()}, expected)
        self.assertEqual(len(expected), 18)
        ledger = json.loads((ROOT / "docs/BENCHMARK_RETIREMENTS.json").read_text())
        for old, row in ledger.items():
            self.assertFalse((ROOT / old).exists(), old)
            replacement = row["replacement"]
            if replacement and Path(old).name not in {"benchmark_manifest.json", "README.md"}:
                self.assertEqual(hashlib.sha256((ROOT / replacement).read_bytes()).hexdigest(),
                                 row["sha256"], replacement)

    def test_legacy_target_resolves_to_same_bytes(self):
        for suffix in ("no", "io"):
            legacy = f"configs/nufit_6_1_ic24_{suffix}.json"
            resolved = resolve_oscillation_target_path(legacy, ROOT)
            self.assertEqual(resolved, ROOT / "configs/targets" / Path(legacy).name)
            self.assertTrue(resolved.is_file())

    def test_generated_cache_reuse_reset_and_replay(self):
        template = ROOT / "configs/defaults/t3_numerical_default_B_alpha_m1.json"
        with TemporaryDirectory() as folder:
            root = Path(folder)
            record = RunRecord("B_-1", -1, 2, 2, 1, 0, {}, root / "run")
            with patch.object(Config, "GENERATED_NUMERICAL_CONFIG_DIR", root / "cache"):
                path = Config.prepare_model_numerical_config(record, template, reset=False)
                payload = json.loads(path.read_text())
                payload["custom_value"] = 123
                path.write_text(json.dumps(payload))
                self.assertEqual(Config.prepare_model_numerical_config(record, template, reset=False), path)
                self.assertEqual(json.loads(path.read_text())["custom_value"], 123)
                Config.prepare_model_numerical_config(record, template, reset=True)
                fixed = json.loads(path.read_text())
                self.assertNotIn("custom_value", fixed)
                replay = Config.write_effective_numerical_config(record, fixed)
                self.assertEqual(replay, record.output_dir / "data/effective_numerical_config.json")
                frozen = json.loads(replay.read_text())
                self.assertFalse(frozen["benchmark_search"]["enabled"])
                self.assertTrue(fixed["benchmark_search"]["enabled"])
                self.assertEqual(frozen["base_state"], fixed["base_state"])
