"""Regression contract for the removal of the parallel research namespace."""
import ast
import json
from pathlib import Path
import unittest

from common import T3Model

ROOT = Path(__file__).resolve().parents[2]


class FormerResearchTests(unittest.TestCase):
    def test_all_old_paths_tracked(self):
        self.assertFalse((ROOT / "research").exists())
        ledger = json.loads((ROOT / "docs/FORMER_RESEARCH_SOURCES.json").read_text())
        old_sources = [p for p in ledger if p.startswith("research/") and
                       Path(p).suffix in {".py", ".wl", ".ps1", ".sh"}]
        self.assertEqual(len(old_sources), 600)
        for old, row in ledger.items():
            with self.subTest(path=old):
                self.assertFalse((ROOT / old).exists())
                self.assertEqual(len(row["sha256"]), 64)
                if row["replacement"]:
                    from tests.test_workflow_layout import assert_current_destination
                    assert_current_destination(row["replacement"])
                    self.assertFalse(row["replacement"].startswith("research/"))

    def test_model_name_registry_and_output_label_roundtrip(self):
        self.assertIs(T3Model.CLASS_DIMS, T3Model.T3_CLASSES)
        for family, dims in T3Model.T3_CLASSES.items():
            for alpha in (-4,-2,-1,0,1,2):
                label = T3Model.model_label(*dims, alpha)
                self.assertEqual(label, f"T3-{family}-{T3Model.encode_alpha(alpha)}")
                self.assertEqual(T3Model.shorten(T3Model.long_name(label)), label)
        with self.assertRaises(ValueError):
            T3Model.model_label(1, 1, 1, -1)

    def test_no_old_python_namespace_imports(self):
        for path in ROOT.rglob("*.py"):
            if {"output", "audit", ".git", ".venv", "__pycache__", ".pytest_cache"}.intersection(path.relative_to(ROOT).parts):
                continue
            for node in ast.walk(ast.parse(path.read_text(encoding="utf-8-sig"))):
                if isinstance(node, ast.ImportFrom) and node.module:
                    self.assertNotEqual(node.module.split(".")[0], "research", path)
                elif isinstance(node, ast.Import):
                    for name in node.names:
                        self.assertNotEqual(name.name.split(".")[0], "research", path)
