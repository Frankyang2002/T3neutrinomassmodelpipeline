"""Relocation and consolidation checks, independent of external Wolfram tools."""
import ast
import json
from pathlib import Path
import re
import subprocess
import unittest
from unittest.mock import patch

from tests.test_matching_layout import balanced_wolfram

ROOT = Path(__file__).resolve().parents[1]
LEDGER = json.loads((ROOT / "docs/WORKFLOW_MOVES.json").read_text())
RETIRED = json.loads((ROOT / "docs/STREAMLINE_RETIREMENTS.json").read_text())
CURRENT_MOVES = json.loads((ROOT / "docs/STREAMLINE_MOVES.json").read_text())


def current_destination(path):
    """Follow documented relocation and retirement; never infer a missing file is retired."""
    path = LEDGER["moves"].get(path, path)
    seen = set()
    while path in CURRENT_MOVES or path in RETIRED:
        if path in seen:
            raise ValueError(f"Cyclic workflow ledger at {path}")
        seen.add(path)
        path = CURRENT_MOVES[path] if path in CURRENT_MOVES else RETIRED[path]["replacement"]
        if path is None:
            return None
    return path


def assert_current_destination(path):
    current = current_destination(path)
    if current is None:
        original = LEDGER["moves"].get(path, path)
        assert original in RETIRED and not (ROOT/original).exists(), path
    else:
        assert (ROOT/current).is_file(), (path,current)
    return current

class WorkflowLayoutTests(unittest.TestCase):
    def test_directory_removed(self):
        self.assertFalse((ROOT / "scripts").exists())
        self.assertEqual(len(LEDGER["moves"]), 686)
        self.assertEqual(len(LEDGER["retired"]), 10)
        self.assertEqual(len(set(LEDGER["moves"].values())), 686)
        self.assertFalse(LEDGER["retired"].keys() & LEDGER["moves"].keys())
        for old, new in LEDGER["moves"].items():
            self.assertFalse((ROOT / old).exists(), old)
            assert_current_destination(new)
        for old in LEDGER["retired"]:
            self.assertFalse((ROOT / old).exists(), old)

    def test_python_imports_and_native_syntax(self):
        for rel in LEDGER["moves"].values():
            current = assert_current_destination(rel)
            if current is None:
                continue
            p = ROOT / current
            if p.suffix == ".py":
                for node in ast.walk(ast.parse(p.read_text(encoding="utf-8-sig"))):
                    if isinstance(node, ast.Import):
                        for name in node.names:
                            self.assertNotEqual(name.name.split(".")[0], "scripts", rel)
                    if isinstance(node, ast.ImportFrom) and node.module:
                        self.assertNotEqual(node.module.split(".")[0], "scripts", rel)
            elif p.suffix == ".wl":
                self.assertTrue(balanced_wolfram(p.read_text(encoding="utf-8-sig")), rel)

    def test_new_retirements_and_moves(self):
        self.assertFalse(RETIRED.keys() & CURRENT_MOVES.keys())
        for old, record in RETIRED.items():
            self.assertFalse((ROOT/old).exists(), old)
            self.assertEqual(len(record["sha256"]), 64)
            self.assertTrue(record["reason"])
            if record["replacement"]:
                assert_current_destination(old)
        for old,new in CURRENT_MOVES.items():
            self.assertFalse((ROOT/old).exists(), old)
            assert_current_destination(new)

    def test_current_workflow_index(self):
        for link in re.findall(r'\]\(([^)]+)\)', (ROOT/"docs/WORKFLOW_INDEX.md").read_text()):
            self.assertTrue((ROOT/"docs"/link).is_file(), link)

    def test_common_compiler(self):
        from Numerical.sources.NativeCoefficients import compile_coefficient
        from research.matching.mixed.RunGeneralT3NumericalC5 import compile_coefficient as old
        self.assertIs(compile_coefficient, old)
        self.assertEqual(eval(compile_coefficient("Coupling[MF, {}, 0]^2"), {"__builtins__": {}}, {"MF": 3}), 9)
        with self.assertRaises(ValueError):
            compile_coefficient("__import__(os)")

    def test_native_capture(self):
        from studies.analysis.RunT3ThesisFinalOneBatch import _run_native_captured
        with patch("studies.analysis.RunT3ThesisFinalOneBatch.subprocess.run", return_value=subprocess.CompletedProcess(["native"], 17, b"ok\xff", b"error")) as call:
            result = _run_native_captured(["native"], capture_output=True, timeout=10, check=False)
        self.assertEqual(result.returncode, 17)
        self.assertEqual(result.stdout, "ok\\xff")
        self.assertEqual(result.stderr, "error")
        call.assert_called_once_with(["native"], capture_output=True, timeout=10, check=False)
