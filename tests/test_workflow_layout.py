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
RESEARCH_RETIRED = json.loads((ROOT / "docs/RESEARCH_CLEANUP_RETIREMENTS.json").read_text())
assert not RETIRED.keys() & RESEARCH_RETIRED.keys()
RETIRED.update(RESEARCH_RETIRED)
SUBSYSTEM_RETIRED = json.loads((ROOT / "docs/SUBSYSTEM_RETIREMENTS.json").read_text())
assert not RETIRED.keys() & SUBSYSTEM_RETIRED.keys()
RETIRED.update(SUBSYSTEM_RETIRED)
CURRENT_MOVES = json.loads((ROOT / "docs/STREAMLINE_MOVES.json").read_text())
FORMER_RESEARCH = json.loads((ROOT / "docs/FORMER_RESEARCH_SOURCES.json").read_text())
for old, record in FORMER_RESEARCH.items():
    if record["replacement"] is None:
        assert old not in RETIRED
        RETIRED[old] = record
    else:
        assert old not in CURRENT_MOVES
        CURRENT_MOVES[old] = record["replacement"]

CORE_STUDY = json.loads((ROOT / "docs/CORE_STUDY_RETIREMENTS.json").read_text())
for old, record in CORE_STUDY.items():
    assert old not in RETIRED and old not in CURRENT_MOVES, old
    if record["replacement"] is None:
        RETIRED[old] = record
    else:
        CURRENT_MOVES[old] = record["replacement"]

INPUT_MAINTENANCE = json.loads((ROOT / "docs/INPUT_MAINTENANCE_RETIREMENTS.json").read_text())
for old, record in INPUT_MAINTENANCE.items():
    assert old not in RETIRED and old not in CURRENT_MOVES, old
    if record["replacement"] is None:
        RETIRED[old] = record
    else:
        CURRENT_MOVES[old] = record["replacement"]

VALIDATION_STUDY = json.loads((ROOT / "docs/VALIDATION_STUDY_RETIREMENTS.json").read_text())
for old, row in VALIDATION_STUDY.items():
    assert old not in RETIRED and old not in CURRENT_MOVES, old
    if row["replacement"] is None:
        RETIRED[old] = row
    else:
        CURRENT_MOVES[old] = row["replacement"]


PHYSICS_VALIDATION = json.loads((ROOT / "docs/PHYSICS_VALIDATION_RETIREMENTS.json").read_text())
for old, row in PHYSICS_VALIDATION.items():
    assert old not in RETIRED and old not in CURRENT_MOVES, old
    if row["replacement"] is None:
        RETIRED[old] = row
    else:
        CURRENT_MOVES[old] = row["replacement"]


VALIDATION_FINAL = json.loads((ROOT / "docs/VALIDATION_FINAL_RETIREMENTS.json").read_text())
for old, row in VALIDATION_FINAL.items():
    assert old not in RETIRED and old not in CURRENT_MOVES, old
    if row["replacement"] is None:
        RETIRED[old] = row
    else:
        CURRENT_MOVES[old] = row["replacement"]

VALIDATION_DEEP = json.loads((ROOT / "docs/VALIDATION_DEEP_RETIREMENTS.json").read_text())
for old, row in VALIDATION_DEEP.items():
    assert old not in RETIRED and old not in CURRENT_MOVES, old
    if row["replacement"] is None:
        RETIRED[old] = row
    else:
        CURRENT_MOVES[old] = row["replacement"]


VALIDATION_GENERAL = json.loads((ROOT / "docs/VALIDATION_GENERAL_RETIREMENTS.json").read_text())
for old, row in VALIDATION_GENERAL.items():
    assert old not in RETIRED and old not in CURRENT_MOVES, old
    if row["replacement"] is None:
        RETIRED[old] = row
    else:
        CURRENT_MOVES[old] = row["replacement"]


NATIVE_MATCHING = json.loads((ROOT / "docs/NATIVE_MATCHING_RETIREMENTS.json").read_text())
for old, row in NATIVE_MATCHING.items():
    assert old not in RETIRED and old not in CURRENT_MOVES, old
    if row["replacement"] is None:
        RETIRED[old] = row
    else:
        CURRENT_MOVES[old] = row["replacement"]


BENCHMARK_LAYOUT = json.loads((ROOT / "docs/BENCHMARK_RETIREMENTS.json").read_text())
for old, row in BENCHMARK_LAYOUT.items():
    assert old not in RETIRED and old not in CURRENT_MOVES, old
    if row["replacement"] is None:
        RETIRED[old] = row
    else:
        CURRENT_MOVES[old] = row["replacement"]


LAGRANGIAN_COMPLEXITY = json.loads((ROOT / "docs/LAGRANGIAN_COMPLEXITY_RETIREMENTS.json").read_text())
for old, row in LAGRANGIAN_COMPLEXITY.items():
    assert old not in RETIRED and old not in CURRENT_MOVES, old
    if row["replacement"] is None:
        RETIRED[old] = row
    else:
        CURRENT_MOVES[old] = row["replacement"]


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
        seen = set()
        while original in CURRENT_MOVES:
            assert original not in seen
            seen.add(original)
            original = CURRENT_MOVES[original]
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
        from validation.matching.mixed.RunGeneralT3NumericalC5 import compile_coefficient as old
        self.assertIs(compile_coefficient, old)
        self.assertEqual(eval(compile_coefficient("Coupling[MF, {}, 0]^2"), {"__builtins__": {}}, {"MF": 3}), 9)
        with self.assertRaises(ValueError):
            compile_coefficient("__import__(os)")

    def test_native_capture(self):
        from Lagrangian.matching.Runner import _run_native_captured
        with patch("Lagrangian.matching.Runner.subprocess.run", return_value=subprocess.CompletedProcess(["native"], 17, b"ok\xff", b"error")) as call:
            result = _run_native_captured(["native"], capture_output=True, timeout=10, check=False)
        self.assertEqual(result.returncode, 17)
        self.assertEqual(result.stdout, "ok\\xff")
        self.assertEqual(result.stderr, "error")
        call.assert_called_once_with(["native"], capture_output=True, timeout=10, check=False)

    def test_conditional_reference_kernel_selection_and_flavour(self):
        """Synthetic inputs only: exercise the retained artifact gate and matrix formula."""
        from tempfile import TemporaryDirectory
        from types import SimpleNamespace
        import numpy as np
        import sympy as sp
        from validation.matching.conditional import reference_kernels as kernels

        y1 = np.array([[1,2j,3],[2,0,1j],[3j,1,2]], dtype=complex) * 1e-4
        y2 = np.array([[2j,1,0],[1,3,2],[0,1j,1]], dtype=complex) * 1e-4
        args = dict(MF=[1.,2.,4.], MS1=3., MS2=5., MS=1e3, lambdaT3=0.2, hbar=0.01)
        inputs = SimpleNamespace(y1=y1, y2=y2, as_config=lambda: {"t3":args})
        mf = sp.Symbol('MF')
        expected = (y1.conj() / np.array(args['MF'])) @ y2.conj().T
        expected = expected + expected.T
        with TemporaryDirectory() as tmp:
            with patch.object(kernels, "ROOT", Path(tmp)):
                with self.assertRaisesRegex(ValueError, "neither own hierarchical"):
                    kernels.matching("A_-4")
                path = Path(tmp)/"output/full/hypercharge/T3_A_alpha_m4/data/final_weinberg_coefficient.json"
                path.parent.mkdir(parents=True)
                path.write_text(json.dumps({"status":"Failed"}))
                with self.assertRaisesRegex(ValueError, "not validated"):
                    kernels.matching("A_-4")
                path.write_text(json.dumps({"status":"Success","scheme":"fixed_order_one_loop_MSbar_hierarchical",
                    "renormalized_hard_threshold":{"status":"Success"},
                    "combined":{"ready_for_physical_majorana_numerics":True},
                    "direct_running_contribution":{"manifestly_symmetric_under_pq":True}}))
                with patch("Lagrangian.matching.coefficients.WeinbergCoefficient.load_hierarchical_majorana_c5",
                           return_value={"hard_kernel":1/mf,"running_kernel":sp.Integer(0)}), \
                     patch("Numerical.sources.CoefficientEvaluation.extract_final_c5_inputs", return_value=inputs):
                    obj, selected, kind = kernels.matching("A_-4")
                    self.assertIsInstance(obj, kernels.MatchedKernel)
                    self.assertEqual(selected, path)
                    self.assertEqual(kind, "hierarchical-hard-plus-direct")
                    np.testing.assert_allclose(obj.evaluate(None,None),expected,rtol=1e-15,atol=1e-22)
                path.unlink()
                legacy = Path(tmp)/"output/hypercharge/T3_A_alpha_m4/data/c5_coefficient.txt"
                legacy.parent.mkdir(parents=True)
                legacy.write_text("synthetic")
                with patch("Lagrangian.matching.coefficients.WeinbergCoefficient.parse_matchete_c5", return_value=1/mf), \
                     patch("Lagrangian.matching.coefficients.WeinbergCoefficient.extract_one_generation_loop_kernel", return_value=1/mf), \
                     patch("Numerical.sources.CoefficientEvaluation.extract_final_c5_inputs", return_value=inputs):
                    obj, selected, kind = kernels.matching("A_-4")
                    self.assertIsInstance(obj, kernels.LegacyKernel)
                    self.assertEqual(selected, legacy)
                    self.assertEqual(kind, "legacy-common-scale")
                    np.testing.assert_allclose(obj.evaluate(None,None),expected,rtol=1e-15,atol=1e-22)

    def test_hierarchical_reference_requires_every_readiness_field(self):
        from tempfile import TemporaryDirectory
        from copy import deepcopy
        from validation.matching.conditional.reference_kernels import verify_hierarchical_artifact
        good = {"status":"Success","scheme":"fixed_order_one_loop_MSbar_hierarchical",
                "renormalized_hard_threshold":{"status":"Success"},
                "combined":{"ready_for_physical_majorana_numerics":True},
                "direct_running_contribution":{"manifestly_symmetric_under_pq":True}}
        with TemporaryDirectory() as tmp:
            p = Path(tmp)/"coefficient.json"
            p.write_text(json.dumps(good))
            verify_hierarchical_artifact(p)
            for key in good:
                for bad in (None,False,{},[]):
                    row = deepcopy(good)
                    row[key] = bad
                    p.write_text(json.dumps(row))
                    with self.subTest(key=key,bad=bad), self.assertRaisesRegex(ValueError,"not validated"):
                        verify_hierarchical_artifact(p)


    def test_merged_exact_four_spinor_witness(self):
        from validation.conventions.spinor.spinors import four_spinor_probe
        evidence = ROOT / "validation/conventions/physical_normalisation/parallel_A_spinor/evidence/exact_weyl_algebra.json"
        result = four_spinor_probe()
        self.assertEqual(result, json.loads(evidence.read_text(encoding="utf-8")))
        self.assertFalse(result["physical_source_certified"])

    def test_conditional_d2_rotation_and_frozen_wilson(self):
        import numpy as np
        from validation.matching.self_bilinear.d2_corrected_running import triplet_rotation, corrected_portal
        from validation.rge.workflows.RunT3EFT1LLSSIsolation import _frozen_wilson_beta
        from validation.rge.wilson.adm import SYMMETRIC_TERMS
        r = triplet_rotation()
        np.testing.assert_allclose(r.T @ r, np.eye(8), atol=1e-14)
        q = corrected_portal(12)
        self.assertGreater(np.linalg.norm(q), 0)
        for k in (1, 2, 3):
            np.testing.assert_allclose(q, q.swapaxes(0,k), atol=1e-14)
        c = np.ones((2,2,2,2), dtype=complex)
        terms, status = _frozen_wilson_beta(c, None, None)
        self.assertEqual(set(terms), set(SYMMETRIC_TERMS))
        self.assertEqual(status, "exactly_frozen_EFT1_Wilson_beta")
        for value in terms.values():
            np.testing.assert_array_equal(value, np.zeros_like(c))

    def test_general_validation_inventory_all16(self):
        """One parameterised source/inventory and independent SU(2) trace check."""
        from fractions import Fraction
        from common.T3Model import ALL_MODELS, CLASS_DIMS, model_label, long_name
        from Lagrangian.model.SymbolicStudy import audit, predict
        from validation.direct_one_loop.RunT3DirectOneLoop import models
        from validation.conventions.group_factors.T3GeneralGroupFactorProjection import C2, T2
        from RGE.group_factors.core.RepresentationFactors import su2_quadratic_casimir_from_dimension
        inventory = audit()
        direct = dict(models())
        self.assertEqual(set(direct), set(ALL_MODELS))
        self.assertEqual(set(inventory["models"]), set(ALL_MODELS))
        self.assertEqual(inventory["quadratic_slots"], 8)
        for model in ALL_MODELS:
            with self.subTest(model=model):
                label, alpha = model.split("_")
                self.assertEqual(direct[model], long_name(model_label(*CLASS_DIMS[label], int(alpha))))
                self.assertTrue((ROOT / "configs/benchmarks" /
                                 (direct[model] + ".json")).is_file())
                dims = [int(x) for x in re.search(r"dS1_(\d+)_dS2_(\d+)_dF_(\d+)", direct[model]).groups()]
                row = inventory["models"][model]
                self.assertEqual(predict(*dims[:2], row["alpha"]), row["holomorphic_mass_operators"])
                for d in dims:
                    # Explicit trace of T3^2 in the weight basis; no assumed
                    # quadratic-Casimir formula for the independent check.
                    index = sum(Fraction(d - 1 - 2*k, 2)**2 for k in range(d))
                    self.assertEqual(index, T2(d))
                    self.assertEqual(3*index/d, C2(d))
                    self.assertEqual(3*index/d, su2_quadratic_casimir_from_dimension(d))
        self.assertFalse(inventory["matchete_rgbeta_coupling_map_certified"])
        self.assertFalse(inventory["mass_threshold_matching_completed"])
