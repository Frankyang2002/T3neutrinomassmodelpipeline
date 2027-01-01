"""Couplings regression checks."""
from __future__ import annotations

# General canonical input

"""Canonical export integration: reject missing model metadata and unknown couplings."""
import pytest
from Numerical.State import spec_for


def test_extra_fermion_yukawa_types():
    assert spec_for('y1Conj').kind == 'matrix'
    assert spec_for('y2Conj').kind == 'matrix'


def test_general_quartic_complex_type():
    assert spec_for('lambdaT3GeneralQ000004I1').kind == 'complex'


def test_mass_bilinear_complex_type():
    assert spec_for('muT3GeneralS2Sq').kind == 'complex'


def test_unknown_operator_rejected():
    with pytest.raises(ValueError, match='Unrecognised'):
        spec_for('unlistedNewOperator')

# General coupling inventory

"""Presentation-only tests; no Wolfram or physics calculations."""
from pathlib import Path
import ast

ROOT = Path(__file__).resolve().parents[2]
PRESENTATION = ROOT / 'Reports' / 'GeneralSymbolicPresentation.py'
ADAPTER = ROOT / 'Reports' / 'GeneralSymbolicAdapter.py'


def _functions():
    import re
    src = PRESENTATION.read_text(encoding='utf-8')
    tree = ast.parse(src)
    wanted = {'notation_rows', '_notation_symbol', 'field_content'}
    subset = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in wanted]
    module = ast.fix_missing_locations(ast.Module(body=subset, type_ignores=[]))
    scope = {
        're': re,
        'ORIGINAL_DEFINITIONS': {'gY','lambdaH1'},
        'NAMED_QUARTICS': {
            'lambdaS1bar2S2bar2': (r'(S_1^\dagger)^2(S_2^\dagger)^2', r'\lambda_9'),
        },
        'MASS': re.compile(r'(?:mu|m)T3[A-Za-z0-9_]+'),
        'latex_escape_text': lambda x: x.replace('_', r'\_'),
        'generated_symbol': lambda name: r'\lambda_{X_1}' if 'T3' in name else None,
        '_registry': lambda: {'models': {'A_-2': {
            'new_rgbeta_symbols': [{
                'name': 'lambdaT3GeneralQ110101I1',
                'counts': [1,1,0,1,0,1],
                'invariant': 'del[SU2L, #1, #2]',
                'matchete_basis_name':'lambdaT3ExtraQ110101I#',
                'matchete_count':1,
            }], 'preexisting_rgbeta_symbols': []}}},
    }
    from types import SimpleNamespace
    # Avoid imports from the repository by stubbing the source notation map.
    import sys
    old = sys.modules.get('Reports.ReportGeneration')
    sys.modules['Reports.ReportGeneration'] = SimpleNamespace(PAPER_SYMBOL_LATEX={})
    try:
        exec(compile(module, str(PRESENTATION), 'exec'), scope)
        return scope
    finally:
        if old is None:
            sys.modules.pop('Reports.ReportGeneration',None)
        else:
            sys.modules['Reports.ReportGeneration'] = old


def test_every_encountered_coupling_has_index_row():
    import sys
    from types import SimpleNamespace
    scope = _functions()
    old = sys.modules.get('Reports.ReportGeneration')
    sys.modules['Reports.ReportGeneration'] = SimpleNamespace(PAPER_SYMBOL_LATEX={})
    try:
        rows = scope['notation_rows'](['A_-2'], {
            'lambdaS1bar2S2bar2','y1Conj','muT3GeneralS1Sq',
            'lambdaT3ExtraQ110101I1','unregisteredCoupling','gY'})
    finally:
        if old is None:sys.modules.pop('Reports.ReportGeneration', None)
        else:sys.modules['Reports.ReportGeneration']=old
    rendered = ' '.join(' '.join(row) for row in rows)
    assert r'\lambda_9' in rendered
    assert 'y1Conj' in rendered
    assert 'muT3GeneralS1Sq' in rendered
    assert 'lambdaT3ExtraQ110101I1' in rendered
    assert 'unregisteredCoupling' in rendered
    assert 'gY' not in rendered
    assert 'del[SU2L' in rendered


def test_original_writers_still_used_with_dynamic_inventory():
    source = ADAPTER.read_text(encoding='utf-8')
    ast.parse(source)
    assert 'lagrangian_names.update' in source
    assert "all_names['UV'] | all_names['EFT1'] | lagrangian_names" in source
    for name in ('write_bsm_uv_field_table(', 'write_rge_comparison(',
                 'write_eft1_rge_comparison(', '_saved_rge_beta_sections('):
        assert name in source

# General coupling layout

"""Source-independent tests for the in-pipeline general coupling registry."""
import numpy as np
import pytest

from Numerical.State import (
    fermion_first_projection, layout_from_rgbeta, validate_general_values,
)


def test_general_inventory_preserves_complex_and_matrix_values():
    payload = {"report_betas": {
        "g2": "-g2^3", "y1Conj": "y1Conj", "MF": "MF",
        "lambdaT3GeneralQ000400I1": "lambdaT3GeneralQ000400I1",
        "muT3GeneralS1Sq": "muT3GeneralS1Sq",
    }}
    a = np.eye(3, dtype=complex) * (0.1 + 0.2j)
    m = np.eye(3, dtype=complex) * 1000
    values = {
        "g2": 0.65, "y1Conj": a, "MF": m,
        "lambdaT3GeneralQ000400I1": 0.01 + 0.03j,
        "muT3GeneralS1Sq": 5 + 7j,
    }
    layout = layout_from_rgbeta(payload)
    assert {x.name for x in layout} == set(values)
    out = validate_general_values(payload, values, majorana=True)
    assert out["muT3GeneralS1Sq"].imag == 7
    assert np.array_equal(out["y1Conj"], a)
    with pytest.raises(ValueError, match="mismatch"):
        validate_general_values(payload, {**values, "unregistered": 1})
    bad = dict(values, MF=np.ones((3, 3)) + 1j * np.triu(np.ones((3, 3)), 1))
    with pytest.raises(ValueError, match="symmetric"):
        validate_general_values(payload, bad, majorana=True)


def test_eft1_projection_keeps_added_scalar_couplings():
    eft1 = {"report_betas": {"g2": "g2", "muT3GeneralS1S2": "muT3GeneralS1S2"}}
    result = fermion_first_projection(eft1, {
        "g2": 0.63, "muT3GeneralS1S2": 2 + 3j, "MF": np.eye(3)
    })
    assert set(result) == {"g2", "muT3GeneralS1S2"}
    assert result["muT3GeneralS1S2"] == 2 + 3j


def test_unknown_source_key_is_not_silently_ignored():
    with pytest.raises(ValueError, match="Unrecognised"):
        layout_from_rgbeta({"report_betas": {"mystery": "mystery"}})

# Full16 general symbolic physics audit

"""Offline regression tests for the read-only full-general symbolic physics audit."""

import json
from pathlib import Path
import tempfile
import unittest

from validation.lagrangian import cg_diagnostics as a


class GeneralSymbolicPhysicsAuditTests(unittest.TestCase):
    def test_selection_rules_and_group_factors(self) -> None:
        a.self_test()
        self.assertEqual(len(a.general_models()), 16)
        self.assertEqual(a.exact_group_invariants(3), (2, 2))
        with self.assertRaises(ValueError):
            a.check_monomial([0, 0, 1, 0, 0, 0], -2, 1)

    def test_matchete_rgbeta_structure_multiplicities(self) -> None:
        # Two independent contractions of the same four-field monomial:
        # one new RGBeta coupling, one structure already present in its base.
        counts = [1, 1, 0, 1, 0, 1]
        manifest = {"extra_quartic_structures": [
            {"counts": counts, "invariants": 2}],
            "extra_quartic_complex_couplings": 2}
        entry = {"total_additional_quartics": 2,
                 "new_rgbeta_symbols": [
                     {"name": "lambdaT3GeneralQ110101I1",
                      "counts": counts, "mapping_status": "NotNormalised"}],
                 "preexisting_rgbeta_symbols": [
                     {"existing_name": "lambdaHHdagS1barS2barCross", "counts": counts}]}
        interactions = ["T3ExtraQ_1_1_0_1_0_1_1", "T3ExtraQ_1_1_0_1_0_1_2"]
        rows, new, reused = a.declared_quartics("B_-1", entry, manifest, interactions)
        self.assertEqual((new, reused), (1, 1))
        self.assertEqual(len(rows), 1)
        entry["preexisting_rgbeta_symbols"] = []
        with self.assertRaises(ValueError):
            a.declared_quartics("B_-1", entry, manifest, interactions)

    def test_quadratic_mixed_mass_inventory(self) -> None:
        manifest = {"quadratic_structures_not_enabled": [
            {"counts": [0, 0, 0, 1, 0, 1], "invariants": 1}],
            "quadratic_complex_couplings_not_enabled": 1}
        interactions = ["T3ExtraM_0_0_0_1_0_1_1"]
        self.assertEqual(a.check_quadratics("B_-1", manifest, interactions, "mixed"), 1)
        with self.assertRaises(ValueError):
            a.check_quadratics("B_-1", manifest, [], "mixed")

    def test_beta_key_and_fermion_decoupling(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            entry = {"new_rgbeta_symbols": [{"name": "lambdaT3GeneralQ000004I1"}],
                     "preexisting_rgbeta_symbols": []}
            common = dict.fromkeys(a.EXPECTED_RGE_BASE, "1")
            uv = {**common, "y1": "1", "y2": "1", "MF": "1",
                  "y2Conj": "1", "lambdaT3GeneralQ000004I1": "1"}
            eft1 = {**common, "lambdaT3GeneralQ000004I1": "1"}
            for label, betas in (("uv", uv), ("eft1", eft1)):
                (folder / f"{label}_rgbeta.json").write_text(
                    json.dumps({"report_betas": betas}), encoding="utf-8")
            result = a.check_native_rges("A_-2", folder, entry, "y2Conj")
            self.assertEqual(result["UV"]["extra_yukawa_beta"], "y2Conj")
            eft1["MF"] = "1"
            (folder / "eft1_rgbeta.json").write_text(
                json.dumps({"report_betas": eft1}), encoding="utf-8")
            with self.assertRaises(ValueError):
                a.check_native_rges("A_-2", folder, entry, "y2Conj")

    def test_failed_is_never_certified(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            a.save_report(Path(tmp), [{"model": "A_-2", "status": a.FAILURE,
                                      "error": "missing data"}], [], [], ["A_-2"], Path(tmp))
            info = a.read(Path(tmp) / "audit.json")
            self.assertFalse(info["physical_matchete_rgbeta_coupling_dictionary_certified"])
            self.assertFalse(info["per_model_structural_checks_passed"])
