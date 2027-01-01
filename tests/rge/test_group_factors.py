"""Group factors regression checks."""
from __future__ import annotations

# C12 c5 mixing validator

import json
from pathlib import Path
import sympy as sp
import pytest

from validation.rge.wilson.SourceResponse import extract_matrix
from validation.rge.wilson.SourceResponse import validate

@pytest.fixture
def audit():
    # Small exact regression derived from the real T3-B alpha=-1 audit.
    def block(ratio):
        return {"proportionality_factor": ratio,
                "proportionality_residual_count": 0,
                "nonzero_target_components": 1}
    empty = {"proportionality_factor": None,
             "proportionality_residual_count": 0,
             "nonzero_target_components": 0}
    return {"mixing": {
      "C12_only": {
        "LLSS": block("-3*g2**2-4*sqrt(3)*lambda12Inv2/3+ye*conjugate(ye)"),
        "C5_HH": block("4*sqrt(3)*lambdaT3*conjugate(y1)*conjugate(y2)/(3*MF*kappa)"),
        "mixed_HS": empty},
      "C5_only": {
        "LLSS": block("8*sqrt(3)*MF*kappa*conjugate(lambdaT3)/(3*conjugate(y1)*conjugate(y2))"),
        "C5_HH": block("-3*g2**2+6*yd*conjugate(yd)-ye*conjugate(ye)+6*yu*conjugate(yu)+2*λ"),
        "mixed_HS": empty}
    }}

def test_matrix_extraction(audit):
    result = validate(audit)
    assert result["status"] == "ChecksPassed"
    assert result["higgs_quartic_mapping"]["status"] == "requires_explicit_mapping"
    assert all(result["checks"].values())

def test_production_consistency(audit):
    prod = {"weinberg_subspace_validation":
        {"beta_kappa_16pi2": "4*sqrt(3)*lambdaT3*conjugate(y1)*conjugate(y2)/(3*MF)"}}
    assert validate(audit, prod)["checks"]["production_forward_matches_audit"]

def test_detects_bad_forward(audit):
    audit["mixing"]["C12_only"]["C5_HH"]["proportionality_factor"] = "0"
    assert validate(audit)["status"] == "ChecksFailed"

def test_rejects_nonclosure(audit):
    audit["mixing"]["C5_only"]["LLSS"]["proportionality_residual_count"] = 2
    with pytest.raises(ValueError, match="Non-closed"):
        extract_matrix(audit)

# C12 reverse mixing group factors

"""Pure mathematical and report-cache regressions for reverse mixing."""
import hashlib
import json
import sympy as sp
from validation.conventions.group_theory import c12_group_factors as reverse
from Reports import C12GroupFactorPDF as pdf

R = 8 * sp.sqrt(3) / 3


def test_exact_reverse_projection_aligns_full_tensor():
    t = {(1, 1, 5, 11): sp.Rational(1, 4),
         (1, 1, 6, 12): -sp.Rational(1, 4)}
    beta = {k: R * v for k, v in t.items()}
    all_keys = list(t) + [(1, 1, 5, 5)]
    result = reverse.project_reverse_mixing(t, beta, all_llss_components=all_keys)
    assert result['status'] == 'Verified'
    assert result['residual_count'] == 0
    assert sp.simplify(sp.sympify(result['factor']) - R) == 0


def test_outside_matched_direction_fails_verification():
    t = {(1, 1, 5, 11): 1, (1, 1, 6, 12): -1}
    beta = {(1, 1, 5, 11): 2, (1, 1, 6, 12): -2, (1, 1, 5, 5): 1}
    result = reverse.project_reverse_mixing(t, beta, all_llss_components=list(beta))
    assert result['status'] != 'Verified'
    assert result['factor'] is None
    assert result['residual_count'] == 1


def test_absent_or_incomplete_beta_cannot_claim_verified():
    t = {(1, 1, 5, 11): 1, (1, 1, 6, 12): -1}
    assert reverse.project_reverse_mixing(t, {}, all_llss_components=list(t))['status'] != 'Verified'
    partial = reverse.project_reverse_mixing(t, {(1, 1, 5, 11): 3}, all_llss_components=list(t))
    assert partial['residual_count'] == 1


def test_seed_normalisation_uses_matchete_mixed_yukawa_channel():
    u = sp.conjugate(sp.Symbol('y1'))
    v = sp.conjugate(sp.Symbol('y2'))
    mf = sp.Symbol('MF')
    matched = {(1, 1, 5, 11): u*v/(4*mf),
               (1, 1, 6, 12): -u*v/(4*mf)}
    got = reverse._normalised_c12_seed(matched)
    assert got == {(1, 1, 5, 11): sp.Rational(1, 4),
                   (1, 1, 6, 12): -sp.Rational(1, 4)}


def test_cache_accepted_only_when_verified_rep_and_hashes(tmp_path):
    d = tmp_path/'data'; d.mkdir()
    names = (reverse.SEED, reverse.QUARTIC, reverse.RGBETA)
    for name in names:
        (d/name).write_text('unchanged data', encoding='utf-8')
    rep = {'dS1': 1, 'dS2': 3, 'dF': 2, 'alpha': -2}
    result = {'schema': reverse.SCHEMA, 'status': 'Verified',
              'representation': rep, 'factor': '7*sqrt(3)/3',
              'coupling': 'conjugate(lambdaT3)', 'residual_count': 0,
              'source_files_sha256': {name: hashlib.sha256((d/name).read_bytes()).hexdigest()
                                       for name in names}}
    (d/reverse.OUTPUT).write_text(json.dumps(result), encoding='utf-8')
    item = {'model': 'T3-A-m2', 'status': 'Projected', 'representation': rep,
            'terms': {}, 'total_collinear': True, 'data_dir': str(d)}
    assert sp.simplify(pdf._reverse_mixing_factor(item) - 7*sp.sqrt(3)/3) == 0
    assert reverse.validate_cached_projection(d, {**rep, 'alpha': 0}) is None
    (d/reverse.QUARTIC).write_text('changed', encoding='utf-8')
    assert pdf._reverse_mixing_factor(item) is None

# T3 general group factor projection

"""Offline exact checks and deliberate failure cases; no native Wolfram runtime."""

from fractions import Fraction as F
import pytest

from validation.conventions.group_theory.TripletIntertwiner import (
    C2, T2, ProjectionError, field_data,
    expected_gauge_betas, expected_scalar_gauge_factors,
    expected_yukawa_gauge_factors, project_native_beta,
)


def test_exact_su2_and_field_hypercharges():
    assert [C2(i) for i in (1, 2, 3)] == [0, F(3, 4), 2]
    assert [T2(i) for i in (1, 2, 3)] == [0, F(1, 2), 2]
    assert field_data((1, 3, 2), -2)["S2"] == (3, F(0))


def test_gauge_coefficients_across_dirac_and_majorana():
    assert expected_gauge_betas((1, 3, 2), -2, "UV") == {
        "gY": F(55, 6), "g2": F(-1, 2), "g3": F(-7)}
    assert expected_gauge_betas((1, 3, 2), -2, "EFT1") == {
        "gY": F(43, 6), "g2": F(-5, 2), "g3": F(-7)}
    assert expected_gauge_betas((2, 2, 1), -1, "UV")["g2"] == F(-17, 6)
    assert expected_gauge_betas((2, 2, 3), -1, "UV")["g2"] == F(7, 6)


def test_scalar_quartic_and_bilinear_wavefunction_gauge_factors():
    assert expected_scalar_gauge_factors((1, 1, 1, 1, 0, 0), (1, 3, 2), -2) == {
        "g2": F(-9, 2), "gY": F(-15, 2)}
    # Two hypercharge-zero triplets: gauge SU2 wavefunction -3*(2+2)=-12.
    assert expected_scalar_gauge_factors((0, 0, 0, 0, 0, 2), (1, 3, 2), -2) == {
        "g2": F(-12), "gY": F(0)}
    assert expected_yukawa_gauge_factors((1, 3, 2), -2) == {
        "g2": F(-9, 2), "gY": F(-3, 2)}


def test_native_mathematica_exact_polynomial_extraction():
    assert project_native_beta("Rational[41,6]*gY^3", gauge="gY") == F(41, 6)
    assert project_native_beta("-7*g3^3", gauge="g3") == F(-7)
    assert project_native_beta("2*g2^2*lambdaH1-3*g2^2*lambdaH1+9*g2^2*lambdaH2",
                               gauge="g2", coupling="lambdaH1") == -1
    assert project_native_beta("-Rational[15,2]*gY^2*lambdaH1+lambdaH1^2+3*Tr[y1]*lambdaH1",
                               gauge="gY", coupling="lambdaH1") == F(-15, 2)


def test_yukawa_matrix_projector_preserves_only_target():
    raw = "-9*g2^2*Matrix[y1][$i,$j]/2 + 4*gY^2*Matrix[y1][$i,$j] + 3*g2^2*Matrix[y2][$i,$j]"
    assert project_native_beta(raw, gauge="g2", matrix_coupling="y1") == F(-9, 2)
    assert project_native_beta(raw, gauge="gY", matrix_coupling="y1") == 4


def test_negative_controls_fail_closed():
    for raw in ("", "lambdaH1^2", "Tr[y1]*g2^2*lambdaH1"):
        with pytest.raises(ProjectionError):
            project_native_beta(raw, gauge="g2", coupling="lambdaH1")
    with pytest.raises(ProjectionError):
        expected_scalar_gauge_factors((0, 0, 0, 0, 0, 0), (1, 3, 2), -2)
    with pytest.raises(ProjectionError):
        project_native_beta("g2^2*lambdaH1^2", gauge="g2", coupling="lambdaH1")
