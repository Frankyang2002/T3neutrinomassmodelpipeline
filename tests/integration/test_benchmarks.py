"""Benchmarks regression checks."""
from __future__ import annotations

# Fitted reference boundaries

"""Structural boundary regression for all 16 saved fitted-reference configs."""
import json
from types import SimpleNamespace
import unittest

from Numerical.Pipeline import build_intermediate_scalar_boundary
from Numerical.optimisation.ScanConfig import build_uv_state_from_config
from Numerical.optimisation.FullStudy import _load_models


class FittedReferenceBoundaryTests(unittest.TestCase):
    def test_all_models_fermion_first(self):
        models = _load_models()
        self.assertEqual(len(models), 16)
        self.assertEqual(len({name for name, _, _ in models}), 16)
        for name, _, path in models:
            with self.subTest(model=name):
                raw = json.loads(path.read_text(encoding="utf-8"))
                raw.setdefault("scan", {"bindings": {}})
                uv = build_uv_state_from_config(SimpleNamespace(raw=raw), {}).validated()
                eft1 = build_intermediate_scalar_boundary(
                    uv, matching_scale_gev=float(uv.mu_gev)).validated()
                self.assertEqual(eft1.representation, uv.representation)
                for key in ("MF", "y1", "y2"):
                    self.assertFalse(hasattr(eft1, key))

# T3 saved scalar boundaries

"""Offline synthetic regression for the 48-case saved-study scalar audit."""
import csv
import json
from pathlib import Path

import pytest

from validation.matching import normalisation_checks as a

# Model inventory is synthetic, but matches the 50/38/12/8 registry totals.
COUNTS = {
    'A_+0': 5, 'A_-2': 5, 'A_-4': 0,
    'B_+1': 1, 'B_-1': 7, 'B_-3': 1,
    'C_+1': 1, 'C_-1': 7, 'C_-3': 1,
    'D_+0': 5, 'D_+2': 0, 'D_-2': 5,
    'E_+0': 6, 'E_+2': 0, 'E_-2': 6, 'E_-4': 0,
}
DIMENSIONS = {'A': [1, 3, 2], 'B': [2, 2, 1], 'C': [2, 2, 3],
              'D': [3, 1, 2], 'E': [3, 3, 2]}
BILINEAR = {'A_+0', 'A_-2', 'B_-1', 'C_-1', 'D_+0', 'D_-2', 'E_+0', 'E_-2'}


def write(path: Path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value), encoding='utf-8')


def synthetic_repository(root: Path):
    registry = {
        'status': 'GeneratedCandidateBasisNotWolframVerified',
        'totals': dict(a.REQUIRED_TOTALS), 'models': {},
    }
    for model in a.MODEL_NAMES:
        d = DIMENSIONS[model[0]]
        alpha = int(model.split('_')[1])
        reused_count = 6 if model in ('B_-1', 'C_-1') else 0
        registry['models'][model] = {
            'model': model, 'dimensions': d, 'alpha': alpha,
            'new_rgbeta_symbols': [
                {'name': f'lambdaT3GeneralQTest{j}_{model[0]}{abs(alpha)}'}
                for j in range(COUNTS[model] - reused_count)],
            'preexisting_rgbeta_symbols': [
                {'existing_name': f'lambdaTestReused_{model[0]}_{j}'}
                for j in range(reused_count)],
            'total_additional_quartics': COUNTS[model],
            'quadratics_not_implemented': int(model in BILINEAR),
        }
    write(root / a.REGISTRY, registry)
    for case, spec in a.STUDIES.items():
        comparisons = []
        for model in a.MODEL_NAMES:
            entry = registry['models'][model]
            filename = a.model_file(entry)
            stem = filename[:-5]
            expected = spec['lambda_ad'] * (0.5 if model.startswith('E') else 1.0)
            ordinary = {'lambdaT3': {'real': expected, 'imag': 0},
                        'lambdaS1': 0.1, 'lambdaH1': 0.02}
            for item in entry['preexisting_rgbeta_symbols']:
                ordinary[item['existing_name']] = {'real': 0.0, 'imag': 0.0}
            config = {
                'representation': {'d_s1': entry['dimensions'][0],
                                   'd_s2': entry['dimensions'][1],
                                   'd_f': entry['dimensions'][2],
                                   'alpha': entry['alpha'], 'shared_scalar': False},
                'base_state': {'mu_gev': 1e7, 'ordinary': ordinary},
                'scales': {'mu_fermion_threshold_gev': 1e5,
                           'mu_scalar_threshold_gev': 1e3,
                           'mu_low_gev': 1e2},
                'lambda_5e9_study': {},
            }
            fit = {'model': stem, 'status': 'Success', 'lambdaT3': expected,
                   'chi2_fit': 0.01}
            if spec['case']:
                config['fermion_start_study'] = {
                    'case': spec['case'], 'lambdaT3': expected,
                    'boundary_definition': 'UV initial parameter values imposed directly at mu_F; UV RGEs disabled',
                }
                comparisons.append({'model': stem, 'status': 'Success',
                                    'lambdaT3': expected, 'chi2': 0.01})
            write(root / spec['root'] / 'fitted' / filename, config)
            write(root / spec['root'] / 'fits' / filename, fit)
        if spec['case']:
            write(root / spec['root'] / 'comparison/optimised/summary.json', {
                'mode': 'optimised', 'case': spec['case'], 'uv_running': False,
                'start_scale': 'mu_F', 'models': comparisons,
            })
    return registry


@pytest.fixture
def repo(tmp_path):
    synthetic_repository(tmp_path)
    return tmp_path


def test_registry_coverage(repo):
    inv = a.registry_inventory(json.loads((repo / a.REGISTRY).read_text()))
    assert len(inv) == 16
    assert sum(len(v[2]) for v in inv.values()) == 38
    assert sum(len(v[3]) for v in inv.values()) == 12
    assert sum(v[4] for v in inv.values()) == 8


def test_complete_audit(repo):
    r = a.build_audit(repo)
    assert r['status'] == 'ExplicitReusedQuarticsZeroAcrossAllCases'
    assert set(r['cases']) == set(a.STUDIES)
    assert len(r['source_sha256']) == 99
    for case in r['cases'].values():
        assert case['models_checked'] == 16
        assert case['passes_chi2_screen'] == 16
        assert case['explicit_zero_reused_slots'] == 12
        assert case['new_slots_unrepresented'] == 38
        assert case['quadratic_slots_unrepresented'] == 8
        assert case['nonzero_reused_slots'] == 0


def test_no_false_explicit_zero_for_new_fields(repo):
    cases = a.build_audit(repo)['cases']
    for case in cases.values():
        b = next(x for x in case['models'] if x['model'] == 'B_-1')
        assert b['explicitly_zero_reused_count'] == 6
        assert b['new_quartics_unrepresented_count'] == 1
        assert b['quadratic_slots_unrepresented'] == 1
    assert all(case['new_slots_unrepresented'] == 38 for case in cases.values())


def test_read_only_historical_inputs(repo):
    before = (repo / a.STUDIES['large_uv_frozen_0p5']['root'] / 'fits' /
              'T3_dS1_2_dS2_2_dF_1_alpha_m1.json').read_bytes()
    r = a.build_audit(repo)
    a.write_audit(repo, r)
    after = (repo / a.STUDIES['large_uv_frozen_0p5']['root'] / 'fits' /
             'T3_dS1_2_dS2_2_dF_1_alpha_m1.json').read_bytes()
    assert after == before
    assert (repo / a.OUTPUT / 'restricted_input_audit.md').is_file()
    assert not (repo / 'output/studies/general_scalar_extended').exists()


def test_csv_48_rows_and_hash_keys_portable(repo):
    r = a.build_audit(repo)
    a.write_audit(repo, r)
    with (repo / a.OUTPUT / 'restricted_input_audit.csv').open(newline='') as f:
        records = list(csv.DictReader(f))
    assert len(records) == 48
    assert all('\\' not in p for p in r['source_sha256'])
    assert all(len(h) == 64 for h in r['source_sha256'].values())


def test_status_poorfit_preserved(repo):
    name = 'T3_dS1_2_dS2_2_dF_1_alpha_m1.json'
    file = repo / a.STUDIES['large_uv_frozen_0p5']['root'] / 'fits' / name
    fit = json.loads(file.read_text())
    fit.update(status='PoorFit', chi2_fit=32.29)
    write(file, fit)
    comp = repo / a.STUDIES['large_uv_frozen_0p5']['root'] / 'comparison/optimised/summary.json'
    data = json.loads(comp.read_text())
    next(x for x in data['models'] if x['model'] == name[:-5])['chi2'] = 32.29
    write(comp, data)
    r = a.build_audit(repo)
    row = next(x for x in r['cases']['large_uv_frozen_0p5']['models'] if x['model'] == 'B_-1')
    assert row['fit_status'] == 'PoorFit' and not row['passes_chi2_screen']
    assert r['cases']['large_uv_frozen_0p5']['passes_chi2_screen'] == 15


def test_detect_nonzero_structural_extra(repo):
    name = 'T3_dS1_2_dS2_2_dF_1_alpha_m1.json'
    f = repo / a.STUDIES['small_uv_running_5e-9']['root'] / 'fitted' / name
    d = json.loads(f.read_text())
    d['base_state']['ordinary']['lambdaTestReused_B_0']['real'] = 0.002
    write(f, d)
    r = a.build_audit(repo)
    assert r['status'] == 'NonzeroReusedQuarticsFound'
    assert r['cases']['small_uv_running_5e-9']['nonzero_reused_slots'] == 1


def test_reject_unsupported_new_quartic_in_old_state(repo):
    name = 'T3_dS1_2_dS2_2_dF_1_alpha_m1.json'
    f = repo / a.STUDIES['small_uv_running_5e-9']['root'] / 'fitted' / name
    d = json.loads(f.read_text())
    d['base_state']['ordinary']['lambdaT3GeneralQTest0_B1'] = {'real': 0, 'imag': 0}
    write(f, d)
    with pytest.raises(ValueError, match='new general quartic appears'):
        a.build_audit(repo)


def test_reject_unexpected_quadratic_in_old_state(repo):
    name = 'T3_dS1_2_dS2_2_dF_1_alpha_m1.json'
    f = repo / a.STUDIES['small_uv_running_5e-9']['root'] / 'fitted' / name
    d = json.loads(f.read_text())
    d['base_state']['ordinary']['muT3GeneralS1S2'] = {'real': 0, 'imag': 0}
    write(f, d)
    with pytest.raises(ValueError, match='candidate general quadratic'):
        a.build_audit(repo)


def test_reject_wrong_lambda(repo):
    f = repo / a.STUDIES['large_uv_frozen_0p5']['root'] / 'fitted' / 'T3_dS1_2_dS2_2_dF_1_alpha_m1.json'
    d = json.loads(f.read_text())
    d['base_state']['ordinary']['lambdaT3']['real'] = 5e-9
    write(f, d)
    with pytest.raises(ValueError, match='lambdaT3'):
        a.build_audit(repo)


def test_reject_mismatched_fit_chi2(repo):
    f = (repo / a.STUDIES['small_uv_frozen_5e-9']['root'] /
         'fits/T3_dS1_2_dS2_2_dF_1_alpha_m1.json')
    d = json.loads(f.read_text())
    d['chi2_fit'] = 23.0
    write(f, d)
    with pytest.raises(ValueError, match='comparison.chi2'):
        a.build_audit(repo)


def test_reject_wrong_frozen_boundary_marker(repo):
    f = (repo / a.STUDIES['small_uv_frozen_5e-9']['root'] /
         'fitted/T3_dS1_2_dS2_2_dF_1_alpha_m1.json')
    d = json.loads(f.read_text())
    d['fermion_start_study']['case'] = '0p5'
    write(f, d)
    with pytest.raises(ValueError, match='frozen fermion-start provenance'):
        a.build_audit(repo)


def test_reject_modified_registry_totals(repo):
    f = repo / a.REGISTRY
    d = json.loads(f.read_text())
    d['totals']['matchete_extra_quartics'] = 51
    write(f, d)
    with pytest.raises(ValueError, match='registry/version/coverage'):
        a.build_audit(repo)


def test_reject_missing_fitted_source(repo):
    f = (repo / a.STUDIES['small_uv_frozen_5e-9']['root'] /
         'fitted/T3_dS1_2_dS2_2_dF_1_alpha_m1.json')
    f.unlink()
    with pytest.raises(ValueError, match='Missing saved source'):
        a.build_audit(repo)


def test_output_summary_makes_boundary_qualification_explicit(repo):
    text = a.summary_md(a.build_audit(repo))
    assert 'not** an independently checked zero-valued coefficient' in text
    assert 'UV frozen' in text
    assert 'general_scalar_extended' in text
    assert 'No fits' in text

# T3 sequential batch numerics

"""Fast offline algebra/CLI tests. No Matchete and no expensive matching."""

import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

from validation.matching.ReferenceContracts import DEFAULT_MODELS
from validation.matching.ReferenceContracts import t3sequentialbatchnumerics__MODELS as MODELS
from validation.matching.ReferenceContracts import PhysicsInputError
from validation.matching.ReferenceContracts import assemble_llss
from validation.matching.ReferenceContracts import dminus2_existing_reference
from validation.matching.ReferenceContracts import from_archived_v6
from validation.matching.ReferenceContracts import from_dynamic_case
from validation.matching.ReferenceContracts import mass_class
from validation.matching.ReferenceContracts import model_tag
from validation.matching.ReferenceContracts import normalize_model


def encoded(a):
    x = np.asarray(a, dtype=float)
    return {"real": x.tolist(), "imag": np.zeros_like(x).tolist()}


def baseline(*, model="D_+2"):
    log = np.diag([-9e-16, -8e-16, -7e-16])
    bubble = np.diag([1e-16, 1e-16, 1e-16])
    return model, encoded(log), encoded(bubble), encoded(log + bubble)


def test_catalog_all16_three_mass_classes():
    assert len(MODELS) == 16
    assert set(DEFAULT_MODELS) == {"D_+2", "A_-4", "B_-1"}
    assert sum(mass_class(m) == "ordinary" for m in MODELS) == 8
    assert sum(mass_class(m) == "self_bilinear" for m in MODELS) == 6
    assert sum(mass_class(m) == "mixed" for m in MODELS) == 2
    assert normalize_model("D_p2") == "D_+2"
    assert model_tag("B_-1") == "B_m1"
    with pytest.raises(PhysicsInputError):
        normalize_model("C_+2")


def test_llss_numerical_closure_takagi_and_vev():
    m, running, bubble, total = baseline()
    result = assemble_llss(model=m, leading_raw=running, bubble_raw=bubble,
                           total_raw=total, projection_residual=0,
                           scale_residual=1e-16)
    expected = np.sort(np.array([8, 7, 6]) * 1e-16 * 246.22**2 / 2 * 1e9)
    assert np.allclose(result["masses_eV_per_abs_unknown_NGamma"], expected)
    assert result["C5_relative_closure_residual"] < 1e-14
    assert result["complete_C5"] is False
    assert result["hard_one_loop_matching_independently_computed"] is False


def test_invalid_closure_and_symmetry_are_blocked():
    m, running, bubble, total = baseline()
    bad = encoded(np.diag([-9e-16, -8e-16, -7e-16]))
    with pytest.raises(PhysicsInputError, match="closure"):
        assemble_llss(model=m, leading_raw=running, bubble_raw=bubble,
                      total_raw=bad, projection_residual=0, scale_residual=0)
    asymmetric = np.diag([-8e-16, -7e-16, -6e-16])
    asymmetric[0, 1] += 1e-16
    with pytest.raises(PhysicsInputError):
        assemble_llss(model=m, leading_raw=running, bubble_raw=bubble,
                      total_raw=encoded(asymmetric), projection_residual=0,
                      scale_residual=0)


def test_archived_fixture_and_provenance(tmp_path):
    m, running, bubble, total = baseline()
    path = tmp_path / "D_p2.json"
    masses = sorted((np.linalg.svd(np.array(total["real"]),
                                   compute_uv=False) * 246.22**2 / 2 * 1e9).tolist())
    fixture = {"model": m,
               "format": "t3-conditional-c5-per-unknown-gammacc-mixed-split-v6",
               "complete_one_loop_C5_certified": False,
               "physical_C5_certified": False,
               "response": {
                   "status": "ConditionalOneLoopLLSSResponse_PerUnitUncertifiedSpinorNormalization",
                   "model_source_boundary_sha256": "test-source-hash",
                   "mu_f_gev": 1e5, "mu_s_gev": 1e3,
                   "C5_EFT1_induced_leading_log_per_N_gev_inverse": running,
                   "C5_joint_scalar_finite_bubble_per_N_gev_inverse": bubble,
                   "C5_LLSS_total_one_loop_per_N_gev_inverse": total,
                   "weinberg_beta_projection_residual": 0,
                   "weinberg_bubble_projection_residual": 0,
                   "relative_matching_scale_cancellation_residual": 0},
               "numerical_metrics": {
                   "conditional_neutrino_mass_singular_values_eV_per_abs_N": masses}}
    path.write_text(json.dumps(fixture), encoding="utf-8")
    row = from_archived_v6(path, expected_model="D_+2",
                           vev_gev=246.22, normalization_factor=1)
    assert row["model"] == m
    assert row["source_json_sha256"]
    fixture["model"] = "B_-1"
    path.write_text(json.dumps(fixture), encoding="utf-8")
    with pytest.raises(PhysicsInputError):
        from_archived_v6(path, expected_model="D_+2", vev_gev=246.22,
                         normalization_factor=1)


def test_dynamic_fixture_uses_fixed_order_case_110():
    m, running, bubble, total = baseline()
    case = {"c5_eft1_leading_log": running,
            "c5_scalar_finite_bubble": bubble,
            "c5_at_scalar_threshold": total,
            "weinberg_projection_residual": 0,
            "matching_scale_cancellation_residual": 0}
    raw = {"model": m, "status": "ExploratoryGeneralLLSSComputed",
           "cases": {"110": case}, "source_boundary_sha256": "abcd"}
    row = from_dynamic_case(raw, model=m, vev_gev=246.22,
                            normalization_factor=1, with_smeft=False)
    assert row["source_boundary_sha256"] == "abcd"
    assert row["masses_eV_per_abs_unknown_NGamma"][0] > 0
    with pytest.raises(PhysicsInputError, match="SMEFT-on"):
        from_dynamic_case(raw, model=m, vev_gev=246.22,
                          normalization_factor=1, with_smeft=True)


def test_dminus2_manifest_read_only(tmp_path):
    manifest = tmp_path / "manifest.json"
    assert dminus2_existing_reference(manifest)["status"] == "NotPresentOnThisMachine"
    manifest.write_text(json.dumps({
        "model": "D_-2",
        "status": "SequentialC5BenchmarkReproduced_ProvisionalNormalization",
        "scalar_one_loop_matched": True,
        "fixed_order_c5_candidate_assembled": True,
        "nf1_simple_pole_cancellation_verified": True,
        "boundary_hashes_unchanged": True,
        "neutrino_masses_eV": [0, 0.000563839, 0.001937568],
    }))
    assert dminus2_existing_reference(manifest)["status"] == "PassedLocalDMinus2Reference"

# General t3 prefactors

"""Stage 23 exact source-prefactor identity, including post-Stage24 source phase."""
import copy
import hashlib
import json
from pathlib import Path

import pytest
import sympy as sp

from validation.rge.native_quartic_action import CORRECTED, CORRECTED_FUNCTION, INPUTS, calculate, exact_matrix, quartic_prefactor_audit_parse_permutations as parse_permutations, quartic_prefactor_audit_run as run, scalar_component_prefactor


def test_rgbeta_complex_quartic_factor_cancelled_by_symmetric_real_tensor():
    assert sp.factorial(4) / sp.sqrt(2)**4 == 6
    for n in (1,2,3,4,6,8,12,24):
        assert scalar_component_prefactor(6,n) == sp.Rational(1,4)
    with pytest.raises(ValueError):
        scalar_component_prefactor(24,12)


def test_native_arrangements_parser_and_unique_permutations():
    assert parse_permutations('{{1, 2, 3, 4}, {2, 1, 3, 4}}') == [(1,2,3,4),(2,1,3,4)]
    assert parse_permutations('{{1,2,3,4}}') == [(1,2,3,4)]
    for invalid in ('{{1,1,3,4}}','{{1,2,3,4},{1,2,3,4}}',
                    '{{1,2,3,4}};Exit[]','{}'):
        with pytest.raises(ValueError):
            parse_permutations(invalid)


def test_signed_basis_map_exact_symbolically():
    A = exact_matrix([['1/2','1'],['-sqrt(3)/2','0']])
    S = -A.inv()
    assert [[str(sp.simplify(S[i,j])) for j in range(2)] for i in range(2)] == [
        ['0','2*sqrt(3)/3'],['-1','-sqrt(3)/3']]
    assert A*S == -sp.eye(2)
    with pytest.raises(ValueError):
        exact_matrix([['1','0'],['0','0']])
    with pytest.raises(ValueError):
        exact_matrix([['__import__("os")']])


@pytest.fixture(scope='module')
def corrected_local_fixture(tmp_path_factory):
    """Synthetic 110101 correction on saved native exports; not a live re-export."""
    source = Path('output/general_t3_stage22')
    if not all((source/f).is_file() for f in INPUTS[:3]):
        pytest.skip('Native Stage22 evidence not present for integration fixture')
    from validation.conventions.group_theory.rgbeta_geometry import analyze
    folder = tmp_path_factory.mktemp('stage23_synthetic_postfix')
    data = {f:json.loads((source/f).read_text(encoding='utf-8-sig')) for f in INPUTS[:3]}
    for model in ('B_-1','C_-1'):
        for item in data[INPUTS[1]]['models'][model]['declarations']:
            if item['symbol'] == 'lambdaHHdagS1barS2barCross':
                item['invariant_inputform'] = CORRECTED_FUNCTION.replace('&',' & ')
        for item in data[INPUTS[2]]['models'][model]['invariants']:
            if item['symbol'] == 'lambdaHHdagS1barS2barCross':
                item['native_invariant_expression_inputform'] = CORRECTED
                item['native_invariant_function_inputform'] = CORRECTED_FUNCTION.replace('&',' & ')
    for f,content in data.items():
        (folder/f).write_text(json.dumps(content,indent=2)+'\n',encoding='utf-8')
    geometries = analyze(data[INPUTS[0]],data[INPUTS[2]],data[INPUTS[1]])
    geometries['input_sha256'] = {
        f:hashlib.sha256((folder/f).read_bytes()).hexdigest() for f in INPUTS[:3]}
    (folder/INPUTS[3]).write_text(json.dumps(geometries,indent=2)+'\n',encoding='utf-8')
    return folder


def test_conditional_50_couplings_and_46_blocks(corrected_local_fixture):
    d = run(corrected_local_fixture)
    fixed = {'models':16, 'slots':50, 'blocks':46,
             'DirectGeometryCandidate':32, 'CalibratedTripletCGCandidate':6,
             'CorrectedReusedInvariantCandidate':4}
    historical = {**fixed, 'PseudorealReindexCandidate':8}
    corrected_stage24 = {**fixed, 'CorrectedBCReusedInvariantCandidate':8}
    assert d['totals'] in (historical, corrected_stage24)
    assert len(d['blocks']) == 46
    assert d['source_prefactors_verified'] is True
    assert d['signed_physical_coupling_map_certified'] is False
    for b in d['blocks']:
        assert b['physical_mapping_certified'] is False
    bc = [x for x in d['blocks'] if x['model'] in ('B_-1','C_-1')
          and x['block'] == '110101']
    assert len(bc) == 2
    for x in bc:
        assert x['lambda_rgbeta_from_lambda_matchete_if_assumptions_hold'] == [
            ['0','2*sqrt(3)/3'],['-1','-sqrt(3)/3']]


def test_original_broken_invariant_fails_closed(corrected_local_fixture):
    data = {f:json.loads((corrected_local_fixture/f).read_text(encoding='utf-8'))
            for f in INPUTS}
    for x in data[INPUTS[2]]['models']['B_-1']['invariants']:
        if x['symbol'] == 'lambdaHHdagS1barS2barCross':
            x['native_invariant_expression_inputform'] = (
                'eps[SU2L[fund],t3i1,t3i3]*eps[SU2L[fund],t3i2,t3i4]')
    with pytest.raises(ValueError,match='pre-fix or stale'):
        calculate(data)


def test_wrong_native_factor_and_symmetry_average_fail_closed(corrected_local_fixture):
    data = {f:json.loads((corrected_local_fixture/f).read_text(encoding='utf-8'))
            for f in INPUTS}
    x = data[INPUTS[1]]['models']['A_+0']['declarations'][0]
    x['coupling_factor_inputform'] = x['coupling_factor_inputform'].replace('6*','24*')
    with pytest.raises(ValueError,match='exactly 6'):
        calculate(data)
    data = {f:json.loads((corrected_local_fixture/f).read_text(encoding='utf-8'))
            for f in INPUTS}
    data[INPUTS[1]]['models']['A_+0']['declarations'][0][
        'unique_arrangements_inputform'] = '{{1,1,3,4}}'
    data[INPUTS[2]]['models']['A_+0']['invariants'][0][
        'native_unique_arrangements_inputform'] = '{{1,1,3,4}}'
    with pytest.raises(ValueError,match='Non-unique or non-permutation'):
        calculate(data)


def test_geometry_source_hash_must_be_current(corrected_local_fixture):
    data = json.loads((corrected_local_fixture/INPUTS[3]).read_text(encoding='utf-8'))
    data['input_sha256'][INPUTS[1]] = '0'*64
    (corrected_local_fixture/INPUTS[3]).write_text(
        json.dumps(data)+'\n',encoding='utf-8')
    with pytest.raises(ValueError,match='hashes stale'):
        run(corrected_local_fixture)

# Normalisation audit

"""Run with python -m unittest discover -s validation/conventions -p test_*.py -v."""

import importlib.util
from pathlib import Path
import unittest
import numpy as np
try:
    from validation.conventions import convention_ledger as audit
except ModuleNotFoundError:
    import validation.conventions.convention_ledger as audit

class ScalingTests(unittest.TestCase):
    def setUp(self):
        self.m=audit.synthetic_matrix(101)
        self.a=audit.synthetic_matrix(102)
        self.b=audit.synthetic_matrix(103)

    def test_majorana_matrix_is_symmetric(self):
        np.testing.assert_allclose(self.m,self.m.T)

    def test_real_global_mass_and_mass_squared(self):
        v=audit.invariant_checks(self.m,-3.1,2+0.8j)
        self.assertLess(v['mass_real_error'],1e-12)
        self.assertLess(v['dm_real_error'],1e-12)

    def test_angles_ratios_pmns_global_real_and_complex(self):
        v=audit.invariant_checks(self.m,2.3,0.7+1j)
        for key in ('mass_ratio_real_error','angle_real_error','pmns_abs_real_error','angle_complex_global_error','mass_complex_global_error'):
            self.assertLess(v[key],1e-12,key)

    def test_zero_and_degenerate_masses_require_caution(self):
        with self.assertRaises(ValueError):audit.obs(np.eye(3,dtype=complex))

    def test_real_linear_beta_exact_obstruction(self):
        nr,_=audit.phase_obstruction(self.m,0.2+0.1j,0.4-0.3j,3.2)
        nc,_=audit.phase_obstruction(self.m,0.2+0.1j,0.4-0.3j,2j)
        self.assertLess(nr,1e-12)
        self.assertGreater(nc,1e-3)

    def test_complex_linear_exception(self):
        nc,_=audit.phase_obstruction(self.m,0.2+0.1j,0,2j)
        self.assertLess(nc,1e-12)

    def test_relative_channel_conversion_changes_shape(self):
        v=audit.complex_channel_checks(self.a,self.b,2.5)
        self.assertGreater(v['angles_shift'],1e-6)
        self.assertGreater(v['mass_ratio_shift'],1e-6)

    def test_collinear_channel_exception(self):
        v=audit.complex_channel_checks(self.a,2*self.a,2.5)
        self.assertLess(v['angles_shift'],1e-12)

    def test_stage_scaling(self):
        v=audit.stage_ratio_check(self.a,self.b,-7)
        self.assertLess(v['error'],1e-12)

    def test_higgs_four_real_components(self):
        # Model's neutral H0=(hR+i hI)/sqrt(2); Weinberg L=1/2 C5 (nu H0)^2
        # Canonical master L=C_ijab psi_i psi_j phi_a phi_b + h.c. => C_nunu,hR,hR=C5/4.
        h=np.array([1/np.sqrt(2),1j/np.sqrt(2)])
        c5=0.2+0.3j
        t=0.5*c5*np.outer(h,h)
        self.assertAlmostEqual(abs(t[0,0]-c5/4),0)
        self.assertAlmostEqual(abs(t[1,1]+c5/4),0)
        self.assertAlmostEqual(abs(t[0,1]-1j*c5/4),0)

    def test_production_projector_when_present(self):
        root=Path.cwd()
        path=root/'validation/rge/wilson/FixedOrderWilsonReference.py'
        if not path.is_file():self.skipTest('Production source not installed in this environment')
        spec=importlib.util.spec_from_file_location('worker3_original_projection',path)
        module=importlib.util.module_from_spec(spec)
        import sys
        sys.modules[spec.name]=module
        spec.loader.exec_module(module)
        from types import SimpleNamespace
        c=SimpleNamespace(nf=6,ns=4,leptons=((0,1),(2,3),(4,5)),higgs=(0,1,2,3))
        mat=audit.synthetic_matrix(200)
        tensor=module._weinberg_template(mat,c)
        recovered,ward,sym=module.project_c5(tensor,c)
        np.testing.assert_allclose(recovered,mat)
        self.assertLess(ward,1e-12)
        self.assertLess(sym,1e-12)
        # Negative control: modifying only imaginary neutral component breaks Weinberg orbit.
        corrupted=tensor.copy();corrupted[0,0,3,3]+=0.01
        _,ward,_=module.project_c5(corrupted,c)
        self.assertGreater(ward,0.009)


class CoupledIVPTests(unittest.TestCase):
    def test_two_stage_coupled_equivariance(self):
        try:
            from tests.numerical.test_ivp import integration
        except ModuleNotFoundError:
            from tests.numerical.test_ivp import integration
        x=(audit.synthetic_matrix(121),audit.synthetic_matrix(122))
        original=integration(x)
        multiplied=integration(x,scale=-3)
        for a,b in zip(original,multiplied):
            np.testing.assert_allclose(b,-3*a,rtol=1e-8,atol=1e-8)
