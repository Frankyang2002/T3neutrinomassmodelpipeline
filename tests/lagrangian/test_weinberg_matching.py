"""Weinberg matching regression checks."""
from __future__ import annotations

# General t3 mixed flavour c5

"""Integration contracts, not a physical validation of the B/C sign dictionary."""

import json
import math
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

import numpy as np

from validation.matching.NativeCoefficients import DIRECT_RGBETA_TO_MAT, GeneralT3MixedFlavourC5, _source_files, evaluate_ordered_coefficient, map_direct_quartics, validate_source


class TestMixedConditionalC5(unittest.TestCase):
    def test_model_sources(self):
        self.assertEqual(_source_files("B_-1", Path("source"))[0].name,
                         "B_m1_final_one_loop_probe_weinberg_ordered_coefficient.inputform.txt")
        self.assertEqual(_source_files("C_-1", Path("source"))[0].name,
                         "C_m1_final_one_loop_probe_weinberg_ordered_coefficient.inputform.txt")
        with self.assertRaises(ValueError):
            _source_files("B_+1", Path("source"))

    def test_explicit_uncertified_signed_map(self):
        state = SimpleNamespace(lambdaHHdagS2S2=0.1+0.2j,
                                lambdaHHdagS1barS1bar=-0.03)
        out = map_direct_quartics(state)
        self.assertEqual(out[DIRECT_RGBETA_TO_MAT["lambdaHHdagS2S2"]], -0.1-0.2j)
        self.assertEqual(out[DIRECT_RGBETA_TO_MAT["lambdaHHdagS1barS1bar"]], 0.03)
        with self.assertRaises(ValueError):
            map_direct_quartics(SimpleNamespace(lambdaHHdagS2S2=0.0))

    def test_provenance_gate_and_false_certificates(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            coefficient, probe = _source_files("B_-1", root)
            coefficient.write_text("test-only", encoding="utf-8")
            report = {
                "model":"B_-1",
                "format":"t3-matchete-native-heavy-mass-eigenbasis-v1",
                "status":"OneLoopDirectSymbolicWeinbergProbePassedNumericalC5Pending",
                "one_loop_match_stage_completed":True,
                "weinberg_extraction_status":"Success",
                "weinberg_holomorphic_term_count":118,
                "ordered_coefficient_is_canonical_flavour_symmetric_c5":False,
                "physical_matching_performed":False,
                "production_sequential_matching_performed":False,
                "component_basis_map_certified":False,
                "matchete_rgbeta_quartic_normalization_certified":False,
                "weinberg_ordered_coefficient_inputform_file":coefficient.name,
                "mass_basis_ordinary_check_passed":True,
                "heavy_mass_basis_detailed_check_passed":True,
            }
            probe.write_text(json.dumps(report), encoding="utf-8")
            self.assertEqual(len(validate_source("B_-1", coefficient, probe)["coefficient_sha256"]),64)
            obj=GeneralT3MixedFlavourC5("B_-1", root)
            self.assertEqual(obj.coefficient_path,coefficient)
            self.assertAlmostEqual(obj.hbar_value, 1/(16*math.pi**2))
            report["physical_matching_performed"]=True
            probe.write_text(json.dumps(report), encoding="utf-8")
            with self.assertRaises(ValueError):
                validate_source("B_-1", coefficient, probe)

    def test_flavour_and_majorana_symmetrisation(self):
        # Synthetic expression tests A5_ij+A5_ji; it is NOT a Matchete source.
        formula=compile("hbar*lambdaT3*y1a*y2b/MF", "<synthetic>", "eval")
        basis=SimpleNamespace(U=np.eye(2,dtype=complex),
                              eigenvalues_sq=np.array([1.7e6,2.0e6]),
                              tachyonic=False,degenerate=False)
        mass=np.array([150000.,180000.,200000.])
        y1=np.diag([4e-4,3e-4,2e-4]).astype(complex)
        y2=np.diag([1e-4,2e-4,5e-4]).astype(complex)
        q={key:0j for key in DIRECT_RGBETA_TO_MAT.values()}
        out=evaluate_ordered_coefficient(formula,mass,y1,y2,basis,0.02,q)
        expected=2*0.02/(16*math.pi**2)*np.diag(y1).real*np.diag(y2).real/mass
        np.testing.assert_allclose(out,np.diag(expected),rtol=2e-14,atol=0)
        self.assertTrue(np.allclose(out,out.T,atol=0))

    def test_archived_sources_if_present(self):
        from validation.matching.NativeCoefficients import DEFAULT_SOURCE
        for model in ("B_-1", "C_-1"):
            coefficient, probe = _source_files(model, DEFAULT_SOURCE)
            if not coefficient.is_file() or not probe.is_file():
                continue  # Standalone unit-test fixture does not bundle the repository data.
            validated = validate_source(model, coefficient, probe)
            self.assertEqual(len(validated["probe_sha256"]), 64)

    def test_scalar_mass_guard(self):
        basis=SimpleNamespace(U=np.eye(2,dtype=complex),
                              eigenvalues_sq=np.array([1.0,1.0]),
                              tachyonic=False,degenerate=True)
        with self.assertRaises(ValueError):
            evaluate_ordered_coefficient(compile("0","<test>","eval"),
                np.array([1.,2.,3.]),np.eye(3),np.eye(3),basis,0.02,
                {x:0j for x in DIRECT_RGBETA_TO_MAT.values()})

# General t3 numerical c5

"""Safe numerical evaluation of saved Matchete expressions; no live matching.

Absolute mass reference values are not frozen here: they depend on the installed
illustrative configuration and saved source coefficients. Retain mathematical
consistency and coupling-scaling checks instead of an obsolete snapshot.
"""

import copy
from pathlib import Path
import sys
import mpmath as mp
import pytest

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from validation.matching import NativeCoefficients as num


def basic_expr():
    y = 'Coupling[y1, {Index[d$$1, Flavor], Index[d$$1, NFlavor]}, 0]'
    z = 'Coupling[y2, {Index[d$$2, Flavor], Index[d$$1, NFlavor]}, 0]'
    return (
        f'hbar*Bar[{y}]*{z}*Coupling[lambdaT3, {{}}, 0]/Coupling[MF, {{}}, 0]'
        ' + Sqrt[3]*Log[Coupling[MSX, {}, 0]/Coupling[MSY, {}, 0]]'
    )


def test_conversion_exact_matchete_subset():
    expr = num.compile_coefficient(basic_expr())
    mp.mp.dps = 50
    val = eval(expr, {'__builtins__': {}}, {
        'conj': mp.conj, 'sqrt': mp.sqrt, 'log': mp.log,
        'hbar': mp.mpf(1)/157,
        'y1a': mp.mpc('1','2'), 'y2b': mp.mpc('3','4'),
        'lambdaT3': mp.mpc('0.1'), 'MF': mp.mpf('100000'),
        'MSX': mp.mpf('1000'), 'MSY': mp.mpf('2000'),
    })
    reference = (
        mp.conj(mp.mpc(1, 2))*mp.mpc(3, 4)*mp.mpf('0.1')/(157*100000)
        + mp.sqrt(3)*mp.log(mp.mpf(1)/2)
    )
    assert abs(val-reference) < mp.mpf('1e-45')


@pytest.mark.parametrize('invalid', [
    "__import__('os').system('echo nope')", 'Foo[1]',
    'Coupling[unknown, {}, 0]', 'hbar /. x -> y', 'Log[MF;4]', '1/0 + x',
])
def test_unknown_input_fails_closed(invalid):
    with pytest.raises(ValueError, match='fail-closed'):
        num.compile_coefficient(invalid)


def test_example_schema_and_results_if_present(tmp_path):
    source = ROOT / 'output/general_t3_mass_eigen_matchete/one_loop_probe'
    params = ROOT / 'output/general_t3_mass_eigen_matchete'
    if not (source / 'B_m1_final_one_loop_probe.json').is_file():
        pytest.skip('Real Matchete coefficient files not installed')
    config = num.read_json(ROOT / 'tests/fixtures/c5_illustrative.json')
    for model in ('B_-1', 'C_-1'):
        result, out = num.numerical_model(model, config, source, params, tmp_path)
        assert out.is_file()
        assert result['physical_c5_certified'] is False
        assert result['sequential_EFT1_performed'] is False
        assert result['symmetry_max_abs_C5_gev_inv'] == 0
        assert result['max_abs_mnu_eV'] > 0
        masses = result['takagi_singular_values_eV_descending']
        assert len(masses) == 3
        assert masses[0] > 0
        assert masses[2] < 1e-10
        # Turning off the interaction must remove the topology.
        no_topology = copy.deepcopy(config)
        no_topology['quartics']['lambdaT3']['real'] = 0.0
        zero, _ = num.numerical_model(model, no_topology, source, params, tmp_path)
        assert zero['max_abs_mnu_eV'] < 1e-30
        # Doubling each Yukawa gives quadratic scaling of the mass matrix.
        bigger = copy.deepcopy(config)
        for matrix in (bigger['y1'], bigger['y2']):
            for row in matrix:
                for value in row:
                    value['real'] *= 2
        scaled, _ = num.numerical_model(model, bigger, source, params, tmp_path)
        assert scaled['max_abs_mnu_eV'] == pytest.approx(
            4*result['max_abs_mnu_eV'], rel=1e-10,
        )


def test_no_arbitrary_source_replacements():
    assert num.ALLOWED_COUPLINGS == {
        'MF','MSX','MSY','T3MEU11','T3MEU12','T3MEU21','T3MEU22',
        'lambdaT3','lambdaT3ExtraQ020020I1','lambdaT3ExtraQ020200I1',
        'y1','y2',
    }


def test_complex_json_and_shapes():
    assert num.complex_value({'real': 2, 'imag': 3}, 'z') == mp.mpc(2, 3)
    with pytest.raises(ValueError):
        num.matrix_values([[{'real':1,'imag':0}], [{'real':1,'imag':0}]],
                          'y', rows=3)
    with pytest.raises(ValueError):
        num.complex_value({'real':'nan','imag':0}, 'z')

# T3 ordinary hard flavor

"""Offline tests for the source-locked nondegenerate hard scalar flavor lift."""

import json
import math
from pathlib import Path
import shutil
import tempfile
import unittest

import numpy as np

from validation.matching.fermion.HardTriangle import (
    HardFlavorError, compare_archived_v6, decode_complex, evaluate,
    mass_kernel, running_parameters, source_pole_matrix, verify_hard_stage,
)

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT/'tests/fixtures/t3_ordinary_hard_c5_candidate.txt'


def cmatrix(a):
    return [[{'real':float(complex(z).real),'imag':float(complex(z).imag)}
             for z in row] for row in np.asarray(a)]


def example_running(model='D_+2', *, different=False):
    yy = np.diag([.00042,.00043,.00044]).astype(complex)
    y2 = np.diag([.00047,.00046,.00045]).astype(complex)
    if different:
        yy[0,1] = 1.5e-4 + .3e-4j
        y2[2,1] = 2e-4 - .2e-4j
    return {'model':model,'status':'NumericalRenormalisableRunningOnly',
            'scales_gev':{'F':1e5,'S':1e3},
            'uv_at_fermion_threshold':{'MF':cmatrix(np.diag([110000,150000,190000])),
                                       'y1':cmatrix(yy),'y2':cmatrix(y2)},
            'eft1_at_fermion_threshold':{'mS1Sq':1.8e6,'mS2Sq':2.5e6,
                                        'lambdaT3':{'real':.009,'imag':0}},
            'eft1_at_scalar_threshold':{'mS1Sq':2.1e6,'mS2Sq':2.8e6,
                                       'lambdaT3':{'real':.012,'imag':0}}}


def stage(root, model):
    folder=root/model.replace('+','p').replace('-','m')
    folder.mkdir(parents=True)
    shutil.copyfile(FIXTURE, folder/'hard_c5_candidate.txt')
    (folder/'hard_scalar_report.json').write_text(json.dumps({
        'Status':'HardScalarCandidateExported','Model':model,
        'HardOneLoopMatched':True,'HardHbarSectorExtracted':True,
        'PerHeavyMassEigenvalueTemplate':True,'FermionMatchingRecomputed':False,
        'CompleteC5Assembled':False,'SU2NormalizationIndependentlyCertified':False,
        'ThreeHeavyMassNumericalSumImplemented':False}),encoding='utf-8')
    (folder/'hard_scalar_input_audit.json').write_text(json.dumps({
        'Status':'Passed','Model':model,'CheckLagrangianPassed':True,
        'DiagonalNFlavorMassIndexEliminatedForTemplate':True,
        'PerEigenvalueHeavyMassSumRequired':True,'TreeWilsonTermCount':2,
        'OddHeavyScalarDegreeAbsent':True}),encoding='utf-8')
    (folder/'provenance.json').write_text(json.dumps({
        'model':model,'status':'Ready','three_heavy_mass_numerical_sum_required':True,
        'indexed_fermion_mass_factors':2}),encoding='utf-8')
    return folder


class T3HardFlavorTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)

    def test_stable_scalar_kernel_for_equal_mass(self):
        a=2.2e6
        self.assertAlmostEqual(mass_kernel(a,a,1e3),math.log(1e6/a),places=12)
        self.assertAlmostEqual(mass_kernel(a,a*(1+1e-12),1e3),
                               mass_kernel(a,a,1e3),places=10)

    def test_scalar_kernel_vs_direct_expression(self):
        a,b,mu=2e6,2.5e6,1e3
        expected=1+(a*math.log(mu*mu/a)-b*math.log(mu*mu/b))/(a-b)
        self.assertAlmostEqual(mass_kernel(a,b,mu),expected,places=12)

    def test_exact_source_locked(self):
        stage_dir=stage(self.root,'D_+2')
        obj=verify_hard_stage(stage_dir,'D_+2')
        self.assertEqual(obj['status'],'VerifiedOneEigenvalueTemplate')

    def test_source_mutation_is_rejected(self):
        stage_dir=stage(self.root,'D_+2')
        with (stage_dir/'hard_c5_candidate.txt').open('a',encoding='utf-8') as file:
            file.write(' + 123')
        with self.assertRaisesRegex(HardFlavorError,'unexpected Mathematica'):
            verify_hard_stage(stage_dir,'D_+2')

    def test_wrong_model_fails(self):
        stage_dir=stage(self.root,'D_+2')
        with self.assertRaises(HardFlavorError):
            verify_hard_stage(stage_dir,'B_-1')

    def test_nondegenerate_three_flavour_benchmark(self):
        stage_dir=stage(self.root,'D_+2')
        doc=example_running()
        result=evaluate(model='D_+2',stage_folder=stage_dir,running_doc=doc)
        self.assertEqual(result['status'],'HardThreeFlavorAndDirectLogComputed_NotFullC5')
        self.assertEqual(len(result['per_heavy_eigenstate']),3)
        self.assertGreater(result['checks']['pole_residue_norm_gev_inverse'],0)
        self.assertLess(result['checks']['hard_plus_direct_log_matching_scale_variation_residual'],1e-12)
        self.assertFalse(result['checks']['complete_sequential_C5_certified'])
        self.assertFalse(result['checks']['independent_MSbar_counterterm_proved'])
        self.assertEqual(result['heavy_fermion_mass_eigenvalues_gev'],[110000.,150000.,190000.])
        self.assertEqual(len(result['hard_plus_running_subset_metrics']['conditional_takagi_masses_ev_ascending']),3)

    def test_flavour_components_add_to_pole(self):
        stage_dir=stage(self.root,'A_-4')
        r=evaluate(model='A_-4',stage_folder=stage_dir,running_doc=example_running('A_-4',different=True))
        summed=sum((decode_complex(k['hard_pole_residue_gev_inverse'],'x')
                     for k in r['per_heavy_eigenstate']),np.zeros((3,3),complex))
        pole=decode_complex(r['raw_unsubtracted_hard_1_over_epsilon_residue_gev_inverse'],'pole')
        self.assertTrue(np.allclose(summed,pole,rtol=1e-12,atol=0))
        self.assertTrue(np.allclose(pole,pole.T,rtol=1e-12,atol=0))

    def test_complex_bars_and_lambda(self):
        y1=np.array([[1+2j,0,0],[0,1,0],[0,0,1]],complex)
        y2=np.eye(3,dtype=complex)
        pole,rows=source_pole_matrix(y1,y2,np.array([1e5,2e5,3e5]),.012+.03j)
        expected=(-2/math.sqrt(3)/(16*math.pi**2))*(.012+.03j)*(1-2j)/1e5
        self.assertAlmostEqual(pole[0,0].real,expected.real,places=20)
        self.assertAlmostEqual(pole[0,0].imag,expected.imag,places=20)

    def test_non_diagonal_heavy_mass_rejected(self):
        d=example_running()
        d['uv_at_fermion_threshold']['MF'][0][1]['real']=99.
        with self.assertRaisesRegex(HardFlavorError,'not diagonal'):
            running_parameters(d,'D_+2')

    def test_negative_heavy_mass_rejected(self):
        d=example_running()
        d['uv_at_fermion_threshold']['MF'][0][0]['real']=-1
        with self.assertRaisesRegex(HardFlavorError,'positive real'):
            running_parameters(d,'D_+2')

    def test_matching_scale_identity_non_diagonal(self):
        d=example_running(different=True)
        r=evaluate(model='D_+2',stage_folder=stage(self.root,'D_+2'),running_doc=d)
        hard=decode_complex(r['hard_finite_scalar_gev_inverse'],'h')
        running=decode_complex(r['direct_eft1_llss_log_gev_inverse'],'r')
        combined=decode_complex(r['c5_hard_finite_plus_direct_log_subset_gev_inverse'],'c')
        self.assertTrue(np.allclose(combined,hard+running,rtol=1e-12,atol=0))
        self.assertLess(r['checks']['hard_plus_direct_log_matching_scale_variation_residual'],1e-12)

    def test_independent_archived_llss_parity(self):
        d=example_running()
        r=evaluate(model='D_+2',stage_folder=stage(self.root,'D_+2'),running_doc=d)
        responses={'model':'D_+2',
                   'C5_joint_scalar_finite_bubble_per_N_gev_inverse':r['hard_finite_scalar_gev_inverse'],
                   'C5_EFT1_induced_leading_log_per_N_gev_inverse':r['direct_eft1_llss_log_gev_inverse'],
                   'C5_LLSS_total_one_loop_per_N_gev_inverse':r['c5_hard_finite_plus_direct_log_subset_gev_inverse']}
        path=self.root/'reference.json'
        path.write_text(json.dumps({'model':'D_+2','complete_one_loop_C5_certified':False,
                                    'response':responses}),encoding='utf-8')
        parity=compare_archived_v6(r,path)
        self.assertEqual(parity['status'],'SourceBackedLLSSKernelAgreement')

    def test_reference_mismatch_not_silenced(self):
        d=example_running()
        r=evaluate(model='D_+2',stage_folder=stage(self.root,'D_+2'),running_doc=d)
        zero={'real':np.zeros((3,3)).tolist(),'imag':np.zeros((3,3)).tolist()}
        responses={'model':'D_+2',
                   'C5_joint_scalar_finite_bubble_per_N_gev_inverse':zero,
                   'C5_EFT1_induced_leading_log_per_N_gev_inverse':zero,
                   'C5_LLSS_total_one_loop_per_N_gev_inverse':zero}
        path=self.root/'wrong.json'
        path.write_text(json.dumps({'model':'D_+2','complete_one_loop_C5_certified':False,
                                    'response':responses}),encoding='utf-8')
        self.assertEqual(compare_archived_v6(r,path)['status'],
                         'SourceBackedLLSSKernelMismatch')


# General t3 bc covariance

"""Stage24 exact SU2 covariance, source integrity, and source-phase-aware checks."""
import copy
from pathlib import Path

import pytest
import sympy as sp

from validation.conventions.group_theory.bc_quartic_covariance import OLD, bc_quartic_remainder_covariance_PROPOSED as PROPOSED, bc_quartic_remainder_covariance_FIELDS as FIELDS, MODELS, bc_quartic_remainder_covariance_covariance as covariance, bc_quartic_remainder_covariance_components as components, calculate, group_blocks, global_doublet_scan, run
from validation.rge.native_quartic_action import verify_generalt3bc_quartic_native_invariants_verify as verify


@pytest.mark.parametrize('name',sorted(PROPOSED))
def test_native_quartic_is_not_su2_covariant(name):
    audit = covariance(OLD[name],FIELDS[name])
    assert not audit['su2_covariant']
    assert audit['nonzero_residuals_T1_T2_T3'][0] > 0
    assert audit['nonzero_residuals_T1_T2_T3'][2] > 0


@pytest.mark.parametrize('name',sorted(PROPOSED))
def test_proposed_tensor_is_su2_covariant_and_nonzero(name):
    audit = covariance(PROPOSED[name],FIELDS[name])
    assert audit['su2_covariant']
    assert audit['nonzero_residuals_T1_T2_T3'] == [0,0,0]
    assert any(components(PROPOSED[name]).values())


def test_tensors_are_different_and_source_has_four_exact_replacements():
    assert len(PROPOSED) == 4 and set(PROPOSED) == set(OLD) == set(FIELDS)
    for sym in OLD:
        assert any(sp.simplify(components(OLD[sym])[k]-components(PROPOSED[sym])[k]) != 0
                   for k in components(OLD[sym]))


def test_live_verifier_rejects_incomplete_evidence():
    with pytest.raises(ValueError, match='Invalid Wolfram'):
        verify({'totals':{'old_non_covariant_slots':8},
                'physical_coupling_mapping_certified':False}, {})


def test_live_verifier_rejects_incorrect_native_component():
    wl = {'format':'stage24-live-rgbeta-bc-other-quartic-covariance-v1',
          'physical_coupling_mapping_certified':False,'models':{
          m:{s:{'native':{'su2_covariant':False,
                          'nonzero_residual_components_by_generator':[1,0,1],
                          'component_tensor_flat_inputform':['0']*16},
                'proposed':{'su2_covariant':True,
                            'nonzero_residual_components_by_generator':[0,0,0],
                            'component_tensor_flat_inputform':['0']*16}}
             for s in PROPOSED} for m in MODELS}}
    with pytest.raises(ValueError, match='component tensor mismatch'):
        verify({'totals':{'old_non_covariant_slots':8},
                'physical_coupling_mapping_certified':False}, wl)


def test_current_input_integration_if_present():
    folder = Path('output/general_t3_stage22')
    required = ['matchete_tensors.json','rgbeta_native_declarations.json',
                'rgbeta_native_invariants.json','stage22_aligned_geometry_diagnostics.json']
    if not all((folder/name).exists() for name in required):
        pytest.skip('Actual corrected Stage22 evidence is not available')
    try:
        result = run(folder)
    except ValueError as exc:
        if 'stale or unexpectedly changed source expression' in str(exc):
            pytest.skip('Historical Stage24 audit requires pre-four-invariant source')
        raise
    assert result['totals']['old_non_covariant_slots'] == 8
    assert all(not x['global_basis_scan']['common_global_basis_exists']
               for x in result['models'].values())


def test_synthetic_post_110101_evidence_has_eight_exact_candidate_matches(tmp_path):
    """Only a pre-Stage24 native export can exercise this historical witness."""
    import hashlib
    import json
    from validation.conventions.group_theory.rgbeta_geometry import analyze
    from validation.rge.native_quartic_action import INPUTS, CORRECTED, CORRECTED_FUNCTION
    from validation.rge.native_quartic_action import quartic_prefactor_audit_compact as compact
    src = Path('output/general_t3_stage22')
    if not all((src/f).is_file() for f in INPUTS[:3]):
        pytest.skip('No saved Stage22 native evidence for synthetic regression fixture')
    data = {f:json.loads((src/f).read_text(encoding='utf-8-sig')) for f in INPUTS[:3]}
    # This test deliberately inspects the *pre*-Stage24 quartet.  After the
    # genuine native correction there is no historical OLD witness to audit.
    current = [row['native_invariant_expression_inputform']
               for m in MODELS
               for row in data[INPUTS[2]]['models'][m]['invariants']
               if row['symbol'] in OLD]
    if len(current) != 8:
        raise AssertionError('Expected eight B/C reused-invariant slots')
    if any(compact(expr) != OLD[name]
           for m in MODELS
           for name in OLD
           for expr in [next(x['native_invariant_expression_inputform']
                             for x in data[INPUTS[2]]['models'][m]['invariants']
                             if x['symbol'] == name)]):
        pytest.skip('Native input is post-Stage24: pre-correction synthetic fixture is inapplicable')
    for model in MODELS:
        for row in data[INPUTS[1]]['models'][model]['declarations']:
            if row['symbol'] == 'lambdaHHdagS1barS2barCross':
                row['invariant_inputform'] = CORRECTED_FUNCTION.replace('&',' & ')
        for row in data[INPUTS[2]]['models'][model]['invariants']:
            if row['symbol'] == 'lambdaHHdagS1barS2barCross':
                row['native_invariant_expression_inputform'] = CORRECTED
                row['native_invariant_function_inputform'] = CORRECTED_FUNCTION.replace('&',' & ')
    for f,v in data.items():
        (tmp_path/f).write_text(json.dumps(v,indent=2)+'\n',encoding='utf-8')
    geometry = analyze(data[INPUTS[0]],data[INPUTS[2]],data[INPUTS[1]])
    geometry['input_sha256'] = {
        f:hashlib.sha256((tmp_path/f).read_bytes()).hexdigest() for f in INPUTS[:3]}
    (tmp_path/INPUTS[3]).write_text(json.dumps(geometry,indent=2)+'\n',encoding='utf-8')
    result = run(tmp_path)
    assert result['totals'] == {
        'models':2,'old_non_covariant_slots':8,'proposed_covariant_slots':8,
        'proposed_exact_matchete_1d_matches':8,
        'restricted_global_I_or_J_basis_exists':False}
    assert all(g['global_basis_scan']['choices'] == 8 for g in result['models'].values())
    assert all(g['global_basis_scan']['maximum_aligned_blocks'] == 5
               for g in result['models'].values())
    altered = copy.deepcopy(data[INPUTS[2]])
    for x in altered['models']['B_-1']['invariants']:
        if x['symbol'] == 'lambdaS1bar2S2bar2':
            x['native_invariant_expression_inputform'] = PROPOSED['lambdaS1bar2S2bar2']
    with pytest.raises(ValueError, match='stale or unexpectedly changed'):
        calculate(data[INPUTS[0]],altered,
                  {'totals':{'slots':50,'blocks':46},
                   'signed_physical_coupling_map_certified':False})
