"""Trajectories regression checks."""
from __future__ import annotations

# T3 trajectory

import unittest
import numpy as np

from Numerical.State import SMNumericalState, T3Representation, T3UVState
from Numerical.Pipeline import (
    continue_with_weinberg_running,
    run_renormalisable_t3_trajectory,
)


def _uv_state() -> T3UVState:
    return T3UVState(
        mu_gev=1.0e12,
        representation=T3Representation(1, 3, 2, 0),
        sm=SMNumericalState(
            gY=0.36, g2=0.65, g3=1.05, lambdaH=0.25,
            yu=np.diag([1.0e-5, 7.0e-3, 0.85]).astype(complex),
            yd=np.diag([2.0e-5, 4.0e-4, 1.8e-2]).astype(complex),
            ye=np.diag([3.0e-6, 6.0e-4, 1.0e-2]).astype(complex),
        ),
        y1=np.diag([0.05, 0.07, 0.09]).astype(complex),
        y2=np.diag([0.04, 0.06, 0.08]).astype(complex),
        MF=np.diag([1.0e10, 1.1e10, 1.2e10]).astype(complex),
        mS1Sq=(8.0e9) ** 2, mS2Sq=(7.0e9) ** 2,
        lambdaS1=0.10, lambdaS2=0.12, lambdaH1=0.02, lambdaH2=0.03,
        lambda12=0.01, lambdaT3=0.005 + 0.002j,
        lambdaH2Adj=0.004, lambdaS2Adj=0.006,
    ).validated()


def _uv_payload(state: T3UVState) -> dict:
    betas = {
        "gY": "(59*gY^3)/6", "g2": "-1/2*g2^3", "g3": "-7*g3^3",
        "yu": "Matrix[yu][gen[$i], gen[$j]]",
        "yd": "Matrix[yd][gen[$i], gen[$j]]",
        "ye": "Matrix[ye][gen[$i], gen[$j]]",
        "y1": "Matrix[y1][gen[$i], heavy[$j]]",
        "y2": "Matrix[y2][gen[$i], heavy[$j]]",
        "MF": "Matrix[MF][heavy[$i], heavy[$j]]",
        "mS1Sq": "2*mS1Sq", "mS2Sq": "2*mS2Sq",
        "lambdaH": "lambdaH^2", "lambdaS1": "lambdaS1^2",
        "lambdaS2": "lambdaS2^2 + lambdaS2Adj^2",
        "lambdaH1": "lambdaH1*lambdaH", "lambdaH2": "lambdaH2*lambdaH",
        "lambda12": "lambda12*(lambdaS1 + lambdaS2)",
        "lambdaT3": "lambdaT3*(lambdaH + lambdaH2Adj)",
        "lambdaH2Adj": "lambdaH2Adj*lambdaH",
        "lambdaS2Adj": "lambdaS2Adj*lambdaS2",
    }
    return {
        "status": "Success",
        "metadata": {
            "SharedScalar": False, "dS1": state.representation.d_s1,
            "dS2": state.representation.d_s2, "dF": state.representation.d_f,
            "alpha": state.representation.alpha,
            "ReportBetaConvention": "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g",
        },
        "report_betas": betas,
    }


def _eft1_payload(state: T3UVState) -> dict:
    betas = {
        "gY": "(43*gY^3)/6", "g2": "-2*g2^3", "g3": "-7*g3^3",
        "yu": "Matrix[yu][gen[$i], gen[$j]]",
        "yd": "Matrix[yd][gen[$i], gen[$j]]",
        "ye": "Matrix[ye][gen[$i], gen[$j]]",
        "mS1Sq": "2*mS1Sq + lambda12*mS2Sq",
        "mS2Sq": "2*mS2Sq + lambda12*mS1Sq",
        "lambdaH": "lambdaH^2 + lambdaH1^2 + lambdaH2^2",
        "lambdaS1": "lambdaS1^2", "lambdaS2": "lambdaS2^2 + lambdaS2Adj^2",
        "lambdaH1": "lambdaH1*lambdaH", "lambdaH2": "lambdaH2*lambdaH",
        "lambda12": "lambda12*(lambdaS1 + lambdaS2)",
        "lambdaT3": "lambdaT3*(lambdaH + lambdaH2Adj)",
        "lambdaH2Adj": "lambdaH2Adj*lambdaH",
        "lambdaS2Adj": "lambdaS2Adj*lambdaS2",
    }
    return {
        "status": "Success",
        "metadata": {
            "SharedScalar": False, "dS": None,
            "dS1": state.representation.d_s1, "dS2": state.representation.d_s2,
            "dF": state.representation.d_f, "alpha": state.representation.alpha,
            "IntegratedField": "F", "ActiveBSMFields": ["S1", "S2"],
            "ReportBetaConvention": "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g",
        },
        "report_betas": betas,
    }


class T3TrajectoryTests(unittest.TestCase):
    def test_complete_renormalisable_path(self) -> None:
        state = _uv_state()
        trajectory = run_renormalisable_t3_trajectory(
            state, _uv_payload(state), _eft1_payload(state),
            mu_fermion_threshold_gev=1.0e10,
            mu_scalar_threshold_gev=7.0e9,
        )
        self.assertEqual(trajectory.uv.mu_initial_gev, 1.0e12)
        self.assertEqual(trajectory.uv.mu_final_gev, 1.0e10)
        self.assertEqual(trajectory.eft1.mu_initial_gev, 1.0e10)
        self.assertEqual(trajectory.eft1.mu_final_gev, 7.0e9)
        self.assertEqual(trajectory.final_sm_boundary.mu_gev, 7.0e9)
        self.assertFalse(hasattr(trajectory.eft1_initial_state, "MF"))

    def test_threshold_diagnostics_are_retained(self) -> None:
        state = _uv_state()
        trajectory = run_renormalisable_t3_trajectory(
            state, _uv_payload(state), _eft1_payload(state),
            mu_fermion_threshold_gev=1.0e10,
            mu_scalar_threshold_gev=7.0e9,
        )
        self.assertEqual(trajectory.fermion_threshold.masses_gev.shape, (3,))
        self.assertEqual(len(trajectory.scalar_threshold.masses_gev), 2)

    def test_explicit_save_scales_survive_both_segments(self) -> None:
        state = _uv_state()
        trajectory = run_renormalisable_t3_trajectory(
            state, _uv_payload(state), _eft1_payload(state),
            mu_fermion_threshold_gev=1.0e10,
            mu_scalar_threshold_gev=7.0e9,
            uv_save_scales_gev=[1.0e12, 1.0e11, 1.0e10],
            eft1_save_scales_gev=[1.0e10, 8.0e9, 7.0e9],
        )
        np.testing.assert_allclose(trajectory.uv.mu_gev, [1.0e12, 1.0e11, 1.0e10])
        np.testing.assert_allclose(trajectory.eft1.mu_gev, [1.0e10, 8.0e9, 7.0e9])

    def test_non_descending_thresholds_are_rejected(self) -> None:
        state = _uv_state()
        with self.assertRaisesRegex(ValueError, "mu_UV > mu_F > mu_S"):
            run_renormalisable_t3_trajectory(
                state, _uv_payload(state), _eft1_payload(state),
                mu_fermion_threshold_gev=5.0e9,
                mu_scalar_threshold_gev=7.0e9,
            )

    def test_weinberg_continuation_uses_scalar_boundary(self) -> None:
        state = _uv_state()
        trajectory = run_renormalisable_t3_trajectory(
            state, _uv_payload(state), _eft1_payload(state),
            mu_fermion_threshold_gev=1.0e10,
            mu_scalar_threshold_gev=7.0e9,
        )
        c5 = np.array(
            [[1.0e-14, 2.0e-15, 0.0],
             [2.0e-15, 3.0e-14, 1.0e-15],
             [0.0, 1.0e-15, 5.0e-14]],
            dtype=complex,
        )
        full = continue_with_weinberg_running(trajectory, c5, 6.0e9)
        self.assertEqual(full.weinberg.mu_initial, 7.0e9)
        self.assertEqual(full.weinberg.mu_final, 6.0e9)
        np.testing.assert_allclose(full.c5_at_scalar_threshold, c5)

    def test_low_scale_must_be_below_scalar_threshold(self) -> None:
        state = _uv_state()
        trajectory = run_renormalisable_t3_trajectory(
            state, _uv_payload(state), _eft1_payload(state),
            mu_fermion_threshold_gev=1.0e10,
            mu_scalar_threshold_gev=7.0e9,
        )
        with self.assertRaisesRegex(ValueError, "mu_low < mu_S"):
            continue_with_weinberg_running(
                trajectory, np.eye(3, dtype=complex) * 1.0e-14, 8.0e9
            )

# General t3 numerical stage4

"""Stage 4 integration tests; synthetic states and conditional B/C reports only.

Requires native project modules. No missing matching coefficient is generated.
"""

from dataclasses import replace
import unittest

import numpy as np

from Numerical.State import SMNumericalState, T3Representation, T3UVState
from Numerical.Pipeline import build_intermediate_scalar_boundary
from Numerical.running.SMEFT import SMWeinbergInitialConditions
from validation.rge.background.GeneralT3ScalarRGState import GeneralT3ScalarRGState
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import Callback
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import EFTHandoffController
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import generalt3efthandoffcontroller__ThresholdEvent as ThresholdEvent
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import HandoffContractError
from validation.rge.background.GeneralT3ScalarRGState import bridge_native_state
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import EXPECTED_BC_MASSES_EV
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import bc_wilson_block
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import check_bc_conditional_report
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import check_neutrino_matrix
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import complex_matrix_payload
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import validate_bc_wilson_tensor
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import validate_c5


def sm():
    diag = np.diag([1e-5,0.01,1.]).astype(complex)
    return SMNumericalState(gY=0.35,g2=0.65,g3=1.16,lambdaH=0.13,
                            yu=diag,yd=diag*.1,ye=diag*.01).validated()


def uv(alpha=-4):
    return T3UVState(mu_gev=1e7,
        representation=T3Representation(d_s1=1,d_s2=3,d_f=2,alpha=alpha),
        sm=sm(), y1=np.eye(3,dtype=complex)*0.02,
        y2=np.eye(3,dtype=complex)*0.03,
        MF=np.diag([1e5,1.1e5,1.2e5]).astype(complex),
        mS1Sq=1.2e6,mS2Sq=1.1e6,
        lambdaS1=0.03,lambdaS2=0.04,lambdaH1=0.01,lambdaH2=0.02,
        lambda12=0.05,lambdaT3=0.002+0.001j,
        lambdaH2Adj=0.006,lambdaS2Adj=0.007).validated()


def make_c5():
    return np.array([[1e-15, 0.3e-15j, 0],
                     [0.3e-15j, -2e-15, 0.2e-15],
                     [0,0.2e-15,3e-15]],dtype=complex)


def pair(z):
    a=np.asarray(z,dtype=complex)
    return {'real':a.real.tolist(),'imag':a.imag.tolist()}


def synthetic_report(model):
    # The synthetic test report reproduces the saved benchmark spectrum by
    # construction. It is NEVER used as a replacement for actual B/C reports.
    masses=np.asarray(EXPECTED_BC_MASSES_EV[model],dtype=float)
    matrix=np.diag(masses)
    c5=-2*matrix/(246.22**2*1e9)
    return {
        'format':'t3-bc-conditional-sequential-hx-to-sm-v1',
        'status':'EFT2HXRunningXCrossingSMWeinbergConditionalFiniteScalarMatchingMissing',
        'model':model,'mu_Y_gev':1190.,'mu_X_corrected_gev':1030.,
        'C5_at_X_tree_gev_inverse':pair(c5),
        'C5_at_100gev_gev_inverse':pair(c5),
        'mnu_at_100gev_ev':pair(matrix),
        'takagi_masses_ev_descending':masses.tolist(),
        'finite_Y_threshold_delta_C_computed':False,
        'finite_X_threshold_delta_C5_computed':False,
        'full_sequential_matching_performed':False,
        'physical_neutrino_mass_prediction_certified':False,
        'finite_threshold_corrections_status':'BOTH_MISSING_NOT_PHYSICAL_ZERO',
        'leading_log_sequential_candidate_completed':True,
    }


class TestStage4NumericalInterfaces(unittest.TestCase):
    def test_uv_roundtrip_preserves_native_complex_blocks(self):
        native=uv()
        bridge=bridge_native_state('A_-4',native,stage='UV_A',
              active_particles=('fermion:2','fermion:1','fermion:0','scalar:S1','scalar:S2'))
        self.assertIn('MF',bridge.state.parameters)
        self.assertEqual(bridge.state.parameters['MF'].shape,(3,3))
        self.assertEqual(bridge.contract.parameters[0].name,'gY')
        restored=bridge.restore(bridge.state).native
        np.testing.assert_array_equal(restored.MF,native.MF)
        np.testing.assert_array_equal(restored.sm.ye,native.sm.ye)
        self.assertEqual(restored.lambdaT3,native.lambdaT3)

    def test_native_model_mismatch_rejected(self):
        with self.assertRaises(HandoffContractError):
            bridge_native_state('D_+2',uv(),stage='UV_A',active_particles=('fermion:2',))

    def test_uv_mutation_roundtrips_at_new_scale_without_matching(self):
        b=bridge_native_state('A_-4',uv(),stage='UV_A',active_particles=('fermion:2',))
        x=dict(b.state.parameters)
        x['MF']=np.diag([111.,222.,333.]).astype(complex)
        restored=b.restore(replace(b.state,mu_gev=9e6,parameters=x))
        self.assertEqual(restored.native.mu_gev,9e6)
        np.testing.assert_array_equal(np.diag(restored.native.MF),[111,222,333])

    def test_explicit_mu2_sidecar_roundtrip(self):
        z=930.+17.j
        b=bridge_native_state('A_-2',uv(alpha=-2),stage='UV_A_m2',
                              active_particles=('fermion:2',),
                              quadratic_kind='self_s2',quadratic_mu2_gev2=z)
        self.assertEqual(b.state.parameters['mu2'],z)
        self.assertEqual(b.restore(b.state).quadratic_mu2_gev2,z)
        self.assertEqual(b.contract.parameters[-1].units,'GeV^2')

    def test_wrong_mu2_contract_rejected(self):
        with self.assertRaises(HandoffContractError):
            bridge_native_state('A_-2',uv(alpha=-2),stage='UV',active_particles=(),
                                quadratic_kind='self_s2')
        with self.assertRaises(HandoffContractError):
            bridge_native_state('A_-4',uv(),stage='UV',active_particles=(),
                                quadratic_mu2_gev2=1j)

    def test_eft1_state_roundtrips_original_source(self):
        native=build_intermediate_scalar_boundary(uv())
        b=bridge_native_state('A_-4',native,stage='EFT1_A',
                             active_particles=('scalar:S1','scalar:S2'))
        self.assertNotIn('MF',b.state.parameters)
        self.assertEqual(b.source_kind,'eft1')
        restored=b.restore(b.state).native
        np.testing.assert_array_equal(restored.sm.yu,native.sm.yu)
        self.assertEqual(restored.lambdaT3,native.lambdaT3)

    def test_general_scalar_registry_roundtrip(self):
        # Use the actual registry when present. It is source material, not a
        # substitute hand-written inventory. Missing registry skips this test.
        from pathlib import Path
        from validation.rge.background.GeneralT3ScalarRGState import load_registry
        registry_path=Path(__file__).resolve().parents[2]/'RGE/running/rgbeta/QuarticRegistry.json'
        if not registry_path.is_file():
            self.skipTest('Candidate RGBeta quartic registry not installed')
        registry=load_registry(registry_path)
        extras={entry['name']:0.002+0.001j
                for entry in registry['models']['A_+0']['new_rgbeta_symbols']}
        g=GeneralT3ScalarRGState(uv(alpha=0),extras).validated(registry)
        b=bridge_native_state('A_+0',g,stage='UV_A0',active_particles=('fermion:2',),
                              registry=registry,quadratic_kind='self_s1',
                              quadratic_mu2_gev2=300.+9j)
        restored=b.restore(b.state)
        self.assertEqual(restored.quadratic_mu2_gev2,300+9j)
        self.assertEqual(restored.native.extra,g.extra)

    def test_final_sm_weinberg_native_k_to_c5_roundtrip(self):
        orig=SMWeinbergInitialConditions(gY=.35,g2=.65,g3=1.16,lambdaH=.13,
               ye=sm().ye,yu=sm().yu,yd=sm().yd,K=make_c5()).validated()
        b=bridge_native_state('B_-1',orig,stage='SM_W',active_particles=(),mu_gev=100.,
                    c5_operator_basis='saved conditional project Weinberg',
                    c5_normalization='mnu=-(v^2/2)C5')
        np.testing.assert_array_equal(b.state.wilson['C5'],orig.K)
        np.testing.assert_array_equal(b.restore(b.state).native.K,orig.K)
        self.assertEqual(b.source_kind,'sm_weinberg')

    def test_final_sm_c5_missing_provenance_fails_closed(self):
        orig=SMWeinbergInitialConditions(gY=.35,g2=.65,g3=1.16,lambdaH=.13,
               ye=sm().ye,yu=sm().yu,yd=sm().yd,K=make_c5())
        with self.assertRaises(HandoffContractError):
            bridge_native_state('B_-1',orig,stage='SM',active_particles=(),mu_gev=100.)

    def test_complex_symmetric_c5_and_native_takagi(self):
        x=check_neutrino_matrix(make_c5())
        self.assertEqual(x.masses_ev_descending.shape,(3,))
        self.assertLess(x.takagi_residual,1e-7)
        self.assertLess(x.svd_max_relative_error,1e-7)
        self.assertFalse(np.allclose(x.neutrino_mass_gev,x.neutrino_mass_gev.conj().T,
                                     rtol=1e-12,atol=0))

    def test_c5_small_scale_antisymmetric_part_rejected(self):
        matrix=make_c5()
        matrix[1,0]+=1e-16
        with self.assertRaises(HandoffContractError):
            validate_c5(matrix)

    def test_wilson_tensor_shape_and_pair_exchange(self):
        z=np.zeros((3,3,8,8,6),dtype=complex)
        z[1,2,0,4,2]=3+2j
        z[2,1,0,4,2]=3+2j
        z[1,2,4,0,2]=3+2j
        z[2,1,4,0,2]=3+2j
        np.testing.assert_array_equal(validate_bc_wilson_tensor(z),z)
        spec=bc_wilson_block('C_BC',8,operator_basis='one-generation L/eC conditional',
                             normalization='source tensor entry conventions',mass_dimension=-1)
        self.assertEqual(spec.shape,z.shape)
        z[1,2,0,4,2]+=0.1
        with self.assertRaises(HandoffContractError):
            validate_bc_wilson_tensor(z)

    def test_wilson_tensor_wrong_shapes_rejected(self):
        for x in (np.zeros((3,3,8,8)),np.zeros((3,3,10,10,6)),
                  np.zeros((3,3,8,8,5))):
            with self.subTest(shape=x.shape),self.assertRaises(HandoffContractError):
                validate_bc_wilson_tensor(x)
        with self.assertRaises(HandoffContractError):
            bc_wilson_block('C',8,operator_basis='',normalization='',mass_dimension=-1)

    def test_synthetic_report_checks_both_benchmarks(self):
        for model in EXPECTED_BC_MASSES_EV:
            with self.subTest(model=model):
                out=check_bc_conditional_report(synthetic_report(model),expected_model=model)
                self.assertFalse(out['physical_neutrino_mass_prediction_certified'])

    def test_c5_report_tampering_or_false_certification_rejected(self):
        record=synthetic_report('B_-1')
        record['finite_X_threshold_delta_C5_computed']=True
        with self.assertRaises(HandoffContractError):
            check_bc_conditional_report(record)
        record=synthetic_report('B_-1')
        record['C5_at_100gev_gev_inverse']['real'][0][1]=1e-15
        with self.assertRaises(HandoffContractError):
            check_bc_conditional_report(record)

    def test_no_physical_matching_registered_handoff_stops(self):
        b=bridge_native_state('A_-4',uv(),stage='UV_only',
                              active_particles=('fermion:2','fermion:1','fermion:0',
                                                'scalar:S1','scalar:S2'))
        ctl=EFTHandoffController()
        ctl.add_stage(b.contract)
        evt=(ThresholdEvent('fermion:2','fermion',125000.,'next_unknown'),)
        outcome=ctl.run(b.state,evt,final_scale_gev=1000.)
        self.assertEqual(outcome.status,'Blocked')
        self.assertIn('Missing RG running',outcome.reason)
        self.assertEqual(outcome.state.mu_gev,1e7)
        self.assertFalse(outcome.physical_matching_certified)

    def test_report_real_imag_encoding_rejected_if_malformed(self):
        with self.assertRaises(HandoffContractError):
            complex_matrix_payload({'real':[[1]],'imag':[[2]]},shape=(3,3))

# General uv payload integration

"""Batch 2: native general-RGBeta payload acceptance by the existing UV evaluator."""
import numpy as np
import pytest
from Numerical.State import SMNumericalState, T3Representation, T3UVState
from Numerical.State import pack_uv_state
from Numerical.running import evaluate_rgbeta_payload, derivative_from_rgbeta_payload


def state():
    z = np.zeros((3, 3), complex)
    sm = SMNumericalState(.35, .65, 1.2, .13, z, z, z)
    return T3UVState(
        1e7, T3Representation(1, 3, 2, -2), sm,
        z, z, np.eye(3, dtype=complex) * 1e5,
        1e6, 4e6, .1, .2, .3, .4, .5, .01+.02j,
        lambdaH2Adj=.02, lambdaS2Adj=.03,
        general_couplings={
            'lambdaT3GeneralQ000004I1': .02+.03j,
            'muT3GeneralS2Sq': 1.5+2.5j,
            'y2Conj': np.eye(3, dtype=complex)*(.01+.04j),
        },
    )


def payload(s):
    _, layout = pack_uv_state(s)
    return {
        'format': 'general-t3-quadratic-rgbeta-experimental-v1',
        'status': 'SuccessCandidateMassBeta',
        'metadata': {
            'SharedScalar': False, 'dS1': 1, 'dS2': 3, 'dF': 2, 'alpha': -2,
            'GeneralScalarStage': 'UV',
            'ReportBetaConvention': '16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g',
        },
        'report_betas': {name: ('0*y2Conj' if name == 'y2Conj' else
                                '0*MF' if name == 'MF' else
                                '0*y1' if name == 'y1' else
                                '0*y2' if name == 'y2' else
                                '0*yu' if name == 'yu' else
                                '0*yd' if name == 'yd' else
                                '0*ye' if name == 'ye' else '0')
                         for name in layout.names},
    }


def test_general_payload_accepted_and_derivative_shape():
    s = state()
    p = payload(s)
    values = evaluate_rgbeta_payload(p, s)
    assert set(values) == set(pack_uv_state(s)[1].names)
    dy, layout = derivative_from_rgbeta_payload(p, s)
    assert dy.shape == (layout.size,)
    np.testing.assert_allclose(dy, 0.0)


def test_general_payload_rejects_missing_extra_beta():
    s = state()
    p = payload(s)
    del p['report_betas']['muT3GeneralS2Sq']
    with pytest.raises(ValueError, match='missing state variables'):
        evaluate_rgbeta_payload(p, s)


def test_general_payload_rejects_incorrect_stage():
    s = state()
    p = payload(s)
    p['metadata']['GeneralScalarStage'] = 'EFT1'
    with pytest.raises(ValueError, match='UV-stage'):
        evaluate_rgbeta_payload(p, s)


def test_restricted_payload_remains_strict():
    s = state()
    p = payload(s)
    p['format'] = 'legacy'
    with pytest.raises(ValueError, match='status is not Success'):
        evaluate_rgbeta_payload(p, s)

# Scalar only transport metadata

"""Regression for the direct-Weinberg transport summary schema."""
from pathlib import Path
from types import SimpleNamespace

from RGE.running.IntermediateEFTRunning import _record_full_flavor_success


def test_transport_summary_uses_nested_scales_and_real_term_count(tmp_path: Path):
    record = SimpleNamespace(summary={}, output_dir=tmp_path)
    paths = {
        name: tmp_path / "data" / filename
        for name, filename in {
            "flavor_seed": "flavor_seed.json",
            "flavor_transport": "flavor_transport.json",
            "insertion": "insertion.wl",
            "final_c5": "final_c5.json",
        }.items()
    }
    transport = {
        "status": "Success",
        "scales": {"mu_high": "MF", "mu_low": "MS", "log_ratio": "log(MS/MF)"},
        "running_corrections": {"Weinberg": {"terms": [{"source": "C12"}]}},
    }
    _record_full_flavor_success(
        record, paths,
        flavor_seed={"status": "Success"},
        flavor_transport=transport,
        insertion={"status": "Success"},
        resume={"status": "Success"},
        final_c5={
            "status": "Success",
            "combined": {"ready_for_physical_majorana_numerics": True},
            "direct_running": {"entries": [{}]},
        },
    )
    s = record.summary
    assert s["EFT1FullFlavorBridgeStatus"] == "Success"
    assert s["EFT1WilsonTransportMuHigh"] == "MF"
    assert s["EFT1WilsonTransportMuLow"] == "MS"
    assert s["EFT1WilsonTransportLogRatio"] == "log(MS/MF)"
    assert s["EFT1WilsonTransportCorrectionCount"] == 1
    assert s["FinalWeinbergDirectRunningTermCount"] == 1
