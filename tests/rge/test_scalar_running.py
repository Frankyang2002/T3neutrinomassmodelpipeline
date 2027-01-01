"""Scalar running regression checks."""
from __future__ import annotations

# Intermediate scalar boundary

import unittest

import numpy as np

from Numerical.State import (
    SMNumericalState,
    T3Representation,
    T3UVState,
)
from Numerical.Pipeline import (
    continue_with_weinberg_running,
    run_renormalisable_t3_trajectory,
)


def _uv_state() -> T3UVState:
    return T3UVState(
        mu_gev=1.0e12,
        representation=T3Representation(1, 3, 2, 0),
        sm=SMNumericalState(
            gY=0.36,
            g2=0.65,
            g3=1.05,
            lambdaH=0.25,
            yu=np.diag([1.0e-5, 7.0e-3, 0.85]).astype(complex),
            yd=np.diag([2.0e-5, 4.0e-4, 1.8e-2]).astype(complex),
            ye=np.diag([3.0e-6, 6.0e-4, 1.0e-2]).astype(complex),
        ),
        y1=np.diag([0.05, 0.07, 0.09]).astype(complex),
        y2=np.diag([0.04, 0.06, 0.08]).astype(complex),
        MF=np.diag([1.0e10, 1.1e10, 1.2e10]).astype(complex),
        mS1Sq=(8.0e9) ** 2,
        mS2Sq=(7.0e9) ** 2,
        lambdaS1=0.10,
        lambdaS2=0.12,
        lambdaH1=0.02,
        lambdaH2=0.03,
        lambda12=0.01,
        lambdaT3=0.005 + 0.002j,
        lambdaH2Adj=0.004,
        lambdaS2Adj=0.006,
    ).validated()


def _uv_payload(state: T3UVState) -> dict:
    betas = {
        "gY": "(59*gY^3)/6",
        "g2": "-1/2*g2^3",
        "g3": "-7*g3^3",
        "yu": "Matrix[yu][gen[$i], gen[$j]]",
        "yd": "Matrix[yd][gen[$i], gen[$j]]",
        "ye": "Matrix[ye][gen[$i], gen[$j]]",
        "y1": "Matrix[y1][gen[$i], heavy[$j]]",
        "y2": "Matrix[y2][gen[$i], heavy[$j]]",
        "MF": "Matrix[MF][heavy[$i], heavy[$j]]",
        "mS1Sq": "2*mS1Sq",
        "mS2Sq": "2*mS2Sq",
        "lambdaH": "lambdaH^2",
        "lambdaS1": "lambdaS1^2",
        "lambdaS2": "lambdaS2^2 + lambdaS2Adj^2",
        "lambdaH1": "lambdaH1*lambdaH",
        "lambdaH2": "lambdaH2*lambdaH",
        "lambda12": "lambda12*(lambdaS1 + lambdaS2)",
        "lambdaT3": "lambdaT3*(lambdaH + lambdaH2Adj)",
        "lambdaH2Adj": "lambdaH2Adj*lambdaH",
        "lambdaS2Adj": "lambdaS2Adj*lambdaS2",
    }
    return {
        "status": "Success",
        "metadata": {
            "SharedScalar": False,
            "dS1": state.representation.d_s1,
            "dS2": state.representation.d_s2,
            "dF": state.representation.d_f,
            "alpha": state.representation.alpha,
            "ReportBetaConvention": (
                "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"
            ),
        },
        "report_betas": betas,
    }


def _intermediate_payload(state: T3UVState) -> dict:
    betas = {
        "gY": "(43*gY^3)/6",
        "g2": "-2*g2^3",
        "g3": "-7*g3^3",
        "yu": "Matrix[yu][gen[$i], gen[$j]]",
        "yd": "Matrix[yd][gen[$i], gen[$j]]",
        "ye": "Matrix[ye][gen[$i], gen[$j]]",
        "mS1Sq": "2*mS1Sq + lambda12*mS2Sq",
        "mS2Sq": "2*mS2Sq + lambda12*mS1Sq",
        "lambdaH": "lambdaH^2 + lambdaH1^2 + lambdaH2^2",
        "lambdaS1": "lambdaS1^2",
        "lambdaS2": "lambdaS2^2 + lambdaS2Adj^2",
        "lambdaH1": "lambdaH1*lambdaH",
        "lambdaH2": "lambdaH2*lambdaH",
        "lambda12": "lambda12*(lambdaS1 + lambdaS2)",
        "lambdaT3": "lambdaT3*(lambdaH + lambdaH2Adj)",
        "lambdaH2Adj": "lambdaH2Adj*lambdaH",
        "lambdaS2Adj": "lambdaS2Adj*lambdaS2",
    }
    return {
        "status": "Success",
        "metadata": {
            "SharedScalar": False,
            "dS": None,
            "dS1": state.representation.d_s1,
            "dS2": state.representation.d_s2,
            "dF": state.representation.d_f,
            "alpha": state.representation.alpha,
            "IntegratedField": "F",
            "ActiveBSMFields": ["S1", "S2"],
            "ReportBetaConvention": (
                "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"
            ),
        },
        "report_betas": betas,
    }


class T3TrajectoryTests(unittest.TestCase):
    def test_complete_renormalisable_path(self) -> None:
        state = _uv_state()
        trajectory = run_renormalisable_t3_trajectory(
            state,
            _uv_payload(state),
            _intermediate_payload(state),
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
            state,
            _uv_payload(state),
            _intermediate_payload(state),
            mu_fermion_threshold_gev=1.0e10,
            mu_scalar_threshold_gev=7.0e9,
        )
        self.assertEqual(trajectory.fermion_threshold.masses_gev.shape, (3,))
        self.assertEqual(len(trajectory.scalar_threshold.masses_gev), 2)

    def test_explicit_save_scales_survive_both_segments(self) -> None:
        state = _uv_state()
        trajectory = run_renormalisable_t3_trajectory(
            state,
            _uv_payload(state),
            _intermediate_payload(state),
            mu_fermion_threshold_gev=1.0e10,
            mu_scalar_threshold_gev=7.0e9,
            uv_save_scales_gev=[1.0e12, 1.0e11, 1.0e10],
            eft1_save_scales_gev=[1.0e10, 8.0e9, 7.0e9],
        )
        np.testing.assert_allclose(
            trajectory.uv.mu_gev,
            np.array([1.0e12, 1.0e11, 1.0e10]),
        )
        np.testing.assert_allclose(
            trajectory.eft1.mu_gev,
            np.array([1.0e10, 8.0e9, 7.0e9]),
        )

    def test_non_descending_thresholds_are_rejected(self) -> None:
        state = _uv_state()
        with self.assertRaisesRegex(ValueError, "mu_UV > mu_F > mu_S"):
            run_renormalisable_t3_trajectory(
                state,
                _uv_payload(state),
                _intermediate_payload(state),
                mu_fermion_threshold_gev=5.0e9,
                mu_scalar_threshold_gev=7.0e9,
            )

    def test_weinberg_continuation_uses_scalar_boundary(self) -> None:
        state = _uv_state()
        trajectory = run_renormalisable_t3_trajectory(
            state,
            _uv_payload(state),
            _intermediate_payload(state),
            mu_fermion_threshold_gev=1.0e10,
            mu_scalar_threshold_gev=7.0e9,
        )
        c5 = np.array(
            [
                [1.0e-14, 2.0e-15, 0.0],
                [2.0e-15, 3.0e-14, 1.0e-15],
                [0.0, 1.0e-15, 5.0e-14],
            ],
            dtype=complex,
        )
        full = continue_with_weinberg_running(trajectory, c5, 1.0e9)
        self.assertEqual(full.weinberg.mu_initial, 7.0e9)
        self.assertEqual(full.weinberg.mu_final, 1.0e9)
        np.testing.assert_allclose(full.c5_at_scalar_threshold, c5)

    def test_low_scale_must_be_below_scalar_threshold(self) -> None:
        state = _uv_state()
        trajectory = run_renormalisable_t3_trajectory(
            state,
            _uv_payload(state),
            _intermediate_payload(state),
            mu_fermion_threshold_gev=1.0e10,
            mu_scalar_threshold_gev=7.0e9,
        )
        with self.assertRaisesRegex(ValueError, "mu_low < mu_S"):
            continue_with_weinberg_running(
                trajectory,
                np.eye(3, dtype=complex) * 1.0e-14,
                8.0e9,
            )

# Intermediate scalar runner

import unittest

import numpy as np

from Numerical.running import run_intermediate_scalar_segment
from Numerical.State import T3IntermediateScalarState
from Numerical.State import (
    SMNumericalState,
    T3Representation,
)


def _state() -> T3IntermediateScalarState:
    return T3IntermediateScalarState(
        mu_gev=1.0e10,
        representation=T3Representation(1, 3, 2, 0),
        sm=SMNumericalState(
            gY=0.36,
            g2=0.65,
            g3=1.05,
            lambdaH=0.25,
            yu=np.diag([1.0e-5, 7.0e-3, 0.85]).astype(complex),
            yd=np.diag([2.0e-5, 4.0e-4, 1.8e-2]).astype(complex),
            ye=np.diag([3.0e-6, 6.0e-4, 1.0e-2]).astype(complex),
        ),
        mS1Sq=(8.0e9) ** 2,
        mS2Sq=(7.0e9) ** 2,
        lambdaS1=0.10,
        lambdaS2=0.12,
        lambdaH1=0.02,
        lambdaH2=0.03,
        lambda12=0.01,
        lambdaT3=0.005 + 0.002j,
        lambdaH2Adj=0.004,
        lambdaS2Adj=0.006,
    ).validated()


def _payload(state: T3IntermediateScalarState) -> dict:
    betas = {
        "gY": "(43*gY^3)/6",
        "g2": "-2*g2^3",
        "g3": "-7*g3^3",
        "yu": "Matrix[yu][gen[$i], gen[$j]]",
        "yd": "Matrix[yd][gen[$i], gen[$j]]",
        "ye": "Matrix[ye][gen[$i], gen[$j]]",
        "mS1Sq": "2*mS1Sq + lambda12*mS2Sq",
        "mS2Sq": "2*mS2Sq + lambda12*mS1Sq",
        "lambdaH": "lambdaH^2 + lambdaH1^2 + lambdaH2^2",
        "lambdaS1": "lambdaS1^2",
        "lambdaS2": "lambdaS2^2 + lambdaS2Adj^2",
        "lambdaH1": "lambdaH1*lambdaH",
        "lambdaH2": "lambdaH2*lambdaH",
        "lambda12": "lambda12*(lambdaS1 + lambdaS2)",
        "lambdaT3": "lambdaT3*(lambdaH + lambdaH2Adj)",
        "lambdaH2Adj": "lambdaH2Adj*lambdaH",
        "lambdaS2Adj": "lambdaS2Adj*lambdaS2",
    }

    return {
        "status": "Success",
        "metadata": {
            "SharedScalar": False,
            "dS": None,
            "dS1": state.representation.d_s1,
            "dS2": state.representation.d_s2,
            "dF": state.representation.d_f,
            "alpha": state.representation.alpha,
            "YS1": "0",
            "YS2": "1",
            "YS": "Null",
            "IntegratedField": "F",
            "ActiveBSMFields": ["S1", "S2"],
            "ReportBetaConvention": (
                "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"
            ),
        },
        "report_betas": betas,
    }


class IntermediateScalarRunnerTests(unittest.TestCase):
    def test_short_downward_run_reaches_endpoint(self) -> None:
        state = _state()
        result = run_intermediate_scalar_segment(state, _payload(state), 9.0e9)
        self.assertTrue(result.solver_success)
        self.assertGreaterEqual(result.n_points, 2)
        self.assertEqual(result.mu_gev[0], 1.0e10)
        self.assertEqual(result.mu_gev[-1], 9.0e9)

    def test_requested_save_scales_are_retained(self) -> None:
        state = _state()
        scales = [1.0e10, 9.8e9, 9.5e9, 9.0e9]
        result = run_intermediate_scalar_segment(
            state, _payload(state), 9.0e9, save_scales_gev=scales
        )
        np.testing.assert_allclose(result.mu_gev, np.asarray(scales), rtol=0.0, atol=0.0)

    def test_final_state_reconstructs(self) -> None:
        state = _state()
        result = run_intermediate_scalar_segment(state, _payload(state), 9.0e9)
        final_state = result.final_state
        self.assertIsInstance(final_state, T3IntermediateScalarState)
        self.assertEqual(final_state.mu_gev, 9.0e9)
        self.assertTrue(np.isfinite(final_state.sm.gY))
        self.assertTrue(np.isfinite(final_state.lambdaH2Adj))
        self.assertFalse(hasattr(final_state, "MF"))

    def test_running_changes_couplings(self) -> None:
        state = _state()
        result = run_intermediate_scalar_segment(state, _payload(state), 9.0e9)
        final_state = result.final_state
        self.assertNotEqual(final_state.sm.gY, state.sm.gY)
        self.assertNotEqual(final_state.lambdaS1, state.lambdaS1)

    def test_upward_running_is_supported(self) -> None:
        state = _state()
        result = run_intermediate_scalar_segment(
            state, _payload(state), 1.1e10,
            save_scales_gev=[1.0e10, 1.05e10, 1.1e10],
        )
        self.assertEqual(result.mu_gev[-1], 1.1e10)
        self.assertGreater(result.mu_gev[-1], result.mu_gev[0])

    def test_equal_scales_are_rejected(self) -> None:
        state = _state()
        with self.assertRaisesRegex(ValueError, "must be different"):
            run_intermediate_scalar_segment(state, _payload(state), state.mu_gev)

# Intermediate scalar vector

import unittest

import numpy as np

from Numerical.running import (
    evaluate_intermediate_scalar_rgbeta_payload,
    intermediate_scalar_derivative_from_payload,
)
from Numerical.State import T3IntermediateScalarState
from Numerical.State import (
    pack_intermediate_scalar_state,
    unpack_intermediate_scalar_state,
)
from Numerical.State import (
    SMNumericalState,
    T3Representation,
)


def intermediate_scalar_vector_state() -> T3IntermediateScalarState:
    return T3IntermediateScalarState(
        mu_gev=1.0e10,
        representation=T3Representation(1, 3, 2, 0),
        sm=SMNumericalState(
            gY=0.36, g2=0.65, g3=1.05, lambdaH=0.25,
            yu=np.diag([1.0e-5, 7.0e-3, 0.85]).astype(complex),
            yd=np.diag([2.0e-5, 4.0e-4, 1.8e-2]).astype(complex),
            ye=np.diag([3.0e-6, 6.0e-4, 1.0e-2]).astype(complex),
        ),
        mS1Sq=(8.0e9) ** 2, mS2Sq=(7.0e9) ** 2,
        lambdaS1=0.10, lambdaS2=0.12, lambdaH1=0.02, lambdaH2=0.03,
        lambda12=0.01, lambdaT3=0.005 + 0.002j,
        lambdaH2Adj=0.004, lambdaS2Adj=0.006,
    ).validated()


def _synthetic_payload(state: T3IntermediateScalarState) -> dict:
    betas = {
        "gY": "(43*gY^3)/6", "g2": "-2*g2^3", "g3": "-7*g3^3",
        "yu": "Matrix[yu][gen[$i], gen[$j]]",
        "yd": "Matrix[yd][gen[$i], gen[$j]]",
        "ye": "Matrix[ye][gen[$i], gen[$j]]",
        "mS1Sq": "2*mS1Sq + lambda12*mS2Sq",
        "mS2Sq": "2*mS2Sq + lambda12*mS1Sq",
        "lambdaH": "lambdaH^2 + lambdaH1^2 + lambdaH2^2",
        "lambdaS1": "lambdaS1^2",
        "lambdaS2": "lambdaS2^2 + lambdaS2Adj^2",
        "lambdaH1": "lambdaH1*lambdaH",
        "lambdaH2": "lambdaH2*lambdaH",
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
            "YS1": "0", "YS2": "1", "YS": "Null",
            "IntegratedField": "F", "ActiveBSMFields": ["S1", "S2"],
            "ReportBetaConvention": "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g",
        },
        "report_betas": betas,
    }


class IntermediateScalarVectorTests(unittest.TestCase):
    def test_round_trip(self) -> None:
        state = intermediate_scalar_vector_state()
        vector, layout = pack_intermediate_scalar_state(state)
        rebuilt = unpack_intermediate_scalar_state(vector, layout)
        self.assertEqual(rebuilt.representation, state.representation)
        self.assertEqual(rebuilt.lambdaT3, state.lambdaT3)
        self.assertEqual(rebuilt.lambdaH2Adj, state.lambdaH2Adj)
        np.testing.assert_allclose(rebuilt.sm.yu, state.sm.yu)
        self.assertNotIn("MF", layout.names)
        self.assertNotIn("y1", layout.names)
        self.assertNotIn("y2", layout.names)

    def test_layout_matches_current_scalar_only_export_keys(self) -> None:
        state = intermediate_scalar_vector_state()
        _, layout = pack_intermediate_scalar_state(state)
        payload = _synthetic_payload(state)
        self.assertEqual(set(layout.names), set(payload["report_betas"]))

    def test_evaluator_maps_all_scalar_only_betas(self) -> None:
        state = intermediate_scalar_vector_state()
        payload = _synthetic_payload(state)
        evaluated = evaluate_intermediate_scalar_rgbeta_payload(payload, state)
        _, layout = pack_intermediate_scalar_state(state)
        self.assertEqual(set(evaluated), set(layout.names))
        np.testing.assert_allclose(evaluated["yu"], state.sm.yu)
        self.assertEqual(
            evaluated["lambdaT3"],
            state.lambdaT3 * (state.sm.lambdaH + state.lambdaH2Adj),
        )

    def test_derivative_has_state_vector_shape(self) -> None:
        state = intermediate_scalar_vector_state()
        payload = _synthetic_payload(state)
        derivative, layout = intermediate_scalar_derivative_from_payload(payload, state)
        vector, expected_layout = pack_intermediate_scalar_state(state)
        self.assertEqual(layout, expected_layout)
        self.assertEqual(derivative.shape, vector.shape)
        self.assertTrue(np.all(np.isfinite(derivative)))

    def test_wrong_stage_metadata_is_rejected(self) -> None:
        state = intermediate_scalar_vector_state()
        payload = _synthetic_payload(state)
        payload["metadata"]["IntegratedField"] = "S1"
        with self.assertRaisesRegex(ValueError, "IntegratedField"):
            evaluate_intermediate_scalar_rgbeta_payload(payload, state)

# General d m2 real eft1 rge

"""No Wolfram dependency: physical-field grammar and fixed-basis regressions."""

import importlib.util
from pathlib import Path
import sys
import unittest

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
MODULE = ROOT / "validation/rge/wilson/DMinus2Running.py"
spec = importlib.util.spec_from_file_location("D2RealAdapterTest", MODULE)
assert spec and spec.loader
adapter = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = adapter
spec.loader.exec_module(adapter)


class D2RealTensorGrammarTests(unittest.TestCase):
    def test_singlet_real_coordinates_have_no_second_sqrt2(self):
        for field, index in (("T3S2R", 11), ("T3S2I", 12)):
            leg = adapter.FieldLeg(field, None, None, False)
            self.assertEqual(adapter.scalar_coordinates(leg,1),((index,sp.S.One),))

    def test_complex_triplet_has_interleaved_real_components(self):
        leg = adapter.FieldLeg("NewScalar1","i","T3BSMd3",False)
        expansion = adapter.scalar_coordinates(leg,2)
        self.assertEqual([x[0] for x in expansion],[7,8])
        self.assertEqual([sp.simplify(x[1]) for x in expansion],
                         [1/sp.sqrt(2),sp.I/sp.sqrt(2)])

    def test_conjugated_complex_field_changes_imaginary_sign(self):
        leg = adapter.FieldLeg("H","i","SU2L[fund]",True)
        self.assertEqual(adapter.scalar_coordinates(leg,1)[1][1],-sp.I/sp.sqrt(2))

    def test_scalar_parser_treats_barred_real_as_real(self):
        text = "Bar[Field[T3S2R, Scalar, {}, {}]]*Field[T3S2I, Scalar, {}, {}]"
        legs = adapter.scalar_legs(text,2)
        self.assertEqual([x.name for x in legs],["T3S2R","T3S2I"])
        self.assertEqual([len(adapter.scalar_coordinates(x,1)) for x in legs],[1,1])

    def test_triplet_dummy_is_recovered(self):
        txt = "Field[NewScalar1, Scalar, {Index[d$$1, T3BSMd3]}, {}]*Field[T3S2R, Scalar, {}, {}]"
        legs = adapter.scalar_legs(txt,2)
        self.assertEqual((legs[0].dummy,legs[0].rep),("d$$1","T3BSMd3"))

    def test_wilson_prefactor_recovers_extra_yukawa_and_phase(self):
        text = ("-2*Bar[Coupling[y1, {Index[p, Flavor]}, 0]]*"
                "Coupling[y2Conj, {Index[q, Flavor]}, 0]*"
                "Bar[Coupling[T3S2Phase, {}, 0]]/Coupling[MF, {}, 0]")
        value,names=adapter.scalar_prefactor(text)
        self.assertEqual(set(names),{"y1","y2Conj","T3S2Phase","MF"})
        target=-2*sp.conjugate(sp.Symbol('y1'))*sp.Symbol('y2Conj')*sp.conjugate(sp.Symbol('T3S2Phase'))/sp.Symbol('MF')
        self.assertEqual(sp.simplify(value-target),0)

    def test_physical_real_quartic_prefactor(self):
        text=("-Coupling[lambdaT3ExtraQ000004I1, {}, 0]*"
              "Field[T3S2R, Scalar, {}, {}]^4/4")
        expr,names=adapter.scalar_prefactor(text)
        self.assertEqual(names,("lambdaT3ExtraQ000004I1",))
        self.assertEqual(sp.simplify(expr+sp.Symbol(names[0])/4),0)

    def test_real_quartic_phase_does_not_vanish(self):
        text=("Coupling[lambdaT3ExtraQ000013I1, {}, 0]*"
              "Coupling[T3S2Phase, {}, 0]^3*"
              "Bar[Coupling[T3S2Phase, {}, 0]]")
        expr,_=adapter.scalar_prefactor(text)
        self.assertTrue(expr.has(sp.Symbol('T3S2Phase')))
        self.assertTrue(expr.has(sp.conjugate(sp.Symbol('T3S2Phase'))))

    def test_barred_cg_is_not_treated_as_coupling(self):
        expr,names=adapter.scalar_prefactor(
            "Bar[CG[T3MyCG, {Index[i, SU2L[fund]]}]]*Coupling[lambdaH1, {}, 0]"
        )
        self.assertEqual(expr,sp.Symbol('lambdaH1'))
        self.assertEqual(names,('lambdaH1',))

    def test_missing_external_su2_labels_is_error(self):
        with self.assertRaises(ValueError):
            adapter._l_indices("Field[l, Fermion, {}, {}]")

    def test_unregistered_mass_basis_phase_is_error(self):
        with self.assertRaises(ValueError):
            adapter.scalar_prefactor('T3S2Phase[]')

    def test_extra_quartic_names_inventory(self):
        runner=ROOT/'validation/rge/wilson/DMinus2Running.py'
        source=runner.read_text(encoding='utf-8')
        for name in ('lambdaT3ExtraQ000004I1', 'lambdaT3ExtraQ000013I1',
                     'lambdaT3ExtraQ001102I1', 'lambdaT3ExtraQ020101I1',
                     'lambdaT3ExtraQ110002I1'):
            self.assertIn(name,source)




class D2RealPowerParsingRegressionTests(unittest.TestCase):
    """Protect against Field[...]^n being counted as just one scalar."""

    def test_four_identical_real_singlet_fields_are_four_legs(self):
        term = "-Coupling[lambdaT3ExtraQ000004I1, {}, 0]*Field[T3S2R, Scalar, {}, {}]^4/4"
        legs = adapter.scalar_legs(term, 4)
        self.assertEqual([leg.name for leg in legs], ["T3S2R"] * 4)

    def test_power_outside_bar_wrapper_is_not_lost(self):
        term = "Bar[Field[T3S2I, Scalar, {}, {}]]^3*Field[T3S2R, Scalar, {}, {}]"
        legs = adapter.scalar_legs(term, 4)
        self.assertEqual([leg.name for leg in legs], ["T3S2I"] * 3 + ["T3S2R"])
        self.assertTrue(all(leg.barred for leg in legs[:3]))

    def test_complex_triplet_power_represents_repeated_gauge_label(self):
        term = "Field[NewScalar1, Scalar, {Index[d$$1, T3BSMd3]}, {}]^2"
        legs = adapter.scalar_legs(term, 2)
        self.assertEqual(len(legs), 2)
        self.assertEqual(legs[0].dummy, legs[1].dummy)

    def test_exponent_four_reduces_correctly_in_scalar_prefactor(self):
        term = "-Coupling[lambdaT3ExtraQ000004I1, {}, 0]*Field[T3S2R, Scalar, {}, {}]^4/4"
        val, names = adapter.scalar_prefactor(term)
        self.assertEqual(names, ("lambdaT3ExtraQ000004I1",))
        self.assertEqual(sp.simplify(val + sp.Symbol(names[0])/4), 0)

    def test_cg_powers_are_expanded_and_outer_bar_conjugates(self):
        from dataclasses import dataclass

        @dataclass(frozen=True)
        class CG:
            name: str
            conjugated: bool = False

        calls = adapter._expanded_cg_calls("Bar[CG[T3X, {}]]^2", (CG("T3X"),))
        self.assertEqual(len(calls), 2)
        self.assertTrue(all(call.conjugated for call in calls))

# General d m2 full flavor running

"""Isolated regression tests for the full-flavour D(-2) direct EFT1 insertion."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from validation.rge.wilson.DMinus2Running import (
    beta_pair_coefficients, pl_pair_inventory, wolfram_insertion,
    wolfram_kernel, format_kernel, calculate
)
import sympy as sp

BETA = ('4*sqrt(3)*T3S2Phase*(lambdaT3*conjugate(y2) + '
        'conjugate(lambdaT3ExtraQ020101I1)*conjugate(y2Conj))*'
        'conjugate(T3S2Phase)*conjugate(y1)/(3*MF)')


def fixture_seed():
    # Matchete's actual exported four PL structures may differ in field/CG
    # placement; our parser validates the exact indexed Yukawa contraction.
    terms=[]
    for k,(a,b) in enumerate((('y1','y2'),('y1','y2'),
                               ('y1','y2Conj'),('y1','y2Conj')),1):
        s=(f'Bar[Coupling[{a}, {{Index[p$, Flavor], Index[r$, NFlavor]}}, 0]]*'
           f'Bar[Coupling[{b}, {{Index[q$, Flavor], Index[r$, NFlavor]}}, 0]]/'
           'Coupling[MF, {}, 0]')
        terms.append({'Index':k,'Chirality':'PL','TermInputForm':s})
    for k in range(5,9):
        terms.append({'Index':k,'Chirality':'PR','TermInputForm':'placeholder'})
    return {'Model':'D_-2','Status':'Success',
            'PhysicalScalarNames':['NewScalar1','T3S2R','T3S2I'],
            'TreeWilsonTerms':terms,'TreeWilsonTermCount':8}


class TestD2FullFlavor(unittest.TestCase):
    def test_exact_beta_pair_extraction(self):
        d=beta_pair_coefficients(BETA)
        self.assertEqual(set(d),{('y1','y2'),('y1','y2Conj')})
        self.assertEqual(sp.simplify(d[('y1','y2')]-4*sp.sqrt(3)*sp.Symbol('lambdaT3')/3),0)
        self.assertEqual(sp.simplify(d[('y1','y2Conj')]-4*sp.sqrt(3)*sp.conjugate(sp.Symbol('lambdaT3ExtraQ020101I1'))/3),0)

    def test_neutral_phase_is_removed_using_unitarity(self):
        for v in beta_pair_coefficients(BETA).values():
            self.assertNotIn('T3S2Phase',str(v))

    def test_unexpected_yukawa_monomial_fails(self):
        with self.assertRaisesRegex(ValueError,'Unexpected Yukawa monomials'):
            beta_pair_coefficients('conjugate(y1)**2/MF')

    def test_tree_flavor_seed_has_both_mixed_pairs(self):
        x=pl_pair_inventory(fixture_seed())
        self.assertEqual(x['pl_terms'],4)
        self.assertEqual({tuple(p) for p in x['unique_yukawa_pairs']},
                         {('y1','y2'),('y1','y2Conj')})

    def test_missing_second_yukawa_pair_fails(self):
        s=fixture_seed()
        for term in s['TreeWilsonTerms'][:4]:
            term['TermInputForm']=term['TermInputForm'].replace('y2Conj','y2')
        with self.assertRaisesRegex(ValueError,'Missing full-flavour'):
            pl_pair_inventory(s)

    def test_unbarred_factor_fails(self):
        s=fixture_seed()
        s['TreeWilsonTerms'][0]['TermInputForm']=s['TreeWilsonTerms'][0]['TermInputForm'].replace('Bar[Coupling[y1, {Index[p$, Flavor], Index[r$, NFlavor]}, 0]]','Coupling[y1, {Index[p$, Flavor], Index[r$, NFlavor]}, 0]')
        with self.assertRaisesRegex(ValueError,'expected two barred'):
            pl_pair_inventory(s)

    def test_unshared_heavy_flavor_fails(self):
        s=fixture_seed()
        s['TreeWilsonTerms'][0]['TermInputForm']=s['TreeWilsonTerms'][0]['TermInputForm'].replace('Index[q$, Flavor], Index[r$, NFlavor]','Index[q$, Flavor], Index[s$, NFlavor]')
        with self.assertRaisesRegex(ValueError,'inconsistent heavy'):
            pl_pair_inventory(s)

    def test_kernel_external_exchange_symmetry(self):
        s=format_kernel('y1','y2')
        self.assertIn('conjugate(y1[p,r])*conjugate(y2[q,r])',s)
        self.assertIn('conjugate(y2[p,r])*conjugate(y1[q,r])',s)
        self.assertIn('/2',s)

    def test_wolfram_insertion_safe_and_independent(self):
        wl=wolfram_insertion(beta_pair_coefficients(BETA),'MF','MuScalar')
        self.assertIn('EFT1D2C12[p_, q_]',wl)
        self.assertIn('EFT1D2C1Conj[p_, q_]',wl)
        self.assertIn('Bar[Coupling[lambdaT3ExtraQ020101I1, {}, 0]]',wl)
        self.assertIn('Bar[Coupling[y2Conj, {q, Index[r, NFlavor]}, 0]]',wl)
        self.assertIn('Log[Coupling[MuScalar, {}, 0]/Coupling[MF, {}, 0]]',wl)
        self.assertIn('EFT1D2WilsonRunningHeavyInsertion = 0',wl)
        self.assertNotIn('hbar *',wl)

    def test_wolfram_invalid_scale_rejected(self):
        with self.assertRaisesRegex(ValueError,'Scale symbols'):
            wolfram_insertion(beta_pair_coefficients(BETA),'MF','foo/bar')

    def test_hard_threshold_not_claimed(self):
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp)
            (base/'data/general_d_m2_eft1_rge').mkdir(parents=True)
            (base/'data/general_d_m2_stage1_summary.json').write_text(json.dumps({'status':'GeneralDMinus2RealMassBasisFermionThresholdVerified'}))
            (base/'data/eft1_after_F_realbasis_wilson_tensor_seed.json').write_text(json.dumps(fixture_seed()))
            (base/'data/general_d_m2_eft1_rge/weinberg_mixing_beta.json').write_text(json.dumps({
                'status':'Success','checked_LLHH_components':30,
                'nonzero_LLHH_beta_components':10,
                'weinberg_subspace_validation':{
                    'matches_weinberg_subspace':True,'failure_count':0,
                    'beta_kappa_16pi2':BETA}}))
            (base/'scalar_mass_basis.json').write_text(json.dumps({
                'RealFields':['T3S2R','T3S2I'],
                'RealMassSquared':'MS2^2-2*Abs[kappa]',
                'ImagMassSquared':'MS2^2+2*Abs[kappa]'}))
            for stem in ('tree','loop','transition_tree','transition_full'):
                (base/f'data/eft1_after_F_realbasis_{stem}.wxf').write_bytes(b'fixture')
            result=calculate(base)
            self.assertEqual(result['status'],'GeneralDMinus2FullFlavorDirectRunningPrepared')
            self.assertTrue(result['full_flavor_direct_running_performed'])
            self.assertFalse(result['scalar_hard_threshold_performed'])
            self.assertFalse(result['full_wilson_self_rge_performed'])
            output=json.loads((base/'data/general_d_m2_full_flavor/full_flavor_direct_running.json').read_text())
            self.assertTrue(output['one_generation_reduction_matches'])
            self.assertIn('y2Conj', output['full_flavor_beta_tensor'])
            preflight=json.loads((base/'data/general_d_m2_full_flavor/scalar_threshold_preflight.json').read_text())
            self.assertEqual(len(preflight['input_eft1_continuation_files']),4)
            self.assertFalse(preflight['scalar_hard_threshold_performed'])

    def test_missing_continuation_fails_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            result=calculate(Path(tmp))
            self.assertEqual(result['status'],'Failed')
            self.assertIn('Missing required',result['error'])
