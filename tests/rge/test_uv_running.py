"""Uv running regression checks."""
from __future__ import annotations

# Beta vector

import unittest

import numpy as np

from Numerical.State import (
    LOOP_FACTOR,
    beta_values_to_derivative,
    validate_beta_keys,
)
from Numerical.State import (
    SMNumericalState,
    SharedT3UVState,
    T3Representation,
)
from Numerical.State import (
    pack_uv_state,
)


def _sm_state() -> SMNumericalState:
    return SMNumericalState(
        gY=0.36,
        g2=0.65,
        g3=1.1,
        lambdaH=0.26,
        yu=np.diag([1.0e-5, 7.0e-3, 0.9]).astype(complex),
        yd=np.diag([2.0e-5, 4.0e-4, 2.0e-2]).astype(complex),
        ye=np.diag([3.0e-6, 6.0e-4, 1.0e-2]).astype(complex),
    )


def _shared_state() -> SharedT3UVState:
    return SharedT3UVState(
        mu_gev=1.0e12,
        representation=T3Representation(
            2,
            2,
            1,
            -1,
            shared_scalar=True,
        ),
        sm=_sm_state(),
        h=np.eye(3, dtype=complex) * (0.1 + 0.02j),
        MF=np.diag([1.0e10, 1.1e10, 1.2e10]).astype(complex),
        mSSq=(8.0e9) ** 2,
        lambdaS=0.1,
        lambda3=0.01,
        lambda4=0.02,
        lambda5=0.03,
    ).validated()


def _mock_betas(layout) -> dict[str, object]:
    """Create shape-correct beta values with easy-to-recognise entries."""
    result: dict[str, object] = {}

    for index, block in enumerate(layout.blocks, start=1):
        scale = float(index)

        if block.kind == "real_scalar":
            result[block.name] = scale
        elif block.kind == "complex_scalar":
            result[block.name] = scale + 1j * (scale + 0.5)
        elif block.kind == "complex_matrix":
            real = np.full(block.shape, scale, dtype=float)
            imag = np.full(block.shape, scale + 0.5, dtype=float)
            result[block.name] = real + 1j * imag
        else:
            raise AssertionError(block.kind)

    return result


class BetaVectorTests(unittest.TestCase):
    def test_derivative_has_same_real_layout_as_state(self) -> None:
        vector, layout = pack_uv_state(_shared_state())
        betas = _mock_betas(layout)

        derivative = beta_values_to_derivative(
            betas,
            layout,
        )

        self.assertEqual(derivative.shape, vector.shape)
        self.assertTrue(np.all(np.isfinite(derivative)))

    def test_loop_factor_is_applied_exactly_once(self) -> None:
        _, layout = pack_uv_state(_shared_state())
        betas = _mock_betas(layout)

        raw = beta_values_to_derivative(
            betas,
            layout,
            divide_by_loop_factor=False,
        )
        physical = beta_values_to_derivative(
            betas,
            layout,
            divide_by_loop_factor=True,
        )

        np.testing.assert_allclose(
            physical,
            raw / LOOP_FACTOR,
            rtol=0.0,
            atol=0.0,
        )

    def test_complex_matrix_packing_matches_state_vector_convention(self) -> None:
        _, layout = pack_uv_state(_shared_state())
        betas = _mock_betas(layout)

        raw = beta_values_to_derivative(
            betas,
            layout,
            divide_by_loop_factor=False,
        )

        h_block = layout.block("h")
        h_beta = np.asarray(betas["h"], dtype=complex)
        n = h_beta.size
        block_values = raw[h_block.start:h_block.stop]

        np.testing.assert_allclose(
            block_values[:n],
            h_beta.real.reshape(-1),
            rtol=0.0,
            atol=0.0,
        )
        np.testing.assert_allclose(
            block_values[n:],
            h_beta.imag.reshape(-1),
            rtol=0.0,
            atol=0.0,
        )

    def test_missing_beta_is_rejected(self) -> None:
        _, layout = pack_uv_state(_shared_state())
        betas = _mock_betas(layout)
        del betas["lambda5"]

        with self.assertRaisesRegex(
            ValueError,
            "missing state variables: lambda5",
        ):
            validate_beta_keys(betas, layout)

    def test_extra_beta_is_rejected_by_default(self) -> None:
        _, layout = pack_uv_state(_shared_state())
        betas = _mock_betas(layout)
        betas["notAStateVariable"] = 1.0

        with self.assertRaisesRegex(
            ValueError,
            "variables absent from the state layout",
        ):
            validate_beta_keys(betas, layout)

    def test_real_state_variable_rejects_complex_beta(self) -> None:
        _, layout = pack_uv_state(_shared_state())
        betas = _mock_betas(layout)
        betas["g2"] = 1.0 + 0.2j

        with self.assertRaisesRegex(
            ValueError,
            "must be real",
        ):
            beta_values_to_derivative(betas, layout)

# Uv runner

from pathlib import Path
import unittest

import numpy as np

from Numerical.State import (
    SMNumericalState,
    T3Representation,
    T3UVState,
)
from Numerical.running import load_rgbeta_payload
from Numerical.running import run_uv_segment


FIXTURE = (
    Path(__file__).resolve().parents[1]
    / "fixtures"
    / "rgbeta_class_a_sample.json"
)


def _class_a_state() -> T3UVState:
    return T3UVState(
        mu_gev=1.0e12,
        representation=T3Representation(
            d_s1=1,
            d_s2=3,
            d_f=2,
            alpha=0,
        ),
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


class UVRunnerTests(unittest.TestCase):
    def test_short_downward_run_reaches_requested_endpoint(self) -> None:
        payload = load_rgbeta_payload(FIXTURE)
        state = _class_a_state()

        result = run_uv_segment(
            state,
            payload,
            9.0e11,
        )

        self.assertTrue(result.solver_success)
        self.assertGreaterEqual(result.n_points, 2)
        self.assertAlmostEqual(result.mu_gev[0], state.mu_gev)
        self.assertAlmostEqual(result.mu_gev[-1], 9.0e11)
        self.assertEqual(result.y.shape[0], result.layout.size)

    def test_requested_save_scales_are_retained(self) -> None:
        payload = load_rgbeta_payload(FIXTURE)
        state = _class_a_state()

        requested = [1.0e12, 9.8e11, 9.5e11, 9.0e11]

        result = run_uv_segment(
            state,
            payload,
            9.0e11,
            save_scales_gev=requested,
        )

        np.testing.assert_allclose(
            result.mu_gev,
            np.asarray(requested),
            rtol=1.0e-13,
            atol=0.0,
        )

    def test_final_state_is_reconstructible_and_finite(self) -> None:
        payload = load_rgbeta_payload(FIXTURE)
        state = _class_a_state()

        result = run_uv_segment(
            state,
            payload,
            9.0e11,
        )

        final_state = result.final_state

        self.assertAlmostEqual(final_state.mu_gev, 9.0e11)
        self.assertTrue(np.isfinite(final_state.sm.gY))
        self.assertTrue(np.all(np.isfinite(final_state.y1.real)))
        self.assertTrue(np.all(np.isfinite(final_state.y1.imag)))
        self.assertEqual(final_state.y1.shape, (3, 3))

    def test_running_changes_a_coupling(self) -> None:
        payload = load_rgbeta_payload(FIXTURE)
        state = _class_a_state()

        result = run_uv_segment(
            state,
            payload,
            9.0e11,
        )

        final_state = result.final_state

        self.assertNotEqual(final_state.sm.gY, state.sm.gY)
        self.assertNotEqual(final_state.sm.g2, state.sm.g2)

    def test_upward_running_is_supported(self) -> None:
        payload = load_rgbeta_payload(FIXTURE)
        state = _class_a_state()

        result = run_uv_segment(
            state,
            payload,
            1.1e12,
            save_scales_gev=[1.0e12, 1.05e12, 1.1e12],
        )

        self.assertAlmostEqual(result.mu_gev[-1], 1.1e12)
        self.assertGreater(result.mu_gev[-1], result.mu_gev[0])

    def test_equal_scales_are_rejected(self) -> None:
        payload = load_rgbeta_payload(FIXTURE)
        state = _class_a_state()

        with self.assertRaisesRegex(
            ValueError,
            "must be different",
        ):
            run_uv_segment(
                state,
                payload,
                state.mu_gev,
            )

# Rgbeta evaluator

from pathlib import Path
import unittest

import numpy as np

from Numerical.State import LOOP_FACTOR
from Numerical.running import (
    derivative_from_rgbeta_payload,
    evaluate_inputform_expression,
    evaluate_rgbeta_payload,
    load_rgbeta_payload,
)
from Numerical.State import (
    SMNumericalState,
    T3Representation,
    T3UVState,
)
from Numerical.State import pack_uv_state


rgbeta_evaluator_FIXTURE = (
    Path(__file__).resolve().parents[1]
    / "fixtures"
    / "rgbeta_class_a_sample.json"
)


def rgbeta_evaluator_class_a_state() -> T3UVState:
    return T3UVState(
        mu_gev=1.0e12,
        representation=T3Representation(
            d_s1=1,
            d_s2=3,
            d_f=2,
            alpha=0,
        ),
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


class RGBetaEvaluatorTests(unittest.TestCase):
    def test_matrix_bar_trans_trace_syntax(self) -> None:
        y = np.array(
            [
                [1.0 + 2.0j, 2.0 - 1.0j],
                [0.5 + 0.25j, -3.0 + 0.0j],
            ],
            dtype=complex,
        )

        env = {"y": y}

        trace_value = evaluate_inputform_expression(
            "Tr[y . Trans[Bar[y]]]",
            env,
        )
        expected_trace = np.trace(y @ y.conj().T)

        self.assertAlmostEqual(trace_value, expected_trace)

        matrix_value = evaluate_inputform_expression(
            "Matrix[y, Trans[Bar[y]], y][gen[$i], gen[$j]]",
            env,
        )
        expected_matrix = y @ y.conj().T @ y

        np.testing.assert_allclose(
            matrix_value,
            expected_matrix,
            rtol=0.0,
            atol=0.0,
        )

    def test_real_class_a_export_evaluates_every_beta(self) -> None:
        payload = load_rgbeta_payload(rgbeta_evaluator_FIXTURE)
        state = rgbeta_evaluator_class_a_state()

        evaluated = evaluate_rgbeta_payload(payload, state)
        _, layout = pack_uv_state(state)

        self.assertEqual(set(evaluated), set(layout.names))

        for name in ("yu", "yd", "ye", "y1", "y2", "MF"):
            self.assertEqual(evaluated[name].shape, (3, 3))

        for name in (
            "gY",
            "g2",
            "g3",
            "mS1Sq",
            "mS2Sq",
            "lambdaH",
            "lambdaS1",
            "lambdaS2",
            "lambdaH1",
            "lambdaH2",
            "lambda12",
            "lambdaT3",
            "lambdaH2Adj",
            "lambdaS2Adj",
        ):
            self.assertEqual(np.ndim(evaluated[name]), 0)

    def test_report_gauge_convention_is_used(self) -> None:
        payload = load_rgbeta_payload(rgbeta_evaluator_FIXTURE)
        state = rgbeta_evaluator_class_a_state()
        evaluated = evaluate_rgbeta_payload(payload, state)

        self.assertAlmostEqual(
            evaluated["gY"],
            (59.0 / 6.0) * state.sm.gY**3,
        )
        self.assertAlmostEqual(
            evaluated["g2"],
            -0.5 * state.sm.g2**3,
        )
        self.assertAlmostEqual(
            evaluated["g3"],
            -7.0 * state.sm.g3**3,
        )

    def test_derivative_matches_state_vector_length_and_loop_factor(self) -> None:
        payload = load_rgbeta_payload(rgbeta_evaluator_FIXTURE)
        state = rgbeta_evaluator_class_a_state()

        derivative, layout = derivative_from_rgbeta_payload(
            payload,
            state,
        )

        vector, state_layout = pack_uv_state(state)

        self.assertEqual(layout, state_layout)
        self.assertEqual(derivative.shape, vector.shape)

        gY_block = layout.block("gY")
        expected = (
            (59.0 / 6.0)
            * state.sm.gY**3
            / LOOP_FACTOR
        )
        self.assertAlmostEqual(
            derivative[gY_block.start],
            expected,
        )

    def test_payload_representation_mismatch_is_rejected(self) -> None:
        payload = load_rgbeta_payload(rgbeta_evaluator_FIXTURE)
        state = rgbeta_evaluator_class_a_state()

        broken = dict(payload)
        broken["metadata"] = dict(payload["metadata"])
        broken["metadata"]["alpha"] = 1

        with self.assertRaisesRegex(
            ValueError,
            "does not match the numerical state",
        ):
            evaluate_rgbeta_payload(broken, state)

# Rgbeta metadata compatibility

import unittest

import numpy as np

from Numerical.running import (
    _validate_intermediate_scalar_metadata,
)
from Numerical.running import _validate_payload_metadata
from Numerical.State import T3IntermediateScalarState
from Numerical.State import (
    SMNumericalState,
    T3Representation,
    T3UVState,
)


def _sm() -> SMNumericalState:
    return SMNumericalState(
        gY=0.36,
        g2=0.65,
        g3=0.90,
        lambdaH=0.25,
        yu=np.diag([1.0e-5, 7.0e-3, 0.75]).astype(complex),
        yd=np.diag([2.0e-5, 4.0e-4, 1.8e-2]).astype(complex),
        ye=np.diag([3.0e-6, 6.0e-4, 1.0e-2]).astype(complex),
    ).validated()


def _rep() -> T3Representation:
    return T3Representation(
        d_s1=2,
        d_s2=2,
        d_f=1,
        alpha=-1,
        shared_scalar=False,
    ).validated()


def _uv_state() -> T3UVState:
    zero = 0.0 + 0.0j
    return T3UVState(
        mu_gev=1.0e12,
        representation=_rep(),
        sm=_sm(),
        y1=np.diag([0.05, 0.07, 0.09]).astype(complex),
        y2=np.diag([0.04, 0.06, 0.08]).astype(complex),
        MF=np.diag([1.0e10, 1.1e10, 1.2e10]).astype(complex),
        mS1Sq=6.4e19,
        mS2Sq=4.9e19,
        lambdaS1=0.10,
        lambdaS2=0.12,
        lambdaH1=0.02,
        lambdaH2=0.03,
        lambda12=0.01,
        lambdaT3=0.005 + 0.002j,
        lambdaH1Adj=0.0,
        lambdaH2Adj=0.0,
        lambda12Adj=0.0,
        lambdaHHdagS2S2=zero,
        lambdaHHdagS1barS1bar=zero,
        lambdaS1bar2S2bar2=zero,
        lambdaS1barS2S2bar2=zero,
        lambdaS1S1bar2S2bar=zero,
        lambdaHHdagS1barS2barCross=zero,
    ).validated()


def _intermediate_state() -> T3IntermediateScalarState:
    zero = 0.0 + 0.0j
    return T3IntermediateScalarState(
        mu_gev=7.0e9,
        representation=_rep(),
        sm=_sm(),
        mS1Sq=6.4e19,
        mS2Sq=4.9e19,
        lambdaS1=0.10,
        lambdaS2=0.12,
        lambdaH1=0.02,
        lambdaH2=0.03,
        lambda12=0.01,
        lambdaT3=0.005 + 0.002j,
        lambdaH1Adj=0.0,
        lambdaH2Adj=0.0,
        lambda12Adj=0.0,
        lambdaHHdagS2S2=zero,
        lambdaHHdagS1barS1bar=zero,
        lambdaS1bar2S2bar2=zero,
        lambdaS1barS2S2bar2=zero,
        lambdaS1S1bar2S2bar=zero,
        lambdaHHdagS1barS2barCross=zero,
    ).validated()


class RGBetaMetadataCompatibilityTests(unittest.TestCase):
    def test_ordinary_uv_payload_may_omit_sharedscalar(self) -> None:
        payload = {
            "metadata": {
                "dS1": 2,
                "dS2": 2,
                "dF": 1,
                "alpha": -1,
                "ReportBetaConvention": (
                    "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"
                ),
            }
        }
        _validate_payload_metadata(payload, _uv_state())

    def test_ordinary_intermediate_payload_may_omit_sharedscalar(self) -> None:
        payload = {
            "metadata": {
                "dS1": 2,
                "dS2": 2,
                "dF": 1,
                "alpha": -1,
                "IntegratedField": "F",
                "ActiveBSMFields": ["S1", "S2"],
                "ReportBetaConvention": (
                    "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"
                ),
            }
        }
        _validate_intermediate_scalar_metadata(payload, _intermediate_state())

    def test_explicit_sharedscalar_true_is_rejected_for_ordinary_state(self) -> None:
        payload = {
            "metadata": {
                "SharedScalar": True,
                "dS1": 2,
                "dS2": 2,
                "dF": 1,
                "alpha": -1,
                "ReportBetaConvention": (
                    "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"
                ),
            }
        }

        with self.assertRaisesRegex(ValueError, "SharedScalar"):
            _validate_payload_metadata(payload, _uv_state())
