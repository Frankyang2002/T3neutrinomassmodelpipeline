"""Boundaries regression checks."""
from __future__ import annotations

# Final sm boundary

import unittest

import numpy as np

from Numerical.State import (
    SharedT3IntermediateScalarState,
    T3IntermediateScalarState,
)
from Numerical.Pipeline import (
    build_sm_weinberg_initial_conditions,
    build_final_sm_boundary,
    scalar_threshold_masses,
)
from Numerical.State import (
    SMNumericalState,
    T3Representation,
)


def _sm() -> SMNumericalState:
    return SMNumericalState(
        gY=0.36,
        g2=0.65,
        g3=1.05,
        lambdaH=0.25,
        yu=np.diag([1.0e-5, 7.0e-3, 0.85]).astype(complex),
        yd=np.diag([2.0e-5, 4.0e-4, 1.8e-2]).astype(complex),
        ye=np.diag([3.0e-6, 6.0e-4, 1.0e-2]).astype(complex),
    )


def _ordinary() -> T3IntermediateScalarState:
    return T3IntermediateScalarState(
        mu_gev=7.0e9,
        representation=T3Representation(1, 3, 2, 0),
        sm=_sm(),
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


class FinalSMBoundaryTests(unittest.TestCase):
    def test_split_scalar_masses_are_extracted(self) -> None:
        state = _ordinary()
        diagnostic = scalar_threshold_masses(state)

        np.testing.assert_allclose(
            diagnostic.masses_gev,
            np.array([8.0e9, 7.0e9]),
            rtol=0.0,
            atol=0.0,
        )
        self.assertFalse(diagnostic.shared_scalar)
        self.assertFalse(diagnostic.degenerate)

    def test_shared_scalar_mass_is_extracted(self) -> None:
        state = SharedT3IntermediateScalarState(
            mu_gev=6.0e9,
            representation=T3Representation(
                2, 2, 1, -1, shared_scalar=True
            ),
            sm=_sm(),
            mSSq=(6.0e9) ** 2,
            lambdaS=0.1,
            lambda3=0.01,
            lambda4=0.02,
            lambda5=0.03,
        ).validated()

        diagnostic = scalar_threshold_masses(state)

        self.assertTrue(diagnostic.shared_scalar)
        self.assertTrue(diagnostic.degenerate)
        self.assertEqual(diagnostic.masses_gev, (6.0e9,))

    def test_negative_mass_squared_is_rejected_for_threshold(self) -> None:
        state = _ordinary()

        broken = T3IntermediateScalarState(
            mu_gev=state.mu_gev,
            representation=state.representation,
            sm=state.sm,
            mS1Sq=-1.0,
            mS2Sq=state.mS2Sq,
            lambdaS1=state.lambdaS1,
            lambdaS2=state.lambdaS2,
            lambdaH1=state.lambdaH1,
            lambdaH2=state.lambdaH2,
            lambda12=state.lambda12,
            lambdaT3=state.lambdaT3,
            lambdaH2Adj=state.lambdaH2Adj,
            lambdaS2Adj=state.lambdaS2Adj,
        ).validated()

        with self.assertRaisesRegex(
            ValueError,
            "positive to define a physical scalar threshold",
        ):
            scalar_threshold_masses(broken)

    def test_projection_keeps_only_sm_boundary_data(self) -> None:
        state = _ordinary()
        boundary = build_final_sm_boundary(state)

        self.assertEqual(boundary.mu_gev, state.mu_gev)
        self.assertEqual(boundary.sm.gY, state.sm.gY)
        self.assertFalse(hasattr(boundary, "mS1Sq"))
        self.assertFalse(hasattr(boundary, "lambdaT3"))

    def test_projection_rejects_scale_jump(self) -> None:
        state = _ordinary()

        with self.assertRaisesRegex(ValueError, "must first be evolved"):
            build_final_sm_boundary(
                state,
                matching_scale_gev=5.0e9,
            )

    def test_build_weinberg_initial_conditions(self) -> None:
        boundary = build_final_sm_boundary(_ordinary())

        c5 = np.array(
            [
                [1.0e-14, 2.0e-15 + 1.0e-15j, 0.0],
                [2.0e-15 + 1.0e-15j, 3.0e-14, 1.0e-15],
                [0.0, 1.0e-15, 5.0e-14],
            ],
            dtype=complex,
        )

        initial = build_sm_weinberg_initial_conditions(boundary, c5)

        np.testing.assert_allclose(initial.K, c5)
        np.testing.assert_allclose(initial.yu, boundary.sm.yu)
        np.testing.assert_allclose(initial.yd, boundary.sm.yd)
        np.testing.assert_allclose(initial.ye, boundary.sm.ye)

    def test_nondiagonal_yukawa_is_preserved(self) -> None:
        state = _ordinary()
        yu = state.sm.yu.copy()
        yu[0, 1] = 1.0e-4 + 2.0e-5j

        modified_sm = SMNumericalState(
            gY=state.sm.gY,
            g2=state.sm.g2,
            g3=state.sm.g3,
            lambdaH=state.sm.lambdaH,
            yu=yu,
            yd=state.sm.yd,
            ye=state.sm.ye,
        ).validated()

        modified = T3IntermediateScalarState(
            mu_gev=state.mu_gev,
            representation=state.representation,
            sm=modified_sm,
            mS1Sq=state.mS1Sq,
            mS2Sq=state.mS2Sq,
            lambdaS1=state.lambdaS1,
            lambdaS2=state.lambdaS2,
            lambdaH1=state.lambdaH1,
            lambdaH2=state.lambdaH2,
            lambda12=state.lambda12,
            lambdaT3=state.lambdaT3,
            lambdaH2Adj=state.lambdaH2Adj,
            lambdaS2Adj=state.lambdaS2Adj,
        ).validated()

        boundary = build_final_sm_boundary(modified)
        initial = build_sm_weinberg_initial_conditions(
            boundary,
            np.eye(3, dtype=complex) * 1.0e-14,
        )

        np.testing.assert_allclose(initial.yu, yu)

# Final c5 bridge

from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np

from Numerical.interfaces.CoefficientEvaluation import FinalC5TrajectoryBuilder, evaluate_final_c5_from_trajectory, final_c5_inputs_from_trajectory
from Numerical.matching.mass_basis.FermionMassBasis import _heavy_mass_basis_data
from Numerical.State import (
    SMNumericalState,
    T3Representation,
    T3UVState,
)
from Numerical.Pipeline import (
    run_renormalisable_t3_trajectory,
)


def _uv_state() -> T3UVState:
    return T3UVState(
        mu_gev=1.0e12,
        representation=T3Representation(1, 3, 2, 0),
        sm=SMNumericalState(
            gY=0.36,
            g2=0.65,
            g3=0.90,
            lambdaH=0.25,
            yu=np.diag([1.0e-5, 7.0e-3, 0.75]).astype(complex),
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
    # Keep y1, y2 and MF exactly constant in this bridge regression so their
    # scale assignment can be checked independently of beta-function details.
    betas = {
        "gY": "0*gY",
        "g2": "0*g2",
        "g3": "0*g3",
        "yu": "0*Matrix[yu][gen[$i], gen[$j]]",
        "yd": "0*Matrix[yd][gen[$i], gen[$j]]",
        "ye": "0*Matrix[ye][gen[$i], gen[$j]]",
        "y1": "0*Matrix[y1][gen[$i], heavy[$j]]",
        "y2": "0*Matrix[y2][gen[$i], heavy[$j]]",
        "MF": "0*Matrix[MF][heavy[$i], heavy[$j]]",
        "mS1Sq": "0*mS1Sq",
        "mS2Sq": "0*mS2Sq",
        "lambdaH": "0*lambdaH",
        "lambdaS1": "0*lambdaS1",
        "lambdaS2": "0*lambdaS2",
        "lambdaH1": "0*lambdaH1",
        "lambdaH2": "0*lambdaH2",
        "lambda12": "0*lambda12",
        "lambdaT3": "0*lambdaT3",
        "lambdaH2Adj": "0*lambdaH2Adj",
        "lambdaS2Adj": "0*lambdaS2Adj",
    }

    return {
        "status": "Success",
        "metadata": {
            "SharedScalar": False,
            "dS1": 1,
            "dS2": 3,
            "dF": 2,
            "alpha": 0,
            "ReportBetaConvention": (
                "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"
            ),
        },
        "report_betas": betas,
    }


def _eft1_payload() -> dict:
    betas = {
        "gY": "0*gY",
        "g2": "0*g2",
        "g3": "0*g3",
        "yu": "0*Matrix[yu][gen[$i], gen[$j]]",
        "yd": "0*Matrix[yd][gen[$i], gen[$j]]",
        "ye": "0*Matrix[ye][gen[$i], gen[$j]]",
        "mS1Sq": "0*mS1Sq",
        "mS2Sq": "0*mS2Sq",
        "lambdaH": "0*lambdaH",
        "lambdaS1": "0*lambdaS1",
        "lambdaS2": "0*lambdaS2",
        "lambdaH1": "0*lambdaH1",
        "lambdaH2": "0*lambdaH2",
        "lambda12": "0*lambda12",
        "lambdaT3": "0*lambdaT3",
        "lambdaH2Adj": "0*lambdaH2Adj",
        "lambdaS2Adj": "0*lambdaS2Adj",
    }

    return {
        "status": "Success",
        "metadata": {
            "SharedScalar": False,
            "dS": None,
            "dS1": 1,
            "dS2": 3,
            "dF": 2,
            "alpha": 0,
            "IntegratedField": "F",
            "ActiveBSMFields": ["S1", "S2"],
            "ReportBetaConvention": (
                "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"
            ),
        },
        "report_betas": betas,
    }


def _trajectory():
    state = _uv_state()
    return run_renormalisable_t3_trajectory(
        state,
        _uv_payload(state),
        _eft1_payload(),
        mu_fermion_threshold_gev=1.0e10,
        mu_scalar_threshold_gev=7.0e9,
    )


class FinalC5BridgeTests(unittest.TestCase):
    def test_extracts_values_at_correct_thresholds(self) -> None:
        trajectory = _trajectory()
        inputs = final_c5_inputs_from_trajectory(
            trajectory
        )

        np.testing.assert_allclose(
            inputs.heavy_masses_gev,
            np.array([1.0e10, 1.1e10, 1.2e10]),
        )
        np.testing.assert_allclose(
            inputs.y1,
            trajectory.uv_threshold_state.y1,
        )
        np.testing.assert_allclose(
            inputs.y2,
            trajectory.uv_threshold_state.y2,
        )

        self.assertEqual(
            inputs.scalar_mass1_gev,
            8.0e9,
        )
        self.assertEqual(
            inputs.scalar_mass2_gev,
            7.0e9,
        )
        self.assertEqual(
            inputs.grouped_scalar_matching_scale_gev,
            7.0e9,
        )
        self.assertEqual(
            inputs.lambda_t3,
            trajectory.eft1_threshold_state.lambdaT3,
        )

    def test_config_matches_existing_evaluator_schema(self) -> None:
        config = final_c5_inputs_from_trajectory(
            _trajectory()
        ).as_config()

        model = config["t3"]

        self.assertEqual(len(model["MF"]), 3)
        self.assertEqual(
            np.asarray(model["y1_real"]).shape,
            (3, 3),
        )
        self.assertEqual(
            np.asarray(model["y2_imag"]).shape,
            (3, 3),
        )
        self.assertEqual(model["MS"], 7.0e9)
        self.assertIn("lambdaT3", model)
        self.assertIn("hbar", model)

    def test_offdiagonal_nonmajorana_MF_uses_svd_mass_basis(self) -> None:
        state = _uv_state()

        mf = np.array(
            [
                [1.00e10 + 0.0j, 2.0e8 + 1.0e8j, -1.0e8],
                [3.0e8 - 2.0e8j, 1.15e10 + 0.0j, 1.5e8j],
                [0.5e8, -2.0e8j, 1.30e10 + 0.0j],
            ],
            dtype=complex,
        )

        rotated_state = T3UVState(
            mu_gev=state.mu_gev,
            representation=state.representation,
            sm=state.sm,
            y1=state.y1,
            y2=state.y2,
            MF=mf,
            mS1Sq=state.mS1Sq,
            mS2Sq=state.mS2Sq,
            lambdaS1=state.lambdaS1,
            lambdaS2=state.lambdaS2,
            lambdaH1=state.lambdaH1,
            lambdaH2=state.lambdaH2,
            lambda12=state.lambda12,
            lambdaT3=state.lambdaT3,
            lambdaH2Adj=state.lambdaH2Adj,
            lambdaS2Adj=state.lambdaS2Adj,
        ).validated()

        self.assertFalse(rotated_state.representation.majorana_fermion)

        basis = _heavy_mass_basis_data(
            rotated_state,
            offdiagonal_atol=1.0e-10,
            imaginary_atol=1.0e-10,
            takagi_residual_rtol=1.0e-10,
            takagi_residual_atol=1.0e-10,
        )

        self.assertIsNotNone(basis.right_rotation)
        assert basis.right_rotation is not None

        diagonalized = (
            basis.rotation.conj().T
            @ rotated_state.MF
            @ basis.right_rotation
        )

        np.testing.assert_allclose(
            diagonalized,
            np.diag(basis.masses_gev),
            rtol=1.0e-10,
            atol=10.0,
        )
        np.testing.assert_allclose(
            basis.y1,
            rotated_state.y1 @ basis.rotation.conj(),
            rtol=1.0e-12,
            atol=1.0e-12,
        )
        np.testing.assert_allclose(
            basis.y2,
            rotated_state.y2 @ basis.right_rotation,
            rtol=1.0e-12,
            atol=1.0e-12,
        )

    def test_majorana_takagi_rotation_diagonalizes_MF_and_rotates_yukawas(self) -> None:
        rng = np.random.default_rng(12345)

        z = (
            rng.normal(size=(3, 3))
            + 1j * rng.normal(size=(3, 3))
        )
        q, r = np.linalg.qr(z)
        q = q @ np.diag(
            np.exp(-1j * np.angle(np.diag(r)))
        )

        masses = np.array(
            [1.0e10, 1.1e10, 1.2e10],
            dtype=float,
        )

        # Construct MF so q^T MF q = diag(masses).
        mf = q.conj() @ np.diag(masses) @ q.conj().T

        y1 = np.array(
            [
                [0.10 + 0.02j, -0.03 + 0.04j, 0.08 - 0.01j],
                [0.02 - 0.01j, 0.07 + 0.03j, -0.05 + 0.02j],
                [-0.04 + 0.06j, 0.01 - 0.02j, 0.09 + 0.05j],
            ],
            dtype=complex,
        )
        y2 = np.array(
            [
                [0.04 - 0.01j, 0.05 + 0.02j, -0.03 + 0.01j],
                [-0.06 + 0.03j, 0.08 - 0.04j, 0.02 + 0.01j],
                [0.03 + 0.02j, -0.02 + 0.05j, 0.07 - 0.03j],
            ],
            dtype=complex,
        )

        zero = 0.0 + 0.0j
        state = T3UVState(
            mu_gev=1.0e10,
            representation=T3Representation(
                2,
                2,
                1,
                -1,
            ),
            sm=_uv_state().sm,
            y1=y1,
            y2=y2,
            MF=mf,
            mS1Sq=(8.0e9) ** 2,
            mS2Sq=(7.0e9) ** 2,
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

        basis = _heavy_mass_basis_data(
            state,
            offdiagonal_atol=1.0e-10,
            imaginary_atol=1.0e-10,
            takagi_residual_rtol=1.0e-10,
            takagi_residual_atol=1.0e-10,
        )

        diagonalized = (
            basis.rotation.T
            @ state.MF
            @ basis.rotation
        )

        np.testing.assert_allclose(
            diagonalized,
            np.diag(basis.masses_gev),
            rtol=1.0e-10,
            atol=10.0,
        )
        np.testing.assert_allclose(
            basis.masses_gev,
            masses,
            rtol=1.0e-10,
            atol=10.0,
        )
        np.testing.assert_allclose(
            basis.y1,
            state.y1 @ basis.rotation,
            rtol=1.0e-12,
            atol=1.0e-12,
        )
        np.testing.assert_allclose(
            basis.y2,
            state.y2 @ basis.rotation,
            rtol=1.0e-12,
            atol=1.0e-12,
        )

    def test_diagonal_positive_majorana_basis_is_unchanged(self) -> None:
        zero = 0.0 + 0.0j
        y1 = np.array(
            [
                [0.10 + 0.02j, 0.03, 0.01],
                [0.02, 0.07 + 0.03j, 0.04],
                [0.05, 0.01, 0.09 + 0.05j],
            ],
            dtype=complex,
        )
        y2 = np.array(
            [
                [0.04 - 0.01j, 0.02, 0.03],
                [0.01, 0.08 - 0.04j, 0.02],
                [0.03, 0.02, 0.07 - 0.03j],
            ],
            dtype=complex,
        )
        state = T3UVState(
            mu_gev=1.0e10,
            representation=T3Representation(
                2,
                2,
                1,
                -1,
            ),
            sm=_uv_state().sm,
            y1=y1,
            y2=y2,
            MF=np.diag(
                [1.0e10, 1.1e10, 1.2e10]
            ).astype(complex),
            mS1Sq=(8.0e9) ** 2,
            mS2Sq=(7.0e9) ** 2,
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

        basis = _heavy_mass_basis_data(
            state,
            offdiagonal_atol=1.0e-10,
            imaginary_atol=1.0e-10,
            takagi_residual_rtol=1.0e-10,
            takagi_residual_atol=1.0e-10,
        )

        np.testing.assert_allclose(
            basis.rotation,
            np.eye(3),
        )
        np.testing.assert_allclose(
            basis.y1,
            y1,
        )
        np.testing.assert_allclose(
            basis.y2,
            y2,
        )
        np.testing.assert_allclose(
            basis.masses_gev,
            [1.0e10, 1.1e10, 1.2e10],
        )

    def test_existing_final_c5_evaluator_is_called(self) -> None:
        trajectory = _trajectory()
        expected = np.eye(3, dtype=complex) * 1.0e-14

        with patch(
            "Numerical.interfaces.CoefficientEvaluation.evaluate_final_weinberg_json",
            return_value=expected,
        ) as mocked:
            result = evaluate_final_c5_from_trajectory(
                Path("final_weinberg_coefficient.json"),
                trajectory,
            )

        np.testing.assert_allclose(result, expected)
        mocked.assert_called_once()

        _, config = mocked.call_args.args
        self.assertEqual(
            config["t3"]["MS"],
            7.0e9,
        )

    def test_callable_builder_matches_parameter_scan_interface(self) -> None:
        trajectory = _trajectory()
        expected = np.eye(3, dtype=complex) * 2.0e-14

        builder = FinalC5TrajectoryBuilder(
            Path("final_weinberg_coefficient.json")
        )

        with patch(
            "Numerical.interfaces.CoefficientEvaluation.evaluate_final_c5_on_trajectory",
            return_value=expected,
        ):
            result = builder(
                {"lambdaT3": 0.01},
                trajectory,
            )

        np.testing.assert_allclose(result, expected)

# Final c5 trajectory adapter

from pathlib import Path
from unittest.mock import patch

import numpy as np

from Numerical.interfaces.CoefficientEvaluation import FinalC5TrajectoryEvaluator, evaluate_final_c5_on_trajectory


def test_canonical_callable_delegates_to_trajectory_evaluator() -> None:
    evaluator = FinalC5TrajectoryEvaluator(Path("final_weinberg_coefficient.json"))

    trajectory = object()
    expected = np.eye(3, dtype=complex) * 2.0e-14

    with patch(
        "Numerical.interfaces.CoefficientEvaluation.evaluate_final_c5_on_trajectory",
        return_value=expected,
    ) as mocked:
        result = evaluator({"lambdaT3": 0.01}, trajectory)

    np.testing.assert_allclose(result, expected)
    mocked.assert_called_once_with(
        Path("final_weinberg_coefficient.json"),
        trajectory,
    )

# General t3 spectrum threshold adapter

"""Workstream D candidate spectra: unit tests using existing source inventory.

All numbers in this module are SYNTHETIC algorithm probes, NOT T3 benchmarks.
"""
from pathlib import Path
import math
import unittest

import numpy as np

from Numerical.matching.mass_basis.ScalarMassBasis import REP, load_manifest, quadratic_kind, quadratic_mass_hessian
from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import (
    DEFAULT_MANIFEST, RunningMassSample, scalar_spectrum,
    ordered_mass_events, find_mass_crossings,
)


class TestGeneralT3SpectrumThresholdAdapter(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.manifest = load_manifest(DEFAULT_MANIFEST)

    def test_all_16_match_existing_full_hessians(self):
        self.assertEqual(len(self.manifest['models']), 16)
        expected_kinds = {
            'A_-4':'none','A_-2':'self_s2','A_+0':'self_s1',
            'B_-3':'none','B_-1':'mixed','B_+1':'none',
            'C_-3':'none','C_-1':'mixed','C_+1':'none',
            'D_-2':'self_s2','D_+0':'self_s1','D_+2':'none',
            'E_-4':'none','E_-2':'self_s2','E_+0':'self_s1','E_+2':'none',
        }
        self.assertEqual({m:quadratic_kind(self.manifest,m)
                          for m in self.manifest['models']}, expected_kinds)
        for model in self.manifest['models']:
            with self.subTest(model=model):
                kind = expected_kinds[model]
                mu2 = (17_000 + 3_000j) if kind != 'none' else 0j
                spec = scalar_spectrum(model, 300_000., 520_000., mu2,
                                       manifest=self.manifest).require_positive()
                raw = quadratic_mass_hessian(self.manifest,model,300_000.,520_000.,mu2)
                np.testing.assert_allclose(np.sort(np.linalg.eigvalsh(spec.hessian_gev2)),
                                           raw['mass_squared_eigenvalues_gev2'], rtol=2e-12,atol=2e-9)
                self.assertEqual(sum(m.real_dof for m in spec.modes),
                                 2 * sum(REP[model.split('_')[0]][:2]))
                self.assertEqual(spec.kind, kind)
                self.assertTrue(all(x.real_dof >= 1 for x in spec.modes))

    def test_b_c_mixed_basis_is_exact_legacy_object(self):
        for model in ('B_-1','C_-1'):
            with self.subTest(model=model):
                s = scalar_spectrum(model, 300_000.,520_000.,13_000.+4_000j,
                                    manifest=self.manifest)
                legacy = MixedDoubletMassBasis.build(model,300_000.,520_000.,13_000.+4_000j)
                self.assertIsNotNone(s.mixed_doublet_basis)
                np.testing.assert_allclose(s.mixed_doublet_basis.U,legacy.U,rtol=0,atol=1e-14)
                np.testing.assert_allclose([s.by_label('X').mass_squared_gev2,
                                           s.by_label('Y').mass_squared_gev2],
                                          legacy.eigenvalues_sq,rtol=1e-13,atol=1e-9)
                self.assertEqual([m.real_dof for m in s.modes],[4,4])
                x=np.array([1.+0.1j,-0.3+0.2j]);y=np.array([.8-0.3j,.5+0.4j])
                s1,s2=legacy.original_fields(x,y)
                self.assertAlmostEqual(legacy.old_potential(s1,s2),legacy.new_potential(x,y),places=7)

    def test_self_pair_split_is_two_mu2_not_mu2(self):
        s = scalar_spectrum('A_+0',1000.,2000.,100j,manifest=self.manifest)
        self.assertEqual(s.by_label('S1_minus').mass_squared_gev2,800.)
        self.assertEqual(s.by_label('S1_plus').mass_squared_gev2,1200.)
        self.assertEqual(s.by_label('S2').mass_squared_gev2,2000.)

    def test_tachyon_and_forbidden_bilinear_fail_closed(self):
        s=scalar_spectrum('A_+0',100.,800.,60j,manifest=self.manifest)
        self.assertFalse(s.positive)
        with self.assertRaisesRegex(ValueError,'non-positive'):
            ordered_mass_events(s)
        with self.assertRaises(ValueError):
            scalar_spectrum('A_-4',100.,200.,1j,manifest=self.manifest)

    def test_event_order_is_from_mass_not_model(self):
        s=scalar_spectrum('A_-4',300**2,450**2,manifest=self.manifest)
        events=ordered_mass_events(s, [200.,600.])
        self.assertEqual([e.particle for e in events],
                         ['fermion:1','scalar:S2','scalar:S1','fermion:0'])
        np.testing.assert_allclose([e.mass_gev for e in events],[600,450,300,200])
        self.assertTrue(all(e.status=='spectrum_only_matching_not_applied' for e in events))

    def test_constant_running_crossings_all_types(self):
        samples=[RunningMassSample(float(mu),300.**2,450.**2,0j,(200.,600.))
                 for mu in (1000.,700.,520.,400.,250.,100.)]
        roots=find_mass_crossings('A_-4',samples,manifest=self.manifest)
        self.assertEqual([r.particle for r in roots],
                         ['fermion:1','scalar:S2','scalar:S1','fermion:0'])
        np.testing.assert_allclose([r.scale_gev for r in roots],
                                   [600,450,300,200],rtol=1e-12,atol=1e-9)
        self.assertTrue(all(r.relative_mass_scale_residual < 1e-10 for r in roots))

    def test_mixed_crossings_are_legacy_mass_roots(self):
        m1,m2,mu2=300.**2,430.**2,9_000.+7_000j
        legacy=MixedDoubletMassBasis.build('B_-1',m1,m2,mu2)
        samples=[RunningMassSample(t,m1,m2,mu2) for t in (900.,180.)]
        roots=find_mass_crossings('B_-1',samples,manifest=self.manifest)
        self.assertEqual([r.particle for r in roots],['scalar:Y','scalar:X'])
        np.testing.assert_allclose([r.scale_gev for r in roots],
                                   np.sqrt(legacy.eigenvalues_sq[::-1]),
                                   rtol=1e-12,atol=1e-9)

    def test_running_interpolation_diagonalizes_at_root(self):
        samples=[RunningMassSample(850.,300**2,500**2,5000+4000j),
                 RunningMassSample(170.,350**2,440**2,8000-2000j)]
        roots=find_mass_crossings('C_-1',samples,manifest=self.manifest)
        self.assertEqual([r.particle for r in roots],['scalar:Y','scalar:X'])
        for r in roots:
            self.assertLess(r.relative_mass_scale_residual,1e-10)

    def test_existing_report_audit_contract(self):
        from validation.matching.scalar.bc_mass_checks import audit_record
        rows=[{'mu_gev':mu,'mS1Sq_gev2':300**2,'mS2Sq_gev2':450**2,
               'mu2_gev2':{'real':0.,'imag':0.}} for mu in (1000.,500.,200.)]
        report={'format':'t3-continuous-general-scalar-candidate-v1',
                'status':'CandidateContinuousUVFermionThresholdEFT1Integrated',
                'model':'A_-4','uv_trajectory':rows,'eft1_trajectory':rows,
                'uv_fermion_threshold_state':{'mS1Sq':300**2,'mS2Sq':450**2},
                'quadratic_mu2_at_fermion_threshold_gev2':{'real':0.,'imag':0.},
                'heavy_fermion_threshold_masses_gev':[600.,200.]}
        result=audit_record(report,self.manifest)
        self.assertFalse(result['finite_matching_applied'])
        self.assertFalse(result['uv_fermion_crossings_available'])
        self.assertEqual([e['particle'] for e in result['at_grouped_F_mass_order']],
                         ['fermion:0','scalar:S2','scalar:S1','fermion:1'])
        self.assertEqual([e['particle'] for e in result['uv_scalar_crossings']],
                         ['scalar:S2','scalar:S1'])

    def test_no_crossing_not_assumed(self):
        samples=[RunningMassSample(1000.,100**2,110**2),
                 RunningMassSample(500.,100**2,110**2)]
        self.assertEqual(find_mass_crossings('A_-4',samples,manifest=self.manifest),())

    def test_reject_missing_or_nonphysical_trajectory(self):
        s=[RunningMassSample(1000.,300**2,400**2),
           RunningMassSample(1300.,300**2,400**2)]
        with self.assertRaisesRegex(ValueError,'descending'):
            find_mass_crossings('B_+1',s,manifest=self.manifest)
        with self.assertRaisesRegex(ValueError,'inventory'):
            find_mass_crossings('B_+1',[
                RunningMassSample(1000.,300**2,400**2,0j,(600.,)),
                RunningMassSample(100.,300**2,400**2)],manifest=self.manifest)

# Threshold boundary naming

"""Architecture contracts for numerical threshold-boundary naming."""


import ast
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RUNNING = PROJECT_ROOT / "Numerical" / "running"
FERMION = PROJECT_ROOT / "Numerical" / "Pipeline.py"
SCALAR = FERMION
TRAJECTORY = FERMION


def _source(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def test_fermion_threshold_module_describes_boundary_not_matching() -> None:
    source = _source(FERMION)
    tree = ast.parse(source, filename=str(FERMION))
    definitions = {
        node.name for node in tree.body
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef))
    }
    assert "fermion_threshold_masses" in definitions
    assert "build_intermediate_scalar_boundary" in definitions
    # Verify that the boundary projects to scalar-only state objects. This is
    # a state projection, not proof of one-loop hard-fermion EFT matching.
    assert "T3IntermediateScalarState(" in source
    assert "SharedT3IntermediateScalarState(" in source


def test_scalar_threshold_module_describes_final_sm_boundary() -> None:
    source = _source(SCALAR)
    assert "class FinalSMBoundaryState:" in source
    assert "def build_final_sm_boundary(" in source
    assert "def build_sm_weinberg_initial_conditions(" in source


def test_historical_threshold_modules_are_removed() -> None:
    assert not (PROJECT_ROOT / "Numerical" / "ThresholdMatching.py").exists()
    assert not (PROJECT_ROOT / "Numerical" / "FinalSMBoundary.py").exists()
    assert not (RUNNING / "FermionThresholdBoundary.py").exists()
    assert not (RUNNING / "ScalarThresholdBoundary.py").exists()


def test_t3_trajectory_uses_physical_boundary_names() -> None:
    source = _source(TRAJECTORY)
    assert "def run_renormalisable_t3_trajectory(" in source
    assert "build_intermediate_scalar_boundary(" in source
    assert "build_final_sm_boundary(" in source
    assert "build_sm_weinberg_initial_conditions(" in source
    assert "Numerical.ThresholdMatching" not in source
    assert "Numerical.FinalSMBoundary" not in source
