"""Optimisation regression checks."""
from __future__ import annotations

# Oscillation fit

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from Numerical.observables.OscillationLikelihood import OSCILLATION_OBSERVABLES, OscillationFitTarget, evaluate_mass_matrix_fit, evaluate_oscillation_fit, prediction_from_mass_matrix


def _mass_matrix() -> np.ndarray:
    # Generic complex symmetric matrix with non-trivial mixing.
    scale = 1.0e-11  # GeV ~ 0.01 eV
    return scale * np.array(
        [
            [2.5, 0.4 + 0.1j, 0.2 - 0.05j],
            [0.4 + 0.1j, 3.5, 0.6 + 0.2j],
            [0.2 - 0.05j, 0.6 + 0.2j, 5.0],
        ],
        dtype=complex,
    )


class OscillationFitTests(unittest.TestCase):
    def test_prediction_contains_canonical_observables(self) -> None:
        prediction = prediction_from_mass_matrix(
            _mass_matrix(),
            ordering="NO",
        )

        values = prediction.vector()

        self.assertEqual(values.shape, (5,))
        self.assertTrue(np.all(np.isfinite(values)))
        self.assertGreaterEqual(prediction.sin2_theta12, 0.0)
        self.assertLessEqual(prediction.sin2_theta12, 1.0)
        self.assertGreaterEqual(prediction.sin2_theta13, 0.0)
        self.assertLessEqual(prediction.sin2_theta13, 1.0)
        self.assertGreaterEqual(prediction.sin2_theta23, 0.0)
        self.assertLessEqual(prediction.sin2_theta23, 1.0)

    def test_target_equal_to_prediction_has_zero_chi2(self) -> None:
        prediction = prediction_from_mass_matrix(
            _mass_matrix(),
            ordering="NO",
        )
        values = prediction.as_dict()

        target = OscillationFitTarget.from_independent_errors(
            ordering="NO",
            central_values=values,
            one_sigma_errors={
                name: max(abs(values[name]) * 0.1, 1.0e-12)
                for name in values
            },
            source="unit-test",
        )

        result = evaluate_oscillation_fit(
            prediction,
            target,
        )

        self.assertAlmostEqual(result.chi2, 0.0)

    def test_one_sigma_single_pull_gives_chi2_one(self) -> None:
        prediction = prediction_from_mass_matrix(
            _mass_matrix(),
            ordering="NO",
        )

        central = prediction.as_dict()
        sigma = {
            name: max(abs(value) * 0.1, 1.0e-12)
            for name, value in central.items()
        }

        central = dict(central)
        central["sin2_theta13"] += sigma["sin2_theta13"]

        target = OscillationFitTarget.from_independent_errors(
            ordering="NO",
            central_values=central,
            one_sigma_errors=sigma,
        )

        result = evaluate_oscillation_fit(
            prediction,
            target,
        )

        self.assertAlmostEqual(
            result.chi2,
            1.0,
            places=12,
        )

    def test_correlated_covariance_is_used(self) -> None:
        prediction = prediction_from_mass_matrix(
            _mass_matrix(),
            ordering="NO",
        )

        names = ("sin2_theta12", "sin2_theta13")
        pred = prediction.vector(names)

        covariance = np.array(
            [
                [0.01**2, 0.5 * 0.01 * 0.02],
                [0.5 * 0.01 * 0.02, 0.02**2],
            ],
            dtype=float,
        )

        target = OscillationFitTarget(
            ordering="NO",
            observable_names=names,
            central_values=pred + np.array([0.01, 0.02]),
            covariance=covariance,
            source="correlated-test",
        ).validated()

        result = evaluate_oscillation_fit(
            prediction,
            target,
        )

        expected_residual = np.array([-0.01, -0.02])
        expected = float(
            expected_residual
            @ np.linalg.inv(covariance)
            @ expected_residual
        )

        self.assertAlmostEqual(
            result.chi2,
            expected,
            places=12,
        )

    def test_json_target_loader(self) -> None:
        prediction = prediction_from_mass_matrix(
            _mass_matrix(),
            ordering="NO",
        )
        central = prediction.as_dict()

        payload = {
            "source": "synthetic-test-release",
            "ordering": "NO",
            "central_values": central,
            "one_sigma_errors": {
                name: max(abs(value) * 0.1, 1.0e-12)
                for name, value in central.items()
            },
        }

        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "target.json"
            path.write_text(
                json.dumps(payload, indent=2),
                encoding="utf-8",
            )

            target = OscillationFitTarget.from_json(
                path
            )

        self.assertEqual(
            target.observable_names,
            OSCILLATION_OBSERVABLES,
        )
        self.assertEqual(
            target.source,
            "synthetic-test-release",
        )

        result = evaluate_mass_matrix_fit(
            _mass_matrix(),
            target,
        )
        self.assertAlmostEqual(result.chi2, 0.0)

    def test_ordering_mismatch_is_rejected(self) -> None:
        prediction = prediction_from_mass_matrix(
            _mass_matrix(),
            ordering="NO",
        )

        target = OscillationFitTarget.from_independent_errors(
            ordering="IO",
            central_values=prediction.as_dict(),
            one_sigma_errors={
                name: max(abs(value) * 0.1, 1.0e-12)
                for name, value in prediction.as_dict().items()
            },
        )

        with self.assertRaisesRegex(
            ValueError,
            "mass orderings differ",
        ):
            evaluate_oscillation_fit(
                prediction,
                target,
            )

# Oscillation optimizer

import math
from pathlib import Path
import tempfile
import unittest

import numpy as np

from Numerical.optimisation.Fit import EvaluationRecorder, OptimizerParameter, estimate_local_sensitivities, load_optimizer_best, optimise_reduced_least_squares, unit_vector_from_parameters


class _ToyFit:
    def __init__(self, residual):
        residual = np.asarray(residual, dtype=float)
        self.whitened_residual = residual
        self.observable_names = ("r1", "r2")
        self.prediction = residual
        self.ordering = "NO"
        self.chi2 = float(np.dot(residual, residual))


class OptimizerTests(unittest.TestCase):
    def test_linear_and_log_unit_roundtrip(self):
        parameters = (
            OptimizerParameter("x", -2.0, 2.0, "linear"),
            OptimizerParameter("y", 1.0e-3, 1.0e1, "log"),
        )
        values = {"x": 0.75, "y": 0.2}
        z = unit_vector_from_parameters(parameters, values)
        rebuilt = {
            parameter.name: parameter.from_unit(value)
            for parameter, value in zip(parameters, z)
        }
        self.assertAlmostEqual(rebuilt["x"], values["x"])
        self.assertAlmostEqual(
            math.log(rebuilt["y"]),
            math.log(values["y"]),
            places=12,
        )

    def test_sensitivity_finds_influential_parameters(self):
        parameters = (
            OptimizerParameter("x", -2.0, 2.0),
            OptimizerParameter("y", -2.0, 2.0),
            OptimizerParameter("z", -2.0, 2.0),
        )

        def evaluator(values):
            return _ToyFit(
                [
                    10.0 * (values["x"] - 0.4),
                    0.5 * (values["y"] + 0.2),
                ]
            )

        recorder = EvaluationRecorder(
            evaluator=evaluator,
            parameters=parameters,
            observable_names=("r1", "r2"),
        )
        seed = unit_vector_from_parameters(
            parameters,
            {"x": 0.0, "y": 0.0, "z": 0.0},
        )
        _, ranked = estimate_local_sensitivities(
            recorder,
            seed,
            step=0.02,
        )

        self.assertEqual(ranked[0].name, "x")
        self.assertGreater(ranked[0].score, ranked[1].score)
        self.assertEqual(ranked[-1].name, "z")
        self.assertAlmostEqual(ranked[-1].score, 0.0, places=10)

    def test_previous_optimizer_best_can_be_warm_started(self):
        payload = {
            "status": "Success",
            "best": {
                "chi2": 12.5,
                "parameters": {
                    "x": 0.25,
                    "y": -0.5,
                },
                "ordering": "NO",
                "prediction": {"dummy": 1.0},
            },
        }

        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "optimizer.json"
            path.write_text(
                __import__("json").dumps(payload),
                encoding="utf-8",
            )
            seed = load_optimizer_best(path)

        self.assertEqual(seed["source_kind"], "optimizer_result")
        self.assertIsNone(seed["index"])
        self.assertAlmostEqual(seed["chi2"], 12.5)
        self.assertAlmostEqual(seed["parameters"]["x"], 0.25)
        self.assertAlmostEqual(seed["parameters"]["y"], -0.5)

    def test_reduced_least_squares_improves_toy_fit(self):
        parameters = (
            OptimizerParameter("x", -2.0, 2.0),
            OptimizerParameter("y", -2.0, 2.0),
            OptimizerParameter("z", -2.0, 2.0),
        )

        def evaluator(values):
            return _ToyFit(
                [
                    values["x"] - 0.4,
                    values["y"] + 0.2,
                ]
            )

        with tempfile.TemporaryDirectory() as temporary:
            recorder = EvaluationRecorder(
                evaluator=evaluator,
                parameters=parameters,
                observable_names=("r1", "r2"),
                checkpoint_path=Path(temporary) / "checkpoint.json",
            )
            seed = unit_vector_from_parameters(
                parameters,
                {"x": 1.5, "y": 1.4, "z": 0.3},
            )

            baseline, ranked = estimate_local_sensitivities(
                recorder,
                seed,
                step=0.02,
            )
            baseline_chi2 = float(np.dot(baseline, baseline))

            solution, active = optimise_reduced_least_squares(
                recorder,
                seed,
                ranked,
                active_count=2,
                max_nfev=40,
            )

            self.assertTrue(solution.success)
            self.assertEqual(set(active), {"x", "y"})
            self.assertIsNotNone(recorder.best)
            self.assertLess(recorder.best["chi2"], baseline_chi2)
            self.assertLess(recorder.best["chi2"], 1.0e-10)
            self.assertTrue(
                (Path(temporary) / "checkpoint.json").is_file()
            )

# Yukawa similarity

"""Isolated tests for Yukawa grouping, without running the physics pipeline."""
import numpy as np

from Numerical.optimisation.YukawaSimilarity import group_collection, make_candidate, pair_distance


def _case(name, x):
    matrix = np.eye(3, dtype=complex) * x
    return {"model": name, "sha256": name, "pair": (matrix, matrix),
            "payload": {"representation": {"alpha": len(name)},
                        "base_state": {"ordinary": {
                            "y1": {"real": (matrix.real).tolist(), "imag": (matrix.imag).tolist()},
                            "y2": {"real": (matrix.real).tolist(), "imag": (matrix.imag).tolist()},
                            "lambdaT3": {"real": 0.1, "imag": 0.0}}}}}


def test_distance_and_clustering():
    a, b, c = [_case(*p) for p in (("a", 1.0), ("b", 1.01), ("c", 4.0))]
    assert pair_distance(a["pair"], a["pair"]) == 0
    assert np.isclose(pair_distance(a["pair"], b["pair"]), pair_distance(b["pair"], a["pair"]))
    result = group_collection([c, a, b], threshold=0.1)
    assert [g["size"] for g in result["groups"]] == [2, 1]
    assert result["groups"][0]["reference_model"] == "a"


def test_candidate_only_changes_yukawas():
    a, b = _case("a", 1.0), _case("b", 2.0)
    candidate = make_candidate(a, b)
    assert candidate["base_state"]["ordinary"]["y1"] == b["payload"]["base_state"]["ordinary"]["y1"]
    assert candidate["base_state"]["ordinary"]["lambdaT3"] == a["payload"]["base_state"]["ordinary"]["lambdaT3"]
    assert candidate["representation"] == a["payload"]["representation"]
    assert candidate["yukawa_grouping"]["status"] == "UNVALIDATED_REFERENCE_REPLACEMENT"
