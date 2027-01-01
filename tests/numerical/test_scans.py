"""Scans regression checks."""
from __future__ import annotations

# Parameter scan

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from Numerical.observables.OscillationLikelihood import OscillationFitResult
from Numerical.optimisation.Scan import ScanParameter, grid_parameter_points, random_parameter_points, run_parameter_scan, scan_result_to_json_dict, write_scan_result


def _fit(
    parameters,
) -> OscillationFitResult:
    x = float(parameters["x"])
    y = float(parameters.get("y", 0.0))

    chi2 = (x - 2.0) ** 2 + y**2

    return OscillationFitResult(
        ordering="NO",
        chi2=chi2,
        observable_names=(
            "sin2_theta12",
            "sin2_theta13",
        ),
        prediction=np.array([x, y], dtype=float),
        target=np.array([2.0, 0.0], dtype=float),
        residual=np.array(
            [x - 2.0, y],
            dtype=float,
        ),
        whitened_residual=np.array(
            [x - 2.0, y],
            dtype=float,
        ),
        source="synthetic",
    )


class ParameterScanTests(unittest.TestCase):
    def test_cartesian_configured_evaluator(self):
        from Numerical.optimisation.Scan import build_configured_evaluator, execute_scan
        from Numerical.optimisation.ScanConfig import load_scan_config, validate_scan_inputs
        root = Path(__file__).resolve().parents[2]
        cfg = json.loads((root / "examples/cartesian_scan.json").read_text())
        cfg["files"]["oscillation_target"] = str(root / "configs/targets/nufit_6_1_ic24_no.json")
        cfg["scan"]["n_points"] = 1
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            cfg["output"] = {"result_json": str(directory / "result.json"),
                             "checkpoint_json": str(directory / "checkpoint.json")}
            path = directory / "config.json"
            path.write_text(json.dumps(cfg))
            config = load_scan_config(path)
            points = validate_scan_inputs(config)
            evaluation = build_configured_evaluator(config)(points[0])
            self.assertTrue(np.isfinite(evaluation.chi2))
            result = execute_scan(config)
            self.assertAlmostEqual(result.best_point.chi2, evaluation.chi2)
            report = json.loads(config.output_path.read_text())
            self.assertFalse(report["physics_provenance"]["complete_native_matching_certified"])
            self.assertEqual(report["physics_provenance"]["backend"], "cartesian")

    def test_cartesian_memory_matches_saved_endpoint(self):
        from unittest.mock import patch
        from Numerical.Pipeline import evaluate_cartesian_case, run_cartesian_case
        root = Path(__file__).resolve().parents[2]
        point = json.loads((root / "examples/cartesian_scan.json").read_text())["base_state"]
        original = json.dumps(point)
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            cfg = directory / "point.json"
            cfg.write_text(original)
            for mode in ("strict_one_loop", "rge_improved"):
                with patch("numpy.savez_compressed", side_effect=AssertionError("unexpected file write")):
                    report, arrays = evaluate_cartesian_case(point, mode=mode)
                self.assertEqual(json.dumps(point), original)
                self.assertNotIn("input_sha256", report)
                self.assertNotIn("output_npz_sha256", report)
                saved = run_cartesian_case(cfg, directory / mode, mode=mode)
                self.assertEqual(report["observables"], saved["observables"])
                self.assertIn("input_sha256", saved)
                for name, group in arrays.items():
                    with np.load(directory / mode / name, allow_pickle=False) as archive:
                        self.assertEqual(set(group), set(archive.files))
                        for key, value in group.items():
                            np.testing.assert_array_equal(value, archive[key])

    def test_cartesian_benchmark_search_and_cache(self):
        from unittest.mock import patch
        from Numerical.optimisation.BenchmarkSearch import resolve_model_benchmark
        from common.RunRecords import RunRecord
        root = Path(__file__).resolve().parents[2]
        config = json.loads((root / "examples/cartesian_benchmark.json").read_text())
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            record = RunRecord("A_-4", -4, 1, 3, 2, 0, {}, directory)
            path = directory / "benchmark.json"
            config["benchmark_search"]["local_refinement"]["enabled"] = False
            result = resolve_model_benchmark(record=record, payload=config, cache_path=path)
            self.assertEqual(result.metadata["status"], "Searched")
            self.assertFalse(result.metadata["complete_native_matching_certified"])
            self.assertEqual(result.metadata["failed_point_count"], 0)
            cached = json.loads(path.read_text())
            self.assertEqual(cached["compatibility"]["backend"], "cartesian")
            self.assertEqual(cached["best"]["chi2"], result.metadata["chi2"])
            self.assertEqual(result.payload["base_state"]["Y"]["real"][0][0][0],
                             cached["best"]["parameters"]["y1_00"])
            with patch("Numerical.optimisation.BenchmarkSearch._build_evaluator",
                       side_effect=AssertionError("cached run repeated calculation")):
                repeat = resolve_model_benchmark(record=record, payload=config, cache_path=path)
                self.assertEqual(repeat.metadata["status"], "Cached")
                self.assertEqual(repeat.payload, result.payload)
                config["numerical"]["mode"] = "strict_one_loop"
                with self.assertRaisesRegex(AssertionError, "cached run repeated"):
                    resolve_model_benchmark(record=record, payload=config, cache_path=path)
            record.alpha = -2
            with self.assertRaisesRegex(ValueError, "does not match"):
                resolve_model_benchmark(record=record, payload=config, cache_path=path)

    def test_grid_cartesian_product(self) -> None:
        points = grid_parameter_points(
            {
                "x": [1.0, 2.0],
                "y": [0.0, 1.0, 2.0],
            }
        )

        self.assertEqual(len(points), 6)
        self.assertEqual(
            points[0],
            {"x": 1.0, "y": 0.0},
        )
        self.assertEqual(
            points[-1],
            {"x": 2.0, "y": 2.0},
        )

    def test_random_scan_is_reproducible(self) -> None:
        parameters = (
            ScanParameter(
                "linear",
                0.0,
                1.0,
                "linear",
            ),
            ScanParameter(
                "log",
                1.0e-3,
                1.0e3,
                "log",
            ),
        )

        first = random_parameter_points(
            parameters,
            5,
            seed=12345,
        )
        second = random_parameter_points(
            parameters,
            5,
            seed=12345,
        )

        self.assertEqual(first, second)

        for point in first:
            self.assertGreaterEqual(
                point["linear"],
                0.0,
            )
            self.assertLess(
                point["linear"],
                1.0,
            )
            self.assertGreaterEqual(
                point["log"],
                1.0e-3,
            )
            self.assertLess(
                point["log"],
                1.0e3,
            )

    def test_best_and_accepted_points(self) -> None:
        points = grid_parameter_points(
            {
                "x": [1.0, 2.0, 3.0],
                "y": [0.0],
            }
        )

        result = run_parameter_scan(
            points,
            _fit,
            accepted_chi2_max=0.5,
        )

        self.assertEqual(
            result.best_point.parameters["x"],
            2.0,
        )
        self.assertEqual(
            result.best_point.chi2,
            0.0,
        )
        self.assertEqual(
            len(result.accepted_points),
            1,
        )

    def test_failed_point_is_retained(self) -> None:
        def evaluator(parameters):
            if parameters["x"] < 0.0:
                raise RuntimeError(
                    "unphysical point"
                )
            return _fit(parameters)

        result = run_parameter_scan(
            [
                {"x": 2.0},
                {"x": -1.0},
            ],
            evaluator,
        )

        self.assertEqual(
            len(result.successful_points),
            1,
        )
        self.assertEqual(
            len(result.failed_points),
            1,
        )
        self.assertIn(
            "unphysical point",
            result.failed_points[0].error,
        )

    def test_fail_fast_propagates_error(self) -> None:
        def evaluator(_parameters):
            raise RuntimeError("stop")

        with self.assertRaisesRegex(
            RuntimeError,
            "stop",
        ):
            run_parameter_scan(
                [{"x": 1.0}],
                evaluator,
                fail_fast=True,
            )

    def test_progress_and_checkpoint_callbacks_run_each_point(self) -> None:
        progress = []
        checkpoints = []

        result = run_parameter_scan(
            [{"x": 1.0}, {"x": 2.0}, {"x": 3.0}],
            _fit,
            progress_callback=lambda completed, total, point: progress.append(
                (completed, total, point.index, point.status)
            ),
            checkpoint_callback=lambda partial: checkpoints.append(
                len(partial.points)
            ),
        )

        self.assertEqual(len(result.points), 3)
        self.assertEqual(checkpoints, [1, 2, 3])
        self.assertEqual(
            progress,
            [
                (1, 3, 0, "Success"),
                (2, 3, 1, "Success"),
                (3, 3, 2, "Success"),
            ],
        )

    def test_json_output_contains_best_point(self) -> None:
        result = run_parameter_scan(
            [
                {"x": 1.0},
                {"x": 2.0},
                {"x": 3.0},
            ],
            _fit,
        )

        payload = scan_result_to_json_dict(
            result
        )

        self.assertEqual(
            payload["best_point_index"],
            1,
        )
        self.assertEqual(
            payload["best_chi2"],
            0.0,
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            path = (
                Path(tmpdir)
                / "scan"
                / "result.json"
            )

            written = write_scan_result(
                result,
                path,
            )

            loaded = json.loads(
                written.read_text(
                    encoding="utf-8"
                )
            )

        self.assertEqual(
            loaded["successful_point_count"],
            3,
        )
        self.assertEqual(
            loaded["best_point_index"],
            1,
        )

# Scan cli

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from Numerical.optimisation.ScanConfig import _set_bound_value, _validate_rgbeta_payload_compatibility, build_scan_points, build_uv_state_from_config, load_scan_config
from Numerical.State import T3Representation


def _write_fixture_tree(root: Path) -> Path:
    uv = root / "uv.json"
    eft1 = root / "eft1.json"
    final = root / "final.json"
    target = root / "target.json"

    uv.write_text(
        json.dumps(
            {
                "status": "Success",
                "metadata": {},
                "report_betas": {},
            }
        ),
        encoding="utf-8",
    )
    eft1.write_text(
        json.dumps(
            {
                "status": "Success",
                "metadata": {},
                "report_betas": {},
            }
        ),
        encoding="utf-8",
    )
    final.write_text(
        json.dumps(
            {
                "status": "Success",
                "combined": {
                    "ready_for_physical_majorana_numerics": True
                },
            }
        ),
        encoding="utf-8",
    )
    target.write_text(
        json.dumps(
            {
                "source": "synthetic",
                "ordering": "NO",
                "central_values": {
                    "delta_m21_sq_ev2": 1.0,
                    "delta_m3l_sq_ev2": 2.0,
                    "sin2_theta12": 0.3,
                    "sin2_theta13": 0.02,
                    "sin2_theta23": 0.5,
                },
                "one_sigma_errors": {
                    "delta_m21_sq_ev2": 0.1,
                    "delta_m3l_sq_ev2": 0.1,
                    "sin2_theta12": 0.1,
                    "sin2_theta13": 0.01,
                    "sin2_theta23": 0.1,
                },
            }
        ),
        encoding="utf-8",
    )

    zero = [[0.0, 0.0, 0.0] for _ in range(3)]

    config = {
        "representation": {
            "d_s1": 1,
            "d_s2": 3,
            "d_f": 2,
            "alpha": 0,
            "shared_scalar": False,
        },
        "scales": {
            "mu_fermion_threshold_gev": 1.0e10,
            "mu_scalar_threshold_gev": 7.0e9,
            "mu_low_gev": 1.0e3,
        },
        "files": {
            "uv_rgbeta": "uv.json",
            "eft1_rgbeta": "eft1.json",
            "final_weinberg": "final.json",
            "oscillation_target": "target.json",
        },
        "output": {
            "result_json": "out/scan.json"
        },
        "base_state": {
            "mu_gev": 1.0e12,
            "sm": {
                "gY": 0.36,
                "g2": 0.65,
                "g3": 0.9,
                "lambdaH": 0.25,
                "yu": {
                    "real": [
                        [1e-5, 0.0, 0.0],
                        [0.0, 7e-3, 0.0],
                        [0.0, 0.0, 0.75],
                    ],
                    "imag": zero,
                },
                "yd": {
                    "real": [
                        [2e-5, 0.0, 0.0],
                        [0.0, 4e-4, 0.0],
                        [0.0, 0.0, 1.8e-2],
                    ],
                    "imag": zero,
                },
                "ye": {
                    "real": [
                        [3e-6, 0.0, 0.0],
                        [0.0, 6e-4, 0.0],
                        [0.0, 0.0, 1e-2],
                    ],
                    "imag": zero,
                },
            },
            "ordinary": {
                "y1": {
                    "real": [
                        [0.05, 0.0, 0.0],
                        [0.0, 0.07, 0.0],
                        [0.0, 0.0, 0.09],
                    ],
                    "imag": zero,
                },
                "y2": {
                    "real": [
                        [0.04, 0.0, 0.0],
                        [0.0, 0.06, 0.0],
                        [0.0, 0.0, 0.08],
                    ],
                    "imag": zero,
                },
                "MF": {
                    "real": [
                        [1e10, 0.0, 0.0],
                        [0.0, 1.1e10, 0.0],
                        [0.0, 0.0, 1.2e10],
                    ],
                    "imag": zero,
                },
                "mS1Sq": 6.4e19,
                "mS2Sq": 4.9e19,
                "lambdaS1": 0.1,
                "lambdaS2": 0.12,
                "lambdaH1": 0.02,
                "lambdaH2": 0.03,
                "lambda12": 0.01,
                "lambdaT3": {
                    "real": 0.005,
                    "imag": 0.002,
                },
                "lambdaH2Adj": 0.004,
                "lambdaS2Adj": 0.006,
            },
        },
        "scan": {
            "mode": "grid",
            "bindings": {
                "lambda_re": "ordinary.lambdaT3.real",
                "y11": "ordinary.y1.real.0.0",
            },
            "values": {
                "lambda_re": [0.001, 0.002],
                "y11": [0.03, 0.04],
            },
        },
    }

    config_path = root / "scan.json"
    config_path.write_text(
        json.dumps(config, indent=2),
        encoding="utf-8",
    )
    return config_path


class ScanCLITests(unittest.TestCase):
    def test_nested_binding_supports_matrix_entries(self) -> None:
        payload = {
            "ordinary": {
                "lambdaT3": {"real": 0.1, "imag": 0.0},
                "y1": {"real": [[1.0, 2.0], [3.0, 4.0]]},
            }
        }

        _set_bound_value(
            payload,
            "ordinary.lambdaT3.real",
            0.25,
        )
        _set_bound_value(
            payload,
            "ordinary.y1.real.1.0",
            9.0,
        )

        self.assertEqual(
            payload["ordinary"]["lambdaT3"]["real"],
            0.25,
        )
        self.assertEqual(
            payload["ordinary"]["y1"]["real"][1][0],
            9.0,
        )

    def test_relative_paths_resolve_from_config_directory(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            path = _write_fixture_tree(root)
            config = load_scan_config(path)

            self.assertEqual(
                config.uv_rgbeta_path,
                (root / "uv.json").resolve(),
            )
            self.assertEqual(
                config.output_path,
                (root / "out" / "scan.json").resolve(),
            )
            self.assertEqual(
                config.checkpoint_path,
                (root / "out" / "scan.checkpoint.json").resolve(),
            )

    def test_grid_points_follow_bindings(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            config = load_scan_config(
                _write_fixture_tree(Path(tmpdir))
            )
            points = build_scan_points(config)

        self.assertEqual(len(points), 4)
        self.assertEqual(
            points[0],
            {"lambda_re": 0.001, "y11": 0.03},
        )
        self.assertEqual(
            points[-1],
            {"lambda_re": 0.002, "y11": 0.04},
        )

    def test_bound_parameters_construct_valid_uv_state(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            config = load_scan_config(
                _write_fixture_tree(Path(tmpdir))
            )
            state = build_uv_state_from_config(
                config,
                {
                    "lambda_re": 0.009,
                    "y11": 0.11,
                },
            )

        self.assertAlmostEqual(
            state.lambdaT3.real,
            0.009,
        )
        self.assertAlmostEqual(
            state.lambdaT3.imag,
            0.002,
        )
        self.assertAlmostEqual(
            state.y1[0, 0].real,
            0.11,
        )
        self.assertEqual(
            state.representation.d_s2,
            3,
        )

    def test_shared_scalar_cli_config_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            path = _write_fixture_tree(root)
            payload = json.loads(
                path.read_text(encoding="utf-8")
            )
            payload["representation"]["shared_scalar"] = True
            path.write_text(
                json.dumps(payload),
                encoding="utf-8",
            )

            with self.assertRaisesRegex(
                ValueError,
                "ordinary split-scalar",
            ):
                load_scan_config(path)

    def test_uv_payload_representation_mismatch_is_rejected(self) -> None:
        representation = T3Representation(
            d_s1=1,
            d_s2=3,
            d_f=2,
            alpha=0,
            shared_scalar=False,
        ).validated()

        payload = {
            "status": "Success",
            "metadata": {
                "dS1": 2,
                "dS2": 2,
                "dF": 1,
                "alpha": -1,
                "ReportBetaConvention": (
                    "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"
                ),
            },
            "report_betas": {},
        }

        with self.assertRaisesRegex(
            ValueError,
            "representation mismatch",
        ):
            _validate_rgbeta_payload_compatibility(
                payload=payload,
                representation=representation,
                payload_name="UV RGBeta payload",
                eft1=False,
            )

    def test_eft1_stage_metadata_is_checked(self) -> None:
        representation = T3Representation(
            d_s1=2,
            d_s2=2,
            d_f=1,
            alpha=-1,
            shared_scalar=False,
        ).validated()

        payload = {
            "status": "Success",
            "metadata": {
                "dS1": 2,
                "dS2": 2,
                "dF": 1,
                "alpha": -1,
                "IntegratedField": "S1",
                "ActiveBSMFields": ["F", "S2"],
                "ReportBetaConvention": (
                    "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"
                ),
            },
            "report_betas": {},
        }

        with self.assertRaisesRegex(
            ValueError,
            "post-F EFT1 stage",
        ):
            _validate_rgbeta_payload_compatibility(
                payload=payload,
                representation=representation,
                payload_name="EFT1 RGBeta payload",
                eft1=True,
            )
