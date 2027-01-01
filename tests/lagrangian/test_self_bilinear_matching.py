"""Self bilinear matching regression checks."""
from __future__ import annotations

# General d m2 sequential matching

"""Contract tests for the integrated local general D(-2) sequential runner.

No Mathematica installation or live matching required. Uses small synthetic
reports solely to test control flow and fail-closed validation.
"""
from common.MatchingSource import matching_source, matching_source_digest

import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

SCRIPT = Path(__file__).resolve().parents[2] / "validation/matching/scalar/RunGeneralDMinus2SequentialMatching.py"
SPEC = importlib.util.spec_from_file_location("general_d2_seq", SCRIPT)
assert SPEC and SPEC.loader
m = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(m)


def reports():
    return {
        "scalar_hard_one_loop": {"Status": "FullEFT1OneLoopPostprocessed",
            "OneLoopRawMatchReturned": True, "MatchResultContainsHbar": True,
            "ProcessedEFTHasHbar": True, "RemainingHeavyFields": [],
            "WeinbergExtractionStatus": "Success", "WeinbergTermCount": 68,
            "ProcessingStages": [{"Status": "Returned"}] * 4},
        "components": {"Status": "ComponentsAudited", "HardC5LinearInHbar": True,
            "DirectRunningHasExplicitHbar": False, "HardWeinbergTermCount": 68,
            "InheritedPureSMWeinbergTermCount": 12},
        "operator_structure": {"Status": "WeinbergStructureAudited",
            "AllCandidateTermsHaveTwoLeptonsTwoHiggs": True,
            "AllCandidateTermsHaveUnambiguousChirality": True,
            "HardC5IsLinearInHbar": True, "InheritedC5IsLinearInHbar": True},
        "running_symmetry": {"Status": "RunningSymmetryAudited",
            "SymmetricModuloSummationDummies": True,
            "RunningFlavourSymmetryCertifiedModuloDummyRenaming": True,
            "AlphaNormalizedResidualTermCount": 0},
        "candidate_assembly": {"Status": "C5FlavourCandidateExported",
            "FixedOrderC5CandidateAssembled": True,
            "EachHolomorphicTermHasTwoDifferentLeptonFlavourLabels": True,
            "HardSymmetricByConstruction": True, "InheritedSymmetricByConstruction": True,
            "RunningSymmetricModuloSummationDummies": True,
            "TotalCandidateLinearInHbar": True},
        "warsaw_reference": {"Status": "WarsawNormalizationReferenceAudited",
            "ProjectExtractorRecognizesWarsawWeinbergOperator": True,
            "ProjectExtractorLinearOnWarsawReference": True,
            "WarsawOrderedCoefficientWithReferenceCouplingsSetToOne": "1",
            "WarsawOrderedCoefficientUnitWilsonFactorNumeric": True,
            "WarsawSymmetricUnitWilsonFactorAssumingEqualPQandQP": "2",
            "WarsawOperatorNeutrinoVEVComponentIsPlusVSquaredOverTwo": True},
        "benchmark": {"Status": "ProvisionalFinitePartBenchmarkEvaluated",
            "NeutrinoMasses_eV": [0.0, 0.00056384, 0.001938],
            "MassSquaredDifferences_eV2": [3.2e-7, 3.75e-6],
            "FinitePartOnly": True, "RenormalizationCertified": False,
            "C5RelativeSymmetryResidual": 0},
        "exact_pole": {"Status": "ExactNF1PoleCancellationVerified", "NF": 1,
            "ExactPoleCancellationVerifiedForNF1": True,
            "ExactZeroByTogether": True, "ReducedResidueTermCount": 0},
    }


class ReportContractTests(unittest.TestCase):
    def test_every_nominal_report_passes(self):
        for stage, report in reports().items():
            with self.subTest(stage=stage):
                m.validate_report(stage, report)

    def test_warsaw_exporter_actual_json_string_factors(self):
        d = reports()["warsaw_reference"]
        self.assertIsNone(m.validate_report("warsaw_reference", d))
        numeric = {**d,
                   "WarsawOrderedCoefficientWithReferenceCouplingsSetToOne": 1,
                   "WarsawSymmetricUnitWilsonFactorAssumingEqualPQandQP": 2}
        self.assertIsNone(m.validate_report("warsaw_reference", numeric))

    def test_warsaw_report_rejects_wrong_factors_or_false_numeric_flag(self):
        for key, value in (
            ("WarsawOrderedCoefficientWithReferenceCouplingsSetToOne", "0"),
            ("WarsawOrderedCoefficientWithReferenceCouplingsSetToOne", "1.0"),
            ("WarsawOrderedCoefficientWithReferenceCouplingsSetToOne", True),
            ("WarsawSymmetricUnitWilsonFactorAssumingEqualPQandQP", "1"),
            ("WarsawSymmetricUnitWilsonFactorAssumingEqualPQandQP", "2.0"),
            ("WarsawOrderedCoefficientUnitWilsonFactorNumeric", False),
        ):
            with self.subTest(field=key, value=value):
                d = {**reports()["warsaw_reference"], key: value}
                with self.assertRaises(m.PipelineFailure):
                    m.validate_report("warsaw_reference", d)

    def test_bad_status_rejected(self):
        for stage, report in reports().items():
            with self.subTest(stage=stage):
                report = {**report, "Status": "Failed"}
                with self.assertRaises(m.PipelineFailure):
                    m.validate_report(stage, report)

    def test_pole_must_cancel_exactly(self):
        d = reports()["exact_pole"]
        d["ReducedResidueTermCount"] = 1
        with self.assertRaises(m.PipelineFailure):
            m.validate_report("exact_pole", d)

    def test_running_symmetry_modulo_bound_indices(self):
        d = reports()["running_symmetry"]
        d["SymmetricModuloSummationDummies"] = False
        with self.assertRaises(m.PipelineFailure):
            m.validate_report("running_symmetry", d)

    def test_hard_match_must_complete_all_processing_stages(self):
        d = reports()["scalar_hard_one_loop"]
        d["ProcessingStages"][2] = {"Status": "Aborted"}
        with self.assertRaises(m.PipelineFailure):
            m.validate_report("scalar_hard_one_loop", d)

    def test_complex_symmetric_matrix_requires_finite_takagi_masses(self):
        d = reports()["benchmark"]
        d["NeutrinoMasses_eV"] = [0, float("nan"), 0.001]
        with self.assertRaises(m.PipelineFailure):
            m.validate_report("benchmark", d)

    def test_mass_audit_rejects_stale_light_mass_counting(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "profile_full_scalar_one_loop_audit.json"
            d = {k: True for k in (
                "AllPhysicalScalarsRegisteredHeavy", "MassPowerCountingPromotionOnly",
                "PureHeavyQuadraticAlphaEqualToFreeLag", "ExactReversibleMassPromotion",
                "CheckLagrangianPassed", "SMAlphaComparisonCertified",
                "NoLinearHeavyScalarSources", "FullPhysicalSMIncluded")}
            d["Status"] = "Passed"
            p.write_text(json.dumps(d))
            m.validate_mass_audit(Path(tmp))
            d["MassPowerCountingPromotionOnly"] = False
            p.write_text(json.dumps(d))
            with self.assertRaises(m.PipelineFailure):
                m.validate_mass_audit(Path(tmp))

    def test_missing_json_fails_closed(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(m.PipelineFailure):
                m.read_object(Path(d) / "absent.json")

    def test_invalid_json_fails_closed(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "bad.json"
            p.write_text('')
            with self.assertRaises(m.PipelineFailure):
                m.read_object(p)

    def test_boundary_hashes_change_on_modification(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d)
            data = out / "data"
            data.mkdir()
            for name in m.BOUNDARY_FILES:
                (data / name).write_bytes(name.encode())
            original = m.boundary_hashes(out)
            self.assertEqual(len(original), 4)
            (data / m.BOUNDARY_FILES[2]).write_bytes(b"modified")
            self.assertNotEqual(original, m.boundary_hashes(out))

    def test_no_legacy_scalar_driver_overwrite(self):
        contents = SCRIPT.read_text(encoding="utf-8")
        self.assertIn('SCALAR_DRIVER = "Thresholds.wl"', contents)
        self.assertIn('phase_resolved_singlet=True, driver=path', contents)
        self.assertNotIn('scalar-real-singlet-profile', contents)

    def test_order_hard_before_candidate_before_pole(self):
        source = SCRIPT.read_text(encoding="utf-8")
        self.assertLess(source.index('wolfram("scalar_hard_one_loop"'),
                        source.index('wolfram("candidate_assembly"'))
        self.assertLess(source.index('wolfram("candidate_assembly"'),
                        source.index('wolfram("exact_pole"'))

    def test_strict_mass_order_promotion_in_consolidated_scalar_driver(self):
        wl = Path(__file__).resolve().parents[2] / "Lagrangian/matching/Thresholds.wl"
        t = matching_source(wl)
        basis = wl.with_name("MassBasis.wl").read_text(encoding="utf-8")
        self.assertIn('masses=Join[masses,{T3S2RMass,T3S2IMass}]', basis)
        self.assertIn('HoldPattern[Matchete`Coupling[mass,{},old]] :> Matchete`Coupling[mass,{},new]', basis)
        self.assertIn('T3ScalarMassOrder[expr,massSymbols,1,0]', t)
        self.assertIn('T3ScalarMassOrder[expr,massSymbols,0,1]', t)
        self.assertIn('Match[matchInput, EFTOrder -> 5, LoopOrder -> 1]', t)
        self.assertIn('PureHeavyQuadraticAlphaEqualToFreeLag', t)
        self.assertIn('NoLinearHeavyScalarSources', t)
        self.assertNotIn('RemoveField[y2Conj]', t)

    def test_scalar_launcher_does_not_overwrite_script_name_with_artifact_name(self):
        # Regression for an actual run: cleanup names must not shadow the
        # "Thresholds.wl" launch target.
        source = SCRIPT.read_text(encoding="utf-8")
        self.assertIn("for artifact_filename in (", source)
        self.assertIn("/ driver", source)
        self.assertIn("native_stage_command(name, args, wolframscript)", source)
        self.assertNotIn("ROOT / \"Lagrangian\" / filename", source)

    def test_run_command_rejects_nonexistent_wolfram_source_before_launch(self):
        with tempfile.TemporaryDirectory() as td:
            log_dir = Path(td)
            for bad in (log_dir / "missing.wl", log_dir / "missing.txt"):
                with self.subTest(path=bad), self.assertRaises(m.PipelineFailure):
                    m.run_command("probe", ["wolframscript", "-file", str(bad)],
                                  cap_seconds=30, log_dir=log_dir)

    def test_failed_run_exports_failure_manifest(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / "out"
            conf = Path(td) / "benchmark.json"
            conf.write_text("{}")
            with patch.object(m, "validate_sources"), \
                 patch.object(m, "run_command", side_effect=m.PipelineFailure("mock process crash")):
                with self.assertRaises(m.PipelineFailure):
                    m.run_pipeline(out, conf, reuse_boundary=False,
                        wolframscript="wolframscript", stage1_timeout=100,
                        python_stage_timeout=100, scalar_stage_timeout=90,
                        wolfram_timeout=180, startup_allowance=120)
            manifest = m.read_object(out / m.REL_RUN / "sequential_matching_manifest.json")
            self.assertEqual(manifest["status"], "Failed")
            self.assertEqual(manifest["failed_step"], "fermion_threshold")
            self.assertIn("mock process crash", manifest["error"])

    def test_resume_after_warsaw_does_not_repeat_scalar_matching(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / "out"
            profile = out / m.REL_PROFILE
            log_dir = out / m.REL_RUN
            profile.mkdir(parents=True)
            log_dir.mkdir(parents=True)
            for name in m.BOUNDARY_FILES:
                (out / "data" / name).write_bytes(name.encode())
            config = Path(td) / "benchmark.json"
            config.write_text("{}")
            all_reports = reports()
            stages = ("scalar_hard_one_loop", "components", "operator_structure",
                      "running_symmetry", "candidate_assembly", "warsaw_reference")
            prior_steps = []
            for stage in stages:
                (profile / m.STAGE_REPORTS[stage]).write_text(json.dumps(all_reports[stage]))
                rec = {"stage": stage, "exit_code": 0,
                       "timed_out": False, "elapsed_seconds": 0.5, "log": "fake"}
                if stage != "warsaw_reference":
                    rec["reported_status"] = m.EXPECTED_STATUSES[stage]
                prior_steps.append(rec)
            mass = {k: True for k in (
                "AllPhysicalScalarsRegisteredHeavy", "MassPowerCountingPromotionOnly",
                "PureHeavyQuadraticAlphaEqualToFreeLag", "ExactReversibleMassPromotion",
                "CheckLagrangianPassed", "SMAlphaComparisonCertified",
                "NoLinearHeavyScalarSources", "FullPhysicalSMIncluded")}
            mass["Status"] = "Passed"
            (profile / "profile_full_scalar_one_loop_audit.json").write_text(json.dumps(mass))
            for name in ("profile_full_scalar_one_loop_processed.wxf",
                         "profile_full_scalar_one_loop_hard_hbar_sector.wxf",
                         "profile_c5_flavour_candidate_total_provisional.wxf"):
                (profile / name).write_bytes(b"test")
            prior = {"status": "Failed", "failed_step": "warsaw_reference",
                     "mode": "ReuseVerifiedEFT1", "model": "D_-2",
                     "generated_utc": "2026-11-07T00:00:00Z",
                     "benchmark_config": str(config.resolve()),
                     "eft1_boundary_sha256": m.boundary_hashes(out),
                     "steps": prior_steps}
            manifest_path = log_dir / "sequential_matching_manifest.json"
            manifest_path.write_text(json.dumps(prior))
            commands = []

            def fake_run(stage, cmd, **kwargs):
                commands.append(stage)
                (profile / m.STAGE_REPORTS[stage]).write_text(json.dumps(all_reports[stage]))
                return {"stage": stage, "exit_code": 0,
                        "timed_out": False, "log": "fake", "elapsed_seconds": 0.1}

            with patch.object(m, "validate_sources"), \
                 patch.object(m, "initial_preflight", return_value=config), \
                 patch.object(m, "run_command", side_effect=fake_run):
                result = m.run_pipeline(
                    out, config, reuse_boundary=True,
                    wolframscript="wolframscript", stage1_timeout=120,
                    python_stage_timeout=120, scalar_stage_timeout=90,
                    wolfram_timeout=120, startup_allowance=120,
                    resume_from_benchmark=True)
            self.assertEqual(commands, ["benchmark", "exact_pole"])
            self.assertEqual(result["status"],
                             "SequentialC5BenchmarkReproduced_ProvisionalNormalization")
            self.assertEqual(result["mode"], "ResumeValidatedWarsawReference")
            self.assertTrue(result["resumed_from_previous_failed_run"])
            self.assertFalse(result["scalar_matching_executed_this_run"])
            self.assertEqual(len(result["steps"]), 8)
            self.assertTrue(result["boundary_hashes_unchanged"])

            # Invalidated boundary prevents resume BEFORE overwriting manifest.
            manifest_path.write_text(json.dumps(prior))
            (out / "data" / m.BOUNDARY_FILES[0]).write_bytes(b"changed")
            with patch.object(m, "validate_sources"):
                with self.assertRaises(m.PipelineFailure):
                    m.run_pipeline(
                        out, config, reuse_boundary=True,
                        wolframscript="wolframscript", stage1_timeout=120,
                        python_stage_timeout=120, scalar_stage_timeout=90,
                        wolfram_timeout=120, startup_allowance=120,
                        resume_from_benchmark=True)
            self.assertEqual(json.loads(manifest_path.read_text()), prior)

    def test_integrated_schematic_test_from_uv_and_reuse(self):
        # Stub only OS execution; exercise actual manifest, hashes and checks.
        for reuse in (True, False):
            with self.subTest(reuse=reuse), tempfile.TemporaryDirectory() as td:
                out = Path(td) / "out"
                profile = out / m.REL_PROFILE
                profile.mkdir(parents=True)
                for name in m.BOUNDARY_FILES:
                    (out / "data" / name).write_bytes(name.encode())
                conf = Path(td) / "benchmark.json"
                conf.write_text("{}")
                expected = reports()
                commands: list[str] = []
                expected_scripts = {
                    "scalar_hard_one_loop": "Thresholds.wl",
                    "components": "C5Diagnostics.wl",
                    "operator_structure": "C5Diagnostics.wl",
                    "running_symmetry": "C5Diagnostics.wl",
                    "candidate_assembly": "C5Diagnostics.wl",
                    "warsaw_reference": "C5Diagnostics.wl",
                    "benchmark": "C5Diagnostics.wl",
                    "exact_pole": "C5Diagnostics.wl",
                }
                def fake_run(stage, cmd, **kwargs):
                    commands.append(stage)
                    if stage in expected_scripts:
                        self.assertEqual(cmd[1], "-file")
                        self.assertEqual(Path(cmd[2]).name, expected_scripts[stage])
                        self.assertTrue(Path(cmd[2]).is_file())
                        self.assertEqual(cmd[3], "scalar-real-singlet" if stage == "scalar_hard_one_loop" else stage)
                    if stage in expected:
                        (profile / m.STAGE_REPORTS[stage]).write_text(json.dumps(expected[stage]))
                        if stage == "scalar_hard_one_loop":
                            mass = {k: True for k in (
                                "AllPhysicalScalarsRegisteredHeavy", "MassPowerCountingPromotionOnly",
                                "PureHeavyQuadraticAlphaEqualToFreeLag", "ExactReversibleMassPromotion",
                                "CheckLagrangianPassed", "SMAlphaComparisonCertified",
                                "NoLinearHeavyScalarSources", "FullPhysicalSMIncluded")}
                            mass["Status"] = "Passed"
                            (profile / "profile_full_scalar_one_loop_audit.json").write_text(json.dumps(mass))
                            (profile / "profile_full_scalar_one_loop_processed.wxf").write_bytes(b"p")
                            (profile / "profile_full_scalar_one_loop_hard_hbar_sector.wxf").write_bytes(b"h")
                        elif stage == "candidate_assembly":
                            (profile / "profile_c5_flavour_candidate_total_provisional.wxf").write_bytes(b"c")
                    return {"stage": stage, "exit_code": 0, "elapsed_seconds": 0.01, "log": "fake"}
                with patch.object(m, "validate_sources"), \
                     patch.object(m, "initial_preflight", return_value=conf), \
                     patch.object(m, "run_command", side_effect=fake_run):
                    result = m.run_pipeline(out, conf, reuse_boundary=reuse,
                        wolframscript="wolframscript", stage1_timeout=100,
                        python_stage_timeout=100, scalar_stage_timeout=90,
                        wolfram_timeout=180, startup_allowance=120)
                self.assertEqual(result["status"], "SequentialC5BenchmarkReproduced_ProvisionalNormalization")
                self.assertTrue(result["boundary_hashes_unchanged"])
                self.assertEqual(commands[-1], "exact_pole")
                self.assertEqual(commands[0], "scalar_hard_one_loop" if reuse else "fermion_threshold")
                self.assertEqual(len(commands), 8 if reuse else 11)
                self.assertTrue((out / m.REL_RUN / "sequential_matching_manifest.json").is_file())


class ManualC5DiagnosticTests(unittest.TestCase):
    def test_manual_pole_inspection_accepts_provisional_without_certifying(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            profile = out / m.REL_PROFILE
            profile.mkdir(parents=True)
            report = profile / m.STAGE_REPORTS["exact_pole"]
            report.write_text(json.dumps({
                "Status": "ExactNF1PoleCancellationNotEstablished",
                "NF": 1, "NoNewMatchPerformed": True,
                "RenormalizationCertified": False,
            }))
            with patch.object(m, "run_command") as run:
                result = m.run_diagnostic("exact_pole", out, out / "unused.json",
                                          executable="unused", seconds=60, inspect_only=True)
                run.assert_not_called()
            self.assertEqual(result["status"], "ExactNF1PoleCancellationNotEstablished")
            self.assertFalse(result["physical_c5_normalization_certified"])
            self.assertFalse(result["full_smeft_operator_basis_certified"])

    def test_manual_pole_rejects_false_certification(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            profile = out / m.REL_PROFILE
            profile.mkdir(parents=True)
            (profile / m.STAGE_REPORTS["exact_pole"]).write_text(json.dumps({
                "Status": "ExactNF1PoleCancellationVerified",
                "NF": 1, "NoNewMatchPerformed": True,
                "RenormalizationCertified": True,
            }))
            with self.assertRaises(m.PipelineFailure):
                m.run_diagnostic("exact_pole", out, out / "unused.json",
                                 executable="unused", seconds=60, inspect_only=True)

# T3 self bilinear neutrino

"""Integration contracts for the six-model normal-channel one-loop continuation."""
from dataclasses import dataclass
from types import SimpleNamespace
import numpy as np
import pytest

from validation.matching.scalar import SpectralReference as stage
from Numerical.matching.mass_basis.ScalarMassBasis import SelfBilinearMassBasis


@dataclass(frozen=True)
class FakeEFT:
    mS1Sq: float
    mS2Sq: float

    def validated(self):
        if min(self.mS1Sq,self.mS2Sq)<=0:
            raise ValueError('negative scalar mass')
        return self


class SingleScalarLineKernel:
    def evaluate(self,_uv,eft):
        # A deliberately non-affine one-propagator mass dependence.
        scale=1.0/(eft.mS1Sq+430)**2 + 0.07/(eft.mS2Sq+200)
        M=np.array([[1,0.2j,0.3], [0.2j,2,0.4],[0.3,0.4,3]],dtype=complex)
        return scale*M


def test_normal_channel_is_half_sum_not_mass_average():
    basis=SelfBilinearMassBasis.build('S1',3,1200,100+55j)
    eft=FakeEFT(1200,1900)
    base,mixed,parts=stage.normal_propagator_c5(SingleScalarLineKernel(),None,eft,basis)
    assert np.allclose(mixed,.5*(parts[0]+parts[1]))
    assert np.linalg.norm(mixed-base)>0
    assert np.allclose(mixed,mixed.T)


def test_nonzero_mass_phase_does_not_affect_normal_channel():
    eft=FakeEFT(1600,2100)
    kernel=SingleScalarLineKernel()
    a=SelfBilinearMassBasis.build('S1',1,1600,50+60j)
    b=SelfBilinearMassBasis.build('S1',1,1600,50-60j)
    _,ca,_=stage.normal_propagator_c5(kernel,None,eft,a)
    _,cb,_=stage.normal_propagator_c5(kernel,None,eft,b)
    assert np.allclose(ca,cb)


def test_zero_self_mass_reproduces_original_kernel():
    eft=FakeEFT(1600,2100)
    basis=SelfBilinearMassBasis.build('S2',3,2100,0)
    original,corrected,parts=stage.normal_propagator_c5(SingleScalarLineKernel(),None,eft,basis)
    assert np.allclose(original,corrected,rtol=1e-14)
    assert np.allclose(parts[0],parts[1],rtol=1e-14)


@pytest.mark.parametrize('model,dim',[
    ('A_+0',1),('A_-2',3),('D_+0',3),('D_-2',1),('E_+0',3),('E_-2',3)])
def test_model_dependent_self_splitting_checks_saved_hessian(model,dim):
    species=stage.split_species(model)
    dims={'A':(1,3),'D':(3,1),'E':(3,3)}[model[0]]
    diag={'mS1Sq':1500,'mS2Sq':2000}
    rep={'d_s1':dims[0],'d_s2':dims[1]}
    mu=40+20j
    mass_sq=diag['mS1Sq' if species=='S1' else 'mS2Sq']
    other_dim=dims[1 if species=='S1' else 0]
    other_sq=diag['mS2Sq' if species=='S1' else 'mS1Sq']
    b=SelfBilinearMassBasis.build(species,dim,mass_sq,mu)
    spectrum=np.sort(np.r_[np.repeat(b.eigen_masses_squared[0],dim),
                            np.repeat(b.eigen_masses_squared[1],dim),
                            np.repeat(other_sq,2*other_dim)]).tolist()
    item={'quadratic_kind':'self_s1' if species=='S1' else 'self_s2',
          'eft1_scalar_endpoint_state':{'representation':rep,**diag},
          'quadratic_mu2_at_scalar_endpoint_gev2':{'real':mu.real,'imag':mu.imag},
          'scalar_endpoint_spectrum':{'mass_squared_eigenvalues_gev2':spectrum}}
    check=stage.candidate_basis(model,item)
    assert check.species==species and check.dim==dim
    item['scalar_endpoint_spectrum']['mass_squared_eigenvalues_gev2'][0]+=3
    with pytest.raises(ValueError,match='Hessian'):
        stage.candidate_basis(model,item)

# T3 scotogenic normalization

import sympy as sp


def main() -> None:
    print("=" * 72)
    print("T3-B SCOTOGENIC NORMALIZATION REGRESSION")
    print("=" * 72)

    sqrt3 = sp.sqrt(3)

    # Exact T3-B T3MixCG tensor from the Matchete CG registry.
    # Index order: (H_i, H_j, S1_a, S2dag_b), with 1-based registry
    # entries converted to 0-based Python indices.
    T = sp.MutableDenseNDimArray.zeros(2, 2, 2, 2)
    # Mathematica's SparseArray InputForm encodes the first tensor index
    # through the row-pointer array {0,3,6}. The listed triples are therefore
    # (j, a, b), not full (i, j, a, b) coordinates.
    registry_entries = {
        (0, 0, 1, 0):  2 / sqrt3,
        (0, 1, 0, 0): -1 / sqrt3,
        (0, 1, 1, 1):  1 / sqrt3,
        (1, 0, 0, 0): -1 / sqrt3,
        (1, 0, 1, 1):  1 / sqrt3,
        (1, 1, 0, 1): -2 / sqrt3,
    }
    for idx, value in registry_entries.items():
        T[idx] = value

    # Project epsilon convention from the Matchete registry:
    # epsilon_12 = +1, epsilon_21 = -1.
    eps = sp.Matrix([[0, 1], [-1, 0]])

    # At the T3-B alpha=-1 scotogenic point,
    # S1_a = epsilon_ac eta_c^*, while S2dag_b = eta_b^*.
    D = sp.MutableDenseNDimArray.zeros(2, 2, 2, 2)
    for i in range(2):
        for j in range(2):
            for c in range(2):
                for b in range(2):
                    D[i, j, c, b] = sp.simplify(
                        sum(T[i, j, a, b] * eps[a, c] for a in range(2))
                    )

    expected_D = sp.MutableDenseNDimArray.zeros(2, 2, 2, 2)
    for i in range(2):
        for j in range(2):
            for c in range(2):
                for b in range(2):
                    expected_D[i, j, c, b] = -(
                        sp.KroneckerDelta(i, c) * sp.KroneckerDelta(j, b)
                        + sp.KroneckerDelta(i, b) * sp.KroneckerDelta(j, c)
                    ) / sqrt3

    tensor_residuals = [
        sp.simplify(D[i, j, c, b] - expected_D[i, j, c, b])
        for i in range(2)
        for j in range(2)
        for c in range(2)
        for b in range(2)
    ]
    if any(x != 0 for x in tensor_residuals):
        raise AssertionError(
            "T3MixCG contraction does not reduce to the expected "
            "scotogenic doublet tensor."
        )
    print("PASS: contracted T3MixCG tensor")

    # Verify the component quartic:
    #   H_i H_j eta_c^* eta_b^* D_ijcb
    #     = -(2/sqrt(3)) (H . eta^*)^2.
    H1, H2, e1, e2 = sp.symbols("H1 H2 e1 e2")
    H = [H1, H2]
    eta_star = [e1, e2]

    quartic = sp.expand(
        sum(
            H[i] * H[j] * eta_star[c] * eta_star[b] * D[i, j, c, b]
            for i in range(2)
            for j in range(2)
            for c in range(2)
            for b in range(2)
        )
    )
    expected_quartic = sp.expand(
        -(sp.Rational(2, 1) / sqrt3)
        * (H1 * e1 + H2 * e2) ** 2
    )
    quartic_difference = sp.simplify(quartic - expected_quartic)

    print("Quartic contraction difference:")
    print(quartic_difference)
    if quartic_difference != 0:
        raise AssertionError("T3-B quartic component reduction failed.")
    print("PASS: lambdaT3 quartic component normalization")

    # Literature bridge.
    # Project Lagrangian:
    #   L_mix = -(2/sqrt(3)) lambdaT3 (eta^dagger H)^2 + h.c.
    # Scotogenic literature potential:
    #   V_5 = +(lambda5/2) (H^dagger eta)^2 + h.c.
    # hence L_5 = -V_5, so for real couplings
    #   lambdaT3 = sqrt(3)/4 lambda5.
    lambda5 = sp.Symbol("lambda5", real=True)
    lambdaT3 = sqrt3 * lambda5 / 4

    project_component_coeff = sp.simplify(
        -(sp.Rational(2, 1) / sqrt3) * lambdaT3
    )
    literature_lagrangian_coeff = -lambda5 / 2

    coupling_bridge_difference = sp.simplify(
        project_component_coeff - literature_lagrangian_coeff
    )
    print("Quartic bridge difference:")
    print(coupling_bridge_difference)
    if coupling_bridge_difference != 0:
        raise AssertionError("lambdaT3 <-> lambda5 bridge failed.")
    print("PASS: lambdaT3 = sqrt(3)/4 lambda5")

    # Full C5 check in the degenerate-scalar scotogenic limit.
    #
    # Ordered T3-B Matchete coefficient:
    #   A_ij = -(2/sqrt(3)) hbar lambdaT3 M I3 h_i h_j
    #
    # Physical symmetric coefficient for y1=y2=h*:
    #   C5_ij = A_ij + A_ji = 2 A_ij
    #
    # Degenerate loop relation from the T3-B regression:
    #   M I3 = -f/M.
    #
    # hbar = 1/(16*pi^2).
    M, f = sp.symbols("M f", nonzero=True)
    hbar = 1 / (16 * sp.pi**2)
    M_I3 = -f / M

    c5_project = sp.simplify(
        2
        * (-(sp.Rational(2, 1) / sqrt3))
        * hbar
        * lambdaT3
        * M_I3
    )
    c5_literature = sp.simplify(
        lambda5 / (16 * sp.pi**2) * f / M
    )

    c5_difference = sp.simplify(c5_project - c5_literature)
    print("C5 bridge difference:")
    print(c5_difference)
    if c5_difference != 0:
        raise AssertionError("T3-B C5 does not reproduce the scotogenic formula.")
    print("PASS: T3-B physical C5 matches scotogenic literature")

    # Finally verify the VEV-convention bridge:
    #   v174 = v246/sqrt(2)
    # and project mass convention:
    #   Mnu = -(v246^2/2) C5.
    v246 = sp.Symbol("v246", positive=True)
    v174 = v246 / sp.sqrt(2)

    mnu_project = sp.simplify(
        -(v246**2 / 2) * c5_project
    )
    mnu_literature = sp.simplify(
        -(v174**2 * lambda5 / (16 * sp.pi**2)) * f / M
    )

    mass_difference = sp.simplify(mnu_project - mnu_literature)
    print("Neutrino-mass bridge difference:")
    print(mass_difference)
    if mass_difference != 0:
        raise AssertionError(
            "Project neutrino-mass normalization does not reproduce "
            "the scotogenic literature convention."
        )

    print("PASS: v246/sqrt(2) = v174 convention bridge")
    print("PASS: full T3-B scotogenic normalization")
