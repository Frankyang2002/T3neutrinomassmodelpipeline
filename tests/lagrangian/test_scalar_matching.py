"""Scalar matching regression checks."""
from __future__ import annotations

# Scalar bubble refactor

"""Synthetic scalar threshold regressions in the master Wilson convention."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
from Numerical.matching import ScalarMatching as mt
from examples.NumericalDemo import make_fixture
from common.T3Model import ALL_MODELS


def cases():
    with tempfile.TemporaryDirectory() as tmp:
        for model in ALL_MODELS:
            w,b = make_fixture(model, Path(tmp))
            with np.load(w.with_name('wilson_at_MS.npz')) as x, np.load(b.with_name('background.npz')) as y:
                mass = y['mass_squared_gev2_ms']
                yield model, dict(full_wilson_ms=x['C_psi2phi2_ms'],
                    full_wilson_tree_mf=x['C_psi2phi2_tree_mf'],
                    full_wilson_strict_ms=x['C_psi2phi2_ms_strict_1loop'],
                    lepton_indices=np.arange(6).reshape(3,2),higgs_indices=np.arange(4),
                    heavy_indices=np.arange(4,4+len(mass)),scalar_mass2_background=mass,
                    R_wilson_from_background=y['R_wilson_from_background'],
                    full_quartic_ms=y['quartic_real_full_ms'],
                    full_quartic_channels=y['quartic_real_channels_ms'],
                    channel_names=('portal','other'),mu_s=1000.)


class ScalarBubbleTests(unittest.TestCase):
    def test_degenerate(self):
        self.assertAlmostEqual(mt.b0bar(4.,4.,1.),-np.log(4.))
        self.assertAlmostEqual(mt.b0bar(4.+1e-9,4.-1e-9,1.),-np.log(4.))

    def test_all_channels(self):
        for model, args in cases():
            n = len(args['heavy_indices'])
            for mode in ('strict_one_loop','rge_improved'):
                with self.subTest(model=model, mode=mode), patch.object(
                    mt,'mass_eigenbasis',wraps=mt.mass_eigenbasis) as diag, patch.object(
                    mt,'b0bar',wraps=mt.b0bar) as integral:
                    out = mt.match_scalar_threshold(**args,mode=mode)
                    diag.assert_called_once()
                    self.assertEqual(integral.call_count,n*(n+1)//2)
                    pairs = out['bubble']['pair_data']
                    self.assertEqual(sum(p['multiplicity'] for p in pairs), n*n)
                    np.testing.assert_allclose(sum(p['projected_c5'] for p in pairs),
                        out['c5_scalar_bubble'],rtol=1e-12,atol=1e-29)
                    np.testing.assert_allclose(out['c5_eft1']+sum(out['channel_c5'].values()),
                        out['c5_smeft_at_ms'],rtol=1e-12,atol=1e-29)


def test_projection_roundoff_keeps_symmetry_guard():
    # Orthogonal pair with a tiny complex contribution in the projected direction.
    t = mt.master_weinberg_template()
    a = np.zeros((3,3,2,2,4,4),complex)
    a[0,0,0,0,0,0] = 1.
    a[0,1] = 1e-17*t
    c,_ = mt.project_master(a,enforce_pure=False)
    np.testing.assert_array_equal(c,c.T)
    a[0,1] = 1e-3*t
    with np.testing.assert_raises(ValueError):
        mt.project_master(a,enforce_pure=False)

# Scalar pair reference

"""Independent scalar-loop tensor and simultaneous-threshold regressions."""
import itertools
import math
import unittest

import numpy as np
from validation.matching.scalar import joint_scalar_source as core
from validation.rge.background.GeneralT3ScalarRGState import joint_scale_from_running
from validation.rge.background.GeneralT3ScalarRGState import JointScaleBlocked


class ScalarPairReferenceTests(unittest.TestCase):
    def test_integral_limits(self):
        for a,b,mu,want in [(4,4,2,0),(4,0,2,1),(0,4,2,1),(4,4,1,-math.log(4)),
                            (4+1e-9,4-1e-9,2,0),(1,.76,1,1+.76/.24*math.log(.76))]:
            self.assertAlmostEqual(core.b0bar(a,b,mu),want,places=10)
            self.assertAlmostEqual(core.b0bar(b,a,mu),want,places=10)
        for a,b,mu in [(-1,2,1),(0,0,1),(1,1,0),(float("nan"),1,1)]:
            with self.assertRaises(ValueError):
                core.b0bar(a,b,mu)

    def toy(self,n):
        rng=np.random.default_rng(33)
        a=rng.normal(size=(3,3,n,n,6))+1j*rng.normal(size=(3,3,n,n,6))
        a=.25*(a+a.swapaxes(0,1)+a.swapaxes(2,3)+a.swapaxes(0,1).swapaxes(2,3))
        q=rng.normal(size=(n,)*4)
        q=sum(q.transpose(p) for p in itertools.permutations(range(4)))/24
        return a,q

    def test_ordered_pair_partition_original_reference(self):
        """Reproduce the archived fixed-shape HY/XY/YY contraction exactly."""
        c,q=self.toy(12)
        groups={'H':range(4),'X':range(4,8),'Y':range(8,12)}
        actual=core.partition_scalar_pairs(c,q,range(8),groups,scalar_axes=(2,3))
        def block(a,b):
            return np.einsum('abcd,ijcdf->ijabf',q[:8,:8,a,b],c[:,:,a,b,:],optimize=True)
        h,x,y=slice(0,4),slice(4,8),slice(8,12)
        expected={('H','Y'):block(h,y)+block(y,h),('X','Y'):block(x,y)+block(y,x),
                  ('Y','Y'):block(y,y)}
        self.assertEqual(actual.keys(),expected.keys())
        for k in actual:
            np.testing.assert_allclose(actual[k],expected[k],atol=1e-12)
        full=np.einsum('abcd,ijcdf->ijabf',q[:8,:8],c,optimize=True)
        light=np.einsum('abcd,ijcdf->ijabf',q[:8,:8,:8,:8],c[:,:,:8,:8,:],optimize=True)
        np.testing.assert_allclose(sum(actual.values()),full-light,atol=1e-12)

    def test_arbitrary_joint_partition_and_log_identity(self):
        """Both heavy species removed at one common scale, arbitrary sizes."""
        c,q=self.toy(9)
        groups={'H':range(4),'S1':range(4,6),'S2':range(6,9)}
        masses=np.array([0.]*4+[1200.**2]*2+[1500.**2]*3)
        def parts(w=None,source=c):
            return core.partition_scalar_pairs(source,q,range(4),groups,scalar_axes=(2,3),weights=w)
        def threshold(mu, source=c):
            w=np.array([[core.b0bar(a,b,mu) if a+b else 0. for b in masses] for a in masses])
            return -sum(parts(w,source).values())/(2*core.LOOP)
        p=parts()
        self.assertEqual(set(p),{('H','S1'),('H','S2'),('S1','S1'),('S1','S2'),('S2','S2')})
        w=np.array([[core.b0bar(a,b,1300.) if a+b else 0. for b in masses] for a in masses])
        explicit=np.einsum('abcd,ijcdf,cd->ijabf',q[:4,:4],c,w,optimize=True)
        np.testing.assert_allclose(threshold(1300.),-explicit/(2*core.LOOP),atol=1e-13)
        h=1e-4
        np.testing.assert_allclose((threshold(1300*math.exp(h))-threshold(1300*math.exp(-h)))/(2*h),
                                   -sum(p.values())/core.LOOP,rtol=1e-9,atol=1e-11)
        d=threshold(1300.)
        np.testing.assert_allclose(d,d.swapaxes(0,1),atol=1e-13)
        np.testing.assert_allclose(d,d.swapaxes(2,3),atol=1e-13)
        np.testing.assert_array_equal(threshold(1300.,c*0),np.zeros_like(d))

    def test_hard_massless_versus_full_mass(self):
        c,q=self.toy(12)
        groups={'H':range(4),'X':range(4,8),'Y':range(8,12)}
        p=core.partition_scalar_pairs(c,q,range(8),groups,scalar_axes=(2,3))
        my=1200.; mx2=1.03e6
        def delta(x):
            return -(p['H','Y']*core.b0bar(my*my,0,my)
                     +p['X','Y']*core.b0bar(my*my,x,my)
                     +p['Y','Y']*core.b0bar(my*my,my*my,my))/(2*core.LOOP)
        self.assertLess(core.b0bar(my*my,mx2,my),core.b0bar(my*my,0,my))
        self.assertGreater(np.linalg.norm(delta(mx2)-delta(0)),0)

    def test_invalid_partition_and_inputs(self):
        c,q=self.toy(9)
        for groups in ({'H':range(4),'S':range(3,9)}, {'H':range(3),'S':range(3,9)},
                       {'H':range(4),'S':range(4,8)}):
            with self.assertRaises(ValueError):
                core.partition_scalar_pairs(c,q,range(4),groups,scalar_axes=(2,3))
        with self.assertRaises(ValueError):
            core.partition_scalar_pairs(c,q,range(4),{'H':range(4),'S':range(4,9)},
                                         scalar_axes=(2,3),weights=np.ones((3,3)))

    def test_joint_crossing_both_scalars_retained(self):
        lo,hi=math.log(1000),math.log(1e5)
        eig=lambda t: np.array([1200.**2,1500.**2])
        for scheme,want in [('geometric',math.sqrt(1200*1500)),('upper',1500)]:
            out=joint_scale_from_running(lo,hi,eig,scheme=scheme)
            self.assertAlmostEqual(out['matching_scale_gev'],want,places=8)
            self.assertTrue(out['two_scalar_eigenstates_both_retained_in_EFT1_until_matching'])
            self.assertFalse(out['intermediate_single_scalar_EFT2_used'])
        with self.assertRaisesRegex(JointScaleBlocked,'tachyonic'):
            joint_scale_from_running(lo,hi,lambda t: np.array([-1.,1e6]))
        with self.assertRaisesRegex(JointScaleBlocked,'missing or non-unique'):
            joint_scale_from_running(math.log(2000),hi,eig)
        with self.assertRaisesRegex(JointScaleBlocked,'missing or non-unique'):
            joint_scale_from_running(lo,hi,lambda t: np.repeat(np.exp(2*(t+.1*math.sin(3*t))),2))

# T3 scalar physical threshold static

"""Static source-contract checks for the A(-4)/D(-2) scalar continuation.

These verify the currently implemented indirection and safeguards; they do not
run Matchete or establish a physical matched C5.
"""
from common.MatchingSource import matching_source, matching_source_digest
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[2]
PARENT = ROOT / 'Lagrangian/matching/Thresholds.wl'
A_SCRIPT = ROOT / 'Lagrangian/matching/Thresholds.wl'
D_SCRIPT = A_SCRIPT


class TestPhysicalScalarContinuation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.parent = matching_source(PARENT).split('(* BEGIN_NATIVE_SOFT_DRIVER *)',1)[1].split('(* END_NATIVE_SOFT_DRIVER *)',1)[0]
        cls.a = matching_source(A_SCRIPT).split('(* BEGIN_A_SCALAR_BODY *)', 1)[1].split('(* END_A_SCALAR_BODY *)', 1)[0]
        cls.d = matching_source(D_SCRIPT).split('(* BEGIN_D_SCALAR_BODY *)', 1)[1].split('(* END_D_SCALAR_BODY *)', 1)[0]

    def test_parent_does_not_repeat_d_fermion_matching(self):
        self.assertIn('(* BEGIN_D_SCALAR_BODY *)', self.parent)
        self.assertNotIn('RunSequentialT3Matching[', self.d)
        self.assertIn('(* BEGIN_A_SCALAR_BODY *)', self.parent)
        self.assertNotIn('RunT3EFT1WilsonFreshThresholdStage[', self.parent)

    def test_a_fermion_flavour_tensor_preserved(self):
        self.assertIn('t3WCount =!= 2', self.parent)
        self.assertIn('Sum[y1[p,r]*y2[q,r]/MF[r],{r,1,3}]', self.parent)
        self.assertIn('t3ATree', self.a)
        self.assertIn('Coupling[T3EFT1W12', self.parent)
        self.assertNotIn('NF=1', self.a)
        self.assertNotIn('RunSequentialT3Matching[', self.a)

    def test_a_mass_promotion_both_scalars_only(self):
        self.assertIn('t3AMassSymbols = t3AScalarSpec["masses"]', self.a)
        self.assertIn('T3ScalarMassOrder[t3ATree,t3AMassSymbols,1,0]', self.a)
        self.assertIn('T3ScalarMassOrder[t3AMatchInput,t3AMassSymbols,0,1]', self.a)
        self.assertIn('T3ScalarMassOrder[t3DContracted,t3DPhysicalMassNames,1,0]', self.d)
        self.assertIn('t3ADemoted === t3ATree', self.a)
        self.assertIn('t3AOriginalMassCounts === t3APromotedMassCounts', self.a)
        # This stage now uses a checked wrapper and preserves the selected input.
        self.assertIn('t3ACheckOriginal = t3ACheckSafe[t3AMatchInput]', self.a)
        self.assertIn('CheckLagrangian[expr]', self.a)

    def test_a_single_scalar_threshold_and_postprocess(self):
        self.assertIn(
            'T3RestoreScalarThresholdRegistry[t3model,"ordinary"',
            self.a,
        )
        # The Match call is wrapped by t3AMatchAttempt and accepts a local expr.
        # Check the one-loop selected-input invocation, not an obsolete literal.
        self.assertEqual(
            self.a.count('t3AOneLoopAttempt = t3AMatchAttempt[t3AMatchInput, 1, 3600,'),
            1,
        )
        self.assertIn('Match[expr, EFTOrder -> 5, LoopOrder -> loop]', self.a)
        self.assertIn('GreensSimplify', self.a)
        self.assertIn('EOMSimplify', self.a)
        self.assertIn('EvaluateLoopFunctions', self.a)
        self.assertIn('ReplaceEffectiveCouplings', self.a)
        self.assertIn('ExtractWeinbergCoefficient[t3AOneLoop]', self.a)

    def test_no_false_c5_completion_or_hard_double_counting(self):
        self.assertIn('F_hard_inherited" -> False', self.a)
        self.assertIn('renormalized_physical_C5_verified" -> False', self.a)
        self.assertIn('A_PhysicalScalarSoftOnly_HardInheritanceAndWilsonRGPending', self.a)
        self.assertIn('D_PhysicalScalarSoftOnly_HardInheritanceAndWilsonRGPending', self.d)
        self.assertIn('Exit[5]', self.a)

# General d m2 scalar threshold

"""Tests for the D(-2) real-scalar second-threshold *contract*.

No local Mathematica kernel is assumed.  The live Matchete calculation is
validated on the user's Wolfram installation, never claimed by these tests.
"""
from common.MatchingSource import matching_source, matching_source_digest

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from validation.matching.scalar.RunGeneralDMinus2ScalarThreshold import (
    WXF_FILES, make_command, make_profile_command, preflight, run,
    run_tree_profile, PROFILE_PROBES, PROFILE_SMOKE_PROBES, PROFILE_BSM_PROBES,
)


class TestD2ScalarThreshold(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.matching = Path(self.temporary.name)
        self.data = self.matching / "data"
        self.data.mkdir()
        self.wl = self.matching / "test.wl"
        self.wl.write_text("ClearAll[x];", encoding="utf-8")
        self._json(self.data / "general_d_m2_stage1_summary.json", {
            "status": "GeneralDMinus2RealMassBasisFermionThresholdVerified",
            "general_uv": {"extra_quartics": 5, "neutral_scalar_bilinears": 1,
                           "extra_yukawas": 1},
            "first_matching": {"tree_wilson_terms": 8,
                "remaining_physical_BSM_scalars": ["NewScalar1", "T3S2R", "T3S2I"]},
        })
        self._json(self.data / "general_d_m2_eft1_rge/pilot_summary.json", {
            "status": "GeneralDMinus2RealBasisWeinbergBetaVerifiedOneGeneration"})
        self._json(self.data / "general_d_m2_full_flavor/pilot_summary.json", {
            "status": "GeneralDMinus2FullFlavorDirectRunningPrepared"})
        self._json(self.data / "general_d_m2_full_flavor/full_flavor_direct_running.json", {
            "status": "Success", "one_generation_reduction_matches": True,
            "symmetric_under_external_flavor_exchange": True,
            "equal_scale_running_vanishes": True,
            "real_scalar_hard_threshold_performed": False,
        })
        self._json(self.data / "general_d_m2_full_flavor/scalar_threshold_preflight.json", {
            "status": "FullFlavorDirectInsertionPrepared_ScalarHardThresholdNotRun",
            "scalar_matching_integrate_out": ["NewScalar1", "T3S2R", "T3S2I"],
            "scalar_masses_matchete": ["MS1", "T3S2RMass", "T3S2IMass"],
            "physical_mass_relations_imposed": False,
            "insertion_is_pure_SM_and_is_not_to_be_one_loop_matched": True,
            "insertion_coefficient_omits_hbar": True,
        })
        self._json(self.matching / "scalar_mass_basis.json", {
            "RealFields": ["T3S2R", "T3S2I"],
            "RealMassSquared": "MS2^2-2*Abs[kappa]",
            "ImagMassSquared": "MS2^2+2*Abs[kappa]",
        })
        for filename in WXF_FILES:
            (self.data / filename).write_bytes(b"wxf-placeholder")
        for filename in ("eft1_after_F_realbasis_wilson_tensor_seed.json",
                         "eft1_after_F_realbasis_quartic_tensor_seed.json"):
            self._json(self.data / filename, {"Status": "Success"})
        insert = self.data / "general_d_m2_full_flavor/full_flavor_weinberg_insertion.wl"
        insert.write_text("EFT1D2WilsonRunningHeavyInsertion = 0;\n"
                          "EFT1D2WilsonRunningWeinbergCoefficient[p_,q_] := "
                          "EFT1D2C12[p,q]+EFT1D2C1Conj[p,q];\n",
                          encoding="utf-8")

    @staticmethod
    def _json(path: Path, obj: dict):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(obj), encoding="utf-8")

    def test_valid_boundary_passes(self):
        self.assertEqual(preflight(self.matching, self.wl)["status"],
            "GeneralDMinus2ScalarThresholdPreflightPassed")

    def test_preflight_only_never_runs_wolfram(self):
        result = run(self.matching, preflight_only=True, script=self.wl)
        self.assertEqual(result["status"],
            "GeneralDMinus2ScalarThresholdPreflightPassed")
        self.assertFalse((self.data / "general_d_m2_scalar_threshold/wolfram_scalar_threshold.log").exists())

    def test_missing_transition_full_rejected(self):
        (self.data / WXF_FILES[-1]).unlink()
        with self.assertRaisesRegex(FileNotFoundError, "transition_full"):
            preflight(self.matching, self.wl)

    def test_missing_extra_quartic_rejected(self):
        path = self.data / "general_d_m2_stage1_summary.json"
        p = json.loads(path.read_text()); p["general_uv"]["extra_quartics"] = 4
        self._json(path, p)
        with self.assertRaisesRegex(ValueError, "full general"):
            preflight(self.matching, self.wl)

    def test_restricted_boundary_rejected(self):
        path = self.data / "general_d_m2_stage1_summary.json"
        p = json.loads(path.read_text()); p["status"] = "RestrictedProduction"
        self._json(path, p)
        with self.assertRaisesRegex(ValueError, "general real-basis"):
            preflight(self.matching, self.wl)

    def test_direct_running_must_not_be_one_loop_matched(self):
        path = self.data / "general_d_m2_full_flavor/scalar_threshold_preflight.json"
        p = json.loads(path.read_text())
        p["insertion_is_pure_SM_and_is_not_to_be_one_loop_matched"] = False
        self._json(path, p)
        with self.assertRaisesRegex(ValueError, "power convention"):
            preflight(self.matching, self.wl)

    def test_three_distinct_mass_symbols(self):
        self.assertEqual(preflight(self.matching, self.wl)["physical_scalar_fields"],
            ["NewScalar1", "T3S2R", "T3S2I"])

    def test_wrong_mass_sign_fails(self):
        path = self.matching / "scalar_mass_basis.json"
        p = json.loads(path.read_text())
        p["RealMassSquared"] = "MS2^2+2*Abs[kappa]"
        self._json(path, p)
        with self.assertRaisesRegex(ValueError, "mass convention"):
            preflight(self.matching, self.wl)

    def test_missing_insertion_fails(self):
        (self.data / "general_d_m2_full_flavor/full_flavor_weinberg_insertion.wl").unlink()
        with self.assertRaisesRegex(FileNotFoundError, "insertion missing"):
            preflight(self.matching, self.wl)

    def test_missing_new_driver_fails(self):
        with self.assertRaisesRegex(FileNotFoundError, "Wolfram scalar-threshold driver"):
            preflight(self.matching, self.matching / "absent.wl")

    def test_running_insertion_cannot_omit_heavy_zero(self):
        path = self.data / "general_d_m2_full_flavor/full_flavor_weinberg_insertion.wl"
        path.write_text("EFT1D2WilsonRunningWeinbergCoefficient=1; EFT1D2C12=1; EFT1D2C1Conj=1;")
        with self.assertRaisesRegex(ValueError, "HeavyInsertion"):
            preflight(self.matching, self.wl)

    def test_correct_command_target(self):
        cmd = make_command(self.matching, self.wl, "fake-math", self.wl)
        self.assertEqual(cmd[0:2], ["fake-math", "-file"])
        self.assertEqual(cmd[-2], str(self.matching.resolve()))

    def test_failed_preflight_emits_summary_not_success(self):
        (self.data / WXF_FILES[0]).unlink()
        state = run(self.matching, preflight_only=True, script=self.wl)
        self.assertEqual(state["status"], "Failed")
        summary = json.loads((self.data / "general_d_m2_scalar_threshold/pilot_summary.json").read_text())
        self.assertEqual(summary["status"], "Failed")


    def test_profile_command_targets_same_wolfram_script_with_mode(self):
        cmd = make_profile_command(
            self.matching, self.wl, "with_y2Conj", 75,
            wolframscript="fake-math", script=self.wl,
        )
        self.assertEqual(cmd[:2], ["fake-math", "-file"])
        self.assertEqual(cmd[-2:], ["profile:with_y2Conj", "75"])
        self.assertEqual(cmd[-4], str(self.matching.resolve()))

    def test_profile_rejects_invalid_probe_and_timeout(self):
        with self.assertRaisesRegex(ValueError, "Unknown"):
            make_profile_command(self.matching, self.wl, "restricted", script=self.wl)
        with self.assertRaisesRegex(ValueError, "probe_timeout"):
            make_profile_command(self.matching, self.wl, "inspect", 0, script=self.wl)

    def test_tree_profile_does_not_claim_scalar_matching_success(self):
        def fake_probe(matching_dir, insertion, probe, *args):
            return {"probe": probe,
                    "status": "Inspected" if probe == "inspect" else "TimedOut"}
        with patch("validation.matching.scalar.RunGeneralDMinus2ScalarThreshold._execute_profile_probe",
                   side_effect=fake_probe) as mocked:
            result = run_tree_profile(self.matching, script=self.wl)
        self.assertEqual(result["status"], "TreeProfileRecorded")
        self.assertFalse(result["full_general_threshold_matched"])
        self.assertEqual(mocked.call_count, 2)
        self.assertEqual([p["probe"] for p in result["probes"]], ["inspect", "free"])
        self.assertEqual(result["baseline_bottleneck_probe"], "free")
        self.assertEqual(result["baseline_bottleneck_status"], "TimedOut")
        self.assertEqual(result["skipped_probes"], list(PROFILE_PROBES)[2:])
        self.assertFalse((self.data / "general_d_m2_scalar_threshold/pilot_summary.json").exists())
        self.assertTrue((self.data / "general_d_m2_scalar_threshold/profile_tree/profile_tree_summary.json").exists())

    def test_failed_tree_inspection_blocks_other_probe_modes(self):
        with patch("validation.matching.scalar.RunGeneralDMinus2ScalarThreshold._execute_profile_probe",
                   return_value={"probe": "inspect", "status": "WolframFailed"}) as mocked:
            result = run_tree_profile(self.matching, script=self.wl)
        self.assertEqual(result["status"], "ProfileInspectionFailed")
        self.assertEqual(mocked.call_count, 1)

    def test_full_tree_probe_is_explicit_opt_in(self):
        def fake_probe(matching_dir, insertion, probe, *args):
            return {"probe": probe,
                    "status": "Inspected" if probe == "inspect" else "MatchReturned"}
        with patch("validation.matching.scalar.RunGeneralDMinus2ScalarThreshold._execute_profile_probe",
                   side_effect=fake_probe):
            result = run_tree_profile(self.matching, script=self.wl,
                                      include_full_tree=True)
        self.assertEqual(result["probes"][-1]["probe"], "full-tree")

    def test_profile_fails_fast_on_invalid_timeouts(self):
        result = run_tree_profile(self.matching, script=self.wl,
                                  probe_timeout_seconds=0)
        self.assertEqual(result["status"], "Failed")
        self.assertIn("timeout", result["error"])

    def test_wolfram_profile_uses_original_eft1_and_no_one_loop_probe(self):
        actual = (Path(__file__).resolve().parents[2] /
                  "Lagrangian/matching/Thresholds.wl")
        code = matching_source(actual)
        self.assertIn("profileTree = Expand[currentTree]", code)
        self.assertIn("ReplaceEffectiveCouplings[transitionTree]", code)
        self.assertIn('"ExplicitMatchesExpandedCanonical" -> profileExactRepresentation', code)
        self.assertIn('"full-tree", transitionTree', code)
        self.assertIn("profileTerms = If[Head[profileTree] === Plus", code)
        self.assertIn("TimeConstrained[", code)
        self.assertIn("Match[profileInput, EFTOrder -> 5, LoopOrder -> 0]", code)
        self.assertIn("profile:full-tree", code)
        self.assertLess(code.index('If[profileMode,\n  Print["[profile] Preparing'),
                        code.index('treeResult = UsingFrontEnd[RunT3Matching[transitionTree, 5, 0]]'))

    def test_profile_does_not_split_canonical_eft1_as_one_giant_term(self):
        actual = (Path(__file__).resolve().parents[2] /
                  "Lagrangian/matching/Thresholds.wl")
        code = matching_source(actual)
        self.assertIn("profileCompactTree = Expand[transitionTree]", code)
        self.assertIn("profileTree = Expand[currentTree]", code)
        self.assertNotIn("profileTree = Expand[transitionTree];", code)
        self.assertIn("profileExactRepresentation", code)
        self.assertLess(code.index('If[!profileExactRepresentation || !profileExact ||'),
                        code.index('If[Length[profileQuarticPositions] === 0'))

    def test_wolfram_script_separates_ABCs(self):
        # Static guard: B takes transitionTree, C takes transitionFullCanonical;
        # directC5 is exported but must not appear in RunT3Matching arguments.
        actual = (Path(__file__).resolve().parents[2] /
                  "Lagrangian/matching/Thresholds.wl")
        if not actual.is_file():
            self.skipTest("Run from the generated project overlay")
        code = matching_source(actual)
        self.assertIn("treeResult = UsingFrontEnd[RunT3Matching[transitionTree, 5, 0]]", code)
        self.assertIn("loopResult = UsingFrontEnd[RunT3Matching[transitionTree, 5, 1]]", code)
        self.assertIn("probeResult = UsingFrontEnd[RunT3Matching[transitionFullCanonical, 5, 0]]", code)
        self.assertIn("EFT1D2WilsonRunningHeavyInsertion === 0", code)
        self.assertNotIn("RunT3Matching[hardEFT + directC5", code)


    def test_scalar_matching_uses_service_frontend_as_successful_stage1(self):
        # Stage 1 uses UsingFrontEnd[RunT3Matching[...]]; the second
        # threshold must not run Match[] in a kernel without that wrapper.
        actual = (Path(__file__).resolve().parents[2] /
                  "Lagrangian/matching/Thresholds.wl")
        code = matching_source(actual)
        self.assertIn("UsingFrontEnd[\n        Match[profileInput, EFTOrder -> 5, LoopOrder -> 0]", code)
        self.assertIn("treeResult = UsingFrontEnd[RunT3Matching[transitionTree, 5, 0]]", code)
        self.assertIn("loopResult = UsingFrontEnd[RunT3Matching[transitionTree, 5, 1]]", code)
        self.assertIn("probeResult = UsingFrontEnd[RunT3Matching[transitionFullCanonical, 5, 0]]", code)
        self.assertIn("profileLimit, $TimedOut", code)
        self.assertIn('"DirectWeinbergInsertedIntoMatch" -> False', code)

    def test_bsm_probe_sequence_and_commands(self):
        self.assertEqual(PROFILE_BSM_PROBES, (
            "inspect", "bsm-free", "bsm-standard", "bsm-general",
            "bsm-with-y2", "bsm-with-y2Conj", "bsm-with-both",
        ))
        for probe in PROFILE_BSM_PROBES:
            command = make_profile_command(self.matching, self.wl, probe, 45,
                                           wolframscript="fake-math", script=self.wl)
            self.assertEqual(command[-2:], [f"profile:{probe}", "45"])

    def test_bsm_mode_runs_matching_in_order_when_baselines_return(self):
        def fake_probe(matching_dir, insertion, probe, *args):
            return {"probe": probe,
                    "status": "Inspected" if probe == "inspect" else "MatchReturned"}
        with patch("validation.matching.scalar.RunGeneralDMinus2ScalarThreshold._execute_profile_probe",
                   side_effect=fake_probe) as mocked:
            result = run_tree_profile(self.matching, script=self.wl, bsm_only=True)
        self.assertEqual(result["status"], "BSMProfileRecorded")
        self.assertEqual([entry["probe"] for entry in result["probes"]],
                         list(PROFILE_BSM_PROBES))
        self.assertEqual(mocked.call_count, len(PROFILE_BSM_PROBES))
        self.assertFalse(result["full_general_threshold_matched"])
        self.assertTrue(result["bsm_only"])
        self.assertTrue((self.data / "general_d_m2_scalar_threshold/profile_tree/profile_bsm_summary.json").exists())

    def test_bsm_profile_skips_expensive_wilson_probes_after_baseline_timeout(self):
        def fake_probe(matching_dir, insertion, probe, *args):
            return {"probe": probe, "status": "Inspected" if probe == "inspect"
                    else "TimedOut" if probe == "bsm-general" else "MatchReturned"}
        with patch("validation.matching.scalar.RunGeneralDMinus2ScalarThreshold._execute_profile_probe",
                   side_effect=fake_probe) as mocked:
            result = run_tree_profile(self.matching, script=self.wl, bsm_only=True)
        self.assertEqual(result["status"], "BSMProfileRecorded")
        self.assertEqual(result["baseline_bottleneck_probe"], "bsm-general")
        self.assertEqual(mocked.call_count, 4)
        self.assertEqual(result["skipped_probes"], list(PROFILE_BSM_PROBES)[4:])

    def test_bsm_wolfram_inputs_constructed_without_standalone_lsm(self):
        src = matching_source(Path(__file__).resolve().parents[2] /
               "Lagrangian/matching/Thresholds.wl")
        self.assertIn('profileBSMFree = profileHeavyOnly;', src)
        self.assertIn('profileBSMStandard = RelabelIndices[Expand[', src)
        self.assertIn('profileBSMGeneral = RelabelIndices[Expand[', src)
        self.assertIn('profileBSMWithBoth = RelabelIndices[Expand[', src)
        self.assertIn('"bsm-general", profileBSMGeneral', src)
        self.assertIn('"bsm-with-both", profileBSMWithBoth', src)
        self.assertIn('"full-tree", transitionTree', src)
        self.assertIn('treeResult = UsingFrontEnd[RunT3Matching[transitionTree, 5, 0]]', src)
        self.assertIn('loopResult = UsingFrontEnd[RunT3Matching[transitionTree, 5, 1]]', src)

    def test_smoke_probe_order_and_commands(self):
        self.assertEqual(PROFILE_SMOKE_PROBES,
            ("inspect", "sm-only", "s2r-only", "s1-only", "heavy-only", "free"))
        for probe in PROFILE_SMOKE_PROBES:
            cmd = make_profile_command(self.matching, self.wl, probe, 30,
                                       wolframscript="fake-math", script=self.wl)
            self.assertEqual(cmd[-2:], [f"profile:{probe}", "30"])

    def test_smoke_runs_all_independent_probes_even_if_one_times_out(self):
        def fake_probe(matching_dir, insertion, probe, *args):
            return {"probe": probe, "status": "Inspected" if probe == "inspect"
                    else "TimedOut" if probe == "sm-only" else "MatchReturned"}
        with patch("validation.matching.scalar.RunGeneralDMinus2ScalarThreshold._execute_profile_probe",
                   side_effect=fake_probe) as mocked:
            result = run_tree_profile(self.matching, script=self.wl,
                                      smoke_only=True)
        self.assertEqual(result["status"], "SmokeProfileRecorded")
        self.assertEqual(mocked.call_count, len(PROFILE_SMOKE_PROBES))
        self.assertFalse(result["full_general_threshold_matched"])
        self.assertTrue(result["smoke_only"])
        self.assertTrue((self.data / "general_d_m2_scalar_threshold/profile_tree/profile_smoke_summary.json").exists())

    def test_smoke_wolfram_sectors_do_not_modify_full_match(self):
        actual = (Path(__file__).resolve().parents[2] /
                  "Lagrangian/matching/Thresholds.wl")
        code = matching_source(actual)
        for probe in ("sm-only", "s2r-only", "s1-only", "heavy-only"):
            self.assertIn(f'"{probe}",', code)
        self.assertIn('profileSMOnly = CheckAbort[', code)
        self.assertIn('profileS2ROnly = CheckAbort[', code)
        self.assertIn('profileS1Only = CheckAbort[', code)
        self.assertIn('profileHeavyOnly = CheckAbort[', code)
        self.assertIn('profileResultPath = FileNameJoin[', code)
        self.assertIn('treeResult = UsingFrontEnd[RunT3Matching[transitionTree, 5, 0]]', code)

    def test_incremental_default_probe_order(self):
        self.assertEqual(PROFILE_PROBES, (
            "inspect", "free", "scalar-standard", "scalar-general",
            "scalar-with-y2", "scalar-with-y2Conj",
        ))

    def test_incremental_probe_command_preserves_flags(self):
        for probe in PROFILE_PROBES:
            cmd = make_profile_command(self.matching, self.wl, probe, 60,
                                       wolframscript="fake-math", script=self.wl)
            self.assertEqual(cmd[-2:], [f"profile:{probe}", "60"])

    def test_profile_stops_if_standard_quartics_timeout(self):
        def fake_probe(matching_dir, insertion, probe, *args):
            return {"probe": probe,
                    "status": "Inspected" if probe == "inspect" else (
                        "TimedOut" if probe == "scalar-standard" else "MatchReturned")}
        with patch("validation.matching.scalar.RunGeneralDMinus2ScalarThreshold._execute_profile_probe",
                   side_effect=fake_probe) as mocked:
            result = run_tree_profile(self.matching, script=self.wl)
        self.assertEqual(result["status"], "TreeProfileRecorded")
        self.assertEqual(result["baseline_bottleneck_probe"], "scalar-standard")
        self.assertEqual(mocked.call_count, 3)
        self.assertEqual(result["skipped_probes"], list(PROFILE_PROBES)[3:])

    def test_profile_reaches_both_wilson_sectors_only_if_scalar_general_returns(self):
        def fake_probe(matching_dir, insertion, probe, *args):
            return {"probe": probe,
                    "status": "Inspected" if probe == "inspect" else "MatchReturned"}
        with patch("validation.matching.scalar.RunGeneralDMinus2ScalarThreshold._execute_profile_probe",
                   side_effect=fake_probe) as mocked:
            result = run_tree_profile(self.matching, script=self.wl)
        self.assertEqual(result["status"], "TreeProfileRecorded")
        self.assertEqual(mocked.call_count, len(PROFILE_PROBES))
        self.assertNotIn("baseline_bottleneck_probe", result)

    def test_profile_strict_physical_scalar_sector_is_constructed_from_lsm_free(self):
        actual = (Path(__file__).resolve().parents[2] /
                  "Lagrangian/matching/Thresholds.wl")
        code = matching_source(actual)
        self.assertIn('uvBuild["LSM"] + FreeLag[NewScalar1, T3S2R, T3S2I]', code)
        self.assertIn('D2ProfileScalarDegree[term_]', code)
        self.assertIn('Power[Field[_, Scalar, ___], n_Integer?Positive]', code)
        self.assertIn('D2ProfileScalarDegree[profileTerms[[#]]] === 4', code)
        self.assertIn('"MissingGeneralQuarticCouplings" -> profileMissingExtra', code)
        self.assertIn('If[Length[profileQuarticPositions] === 0', code)
        self.assertIn('"free", profileFree', code)
        self.assertIn('"scalar-standard", profileStandard', code)
        self.assertIn('"scalar-general", profileGeneral', code)
        self.assertIn('"scalar-with-y2", RelabelIndices[Expand[profileGeneral + profileY2]]', code)
        self.assertIn('"scalar-with-y2Conj", RelabelIndices[Expand[profileGeneral + profileY2Conj]]', code)
        self.assertIn('"full-tree", transitionTree', code)
        self.assertIn('"DirectWeinbergInsertedIntoMatch" -> False', code)

class A2AnomalousReferenceTests(unittest.TestCase):
    def test_split_propagator_phase_and_zero_limit(self):
        import numpy as np
        from validation.matching.scalar.VerifySixT3SelfBilinearBatch import matching_channels
        from validation.matching.scalar.VerifySixT3SelfBilinearBatch import direct_spectral_propagators
        p = np.diag([1+2j, 2., 3.])
        m = p*.8
        args = dict(lambda_t3=.01+.02j, lambda_rgbeta=.03+.01j, tensor_ratio=1.)
        normal, anomalous = matching_channels(p,m,mu_rgbeta=2+1j,**args)
        n0,a0 = matching_channels(p,m,mu_rgbeta=0,**args)
        np.testing.assert_array_equal(normal,n0)
        np.testing.assert_array_equal(a0, np.zeros((3,3),complex))
        phase = (2+1j)/abs(2+1j)
        np.testing.assert_allclose(anomalous,-np.conj(args['lambda_rgbeta'])*phase*(p-m)/2)
        _, anomalous_prop = direct_spectral_propagators(3e6,1.2e6,1.1e6,2+1j)
        self.assertAlmostEqual(anomalous_prop, phase*(1/(4.2e6)-1/(4.1e6))/2)



# All-16 independent quadratic spectrum control.


import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from Numerical.matching.mass_basis.ScalarMassBasis import analytic_mass_squared, load_manifest, quadratic_kind, quadratic_mass_hessian
from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis, quadratic_mass_tensor_transport

ROOT = Path(__file__).resolve().parents[2]
QUADRATIC_MANIFEST = ROOT / 'docs/general_scalar_trial_operator_manifest.json'
DEFAULT_OUTPUT = ROOT / 'output/audits/t3_nonzero_quadratic_validation.json'
QUADRATIC_MIXED = {'B_-1', 'C_-1'}
QUADRATIC_EXPECTED_KINDS = {
    'A_+0': 'self_s1', 'A_-2': 'self_s2',
    'B_-1': 'mixed', 'C_-1': 'mixed',
    'D_+0': 'self_s1', 'D_-2': 'self_s2',
    'E_+0': 'self_s1', 'E_-2': 'self_s2',
}


def _quadratic_check(condition: bool, explanation: str) -> None:
    if not condition:
        raise ValueError('T3 quadratic validation: ' + explanation)


def _quadratic_close(x, y, *, rtol: float = 2e-11, atol: float = 1e-6) -> bool:
    return bool(np.allclose(x, y, rtol=rtol, atol=atol))


def _validate_quadratic_model(manifest: dict, model: str, m1: float, m2: float,
                   mu: complex) -> dict:
    kind = quadratic_kind(manifest, model)
    _quadratic_check(kind == QUADRATIC_EXPECTED_KINDS.get(model, 'none'), model + ': wrong quadratic kind')
    chosen = mu if kind != 'none' else 0j
    zero = quadratic_mass_hessian(manifest, model, m1, m2, 0j)
    result = quadratic_mass_hessian(manifest, model, m1, m2, chosen)
    spec = np.asarray(result['mass_squared_eigenvalues_gev2'], dtype=float)
    pred = analytic_mass_squared(manifest, model, m1, m2, chosen)
    base = np.asarray(zero['mass_squared_eigenvalues_gev2'], dtype=float)
    _quadratic_check(_quadratic_close(spec, pred), model + ': analytical spectrum mismatch')
    _quadratic_check(not bool(result['tachyonic']), model + ': tachyonic benchmark masses')
    _quadratic_check(bool(result['analytic_spectrum_verified']), model + ': missing Hessian check')
    _quadratic_check(base.shape == spec.shape, model + ': changing number of real modes')
    _quadratic_check(_quadratic_close(base, analytic_mass_squared(manifest, model, m1, m2, 0j)),
          model + ': zero coefficient spectrum mismatch')
    _quadratic_check(_quadratic_close(spec, np.asarray(quadratic_mass_hessian(
        manifest, model, m1, m2, chosen * np.exp(0.81j)
    )['mass_squared_eigenvalues_gev2'])), model + ': mass spectrum depends on mu phase')
    _quadratic_check(_quadratic_close(spec, np.asarray(quadratic_mass_hessian(
        manifest, model, m1, m2, chosen.conjugate()
    )['mass_squared_eigenvalues_gev2'])), model + ': conjugation changes spectrum')
    _quadratic_check(_quadratic_close(spec, np.asarray(quadratic_mass_hessian(
        manifest, model, m1, m2, -chosen
    )['mass_squared_eigenvalues_gev2'])), model + ': sign changes spectrum')
    _quadratic_check(_quadratic_close(base, np.asarray(quadratic_mass_hessian(
        manifest, model, m1, m2, chosen * 1e-12
    )['mass_squared_eigenvalues_gev2'])), model + ': small-mu limit incorrect')
    output = {
        'quadratic_kind': kind,
        'nonzero_mu2_tested': kind != 'none',
        'mass_squared_eigenvalues_gev2': spec.tolist(),
        'minimum_mass_squared_gev2': float(spec[0]),
        'analytic_hessian_agreement': True,
        'phase_conjugation_sign_invariance': True,
        'zero_boundary_limit_verified': True,
        'mixed_doublet_tensor_transport': 'not_applicable',
    }
    if model in QUADRATIC_MIXED:
        _quadratic_check(kind == 'mixed', model + ': expected mixed doublet mass')
        basis = MixedDoubletMassBasis.build(model, m1, m2, chosen)
        repeated = np.repeat(basis.eigenvalues_sq, 4)
        _quadratic_check(_quadratic_close(spec, repeated), model + ': real/complex mass basis disagreement')
        tensor = quadratic_mass_tensor_transport(basis)
        # The helper raises on invalid contraction or non-diagonal terms.
        _quadratic_check(isinstance(tensor, dict), model + ': no tensor transport report')
        output['mixed_doublet_tensor_transport'] = 'verified_by_existing_helper'
        output['sin_2theta'] = float(basis.mixing_sin_2theta)
        output['mass_eigenvalues_sq_gev2'] = basis.eigenvalues_sq.tolist()
    return output


def run_quadratic_spectrum_cases(*, m_s1_gev: float = 1350., m_s2_gev: float = 1780.,
        mu2_real_gev2: float = 25000., mu2_imag_gev2: float = 12000.,
        manifest_path: Path = QUADRATIC_MANIFEST) -> dict:
    args = (m_s1_gev, m_s2_gev, mu2_real_gev2, mu2_imag_gev2)
    _quadratic_check(all(math.isfinite(x) for x in args), 'nonfinite input')
    _quadratic_check(m_s1_gev > 0 and m_s2_gev > 0, 'positive input masses required')
    _quadratic_check(abs(complex(mu2_real_gev2, mu2_imag_gev2)) > 0,
          'nonzero extra mu2 required to test mixing')
    manifest = load_manifest(manifest_path)
    m1, m2 = m_s1_gev**2, m_s2_gev**2
    rows = {}
    for model in sorted(manifest['models']):
        rows[model] = _validate_quadratic_model(
            manifest, model, m1, m2, complex(mu2_real_gev2, mu2_imag_gev2)
        )
    _quadratic_check(len(rows) == 16, 'not 16 model cases')
    _quadratic_check(sum(r['nonzero_mu2_tested'] for r in rows.values()) == 8,
          'expected exactly eight nonzero quadratic tests')
    _quadratic_check(sum(r['mixed_doublet_tensor_transport'] == 'verified_by_existing_helper'
              for r in rows.values()) == 2,
          'expected exactly two mixed doublet transport checks')
    return {
        'status': 'CandidateQuadraticMassSpectrumAndTransportValidated',
        'models': rows,
        'models_checked': 16,
        'extra_quadratic_model_slots_checked_nonzero': 8,
        'mixed_doublet_tensor_checks': 2,
        'input': {'m_s1_gev': m_s1_gev, 'm_s2_gev': m_s2_gev,
                  'mu2_real_gev2': mu2_real_gev2,
                  'mu2_imag_gev2': mu2_imag_gev2},
        'source_manifest_sha256': sha256(manifest_path.read_bytes()).hexdigest(),
        'global_matchete_rgbeta_normalisation_certified': False,
        'physical_scalar_threshold_matching_performed': False,
        'full_general_one_loop_c5_certified': False,
    }





class QuadraticSpectrumAll16Tests(unittest.TestCase):
    def test_nonzero_quadratic_model_slots(self):
        result = run_quadratic_spectrum_cases()
        self.assertEqual(result["models_checked"], 16)
        self.assertEqual(result["extra_quadratic_model_slots_checked_nonzero"], 8)
        self.assertEqual(result["mixed_doublet_tensor_checks"], 2)
        self.assertFalse(result["physical_scalar_threshold_matching_performed"])
