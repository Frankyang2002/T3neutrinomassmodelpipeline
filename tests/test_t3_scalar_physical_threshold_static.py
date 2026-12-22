"""Static source-contract checks for the A(-4)/D(-2) scalar continuation.

These verify the currently implemented indirection and safeguards; they do not
run Matchete or establish a physical matched C5.
"""
from common.MatchingSource import matching_source, matching_source_digest
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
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


if __name__ == '__main__':
    unittest.main()
