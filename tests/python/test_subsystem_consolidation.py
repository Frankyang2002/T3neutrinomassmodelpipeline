"""Regression of retained conditional reference adapter and archive contract."""
import json
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np

from validation.rge.wilson import adm
from Numerical.running import WilsonBeta


class SubsystemTests(unittest.TestCase):
    def test_adapter_uses_canonical_variants(self):
        # Symmetric, finite synthetic real-scalar data. Not a certification.
        rng=np.random.default_rng(197)
        c=rng.normal(size=(2,2,2,2))+1j*rng.normal(size=(2,2,2,2))
        c=(c+c.swapaxes(0,1)+c.swapaxes(2,3)+c.transpose(1,0,3,2))/4
        y=rng.normal(size=(2,2,2))+1j*rng.normal(size=(2,2,2))
        y=(y+y.swapaxes(0,1))/2
        lam=np.ones((2,)*4)*.12
        obj=WilsonBeta.Couplings(y,lam,())
        for variant,kernel in (
            ('source_v1_unstarred',WilsonBeta.master_beta),
            ('ward_covariant_candidate',WilsonBeta.candidate_beta),
            ('fonseca_eq22_six_term',WilsonBeta.six_term_beta),
        ):
            with self.subTest(variant=variant):
                got,backend=adm.beta(c,y,lam,variant=variant)
                expected=kernel(c,obj)
                self.assertEqual(backend,'existing_repository_matrix_free_engine')
                self.assertEqual(set(got),set(expected))
                for key in got:np.testing.assert_array_equal(got[key],expected[key])
        self.assertFalse(hasattr(adm,'_fallback'))

    def test_archive_retirement_ledger(self):
        root=Path(__file__).resolve().parents[2]
        ledger=json.loads((root/'docs/SUBSYSTEM_RETIREMENTS.json').read_text())
        self.assertTrue(ledger)
        for name,record in ledger.items():
            with self.subTest(path=name):
                self.assertFalse((root/name).exists())
                self.assertEqual(len(record['sha256']),64)
                self.assertEqual(record['archive_path'],name)
        self.assertFalse((root/'research/lo_certification/benchmark').exists())
        # Independent reference calculations still exist.
        for name in ('validation/matching/scalar_thresholds/scalar_cw_batch3.py',
                     'validation/rge/wilson/msbar_counterterm_batch6.py',
                     'validation/rge/wilson/bc_mass_eigen_native_bridge_v21.py',
                     'validation/conventions/direct_uv/native_uv_loop_reference.py',
                     'validation/conventions/spinor/spinors.py'):
            from tests.test_workflow_layout import current_destination
            destination = current_destination(name)
            self.assertIsNotNone(destination, name)
            self.assertTrue((root/destination).is_file(),name)


if __name__=='__main__':
    unittest.main()
