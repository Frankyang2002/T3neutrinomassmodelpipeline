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
