"""Majorana reconstruction, unitarity and charged-lepton basis checks."""
import unittest
import numpy as np
from Numerical.observables.Neutrinos import takagi_factorization, calculate_neutrino_observables
from Numerical.observables.Neutrinos import charged_lepton_mass_basis_matrix


class TakagiTests(unittest.TestCase):
    def check_matrix(self, m):
        u, masses, residual = takagi_factorization(m)
        np.testing.assert_allclose(u.conj().T @ u, np.eye(3), atol=2e-12, rtol=0)
        expected = np.linalg.svd(m, compute_uv=False)[::-1]
        np.testing.assert_allclose(masses, expected, atol=1e-24, rtol=1e-12)
        self.assertLess(residual, 1e-12)

    def test_rank_one(self):
        x = np.array([1, 2j, 3-1j])
        self.check_matrix(np.outer(x,x)*1e-12)

    def test_null_and_degenerate_spaces(self):
        rng = np.random.default_rng(10)
        for spectrum in ([0,0,0], [0,0,5], [0,1,5], [2,2,5], [3,3,3]):
            for _ in range(10):
                u, _ = np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))
                self.check_matrix(u @ np.diag(spectrum) @ u.T * 1e-11)

    def test_charged_lepton_basis_and_ordering(self):
        rng = np.random.default_rng(51)
        def unitary():
            return np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))[0]
        left, right, nu = unitary(), unitary(), unitary()
        ye = left @ np.diag([3e-6, 6e-4, .01]) @ right.conj().T
        for order, spectrum in [('NO',[1,2,5]), ('IO',[5,5.1,1])]:
            m = nu.conj() @ np.diag(spectrum) @ nu.conj().T * 1e-11
            obs = calculate_neutrino_observables(charged_lepton_mass_basis_matrix(m,ye))
            self.assertEqual(obs.ordering, order)
            np.testing.assert_allclose(obs.masses_ev,np.array(spectrum)*.01,rtol=1e-12)
            np.testing.assert_allclose(obs.pmns_abs,abs(left.conj().T @ nu),atol=1e-12,rtol=0)
