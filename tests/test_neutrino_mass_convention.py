from __future__ import annotations

import unittest

import numpy as np


from t3.observables import (
    numerical_neutrino_mass_matrix,
)


class NeutrinoMassConventionTests(unittest.TestCase):
    """Check numerical Majorana mass conventions."""

    def setUp(self) -> None:
        self.vev_gev = 246.22
        self.c5 = np.array(
            [
                [1.0e-14 + 2.0e-15j, 3.0e-15 - 1.0e-15j, -2.0e-15 + 4.0e-16j],
                [3.0e-15 - 1.0e-15j, 8.0e-15 + 0.0j, 5.0e-16 + 7.0e-16j],
                [-2.0e-15 + 4.0e-16j, 5.0e-16 + 7.0e-16j, 1.2e-14 - 3.0e-15j],
            ],
            dtype=complex,
        )

    def test_numeric_conversion_is_minus_v_squared_over_two_c5(self) -> None:
        expected = -0.5 * self.vev_gev**2 * self.c5
        result = numerical_neutrino_mass_matrix(
            self.c5,
            vev_gev=self.vev_gev,
        )
        np.testing.assert_allclose(result, expected, rtol=1.0e-14, atol=0.0)

    def test_numeric_conversion_preserves_symmetry(self) -> None:
        result = numerical_neutrino_mass_matrix(
            self.c5,
            vev_gev=self.vev_gev,
        )
        np.testing.assert_allclose(
            result,
            result.T,
            rtol=1.0e-14,
            atol=0.0,
        )


if __name__ == "__main__":
    unittest.main()
