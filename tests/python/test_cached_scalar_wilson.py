"""Fast hermetic tests for candidate tensor insertion and Wilson pair mixing.

Run: python -B -m unittest tests.python.test_cached_scalar_wilson
No fitted model files or Wolfram installation required.
"""
from __future__ import annotations

if __name__ == "__main__" and not __package__:
    import sys as _t3_cli_sys
    from pathlib import Path as _t3_cli_path
    _t3_cli_sys.path.insert(0, str(_t3_cli_path(__file__).resolve().parents[2]))
    _t3_cli_sys.dont_write_bytecode = True


import numpy as np
from scipy.integrate import solve_ivp

from validation.rge.quartic_response import CandidateQuarticContext, _put_hhss, t3_coupled_quartic_context_symmetry_residual as symmetry_residual


def run():
    h = np.zeros((4, 4, 8, 8))
    h[2, 2, 0, 0] = 0.40
    full = np.zeros((12,) * 4)
    full[4, 4, 4, 4] = 0.7
    full[5, 5, 5, 5] = -0.3
    column = np.zeros_like(full)
    column[4, 4, 4, 4] = 0.6
    c = CandidateQuarticContext(
        'A_-4', {'g': 0.15}, (('g','real'),), full,
        np.stack([column]), {}, 'synthetic',
    )
    s0 = {'g':0.15}
    s1 = {'g':0.83}
    q0 = c.tensor(s0, h)
    q1 = c.tensor(s1, h)
    assert abs(q1[4,4,4,4] - q0[4,4,4,4] - .6 * (.83-.15)) < 1e-12
    assert q1[2,2,4,4] == h[2,2,0,0]
    assert q1[4,4,2,2] == h[2,2,0,0]
    assert abs(q1[5,5,5,5] + .3) < 1e-12
    assert symmetry_residual(q1) < 1e-15
    assert c.number_of_calls == 2

    # Real symmetric quartic mixes scalar Wilson sectors via
    # beta_ijab[scalar_pair] = lambda_abcd C_ijcd.  A full tensor changes
    # C_SS self-running even when the LLSS->LLHH portal is unchanged.
    # Reduce the source to (C_HH, C_SS) = (H, S), and evolve downward.
    t0, t1 = np.log(1e5), np.log(1e3)
    loop = 1 / (16 * np.pi**2)
    def solve(self_quartic):
        def rhs(_, vec):
            hcoef, scoef = vec
            return [loop*.4*scoef, loop*(.4*hcoef+self_quartic*scoef)]
        sol=solve_ivp(rhs,(t0,t1),[0.,1.],method='DOP853',rtol=1e-12,atol=1e-14)
        assert sol.success
        return sol.y[:,-1]
    old = solve(q0[4,4,4,4]); new=solve(q1[4,4,4,4])
    assert abs(new[1]-old[1]) > 1e-6
    assert abs(new[0]-old[0]) > 1e-8
    assert np.isfinite(new).all()
    print('PASS: cached 12^4 coupling dependence and exact HHSS override')
    print('PASS: non-HHSS scalar self-coupling changes coupled Wilson IVP at second order')



import unittest

class RegressionTests(unittest.TestCase):
    def test_regression(self):
        run()


if __name__ == "__main__":
    unittest.main()
