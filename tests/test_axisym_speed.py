"""em.j0_sum (the Hankel/J0 ray sum of nearfield.density_profile, task T2f): the compiled kernel must give the numpy
matrix product's values, and both must match an independent J0 (scipy.special.j0, Cephes) to the A&S 9.4.1/9.4.3
error bound |err| < 5e-8 per term."""
import unittest

import numpy as np

from reflector_design.beamdesign import em


class J0Sum(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(1)
        # argument range of the 12-panel Phase 3 cases: q rho r = k rho r / R up to ~2000 (35 m dish, 15 km)
        self.a = np.sort(rng.uniform(0, 0.15, 300))
        self.r = np.sort(rng.uniform(0, 17.5, 90))
        self.w = rng.normal(size=90) + 1j * rng.normal(size=90)

    def test_compiled_matches_numpy(self):
        got, ref = em.j0_sum(self.a, self.r, self.w), em._j0_sum_np(self.a, self.r, self.w)
        self.assertLess(np.max(np.abs(got - ref)), 1e-12 * np.sum(np.abs(self.w)))

    def test_against_scipy(self):
        from scipy.special import j0
        ref = j0(np.outer(self.a, self.r)) @ self.w
        self.assertLess(np.max(np.abs(em.j0_sum(self.a, self.r, self.w) - ref)), 5e-8 * np.sum(np.abs(self.w)))
