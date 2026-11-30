"""trade.focusing on synthetic power matrices (task TS1): properties that hold whatever the numbers are.

* Ordering identity: the fixed park is one candidate of the hexapod and the hexapod's settings are a subset of the
  free move, so per worst case F2 <= F1 <= F0, and per case F2 <= F1 and F2 <= F0.
* Stroke: every setting F1 uses lies within +-stroke (per axis) of its park.
* Hand-built cases with a known answer (worked out below, not taken from the code): free, hexapod and fixed optima.
* Edge flag: an optimum on the search-frame boundary is reported.
* Robust case power (TSP5): analytic values of robust.score's p_min_tol on hand-built density sets, and the bound
  robust >= least power x 10^(delta/10) on random sets.
"""
import math
import unittest

import numpy as np

from reflector_design.beamdesign import trade


def _matrix(settings, P, edge=None, range_km=None):
    n, c = np.shape(P)
    return dict(settings=[tuple(np.atleast_1d(s).astype(float)) for s in settings], source_W=np.asarray(P).tolist(),
                labels=["case %d" % i for i in range(c)], range_km=range_km or [15.0 + i for i in range(c)],
                edge=edge if edge is not None else [False] * n, kind="axisym")


class OrderingTest(unittest.TestCase):
    def test_random_matrices(self):
        rng = np.random.default_rng(1)
        for trial in range(20):
            n, c, dim = int(rng.integers(5, 40)), int(rng.integers(3, 15)), int(rng.integers(1, 3))
            S = rng.uniform(-0.3, 0.3, (n, dim))
            P = rng.uniform(20e3, 120e3, (n, c))
            P[rng.random((n, c)) < 0.05] = math.inf                     # some infeasible (setting, case) pairs
            F = trade.focusing(_matrix(S, P), stroke_m=0.05)
            f2, f1, f0 = (np.array(F[k]["per_case_kW"]) for k in ("F2", "F1", "F0"))
            self.assertTrue(np.all(f2 <= f1 + 1e-9) and np.all(f2 <= f0 + 1e-9))
            self.assertLessEqual(F["F2"]["worst_kW"], F["F1"]["worst_kW"] + 1e-9)
            self.assertLessEqual(F["F1"]["worst_kW"], F["F0"]["worst_kW"] + 1e-9)
            self.assertGreaterEqual(F["F2"]["n_feasible"], F["F1"]["n_feasible"])
            # parks chosen on the feasible region: the hexapod keeps at least the fixed park's feasible cases, and
            # each choice is optimal on its own key
            self.assertTrue(np.all(f2 <= np.array(F["F1_feas"]["per_case_kW"]) + 1e-9))
            self.assertGreaterEqual(F["F1_feas"]["n_feasible"], F["F0_feas"]["n_feasible"])
            self.assertGreaterEqual(F["F0_feas"]["n_feasible"], F["F0"]["n_feasible"])
            self.assertLessEqual(F["F0"]["worst_kW"], F["F0_feas"]["worst_kW"] + 1e-9)
            # F2 is the column minimum (independent check with numpy)
            np.testing.assert_allclose(f2, np.round(P.min(axis=0) / 1e3, 3))
            # stroke: every F1 setting within +-50 mm per axis of the park
            park = S[F["F1"]["park_index"]]
            for i in F["F1"]["setting_index"]:
                self.assertTrue(np.all(np.abs(S[i] - park) <= 0.05 + 1e-9))
            self.assertLessEqual(F["F1"]["stroke_used_mm"], 50.0 + 1e-6)


class KnownAnswerTest(unittest.TestCase):
    """Settings at 0, 40, 80 mm (rows) x three cases (columns), worked by hand:
       F2 per case = column minima (10, 20, 30) kW, worst 30.
       F0: row worsts are 90, 60, 90 kW -> park 40 mm, per case (40, 20, 60), worst 60; under a 50 kW cap 2 feasible.
       F1 (+-50 mm): park 0 reaches {0, 40}: (10, 20, 60), worst 60; park 40 reaches all three: (10, 20, 30), worst
       30; park 80 reaches {40, 80}: (40, 20, 30), worst 40 -> park 40 mm, worst 30, stroke used 40 mm.
       15-17 km (cases 0 and 1): F0 worst 40, F1 worst 20."""
    S = [0.0, 0.040, 0.080]
    P = [[10e3, 70e3, 90e3],
         [40e3, 20e3, 60e3],
         [90e3, 60e3, 30e3]]

    def test_known(self):
        F = trade.focusing(_matrix(self.S, self.P, range_km=[15.0, 16.0, 20.0]), cap_w=50e3)
        self.assertEqual(F["F2"]["per_case_kW"], [10.0, 20.0, 30.0])
        self.assertEqual(F["F0"]["per_case_kW"], [40.0, 20.0, 60.0])
        self.assertEqual(F["F0"]["park_mm"], [40.0])
        self.assertEqual(F["F1"]["per_case_kW"], [10.0, 20.0, 30.0])
        self.assertEqual(F["F1"]["park_mm"], [40.0])
        self.assertEqual(F["F1"]["stroke_used_mm"], 40.0)
        self.assertEqual((F["F2"]["n_feasible"], F["F1"]["n_feasible"], F["F0"]["n_feasible"]), (3, 3, 2))
        self.assertEqual((F["F0"]["short_worst_kW"], F["F1"]["short_worst_kW"]), (40.0, 20.0))
        # a +-30 mm stroke cannot reach 0 or 80 mm from 40 mm: the hexapod then equals F0 (park 40 mm, worst 60)
        # (park 0 reaches {0}: (10, 70, 90), worst 90; park 40 reaches {40}: worst 60; park 80: worst 90)
        F30 = trade.focusing(_matrix(self.S, self.P, range_km=[15.0, 16.0, 20.0]), cap_w=50e3, stroke_m=0.030)
        self.assertEqual(F30["F1"]["worst_kW"], 60.0)


class EdgeTest(unittest.TestCase):
    def test_edge_flag(self):
        S = np.linspace(-0.3, 0.3, 7)
        P = np.array([[50e3 + 1e3 * abs(s - t) * 100 for t in (0.0, 0.3)] for s in S])    # case 1 best at +300 mm
        edge = [i in (0, len(S) - 1) for i in range(len(S))]
        F = trade.focusing(_matrix(S, P, edge=edge))
        self.assertTrue(F["F2"]["edge"])
        self.assertEqual(F["F2"]["edge_cases"], ["case 1"])
        # interior optima only: no flag
        P2 = np.array([[50e3 + 1e3 * abs(s - t) * 100 for t in (0.0, 0.1)] for s in S])
        self.assertFalse(trade.focusing(_matrix(S, P2, edge=edge))["F2"]["edge"])


class FramesTest(unittest.TestCase):
    def test_axial_frame_widened_and_seeds_kept(self):
        """The axisymmetric search frame is +-300 mm while the coarse seeds (goldens) stay on _dz_grid."""
        from reflector_design.beamdesign import em
        from reflector_design.beamdesign.geometries import cassegrain as cg
        em.set_frequency(5.8e9)
        self.assertEqual((cg.SEARCH_DZ_M, cg.SEARCH_DZ_N), (0.300, 301))
        g = cg._dz_grid()
        self.assertEqual(len(g), 51)
        self.assertAlmostEqual(g[0], -0.8 * em.cfg.lam, places=6)
        self.assertAlmostEqual(g[-1], 1.2 * em.cfg.lam, places=6)


class RobustPowerTest(unittest.TestCase):
    """trade.case_power(objective="robust") on synthetic densities, band 25-40 W/m^2 (B = 2.041 dB), 80 % target,
    1 dB feed line so the source factor is 10^0.1."""
    from types import SimpleNamespace
    spec = SimpleNamespace(coverage_target_pct=80.0, s_lo=25.0, s_hi=40.0, line_loss_db=1.0)

    def test_flat_beam(self):
        # 80 cells at 2 W/m^2 per W, 20 far below: least power puts them at the band floor, lo / d = 12.5 W; the robust
        # power lifts them delta = 0.25 dB above it (a common -0.25 dB error must keep them in band): 12.5 x 10^0.025
        v = np.r_[np.full(80, 2.0), np.full(20, 1e-3)]
        lp, f_lp = trade.case_power(self.spec, v)
        rb, f_rb = trade.case_power(self.spec, v, "robust")
        self.assertAlmostEqual(lp, 12.5 * 10 ** 0.1, places=9)
        self.assertAlmostEqual(rb, 12.5 * 10 ** 0.025 * 10 ** 0.1, places=9)
        self.assertEqual((f_lp, f_rb), (0.8, 0.8))

    def test_spread_beyond_narrowed_band(self):
        # 80 cells spread evenly over 1.8 dB: inside the 2.04 dB band (least power finite) but wider than the band
        # narrowed by 2 x 0.25 dB = 1.54 dB, so no power is robust: inf, in-band share = the best any power gives (0.8)
        v = np.r_[10 ** (np.linspace(0, 1.8, 80) / 10), np.full(20, 1e-3)]
        self.assertTrue(math.isfinite(trade.case_power(self.spec, v)[0]))
        rb, f = trade.case_power(self.spec, v, "robust")
        self.assertEqual(rb, math.inf)
        self.assertAlmostEqual(f, 0.8)

    def test_bound_random(self):
        # the robust window (<= B - 2 delta) is one of least power's windows (<= B), placed delta above the floor
        rng = np.random.default_rng(3)
        for _ in range(50):
            v = 10 ** (rng.normal(0, rng.uniform(0.2, 1.5), 200) / 10)
            lp, rb = trade.case_power(self.spec, v)[0], trade.case_power(self.spec, v, "robust")[0]
            if math.isfinite(rb):
                self.assertGreaterEqual(rb, lp * 10 ** 0.025 * (1 - 1e-12))

    def test_bad_objective(self):
        with self.assertRaises(ValueError):
            trade.case_power(self.spec, np.ones(5), "margin")
