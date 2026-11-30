"""Tests of search.global_search / smooth_objective (settings_search "global"). Synthetic landscapes and a fake adapter
(no physics), and analytic density profiles for the smooth objective (log-uniform beams, whose window spreads are
known in closed form)."""
import math
import unittest
from types import SimpleNamespace

import numpy as np

from reflector_design.beamdesign import search
from reflector_design.beamdesign import core, robust


class FakeField:
    def __init__(self, s, f, v=None):
        self.s, self.f, self.v = s, f, v

    def score(self, rect, spec, case, lossf):
        return -self.f(self.s), {"s": self.s}

    def values(self, case):
        return self.v(self.s) if callable(self.v) else self.v


class FakeAdapter(core.Adapter):
    def __init__(self, f, bounds, steps=(), v=None):
        self.f, self.v, self._steps, self.calls = f, v, list(steps), []
        self.axes = [("a%d" % i, "a%d_mm" % i, lo, hi) for i, (lo, hi) in enumerate(bounds)]

    def field(self, s, n=None):
        self.calls.append(tuple(s))
        return FakeField(tuple(s), self.f, self.v)

    def steps(self):
        return self._steps


CASE = SimpleNamespace(factor=1.0, R=20e3)
SPEC = SimpleNamespace(coverage_target_pct=80.0, s_lo=25.0, s_hi=40.0)
RANK = search.rank(None, SPEC)
STEPS = (0.004, 0.0016, 0.0005)


def smooth_of(f):
    """The smooth objective of a FakeField landscape: f itself (smaller is better)."""
    return lambda ad, case, field: None if field is None else f(field.s)


def log_uniform(spread_db, n=200, peak=1.0):
    """n densities spread evenly in dB over spread_db below peak (W/m^2 per horn W)."""
    return peak * 10 ** (-np.linspace(0.0, spread_db, n) / 10)


class TestGlobalSearch(unittest.TestCase):
    def test_oblique_valley_dense_misses(self):
        # a 2 mm wide valley along the direction 65 deg in (a0, a1), deepest 20 mm along it from the origin, on a broad
        # bowl at (+40, -40) mm. The line scans of dense (a0 at the start's a1, then a1) cross the valley where it is
        # shallow, and the pattern search cannot follow a valley narrower than its steps at that angle; the Sobol
        # sample + polish lands in it and follows it to its floor. (A valley with no slope around it at all, a needle,
        # is found by neither unless it lies within about a sample spacing of a seed: the smooth objective is what
        # gives the real landscapes their slope.)
        g = math.radians(65.0)
        u, p = (math.cos(g), math.sin(g)), (-math.sin(g), math.cos(g))

        def f(s):
            d, a = s[0] * p[0] + s[1] * p[1], s[0] * u[0] + s[1] * u[1]
            bowl = 0.2 * (((s[0] - 0.04) / 0.05) ** 2 + ((s[1] + 0.04) / 0.05) ** 2)
            return bowl - 3.0 * math.exp(-(d / 0.002) ** 2) * math.exp(-((a - 0.02) / 0.03) ** 2)
        bounds = [(-0.06, 0.06), (-0.06, 0.06)]
        ad = FakeAdapter(f, bounds, STEPS)
        s_dense = search.dense(ad, CASE, RANK, start=(0.03, -0.03), n=61)
        ad = FakeAdapter(f, bounds, STEPS)
        s_glob = search.global_search(ad, CASE, RANK, smooth_of(f), start=(0.03, -0.03))
        floor = min(f((x * u[0], x * u[1])) for x in np.linspace(-0.08, 0.08, 3201))   # brute force along the valley
        self.assertGreater(f(s_dense) - floor, 1.0, "dense must miss the valley (else the test is void)")
        self.assertLess(f(s_glob) - floor, 0.01)
        self.assertLess(len(ad.calls), 64 + 3 * 60 + 10, "global stays within its evaluation budget")

    def test_never_worse_than_start(self):
        rng = np.random.default_rng(11)
        for trial in range(20):
            n = 1 + trial % 2
            c = rng.uniform(-0.05, 0.05, (5, n))
            w = rng.uniform(0.003, 0.02, 5)
            f = lambda s, c=c, w=w: float(1 - sum(math.exp(-np.sum((np.asarray(s) - c[k]) ** 2) / w[k] ** 2)
                                                  for k in range(5)))
            ad = FakeAdapter(f, [(-0.05, 0.05)] * n, STEPS)
            start = tuple(rng.uniform(-0.05, 0.05, n))
            got = search.global_search(ad, CASE, RANK, smooth_of(f), start=start, n=16, polish=1, maxfev=20)
            self.assertLessEqual(f(got), f(search.round_key(start)) + 1e-12)
            for s in ad.calls:
                self.assertTrue(all(-0.05 - 1e-9 <= x <= 0.05 + 1e-9 for x in s), s)

    def test_true_objective_picks_result(self):
        # the smooth surrogate prefers +20 mm, the true objective (rank) prefers -20 mm: the result follows the true
        # objective among the finalists
        f_true = lambda s: -math.exp(-((s[0] + 0.02) / 0.01) ** 2)
        f_smooth = lambda s: -math.exp(-((s[0] - 0.02) / 0.01) ** 2) - 0.5 * math.exp(-((s[0] + 0.02) / 0.01) ** 2)
        ad = FakeAdapter(f_true, [(-0.05, 0.05)], STEPS)
        got = search.global_search(ad, CASE, RANK, smooth_of(f_smooth), start=(0.0,), finalists=200)
        self.assertLess(got[0], 0.0)

    def test_fixed_axis_stays(self):
        # a zero-width search axis (a fixed-focus design) is never moved
        f = lambda s: (s[0] - 0.01) ** 2
        ad = FakeAdapter(f, [(-0.05, 0.05), (0.0, 0.0)], STEPS)
        got = search.global_search(ad, CASE, RANK, smooth_of(f), start=(0.0, 0.0))
        self.assertEqual(got[1], 0.0)
        self.assertAlmostEqual(got[0], 0.01, delta=STEPS[-1])


class TestSmoothObjective(unittest.TestCase):
    def setUp(self):
        self.rect = SimpleNamespace(target=0.8)
        self.B = robust.band_db(SPEC.s_lo, SPEC.s_hi)                        # 2.04 dB

    def value(self, obj, v):
        ad = FakeAdapter(lambda s: 0.0, [(-1, 1)], v=v)
        ad.lossf = 1.0
        return obj(ad, CASE, ad.field((0.0,)))

    def test_least_power_identity(self):
        # where the target is reachable the smooth value is log10 of the least power (search.least_power_w)
        sm = search.smooth_objective(self.rect, SPEC, "least_power")
        for s_db in (0.5, 1.5, 2.4):                    # 80 % of a 2.4 dB beam spans 1.92 dB < 2.04: reachable
            v = log_uniform(s_db)
            p = search.least_power_w(v, 0.8, SPEC.s_lo, SPEC.s_hi)
            self.assertTrue(math.isfinite(p))
            self.assertAlmostEqual(self.value(sm, v), math.log10(p), places=12)

    def test_infeasible_slope_analytic(self):
        # log-uniform beam over s dB, n cells: the narrowest window holding k = ceil(0.8 n) cells spans
        # s (k - 1) / (n - 1) dB, so the excess over the band is that minus B; the value grows with it
        sm = search.smooth_objective(self.rect, SPEC, "least_power")
        n = 200
        k = math.ceil(0.8 * n)
        prev = None
        for s_db in (3.0, 4.0, 6.0, 10.0):
            excess = s_db * (k - 1) / (n - 1) - self.B
            self.assertGreater(excess, 0)
            val = self.value(sm, log_uniform(s_db, n))
            self.assertAlmostEqual(val, search.SMOOTH_INFEASIBLE + excess, places=9)
            if prev is not None:
                self.assertGreater(val, prev)
            prev = val
        # every reachable beam ranks better than every unreachable one
        self.assertLess(self.value(sm, log_uniform(2.4, n, peak=1e-6)), search.SMOOTH_INFEASIBLE)

    def test_robust_power_identity(self):
        sm = search.smooth_objective(self.rect, SPEC, "robust_power", delta_db=0.25)
        v = log_uniform(1.0)
        sc = robust.score(v, SPEC.s_lo, SPEC.s_hi, 0.8, 0.25)
        self.assertAlmostEqual(self.value(sm, v), math.log10(sc["p_min_tol_w"]), places=12)
        # margin 2.04 - 0.8 x 2.4 = 0.12 dB < 2 delta: no robust power; value = INFEASIBLE + (2 delta - margin)
        v = log_uniform(2.4)
        sc = robust.score(v, SPEC.s_lo, SPEC.s_hi, 0.8, 0.25)
        self.assertFalse(math.isfinite(sc["p_min_tol_w"]))
        self.assertAlmostEqual(self.value(sm, v), search.SMOOTH_INFEASIBLE + (0.5 - sc["margin_db"]), places=9)


class TestMakeSearchGlobal(unittest.TestCase):
    def test_continuation_seeds(self):
        # two cases: the second sees the first case's optimum and its R1/R2 continuation among its seeds
        f = lambda s: (s[0] - 0.02) ** 2
        ad = FakeAdapter(f, [(-0.05, 0.05)], STEPS, v=lambda s: log_uniform(1.0 + 100 * (s[0] - 0.02) ** 2))
        ad.lossf = 1.0
        hook = search.make_search(SimpleNamespace(target=0.8), SPEC, mode="global", objective="least_power")
        c1, c2 = SimpleNamespace(factor=1.0, R=15e3), SimpleNamespace(factor=1.0, R=30e3)
        s1 = hook(ad, c1, (0.0,), {})
        self.assertAlmostEqual(s1[0], 0.02, delta=1e-3)
        hook(ad, c2, (0.0,), {})
        self.assertEqual(len(hook.state["chosen"]), 2)
        self.assertIn(search.round_key((s1[0] * 15e3 / 30e3,)), {tuple(c) for c in ad.calls})

    def test_unknown_mode(self):
        hook = search.make_search(SimpleNamespace(target=0.8), SPEC, mode="nope", objective="rank")
        ad = FakeAdapter(lambda s: 0.0, [(-1, 1)])
        with self.assertRaises(ValueError):
            hook(ad, CASE, (0.0,), {})


if __name__ == "__main__":
    unittest.main()


class TestRepointed(unittest.TestCase):
    class Planar(core.Adapter):
        kind = "planar"

        def __init__(self):
            self.axes = [("dx", "sub_dx_mm", -0.1, 0.1)]
            self.search_axes = [("along", -0.2, 0.2)]
            self.traces = 0

        def field(self, s, n=None):
            self.traces += 1
            return core.PlanarField(("xs", "ys", "A", 0.1), 5.0, 0.0)

        def seeds(self, cases, refine):
            return [(0.0,), (0.05,)]

        def to_settings(self, s):
            return {"sub_dx_mm": 1e3 * s[0]}

        def u_to_setting(self, u):
            return (0.5 * u[0],)

        def setting_to_u(self, s):
            return (2.0 * s[0],)

    def test_wrapper(self):
        inner = self.Planar()
        ad = core.Repointed(inner, 150.0)
        self.assertEqual(ad.axes[-1], ("aim_dx", "aim_dx_m", -150.0, 150.0))
        self.assertEqual(ad.search_axes[-1], ("aim_dx", -150.0, 150.0))
        self.assertEqual(ad.seeds([], False), [(0.0, 0.0), (0.05, 0.0)])
        self.assertEqual(ad.u_to_setting((0.1, 7.0)), (0.05, 7.0))
        self.assertEqual(ad.setting_to_u((0.05, 7.0)), (0.1, 7.0))
        self.assertEqual(ad.to_settings((0.05, 12.3456)), {"sub_dx_mm": 50.0, "aim_dx_m": 12.346})
        # the aim shift rides on top of the centre core sets, and shifted fields share one trace of the sub setting
        f1, f2 = ad.field((0.05, 30.0)), ad.field((0.05, -20.0))
        self.assertEqual(inner.traces, 1)
        self.assertIs(f1.f, f2.f)
        f1.cx, f1.cy = 4.0, 0.0                      # what core._aim / search.aimed_field do
        self.assertEqual(f1.cx, 34.0)
        f2.cx = 4.0
        self.assertEqual(f2.cx, -16.0)
        self.assertEqual(ad.field((0.05, 0.0)).cx, 5.0)


class TestSearchNote(unittest.TestCase):
    def test_every_mode_has_a_note(self):
        from types import SimpleNamespace
        from reflector_design.beamdesign import designer
        from reflector_design.beamdesign.spec import SETTINGS_SEARCHES
        for mode in SETTINGS_SEARCHES:
            if mode == "coarse":
                continue
            note = designer._search_note(SimpleNamespace(settings_search=mode, settings_objective="rank"))
            self.assertTrue(note["method"], mode)
