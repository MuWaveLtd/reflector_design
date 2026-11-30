"""Acceptance tests for beamdesign/search.py (REFACTOR_PLAN T4). Synthetic landscapes and a fake adapter: no physics,
so they test the search logic only and do not depend on core.py's implementation (T1)."""
import math
import unittest
from unittest import mock
from types import SimpleNamespace

import numpy as np

from reflector_design.beamdesign import search
from reflector_design.beamdesign import core


class FakeField:
    """Field stand-in: score() returns (-f(s), info) (a minimum of f is the best setting); values() fixed densities."""
    def __init__(self, s, f, v=None):
        self.s, self.f, self.v = s, f, v

    def score(self, rect, spec, case, lossf):
        return -self.f(self.s), {"s": self.s}

    def values(self, case):
        return self.v


class FakeAdapter(core.Adapter):
    def __init__(self, f, bounds, steps=()):
        self.f, self.axes, self._steps, self.calls = f, [("a%d" % i, "a%d_mm" % i, lo, hi) for i, (lo, hi) in
                                                         enumerate(bounds)], list(steps), []

    def field(self, s, n=None):
        self.calls.append(tuple(s))
        return FakeField(tuple(s), self.f)

    def steps(self):
        return self._steps


CASE = SimpleNamespace(factor=1.0)
SPEC = SimpleNamespace(coverage_target_pct=80.0, s_lo=25.0, s_hi=40.0)
RANK = search.rank(None, SPEC)
OG_STEPS = (0.004, 0.0016, 0.0005)


def og_verbatim(score, key, best, scored, steps):
    """offset_gregorian.py:762-772, copied verbatim (only `geo.aperture_field(..)`/`case` folded into score(kk))."""
    for step in steps:
        for _ in range(10):
            moved = False
            for i, j in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)):
                kk = key(best[0] + i * step, best[1] + j * step)
                if kk not in scored:
                    scored[kk] = score(kk)
                if scored[kk][0] > scored[best][0]:
                    best, moved = kk, True
            if not moved:
                break
    return best


def bumps(rng, n_axes, n=6):
    """Random multi-modal landscape (to minimise) on [-0.05, 0.05]^n_axes."""
    c = rng.uniform(-0.05, 0.05, (n, n_axes))
    w = rng.uniform(0.003, 0.02, n)
    a = rng.uniform(0.5, 2.0, n)
    return lambda s: float(1.0 - sum(a[k] * math.exp(-np.sum((np.asarray(s) - c[k]) ** 2) / w[k] ** 2) for k in range(n)))


def coarse(ad, seeds):
    """What core.evaluate does before the search hook: score every seed, best by strict > (ties: first seed)."""
    scored = {search.round_key(s): RANK(ad, CASE, ad.field(search.round_key(s))) for s in seeds}
    best = max(scored, key=lambda k: scored[k][0])
    return best, scored


class TestSearch(unittest.TestCase):
    def test_neighbour_order_reduces_to_og(self):
        self.assertEqual(search.neighbours(2), [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)])
        self.assertEqual(search.neighbours(1), [(1,), (-1,)])
        self.assertEqual(len(search.neighbours(3)), 6 + 3 * 4)

    def test_identical_to_og_loop(self):
        # 3. same final setting and the same set of evaluated points as the verbatim OG loop, several landscapes
        rng = np.random.default_rng(3)
        for trial in range(5):
            f = bumps(rng, 2)
            ad = FakeAdapter(f, [(-1, 1), (-1, 1)], OG_STEPS)        # bounds wide: the OG loop has none
            seeds = [(0.01 * i, 0.01 * j) for i in range(-5, 6, 2) for j in range(-5, 6, 2)]
            best, scored = coarse(ad, seeds)
            ref_scored = dict(scored)
            ref = og_verbatim(lambda kk: (-f(kk), {"s": kk}), lambda dx, dz: (round(dx, 5), round(dz, 5)),
                              best, ref_scored, OG_STEPS)
            got = search.refine(ad, CASE, best, scored, RANK)
            self.assertEqual(got, ref)
            self.assertEqual(set(scored), set(ref_scored))
            self.assertTrue(len(ref_scored) > len(seeds), "null check: the search evaluated new points")

    def test_dense_finds_narrow_valley_coarse_misses(self):
        # 1. broad bowl at a0 = +30 mm, a 1.5 mm wide valley 5 deeper at -13.7 mm, off the 10 mm seed lattice
        a_v = -0.0137
        f = lambda s: 0.1 * ((s[0] - 0.03) / 0.03) ** 2 + 0.01 * (s[1] / 0.03) ** 2 - 5 * math.exp(-((s[0] - a_v) / 0.0015) ** 2)
        ad = FakeAdapter(f, [(-0.06, 0.06), (-0.02, 0.02)], OG_STEPS)
        best, scored = coarse(ad, [(0.01 * i, 0.01 * j) for i in range(-6, 7) for j in range(-2, 3)])
        s_coarse = search.refine(ad, CASE, best, scored, RANK)
        s_dense = search.dense(ad, CASE, RANK, start=best, n=121)
        self.assertGreater(f(s_coarse), -1.0, "the coarse grid + refine must miss the valley (else the test is void)")
        self.assertLess(f(s_dense), -4.7)            # valley floor: -5 + bowl 0.21
        self.assertLessEqual(abs(s_dense[0] - a_v), 0.5 * OG_STEPS[-1])   # within half the finest step

    def test_refine_never_worse_than_start(self):
        # 2. property over random landscapes and starts, 1-3 axes, fixed seed
        rng = np.random.default_rng(7)
        moved = 0
        for trial in range(30):
            n = 1 + trial % 3
            f = bumps(rng, n)
            ad = FakeAdapter(f, [(-0.05, 0.05)] * n, (0.01, 0.004, 0.001))
            start = tuple(rng.uniform(-0.05, 0.05, n))
            got = search.refine(ad, CASE, start, {}, RANK)
            self.assertLessEqual(f(got), f(search.round_key(start)))
            moved += got != search.round_key(start)
        self.assertGreater(moved, 20, "null check: refine moves from most random starts")

    def test_bounds_respected(self):
        # 4a. optimum outside the bounds: refine and dense end on the bound and never evaluate outside
        f = lambda s: (s[0] - 0.2) ** 2 + (s[1] + 0.2) ** 2
        ad = FakeAdapter(f, [(-0.05, 0.05), (-0.03, 0.03)], (0.01, 0.004, 0.001))
        got = search.refine(ad, CASE, (0.0, 0.0), {}, RANK)
        self.assertEqual(got, (0.05, -0.03))
        search.dense(ad, CASE, RANK, start=(0.0, 0.0), n=11)
        for s in ad.calls:
            self.assertTrue(-0.05 <= s[0] <= 0.05 and -0.03 <= s[1] <= 0.03, s)

    def test_search_frame(self):
        # T6b. a valley 2 mm wide along (8 mm across) the direction -20.5 deg in (a0, a1) (the OC walk-free axis), at
        # 31.3 mm along it;
        # a broad bowl elsewhere. Scanning a wide setting box (10 mm spacing) misses it; the same n in a frame fitted to
        # the valley (adapter's search_axes / u_to_setting) finds it, and every evaluated setting is inside the frame.
        g = math.radians(-20.5)
        u, p = (math.cos(g), math.sin(g)), (-math.sin(g), math.cos(g))
        along = lambda s: s[0] * u[0] + s[1] * u[1]
        across = lambda s: s[0] * p[0] + s[1] * p[1]
        f = lambda s: (0.1 * ((along(s) + 0.03) / 0.03) ** 2 + 0.1 * (across(s) / 0.03) ** 2
                       - 5 * math.exp(-((along(s) - 0.0313) / 0.002) ** 2 - (across(s) / 0.008) ** 2))
        plain = FakeAdapter(f, [(-0.2, 0.2), (-0.2, 0.2)], OG_STEPS)        # a wide (dx, dz) box, as the OG axes
        s_plain = search.dense(plain, CASE, RANK, start=(0.0, 0.0), n=41)
        self.assertGreater(f(s_plain), -1.0, "the axis-aligned scan must miss the valley (else the test is void)")

        class Rotated(FakeAdapter):
            search_axes = [("along", -0.03, 0.05), ("across", -0.01, 0.01)]

            def u_to_setting(self, w):
                return (w[0] * u[0] + w[1] * p[0], w[0] * u[1] + w[1] * p[1])

            def setting_to_u(self, s):
                return (along(s), across(s))
        rot = Rotated(f, [(-1, 1), (-1, 1)], OG_STEPS)
        s_rot = search.dense(rot, CASE, RANK, start=(0.0, 0.0), n=41)       # 2 mm along, as fine as the valley
        self.assertLess(f(s_rot), -4.5)
        self.assertLessEqual(abs(along(s_rot) - 0.0313), OG_STEPS[-1])
        for s in rot.calls:
            self.assertTrue(-0.03 - 1e-5 <= along(s) <= 0.05 + 1e-5 and abs(across(s)) <= 0.01 + 1e-5, s)   # 10 um rounding
        # refine from a pre-scored start keeps that exact cache entry (no re-score 10 um away) and is never worse
        best, scored = coarse(rot, [(0.004, -0.007)])
        n0 = len(rot.calls)
        got = search.refine(rot, CASE, best, scored, RANK)
        self.assertNotIn(best, rot.calls[n0:])
        self.assertLessEqual(f(got), f(best))

    def test_zero_width_frame_never_moves(self):
        # a fixed-focus offset dual declares a zero-width frame: dense and refine return the start setting
        class Fixed(FakeAdapter):
            search_axes = [("along", 0.0, 0.0), ("across", 0.0, 0.0)]
        ad = Fixed(lambda s: (s[0] - 0.01) ** 2 + s[1] ** 2, [(-1, 1), (-1, 1)], OG_STEPS)
        self.assertEqual(search.dense(ad, CASE, RANK, start=(0.0, 0.0), n=11), (0.0, 0.0))
        self.assertEqual(search.refine(ad, CASE, (0.0, 0.0), {}, RANK), (0.0, 0.0))
        self.assertEqual(set(ad.calls), {(0.0, 0.0)})

    def test_og_walk_free_frame(self):
        # the OG/OC map: u = (1, 0) is the walk-free axis ua = (cos g, 0, sin g), u = (0, 1) is ua turned +90 deg in
        # the plane of symmetry; setting_to_u inverts it (g = -20.49 deg, the 35 m OC's sub_move_axis_deg)
        from reflector_design.beamdesign.geometries.offset_gregorian import Adapter as OGA
        g = math.radians(-20.49)
        ad = SimpleNamespace(ua=(math.cos(g), 0.0, math.sin(g)))
        for got, ref in ((OGA.u_to_setting(ad, (1.0, 0.0)), (math.cos(g), math.sin(g))),
                         (OGA.u_to_setting(ad, (0.0, 1.0)), (-math.sin(g), math.cos(g))),
                         (OGA.setting_to_u(ad, (math.cos(g), math.sin(g))), (1.0, 0.0)),
                         (OGA.setting_to_u(ad, (0.3, -0.2)), (0.3 * math.cos(g) - 0.2 * math.sin(g),
                                                              -0.3 * math.sin(g) - 0.2 * math.cos(g)))):
            for a, b in zip(got, ref):
                self.assertAlmostEqual(a, b, places=12)

    def test_cache_bounded_and_exact(self):
        # 4b. the hook's field cache: at most cache_size fields; settings equal after rounding hit exactly
        f = lambda s: (s[0] - 0.012) ** 2
        ad = FakeAdapter(f, [(-0.05, 0.05)], (0.01, 0.004, 0.001))
        hook = search.make_search(None, SPEC, mode="dense", cache_size=4, n=21)
        best, scored = coarse(ad, [(0.0,)])
        s = hook(ad, CASE, best, scored)
        self.assertAlmostEqual(s[0], 0.012, places=6)
        fld = hook.state["field"]
        info = fld.cache_info()
        self.assertLessEqual(info.currsize, 4)
        self.assertEqual(info.misses, len(ad.calls) - 1)            # -1: the seed was scored outside the hook
        n_calls = len(ad.calls)
        k = search.round_key((0.1 + 0.2,))                            # 0.30000000000000004 -> (0.3,)
        fld(k); fld(search.round_key((0.3,)))
        self.assertEqual(len(ad.calls), n_calls + 1)
        self.assertEqual(fld.cache_info().hits, info.hits + 1)

    def test_hook_non_rank_objective_fills_core_scored(self):
        # a non-rank objective scores in its own dict; core's `scored` gets the rank entry of the returned setting
        f = lambda s: (s[0] - 0.02) ** 2
        ad = FakeAdapter(f, [(-0.05, 0.05)], (0.01, 0.004, 0.001))
        obj = lambda ad_, case, fld: None if fld is None else (-f(fld.s) - abs(fld.s[0]), {})   # shifts the optimum
        best, scored = coarse(ad, [(0.0,)])
        s = search.make_search(None, SPEC, objective=obj)(ad, CASE, best, scored)
        self.assertEqual(scored[s], RANK(ad, CASE, ad.field(s)))
        self.assertLess(s[0], 0.02)

    def test_least_power_and_cost_match_tolerance_study(self):
        # 5. same results as validation/tolerance_study.py on synthetic density arrays, plus hand-computed values
        frac, lo, hi = 0.8, 25.0, 40.0
        # hand: window [1, 1.6] holds 4 of 5 cells -> p = 25 / 1; no window holds 4 -> inf, cost 1e12 (2 - 2/5)
        self.assertEqual(search.least_power_w([1, 1, 1, 1.5, 2], frac, lo, hi), 25.0)
        self.assertEqual(search.least_power_w([1, 1.5, 2, 3, 10], frac, lo, hi), math.inf)
        self.assertEqual(search.cost_value([1, 1.5, 2, 3, 10], frac, lo, hi), 1e12 * (2 - 0.4))
        self.assertEqual(search.least_power_w([0, 0, 0, 1, 1], frac, lo, hi), math.inf)
        try:
            from reflector_design.validation import tolerance_study as TS
        except Exception as exc:                                  # pragma: no cover
            self.skipTest("validation.tolerance_study not importable: %s" % exc)
        C = dict(frac=frac, lo=lo, hi=hi)
        rng = np.random.default_rng(11)
        for spread in (0.05, 0.2, 0.5, 1.5):
            v = np.exp(rng.normal(0, spread, 200)) * 1e-3
            v[:5] = 0.0
            self.assertEqual(search.least_power_w(v, frac, lo, hi), TS.least_power(C, v))
            self.assertEqual(search.cost_value(v, frac, lo, hi), TS.cost(C, v))
            self.assertEqual(search.best_coverage(v, lo, hi), TS.best_coverage(C, v))
        # the objectives wrap these with density = values x lossf x case.factor, larger key better
        ad = FakeAdapter(lambda s: 0.0, [(-1, 1)])
        ad.lossf = 0.5
        fld = FakeField((0.0,), None, v)
        case = SimpleNamespace(factor=2.0)
        self.assertEqual(search.least_power(None, SPEC)(ad, case, fld)[0], -TS.least_power(C, v))
        self.assertEqual(search.cost(None, SPEC)(ad, case, fld)[0], -TS.cost(C, v))

    def test_robust_constrained_objective(self):
        # retune semantics: feasible (p_op <= budget) settings by margin, all above the infeasible ones
        v_wide = np.linspace(1.0, 2.0, 100) * 1e-3              # spread 2.6 dB in 80 %: margin < 0 band 2 dB
        v_narrow = np.linspace(1.0, 1.2, 100) * 1e-3            # small spread, large margin
        ad = FakeAdapter(lambda s: 0.0, [(-1, 1)])
        obj_free = search.robust(None, SPEC, 0.25)
        k_w, i_w = obj_free(ad, CASE, FakeField((0,), None, v_wide))
        k_n, i_n = obj_free(ad, CASE, FakeField((0,), None, v_narrow))
        self.assertGreater(k_n, k_w)
        obj_c = search.robust(None, SPEC, 0.25, p_budget=0.5 * i_n["p_op_w"])     # narrow beam no longer fits
        k_n2, i_n2 = obj_c(ad, CASE, FakeField((0,), None, v_narrow))
        self.assertFalse(i_n2["feasible"])
        self.assertEqual(k_n2[0], 0)
        self.assertIsNone(obj_c(ad, CASE, None))

    def test_sweep_smoke(self):
        # job building only: designer._eval_job is replaced, so no physics runs
        from reflector_design.beamdesign import designer
        from reflector_design.beamdesign.spec import Spec
        seen = []
        with mock.patch.object(designer, "_eval_job", lambda job: seen.append(job) or dict(D=job[1], choice=job[2])):
            out = search.sweep(Spec(power_w=1e3, freq_hz=5.8e9, distances_m=[20e3], antenna="offset"), 1.0, (10.0, 12.0, 0.1), {"s_hi": [35.0, 40.0], 1: [8.0, 9.0], "D": [2.0]})
        self.assertEqual(len(out), 4)
        self.assertEqual([(j[0]["s_hi"], j[1], j[2]) for j in seen],
                         [(35.0, 2.0, (10.0, 8.0, 0.1)), (35.0, 2.0, (10.0, 9.0, 0.1)),
                          (40.0, 2.0, (10.0, 8.0, 0.1)), (40.0, 2.0, (10.0, 9.0, 0.1))])
        self.assertEqual(out[0]["point"], {"s_hi": 35.0, 1: 8.0, "D": 2.0})
        with self.assertRaises(KeyError):
            search.sweep(Spec(power_w=1e3, freq_hz=5.8e9, distances_m=[20e3], antenna="offset"), 1.0, None, {"no_such_field": [1]})
