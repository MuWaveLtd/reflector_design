"""Acceptance gate for beamdesign/core.py: the pattern search on analytic landscapes whose optimum is known in closed
form, and the first-seed tie-break / search-hook contract of core.evaluate on a synthetic adapter. (Real adapters are
pinned by tests/test_golden_designs.py.)"""
import math
import random
import unittest

from reflector_design.beamdesign import core
from reflector_design.beamdesign.nearfield import Rectenna
from reflector_design.beamdesign.geometries.common import cases_for
from reflector_design.tests.helpers import load_design as load, requires_design


class PatternSearch(unittest.TestCase):
    def run_search(self, f, start, steps, max_iter=10):
        scored = {start: ((f(*start),), None)}
        best = core.pattern_search(lambda s: ((f(*s),), None), start, scored, steps, core._round5, max_iter)
        return best, scored

    def test_bowl_optimum(self):
        """A smooth bowl with its minimum at (0.32, -0.26), reachable on the step lattice from (0, 0):
        0.1 steps reach (0.3, -0.3), 0.04 fixes y, 0.02 fixes x."""
        best, _ = self.run_search(lambda x, y: -((x - 0.32) ** 2 + (y + 0.26) ** 2), (0.0, 0.0), (0.1, 0.04, 0.02))
        self.assertAlmostEqual(best[0], 0.32, places=9)
        self.assertAlmostEqual(best[1], -0.26, places=9)

    def test_never_worse_and_local_optimum(self):
        """Rugged landscapes: the result is never worse than the start, and no 8-neighbour at the finest step is
        strictly better (a local optimum of the last lattice). max_iter is raised so the iteration limit cannot stop the
        walk early (with today's 10 it can, which is og.py's behaviour and not a convergence guarantee)."""
        rnd = random.Random(1)
        for _ in range(20):
            a = [rnd.uniform(-1, 1) for _ in range(6)]

            def f(x, y):
                return (a[0] * math.sin(7 * x + a[1]) + a[2] * math.cos(5 * y + a[3]) - (0.3 + a[4] ** 2) * (x * x + y * y)
                        + a[5] * math.sin(3 * x * y))          # bounded above: the walk must stop
            start = core._round5((rnd.uniform(-1, 1), rnd.uniform(-1, 1)))
            best, scored = self.run_search(f, start, (0.1, 0.04, 0.02), max_iter=1000)
            self.assertGreaterEqual(scored[best][0], scored[start][0])
            for i, j in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)):
                nb = core._round5((best[0] + i * 0.02, best[1] + j * 0.02))
                self.assertLessEqual(f(*nb), f(*best) + 1e-12)

    def test_first_improvement(self):
        """First improvement with `best` updated inside the neighbour loop, worked by hand on f = x + y, unit step.
        One sweep from (x, y): (1,0) -> (x+1, y) better; (-1,0) no; (0,1) -> (x+1, y+1) better; (0,-1) no;
        (1,1) -> (x+2, y+2) better; the last three tie or lose. So +2, +2 per sweep, and max_iter = 10 sweeps end at
        (20, 20). A best-of-8 (steepest) search would move (1, 1) per sweep and end at (10, 10)."""
        best, _ = self.run_search(lambda x, y: x + y, (0.0, 0.0), (1.0,))
        self.assertEqual(best, (20.0, 20.0))


@requires_design("designs/phase1_final_1m_5-25m_200W/offset")
class TieBreak(unittest.TestCase):
    """Strict `>`: equal scores keep the FIRST seed; infeasible seeds (field None) are skipped."""

    class Const(core.Field):
        def __init__(self, k):
            self.k = k

        def score(self, rect, spec, case, lossf):
            return (self.k,), dict(f_band=0.5, p_horn=1.0, p_rect=0.5, s_min=1.0, s_max=2.0)

    class Ad(core.Adapter):
        budget = dict(total_db=0.0)
        keys = {(0,): 1.0, (1,): 3.0, (2,): 3.0, (3,): None, (4,): 2.0}

        def seeds(self, cases, refine):
            return list(self.keys)

        def field(self, s, n=None):
            k = self.keys[s]
            return None if k is None else TieBreak.Const(k)

        def to_settings(self, s):
            return dict(setting=s[0])

    def test_first_seed_wins(self):
        spec, _, _, _ = load("designs/phase1_final_1m_5-25m_200W/offset")
        cases = cases_for(spec)[:2]
        out = core.evaluate(self.Ad(), spec, Rectenna.from_spec(spec), cases)
        self.assertEqual([r["setting"] for r in out["rows"]], [1, 1])

    def test_search_hook_replaces_choice(self):
        """A search hook's returned setting is used; its score is computed when missing from `scored`."""
        spec, _, _, _ = load("designs/phase1_final_1m_5-25m_200W/offset")
        calls = []

        def hook(ad, case, s, scored):
            calls.append((s, sorted(scored)))
            return (4,) if (4,) in scored else s
        out = core.evaluate(self.Ad(), spec, Rectenna.from_spec(spec), cases_for(spec)[:1], search=hook)
        self.assertEqual(out["rows"][0]["setting"], 4)
        self.assertEqual(calls, [((1,), [(0,), (1,), (2,), (4,)])])
