"""Tests of beamdesign.horn_opt (continuous horn optimisation) on a synthetic merit: the design evaluation and the
choice mapping are replaced by an analytic bowl in (theta0, taper, S), so the optimiser logic is tested alone."""
import math
import unittest
from types import SimpleNamespace
from unittest import mock

from reflector_design.beamdesign import horn_opt

try:
    import cma  # noqa: F401
    HAVE_CMA = True
except ImportError:          # optional dependency (pyproject extra "opt")
    HAVE_CMA = False

SPEC = SimpleNamespace(horn_theta0_deg=[12.0, 15.0, 18.0], horn_tapers_db=[10.0, 14.0, 18.0, 22.0],
                       horn_S=[0.08, 0.12, 0.20], coverage_target_pct=80.0, to_dict=lambda: {})
OPT = (15.7, 16.3, 0.11)          # off every grid point of SPEC's lists


def power_kw(h):
    """Bowl with its minimum 60 kW at OPT; misses the target beyond 19 dB taper (an infeasible corner)."""
    th, tp, S = h
    return 60.0 * (1 + 0.02 * (th - OPT[0]) ** 2 + 0.01 * (tp - OPT[1]) ** 2 + 30.0 * (S - OPT[2]) ** 2)


def fake_job(args):
    _, D, choice = args
    h = choice[:3]
    worst = 80.0 if h[1] <= 19.0 else 80.0 - (h[1] - 19.0)
    return dict(D=D, choice=choice, required_source_W=1e3 * power_kw(h), worst_inband_pct=worst,
                meets_target=worst >= 79.95, rows=[])


def fake_choice(spec, D, horn, template=None):
    return tuple(round(float(x), 4) for x in horn) + (18,)


class TestHornOpt(unittest.TestCase):
    def run_opt(self, method, start=(14.0, 12.0, 0.12), **kw):
        with mock.patch.object(horn_opt, "_job", fake_job), mock.patch.object(horn_opt, "choice_for", fake_choice), \
                mock.patch.object(horn_opt._Evaluator, "spec_horn", lambda self, c: tuple(c[:3])):
            return horn_opt.optimise_horn(SPEC, 35.0, start, method=method, workers=1, **kw)

    def grid_best(self):
        return min(power_kw((th, tp, S)) for th in SPEC.horn_theta0_deg for tp in SPEC.horn_tapers_db
                   for S in SPEC.horn_S if tp <= 19.0)

    @unittest.skipUnless(HAVE_CMA, "cma not installed")
    def test_cma_beats_grid(self):
        r = self.run_opt("cma", budget=64)
        p = r["best"]["required_source_W"] / 1e3
        self.assertLess(p, self.grid_best(), "continuous optimum below the best grid point")
        self.assertLess(p, 60.0 * 1.01)                                  # within 1 % of the analytic minimum
        self.assertLessEqual(r["evaluations"], 64 + 8)

    def test_nelder_converges(self):
        r = self.run_opt("nelder", budget=80)
        self.assertLess(r["best"]["required_source_W"] / 1e3, 60.0 * 1.01)

    def test_infeasible_ranks_last(self):
        ok = fake_job((None, 35.0, (15.0, 16.0, 0.1, 18)))
        bad = fake_job((None, 35.0, (15.0, 21.0, 0.1, 18)))
        self.assertTrue(math.isfinite(horn_opt.smooth_merit(SPEC, ok)))
        self.assertGreater(horn_opt.smooth_merit(SPEC, bad), horn_opt.smooth_merit(SPEC, ok))
        self.assertGreater(horn_opt.smooth_merit(SPEC, bad), horn_opt.INFEASIBLE)
        self.assertEqual(horn_opt.smooth_merit(SPEC, None), horn_opt.FAILED)

    @unittest.skipUnless(HAVE_CMA, "cma not installed")
    def test_warm_start_uses_better_start(self):
        # an extra start at the optimum: the first batch already holds it, so the best is never worse than it
        r = self.run_opt("cma", start=(12.0, 22.0, 0.2), extra_starts=[OPT], budget=16)
        self.assertLessEqual(r["best"]["required_source_W"] / 1e3, power_kw(OPT) + 1e-9)

    def test_box(self):
        lo, hi = horn_opt.horn_box(SPEC)
        self.assertEqual(tuple(lo), (12.0, 10.0, 0.08))
        self.assertEqual(tuple(hi), (18.0, 22.0, 0.20))


if __name__ == "__main__":
    unittest.main()
