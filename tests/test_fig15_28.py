"""Balanis Fig. 15.28 (optimum uncorrugated pyramidal horn feed vs f/d) benchmark: python -m unittest tests.test_fig15_28 -v

Full tables and the digitized chart: validation/balanis_fig15_28.py, validation/BALANIS_BENCHMARK.md (section F1).
Chart reading uncertainty is +/-0.02 lambda on a1 and +/-0.015 lambda on b1; worth < 0.1 efficiency point."""
import importlib.util, os, unittest
from reflector_design.tests.helpers import ROOT
from reflector_design.beamdesign import em

_spec = importlib.util.spec_from_file_location("balanis_fig15_28", os.path.join(ROOT, "validation", "balanis_fig15_28.py"))
F = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(F)


class BalanisFig15_28(unittest.TestCase):
    def setUp(self):
        em.set_frequency(5.79e9)

    def test_chart_horn_is_near_optimum_in_pyramidal_model(self):
        """The chart's horn (and every corner of its reading-uncertainty box) is within 2 efficiency points of the
        independent pyramidal model's maximum. The reading error is worth < 0.1 pt; the rest is the model/chart gap
        documented in F1 (largest 1.55 pt, at f/d 0.9)."""
        for fd in (0.5, 0.8, 1.18):
            o = F.pyramidal_optimum(fd)
            a1, b1 = F.chart_inf(fd)
            for da in (-F.U_A, F.U_A):
                for db in (-F.U_B, F.U_B):
                    self.assertGreater(o["model"].eff(a1 + da, b1 + db), o["eff"] - 0.02, msg="f/d %g" % fd)

    def test_pyramidal_dimensions_mid_fd(self):
        """Where the optimum is sharp (f/d 0.5-0.6) the model reproduces the chart's a1, b1 within 0.05 lambda."""
        for fd in (0.5, 0.6):
            o = F.pyramidal_optimum(fd)
            a1, b1 = F.chart_inf(fd)
            self.assertAlmostEqual(o["a1"], a1, delta=0.05, msg="a1 at f/d %g" % fd)
            self.assertAlmostEqual(o["b1"], b1, delta=0.05, msg="b1 at f/d %g" % fd)

    def test_conical_optimum_within_chart_bracket(self):
        """beamdesign's max-efficiency TE11 conical horn lies between the diameters with the chart horn's E-plane and
        H-plane beamwidths (Tables 12.1/12.2), widened by the reading uncertainty, and the chart-equivalent
        (geometric-mean) diameter is within 1.2 efficiency points of the conical optimum."""
        for fd in (0.5, 0.8, 1.0):
            lo, gm, hi = F.chart_equivalent_d(fd)
            o = F.conical_optimum(fd)
            self.assertGreaterEqual(o["d"], lo - F.D_PER_B1 * F.U_B, msg="f/d %g" % fd)
            self.assertLessEqual(o["d"], hi + F.D_PER_A1 * F.U_A, msg="f/d %g" % fd)
            e_gm = F.conical_eff(*F.conical_patterns(gm, 0.0), F.theta0_of(fd))[0]
            self.assertGreater(e_gm, o["eff"] - 0.012, msg="f/d %g" % fd)
            self.assertTrue(0.70 < o["eff"] < 0.78, msg="f/d %g eff %g" % (fd, o["eff"]))

    def test_package_route_matches_direct_integral(self):
        """FeedPattern + axisym_rays + aperture_efficiency x PEL equals the direct Eq. (15-55) integral with the same
        0-90 deg power normalisation."""
        fd, d = 0.8, 1.674
        t0 = F.theta0_of(fd)
        direct = F.conical_eff(*F.conical_patterns(d, 0.0), t0, hemisphere=True)[0]
        self.assertAlmostEqual(F.package_route_eff(d, 0.0, t0), direct, delta=0.006)
