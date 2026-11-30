"""Regular (axisymmetric) Gregorian, beamdesign/geometries/gregorian.py, against published values and an independent
GO tracer (validation/REGULAR_GREGORIAN.md). Every expected number below comes from the book, the paper or a separate
code, never from gregorian.py's own output."""
import math
import unittest

import pytest

from reflector_design.beamdesign import em
from reflector_design.beamdesign.horn import feed
from reflector_design.beamdesign.geometries.common import axisym_rays, aperture_efficiency
from reflector_design.beamdesign.geometries.gregorian import GregGeom
from reflector_design.beamdesign import Spec, design, write


class GranetFig6(unittest.TestCase):
    """Granet, IEEE AP Magazine 40(2) 1998, Fig. 6: Gregorian from (Dm, Lm, Ls, theta_e) = (10 m, 1 m, 2.5 m, 15 deg)
    gives F 3.0928 m, Ds 1.1898 m, a 1.4535 m and half focal distance 1.0464 m (printed to 4-5 digits)."""

    def test_reproduces_the_printed_geometry(self):
        F = 3.0928
        g = GregGeom(10.0, F / 10.0, 15.0, (F - 1.0) / 2)      # Lm = F - 2c (Milligan Sec. 8-13)
        self.assertAlmostEqual(g.z_feed, 1.0, places=9)
        self.assertAlmostEqual(g.a + g.c, 2.5, places=3)      # Ls
        self.assertAlmostEqual(g.Ds, 1.1898, places=3)
        self.assertAlmostEqual(g.a, 1.4535, places=3)
        self.assertAlmostEqual(g.c, 1.0464, places=4)


class MilliganSec813(unittest.TestCase):
    """Milligan, Modern Antenna Design 2e, Sec. 8-13, Gregorian forms of Eqs. 8-63..8-67."""

    def setUp(self):
        self.g = GregGeom(5.0, 0.35, 20.0, 0.4)

    def test_eccentricity_and_magnification(self):
        g = self.g
        p, t = g.psi0, g.theta0
        self.assertAlmostEqual(g.e, math.sin((p - t) / 2) / math.sin((p + t) / 2), places=12)   # Eq. 8-63
        self.assertLess(g.e, 1.0)
        self.assertAlmostEqual(g.e, (g.M - 1) / (g.M + 1), places=12)                          # Eq. 8-64
        # equivalent paraboloid: tan(theta0/2) = tan(psi0/2) / M
        self.assertAlmostEqual(math.tan(t / 2), math.tan(p / 2) / g.M, places=12)

    def test_sub_diameter_eq_8_67(self):
        g = self.g
        P = 2 * g.c * (1 - g.e ** 2) / (2 * g.e ** 2)                                             # Eq. 8-66
        self.assertAlmostEqual(2 * g.c, 2 * P * g.e ** 2 / (1 - g.e ** 2), places=12)            # Eq. 8-65
        Ds = 2 * g.e * P * math.sin(math.pi - g.psi0) / (1 - g.e * math.cos(math.pi - g.psi0))   # Eq. 8-67
        self.assertAlmostEqual(g.Ds, Ds, places=9)

    def test_equivalent_paraboloid_and_constant_path(self):
        """Every feed ray lands at r = 2 M f tan(theta/2) (the equivalent paraboloid of focal length M f) with the same
        path length (a plane wave), on the opposite side of the axis (the Gregorian inversion)."""
        g = self.g
        L0 = None
        for th in [k * g.theta0 / 7 for k in range(1, 8)]:
            path = []
            r, L = g.trace(th, 0.0, path)
            self.assertAlmostEqual(r, 2 * g.M * g.f * math.tan(th / 2), places=9)
            self.assertLess(path[-1][0], 0.0)            # inverted
            L0 = L if L0 is None else L0
            self.assertAlmostEqual(L, L0, places=9)

    def test_equal_blockage_example(self):
        """Sec. 8-13.1 example: 10 m, f/D 0.3, effective f/D 1.5, 0.415 m horn at the feed focus. Equal blockage
        gives the Cassegrain sub 0.894 m (2c 1.386 m); "a Gregorian subreflector designed by parallel steps has a
        diameter about 6 cm larger". Milligan's quadratic with sigma = +1 gives 2c = 1.3044 m."""
        th0 = math.degrees(2 * math.atan(1 / (4 * 1.5)))
        f = 3.0

        def mismatch(Ds):          # horn shadow (Eq. 8-67 with the parabola, as in the book) minus the sub
            geo = GregGeom.for_sub_diameter(10.0, 0.3, th0, Ds)
            return 4 * f * math.tan(math.atan(0.415 / 2 / (2 * geo.c)) / 2) - Ds

        lo, hi = 0.1, 3.0
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if (mismatch(mid) > 0) == (mismatch(lo) > 0):
                lo = mid
            else:
                hi = mid
        Ds = 0.5 * (lo + hi)
        self.assertAlmostEqual(Ds - 0.894, 0.06, delta=0.01)
        geo = GregGeom.for_sub_diameter(10.0, 0.3, th0, Ds)
        self.assertAlmostEqual(2 * geo.c, 1.3044, delta=0.01)


class OnAxisOffsetGregorianCrossCheck(unittest.TestCase):
    """The on-axis limit of the offset Gregorian (offset H = 0, sub and feed tilts 0) is the same antenna, traced by a
    separately written 3-D code (OffsetGregorian.ray, stereographic ray tubes). Unblocked GO aperture efficiency, sub
    at rest and moved +-10 mm along the axis, must agree within 0.5 %."""

    def setUp(self):
        em.set_frequency(5.8e9)

    def test_efficiency_agrees_with_the_3d_tracer(self):
        from reflector_design.beamdesign.geometries.offset_gregorian import OffsetGregorian
        lam = em.cfg.lam
        for D, th0, ds_lam in ((2.0, 32.0, 10.0), (5.0, 20.0, 12.0)):
            fp = feed(th0, 12.0, 0.12)
            g = GregGeom.for_sub_diameter(D, 0.35, th0, ds_lam * lam)
            og = OffsetGregorian(D, -D / 2, g.e, 0.0, g.c, fp, sigma=1, psie_deg=math.degrees(g.psi0))
            self.assertLess(og.circ_err, 1e-8)
            self.assertAlmostEqual(math.degrees(og.theta_e), th0, places=6)
            self.assertAlmostEqual(og.Fp[2], g.z_feed, places=9)
            for dz in (0.0, 0.01, -0.01):
                rays = axisym_rays(lambda t: g.trace(t, dz), fp, g.theta0 * 1.3, 0.0, nray=2000, mapping_sign=0)
                e_ax = aperture_efficiency(rays, D)
                e_og = abs(og.aperture_integral((0.0, 0.0, dz))) ** 2 / (math.pi * (D / 2) ** 2)
                self.assertLess(abs(e_og / e_ax - 1), 0.005, (D, dz, e_ax, e_og))


class Design(unittest.TestCase):
    """Null / limit tests of a full design: same aperture illumination as the raised Cassegrain at the same D, f/D,
    feed angle and sub size (both are the same equivalent paraboloid, Milligan Figs. 8-13/8-14)."""

    def setUp(self):
        em.set_frequency(5.8e9)

    def test_unblocked_efficiency_matches_the_cassegrain(self):
        from reflector_design.beamdesign.geometries.cassegrain import CassGeom
        lam = em.cfg.lam
        fp = feed(32.0, 18.0, 0.12)
        for D in (2.0, 35.0):
            g = GregGeom.for_sub_diameter(D, 0.35, 32.0, 12 * lam)
            c = CassGeom.for_sub_diameter(D, 0.35, 32.0, 12 * lam)
            eg = aperture_efficiency(axisym_rays(lambda t: g.trace(t), fp, g.theta0 * 1.3, 0.0, nray=2000), D)
            ec = aperture_efficiency(axisym_rays(lambda t: c.trace(t), fp, c.theta0 * 1.3, 0.0, nray=2000), D)
            self.assertLess(abs(eg / ec - 1), 0.005, (D, eg, ec))

    def test_builds_and_evaluates(self):
        from reflector_design.beamdesign.spec import Spec
        from reflector_design.beamdesign.geometries import gregorian as gr
        spec = Spec(antenna="gregorian", freq_hz=5.8e9, power_w=2000, distances_m=[2000.0], dish_diameter_m=2.0,
                    line_loss_db=0.75, workers=1).validate()
        geo, fp, info = gr.make(spec, 2.0)
        self.assertLess(info["z_mouth"], geo.f)                  # horn below the main focus
        ev = gr.evaluate(spec, geo, fp, info)
        self.assertTrue(0.3 < ev["eta"] < 0.85, ev["eta"])
        self.assertGreaterEqual(ev["r_block"], geo.Ds / 2 - 1e-12)
        names = [it["item"] for it in ev["budget"]["items"]]
        self.assertIn("sub diffraction", names)
        self.assertIn("feed mismatch", names)

    def test_full_design_outputs(self):
        """design -> write (HFSS sheet, CSVs), schematic, polarisation trace: the type is wired into every output."""
        import os, tempfile, warnings
        from reflector_design.beamdesign import polarisation
        from reflector_design.beamdesign.geometries import gregorian as gr
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            d = design(Spec(antenna="gregorian", freq_hz=5.8e9, power_w=50000, distances_m=[2000.0], line_loss_db=0.75,
                            dish_diameter_m=2.0, workers=1))
        self.assertEqual(d["spec"]["antenna"], "gregorian")
        self.assertLess(d["geometry"]["sub_eccentricity"], 1.0)
        self.assertEqual(len(d["schematic"]["parts"]), 3)            # main, sub, horn
        out = tempfile.mkdtemp()
        write(d, out)
        self.assertIn("Gregorian", open(os.path.join(out, "HFSS_BUILD.md"), encoding="utf-8").read())
        geo, fp, _ = gr.make(Spec(antenna="gregorian", freq_hz=5.8e9, power_w=1, distances_m=[1.0]).validate(), 2.0)
        r = polarisation.trace("gregorian", geo, fp, math.degrees(geo.theta0), n_th=20, n_ph=24)
        rad = (r["x"] ** 2 + r["y"] ** 2) ** 0.5
        self.assertLess(abs(rad.max() - 2 * geo.M * geo.f * math.tan(geo.theta0 / 2)), 1e-6)   # equivalent paraboloid


class DenseSettingsSearch(unittest.TestCase):
    """Dense focus search on the 35 m Phase 3 spec. The coverage objective with an unlimited power_w ranks settings by
    in-band share at any power, so a fine search can pick defocused settings that need megawatts (Cassegrain 15 km,
    20 deg: 197 mm and 4.7 MW against 0.16 MW coarse); Spec warns. With the least-power objective (phase3_spec) the
    dense search starts from the coarse best and keeps it unless a setting is strictly better, so per case it never needs
    more source power than coarse, up to the rounding of the start (baseline test)."""

    def test_coverage_objective_with_unlimited_power_warns(self):
        from reflector_design.beamdesign.spec import Spec
        kw = dict(antenna="gregorian", freq_hz=5.8e9, power_w=1e9, distances_m=[2000.0], line_loss_db=0.75)
        with self.assertWarns(UserWarning):
            Spec(settings_search="dense", **kw).validate()
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            Spec(settings_search="coarse", **kw).validate()
            Spec(settings_search="dense", sizing_objective="min_power", **kw).validate()

    @pytest.mark.slow
    def test_least_power_dense_never_worse_than_coarse(self):
        import warnings
        from reflector_design.beamdesign import designer
        from reflector_design.validation._specs import phase3_spec, SOURCE_CAP_W
        for ant in ("cassegrain", "gregorian"):
            need = {}
            for mode in ("coarse", "dense"):
                spec = phase3_spec(ant, dish_diameter_m=35.0, slant_ranges_m=[15000.0], slant_angles_deg=[0.0, 20.0],
                                   rectenna_headings_deg=[0.0], workers=1, settings_search=mode)
                ch = designer._space(spec).fixed_choices(spec, 35.0)[0]
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    rows = designer._operate(spec, 35.0, ch)[4]["rows"]
                need[mode] = [r["source_W"] for r in rows]
                self.assertTrue(all(r["inband_pct"] >= 80.0 - 1e-9 for r in rows), (ant, mode))
            for c, d in zip(need["coarse"], need["dense"]):
                # 0.1 %: the search rounds the coarse start to its 10 um lattice (search.round_key; Gregorian
                # 15 km 0 deg: -12.427 -> -12.43 mm, +0.008 %)
                self.assertLessEqual(d, c * 1.001, (ant, need))
                self.assertLess(d, SOURCE_CAP_W, (ant, need))        # no megawatt pick (the 85 kW Phase 3 cap)


if __name__ == "__main__":
    unittest.main()
