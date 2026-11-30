"""Trade-study pointing, surface and actuator metrics in beamdesign/tolerance.py (task TS2, report/TRADE_STUDY_PLAN.md §3
items 4-6). Every check is against an independent value (an identity, a closed form or a published formula), never
against the module's own earlier output:
  * zero error: a zero pointing offset scores exactly as the unperturbed beam; common_power with no level error is
    search.least_power_w; with a level error it lies between least_power x 10^(delta/10) and robust.score's p_min_tol,
    and a brute-force coverage scan (Design.coverage, a different code path) confirms it.
  * pointing in the beam frame: a rectenna offset R tan(theta) in direction phi equals a linear aperture path
    -tan(theta) (x cos phi + y sin phi) (Fresnel kernel exp(-jk (X - x)^2 / 2R): completing the square), at a 30 deg
    slant case of the offset Cassegrain.
  * Ruze: random small-correlation maps on the design's own aperture lose the mean gain exp(-delta^2) of Milligan
    Eq. (8-21) with delta^2 from Eqs. (8-22)/(8-23), and the coverage power ratio of a 0.5 m map equals the formula.
  * best fit: a pure tilt map is removed completely (densities back to the unperturbed ones).
  * refocus: a pure main defocus (the paraboloid's focal length changed by df) costs power with the sub fixed and is
    removed by the axial refocus (cassegrain: sub shift; offset Cassegrain: the walk-free axis).
  * actuator: an axisymmetric axial sub move steers nothing (symmetry); aperture_tilt reads a linear phase back
    exactly; the offset Cassegrain's walk-free move steers far less than the across move (its defining property).
Inputs: the two 35 m designs of designs/compare35_newphysics re-built at 5.8 GHz / 0.75 dB (tolerance.trade_design).
The settings used below are inputs only (a least-power setting from search.dense at 20 km / 30 deg, rounded).
"""
import math, os, unittest

import numpy as np

from reflector_design.beamdesign import em, robust, search
from reflector_design.tests.helpers import ROOT
from reflector_design.beamdesign import tolerance as TL

OC = os.path.join(ROOT, "designs/compare35_newphysics/offset_cassegrain")
CASS = os.path.join(ROOT, "designs/compare35_newphysics/cassegrain")
S_OC = (-0.0943, 0.0353)          # (dx, dz) m, input only
S_CASS = (0.0077,)                # dz_sub m, input only
I_2030 = 3                        # trade_design case order: 15/0, 15/30, 20/0, 20/30, 24/0, 24/30


def rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.max(np.abs(a - b)) / np.max(np.abs(b)))


def focal_change(f, df):
    """Normal error (m) of a paraboloid z = r^2/4f re-made with focal length f + df: dz cos(psi/2) (Milligan Eq. 8-23:
    z deviation dz <-> normal deviation dz cos(psi/2), cos(psi/2) = sqrt(f / (f + z)))."""
    def unit(X, Y):
        r2 = X * X + Y * Y
        return (r2 / (4 * (f + df)) - r2 / (4 * f)) * np.sqrt(f / (f + r2 / (4 * f)))
    return unit


@unittest.skipUnless(os.path.isdir(OC) and os.path.isdir(CASS), "35 m compare35 designs not present")
class TradeTolerance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.oc = TL.trade_design(OC)
        cls.cass = TL.trade_design(CASS)

    def test_trade_design_cases_and_inputs(self):
        d = self.oc
        self.assertEqual(d.spec.freq_hz, 5.8e9)
        self.assertAlmostEqual(d.line, 10 ** (0.75 / 10), 12)
        got = sorted((round(c.R), round(math.degrees(c.psi))) for c in d.cases)
        self.assertEqual(got, sorted((r, a) for r in (15000, 20000, 24000) for a in (0, 30)))
        self.assertEqual((round(d.cases[I_2030].R), round(math.degrees(d.cases[I_2030].psi))), (20000, 30))

    # --- zero error and the level-error power ---------------------------------------------------------------
    def test_zero_offset_is_unperturbed(self):
        d, c = self.oc, self.oc.cases[I_2030]
        f = d.field(S_OC, c)
        self.assertEqual(f.shifted(0.0, 0.0).values(c), f.values(c))
        p = TL.pointing_metric(d, [c], [S_OC], mdeg=(0.0,))["cases"][0]
        self.assertEqual(p["p_point_kW"][0.0], p["p_robust_kW"])
        v = d.densities(f, c)
        self.assertEqual(TL.common_power([v], d.frac, d.lo, d.hi, 0.0), search.least_power_w(v, d.frac, d.lo, d.hi))

    def test_common_power_bounds_and_brute_force(self):
        d, c, dl, step = self.oc, self.oc.cases[I_2030], 0.25, 0.002
        v = d.densities(d.field(S_OC, c), c)
        p = TL.common_power([v], d.frac, d.lo, d.hi, dl, step)
        lp = search.least_power_w(v, d.frac, d.lo, d.hi)
        tol = robust.score(v, d.lo, d.hi, d.frac, dl)["p_min_tol_w"]
        self.assertTrue(math.isfinite(tol))
        self.assertGreaterEqual(p, lp * 10 ** (dl / 10) * (1 - 1e-12))
        self.assertLessEqual(p, tol * 10 ** (step / 10) * (1 + 1e-12))
        e = np.linspace(-dl, dl, 501)
        self.assertGreaterEqual(min(d.coverage(v, p * 10 ** (x / 10)) for x in e), d.frac - 1e-12)
        below = p * 10 ** (-2 * step / 10)
        self.assertLess(min(d.coverage(v, below * 10 ** (x / 10)) for x in e), d.frac)

    # --- pointing: beam-frame offset == linear aperture phase ------------------------------------------------
    def test_pointing_offset_equals_linear_phase(self):
        d, c = self.oc, self.oc.cases[I_2030]
        f = d.field(S_OC, c)
        X, Y = np.meshgrid(f.f[0], f.f[1], indexing="ij")
        t = math.tan(math.radians(5e-3))
        for j, (dx, dy) in enumerate(TL.pointing_offsets(c.R, 5.0, 8)):
            ph = 2 * math.pi * j / 8
            a = f.shifted(dx, dy).values(c)
            b = f.with_path(-t * (X * math.cos(ph) + Y * math.sin(ph))).values(c)
            with self.subTest(direction_deg=45 * j):
                self.assertLess(rel(a, b), 1e-8)
        self.assertGreater(rel(f.shifted(dx, dy).values(c), f.values(c)), 1e-3)       # the offset is not a no-op

    # --- Ruze ------------------------------------------------------------------------------------------------
    def test_ruze_limit_small_random_surface(self):
        """Mean |sum A exp(-jk path)|^2 / |sum A|^2 over 20 maps (c = 0.5 m, 1 mm normal rms, no best fit) on the OC's
        own aperture against Milligan Eq. (8-21) exp(-delta^2), delta^2 = (4 pi / lambda)^2 eps0^2 (Eqs. 8-22, 8-23).
        Eq. (8-19)'s correlation term is (1/eta)(2C/D)^2 delta^2 ~ 6e-5 here (zero-mean maps: its n = 1 part is absent
        anyway), so the tolerance is the MC error plus the map interpolation (rms within ~2 %, i.e. 1e-3 in the ratio).
        Then the coverage power ratio of the same kind of map equals the formula ratio within 1 %: the scattered power
        spreads over ~lambda R / c = 2 km, far beyond the wing, so the wing sees the coherent beam scaled by PEL."""
        d, c = self.oc, self.oc.cases[I_2030]
        f = d.field(S_OC, c, TL.surface_grid(d))
        A = np.asarray(f.f[2])
        g0 = abs(A.sum()) ** 2
        rng = np.random.default_rng(11)
        maps = TL.unit_maps(rng, 0.5, d.ad.D, d.H, 20)
        r = np.array([abs(np.sum(A * np.exp(-1j * em.cfg.k * TL.surface_path(d, f, u, 1e-3, tilt=False)))) ** 2 / g0
                      for u in maps])
        ruze = TL.ruze_ratio(d, f, 1e-3)
        se = r.std(ddof=1) / math.sqrt(len(r))
        self.assertLess(abs(r.mean() - 1 / ruze), 3 * se + 2e-3, (r.mean(), 1 / ruze, se))
        self.assertGreater(ruze - 1, 0.03)                                    # a visible loss, not a no-op
        cr = TL.CaseRefocus(d, c, S_OC, TL.surface_grid(d))
        ratios = [cr.ratio(u, 1e-3, "fixed") for u in maps[:3]]
        self.assertLess(abs(np.median(ratios) / ruze - 1), 0.01, (ratios, ruze))

    # --- best fit and refocus --------------------------------------------------------------------------------
    def test_pure_tilt_is_removed(self):
        d, c = self.oc, self.oc.cases[I_2030]
        f = d.field(S_OC, c, TL.surface_grid(d))

        def tilt(X, Y):                       # normal error whose PATH 2 delta cos(psi/2) is a plane (the beam tilt)
            plane = 0.3 * (X - d.H) / (d.ad.D / 2) - 0.2 * Y / (d.ad.D / 2)
            return plane / (2 * np.sqrt(d.geo.f / (d.geo.f + (X * X + Y * Y) / (4 * d.geo.f))))
        v0 = f.values(c)
        self.assertLess(rel(f.with_path(TL.surface_path(d, f, tilt, 1e-3)).values(c), v0), 1e-9)
        self.assertGreater(rel(f.with_path(TL.surface_path(d, f, tilt, 1e-3, tilt=False)).values(c), v0), 1e-2)

    def test_pure_defocus_is_removed_by_axial_refocus(self):
        """Main focal length + df: cassegrain df = 20 mm (f = 12.25 m), OC df = 100 mm (f = 35.5 m: about the same
        aperture defocus, df (D/2)^2 / 4f^2). The fixed sub loses > 15 % / > 4 %; the axial refocus recovers it to
        within 1 % (OC: the offset section also sees a little astigmatism: 2.6 % residual at df = 170 mm; at 100 mm the
        refocused beam is 0.5 % CHEAPER than the error-free refocused one, so the check is two-sided)."""
        for d, s, df, lost in ((self.cass, S_CASS, 0.02, 1.15), (self.oc, S_OC, 0.10, 1.04)):
            c = d.cases[I_2030]
            cr = TL.CaseRefocus(d, c, s, TL.surface_grid(d))
            u = focal_change(d.geo.f, df)
            with self.subTest(antenna=d.spec.antenna):
                self.assertGreater(cr.ratio(u, 1.0, "fixed"), lost)
                self.assertLess(abs(cr.ratio(u, 1.0, "axial") - 1), 0.01)

    # --- actuator ----------------------------------------------------------------------------------------------
    def test_aperture_tilt_reads_a_linear_phase(self):
        d, c = self.oc, self.oc.cases[I_2030]
        f = d.field(S_OC, c)
        X, Y = np.meshgrid(f.f[0], f.f[1], indexing="ij")
        th = 3e-5
        a, b = TL.aperture_tilt(f), TL.aperture_tilt(f.with_path(th * X - 2 * th * Y))
        self.assertLess(abs((b[0] - a[0]) / th - 1), 1e-6)
        self.assertLess(abs((b[1] - a[1]) / (-2 * th) - 1), 1e-6)

    def test_actuator_steer(self):
        cs = self.cass.cases[I_2030]
        r = TL.actuator_metric(self.cass, [cs], [S_CASS])["cases"][0]
        self.assertLess(max(abs(x) for x in r["steer_core_mdeg_per_mm"]["dz_sub"]), 1e-9)     # symmetry
        co = self.oc.cases[I_2030]
        a = TL.actuator_metric(self.oc, [co], [S_OC])
        st = a["cases"][0]["steer_core_mdeg_per_mm"]
        self.assertLess(abs(st["along"][0]), 0.1 * abs(st["across"][0]))                       # walk-free axis
        ap = a["cases"][0]["steer_aper_mdeg_per_mm"]
        for ax in ("dx", "dz", "across"):                                                       # two methods agree
            self.assertLess(abs(ap[ax][0] / st[ax][0] - 1), 0.3, (ax, ap[ax], st[ax]))
        self.assertEqual(a["stroke_mm"], {"dx": 0.0, "dz": 0.0})                                # one setting
