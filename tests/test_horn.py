"""Horn feed models: Milligan tables, horn search, dual-mode (Potter) horn, Balanis benchmarks."""
import math, unittest

import pytest

from reflector_design.beamdesign import horn
from reflector_design.beamdesign.geometries.common import axisym_rays, aperture_efficiency
from reflector_design.beamdesign import Spec, design, em


class HornValidation(unittest.TestCase):
    """Milligan Table 7-4: 10-dB k-space values (2 pi a / lambda) sin(theta)."""
    def test_table_7_4(self):
        em.set_frequency(5.79e9)
        horn.use_physics("legacy")                       # Table 7-4 is defined with the quadratic aperture phase S
        self.addCleanup(horn.use_physics, "full")
        lam, k = em.cfg.lam, em.cfg.k
        a = 3 * lam
        th = [i * 0.05 for i in range(900)]
        for S, (kE, kH) in {0.0: (2.7314, 3.5189), 0.24: (3.0024, 3.6115)}.items():
            E, H = horn.principal_patterns(a, S, th, nr=160, obliquity=False)
            def cross(p):
                p0 = abs(p[0]); prev = (th[0], 0.0)
                for t, v in zip(th[1:], p[1:]):
                    lv = 20 * math.log10(abs(v) / p0)
                    if lv <= -10:
                        return prev[0] + (-10 - prev[1]) * (t - prev[0]) / (lv - prev[1])
                    prev = (t, lv)
            self.assertAlmostEqual(k * a * math.sin(math.radians(cross(E))), kE, places=2)
            self.assertAlmostEqual(k * a * math.sin(math.radians(cross(H))), kH, places=2)

    def test_waveguide_single_mode(self):
        for f in (2.45e9, 5.79e9, 10e9):
            em.set_frequency(f)
            wg = horn.circular_waveguide()
            self.assertLess(wg["fc_te11_hz"], f)
            self.assertGreater(wg["fc_tm01_hz"], f * 1.08)


    def test_practical_phase_centre_table_7_5(self):
        """Sec. 8-4 practical phase centre over the 10-dB cone vs Table 7-5 (different definitions,
        agree to within 20%; the LSQ fit, not used for placement, agrees to ~7%)."""
        em.set_frequency(5.79e9)
        for S, (tE, tH) in ((0.12, (0.109, 0.042)), (0.20, (0.305, 0.117))):
            a = horn.horn_for_taper(25.0, -10.0, S)
            f = horn.FeedPattern(a, S)
            R = a ** 2 / (2 * em.cfg.lam * S)
            pe, _ = horn.practical_phase_center(f.th, f.E, 25.0)
            ph, _ = horn.practical_phase_center(f.th, f.H, 25.0)
            self.assertAlmostEqual(pe / R / tE, 1.0, delta=0.2)
            self.assertAlmostEqual(ph / R / tH, 1.0, delta=0.2)


class HornSearch(unittest.TestCase):
    """Per-design horn optimisation: the fixed horn (32 deg / 18 dB / S 0.12) is in the stage-1 grid, so the
    search can only match or beat it; size limits are enforced; the chosen horn is reported."""

    def _spec(self, **kw):
        base = dict(power_w=200, freq_hz=5.79e9, distances_m=[10.0, 20.0], antenna="offset", dish_diameter_m=0.8)
        base.update(kw)
        return Spec(**base)

    def test_taper_solver_finds_smallest_aperture(self):
        # with phase error the level at theta0 is not monotonic in the aperture: the solver must return the first
        # (smallest) aperture that reaches the taper, not a later root (this case used to give 6.8 lambda)
        em.set_frequency(5.79e9)
        lam = em.cfg.lam
        a = horn.horn_for_taper(16.0, -22.0, 0.12)
        self.assertLess(2 * a / lam, 5.2)
        for f in (0.5, 0.7, 0.9, 0.98):                       # every smaller aperture is above the taper level
            E, H = horn.principal_patterns(f * a, 0.12, [0.0, 16.0], nr=60)
            co = [(e + h) / 2 for e, h in zip(E, H)]
            self.assertGreater(20 * math.log10(abs(co[1]) / abs(co[0])), -22.0)

    def test_stage1_uses_reference_flare(self):
        from reflector_design.beamdesign.designer import horn_stage1
        em.set_frequency(5.79e9)
        sp = self._spec(horn_S=[0.08, 0.12, 0.16, 0.2, 0.3, 0.4]).validate()
        self.assertTrue(all(abs(c[2] - 0.12) < 1e-12 for c in horn_stage1(sp, 0.8)))

    def test_search_never_worse_than_fixed_horn(self):
        fixed = design(self._spec(horn_search=False), verbose=False)
        found = design(self._spec(), verbose=False)
        self.assertGreaterEqual(found["performance"]["mean_inband_pct"], fixed["performance"]["mean_inband_pct"] - 1e-9)
        chosen = [h for h in found["horn_search"] if h["chosen"]]
        self.assertEqual(len(chosen), 1)
        self.assertEqual([chosen[0]["theta0_deg"], chosen[0]["taper_dB"], chosen[0]["S"]], list(found["choice"]))
        self.assertTrue(any(h["theta0_deg"] == 32.0 and h["taper_dB"] == 18.0 and h["S"] == 0.12 for h in found["horn_search"]))

    def test_size_limits(self):
        lam = 2.99792458e8 / 5.79e9
        d = design(self._spec(max_horn_aperture_m=1.8 * lam), verbose=False)
        self.assertTrue(all(h["aperture_diameter_mm"] <= 1.8 * lam * 1e3 + 1e-6 for h in d["horn_search"]))
        with self.assertRaises(RuntimeError):
            design(self._spec(max_horn_aperture_m=0.3 * lam), verbose=False)       # no horn fits


@pytest.mark.slow
class DualModeHorn(unittest.TestCase):
    """Potter TE11 + TM11 horn (Milligan Sec. 7-9)."""

    def setUp(self):
        em.set_frequency(5.79e9)

    def test_tm11_leaves_h_plane_alone(self):
        a = 2 * em.cfg.lam
        # exact without aperture phase error (with S > 0 the TM11 H-plane cancellation is only approximate)
        E0, H0 = horn.principal_patterns(a, 0.0, [0, 10, 20, 30], alpha=0.0)
        E1, H1 = horn.principal_patterns(a, 0.0, [0, 10, 20, 30], alpha=0.5)
        for p, q in zip(H0, H1):
            self.assertAlmostEqual(abs(q) / abs(p), 1.0, delta=2e-3)
        self.assertNotAlmostEqual(abs(E1[2]) / abs(E1[0]), abs(E0[2]) / abs(E0[0]), places=2)

    def test_equalised_patterns_cut_cross_pol(self):
        c = horn.horn_geometry(horn.feed(32.0, 22.0, 0.08, "conical"))
        d = horn.horn_geometry(horn.feed(32.0, 22.0, 0.08, "dual_mode"))
        self.assertLess(d["cross_pol_loss_db"], 0.05)
        self.assertGreater(c["cross_pol_loss_db"], 0.25)
        self.assertTrue(0.08 < d["dual_mode"]["tm11_power_fraction"] < 0.2)    # Potter horns: roughly 10-20 % TM11
        fp = horn.feed(32.0, 22.0, 0.08, "dual_mode")
        lvl = lambda P, t: 20 * math.log10(abs(P[int(t / fp.dth)]) / abs(P[0]))
        self.assertAlmostEqual(lvl(fp.E, 20.0), lvl(fp.H, 20.0), delta=1.0)    # equal E/H patterns in the cone
        self.assertAlmostEqual(horn.potter_alpha(), 0.7847, places=3)


class DualModeStep(unittest.TestCase):
    """Dual-mode horn geometry: the step ratio r1/rs gives the target TM11 level; impossible horns are rejected."""

    def test_step_sets_target_alpha(self):
        em.set_frequency(5.79e9)
        horn.use_physics("legacy")          # the first-order step model (the full-physics step: tests/test_horn_mm.py)
        self.addCleanup(horn.use_physics, "full")
        fp = horn.feed(32.0, 22.0, 0.08, "dual_mode")
        dm = horn.horn_geometry(fp)["dual_mode"]
        k = em.cfg.k
        self.assertAlmostEqual(dm["tm11_amplitude_from_step"], dm["tm11_te11_amplitude"], delta=0.02)
        self.assertTrue(horn.X11 / k < dm["pre_step_radius"] < horn.X11_TM / k < dm["step_radius"] < 5.3314 / k)
        self.assertGreater(fp.a, dm["step_radius"])                        # the flare starts at the step
        self.assertTrue(0.1 < dm["tm11_power_fraction"] < 0.2)

    def test_impossible_horn_rejected(self):
        em.set_frequency(5.79e9)
        with self.assertRaises(ValueError):
            horn.feed(60.0, 3.0, 0.12, "dual_mode")


class BalanisBenchmarks(unittest.TestCase):
    """Cross-check against Balanis, Antenna Theory 3e (expected values from his equations/tables, and
    Milligan Table 7-4 for the horn loss figure). Full set: validation/balanis_benchmarks.py."""

    def setUp(self):
        em.set_frequency(5.79e9)

    def test_horn_loss_figure_milligan_7_4(self):
        lam = em.cfg.lam
        a = 5 * lam
        for S, gf in ((0.0, 0.77), (0.12, 0.96), (0.24, 1.54), (0.36, 2.53)):
            loss = 20 * math.log10(2 * math.pi * a / lam) - horn.FeedPattern(a, S, dth=0.1).gain_dbic()
            self.assertAlmostEqual(loss, gf, delta=0.06, msg="S = %g" % S)

    def test_te11_aperture_table_12_2(self):
        lam = em.cfg.lam
        a = 5 * lam
        th = [i * 0.02 for i in range(601)]
        E, H = horn.principal_patterns(a, 0.0, th, nr=200)

        def hpbw(pat):
            p0 = abs(pat[0]) ** 2
            i = next(k for k in range(len(th)) if abs(pat[k]) ** 2 < 0.5 * p0)
            u, v = abs(pat[i - 1]) ** 2 / p0, abs(pat[i]) ** 2 / p0
            return 2 * (th[i - 1] + (u - 0.5) / (u - v) * (th[i] - th[i - 1]))
        self.assertAlmostEqual(hpbw(E) / (29.2 / 5), 1.0, delta=0.015)      # 29.2 / (a/lambda) deg
        self.assertAlmostEqual(hpbw(H) / (37.0 / 5), 1.0, delta=0.015)      # 37.0 / (a/lambda) deg

    def test_paraboloid_cos_n_efficiency_15_59_and_example_15_3(self):
        class CosFeed:
            def __init__(self, n):
                self.n = n

            def co_pow(self, t):                       # Gf / 2 with Gf = 2(n+1) cos^n (Eqs. 15-56, 15-58)
                return (self.n + 1) * math.cos(t) ** self.n if t < math.pi / 2 else 0.0

        def eps(n, t0):
            trace = lambda th: (2 * math.tan(th / 2), 2.0) if th <= t0 else None
            return aperture_efficiency(axisym_rays(trace, CosFeed(n), t0, 0.0, nray=3000), 4 * math.tan(t0 / 2))
        h = math.radians(53.13) / 2
        e2 = 24 * (math.sin(h) ** 2 + math.log(math.cos(h))) ** 2 / math.tan(h) ** 2            # (15-59a)
        e4 = 40 * (math.sin(h) ** 4 + math.log(math.cos(h))) ** 2 / math.tan(h) ** 2            # (15-59b)
        self.assertAlmostEqual(eps(2, 2 * h), e2, delta=0.002)
        self.assertAlmostEqual(eps(2, 2 * h), 0.75, delta=0.002)                                    # Example 15.3
        self.assertAlmostEqual(eps(4, 2 * h), e4, delta=0.002)
