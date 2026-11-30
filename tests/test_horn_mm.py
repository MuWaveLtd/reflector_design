"""Mode-matching horn solver (beamdesign.horn_mm) and the upgraded horn physics in beamdesign.horn."""
import math
import unittest

import numpy as np
import pytest

from reflector_design.beamdesign import horn_mm
from reflector_design.beamdesign import em, horn

F = 10e9
LAM = horn_mm.C0 / F


def wade_2lam(fac=1.0):
    """Wade 2006 nominal 2-lambda dual-mode horn: 1.016 lambda guide, step to 1.3 lambda, 3.1 lambda flare."""
    a = 1.0 * LAM
    return [(0, 0.508 * LAM), (0.5 * LAM, 0.508 * LAM), (0.5 * LAM, 0.65 * LAM), (0.5 * LAM + 3.1 * fac * LAM, a)]


class ModeMatching(unittest.TestCase):
    def test_power_conservation(self):
        """PEC horn: reflected + transmitted power = input, through steps, evanescent modes and a flare."""
        prof = wade_2lam()
        r = horn_mm.solve(prof, F, n_evan=8, thetas=[0.0])
        k = 2 * math.pi * F / horn_mm.C0
        m_in = horn_mm.Modes(prof[0][1], k, k + 8 * math.pi / prof[-1][1])
        p_out = float(np.sum(np.abs(r.amp) ** 2 * np.real(r.modes.y) * r.modes.prop)) / float(np.real(m_in.y[0]))
        self.assertAlmostEqual(r.refl_power + p_out, 1.0, delta=1e-6)

    @pytest.mark.slow
    def test_convergence(self):
        """Directivity and TM11/TE11 converge with the mode count and the staircase step."""
        coarse = horn_mm.solve(wade_2lam(), F, n_evan=6, dz=LAM / 30)
        fine = horn_mm.solve(wade_2lam(), F, n_evan=12, dz=LAM / 60)
        self.assertLess(abs(coarse.directivity_ap_dbi() - fine.directivity_ap_dbi()), 0.03)
        self.assertLess(abs(abs(coarse.tm11_te11()) - abs(fine.tm11_te11())), 0.005)

    def test_te11_aperture_efficiency(self):
        """A large uniform-phase TE11 aperture has efficiency 0.8366 (Balanis Table 12.2: 0.836 (2 pi a / lambda)^2)."""
        a = 12 * LAM
        r = horn_mm.aperture_field_pattern(a, F, {("TE", 1): 1.0}, thetas=[0.0])
        eff = 10 ** (r.directivity_ap_dbi() / 10) / (2 * math.pi * a / LAM) ** 2
        self.assertAlmostEqual(eff, 0.8366, delta=0.003)

    def test_wade_equal_beams(self):
        """Wade's nominal flare gives equal E- and H-plane beams and his HFSS gain (14.3 dBi) - nothing fitted."""
        s = horn_mm.solve(wade_2lam(), F, n_evan=8).summary()
        self.assertLess(abs(s["bw10_E"] - s["bw10_H"]), 3.0)
        self.assertAlmostEqual(s["directivity_ap_dbi"], 14.3, delta=0.5)
        # 20 % shorter flare: the TM11 phase moves and the beams separate
        s2 = horn_mm.solve(wade_2lam(0.8), F, n_evan=8).summary()
        self.assertGreater(abs(s2["bw10_E"] - s2["bw10_H"]), abs(s["bw10_E"] - s["bw10_H"]))

    def test_reitzig_step_ratio(self):
        """Reitzig 1968: the measured equal-beam step b/a = 0.77 (a = 24 mm, 8.2 GHz) needs TM11/TE11 = 0.38."""
        f, a = 8.2e9, 24e-3
        lam = horn_mm.C0 / f
        r = horn_mm.solve([(0, 0.77 * a), (0.5 * lam, 0.77 * a), (0.5 * lam, a), (1.5 * lam, a)], f, n_evan=8, thetas=[0.0])
        self.assertAlmostEqual(abs(r.tm11_te11()), 0.38, delta=0.02)


class HornPhysics(unittest.TestCase):
    def setUp(self):
        em.set_frequency(5.79e9)
        self.addCleanup(horn.use_physics, "full")

    def test_te11_pattern_matches_mode_matching_radiation(self):
        """Upgraded analytic TE11 pattern (per-mode obliquity) = horn_mm radiation of the same aperture."""
        lam = em.cfg.lam
        a = 1.5 * lam
        th = list(np.arange(0, 60.01, 1.0))
        E, H = horn.principal_patterns(a, 0.0, th, nr=200)
        r = horn_mm.aperture_field_pattern(a, em.cfg.freq, {("TE", 1): 1.0}, thetas=th)
        for p, q in ((E, r.E), (H, r.H)):
            p, q = np.abs(p) / abs(p[0]), np.abs(q) / abs(q[0])
            self.assertLess(np.max(np.abs(20 * np.log10(p / q))), 0.1)

    def test_phase_centre_cap_removed(self):
        """A long-flare 4-lambda horn has its phase centre about 7 lambda inside (mode matching agrees, step-1 map):
        full physics finds it, legacy clamps at 3 lambda."""
        lam = em.cfg.lam
        a, S = 4 * lam, 0.2
        horn.use_physics("legacy")
        leg = horn.FeedPattern(a, S, theta0_deg=6.0).pc / lam
        horn.use_physics("full")
        new = horn.FeedPattern(a, S, theta0_deg=6.0).pc / lam
        self.assertAlmostEqual(leg, 3.0, delta=0.01)
        self.assertGreater(new, 5.0)

    def test_legacy_switch_and_cache(self):
        """The physics mode is part of the feed cache key; the two modes give different spherical-phase patterns."""
        horn.use_physics("legacy")
        a = horn.feed(22.0, 18.0, 0.2, "conical")
        horn.use_physics("full")
        b = horn.feed(22.0, 18.0, 0.2, "conical")
        self.assertIsNot(a, b)
        self.assertNotEqual(a.E, b.E)
        with self.assertRaises(ValueError):
            horn.use_physics("other")

    @pytest.mark.slow
    def test_dual_mode_step_mode_matched(self):
        """Full physics: r1 and Lp are set by mode matching so the aperture TM11/TE11 equals the analytic target
        (cylindrical-mode basis), and the resulting horn meets AR < 3 dB within +-30 deg (co-pol above -20 dB)."""
        import cmath
        fp = horn.feed(32.0, 20.0, 0.08, "dual_mode")
        hg = horn.horn_geometry(fp)
        dm = hg["dual_mode"]
        target = horn.cyl_from_alpha(fp.a, fp.S, fp.alpha)
        self.assertAlmostEqual(dm["tm11_amplitude_from_step"] / abs(target), 1.0, delta=0.02)
        self.assertLess(abs(dm["tm11_phase_at_aperture_deg"] - math.degrees(cmath.phase(target))), 1.5)
        chk = horn.mm_check(fp, hg)
        self.assertLess(chk["mode_matching"]["ar_max_30_above_m20db"], 3.0)
        self.assertLess(chk["s11_db"], -25)

    @pytest.mark.slow
    def test_basis_projection(self):
        """A spherical TE11 wavefront has TM11 content in the cylindrical basis: the analytic projection matches
        mode matching on a plain cone, and cyl_from_alpha / alpha_from_cyl are inverses."""
        lam = em.cfg.lam
        a, S = 2 * lam, 0.12
        R = a * a / (2 * lam * S)
        r_in = 0.55 * lam
        res = horn_mm.solve([(0, r_in), (0.5 * lam, r_in), (0.5 * lam + (a - r_in) / math.tan(math.asin(a / R)), a)],
                            em.cfg.freq, n_evan=8, thetas=[0.0])
        self.assertAlmostEqual(abs(horn.cyl_from_alpha(a, S, 0.0)), abs(res.tm11_te11()), delta=0.03)
        z = horn.cyl_from_alpha(a, S, 0.4 + 0.1j)
        self.assertAlmostEqual(horn.alpha_from_cyl(a, S, z), 0.4 + 0.1j, delta=1e-9)

    @pytest.mark.slow
    def test_from_mm_and_check(self):
        """FeedPattern.from_mm reproduces the solver's gain; mm_check of a design horn agrees with the model."""
        fp = horn.feed(22.0, 18.0, 0.12, "conical")
        c = horn.mm_check(fp)
        self.assertLess(abs(c["delta"]["gain_dbic"]), 0.2)
        self.assertLess(abs(c["delta"]["bw10_co"]), 1.5)
        self.assertLess(abs(c["delta"]["phase_centre_lam"]), 0.3)
        self.assertLess(c["s11_db"], -20)
