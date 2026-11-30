"""Textbook loss formulas (Milligan ch. 8), ring-focus table and front-to-back ratio."""
import math, unittest


from reflector_design.beamdesign import em, losses
from reflector_design.beamdesign.geometries.ring_focus import RingFocus
from reflector_design.beamdesign.geometries.common import axisym_rays
from reflector_design.beamdesign import struts


class TextbookLosses(unittest.TestCase):
    def setUp(self):
        em.set_frequency(5.79e9)

    def test_table_8_4_points(self):
        lam = em.cfg.lam
        self.assertAlmostEqual(losses.diffraction_loss_db(10 * lam, 1.0, 10), 0.58, places=6)
        self.assertAlmostEqual(losses.diffraction_loss_db(6 * lam, 0.75, 15), 0.53, places=6)
        self.assertAlmostEqual(losses.diffraction_loss_db(100 * lam, 3.0, 10), 0.22, places=6)
        self.assertAlmostEqual(losses.diffraction_loss_db(6 * lam, 1.0, 18), 0.66, places=6)   # taper clamped
        d = losses.diffraction_loss(4 * lam, 1.0, 12)
        self.assertTrue(d["extrapolated"])
        self.assertGreater(d["loss_db"], losses.diffraction_loss_db(6 * lam, 1.0, 12))
        self.assertTrue(losses.diffraction_loss(6 * lam, 1.0, 12, "Gregorian")["upper_bound"])

    def test_table_8_6_8_7(self):
        self.assertAlmostEqual(losses.surface_scale_factor(2.0, 0.35), 0.830, places=6)
        self.assertAlmostEqual(losses.surface_scale_factor(1.0, 0.25, normal=True), 0.693, places=6)
        self.assertAlmostEqual(losses.surface_scale_factor(1.0, 0.40), 1.0, places=6)

    def test_eq_8_31_example(self):
        """Sec. 8-9 example: f/D = 0.4, feed gain N+1 = 7.98 -> |Gamma| = 1.59 lambda/D."""
        D = 50 * em.cfg.lam
        f = 0.4 * D
        g = losses.stationary_point_reflection(7.98, f, -2 * f, -2 * f)
        self.assertAlmostEqual(g * D / em.cfg.lam, 1.59, delta=0.01)

    def test_kildal_book_example(self):
        """Sec. 8-13 example (D 10 m, 3.9 GHz, theta0 18.9, f/D 0.3, 10 dB): the book's
        GO and optimum sub diameters are 0.894 m and ~1.15 m. Kildal's formula is a first estimate of the GO value (it gives
        0.859 m, 4 % below), so it is asserted against 0.894 m within 0.05 m; it is not expected to reach the 1.15 m optimum."""
        em.set_frequency(3.9e9)
        k = losses.kildal_optimum(10.0, math.radians(18.9), 2 * math.atan(1 / 1.2), 0.1)
        self.assertAlmostEqual(k["d"], 0.894, delta=0.05)
        self.assertTrue(0.8 < k["eta_block_diff"] < 0.95)

    def test_strut_ifr_limits(self):
        e, h = struts.ifr_round(0.4)              # 15 lambda across: shadow
        self.assertAlmostEqual(abs(e), 1.0, places=6)
        e, h = struts.ifr_round(0.1 * em.cfg.lam)  # thin strut: TM above 1, TE well below
        self.assertGreater(e.real, 1.0)
        self.assertLess(abs(h), 0.7)


class RingFocusTable810(unittest.TestCase):
    """Milligan Table 8-10 (f/D 0.27, feff/D 1.2, Ds 0.2D): ATL for a cos^N(theta/2) feed."""
    def test_atl(self):
        em.set_frequency(5.79e9)
        th0 = math.radians(23.54)
        geo = RingFocus(1.0, 0.27, 23.54, 0.2)

        class Feed:
            def __init__(s, taper):
                s.N = math.log(10 ** (-taper / 10)) / math.log(math.cos(th0 / 2))
            def co_pow(s, t):
                return math.cos(t / 2) ** s.N
        for taper, atl_book in ((10, 0.476), (18, 0.472)):
            rays = sorted((r, abs(w)) for r, w in axisym_rays(lambda th: geo.trace(th), Feed(taper), th0 * 1.02, 0.0,
                                                               nray=600, mapping_sign=0))
            num = den = 0.0
            for i in range(1, len(rays) - 1):
                r, dr = rays[i][0], (rays[i + 1][0] - rays[i - 1][0]) / 2
                A = rays[i][1] / (r * dr)
                num += A * r * dr; den += A * A * r * dr
            atl = -10 * math.log10(2 * num ** 2 / (0.25 * den))
            self.assertAlmostEqual(atl, atl_book, delta=0.05)


class FrontToBack(unittest.TestCase):
    def test_milligan_example(self):
        # Milligan Sec. 8-10 example: f/D 0.34, 40 dB gain, 10 dB edge taper feed of 8.1 dB gain -> F/B = 43.8 dB
        from reflector_design.beamdesign.designer import front_to_back
        theta0 = math.degrees(2 * math.atan(1 / (4 * 0.34)))
        r = front_to_back(40.0, 10.0, theta0, 8.1, 100.0, D=2.0)
        self.assertAlmostEqual(r["front_to_back_dB"], 43.8, delta=0.05)
        self.assertAlmostEqual(r["K_dB"], 1.9, delta=0.05)
