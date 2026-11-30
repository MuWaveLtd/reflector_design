"""Ground reflection (two-ray multipath) model."""
import math, unittest

import pytest

from reflector_design.beamdesign import Spec
from reflector_design.tests.helpers import designed

from reflector_design.beamdesign import em


@pytest.mark.slow
class GroundReflection(unittest.TestCase):
    """Two-ray image model (Milligan Sec. 1-18) and rectenna polarisation."""

    def setUp(self):
        em.set_frequency(5.79e9)

    def test_reflection_coefficients(self):
        from reflector_design.beamdesign.nearfield import reflection_coefficients
        rh, rv = reflection_coefficients(1e-6, 15.0, 0.005)
        self.assertAlmostEqual(rh.real, -1.0, places=4)
        self.assertAlmostEqual(rv.real, -1.0, places=4)
        rh, rv = reflection_coefficients(math.pi / 2, 4.0, 0.0)          # normal incidence: (1 - n) / (1 + n)
        self.assertAlmostEqual(rh.real, -1.0 / 3.0, places=9)
        self.assertAlmostEqual(abs(rv), 1.0 / 3.0, places=9)

    def test_image_matches_exact_two_ray(self):
        from reflector_design.beamdesign import nearfield as nf
        k, lam = em.cfg.k, em.cfg.lam
        h = 0.05 * lam
        xs = [-h, 0.0, h]
        A = [[1 + 0j] * 3 for _ in range(3)]                             # point-like source
        for hT, hR, R in ((3.0, 3.0, 160.0), (2.0, 5.0, 160.0), (1.0, 1.5, 10.0), (1.5, 1.5, 5.0)):
            mp = dict(hT=hT, hR=hR, eps_r=15.0, sigma=0.005, axis="x")
            vs = [-0.5, -0.2, 0.0, 0.3, 0.5]
            d = nf.fresnel_points_c(xs, xs, A, h, R, vs, [0.0] * 5)
            coords, fac, hts = nf.image_points(vs, R, mp, 0.0)
            im = [a * f for a, f in zip(nf.fresnel_points_c(xs, xs, A, h, R, coords, [0.0] * 5), fac)]
            th = math.asin((hR - hT) / R)                 # R = slant range to the rectenna centre (beam aimed at it)
            for v, dd, ii, hp in zip(vs, d, im, hts):
                X = R * math.cos(th) - v * math.sin(th)      # the point on the tilted beam plane
                self.assertAlmostEqual(hp, hT + R * math.sin(th) + v * math.cos(th), places=9)
                Ld, Li = math.hypot(X, hp - hT), math.hypot(X, hp + hT)
                exact = (Ld / Li) * complex(math.cos(k * (Li - Ld)), -math.sin(k * (Li - Ld)))
                self.assertLess(abs((ii / dd) / exact - 1), 0.02, msg="hT %g hR %g R %g" % (hT, hR, R))

    def test_low_mounts_spoil_phase2_coverage(self):
        base = dict(power_w=1e9, freq_hz=5.79e9, distances_m=[160.0], antenna="offset", rectenna_shape="rectangle",
                    rectenna_side_m=1.0, rectenna_height_m=5.0, dish_diameter_m=5.0, horn_search=False,
                    sizing_objective="min_power")
        free = designed(**base)["operating"][0]["inband_pct"]
        low = designed(multipath=True, tx_height_m=3.0, rectenna_centre_height_m=3.0, **base)
        high = designed(multipath=True, tx_height_m=8.0, rectenna_centre_height_m=8.0, **base)
        self.assertGreaterEqual(free, 90.0)
        self.assertLess(low["operating"][0]["inband_pct"], free - 5)     # fringes from the ground reflection
        self.assertGreaterEqual(high["operating"][0]["inband_pct"], free - 1)
        self.assertTrue(any("ground reflection at 160 m" in w for w in low["warnings"]))

    def test_linear_rectenna_needs_twice_the_power(self):
        base = dict(power_w=1e9, freq_hz=5.79e9, distances_m=[10.0], antenna="offset", dish_diameter_m=0.8,
                    horn_search=False, sizing_objective="min_power")
        p_inc = designed(**base)["performance"]["required_source_W"]
        p_lin = designed(rectenna_polarization="linear_h", **base)["performance"]["required_source_W"]
        self.assertAlmostEqual(p_lin / p_inc, 2.0, delta=0.02)

    def test_linear_rectenna_with_multipath(self):
        # tall mounts: the reflection is weak, so a linear rectenna needs about twice the CP rectenna's power
        base = dict(power_w=1e9, freq_hz=5.79e9, distances_m=[160.0], antenna="offset", rectenna_shape="rectangle",
                    rectenna_side_m=1.0, rectenna_height_m=5.0, dish_diameter_m=5.0, horn_search=False,
                    sizing_objective="min_power", multipath=True, tx_height_m=8.0, rectenna_centre_height_m=8.0)
        cp = designed(rectenna_polarization="cp", **base)["performance"]
        lin = designed(rectenna_polarization="linear_h", **base)["performance"]
        self.assertTrue(cp["meets_target"] and lin["meets_target"])
        self.assertAlmostEqual(lin["required_source_W"] / cp["required_source_W"], 2.0, delta=0.15)

    def test_validation(self):
        kw = dict(power_w=200, freq_hz=5.79e9, distances_m=[10.0], antenna="offset", multipath=True)
        with self.assertRaises(ValueError):
            Spec(rectenna_centre_height_m=0.4, **kw).validate()           # rectenna below ground
        with self.assertRaises(ValueError):
            Spec(rectenna_polarization="elliptic", power_w=200, freq_hz=5.79e9, distances_m=[10.0], antenna="offset").validate()
