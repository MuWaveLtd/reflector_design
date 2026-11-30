"""Offset fan-beam reflector."""
import unittest


from reflector_design.beamdesign import Spec, design
from reflector_design.tests.helpers import phase1_spec
from reflector_design.beamdesign import em


class FanBeamReflector(unittest.TestCase):
    """Elongated offset reflector (Milligan Sec. 8-20.3) for the long, thin Phase 2 rectenna."""

    def test_phase2_power_below_round_dish_and_above_tau_floor(self):
        base = dict(power_w=1e9, freq_hz=5.79e9, distances_m=[160.0], rectenna_shape="rectangle", rectenna_side_m=1.0,
                    rectenna_height_m=5.0, dish_diameter_m=5.0, sizing_objective="min_power")
        round_ = design(Spec(antenna="offset", horn_search=False, **base), verbose=False)["performance"]["required_source_W"]
        fb = design(Spec(antenna="offset_fanbeam", horn_theta0_deg=[32.0], horn_tapers_db=[14.0], fanbeam_aspects=[3.0, 4.0],
                         **base), verbose=False)
        p = fb["performance"]["required_source_W"]
        self.assertTrue(fb["performance"]["meets_target"])
        self.assertLess(p, 0.8 * round_)
        self.assertGreater(p, fb["tau_check"]["floor_source_W"])
        g = fb["geometry"]
        lam_mm = fb["wavelength_mm"]
        self.assertNotAlmostEqual(fb["operating"][0]["feed_slide_mm"], -2.0 * lam_mm, delta=0.5)  # not stuck at -2 lambda
        self.assertEqual(g["strip_axis"], "y")                             # 1 x 5 m strip along y: long aperture side in x
        self.assertGreater(g["aperture_x"]["mm"], g["aperture_y"]["mm"])

    def test_aperture_power_conservation(self):
        from reflector_design.beamdesign.geometries import offset_fanbeam as fbm
        em.set_frequency(5.79e9)
        spec = phase1_spec(distances_m=[160.0], antenna="offset_fanbeam", rectenna_shape="rectangle",
                    rectenna_side_m=1.0, rectenna_height_m=5.0).validate()
        geo, fp, info = fbm.make(spec, 5.0, (32.0, 14.0, 3.0, 0.0))
        xs, ys, A, h = geo.aperture_field(fp, 0.0, squint=False)
        p_ap = sum(abs(a) ** 2 for r in A for a in r) * h * h
        self.assertTrue(0.7 < p_ap < 1.0)                                  # 14 dB edge taper: most of 1 W, minus spillover
