"""Goubau-Schwering beam-collection ceiling."""
import math, unittest


from reflector_design.tests.helpers import phase1_spec
from reflector_design.beamdesign import Spec, design


class TauCeiling(unittest.TestCase):
    """Goubau-Schwering beam-collection ceiling (beamdesign/tau.py) and the transmitter site elevation."""

    def test_limits(self):
        from reflector_design.beamdesign.tau import tau_eta
        lam = 0.05
        tau, eta = tau_eta(1.0, 1.0, lam, 1e4)                  # tau << 1: Friis with the uniform-aperture gain
        self.assertAlmostEqual(eta / (1.0 / (lam * 1e4) ** 2), 1.0, delta=1e-3)
        self.assertGreater(tau_eta(10.0, 10.0, lam, 10.0)[1], 0.999)   # tau >> 1: everything can be collected

    def test_floor_by_hand(self):
        from reflector_design.beamdesign.tau import tau_check
        spec = phase1_spec(distances_m=[25.0], antenna="offset").validate()
        t = tau_check(spec, 0.85)
        lam = 2.99792458e8 / 5.79e9
        tau = math.sqrt(math.pi * 0.85 ** 2 / 4 * 1.0) / (lam * 25.0)
        floor = 0.9 * 25.0 * 1.0 / (1 - math.exp(-tau * tau)) * 10 ** (0.94 / 10)
        self.assertAlmostEqual(t["floor_source_W"] / floor, 1.0, delta=1e-3)

    def test_site_elevation_and_slant_floor(self):
        from reflector_design.beamdesign.tau import tau_check
        kw = dict(power_w=1e9, freq_hz=5.79e9, distances_m=[], antenna="offset", geometry="slant", ground_offsets_m=[2000.0],
                  rectenna_shape="rectangle", rectenna_side_m=1.0, rectenna_height_m=25.5)
        a = Spec(altitudes_m=[16764.0], site_altitude_m=1300.0, **kw).validate()
        b = Spec(altitudes_m=[15464.0], **kw).validate()
        ca, cb = a.cases()[0], b.cases()[0]
        self.assertAlmostEqual(ca.R, math.hypot(15464.0, 2000.0), places=6)
        self.assertAlmostEqual(ca.R, cb.R, places=6)
        self.assertAlmostEqual(ca.psi, cb.psi, places=12)
        self.assertEqual(ca.altitude, 16764.0)
        self.assertAlmostEqual(tau_check(a, 30.0)["floor_source_W"], tau_check(b, 30.0)["floor_source_W"], places=6)
        with self.assertRaises(ValueError):
            Spec(altitudes_m=[1000.0], site_altitude_m=1300.0, **kw).validate()

    def test_design_carries_check(self):
        d = design(phase1_spec(distances_m=[10, 20], antenna="offset", dish_diameter_m=0.8,
                        horn_search=False), verbose=False)
        tc = d["tau_check"]
        self.assertGreater(tc["floor_source_W"], 0)
        self.assertGreaterEqual(tc["design_over_floor"], 1.0)        # no design beats the ceiling
        self.assertIn("tau", d["operating"][0])
