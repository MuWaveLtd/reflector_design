"""Hooks used by the tolerance studies: a sub with separately moved foci (6-number T: a tilted sub) and a sub surface
error per ray (sub_path), in the GO tracer and the PO code."""
import json, os, unittest
import numpy as np
from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign import designer, em, horn

FOLDER = "designs/v4_phase1_1m_5-25m_200W_dualmode_horn/offset_gregorian"


def _geo():
    d = json.load(open(os.path.join(FOLDER, "design.json"), encoding="utf-8"))
    sp = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(sp.freq_hz)
    horn.use(sp.horn_type, sp.feed_model)
    return designer._build(sp, d["dish_diameter_m"], tuple(d["choice"]))[:2]


@unittest.skipUnless(os.path.isdir(FOLDER), "Phase 1 design not present")
class Hooks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.geo, cls.fp = _geo()

    def test_go_six_number_T_rigid_equals_three(self):
        T = (0.03, 0.0, -0.02)
        a, b = self.geo.aperture_field(T), self.geo.aperture_field(T + T)
        np.testing.assert_allclose(np.asarray(a[2]), np.asarray(b[2]), atol=1e-12)

    def test_go_zero_sub_path_is_identity(self):
        T = (0.03, 0.0, -0.02)
        a = self.geo.aperture_field(T)
        b = self.geo.aperture_field(T, sub_path=lambda X, c: np.zeros(X.shape[:-1]))
        np.testing.assert_allclose(np.asarray(a[2]), np.asarray(b[2]), atol=1e-12)

    def test_go_sub_path_constant_is_a_phase(self):
        """A uniform extra path delta changes every ray's phase by k delta, nothing else."""
        T, dl = (0.0, 0.0, 0.0), 0.004
        a = np.asarray(self.geo.aperture_field(T)[2])
        b = np.asarray(self.geo.aperture_field(T, sub_path=lambda X, c: np.full(X.shape[:-1], dl))[2])
        np.testing.assert_allclose(b, a * np.exp(-1j * em.cfg.k * dl), atol=1e-12)

    def test_po_six_number_T_rigid_equals_three(self):
        T = (0.03, 0.0, -0.02)
        pts = np.array([[self.geo.H, 0.0, self.geo.z_ap + 10.0], [self.geo.H + 0.3, 0.2, self.geo.z_ap + 10.0]])
        feed = po_dual.horn_feed(self.fp)
        a = po_dual.near_field(self.geo, feed, "lhcp", pts, T, source="aperture", fp=self.fp)[0]
        b = po_dual.near_field(self.geo, feed, "lhcp", pts, T + T, source="aperture", fp=self.fp)[0]
        np.testing.assert_allclose(a, b, rtol=1e-12, atol=1e-15)
