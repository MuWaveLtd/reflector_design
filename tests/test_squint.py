"""CP squint of the offset single reflector: the design's aim (y = R tan(psi_s), Milligan Eq. 8-48, towards +y for
LHCP out from the RHCP horn) must be where the vector PO puts the spot (report/SQUINT_FIX.md)."""
import json, math, os, unittest
import numpy as np
from reflector_design.tests.helpers import ROOT, load_design, requires_design
from reflector_design.beamdesign import po_dual

FOLDER = os.path.join(ROOT, "designs", "v4_phase1_1m_5-25m_200W", "offset")


@requires_design("designs/v4_phase1_1m_5-25m_200W/offset")
class OffsetSquint(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        d = json.load(open(os.path.join(FOLDER, "design.json"), encoding="utf-8"))
        _, cls.geo, cls.fp, _ = load_design("designs/v4_phase1_1m_5-25m_200W/offset")
        cls.feed = staticmethod(po_dual.horn_feed(cls.fp))      # a plain function, not a method
        cls.rows = {r["range_m"]: r for r in d["operating"]}

    def density(self, pol, R, y0, half, n, d=0.0, src="aperture"):
        g = self.geo
        X, Y = np.meshgrid(g.H + np.linspace(-half, half, n), y0 + np.linspace(-half, half, n), indexing="ij")
        pts = np.stack([X.ravel(), Y.ravel(), np.full(X.size, g.z_ap + R)], -1)
        E, H, P, _ = po_dual.single_near_field(g, self.feed, pol, pts, d, source=src, fp=self.fp)
        return (np.real(np.cross(E, np.conj(H))[:, 2]) / (2 * P)).reshape(X.shape), X, Y

    def test_far_field_sign_and_eq_8_48(self):
        """Horn at the focus, R = 3 km: the LHCP-out peak is on +y within 10 % of Eq. 8-48; the other hand mirrors it."""
        R, sq = 3000.0, self.geo.g["squint"]
        peak = {}
        for pol in ("rhcp", "lhcp"):
            ys = np.linspace(-3, 3, 241) * R * math.tan(sq)
            pts = np.stack([np.full_like(ys, self.geo.H), ys, np.full_like(ys, self.geo.z_ap + R)], -1)
            E, H, P, _ = po_dual.single_near_field(self.geo, self.feed, pol, pts, 0.0, source="far")
            peak[pol] = math.atan(ys[int(np.argmax(np.real(np.cross(E, np.conj(H))[:, 2])))] / R)
        self.assertAlmostEqual(peak["rhcp"] / sq, 1.0, delta=0.10)
        self.assertAlmostEqual(peak["lhcp"], -peak["rhcp"], delta=1e-3 * sq)

    def test_design_aim_matches_po_spot(self):
        """Design slides at 5, 15, 25 m (mouth currents, the dish is in the horn's near field): the -3 dB core of the
        LHCP spot lies within 30 mm of the design's aim (rectenna 1 m wide; aiming at -aim instead costs 6-20 points),
        and a window centred on y = 0 sees the core on the +y side."""
        for R in (5.0, 15.0, 25.0):
            r = self.rows[R]
            aim, d = r["nf_y_mm"] / 1e3, r["horn_slide_mm"] / 1e3
            self.assertAlmostEqual(aim, R * math.tan(self.geo.g["squint"]), delta=1e-4)
            for y0, check in ((aim, lambda yc: self.assertLess(abs(yc - aim), 0.03, "R %g: core %+.3f m, aim %+.3f m" % (R, yc, aim))),
                              (0.0, lambda yc: self.assertGreater(yc, 0.0, "R %g: core on -y" % R))):
                S, X, Y = self.density("rhcp", R, y0, 0.6, 25, d)
                w = np.where(S >= 0.5 * S.max(), S, 0.0)
                check(float(np.sum(w * Y) / w.sum()))
