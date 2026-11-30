"""Checks on the validation scripts themselves, each aimed at a bug class that has happened:
  * Pereira link: horn placed at the paper's position (not at the focus); a sweep moves only the Tx horn while the
    Rx stays at its nominal pose (a mirrored displaced field doubled every sweep error); pinned link values
  * feed_model = mode_matching: horn.feed returns the mode-matching pattern of the same physical horn, kept apart
    from the analytic one in the cache (replaces writing into horn._CACHE from the scripts)
  * PO subreflector diffraction: pinned P1 value, physical bounds
  * ALMA near-field holography (Baars et al. 2007): the feed shift that focuses a 12 m dish on a tower at 315 m
  * SMA near-field holography (memos 85-147): the subreflector shift that focuses a 6 m Cassegrain at 250 m, with
    the package's own Cassegrain geometry (CassGeom)
"""
import json, math, os, unittest

import numpy as np
from reflector_design.beamdesign import em
from reflector_design.tests.helpers import ROOT
from reflector_design.beamdesign import horn


class PereiraLink(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from reflector_design.validation import pereira_link as p
        cls.p = p
        cls.ref = json.load(open(os.path.join(ROOT, "validation", "pereira", "pereira_link.json")))

    def test_horn_at_paper_position(self):
        p = self.p
        fp = p.feed(5.8e9)
        mouth, ax, e0 = p.horn_pose(fp=fp)
        C = np.array([0.0, p.HC, p.HC ** 2 / (4 * p.F)])
        self.assertAlmostEqual(float(np.linalg.norm(C - mouth)), p.D_IN - p.Z0, places=9)     # Table 4: d_in - z0
        np.testing.assert_allclose((C - mouth) / np.linalg.norm(C - mouth), ax, atol=1e-12)   # aimed at the dish centre
        focus = np.array([0.0, 0.0, p.F])
        self.assertGreater(float(np.linalg.norm(mouth - fp.pc * ax - focus)), 0.05)            # phase centre NOT at F

    def test_link_values_and_sweep_uses_nominal_rx(self):
        p = self.p
        nominal = dict(self.ref["freq"]["y"])[5.8]
        self.assertAlmostEqual(p.link_db(5.8e9, "y"), nominal, delta=0.01)
        at3 = dict(self.ref["dx"]["y"])[3.0]                    # -3.0 dB; the doubled-sweep bug gave about -7.3 dB
        self.assertAlmostEqual(p.link_db(5.8e9, "y", dx=0.03), at3, delta=0.01)
        self.assertAlmostEqual(p.link_db(5.8e9, "y", dx=-0.03), at3, delta=0.01)             # mirror symmetric in x


class FeedModel(unittest.TestCase):
    def tearDown(self):
        horn.use("conical")

    def test_mode_matching_feed(self):
        em.set_frequency(5.79e9)
        horn.use_physics("full")
        horn.use("dual_mode", "mode_matching")
        m = horn.feed(32.0, 20.0, 0.08)
        a = horn.feed(32.0, 20.0, 0.08, model="analytic")
        self.assertEqual((m.source, a.source), ("mode_matching", "analytic"))
        self.assertEqual((m.a, m.S, m.kind), (a.a, a.S, a.kind))                            # same physical horn
        self.assertIs(horn.feed(32.0, 20.0, 0.08), m)                                        # cached per model
        co_m, co_a = np.abs(np.asarray(m.co)), np.abs(np.asarray(a.co))
        i = int(round(32.0 / m.dth))
        self.assertLess(abs(20 * math.log10(co_m[i] / co_m[0]) - 20 * math.log10(co_a[i] / co_a[0])), 0.5)   # taper
        with self.assertRaises(ValueError):
            horn.use("dual_mode", "fem")


class SubDiffractionPO(unittest.TestCase):
    def test_p1(self):
        from reflector_design.validation.sub_diffraction_po import one
        folder = os.path.join(ROOT, "designs", "req_oct8", "p1_200W_20m")
        if not os.path.isdir(folder):                 # saved designs are local results, not in git
            self.skipTest("saved design req_oct8/p1_200W_20m not present")
        r = one(folder, n_side=150)
        self.assertLess(r["eta_PO"], r["eta_GO"])                      # diffraction only removes power from the main
        self.assertAlmostEqual(r["loss_PO_dB"], 0.303, delta=0.01)     # 6-lambda concave sub; table (upper bound) 0.558



class AlmaHolography(unittest.TestCase):
    def test_refocus_geometry(self):
        from reflector_design.validation.alma_holography import geometry
        g = geometry(315.0)
        self.assertTrue(96.0 <= g["delta_f_mm"] <= 98.0, g)            # published delta_f ~ 96-98 mm (Fig. 3)
        self.assertAlmostEqual(g["residual_pp_mm"], 6.0, delta=0.5)      # published residual about +-3 mm
        self.assertLess(g["paraxial_f2_over_R_minus_f_mm"], 80.0)        # the paraxial estimate misses by > 15 mm



class SmaHolography(unittest.TestCase):
    def test_subreflector_refocus(self):
        from reflector_design.validation import sma_holography as s
        geo = s.build()
        self.assertAlmostEqual(geo.Ds, 0.35, delta=0.002)                 # published sub diameter from the published a, c, M
        dzs = np.arange(0.030, 0.0451, 0.0005)
        ext = [s.spot(geo, dz)[0] for dz in dzs]
        self.assertTrue(37.5 <= 1e3 * dzs[int(np.argmin(ext))] <= 42.5)   # published tightest focus ~40 mm (traces 5 mm apart)
        pr = [s.path_rms(geo, dz, n=300)[0] for dz in dzs]
        self.assertAlmostEqual(1e3 * dzs[int(np.argmin(pr))], 33.2, delta=0.6)    # least path error: earlier than the spot
