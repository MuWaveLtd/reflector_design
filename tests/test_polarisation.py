"""Fast regression tests for beamdesign.polarisation (full benchmarks: validation/polarisation_benchmark.py)."""
import math, unittest
import numpy as np
from reflector_design.beamdesign import polarisation as pol
from reflector_design.beamdesign import em, horn
from reflector_design.tests.helpers import load_design, requires_design


class EllipseAlgebra(unittest.TestCase):
    def test_three_forms_agree(self):
        rng = np.random.default_rng(0)
        ex = rng.normal(size=200) + 1j * rng.normal(size=200); ey = rng.normal(size=200) + 1j * rng.normal(size=200)
        a = pol.ar_from_cp(*pol.cp_components(ex, ey))
        self.assertLess(np.max(np.abs(pol.ar_from_xy(ex, ey) / a - 1)), 1e-8)
        self.assertLess(np.max(np.abs(pol.ar_from_stokes(ex, ey) / a - 1)), 1e-8)

    def test_textbook_values(self):
        self.assertAlmostEqual(float(pol.db(pol.ar_from_xy(1, 1j))), 0.0, places=9)
        self.assertAlmostEqual(float(pol.ar_from_xy(1, np.exp(1j * math.pi / 4))), 1 / math.tan(math.pi / 8), places=9)
        self.assertAlmostEqual(20 * math.log10(pol.xpol_from_ar(10 ** (3 / 20))), -15.34, places=2)

    def test_polariser_weight(self):
        w = pol.polariser(1.0)
        el, er = pol.cp_components(1.0, 1j * w)
        self.assertAlmostEqual(float(pol.db(pol.ar_from_cp(el, er))), 1.0, places=9)


class ReflectorPolarisation(unittest.TestCase):
    def setUp(self):
        em.set_frequency(5.79e9)

    def test_balanced_feed_axisymmetric(self):
        from reflector_design.beamdesign.geometries.cassegrain import CassGeom
        fp = horn.feed(22.0, 14.0, 0.12)
        r = pol.trace("cassegrain", CassGeom(10.0, 0.35, 22.0, 0.6), pol.balanced_feed(fp), 22.0, 30, 60)
        self.assertLess(np.max(np.minimum(abs(r["el"]), abs(r["er"])) / np.maximum(abs(r["el"]), abs(r["er"]))), 1e-12)

    def test_offset_squint_eq_8_48(self):
        from reflector_design.beamdesign.geometries import offset
        geo, fp, info = offset.make(None, 0.8, (32.0, 12.0, 0.12))
        r = pol.trace("offset", geo, pol.balanced_feed(fp), 32.0, 60, 120, sense=-1)
        co = np.where(abs(r["el"]) > abs(r["er"]), r["el"], r["er"])
        m = r["theta"] < 30
        A = np.stack([r["x"][m], r["y"][m], np.ones(m.sum())], -1)
        ph = np.angle(co[m] / co[m][np.argmin(r["theta"][m])])
        coef = np.linalg.lstsq(A, ph, rcond=None)[0]
        sq = abs(math.asin(coef[1] / em.cfg.k))
        self.assertAlmostEqual(sq / abs(geo.g["squint"]), 1.0, delta=0.02)


@requires_design("designs/req_oct8/p1_200W_20m", "designs/compare35_newphysics/offset_cassegrain")
class MovedSubTrace(unittest.TestCase):
    """trace(..., T): the general path (moved sub, line-paraboloid intersection) for offset duals."""

    @staticmethod
    def build(folder):
        spec, geo, fp, _ = load_design(folder)
        return spec.antenna, geo, fp

    def test_general_path_matches_focal_form_at_T0(self):
        import math
        for folder in ("designs/req_oct8/p1_200W_20m", "designs/compare35_newphysics/offset_cassegrain"):
            kind, geo, fp = self.build(folder)
            th = math.degrees(geo.theta_e)
            a = pol.trace(kind, geo, fp, th, 20, 36)
            b = pol.trace(kind, geo, fp, th, 20, 36, T=(0.0, 0.0, 0.0))
            for k in ("x", "y", "el", "er"):
                np.testing.assert_allclose(b[k], a[k], rtol=1e-7, atol=1e-9 * float(geo.D), err_msg="%s %s" % (folder, k))

    def test_moved_sub_points_lie_on_the_moved_quadric(self):
        from reflector_design.beamdesign import po_dual
        for folder in ("designs/req_oct8/p1_200W_20m", "designs/compare35_newphysics/offset_cassegrain"):
            kind, geo, fp = self.build(folder)
            T = np.array([-0.3, 0.0, 0.1]) * float(geo.D) / 35.0
            rng = np.random.default_rng(1)
            z = np.array(geo.feed_axis, float)
            d = z + 0.15 * rng.normal(size=(200, 3))
            d /= np.linalg.norm(d, axis=1, keepdims=True)
            X, n = po_dual.sub_hit(geo, d, tuple(T))
            ok = np.isfinite(X[:, 0])
            self.assertGreater(ok.sum(), 150)
            F, Fq = np.array(geo.F) + T, np.array(geo.Fp) + T
            r1, r2 = np.linalg.norm(X[ok] - F, axis=1), np.linalg.norm(X[ok] - Fq, axis=1)
            s = r1 + r2 if geo.sigma > 0 else r2 - r1
            np.testing.assert_allclose(s, 2 * abs(geo.a), rtol=1e-9, err_msg=folder)
            self.assertTrue(np.all(np.sum(n[ok] * (np.array(geo.Fp) - X[ok]), axis=1) > 0))     # normal faces the feed
