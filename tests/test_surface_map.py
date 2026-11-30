"""Main-dish surface maps (beamdesign/surface_map.py): input formats, normalisation, and the GO / PO hooks."""
import json, os, tempfile, unittest
import numpy as np
from reflector_design.beamdesign import surface_map
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign import designer, em, horn, po_dual

FOLDER = "designs/v4_phase1_1m_5-25m_200W_dualmode_horn/offset_gregorian"


class ConstPath:
    """Stub map: the same extra path everywhere (a pure phase)."""
    label = "constant"

    def __init__(self, c):
        self.c = c

    def path(self, P):
        return np.full(np.asarray(P).shape[:-1], self.c)


def _disc(geo, n=201):
    x = geo.H + np.linspace(-geo.D / 2, geo.D / 2, n)
    X, Y = np.meshgrid(x, x - geo.H, indexing="ij")
    return X, Y, np.hypot(X - geo.H, Y) <= geo.D / 2


class Formats(unittest.TestCase):
    class G:
        D, H, f = 2.0, 1.5, 1.6

    def test_zernike_rms_normalised_zero_mean(self):
        X, Y, on = _disc(self.G)
        for mode in ("defocus", "astigmatism 45", "coma x", "spherical", "trefoil 0"):
            dn = surface_map.SurfaceMap(2.0, 1.5, 1.6, zernike={mode: 2.0}).normal(X, Y)[on]
            self.assertAlmostEqual(np.sqrt(np.mean(dn ** 2)) * 1e3, 2.0, delta=0.03, msg=mode)
            self.assertAlmostEqual(dn.mean() * 1e3, 0.0, delta=0.03, msg=mode)
        self.assertEqual(float(np.abs(surface_map.SurfaceMap(2.0, 1.5, 1.6, zernike={"defocus": 1.0}).normal(1.5, 1.01))), 0.0)

    def test_path_is_2_delta_cos_half_psi(self):
        m = surface_map.SurfaceMap(2.0, 1.5, 1.6, zernike={"piston": 1.0})
        x, y = 2.0, 0.3
        z = (x * x + y * y) / (4 * 1.6)
        psi = 2 * np.arctan(np.hypot(x, y) / (2 * 1.6))          # angle at the focus: r = 2 f tan(psi/2)
        self.assertAlmostEqual(float(m.path(np.array([x, y, z]))), 2e-3 * np.cos(psi / 2), places=12)

    def test_csv_interpolates_the_same_shape(self):
        X, Y, on = _disc(self.G, 61)
        zm = surface_map.SurfaceMap(2.0, 1.5, 1.6, zernike={"defocus": 1.0, "coma y": 0.5})
        dn = zm.normal(X, Y)
        with tempfile.TemporaryDirectory() as tmp:
            p = os.path.join(tmp, "map.csv")
            with open(p, "w") as fh:
                fh.write("x_m,y_m,normal_mm\n")
                for x, y, v in zip(X[on], Y[on], dn[on]):
                    fh.write("%.6f,%.6f,%.6f\n" % (x, y, 1e3 * v))
            cm = surface_map.SurfaceMap(2.0, 1.5, 1.6, csv_path=p)
            rng = np.random.default_rng(0)
            r, t = 0.95 * np.sqrt(rng.uniform(0, 1, 200)), rng.uniform(0, 2 * np.pi, 200)
            x, y = 1.5 + r * np.cos(t), r * np.sin(t)
            np.testing.assert_allclose(cm.normal(x, y), zm.normal(x, y), atol=2e-5)     # linear interpolation, 3 cm grid
            self.assertEqual(float(cm.normal(5.0, 5.0)), 0.0)                           # zero outside the points
            surface_map._CSV.clear()

    def test_spec_validation(self):
        base = dict(power_w=100.0, freq_hz=5.79e9, distances_m=[10.0], antenna="offset_gregorian")
        Spec(**base, main_surface_zernike={"defocus": 1.0}).validate()
        for bad in (dict(main_surface_zernike={"focus": 1.0}), dict(main_surface_zernike={"defocus": float("nan")}),
                    dict(main_surface_zernike={}), dict(main_surface_map="no/such/file.csv"),
                    dict(main_surface_zernike={"defocus": 1.0}, antenna="cassegrain")):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                Spec(**dict(base, **bad)).validate()
        self.assertIsNone(surface_map.from_spec(Spec(**base).validate(), self.G))


@unittest.skipUnless(os.path.isdir(FOLDER), "Phase 1 design not present")
class Hooks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        d = json.load(open(os.path.join(FOLDER, "design.json"), encoding="utf-8"))
        sp = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
        em.set_frequency(sp.freq_hz)
        horn.use(sp.horn_type, sp.feed_model)
        cls.geo, cls.fp = designer._build(sp, d["dish_diameter_m"], tuple(d["choice"]))[:2]
        cls.T = (0.03, 0.0, -0.02)

    def tearDown(self):
        self.geo.main_map = None

    def field(self, mp):
        self.geo.main_map = mp
        return np.asarray(self.geo.aperture_field(self.T)[2])

    def test_go_zero_map_bit_identical(self):
        a = self.field(None)
        b = self.field(surface_map.SurfaceMap(self.geo.D, self.geo.H, self.geo.f, zernike={"defocus": 0.0}))
        self.assertTrue(np.array_equal(a, b))

    def test_go_constant_path_is_a_phase(self):
        a, b = self.field(None), self.field(ConstPath(0.004))
        np.testing.assert_allclose(b, a * np.exp(-1j * em.cfg.k * 0.004), atol=1e-12)

    def test_go_map_changes_the_field(self):
        a = self.field(None)
        b = self.field(surface_map.SurfaceMap(self.geo.D, self.geo.H, self.geo.f, zernike={"defocus": 2.0}))
        self.assertGreater(np.abs(b - a).max(), 0.1 * np.abs(a).max())

    def test_po_constant_path_is_a_phase(self):
        pts = np.array([[self.geo.H, 0.0, self.geo.z_ap + 10.0], [self.geo.H + 0.3, 0.2, self.geo.z_ap + 10.0]])
        feed = po_dual.horn_feed(self.fp)
        a = po_dual.near_field(self.geo, feed, "lhcp", pts)[0]
        self.geo.main_map = ConstPath(0.004)
        b = po_dual.near_field(self.geo, feed, "lhcp", pts)[0]
        np.testing.assert_allclose(b, a * np.exp(-1j * em.cfg.k * 0.004), rtol=1e-10, atol=1e-15)
