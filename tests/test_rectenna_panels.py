"""Phase 3 wing-panel rectenna: preset geometry, defaults, orientation, sampling, per-panel coverage and outputs
(python -m unittest tests.test_rectenna_panels)."""
import csv, math, os, shutil, tempfile, unittest
from reflector_design.beamdesign import Spec, design, write
from reflector_design.tests.helpers import phase1_spec
from reflector_design.beamdesign import em
from reflector_design.beamdesign import rectenna_panels as rp
from reflector_design.beamdesign.nearfield import Rectenna
from reflector_design.beamdesign.spec import Case

CSV_ROWS = {   # Rectenna Area Assumptions.csv: name -> (root, tip, area)
    "WG1 Outer": (15.57, 17.58, 0.764), "WG1 Mid": (13.56, 15.57, 1.220), "WG1 Inner": (12.06, 13.56, 1.041),
    "WG2 Outer": (8.04, 12.06, 3.045), "WG2 Inner": (4.02, 8.04, 3.213), "WG3 PORT": (0.00, 4.02, 3.198),
    "WG3 STBD": (0.00, 4.02, 3.798), "WG4 Inner": (4.02, 8.04, 3.213), "WG4 Outer": (8.04, 12.06, 3.045),
    "WG5 Inner": (12.06, 13.56, 1.041), "WG5 Mid": (13.56, 15.57, 1.220), "WG5 Outer": (15.57, 17.58, 0.764)}
SLANT = dict(power_w=1e9, freq_hz=5.79e9, distances_m=[], antenna="offset", geometry="slant",
             altitudes_m=[16764.0], ground_offsets_m=[1400.0], horn_search=False)


class PanelPreset(unittest.TestCase):
    def test_matches_csv_and_notebook_layout(self):
        ps = rp.preset()
        self.assertEqual({p["name"]: (p["span_root_m"], p["span_tip_m"], p["area_m2"]) for p in ps}, CSV_ROWS)
        self.assertAlmostEqual(rp.total_area(ps), 25.562, places=9)
        wg1 = next(p for p in ps if p["name"] == "WG1 Outer")
        x0, x1, y0, y1 = rp.rect(wg1)
        self.assertEqual((y0, y1), (-17.58, -15.57))                   # port at negative span
        self.assertAlmostEqual(x1 - x0, 0.764 / 2.01, places=12)       # chord = area / span, centred at chord 0
        self.assertAlmostEqual(x0 + x1, 0.0, places=12)
        stbd = next(p for p in ps if p["name"] == "WG5 Outer")
        self.assertEqual(rp.rect(stbd)[2:], (15.57, 17.58))
        self.assertGreater(next(p for p in ps if p["name"] == "WG3 STBD")["area_m2"],
                           next(p for p in ps if p["name"] == "WG3 PORT")["area_m2"])   # avionics pod: less on port

    def test_normalise_rejects_bad_panels(self):
        good = rp.preset()
        for bad in ([], [dict(good[0], side="up")], [good[0], dict(good[0])], [dict(good[0], area_m2=0)],
                    [dict(good[0], span_tip_m=15.0)], [good[0], dict(good[0], name="copy", span_root_m=16.0, span_tip_m=18.0)]):
            with self.assertRaises(ValueError):
                rp.normalise(bad)


class PanelSpec(unittest.TestCase):
    def test_default_for_slant_only(self):
        s = Spec(**SLANT).validate()
        self.assertEqual((s.rectenna_shape, s.rectenna_orientation, s.heading_deg), ("panels", "span_along_beam", 0.0))
        self.assertEqual(len(s.rectenna_panels), 12)
        self.assertEqual(phase1_spec(distances_m=[10], antenna="offset").validate().rectenna_shape, "square")
        with self.assertRaises(ValueError):
            phase1_spec(distances_m=[10], antenna="offset", rectenna_shape="panels").validate()
        r = Spec(**dict(SLANT, rectenna_shape="rectangle", rectenna_height_m=25.5)).validate()
        self.assertEqual(r.rectenna_shape, "rectangle")                 # an explicit shape is kept

    def test_orientation_sets_heading(self):
        self.assertEqual(Spec(**dict(SLANT, rectenna_orientation="span_across_beam")).validate().cases()[0].phi, math.pi / 2)
        c = Spec(**dict(SLANT, rectenna_orientation="custom", rectenna_heading_deg=30.0)).validate().cases()[0]
        self.assertAlmostEqual(math.degrees(c.phi), 30.0, places=12)
        with self.assertRaises(ValueError):
            Spec(**dict(SLANT, rectenna_orientation="sideways")).validate()


class PanelRectenna(unittest.TestCase):
    def setUp(self):
        self.rect = Rectenna(shape="panels", panels=rp.preset())

    def test_sampling_area_and_aim_point(self):
        r = self.rect
        self.assertAlmostEqual(r.area, 25.562, places=9)
        self.assertLess(abs(r.sampled_area / r.area - 1), 0.01)
        self.assertEqual(sorted(set(r.cell_panel)), list(range(12)))
        self.assertAlmostEqual(r.bbox[2] + r.bbox[3], 0.0, places=9)   # span symmetric about the centreline
        self.assertAlmostEqual(r.bbox[0] + r.bbox[1], 0.0, places=9)   # chord symmetric about 0
        self.assertTrue(all(abs(x) <= 0.4725 and abs(y) <= 17.58 for x, y in r.cells))

    def test_orientation_footprint(self):
        psi = math.radians(5.0)
        along = self.rect.half_extent(Case(R=1.0, altitude=1.0, offset=0.0, psi=psi, phi=0.0))
        across = self.rect.half_extent(Case(R=1.0, altitude=1.0, offset=0.0, psi=psi, phi=math.pi / 2))
        self.assertAlmostEqual(along[0], 17.58 * math.cos(psi), places=3)        # span along the beam: foreshortened
        self.assertAlmostEqual(across[1], 17.58, places=3)
        self.assertAlmostEqual(len(self.rect.panel_footprints(Case(R=1.0, altitude=1.0, offset=0.0, psi=psi))), 12)

    def test_panel_stats_add_up(self):
        r = self.rect
        vals = [1.0 / (1 + 0.002 * y * y) for _, y in r.cells]          # a smooth spot centred on the aim point
        m = r.eval_values(vals, 1e9)
        ps = m["panels"]
        self.assertEqual(sum(p["cells"] for p in ps), len(r.cells))
        inb = sum(p["inband_pct"] / 100 * p["cells"] for p in ps)
        self.assertLessEqual(abs(inb - m["f_band"] * len(r.cells)), 1.5)
        self.assertAlmostEqual(m["p_rect"], sum(p["rectenna_W"] for p in ps), places=6)
        byname = {p["name"]: p for p in ps}
        self.assertEqual(byname["WG1 Outer"]["inband_pct"], byname["WG5 Outer"]["inband_pct"])   # symmetric spot


class PanelDesigns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        em.set_frequency(5.79e9)
        cls.out = tempfile.mkdtemp()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.out, ignore_errors=True)

    def _check(self, d):
        self.assertEqual(d["rectenna"]["shape"], "panels")
        for row in d["operating"]:
            ps = row["panels"]
            self.assertEqual([p["name"] for p in ps], list(CSV_ROWS))
            self.assertAlmostEqual(sum(p["rectenna_W"] for p in ps), row["rectenna_W"], delta=0.05)
            self.assertEqual(len(row["panel_footprints"]), 12)
            m = row["map"]
            self.assertGreaterEqual(len(m["x_m"]), 300)                  # span resolved at ~0.1 m
            self.assertGreaterEqual(len(m["y_m"]), 41)
            self.assertLess(min(abs(x) for x in m["x_m"]), 0.06)        # map centred on the aim point
            w = m["wide"]                                               # full-beam map: square, at least the whole span
            self.assertEqual((len(w["x_m"]), len(w["y_m"])), (121, 121))
            self.assertGreaterEqual(w["x_m"][-1], 1.15 * 17.58 * 0.99)
            self.assertGreaterEqual(w["x_m"][-1], max(v for v in (row["beam"]["bw10_x_m"], row["beam"]["bw10_y_m"]) if v) - 1e-3)
            byname = {p["name"]: p for p in ps}
            self.assertAlmostEqual(byname["WG2 Inner"]["s_mean"], byname["WG4 Inner"]["s_mean"], delta=0.02 * byname["WG2 Inner"]["s_mean"])

    def test_offset_min_power(self):
        d = design(Spec(**dict(SLANT, dish_diameter_m=12.0, sizing_objective="min_power")), verbose=False)
        self._check(d)
        self.assertAlmostEqual(d["operating"][0]["inband_pct"], 90.0, delta=0.5)
        folder = os.path.join(self.out, "offset")
        write(d, folder)
        with open(os.path.join(folder, "panel_coverage.csv"), newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual(len(rows), 12)
        with open(os.path.join(folder, "HFSS_BUILD.md"), encoding="utf-8") as fh:
            self.assertIn("Rectenna panel coverage", fh.read())

    def test_cassegrain_axisymmetric(self):
        d = design(Spec(**dict(SLANT, antenna="cassegrain", dish_diameter_m=12.0, power_w=1e6)), verbose=False)
        self._check(d)

    def test_heatmap_export_with_panel_outlines(self):
        try:
            import matplotlib, mplhep                                    # noqa: F401
        except ImportError:
            self.skipTest("matplotlib / mplhep not installed")
        from reflector_design.beamdesign.plot_export import export_plot
        d = design(Spec(**dict(SLANT, dish_diameter_m=12.0)), verbose=False)
        row = d["operating"][0]
        m = row["map"]
        res = export_plot(self.out, dict(kind="heatmap", title="Wing panels", xlabel="x (m)", ylabel="y (m)", x=m["x_m"], y=m["y_m"],
                                         values=m["S_W_m2"], vmin=0, vmax=60, peak=row["beam"]["s_peak_W_m2"], band=[25, 35],
                                         mode="continuous", outlines=[p["pts"] for p in row["panel_footprints"]]))
        with open(os.path.join(self.out, res["path"]), "rb") as fh:
            self.assertEqual(fh.read(8), b"\x89PNG\r\n\x1a\n")
