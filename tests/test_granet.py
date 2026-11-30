"""Granet offset dual-reflector design equations."""
import unittest


from reflector_design.beamdesign import Spec
from reflector_design.tests.helpers import phase1_spec
from reflector_design.beamdesign import em
from reflector_design.beamdesign.geometries import offset_gregorian as og


class GranetOffsetDual(unittest.TestCase):
    """Granet, IEEE AP Mag. 44(3) 2002 (see validation/GRANET_COMPARISON.md): the closed form (beamdesign.granet)
    reproduces Table 5 through all 12 design options, and our traced geometry (offset Gregorian, and the offset
    Cassegrain with sigma = -1) gives his derived parameters."""

    def setUp(self):
        em.set_frequency(5.79e9)                     # other classes (EndToEnd) leave the module at another frequency

    def _full(self, p):
        full = dict(p["out"]); full.update(Dm=p["Dm"], F=p["F"], h=p["h"], beta=p["beta"], Dsx=p["Dsx"])
        return full

    def test_all_twelve_options_reproduce_table_5(self):
        from reflector_design.beamdesign import granet as gr
        from reflector_design.validation.granet_benchmark import TABLE5
        for ex, p in TABLE5.items():
            full = self._full(p)
            for opt, need in gr.OPTIONS.items():
                g = gr.design(p["sigma"], opt, **{k: full[k] for k in need})
                for k, v in full.items():      # Table 5 inputs are rounded (e.g. Ht to 3 decimals)
                    self.assertLess(abs(g[k] - v) / max(abs(v), 1.0), 5e-4, (ex, opt, k))

    def test_non_physical_design_is_rejected(self):
        from reflector_design.beamdesign import granet as gr
        with self.assertRaises(ValueError):
            gr.design(gr.GREGORIAN, 1, Dm=100.0, F=82.8, h=58.7, beta=5.4, Dsx=-15.0)

    def test_traced_geometry_matches_granet_examples(self):
        from reflector_design.validation.granet_benchmark import compare_geometry
        saved = og.PSIE_MAIN
        try:
            for ex in (1, 2, 3, 4):                                   # Cassegrain 1, 3; Gregorian 2, 4
                p, g, o, ours, _ = compare_geometry(ex, em.cfg.lam)
                out = p["out"]
                self.assertLess(ours["circ_err"], 1e-6)                    # Mizugutch: circular feed cone
                self.assertLess(ours["feed_axis_err"], 1e-6)               # alpha (Eq. 6) = our feed tilt
                self.assertLess(abs(ours["Q0x_minus_h"]), 1e-6)            # central ray -> aperture centre (Eq. 28)
                self.assertAlmostEqual(ours["theta_e"], out["theta_e"], delta=1e-4)
                for k in ("Ls", "Lm", "xC", "df_mr", "dsr_mr"):
                    self.assertAlmostEqual(ours[k], out[k], delta=1e-3, msg=(ex, k))
                self.assertAlmostEqual(ours["Dsx"], p["Dsx"], delta=1e-6)
                self.assertAlmostEqual(ours["Dsy"], out["Dsy"], delta=0.02)   # 72-point rim sampling
        finally:
            og.PSIE_MAIN = saved

    def test_closed_form_solve_matches_numerical_search(self):
        from reflector_design.validation.granet_benchmark import TABLE5, solve_like_make
        saved = og.PSIE_MAIN
        try:
            for ex in (1, 2):
                (ec, bc), (en, bn) = solve_like_make(ex, em.cfg.lam)
                self.assertAlmostEqual(ec, TABLE5[ex]["out"]["e"], delta=1e-5)
                self.assertAlmostEqual(bc, TABLE5[ex]["beta"], delta=1e-4)
                self.assertAlmostEqual(en, ec, delta=1e-5)
                self.assertAlmostEqual(bn, bc, delta=1e-3)
        finally:
            og.PSIE_MAIN = saved

    def test_offset_cassegrain_design(self):
        from reflector_design.beamdesign.geometries import offset_cassegrain as oc
        spec = Spec(power_w=1e9, freq_hz=5.79e9, distances_m=[160], antenna="offset_cassegrain").validate()
        self.assertEqual(spec.horn_theta0_deg, [14.0, 18.0, 22.0])        # antenna-specific feed-cone default
        geo, fp, info = oc.make(spec, 5.0, (18.0, 18.0, 0.12))
        self.assertEqual(geo.sigma, -1)
        self.assertGreater(geo.e, 1.0)
        self.assertFalse(og.clearance_issues(geo, fp))
        g = og.granet_parameters(geo)
        self.assertGreater(g["dsr_mr"], 0.0)                               # sub below the main dish's lower edge
        self.assertGreater(g["df_mr"], 0.0)
        self.assertAlmostEqual(g["theta_e"], 18.0, delta=1e-6)
        # equal path through the hyperboloid and paraboloid, and the rays fill the aperture without blockage
        (qx, qy, L, sx, sy, amp), w = geo._ray_arrays((0.0, 0.0, 0.0), 61)
        self.assertLess(float(L.max() - L.min()), 1e-9)
        self.assertGreater(len(L), 500)
        d = og.describe(spec, geo, fp, info, dict(sub_axis_deg=0.0))
        self.assertEqual(d["granet"]["type"], "Cassegrain")
        self.assertIn("hyperboloid", d["curves"][1]["structure"])

    def test_table_2_points_match_the_trace(self):
        from reflector_design.beamdesign import granet as gr
        from reflector_design.validation.granet_benchmark import compare_geometry
        saved = og.PSIE_MAIN
        try:
            for ex in (1, 2):
                p, g, o, ours, _ = compare_geometry(ex, em.cfg.lam)
                full = dict(p["out"]); full.update(Dm=p["Dm"], F=p["F"], h=p["h"], beta=p["beta"], Dsx=p["Dsx"])
                pts = gr.points(gr.design(p["sigma"], 1, **{k: full[k] for k in gr.OPTIONS[1]}))
                for k in ("P1", "P2"):
                    self.assertAlmostEqual(pts[k][0], ours[k][0], delta=1e-3)
                    self.assertAlmostEqual(pts[k][1], ours[k][2], delta=1e-3)
                self.assertAlmostEqual(pts["Q0"][0], p["h"], delta=1e-9)
        finally:
            og.PSIE_MAIN = saved

    def test_design_limits(self):
        spec = Spec(power_w=1e9, freq_hz=5.79e9, distances_m=[160], antenna="offset_gregorian").validate()
        geo, fp, info = og.make(spec, 5.0, (38.0, 22.0, 0.2))
        free = og.granet_parameters(geo)
        spec2 = Spec(power_w=1e9, freq_hz=5.79e9, distances_m=[160], antenna="offset_gregorian",
                     min_feed_clearance_m=free["df_mr"] + 0.2).validate()
        geo2, _, info2 = og.make(spec2, 5.0, (38.0, 22.0, 0.2))
        self.assertGreaterEqual(og.granet_parameters(geo2)["df_mr"], free["df_mr"] + 0.2)
        self.assertGreater(info2["clearance"], info["clearance"])
        spec3 = Spec(power_w=1e9, freq_hz=5.79e9, distances_m=[160], antenna="offset_gregorian", max_height_m=5.0).validate()
        with self.assertRaises(RuntimeError):                         # Ht >= D: no 5 m dish fits a 5 m height
            og.make(spec3, 5.0, (38.0, 22.0, 0.2))
        with self.assertRaises(ValueError):
            phase1_spec(distances_m=[10], antenna="offset_gregorian", max_length_m=-1.0).validate()

    def test_physical_optics_matches_granet_example_4(self):
        from reflector_design.beamdesign import po_dual
        from reflector_design.validation.granet_benchmark import TABLE5, granet_option1, build_ours
        saved = og.PSIE_MAIN
        try:
            p = TABLE5[4]
            g = granet_option1(**{k: p[k] for k in ("sigma", "Dm", "F", "h", "beta", "Dsx")})
            o, _ = build_ours(4, g, em.cfg.lam)
            r = po_dual.patterns(o, po_dual.gaussian_feed(g["theta_e"]), "x", cuts_deg=(0.0, 90.0), theta_max_deg=6.0, n_theta=121)
            self.assertAlmostEqual(r["peak_dBi"], 36.1, delta=0.2)                  # Granet's PO gain (Fig. 9b)
            self.assertTrue(-42.0 < r["xp_peak_rel_dB"] < -34.0)                     # his cross-pol: about -38.6 dB
            self.assertLess(max(r["cuts"][0.0]["xp_dBi"]), -100.0)                   # none in the plane of symmetry
        finally:
            og.PSIE_MAIN = saved

    def test_offset_cassegrain_too_small_dish_is_infeasible(self):
        from reflector_design.beamdesign.geometries import offset_cassegrain as oc
        spec = phase1_spec(distances_m=[10], antenna="offset_cassegrain").validate()
        with self.assertRaises(RuntimeError):                               # 17 lambda: the horn blocks the sub's rays
            oc.make(spec, 0.9, (18.0, 18.0, 0.12))

