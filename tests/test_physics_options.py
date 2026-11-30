"""The three physics options of Spec (refactor task T3b): horn_input_radius_m, main_f_over_d and sub_diameter_m.

Each test checks against an independent value (a closed-form waveguide cutoff, the defining relation f = (f/D) D of a
paraboloid, the requested sub diameter), not against numbers copied from the code's output. The defaults (None) are
covered by tests/test_golden_designs.py, which must stay bit-identical.
"""
import math, os, unittest

from reflector_design.beamdesign import designer, em
from reflector_design.beamdesign.geometries import cassegrain as cg
from reflector_design.tests.helpers import ROOT, requires_design
from reflector_design.beamdesign import horn
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.geometries import cassegrain_shaped as cs

C0 = 299792458.0
WC175_D = 44.418e-3          # WC175 inside diameter (m), CLAUDE.md "horn input guide for Phase 3"
F = 5.8e9


def spec(**kw):
    base = dict(power_w=40e3, distances_m=[20e3], antenna="cassegrain", freq_hz=F)
    base.update(kw)
    return Spec(**base).validate()


class Base(unittest.TestCase):
    def setUp(self):
        em.set_frequency(F)
        horn.use("conical")

    def tearDown(self):
        horn.use("conical")          # leave the process-wide horn state at its default


class HornInputGuide(Base):
    def test_wc175_cutoff(self):
        """TE11 cutoff of a circular guide, fc = x'11 c / (pi D) with x'11 = 1.8412 (Pozar, Microwave Engineering
        4e, Table 3.4): 3.956 GHz for D = 44.418 mm, so f/fc = 1.466 at 5.8 GHz. TM01 (x01 = 2.4048) cuts off at
        5.168 GHz, below 5.8 GHz: the guide is overmoded for TM01 and says so with a warning."""
        fc = 1.8412 * C0 / (math.pi * WC175_D)
        self.assertAlmostEqual(fc / 1e9, 3.956, places=3)
        with self.assertWarns(UserWarning):
            wg = horn.circular_waveguide(radius=WC175_D / 2)
        self.assertAlmostEqual(wg["fc_te11_hz"] / fc, 1.0, places=4)
        self.assertAlmostEqual(F / wg["fc_te11_hz"], 1.466, places=3)
        self.assertAlmostEqual(wg["fc_tm01_hz"], 2.4048 * C0 / (math.pi * WC175_D), delta=1e6)
        # guided wavelength lambda_g = lambda / sqrt(1 - (fc/f)^2)
        self.assertAlmostEqual(wg["lambda_g"], C0 / F / math.sqrt(1 - (fc / F) ** 2), delta=1e-6)

    def test_cutoff_guide_rejected(self):
        """A guide whose TE11 cutoff is above the frequency cannot feed the horn (radius below x'11 / k)."""
        with self.assertRaises(ValueError):
            horn.circular_waveguide(radius=0.9 * 1.8412 * C0 / (2 * math.pi * F))

    def test_guide_on_pattern_and_geometry(self):
        """use(..., guide_radius) puts the guide on the FeedPattern (its own cache entry) and horn_geometry builds the
        horn from it; the analytic pattern itself does not depend on the guide (aperture field: a, S, alpha only)."""
        fp0 = horn.feed(32.0, 18.0, 0.12)
        horn.use("conical", "analytic", WC175_D / 2)
        fp = horn.feed(32.0, 18.0, 0.12)
        self.assertIsNot(fp, fp0)
        self.assertIsNone(fp0.guide_radius)
        self.assertEqual(fp.guide_radius, WC175_D / 2)
        self.assertEqual(fp.co, fp0.co)
        with self.assertWarns(UserWarning):
            hg, hg0 = horn.horn_geometry(fp), horn.horn_geometry(fp0)
        self.assertAlmostEqual(2 * hg["waveguide_radius"], WC175_D, places=12)
        # conical flare from the guide radius to the aperture along the flare half-angle: a wider guide shortens it
        # by exactly (r_wc175 - r_default) / tan(half-angle)
        dr = hg["waveguide_radius"] - hg0["waveguide_radius"]
        self.assertAlmostEqual(hg0["flare_length"] - hg["flare_length"],
                               dr / math.tan(math.radians(hg["flare_half_angle_deg"])), places=12)

    @requires_design("designs/phase1_final_1m_5-25m_200W/offset")
    def test_build_sheet_guide_diameter(self):
        """The HFSS build sheet of a saved design re-evaluated with the WC175 guide gives aw = 22.2090 mm (44.418 mm
        diameter)."""
        import json
        d = json.load(open(os.path.join(ROOT, "designs/phase1_final_1m_5-25m_200W/offset/design.json"), encoding="utf-8"))
        horn.use_physics("full")
        with self.assertWarns(UserWarning):
            out = designer.evaluate_existing(d, overrides={"horn_input_radius_m": WC175_D / 2})
        aw = dict((v[0], v[1]) for v in out["hfss"]["variables"])["aw"]
        self.assertAlmostEqual(2 * float(aw.replace("mm", "")), 44.418, places=3)


class MainFOverD(Base):
    def test_raised_and_vertex(self):
        """The main paraboloid's focal length is (f/D) D, and its depth D^2 / (16 f)."""
        for D, fd in ((35.0, 0.40), (2.0, 0.30)):
            geo = cg.make_raised(spec(main_f_over_d=fd), D)[0]
            self.assertEqual(geo.f, fd * D)
            self.assertAlmostEqual(geo.depth, D / (16 * fd), places=12)
        geo = cg.make_vertex(spec(main_f_over_d=0.30, antenna="cassegrain_vertex"), 1.0, 24, 8, 0.16)[0]
        self.assertEqual(geo.f, 0.30 * 1.0)

    def test_defaults(self):
        """None keeps the built-in values: raised 0.35, vertex 0.25 (module docstring), and an explicit argument still
        wins over the spec (validation scripts pass their own f/D)."""
        self.assertEqual(cg.make_raised(spec(), 35.0)[0].f, 0.35 * 35.0)
        self.assertEqual(cg.make_vertex(spec(), 1.0, 24, 8, 0.16)[0].f, 0.25 * 1.0)
        self.assertEqual(cg.make_raised(spec(main_f_over_d=0.5), 35.0, "equal_blockage", 0.0, 32.0, 18.0, 0.12, 0.40)[0].f,
                         0.40 * 35.0)

    def test_shaped(self):
        """The shaped design's reference classical Cassegrain takes the f/D."""
        geo, fp, info = cs.make(spec(main_f_over_d=0.40, antenna="cassegrain_shaped"), 35.0)
        self.assertEqual(geo.ref.f, 0.40 * 35.0)
        self.assertEqual(cs.f_over_d(spec(antenna="cassegrain_shaped")), 0.35)


class SubDiameter(Base):
    def test_raised(self):
        """The forced GO sub diameter is built as given (the hyperboloid scales with c at fixed eccentricity), the Kildal
        sizing is dropped and the candidates list one sizing per rim extension."""
        sp = spec(sub_diameter_m=3.5)
        geo, fp, info = cg.make_raised(sp, 35.0)
        self.assertAlmostEqual(geo.Ds, 3.5, places=9)
        self.assertEqual(info["sizing"], "sub_diameter_m")
        self.assertIsNone(cg.make_raised(sp, 35.0, "kildal"))
        self.assertEqual({c[0] for c in cg.candidates_raised(sp, 35.0)}, {"equal_blockage"})

    def test_shaped(self):
        """The shaped design's reference sub is the forced size; the shaped sub is slightly larger (it is synthesised
        from the reference, review round 2) but of the same order."""
        geo, fp, info = cs.make(spec(sub_diameter_m=3.5, antenna="cassegrain_shaped"), 35.0)
        self.assertAlmostEqual(geo.ref.Ds, 3.5, places=9)
        self.assertEqual(info["sizing"], "sub_diameter_m")
        self.assertTrue(3.5 <= geo.Ds_phys < 4.0, geo.Ds_phys)

    def test_infeasible_reported_not_clamped(self):
        """A sub at least as large as the dish, or one so small that the raised horn's mouth reaches it, is reported
        as infeasible (RuntimeError, or None for the classical builder), never resized; the designer records it as an
        error row."""
        for sp, D in ((spec(sub_diameter_m=40.0), 35.0), (spec(sub_diameter_m=0.05), 2.0)):
            sh = spec(sub_diameter_m=sp.sub_diameter_m, antenna="cassegrain_shaped")
            with self.assertRaises(RuntimeError):
                cs.make(sh, D)
            if sp.sub_diameter_m >= D:
                with self.assertRaises(RuntimeError):
                    cg.make_raised(sp, D)
            else:
                self.assertIsNone(cg.make_raised(sp, D))
            r = designer._eval_job((sh.to_dict(), D, (32.0, 12.0, 0.12, 3.0)))
            self.assertIn("error", r)
