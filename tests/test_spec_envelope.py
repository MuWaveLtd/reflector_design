"""Spec slant envelope (slant_ranges_m x slant_angles_deg x rectenna_headings_deg), settings_search and the physics
option fields (refactor task T3a). Expected values are hand-computed from the geometry (altitude = site + R cos psi,
offset = R sin psi) or read from design.json files written by the code before the envelope existed."""
import json
import math
import os
import unittest

from reflector_design.tests.helpers import ROOT
from reflector_design.beamdesign.spec import Spec

SITE = 1300.0
RANGES = [15e3, 16e3, 17e3, 18e3, 19e3, 20e3, 21e3, 22e3, 23e3, 24e3]   # Phase 3 envelope, 15-24 km
ANGLES = [0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0]                      # 0-30 deg from vertical
HEADINGS = [0.0, 90.0]


def slant(**kw):
    base = dict(power_w=85e3, freq_hz=5.8e9, distances_m=[1.0], antenna="offset_cassegrain", geometry="slant",
                site_altitude_m=SITE, line_loss_db=0.75, s_lo=25.0, s_hi=40.0)
    base.update(kw)
    return Spec(**base)


def envelope(**kw):
    return slant(slant_ranges_m=list(RANGES), slant_angles_deg=list(ANGLES), rectenna_headings_deg=list(HEADINGS), **kw)


def load(folder):
    path = os.path.join(ROOT, "designs", folder, "design.json")
    if not os.path.isfile(path):                      # saved designs are local results, not in git
        raise unittest.SkipTest("saved design %s not present" % folder)
    with open(path) as f:
        sd = json.load(f)["spec"]
    return sd, Spec(**{k: v for k, v in sd.items() if k in Spec.__dataclass_fields__}).validate()


class EnvelopeCases(unittest.TestCase):
    def test_140_cases_in_documented_order(self):
        # given out of order: the documented order is range-major, then angle, then heading, all ascending
        sp = slant(slant_ranges_m=RANGES[::-1], slant_angles_deg=ANGLES[::-1], rectenna_headings_deg=HEADINGS[::-1])
        cs = sp.validate().cases()
        self.assertEqual(len(cs), 140)
        k = 0
        for R in RANGES:
            for a in ANGLES:
                for p in HEADINGS:
                    c = cs[k]
                    self.assertAlmostEqual(c.R, R, delta=1e-6)
                    self.assertAlmostEqual(math.degrees(c.psi), a, delta=1e-9)
                    self.assertAlmostEqual(math.degrees(c.phi), p, delta=1e-12)
                    self.assertTrue(c.slant)
                    k += 1
        self.assertEqual(len({c.label for c in cs}), 140)       # labels unique (they carry the heading)
        self.assertEqual(sp.distances_m, sorted(RANGES))        # derived ranges, like the old slant path

    def test_hand_values(self):
        cs = envelope().validate().cases()
        by = {(round(c.R), round(math.degrees(c.psi), 6), round(math.degrees(c.phi))): c for c in cs}
        c = by[(20000, 30.0, 90)]                     # cos 30 = sqrt(3)/2, sin 30 = 1/2
        self.assertAlmostEqual(c.height, 10e3 * math.sqrt(3), delta=1e-6)
        self.assertAlmostEqual(c.altitude, SITE + 10e3 * math.sqrt(3), delta=1e-6)
        self.assertAlmostEqual(c.offset, 10e3, delta=1e-6)
        self.assertAlmostEqual(c.factor, math.sqrt(3) / 2, delta=1e-12)   # cos psi, q = 0, no atmosphere
        self.assertEqual(c.label, "R 20.0 km / psi 30.0 deg / phi 90 deg")
        c = by[(15000, 0.0, 0)]                       # overhead: no offset, full height, factor 1
        self.assertEqual(c.offset, 0.0)
        self.assertAlmostEqual(c.altitude, SITE + 15e3, delta=1e-9)
        self.assertEqual(c.factor, 1.0)

    def test_factor_with_exponent_atmosphere_and_linear(self):
        q, L = 1.5, 0.2
        c = slant(slant_ranges_m=[20e3], slant_angles_deg=[60.0], element_cos_exponent=q, atmos_zenith_loss_db=L,
                  rectenna_polarization="linear_h").validate().cases()[0]
        self.assertAlmostEqual(c.factor, 0.5 ** (1 + q) * 10 ** (-L / 10 / 0.5) * 0.5, delta=1e-12)

    def test_equals_old_path_case(self):
        # the slant_dense_scan.py construction: one altitude, one offset through the old altitudes x offsets path
        for R, a in ((15e3, 0.0), (17e3, 12.0), (24e3, 30.0)):
            kw = dict(element_cos_exponent=0.7, atmos_zenith_loss_db=0.1, rectenna_orientation="span_across_beam")
            old = slant(altitudes_m=[SITE + R * math.cos(math.radians(a))],
                        ground_offsets_m=[R * math.sin(math.radians(a))], **kw).validate().cases()[0]
            new = slant(slant_ranges_m=[R], slant_angles_deg=[a], **kw).validate().cases()[0]
            for k in ("R", "altitude", "offset", "psi", "phi", "factor", "height", "pol"):
                self.assertEqual(getattr(new, k), getattr(old, k), k)
            self.assertAlmostEqual(math.degrees(new.phi), 90.0)   # no heading list: the orientation's heading

    def test_default_heading_follows_rectenna_heading(self):
        cs = slant(slant_ranges_m=[20e3], slant_angles_deg=[10.0], rectenna_shape="rectangle", rectenna_side_m=10.0,
                   rectenna_height_m=2.0, rectenna_heading_deg=33.0).validate().cases()
        self.assertEqual(len(cs), 1)
        self.assertAlmostEqual(math.degrees(cs[0].phi), 33.0)


class OldSpecsUnchanged(unittest.TestCase):
    def test_slant_designs(self):
        for folder in ("compare35_newphysics/offset_cassegrain", "compare35_newphysics/cassegrain",
                       "check_otherpc_fixed_focus/offcass_35m"):
            sd, sp = load(folder)
            cs = sp.cases()
            pairs = [(h, x) for h in sorted(sd["altitudes_m"]) for x in sorted(sd["ground_offsets_m"])]
            self.assertEqual(len(cs), len(pairs))
            for c, (h, x), Rold in zip(cs, pairs, sd["distances_m"]):   # distances_m: written by the old code
                dh = h - sd["site_altitude_m"]
                self.assertAlmostEqual(c.R, math.hypot(dh, x), delta=1e-6)
                self.assertAlmostEqual(c.R, Rold, delta=1e-5)
                self.assertAlmostEqual(c.psi, math.atan2(x, dh), delta=1e-15)
                self.assertAlmostEqual(c.factor, math.cos(math.atan2(x, dh)), delta=1e-15)   # q = 0, no atmosphere
                self.assertEqual(c.phi, 0.0)                     # span_along_beam / heading 0
                self.assertEqual(c.label, "h %.1f km / x %.1f km" % (h / 1e3, x / 1e3))
                self.assertFalse(c.envelope)
            self.assertEqual(sp.settings_search, "coarse")
            self.assertIsNone(sp.horn_input_radius_m)

    def test_range_design(self):
        sd, sp = load("gui_runs/20261002-123100_cassegrain")
        cs = sp.cases()
        self.assertEqual([c.R for c in cs], sorted(sd["distances_m"]))
        self.assertEqual([c.label for c in cs], ["%g m" % d for d in sorted(sd["distances_m"])])
        self.assertTrue(all(c.psi == 0.0 and c.factor == 1.0 and not c.slant for c in cs))


class InvalidInputs(unittest.TestCase):
    def bad(self, **kw):
        with self.assertRaises(ValueError):
            slant(**kw).validate()

    def test_envelope_errors(self):
        self.bad(slant_ranges_m=[20e3])                                       # angles missing
        self.bad(slant_angles_deg=[10.0])                                     # ranges missing
        self.bad(rectenna_headings_deg=[0.0])                                 # headings alone
        self.bad(slant_ranges_m=[20e3], slant_angles_deg=[10.0], rectenna_headings_deg=[])
        self.bad(slant_ranges_m=[0.0], slant_angles_deg=[10.0])
        self.bad(slant_ranges_m=[-1e3], slant_angles_deg=[10.0])
        self.bad(slant_ranges_m=[20e3], slant_angles_deg=[-1.0])
        self.bad(slant_ranges_m=[20e3], slant_angles_deg=[90.0])
        self.bad(slant_ranges_m=[20e3], slant_angles_deg=[10.0], rectenna_headings_deg=[400.0])
        self.bad(slant_ranges_m=[20e3], slant_angles_deg=[float("nan")])
        self.bad(slant_ranges_m=[20e3] * 21, slant_angles_deg=[10.0])         # per-list limit
        self.bad(slant_ranges_m=[20e3], slant_angles_deg=[10.0], altitudes_m=[20e3], ground_offsets_m=[0.0])
        with self.assertRaises(ValueError):                                   # envelope needs the slant geometry
            Spec(power_w=1e3, freq_hz=5.8e9, distances_m=[1e3], antenna="offset", slant_ranges_m=[20e3],
                 slant_angles_deg=[10.0]).validate()

    def test_old_path_cap_still_applies(self):
        self.bad(altitudes_m=[15e3 + 100 * i for i in range(10)], ground_offsets_m=[100.0 * i for i in range(7)])

    def test_settings_search_and_physics_options(self):
        for m in ("coarse", "refine", "dense"):
            self.assertEqual(slant(altitudes_m=[20e3], ground_offsets_m=[0.0], settings_search=m).validate()
                             .settings_search, m)
        self.bad(altitudes_m=[20e3], ground_offsets_m=[0.0], settings_search="fine")
        ok = slant(altitudes_m=[20e3], ground_offsets_m=[0.0], horn_input_radius_m=44.418e-3 / 2, main_f_over_d=0.35,
                   sub_diameter_m=3.5).validate()
        self.assertAlmostEqual(ok.horn_input_radius_m, 0.022209)
        for k in ("horn_input_radius_m", "main_f_over_d", "sub_diameter_m"):
            for v in (0.0, -1.0, float("inf"), "1"):
                self.bad(altitudes_m=[20e3], ground_offsets_m=[0.0], **{k: v})
