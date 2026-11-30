"""Smoke test of validation/envelope_study.py (refactor task T7): the 70-case envelope is built through Spec's envelope
lists with the grid it promises, and one axisymmetric case runs through the type-agnostic job. The study itself (both
designs, coarse and dense, minutes) is recorded in the T7 report, not run here.

Independent checks: the case grid is the analytic one (R = 15..24 km, psi = 0..30 deg, altitude = site + R cos psi,
offset = R sin psi), and the labels are unique (rows are joined by label)."""
import json
import math
import os
import unittest

from reflector_design.tests.helpers import ROOT
from reflector_design.validation import envelope_study as ES

CASS = os.path.join(ROOT, ES.DESIGNS["cassegrain"], "design.json")


@unittest.skipUnless(os.path.exists(CASS), "needs designs/compare35_newphysics/cassegrain (local results)")
class EnvelopeStudySmoke(unittest.TestCase):
    def setUp(self):
        with open(CASS, encoding="utf-8") as fh:
            self.d = json.load(fh)

    def test_envelope_grid(self):
        spec = ES.envelope_spec(self.d, "coarse")
        self.assertEqual((spec.freq_hz, spec.line_loss_db), (5.8e9, 0.75))
        cases = spec.cases()
        self.assertEqual(len(cases), 70)
        self.assertEqual(len({c.label for c in cases}), 70)
        site = spec.site_altitude_m
        for i, c in enumerate(cases):
            R, a = 1e3 * (15 + i // 7), math.radians(5 * (i % 7))
            self.assertAlmostEqual(c.R, R, delta=1e-6)
            self.assertAlmostEqual(c.psi, a, delta=1e-12)
            self.assertAlmostEqual(c.altitude, site + R * math.cos(a), delta=1e-6)
            self.assertAlmostEqual(c.offset, R * math.sin(a), delta=1e-6)

    def test_axisym_job_runs(self):
        sd = ES.envelope_spec(self.d, "dense").to_dict()
        sd.update(slant_ranges_m=[20e3], slant_angles_deg=[15.0])
        rows, keys, _ = ES.job((sd, self.d["dish_diameter_m"], self.d["choice"]))
        self.assertEqual(keys, ["dz_sub_mm"])
        (label, row), = rows.items()
        self.assertIn("psi 15.0 deg", label)
        self.assertTrue(0 < row["source_W"] < 1e9 and row["inband_pct"] >= 80.0)
