"""Smoke tests of the trade-study runner validation/trade_study.py (task TS4). Fast (< 1 min).

* design space: the plan §2 points (2 offset types x 2 horns, 4 f/D x 5 sub sizes x 2 horns, 4 shaped subs x 2
  horns = 52), unique keys, fixed inputs set explicitly (5.8 GHz, 0.75 dB, WC175 guide, 25-40 W/m^2, surfaces).
* ranking and pruning on hand-built numbers whose answer is worked out here.
* freeze: the Kildal-sized raised Cassegrain rebuilt from the frozen spec (sub_diameter_m) has the same sub as the
  patched horn-dependent sizing, and that sub is Kildal's d from losses.kildal_optimum (an independent call).
"""
import math
import os
import unittest

from reflector_design.beamdesign import designer
from reflector_design.tests.helpers import ROOT
from reflector_design.validation import trade_study as TS

BASE_OK = os.path.isdir(os.path.join(ROOT, "designs/compare35_newphysics/cassegrain"))


class Points(unittest.TestCase):
    def test_design_space(self):
        pts = TS.points()
        self.assertEqual(len(pts), 4 + 40 + 8)
        self.assertEqual(len({p["key"] for p in pts}), len(pts))
        self.assertEqual([p["antenna"] for p in pts[:4]], ["offset_cassegrain"] * 2 + ["offset_gregorian"] * 2)

    @unittest.skipUnless(BASE_OK, "compare35 base designs not present")
    def test_fixed_inputs(self):
        p = dict(antenna="cassegrain", horn="H1", fd=0.4, sub=3.0)
        s = TS.make_spec(TS.spec_dict(p, [15e3, 24e3], [0.0, 30.0], [0.0, 90.0]))
        self.assertEqual((s.freq_hz, s.line_loss_db, s.horn_input_radius_m), (5.8e9, 0.75, 0.022209))
        self.assertEqual((s.s_lo, s.s_hi, s.coverage_target_pct), (25.0, 40.0, 80.0))
        self.assertEqual((s.surface_rms_main_m, s.surface_rms_sub_m), (0.5e-3, 0.3e-3))
        self.assertEqual((s.horn_type, s.main_f_over_d, s.sub_diameter_m, s.dish_diameter_m), ("conical", 0.4, 3.0, 35.0))
        self.assertEqual(len(s.cases()), 8)


class Ranking(unittest.TestCase):
    def test_rank_key(self):
        F = lambda n, w: {"F2": {"n_feasible": n, "worst_kW": w}}
        order = sorted([F(100, 90.0), F(120, 150.0), F(120, 110.0)], key=TS.rank_key)
        self.assertEqual([(f["F2"]["n_feasible"], f["F2"]["worst_kW"]) for f in order],
                         [(120, 110.0), (120, 150.0), (100, 90.0)])

    def test_prune(self):
        row = lambda k, n, w, h="H1": dict(key=k, antenna="cassegrain", horn=h, n_feasible=n, worst_W=w)
        rows = [row("a", 10, 100e3), row("b", 10, 102e3),       # b within 3 %: kept
                row("c", 9, 120e3),                              # c: > 3 % worse, not the most feasible: dropped
                row("d", 11, 130e3),                             # d: > 3 % worse but the most feasible: kept
                row("e", 8, 200e3, "H2")]                        # only point of its horn: kept
        self.assertEqual(TS.prune(rows), ["a", "b", "d", "e"])

    def test_by_heading(self):
        m = dict(heading_deg=[0.0, 0.0, 90.0, 90.0])
        h = TS.by_heading(m, [50.0, 90.0, 80.0, 84.0])
        self.assertEqual(h["0"], dict(worst_kW=90.0, n_feasible=1, n_cases=2))
        self.assertEqual(h["90"], dict(worst_kW=84.0, n_feasible=2, n_cases=2))


@unittest.skipUnless(BASE_OK, "compare35 base designs not present")
class Freeze(unittest.TestCase):
    def test_kildal_freeze(self):
        from reflector_design.beamdesign import em
        from reflector_design.beamdesign.losses import kildal_optimum
        p = dict(antenna="cassegrain", horn="H2", fd=0.35, sub="kildal")
        sd = TS.spec_dict(p, [20e3], [0.0], [0.0])
        choice = ["kildal", 0.0, 38.0, 16.0, 0.12]
        sd2, ch2 = TS.freeze(p, sd, choice)
        self.assertEqual(ch2[0], "equal_blockage")
        spec = TS.make_spec(sd2)
        geo = designer._build(spec, TS.D_M, tuple(ch2))[0]
        kd = kildal_optimum(TS.D_M, math.radians(38.0), 2 * math.atan(1 / (4 * 0.35)), 10 ** (-16.0 / 10))["d"]
        self.assertAlmostEqual(geo.Ds, kd, delta=1e-6 * kd)
        self.assertAlmostEqual(sd2["sub_diameter_m"], kd, delta=1e-6 * kd)
        self.assertGreater(kd / em.cfg.lam, 10)
