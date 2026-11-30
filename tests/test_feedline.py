"""Feed-line loss model (beamdesign/feedline.py) against published waveguide attenuation."""
import math, unittest

from reflector_design.beamdesign import feedline as fl

FT100 = 30.48                                             # m per 100 ft


class Attenuation(unittest.TestCase):
    def test_rect_te10_vs_atm_table(self):
        """ATM 'Rectangular waveguide information', theoretical attenuation, band edges, dB/100 ft."""
        for wg, mat, f, ref in [("WR159", "copper", 4.90e9, 1.533), ("WR159", "copper", 7.05e9, 1.160),
                                ("WR159", "aluminium_6061", 4.90e9, 2.334), ("WR159", "aluminium_6061", 7.05e9, 1.744),
                                ("WR187", "copper", 5.85e9, 0.967), ("WR229", "copper", 4.90e9, 0.671),
                                ("WR284", "copper", 3.95e9, 0.508)]:
            with self.subTest(wg=wg, mat=mat, f=f):
                got = fl.rect_te10_db_per_m(f, *fl.RECT[wg], fl.SIGMA[mat]) * FT100
                self.assertAlmostEqual(got / ref, 1.0, delta=0.015)

    def test_circ_te11_alternative_form(self):
        """Same loss written as Rs/(a eta sqrt(1-(fc/f)^2)) ((fc/f)^2 + 1/(p'^2-1)) (Balanis, Advanced EM, Ch. 9)."""
        f, a, s = 5.79e9, 0.02, fl.SIGMA["copper"]
        fc = fl.P11 * fl.C0 / (2 * math.pi * a)
        ref = fl.surface_resistance(f, s) / (a * fl.ETA0 * math.sqrt(1 - (fc / f) ** 2)) \
            * ((fc / f) ** 2 + 1 / (fl.P11 ** 2 - 1)) * fl.NP_DB
        self.assertAlmostEqual(fl.circ_te11_db_per_m(f, a, s) / ref, 1.0, delta=1e-9)

    def test_roughness_and_mode_ordering(self):
        f, s = 5.79e9, fl.SIGMA["copper"]
        self.assertEqual(fl.roughness_factor(f, s, 0.0), 1.0)
        self.assertAlmostEqual(fl.roughness_factor(f, s, 1e-4), 2.0, delta=1e-3)
        r = 0.05                                          # oversized: HE11 < TE11 < WR187 TE10
        self.assertLess(fl.corrugated_he11_db_per_m(f, r, s), fl.circ_te11_db_per_m(f, r, s))
        self.assertLess(fl.circ_te11_db_per_m(f, r, s), fl.rect_te10_db_per_m(f, *fl.RECT["WR187"], s))

    def test_peak_field_and_heat(self):
        """75 kW CW in WR187: ~3.6 kV/cm matched, far below ~30 kV/cm air breakdown; ~1 % of the power per metre."""
        e = fl.te10_peak_field(75e3, 5.79e9, *fl.RECT["WR187"])
        self.assertTrue(3.3e5 < e < 3.9e5, e)
        self.assertAlmostEqual(fl.te10_peak_field(75e3, 5.79e9, *fl.RECT["WR187"], 1.5) / e, 1.2, delta=1e-9)
        self.assertAlmostEqual(fl.heat_w_per_m(1.0, 10 * math.log10(2)), 0.5, delta=1e-12)


class Budget(unittest.TestCase):
    def test_sum_and_ordering(self):
        for (lay, name), v in fl.table().items():
            with self.subTest(layout=lay, option=name):
                self.assertTrue(v[0] < v[1] < v[2], v)
        g, m, end = fl.OPTIONS["circ TE11 100 mm Al 6061"]
        tot, items = fl.layout_loss(5.79e9, "tower_base", g, m, fl.RMS[1], 1, end_m=end)
        self.assertAlmostEqual(tot, sum(items.values()), delta=1e-12)
        L = fl.LAYOUTS["tower_base"]
        lengths = [float(k.split()[-2]) for k in items if k.endswith(" m")]
        self.assertAlmostEqual(sum(lengths), L["length_m"], delta=1e-9)   # the guide is counted once over the run
        self.assertEqual(items["4 x bend"], 4 * fl.COMPONENTS["bend"][1])
