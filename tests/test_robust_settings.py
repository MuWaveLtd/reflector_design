"""Robust focus settings in the design search (Spec.settings_objective / robust_delta_db, core.robust_operating) and the
margins analysis of a saved design (beamdesign/margins.py).

Independent checks: the robust operating power of a log-uniform beam against its closed form (the least power whose
target window sits inside the band narrowed by delta at each edge); the definition itself (one set of >= target cells in
band at P x 10^(+-delta/10)) checked on the designer's own output by direct counting; ordering identities of the margins
(least <= level hold <= robust; adding pointing or sub error never lowers the power)."""
import json, math, os, shutil, tempfile, unittest

import numpy as np

from reflector_design.beamdesign import core, designer, margins
from reflector_design.tests.helpers import ROOT, make_spec, requires_design
from reflector_design.beamdesign import tolerance
from reflector_design.beamdesign import robust as RB
from reflector_design.beamdesign.nearfield import Rectenna

CV_REL = "designs/phase1_final_1m_5-25m_200W/cassegrain_vertex"                         # a golden design (axisymmetric)
CV = os.path.join(ROOT, CV_REL)


def base_spec(**kw):
    sp = dict(antenna="offset", sizing_objective="min_power", coverage_target_pct=80.0, s_lo=25.0, s_hi=40.0)
    sp.update(kw)
    return make_spec(**sp)          # Phase 3 defaults: 200 W, 5.8 GHz, 10 m, 0.75 dB


class SpecOptions(unittest.TestCase):
    def test_validation(self):
        base_spec(settings_search="dense", settings_objective="robust").validate()
        base_spec(settings_search="refine", settings_objective="margin", robust_delta_db=0.5).validate()
        for bad in (dict(settings_objective="robust"),                              # coarse search: rejected
                    dict(settings_search="dense", settings_objective="best"),
                    dict(settings_search="dense", settings_objective="robust", robust_delta_db=-0.1),
                    dict(settings_search="dense", settings_objective="robust", robust_delta_db=float("nan"))):
            with self.assertRaises(ValueError, msg=bad):
                base_spec(**bad).validate()

    def test_default_is_rank(self):
        self.assertEqual(base_spec().settings_objective, "rank")
        self.assertEqual(designer._search_objective(base_spec()), ("rank", {}))
        sp = base_spec(settings_search="dense", settings_objective="margin")
        self.assertEqual(designer._search_objective(sp), ("robust", dict(delta_db=0.25, p_budget=sp.p_horn_max)))


class _Field:
    """A stand-in field: fixed densities per horn W at every rectenna cell."""
    def __init__(self, v):
        self.v = list(v)

    def values(self, case):
        return self.v


class RobustOperating(unittest.TestCase):
    def setUp(self):
        self.rect = Rectenna(1.0)                 # 400 cells
        self.n = len(self.rect.cells)
        self.case = type("C", (), dict(factor=1.0))()

    def test_log_uniform_beam_closed_form(self):
        # densities log-uniform over S_dB: every window of k cells spans the same (k-1)/(n-1) S dB, so the least
        # robust power uses the TOP window: P = s_lo 10^(delta/10) / v_(n-k) (0-based sorted), if the window fits
        # in the band narrowed by delta at each edge
        S_dB, delta = 1.2, 0.25
        sp = base_spec(settings_search="dense", settings_objective="robust", robust_delta_db=delta)
        v = 10 ** (np.linspace(-S_dB, 0, self.n) / 10)
        k = math.ceil(0.8 * self.n)
        width = 10 * math.log10(v[-1] / v[self.n - k])
        self.assertLessEqual(width, 10 * math.log10(40 / 25) - 2 * delta)          # fits: a robust power exists
        p_expect = 25.0 * 10 ** (delta / 10) / v[self.n - k]
        ev, cols = core.robust_operating(_Field(v), self.rect, sp, self.case, 1.0)
        self.assertAlmostEqual(ev["p_horn"] / p_expect, 1.0, places=9)
        self.assertTrue(cols["robust_ok"])
        self.assertAlmostEqual(cols["margin_dB"], 10 * math.log10(40 / 25) - width, places=3)
        self.assertAlmostEqual(cols["least_source_W"], round(25.0 / v[self.n - k] * 10 ** 0.075, 1), places=6)
        # the definition: the top k cells stay in [25, 40] at P x 10^(+-delta/10)
        for e in (-delta, delta):
            s = p_expect * 10 ** (e / 10) * v[self.n - k:]
            self.assertTrue(np.all((s >= 25 * (1 - 1e-12)) & (s <= 40 * (1 + 1e-12))))

    def test_no_margin_centres_the_window(self):
        sp = base_spec(settings_search="dense", settings_objective="robust", robust_delta_db=0.25)
        v = 10 ** (np.linspace(-3.0, 0, self.n) / 10)          # 80 % spread 2.4 dB > band 2.04 dB: no robust power
        ev, cols = core.robust_operating(_Field(v), self.rect, sp, self.case, 1.0)
        self.assertFalse(cols["robust_ok"])
        self.assertLess(cols["margin_dB"], 0)
        self.assertIsNone(cols["least_source_W"])               # not even the knife edge reaches 80 %
        self.assertTrue(math.isfinite(ev["p_horn"]))

    def test_over_the_power_limit(self):
        sp = base_spec(power_w=1.0, settings_search="dense", settings_objective="robust")
        v = 10 ** (np.linspace(-1.0, 0, self.n) / 10) * 1e-2
        _, cols = core.robust_operating(_Field(v), self.rect, sp, self.case, 1.0)
        self.assertFalse(cols["robust_ok"])                     # exists, but above power_w

    def test_eval_at_matches_eval_values(self):
        rng = np.random.default_rng(1)
        v = list(rng.uniform(0.5, 1.0, self.n) * 0.05)
        ev = self.rect.eval_values(v, 1e6)
        ev2 = self.rect.eval_at(v, ev["p_horn"])
        for key in ("f_band", "p_horn", "s_min", "s_max", "p_rect", "s_mean"):
            self.assertAlmostEqual(ev2[key], ev[key], places=9, msg=key)


@requires_design(CV_REL)
class DesignerRobust(unittest.TestCase):
    """The robust objective end to end on the 2 m vertex-fed Cassegrain golden (1 focus axis, no pattern steps)."""

    @classmethod
    def setUpClass(cls):
        d = json.load(open(os.path.join(CV, "design.json"), encoding="utf-8"))
        cls.base = d
        cls.ov = dict(settings_search="refine", settings_objective="robust", robust_delta_db=0.25)
        cls.out = designer.evaluate_existing(d, cls.ov)

    def test_rows_and_note(self):
        rows = self.out["operating"]
        self.assertEqual(len(rows), len(self.base["operating"]))
        for r in rows:
            for k in ("least_source_W", "margin_dB", "robust_ok"):
                self.assertIn(k, r)
        self.assertEqual(self.out["settings_search"]["settings_objective"], "robust")
        self.assertEqual(self.out["settings_search"]["objective"], "robust_power")
        self.assertNotIn("least_source_W", self.base["operating"][0])               # rank designs keep their columns

    def test_definition_holds_at_the_reported_power(self):
        T = tolerance.Design(CV, dict(self.ov))
        k, n_ok = tolerance._nominal(T), 0
        for case, r in zip(T.cases, self.out["operating"]):
            if not r["robust_ok"]:
                continue
            n_ok += 1
            s = tuple(r[key] / 1e3 for _, key, _, _ in T.ad.axes)
            v = np.asarray(T.densities(T.field(s, case), case)) * k
            p = r["source_W"] / T.line
            for e in (-0.25, 0.0, 0.25):                                            # level error at the robust power
                self.assertGreaterEqual(T.coverage(v, p * 10 ** (e / 10)), 0.8 - 1e-9, (case.label, e))
            self.assertGreaterEqual(r["source_W"], r["least_source_W"] - 0.11)       # never below the knife edge
        self.assertGreater(n_ok, 0)

    def test_search_never_worse_than_the_rank_setting(self):
        from reflector_design.beamdesign import robust
        T = tolerance.Design(CV)
        k = tolerance._nominal(T)
        for case, r0, r in zip(T.cases, T.rows, self.out["operating"]):
            v0 = np.asarray(T.densities(T.field(T.setting(r0), case), case)) * k
            p0 = robust.score(v0, T.lo, T.hi, T.frac, 0.25)["p_min_tol_w"] * T.line
            if math.isfinite(p0):
                self.assertTrue(r["robust_ok"] or r["source_W"] > T.spec.power_w, case.label)
                self.assertLessEqual(r["source_W"], p0 * (1 + 1e-4) + 0.1, case.label)


@requires_design(CV_REL)
class Margins(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.folder = os.path.join(cls.tmp, "cv")
        shutil.copytree(CV, cls.folder)
        cls.res = margins.analyse(cls.folder, 0.25, (2.5, 5.0), (0.2, 0.5), 8, "saved")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_orderings(self):
        inf = lambda x: math.inf if x is None else x
        for c in self.res["cases"]:
            lp, hold, rob = inf(c["least_kW"]), inf(c["level_hold_kW"]), inf(c["robust_kW"])
            if math.isfinite(lp):
                self.assertGreaterEqual(hold, lp * 10 ** (0.25 / 10) * (1 - 1e-3), c["label"])   # common_power bounds
            self.assertLessEqual(hold, rob * (1 + 1e-3), c["label"])
            self.assertLessEqual(hold, inf(c["pointing_kW"]["2.5"]) * (1 + 1e-6))
            self.assertLessEqual(inf(c["pointing_kW"]["2.5"]), inf(c["pointing_kW"]["5"]) * (1 + 1e-6))
            self.assertLessEqual(inf(c["sub_kW"]["dz_sub"]["0.2"]), inf(c["sub_kW"]["dz_sub"]["0.5"]) * (1 + 1e-6))
            self.assertEqual(c["sub_kW"]["all"], c["sub_kW"]["dz_sub"])              # one axis: all = that axis
            if c["curve"]:
                i0 = c["curve"]["source_kW"].index(min(c["curve"]["source_kW"], key=lambda p: abs(p - c["least_kW"]))) \
                    if c["least_kW"] else None
                if i0 is not None:
                    self.assertGreaterEqual(c["curve"]["inband_pct"][i0], 80.0 - 0.5)

    def test_saved_setting_and_row_power(self):
        rows = json.load(open(os.path.join(CV, "design.json"), encoding="utf-8"))["operating"]
        for c, r in zip(self.res["cases"], rows):
            self.assertAlmostEqual(c["setting_mm"]["dz_sub"], r["dz_sub_mm"], places=2)
            self.assertAlmostEqual(c["row_source_kW"], r["source_W"] / 1e3, places=3)

    def test_cli_writes_json(self):
        from reflector_design.beamdesign.__main__ import main
        self.assertEqual(main(["margins", self.folder, "--mdeg", "2.5", "--sub-mm"]), 0)
        r = margins.load(self.folder)
        self.assertEqual((r["mdeg"], r["sub_mm"]), ([2.5], []))
        self.assertIn("Margins", margins.table(r))

    def test_bad_inputs(self):
        for args in ((-0.1, (5,), (1,), 8, "saved"), (0.25, (0,), (1,), 8, "saved"), (0.25, (5,), (1,), 3, "saved"),
                     (0.25, (5,), (1,), 8, "best")):
            with self.assertRaises(ValueError):
                margins.check_inputs(*args)


class RobustScore(unittest.TestCase):
    def setUp(self):
        self.v = np.geomspace(1e-3, 1e-3 * 10 ** 0.12, 2000)   # log-uniform beam, 1.2 dB total spread

    def test_spread_and_margin(self):
        s = RB.score(self.v, frac=0.8)
        self.assertAlmostEqual(s["spread_db"], 0.96, delta=0.002)          # 80 % of a log-uniform 1.2 dB spread
        self.assertAlmostEqual(s["margin_db"], 10 * math.log10(1.4) - 0.96, delta=0.002)

    def test_centred_power_survives_half_margin(self):
        s = RB.score(self.v, frac=0.8)
        h = 0.49 * s["margin_db"]
        sh, cov = RB.coverage_vs_shift(self.v, s["p_centre_w"], shifts_db=[-h, h])
        self.assertTrue(np.all(cov >= 0.8 - 1e-9))

    def test_min_tolerant_power(self):
        s = RB.score(self.v, frac=0.8, delta_db=0.2)
        sh, cov = RB.coverage_vs_shift(self.v, s["p_min_tol_w"], shifts_db=np.linspace(-0.199, 0.199, 41))
        self.assertTrue(np.all(cov >= 0.8 - 1e-9))
        self.assertLessEqual(s["p_min_tol_w"], s["p_centre_w"] * 1.0001)

    def test_robust_coverage_equals_narrow_band(self):
        s = RB.score(self.v, delta_db=0.25)
        self.assertAlmostEqual(s["robust_cov"], (10 * math.log10(1.4) - 0.5) / 1.2, delta=0.002)
