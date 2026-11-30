"""The one outer design search (refactor task T8): core.Adapter.choice_space and designer._search.

Behaviour preservation against the per-type stage code it replaced was checked by running designer.design() before
and after on small specs of every type (T8 report); tests/test_golden_designs.py pins the evaluations. The checks here
are properties of the search that follow from its definition, not values copied from the code's output:
  * the stage lists per type (three for the offset duals, one when the horn is not searched or searched jointly);
  * stage 1 uses the listed flare closest to S_REF = 0.12;
  * the generic loop: stage 1 on every dish, later stages only on dishes with a feasible result, choices already
    evaluated on a dish are not re-evaluated, duplicates within a stage are kept, stages run in order;
  * horn_of per choice layout, and the fan beam's tau-floor aperture area pi D^2 / (4 aspect).
"""
import math
import unittest
from unittest import mock

from reflector_design.beamdesign import em
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign import designer


def _spec(antenna, **kw):
    kw.setdefault("freq_hz", 5.8e9)
    kw.setdefault("power_w", 200.0)
    kw.setdefault("distances_m", [20.0])
    return Spec(antenna=antenna, **kw)


class ChoiceSpaceTest(unittest.TestCase):
    def setUp(self):
        em.set_frequency(5.8e9)

    def test_stage_counts(self):
        for antenna, n in (("offset", 2), ("offset_fanbeam", 2), ("offset_gregorian", 3), ("offset_cassegrain", 3),
                           ("cassegrain", 2), ("cassegrain_shaped", 2), ("ring_focus", 2), ("cassegrain_vertex", 1)):
            sp = _spec(antenna, horn_search=True)
            self.assertEqual(len(designer._space(sp).choice_space(sp)), n, antenna)
            sp = _spec(antenna, horn_search=False)
            self.assertEqual(len(designer._space(sp).choice_space(sp)), 1, antenna)

    def test_no_horn_search_is_the_default_design(self):
        for antenna in ("offset", "offset_fanbeam", "offset_gregorian", "ring_focus", "cassegrain_shaped"):
            sp = _spec(antenna, horn_search=False)
            (stage,) = designer._space(sp).choice_space(sp)
            self.assertEqual(stage(sp, 1.0, [], None), [None], antenna)

    def test_stage1_reference_flare(self):
        # |0.08 - 0.12| = 0.04 < |0.20 - 0.12| = 0.08: every stage-1 horn has S = 0.08
        sp = _spec("offset", horn_search=True, horn_S=[0.20, 0.08], horn_theta0_deg=[32.0], horn_tapers_db=[10.0, 14.0])
        chs = designer._space(sp).stage1(sp, 1.0, [], None)
        self.assertEqual(chs, [(32.0, 10.0, 0.08), (32.0, 14.0, 0.08)])

    def test_horn_of(self):
        sp = lambda a: designer._space(_spec(a))
        self.assertEqual(sp("cassegrain").horn_of(("equal_blockage", 0.0)), (32.0, 18.0, 0.12))   # make_raised default
        self.assertEqual(sp("cassegrain").horn_of(("kildal", 1.0, 26.0, 14.0, 0.08)), (26.0, 14.0, 0.08))
        self.assertEqual(sp("cassegrain_vertex").horn_of((22, 10.0, 0.08, 1.0)), (22, 10.0, 0.08))
        self.assertEqual(sp("cassegrain_shaped").horn_of((26.0, 14.0, 0.08, 3.0)), (26.0, 14.0, 0.08))
        self.assertEqual(sp("offset_gregorian").horn_of((26.0, 14.0, 0.08, 2)), (26.0, 14.0, 0.08))
        self.assertEqual(sp("offset_fanbeam").horn_of((26.0, 14.0, 3.0, 0.0)), (26.0, 14.0, 3.0, 0.0))
        self.assertIsNone(sp("offset").horn_of(None))

    def test_fanbeam_aperture_area(self):
        sp = _spec("offset_fanbeam")
        self.assertAlmostEqual(designer._space(sp).aperture_area(sp, 4.0, (26.0, 14.0, 2.0, 0.0)), math.pi * 2.0)   # ellipse 4 m x 2 m
        self.assertIsNone(designer._space(_spec("offset")).aperture_area(sp, 4.0, None))


class GenericLoopTest(unittest.TestCase):
    """designer._search with a fake choice space and a fake evaluator (no physics)."""

    def setUp(self):
        self.calls = []

        def fake_run(jobs, workers, say=None):
            self.calls.append([(D, ch) for _, D, ch in jobs])
            # choice ("bad", ...) is infeasible; the others cover 50 % with power = the choice's number
            return [dict(D=D, choice=ch, error="x") if ch[0] == "bad" else
                    dict(D=D, choice=ch, mean=50.0, eta=0.5, rows=[dict(inband_pct=50.0, source_W=float(ch[1]))])
                    for _, D, ch in jobs]

        def stage1(spec, D, tried, merit):
            assert tried == []
            return [("bad", 0)] if D == 2.0 else [("a", 3), ("a", 1)]

        def stage2(spec, D, tried, merit):
            best = max(tried, key=merit)["choice"]       # already tried on this dish: dropped
            return [best, ("a", 3), ("b", 2), ("b", 2), ("bad", 0)]

        class Space:
            @staticmethod
            def choice_space(spec):
                return [stage1, stage2]

        for name, fake in (("_run", fake_run), ("_space", lambda spec: Space)):
            patcher = mock.patch.object(designer, name, fake)
            patcher.start()
            self.addCleanup(patcher.stop)

    def test_loop(self):
        sp = _spec("offset", coverage_target_pct=80.0)
        res = designer._search(sp, [1.0, 2.0], lambda msg: None)
        # stage 1 on both dishes; stage 2 only on dish 1 (dish 2 has no feasible result), without the choices
        # already tried there, keeping the within-stage duplicate
        self.assertEqual(self.calls, [[(1.0, ("a", 3)), (1.0, ("a", 1)), (2.0, ("bad", 0))],
                                      [(1.0, ("b", 2)), (1.0, ("b", 2)), (1.0, ("bad", 0))]])
        self.assertEqual(len(res), 6)
        self.assertTrue(all("required_source_W" in r for r in res[:2]))    # stage-1 results ranked with power_need
