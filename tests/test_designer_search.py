"""Spec.settings_search in the designer (refactor task T6): "refine" / "dense" re-score the final design (and, in
design(), each dish's best candidate) with search.make_search; "coarse" is today's behaviour (tests/test_golden_designs.py
pins that bit for bit, including the finalise goldens).

The checks here are properties that hold whatever the numbers are, not values copied from the code's output:
  * a search starts at the coarse best setting and moves only to a strictly better rank key, so under the coverage
    objective (rank = in-band share first) no row loses in-band share;
  * the design.json "settings_search" block is present only when the mode is not "coarse" (additive key);
  * an adapter without search axes (the single offset dish) is not searched: its rows equal the coarse rows.
The numerical gate (35 m offset Cassegrain slant study vs designs/slant_scan/dense.json) is too slow for the suite and
is recorded in the T6 report instead.
"""
import json
import os
import unittest

import pytest

from reflector_design.tests.helpers import ROOT, requires_design
from reflector_design.beamdesign import designer

pytestmark = pytest.mark.slow


def _load(folder):
    with open(os.path.join(ROOT, "designs", folder, "design.json"), encoding="utf-8") as fh:
        return json.load(fh)


def _run(folder, mode):
    return designer.evaluate_existing(_load(folder), dict(settings_search=mode, workers=1))


@requires_design("designs/phase1_final_1m_5-25m_200W/cassegrain_vertex", "designs/phase1_final_1m_5-25m_200W/offset")
class SettingsSearchTest(unittest.TestCase):
    def test_dense_never_worse_than_coarse(self):
        folder = "phase1_final_1m_5-25m_200W/cassegrain_vertex"       # axisymmetric, one sub axis, ~1 s coarse
        coarse, dense = _run(folder, "coarse"), _run(folder, "dense")
        self.assertNotIn("settings_search", coarse)
        self.assertEqual(dense["settings_search"]["mode"], "dense")
        self.assertEqual(dense["settings_search"]["objective"], designer.SEARCH_OBJECTIVE)
        self.assertEqual(list(coarse), [k for k in dense if k != "settings_search"])     # key order kept
        self.assertEqual(coarse["spec"]["sizing_objective"], "coverage")   # rank = (in-band share, rectenna power)
        for c, d in zip(coarse["operating"], dense["operating"]):
            self.assertEqual(list(c), list(d))                                          # row key order kept
            self.assertGreaterEqual(d["inband_pct"], c["inband_pct"])

    def test_no_axes_no_search(self):
        folder = "phase1_final_1m_5-25m_200W/offset"                  # horn slide adapter declares no axes
        coarse, dense = _run(folder, "coarse"), _run(folder, "dense")
        strip = lambda rows: [{k: v for k, v in r.items() if k not in ("beam", "map")} for r in rows]
        self.assertEqual(strip(coarse["operating"]), strip(dense["operating"]))
