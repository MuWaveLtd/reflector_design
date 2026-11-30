"""Offset Gregorian / Cassegrain adapter (refactor task T2b). The before/after equality with the pre-refactor
evaluate() is the golden file's job (tests/test_golden_designs.py); this checks the adapter's own contract."""
import unittest

from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.tests.helpers import load_design as load, requires_design


@requires_design("designs/req_oct8/p1_200W_20m")
class OGAdapter(unittest.TestCase):
    def test_bounds_enclose_seeds_and_fixed_focus(self):
        """Every coarse seed lies inside the declared axis bounds (search.py rejects settings outside them); a
        fixed-focus design has the one setting (0, 0) and no pattern search, even when refine is forced."""
        spec, geo, fp, info = load("designs/req_oct8/p1_200W_20m", fixed_focus=False)
        ad = og.adapter(spec, geo, fp, info, refine=True)
        seeds = ad.seeds(ad.cases, True)
        self.assertEqual(len(seeds), len(set(seeds)))
        for s in seeds:
            for x, (_, _, lo, hi) in zip(s, ad.axes):
                self.assertTrue(lo <= x <= hi, (s, ad.axes))
        spec, geo, fp, info = load("designs/req_oct8/p1_200W_20m", fixed_focus=True)
        ad = og.adapter(spec, geo, fp, info, refine=True)
        self.assertEqual((ad.seeds(ad.cases, True), ad.steps(), ad.refine), ([(0.0, 0.0)], (), False))
