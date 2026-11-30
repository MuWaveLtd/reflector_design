"""tolerance.Design re-builds saved designs whose design.json stores "choice": null (offset, fan beam), where the
choice is inferred (designer.infer_choice) instead of tuple(None) raising TypeError."""
import json
import os
import tempfile
import unittest

from reflector_design.beamdesign import tolerance
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign import designer


class NullChoice(unittest.TestCase):
    def test_offset_design_with_null_choice_loads(self):
        spec = Spec(power_w=50000, freq_hz=5.79e9, distances_m=[20e3], antenna="offset", rectenna_side_m=1,
                    rectenna_shape="rectangle", rectenna_height_m=29, dish_diameter_m=30.0, coverage_target_pct=90,
                    sizing_objective="coverage", strut_count=3, workers=1).validate()
        d = designer.finalise(spec, 30.0, None)
        self.assertIsNone(d["choice"])                 # the case under test: the offset dish saves no choice
        with tempfile.TemporaryDirectory() as folder:
            with open(os.path.join(folder, "design.json"), "w", encoding="utf-8") as fh:
                json.dump(d, fh)
            des = tolerance.Design(folder)
        self.assertEqual(des.spec.antenna, "offset")
        self.assertEqual(len(des.cases), len(des.rows))


if __name__ == "__main__":
    unittest.main()
