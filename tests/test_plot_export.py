"""Matplotlib plot export validation: line, bar and heatmap PNGs."""
import importlib.util
import os
import shutil
import tempfile
import unittest

from reflector_design.beamdesign import plot_export

HAS_PLOT_DEPS = importlib.util.find_spec("matplotlib") is not None and importlib.util.find_spec("mplhep") is not None


@unittest.skipUnless(HAS_PLOT_DEPS, "install beamdesign[plots] to test PNG exports")
class MatplotlibPlotExport(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.folder, ignore_errors=True)

    def assert_png(self, plot):
        result = plot_export.export_plot(self.folder, plot)
        path = os.path.join(self.folder, result["path"])
        with open(path, "rb") as fh:
            self.assertEqual(fh.read(8), b"\x89PNG\r\n\x1a\n")
        self.assertGreater(result["bytes"], 10_000)
        return result

    def test_line_series_and_deterministic_overwrite(self):
        plot = {"kind": "line", "title": "Density vs range", "xlabel": "Range (m)", "ylabel": "Density (W/m²)",
                "x": {"min": 0, "max": 3}, "y": {"min": 0},
                "series": [{"name": "Primary", "pts": [[1, 2], [2, 4]]},
                           {"name": "Reference", "pts": [[1, 3], [2, 2]], "dash": True}]}
        first = self.assert_png(plot)
        second = self.assert_png(plot)
        self.assertEqual(first["name"], second["name"])
        self.assertEqual(len(plot_export.list_files(self.folder)), 1)
        self.assertEqual(plot_export.PALETTE[0], "#6a4c93")

    def test_bar_plot(self):
        result = self.assert_png({"kind": "bars", "title": "Loss budget", "xlabel": "Loss (dB)",
                                 "items": [{"label": "Surface", "value": 0.3}, {"label": "Supports", "value": 0.1, "marker": 0.2}]})
        self.assertTrue(result["name"].startswith("loss_budget_"))

    def test_continuous_and_band_heatmaps(self):
        base = {"kind": "heatmap", "title": "Rectenna density", "xlabel": "x (m)", "ylabel": "y (m)",
                "x": [-1, 0, 1], "y": [-1, 0, 1], "values": [[1, 4, 1], [4, 8, 4], [1, 4, 1]],
                "vmin": 0, "vmax": 10, "band": [3, 6], "outline": [[-1, -1], [1, -1], [1, 1], [-1, 1]]}
        continuous = self.assert_png(dict(base, mode="continuous"))
        band = self.assert_png(dict(base, mode="band"))
        self.assertNotEqual(continuous["name"], band["name"])

    def test_rejects_mismatched_heatmap_dimensions(self):
        with self.assertRaisesRegex(ValueError, "dimensions"):
            plot_export.export_plot(self.folder, {"kind": "heatmap", "x": [0, 1], "y": [0, 1], "values": [[1]]})
