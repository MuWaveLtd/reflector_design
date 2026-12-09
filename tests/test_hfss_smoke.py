import json
import csv

import pytest

from validation.hfss.cassegrain_smoke import _create_geometry, _create_port_backshort, _load_inputs
from validation.hfss.cassegrain_phase1_reference import (
    _create_febi_shell,
    _export_power_density_csv,
)


def _design_file(tmp_path):
    design = {
        "spec": {"antenna": "cassegrain"},
        "geometry": {},
        "horn": {},
        "near_field_setup": {"size_mm": 2000.0, "spacing_mm": 25.9},
        "operating": [
            {"range_m": 5.0, "nf_x_mm": 0.0, "nf_y_mm": 0.0, "nf_z_mm": 5178.57, "horn_W": 160.6},
            {"range_m": 10.0, "nf_x_mm": 0.0, "nf_y_mm": 0.0, "nf_z_mm": 10178.57, "horn_W": 150.0},
        ],
    }
    path = tmp_path / "design.json"
    path.write_text(json.dumps(design), encoding="utf-8")
    return path


def test_load_inputs_selects_requested_operating_range(tmp_path):
    design, _, _, _, row = _load_inputs(_design_file(tmp_path), 10.0)

    assert design["spec"]["antenna"] == "cassegrain"
    assert row["range_m"] == 10.0
    assert row["horn_W"] == 150.0


def test_load_inputs_rejects_range_not_in_design(tmp_path):
    with pytest.raises(ValueError, match="must match exactly one operating row"):
        _load_inputs(_design_file(tmp_path), 7.5)


def test_create_geometry_applies_operating_subreflector_offset():
    class Editor:
        def __init__(self):
            self.surfaces = []

        def CreateEquationSurface(self, parameters, _attributes):
            self.surfaces.append(parameters)

        def CreateCircle(self, _parameters, _attributes):
            pass

    editor = Editor()
    geometry = {
        "primary_diameter": {"mm": 1000.0},
        "primary_hole_radius": {"mm": 22.7519},
        "primary_focal_length": {"mm": 350.0},
        "sub_diameter": {"mm": 220.0},
        "sub_vertex_height": {"mm": 291.938},
        "hyperbola_a": {"mm": 31.192},
        "hyperbola_b": {"mm": 83.626},
    }
    horn = {
        "mouth_height_above_main_vertex": {"mm": 185.221},
        "aperture_radius": {"mm": 46.5444},
        "waveguide_radius": {"mm": 17.7519},
        "flare_length": {"mm": 103.9289},
        "waveguide_length": {"mm": 24.9352},
    }

    _create_geometry(editor, geometry, horn, dz_sub_mm=57.991)

    subreflector = editor.surfaces[1]
    sub_z = subreflector[subreflector.index("ZuvFunction:=") + 1]
    assert sub_z.startswith("349.929000mm+")
    assert geometry["sub_vertex_height"]["mm"] == 291.938


def test_febi_shell_uses_positive_sections_for_compact_horn():
    class Editor:
        def __init__(self):
            self.sections = []

        def CreateCylinder(self, parameters, _attributes):
            self.sections.append(parameters)

        def CreateCone(self, parameters, _attributes):
            self.sections.append(parameters)

        def Unite(self, _selections, _parameters):
            pass

    editor = Editor()
    horn = {
        "mouth_height_above_main_vertex": {"mm": 185.221},
        "waveguide_radius": {"mm": 17.7519},
        "waveguide_length": {"mm": 24.9352},
        "flare_length": {"mm": 103.9289},
        "aperture_radius": {"mm": 46.5444},
    }
    geometry = {"primary_focal_length": {"mm": 350.0}}

    _create_febi_shell(editor, horn, geometry, 5.79)

    heights = [
        float(parameters[parameters.index("Height:=") + 1][:-2])
        for parameters in editor.sections
        if "Height:=" in parameters
    ]
    assert len(heights) == 3
    assert all(height > 0 for height in heights)


def test_febi_shell_rejects_long_horn_that_cannot_clear_primary():
    class Editor:
        def CreateCylinder(self, _parameters, _attributes):
            raise AssertionError("invalid FE-BI shell must be rejected before geometry creation")

    horn = {
        "mouth_height_above_main_vertex": {"mm": 158.2508},
        "waveguide_radius": {"mm": 17.7519},
        "waveguide_length": {"mm": 24.9352},
        "flare_length": {"mm": 205.2757},
        "aperture_radius": {"mm": 60.6918},
    }

    with pytest.raises(ValueError, match="clearance constraints"):
        _create_febi_shell(Editor(), horn, {"primary_focal_length": {"mm": 350.0}}, 5.79)


def test_port_backshort_is_behind_port_and_fills_waveguide():
    # The earlier auto-cap sat on the +z (horn) side and sealed the horn; the backshort must be at -z.
    class Editor:
        def CreateCylinder(self, parameters, attributes):
            self.parameters, self.attributes = parameters, attributes

    def value(parameters, key):
        return float(parameters[parameters.index(key) + 1][:-2])

    editor = Editor()
    _create_port_backshort(editor, 56.3569, 17.7519)

    bottom = value(editor.parameters, "ZCenter:=")
    top = bottom + value(editor.parameters, "Height:=")
    assert top == pytest.approx(56.3569)
    assert bottom < 56.3569
    assert value(editor.parameters, "Radius:=") == pytest.approx(17.7519)
    assert editor.attributes[editor.attributes.index("MaterialValue:=") + 1] == '"pec"'


def _poynting_ffd(path, z_values=(5.0, 5.0, 5.0, 5.0)):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            (
                "Variation", "X", "Y", "Z", "Poyntingx(mag ang)",
                "Poyntingy(mag ang)", "Poyntingz(mag ang)",
            )
        )
        writer.writerow(("Frequencies 1",))
        for (x, y), z in zip(((-1, -1), (-1, 1), (1, -1), (1, 1)), z_values):
            writer.writerow(("Freq='5.79GHz'", x, y, z, "3 0", "4 0", "10 1.0471975512"))


def test_export_power_density_uses_real_poynting_component_and_plane_normal(tmp_path):
    poynting = tmp_path / "poynting.ffd"
    output = tmp_path / "density.csv"
    _poynting_ffd(poynting)

    summary = _export_power_density_csv(poynting, output)

    with output.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    assert summary == {"samples": 4, "normal_axis": "z", "min_W_m2": pytest.approx(5), "max_W_m2": pytest.approx(5)}
    assert len(rows) == 4
    assert all(float(row["normal_power_density_W_m2"]) == pytest.approx(5) for row in rows)


def test_export_power_density_rejects_non_axis_aligned_monitor(tmp_path):
    poynting = tmp_path / "poynting.ffd"
    _poynting_ffd(poynting, z_values=(3.0, 5.0, 5.0, 7.0))

    with pytest.raises(ValueError, match="axis-aligned near-field plane"):
        _export_power_density_csv(poynting, tmp_path / "density.csv")


def test_feasibility_flags_large_dish_and_unsupported_antenna():
    from validation.hfss.run_hfss import feasibility, to_windows

    def design(antenna, dish_mm, size_mm):
        return {
            "spec": {"antenna": antenna},
            "wavelength_mm": 51.7,
            "frequency_GHz": 5.8,
            "geometry": {"primary_diameter": {"mm": dish_mm}, "sub_diameter": {"mm": 220.0}},
            "near_field_setup": {"size_mm": size_mm, "spacing_mm": 25.9},
            "operating": [{"range_m": 5.0, "horn_W": 100.0}],
        }

    assert feasibility(design("cassegrain", 1000.0, 2000.0))["problems"] == []
    large = design("cassegrain", 35000.0, 70000.0)
    assert len(feasibility(large, primary_method="ie")["problems"]) == 2
    assert len(feasibility(large)["problems"]) == 1  # SBR+ primary: only the dense monitor blocks
    assert feasibility(large, near_size_mm=6000.0, near_spacing_mm=100.0)["problems"] == []
    assert "not supported" in feasibility(design("gregorian", 1000.0, 2000.0))["problems"][0]
    assert to_windows("/mnt/c/temp/x") == "C:\\temp\\x"
