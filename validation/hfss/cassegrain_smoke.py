"""Build a native AEDT HFSS model from a beamdesign Cassegrain design.json."""
import argparse
import json
import math
import os
import sys
from pathlib import Path


AEDT_ROOT = os.environ.get("ANSYSEM_ROOT261", r"C:\Program Files\Ansys Inc\v261\AnsysEM")


def _mm(value):
    if isinstance(value, dict):
        return float(value["mm"])
    return float(value)


def _length(value):
    return "%.6fmm" % float(value)


def _parameter(value):
    return "%.6f" % float(value)


def _attributes(name, material="copper", solve_inside=False):
    return [
        "NAME:Attributes",
        "Name:=", name,
        "Flags:=", "",
        "Color:=", "(143 175 143)",
        "Transparency:=", 0,
        "PartCoordinateSystem:=", "Global",
        "UDMId:=", "",
        "MaterialValue:=", '"%s"' % material,
        "SolveInside:=", solve_inside,
    ]


def _equation_surface(editor, name, x, y, z, u_start, u_end):
    editor.CreateEquationSurface(
        [
            "NAME:EquationBasedSurfaceParameters",
            "XuvFunction:=", x,
            "YuvFunction:=", y,
            "ZuvFunction:=", z,
            "uStart:=", u_start,
            "uEnd:=", u_end,
            "vStart:=", "0",
            "vEnd:=", "2*pi",
            "Version:=", 1,
        ],
        _attributes(name),
    )


def _operating_row(design, range_m):
    rows = design.get("operating", [])
    if not rows:
        raise ValueError("design.json has no operating rows")
    if range_m is None:
        return rows[0]
    matches = [row for row in rows if math.isclose(float(row["range_m"]), range_m, abs_tol=1e-6)]
    if len(matches) != 1:
        raise ValueError("range %.6g m must match exactly one operating row" % range_m)
    return matches[0]


PORT_BACKSHORT_THICKNESS_MM = 2.0


def _create_port_backshort(editor, port_z, waveguide_radius):
    """PEC disk directly behind (-z of) the wave port so the port drives the horn.

    Do not use AutoCreatePECCapForWavePort here: with Flip Side False it sealed the horn side of this
    port (the source became an open waveguide radiating at the primary vertex), and with Flip Side True
    its 0.1 mm cap made the AEDT 2026 R1 mesher fail, as did a backshort overhanging the waveguide.
    The mesher accepts the metal when its side wall is flush with the waveguide sheet, so
    _create_geometry extends HornWaveguide down to the backshort's bottom face.
    """
    editor.CreateCylinder(
        [
            "NAME:CylinderParameters",
            "XCenter:=", "0mm",
            "YCenter:=", "0mm",
            "ZCenter:=", _length(port_z - PORT_BACKSHORT_THICKNESS_MM),
            "Radius:=", _length(waveguide_radius),
            "Height:=", _length(PORT_BACKSHORT_THICKNESS_MM),
            "WhichAxis:=", "Z",
            "NumSides:=", "0",
        ],
        _attributes("PortBackshort", material="pec"),
    )


def _load_inputs(path, range_m):
    with open(path, encoding="utf-8") as stream:
        design = json.load(stream)
    if design.get("spec", {}).get("antenna") not in ("cassegrain", "cassegrain_vertex"):
        raise ValueError("this smoke script only supports Cassegrain design.json files")
    geometry = design["geometry"]
    horn = design["horn"]
    near = design["near_field_setup"]
    row = _operating_row(design, range_m)
    if not all(key in row for key in ("nf_x_mm", "nf_y_mm", "nf_z_mm", "horn_W")):
        raise ValueError("selected operating row must include near-field coordinates and horn_W")
    if float(near["size_mm"]) <= 0 or float(near["spacing_mm"]) <= 0:
        raise ValueError("near-field size and spacing must be positive")
    return design, geometry, horn, near, row


def _create_geometry(editor, geometry, horn, dz_sub_mm=0.0):
    dish_radius = _mm(geometry["primary_diameter"]) / 2
    hole_radius = _mm(geometry["primary_hole_radius"])
    focal_length = _mm(geometry["primary_focal_length"])
    sub_radius = _mm(geometry["sub_diameter"]) / 2
    sub_vertex = _mm(geometry["sub_vertex_height"]) + float(dz_sub_mm)
    hyperbola_a = _mm(geometry["hyperbola_a"])
    hyperbola_b = _mm(geometry["hyperbola_b"])

    _equation_surface(
        editor,
        "Primary",
        "(_u*1mm)*cos(_v)",
        "(_u*1mm)*sin(_v)",
        "(_u*1mm)^2/(4*%.6fmm)" % focal_length,
        _parameter(hole_radius),
        _parameter(dish_radius),
    )
    _equation_surface(
        editor,
        "Subreflector",
        "(_u*1mm)*cos(_v)",
        "(_u*1mm)*sin(_v)",
        "%.6fmm+%.6fmm*(sqrt(1+((_u*1mm)/%.6fmm)^2)-1)"
        % (sub_vertex, hyperbola_a, hyperbola_b),
        "0",
        _parameter(sub_radius),
    )

    mouth_z = float(horn["mouth_height_above_main_vertex"]["mm"])
    aperture_radius = _mm(horn["aperture_radius"])
    waveguide_radius = _mm(horn["waveguide_radius"])
    flare_length = _mm(horn["flare_length"])
    waveguide_length = _mm(horn["waveguide_length"])
    flare_start = mouth_z - flare_length
    port_z = flare_start - waveguide_length

    # PEC sheets are sufficient for this first ideal-conductor smoke model.
    _equation_surface(
        editor,
        "HornFlare",
        "(%.6fmm+(%.6fmm-%.6fmm)*(_u*1mm)/%.6fmm)*cos(_v)"
        % (waveguide_radius, aperture_radius, waveguide_radius, flare_length),
        "(%.6fmm+(%.6fmm-%.6fmm)*(_u*1mm)/%.6fmm)*sin(_v)"
        % (waveguide_radius, aperture_radius, waveguide_radius, flare_length),
        "%.6fmm+_u*1mm" % flare_start,
        "0",
        _parameter(flare_length),
    )
    _equation_surface(
        editor,
        "HornWaveguide",
        "%.6fmm*cos(_v)" % waveguide_radius,
        "%.6fmm*sin(_v)" % waveguide_radius,
        "_u*1mm",
        _parameter(port_z - PORT_BACKSHORT_THICKNESS_MM),
        _parameter(flare_start),
    )

    editor.CreateCircle(
        [
            "NAME:CircleParameters",
            "IsCovered:=", True,
            "XCenter:=", "0mm",
            "YCenter:=", "0mm",
            "ZCenter:=", _length(port_z),
            "Radius:=", _length(waveguide_radius),
            "WhichAxis:=", "Z",
            "NumSegments:=", "0",
        ],
        _attributes("WavePortSheet"),
    )
    return port_z, waveguide_radius


def _assign_boundaries(design, editor, port_z, waveguide_radius):
    boundary_module = design.GetModule("BoundarySetup")
    for name in ("Primary", "Subreflector", "HornFlare", "HornWaveguide"):
        boundary_module.AssignPerfectE(
            [
                "NAME:PEC_" + name,
                "InfGroundPlane:=", False,
                "Objects:=", [name],
                "Faces:=", [],
            ]
        )

    _create_port_backshort(editor, port_z, waveguide_radius)
    faces = [int(face) for face in editor.GetFaceIDs("WavePortSheet")]
    if not faces:
        raise RuntimeError("HFSS did not return a face for the wave-port sheet")
    boundary_module.AssignWavePort(
        [
            "NAME:Port1",
            "Faces:=", faces,
            "NumModes:=", 2,
            "PolarizeEField:=", False,
            "DoDeembed:=", False,
            "DeembedDist:=", "0mm",
            "DoRenorm:=", False,
            "RenormValue:=", "50ohm",
            [
                "NAME:Modes",
                [
                    "NAME:Mode1",
                    "ModeNum:=", 1,
                    "UseIntLine:=", True,
                    [
                        "NAME:IntLine",
                        "Start:=", ["0mm", "0mm", _length(port_z)],
                        "End:=", [_length(waveguide_radius), "0mm", _length(port_z)],
                        "CharImp:=", "Zpi",
                    ],
                ],
                [
                    "NAME:Mode2",
                    "ModeNum:=", 2,
                    "UseIntLine:=", True,
                    [
                        "NAME:IntLine",
                        "Start:=", ["0mm", "0mm", _length(port_z)],
                        "End:=", ["0mm", _length(waveguide_radius), _length(port_z)],
                        "CharImp:=", "Zpi",
                    ],
                ],
            ],
        ]
    )


def _create_region_and_setup(design, editor, frequency_hz, near, row):
    frequency_ghz = frequency_hz / 1e9
    wavelength_mm = 299792458.0 / frequency_hz * 1000
    padding = _length(wavelength_mm)
    editor.CreateRegion(
        [
            "NAME:RegionParameters",
            "+XPaddingType:=", "Absolute Offset",
            "+XPadding:=", padding,
            "-XPaddingType:=", "Absolute Offset",
            "-XPadding:=", padding,
            "+YPaddingType:=", "Absolute Offset",
            "+YPadding:=", padding,
            "-YPaddingType:=", "Absolute Offset",
            "-YPadding:=", padding,
            "+ZPaddingType:=", "Absolute Offset",
            "+ZPadding:=", padding,
            "-ZPaddingType:=", "Absolute Offset",
            "-ZPadding:=", padding,
        ],
        _attributes("Region", material="vacuum", solve_inside=True),
    )
    region_faces = [int(face) for face in editor.GetFaceIDs("Region")]
    if not region_faces:
        raise RuntimeError("HFSS did not return faces for the radiation region")
    design.GetModule("BoundarySetup").AssignRadiation(
        [
            "NAME:Radiation",
            "Faces:=", region_faces,
            "IsFssReference:=", False,
            "IsForPML:=", False,
        ]
    )

    editor.CreateRelativeCS(
        [
            "NAME:RelativeCSParameters",
            "Mode:=", "Axis/Position",
            "OriginX:=", _length(row["nf_x_mm"]),
            "OriginY:=", _length(row["nf_y_mm"]),
            "OriginZ:=", _length(row["nf_z_mm"]),
            "XAxisXvec:=", "1mm",
            "XAxisYvec:=", "0mm",
            "XAxisZvec:=", "0mm",
            "YAxisXvec:=", "0mm",
            "YAxisYvec:=", "1mm",
            "YAxisZvec:=", "0mm",
        ],
        ["NAME:Attributes", "Name:=", "RectennaCS"],
    )

    side_mm = float(near["size_mm"])
    samples = max(2, int(round(side_mm / float(near["spacing_mm"]))) + 1)
    design.GetModule("RadField").InsertNearFieldRectangleSetup(
        [
            "NAME:RectennaPlane",
            "UseCustomRadiationSurface:=", False,
            "Length:=", _length(side_mm),
            "Width:=", _length(side_mm),
            "LengthSamples:=", samples,
            "WidthSamples:=", samples,
            "CoordSystem:=", "RectennaCS",
        ]
    )

    design.GetModule("AnalysisSetup").InsertSetup(
        "HfssDriven",
        [
            "NAME:Setup1",
            "Frequency:=", "%.6fGHz" % frequency_ghz,
            "MaxDeltaS:=", 0.1,
            "MaximumPasses:=", 2,
            "MinimumPasses:=", 1,
            "MinimumConvergedPasses:=", 1,
            "IsEnabled:=", True,
            "BasisOrder:=", 1,
            "UseIterativeSolver:=", True,
            "IterativeResidual:=", 1e-4,
            "SaveRadFieldsOnly:=", False,
            "SaveAnyFields:=", True,
        ],
    )


def _solve_and_set_sources(design, row):
    design.Analyze("Setup1")
    mode_power_w = float(row["horn_W"]) / 2
    design.GetModule("Solutions").EditSources(
        [
            [
                "FieldType:=", "TotalFields",
                "IncludePortPostProcessing:=", True,
                "SpecifySystemPower:=", False,
            ],
            ["Name:=", "Port1:1", "Magnitude:=", "%.9gW" % mode_power_w, "Phase:=", "0deg"],
            ["Name:=", "Port1:2", "Magnitude:=", "%.9gW" % mode_power_w, "Phase:=", "90deg"],
        ]
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--design", required=True, help="beamdesign-generated design.json")
    parser.add_argument("--output", required=True, help="destination .aedt project path")
    parser.add_argument("--range-m", type=float, help="operating-table range to use (default: first row)")
    parser.add_argument("--solve", action="store_true", help="run the one-frequency adaptive solve")
    args = parser.parse_args()

    design_data, geometry, horn, near, row = _load_inputs(args.design, args.range_m)
    if not os.path.isdir(AEDT_ROOT):
        raise FileNotFoundError("AEDT installation not found: %s" % AEDT_ROOT)
    plugin_dir = os.path.join(AEDT_ROOT, "PythonFiles", "DesktopPlugin")
    if plugin_dir not in sys.path:
        sys.path.insert(0, plugin_dir)
    import ScriptEnv
    import PyDesktopPlugin

    PyDesktopPlugin.set_print_except_and_stop_on_invoke_error(False)

    output = Path(args.output).resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    ScriptEnv.InitializeNew(NonGraphical=True)
    try:
        desktop = sys.modules["__main__"].oDesktop
        project = desktop.NewProject()
        project.InsertDesign("HFSS", "CassegrainSmoke", "DrivenModal", "")
        hfss_design = project.GetDesign("CassegrainSmoke")
        if hfss_design is None:
            raise RuntimeError(
                "AEDT did not create the HFSS design; check the HFSS license checkout and AEDT batch log"
            )
        editor = hfss_design.SetActiveEditor("3D Modeler")
        try:
            port_z, waveguide_radius = _create_geometry(
                editor, geometry, horn, float(row.get("dz_sub_mm", 0.0))
            )
        except Exception as exc:
            messages = desktop.GetMessages(project.GetName(), "CassegrainSmoke", 2)
            detail = "; ".join(str(message) for message in messages)
            if detail:
                raise RuntimeError("HFSS geometry creation failed: %s" % detail) from exc
            raise
        try:
            _assign_boundaries(hfss_design, editor, port_z, waveguide_radius)
        except Exception as exc:
            messages = desktop.GetMessages(project.GetName(), "CassegrainSmoke", 2)
            detail = "; ".join(str(message) for message in messages)
            if detail:
                raise RuntimeError("HFSS boundary assignment failed: %s" % detail) from exc
            raise
        _create_region_and_setup(hfss_design, editor, design_data["spec"]["freq_hz"], near, row)
        project.SaveAs(str(output), True)
        if args.solve:
            try:
                _solve_and_set_sources(hfss_design, row)
            except Exception as exc:
                messages = desktop.GetMessages(project.GetName(), "CassegrainSmoke", 2)
                detail = "; ".join(str(message) for message in messages)
                if detail:
                    raise RuntimeError("HFSS solve or source setup failed: %s" % detail) from exc
                raise
            project.SaveAs(str(output), True)
    finally:
        ScriptEnv.Shutdown()

    print("Saved HFSS project:", output)
    print("Operating range: %.6g m; frequency: %.6f GHz" %
          (float(row["range_m"]), float(design_data["frequency_GHz"])))
    print("Subreflector axial offset: %.3f mm" % float(row.get("dz_sub_mm", 0.0)))
    print("Rectenna monitor: %.3f mm square, %d x %d samples, centre (%.3f, %.3f, %.3f) mm" %
          (float(near["size_mm"]),
           max(2, int(round(float(near["size_mm"]) / float(near["spacing_mm"]))) + 1),
           max(2, int(round(float(near["size_mm"]) / float(near["spacing_mm"]))) + 1),
           float(row["nf_x_mm"]), float(row["nf_y_mm"]), float(row["nf_z_mm"])))
    if not args.solve:
        print("Model-only run; no HFSS solve or field export was performed.")


if __name__ == "__main__":
    main()
