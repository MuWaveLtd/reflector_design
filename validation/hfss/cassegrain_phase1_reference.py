"""Build the Phase 1 FEBI + IE Cassegrain reference in native AEDT."""
import argparse
import csv
import cmath
import math
import os
import sys
from pathlib import Path

if __package__:
    from .cassegrain_smoke import (
        AEDT_ROOT, _attributes, _create_geometry, _create_port_backshort, _length, _load_inputs, _mm,
    )
else:
    from cassegrain_smoke import (
        AEDT_ROOT, _attributes, _create_geometry, _create_port_backshort, _length, _load_inputs, _mm,
    )


DESIGN_NAME = "CassegrainPhase1"


SOLVER_SETTINGS = {
    "max_delta_s": 0.1,
    "max_passes": 2,
    "primary_method": "sbr",
    "ray_density": 6,
    "max_bounces": 3,
    "ptd": "PTD Correction",
}


def _create_febi_shell(editor, horn, geometry, frequency_ghz):
    mouth_z = float(horn["mouth_height_above_main_vertex"]["mm"])
    waveguide_radius = _mm(horn["waveguide_radius"])
    flare_length = _mm(horn["flare_length"])
    waveguide_length = _mm(horn["waveguide_length"])
    aperture_radius = _mm(horn["aperture_radius"])
    port_z = mouth_z - flare_length - waveguide_length

    r_narrow = 31.8
    focal_length = _mm(geometry["primary_focal_length"])
    wavelength_mm = 299.792458 / float(frequency_ghz)
    primary_z_at_narrow_radius = r_narrow**2 / (4 * focal_length)
    z_bottom = port_z - 20.0
    z_narrow_end = math.ceil(
        z_bottom + wavelength_mm / 3 + primary_z_at_narrow_radius + 2.0
    )
    z_transition_end = z_narrow_end + 8.0
    z_top = mouth_z + 15.0
    r_outer = 70.0
    flare_start = mouth_z - flare_length
    primary_z_at_outer_radius = r_outer**2 / (4 * focal_length)
    if (
        r_narrow <= waveguide_radius
        or r_outer <= aperture_radius
        or z_bottom >= port_z
        or z_transition_end >= flare_start
        or z_top <= z_transition_end
        or z_bottom - primary_z_at_narrow_radius < wavelength_mm / 3
        or z_transition_end - primary_z_at_outer_radius < wavelength_mm / 3
    ):
        raise ValueError(
            "Horn and FE-BI shell do not meet the clearance constraints; port z=%.3f mm, flare start z=%.3f mm, "
            "transition end z=%.3f mm"
            % (port_z, flare_start, z_transition_end)
        )

    editor.CreateCylinder(
        [
            "NAME:CylinderParameters",
            "XCenter:=", "0mm",
            "YCenter:=", "0mm",
            "ZCenter:=", _length(z_bottom),
            "Radius:=", _length(r_narrow),
            "Height:=", _length(z_narrow_end - z_bottom),
            "WhichAxis:=", "Z",
            "NumSides:=", "0",
        ],
        _attributes("FeedFEBIRegion", material="vacuum", solve_inside=True),
    )
    editor.CreateCone(
        [
            "NAME:ConeParameters",
            "XCenter:=", "0mm",
            "YCenter:=", "0mm",
            "ZCenter:=", _length(z_narrow_end),
            "WhichAxis:=", "Z",
            "Height:=", _length(z_transition_end - z_narrow_end),
            "BottomRadius:=", _length(r_narrow),
            "TopRadius:=", _length(r_outer),
        ],
        _attributes("FeedFEBI_Transition", material="vacuum", solve_inside=True),
    )
    editor.CreateCylinder(
        [
            "NAME:CylinderParameters",
            "XCenter:=", "0mm",
            "YCenter:=", "0mm",
            "ZCenter:=", _length(z_transition_end),
            "Radius:=", _length(r_outer),
            "Height:=", _length(z_top - z_transition_end),
            "WhichAxis:=", "Z",
            "NumSides:=", "0",
        ],
        _attributes("FeedFEBI_Upper", material="vacuum", solve_inside=True),
    )
    editor.Unite(
        [
            "NAME:Selections",
            "Selections:=", "FeedFEBIRegion,FeedFEBI_Transition,FeedFEBI_Upper",
        ],
        [
            "NAME:UniteParameters",
            "KeepOriginals:=", False,
            "TurnOnNBodyBoolean:=", True,
        ],
    )

    return port_z, waveguide_radius, ["FeedFEBIRegion"]


def _assign_horn_port(boundaries, editor, port_z, waveguide_radius):
    for name in ("HornFlare", "HornWaveguide"):
        boundaries.AssignPerfectE(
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
        raise RuntimeError("HFSS did not return a face for the horn wave port")
    boundaries.AssignWavePort(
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


def _assign_hybrid_regions(design, febi_objects):
    """Horn FE-BI and subreflector IE are full wave; the primary is SBR+ (default) or IE."""
    boundaries = design.GetModule("BoundarySetup")
    sbr = SOLVER_SETTINGS["primary_method"] == "sbr"
    for name in ("Subreflector", "Primary"):
        boundaries.AssignPerfectE(
            [
                "NAME:PEC_" + name,
                "InfGroundPlane:=", False,
                "Objects:=", [name],
                "Faces:=", [],
            ]
        )
    boundaries.AssignFEBI(
        [
            "NAME:HornFEBI",
            "Objects:=", febi_objects,
        ]
    )
    regions = [("SubreflectorIE", "Subreflector", "IE"), ("PrimarySBR" if sbr else "PrimaryIE", "Primary", "SBR+" if sbr else "IE")]
    for name, obj, kind in regions:
        boundaries.AssignHybridRegion(
            [
                "NAME:" + name,
                "Objects:=", [obj],
                "Type:=", kind,
                "IsLinkedRegion:=", False,
                "ConductivityThreshold:=", "20000S_per_m",
            ]
        )
    if sbr:
        # Horn + subreflector are one two-way full-wave group that illuminates the SBR+ primary.
        # SetSBRSources silently records no group in AEDT 2026 R1; this coupling call does.
        boundaries.SetHybridRegionsCoupling(
            ["One Way:=", [], "Two Way:=", ["HornFEBI", "SubreflectorIE"]]
        )
    else:
        boundaries.SetHybridRegionsCoupling(
            [
                "One Way:=", [],
                "Two Way:=", ["HornFEBI", "SubreflectorIE", "PrimaryIE"],
            ]
        )


def _validate_model(design):
    boundaries = design.GetModule("BoundarySetup")
    hybrid_regions = {str(name) for name in boundaries.GetHybridRegions()}
    expected_regions = {"HornFEBI", "SubreflectorIE", "PrimarySBR" if SOLVER_SETTINGS["primary_method"] == "sbr" else "PrimaryIE"}
    if not expected_regions.issubset(hybrid_regions):
        raise RuntimeError(
            "Missing hybrid regions; expected at least %s, got %s"
            % (sorted(expected_regions), sorted(hybrid_regions))
        )
    excitations = str(boundaries.GetExcitations())
    if "Port1:1" not in excitations or "Port1:2" not in excitations:
        raise RuntimeError("The expected two-mode wave port was not created: %s" % excitations)

    setup_names = {str(name) for name in design.GetModule("AnalysisSetup").GetSetups()}
    if "Setup1" not in setup_names:
        raise RuntimeError("HFSS did not create Setup1")

    print("Validated hybrid regions:", ", ".join(sorted(expected_regions)))
    print("Validated port excitations:", excitations)
    print("Validated analysis setups:", ", ".join(sorted(setup_names)))


def _create_monitors_and_setup(design, editor, design_data, near, row):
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
    samples = max(2, int(round(float(near["size_mm"]) / float(near["spacing_mm"]))) + 1)
    radiation = design.GetModule("RadField")
    radiation.InsertNearFieldRectangleSetup(
        [
            "NAME:RectennaPlane",
            "UseCustomRadiationSurface:=", False,
            "Length:=", _length(float(near["size_mm"])),
            "Width:=", _length(float(near["size_mm"])),
            "LengthSamples:=", samples,
            "WidthSamples:=", samples,
            "CoordSystem:=", "RectennaCS",
        ]
    )
    radiation.InsertFarFieldSphereSetup(
        [
            "NAME:InfiniteSphere",
            "UseCustomRadiationSurface:=", False,
            "CSDefinition:=", "Theta-Phi",
            "Polarization:=", "Linear",
            "ThetaStart:=", "0deg",
            "ThetaStop:=", "180deg",
            "ThetaStep:=", "2deg",
            "PhiStart:=", "-180deg",
            "PhiStop:=", "180deg",
            "PhiStep:=", "2deg",
            "UseLocalCS:=", False,
        ]
    )

    _insert_setup(design, design_data, "Setup1", "RectennaPlane", True)
    if SOLVER_SETTINGS["primary_method"] == "sbr":
        # An SBR+ solve only evaluates its one observation domain, so the far field needs its own setup.
        _insert_setup(design, design_data, "Setup2", "InfiniteSphere", False)


def _insert_setup(design, design_data, name, observation, is_near_field):
    sbr = SOLVER_SETTINGS["primary_method"] == "sbr"
    design.GetModule("AnalysisSetup").InsertSetup(
        "HfssDriven",
        [
            "NAME:" + name,
            "Frequency:=", "%.6fGHz" % float(design_data["frequency_GHz"]),
            "MaxDeltaS:=", SOLVER_SETTINGS["max_delta_s"],
            "MaximumPasses:=", SOLVER_SETTINGS["max_passes"],
            "MinimumPasses:=", 1,
            "MinimumConvergedPasses:=", 1,
            "IsEnabled:=", True,
            "BasisOrder:=", 1,
            "UseIterativeSolver:=", True,
            "IterativeResidual:=", 1e-4,
            "IESolverType:=", "MLFMM",
            "IE Solver Accuracy:=", "Balanced",
            "SaveAnyFields:=", True,
        ]
        + (
            [
                "RadiationSetup:=", observation,
                "RadiationSetupIsNearField:=", is_near_field,
                "RayDensityPerWavelength:=", SOLVER_SETTINGS["ray_density"],
                "MaxNumberOfBounces:=", SOLVER_SETTINGS["max_bounces"],
                "SkipSBRSolveDuringAdaptivePasses:=", True,
                "PTDUTDSimulationSettings:=", SOLVER_SETTINGS["ptd"],
            ]
            if sbr
            else []
        ),
    )


def _solve(design, row):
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
    design.Analyze("Setup1")
    if SOLVER_SETTINGS["primary_method"] == "sbr":
        design.Analyze("Setup2")


def _solution_name(observation):
    far = SOLVER_SETTINGS["primary_method"] == "sbr" and observation == "InfiniteSphere"
    return ("Setup2" if far else "Setup1") + " : LastAdaptive"


def _export_radiation_fields(design, setup_name, frequency_ghz, output_path, quantity=""):
    radiation = design.GetModule("RadField")
    radiation.ExportRadiationFieldsToFile(
        [
            "ExportFileName:=", str(output_path),
            "SetupName:=", setup_name,
            "IntrinsicVariationKey:=", "Freq='%.6gGHz'" % frequency_ghz,
            "DesignVariationKey:=", "",
            "SolutionName:=", _solution_name(setup_name),
            "Quantity:=", quantity,
        ]
    )
    if not output_path.is_file() or output_path.stat().st_size == 0:
        raise RuntimeError("HFSS did not create the radiation-field export: %s" % output_path)


def _export_radiation_parameters(design, setup_name, frequency_ghz, output_path):
    radiation = design.GetModule("RadField")
    radiation.ExportRadiationParametersToFile(
        [
            "ExportFileName:=", str(output_path),
            "SetupName:=", setup_name,
            "IntrinsicVariationKey:=", "Freq='%.6gGHz'" % frequency_ghz,
            "DesignVariationKey:=", "",
            "SolutionName:=", _solution_name(setup_name),
        ]
    )
    if not output_path.is_file() or output_path.stat().st_size == 0:
        raise RuntimeError("HFSS did not create the radiation-parameter export: %s" % output_path)


def _export_nearfield_poynting(design, frequency_ghz, output_path):
    _export_radiation_fields(
        design,
        "RectennaPlane",
        frequency_ghz,
        output_path,
        quantity="Poynting",
    )


def _complex_field_component(value):
    magnitude_angle = value.split()
    if len(magnitude_angle) != 2:
        raise ValueError("Expected an FFD magnitude/phase pair; got %r" % value)
    magnitude, phase = (float(part) for part in magnitude_angle)
    return magnitude * cmath.exp(1j * phase)


def _export_power_density_csv(poynting_path, output_path):
    with poynting_path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.reader(stream))
    expected = ("Poyntingx(mag ang)", "Poyntingy(mag ang)", "Poyntingz(mag ang)")
    if len(rows) < 4 or tuple(item.strip() for item in rows[0][-3:]) != expected:
        raise ValueError("Unexpected HFSS Poynting FFD header in %s" % poynting_path)

    samples = []
    for line_number, row in enumerate(rows[2:], start=3):
        if len(row) != 7:
            raise ValueError("Malformed HFSS Poynting row %d in %s" % (line_number, poynting_path))
        coordinates = tuple(float(value) for value in row[1:4])
        vector = tuple(_complex_field_component(value) for value in row[4:7])
        if not all(math.isfinite(value) for value in coordinates):
            raise ValueError("Non-finite HFSS coordinate on row %d" % line_number)
        if not all(math.isfinite(value.real) and math.isfinite(value.imag) for value in vector):
            raise ValueError("Non-finite HFSS Poynting value on row %d" % line_number)
        samples.append((coordinates, tuple(component.real for component in vector)))
    if not samples:
        raise ValueError("HFSS Poynting export contains no samples: %s" % poynting_path)

    coordinate_ranges = [
        max(sample[0][axis] for sample in samples) - min(sample[0][axis] for sample in samples)
        for axis in range(3)
    ]
    normal_axes = [axis for axis, span in enumerate(coordinate_ranges) if span <= 1e-9]
    if len(normal_axes) != 1:
        raise ValueError("Expected an axis-aligned near-field plane in %s" % poynting_path)
    normal_axis = normal_axes[0]

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            (
                "x_m", "y_m", "z_m", "Sx_W_m2", "Sy_W_m2", "Sz_W_m2",
                "normal_power_density_W_m2",
            )
        )
        for coordinates, poynting in samples:
            writer.writerow(
                (*coordinates, *poynting, poynting[normal_axis])
            )
    return {
        "samples": len(samples),
        "normal_axis": "xyz"[normal_axis],
        "min_W_m2": min(sample[1][normal_axis] for sample in samples),
        "max_W_m2": max(sample[1][normal_axis] for sample in samples),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--design", required=True, help="beamdesign-generated design.json")
    parser.add_argument("--output", required=True, help="destination .aedt project path")
    parser.add_argument("--range-m", type=float, help="operating-table range (default: first row)")
    parser.add_argument("--solve", action="store_true", help="run the Phase 1 FEBI+IE solution")
    parser.add_argument(
        "--export-existing",
        action="store_true",
        help="export near fields from the already-solved project at --output",
    )
    parser.add_argument("--max-passes", type=int, default=2, help="adaptive passes (default: 2)")
    parser.add_argument("--max-delta-s", type=float, default=0.1, help="adaptive convergence target (default: 0.1)")
    parser.add_argument("--primary-method", choices=("sbr", "ie"), default="sbr",
                        help="primary reflector solver: SBR+ (default) or IE; horn is FE-BI and subreflector IE")
    parser.add_argument("--ray-density", type=float, default=6, help="SBR+ rays per wavelength (default: 6)")
    parser.add_argument("--max-bounces", type=int, default=3, help="SBR+ maximum bounces (default: 3)")
    parser.add_argument("--ptd", default="PTD Correction",
                        help='SBR+ edge treatment: "None", "PTD Correction" or "PTD Correction + UTD Rays"')
    parser.add_argument("--near-size-mm", type=float, help="override near-field monitor size from design.json")
    parser.add_argument("--near-spacing-mm", type=float, help="override near-field sample spacing from design.json")
    parser.add_argument("--fields-output", help="near-field export path (recommended extension: .ffd)")
    parser.add_argument("--magnetic-fields-output", help="near-field H-field export path (recommended extension: .ffd)")
    parser.add_argument("--poynting-output", help="near-field Poynting-vector export path (recommended extension: .ffd)")
    parser.add_argument("--power-density-output", help="CSV of real Poynting components and plane-normal power density")
    parser.add_argument("--farfield-output", help="optional far-field export path (recommended extension: .ffd)")
    parser.add_argument("--nearfield-parameters-output", help="optional near-field E/H/Poynting maxima report path")
    parser.add_argument("--antenna-parameters-output", help="optional far-field antenna-parameter report path")
    args = parser.parse_args()

    SOLVER_SETTINGS.update(
        max_delta_s=args.max_delta_s,
        max_passes=args.max_passes,
        primary_method=args.primary_method,
        ray_density=args.ray_density,
        max_bounces=args.max_bounces,
        ptd=args.ptd,
    )
    design_data, geometry, horn, near, row = _load_inputs(args.design, args.range_m)
    near = dict(near)
    if args.near_size_mm:
        near["size_mm"] = args.near_size_mm
    if args.near_spacing_mm:
        near["spacing_mm"] = args.near_spacing_mm
    if args.export_existing and (
        args.solve or not (args.fields_output or args.magnetic_fields_output or args.poynting_output)
    ):
        parser.error(
            "--export-existing requires a field output and cannot be combined with --solve"
        )
    if (args.fields_output or args.magnetic_fields_output or args.poynting_output) and not args.export_existing:
        parser.error("field export arguments require --export-existing")
    if args.power_density_output and (not args.export_existing or not args.poynting_output):
        parser.error("--power-density-output requires --export-existing and --poynting-output")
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
        if args.export_existing:
            if not output.is_file():
                raise FileNotFoundError("Solved HFSS project not found: %s" % output)
            project = desktop.OpenProject(str(output))
            design = project.GetDesign(DESIGN_NAME)
            if design is None:
                raise RuntimeError("The solved project does not contain design %s" % DESIGN_NAME)
            frequency_ghz = float(design_data["frequency_GHz"])
            if args.fields_output:
                fields_output = Path(args.fields_output).resolve()
                fields_output.parent.mkdir(parents=True, exist_ok=True)
                _export_radiation_fields(design, "RectennaPlane", frequency_ghz, fields_output)
                print("Exported HFSS near-field E components:", fields_output)
            if args.magnetic_fields_output:
                magnetic_fields_output = Path(args.magnetic_fields_output).resolve()
                magnetic_fields_output.parent.mkdir(parents=True, exist_ok=True)
                _export_radiation_fields(
                    design, "RectennaPlane", frequency_ghz, magnetic_fields_output, quantity="H"
                )
                print("Exported HFSS near-field H components:", magnetic_fields_output)
            if args.poynting_output:
                poynting_output = Path(args.poynting_output).resolve()
                poynting_output.parent.mkdir(parents=True, exist_ok=True)
                _export_nearfield_poynting(design, frequency_ghz, poynting_output)
                print("Exported HFSS near-field time-average Poynting vector:", poynting_output)
                if args.power_density_output:
                    power_density_output = Path(args.power_density_output).resolve()
                    summary = _export_power_density_csv(poynting_output, power_density_output)
                    print(
                        "Exported plane-normal power density: %s (%d samples, +%s normal, "
                        "%.6g to %.6g W/m^2)"
                        % (
                            power_density_output,
                            summary["samples"],
                            summary["normal_axis"],
                            summary["min_W_m2"],
                            summary["max_W_m2"],
                        )
                    )
            if args.nearfield_parameters_output:
                nearfield_parameters_output = Path(args.nearfield_parameters_output).resolve()
                nearfield_parameters_output.parent.mkdir(parents=True, exist_ok=True)
                _export_radiation_parameters(design, "RectennaPlane", frequency_ghz, nearfield_parameters_output)
                print("Exported HFSS near-field parameters:", nearfield_parameters_output)
            if args.farfield_output:
                farfield_output = Path(args.farfield_output).resolve()
                farfield_output.parent.mkdir(parents=True, exist_ok=True)
                _export_radiation_fields(design, "InfiniteSphere", frequency_ghz, farfield_output)
                print("Exported HFSS far-field data:", farfield_output)
            if args.antenna_parameters_output:
                parameters_output = Path(args.antenna_parameters_output).resolve()
                parameters_output.parent.mkdir(parents=True, exist_ok=True)
                _export_radiation_parameters(design, "InfiniteSphere", frequency_ghz, parameters_output)
                print("Exported HFSS far-field antenna parameters:", parameters_output)
            return

        project = desktop.NewProject()
        project.InsertDesign("HFSS", DESIGN_NAME, "DrivenModal", "")
        design = project.GetDesign(DESIGN_NAME)
        if design is None:
            raise RuntimeError("AEDT did not create an HFSS design; check licensing and the AEDT log")
        design.SetSolutionType(
            "HFSS Hybrid Modal Network",
            ["NAME:Options", "EnableAutoOpen:=", False],
        )
        editor = design.SetActiveEditor("3D Modeler")

        _create_geometry(editor, geometry, horn, float(row.get("dz_sub_mm", 0.0)))
        port_z, waveguide_radius, febi_objects = _create_febi_shell(
            editor, horn, geometry, float(design_data["frequency_GHz"])
        )
        boundaries = design.GetModule("BoundarySetup")
        _assign_horn_port(boundaries, editor, port_z, waveguide_radius)
        _assign_hybrid_regions(design, febi_objects)
        _create_monitors_and_setup(design, editor, design_data, near, row)
        _validate_model(design)
        project.SaveAs(str(output), True)
        if args.solve:
            try:
                _solve(design, row)
            except Exception as exc:
                messages = desktop.GetMessages(project.GetName(), DESIGN_NAME, 2)
                detail = "; ".join(str(message) for message in messages)
                if detail:
                    raise RuntimeError("Phase 1 HFSS solve failed: %s" % detail) from exc
                raise
            project.SaveAs(str(output), True)
    finally:
        ScriptEnv.Shutdown()

    print("Saved Phase 1 HFSS project:", output)
    print("Solution type: HFSS Hybrid Modal Network; horn FE-BI + subreflector IE (full wave); primary %s" %
          ("SBR+ (%g rays/lambda, %d bounces, PTD: %s)" % (SOLVER_SETTINGS["ray_density"], SOLVER_SETTINGS["max_bounces"], SOLVER_SETTINGS["ptd"])
           if SOLVER_SETTINGS["primary_method"] == "sbr" else "IE"))
    print("Frequency: %.6f GHz; range: %.6g m" %
          (float(design_data["frequency_GHz"]), float(row["range_m"])))
    print("Subreflector axial offset: %.3f mm" % float(row.get("dz_sub_mm", 0.0)))
    print("Near-field plane: %.1f mm square, centre (%.3f, %.3f, %.3f) mm" %
          (float(near["size_mm"]), float(row["nf_x_mm"]), float(row["nf_y_mm"]), float(row["nf_z_mm"])))
    if not args.solve:
        print("Model-only run; no HFSS solve or field export was performed.")


if __name__ == "__main__":
    main()
