"""Command line: python -m beamdesign --power 200 --freq 5.79GHz --distance 5 15 25 --antenna offset

The fixed Phase 3 case (5.8 GHz, 0.75 dB feed line, 25-40 W/m2, 85 kW cap, WC175 horn input guide, 15-24 km slant
envelope): python -m beamdesign --phase3 --antenna offset_cassegrain (any flag still overrides the preset).
Margins of a saved design (robust power, pointing and sub-position error): python -m beamdesign margins <folder> ...
(beamdesign/margins.py).
Power-flow (Sankey) PNG of a saved design: python -m beamdesign sankey <folder> [--case N | --all] (beamdesign/sankey.py)."""
import argparse, os, re, sys
from .spec import Spec, ANTENNAS, OBJECTIVES, SETTINGS_SEARCHES, SETTINGS_OBJECTIVES
from .writer import write, LENGTH_UNITS_M
from .presets import (PHASE3_ANGLES_DEG, PHASE3_BAND_W_M2, PHASE3_FREQ_HZ, PHASE3_HEADINGS_DEG,
                      PHASE3_LINE_LOSS_DB, PHASE3_RANGES_KM, PHASE3_SOURCE_CAP_W, PHASE3_TARGET_PCT,
                      PHASE3_WC175_RADIUS_M)

# --phase3: CLI spellings of the shared fixed Phase 3 inputs.
PHASE3 = dict(freq=PHASE3_FREQ_HZ, line_loss=PHASE3_LINE_LOSS_DB, band=list(PHASE3_BAND_W_M2),
              power=PHASE3_SOURCE_CAP_W, objective="min_power", target=PHASE3_TARGET_PCT,
              horn_input_radius=PHASE3_WC175_RADIUS_M, slant_range=list(PHASE3_RANGES_KM), range_unit="km",
              slant_angle=list(PHASE3_ANGLES_DEG), headings=list(PHASE3_HEADINGS_DEG))
PHASE1_BAND = [25.0, 35.0]          # defaults without --phase3
PHASE1_LINE_LOSS_DB = 0.94
PHASE1_TARGET_PCT = 90.0
PHASE1_OBJECTIVE = "coverage"


def parse_freq(s):
    """Hz from '5.79GHz', '5790MHz' or a bare number of at least 1e6 (Hz, e.g. 5.79e9). A bare '5.79' or '5790' is
    ambiguous (GHz? MHz?) and rejected."""
    m = re.fullmatch(r"\s*([0-9.eE+-]+)\s*(ghz|mhz|hz)?\s*", s, re.I)
    if not m:
        raise argparse.ArgumentTypeError("frequency like 5.8GHz, 5800MHz or 5.8e9")
    try:
        v = float(m.group(1))
    except ValueError:
        raise argparse.ArgumentTypeError("frequency like 5.8GHz, 5800MHz or 5.8e9")
    unit = (m.group(2) or "").lower()
    if not unit and v < 1e6:
        raise argparse.ArgumentTypeError("%r has no unit, so it is ambiguous: write e.g. 5.8GHz or 5800MHz "
                                         "(a bare number is read as Hz only from 1e6 up, e.g. 5.8e9)" % s.strip())
    return v * {"ghz": 1e9, "mhz": 1e6, "hz": 1.0, "": 1.0}[unit]


def parse_power(s):
    """Watts from '200', '1e9', '50k', '1.5M', '2G' or '85kW' (k, M, G; lower-case m is refused: milli or mega?)."""
    m = re.fullmatch(r"\s*([0-9.eE+-]+?)\s*([kMG]?)\s*(?:[wW])?\s*", s)
    if not m:
        raise argparse.ArgumentTypeError("power in watts like 200, 50k, 1.5M or 1e9 (k, M, G; upper-case M for mega)")
    try:
        v = float(m.group(1))
    except ValueError:
        raise argparse.ArgumentTypeError("power in watts like 200, 50k, 1.5M or 1e9")
    return v * {"": 1.0, "k": 1e3, "M": 1e6, "G": 1e9}[m.group(2)]


def build_parser():
    """The argparse parser of `python -m beamdesign` (the design command; margins and sankey have their own)."""
    p = argparse.ArgumentParser(prog="beamdesign", description="Power-beaming reflector design -> HFSS inputs")
    p.add_argument("--phase3", action="store_true",
                   help="the fixed Phase 3 case: 5.8 GHz, 0.75 dB feed line, 25-40 W/m^2 band, 85 kW source cap (the "
                        "search limit), least power for >= 80%% in band, WC175 horn input guide, and the 15-24 km x "
                        "0-30 deg x headings 0/90 deg slant envelope; any flag you give overrides the preset")
    p.add_argument("--power", type=parse_power, help="source power in W: 200, 50k, 1.5M, 1e9 (required unless --phase3)")
    p.add_argument("--freq", type=parse_freq, help="frequency with a unit, e.g. 5.8GHz or 5800MHz (a bare 5.8e9 is Hz; "
                                                  "required unless --phase3)")
    p.add_argument("--distance", type=float, nargs="+", help="propagation distance(s), in --distance-unit (range geometry)")
    p.add_argument("--distance-unit", choices=("m", "km", "ft"), default="m", help="unit of --distance (default m)")
    p.add_argument("--antenna", choices=ANTENNAS, help="antenna model (required unless --tau-check)")
    p.add_argument("--rectenna-side", type=float, default=1.0, help="square side, or rectangle width with --rectenna-height (m)")
    p.add_argument("--rectenna-height", type=float, help="rectangle rectenna height (m); makes the rectenna a rectangle")
    p.add_argument("--rectenna-shape", choices=("square", "rectangle", "circle", "panels"),
                   help="rectenna shape (default: the 12-panel wing with slant geometry, else square)")
    p.add_argument("--orientation", choices=("span_along_beam", "span_across_beam", "custom"), default="span_along_beam",
                   help="panel (wing) rectenna: span along or across the beam direction (default span_along_beam), or "
                        "custom (the angle is --heading)")
    p.add_argument("--objective", choices=OBJECTIVES,
                   help="coverage (default): best in-band share at --power; min_power (--phase3): least source power "
                        "(--power is the search limit) keeping every range at --target in band")
    p.add_argument("--target", type=float, help="min_power: required in-band share at every range (%%) (default 90; "
                                               "--phase3: 80)")
    p.add_argument("--altitude", type=float, nargs="+", help="slant geometry: rectenna altitude(s), in --distance-unit")
    p.add_argument("--ground-offset", type=float, nargs="+",
                   help="slant geometry: horizontal distance(s) from the transmitter, in --distance-unit")
    p.add_argument("--offset-unit", choices=("m", "km", "ft"), help="unit of --ground-offset (default: --distance-unit)")
    p.add_argument("--site-altitude", type=float, default=0.0,
                   help="slant: transmitter (aperture) elevation in METRES on the same datum as --altitude (e.g. MSL); "
                        "the geometry uses altitude - site elevation (default 0: altitudes are above the transmitter)")
    p.add_argument("--tau-check", action="store_true",
                   help="only print the beam-collection (tau) ceiling and source-power floor for --dish/--dishes, then exit")
    p.add_argument("--heading", type=float, default=0.0,
                   help="slant: angle (deg) of the rectenna height axis to the transmitter->rectenna horizontal (0 = parallel)")
    p.add_argument("--element-q", type=float, default=0.0, help="slant: extra element factor cos(psi)^q (default 0)")
    p.add_argument("--atmos-db", type=float, default=0.0, help="slant: zenith atmospheric loss (dB), scaled by 1/cos(psi)")
    p.add_argument("--no-horn-search", action="store_true", help="keep the fixed 32 deg / 18 dB / S 0.12 horn")
    p.add_argument("--fixed-focus", action="store_true",
                   help="dual reflectors: no subreflector focus moves (GO is only valid for small subs at the designed position)")
    p.add_argument("--horn-s", type=float, nargs="+",
                   help="horn search: flare phase errors S = a^2/(2 lambda R) to try (0 < S <= 0.4; default 0.08 0.12 0.20; "
                        "larger S = shorter horn, ~0.375 is the optimum-gain horn)")
    p.add_argument("--horn-type", choices=("conical", "dual_mode"), default="conical",
                   help="smooth-wall feed horn: conical TE11 or dual-mode (Potter) TE11 + TM11")
    p.add_argument("--aspects", type=float, nargs="+",
                   help="offset_fanbeam: aperture aspect ratios (long / short side) to search (default 1 1.5 2 3 4 6 8)")
    p.add_argument("--rectenna-pol", choices=("incident", "cp", "linear_h", "linear_v"), default="incident",
                   help="what the band applies to: incident density, or the power a cp / linear rectenna captures")
    p.add_argument("--multipath", action="store_true",
                   help="range geometry: add the ground-reflected wave (two-ray image, Milligan Sec. 1-18)")
    p.add_argument("--tx-height", type=float, default=3.0, help="multipath: antenna aperture-centre height above ground (m)")
    p.add_argument("--rx-height", type=float, default=3.0, help="multipath: rectenna-centre height above ground (m)")
    p.add_argument("--ground", choices=("dry", "average", "wet", "fresh_water", "sea_water", "custom"), default="average",
                   help="multipath: ground type (Milligan Table 1-3) or custom (--ground-eps, --ground-sigma)")
    p.add_argument("--ground-eps", type=float, default=15.0, help="multipath, custom ground: relative permittivity")
    p.add_argument("--ground-sigma", type=float, default=0.005, help="multipath, custom ground: conductivity (S/m)")
    p.add_argument("--vertical-axis", choices=("x", "y"), default="x",
                   help="multipath: vertical beam-plane axis: x = rectenna width / offset plane, y = rectenna height")
    p.add_argument("--max-horn-aperture", type=float, help="horn search: max horn aperture diameter (m), default 8 lambda")
    p.add_argument("--band", type=float, nargs=2, metavar=("LO", "HI"),
                   help="target W/m^2 band (default 25 35; --phase3: 25 40)")
    p.add_argument("--line-loss", type=float, help="source-to-horn feed-line loss (dB) (default 0.94; --phase3: 0.75)")
    p.add_argument("--dish", type=float, help="fix the main dish diameter (m)")
    p.add_argument("--dishes", type=float, nargs="+", help="candidate dish diameters for automatic sizing (m)")
    p.add_argument("--max-horn-length", type=float, help="cassegrain_vertex: max flare length (m)")
    p.add_argument("--max-length", type=float, help="offset_gregorian / offset_cassegrain: max reflector envelope "
                                                    "along the main axis, Granet's Lt (m)")
    p.add_argument("--max-height", type=float, help="offset duals: max reflector envelope across the axis, Granet's Ht (m)")
    p.add_argument("--min-feed-clearance", type=float, help="offset duals: min distance of the feed phase centre below "
                                                            "the dish's lower edge, Granet's d_f-mr (m)")
    p.add_argument("--min-sub-clearance", type=float, help="offset duals: min distance of the sub rim below the dish's "
                                                           "lower edge, Granet's d_sr-mr (m)")
    p.add_argument("--struts", type=int, default=3, help="number of round sub/feed struts (centre-fed designs)")
    p.add_argument("--strut-diameter", type=float, default=0.010, help="strut diameter (m)")
    p.add_argument("--surface-normal", action="store_true",
                   help="surface rms values are normal-direction tolerances (Milligan Table 8-7)")
    p.add_argument("--settings-search", choices=SETTINGS_SEARCHES, default="coarse",
                   help="per-case focus (sub-move) search: coarse grid (default), refine (pattern search), dense "
                        "(fine scan + pattern search; finds the narrow 15-17 km valley) or global (Sobol sample + "
                        "local polish on a smooth objective; finds valleys in any direction, faster than dense)")
    p.add_argument("--horn-optimiser", choices=("cma", "nelder", "auto"), default=None,
                   help="after the horn grid, optimise the horn continuously on each dish (cma needs the cma package)")
    p.add_argument("--horn-opt-budget", type=int, default=40, help="design evaluations per dish for --horn-optimiser")
    p.add_argument("--repoint-max", type=float, default=None,
                   help="offset types with --settings-search global: let the mount re-point the beam up to +-this many "
                        "metres along x at the rectenna, optimised with the sub move")
    p.add_argument("--settings-objective", choices=SETTINGS_OBJECTIVES, default="rank",
                   help="what the focus settings optimise: rank (least power, knife edge; default), robust (least power "
                        "that holds the target for any +-ROBUST_DELTA dB level error; the operating power becomes that "
                        "robust power) or margin (most margin within --power); robust/margin need --settings-search "
                        "refine, dense or global")
    p.add_argument("--robust-delta", type=float, default=0.25,
                   help="robust/margin settings: common level error to absorb, +- dB (default 0.25)")
    p.add_argument("--slant-range", type=float, nargs="+",
                   help="slant envelope: propagation range(s) to the rectenna centre, in --distance-unit (instead of "
                        "--altitude/--ground-offset; needs --slant-angle)")
    p.add_argument("--slant-angle", type=float, nargs="+",
                   help="slant envelope: beam angle(s) from vertical, deg (0-89)")
    p.add_argument("--headings", type=float, nargs="+",
                   help="slant envelope: rectenna heading(s), deg (as --heading); default: the single --heading")
    p.add_argument("--horn-input-radius", type=float,
                   help="horn input guide RADIUS (m); WC175 (44.418 mm diameter) is 0.022209; default: single-mode sizing")
    p.add_argument("--main-f-over-d", type=float, help="centre-fed duals: main-dish focal length / diameter")
    p.add_argument("--sub-diameter", type=float, help="centre-fed duals: sub-reflector diameter (m)")
    p.add_argument("--feed-model", choices=("analytic", "mode_matching"), default="analytic",
                   help="feed patterns: analytic aperture model (default) or full-wave mode matching (slower)")
    p.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1),
                   help="parallel processes for the search (default: all cores but one)")
    p.add_argument("--out", default="beamdesign_out", help="output folder")
    return p


def _apply_phase3(a):
    """Fill every option the user left unset from the Phase 3 preset (--phase3), else from the Phase 1 defaults."""
    if a.phase3:
        envelope_given = a.altitude or a.distance or a.slant_range
        for name, value in PHASE3.items():
            if name in ("slant_range", "slant_angle", "headings", "range_unit"):
                continue
            if getattr(a, name) is None:
                setattr(a, name, list(value) if isinstance(value, list) else value)
        if not envelope_given:
            a.slant_range, a.slant_angle = list(PHASE3["slant_range"]), list(PHASE3["slant_angle"])
            if a.headings is None:
                a.headings = list(PHASE3["headings"])
            a.distance_unit = PHASE3["range_unit"]
    else:
        for name, value in (("band", PHASE1_BAND), ("line_loss", PHASE1_LINE_LOSS_DB), ("target", PHASE1_TARGET_PCT),
                            ("objective", PHASE1_OBJECTIVE)):
            if getattr(a, name) is None:
                setattr(a, name, list(value) if isinstance(value, list) else value)
    return a


def spec_from_args(a, p):
    """The validated Spec of parsed arguments `a`; usage errors go to p.error (exit status 2)."""
    a = _apply_phase3(a)
    if a.power is None or a.freq is None:
        p.error("--power and --freq are required (or --phase3)")
    if not a.antenna and not a.tau_check:
        p.error("--antenna is required")
    unit = LENGTH_UNITS_M[a.distance_unit]
    envelope = bool(a.slant_range or a.slant_angle or a.headings)
    slant = bool(a.altitude) or envelope
    if envelope and not (a.slant_range and a.slant_angle):
        p.error("the slant envelope needs both --slant-range and --slant-angle")
    if a.altitude and envelope:
        p.error("give either --altitude/--ground-offset or --slant-range/--slant-angle, not both")
    if a.altitude and a.ground_offset is None:
        p.error("--altitude needs --ground-offset")
    if not slant and not a.distance:
        p.error("give --distance (or --altitude and --ground-offset, or --slant-range and --slant-angle)")
    conv = lambda xs: [round(x * unit, 3) for x in xs] if xs else None
    ounit = LENGTH_UNITS_M[a.offset_unit or a.distance_unit]
    conv_off = lambda xs: [round(x * ounit, 3) for x in xs] if xs is not None else None
    spec = Spec(power_w=a.power, freq_hz=a.freq, distances_m=[] if slant else conv(a.distance), antenna=a.antenna or "offset",
                site_altitude_m=a.site_altitude,
                geometry="slant" if slant else "range", altitudes_m=conv(a.altitude), ground_offsets_m=conv_off(a.ground_offset),
                slant_ranges_m=conv(a.slant_range), slant_angles_deg=a.slant_angle, rectenna_headings_deg=a.headings,
                rectenna_heading_deg=a.heading, element_cos_exponent=a.element_q, atmos_zenith_loss_db=a.atmos_db,
                horn_search=not a.no_horn_search, fixed_focus=a.fixed_focus, max_horn_aperture_m=a.max_horn_aperture,
                **({"horn_S": a.horn_s} if a.horn_s else {}),
                **({"fanbeam_aspects": a.aspects} if a.aspects else {}),
                horn_type=a.horn_type, feed_model=a.feed_model, horn_input_radius_m=a.horn_input_radius,
                main_f_over_d=a.main_f_over_d, sub_diameter_m=a.sub_diameter,
                rectenna_polarization=a.rectenna_pol, multipath=a.multipath,
                tx_height_m=a.tx_height, rectenna_centre_height_m=a.rx_height, ground_type=a.ground,
                ground_eps_r=a.ground_eps, ground_sigma=a.ground_sigma, vertical_axis=a.vertical_axis,
                rectenna_side_m=a.rectenna_side, rectenna_shape="rectangle" if a.rectenna_height else a.rectenna_shape,
                rectenna_orientation=a.orientation, rectenna_height_m=a.rectenna_height,
                sizing_objective=a.objective, coverage_target_pct=a.target, s_lo=a.band[0], s_hi=a.band[1],
                line_loss_db=a.line_loss,
                dish_diameter_m=a.dish, dish_candidates_m=a.dishes, max_horn_length_m=a.max_horn_length,
                max_length_m=a.max_length, max_height_m=a.max_height, min_feed_clearance_m=a.min_feed_clearance,
                min_sub_clearance_m=a.min_sub_clearance,
                strut_count=a.struts, strut_diameter_m=a.strut_diameter, surface_rms_is_normal=a.surface_normal,
                settings_search=a.settings_search, settings_objective=a.settings_objective,
                robust_delta_db=a.robust_delta, horn_optimiser=a.horn_optimiser, horn_opt_budget=a.horn_opt_budget,
                repoint_max_m=a.repoint_max,
                workers=a.workers)
    try:
        return spec.validate()
    except ValueError as exc:
        p.error(str(exc))


def warn_ignored(a, spec):
    """Print to stderr the options that have no effect on this design."""
    slant = spec.geometry == "slant"
    ignored = []
    if not slant and (a.site_altitude or a.heading):
        ignored.append("--site-altitude/--heading (slant geometry only)")
    if slant and a.distance:
        ignored.append("--distance (the slant cases come from --altitude x --ground-offset or --slant-range x --slant-angle)")
    if a.ground != "custom" and (a.ground_eps != 15.0 or a.ground_sigma != 0.005):
        ignored.append("--ground-eps/--ground-sigma (only with --ground custom)")
    if a.antenna == "offset_fanbeam" and a.horn_type != "conical":
        ignored.append("--horn-type (the fan-beam reflector uses its idealised elliptical feed)")
    if a.antenna not in ("offset_gregorian", "offset_cassegrain") and any(
            v is not None for v in (a.max_length, a.max_height, a.min_feed_clearance, a.min_sub_clearance)):
        ignored.append("--max-length/--max-height/--min-feed-clearance/--min-sub-clearance (offset duals only)")
    for w in ignored:
        print("[beamdesign] note: ignoring %s" % w, file=sys.stderr)


def run_tau_check(spec, a):
    """--tau-check: print the beam-collection (tau) ceiling and source-power floor per dish diameter."""
    from .tau import tau_check
    print("Beam-collection ceiling (Goubau-Schwering): least source power for %.0f%% of the rectenna at >= %g W/m^2"
          % (spec.coverage_target_pct, spec.s_lo))
    for D in ([a.dish] if a.dish else (a.dishes or [1.0])):
        t = tau_check(spec, D)
        w = next(r for r in t["rows"] if r["label"] == t["worst_case"])
        print("D = %7.3f m: floor %10.4g W (worst case %s: tau %.3g, eta_max %.3g%%)"
              % (D, t["floor_source_W"], t["worst_case"], w["tau"], w["eta_max_pct"]))
    return 0


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv and argv[0] == "margins":
        from . import margins
        return margins.main(argv[1:])
    if argv and argv[0] == "sankey":
        from . import sankey
        return sankey.main(argv[1:])
    p = build_parser()
    a = p.parse_args(argv)
    spec = spec_from_args(a, p)
    warn_ignored(a, spec)
    if a.tau_check:
        return run_tau_check(spec, a)
    from .designer import design
    try:
        d = design(spec)
    except ValueError as exc:
        p.error(str(exc))
    write(d, a.out)
    print("[beamdesign] wrote %s/HFSS_BUILD.md, design.json, operating_table.csv, hfss_variables.csv" % a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
