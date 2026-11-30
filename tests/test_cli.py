"""The command line maps its flags to Spec fields (no design is run)."""
import pytest

from reflector_design.beamdesign.__main__ import build_parser, parse_freq, parse_power, spec_from_args


def spec_for(*argv):
    p = build_parser()
    return spec_from_args(p.parse_args(list(argv)), p)


def test_range_geometry_defaults_are_phase1():
    s = spec_for("--power", "200", "--freq", "5.79GHz", "--distance", "5", "15", "--antenna", "offset")
    assert (s.power_w, s.freq_hz, s.distances_m, s.geometry) == (200.0, 5.79e9, [5.0, 15.0], "range")
    assert (s.s_lo, s.s_hi, s.line_loss_db, s.sizing_objective, s.coverage_target_pct) == (25.0, 35.0, 0.94, "coverage", 90.0)


def test_distance_unit_and_slant_altitudes():
    s = spec_for("--power", "1e9", "--freq", "5.8GHz", "--altitude", "55000", "60000", "--ground-offset", "2",
                 "--offset-unit", "km", "--distance-unit", "ft", "--antenna", "offset_gregorian")
    assert s.geometry == "slant"
    assert s.altitudes_m == [16764.0, 18288.0] and s.ground_offsets_m == [2000.0]


def test_phase3_preset():
    s = spec_for("--phase3", "--antenna", "offset_cassegrain")
    assert (s.freq_hz, s.line_loss_db, s.s_lo, s.s_hi, s.power_w) == (5.8e9, 0.75, 25.0, 40.0, 85e3)
    assert (s.sizing_objective, s.coverage_target_pct, s.horn_input_radius_m) == ("min_power", 80.0, 0.022209)
    assert s.geometry == "slant" and s.slant_ranges_m == [1e3 * k for k in range(15, 25)]
    assert s.slant_angles_deg == [0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0] and s.rectenna_headings_deg == [0.0, 90.0]


def test_phase3_flags_override_the_preset():
    s = spec_for("--phase3", "--antenna", "offset_cassegrain", "--power", "50k", "--line-loss", "1.0", "--band", "25", "35",
                 "--slant-range", "20", "--distance-unit", "km", "--slant-angle", "0", "30", "--headings", "0", "--feed-model", "mode_matching")
    assert (s.power_w, s.line_loss_db, s.s_hi, s.feed_model) == (50e3, 1.0, 35.0, "mode_matching")
    assert s.slant_ranges_m == [20e3] and s.slant_angles_deg == [0.0, 30.0] and s.rectenna_headings_deg == [0.0]


def test_envelope_and_physics_flags():
    s = spec_for("--power", "85k", "--freq", "5.8GHz", "--slant-range", "15", "24", "--slant-angle", "0", "15",
                 "--headings", "0", "90", "--distance-unit", "km", "--antenna", "offset_gregorian",
                 "--horn-input-radius", "0.022209", "--main-f-over-d", "0.4", "--sub-diameter", "2.5",
                 "--rectenna-shape", "panels", "--orientation", "span_across_beam")
    assert s.slant_ranges_m == [15e3, 24e3] and s.slant_angles_deg == [0.0, 15.0] and s.rectenna_headings_deg == [0.0, 90.0]
    assert (s.horn_input_radius_m, s.main_f_over_d, s.sub_diameter_m) == (0.022209, 0.4, 2.5)
    assert (s.rectenna_shape, s.rectenna_orientation) == ("panels", "span_across_beam")


@pytest.mark.parametrize("text, hz", [("5.79GHz", 5.79e9), ("5800MHz", 5.8e9), ("5.8e9", 5.8e9), ("5.8E9Hz", 5.8e9)])
def test_parse_freq(text, hz):
    assert parse_freq(text) == pytest.approx(hz)


@pytest.mark.parametrize("text", ["5790", "5.79", "abc", ""])
def test_bare_ambiguous_frequency_is_rejected(text):
    with pytest.raises(Exception):
        parse_freq(text)
    with pytest.raises(SystemExit):
        build_parser().parse_args(["--freq", text])


@pytest.mark.parametrize("text, watts", [("200", 200.0), ("50k", 5e4), ("1.5M", 1.5e6), ("1e9", 1e9), ("85kW", 85e3), ("2G", 2e9)])
def test_parse_power(text, watts):
    assert parse_power(text) == pytest.approx(watts)


@pytest.mark.parametrize("text", ["5m", "abc", "k"])
def test_bad_power_is_rejected(text):
    with pytest.raises(Exception):
        parse_power(text)


@pytest.mark.parametrize("argv", [
    ["--freq", "5.8GHz", "--distance", "10", "--antenna", "offset"],                           # no power
    ["--power", "200", "--freq", "5.8GHz", "--antenna", "offset"],                             # no geometry
    ["--power", "200", "--freq", "5.8GHz", "--slant-range", "15", "--antenna", "offset"],      # envelope without angles
    ["--power", "200", "--freq", "5.8GHz", "--altitude", "5000", "--antenna", "offset"],       # altitude without offset
    ["--power", "200", "--freq", "5.8GHz", "--distance", "10"],                                # no antenna
    ["--power", "200", "--freq", "5.8GHz", "--distance", "10", "--antenna", "offset", "--band", "40", "25"],   # Spec.validate
])
def test_usage_errors_exit_with_status_2(argv):
    p = build_parser()
    with pytest.raises(SystemExit) as exc:
        spec_from_args(p.parse_args(argv), p)
    assert exc.value.code == 2
