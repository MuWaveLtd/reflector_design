"""Design runs behind the October 2026 presentation (validation/presentation_results.py makes the figures and data).

Phase 2: dual reflector, 160 m, 5 m^2 square rectenna (2.236 m side), 25-35 W/m^2, fixed focus (sub not moved:
GO + Fresnel valid, see report/PHYSICS_AUDIT_FULL.md Sec. 3); a 5 m primary as asked, and the tool's own optimum.
Phase 3: 35 m dish on the Phase 3 wing-panel rectenna (level, 1300 m site, 55-75 kft, 2 km offset, band
25-40 W/m^2 as in CLAUDE.md; the earlier 25-35 band was shown infeasible, TOLERANCES.md sec. 10; 80 % coverage
target), fixed focus, every dual-reflector type, so the best 35 m design can be picked.

    python -m validation.presentation_runs phase2|phase3 <out root>
"""
import math, os, sys
from reflector_design.beamdesign import Spec, design, write
from reflector_design.validation._common import ROOT
from reflector_design.validation._specs import BAND_W_M2, spec_from_saved

P3_BASE = ROOT / "designs/req_oct8/p3_panels_1300m_25-35/offset_gregorian/design.json"


def run(spec, out):
    d = design(spec.validate(), verbose=True)
    write(d, out)
    p = d["performance"]
    print("RESULT", out, d["dish_diameter_m"], round(p.get("required_source_W") or 0.0, 1), p["gain_dBic"], p["mean_inband_pct"])


def phase2(root):
    side = math.sqrt(5.0)
    for ant in ("offset_gregorian", "offset_cassegrain"):
        common = dict(power_w=1e6, freq_hz=5.79e9, distances_m=[160.0], antenna=ant, rectenna_side_m=side,
                      fixed_focus=True, s_lo=25.0, s_hi=35.0, sizing_objective="min_power", coverage_target_pct=80.0)
        run(Spec(dish_diameter_m=5.0, **common), os.path.join(root, "phase2_%s_5m_160m" % ant))
        run(Spec(dish_candidates_m=[1.5, 2.0, 3.0, 4.0, 5.0, 6.0], **common), os.path.join(root, "phase2_%s_sized_160m" % ant))


def phase3(root):
    for ant in ("offset_gregorian", "offset_cassegrain", "cassegrain"):
        spec = spec_from_saved(P3_BASE, validate=False, antenna=ant, dish_diameter_m=35.0, dish_candidates_m=None,
                               fixed_focus=True, s_lo=BAND_W_M2[0], s_hi=BAND_W_M2[1], site_altitude_m=1300.0,
                               horn_theta0_deg=None)
        run(spec, os.path.join(root, "phase3_%s_35m" % ant))


def phase3_refocus(root):
    """The 35 m offset Gregorian with the subreflector moved (refocused) per altitude, otherwise as phase3()."""
    spec = spec_from_saved(P3_BASE, validate=False, antenna="offset_gregorian", dish_diameter_m=35.0,
                           dish_candidates_m=None, fixed_focus=False, s_lo=BAND_W_M2[0], s_hi=BAND_W_M2[1],
                           site_altitude_m=1300.0, horn_theta0_deg=None)
    run(spec, os.path.join(root, "phase3_offset_gregorian_35m_refocus"))


if __name__ == "__main__":
    steps = {"phase2": phase2, "phase3": phase3, "phase3_refocus": phase3_refocus}
    if len(sys.argv) != 3 or sys.argv[1] not in steps:
        sys.exit("usage: python -m validation.presentation_runs %s <out root>" % "|".join(steps))
    steps[sys.argv[1]](sys.argv[2])
