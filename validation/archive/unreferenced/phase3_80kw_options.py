"""Can a 35 m dish serve 55-75 kft (2 km offset, 1300 m site, wing-panel rectenna) with about 80 kW? Variants of the
refocused design (subreflector moved per altitude): density band, coverage target, antenna type.

    python -m validation.phase3_80kw_options <out root>
"""
import json, os, sys
from reflector_design.beamdesign import Spec, design, write

P3_BASE = "designs/req_oct8/p3_panels_1300m_25-35/offset_gregorian/design.json"
VARIANTS = [
    # name, overrides
    ("og_refocus_25-35_80pct", dict(antenna="offset_gregorian")),
    ("og_refocus_25-40_80pct", dict(antenna="offset_gregorian", s_hi=40.0)),
    ("og_refocus_25-50_80pct", dict(antenna="offset_gregorian", s_hi=50.0)),
    ("og_refocus_min25_80pct", dict(antenna="offset_gregorian", s_hi=500.0)),
    ("og_refocus_25-35_70pct", dict(antenna="offset_gregorian", coverage_target_pct=70.0)),
    ("oc_refocus_25-35_80pct", dict(antenna="offset_cassegrain")),
    ("cg_refocus_25-35_80pct", dict(antenna="cassegrain")),
]


def main():
    root = sys.argv[1]
    base = json.load(open(P3_BASE, encoding="utf-8"))["spec"]
    only = sys.argv[2:]
    for name, over in VARIANTS:
        if only and name not in only:
            continue
        sd = {k: v for k, v in base.items() if k in Spec.__dataclass_fields__}
        sd.update(dish_diameter_m=35.0, dish_candidates_m=None, fixed_focus=False, s_lo=25.0, s_hi=35.0,
                  coverage_target_pct=80.0, site_altitude_m=1300.0, horn_theta0_deg=None)
        sd.update(over)
        d = design(Spec(**sd).validate(), verbose=False)
        write(d, os.path.join(root, name))
        p = d["performance"]
        rows = sorted(d["operating"], key=lambda r: r["altitude_m"])
        print("RESULT %-26s required %6.1f kW meets %s | per altitude kW %s | in band %s | RF on panels W %s | horn %s" % (
            name, p["required_source_W"] / 1e3, p["meets_target"], [round(r["source_W"] / 1e3, 1) for r in rows],
            [r["inband_pct"] for r in rows], [round(r["rectenna_W"]) for r in rows], d["choice"]), flush=True)


if __name__ == "__main__":
    main()
