"""Tables for the v4 studies (designs/v4_*): every antenna type, ranked. Markdown on stdout.

    python validation/summarise_v4.py
"""
import json, pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
LABEL = {"offset": "Offset single", "offset_gregorian": "Offset Gregorian", "cassegrain": "Cassegrain (raised horn)",
         "cassegrain_vertex": "Cassegrain (vertex feed)", "ring_focus": "Ring focus", "cassegrain_shaped": "Shaped Cassegrain",
         "offset_fanbeam": "Offset fan-beam", "offset_cassegrain": "Offset Cassegrain"}


def kw(w):
    return "%.2f kW" % (w / 1e3) if w >= 1e3 else "%.0f W" % w


def feed(d):
    if d.get("feed_search"):
        c = next((x for x in d["feed_search"] if x["chosen"]), None)
        g = d["geometry"]
        return "%.3g × %.3g m; feed %g° / %g dB, aspect %g" % (g["aperture_x"]["mm"] / 1e3, g["aperture_y"]["mm"] / 1e3,
                                                                c["theta0_deg"], c["taper_dB"], c["aspect"]) if c else "—"
    h = d.get("horn_search")
    c = next((x for x in h if x["chosen"]), None) if h else None
    ht = "dual-mode " if d["spec"].get("horn_type") == "dual_mode" else ""
    if not c:
        return ht + "fixed horn"
    s = "%s%g° / %g dB / S %g" % (ht, c["theta0_deg"], c["taper_dB"], c["S"])
    if "aperture_taper_dB" in c:
        s += ", aperture %g dB" % c["aperture_taper_dB"]
    return s


def study(folder):
    ds = [json.load(open(f, encoding="utf-8")) for f in sorted(folder.glob("*/design.json"))]
    if not ds:
        return
    mp = ds[0]["spec"].get("sizing_objective") == "min_power"
    if mp:
        ds.sort(key=lambda d: (not d["performance"]["meets_target"], d["performance"]["required_source_W"]))
    else:
        ds.sort(key=lambda d: -d["performance"]["mean_inband_pct"])
    print("## %s\n" % folder.name)
    print("| # | Antenna | Dish (m) | %s | Worst case | τ floor | × floor | Feed | Gain (dBic) | F/B (dB) |" %
          ("Source power needed" if mp else "Mean in band"))
    print("|---|---|---|---|---|---|---|---|---|---|")
    for i, d in enumerate(ds, 1):
        p, tc, br = d["performance"], d.get("tau_check") or {}, d.get("back_radiation") or {}
        first = kw(p["required_source_W"]) + ("" if p["meets_target"] else " (misses)") if mp else "%.1f%%" % p["mean_inband_pct"]
        print("| %d | %s | %.2f | **%s** | %.1f%% | %s | %s | %s | %.1f | %s |" % (
            i, LABEL[d["spec"]["antenna"]], d["dish_diameter_m"], first, min(r["inband_pct"] for r in d["operating"]),
            kw(tc["floor_source_W"]) if tc else "—", ("%.2f×" % tc["design_over_floor"]) if tc.get("design_over_floor") else "—",
            feed(d), p["gain_dBic"], ("%.1f" % br["front_to_back_dB"]) if br else "—"))
    print()


for f in sorted(ROOT.glob("designs/v4_*")):
    study(f)
