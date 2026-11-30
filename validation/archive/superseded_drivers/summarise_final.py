"""Comparison tables for the final Phase 1 / Phase 3 runs (designs/phase1_final_*, designs/phase3_final_*), with the
tau ceiling. Markdown on stdout.

    python validation/summarise_final.py
"""
import json, pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
LABEL = {"offset": "Offset single", "offset_gregorian": "Offset Gregorian", "cassegrain": "Cassegrain (raised horn)",
         "cassegrain_vertex": "Cassegrain (vertex feed)", "ring_focus": "Ring focus"}


def kw(w):
    return "%.1f kW" % (w / 1e3) if w >= 1e3 else "%.0f W" % w


def load(folder):
    return [json.load(open(f)) for f in sorted(folder.glob("*/design.json"))]


def horn(d):
    h = d.get("horn_search")
    c = next((x for x in h if x["chosen"]), None) if h else None
    return "%g° / %g dB / S %g" % (c["theta0_deg"], c["taper_dB"], c["S"]) if c else "fixed"


def phase1(folder):
    ds = sorted(load(folder), key=lambda d: -d["performance"]["mean_inband_pct"])
    if not ds:
        return
    print("## %s (200 W source, best coverage)\n" % folder.name)
    print("| Antenna | Dish (m) | Mean in band | Worst range | Best range | Horn (θ0 / taper / S) | Gain (dBic) | τ floor | RF on rectenna (min–max) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for d in ds:
        ops, p = d["operating"], d["performance"]
        print("| %s | %.2f | **%.1f%%** | %.1f%% | %.1f%% | %s | %.2f | %s | %.0f–%.0f W |" % (
            LABEL[d["spec"]["antenna"]], d["dish_diameter_m"], p["mean_inband_pct"], min(r["inband_pct"] for r in ops),
            max(r["inband_pct"] for r in ops), horn(d), p["gain_dBic"], kw(d["tau_check"]["floor_source_W"]),
            min(r["rectenna_W"] for r in ops), max(r["rectenna_W"] for r in ops)))
    print()
    Ds = sorted({z["D"] for d in ds for z in d["sizing"]})
    print("Mean in band by dish size:\n")
    print("| Antenna | " + " | ".join("%g m" % D for D in Ds) + " |")
    print("|---|" + "---|" * len(Ds))
    for d in ds:
        by = {z["D"]: z for z in d["sizing"]}
        print("| %s | %s |" % (LABEL[d["spec"]["antenna"]], " | ".join("%.1f%%" % by[D]["mean_inband_pct"] if D in by else "" for D in Ds)))
    print()
    for d in ds[:2]:
        table(d)


def phase3(folder):
    ds = load(folder)
    if not ds:
        return
    ds.sort(key=lambda d: (not d["performance"]["meets_target"], d["performance"]["required_source_W"]))
    print("## %s (least power for >= 90%% in band at every case)\n" % folder.name)
    print("| Antenna | Dish (m) | Source power needed | τ floor (same dish) | ÷ floor | Worst altitude in band | Horn (θ0 / taper / S) | Gain (dBic) |")
    print("|---|---|---|---|---|---|---|---|")
    for d in ds:
        p, tc = d["performance"], d["tau_check"]
        print("| %s | %.1f | **%s** | %s | %.2f× | %.1f%%%s | %s | %.2f |" % (
            LABEL[d["spec"]["antenna"]], d["dish_diameter_m"], kw(p["required_source_W"]), kw(tc["floor_source_W"]),
            tc["design_over_floor"], p["worst_inband_pct"], "" if p["meets_target"] else " (misses)", horn(d), p["gain_dBic"]))
    print()
    Ds = sorted({z["D"] for d in ds for z in d["sizing"]})
    print("Source power needed by dish size ('—' = misses 90%% at some altitude); last row = τ floor:\n")
    print("| Antenna | " + " | ".join("%g m" % D for D in Ds) + " |")
    print("|---|" + "---|" * len(Ds))
    for d in ds:
        by = {z["D"]: z for z in d["sizing"]}
        print("| %s | %s |" % (LABEL[d["spec"]["antenna"]], " | ".join(
            "" if D not in by else (kw(by[D]["required_source_W"]) if by[D]["meets_target"] else "— (%.0f%%)" % by[D]["worst_inband_pct"])
            for D in Ds)))
    floors = {}
    for d in ds:
        for z in d["sizing"]:
            if z.get("tau_floor_source_W"):
                floors[z["D"]] = z["tau_floor_source_W"]
    print("| *τ floor* | %s |" % " | ".join(kw(floors[D]) if D in floors else "" for D in Ds))
    print()
    for d in ds[:2]:
        table(d)


def table(d):
    ops = d["operating"]
    lab = lambda r: ("%.0f kft" % (r["altitude_m"] / 0.3048 / 1e3)) if "altitude_m" in r else ("%g m" % r["range_m"])
    print("%s, %.2f m, per case:\n" % (LABEL[d["spec"]["antenna"]], d["dish_diameter_m"]))
    print("| Case | " + " | ".join(lab(r) for r in ops) + " |")
    print("|---|" + "---|" * len(ops))
    if "altitude_m" in ops[0]:
        print("| Slant range | " + " | ".join("%.2f km" % (r["range_m"] / 1e3) for r in ops) + " |")
        print("| Elevation | " + " | ".join("%.1f°" % r["elevation_deg"] for r in ops) + " |")
    print("| In band | " + " | ".join("%.1f%%" % r["inband_pct"] for r in ops) + " |")
    print("| Source set to | " + " | ".join(kw(r["source_W"]) for r in ops) + " |")
    print("| Density min–max (W/m²) | " + " | ".join("%.1f–%.1f" % (r["s_min"], r["s_max"]) for r in ops) + " |")
    print("| RF on rectenna | " + " | ".join("%.0f W" % r["rectenna_W"] for r in ops) + " |")
    print("| τ / η_max | " + " | ".join("%.3g / %.3g%%" % (r["tau"], r["eta_max_pct"]) for r in ops) + " |")
    print("| Gain at range (dBic) | " + " | ".join("%.1f" % r["beam"]["gain_at_range_dBic"] if r.get("beam") else "—" for r in ops) + " |")
    print("| −3 dB spot x × y (m) | " + " | ".join("%s × %s" % tuple("%.2f" % v if v else "—" for v in (r["beam"]["bw3_x_m"], r["beam"]["bw3_y_m"])) if r.get("beam") else "—" for r in ops) + " |")
    print()


for f in sorted(ROOT.glob("designs/phase1_final_*")):
    phase1(f)
for f in sorted(ROOT.glob("designs/phase2_1x5m_160m_*")):
    phase3(f)                                        # least-power study (same table layout)
for f in sorted(ROOT.glob("designs/phase3_final_*")):
    (phase1 if "50kW" in f.name else phase3)(f)      # fixed-power coverage study / least-power study
