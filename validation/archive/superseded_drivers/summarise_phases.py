"""Collect the Phase 2 / Phase 3 runs (designs/phase*/<antenna>/design.json) into comparison tables (markdown on stdout)."""
import json, pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
LABEL = {"offset": "Offset single", "offset_gregorian": "Offset Gregorian", "cassegrain": "Cassegrain (raised horn)",
         "cassegrain_vertex": "Cassegrain (vertex feed)", "ring_focus": "Ring focus"}


def kw(w):
    return "%.1f kW" % (w / 1e3) if w >= 1e3 else "%.0f W" % w


def fixed_power(folder):
    """Fixed-power studies (coverage objective): in-band share and RF delivered per antenna and dish."""
    rows = []
    for f in sorted(folder.glob("*/design.json")):
        d = json.load(open(f))
        rows.append(d)
    if not rows:
        return
    rows.sort(key=lambda d: -d["performance"]["mean_inband_pct"])
    s0 = rows[0]["spec"]
    print("## %s (%.0f W source, best coverage)" % (folder.name, s0["power_w"]))
    print()
    print("| Antenna | Dish (m) | Mean in band | Worst / best range in band | RF on rectenna (min–max) | Peak density on rectenna (min–max over ranges) | Gain, nominal (dBic) |")
    print("|---|---|---|---|---|---|---|")
    for d in rows:
        ops, p = d["operating"], d["performance"]
        print("| %s | %.1f | **%.1f%%** | %.1f%% / %.1f%% | %.0f–%.0f W | %.1f–%.1f W/m² | %.2f |" % (
            LABEL[d["spec"]["antenna"]], d["dish_diameter_m"], p["mean_inband_pct"], min(r["inband_pct"] for r in ops),
            max(r["inband_pct"] for r in ops), min(r["rectenna_W"] for r in ops), max(r["rectenna_W"] for r in ops),
            min(r["s_max"] for r in ops), max(r["s_max"] for r in ops), p["gain_dBic"]))
    print()
    Ds = sorted({z["D"] for d in rows for z in d["sizing"]})
    print("Mean in band by dish size:")
    print()
    print("| Antenna | " + " | ".join("%g m" % D for D in Ds) + " |")
    print("|---|" + "---|" * len(Ds))
    for d in rows:
        by = {z["D"]: z for z in d["sizing"]}
        print("| %s | %s |" % (LABEL[d["spec"]["antenna"]], " | ".join("%.1f%%" % by[D]["mean_inband_pct"] if D in by else "" for D in Ds)))
    print()
    best = rows[0]
    print("Best (%s, %.1f m) per range:" % (LABEL[best["spec"]["antenna"]], best["dish_diameter_m"]))
    print()
    ops = best["operating"]
    print("| Range | " + " | ".join("%.1f km" % (r["range_m"] / 1e3) for r in ops) + " |")
    print("|---|" + "---|" * len(ops))
    print("| In band | " + " | ".join("%.1f%%" % r["inband_pct"] for r in ops) + " |")
    print("| Source set to | " + " | ".join("%.1f kW" % (r["source_W"] / 1e3) for r in ops) + " |")
    print("| Density min–max (W/m²) | " + " | ".join("%.1f–%.1f" % (r["s_min"], r["s_max"]) for r in ops) + " |")
    print("| RF on rectenna | " + " | ".join("%.0f W" % r["rectenna_W"] for r in ops) + " |")
    print("| Gain at range (dBic) | " + " | ".join("%.1f" % r["beam"]["gain_at_range_dBic"] if r.get("beam") else "—" for r in ops) + " |")
    print("| −3 dB spot (m) | " + " | ".join("%.0f × %.0f" % (r["beam"]["bw3_x_m"], r["beam"]["bw3_y_m"]) if r.get("beam") and r["beam"]["bw3_x_m"] else "—" for r in ops) + " |")
    print()


for folder in sorted(ROOT.glob("designs/study_*")):
    fixed_power(folder)

for folder in sorted(ROOT.glob("designs/phase*")):
    rows = []
    for f in sorted(folder.glob("*/design.json")):
        d = json.load(open(f))
        p, s = d["performance"], d["spec"]
        ops = d["operating"]
        beam = [r.get("beam") or {} for r in ops]
        rows.append(dict(a=s["antenna"], D=d["dish_diameter_m"], P=p["required_source_W"],
                         Ph=p["required_source_W"] * 10 ** (-s["line_loss_db"] / 10), worst=p["worst_inband_pct"],
                         meets=all(r["inband_pct"] >= s["coverage_target_pct"] - 0.05 for r in ops),
                         rect=min(r["rectenna_W"] for r in ops), coll=min(r["beam_collection_pct"] for r in ops),
                         G=p["gain_dBic"], eff=p["aperture_efficiency_pct"],
                         gr=[b.get("gain_at_range_dBic") for b in beam], bw=[(b.get("bw3_x_m"), b.get("bw3_y_m")) for b in beam],
                         R=[r["range_m"] for r in ops], sizing=d["sizing"]))
    if not rows:
        continue
    rows.sort(key=lambda r: (not r["meets"], r["P"]))
    print("## %s\n" % folder.name)
    print("| Antenna | Dish (m) | Source power needed | Into horn | Worst range in band | RF on rectenna (min) | Horn→rectenna | Gain, nominal (dBic) |")
    print("|---|---|---|---|---|---|---|---|")
    for r in rows:
        print("| %s | %.2f | **%s** | %s | %.1f%%%s | %.0f W | %.1f%% | %.2f |" % (
            LABEL[r["a"]], r["D"], kw(r["P"]), kw(r["Ph"]), r["worst"], "" if r["meets"] else " (misses target)",
            r["rect"], r["coll"], r["G"]))
    print()
    print("Power needed by dish size (source power; '—' = misses the 90% target at some range):\n")
    Ds = sorted({z["D"] for r in rows for z in r["sizing"]})
    print("| Antenna | " + " | ".join("%g m" % D for D in Ds) + " |")
    print("|---|" + "---|" * len(Ds))
    for r in rows:
        by = {z["D"]: z for z in r["sizing"]}
        cells = []
        for D in Ds:
            z = by.get(D)
            cells.append("" if z is None else (kw(z["required_source_W"]) if z.get("meets_target") else "— (%.0f%%)" % z["worst_inband_pct"]))
        print("| %s | %s |" % (LABEL[r["a"]], " | ".join(cells)))
    print()
    best = rows[0]
    print("Best (%s, %.2f m) per range: gain at range (dBic) / −3 dB spot x × y (m):\n" % (LABEL[best["a"]], best["D"]))
    print("| Range | " + " | ".join("%g m" % R if R < 1e4 else "%.1f km" % (R / 1e3) for R in best["R"]) + " |")
    print("|---|" + "---|" * len(best["R"]))
    print("| Gain at range | " + " | ".join("%.1f" % g if g is not None else "—" for g in best["gr"]) + " |")
    print("| −3 dB spot | " + " | ".join("%s × %s" % tuple("%.1f" % v if v else "—" for v in w) for w in best["bw"]) + " |")
    print()
