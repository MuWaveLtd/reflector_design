"""Benchmark of settings_search "global" (search.global_search) against "dense" on the design-review envelope.

Envelope: the design review's "full" case set (validation/design_review_sweeps.py): aircraft 55-75 kft every 5 kft over
a site at 1300 m, slant 0 / 10 / 20 deg, wing heading 0 and 90 deg (30 cases), at 35 m, Phase 3 inputs
(validation/_specs.phase3_spec) with sizing_objective "min_power" (the coverage objective with power_w 1e9 would rank
settings by in-band share at any power). Objectives: least power (settings_objective "rank") and robust
(settings_objective "robust", +-0.25 dB). Each type is evaluated with its default design (offset Cassegrain: the 35 m
baseline choice 14 deg / 12 dB / S 0.12 / trial 18), the same design for both searches, so only the search differs.

Output: designs/global_search_bench/<type>_<objective>_<angle>_<mode>.json (per-case source W, settings, seconds) and
a table: per type and objective, worst and mean source power, the largest per-case excess of each search over the
other, and the time.

    python -m validation.global_search_bench [workers]
Run with NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 (and on Linux NUMBA_THREADING_LAYER=workqueue).
"""
import json
import math
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

from reflector_design.beamdesign import designer

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

OUT = os.environ.get("BEAMDESIGN_OUT") or os.path.join(ROOT, "designs", "global_search_bench")
SITE_M, FT = 1300.0, 0.3048
ALTS_KFT = [55, 60, 65, 70, 75]
ANGLES = [0.0, 10.0, 20.0]
TYPES = dict(offset_cassegrain=(14.0, 12.0, 0.12, 18), offset_gregorian=None, cassegrain=None, gregorian=None)
OBJECTIVES = ("rank", "robust")
MODES = ("dense", "global", "global_repoint")
REPOINT_MAX_M = 150.0      # mode global_repoint: aim shift bound along x at the rectenna (offset types only)
D_M = 35.0


def range_m(kft, slant_deg):
    return (kft * 1e3 * FT - SITE_M) / math.cos(math.radians(slant_deg))


def job(args):
    ant, obj, ang, mode = args
    f = os.path.join(OUT, "%s_%s_%g_%s.json" % (ant, obj, ang, mode))
    if os.path.exists(f):
        return json.load(open(f))
    warnings.simplefilter("ignore")
    from reflector_design.validation._specs import phase3_spec
    from reflector_design.beamdesign import em
    from reflector_design.beamdesign.horn import use as horn_use
    over = dict(sizing_objective="min_power", slant_ranges_m=[range_m(a, ang) for a in ALTS_KFT],
                slant_angles_deg=[ang], rectenna_headings_deg=[0.0, 90.0], settings_search=mode,
                settings_objective=obj)
    if mode == "global_repoint":
        over.update(settings_search="global", repoint_max_m=REPOINT_MAX_M)
    if ant in ("cassegrain", "gregorian"):
        over["main_f_over_d"] = 0.35
    sp = phase3_spec(ant, **over)
    em.set_frequency(sp.freq_hz)
    horn_use(sp.horn_type, sp.feed_model, sp.horn_input_radius_m)
    t0 = time.time()
    ev = designer._operate(sp, D_M, TYPES[ant])[4]
    rows = [dict(range_km=round(r["range_m"] / 1e3, 3), heading_deg=r.get("heading_deg"), source_W=r["source_W"],
                 inband_pct=r["inband_pct"], margin_dB=r.get("margin_dB"),
                 setting_mm={k: v for k, v in r.items() if k.endswith("_mm") and ("sub" in k)},
                 aim_dx_m=r.get("aim_dx_m"))
            for r in ev["rows"]]
    out = dict(antenna=ant, objective=obj, angle=ang, mode=mode, secs=round(time.time() - t0, 1), rows=rows)
    os.makedirs(OUT, exist_ok=True)
    json.dump(out, open(f, "w"), indent=1)
    return out


def table(res):
    by = {}
    for r in res:
        by.setdefault((r["antenna"], r["objective"], r["mode"]), []).append(r)
    lines = ["%-18s %-7s %9s %9s %9s %9s %8s %8s %7s %7s" % ("type", "obj", "worst_d", "worst_g", "mean_d", "mean_g",
                                                                "g>d max", "d>g max", "t_d s", "t_g s")]
    for ant in TYPES:
        for obj in OBJECTIVES:
            d = [x for r in by.get((ant, obj, "dense"), []) for x in r["rows"]]
            g = [x for r in by.get((ant, obj, "global"), []) for x in r["rows"]]
            if not d or not g or len(d) != len(g):
                continue
            pd = [x["source_W"] / 1e3 for x in d]
            pg = [x["source_W"] / 1e3 for x in g]
            rel = [(b - a) / a * 100 for a, b in zip(pd, pg)]
            td = sum(r["secs"] for r in by[(ant, obj, "dense")])
            tg = sum(r["secs"] for r in by[(ant, obj, "global")])
            lines.append("%-18s %-7s %9.1f %9.1f %9.1f %9.1f %7.2f%% %7.2f%% %7.0f %7.0f" % (
                ant, obj, max(pd), max(pg), sum(pd) / len(pd), sum(pg) / len(pg), max(rel), -min(rel), td, tg))
            rp = [x for r in by.get((ant, obj, "global_repoint"), []) for x in r["rows"]]
            if len(rp) == len(g):
                pr = [x["source_W"] / 1e3 for x in rp]
                tr = sum(r["secs"] for r in by[(ant, obj, "global_repoint")])
                worst = lambda p, h: max(v for v, x in zip(p, g) if x["heading_deg"] == h)
                lines.append("%-18s %-7s re-pointed: worst %.1f kW (heading 0: %.1f, heading 90: %.1f; without "
                             "re-pointing %.1f / %.1f), mean %.1f kW, %.0f s" % (
                                 "", "", max(pr), worst(pr, 0.0), worst(pr, 90.0), worst(pg, 0.0), worst(pg, 90.0),
                                 sum(pr) / len(pr), tr))
    return "\n".join(lines)


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    jobs = [(a, o, g, m) for a in TYPES for o in OBJECTIVES for g in ANGLES for m in MODES
            if m != "global_repoint" or a.startswith("offset")]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        res = []
        for r in ex.map(job, jobs):
            res.append(r)
            print("%-18s %-6s %4g deg %-6s %6.1f s  worst %.1f kW" % (r["antenna"], r["objective"], r["angle"],
                  r["mode"], r["secs"], max(x["source_W"] for x in r["rows"]) / 1e3), flush=True)
    print(table(res))


if __name__ == "__main__":
    main()
