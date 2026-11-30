"""Horn-grid edge check on the trade-study top 2 (task TSP4; report/TRADE_STUDY_PLAN.md §6 risk "the horn search grid
may bound the optimum ... widen it if a winner sits on an edge"). Results: report/TRADE_HORN_EDGES.md.

TS4 screening (designs/trade/summary.json) chose
  offset_gregorian_H2           [20, 14, 0.05]                      theta0 20 = low edge, S 0.05 = low edge
  cassegrain_fd0.40_sub2.0m_H2  ['equal_blockage', 0, 38, 16, 0.12] S 0.12 = high edge
on the grids theta0 THETA0[antenna], taper {10, 14, 18, 22} (+-2 dB in stage 2), S {0.05, 0.08, 0.12}.

This script re-runs exactly the TS4 pipeline (validation.trade_study.screen_point: designer horn search on the 12
screening cases, top 3 re-scored on the 140-case power matrix, F0-F2 focusing) with the widened lists in GRIDS, plus
the EXTRA choices (neighbours of the TS4 choice on the widened axis that the stage-2 search would not visit because
it refines around the search's own best horn). Everything else (frequency, line loss, WC175 guide, surfaces, cases)
is trade_study.FIXED. Output: designs/trade_horn_edges/<key>/ (gitignored), summary printed and written to
designs/trade_horn_edges/edges.json.

    python -m validation.trade_horn_edges [workers] [keys..]
"""
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import trade                                                  # noqa: E402
from reflector_design.validation import trade_study as ts                                      # noqa: E402

ts.OUT = os.path.join(ROOT, "designs", "trade_horn_edges")
# widened lists; the horn search drops horns outside designer.horn_limits (8 lambda aperture, 25 lambda flare)
GRIDS = {
    "offset_gregorian_H2": dict(horn_theta0_deg=[14.0, 17.0, 20.0, 23.0, 26.0, 32.0, 38.0],
                                horn_tapers_db=[10.0, 14.0, 18.0, 22.0],
                                horn_S=[0.02, 0.03, 0.04, 0.05, 0.08, 0.12]),
    "cassegrain_fd0.40_sub2.0m_H2": dict(horn_theta0_deg=[26.0, 32.0, 38.0, 44.0],
                                         horn_tapers_db=[10.0, 14.0, 18.0, 22.0],
                                         horn_S=[0.05, 0.08, 0.12, 0.16, 0.20, 0.25]),
}
# OG: S <= 0.04 at (20 deg, 14 dB) and S 0.05 at 17 deg exceed the 25 lambda flare limit (designer.horn_limits), so
# the only untried fitting neighbour of the TS4 choice is theta0 23 deg at S 0.05. Pass 2: (23, 14, 0.05) won pass 1,
# so its neighbours: theta0 26, S 0.04 (fits at 23 deg: 19.9 lambda flare), taper +-2 dB
EXTRA = {
    # shortcut: taper 12 / 16 dB at 23 deg not run (OG matrix ~5200 s on the shared PC; the 12-case search already
    # ranks 12 and 16 dB below 14 dB at 20 deg); run them if the OG goes to HFSS with this horn
    "offset_gregorian_H2": [[23.0, 14.0, 0.05], [26.0, 14.0, 0.05], [23.0, 14.0, 0.04]],
    # S 0.16 / 0.20 at the TS4 horn; pass 2: the TS4 choice itself (not in the widened search's top 3) and S 0.08
    "cassegrain_fd0.40_sub2.0m_H2": [["equal_blockage", 0.0, 38.0, 16.0, 0.16],
                                     ["equal_blockage", 0.0, 38.0, 16.0, 0.20],
                                     ["equal_blockage", 0.0, 38.0, 16.0, 0.12],
                                     ["equal_blockage", 0.0, 38.0, 16.0, 0.08],
                                     # pass 3: S fell monotonically to 0.08 on the matrix, so lower S, and the taper /
                                     # theta0 neighbours of (38, 16, 0.08)
                                     ["equal_blockage", 0.0, 38.0, 16.0, 0.05],
                                     ["equal_blockage", 0.0, 38.0, 16.0, 0.04],
                                     ["equal_blockage", 0.0, 38.0, 16.0, 0.03],
                                     ["equal_blockage", 0.0, 38.0, 14.0, 0.08],
                                     ["equal_blockage", 0.0, 38.0, 18.0, 0.08],
                                     ["equal_blockage", 0.0, 32.0, 16.0, 0.08],
                                     ["equal_blockage", 0.0, 44.0, 16.0, 0.08]],
}
# matrices of the horn search's top choices; OG 1: its widened search returns TS4's top 3 unchanged (the S <= 0.04
# horns do not fit), so one matrix (a reproduction of TS4's choice) is enough
N_RESCORE = {"offset_gregorian_H2": 1}
# TS4 result (designs/trade/summary.json, rd-TS4) for the before/after table
BEFORE = {"offset_gregorian_H2": dict(choice=[20.0, 14.0, 0.05], worst_kW=93.172, n_feasible=132, short_kW=88.493),
          "cassegrain_fd0.40_sub2.0m_H2": dict(choice=["equal_blockage", 0.0, 38.0, 16.0, 0.12], worst_kW=100.952,
                                               n_feasible=119, short_kW=87.47)}

_spec_dict = ts.spec_dict


def spec_dict(p, *a, **k):
    """trade_study.spec_dict with the widened horn lists of the point (if any)."""
    return dict(_spec_dict(p, *a, **k), **GRIDS.get(p.get("key"), {}))


ts.spec_dict = spec_dict


def on_edge(value, grid):
    return value <= min(grid) or value >= max(grid)


def add_extra(key, workers, say=print):
    """Matrix + focusing of each EXTRA choice not yet re-scored; the best (ts.rank_key) becomes the point's choice."""
    folder = os.path.join(ts.OUT, key)
    r = json.load(open(os.path.join(folder, "point.json")))
    p = r["point"]
    done = [c["search_choice"] for c in r["rescored"]]
    for choice in EXTRA.get(key, []):
        if choice in done:
            continue
        sd, ch = ts.freeze(p, spec_dict(p, trade.RANGES_M, trade.ANGLES_DEG, trade.HEADINGS_DEG), choice)
        m = trade.power_matrix(ts.make_spec(sd), ts.D_M, ch, workers=workers, say=lambda s: None)
        F = trade.focusing(m)
        better = ts.rank_key(F) < ts.rank_key(r["focusing"])
        say("  %s extra %s: F2 worst %.1f kW, %d/140, 15-17 km %.1f kW (%.0f s)%s" % (
            key, choice, F["F2"]["worst_kW"], F["F2"]["n_feasible"], F["F2"]["short_worst_kW"],
            m["timing"]["total_s"], " -> chosen" if better else ""))
        r["rescored"].append(dict(search_choice=choice, choice=ch, focusing=ts._compact(F), extra=True))
        if better:
            json.dump(m, open(os.path.join(folder, "matrix.json"), "w"), default=float)
            json.dump(dict(spec=sd, choice=ch, dish_diameter_m=ts.D_M), open(os.path.join(folder, "design.json"), "w"),
                      indent=1)
            r.update(choice=ch, search_choice=choice, sub_diameter_m=sd.get("sub_diameter_m"), focusing=F,
                     heading=dict((k, ts.by_heading(m, F[k]["per_case_kW"])) for k in ("F2", "F1_feas", "F0_feas")),
                     n_settings=len(m["settings"]))
        r["time_s"] = round(r["time_s"] + m["timing"]["total_s"], 1)
        json.dump(r, open(os.path.join(folder, "point.json"), "w"), indent=1, default=float)
    return r


def report(keys):
    out = {}
    for key in keys:
        r = json.load(open(os.path.join(ts.OUT, key, "point.json")))
        g, b, F2 = r["search"]["horn_grid"], BEFORE[key], r["focusing"]["F2"]
        c = r["search_choice"]
        th, tp, S = c[2:5] if isinstance(c[0], str) else c[:3]     # axisym choices lead with (sizing, rim ext)
        out[key] = dict(grid=g, before=b, choice=r["search_choice"],
                        edge=dict(theta0=on_edge(th, g["theta0"]), taper=on_edge(tp, g["taper"]), S=on_edge(S, g["S"])),
                        after=dict(worst_kW=F2["worst_kW"], n_feasible=F2["n_feasible"], short_kW=F2["short_worst_kW"],
                                   worst_case=F2["worst_case"]),
                        search_n=r["search"]["n_candidates"], search_s=r["search"]["time_s"], time_s=r["time_s"],
                        rescored=[dict(choice=c["search_choice"], worst_kW=c["focusing"]["F2"]["worst_kW"],
                                       n_feasible=c["focusing"]["F2"]["n_feasible"],
                                       short_kW=c["focusing"]["F2"]["short_worst_kW"]) for c in r["rescored"]],
                        search_top=r["search"]["rows"][:8])
        print("%s grid %s\n  before %s %d/140 worst %.2f 15-17 %.2f\n  after  %s %d/140 worst %.2f 15-17 %.2f edge %s"
              % (key, g, b["choice"], b["n_feasible"], b["worst_kW"], b["short_kW"], r["search_choice"],
                 F2["n_feasible"], F2["worst_kW"], F2["short_worst_kW"], out[key]["edge"]))
        for c in out[key]["rescored"]:
            print("    %-40s %6.2f kW %3d/140 15-17 %6.2f" % (c["choice"], c["worst_kW"], c["n_feasible"], c["short_kW"]))
    json.dump(out, open(os.path.join(ts.OUT, "edges.json"), "w"), indent=1, default=float)
    return out


if __name__ == "__main__":
    import warnings
    warnings.simplefilter("ignore")
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    keys = sys.argv[2:] or list(GRIDS)
    os.makedirs(ts.OUT, exist_ok=True)
    pts = {p["key"]: p for p in ts.points()}
    t0 = time.time()
    for key in keys:
        t1 = time.time()
        ts.N_RESCORE = N_RESCORE.get(key, 3)
        ts.screen_point(pts[key], workers, say=lambda s: print(s, flush=True))
        add_extra(key, workers, say=lambda s: print(s, flush=True))
        print("%s done %.0f s" % (key, time.time() - t1), flush=True)
    report(keys)
    open(os.path.join(ts.OUT, "done_" + "_".join(k[:6] for k in keys)), "w").write("%.0f\n" % (time.time() - t0))
