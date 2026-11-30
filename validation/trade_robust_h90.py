"""TSP7: dense 2-D robust scan of the heading-90 cases (follow-up of report/TRADE_ROBUST.md §5).

TSP5 scored robust power (trade.case_power(objective="robust"): robust.score p_min_tol_w at +-0.25 dB x the 0.75 dB
feed line) on TS4's settings (walk-free line + a 25 x 12.5 mm band about it + the least-power optima) and pattern-
searched from the robust-best of those. At heading 90 the OC needed up to 3x its least power, so its robust valleys
may lie off that band. Here the robust power is scanned over the WHOLE walk-free (along, across) frame
(ad.search_axes bounds) of each design at the 6 cases 15 / 18 / 20 km x 0 / 30 deg at heading 90:

  1. coarse grid, step COARSE_M (25 mm; `--coarse 0.0125` for the grid-convergence check), every case per setting;
  2. per case, the K best grid points at least SEP_STEPS coarse steps apart, plus TSP5's robust F2 setting and TS4's
     least-power F2 setting as extra centres;
  3. around each centre a 5 mm grid +-25 mm, then a 1 mm grid +-6 mm around the best of that (the ~2 mm refine).
Settings are scored with trade.setting_row via trade._rows (the matrix code path; workers built by trade._init).

Inputs (read only): TS4 designs <TS4>/<key>/design.json + matrix.json (TS4 = $TS4_TRADE or designs/trade)
and TSP5 robust matrices <TSP5>/<key>/{matrix,focusing}.json (TSP5 = $TSP5_ROBUST or designs/trade_robust).
Output: designs/trade_robust_h90/<key>_<coarse mm>.json, done_<coarse mm> marker.

    python -m validation.trade_robust_h90 run [workers] [--coarse 0.025] [keys..]
    python -m validation.trade_robust_h90 spread [--coarse 0.025]   80 % window spread (dB), adds it to the json
    python -m validation.trade_robust_h90 table [--coarse 0.025]
"""
import json
import math
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from reflector_design.beamdesign import search

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import trade                                        # noqa: E402
from reflector_design.validation.trade_study import make_spec                                 # noqa: E402
from reflector_design.validation._common import DESIGNS, env_dir                              # noqa: E402

TS4 = str(env_dir("TS4_TRADE", DESIGNS / "trade"))
TSP5 = str(env_dir("TSP5_ROBUST", DESIGNS / "trade_robust"))
OUT = os.path.join(ROOT, "designs", "trade_robust_h90")
KEYS = ["offset_cassegrain_H2", "offset_gregorian_H2"]
RANGES_M, ANGLES_DEG, HEADINGS_DEG = [15e3, 18e3, 20e3], [0.0, 30.0], [90.0]
K, SEP_STEPS = 5, 3
LEVELS = ((0.005, 0.025), (0.001, 0.006))      # (step, half-width) of the nested refine grids, m


def _load(root, key, name):
    with open(os.path.join(root, key, name), encoding="utf-8") as fh:
        return json.load(fh)


def _grid(c, step, half):
    n = int(round(half / step))
    return [(c[0] + i * step, c[1] + j * step) for i in range(-n, n + 1) for j in range(-n, n + 1)]


def _picks(U, p, k, sep):
    """Indices of the k lowest finite powers whose points are at least sep apart (greedy)."""
    out = []
    for i in np.argsort(p):
        if not math.isfinite(p[i]) or len(out) == k:
            break
        if all(max(abs(U[i][0] - U[j][0]), abs(U[i][1] - U[j][1])) >= sep - 1e-9 for j in out):
            out.append(int(i))
    return out


def run_one(key, workers, coarse):
    d = _load(TS4, key, "design.json")
    spec = make_spec(dict(d["spec"], slant_ranges_m=RANGES_M, slant_angles_deg=ANGLES_DEG,
                          rectenna_headings_deg=HEADINGS_DEG))
    D, choice = d["dish_diameter_m"], d["choice"]
    ad, rect, cs = trade.build(spec, D, choice)
    labels = [c.label for c in cs]
    (a0, a1), (c0, c1) = [(a[-2], a[-1]) for a in ad.search_axes[:2]]
    inside = lambda u: a0 - 1e-9 <= u[0] <= a1 + 1e-9 and c0 - 1e-9 <= u[1] <= c1 + 1e-9
    key_u = lambda u: (round(u[0], 6), round(u[1], 6))

    # TSP5 robust F2 and TS4 least-power F2 settings at these cases (centres + the comparison)
    ref = {}
    for name, m, F in (("tsp5", _load(TSP5, key, "matrix.json"), _load(TSP5, key, "focusing.json")),
                       ("ts4_least", _load(TS4, key, "matrix.json"), None)):
        F = F or trade.focusing(m)
        for c in labels:
            i = m["labels"].index(c)
            n = F["F2"]["setting_index"][i]
            ref.setdefault(c, {})[name] = dict(kW=F["F2"]["per_case_kW"][i],
                                               u=[float(x) for x in ad.setting_to_u(tuple(m["settings"][n]))])

    seen = {}                                                    # u key -> per-case W

    def score(U, pool):
        U = [key_u(u) for u in dict.fromkeys(key_u(u) for u in U) if inside(u) and key_u(u) not in seen]
        rows = trade._map(pool, trade._rows, [search.round_key(ad.u_to_setting(u)) for u in U], workers)
        seen.update({u: r[0] for u, r in zip(U, rows)})

    t0 = time.time()
    pool = ProcessPoolExecutor(max_workers=workers, initializer=trade._init,
                               initargs=(spec.to_dict(), D, list(choice), "robust")) if workers > 1 else None
    if pool is None:
        trade._W.update(spec=spec, ad=ad, rect=rect, cases=cs, objective="robust")
    try:
        G = [(float(x), float(y)) for x in np.arange(a0, a1 + 1e-9, coarse) for y in np.arange(c0, c1 + 1e-9, coarse)]
        score(G, pool)
        t_coarse = time.time() - t0
        print("  %s: coarse %d settings in %.0f s" % (key, len(seen), t_coarse), flush=True)
        Gk = [key_u(u) for u in G if key_u(u) in seen]
        Pg = np.array([seen[u] for u in Gk])                     # N x C
        res = []
        for ci, c in enumerate(labels):
            centres = [Gk[i] for i in _picks(Gk, Pg[:, ci], K, SEP_STEPS * coarse)]
            centres += [tuple(ref[c][n]["u"]) for n in ("tsp5", "ts4_least")]
            fin = []
            for u0 in centres:
                u = u0
                for step, half in LEVELS:
                    pts = [key_u(v) for v in _grid(u, step, half)]
                    score(pts, pool)
                    pts = [v for v in pts if v in seen]
                    u = min(pts, key=lambda v: seen[v][ci])
                fin.append(dict(centre_mm=[round(1e3 * x, 1) for x in u0],
                                coarse_kW=round(seen[key_u(u0)][ci] / 1e3, 3) if key_u(u0) in seen else None,
                                best_mm=[round(1e3 * x, 1) for x in u], kW=round(seen[u][ci] / 1e3, 3)))
            ib = int(np.argmin([seen[v][ci] for v in seen]))
            ub = list(seen)[ib]
            best = seen[ub][ci] / 1e3
            res.append(dict(case=c, best_kW=round(best, 3), best_u_mm=[round(1e3 * x, 1) for x in ub],
                            best_setting_mm=[round(1e3 * x, 2) for x in ad.u_to_setting(ub)],
                            edge=bool(abs(ub[0] - a0) < 1e-6 or abs(ub[0] - a1) < 1e-6 or abs(ub[1] - c0) < 1e-6
                                      or abs(ub[1] - c1) < 1e-6),
                            coarse_best_kW=round(float(np.min(Pg[:, ci])) / 1e3, 3),
                            feasible=bool(best <= trade.CAP_W / 1e3), refines=fin,
                            tsp5=ref[c]["tsp5"], ts4_least=ref[c]["ts4_least"]))
            print("  %s %-38s best %8.2f kW at u %s mm (coarse %.2f, TSP5 %.2f, least %.2f)" % (
                key, c, best, res[-1]["best_u_mm"], res[-1]["coarse_best_kW"], ref[c]["tsp5"]["kW"],
                ref[c]["ts4_least"]["kW"]), flush=True)
    finally:
        if pool:
            pool.shutdown()
    out = dict(key=key, choice=choice, D=D, coarse_m=coarse, frame_m=[[a0, a1], [c0, c1]], axes=["along", "across"],
               n_settings=len(seen), timing=dict(coarse_s=round(t_coarse, 1), total_s=round(time.time() - t0, 1),
                                                 workers=workers),
               cases=res,
               # the coarse map for plotting / re-analysis (u in m, kW per case; inf -> null)
               coarse_u=Gk, coarse_kW=[[None if not math.isfinite(x) else round(x / 1e3, 3) for x in r] for r in Pg])
    json.dump(out, open(os.path.join(OUT, "%s_%gmm.json" % (key, 1e3 * coarse)), "w"))
    print("%s: %d settings, %.0f s" % (key, len(seen), time.time() - t0), flush=True)
    return out


def spread(coarse):
    """Mechanism: robust.score spread_db (narrowest window holding 80 % of the cells; robust power is finite only if
    it is <= the band narrowed by 2 x 0.25 dB = 1.54 dB) at TS4's least-power setting and at the scan's robust best."""
    from reflector_design.beamdesign import robust
    for key in KEYS:
        r = json.load(open(os.path.join(OUT, "%s_%gmm.json" % (key, 1e3 * coarse))))
        d = _load(TS4, key, "design.json")
        spec = make_spec(dict(d["spec"], slant_ranges_m=RANGES_M, slant_angles_deg=ANGLES_DEG,
                              rectenna_headings_deg=HEADINGS_DEG))
        ad, rect, cs = trade.build(spec, d["dish_diameter_m"], d["choice"])
        frac = spec.coverage_target_pct / 100.0
        for c, rc in zip(cs, r["cases"]):
            out = []
            for u in (rc["ts4_least"]["u"], [1e-3 * x for x in rc["best_u_mm"]]):
                v = trade._densities(ad, rect, ad.field(ad.u_to_setting(tuple(u))), c)
                out.append(robust.score(v, spec.s_lo, spec.s_hi, frac, trade.ROBUST_DB)["spread_db"])
            rc["spread_db_least"], rc["spread_db_robust"] = round(out[0], 3), round(out[1], 3)
            print("  %s %-38s spread at least-power setting %.2f dB, at robust best %.2f dB (limit %.2f)" % (
                key, c.label, out[0], out[1], robust.band_db(spec.s_lo, spec.s_hi) - 2 * trade.ROBUST_DB))
        json.dump(r, open(os.path.join(OUT, "%s_%gmm.json" % (key, 1e3 * coarse)), "w"))


def table(coarse):
    for key in KEYS:
        f = os.path.join(OUT, "%s_%gmm.json" % (key, 1e3 * coarse))
        if not os.path.exists(f):
            continue
        r = json.load(open(f))
        print("%s (coarse %g mm, %d settings, %.0f s)" % (key, 1e3 * coarse, r["n_settings"], r["timing"]["total_s"]))
        for c in r["cases"]:
            print("  %-38s least %7.2f | TSP5 %7.2f at %s | scan %7.2f at u %s setting %s | %+6.1f %%%s%s" % (
                c["case"], c["ts4_least"]["kW"], c["tsp5"]["kW"], [round(1e3 * x, 1) for x in c["tsp5"]["u"]],
                c["best_kW"], c["best_u_mm"], c["best_setting_mm"], 100 * (c["best_kW"] / c["tsp5"]["kW"] - 1),
                "  FEASIBLE" if c["feasible"] else "", "  EDGE" if c["edge"] else ""))


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    os.makedirs(OUT, exist_ok=True)
    args = sys.argv[1:]
    coarse = 0.025
    if "--coarse" in args:
        i = args.index("--coarse")
        coarse = float(args[i + 1])
        del args[i:i + 2]
    cmd = args[0] if args else ""
    if cmd == "run":
        w = int(args[1]) if len(args) > 1 else 6
        for k in args[2:] or KEYS:
            run_one(k, w, coarse)
        open(os.path.join(OUT, "done_%gmm" % (1e3 * coarse)), "w").write(time.ctime())
    elif cmd == "table":
        table(coarse)
    elif cmd == "spread":
        spread(coarse)
    else:
        raise SystemExit(__doc__)
