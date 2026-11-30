"""Dish-size check on the trade-study leader (report/TRADE_STUDY_PLAN.md §1: "35 m for all; +-5 m check on the winner").

The leader is offset_gregorian H2 (dual-mode horn), choice [theta0 20 deg, taper 14 dB, S 0.05] at 35 m. For each
dish diameter D this runs exactly what validation/trade_study.py does for a point (same FIXED inputs: 5.8 GHz,
0.75 dB, WC175 guide, main 0.5 / sub 0.3 mm rms; the offset Gregorian geometry scales with D):

  fixed   the 35 m horn choice: trade.power_matrix over the 140 envelope cases, trade.focusing (F2, F1_feas, F0_feas),
          per-heading split                                              -> designs/trade_dish_size/D<D>/fixed/
  search  the designer's horn search at D (trade_study.horn_search, 12 screening cases); if its best choice differs
          from the fixed one in theta0 or taper (S changes the 35 m result by < 1.3 %), that choice also gets a
          matrix + focusing                                              -> designs/trade_dish_size/D<D>/search/

    python -m validation.trade_dish_size check              D = 35 m identity check against designs/trade (TS4)
    python -m validation.trade_dish_size run D [D ..] [-w N] fixed + search for each D (N workers, default 3)
    python -m validation.trade_dish_size matrix D t0 taper S [-w N]   one extra choice at D -> D<D>/choice_<t0>_<taper>_<S>/
    python -m validation.trade_dish_size table              print the comparison table (35 m row from designs/trade)
"""
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import trade                                                   # noqa: E402
from reflector_design.validation import trade_study as ts                                       # noqa: E402
from reflector_design.validation._common import DESIGNS, env_dir                              # noqa: E402

OUT = os.path.join(ROOT, "designs", "trade_dish_size")
POINT = dict(antenna="offset_gregorian", horn="H2", fd=None, sub=None, key="offset_gregorian_H2")
CHOICE = [20.0, 14.0, 0.05]                   # TS4 leader's choice at 35 m
REF_35 = os.path.join(env_dir("TRADE_REF", DESIGNS / "trade" / "offset_gregorian_H2"))   # TS4 screening (read only)


def envelope_sd(D):
    """The runner's spec dict for the leader at diameter D over the 140-case envelope."""
    sd = ts.spec_dict(POINT, trade.RANGES_M, trade.ANGLES_DEG, trade.HEADINGS_DEG)
    sd["dish_diameter_m"] = D
    return sd


def summarise(m, D, choice, extra=None):
    F = trade.focusing(m)
    short = [i for i, r in enumerate(m["range_km"]) if r <= trade.SHORT_KM[1] + 1e-9]
    out = dict(D=D, choice=list(choice), n_settings=len(m["settings"]), matrix_s=m["timing"]["total_s"],
               heading=dict((k, ts.by_heading(m, F[k]["per_case_kW"])) for k in ("F2", "F1_feas", "F0_feas")),
               short_heading_F2=ts.by_heading(dict(heading_deg=[m["heading_deg"][i] for i in short]),
                                              [F["F2"]["per_case_kW"][i] for i in short]),
               focusing=F, **(extra or {}))
    return out


def run_matrix(D, choice, folder, workers):
    f = os.path.join(folder, "point.json")
    if os.path.exists(f):
        return json.load(open(f))
    os.makedirs(folder, exist_ok=True)
    m = trade.power_matrix(ts.make_spec(envelope_sd(D)), D, choice, workers=workers, say=lambda s: print(s, flush=True))
    json.dump(m, open(os.path.join(folder, "matrix.json"), "w"), default=float)
    r = summarise(m, D, choice)
    json.dump(r, open(f, "w"), indent=1, default=float)
    print("D %.1f m %s: F2 worst %.1f kW, %d/140; %d settings, %.0f s" % (
        D, choice, r["focusing"]["F2"]["worst_kW"], r["focusing"]["F2"]["n_feasible"], r["n_settings"],
        r["matrix_s"]), flush=True)
    return r


def horn_search(D, workers):
    """trade_study.horn_search at diameter D (its module globals D_M / FIXED / OUT patched for the call)."""
    saved = ts.D_M, dict(ts.FIXED), ts.OUT
    ts.D_M, ts.OUT = D, os.path.join(OUT, "D%.1f" % D)
    ts.FIXED["dish_diameter_m"] = D
    try:
        return ts.horn_search(POINT, workers, say=lambda s: print(s, flush=True))
    finally:
        ts.D_M, ts.OUT = saved[0], saved[2]
        ts.FIXED.clear()
        ts.FIXED.update(saved[1])


def run(D, workers):
    t0 = time.time()
    base = os.path.join(OUT, "D%.1f" % D)
    run_matrix(D, CHOICE, os.path.join(base, "fixed"), workers)
    hs = horn_search(D, workers)          # writes base/offset_gregorian_H2/search.json
    best = hs["rows"][0]["choice"] if hs["rows"] else None
    if best and list(best[:2]) != CHOICE[:2]:
        run_matrix(D, best, os.path.join(base, "search"), workers)
    json.dump(dict(D=D, search_best=best, search_s=hs["time_s"], total_s=round(time.time() - t0, 1)),
              open(os.path.join(base, "done.json"), "w"))
    print("done D %.1f m in %.0f s" % (D, time.time() - t0), flush=True)


def check():
    """Identity check: at D = 35 m the script's spec and build reproduce two rows of the TS4 matrix (the line's
    middle setting and the 15 km 0 deg F2 setting) to 1e-6 relative."""
    m = json.load(open(os.path.join(REF_35, "matrix.json")))
    F = json.load(open(os.path.join(REF_35, "point.json")))["focusing"]
    spec = ts.make_spec(envelope_sd(35.0))
    ad, rect, cases = trade.build(spec, 35.0, CHOICE)
    assert [c.label for c in cases] == m["labels"]
    for idx in (m["n_line"] // 2, F["F2"]["setting_index"][0]):
        p, _ = trade.setting_row(ad, rect, cases, spec, tuple(m["settings"][idx]))
        a, b = np.array(p), np.array(m["source_W"][idx], float)
        ok = np.isfinite(b)
        assert np.array_equal(np.isfinite(a), ok)
        err = float(np.max(np.abs(a[ok] / b[ok] - 1))) if ok.any() else 0.0
        print("setting %s mm: %d finite cases, max rel diff %.2e" % (m["settings_mm"][idx], ok.sum(), err))
        assert err < 1e-6


def _row(r, label):
    F, h, sh = r["focusing"], r["heading"]["F2"], r["short_heading_F2"]
    return "%-6s %-18s %4d %8.1f %8.1f | %4d %4d %7.1f %7.1f | %8.1f %8.1f | %4d %6s | %4d" % (
        label, ",".join("%g" % c for c in r["choice"]), F["F2"]["n_feasible"], F["F2"]["worst_kW"],
        F["F2"]["short_worst_kW"], h["0"]["n_feasible"], h["90"]["n_feasible"], h["0"]["worst_kW"],
        h["90"]["worst_kW"], sh["0"]["worst_kW"], sh["90"]["worst_kW"], F["F1_feas"]["n_feasible"],
        "%.1f" % F["F1_feas"]["worst_kW"], F["F0_feas"]["n_feasible"])


def table():
    print("%-6s %-18s %4s %8s %8s | %4s %4s %7s %7s | %8s %8s | %4s %6s | %4s" % (
        "D m", "choice", "/140", "worst", "15-17", "h0", "h90", "h0 kW", "h90 kW", "s h0", "s h90", "F1f", "F1f kW",
        "F0f"))
    rows = []
    ref = json.load(open(os.path.join(REF_35, "point.json")))
    m35 = json.load(open(os.path.join(REF_35, "matrix.json")))
    rows.append((35.0, "fixed", summarise(m35, 35.0, ref["choice"])))
    for d in sorted(os.listdir(OUT)) if os.path.isdir(OUT) else []:
        for kind in sorted(os.listdir(os.path.join(OUT, d))) if os.path.isdir(os.path.join(OUT, d)) else []:
            f = os.path.join(OUT, d, kind, "point.json")
            if os.path.exists(f):
                r = json.load(open(f))
                rows.append((r["D"], kind, r))
    for D, kind, r in sorted(rows, key=lambda x: (x[0], x[1])):
        print(_row(r, "%.1f" % D), kind)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "check":
        check()
    elif cmd == "run":
        args = sys.argv[2:]
        w = 3
        if "-w" in args:
            i = args.index("-w")
            w = int(args[i + 1])
            del args[i:i + 2]
        for D in map(float, args):
            run(D, w)
        open(os.path.join(OUT, "done_%s" % "_".join(args)), "w").write("ok\n")
    elif cmd == "matrix":
        a = sys.argv[2:]
        w = int(a[a.index("-w") + 1]) if "-w" in a else 3
        D, ch = float(a[0]), [float(x) for x in a[1:4]]
        run_matrix(D, ch, os.path.join(OUT, "D%.1f" % D, "choice_%g_%g_%g" % tuple(ch)), w)
    elif cmd == "table":
        table()
    else:
        raise SystemExit(__doc__)
