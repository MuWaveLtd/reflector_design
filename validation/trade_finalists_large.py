"""TSP8: finalist checks on the 37.5 m and 40 m offset Gregorians of TSP1 (report/TRADE_LARGE_DISH.md).

The same checks TS4 / TSP5 / TSP6 ran on the 35 m OG leader, through the same code:
  metrics  TS2 pointing / surface / actuator at robust settings (6 cases, heading 0) and TS3 physical metrics at
           15 km 0 deg and 24 km 30 deg (heading 0, full-envelope F2 setting): trade_study.metrics_point
  robust   the +-0.25 dB robust power matrix on the TSP1 settings + robust per-case refine (as trade_robust.run_one)
  po       full-scale vector PO vs GO at chosen cases (trade_po_og.run)

Inputs (read only): TSP1's matrices, TSP1 = $TSP1_DISH (default: the archive copy under
designs/trade_results/rd-TSP1/trade_dish_size), folders
D37.5/search (horn [20, 18, 0.08]) and D40.0/search ([20, 22, 0.08]). `setup` copies them with a design.json
into designs/trade_large/D<D>/ and checks that the rebuilt design reproduces two matrix rows (identity).
trade_study / trade_po_og read the module globals D_M (diameter), OUT and ROOT; they are patched per call.

    python validation/trade_finalists_large.py setup
    python validation/trade_finalists_large.py metrics D [D ..]
    python validation/trade_finalists_large.py robust D [-w N]
    python validation/trade_finalists_large.py po D [km:deg:heading ..]     (default: worst case + 15-17 km worst)
    python validation/trade_finalists_large.py table
"""
import json
import os
import shutil
import sys
import time
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(1, os.path.dirname(HERE))
import reflector_design.validation.trade_study as ts                                                     # noqa: E402
import reflector_design.validation.trade_po_og as po                                                     # noqa: E402  (same ts module object)
from reflector_design.beamdesign import trade                                                 # noqa: E402
from reflector_design.validation._common import DESIGNS as DESIGNS_DIR, env_dir                              # noqa: E402

OUT = os.path.join(ts.ROOT, "designs", "trade_large")
TSP1 = str(env_dir("TSP1_DISH", DESIGNS_DIR / "trade_results" / "rd-TSP1" / "trade_dish_size"))
DESIGNS = {37.5: [20.0, 18.0, 0.08], 40.0: [20.0, 22.0, 0.08]}
REF35 = dict(ts4=str(env_dir("TS4_TRADE", DESIGNS_DIR / "trade_results" / "rd-TS4" / "trade")) + "/offset_gregorian_H2",
             robust=str(env_dir("TSP5_ROBUST", DESIGNS_DIR / "trade_results" / "rd-TSP5" / "trade_robust")) + "/offset_gregorian_H2",
             po=str(env_dir("TSP6_PO", DESIGNS_DIR / "trade_results" / "rd-TSP6" / "trade_po")) + "/offset_gregorian_H2")
POINT = dict(antenna="offset_gregorian", horn="H2", fd=None, sub=None, key="offset_gregorian_H2")


def folder(D):
    return os.path.join(OUT, "D%.1f" % D)


def _load(*p):
    with open(os.path.join(*p), encoding="utf-8") as fh:
        return json.load(fh)


def setup():
    for D, ch in DESIGNS.items():
        src, dst = os.path.join(TSP1, "D%.1f" % D, "search"), folder(D)
        os.makedirs(dst, exist_ok=True)
        r = _load(src, "point.json")
        assert r["choice"] == ch, (D, r["choice"])
        for f in ("matrix.json", "point.json"):
            shutil.copyfile(os.path.join(src, f), os.path.join(dst, f))
        sd = ts.spec_dict(POINT, trade.RANGES_M, trade.ANGLES_DEG, trade.HEADINGS_DEG)   # = trade_dish_size.envelope_sd
        sd["dish_diameter_m"] = D
        json.dump(dict(spec=sd, choice=ch, dish_diameter_m=D), open(os.path.join(dst, "design.json"), "w"), indent=1)
        # identity: the rebuilt design reproduces TSP1's matrix at the worst case's and 15 km 0 deg's F2 settings
        m, F = _load(dst, "matrix.json"), r["focusing"]
        spec = ts.make_spec(sd)
        ad, rect, cases = trade.build(spec, D, ch)
        assert [c.label for c in cases] == m["labels"]
        for idx in {F["F2"]["setting_index"][ts._case_index(m, 24, 30, 90)], F["F2"]["setting_index"][0]}:
            p, _ = trade.setting_row(ad, rect, cases, spec, tuple(m["settings"][idx]))
            a, b = np.array(p), np.array(m["source_W"][idx], float)
            ok = np.isfinite(b)
            assert np.array_equal(np.isfinite(a), ok)
            err = float(np.max(np.abs(a[ok] / b[ok] - 1)))
            print("D %.1f setting %s mm: %d finite cases, max rel diff %.1e" % (D, m["settings_mm"][idx], ok.sum(), err))
            assert err < 1e-6


def metrics(D):
    ts.OUT, ts.D_M = OUT, D
    return ts.metrics_point("D%.1f" % D)


def robust(D, workers):
    out = os.path.join(folder(D), "robust")
    if os.path.exists(os.path.join(out, "focusing.json")):
        return
    d, m0 = _load(folder(D), "design.json"), _load(folder(D), "matrix.json")
    t0 = time.time()
    m = trade.power_matrix(ts.make_spec(d["spec"]), D, d["choice"], settings=m0["settings"], workers=workers,
                           objective="robust", say=lambda s: print("  D%.1f%s" % (D, s), flush=True))
    os.makedirs(out, exist_ok=True)
    json.dump(m, open(os.path.join(out, "matrix.json"), "w"), default=float)
    json.dump(trade.focusing(m), open(os.path.join(out, "focusing.json"), "w"), default=float)
    print("D %.1f: robust matrix %d settings, %.0f s" % (D, len(m["settings"]), time.time() - t0), flush=True)


def short_worst_case(D):
    """(km, deg, heading) of the F2 worst case at 15-17 km."""
    m, F = _load(folder(D), "matrix.json"), _load(folder(D), "point.json")["focusing"]["F2"]
    i = max((i for i, r in enumerate(m["range_km"]) if r <= trade.SHORT_KM[1] + 1e-9), key=lambda i: F["per_case_kW"][i])
    return m["range_km"][i], m["psi_deg"][i], m["heading_deg"][i]


def run_po(D, cases):
    # trade_po_og writes to ts.ROOT/designs/trade_po/<folder name> -> designs/trade_large/po/designs/trade_po/D<D>/
    ts.D_M, ts.ROOT = D, os.path.join(OUT, "po")
    po.run(folder(D), cases or [(24.0, 30.0, 90.0), short_worst_case(D)])


# ---------------------------------------------------------------------------------------------------------------
# side-by-side table
# ---------------------------------------------------------------------------------------------------------------
def _summ(mfold, rob, pofold):
    s = {}
    p = _load(mfold, "point.json")["focusing"]
    m = _load(mfold, "matrix.json")
    s["least"] = dict(n=p["F2"]["n_feasible"], worst=p["F2"]["worst_kW"], short=p["F2"]["short_worst_kW"],
                      heading=ts.by_heading(m, p["F2"]["per_case_kW"]))
    if os.path.exists(os.path.join(rob, "focusing.json")):
        F, mr = _load(rob, "focusing.json"), _load(rob, "matrix.json")
        s["robust"] = dict(n=F["F2"]["n_feasible"], worst=F["F2"]["worst_kW"], short=F["F2"]["short_worst_kW"],
                           worst_case=F["F2"]["worst_case"], heading=ts.by_heading(mr, F["F2"]["per_case_kW"]),
                           F1=F["F1_feas"]["n_feasible"], F1_worst=F["F1_feas"]["worst_kW"],
                           F0=F["F0_feas"]["n_feasible"], timing=mr["timing"])
    if os.path.exists(os.path.join(mfold, "metrics.json")):
        s["metrics"] = _load(mfold, "metrics.json")
    s["po"] = [_load(pofold, f) for f in sorted(os.listdir(pofold)) if f.endswith(".json")] \
        if os.path.isdir(pofold) else []
    return s


def table():
    cols = {"35 m (TS4)": _summ(REF35["ts4"], REF35["robust"], REF35["po"])}
    for D in DESIGNS:
        cols["%g m" % D] = _summ(folder(D), os.path.join(folder(D), "robust"),
                                 os.path.join(OUT, "po", "designs", "trade_po", "D%.1f" % D))
    rows = []

    def row(name, fn):
        vals = []
        for s in cols.values():
            try:
                vals.append(fn(s))
            except (KeyError, IndexError, TypeError, ValueError):
                vals.append("-")
        rows.append((name, vals))

    f1 = lambda x: "%.1f" % x
    row("Horn [theta0, taper, S]", lambda s: ", ".join("%g" % c for c in s["metrics"]["physical"][0]["choice"]))
    row("Least F2 feasible /140, worst kW", lambda s: "%d, %.1f" % (s["least"]["n"], s["least"]["worst"]))
    row("Least F2 15-17 km worst kW", lambda s: f1(s["least"]["short"]))
    row("Robust F2 feasible /140, worst kW", lambda s: "%d, %.1f" % (s["robust"]["n"], s["robust"]["worst"]))
    row("Robust 15-17 km worst kW", lambda s: f1(s["robust"]["short"]))
    row("Robust h0 n / worst, h90 n / worst", lambda s: "%d / %.1f, %d / %.1f" % (
        s["robust"]["heading"]["0"]["n_feasible"], s["robust"]["heading"]["0"]["worst_kW"],
        s["robust"]["heading"]["90"]["n_feasible"], s["robust"]["heading"]["90"]["worst_kW"]))
    row("Robust F1_feas n / worst, F0_feas n", lambda s: "%d / %.1f, %d" % (
        s["robust"]["F1"], s["robust"]["F1_worst"], s["robust"]["F0"]))
    for c in range(6):
        row("TS2 case %d least / robust / 2.5 / 5 mdeg kW" % c, lambda s, c=c: "%s: %.1f / %.1f / %.1f / %.1f" % (
            (lambda q: "%g/%g" % (q["range_m"] / 1e3, q["slant_deg"]))(s["metrics"]["pointing"]["cases"][c]),
            s["metrics"]["pointing"]["cases"][c]["p_least_kW"], s["metrics"]["pointing"]["cases"][c]["p_robust_kW"],
            s["metrics"]["pointing"]["cases"][c]["p_point_kW"]["2.5"],
            s["metrics"]["pointing"]["cases"][c]["p_point_kW"]["5.0"]))
    row("Pointing worst kW 2.5 / 5 mdeg", lambda s: "%.1f / %.1f" % (
        s["metrics"]["pointing"]["worst_kW"]["2.5"], s["metrics"]["pointing"]["worst_kW"]["5.0"]))
    row("Allowable main rms mm (all / feasible)", lambda s: "%.2f / %.2f" % (
        s["metrics"]["surface"]["allowable_rms_mm"], s["metrics"]["surface"]["allowable_rms_feasible_mm"]))
    row("Surface worst median ratio at 1.0 mm", lambda s: "%.3f" % s["metrics"]["surface"]["worst_median_ratio"]["1.0"])
    row("Zernike worst (axial refocus), 1 mm", lambda s: "%s %.3f" % max(
        ((k, max(c["zernike"][k]["axial"] for c in s["metrics"]["surface"]["cases"])) for k in
         s["metrics"]["surface"]["cases"][0]["zernike"]), key=lambda kv: kv[1]))
    row("Sub stroke along / across mm", lambda s: "%.1f / %.1f" % (
        s["metrics"]["actuator"]["stroke_search_mm"]["along"], s["metrics"]["actuator"]["stroke_search_mm"]["across"]))
    row("Steer mdeg/mm across / dx / dz (aperture)", lambda s: " / ".join(
        "%.2f..%.2f" % (min(c["steer_aper_mdeg_per_mm"][a][0] for c in s["metrics"]["actuator"]["cases"]),
                        max(c["steer_aper_mdeg_per_mm"][a][0] for c in s["metrics"]["actuator"]["cases"]))
        for a in ("across", "dx", "dz")))
    ph = lambda s, i: s["metrics"]["physical"][i]
    row("Sub size m (lambda)", lambda s: "%.2f x %.2f (%.0f x %.0f)" % (
        ph(s, 0)["sub"]["major_m"], ph(s, 0)["sub"]["minor_m"], ph(s, 0)["sub"]["major_lambda"],
        ph(s, 0)["sub"]["minor_lambda"]))
    row("Blockage area", lambda s: "%.2f %%" % (100 * ph(s, 0)["blockage"]["area_fraction"]))
    row("Horn aperture m / length m", lambda s: "%.3f / %.2f" % (
        ph(s, 0)["horn"]["aperture_diameter_m"], ph(s, 0)["horn"]["length_with_waveguide_m"]))
    row("Envelope boresight x offset-plane x across m", lambda s: "%.1f x %.1f x %.1f" % (
        ph(s, 0)["envelope"]["along_boresight_m"], ph(s, 0)["envelope"]["width_offset_plane_m"],
        ph(s, 0)["envelope"]["width_across_m"]))
    row("Spill total 15/0, 24/30", lambda s: "%.2f / %.2f %%" % tuple(100 * ph(s, i)["spillover"]["total"] for i in (0, 1)))
    row("Far-field 1st SLL dB 15/0, 24/30", lambda s: "%.1f / %.1f" % tuple(
        ph(s, i)["first_sidelobe"]["far_field_dB"] for i in (0, 1)))
    row("Near-field 1st SLL dB 15/0, 24/30", lambda s: "%.1f / %.1f" % tuple(
        ph(s, i)["first_sidelobe"]["near_field_dB"] for i in (0, 1)))
    row("Outside wing 15/0, 24/30", lambda s: "%.2f / %.2f %%" % tuple(
        100 * ph(s, i)["wing"]["outside_wing_fraction"] for i in (0, 1)))
    row("F2 kW at 15/0, 24/30 (h0)", lambda s: "%.1f / %.1f" % tuple(ph(s, i)["source_kW_F2"] for i in (0, 1)))
    row("Physical warnings", lambda s: "; ".join(w for i in (0, 1) for w in ph(s, i)["warnings"]) or "none")
    row("Metrics runtime s", lambda s: "%.0f" % s["metrics"]["time_s"]["total"])
    for c in range(5):
        row("PO case %d: GO / PO kW, rms, PO best in-band" % c, lambda s, c=c: "%s h%g: %.2f / %.2f (%+.1f %%), %.2f %%, %.1f %%" % (
            s["po"][c]["case"].split(" / phi")[0].replace("R ", "").replace(" / psi", ""), s["po"][c]["heading_deg"],
            s["po"][c]["go_kW"], s["po"][c]["po_kW"], 100 * (s["po"][c]["po_over_go_power"] - 1),
            s["po"][c]["rms_diff_pct"], s["po"][c]["po_best_inband_pct"]))
    print("| Metric | " + " | ".join(cols) + " |")
    print("|---" * (len(cols) + 1) + "|")
    for name, vals in rows:
        if any(v != "-" for v in vals):
            print("| %s | %s |" % (name, " | ".join(vals)))
    for k, s in cols.items():
        if "metrics" in s:
            e = s["metrics"]["physical"][0]["envelope"]
            print("%s envelope x %s z %s m" % (k, e["x_range_m"], e["z_range_m"]))


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    a = sys.argv[1:]
    cmd = a.pop(0) if a else ""
    w = 3
    if "-w" in a:
        i = a.index("-w")
        w = int(a[i + 1])
        del a[i:i + 2]
    if cmd == "setup":
        setup()
    elif cmd == "metrics":
        for D in map(float, a):
            metrics(D)
        open(os.path.join(OUT, "done_metrics_%s" % "_".join(a)), "w").write(time.ctime())
    elif cmd == "robust":
        robust(float(a[0]), w)
        open(os.path.join(OUT, "done_robust_%s" % a[0]), "w").write(time.ctime())
    elif cmd == "po":
        run_po(float(a[0]), [tuple(float(x) for x in c.split(":")) for c in a[1:]])
        open(os.path.join(OUT, "done_po_%s" % a[0]), "w").write(time.ctime())
    elif cmd == "table":
        table()
    else:
        raise SystemExit(__doc__)
