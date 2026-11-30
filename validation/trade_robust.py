"""TSP5: re-rank TS4's top designs on ROBUST source power (report/TRADE_ROBUST.md).

TS4 (report/TRADE_RESULTS.md §5) ranked on the least power per case; TS2's robust setting (+-0.25 dB common level
error) needs 25-48 % more at 15 km 0 deg. Here each design's power matrix is re-scored with
trade.power_matrix(objective="robust"): robust.score's p_min_tol_w at +-0.25 dB, on the SAME settings TS4 scored
(axisymmetric: the 301-point 2 mm axial grid; offset duals: the walk-free line + band + TS4's least-power per-case
optima), plus, for the offset duals, a per-case pattern search under the robust objective (tolerance.robust_power)
from each case's robust-best matrix setting. Then trade.focusing (F2 / F1_feas / F0_feas) and the comparison table.

Inputs (read only): the TS4 screening folders <TS4>/<key>/{design.json, matrix.json, metrics.json};
TS4 = $TS4_TRADE or designs/trade. Output: designs/trade_robust/<key>/{matrix.json, focusing.json}
(checkpoint per design), designs/trade_robust/identity.json, summary.json.

    python -m validation.trade_robust run [workers] [keys..]   robust matrices (skips finished designs)
    python -m validation.trade_robust identity [keys..]        cells vs TS2's operating_settings(objective="robust")
    python -m validation.trade_robust table                    comparison table -> summary.json
"""
import json
import os
import sys
import time
import warnings

from reflector_design.beamdesign import robust

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import trade                                        # noqa: E402
from reflector_design.validation.trade_study import by_heading, make_spec                # noqa: E402
from reflector_design.validation._common import DESIGNS, env_dir                              # noqa: E402

TS4 = str(env_dir("TS4_TRADE", DESIGNS / "trade"))
OUT = os.path.join(ROOT, "designs", "trade_robust")
KEYS = ["offset_gregorian_H2", "cassegrain_fd0.40_sub2.0m_H2", "cassegrain_fd0.35_subkildal_H2",
        "cassegrain_fd0.45_subkildal_H2", "offset_cassegrain_H2"]          # TS4 top 4 + the OC baseline
METHODS = ("F2", "F1_feas", "F0_feas")


def _load(key, name, root=TS4):
    with open(os.path.join(root, key, name), encoding="utf-8") as fh:
        return json.load(fh)


def run_one(key, workers):
    out = os.path.join(OUT, key)
    if os.path.exists(os.path.join(out, "focusing.json")):
        return
    d, m0 = _load(key, "design.json"), _load(key, "matrix.json")
    spec = make_spec(d["spec"])
    t0 = time.time()
    m = trade.power_matrix(spec, d["dish_diameter_m"], d["choice"], settings=m0["settings"], workers=workers,
                           objective="robust", say=lambda s: print("  %s%s" % (key, s), flush=True))
    os.makedirs(out, exist_ok=True)
    json.dump(m, open(os.path.join(out, "matrix.json"), "w"), default=float)
    json.dump(trade.focusing(m), open(os.path.join(out, "focusing.json"), "w"), default=float)
    print("%s: robust matrix %d settings x %d cases, %.0f s" % (key, len(m["settings"]), len(m["labels"]),
                                                                time.time() - t0), flush=True)


def identity(keys):
    """At TS2's robust settings (metrics.json robust_settings_mm = tolerance.operating_settings(objective="robust")
    on the 6 heading-0 cases): robust source kW scored (a) through tolerance.Design (its own field / densities path,
    x the nominal surface items) and (b) through trade.setting_row(objective="robust") on the matrix's build. They
    must agree (same quantity, two code paths). The robust matrix F2 at that case must not exceed them by more
    than the search tolerance (it holds more seeds than operating_settings' line scans)."""
    from reflector_design.beamdesign import tolerance as TL
    rows = []
    for key in keys:
        fr = os.path.join(OUT, key, "matrix.json")
        if not os.path.exists(fr):
            continue
        F = json.load(open(os.path.join(OUT, key, "focusing.json")))
        mt = _load(key, "metrics.json")
        dsg = TL.trade_design(os.path.join(TS4, key))
        sav = _load(key, "design.json")
        spec = make_spec(sav["spec"])
        ad, rect, cases = trade.build(spec, sav["dish_diameter_m"], sav["choice"])
        for case, smm, pt in zip(dsg.cases, mt["robust_settings_mm"], mt["pointing"]["cases"]):
            s = tuple(1e-3 * x for x in smm)
            v = dsg.densities(dsg.field(s, case), case) * TL._nominal(dsg)
            p_a = robust.score(v, dsg.lo, dsg.hi, dsg.frac, trade.ROBUST_DB)["p_min_tol_w"] * dsg.line / 1e3
            i = [c.label for c in cases].index(case.label)
            p_b = trade.setting_row(ad, rect, [cases[i]], spec, s, "robust")[0][0] / 1e3
            rows.append(dict(key=key, case=case.label, setting_mm=smm, design_kW=round(p_a, 3),
                             trade_kW=round(p_b, 3), matrix_F2_kW=F["F2"]["per_case_kW"][i],
                             ts2_common_kW=round(pt["p_robust_kW"], 3), lp_ts2_kW=round(pt["p_least_kW"], 3)))
            print("%-32s %-36s design %8.2f  trade %8.2f  F2 %8.2f  (TS2 common %7.2f)" % (
                key, case.label, p_a, p_b, rows[-1]["matrix_F2_kW"], pt["p_robust_kW"]), flush=True)
    json.dump(rows, open(os.path.join(OUT, "identity.json"), "w"), indent=1, default=float)
    return rows


def table(keys):
    rows = []
    for key in keys:
        fr = os.path.join(OUT, key, "focusing.json")
        if not os.path.exists(fr):
            continue
        m0 = _load(key, "matrix.json")
        mr = json.load(open(os.path.join(OUT, key, "matrix.json")))
        r = dict(key=key, timing_s=mr["timing"], n_settings=len(mr["settings"]))
        for name, m, F in (("least", m0, trade.focusing(m0)), ("robust", mr, json.load(open(fr)))):
            r[name] = {k: dict(n_feasible=F[k]["n_feasible"], worst_kW=F[k]["worst_kW"], worst_case=F[k]["worst_case"],
                               short_worst_kW=F[k]["short_worst_kW"], edge=F[k]["edge"], park_mm=F[k].get("park_mm"),
                               heading=by_heading(m, F[k]["per_case_kW"])) for k in METHODS}
        rows.append(r)
    for name in ("least", "robust"):
        order = sorted(rows, key=lambda r: (-r[name]["F2"]["n_feasible"], r[name]["F2"]["worst_kW"]))
        for i, r in enumerate(order):
            r["rank_" + name] = i + 1
    print("%-32s %-6s | %4s %8s %8s | %10s %10s | %4s %8s | %4s %8s | %s" % (
        "key", "obj", "F2/140", "worst", "15-17", "h0 n/worst", "h90 n/worst", "F1f", "worst", "F0f", "worst", "rank"))
    for r in rows:
        for name in ("least", "robust"):
            x = r[name]
            h = x["F2"]["heading"]
            print("%-32s %-6s | %4d %8.1f %8.1f | %3d %6.1f %3d %6.1f | %4d %8.1f | %4d %8.1f | %d" % (
                r["key"], name, x["F2"]["n_feasible"], x["F2"]["worst_kW"], x["F2"]["short_worst_kW"],
                h["0"]["n_feasible"], h["0"]["worst_kW"], h["90"]["n_feasible"], h["90"]["worst_kW"],
                x["F1_feas"]["n_feasible"], x["F1_feas"]["worst_kW"], x["F0_feas"]["n_feasible"],
                x["F0_feas"]["worst_kW"], r["rank_" + name]))
    json.dump(rows, open(os.path.join(OUT, "summary.json"), "w"), indent=1, default=float)
    return rows


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    os.makedirs(OUT, exist_ok=True)
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "run":
        w = int(sys.argv[2]) if len(sys.argv) > 2 else 3
        for k in sys.argv[3:] or KEYS:
            run_one(k, w)
        open(os.path.join(OUT, "done_run"), "w").write(time.ctime())
    elif cmd == "identity":
        identity(sys.argv[2:] or KEYS)
    elif cmd == "table":
        table(sys.argv[2:] or KEYS)
    else:
        raise SystemExit(__doc__)
