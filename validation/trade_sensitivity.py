"""Sensitivity of the trade-study ranking (report/TRADE_STUDY_PLAN.md §5, task TSP2) -> report/TRADE_SENSITIVITY.md.

For the preliminary top 2 of the screening (designs/trade/summary.json of validation/trade_study.py) and the baseline
offset Cassegrain, all with the dual-mode horn (H2), re-rank under:

  (a) coverage target 75 % and 85 % (vs 80 %): the stored matrix holds only the power at 80 %, so the densities are
      re-traced. Stage `target` scores every stored setting at 75 / 80 / 85 % in one pass (one field trace per
      setting, trade.case_power at each target); the 80 % column must reproduce the stored matrix (identity check).
      For the offset duals the per-case pattern search (trade.power_matrix refine) is then re-run per target from
      each case's best stored setting and the optima are appended, as trade.power_matrix does at 80 %.
  (b) main surface 1.0 vs 0.5 mm rms: the surface enters only as the Ruze loss in the adapter's loss budget (Milligan
      Eq. 8-69, geometries/common.surface_items), a scalar in ad.lossf; search.least_power_w is homogeneous of degree
      -1 in the densities, so every matrix power scales by exactly 10^(dB(1.0) - dB(0.5))/10, with the dB read from
      the rebuilt adapters' budgets (A from Table 8-6 depends on f/D, so the factor differs per design). Checked
      against a direct re-score of sample settings at 1.0 mm (stage `target`, surface_check).
  (c) envelope 18-24 km vs 15-24 km: the 80 % matrix restricted to the 18-24 km columns (parks re-chosen on them).

Ranking (TRADE_STATUS decision 1): F2 cases under 85 kW, then F2 worst-case power (trade_study.rank_key).

    python validation/trade_sensitivity.py target [workers] [keys..]   re-score 75/80/85 % (+ surface check)
    python validation/trade_sensitivity.py report                      tables -> designs/trade_sensitivity/summary.json
Source of the screening results: --src <dir> (default designs/trade).
"""
import dataclasses
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import trade                                                  # noqa: E402
from reflector_design.beamdesign.spec import Spec                                              # noqa: E402
from reflector_design.validation.trade_study import rank_key                                   # noqa: E402

OUT = os.path.join(ROOT, "designs", "trade_sensitivity")
KEYS = ("offset_gregorian_H2", "cassegrain_fd0.40_sub2.0m_H2", "offset_cassegrain_H2")
TARGETS = (75.0, 80.0, 85.0)
RMS_ALT_M = 1.0e-3
ENV_MIN_KM = 18.0
METHODS = ("F2", "F1_feas", "F0_feas")


def load(src, key):
    d = json.load(open(os.path.join(src, key, "design.json")))
    m = json.load(open(os.path.join(src, key, "matrix.json")))
    return d, m


def spec_of(d, **kw):
    return Spec(**dict(d["spec"], **kw)).validate()


# ---- worker: scores one setting at every target from one field trace ----
def _rows_targets(settings):
    w = trade._W
    ad, rect, cases, spec = w["ad"], w["rect"], w["cases"], w["spec"]
    specs = [dataclasses.replace(spec, coverage_target_pct=t) for t in TARGETS]
    out = []
    for s in settings:
        f = ad.field(s)
        if f is None:
            out.append([[math.inf] * len(cases) for _ in TARGETS])
            continue
        v = [trade._densities(ad, rect, f, c) for c in cases]
        out.append([[trade.case_power(sp, x)[0] for x in v] for sp in specs])
    return out


def surface_db(spec, D, choice):
    ad = trade.build(spec, D, choice)[0]
    return next(i["loss_dB"] for i in ad.budget["items"] if i["item"] == "main surface")


def target_stage(src, key, workers):
    d, m = load(src, key)
    D, ch = d["dish_diameter_m"], d["choice"]
    spec = spec_of(d)
    assert spec.coverage_target_pct == 80.0 and spec.surface_rms_main_m == 0.5e-3
    settings = [tuple(s) for s in m["settings"]]
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers, initializer=trade._init,
                             initargs=(spec.to_dict(), D, ch)) as pool:
        rows = trade._map(pool, _rows_targets, settings, workers)
    t_rows = time.time() - t0
    P = {t: np.array([r[i] for r in rows]) for i, t in enumerate(TARGETS)}
    stored = np.asarray(m["source_W"], float)
    fin = np.isfinite(stored)
    identity = dict(same_inf=bool(np.array_equal(fin, np.isfinite(P[80.0]))),
                    max_rel=float(np.max(np.abs(P[80.0][fin] / stored[fin] - 1))) if fin.any() else 0.0)
    print("  %s: %d settings x 3 targets in %.0f s; 80 %% identity %s" % (key, len(settings), t_rows, identity),
          flush=True)
    out = dict(key=key, D=D, choice=ch, kind=m["kind"], labels=m["labels"], range_km=m["range_km"],
               heading_deg=m["heading_deg"], identity_80=identity, timing=dict(rows_s=round(t_rows, 1), workers=workers))
    for t in TARGETS:
        S, Pt, edge = list(settings), P[t], list(m["edge"])
        t1 = time.time()
        if m["kind"] != "axisym" and t != 80.0:   # re-run the per-case pattern search at this target
            starts = list(dict.fromkeys(settings[int(i)] for i in np.argmin(Pt, axis=0)))
            r = trade.power_matrix(dataclasses.replace(spec, coverage_target_pct=t), D, ch, settings=starts,
                                   workers=workers, refine=True, say=lambda s: None)
            have = set(S)
            new = [i for i, s in enumerate(r["settings"]) if tuple(s) not in have]
            S += [tuple(r["settings"][i]) for i in new]
            edge += [r["edge"][i] for i in new]
            Pt = np.vstack([Pt, np.asarray(r["source_W"], float)[new]]) if new else Pt
            print("  %s %g %%: refine %d new settings, %.0f s" % (key, t, len(new), time.time() - t1), flush=True)
        out["t%g" % t] = dict(settings=[list(s) for s in S], edge=edge, source_W=Pt.tolist(),
                              refine_s=round(time.time() - t1, 1))
    # surface: scalar factor from the budgets, checked by re-scoring sample settings at 1.0 mm directly
    db05, db10 = surface_db(spec, D, ch), surface_db(dataclasses.replace(spec, surface_rms_main_m=RMS_ALT_M), D, ch)
    k = 10 ** ((db10 - db05) / 10)
    spec10 = dataclasses.replace(spec, surface_rms_main_m=RMS_ALT_M)
    ad, rect, cases = trade.build(spec10, D, ch)
    idx = sorted(set(int(i) for i in np.argmin(stored, axis=0)))[:5]
    rel = []
    for n in idx:
        p10 = np.asarray(trade.setting_row(ad, rect, cases, spec10, settings[n])[0])
        ok = np.isfinite(stored[n])
        rel.append(float(np.max(np.abs(p10[ok] / (k * stored[n][ok]) - 1))))
    out["surface"] = dict(db_05=db05, db_10=db10, factor=k, check_settings=idx, check_max_rel=max(rel))
    print("  %s: surface %.4f -> %.4f dB, factor %.5f, direct check max rel %.2e" % (key, db05, db10, k, max(rel)),
          flush=True)
    out["timing"]["total_s"] = round(time.time() - t0, 1)
    os.makedirs(os.path.join(OUT, key), exist_ok=True)
    json.dump(out, open(os.path.join(OUT, key, "sens.json"), "w"), default=float)
    return out


# ---- report: focusing under each variant ----
def matrix(sens, P, settings, edge, cols=None):
    cols = range(len(sens["labels"])) if cols is None else cols
    pick = lambda a: [a[c] for c in cols]
    return dict(kind=sens["kind"], settings=settings, edge=edge, source_W=np.asarray(P, float)[:, list(cols)],
                labels=pick(sens["labels"]), range_km=pick(sens["range_km"]))


def variants(sens):
    base = sens["t80"]
    k = sens["surface"]["factor"]
    far = [c for c, r in enumerate(sens["range_km"]) if r >= ENV_MIN_KM - 1e-9]
    v = {"80 % (reference)": matrix(sens, base["source_W"], base["settings"], base["edge"])}
    for t in (75.0, 85.0):
        x = sens["t%g" % t]
        v["%g %% target" % t] = matrix(sens, x["source_W"], x["settings"], x["edge"])
    v["main 1.0 mm rms"] = matrix(sens, k * np.asarray(base["source_W"], float), base["settings"], base["edge"])
    v["18-24 km"] = matrix(sens, base["source_W"], base["settings"], base["edge"], far)
    return v


def report():
    res = {}
    for key in KEYS:
        f = os.path.join(OUT, key, "sens.json")
        if not os.path.exists(f):
            continue
        sens = json.load(open(f))
        res[key] = dict(identity_80=sens["identity_80"], surface=sens["surface"], timing=sens["timing"], variants={})
        for name, m in variants(sens).items():
            F = trade.focusing(m)
            res[key]["variants"][name] = {meth: dict(n_feasible=F[meth]["n_feasible"], n_cases=F[meth]["n_cases"],
                                                     worst_kW=F[meth]["worst_kW"], worst_case=F[meth]["worst_case"],
                                                     short_worst_kW=F[meth]["short_worst_kW"],
                                                     n_edge=len(F[meth]["edge_cases"])) for meth in METHODS}
    names = list(next(iter(res.values()))["variants"])
    ranking = {n: sorted(res, key=lambda k: rank_key(res[k]["variants"][n])) for n in names}
    json.dump(dict(designs=res, ranking=ranking), open(os.path.join(OUT, "summary.json"), "w"), indent=1, default=float)
    for n in names:
        print("\n%s   ranking: %s" % (n, " > ".join(ranking[n])))
        for key in KEYS:
            if key in res:
                x = res[key]["variants"][n]
                print("  %-30s" % key + "  ".join("%s %3d/%d %7.1f kW (15-17 %s, edge %d)" % (
                    meth, x[meth]["n_feasible"], x[meth]["n_cases"], x[meth]["worst_kW"],
                    "%.1f" % x[meth]["short_worst_kW"] if x[meth]["short_worst_kW"] is not None else "-",
                    x[meth]["n_edge"])
                    for meth in METHODS))
    return res, ranking


if __name__ == "__main__":
    import warnings
    warnings.simplefilter("ignore")
    a = sys.argv[1:]
    src = os.path.join(ROOT, "designs", "trade")
    if "--src" in a:
        i = a.index("--src")
        src = a[i + 1]
        del a[i:i + 2]
    if a[0] == "target":
        w = int(a[1]) if len(a) > 1 else 3
        for key in (a[2:] or KEYS):
            target_stage(src, key, w)
        open(os.path.join(OUT, "done_target_" + "_".join(a[2:] or ["all"])), "w").close()
    else:
        report()
