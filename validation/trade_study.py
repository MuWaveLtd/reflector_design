"""Phase 3 architecture trade study: the screening runner (task TS4, report/TRADE_STUDY_PLAN.md §2-§5).

For every design point (dish type x horn x, for the axisymmetric types, f/D and sub size) at D = 35 m, 5.8 GHz,
0.75 dB feed line, WC175 input guide (radius 0.022209 m), surfaces main 0.5 mm / sub 0.3 mm rms:

  1. horn search   the designer's own search (designer._search, coarse settings) on the 12 screening cases
                   (15/20/24 km x 0/30 deg x headings 0/90); its top 3 choices (designer._merit) are re-scored on
                   the full power matrix and the best kept (plan §2: the coarse search can miss narrow valleys)
  2. power matrix  trade.power_matrix over the 140 envelope cases (15-24 km x 0-30 deg x headings 0/90)
  3. focusing      trade.focusing: F2 (free sub move), F1 / F1_feas (hexapod +-50 mm), F0 / F0_feas (fixed); for
                   the axisymmetric types these are the axial-only F3 variants
  4. metrics       (best design per dish type and horn only, `metrics` command) TS2 pointing / surface / actuator
                   at robust settings on the 6 standard cases, TS3 physical / safety metrics at 15 km 0 deg and
                   24 km 30 deg (heading 0) with the FULL-envelope matrix settings and powers

Ranking (TRADE_STATUS decision 1): F2 cases under 85 kW (of 140), then F2 worst-case power.

Axisymmetric sub sizes: "eqblock" (equal blockage, Milligan Sec. 8-13.1) and "kildal" (Kildal's optimum, Sec. 8-13.2)
depend on the horn, so the horn search runs with the sizing forced (_sizing_patch) and the chosen horn's GO sub
diameter is then frozen into Spec.sub_diameter_m (freeze): the geometry is identical (CassGeom.for_sub_diameter),
and every later step (matrix workers, TS2 Design, TS3) rebuilds it from a plain saved spec.

Output: designs/trade/<key>/point.json (search, re-scored horns, focusing; written when the point finishes, so a
crash loses at most the running point), matrix.json (the chosen horn's matrix), design.json (minimal saved design
for tolerance.Design), metrics.json; designs/trade/summary.json (all points, ranked).

    python -m validation.trade_study screen offset [workers]     offset duals, one point at a time, pool inside
    python -m validation.trade_study screen axisym [workers]     axisymmetric points, one point per process
    python -m validation.trade_study metrics [workers] [keys..]  TS2 + TS3 on the best point per (type, horn)
    python -m validation.trade_study baseline [workers] [keys..]  re-score the earlier designs' choices (BASELINE)
    python -m validation.trade_study po [key]                PO spot check (OC, 15 km 30 deg, headings 90 / 0)
    python -m validation.trade_study summary                     rebuild summary.json and print the ranked table
"""
import contextlib
import dataclasses
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from reflector_design.beamdesign import core, designer, em, po_dual, tolerance as TL
from reflector_design.beamdesign.geometries import cassegrain as cg

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import trade                                   # noqa: E402
from reflector_design.beamdesign.spec import Spec                                              # noqa: E402

OUT = os.path.join(ROOT, "designs", "trade")
D_M = 35.0
WC175_RADIUS_M = 0.022209                     # 44.418 mm diameter (CLAUDE.md fixed decision)
FIXED = dict(freq_hz=5.8e9, line_loss_db=0.75, horn_input_radius_m=WC175_RADIUS_M, surface_rms_main_m=0.5e-3,
             surface_rms_sub_m=0.3e-3, dish_diameter_m=D_M, s_lo=25.0, s_hi=40.0, coverage_target_pct=80.0,
             sizing_objective="min_power", power_w=1e9, feed_model="analytic", horn_search=True, fixed_focus=False,
             settings_search="coarse")
# base specs (wing panels, horn grids, ...) of the 35 m designs the earlier studies used
BASE = dict(offset_cassegrain="offset_cassegrain", offset_gregorian="offset_gregorian", cassegrain="cassegrain",
            cassegrain_shaped="cassegrain", gregorian="cassegrain")
HORNS = dict(H1="conical", H2="dual_mode")
# feed half-angles searched: the base grids widened by one step where the earlier 35 m designs chose an edge value
# (OC 14 deg, OG 26 deg, cassegrain 38 deg; plan §6 risk "the horn search grid may bound the optimum")
THETA0 = dict(offset_cassegrain=[10.0, 14.0, 18.0, 22.0], offset_gregorian=[20.0, 26.0, 32.0, 38.0],
              cassegrain=[26.0, 32.0, 38.0, 44.0], cassegrain_shaped=[26.0, 32.0, 38.0, 44.0],
              gregorian=[26.0, 32.0, 38.0, 44.0])
SEARCH_CASES = dict(ranges=[15e3, 20e3, 24e3], angles=[0.0, 30.0], headings=[0.0, 90.0])   # horn search: 12 cases
FD_LIST = (0.30, 0.35, 0.40, 0.45)
CASS_SUBS = ("eqblock", "kildal", 2.0, 3.0, 4.0)
SHAPED_SUBS = ("kildal", 2.0, 3.0, 4.0)
N_RESCORE = 3                                 # horn-search choices re-scored on the matrix (plan §2)
OFFSET = ("offset_cassegrain", "offset_gregorian")


# ---------------------------------------------------------------------------------------------------------------
# design points and specs
# ---------------------------------------------------------------------------------------------------------------
def points():
    """Every design point of plan §2, in run order: dicts key, antenna, horn (H1/H2), fd (None: the type's
    default), sub ('eqblock' / 'kildal' / diameter m / None)."""
    out = []
    for a in OFFSET:
        out += [dict(antenna=a, horn=h, fd=None, sub=None) for h in HORNS]
    out += [dict(antenna="cassegrain", horn=h, fd=fd, sub=s) for fd in FD_LIST for s in CASS_SUBS for h in HORNS]
    out += [dict(antenna="cassegrain_shaped", horn=h, fd=None, sub=s) for s in SHAPED_SUBS for h in HORNS]
    for p in out:
        p["key"] = point_key(p)
    return out


def point_key(p):
    k = p["antenna"]
    if p["fd"] is not None:
        k += "_fd%.2f" % p["fd"]
    if p["sub"] is not None:
        k += "_sub" + (p["sub"] if isinstance(p["sub"], str) else "%.1fm" % p["sub"])
    return k + "_" + p["horn"]


def spec_dict(p, ranges, angles, headings, workers=1):
    """Spec dict of point p over the slant envelope ranges x angles x headings (every fixed input set explicitly)."""
    d = json.load(open(os.path.join(ROOT, "designs/compare35_newphysics", BASE[p["antenna"]], "design.json"),
                       encoding="utf-8"))
    sd = dict(d["spec"], **FIXED, antenna=p["antenna"], horn_type=HORNS[p["horn"]], workers=workers,
              horn_theta0_deg=THETA0[p["antenna"]],
              geometry="slant", altitudes_m=None, ground_offsets_m=None, slant_ranges_m=list(ranges),
              slant_angles_deg=list(angles), rectenna_headings_deg=list(headings),
              main_f_over_d=p["fd"], sub_diameter_m=p["sub"] if isinstance(p["sub"], float) else None)
    return {k: v for k, v in sd.items() if k in Spec.__dataclass_fields__}


def make_spec(sd):
    return Spec(**sd).validate()


@contextlib.contextmanager
def _sizing_patch(p):
    """Force the horn-dependent sub sizing of an axisymmetric point during its horn search (process-local patch of
    the module functions designer._build calls): raised Cassegrain 'eqblock' / 'kildal' -> only that sizing in
    cassegrain.candidates_raised; shaped 'kildal' -> Spec.sub_diameter_m = Kildal's d for each candidate's horn
    (losses.kildal_optimum on the reference classical geometry, as cassegrain_shaped.make reports it)."""
    from reflector_design.beamdesign.geometries import cassegrain_shaped as cs
    from reflector_design.beamdesign.losses import kildal_optimum
    saved = cg.candidates_raised, cs.make
    if p["antenna"] == "cassegrain" and isinstance(p["sub"], str):
        sizing = "equal_blockage" if p["sub"] == "eqblock" else "kildal"
        cg.candidates_raised = lambda spec, D: [(sizing, e) for e in spec.sub_rim_extensions_lambda]
    elif p["antenna"] == "cassegrain_shaped" and p["sub"] == "kildal":
        def make(spec, D, choice=None):
            th, tp = (tuple(choice)[:2] if choice else (32.0, 12.0))
            psi0 = cg.CassGeom(D, cs.f_over_d(spec), th, 1.0).psi0          # rim half-angle: depends on f/D only
            d = kildal_optimum(D, math.radians(th), psi0, 10 ** (-abs(tp) / 10))["d"]
            return saved[1](dataclasses.replace(spec, sub_diameter_m=d), D, choice)
        cs.make = make
    try:
        yield
    finally:
        cg.candidates_raised, cs.make = saved


def freeze(p, sd, choice):
    """(spec dict, choice) that rebuild the chosen geometry WITHOUT the sizing patch: an axisymmetric point's GO sub
    diameter goes into sub_diameter_m and a raised choice's sizing becomes 'equal_blockage' (make_raised then
    treats the forced diameter as 'sub_diameter_m'). Offset points are returned unchanged."""
    if p["antenna"] in OFFSET:
        return dict(sd), list(choice)
    spec = make_spec(sd)
    em.set_frequency(spec.freq_hz)
    from reflector_design.beamdesign import horn
    horn.use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)
    with _sizing_patch(p):
        geo = designer._build(spec, D_M, tuple(choice))[0]
    Ds = (geo.ref if hasattr(geo, "ref") else geo).Ds
    ch = list(choice)
    if p["antenna"] == "cassegrain":
        ch[0] = "equal_blockage"
    return dict(sd, sub_diameter_m=float(Ds)), ch


# ---------------------------------------------------------------------------------------------------------------
# ranking helpers (pure; tests/test_trade_study.py)
# ---------------------------------------------------------------------------------------------------------------
def rank_key(F, method="F2"):
    """Sort key, smallest first: more cases under the cap, then the smaller worst case (TRADE_STATUS decision 1)."""
    return (-F[method]["n_feasible"], F[method]["worst_kW"])


def top_choices(results, spec, n=N_RESCORE):
    """The n best distinct choices of a horn search (designer._merit, best first)."""
    out, seen = [], set()
    for r in sorted(results, key=lambda r: designer._merit(spec, r), reverse=True):
        k = tuple(r["choice"])
        if k not in seen:
            seen.add(k)
            out.append(r)
        if len(out) == n:
            break
    return out


def by_heading(m, per_case_kW, cap_kW=trade.CAP_W / 1e3):
    """Per wing heading: (worst kW, cases under the cap, number of cases)."""
    out = {}
    for h in sorted(set(m["heading_deg"])):
        v = [p for p, hh in zip(per_case_kW, m["heading_deg"]) if hh == h]
        out["%g" % h] = dict(worst_kW=round(max(v), 3), n_feasible=sum(x <= cap_kW for x in v), n_cases=len(v))
    return out


def prune(rows, rel=0.03):
    """Axisymmetric pre-screen on the horn-search (12-case, coarse) results. rows: dicts key, antenna, horn,
    n_feasible (of 12 under the cap), worst_W (the best horn's worst case). Within each (antenna, horn), a point is
    kept when its worst case is within `rel` of the group's best, or it has the group's largest feasible count.
    rel = 3 %: about the scatter between the coarse search and the dense matrix (TS1: -2.6..+0.9 %). A first, looser
    rule (dominated by > 10 %) kept 38 of 48 points (~2.3 h of matrices); see report/TRADE_RESULTS.md. Returns the
    kept keys."""
    keep = []
    for r in rows:
        group = [q for q in rows if q["antenna"] == r["antenna"] and q["horn"] == r["horn"]]
        if (r["worst_W"] <= (1 + rel) * min(q["worst_W"] for q in group)
                or r["n_feasible"] == max(q["n_feasible"] for q in group)):
            keep.append(r["key"])
    return keep


# ---------------------------------------------------------------------------------------------------------------
# stage 1: horn search
# ---------------------------------------------------------------------------------------------------------------
def horn_search(p, workers=1, say=print):
    """Run the designer's horn search for point p on the 12 screening cases; writes <key>/search.json. Returns the
    search dict (rows best first: choice, worst source W, cases under the cap of 12, worst in-band %)."""
    f = os.path.join(OUT, p["key"], "search.json")
    if os.path.exists(f):
        return json.load(open(f))
    t0 = time.time()
    sd = spec_dict(p, workers=workers, **SEARCH_CASES)
    spec = make_spec(sd)
    em.set_frequency(spec.freq_hz)
    with _sizing_patch(p):
        res = [r for r in designer._search(spec, [D_M], lambda m: None) if "error" not in r]
    for r in res:
        r.update(designer.power_need(spec, r["rows"]))
    rows = [dict(choice=list(r["choice"]), worst_W=r["required_source_W"],
                 n_feasible=sum(x["source_W"] <= trade.CAP_W for x in r["rows"]), worst_inband_pct=r["worst_inband_pct"])
            for r in top_choices(res, spec, n=len(res))]
    out = dict(point=p, n_candidates=len(res), rows=rows, time_s=round(time.time() - t0, 1),
               horn_grid=dict(theta0=spec.horn_theta0_deg, taper=spec.horn_tapers_db, S=spec.horn_S))
    os.makedirs(os.path.dirname(f), exist_ok=True)
    json.dump(out, open(f, "w"), indent=1)
    say("  %s: horn search %d candidates, %.0f s; best %s worst %.1f kW (%d/12 under cap)"
        % (p["key"], len(res), out["time_s"], rows[0]["choice"] if rows else None,
           rows[0]["worst_W"] / 1e3 if rows else math.nan, rows[0]["n_feasible"] if rows else 0))
    return out


# ---------------------------------------------------------------------------------------------------------------
# stage 2: matrices for the top horns, focusing, choice
# ---------------------------------------------------------------------------------------------------------------
def _compact(F):
    """Focusing dict without the per-case arrays (for the re-scored horns that were not chosen)."""
    return {k: ({kk: vv for kk, vv in v.items() if kk not in ("per_case_kW", "setting_index")} if isinstance(v, dict)
                else v) for k, v in F.items()}


def screen_point(p, workers=1, say=print):
    """Horn search, matrices for its top N_RESCORE choices, focusing; writes <key>/point.json, matrix.json and
    design.json. Skips a point whose point.json exists (checkpoint)."""
    fp = os.path.join(OUT, p["key"], "point.json")
    if os.path.exists(fp):
        return json.load(open(fp))
    t0 = time.time()
    hs = horn_search(p, workers, say)
    if not hs["rows"]:
        out = dict(point=p, error="no feasible horn", search=hs)
        json.dump(out, open(fp, "w"), indent=1)
        return out
    cands = []
    for i, r in enumerate(hs["rows"][:N_RESCORE]):
        mf = os.path.join(OUT, p["key"], "matrix_%d.json" % i)
        sd, ch = freeze(p, spec_dict(p, trade.RANGES_M, trade.ANGLES_DEG, trade.HEADINGS_DEG), r["choice"])
        if os.path.exists(mf):
            m = json.load(open(mf))
        else:
            m = trade.power_matrix(make_spec(sd), D_M, ch, workers=workers, say=lambda s: None)
            json.dump(m, open(mf, "w"), default=float)
        F = trade.focusing(m)
        cands.append(dict(search_choice=r["choice"], choice=ch, spec=sd, F=F, m=m, mfile=mf))
        say("  %s horn %d %s: F2 worst %.1f kW, %d/140 under cap (%d settings, %.0f s)"
            % (p["key"], i, r["choice"], F["F2"]["worst_kW"], F["F2"]["n_feasible"], len(m["settings"]),
               m["timing"]["total_s"]))
    best = min(cands, key=lambda c: rank_key(c["F"]))
    m, F = best["m"], best["F"]
    # keep only the chosen matrix (the others are summarised in point.json)
    os.replace(best["mfile"], os.path.join(OUT, p["key"], "matrix.json"))
    for c in cands:
        if c is not best and os.path.exists(c["mfile"]):
            os.remove(c["mfile"])
    sd = best["spec"]
    json.dump(dict(spec=sd, choice=best["choice"], dish_diameter_m=D_M), open(os.path.join(OUT, p["key"],
                                                                                         "design.json"), "w"), indent=1)
    out = dict(point=p, choice=best["choice"], search_choice=best["search_choice"],
               sub_diameter_m=sd.get("sub_diameter_m"), focusing=F,
               heading=dict((k, by_heading(m, F[k]["per_case_kW"])) for k in ("F2", "F1_feas", "F0_feas")),
               rescored=[dict(search_choice=c["search_choice"], choice=c["choice"], focusing=_compact(c["F"]))
                         for c in cands],
               search=dict(rows=hs["rows"][:10], n_candidates=hs["n_candidates"], time_s=hs["time_s"],
                           horn_grid=hs["horn_grid"]),
               n_settings=len(m["settings"]), time_s=round(time.time() - t0, 1))
    json.dump(out, open(fp, "w"), indent=1, default=float)
    return out


# the earlier 35 m designs' choices (designs/compare35_newphysics, dual-mode horns), re-scored as a 4th candidate on
# the point of the same type and horn: TS1's matrix of the OC baseline found 113/140 feasible, so a coarse horn search
# whose top 3 miss it would rank the OC too low
BASELINE = {"offset_cassegrain_H2": [14.0, 12.0, 0.12, 18], "offset_gregorian_H2": [26.0, 22.0, 0.05, 6],
            "cassegrain_fd0.35_subkildal_H2": ["kildal", 1.0, 38.0, 16.0, 0.12]}


def add_baseline(key, workers=1, say=print):
    """Matrix + focusing of BASELINE[key] on a finished point; if it ranks better (rank_key) it becomes the point's
    choice (point.json, matrix.json, design.json updated). Recorded in point.json["baseline"] either way."""
    folder = os.path.join(OUT, key)
    r = json.load(open(os.path.join(folder, "point.json")))
    if "baseline" in r or "error" in r:
        return r
    p = r["point"]
    sd, ch = freeze(p, spec_dict(p, trade.RANGES_M, trade.ANGLES_DEG, trade.HEADINGS_DEG), BASELINE[key])
    m = trade.power_matrix(make_spec(sd), D_M, ch, workers=workers, say=lambda s: None)
    F = trade.focusing(m)
    better = rank_key(F) < rank_key(r["focusing"])
    say("  %s baseline %s: F2 worst %.1f kW, %d/140 under cap (%.0f s)%s" % (
        key, BASELINE[key], F["F2"]["worst_kW"], F["F2"]["n_feasible"], m["timing"]["total_s"],
        " -> chosen" if better else ""))
    r["baseline"] = dict(search_choice=BASELINE[key], choice=ch, focusing=_compact(F), chosen=better)
    r["rescored"].append(dict(search_choice=BASELINE[key], choice=ch, focusing=_compact(F), baseline=True))
    if better:
        json.dump(m, open(os.path.join(folder, "matrix.json"), "w"), default=float)
        json.dump(dict(spec=sd, choice=ch, dish_diameter_m=D_M), open(os.path.join(folder, "design.json"), "w"), indent=1)
        r.update(choice=ch, search_choice=BASELINE[key], sub_diameter_m=sd.get("sub_diameter_m"), focusing=F,
                 heading=dict((k, by_heading(m, F[k]["per_case_kW"])) for k in ("F2", "F1_feas", "F0_feas")),
                 n_settings=len(m["settings"]))
    r["time_s"] = round(r["time_s"] + m["timing"]["total_s"], 1)
    json.dump(r, open(os.path.join(folder, "point.json"), "w"), indent=1, default=float)
    return r


def _screen_one(args):
    """Pool job for an axisymmetric point (single process; its matrix runs inline)."""
    p, = args
    import warnings
    warnings.simplefilter("ignore")
    try:
        r = screen_point(p, 1, say=lambda s: print(s, flush=True))
        return p["key"], r.get("time_s"), None
    except Exception as exc:                          # a failed point is recorded, the others go on
        os.makedirs(os.path.join(OUT, p["key"]), exist_ok=True)
        json.dump(dict(point=p, error=repr(exc)), open(os.path.join(OUT, p["key"], "point.json"), "w"))
        return p["key"], None, repr(exc)


def screen(family, workers):
    t0 = time.time()
    pts = [p for p in points() if (p["antenna"] in OFFSET) == (family == "offset")]
    if family == "offset":
        for p in pts:
            screen_point(p, workers, say=lambda s: print(s, flush=True))
    else:
        # pass 1: horn searches (cheap), then prune dominated points, then the matrices
        with ProcessPoolExecutor(workers) as ex:
            list(ex.map(_search_one, [(p,) for p in pts]))
        rows = []
        for p in pts:
            hs = json.load(open(os.path.join(OUT, p["key"], "search.json")))
            if hs["rows"]:
                rows.append(dict(key=p["key"], antenna=p["antenna"], horn=p["horn"], worst_W=hs["rows"][0]["worst_W"],
                                 n_feasible=hs["rows"][0]["n_feasible"]))
        keep = prune(rows)
        json.dump(dict(rows=rows, kept=keep, rule="prune(rel=0.03)"), open(os.path.join(OUT, "prune_axisym.json"), "w"),
                  indent=1)
        print("prune: %d of %d axisymmetric points kept: %s" % (len(keep), len(rows), keep), flush=True)
        with ProcessPoolExecutor(workers) as ex:
            for key, ts, err in ex.map(_screen_one, [(p,) for p in pts if p["key"] in keep]):
                print("done %s %s %s" % (key, ts, err or ""), flush=True)
    print("screen %s: %.0f s" % (family, time.time() - t0), flush=True)
    open(os.path.join(OUT, "done_screen_%s" % family), "w").write("%.0f\n" % (time.time() - t0))


def _search_one(args):
    p, = args
    import warnings
    warnings.simplefilter("ignore")
    try:
        horn_search(p, 1, say=lambda s: print(s, flush=True))
    except Exception as exc:
        os.makedirs(os.path.join(OUT, p["key"]), exist_ok=True)
        json.dump(dict(point=p, rows=[], error=repr(exc)), open(os.path.join(OUT, p["key"], "search.json"), "w"))


# ---------------------------------------------------------------------------------------------------------------
# stage 3: TS2 + TS3 metrics on selected points
# ---------------------------------------------------------------------------------------------------------------
def _case_index(m, km, deg, heading=0.0):
    for i, (r, s, h) in enumerate(zip(m["range_km"], m["psi_deg"], m["heading_deg"])):
        if abs(r - km) < 1e-6 and abs(s - deg) < 1e-6 and abs(h - heading) < 1e-6:
            return i
    raise KeyError((km, deg, heading))


def metrics_point(key):
    """TS2 pointing / surface / actuator (6 cases, robust settings, heading 0) and TS3 physical metrics (15 km 0 deg,
    24 km 30 deg, heading 0, at the matrix's F2 setting of that case); writes <key>/metrics.json."""
    import warnings
    warnings.simplefilter("ignore")
    from reflector_design.beamdesign import trade_metrics as TM
    folder = os.path.join(OUT, key)
    f = os.path.join(folder, "metrics.json")
    if os.path.exists(f):
        return json.load(open(f))
    t0 = time.time()
    out = dict(key=key, time_s={})
    d = TL.trade_design(folder)
    settings = TL.operating_settings(d)                       # robust (+-0.25 dB) setting per case
    out["robust_settings_mm"] = [[round(1e3 * x, 2) for x in s] for s in settings]
    out["time_s"]["settings"] = round(time.time() - t0, 1)
    for name, fn in (("pointing", TL.pointing_metric), ("actuator", TL.actuator_metric),
                     ("surface", TL.surface_metric)):
        t1 = time.time()
        out[name] = fn(d, settings=settings)
        out["time_s"][name] = round(time.time() - t1, 1)
    # TS3 with the full-envelope settings (not one-case specs: TS3's 64.4 vs 57 kW)
    t1 = time.time()
    sav = json.load(open(os.path.join(folder, "design.json")))
    spec = make_spec(sav["spec"])
    m = json.load(open(os.path.join(folder, "matrix.json")))
    F = json.load(open(os.path.join(folder, "point.json")))["focusing"]
    cases = spec.cases()
    out["physical"] = []
    for km, deg in ((15.0, 0.0), (24.0, 30.0)):
        i = _case_index(m, km, deg)
        s = m["settings"][F["F2"]["setting_index"][i]]
        assert cases[i].label == m["labels"][i]
        pm = TM.physical_metrics(spec, D_M, sav["choice"], s, cases[i])
        pm["source_kW_F2"] = F["F2"]["per_case_kW"][i]
        out["physical"].append(pm)
    out["time_s"]["physical"] = round(time.time() - t1, 1)
    out["time_s"]["total"] = round(time.time() - t0, 1)
    json.dump(out, open(f, "w"), indent=1, default=lambda x: None if x is None else float(x))
    print("metrics %s: %.0f s" % (key, out["time_s"]["total"]), flush=True)
    return out


def _metrics_one(key):
    try:
        metrics_point(key)
        return key, None
    except Exception:
        import traceback
        return key, traceback.format_exc()


def best_per_type(summary):
    """Key of the best ranked point per (antenna, horn)."""
    best = {}
    for r in summary["ranked"]:
        best.setdefault((r["antenna"], r["horn"]), r["key"])
    return list(best.values())


def metrics(workers, keys=None):
    t0 = time.time()
    keys = keys or best_per_type(build_summary())
    with ProcessPoolExecutor(workers) as ex:
        for key, err in ex.map(_metrics_one, keys):
            print("metrics done %s %s" % (key, err or ""), flush=True)
    open(os.path.join(OUT, "done_metrics"), "w").write("%.0f\n" % (time.time() - t0))


# ---------------------------------------------------------------------------------------------------------------
# PO spot check (TS1 recommendation): OC at 15 km 30 deg, heading 90 and heading 0
# ---------------------------------------------------------------------------------------------------------------
def po_check(key=None, km=15.0, deg=30.0):
    """GO (design model) vs vector PO (po_dual.near_field, full scale, LHCP horn patterns) at the wing cells of one
    case, both headings, each at its own F2 setting from the matrix. PO densities x the loss budget without its
    'sub diffraction' item (PO contains the sub's diffraction) x case.factor, on the same beam-normal cell
    projections the design model uses (common.case_values). Writes designs/trade/po_check.json."""
    from reflector_design.beamdesign import search
    key = key or min((json.load(open(os.path.join(OUT, k, "point.json"))) for k in os.listdir(OUT)
                      if k.startswith("offset_cassegrain") and os.path.exists(os.path.join(OUT, k, "point.json"))),
                     key=lambda r: rank_key(r["focusing"]))["point"]["key"]
    folder = os.path.join(OUT, key)
    sav = json.load(open(os.path.join(folder, "design.json")))
    m = json.load(open(os.path.join(folder, "matrix.json")))
    F = json.load(open(os.path.join(folder, "point.json")))["focusing"]
    spec = make_spec(sav["spec"])
    ad, rect, cases = trade.build(spec, D_M, sav["choice"])
    geo, fp = ad.geo, ad.fp
    diff = next((it["loss_dB"] for it in ad.budget["items"] if it["item"] == "sub diffraction"), 0.0)
    po_scale = ad.lossf * 10 ** (diff / 10)
    feed = po_dual.horn_feed(fp)
    res = []
    for heading in (90.0, 0.0):
        t0 = time.time()
        i = _case_index(m, km, deg, heading)
        case, s = cases[i], tuple(m["settings"][F["F2"]["setting_index"][i]])
        field = ad.field(s)
        field.rect = rect
        core._aim(ad, field, case)
        v_go = np.asarray(field.values(case), float) * ad.lossf * case.factor
        pts = rect.project(case)
        z = geo.z_ap + case.R
        obs = np.array([[field.cx + x, field.cy + y, z] for x, y in pts])
        E, H, Pf, n = po_dual.near_field(geo, feed, "lhcp", obs, (s[0], 0.0, s[1]))
        S_po = 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf
        v_po = S_po * po_scale * case.factor
        p_go, f_go = trade.case_power(spec, v_go)
        p_po, f_po = trade.case_power(spec, v_po)
        np.savez(os.path.join(OUT, "po_h%d.npz" % heading), v_go=v_go, v_po=v_po)
        lo, hi = spec.s_lo, spec.s_hi
        # PO in-band share at the GO operating power (horn W = source W / line), and the best share at any power
        p_h = p_go / 10 ** (spec.line_loss_db / 10)
        cov_at_go = float(np.mean((v_po * p_h >= lo) & (v_po * p_h <= hi)))
        r = dict(case=case.label, heading_deg=heading, setting_mm=[round(1e3 * x, 2) for x in s],
                 matrix_kW=F["F2"]["per_case_kW"][i], go_kW=round(p_go / 1e3, 3), po_kW=round(p_po / 1e3, 3),
                 po_over_go_power=round(p_po / p_go, 4), po_inband_at_go_power_pct=round(100 * cov_at_go, 2),
                 po_best_inband_pct=round(100 * search.best_coverage(v_po, lo, hi), 2),
                 go_best_inband_pct=round(100 * search.best_coverage(v_go, lo, hi), 2),
                 mean_density_ratio_po_go=round(float(v_po.mean() / v_go.mean()), 4),
                 peak_ratio_po_go=round(float(v_po.max() / v_go.max()), 4),
                 rms_diff_pct=round(100 * float(np.sqrt(np.mean((v_po - v_go) ** 2)) / v_go.mean()), 2),
                 n_cells=len(v_go), po_samples=n, diffraction_item_dB=diff, time_s=round(time.time() - t0, 1))
        res.append(r)
        print(json.dumps(r), flush=True)
        json.dump(dict(key=key, results=res), open(os.path.join(OUT, "po_check.json"), "w"), indent=1)
    open(os.path.join(OUT, "done_po"), "w").write("ok\n")
    return res


# ---------------------------------------------------------------------------------------------------------------
# summary
# ---------------------------------------------------------------------------------------------------------------
def build_summary():
    """designs/trade/summary.json: every finished point, ranked (rank_key on F2), with the key numbers."""
    rows = []
    for p in points():
        f = os.path.join(OUT, p["key"], "point.json")
        if not os.path.exists(f):
            continue
        r = json.load(open(f))
        if "error" in r:
            rows.append(dict(p, error=r["error"]))
            continue
        F = r["focusing"]
        row = dict(p, choice=r["choice"], sub_diameter_m=r["sub_diameter_m"], time_s=r["time_s"],
                   n_settings=r["n_settings"], heading_F2=r["heading"]["F2"])
        for k in ("F2", "F1", "F0", "F1_feas", "F0_feas"):
            row[k] = dict(worst_kW=F[k]["worst_kW"], worst_case=F[k]["worst_case"], n_feasible=F[k]["n_feasible"],
                          short_worst_kW=F[k]["short_worst_kW"], edge=F[k]["edge"], park_mm=F[k].get("park_mm"))
        row["rescored"] = [dict(choice=c["search_choice"], F2_worst_kW=c["focusing"]["F2"]["worst_kW"],
                                F2_n_feasible=c["focusing"]["F2"]["n_feasible"]) for c in r["rescored"]]
        mf = os.path.join(OUT, p["key"], "metrics.json")
        if os.path.exists(mf):
            mt = json.load(open(mf))
            pt = mt["pointing"]
            row["pointing_worst_kW"] = pt["worst_kW"]
            row["pointing_pass_cap"] = pt["pass_cap"]
            row["allowable_rms_mm"] = mt["surface"]["allowable_rms_mm"]
            row["allowable_rms_feasible_mm"] = mt["surface"]["allowable_rms_feasible_mm"]
            row["stroke_mm"] = mt["actuator"]["stroke_mm"]
            row["physical"] = [dict(case="%g km %g deg" % (x["range_m"] / 1e3, x["slant_deg"]),
                                    source_kW=x["source_kW_F2"], spill_total=x["spillover"]["total"],
                                    ff_sll_dB=x["first_sidelobe"]["far_field_dB"],
                                    nf_sll_dB=x["first_sidelobe"]["near_field_dB"],
                                    nf_peak_sll_dB=x["first_sidelobe"]["near_field_peak_dB"],
                                    outside_wing=x["wing"]["outside_wing_fraction"], sub=x["sub"],
                                    blockage=x["blockage"]["area_fraction"], horn=x["horn"], warnings=x["warnings"])
                               for x in mt["physical"]]
        rows.append(row)
    ok = [r for r in rows if "error" not in r]
    ok.sort(key=lambda r: (-r["F2"]["n_feasible"], r["F2"]["worst_kW"]))
    s = dict(ranked=ok, failed=[r for r in rows if "error" in r], cap_kW=trade.CAP_W / 1e3, n_cases=140,
             rank="F2 cases under the cap, then F2 worst case")
    json.dump(s, open(os.path.join(OUT, "summary.json"), "w"), indent=1, default=float)
    return s


def print_table(s):
    print("%-38s %-22s %8s %4s %8s | %8s %4s | %8s %4s | %6s" % ("key", "choice", "F2 kW", "/140", "15-17",
                                                                 "F1f kW", "/140", "F0f kW", "/140", "time"))
    for r in s["ranked"]:
        print("%-38s %-22s %8.1f %4d %8.1f | %8.1f %4d | %8.1f %4d | %6.0f" % (
            r["key"], ",".join("%g" % c if not isinstance(c, str) else c[:2] for c in r["choice"]),
            r["F2"]["worst_kW"], r["F2"]["n_feasible"], r["F2"]["short_worst_kW"], r["F1_feas"]["worst_kW"],
            r["F1_feas"]["n_feasible"], r["F0_feas"]["worst_kW"], r["F0_feas"]["n_feasible"], r["time_s"]))
    for r in s["failed"]:
        print("FAILED %s: %s" % (r["key"], r["error"][:120]))


if __name__ == "__main__":
    cmd = sys.argv[1]
    os.makedirs(OUT, exist_ok=True)
    if cmd == "screen":
        screen(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 8)
    elif cmd == "metrics":
        metrics(int(sys.argv[2]) if len(sys.argv) > 2 else 8, sys.argv[3:] or None)
    elif cmd == "baseline":
        for k in sys.argv[3:] or BASELINE:
            add_baseline(k, int(sys.argv[2]), say=lambda t: print(t, flush=True))
    elif cmd == "po":
        po_check(*(sys.argv[2:3] or [None]))
    elif cmd == "summary":
        print_table(build_summary())
    else:
        raise SystemExit(__doc__)
