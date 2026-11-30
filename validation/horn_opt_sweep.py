"""Continuous horn optimisation (beamdesign.horn_opt) against the design search's horn grid, over dish diameter.

Offset Cassegrain, geometry trial 18 (the 35 m baseline's), D = 30 / 32.5 / 35 / 37.5 / 40 m, the design review's
corner ranges (55 kft 0 deg, 55 kft 20 deg, 75 kft 20 deg over a 1300 m site: the cases that set every design's
worst case) at slant 0 and 20 deg, both wing headings, Phase 3 inputs, sizing_objective "min_power", settings_search "global".

Grid lists: feed half-angle 12 / 15 / 18 deg (22 deg has no Mizuguchi solution at trial 18), edge taper 10-22 dB,
flare S 0.08-0.20. The continuous search box (BOX) is wider: 12-20 deg, 6-22 dB, S 0.05-0.20.
  grid : the design search's two stages on that box (core.Adapter.stage1 / stage2): half-angle 12 / 15 / 18 x taper
         10 / 14 / 18 / 22 dB at S 0.12, then the other S values and the taper +-2 dB around the best (16 designs/dish)
  cma  : horn_opt.optimise_horn, CMA-ES, 40 evaluations per dish (5 generations of 8), dishes in increasing size, each
         started from the better of the grid's best horn on that dish and the previous dish's optimum (what
         designer._optimise_horns does after the grid stages)

Output: designs/horn_opt_sweep/{grid,cma}_<D>.json and a table of worst-case source power and the horn per dish.

    python -m validation.horn_opt_sweep [workers]
    HORN_OPT_REPOINT_M=150 python -m validation.horn_opt_sweep [workers]    (with mount re-pointing, own folder)
    python -m validation.horn_opt_sweep check [workers]      (both best horns of each dish over the full 30 cases)
Run with NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 (and on Linux NUMBA_THREADING_LAYER=workqueue).
"""
import json
import math
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

REPOINT_M = float(os.environ.get("HORN_OPT_REPOINT_M", "0")) or None    # >0: mount re-pointing on (Spec.repoint_max_m)
OUT = os.environ.get("BEAMDESIGN_OUT") or os.path.join(ROOT, "designs",
                                                         "horn_opt_sweep" + ("_repoint" if REPOINT_M else ""))
SITE_M, FT = 1300.0, 0.3048
DIAMETERS = [30.0, 32.5, 35.0, 37.5, 40.0]
TRIAL = 18
START = (14.0, 12.0, 0.12)
THETA0, TAPERS, SS = [12.0, 15.0, 18.0], [10.0, 14.0, 18.0, 22.0], [0.08, 0.12, 0.20]
CORNERS = [(55, 0.0), (55, 20.0), (75, 20.0)]
# the continuous search box (Spec horn lists span it): wider than the grid, because with re-pointing the grid's best
# horn sits on the grid's corner (18 deg / 10 dB / S 0.08) at 30-35 m. Half-angles past ~20 deg have no clear geometry
# at trial 18 (those horns score as failed designs)
BOX = dict(horn_theta0_deg=[12.0, 20.0], horn_tapers_db=[6.0, 22.0], horn_S=[0.05, 0.20])


def range_m(kft, slant_deg):
    return (kft * 1e3 * FT - SITE_M) / math.cos(math.radians(slant_deg))


def make_spec(**over):
    """Phase 3 spec over the corners. Spec takes ranges x angles, so this is the corner ranges (15.5, 16.5, 22.9 km)
    x slant 0 and 20 deg x both headings (12 cases: the 6 corners and 6 neighbours of them)."""
    from reflector_design.validation._specs import phase3_spec
    ranges = sorted({round(range_m(k, a), 1) for k, a in CORNERS})
    sd = dict(sizing_objective="min_power", slant_ranges_m=ranges, slant_angles_deg=[0.0, 20.0],
              rectenna_headings_deg=[0.0, 90.0], settings_search="global", horn_theta0_deg=THETA0,
              horn_tapers_db=TAPERS, horn_S=SS, workers=1, repoint_max_m=REPOINT_M)
    sd.update(over)
    return phase3_spec("offset_cassegrain", **sd)


def _init():
    warnings.simplefilter("ignore")


def run_grid(D, workers):
    from reflector_design.beamdesign import horn_opt
    f = os.path.join(OUT, "grid_%g.json" % D)
    if os.path.exists(f):
        return json.load(open(f))
    spec = make_spec()
    t0 = time.time()
    st1 = [(th, tp, 0.12, TRIAL) for th in THETA0 for tp in TAPERS]
    with ProcessPoolExecutor(max_workers=workers, initializer=_init) as ex:
        res = list(ex.map(horn_opt._job, [(spec.to_dict(), D, c) for c in st1]))
        for r in res:
            r["value"] = horn_opt.smooth_merit(spec, r)
        best = min(res, key=lambda r: r["value"])
        th, tp, S = best["choice"][:3]
        st2 = [(th, tp, s, TRIAL) for s in SS if abs(s - S) > 1e-9]
        st2 += [(th, t, S, TRIAL) for t in (tp - 2.0, tp + 2.0) if 3.0 <= t <= 30.0]
        res2 = list(ex.map(horn_opt._job, [(spec.to_dict(), D, c) for c in st2]))
    for r in res2:
        r["value"] = horn_opt.smooth_merit(spec, r)
    allr = res + res2
    best = min(allr, key=lambda r: r["value"])
    out = dict(D=D, method="grid", evaluations=len(allr), secs=round(time.time() - t0, 1), best=_slim(best),
               history=[_slim(r) for r in allr])
    _save(f, out)
    return out


def run_cma(workers, grid):
    from reflector_design.beamdesign import horn_opt
    spec = make_spec(workers=workers, **BOX)
    out, prev = {}, None
    for D in DIAMETERS:
        gbest = tuple(grid[D]["best"]["horn"][:3])
        f = os.path.join(OUT, "cma_%g.json" % D)
        if os.path.exists(f):
            out[D] = json.load(open(f))
        else:
            r = horn_opt.optimise_horn(spec, D, gbest, method="cma", budget=40, popsize=8, workers=workers,
                                       template=START + (TRIAL,), extra_starts=[prev] if prev else ())
            out[D] = dict(D=D, method="cma", evaluations=r["evaluations"], secs=r["secs"], best=_slim(r["best"]),
                          history=[_slim(x) for x in r["history"]])
            _save(f, out[D])
        prev = tuple(out[D]["best"]["horn"])
        print("cma  D %.1f m: %s  (%d evaluations, %.0f s)" % (D, _fmt(out[D]["best"]), out[D]["evaluations"],
                                                                out[D]["secs"]), flush=True)
    return out


def _slim(r):
    if r is None:
        return None
    keep = ("D", "choice", "horn", "required_source_W", "worst_inband_pct", "meets_target", "value", "error", "mean",
            "eta")
    s = {k: r[k] for k in keep if k in r}
    if "horn" not in s and r.get("choice"):
        s["horn"] = list(r["choice"][:3])
    return s


def _save(f, d):
    os.makedirs(os.path.dirname(f), exist_ok=True)
    json.dump(d, open(f, "w"), indent=1, default=float)


def _fmt(b):
    if not b:
        return "none"
    th, tp, S = b["horn"][:3]
    return "%5.2f deg %5.2f dB S %.3f  %6.1f kW%s" % (th, tp, S, b.get("required_source_W", float("nan")) / 1e3,
                                                     "" if b.get("meets_target") else " (misses target)")


FULL_ALTS_KFT, FULL_ANGLES = [55, 60, 65, 70, 75], [0.0, 10.0, 20.0]


def _full_job(args):
    """One design (D, choice) over the full review set (5 altitudes x 3 slants x 2 headings, 30 cases), one Spec
    per slant (Spec takes ranges x angles): worst source power and its case."""
    D, choice = args
    from reflector_design.beamdesign import horn_opt
    warnings.simplefilter("ignore")
    rows = []
    for ang in FULL_ANGLES:
        spec = make_spec(slant_ranges_m=[range_m(k, ang) for k in FULL_ALTS_KFT], slant_angles_deg=[ang])
        r = horn_opt._job((spec.to_dict(), D, tuple(choice)))
        if "error" in r:
            return dict(D=D, choice=list(choice), error=r["error"])
        rows += [dict(range_km=round(x["range_m"] / 1e3, 2), slant_deg=ang, heading_deg=x["heading_deg"],
                      kW=x["source_W"] / 1e3, inband_pct=x["inband_pct"], aim_dx_m=x.get("aim_dx_m")) for x in r["rows"]]
    w = max(rows, key=lambda x: x["kW"] if x["inband_pct"] >= 79.95 else 1e9)
    return dict(D=D, choice=list(choice), worst_kW=w["kW"], worst_case=w,
                all_meet=all(x["inband_pct"] >= 79.95 for x in rows),
                worst_h0_kW=max(x["kW"] for x in rows if x["heading_deg"] == 0),
                worst_h90_kW=max(x["kW"] for x in rows if x["heading_deg"] == 90), rows=rows)


def full_check(workers):
    """The grid's and the continuous search's best horn of every dish over the full 30-case set."""
    jobs = []
    for D in DIAMETERS:
        for m in ("grid", "cma"):
            b = json.load(open(os.path.join(OUT, "%s_%g.json" % (m, D))))["best"]
            jobs.append((m, D, b["choice"]))
    with ProcessPoolExecutor(max_workers=workers, initializer=_init) as ex:
        res = list(ex.map(_full_job, [(D, ch) for _, D, ch in jobs]))
    out = [dict(r, method=m) for (m, _, _), r in zip(jobs, res)]
    _save(os.path.join(OUT, "full_check.json"), out)
    print("\n%6s %-5s %-22s %8s %8s %8s  worst case" % ("D m", "", "horn", "worst kW", "h0 kW", "h90 kW"))
    for r in out:
        if "error" in r:
            print("%6.1f %-5s %s" % (r["D"], r["method"], r["error"]))
            continue
        th, tp, S = r["choice"][:3]
        wc = r["worst_case"]
        print("%6.1f %-5s %5.2f deg %5.2f dB %.3f %8.1f %8.1f %8.1f  %.1f km %g deg h%g%s" % (
            r["D"], r["method"], th, tp, S, r["worst_kW"], r["worst_h0_kW"], r["worst_h90_kW"], wc["range_km"],
            wc["slant_deg"], wc["heading_deg"], "" if r["all_meet"] else "  (a case misses 80 %)"))


def main():
    warnings.simplefilter("ignore")
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        return full_check(int(sys.argv[2]) if len(sys.argv) > 2 else 4)
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    grid = {}
    for D in DIAMETERS:
        grid[D] = run_grid(D, workers)
        print("grid D %.1f m: %s  (%d evaluations, %.0f s)" % (D, _fmt(grid[D]["best"]), grid[D]["evaluations"],
                                                                grid[D]["secs"]), flush=True)
    cma = run_cma(workers, grid)
    print("\n%6s  %-40s  %-40s  %7s" % ("D m", "grid horn / worst kW", "cma horn / worst kW", "gain %"))
    for D in DIAMETERS:
        g, c = grid[D]["best"], cma[D]["best"]
        gain = 100 * (1 - c["required_source_W"] / g["required_source_W"]) if g and c else float("nan")
        print("%6.1f  %-40s  %-40s  %6.1f" % (D, _fmt(g), _fmt(c), gain))


if __name__ == "__main__":
    main()
