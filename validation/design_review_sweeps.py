"""Design-review parameter sweeps: why a 35 m offset Cassegrain with an 85 kW source (Nov 2026).

Envelope ("review envelope"): aircraft altitude 55-75 kft over a site at 1300 m, slant 0-20 deg from vertical, wing
span along (heading 0) and across (heading 90) the slant direction. Range R = (h - 1300 m) / cos(slant):
15.5 km (55 kft, 0 deg) to 22.9 km (75 kft, 20 deg). Everything else is the trade study's FIXED inputs
(validation/trade_study.py: 5.8 GHz, LHCP, 0.75 dB feed line, WC175 input guide, main 0.5 / sub 0.3 mm rms,
>= 80 % of the 12-panel wing in 25-40 W/m^2).

Each design point is scored with beamdesign.trade.power_matrix (GO aperture field + Fresnel near field, sub settings
x cases, per-case pattern-search refine) and trade.focusing; the number quoted is F2 = least source power per case
with a free sub move (the offset types need the move anyway; see report/TRADE_RESULTS.md §5). Spec takes
ranges x angles, so each slant angle is its own matrix (its own ranges from the altitudes).

Case sets:
  full     55/60/65/70/75 kft x 0/10/20 deg x both headings (30 cases)
  corners  55 kft 0 deg, 55 kft 20 deg, 75 kft 20 deg x both headings (6 cases): the shortest range, the short-range
           slanted case and the longest range, which set every design's worst case in the full set
  map      55-75 kft every 2.5 kft x 0-30 deg every 5 deg x both headings (126 cases; final design only)

Sweeps (results in designs/design_review/<sweep>/<key>.json, not committed):
  type      35 m: OC H2 (baseline), OC H1, OG H2, axisymmetric Cassegrain H2 (f/D 0.35, Kildal sub), regular
            Gregorian H2 (the same f/D and horn, equal-blockage sub), full set, least power and robust (+-0.25 dB)
  greg20    regular Gregorian at 20 deg slant, every diameter, least power and robust (as cass20 + diameter20_robust)
  diameter  OC H2 and OG H2 at 30-40 m; horn re-searched on the corners at each D (small grid), best on the full set
  horn      35 m OC: feed half-angle x edge taper grid on the corners (S 0.12, geometry trial 18), then S
  geometry  35 m OC: every clear geometry trial (clearance, sub size, main-rim cone -> F/D) on the corners
  map       final design over the map set, least power and robust

    python -m validation.design_review_sweeps <sweep> [workers]
    python -m validation.design_review_sweeps all [workers]
Run with NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 (one kernel thread per worker process); on Linux also
NUMBA_THREADING_LAYER=workqueue (the OpenMP layer aborts on fork).
"""
import json
import math
import os
import sys
import time
import warnings


ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import trade                                                   # noqa: E402
from reflector_design.validation import trade_study as ts                                       # noqa: E402

OUT = os.path.join(ROOT, "designs", "design_review")
SITE_M = 1300.0
FT = 0.3048
HEADINGS = [0.0, 90.0]
CASESETS = dict(
    full={0.0: [55, 60, 65, 70, 75], 10.0: [55, 60, 65, 70, 75], 20.0: [55, 60, 65, 70, 75]},
    corners={0.0: [55], 20.0: [55, 75]},
    slant20={20.0: [55, 60, 65, 70, 75]},
    map={float(a): [55, 60, 65, 70, 75] for a in range(0, 31, 5)},
)
OC = dict(antenna="offset_cassegrain", fd=None, sub=None)
OG = dict(antenna="offset_gregorian", fd=None, sub=None)
CASS = dict(antenna="cassegrain", fd=0.35, sub="kildal")
# regular (axisymmetric) Gregorian, validation/REGULAR_GREGORIAN.md: the same f/D and horn as CASS. Its choice is
# (sizing, theta0, taper, S) with no rim extension. Equal blockage, not Kildal: the Gregorian's equal-blockage sub is
# larger than the Cassegrain's (its feed sits nearer F), and at 35 m with this horn it is larger than Kildal's optimum,
# so gregorian.make rejects 'kildal'. The sizing is computed inside gregorian.make, so the point needs no freeze.
GREG = dict(antenna="gregorian", fd=0.35, sub="eqblock")
GREG_CH = ["equal_blockage", 38.0, 16.0, 0.12]
BASE_OC = [14.0, 12.0, 0.12, 18]              # the 35 m OC design (designs/compare35_newphysics, TS4 baseline)


def range_m(kft, slant_deg):
    return (kft * 1e3 * FT - SITE_M) / math.cos(math.radians(slant_deg))


def evaluate(p, horn, D, choice, caseset="full", objective="least_power", workers=4):
    """F2 per case of one design point over a case set. p: OC / OG / CASS; horn H1 / H2. Returns a dict with one
    row per case (alt_kft, slant_deg, heading_deg, range_km, kW, setting_mm, edge)."""
    pt = dict(p, horn=horn)
    rows, t0, n_set = [], time.time(), 0
    for ang, alts in CASESETS[caseset].items():
        sd = ts.spec_dict(pt, [range_m(a, ang) for a in alts], [ang], HEADINGS)
        sd["dish_diameter_m"] = D
        ch = list(choice)
        if p["antenna"] == "cassegrain":
            saved = ts.D_M
            ts.D_M = D
            try:
                sd, ch = ts.freeze(pt, sd, choice)
            finally:
                ts.D_M = saved
        m = trade.power_matrix(ts.make_spec(sd), D, ch, workers=workers, say=lambda s: None, objective=objective)
        F = trade.focusing(m)
        n_set += len(m["settings"])
        for ci in range(len(m["labels"])):
            k = F["F2"]["setting_index"][ci]
            alt = (m["range_km"][ci] * 1e3 * math.cos(math.radians(m["psi_deg"][ci])) + SITE_M) / FT / 1e3
            rows.append(dict(alt_kft=round(alt, 2), slant_deg=m["psi_deg"][ci], heading_deg=m["heading_deg"][ci],
                             range_km=round(m["range_km"][ci], 3), kW=F["F2"]["per_case_kW"][ci],
                             setting_mm=m["settings_mm"][k], edge=bool(m["edge"][k])))
    kw = [r["kW"] for r in rows]
    return dict(antenna=p["antenna"], horn=horn, D=D, choice=list(choice), caseset=caseset, objective=objective,
                worst_kW=max(kw), n_under_cap=sum(k <= trade.CAP_W / 1e3 for k in kw), n_cases=len(kw),
                worst_h0_kW=max(r["kW"] for r in rows if r["heading_deg"] == 0),
                worst_h90_kW=max(r["kW"] for r in rows if r["heading_deg"] == 90),
                n_settings=n_set, secs=round(time.time() - t0, 1), rows=rows)


def cached(sweep, key, fn):
    f = os.path.join(OUT, sweep, key + ".json")
    if os.path.exists(f):
        return json.load(open(f))
    os.makedirs(os.path.dirname(f), exist_ok=True)
    r = fn()
    json.dump(r, open(f, "w"), indent=1, default=float)
    print("%-10s %-40s worst %7.1f kW (h0 %6.1f, h90 %6.1f), %d/%d under cap, %4.0f s" % (
        sweep, key, r["worst_kW"], r["worst_h0_kW"], r["worst_h90_kW"], r["n_under_cap"], r["n_cases"], r["secs"]),
        flush=True)
    return r


def ckey(choice):
    return "_".join("%g" % c if not isinstance(c, str) else c for c in choice)


# ---------------------------------------------------------------------------------------------------------------
def sweep_type(w):
    pts = [("OC_H2", OC, "H2", BASE_OC), ("OC_H1", OC, "H1", [18.0, 22.0, 0.12, 18]),
           ("OG_H2", OG, "H2", [20.0, 14.0, 0.05]), ("CASS_H2", CASS, "H2", ["kildal", 1.0, 38.0, 16.0, 0.12]),
           ("GREG_H2", GREG, "H2", GREG_CH)]
    for obj in ("least_power", "robust"):
        for name, p, h, ch in pts:
            cached("type", "%s_%s" % (name, obj), lambda: evaluate(p, h, 35.0, ch, "full", obj, w))


HORN_GRID_D = dict(OC=([14.0], [12.0, 22.0], 0.12),
                   OG=([20.0], [14.0, 22.0], 0.05))
DIAMETERS = [30.0, 32.5, 35.0, 37.5, 40.0]


def sweep_diameter(w):
    for name, p in (("OC", OC), ("OG", OG)):
        th, tp, S = HORN_GRID_D[name]
        for D in DIAMETERS:
            best = None
            for t in th:
                for a in tp:
                    ch = [t, a, S] + ([18] if name == "OC" else [])
                    r = cached("diameter", "%s_D%g_%s_corners" % (name, D, ckey(ch)),
                               lambda: evaluate(p, "H2", D, ch, "corners", "least_power", w))
                    if best is None or r["worst_kW"] < best["worst_kW"]:
                        best = r
            # time-boxed review run: corners only (they set the worst case in every full-set run of the type sweep)


def sweep_horn(w):
    for t in (10.0, 14.0, 18.0, 22.0):
        for a in (8.0, 12.0, 16.0, 20.0):
            ch = [t, a, 0.12, 18]
            cached("horn", ckey(ch), lambda: evaluate(OC, "H2", 35.0, ch, "corners", "least_power", w))
    for S in (0.05, 0.08):
        ch = [14.0, 12.0, S, 18]
        cached("horn", ckey(ch), lambda: evaluate(OC, "H2", 35.0, ch, "corners", "least_power", w))


GEOM_SUBSET = (6, 9, 12, 18, 21, 24, 30)   # reduced set: clearance 0.2/0.35 D, sub 0.1-0.2 D, cone 25/30 deg


def sweep_geometry(w):
    from reflector_design.beamdesign import em
    from reflector_design.beamdesign.geometries import offset_gregorian as og
    em.set_frequency(5.8e9)
    trials = og.cassegrain_trials(35.0)
    for k, (clr, ds, psie) in enumerate(trials):
        if k not in GEOM_SUBSET:
            continue
        ch = [14.0, 12.0, 0.12, k]
        try:
            r = cached("geometry", "trial%02d" % k, lambda: evaluate(OC, "H2", 35.0, ch, "corners", "least_power", w))
        except Exception as e:                               # no Mizugutch solution / blocked: recorded, not fatal
            r = dict(error=str(e)[:200])
            os.makedirs(os.path.join(OUT, "geometry"), exist_ok=True)
            json.dump(r, open(os.path.join(OUT, "geometry", "trial%02d.json" % k), "w"))
            print("geometry trial %d: %s" % (k, r["error"]), flush=True)


def sweep_map(w):
    for obj in ("least_power",):
        cached("map", "OC_H2_%s" % obj, lambda: evaluate(OC, "H2", 35.0, BASE_OC, "map", obj, w))


def sweep_extra(w):
    """Follow-up of the horn sweep: the 10 deg / 16 dB horn also fixes the wing-across case at 55 kft."""
    for ch in ([10.0, 14.0, 0.12, 18], [10.0, 18.0, 0.12, 18], [8.0, 16.0, 0.12, 18]):
        try:
            cached("horn", ckey(ch), lambda: evaluate(OC, "H2", 35.0, ch, "corners", "least_power", w))
        except RuntimeError as e:
            print("horn %s: %s" % (ch, e), flush=True)
    for obj in ("least_power", "robust"):
        cached("type", "OC_H2_10_16_%s" % obj, lambda: evaluate(OC, "H2", 35.0, [10.0, 16.0, 0.12, 18], "full", obj, w))


def sweep_diameter20(w):
    """Dish diameter at 20 deg slant only (55-75 kft every 5 kft, both headings), two horn tapers per type."""
    for name, p, chs in (("OC", OC, ([14.0, 12.0, 0.12, 18], [14.0, 22.0, 0.12, 18])),
                         ("OG", OG, ([20.0, 14.0, 0.05], [20.0, 22.0, 0.05]))):
        for D in DIAMETERS:
            for ch in chs:
                cached("diameter20", "%s_D%g_%s" % (name, D, ckey(ch)),
                       lambda: evaluate(p, "H2", D, ch, "slant20", "least_power", w))


def sweep_cass20(w):
    """Axisymmetric Cassegrain (f/D 0.35, Kildal sub, dual-mode 38 deg / 16 dB) at 20 deg slant, every diameter."""
    ch = ["kildal", 1.0, 38.0, 16.0, 0.12]
    for D in DIAMETERS:
        cached("diameter20", "CASS_D%g_%s" % (D, ckey(ch)), lambda: evaluate(CASS, "H2", D, ch, "slant20", "least_power", w))


def sweep_greg20(w):
    """Regular Gregorian (f/D 0.35, equal-blockage sub, the CASS horn 38 deg / 16 dB) at 20 deg slant, every diameter, least
    power and +-0.25 dB robust: the Gregorian rows of the diameter20 and diameter20_robust plots."""
    for D in DIAMETERS:
        cached("diameter20", "GREG_D%g_%s" % (D, ckey(GREG_CH)),
               lambda: evaluate(GREG, "H2", D, GREG_CH, "slant20", "least_power", w))
        cached("diameter20_robust", "GREG_D%g_%s" % (D, ckey(GREG_CH)),
               lambda: evaluate(GREG, "H2", D, GREG_CH, "slant20", "robust", w))


def sweep_diameter20_robust(w):
    """+-0.25 dB robust power vs diameter at 20 deg slant, the horns of the least-power diameter plot."""
    pts = [("OC", OC, [14.0, 12.0, 0.12, 18]), ("OG", OG, [20.0, 14.0, 0.05]), ("OG", OG, [20.0, 22.0, 0.05]),
           ("CASS", CASS, ["kildal", 1.0, 38.0, 16.0, 0.12])]
    for D in DIAMETERS:
        for name, p, ch in pts:
            cached("diameter20_robust", "%s_D%g_%s" % (name, D, ckey(ch)),
                   lambda: evaluate(p, "H2", D, ch, "slant20", "robust", w))


def sweep_horn_large(w, diameters=(37.5, 40.0), og_grid=None):
    """Robust (+-0.25 dB) horn re-optimisation at 37.5 and 40 m, 20 deg slant, so the larger-dish points compare fairly."""
    grids = [("OG", OG, [[t, a, 0.05] for t in (20.0, 26.0) for a in (14.0, 18.0, 22.0, 26.0)]),
             ("OC", OC, [[14.0, a, 0.12, 18] for a in (16.0, 22.0)]),
             ("CASS", CASS, [["kildal", 1.0, t, a, 0.12] for t in (32.0, 38.0, 44.0) for a in (12.0, 16.0, 22.0)])]
    if og_grid is not None:
        grids = [("OG", OG, og_grid), grids[2]]
    for D in diameters:
        for name, p, chs in grids:
            for ch in chs:
                try:
                    cached("diameter20_robust", "%s_D%g_%s" % (name, D, ckey(ch)),
                           lambda: evaluate(p, "H2", D, ch, "slant20", "robust", w))
                except Exception as e:
                    print("%s D%g %s: %s" % (name, D, ch, str(e)[:120]), flush=True)


def sweep_horn_small(w):
    """Same robust horn re-optimisation for OG / axisymmetric Cass at 30-35 m (OG: the horns that won at 37.5/40 m)."""
    sweep_horn_large(w, (30.0, 32.5, 35.0), [[t, a, 0.05] for t in (20.0, 26.0) for a in (22.0, 26.0)])


SWEEPS = dict(greg20=sweep_greg20, horn_small=sweep_horn_small, horn_large=sweep_horn_large, diameter20_robust=sweep_diameter20_robust, cass20=sweep_cass20, diameter20=sweep_diameter20, extra=sweep_extra, type=sweep_type, horn=sweep_horn, diameter=sweep_diameter, map=sweep_map, geometry=sweep_geometry)

if __name__ == "__main__":
    warnings.simplefilter("ignore")
    which = sys.argv[1] if len(sys.argv) > 1 else ""
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    names = list(SWEEPS) if which == "all" else [which]
    if not all(n in SWEEPS for n in names):
        raise SystemExit(__doc__)
    for n in names:
        t = time.time()
        SWEEPS[n](workers)
        print("== sweep %s done in %.0f s" % (n, time.time() - t), flush=True)
