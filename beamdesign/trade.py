"""Phase 3 trade study: the sub-settings x cases power matrix and the focusing methods F0-F3 (task TS1).

report/TRADE_STUDY_PLAN.md §2: every focusing method is post-processing of ONE matrix per (dish, horn):

    P[n, c] = source power (W) that puts the coverage target in band at case c with sub setting n.

Each setting's aperture field is traced once and scored at every case, then dropped (memory: one field at a time
per worker plus the N x C matrix of floats). The power of one (field, case) is search.least_power_w: the least horn
power that puts >= target % of the wing cells in [s_lo, s_hi], times the feed-line loss; inf where no power does or
where the setting is infeasible (the moved sub hits the horn or the beam). With objective="robust" (TSP5) the power is
robust.score's p_min_tol_w at +-ROBUST_DB = 0.25 dB instead (TS2's robust operating power) and the offset duals'
per-case refine runs on search.robust_power. The rectenna guard points
(Rectenna.rank's min_power guard) are not part of this power, as in validation/slant_dense_scan.py.

Settings (default, from the adapter's search frame, core.Adapter.search_axes / u_to_setting):
  * axisymmetric types (one axis, the sub's axial shift dz): an even grid over the search bounds (cassegrain.py:
    +-300 mm at SEARCH_DZ_N points);
  * offset duals (two axes, the walk-free frame (along, across)): the dense line along the walk-free axis at
    across = 0 (ad.dense_n points, <= 5 mm; the line search.dense scans first) and a 2-D band about it (25 mm along
    x 12.5 mm across, |across| <= 150 mm; BAND_*), then, per case, the pattern search
    search.refine (steps ad.steps()) from that case's best matrix setting, scoring only that case; the per-case optima
    found are added to the matrix as full rows. So the matrix holds every case's pattern-search optimum (F2 below is
    that optimum) and the whole line and band (the candidates for a fixed or hexapod park). Measured on the 35 m OC:
    within -2.6 / +0.9 % of the dense search (search.dense) at 9 heading-0 cases, and below a full 25 mm 2-D grid
    over the whole frame at all 8 cases checked (15-16 km x 0/30 deg x both headings).

Focusing (focusing(); TRADE_STUDY_PLAN §2 table), from the matrix only:
  F2  free sub move per case:      per case, the least power over all settings
  F1  hexapod +-stroke about a park setting: per case, the least power over the settings within the stroke of the
      park (per axis of the sub translation, i.e. a box of +-50 mm in (dx, dz)); the park is the setting whose
      worst case is smallest
  F0  fixed:                       the one setting with the smallest worst case
  F3  the shaped (axisymmetric) types move the sub axially only: their F2 / F1 / F0 ARE the F3 variants
      (focusing() marks them axial_only).
Park selection key for F0 / F1: (worst-case power, -cases under the cap, sum of powers), smallest first; F0_feas /
F1_feas choose the park on the feasible region first (-cases under the cap, worst case, sum), the trade's ranking
default (report/archive/TRADE_STATUS.md decision 1).
By construction F2 <= F1 <= F0 per worst case (the fixed park is one candidate of the hexapod, which is a subset of
the free move); tests/test_trade_matrix.py checks it.

Limits: F1 / F0 only see settings in the matrix (for the offset duals the line plus the per-case optima), so their
powers are upper bounds of a search over the whole plane. A per-case optimum on the search frame's boundary is
flagged (`edge`): widen the frame before trusting it.

Runner: python -m beamdesign.trade [workers]  ->  designs/trade/ts1_<design>.json and ts1_summary.txt
(the 35 m offset Cassegrain and axisymmetric Cassegrain of designs/compare35_newphysics, rebuilt at 5.8 GHz / 0.75 dB
as validation/envelope_study.py does, over 15-24 km x 0-30 deg x headings 0 and 90 deg = 140 cases).
"""
import functools
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from . import search
from . import core
from . import em
from . import horn
from . import robust
from .spec import Spec
from .presets import PHASE3_FREQ_HZ, PHASE3_LINE_LOSS_DB

# Phase 3 envelope and fixed inputs (CLAUDE.md fixed decisions; set explicitly, the Spec defaults differ)
PHASE3 = dict(freq_hz=PHASE3_FREQ_HZ, line_loss_db=PHASE3_LINE_LOSS_DB)
RANGES_M = [1e3 * k for k in range(15, 25)]          # 15-24 km propagation distance
ANGLES_DEG = [0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0]  # slant from vertical
HEADINGS_DEG = [0.0, 90.0]                           # wing span along / across the slant direction
CAP_W = 85e3                                         # source power cap
STROKE_M = 0.050                                     # hexapod +-50 mm per axis (F1)
SHORT_KM = (15.0, 17.0)                              # short-range band where focusing matters most
EDGE_TOL_M = 1e-6
ROBUST_DB = 0.25                                     # robust objective: common level error +-0.25 dB (TS2)
# offset duals: the 2-D band about the walk-free line (along x across steps, |across| <= half-width), see
# default_settings; 127 x 24 = 3048 settings on the 35 m OC at 5.8 GHz
BAND_ACROSS_M, BAND_STEP_ALONG_M, BAND_STEP_ACROSS_M = 0.150, 0.025, 0.0125


def envelope_spec(spec_dict, D=None, ranges=RANGES_M, angles=ANGLES_DEG, headings=HEADINGS_DEG):
    """Spec of a saved design's spec dict over the Phase 3 envelope (ranges x angles x headings, default 140 cases),
    with 5.8 GHz / 0.75 dB set explicitly and the coarse settings search (the matrix does its own search)."""
    sd = dict(spec_dict, **PHASE3, geometry="slant", altitudes_m=None, ground_offsets_m=None,
              slant_ranges_m=list(ranges), slant_angles_deg=list(angles), rectenna_headings_deg=list(headings),
              settings_search="coarse")
    if D is not None:
        sd["dish_diameter_m"] = D
    return Spec(**{k: v for k, v in sd.items() if k in Spec.__dataclass_fields__}).validate()


# ---------------------------------------------------------------------------------------------------------------
# Building one design and scoring one field (shared by the main process and the workers)
# ---------------------------------------------------------------------------------------------------------------
def build(spec, D, choice):
    """(adapter, rectenna, cases) of design (D, choice), exactly as designer._operate builds them (without
    evaluating). Sets the frequency and the horn model first (process-global state)."""
    from . import designer
    em.set_frequency(spec.freq_hz)
    horn.use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)   # the input guide sets the flare length
    ad, rect, cases = designer.build_adapter(spec, D, None if choice is None else tuple(choice))[3:]
    return ad, rect, cases


def _densities(ad, rect, field, case):
    """Density per horn W at every wing cell (W/m^2), the scaling of Field.score: values x lossf x case factor."""
    if field.rect is None:
        field.rect = rect
    core._aim(ad, field, case)
    return np.asarray(field.values(case), float) * ad.lossf * case.factor


def case_power(spec, v, objective="least_power"):
    """(source W, in-band fraction) of the densities v at one case: the least power meeting the target (inf if
    none) and the in-band share at that power (the best share any power gives when the target is unreachable).
    objective "robust": robust.score's p_min_tol_w at +-ROBUST_DB instead (the least horn power at which one set of
    >= target cells stays in band for any common level error within +-0.25 dB; TS2's robust operating power)."""
    frac, lo, hi = spec.coverage_target_pct / 100.0, spec.s_lo, spec.s_hi
    if objective == "robust":
        p = robust.score(v, lo, hi, frac, ROBUST_DB)["p_min_tol_w"]
    elif objective == "least_power":
        p = search.least_power_w(v, frac, lo, hi)
    else:
        raise ValueError("objective must be 'least_power' or 'robust', not %r" % (objective,))
    if not math.isfinite(p):
        return math.inf, search.best_coverage(v, lo, hi)
    s = p * v
    inband = np.count_nonzero((s >= lo * (1 - 1e-9)) & (s <= hi * (1 + 1e-9))) / len(v)
    return p * 10 ** (spec.line_loss_db / 10), float(inband)


def setting_row(ad, rect, cases, spec, s, objective="least_power"):
    """One matrix row: (source W per case, in-band fraction per case) of setting s; inf / 0 where infeasible."""
    f = ad.field(s)
    if f is None:
        return [math.inf] * len(cases), [0.0] * len(cases)
    out = [case_power(spec, _densities(ad, rect, f, c), objective) for c in cases]
    return [o[0] for o in out], [o[1] for o in out]


# ---- worker processes: each builds the design once (initializer), then scores chunks ----
_W = {}


def _init(spec_dict, D, choice, objective="least_power"):
    spec = Spec(**spec_dict).validate()
    ad, rect, cases = build(spec, D, choice)
    _W.update(spec=spec, ad=ad, rect=rect, cases=cases, objective=objective)


def _rows(settings):
    w = _W
    return [setting_row(w["ad"], w["rect"], w["cases"], w["spec"], s, w["objective"]) for s in settings]


def _refine(jobs):
    """Per-case pattern search (search.refine, ad.steps()) from each job's start setting, scoring only that case,
    on the matrix objective: least power, or for "robust" search.robust_power (the objective of
    tolerance.operating_settings(objective="robust")). jobs: [(case index, start setting)]. Returns the optimum
    setting of each job."""
    w = _W
    ad, rect, spec = w["ad"], w["rect"], w["spec"]
    fld = functools.lru_cache(maxsize=64)(ad.field)
    obj = (search.robust_power(rect, spec, ROBUST_DB) if w["objective"] == "robust"
           else search.least_power(rect, spec))
    steps = ad.steps() or list(search.AXIAL_STEPS_M)
    out = []
    for ci, s0 in jobs:
        case = w["cases"][ci]
        out.append(search.refine(ad, case, s0, {}, obj, steps=steps, field=search.aimed_field(ad, rect, case, fld)))
    return out


def _map(pool, fn, items, workers):
    """Run fn over `workers` interleaved chunks of items (in a pool, or inline) and flatten in item order."""
    if not items:
        return []
    n = max(1, min(workers, len(items)))
    chunks = [items[i::n] for i in range(n)]
    parts = list(pool.map(fn, chunks)) if pool else [fn(c) for c in chunks]
    out = [None] * len(items)
    for i, part in enumerate(parts):
        out[i::n] = part
    return out


# ---------------------------------------------------------------------------------------------------------------
# The matrix
# ---------------------------------------------------------------------------------------------------------------
def default_settings(ad):
    """The type's settings before refinement (see the module docstring): the axial grid, or the walk-free line."""
    bounds = [(a[-2], a[-1]) for a in (ad.search_axes or ad.axes)]
    key = search.round_key
    if len(bounds) == 1:
        return [key((float(x),)) for x in np.linspace(bounds[0][0], bounds[0][1], ad.dense_n)]
    # the along line at across = 0, rounded in search coordinates then as a setting, as search.dense does
    (a0, a1), (c0, c1) = bounds[:2]
    u = [(float(x), 0.0) for x in np.linspace(a0, a1, ad.dense_n)]
    # plus a band about it (BAND_* below): with the wing span across the slant direction (heading 90) the 15-17 km
    # optima sit ~25 mm off the line in a valley narrow in both axes, which a pattern search from the line's best
    # point misses (16 km 30 deg: 166.9 kW from the line vs 151.8 kW on a full 25 mm 2-D grid; designs/trade)
    across = np.arange(-BAND_ACROSS_M, BAND_ACROSS_M + 1e-9, BAND_STEP_ACROSS_M)
    u += [(float(x), float(c)) for x in np.arange(a0, a1 + 1e-9, BAND_STEP_ALONG_M) for c in across
          if c0 - 1e-9 <= c <= c1 + 1e-9 and abs(c) > 1e-9]
    return list(dict.fromkeys(key(ad.u_to_setting(key(v))) for v in u))


def on_edge(ad, s):
    """True if setting s lies on the boundary of the adapter's search frame (any search coordinate at a bound)."""
    u = ad.setting_to_u(s)
    return any(abs(x - a[-2]) < EDGE_TOL_M or abs(x - a[-1]) < EDGE_TOL_M
               for x, a in zip(u, ad.search_axes or ad.axes))


def power_matrix(spec, D, choice, settings=None, cases=None, workers=1, refine=None, say=print,
                 objective="least_power"):
    """Source power (W) for every sub setting x every case of design (D, choice); see the module docstring.

    spec     : a validated Spec with the cases (use envelope_spec for the Phase 3 envelope; it sets 5.8 GHz and
               0.75 dB explicitly)
    settings : list of setting tuples (m, in ad.axes order); None: default_settings(ad)
    cases    : None: the spec's cases (the only supported value: the cases come from the spec so that worker
               processes rebuild the same list; pass a different spec instead)
    workers  : processes (<= 4 on the shared PC); the design is rebuilt once per worker
    refine   : add the per-case pattern-search optima (default: True for multi-axis adapters, i.e. offset duals)
    objective: "least_power" (default) or "robust" (case_power: robust.score p_min_tol at +-ROBUST_DB; refine is
               then on by default for every type (axial types with AXIAL_STEPS_M) and runs on search.robust_power,
               from each case's robust-best matrix setting)

    Returns a dict (JSON-ready apart from inf):
      settings [N] (tuples, m), settings_mm, edge [N] (on the search frame boundary), source_W [N][C],
      inband_pct [N][C], meets [N][C] (target reachable at <= CAP_W), labels / range_km / psi_deg / heading_deg [C],
      kind ("planar" / "axisym"), axes (names), n_line (settings before refinement), timing (s)
    """
    if cases is not None:
        raise ValueError("power_matrix takes the cases from spec (pass a spec with the cases you want)")
    t0 = time.time()
    ad, rect, cs = build(spec, D, choice)
    settings = default_settings(ad) if settings is None else [search.round_key(s) for s in settings]
    settings = list(dict.fromkeys(settings))
    if refine is None:
        # the robust optimum of the axisymmetric types is a ~1 mm spike: the 2 mm grid alone overestimates it by up
        # to 4 % (15 km 0 deg, cassegrain 0.40 / 2 m: 114.4 kW on the grid vs 110.0 kW from operating_settings)
        refine = bool(len(ad.axes) > 1 and ad.steps()) or objective == "robust"
    case_power(spec, np.ones(1), objective)          # validates the objective name before any work
    args = (spec.to_dict(), D, None if choice is None else list(choice), objective)
    pool = ProcessPoolExecutor(max_workers=workers, initializer=_init, initargs=args) if workers > 1 else None
    if pool is None:
        _W.update(spec=spec, ad=ad, rect=rect, cases=cs, objective=objective)
    try:
        t1 = time.time()
        rows = _map(pool, _rows, settings, workers)
        say("  matrix: %d settings x %d cases in %.0f s" % (len(settings), len(cs), time.time() - t1))
        n_line = len(settings)
        t_ref = 0.0
        if refine:
            t2 = time.time()
            P = np.array([r[0] for r in rows])
            jobs = [(ci, settings[int(np.argmin(P[:, ci]))]) for ci in range(len(cs))]
            best = _map(pool, _refine, jobs, workers)
            have = set(settings)
            new = [s for s in dict.fromkeys(best) if s not in have]
            rows += _map(pool, _rows, new, workers)
            settings += new
            t_ref = time.time() - t2
            say("  refine: %d per-case optima, %d new settings, %.0f s" % (len(best), len(new), t_ref))
    finally:
        if pool:
            pool.shutdown()
    P = [r[0] for r in rows]
    F = [r[1] for r in rows]
    return dict(design=spec.antenna, D=D, objective=objective, choice=None if choice is None else list(choice), kind=ad.kind,
                axes=[a[0] for a in ad.axes], freq_hz=spec.freq_hz, line_loss_db=spec.line_loss_db,
                target_pct=spec.coverage_target_pct, band_W_m2=[spec.s_lo, spec.s_hi], cap_W=CAP_W,
                settings=settings, settings_mm=[[round(1e3 * x, 3) for x in s] for s in settings],
                edge=[on_edge(ad, s) for s in settings], n_line=n_line,
                labels=[c.label for c in cs], range_km=[round(c.R / 1e3, 3) for c in cs],
                psi_deg=[round(math.degrees(c.psi), 3) for c in cs],
                heading_deg=[round(math.degrees(c.phi), 3) for c in cs],
                source_W=P, inband_pct=[[round(100 * x, 2) for x in r] for r in F],
                meets=[[bool(p <= CAP_W) for p in r] for r in P],
                timing=dict(total_s=round(time.time() - t0, 1), refine_s=round(t_ref, 1), workers=workers))


# ---------------------------------------------------------------------------------------------------------------
# Focusing methods from the matrix
# ---------------------------------------------------------------------------------------------------------------
def _summary(m, per_case_W, chosen, cap_w, extra=None):
    """Metrics of one method: per-case powers (W) and the setting index used at each case."""
    p = np.asarray(per_case_W, float)
    rk = np.asarray(m["range_km"], float)
    short = (rk >= SHORT_KM[0] - 1e-9) & (rk <= SHORT_KM[1] + 1e-9)
    iw = int(np.argmax(p))
    edge = [m["labels"][c] for c, n in enumerate(chosen) if m["edge"][n]]
    out = dict(worst_kW=round(float(p.max()) / 1e3, 3), worst_case=m["labels"][iw],
               n_feasible=int(np.count_nonzero(p <= cap_w)), n_cases=len(p),
               short_worst_kW=round(float(p[short].max()) / 1e3, 3) if short.any() else None,
               per_case_kW=[round(float(x) / 1e3, 3) for x in p], setting_index=[int(n) for n in chosen],
               edge_cases=edge, edge=bool(edge))
    out.update(extra or {})
    return out


def _park_key(P, cap_w, by="worst"):
    """Order of the rows of P (settings x cases) as park candidates, best first.
    by "worst"   : worst case, then more cases under the cap, then the sum of powers (the plan's F0 / F1 definition)
    by "feasible": more cases under the cap first, then worst case, then the sum (the trade's ranking default,
                   TRADE_STATUS.md decision 1: rank on the feasible region, then worst-case power)
    The sum is inf-safe: the count of infinite powers is compared before the sum of the finite ones."""
    worst = P.max(axis=1)
    feas = np.count_nonzero(P <= cap_w, axis=1)
    ninf = np.count_nonzero(~np.isfinite(P), axis=1)
    tot = np.where(np.isfinite(P), P, 0.0).sum(axis=1)
    keys = (tot, ninf, -feas, worst) if by == "worst" else (tot, ninf, worst, -feas)
    return np.lexsort(keys)                            # lexsort: last key is primary


def focusing(m, cap_w=CAP_W, stroke_m=STROKE_M):
    """F2 / F1 / F0 (and the F3 meaning for axial-only types) from a power matrix m (power_matrix's dict, or any dict
    with settings [N] (tuples, m), source_W [N][C], labels [C], range_km [C], edge [N], kind).

    Returns {"F2": metrics, "F1": metrics + park, "F0": metrics + park, "F1_feas", "F0_feas" (the parks chosen on the
    feasible region first, see _park_key), "axial_only": bool, "stroke_mm": ..}; metrics
    are worst_kW, worst_case, n_feasible (cases <= cap), short_worst_kW (15-17 km), per_case_kW, setting_index,
    edge / edge_cases (cases whose chosen setting lies on the search-frame boundary).
    """
    P = np.asarray(m["source_W"], float)                    # N x C
    S = np.asarray(m["settings"], float).reshape(len(P), -1)
    # F2: free move, the best setting per case
    i2 = np.argmin(P, axis=0)
    out = {"F2": _summary(m, P[i2, np.arange(P.shape[1])], i2, cap_w)}
    # F1: hexapod box of +-stroke per axis about each candidate park; best per case inside it
    reach = np.all(np.abs(S[:, None, :] - S[None, :, :]) <= stroke_m + 1e-9, axis=2)     # N x N
    best_in = np.empty_like(P)
    arg_in = np.empty(P.shape, int)
    for k in range(len(P)):
        idx = np.flatnonzero(reach[k])
        j = np.argmin(P[idx], axis=0)
        arg_in[k] = idx[j]
        best_in[k] = P[idx[j], np.arange(P.shape[1])]
    mm = lambda n: [round(1e3 * float(x), 3) for x in S[n]]
    # parks chosen on the worst case (F0, F1: the plan's definition) and on the feasible region (F0_feas, F1_feas)
    for suffix, by in (("", "worst"), ("_feas", "feasible")):
        n0 = int(_park_key(P, cap_w, by)[0])
        out["F0" + suffix] = _summary(m, P[n0], [n0] * P.shape[1], cap_w, dict(park_index=n0, park_mm=mm(n0)))
        k1 = int(_park_key(best_in, cap_w, by)[0])
        used = np.abs(S[arg_in[k1]] - S[k1]).max()
        out["F1" + suffix] = _summary(m, best_in[k1], arg_in[k1], cap_w,
                                      dict(park_index=k1, park_mm=mm(k1), stroke_used_mm=round(1e3 * float(used), 3)))
    out["axial_only"] = m.get("kind") == "axisym"
    out["stroke_mm"] = 1e3 * stroke_m
    return out


def table(name, m, F):
    """Compact text: one line per method (worst kW and case, feasible count, 15-17 km worst, park, edge flags)."""
    lines = ["%s: %d settings (%d line/grid) x %d cases, %.0f s (%d workers); methods%s" %
             (name, len(m["settings"]), m["n_line"], len(m["labels"]), m["timing"]["total_s"], m["timing"]["workers"],
              " (axial only: these are the F3 variants)" if F["axial_only"] else "")]
    for k in ("F2", "F1", "F0", "F1_feas", "F0_feas"):
        x = F[k]
        lines.append("  %-7s worst %8.2f kW at %-40s feasible %3d/%d  15-17 km worst %8.2f kW%s%s%s" %
                     (k, x["worst_kW"], x["worst_case"], x["n_feasible"], x["n_cases"], x["short_worst_kW"],
                      "  park %s mm" % x["park_mm"] if "park_mm" in x else "",
                      "  stroke used %.1f mm" % x["stroke_used_mm"] if "stroke_used_mm" in x else "",
                      "  EDGE at %d cases" % len(x["edge_cases"]) if x["edge"] else ""))
    return "\n".join(lines)


# ---------------------------------------------------------------------------------------------------------------
# Runner
# ---------------------------------------------------------------------------------------------------------------
DESIGNS = dict(offset_cassegrain="designs/compare35_newphysics/offset_cassegrain",
               cassegrain="designs/compare35_newphysics/cassegrain")
OUT = "designs/trade"


def run(name, folder, workers=4):
    """Matrix + focusing for one saved design over the Phase 3 envelope; writes designs/trade/ts1_<name>.json."""
    d = json.load(open(os.path.join(folder, "design.json"), encoding="utf-8"))
    spec = envelope_spec(d["spec"], d["dish_diameter_m"])
    m = power_matrix(spec, d["dish_diameter_m"], d["choice"], workers=workers)
    F = focusing(m)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "ts1_%s.json" % name), "w") as fh:
        json.dump(dict(matrix=m, focusing=F), fh, default=float)
    return m, F


def main(workers=4):
    text = []
    for name, folder in DESIGNS.items():
        m, F = run(name, folder, workers)
        text.append(table(name, m, F))
        print(text[-1], flush=True)
    with open(os.path.join(OUT, "ts1_summary.txt"), "w") as fh:
        fh.write("\n\n".join(text) + "\n")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
