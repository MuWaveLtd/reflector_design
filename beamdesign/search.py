"""One focus-settings optimiser and one parameter sweeper for every reflector type.

Vocabulary (core.py): an Adapter `ad` declares the focus degrees of freedom `ad.axes = [(name, row_key, lo, hi)]`;
a setting `s` is a tuple of floats (m) in that axis order; `ad.field(s)` is its aperture field (None if infeasible).

Objectives
----------
An objective scores ONE field at ONE case:  objective(ad, case, field) -> (key, info), LARGER key is better, or None
when the field is None (infeasible). Keys of one objective must be mutually comparable (numbers or tuples).

    rank(rect, spec)                     Rectenna.rank of the field's metric dict (the designer's own ranking)
    least_power(rect, spec)              -least horn power that puts the coverage target in band
    cost(rect, spec)                     -cost: least power, or (if unreachable) a coverage-shortfall penalty
    robust(rect, spec, delta_db, p_budget=None)
                                         robust.score margin; with p_budget, a CONSTRAINED objective: the largest
                                         margin whose operating power fits the budget (robust_design.retune)
    robust_power(rect, spec, delta_db)   -robust operating power (robust.score p_min_tol_w: the least horn power that
                                         keeps the target for any common level error within +-delta_db); TS2's
                                         robust setting

Densities for the non-rank objectives: field.values(case) x ad.lossf x case.factor (W/m^2 per horn W), the same
scaling Field.score uses. (validation/tolerance_study.py scales by the loss budget WITHOUT its surface items; a caller
that wants that passes an adapter with that lossf.)

Searches
--------
    refine(ad, case, start, scored, objective)   N-D first-improvement pattern search (the OG search, generalised)
    dense(ad, case, objective)                   fine line scans over the search bounds, then refine
    global_search(ad, case, objective, smooth)   seeds + Sobol sample of the box, Nelder-Mead polish on a smooth
                                                 form of the objective (smooth_objective), result by the true objective

Both step and scan in the adapter's search coordinates (core.Adapter.search_axes / u_to_setting; by default the
settings themselves) and return a setting; the score caches stay keyed by setting.
    make_search(rect, spec, mode, objective)     a callable (ad, case, best_setting, scored) -> setting for
                                                 core.evaluate(search=...)
    sweep(spec, D, choice, grid, workers)        design evaluations over a grid of Spec fields / choice entries
"""
import functools
import itertools
import math

import numpy as np

from . import robust as _robust


def round_key(s, nd=5):
    """Rounding key for settings, so cache hits are exact (5 decimals = 0.01 mm, as the offset Gregorian adapter's own key)."""
    return tuple(round(float(x), nd) for x in s)


# ---------------------------------------------------------------------------------------------------------------
# Objectives
# ---------------------------------------------------------------------------------------------------------------
def least_power_w(v, frac, lo, hi):
    """Least horn power (W) that puts >= frac of the cells in [lo, hi]; inf if no power does.
    A power p puts cell i in band when
    lo <= p v_i <= hi; slide a window of ratio hi/lo over the sorted positive densities, the lowest power of any
    window holding >= ceil(frac n) cells is lo / (largest window start)."""
    v = np.asarray(v, float)
    k = int(math.ceil(frac * len(v)))
    s = np.sort(v[v > 0])
    if len(s) < k:
        return math.inf
    j = np.searchsorted(s, s * (hi / lo) * (1 + 1e-12), side="right")
    ok = (j - np.arange(len(s))) >= k
    return float(lo / s[ok].max()) if ok.any() else math.inf


def best_coverage(v, lo, hi):
    """Largest in-band fraction any power gives (validation/tolerance_study.py:89-96)."""
    v = np.asarray(v, float)
    s = np.sort(v[v > 0])
    if not len(s):
        return 0.0
    j = np.searchsorted(s, s * (hi / lo) * (1 + 1e-12), side="right")
    return float((j - np.arange(len(s))).max() / len(v))


def cost_value(v, frac, lo, hi):
    """Least power when the target is reachable, else 1e12 x (2 - best coverage): worse than any power and still
    ordered by coverage (validation/tolerance_study.py:99-102). Smaller is better."""
    p = least_power_w(v, frac, lo, hi)
    return p if math.isfinite(p) else 1e12 * (2 - best_coverage(v, lo, hi))


def _band(spec):
    return spec.coverage_target_pct / 100.0, spec.s_lo, spec.s_hi


def _dens(ad, case, field):
    return np.asarray(field.values(case), float) * ad.lossf * case.factor


def rank(rect, spec):
    """Objective: (Rectenna.rank(ev), ev) exactly as Field.score returns it - the default, the designer's ranking."""
    def obj(ad, case, field):
        return None if field is None else field.score(rect, spec, case, ad.lossf)
    return obj


def least_power(rect, spec):
    """Objective: key -p (horn W), info {"p_horn": p}. -inf when the target is unreachable."""
    frac, lo, hi = _band(spec)

    def obj(ad, case, field):
        if field is None:
            return None
        p = least_power_w(_dens(ad, case, field), frac, lo, hi)
        return -p, {"p_horn": p}
    return obj


def cost(rect, spec):
    """Objective: key -cost_value (see cost_value), info {"cost": ..}."""
    frac, lo, hi = _band(spec)

    def obj(ad, case, field):
        if field is None:
            return None
        c = cost_value(_dens(ad, case, field), frac, lo, hi)
        return -c, {"cost": c}
    return obj


def robust(rect, spec, delta_db=0.25, p_budget=None):
    """Objective on beamdesign.robust.score (margin in dB of the beam shape against the band).

    Operating power p_op = p_min_tol_w if finite, else p_centre_w (validation/robust_design.py:63, :70).
    p_budget None : key (1, margin_db) - most margin.
    p_budget (W)  : constrained, as robust_design.retune (:50-65): settings with p_op <= p_budget rank by margin,
                    key (1, margin); the others rank below every feasible one, closest to the budget first,
                    key (0, -p_op). info["feasible"] says which; retune returned None where none is feasible.
    """
    frac, lo, hi = _band(spec)

    def obj(ad, case, field):
        if field is None:
            return None
        sc = _robust.score(_dens(ad, case, field), lo, hi, frac, delta_db)
        p_op = sc["p_min_tol_w"] if math.isfinite(sc["p_min_tol_w"]) else sc["p_centre_w"]
        ok = p_budget is None or p_op <= p_budget
        return ((1, sc["margin_db"]) if ok else (0, -p_op)), dict(sc, p_op_w=p_op, feasible=ok)
    return obj


def robust_power(rect, spec, delta_db=0.25):
    """Objective: the least robust operating power, robust.score's p_min_tol_w (the least horn power that keeps the
    target for any common level error within +-delta_db); where no setting has one (margin < 2 delta), the largest
    margin. Key (1, -p_min_tol) or (0, margin); info: the robust.score dict."""
    frac, lo, hi = _band(spec)

    def obj(ad, case, field):
        if field is None:
            return None
        sc = _robust.score(_dens(ad, case, field), lo, hi, frac, delta_db)
        p = sc["p_min_tol_w"]
        return ((1, -p) if math.isfinite(p) else (0, sc["margin_db"])), sc
    return obj


SEARCH_MODES = ("refine", "dense", "global")
OBJECTIVES = dict(rank=rank, least_power=least_power, cost=cost, robust=robust, robust_power=robust_power)
ROBUST_OBJECTIVES = ("robust", "robust_power")
# pattern-search steps for adapters that declare none (the axisymmetric types): the robust optimum there is a ~1 mm
# spike (report/TRADE_ROBUST.md); half and a fifth of the 2 mm grid, dense's own fallback
AXIAL_STEPS_M = (1e-3, 4e-4)


# ---------------------------------------------------------------------------------------------------------------
# Searches
# ---------------------------------------------------------------------------------------------------------------
def neighbours(n):
    """Unit moves of the pattern search for n axes, in search order: +-each axis, then every axis pair with signs
    (+,+), (+,-), (-,+), (-,-). For n = 2 this is exactly the OG order (offset_gregorian.py:766):
    (1,0), (-1,0), (0,1), (0,-1), (1,1), (1,-1), (-1,1), (-1,-1). Pairs only (not all 3^n - 1) keeps it O(n^2)."""
    out = []
    for i in range(n):
        for sg in (1, -1):
            out.append(tuple(sg if a == i else 0 for a in range(n)))
    for i, j in itertools.combinations(range(n), 2):
        for si, sj in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
            out.append(tuple(si if a == i else sj if a == j else 0 for a in range(n)))
    return out


class _Frame:
    """The search coordinates u of an adapter and a scorer on them, shared by refine and dense.

    u lives in ad.search_axes (bounds) and maps to a setting by ad.u_to_setting; both default to the settings
    themselves (core.Adapter), so for most adapters u IS the setting. u is rounded with `key` so the step lattice
    stays exact; the score cache `scored` is keyed by the rounded SETTING, so core.evaluate's pre-scored seeds are hits.
    The start setting maps back to key(start) exactly (a rotated frame would otherwise round it to a point up to 10 um
    away and score that instead), which keeps "never worse than start"."""

    def __init__(self, ad, case, objective, scored, field, key, start):
        self.ad, self.case, self.objective, self.scored, self.field, self.key = ad, case, objective, scored, field, key
        self.bounds = [(a[-2], a[-1]) for a in (ad.search_axes or ad.axes)]    # axes: (name, row_key, lo, hi)
        self.s0 = key(start)
        self.u0 = key(ad.setting_to_u(self.s0))

    def setting(self, u):
        """Rounded setting (the cache key and what ad.field sees) at rounded search coordinates u."""
        return self.s0 if u == self.u0 else self.key(self.ad.u_to_setting(u))

    def score(self, u):
        s = self.setting(u)
        if s not in self.scored:
            self.scored[s] = self.objective(self.ad, self.case, self.field(s))
        return self.scored[s]

    def inside(self, u):
        return all(lo - 1e-12 <= x <= hi + 1e-12 for x, (lo, hi) in zip(u, self.bounds))


def _better(a, b):
    """a strictly better than b (None = infeasible, never better; anything feasible beats an infeasible b)."""
    return a is not None and (b is None or a[0] > b[0])


def _pattern(fr, best, steps, max_iter):
    """The pattern search of refine() in search coordinates: returns the best u from u = best."""
    fr.score(best)
    moves = neighbours(len(best))
    for step in steps:
        for _ in range(max_iter):
            moved = False
            for d in moves:
                kk = fr.key(tuple(b + m * step for b, m in zip(best, d)))
                if not fr.inside(kk):
                    continue
                if _better(fr.score(kk), fr.score(best)):
                    best, moved = kk, True
            if not moved:
                break
    return best


def refine(ad, case, start, scored, objective, steps=None, key=round_key, max_iter=10, field=None):
    """First-improvement pattern search from `start`, generalised from offset_gregorian.evaluate (og.py:762-772).

    For each step (largest first; default ad.steps()), up to max_iter sweeps over neighbours(n axes); a neighbour that
    scores STRICTLY better becomes `best` at once (inside the sweep, as in the OG loop); a sweep with no move ends that
    step. The steps are taken in the adapter's search coordinates (ad.search_axes; by default the settings).
    Neighbours outside the search bounds are skipped (not clamped, so the lattice is kept).

    scored   : dict key(setting) -> objective result, a cache filled in place (pass core's pre-scored seeds when the
               objective is rank; it must hold scores of THIS objective only)
    objective: callable (ad, case, field) -> (key, info) or None (see the module docstring)
    field    : callable setting -> field (default ad.field; make_search passes a bounded cache)
    Returns the best setting; never worse than `start` (start is scored first if missing).
    """
    fr = _Frame(ad, case, objective, scored, field or ad.field, key, start)
    steps = ad.steps() if steps is None else steps
    return fr.setting(_pattern(fr, fr.u0, steps, max_iter))


def dense(ad, case, objective, start=None, scored=None, n=None, steps=None, key=round_key, field=None):
    """Fine scan over the search bounds, then refine. Generalises validation/slant_dense_scan.py:49-61 (a 5 mm line
    scan along the walk-free axis, then a fine 2-D search about the best point).

    Each search axis in turn (ad.search_axes, by default the setting axes) is scanned over n evenly spaced points
    (default ad.dense_n) from lo to hi, the other axes held at the best point so far: for one axis the full line; for
    the OG/OC (along, across) the along line at the start's across, then the across line through the best along.
    Then the pattern search from the best point with `steps` (default ad.steps(); if that is empty, half and a fifth
    of the finest scan spacing). Ties keep the earlier point (strict >). start None: the centre of the bounds.
    Returns the best setting.
    shortcut: coordinate scans can miss a valley that is narrow in two axes at once; use a 2-D scan if one appears.
    (On the 35 m OC slant cases the along valley is a few cm wide and nearly flat across: the line scans suffice,
    REFACTOR_STATUS T6b.)
    """
    n = ad.dense_n if n is None else n
    if start is None:
        start = ad.u_to_setting([0.5 * (a[-2] + a[-1]) for a in (ad.search_axes or ad.axes)])
    fr = _Frame(ad, case, objective, {} if scored is None else scored, field or ad.field, key, start)
    best = fr.u0
    fr.score(best)
    hs = []
    for i, (lo, hi) in enumerate(fr.bounds):
        hs.append((hi - lo) / (n - 1))
        for x in np.linspace(lo, hi, n):
            kk = key(best[:i] + (float(x),) + best[i + 1:])
            if _better(fr.score(kk), fr.score(best)):
                best = kk
    if steps is None:
        steps = ad.steps() or [0.5 * min(hs), 0.2 * min(hs)]
    return fr.setting(_pattern(fr, best, steps, 10))


# ---------------------------------------------------------------------------------------------------------------
# Global search: a smooth surrogate of each objective, a low-discrepancy sample of the box, then a local polish
# ---------------------------------------------------------------------------------------------------------------
# Value of an infeasible point on the smooth scale (log10 W): above any real horn power (1 TW), so every feasible
# point beats it, plus how far the beam is from feasible (dB), so the polish has a slope to follow out of the region
# where the objective itself is flat (least_power_w = inf, rank (0, ...)).
SMOOTH_INFEASIBLE = 12.0
GLOBAL_N = 64           # Sobol points over the search box (a power of 2 keeps the sequence balanced)
GLOBAL_POLISH = 3       # local polishes, from the best distinct sample points
GLOBAL_MAXFEV = 60      # objective evaluations per polish
GLOBAL_FINALISTS = 8    # best points (smooth scale) re-scored with the true objective to pick the result
GLOBAL_SEED = 0         # Sobol scramble seed (a different seed samples different points: best-of-several-seeds runs)


def _short_db(v, frac, lo, hi, delta_db=0.0):
    """How far a beam is from holding frac of its cells in [lo, hi] with +-delta_db to spare (dB, 0 or less when it
    does): the narrowest window holding the target share minus the band width less 2 delta. inf if too few cells
    are lit. Continuous in the beam shape, unlike least_power_w (which jumps to inf)."""
    sp = _robust.spread_db(v, frac)[0]
    return sp - (_robust.band_db(lo, hi) - 2 * delta_db) if math.isfinite(sp) else math.inf


def _infeasible(short):
    return SMOOTH_INFEASIBLE + (min(short, 100.0) if math.isfinite(short) else 100.0)


def smooth_objective(rect, spec, objective="rank", delta_db=0.25, p_budget=None):
    """A continuous stand-in for an objective, for the global search: smooth(ad, case, field) -> float, SMALLER is
    better, or None for an infeasible field. It drives the sample ranking and the polish only; the result of
    global_search is always chosen by the true objective (see there), so the guard checks and limits in rank still
    decide.

        least power (rank under min_power, least_power, cost):  log10(least horn W) where the target is reachable,
                                              else SMOOTH_INFEASIBLE + the spread excess (dB, _short_db)
        robust_power:                         log10(p_min_tol_w), else SMOOTH_INFEASIBLE + (2 delta - margin) (dB)
        robust (margin):                      -margin_db; with p_budget, SMOOTH_INFEASIBLE + log10(p_op / budget)
                                              where the operating power exceeds the budget
        rank under the coverage objective:    -(in-band share at the power the rank uses)
    """
    frac, lo, hi = _band(spec)
    least = objective in ("least_power", "cost") or (objective == "rank" and rect.target is not None)

    def least_power_value(v):
        p = least_power_w(v, frac, lo, hi)
        return math.log10(p) if 0 < p < math.inf else _infeasible(_short_db(v, frac, lo, hi))

    def obj(ad, case, field):
        if field is None:
            return None
        if objective == "rank" and not least:
            return -float(field.score(rect, spec, case, ad.lossf)[1]["f_band"])
        v = _dens(ad, case, field)
        if least:
            return least_power_value(v)
        sc = _robust.score(v, lo, hi, frac, delta_db)
        if objective == "robust_power":
            p = sc["p_min_tol_w"]
            return math.log10(p) if 0 < p < math.inf else _infeasible(_short_db(v, frac, lo, hi, delta_db))
        if objective == "robust":
            p_op = sc["p_min_tol_w"] if math.isfinite(sc["p_min_tol_w"]) else sc["p_centre_w"]
            if p_budget is not None and not p_op <= p_budget:
                return SMOOTH_INFEASIBLE + (math.log10(p_op / p_budget) if 0 < p_op < math.inf else 100.0)
            return -sc["margin_db"] if math.isfinite(sc["margin_db"]) else _infeasible(math.inf)
        raise ValueError("no smooth form of objective %r for the global search" % (objective,))
    return obj


def _sobol(d, n, seed=0):
    """n points of a scrambled Sobol sequence in [0, 1]^d (fixed seed: the search is reproducible)."""
    from scipy.stats import qmc
    m = max(1, int(math.ceil(math.log2(max(2, n)))))
    return qmc.Sobol(d, scramble=True, seed=seed).random_base2(m)[:n]


def global_search(ad, case, objective, smooth, start=None, seeds=(), scored=None, n=None, polish=None, key=round_key,
                  field=None, xtol=None, maxfev=None, finalists=None, seed=None):
    """Global focus search: seeds + a Sobol sample of the box, polished locally on a smooth objective, the result
    picked by the true objective.

    1. Candidates: `start` (core's best coarse seed), `seeds` (e.g. the previous case's optimum and its 1/R
       continuation, see make_search) and n Sobol points (default GLOBAL_N), all in the adapter's search frame
       (ad.search_axes / u_to_setting, as dense). A 2-D low-discrepancy sample does not depend on the valley being
       aligned with an axis, which the line scans of dense do.
    2. Polish: bounded Nelder-Mead (scipy) on `smooth` from the best `polish` distinct candidates (default
       GLOBAL_POLISH; distinct = at least a sample spacing apart), in box-normalised coordinates, stopping at xtol (m;
       default the adapter's finest pattern step, or AXIAL_STEPS_M[-1]) or maxfev evaluations per polish.
    3. Result: the best by the TRUE objective (strictly better, start first, so never worse than start) among start
       and the `finalists` best points on the smooth scale (default GLOBAL_FINALISTS).

    objective : the true objective (module docstring); its scores go into `scored` (keyed by rounded setting)
    smooth    : smooth_objective(...) callable; smaller is better
    Returns the chosen setting.
    """
    from scipy.optimize import minimize
    seed = GLOBAL_SEED if seed is None else seed
    n = GLOBAL_N if n is None else n
    polish = GLOBAL_POLISH if polish is None else polish
    maxfev = GLOBAL_MAXFEV if maxfev is None else maxfev
    finalists = GLOBAL_FINALISTS if finalists is None else finalists
    field = field or ad.field
    if start is None:
        start = ad.u_to_setting([0.5 * (a[-2] + a[-1]) for a in (ad.search_axes or ad.axes)])
    fr = _Frame(ad, case, objective, {} if scored is None else scored, field, key, start)
    lo = np.array([b[0] for b in fr.bounds], float)
    width = np.array([b[1] - b[0] for b in fr.bounds], float)
    live = width > 0                                      # a zero-width axis (fixed focus) stays at its value
    d = len(lo)
    if not live.any():
        return fr.setting(fr.u0)
    if xtol is None:
        st = ad.steps()
        xtol = min(st) if st else AXIAL_STEPS_M[-1]
    vals = {}                                             # rounded u -> smooth value (inf: infeasible field)

    def to_u(z):
        return key(tuple(lo + np.where(live, np.clip(z, 0.0, 1.0), 0.0) * width))

    def to_z(u):
        return np.where(live, (np.asarray(u, float) - lo) / np.where(live, width, 1.0), 0.0)

    def sm(u):
        if u not in vals:
            v = smooth(ad, case, field(fr.setting(u)))
            vals[u] = math.inf if v is None else float(v)
        return vals[u]

    cands = [fr.u0]
    for s in seeds:
        u = key(ad.setting_to_u(key(s)))
        if fr.inside(u):
            cands.append(u)
    cands += [to_u(z) for z in _sobol(d, n, seed)]
    for u in cands:
        sm(u)

    # polish from the best distinct candidates
    spacing = (1.0 / max(2, n)) ** (1.0 / max(1, int(live.sum())))
    order = sorted(dict.fromkeys(cands), key=sm)
    starts = []
    for u in order:
        if len(starts) >= polish or not math.isfinite(vals[u]):
            break
        z = to_z(u)
        if all(np.max(np.abs(z - to_z(o))[live]) >= spacing for o in starts):
            starts.append(u)
    xatol = float(np.min(xtol / width[live]))
    for u in starts:
        z0 = to_z(u)
        simplex = [z0]
        for i in np.where(live)[0]:
            zi = z0.copy()
            zi[i] += spacing if z0[i] + spacing <= 1.0 else -spacing
            simplex.append(zi)
        simplex = np.array(simplex)[:, live]

        def fun(zl, z0=z0):
            z = z0.copy()
            z[live] = zl
            v = sm(to_u(z))
            return v if math.isfinite(v) else 1e300
        bnds = [(0.0, 1.0)] * int(live.sum())
        minimize(fun, z0[live], method="Nelder-Mead", bounds=bnds,
                 options=dict(initial_simplex=simplex, xatol=xatol, fatol=1e-5, maxfev=maxfev))

    # pick by the true objective among the start and the best few on the smooth scale
    best = fr.u0
    for u in sorted(vals, key=lambda k: vals[k])[:finalists]:
        if u != best and _better(fr.score(u), fr.score(best)):
            best = u
    return fr.setting(best)


def aimed_field(ad, rect, case, field):
    """field (setting -> field, e.g. a cache of ad.field) wrapped so that the field it returns has its rectenna set
    and, if planar, is aimed at the case's beam aim point: the state the density objectives need."""
    def aimed(s):
        f = field(s)
        if f is not None:
            if getattr(f, "rect", None) is None:
                f.rect = rect
            if hasattr(f, "cx"):
                f.cx, f.cy = ad.centre(case)
        return f
    return aimed


def best_of_two_starts(ad, case, objective, least_power_obj, go, field, start=None):
    """Search `objective` from `start` AND from the least-power optimum (found with `least_power_obj` from `start`)
    and keep the better result. go(obj, start_setting) -> setting runs one refine / dense search; field is the
    aimed field callable used to compare the two results. Used for the robust objectives, whose valley can be
    narrow in both axes at once (35 m OC at 15 km: along -0.49 m at across -0.02 m; line scans from the box centre
    miss it: 98 vs 71 kW source against a 10 mm 2-D grid)."""
    s_lp = go(least_power_obj, start)
    cands = [go(objective, start), go(objective, s_lp)]
    keys = [objective(ad, case, field(c)) for c in cands]
    return cands[1] if _better(keys[1], keys[0]) else cands[0]


def make_search(rect, spec, mode="refine", objective="rank", cache_size=1024, key=round_key, **kw):
    """A search hook for core.evaluate(search=...): hook(ad, case, best_setting, scored) -> setting.

    rect, spec : bound here because the hook signature does not carry them (objectives need them)
    mode       : "refine" (pattern search from core's best seed), "dense" (scan the bounds, then refine) or "global"
                 (global_search: core's best seed, the top coarse seeds and the previous cases' optima continued in
                 1/R, plus a Sobol sample, polished on smooth_objective)
    objective  : a name in OBJECTIVES (extra arguments, e.g. delta_db / p_budget for "robust", go in kw) or an
                 objective callable
    cache_size : fields kept in a bounded LRU cache keyed by rounded setting, shared by every case of one adapter
    kw         : passed on to refine/dense (steps, n, max_iter) or global_search (n, polish, maxfev, xtol,
                 finalists, seed), or to the objective factory

    With objective "rank" the hook continues in core's `scored` (its seeds are already ranked, as core.pattern_search
    does). Other objectives score in their own dict, and the rank score of the setting returned is put into core's
    `scored` so the core can build the row from it.
    """
    names = ("n", "polish", "maxfev", "xtol", "finalists", "seed") if mode == "global" else ("steps", "n", "max_iter")
    search_kw = {k: kw.pop(k) for k in names if k in kw}
    is_rank = objective == "rank"
    is_robust = objective in ROBUST_OBJECTIVES
    obj = OBJECTIVES[objective](rect, spec, **kw) if isinstance(objective, str) else objective
    smooth = (smooth_objective(rect, spec, objective, **kw) if mode == "global" and isinstance(objective, str)
              else None)
    if mode == "global" and smooth is None:
        raise ValueError("the global search needs a named objective (it builds the smooth form from the name)")
    by_rank = rank(rect, spec)
    lp = least_power(rect, spec)
    smooth_lp = smooth_objective(rect, spec, "least_power") if mode == "global" else None
    state = {}

    def robust_search(ad, case, best, fld):
        """A robust objective: its valley can be narrow in both axes at once (35 m OC, 15 km: along -0.49 m at
        across -0.02 m), so line scans from the core's best seed can miss it: best_of_two_starts. Adapters with no
        pattern-search steps (axisymmetric types) refine with AXIAL_STEPS_M."""
        kw2 = dict(search_kw)
        if "steps" not in kw2 and not ad.steps():
            kw2["steps"] = list(AXIAL_STEPS_M)
        go = ((lambda o, st: refine(ad, case, st, {}, o, field=aimed, key=key, **kw2)) if mode == "refine" else
              (lambda o, st: dense(ad, case, o, start=st, field=aimed, key=key, **kw2)))
        aimed = aimed_field(ad, rect, case, fld)
        return best_of_two_starts(ad, case, obj, lp, go, aimed, best)

    def global_seeds(ad, case, scored):
        """Extra starting points for the global search: the best few coarse seeds core already ranked, and the
        settings chosen for the cases before this one (same adapter), each also scaled by R_prev / R. The scaling
        is the paraxial focus law: the sub move that focuses at range R grows as about 1/R (the move to focus at R
        is proportional to the main-focus shift F^2 / (R - F), F << R; the unmoved sub focuses at infinity), so
        the previous optimum continued to this range lands near this one."""
        top = sorted((k for k, v in scored.items() if v is not None), key=lambda k: scored[k][0], reverse=True)[:3]
        out = list(top)
        for R0, s0 in state.get("chosen", [])[-2:]:
            out.append(tuple(s0))
            if R0 > 0 and getattr(case, "R", 0) > 0:
                out.append(tuple(x * R0 / case.R for x in s0))
        return out

    def hook(ad, case, best, scored):
        if state.get("ad") is not ad:            # a new adapter: a new field cache
            state.update(ad=ad, field=functools.lru_cache(maxsize=cache_size)(ad.field), chosen=[])
        fld = state["field"]
        mine = scored if is_rank else {}
        if mode not in SEARCH_MODES:
            raise ValueError("search mode must be one of %s, not %r" % (SEARCH_MODES, mode))
        if mode == "global":
            aimed = aimed_field(ad, rect, case, fld)
            seeds = global_seeds(ad, case, scored)
            if is_robust:
                # the robust valley can be narrow in both axes at once (35 m OC, 15 km: along -0.49 m), narrower than
                # the sample spacing; it sits next to the least-power optimum, which is broad and easy to find, so
                # that optimum seeds the robust search (best_of_two_starts' idea)
                s_lp = global_search(ad, case, lp, smooth_lp, start=best, seeds=seeds, field=aimed, key=key, **search_kw)
                # ... and a pattern search on the robust objective from there follows the narrow valley (the polish
                # of global_search starts from the best samples, which an infeasible seed is not)
                steps = ad.steps() or list(AXIAL_STEPS_M)
                seeds += [s_lp, refine(ad, case, s_lp, {}, obj, steps=steps, field=aimed, key=key)]
            s = global_search(ad, case, obj, smooth, start=best, seeds=seeds, scored=mine,
                              field=aimed, key=key, **search_kw)
            state["chosen"].append((getattr(case, "R", 0.0), s))
        elif is_robust:
            s = robust_search(ad, case, best, fld)
        elif mode == "refine":
            s = refine(ad, case, best, mine, obj, field=fld, key=key, **search_kw)
        else:
            s = dense(ad, case, obj, start=best, scored=mine, field=fld, key=key, **search_kw)
        if s not in scored:
            scored[s] = by_rank(ad, case, fld(s))
        return s
    hook.state = state                           # exposes the field cache (cache_info()) for tests and logs
    return hook


# ---------------------------------------------------------------------------------------------------------------
# Sweeper
# ---------------------------------------------------------------------------------------------------------------
def sweep(spec, D, choice, grid, workers=1, say=None):
    """Evaluate one design over the Cartesian product of `grid` with designer._run (parallel when workers > 1).

    grid : {name: [values]} - a name is a Spec field (str), "D" (dish diameter, m) or an int index into `choice`
           (e.g. {"s_hi": [35, 40], 2: [0.10, 0.12]}). Only (spec_dict, D, choice) crosses process boundaries.
    Returns [{"point": {name: value}, "result": designer._eval_job result (None if infeasible)}] in grid order.
    """
    from . import designer                       # lazy: designer imports this module
    from .spec import Spec
    names = list(grid)
    for k in names:
        if not (k == "D" or isinstance(k, int) or k in Spec.__dataclass_fields__):
            raise KeyError("sweep: %r is not a Spec field, 'D' or a choice index" % (k,))
    points = list(itertools.product(*grid.values()))
    jobs = []
    for pt in points:
        sd, d, ch = spec.to_dict(), D, None if choice is None else list(choice)
        for k, v in zip(names, pt):
            if k == "D":
                d = v
            elif isinstance(k, int):
                ch[k] = v
            else:
                sd[k] = v
        jobs.append((sd, d, None if ch is None else tuple(ch)))
    return [dict(point=dict(zip(names, pt)), result=r) for pt, r in zip(points, designer._run(jobs, workers, say))]
