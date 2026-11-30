"""Continuous horn optimisation for one dish: feed half-angle, edge taper and flare S as real numbers.

The design search (designer._search) picks the horn from the Spec lists (stage 1: half-angle x taper at S near 0.12;
stage 2: the other S values and the taper +-2 dB). With the default 4 dB taper steps the best grid point jumps as the
dish size changes, so power-vs-diameter trends jump too. This module optimises the three horn numbers continuously,
within the box the Spec lists span, on the same merit the design search uses (designer._merit: the least source power
that holds the coverage target at every case, else the worst coverage).

Method (the reflector-design workflow of report/OPTIMISER.md): a derivative-free optimiser on a smooth form of that
merit, in box-normalised coordinates [0, 1]^3:
    "cma"    CMA-ES (Hansen's `cma` package, optional): population of `popsize` evaluated in parallel on the worker pool;
             the usual choice for a multi-modal objective with a few continuous variables (Gregory, Bayraktar & Werner,
             IEEE TAP 59(4), 2011, found it needed fewer evaluations than PSO and GA on EM design problems).
    "nelder" bounded Nelder-Mead (scipy), sequential; the fallback when `cma` is not installed.
Each evaluation is a full design evaluation (designer._operate) with Spec.settings_search, so the horn is compared on
the powers the final design reaches (the coarse grid misses the 15-17 km valley; use "global" or "dense").

Warm start: optimise_dishes runs the dishes in order and starts each from the better of its own start horn and the
previous dish's optimum, so the horn moves smoothly with the dish size.

    optimise_horn(spec, D, start, ...)  -> dict(best=result, history=[results], evaluations=n)
    optimise_dishes(spec, dishes, start, ...) -> {D: dict(best=..., ...)}
A result is designer._eval_job's dict plus designer.power_need's keys, "horn" (theta0, taper, S) and "value" (the
smooth merit, smaller is better).
"""
import math
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from . import designer

INFEASIBLE = 12.0           # smooth merit of a design that misses the target: above any log10(W) ...
PENALTY_PER_PCT = 0.1       # ... plus this per percentage point of worst-case coverage shortfall
FAILED = INFEASIBLE + 20.0  # a horn that cannot be built (too large, no geometry) or no feasible design


def horn_box(spec):
    """Bounds (lo, hi) of (theta0 deg, taper dB, S) spanned by the Spec's horn lists."""
    th, tp, S = spec.horn_theta0_deg, spec.horn_tapers_db, spec.horn_S
    return np.array([min(th), min(tp), min(S)], float), np.array([max(th), max(tp), max(S)], float)


def smooth_merit(spec, r):
    """Smaller is better: log10(required source W) when the target holds at every case, else INFEASIBLE + the
    worst-case coverage shortfall (designer._merit's order, as one number); FAILED for an error or None."""
    if r is None or "error" in r:
        return FAILED
    if r["meets_target"]:
        return math.log10(max(r["required_source_W"], 1e-9))
    return INFEASIBLE + PENALTY_PER_PCT * max(0.0, spec.coverage_target_pct - r["worst_inband_pct"])


def choice_for(spec, D, horn, template=None):
    """The design choice of horn (theta0, taper, S) on dish D: the type's own horn_choices (e.g. the raised
    Cassegrain's best sub sizing for that horn); for the offset duals a template choice with a geometry trial
    (theta0, taper, S, k) keeps its trial k. None if the horn does not fit the size limits or has no geometry."""
    from . import designer
    space = designer._space(spec)
    h = tuple(round(float(x), 4) for x in horn)
    if template is not None and spec.antenna in ("offset_gregorian", "offset_cassegrain") and len(template) > 3:
        return h + tuple(template[3:]) if space.horn_fits(spec, h) else None
    ch = space.horn_choices(spec, D, [h])
    return tuple(ch[0]) if ch else None


def _job(args):
    """One design evaluation with the settings search (worker process): designer._operate on (D, choice)."""
    spec_dict, D, choice = args
    from .spec import Spec
    from . import em
    from .horn import use as horn_use
    spec = Spec(**spec_dict)
    em.set_frequency(spec.freq_hz)
    horn_use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)
    try:
        ev = designer._operate(spec, D, choice)[4]
    except (ValueError, ZeroDivisionError, RuntimeError) as exc:
        return dict(D=D, choice=choice, error=str(exc))
    r = dict(D=D, choice=choice, mean=ev["mean"], eta=ev["eta"], rows=ev["rows"])
    r.update(designer.power_need(spec, ev["rows"]))
    return r


class _Evaluator:
    """Evaluates horns on one dish (in parallel batches), with a cache keyed by the rounded choice."""

    def __init__(self, spec, D, template, workers, say):
        self.spec, self.D, self.template, self.say = spec, D, template, say
        self.lo, self.hi = horn_box(spec)
        self.cache, self.history = {}, []
        self.pool = ProcessPoolExecutor(max_workers=workers) if workers and workers > 1 else None

    def horn(self, z):
        return tuple(self.lo + np.clip(np.asarray(z, float), 0.0, 1.0) * (self.hi - self.lo))

    def z(self, horn):
        w = np.where(self.hi > self.lo, self.hi - self.lo, 1.0)
        return np.clip((np.asarray(horn, float) - self.lo) / w, 0.0, 1.0)

    def batch(self, zs):
        """Smooth merits of a list of normalised points (new choices evaluated in one parallel batch)."""
        horns = [self.horn(z) for z in zs]
        chs = [choice_for(self.spec, self.D, h, self.template) for h in horns]
        todo = list(dict.fromkeys(c for c in chs if c is not None and c not in self.cache))
        if todo:
            jobs = [(self.spec.to_dict(), self.D, c) for c in todo]
            res = list(self.pool.map(_job, jobs)) if self.pool else [_job(j) for j in jobs]
            for c, r in zip(todo, res):
                r["value"] = smooth_merit(self.spec, r)
                r["horn"] = self.spec_horn(c)
                self.cache[c] = r
                self.history.append(r)
        return [FAILED if c is None else self.cache[c]["value"] for c in chs]

    def spec_horn(self, choice):
        from . import designer
        return designer._space(self.spec).horn_of(choice)

    def best(self):
        ok = [r for r in self.history if "error" not in r]
        return min(ok, key=lambda r: r["value"]) if ok else None

    def close(self):
        if self.pool:
            self.pool.shutdown()


def optimise_horn(spec, D, start, method="auto", budget=40, popsize=8, sigma0=0.25, workers=1, template=None,
                  extra_starts=(), say=None, seed=1):
    """Optimise the horn (theta0, taper, S) on dish D from horn `start` (and any `extra_starts`, e.g. the previous
    dish's optimum: the better one becomes the starting point).

    method   : "cma", "nelder" or "auto" (cma if the package is installed, else nelder)
    budget   : design evaluations at most (cached repeats are free)
    popsize  : CMA-ES population (one parallel batch)
    sigma0   : CMA-ES initial step, as a fraction of the box; Nelder-Mead's initial simplex size
    template : a choice whose non-horn entries are kept (offset duals: the geometry trial)
    Returns dict(best=result, history=[results in evaluation order], evaluations=n, method=..., secs=...).
    """
    say = say or (lambda m: None)
    t0 = time.time()
    if method == "auto":
        try:
            import cma  # noqa: F401
            method = "cma"
        except ImportError:
            method = "nelder"
    ev = _Evaluator(spec, D, template, workers, say)
    try:
        starts = [ev.z(start)] + [ev.z(h) for h in extra_starts]
        vals = ev.batch(starts)
        z0 = starts[int(np.argmin(vals))]
        if method == "cma":
            import cma
            es = cma.CMAEvolutionStrategy(list(z0), sigma0, dict(bounds=[0.0, 1.0], popsize=popsize, seed=seed,
                                                                 verbose=-9, tolx=2e-3, tolfun=1e-4))
            while not es.stop() and len(ev.history) < budget:
                xs = es.ask()
                es.tell(xs, ev.batch(xs))
                b = ev.best()
                say("horn search D = %.4g m: %d evaluations, best %s" % (D, len(ev.history), _fmt(b)))
        elif method == "nelder":
            from scipy.optimize import minimize
            simplex = [z0] + [np.where(np.arange(3) == i, z0 + (sigma0 if z0[i] + sigma0 <= 1 else -sigma0), z0)
                              for i in range(3)]
            minimize(lambda z: ev.batch([z])[0], z0, method="Nelder-Mead", bounds=[(0.0, 1.0)] * 3,
                     options=dict(initial_simplex=np.array(simplex), maxfev=budget, xatol=2e-3, fatol=1e-4))
        else:
            raise ValueError("method must be 'cma', 'nelder' or 'auto', not %r" % (method,))
    finally:
        ev.close()
    return dict(best=ev.best(), history=ev.history, evaluations=len(ev.history), method=method,
                secs=round(time.time() - t0, 1))


def optimise_dishes(spec, dishes, start, warm=True, say=None, **kw):
    """optimise_horn on each dish in the given order; with warm, each dish also tries the previous dish's best horn
    as a start (so the optimum is continued smoothly across dish sizes). Returns {D: optimise_horn's dict}."""
    out, prev = {}, None
    for D in dishes:
        extra = [prev] if (warm and prev is not None) else []
        out[D] = optimise_horn(spec, D, start, extra_starts=extra, say=say, **kw)
        b = out[D]["best"]
        prev = b["horn"] if b else prev
    return out


def _fmt(r):
    if r is None:
        return "none"
    th, tp, S = r["horn"]
    p = ("%.1f kW" % (r["required_source_W"] / 1e3)) if r.get("meets_target") else (
        "misses target (worst %.1f %%)" % r.get("worst_inband_pct", 0.0))
    return "%.2f deg / %.2f dB / S %.3f: %s" % (th, tp, S, p)
