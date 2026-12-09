"""High-level entry point: Spec -> Design (HFSS inputs, operating table, performance)."""
import math, time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from types import ModuleType
from typing import Callable
from . import core
from . import em
from .geometries import cassegrain as cg, cassegrain_shaped as cs, gregorian as gr, offset as of, offset_cassegrain as oc, offset_fanbeam as fb, offset_gregorian as og
from .spec import Spec
from .tau import tau_check
from .nearfield import Rectenna
from . import schematic
from .search import make_search
from .horn import horn_geometry, feed, use as horn_use
from .geometries.common import cases_for, DEFAULT_HORN
from .geometries import (ring_focus as rf)

DEFAULT_DISHES = [0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.4, 1.6]


@dataclass(frozen=True)
class _AntennaImplementation:
    module: ModuleType
    builder: Callable[[Spec, float, object], object]
    search_space: type
    shared_offset_adapter: bool = False


_ANTENNA_IMPLEMENTATIONS = {
    "cassegrain": _AntennaImplementation(
        cg, lambda spec, D, choice: cg.make_raised(spec, D, *(choice or ("equal_blockage", 0.0))), cg.Adapter),
    "cassegrain_vertex": _AntennaImplementation(cg, lambda spec, D, choice: cg.make_vertex(spec, D, *choice), cg.Adapter),
    "ring_focus": _AntennaImplementation(rf, lambda spec, D, choice: rf.make(spec, D, choice), rf.RingAdapter),
    "offset": _AntennaImplementation(of, lambda spec, D, choice: of.make(spec, D, choice), of.Adapter),
    "offset_gregorian": _AntennaImplementation(og, lambda spec, D, choice: og.make(spec, D, choice), og.Adapter, True),
    "offset_cassegrain": _AntennaImplementation(oc, lambda spec, D, choice: oc.make(spec, D, choice), og.Adapter, True),
    "offset_fanbeam": _AntennaImplementation(fb, lambda spec, D, choice: fb.make(spec, D, choice), fb.Adapter),
    "cassegrain_shaped": _AntennaImplementation(cs, lambda spec, D, choice: cs.make(spec, D, choice), cs.Adapter),
    "gregorian": _AntennaImplementation(
        gr, lambda spec, D, choice: gr.make(spec, D, *(choice or ("equal_blockage",))), gr.Adapter),
}


def _build(spec, D, choice=None):
    implementation = _ANTENNA_IMPLEMENTATIONS.get(spec.antenna)
    if implementation is None:
        raise ValueError(spec.antenna)
    return implementation.builder(spec, D, choice)


def _module(spec):
    return _ANTENNA_IMPLEMENTATIONS[spec.antenna].module


# Objective of the "refine" / "dense" settings searches. Rectenna.rank is the designer's own ranking: under the
# min_power objective it is the least horn power that holds the coverage target (the quantity
# validation/slant_dense_scan.py minimised for designs/slant_scan/dense.json with least_power), and in addition it
# rejects settings that hold the cells in band only with a beam flank (the guard check) and respects p_horn_max, so
# the operating row's source_W is the power of the setting the search chose. Under the coverage objective
# least_power would ignore coverage, so rank is the only objective valid for both sizing objectives.
SEARCH_OBJECTIVE = "rank"


def _search_objective(spec):
    """(objective name, objective kwargs) of the settings search for Spec.settings_objective:
    rank -> SEARCH_OBJECTIVE; robust -> search.robust_power (least robust operating power, +-robust_delta_db);
    margin -> search.robust with p_budget = the horn power limit (most margin whose operating power fits power_w)."""
    if spec.settings_objective == "robust":
        return "robust_power", dict(delta_db=spec.robust_delta_db)
    if spec.settings_objective == "margin":
        return "robust", dict(delta_db=spec.robust_delta_db, p_budget=spec.p_horn_max)
    return SEARCH_OBJECTIVE, {}


def _hook(rect, spec):
    name, kw = _search_objective(spec)
    return make_search(rect, spec, spec.settings_search, name, **kw)


def build_adapter(spec, D, choice, keep_profiles=False):
    """Build design (D, choice) and its core.Adapter: (geo, fp, info, ad, rect, cases). The one place that picks the
    adapter of a type and the rectenna and cases (the offset duals bring their own, as ad.rect / ad.cases; the others
    use Rectenna.from_spec and cases_for). Does not set the frequency or horn model; the caller configures its context.
    keep_profiles is for the offset duals only. Raises RuntimeError if the choice is infeasible for D."""
    built = _build(spec, D, choice)
    if built is None:
        raise RuntimeError("design choice %s is not feasible for D = %.2f m" % (choice, D))
    geo, fp, info = built
    implementation = _ANTENNA_IMPLEMENTATIONS[spec.antenna]
    if implementation.shared_offset_adapter:       # one Adapter class for both (sigma on geo)
        ad = og.adapter(spec, geo, fp, info, keep_profiles=keep_profiles)
    else:
        ad = implementation.module.adapter(spec, geo, fp, info)
    if getattr(spec, "repoint_max_m", None) and ad.kind == "planar" and ad.axes:
        ad = core.Repointed(ad, spec.repoint_max_m)      # mount re-pointing as a search axis (search.global_search)
    rect = getattr(ad, "rect", None)
    rect = Rectenna.from_spec(spec) if rect is None else rect
    cases = getattr(ad, "cases", None)
    cases = cases_for(spec) if cases is None else cases
    return geo, fp, info, ad, rect, cases


def _operate(spec, D, choice, keep_profiles=False):
    """Build design (D, choice) and compute its operating table through its geometry adapter.

    Returns (geo, fp, info, ad, ev): the geometry, feed pattern and info from _build, the core.Adapter, and
    core.evaluate's dict (mean, rows, eta, extra, budget, ...). Raises RuntimeError if the choice is infeasible.

    This is each module's evaluate() wrapper spelled out once (same adapter arguments, rectenna, cases and refine
    flag), so with spec.settings_search == "coarse" the result is exactly the module's evaluate(). With "refine" or
    "dense" the per-case setting is then improved by search.make_search (pattern search, or a fine scan over the
    adapter's axis bounds then a pattern search) under SEARCH_OBJECTIVE. Limits of the adapters: "refine" changes
    only the offset duals (the other adapters have no pattern-search steps), and the offset / fan-beam adapters
    declare no axes, so they stay coarse under both modes. keep_profiles: the final design (beam cuts,
    maps; for the offset duals also the 2-D seed grid and, if chosen, the physical-optics sub diffraction)."""
    geo, fp, info, ad, rect, cases = build_adapter(spec, D, choice, keep_profiles)
    # no hook for "coarse", nor for adapters that declare no search axes (offset, fan beam: nothing to scan)
    hook = (_hook(rect, spec)
            if spec.settings_search != "coarse" and ad.axes else None)
    ev = core.evaluate(ad, spec, rect, cases, keep_profiles=keep_profiles, refine=getattr(ad, "refine", False),
                       search=hook)
    return geo, fp, info, ad, ev


# --- design search ------------------------------------------------------------------------------------------
def _space(spec):
    """The type's core.Adapter subclass: its class-level choice space (core.Adapter.choice_space and the methods
    after it) drives the design search before any geometry is built."""
    return _ANTENNA_IMPLEMENTATIONS[spec.antenna].search_space


def horn_stage1(spec, D):
    """Stage-1 choices of the horn search for dish D (kept for tests and scripts: core.Adapter.stage1)."""
    return _space(spec).stage1(spec, D, [], None)


def horn_of(spec, choice):
    """(theta0, taper, S) of a module choice (the fan beam: (psi_e, taper, aspect, astig))."""
    return _space(spec).horn_of(choice)


def _eval_job(args):
    spec_dict, D, choice = args
    spec = Spec(**spec_dict)
    em.set_frequency(spec.freq_hz)
    horn_use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)
    try:
        built = _build(spec, D, choice)
        if built is None:
            return None
        geo, fp, info = built
        ev = _module(spec).evaluate(spec, geo, fp, info)
    except (ValueError, ZeroDivisionError, RuntimeError) as exc:     # infeasible geometry for this D
        return dict(D=D, choice=choice, error=str(exc))
    return dict(D=D, choice=choice, mean=ev["mean"], eta=ev["eta"], rows=ev["rows"])


def _run(jobs, workers, say=None):
    """Evaluate the jobs (in parallel with workers > 1), logging 'evaluated k/N candidates' about every 10 %."""
    n, out = len(jobs), []
    step = max(1, n // 10)
    it = None
    if workers and workers > 1:
        ex = ProcessPoolExecutor(max_workers=workers)
        it = ex.map(_eval_job, jobs)
    else:
        ex = None
        it = (_eval_job(j) for j in jobs)
    try:
        for k, r in enumerate(it, 1):
            out.append(r)
            if say and (k % step == 0 or k == n) and n > 1:
                say("evaluated %d/%d candidates" % (k, n))
    finally:
        if ex is not None:
            ex.shutdown()
    return out


def _logger(verbose, log):
    def say(msg):
        if log:
            log(msg)
        if verbose:
            print("[beamdesign] " + msg)
    return say


def _search(spec, dishes, say):
    """The design search, one loop for every type: run the stages of the type's choice space
    (core.Adapter.choice_space) in order over the candidate dishes and return every result (dicts from _eval_job;
    infeasible ones carry an "error" key) in evaluation order.

    Each stage proposes, per dish, the choices to evaluate next from the feasible results so far on that dish
    (ranked by _merit). Stage 1 runs on every dish; a later stage runs only on dishes with a feasible result and
    drops the choices already evaluated on that dish (feasible or not). Duplicates within one stage are kept (the
    horn table lists them, as before). One stage's candidates over all dishes are evaluated in one batch (_run,
    parallel with spec.workers), so the result order - which decides ties - is stage by stage, dish by dish."""
    stages = _space(spec).choice_space(spec)
    merit = lambda r: _merit(spec, r)
    allres = []
    for k, stage in enumerate(stages, 1):
        ok = [r for r in allres if "error" not in r]
        for r in ok:
            r.update(power_need(spec, r["rows"]))
        jobs = []
        for D in dishes:
            tried = [r for r in ok if r["D"] == D]
            if k > 1 and not tried:
                continue
            seen = {tuple(r["choice"]) for r in allres if r["D"] == D and r["choice"] is not None}
            jobs += [(spec.to_dict(), D, ch) for ch in stage(spec, D, tried, merit)
                     if k == 1 or tuple(ch) not in seen]
        if k == 1:
            say("%s @ %.4g GHz, %.0f W, %d case(s): evaluating %d candidate(s)%s..."
                % (spec.antenna, spec.freq_hz / 1e9, spec.power_w, len(spec.cases()), len(jobs),
                   " (horn search, stage 1)" if len(stages) > 1 else ""))
        elif jobs:
            say("horn search, stage %d: %d candidate(s)..." % (k, len(jobs)))
        else:
            continue
        allres += [r for r in _run(jobs, spec.workers, say) if r]
    return allres


def _rescore_finalists(spec, per_dish, say):
    """Re-score the finalists (each dish's best candidate) with the finer settings search, so the dish choice compares
    powers the final design can actually reach (e.g. a 35 m dual whose coarse sub-move line missed the narrow 15 km
    valley). Only the finalists: the search costs several times a coarse evaluation, and every candidate would
    multiply the whole horn search by that. The entries are updated in place, so the sizing table and horn_table
    show the re-scored values."""
    say("settings search '%s' on %d finalist(s)..." % (spec.settings_search, len(per_dish)))
    for r in per_dish.values():
        ev = _operate(spec, r["D"], r["choice"])[4]
        r.update(mean=ev["mean"], eta=ev["eta"], rows=ev["rows"])
        r.update(power_need(spec, r["rows"]))


def _optimise_horns(spec, per_dish, merit, say):
    """Continuous horn optimisation (horn_opt.optimise_dishes) on each dish's finalist, dishes in increasing size so
    each starts from the previous dish's optimum as well as its own grid horn. A dish's entry is replaced when the
    optimised horn has the better merit (its rows come from the same settings search as the re-scored finalist)."""
    from . import horn_opt
    space = _space(spec)
    prev = None
    for D in sorted(per_dish):
        r0 = per_dish[D]
        start = space.horn_of(r0["choice"])
        if start is None:
            continue
        say("horn optimiser (%s) on D = %.4g m from %s..." % (spec.horn_optimiser, D, list(start)))
        out = horn_opt.optimise_horn(spec, D, start, method=spec.horn_optimiser, budget=spec.horn_opt_budget,
                                     workers=spec.workers, template=r0["choice"],
                                     extra_starts=[prev] if prev else (), say=say)
        b = out["best"]
        if b is not None and merit(b) > merit(r0):
            say("  D = %.4g m: optimised horn %s beats the grid horn (%d evaluations, %.0f s)"
                % (D, [round(x, 3) for x in b["horn"]], out["evaluations"], out["secs"]))
            per_dish[D] = b
        prev = space.horn_of(per_dish[D]["choice"])


def _choose_dish(spec, per_dish, say):
    """The chosen dish's result and a note (None, or why the power target could not be met). min_power: the dish of
    least source power among those meeting the target (the smallest within power_tolerance_pct of the best);
    otherwise (or if none meets it) the smallest dish within coverage_tolerance_pct of the best mean coverage."""
    min_power = spec.sizing_objective == "min_power"
    best_mean = max(r["mean"] for r in per_dish.values())
    feasible = [r for r in per_dish.values() if r["meets_target"]]
    if min_power and feasible:
        p_best = min(r["required_source_W"] for r in feasible)
        chosen = min((r for r in feasible if r["required_source_W"] <= p_best * (1 + spec.power_tolerance_pct / 100)),
                     key=lambda r: r["D"])
        say("sizing done; least source power %.4g W for >= %.0f%% in band at every range; chose D = %.2f m (%.4g W)"
            % (p_best, spec.coverage_target_pct, chosen["D"], chosen["required_source_W"]))
        return chosen, None
    note = None
    if min_power:
        note = ("no candidate dish keeps every range at %.0f%% in band%s; chose by best mean coverage instead"
                % (spec.coverage_target_pct, "" if spec.power_w >= 1e8 else " within the %.4g W power limit" % spec.power_w))
        say("note: " + note)
    chosen = min((r for r in per_dish.values() if r["mean"] >= best_mean - spec.coverage_tolerance_pct),
                 key=lambda r: r["D"])
    say("sizing done; best mean in band %.1f%%, chose D = %.2f m; final evaluation with maps..." % (best_mean, chosen["D"]))
    return chosen, note


def _sizing_table(spec, space, per_dish, floors):
    """The sizing table of design.json: one entry per candidate dish (its best candidate), by dish diameter."""
    def tau_floor(r):                    # the tau floor of the candidate's aperture (the fan beam: D x D/aspect)
        A = space.aperture_area(spec, r["D"], r["choice"])
        return (floors[r["D"]] if A is None else tau_check(spec, r["D"], A_t=A))["floor_source_W"]
    return [dict(D=r["D"], mean_inband_pct=round(r["mean"], 1), efficiency_pct=round(100 * r["eta"], 1),
                 worst_inband_pct=r["worst_inband_pct"], required_source_W=r["required_source_W"],
                 meets_target=r["meets_target"], horn=space.horn_of(r["choice"]), tau_floor_source_W=tau_floor(r))
            for r in sorted(per_dish.values(), key=lambda r: r["D"])]


def design(spec: Spec, verbose=True, log=None):
    """Size and design the antenna; returns a dict with everything HFSS needs.
    `log(msg)` receives progress messages (used by the GUI)."""
    say = _logger(verbose, log)
    spec.validate()
    em.set_frequency(spec.freq_hz)
    horn_use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)
    t0 = time.time()
    dishes = [spec.dish_diameter_m] if spec.dish_diameter_m else (spec.dish_candidates_m or DEFAULT_DISHES)
    space = _space(spec)
    search = spec.horn_search and not space.joint_horn(spec)     # the vertex Cassegrain searches its horn jointly
    floors = {D: tau_check(spec, D) for D in dishes}
    best_floor = min(floors.values(), key=lambda t: t["floor_source_W"])
    say("tau ceiling: the least source power any of the candidate dishes could use is %.4g W (D = %.4g m, worst case %s)"
        % (best_floor["floor_source_W"], best_floor["dish_diameter_m"], best_floor["worst_case"]))
    if spec.power_w < best_floor["floor_source_W"]:
        say("note: the power limit %.4g W is below that floor: no candidate dish can reach the %.0f%% target at every case"
            % (spec.power_w, spec.coverage_target_pct))
    allres = _search(spec, dishes, say)
    results = [r for r in allres if "error" not in r]
    for r in allres:
        if "error" in r:
            say("  D = %.2f m%s skipped (infeasible: %s)" % (r["D"], (", candidate %s" % (list(r["choice"]),)) if r.get("choice") else "", r["error"]))
    if not results:
        raise RuntimeError("no feasible design found; try other dish sizes or relax the horn-length limit")
    for r in results:
        r.update(power_need(spec, r["rows"]))
    merit = lambda r: _merit(spec, r)
    per_dish = {}
    for r in results:
        if r["D"] not in per_dish or merit(r) > merit(per_dish[r["D"]]):
            per_dish[r["D"]] = r
    if spec.settings_search != "coarse":
        _rescore_finalists(spec, per_dish, say)
    if spec.horn_optimiser and search:
        _optimise_horns(spec, per_dish, merit, say)
    chosen, note = _choose_dish(spec, per_dish, say)
    sizing = _sizing_table(spec, space, per_dish, floors)
    out = finalise(spec, chosen["D"], chosen["choice"], sizing, t0)
    if search or space.joint_horn(spec):     # the search table: every candidate evaluated on the chosen dish
        mine = [r for r in results if r["D"] == chosen["D"]]
        rows = space.search_rows or (lambda res, ch, m: horn_table(spec, res, ch))
        out[space.search_table_key] = rows(mine, chosen["choice"], merit)
    if note:
        out["warnings"].insert(0, note)
    say("chose D = %.2f m: mean in-band %.1f%%, efficiency %.1f%% (%.0f s)"
        % (chosen["D"], out["performance"]["mean_inband_pct"], out["performance"]["aperture_efficiency_pct"],
           time.time() - t0))
    return out


def _merit(spec, r):
    """Larger is better: coverage objective -> mean in-band share; min_power -> designs that meet the target by least
    power, then the ones that miss it by worst-case coverage, mean coverage and only then power (so a horn that
    misses the target is never preferred just because its poor coverage needs little power)."""
    if spec.sizing_objective == "min_power":
        if spec.coverage_shortfall_penalty_pct is not None:     # soft target, as in Rectenna.rank
            short = max(0.0, spec.coverage_target_pct - r["worst_inband_pct"])
            return (1, -r["required_source_W"] * (1 + spec.coverage_shortfall_penalty_pct / 100 * short), 0.0, 0.0)
        if r["meets_target"]:
            return (1, -r["required_source_W"], 0.0, 0.0)
        return (0, r["worst_inband_pct"], r["mean"], -r["required_source_W"])
    return (r["mean"],)


def _horn_mm_check(fp, hg):
    """Mode-matching verification of the chosen BOR horn (horn.mm_check); None for non-BOR feeds or legacy physics."""
    from . import horn as _h
    if _h.legacy() or not isinstance(fp, _h.FeedPattern) or hg.get("kind") not in ("conical", "dual_mode"):
        return None
    return _h.mm_check(fp, hg)


def horn_table(spec, results, chosen):
    """Every horn evaluated on the chosen dish, best first."""
    space = _space(spec)
    rows = []
    for r in sorted(results, key=lambda r: _merit(spec, r), reverse=True):
        th, tp, S = space.horn_of(r["choice"]) or DEFAULT_HORN
        hg = horn_geometry(feed(th, tp, S), mm_step=False)
        extra = space.choice_columns(spec, r["D"], r["choice"])      # e.g. the OG geometry trial
        rows.append(dict(extra, theta0_deg=th, taper_dB=tp, S=S, aperture_diameter_mm=round(2e3 * hg["aperture_radius"], 1),
                         flare_length_mm=round(1e3 * hg["flare_length"], 1), horn_gain_dBic=round(hg["gain_dbic"], 2),
                         mean_inband_pct=round(r["mean"], 1), worst_inband_pct=r["worst_inband_pct"],
                         required_source_W=r["required_source_W"], efficiency_pct=round(100 * r["eta"], 1),
                         chosen=list(r["choice"]) == list(chosen)))
    return rows


def power_need(spec, rows):
    """Source power the amplifier must deliver for these operating rows (the largest per-range setting),
    the worst in-band share, and whether every range reaches the min_power coverage target."""
    worst = min(r["inband_pct"] for r in rows)
    return dict(required_source_W=max(r["source_W"] for r in rows), worst_inband_pct=worst,
                meets_target=worst >= spec.coverage_target_pct - 0.05)


def finalise(spec, D, choice, sizing=None, t0=None):
    """Detailed evaluation of one geometry (dish D, design choice) with maps and HFSS description."""
    t0 = t0 or time.time()
    em.set_frequency(spec.freq_hz)
    horn_use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)
    mod = _module(spec)
    from .geometries.common import MP_ALIAS
    MP_ALIAS.clear()
    geo, fp, info, ad, ev = _operate(spec, D, choice, keep_profiles=True)
    rect = Rectenna.from_spec(spec)
    D_long = ad.D                    # the aperture's largest extent (fan beam: the long side), as the guard points use
    D_vert = (getattr(geo, "Dx", geo.D) if spec.vertical_axis == "x" else getattr(geo, "Dy", geo.D))
    desc = mod.describe(spec, geo, fp, info, ev)
    lam = em.cfg.lam
    nf = desc.get("nf") or dict(x0=0.0, zap=0.0, y_per_m=0.0, note="")
    _add_power_columns(spec, ev["rows"], nf)
    tc = tau_check(spec, D, A_t=getattr(geo, "area", None))
    for r, t in zip(ev["rows"], tc["rows"]):         # same case order
        r.update(tau=t["tau"], eta_max_pct=t["eta_max_pct"], tau_floor_source_W=t["floor_source_W"])
    need = power_need(spec, ev["rows"])
    tc["design_required_source_W"] = need["required_source_W"]
    tc["design_over_floor"] = round(need["required_source_W"] / tc["floor_source_W"], 3) if tc["floor_source_W"] > 0 else None
    gain_dbic = 10 * math.log10(ev["eta"] * (math.pi * geo.D / lam) ** 2)
    back = front_to_back(gain_dbic, info.get("taper", 18.0), info.get("theta0", 32.0), desc["horn"]["gain_dbic"],
                         need["required_source_W"] * 10 ** (-spec.line_loss_db / 10), ad.psi_main_deg(),
                         ad.back_spill_dbi(), D_long)
    mp_warn = multipath_warnings(spec, D_vert) if spec.multipath else []
    if MP_ALIAS:
        mp_warn.append("ground reflection: at %s the aperture grid was too coarse for the reflected-wave direction "
                       "(aliasing risk); the result there is indicative" % ", ".join("%g m" % r for r, _ in sorted(MP_ALIAS)))
        MP_ALIAS.clear()
    tau_warn = []
    if spec.power_w < tc["floor_source_W"]:
        tau_warn.append("source power %.4g W is below the tau ceiling floor %.4g W for D = %.4g m (worst case %s): no "
                        "antenna of this size can hold %.0f%% of the rectenna in band there"
                        % (spec.power_w, tc["floor_source_W"], D, tc["worst_case"], spec.coverage_target_pct))
    out = dict(
        spec=spec.to_dict(),
        choice=list(choice) if choice is not None else None,
        frequency_GHz=spec.freq_hz / 1e9, wavelength_mm=round(1e3 * lam, 4),
        dish_diameter_m=D,
        rectenna=rect.describe(),
        sizing=sizing or [dict(D=D, mean_inband_pct=round(ev["mean"], 1), efficiency_pct=round(100 * ev["eta"], 1),
                               tau_floor_source_W=tc["floor_source_W"], **need)],
        performance=dict(mean_inband_pct=round(ev["mean"], 1), aperture_efficiency_pct=round(100 * ev["eta"], 1),
                         gain_dBic=round(gain_dbic, 2),
                         extra_antenna_loss_dB=round(ev["extra"], 3),
                         subreflector_diffraction_dB=round(ev.get("diff", 0.0), 3),
                         line_loss_dB=spec.line_loss_db, horn_power_max_W=round(spec.p_horn_max, 1),
                         sizing_objective=spec.sizing_objective,
                         coverage_target_pct=spec.coverage_target_pct if spec.sizing_objective == "min_power" else None,
                         tau_floor_source_W=tc["floor_source_W"], **need),
        loss_budget=ev.get("budget"),
        warnings=tau_warn + mp_warn + fresnel_warnings(spec, D_long, spec.distances_m, rect) + _diffraction_warnings(ev),
        back_radiation=back,
        tau_check=tc,
        operating=ev["rows"],
        hfss=dict(variables=desc["variables"] + _dual_mode_vars(desc["horn"]), curves=desc["curves"],  # noqa
                  horn_build=_merge_horn_build(desc["horn_build"], desc["horn"]),
                  polarisation=desc["polarisation"]),
        geometry=desc["geometry"], toolkit=desc["toolkit"], toolkit_checks=desc.get("toolkit_checks"),
        granet=desc.get("granet"), po_check=desc.get("po_check"),
        near_field_setup=_near_field_setup(nf, rect, lam),
        profiles=desc.get("profiles"),
        horn=(dict(desc["horn"]) if desc["horn"].get("kind") == "elliptical_feed"
              else _horn_table(desc["horn"], desc["horn_mouth_height"])),
        schematic=schematic.build(spec.antenna, geo, fp, info),
        horn_fullwave_check=_horn_mm_check(fp, desc["horn"]),
        elapsed_s=round(time.time() - t0, 1),
    )
    if spec.settings_search != "coarse":          # additive key: "coarse" design.json files keep today's key set
        out["settings_search"] = _search_note(spec)
    if spec.settings_objective != "rank":
        bad = [r for r in ev["rows"] if not r.get("robust_ok")]
        if bad:
            out["warnings"].insert(0, "robust settings: %d of %d case(s) cannot hold the target for +-%g dB within the "
                                      "power limit (robust_ok = no): %s" % (len(bad), len(ev["rows"]),
                                      spec.robust_delta_db, ", ".join(_case_name(r) for r in bad[:6])
                                      + (" ..." if len(bad) > 6 else "")))
    return out


def _add_power_columns(spec, rows, nf):
    """The HFSS near-field plane position (nf_*_mm) and the power chain (horn_W, beam collection, end to end) of each
    operating row, in place."""
    for r in rows:
        r["nf_x_mm"] = round(1e3 * nf["x0"], 2)
        r["nf_y_mm"] = round(1e3 * nf["y_per_m"] * r["range_m"], 2)
        r["nf_z_mm"] = round(1e3 * (nf["zap"] + r["range_m"]), 2)
        horn_w = r["source_W"] * 10 ** (-spec.line_loss_db / 10)
        r["horn_W"] = round(horn_w, 1)
        r["beam_collection_pct"] = round(100 * r["rectenna_W"] / horn_w, 2) if horn_w > 0 else 0.0
        r["end_to_end_pct"] = round(100 * r["rectenna_W"] / r["source_W"], 2) if r["source_W"] > 0 else 0.0


def _near_field_setup(nf, rect, lam):
    """The near-field plane block of design.json (HFSS set-up notes); lam: wavelength (m)."""
    return dict(plane_z_mm=round(1e3 * nf["zap"], 4), centre_note=nf["note"],
                plane_note="the aperture plane is the GO reference for the ranges; a subreflector may sit above it "
                           "(e.g. the raised Cassegrain sub), which is expected — the near-field rectangle is metres beyond",
                size_mm=round(1e3 * 2 * max(rect.width, rect.height, 1.0), 0), spacing_mm=round(1e3 * lam / 2, 1),
                density="S = mag(NearETotal)^2/(2*376.73) (plane-wave approximation) or the Poynting vector "
                        "1/2 Re(E x H*) . z; HFSS fields are peak values",
                port_power="each of the 2 port modes gets half the 'horn_W' power of the row")


def _case_name(r):
    """Short label of an operating row (range, or altitude / offset)."""
    if r.get("altitude_m") is not None:
        return "R %.1f km (h %.1f km)" % (r["range_m"] / 1e3, r["altitude_m"] / 1e3)
    return "%g m" % r["range_m"]


def _search_note(spec):
    """The settings_search block of design.json: how the per-case focus settings were found."""
    how = dict(refine="pattern search (search.refine) from the best coarse seed of each case",
               dense="fine scan along each search axis (the walk-free frame for offset duals) over its bounds (search.dense), then a pattern search",
               **{"global": "Sobol sample of the setting box, Nelder-Mead polish of the best points, best by the true objective (search.global_search)"})
    out = dict(mode=spec.settings_search, objective=SEARCH_OBJECTIVE, method=how[spec.settings_search],
               applies_to="the final design and, in design(), each dish's best candidate (the finalists); "
                          "the other search candidates keep the coarse settings")
    if spec.settings_objective != "rank":
        name, kw = _search_objective(spec)
        out.update(objective=name, settings_objective=spec.settings_objective, robust_delta_db=spec.robust_delta_db,
                   operating_power=ROBUST_NOTE[spec.settings_objective] % spec.robust_delta_db)
        if "p_budget" in kw:
            out["power_budget_source_W"] = spec.power_w
    return out


ROBUST_NOTE = dict(
    robust="robust operating power (robust.score p_min_tol_w): the least power at which one set of >= target cells "
           "stays in band for any common level error within +-%g dB; settings chosen to minimise it",
    margin="robust operating power (robust.score p_min_tol_w, +-%g dB); settings chosen for the largest margin whose "
           "operating power fits the power limit")


def infer_choice(d):
    """Design choice for a saved design.json (older files did not store it)."""
    if d.get("choice") is not None:
        return tuple(d["choice"])
    a = d["spec"]["antenna"]
    g = d.get("geometry", {})
    if a == "cassegrain":
        return (g.get("sub_sizing", "equal_blockage"), g.get("sub_rim_extension_lambda", 0.0))
    if a == "gregorian":
        return (g.get("sub_sizing", "equal_blockage"),)
    if a == "cassegrain_vertex":
        return (g["feed_half_angle_deg"], abs(g["feed_edge_taper_db"]), d["horn"]["quadratic_phase_S"],
                g.get("sub_rim_extension_lambda", 0.0))
    return None


def geometry_changes(old, new, tol_mm=0.5, tol_rel=1e-3):
    """Key dimensions that differ between a saved geometry dict and a rebuilt one."""
    out = []
    for k, v in old.items():
        w = new.get(k)
        if isinstance(v, dict) and "mm" in v and isinstance(w, dict) and "mm" in w:
            a, b = v["mm"], w["mm"]
            if isinstance(a, list) and isinstance(b, list):
                if len(a) == len(b) and max(abs(p - q) for p, q in zip(a, b)) > tol_mm:
                    out.append("%s %s -> %s mm" % (k, a, b))
            elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and abs(a - b) > tol_mm:
                out.append("%s %.2f -> %.2f mm" % (k, a, b))
        elif isinstance(v, (int, float)) and not isinstance(v, bool) and isinstance(w, (int, float)):
            if abs(v - w) > tol_rel * max(1.0, abs(v)):
                out.append("%s %s -> %s" % (k, round(v, 5), round(w, 5)))
    return out


def evaluate_existing(d, overrides=None, verbose=False, log=None):
    """Re-evaluate a saved design (same dish and design choice) with new operating
    inputs: rectenna shape/size, band, distances, power, line loss, struts ...
    The geometry is rebuilt with the current physics, so it can differ slightly
    from an old file."""
    say = _logger(verbose, log)
    sd = dict(d["spec"])
    sd.update(overrides or {})
    sd["dish_diameter_m"] = d["dish_diameter_m"]
    spec = Spec(**{k: v for k, v in sd.items() if k in Spec.__dataclass_fields__}).validate()
    say("re-evaluating %s, D = %.2f m at %s m..." % (spec.antenna, d["dish_diameter_m"], spec.distances_m))
    out = finalise(spec, d["dish_diameter_m"], infer_choice(d))
    changed = geometry_changes(d.get("geometry") or {}, out["geometry"])
    if changed:
        out["warnings"].insert(0, "geometry rebuilt with the current physics differs from the saved file: %s"
                               % "; ".join(changed))
        say("note: rebuilt geometry differs from the saved file (%d values)" % len(changed))
    say("done: mean in-band %.1f%% (%.0f s)" % (out["performance"]["mean_inband_pct"], out["elapsed_s"]))
    return out


def front_to_back(gain_dbic, taper_db, theta0_deg, horn_gain_dbic, p_horn, psi_main_deg=None, spill_gain_dbi=None, D=None):
    """Milligan Sec. 8-10, Eqs. 8-33/8-34: F/B = G + T + K - G_f (dB), K = 10 log(1 + 1/(4 f/D)^2), for a reflector
    with a truncated circular rim, i.e. a back-lobe gain G_f - T - K set by the rim illumination. Single reflectors
    use the feed cone theta0 (f/D = 1/(4 tan(theta0/2)), so K = -20 log cos(theta0/2)). For a dual reflector the rim
    diffraction comes from the MAIN rim seen from its focus (half-angle psi_main): the same edge density over a rim at
    psi_main instead of theta0 changes the back lobe by 20 log(sin(theta0/2) / sin(psi_main/2)). Offset reflectors
    also spill feed power past the lower rim within a few degrees of the back axis (spill_gain_dbi = feed gain in
    that direction); the larger of the two is used. Densities P_horn 10^(G_back/10) / (4 pi r^2) at the largest horn
    power the design uses, given only from r = D outwards (closer, the 1/r^2 law does not hold)."""
    K = -20 * math.log10(math.cos(math.radians(theta0_deg) / 2))
    gb_rim = horn_gain_dbic - abs(taper_db) - K
    if psi_main_deg:
        gb_rim += 20 * math.log10(math.sin(math.radians(theta0_deg) / 2) / math.sin(math.radians(psi_main_deg) / 2))
    gb = gb_rim if spill_gain_dbi is None else max(gb_rim, spill_gain_dbi)
    fb = gain_dbic - gb
    lin = p_horn * 10 ** (gb / 10) / (4 * math.pi)
    at = lambda r: lin / (r * r)
    dist = lambda S: math.sqrt(lin / S)
    D = D or 1.0
    pts = [("D (%.3g m)" % D, D), ("10 D (%.3g m)" % (10 * D), 10 * D)] + ([("100 m", 100.0)] if 100.0 > 10 * D else [])
    dens = {k: float("%.4g" % at(r)) for k, r in pts}
    near = lambda r: round(r, 3)
    return dict(front_to_back_dB=round(fb, 2), back_gain_dBi=round(gb, 2), rim_back_gain_dBi=round(gb_rim, 2),
                feed_spill_back_gain_dBi=None if spill_gain_dbi is None else round(spill_gain_dbi, 2), K_dB=round(K, 3),
                horn_power_W=round(p_horn, 1), back_density_W_m2=dens,
                distance_to_m={"10 W/m2": near(dist(10.0)), "1 W/m2": near(dist(1.0))},
                inside_near_zone={"10 W/m2": dist(10.0) < D, "1 W/m2": dist(1.0) < D}, near_zone_m=round(D, 3),
                note="Milligan Eqs. 8-33/8-34 estimate of the on-axis back lobe: rim diffraction from the main rim (for "
                     "offset reflectors, the direct feed spillover past the lower rim if that is larger); subreflector "
                     "spillover and the feed's own back radiation are not included, and closer than about D the 1/r^2 "
                     "law does not hold. Compare with the exposure limit that applies to you.")


def multipath_warnings(spec, D):
    """Ground reflection: the Milligan Sec. 1-18 breakpoint and the grazing angle / reflection at each range."""
    from .nearfield import reflection_coefficients
    lam = 2 * math.pi / em.cfg.k
    hT, hR = spec.tx_height_m, spec.rectenna_centre_height_m
    out = []
    if hT < D / 2:
        out.append("ground reflection: the antenna aperture centre (%.3g m) is below D/2 = %.3g m above the ground: "
                   "the dish would hit the ground" % (hT, D / 2))
    er, sg = spec.ground
    d_bp = 4 * hT * hR / lam
    for R in spec.distances_m:
        psi = math.atan2(hT + hR, R)
        rh, rv = reflection_coefficients(psi, er, sg)
        period = lam * R / (2 * hT)
        out.append("ground reflection at %.4g m: grazing angle %.2f deg, |rho_h| = %.2f, |rho_v| = %.2f (Eq. 1-64, %s ground "
                   "eps_r %.3g, sigma %.3g S/m); fringe period across the rectenna about %.3g m (point-source estimate "
                   "lambda R / 2 hT; a directive beam's fringes are somewhat wider); Milligan's breakpoint 4 hT hR / lambda "
                   "= %.0f m (a broad-beam rule: with a dish the ripple depends on how much of the beam reaches the specular "
                   "point - see the density map)" % (R, math.degrees(psi), abs(rh), abs(rv), spec.ground_type, er, sg,
                                                    period, d_bp))
        if (hT + hR) / R > 0.3:
            out.append("ground reflection at %.4g m: the reflected ray is steep ((hT + hR)/R = %.2f > 0.3), beyond the "
                       "Fresnel validity of the image term; treat the multipath result as indicative" % (R, (hT + hR) / R))
        pitch = rect_pitch(spec)
        if pitch > period / 4:
            out.append("ground reflection at %.4g m: the rectenna cells (%.3g m along the vertical) are coarse for fringes of "
                       "about %.3g m; the in-band share carries sampling error" % (R, pitch, period))
    return out


def rect_pitch(spec):
    r = Rectenna.from_spec(spec)
    return r.cw if spec.vertical_axis == "x" else r.ch


def _dual_mode_vars(hg):
    dm = hg.get("dual_mode") if hg.get("kind") != "elliptical_feed" else None
    if not dm:
        return []
    from .geometries.common import mm as _mm
    return [("r1", "%.4fmm" % _mm(dm["pre_step_radius"]), "dual-mode horn: radius before the step (sets the TM11 level)"),
            ("rs", "%.4fmm" % _mm(dm["step_radius"]), "dual-mode horn: step radius (TM11 generated at the step)"),
            ("Lp", "%.4fmm" % _mm(dm["phasing_length"]), "dual-mode horn: cylindrical phasing section length (radius rs)")]


def _merge_horn_build(build, hg):
    """Horn build steps: for a dual-mode horn the module's plain-cone steps are replaced by the dual-mode ones."""
    dm = _dual_mode_steps(hg)
    if not dm:
        return build
    out, done = [], False
    for line in build:
        if line.startswith("Cone:") or line.startswith("In FeedCS: cone"):
            if not done:
                out += dm
                done = True
            continue
        out.append(line)
    return out if done else build + dm


def _dual_mode_steps(hg):
    dm = hg.get("dual_mode") if hg.get("kind") != "elliptical_feed" else None
    if not dm:
        return []
    return ["DUAL-MODE (Potter) horn: input waveguide (radius aw) -> smooth taper to radius r1 "
            "-> abrupt step to radius rs "
            "-> cylinder of radius rs and length Lp -> cone from rs to ah over the remaining length; total from the step to "
            "the mouth = Lh. The step generates TM11; Lp phases it with TE11 at the aperture (target TM11/TE11 amplitude %.3f, "
            "%.1f%% of the power, chosen for minimum cross-polarisation). Tune rs and Lp in HFSS for equal E- and H-plane "
            "beamwidths (Milligan Sec. 7-9: the design is completed empirically)." % (dm["tm11_te11_amplitude"],
                                                                                    100 * dm["tm11_power_fraction"])]


def _diffraction_warnings(ev):
    dl = ev.get("diffraction")
    return [("subreflector diffraction: " + dl["note"])] if dl and dl.get("note") else []


def fresnel_warnings(spec, D, distances, rect=None):
    """Validity of the Fresnel (paraxial) form of Eq. 2-21 used for the near field:
    the neglected quartic phase k*L^4/(8R^3) must stay below pi/8, with L the
    largest aperture-to-rectenna lateral distance."""
    lam = 2 * math.pi / em.cfg.k
    rect = rect or Rectenna.from_spec(spec)
    L = D / 2 + rect.half_diag
    out = []
    for R in distances:
        err = em.cfg.k * L ** 4 / (8 * R ** 3)
        if err > math.pi / 8:
            out.append("R = %.2f m: Fresnel phase error %.2f rad > pi/8; the near-field model is not reliable "
                       "below R = %.2f m for this aperture (use the full Eq. 2-21 / HFSS)"
                       % (R, err, (em.cfg.k * L ** 4 / (math.pi)) ** (1 / 3)))
    rff = 2 * D ** 2 / lam
    inside = [R for R in distances if R < rff]
    if inside:
        out.append("%s inside the far-field distance 2D^2/lambda = %.1f m: the beam is focused in the radiating near "
                   "field there (expected; the Fresnel model covers both regions)"
                   % ("all ranges are" if len(inside) == len(distances) else "ranges %s m are" % inside, rff))
    return out


def _horn_table(hg, mouth):
    from .geometries.common import both
    wg = hg["waveguide"]
    t = dict(aperture_radius=both(hg["aperture_radius"]), flare_half_angle_deg=round(hg["flare_half_angle_deg"], 3),
             flare_length=both(hg["flare_length"]), waveguide_radius=both(hg["waveguide_radius"]),
             waveguide_length=both(hg["waveguide_length"]), wall_thickness=both(hg["wall"]),
             slant_radius=both(hg["slant_radius"]), phase_centre_behind_mouth=both(hg["phase_centre_behind_mouth"]),
             phase_centre_definition="practical phase centre, max PEL of Eq. 8-7 over the illuminated cone (Sec. 8-4)",
             phase_centre_lsq_fit=both(hg["phase_centre_lsq"]),
             phase_centre_E_plane=both(hg["phase_centre_E"]), phase_centre_H_plane=both(hg["phase_centre_H"]),
             quadratic_phase_S=hg["quadratic_phase_S"], directivity_dBic=round(hg["gain_dbic"], 2),
             cross_pol_loss_dB=round(hg["cross_pol_loss_db"], 3),
             waveguide_TE11_cutoff_GHz=round(wg["fc_te11_hz"] / 1e9, 4), waveguide_TM01_cutoff_GHz=round(wg["fc_tm01_hz"] / 1e9, 4),
             guided_wavelength=both(wg["lambda_g"]))
    if mouth is not None:
        t["mouth_height_above_main_vertex"] = mouth
    t["type"] = hg.get("kind", "conical")
    dm = hg.get("dual_mode")
    if dm:
        t.update(pre_step_radius=both(dm["pre_step_radius"]), step_radius=both(dm["step_radius"]),
                 phasing_section_length=both(dm["phasing_length"]),
                 flare_from_step=both(dm["flare_from_step_length"]), tm11_te11_amplitude=dm["tm11_te11_amplitude"],
                 tm11_power_fraction=dm["tm11_power_fraction"], dual_mode_note=dm["note"])
    return t
