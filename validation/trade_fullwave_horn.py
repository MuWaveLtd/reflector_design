"""Trade-study finalists with the full-wave (mode-matching) horn (task TSP3; report/TRADE_STUDY_PLAN.md §2 and §5:
"analytic in screening; full-wave for finalists"). Results: designs/trade_fullwave/<key>/ (gitignored).

For the top 2 screening points of validation/trade_study.py (designs/trade/summary.json of the TS4 run):

  horn    the dual-mode horn of the chosen design solved with horn_mm (horn.feed(model="mode_matching"): step radius
          and phasing length tuned by mode matching to the analytic TM11/TE11, then the whole horn solved,
          n_evan = 8), compared with the analytic aperture-field pattern: gain, taper at the edge angle theta0,
          phase centre, cross-pol, TM11 content, spill beyond theta0. A second solve adds the WC175 input guide
          (44.418 mm) and a linear 1-lambda up-taper to the pre-step radius r1 (horn.horn_profile starts at r1;
          the taper is TE11 -> TM11 coupling if r1 is above the TM11 cutoff). TM01 (the other mode WC175 passes at
          5.8 GHz) is an m = 0 mode: an axisymmetric horn fed by TE11 (m = 1) cannot couple to it (azimuthal
          orthogonality), so it is exactly 0 here; in hardware it comes only from asymmetry/misalignment.
  same    the analytic F2 setting of every case re-scored with the mode-matching feed (refine off): the change at
          an unchanged sub setting. Also re-scored with the analytic feed: a reproducibility (baseline) check of the
          TS4 matrix in this worktree.
  matrix  the full 140-case power matrix + refine with feed_model="mode_matching", trade.focusing, compared with the
          TS4 analytic screening (F2 / F1_feas / F0_feas worst kW, feasible count, 15-17 km worst).

The mode-matching feed is solved once in the main process and handed to the matrix workers through a pickle of
horn's feed cache (the pool initializer would otherwise redo the solve in every worker).

    python -m validation.trade_fullwave_horn horn [keys..]
    python -m validation.trade_fullwave_horn tune [keys..]          re-tune the step with the WC175 lead-in
    python -m validation.trade_fullwave_horn same [workers] [keys..]
    python -m validation.trade_fullwave_horn matrix [workers] [keys..]
    python -m validation.trade_fullwave_horn table
"""
import json
import math
import os
import pickle
import sys
import time

import numpy as np

from reflector_design.beamdesign import designer, em, horn, horn_mm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from reflector_design.beamdesign import trade                        # noqa: E402
from reflector_design.beamdesign.spec import Spec                                                 # noqa: E402
from reflector_design.validation._common import DESIGNS, env_dir                                  # noqa: E402

OUT = os.path.join(ROOT, "designs", "trade_fullwave")
# the TS4 screening results (read only); override with TRADE_DIR
TS4 = str(env_dir("TRADE_DIR", DESIGNS / "trade"))
KEYS = ("offset_gregorian_H2", "cassegrain_fd0.40_sub2.0m_H2")
D_M = 35.0
TAPER_LAM = 1.0                     # WC175 -> r1 linear up-taper length (wavelengths)
DIFF_FLAG = 0.01                    # flag changes above 1 %
MATRIX_FEED = "wc175"               # the full matrix uses the physical horn: WC175 lead-in, re-tuned


def _load(key):
    d = json.load(open(os.path.join(TS4, key, "design.json"), encoding="utf-8"))
    pt = json.load(open(os.path.join(TS4, key, "point.json"), encoding="utf-8"))
    return d["spec"], d["choice"], pt


def _spec(sd, model):
    sd = dict(sd, feed_model=model, freq_hz=5.8e9, line_loss_db=0.75)       # set explicitly (CLAUDE.md)
    return Spec(**{k: v for k, v in sd.items() if k in Spec.__dataclass_fields__}).validate()


def _folder(key):
    f = os.path.join(OUT, key)
    os.makedirs(f, exist_ok=True)
    return f


# ---------------------------------------------------------------------------------------------------------------
# horn comparison
# ---------------------------------------------------------------------------------------------------------------
def pattern_metrics(fp, theta0):
    """Metrics of a FeedPattern-like object at the edge angle theta0 (deg)."""
    th = np.asarray(fp.th)
    co, xp, E, H = (np.asarray(v) for v in (fp.co, fp.xp, fp.E, fp.H))
    db = lambda p: float(20 * np.log10(abs(np.interp(theta0, th, np.abs(p))) / abs(p[0])))
    cone = th <= theta0
    s = np.sin(np.radians(th))
    xpf = float(np.sum(np.abs(xp[cone]) ** 2 * s[cone]) / np.sum((np.abs(co[cone]) ** 2 + np.abs(xp[cone]) ** 2) * s[cone]))
    lam = em.cfg.lam
    return dict(gain_dbic=round(fp.gain_dbic(), 3), taper_co_db=round(db(co), 3), taper_E_db=round(db(E), 3),
                taper_H_db=round(db(H), 3), pc_mm=round(1e3 * fp.pc, 2), pc_lam=round(fp.pc / lam, 4),
                pel=round(fp.pel, 5) if fp.pel else None,
                xpol_peak_cone_db=round(float(20 * np.log10(np.abs(xp[cone]).max() / abs(co[0]))), 2),
                xpol_frac_cone=round(xpf, 6), spill_beyond_theta0=round(1 - fp.frac_within(theta0), 5),
                feed_efficiency_within=round(fp.frac_within(theta0), 5))


def _mode_info(res):
    m = res.modes
    p = np.abs(res.amp) ** 2 * np.real(m.y) * m.prop
    tot = p.sum()
    fr = {}
    for i in np.flatnonzero(m.prop):
        kind = "TE" if m.is_te[i] else "TM"
        n = 1 + int(np.sum((m.is_te == m.is_te[i]) & (m.chi < m.chi[i])))
        fr["%s1%d" % (kind, n)] = round(float(p[i] / tot), 5)
    z = res.tm11_te11()
    return dict(power_frac=fr, tm11_te11_cyl=[round(abs(z), 4), round(math.degrees(np.angle(z)), 2)],
                s11_db=round(20 * math.log10(abs(res.s11) + 1e-30), 2), refl_power=round(res.refl_power, 6),
                gain_ap_dbi=round(res.gain_dbi(), 3), tm01=0.0)


def horn_compare(key, say=print):
    sd, choice, _ = _load(key)
    spec = _spec(sd, "analytic")
    em.set_frequency(spec.freq_hz)
    horn.use(spec.horn_type, "analytic", spec.horn_input_radius_m)
    fp = designer._build(spec, D_M, tuple(choice))[1]                # the analytic feed of the chosen design
    th0 = fp.theta0_deg
    t0 = time.time()
    horn.use(spec.horn_type, "mode_matching", spec.horn_input_radius_m)
    mm = designer._build(_spec(sd, "mode_matching"), D_M, tuple(choice))[1]   # step tuning + full solve (cached)
    t_mm = time.time() - t0
    assert mm.source == "mode_matching" and mm.a == fp.a
    hg = horn.horn_geometry(fp)                                         # mm-tuned r1, Lp (cached)
    dm = hg["dual_mode"]
    prof = horn.horn_profile(hg)
    t1 = time.time()
    res = horn_mm.solve(prof, em.cfg.freq, n_evan=8)                    # identical to feed(): for the mode table
    t_solve = time.time() - t1
    # with the WC175 guide and the up-taper to r1 in front
    lam, rg, r1 = em.cfg.lam, spec.horn_input_radius_m, dm["pre_step_radius"]
    l_in = 0.3 * lam
    shift = l_in + TAPER_LAM * lam
    prof_wg = [(0.0, rg), (l_in, rg)] + [(z + shift, r) for z, r in prof]
    t2 = time.time()
    res_wg = horn_mm.solve(prof_wg, em.cfg.freq, n_evan=8)
    t_wg = time.time() - t2
    mm_wg = horn.FeedPattern.from_mm(res_wg, theta0_deg=th0)
    target = horn.cyl_from_alpha(fp.a, fp.S, fp.alpha)
    out = dict(key=key, choice=choice, theta0_deg=th0, aperture_radius_m=fp.a, S=fp.S, alpha_analytic=fp.alpha,
               tm11_te11_target_cyl=[round(abs(target), 4), round(math.degrees(np.angle(target)), 2)],
               geometry=dict(pre_step_radius_mm=round(1e3 * r1, 3), step_radius_mm=round(1e3 * dm["step_radius"], 3),
                             phasing_length_mm=round(1e3 * dm["phasing_length"], 3),
                             flare_from_step_mm=round(1e3 * dm["flare_from_step_length"], 3),
                             wc175_radius_mm=round(1e3 * rg, 3), taper_length_mm=round(1e3 * TAPER_LAM * lam, 2),
                             tm11_cutoff_radius_mm=round(1e3 * horn.X11_TM / em.cfg.k, 3),
                             tm01_cutoff_radius_mm=round(1e3 * horn.X01_TM / em.cfg.k, 3), mm_solves=dm.get("mm_solves")),
               analytic=pattern_metrics(fp, th0), mode_matching=dict(pattern_metrics(mm, th0), **_mode_info(res)),
               mode_matching_wc175=dict(pattern_metrics(mm_wg, th0), **_mode_info(res_wg)),
               time_s=dict(feed_total=round(t_mm, 1), one_solve=round(t_solve, 1), solve_wc175=round(t_wg, 1)))
    a, b, c = out["analytic"], out["mode_matching"], out["mode_matching_wc175"]
    out["delta_mm_minus_analytic"] = {k: round(b[k] - a[k], 5) for k in a if isinstance(a[k], float)}
    out["delta_wc175_minus_mm"] = {k: round(c[k] - b[k], 5) for k in b if isinstance(b.get(k), float) and k in c}
    # the solved feed cache for the matrix workers
    pickle.dump(dict(cache={k: v for k, v in horn._CACHE.items() if v is mm}, mm_step=dict(horn._MM_STEP)),
                open(os.path.join(_folder(key), "feed_mm.pkl"), "wb"))
    json.dump(out, open(os.path.join(_folder(key), "horn.json"), "w"), indent=1, default=str)
    say("%s: feed %.0f s (one solve %.0f s, WC175 solve %.0f s)" % (key, t_mm, t_solve, t_wg))
    for k in a:
        say("  %-24s %12s %12s %12s" % (k, a[k], b.get(k), c.get(k)))
    say("  mode power (mm): %s; TM11/TE11 %s target %s; S11 %s dB" % (b["power_frac"], b["tm11_te11_cyl"],
                                                                     out["tm11_te11_target_cyl"], b["s11_db"]))
    return out


# ---------------------------------------------------------------------------------------------------------------
# WC175 lead-in re-tune
# ---------------------------------------------------------------------------------------------------------------
def _wc175_profile(rg, r1, Lp, dm, a):
    """WC175 guide (0.3 lambda), linear up-taper (TAPER_LAM) to r1, r1 section (0.3 lambda, as horn.horn_profile),
    step to r_s, phasing section Lp, flare to the aperture."""
    lam = em.cfg.lam
    l_in, lt = 0.3 * lam, TAPER_LAM * lam
    z1 = l_in + lt + l_in
    return [(0.0, rg), (l_in, rg), (l_in + lt, r1), (z1, r1), (z1, dm["step_radius"]),
            (z1 + Lp, dm["step_radius"]), (z1 + Lp + dm["flare_from_step_length"], a)]


def tune_wc175(key, say=print):
    """Re-tune (r1, Lp) of the dual-mode horn WITH the WC175 lead-in so that the aperture TM11/TE11 equals the
    analytic target again (horn._mm_step's objective; horn.feed tunes without the lead-in). Nelder-Mead on
    |z / target - 1| from horn.feed's (r1, Lp), n_evan = 6, thetas = [0] (converged: 6/8/12 evanescent modes and
    lambda/40 vs lambda/80 change |z| by < 0.8 % and its phase by < 0.7 deg on the cassegrain horn). The final horn
    is solved with n_evan = 8 (as horn.feed) and stored under the mode-matching cache key in feed_mm_wc175.pkl."""
    from scipy.optimize import minimize
    sd, choice, _ = _load(key)
    spec = _spec(sd, "analytic")
    em.set_frequency(spec.freq_hz)
    horn.use(spec.horn_type, "analytic", spec.horn_input_radius_m)
    fp = designer._build(spec, D_M, tuple(choice))[1]
    d = pickle.load(open(os.path.join(OUT, key, "feed_mm.pkl"), "rb"))
    horn._MM_STEP.update(d["mm_step"])
    (ckey, mm0), = d["cache"].items()
    dm = horn.horn_geometry(fp)["dual_mode"]
    rg, k = spec.horn_input_radius_m, em.cfg.k
    target = horn.cyl_from_alpha(fp.a, fp.S, fp.alpha)
    lo, hi = 1.02 * horn.X11 / k, 0.98 * dm["step_radius"]
    hist = []

    def solve(x, n_evan=6, thetas=(0.0,)):
        return horn_mm.solve(_wc175_profile(rg, x[0], x[1], dm, fp.a), em.cfg.freq, n_evan=n_evan,
                             thetas=None if thetas is None else list(thetas))

    def obj(x):
        if not lo <= x[0] <= hi or x[1] < 0:
            return 10.0
        z = solve(x).tm11_te11()
        e = abs(z / target - 1)
        hist.append([round(1e3 * x[0], 4), round(1e3 * x[1], 4), round(abs(z), 4), round(math.degrees(np.angle(z)), 2),
                     round(e, 5)])
        return e
    t0 = time.time()
    x0 = np.array([dm["pre_step_radius"], dm["phasing_length"]])
    r = minimize(obj, x0, method="Nelder-Mead",
                 options=dict(initial_simplex=[x0, x0 + [0.002, 0.0], x0 + [0.0, 0.01]], xatol=2e-5, fatol=2e-3,
                              maxfev=60))
    res = solve(r.x, n_evan=8, thetas=None)
    mm = horn.FeedPattern.from_mm(res, theta0_deg=fp.theta0_deg)
    for att in ("a", "S", "kind", "alpha", "source", "guide_radius"):
        setattr(mm, att, getattr(mm0, att))
    pickle.dump(dict(cache={ckey: mm}, mm_step=d["mm_step"]), open(os.path.join(OUT, key, "feed_mm_wc175.pkl"), "wb"))
    z = res.tm11_te11()
    out = dict(key=key, r1_mm=round(1e3 * r.x[0], 3), Lp_mm=round(1e3 * r.x[1], 3),
               start=dict(r1_mm=round(1e3 * x0[0], 3), Lp_mm=round(1e3 * x0[1], 3)),
               tm11_te11_cyl=[round(abs(z), 4), round(math.degrees(np.angle(z)), 2)],
               target=[round(abs(target), 4), round(math.degrees(np.angle(target)), 2)], err=round(float(r.fun), 4),
               nfev=int(r.nfev), time_s=round(time.time() - t0, 1),
               pattern=dict(pattern_metrics(mm, fp.theta0_deg), **_mode_info(res)), history=hist)
    json.dump(out, open(os.path.join(OUT, key, "tune_wc175.json"), "w"), indent=1)
    say("%s WC175 retune: r1 %.3f -> %.3f mm, Lp %.3f -> %.3f mm, TM11/TE11 %s target %s (err %.4f, %d solves, %.0f s)"
        % (key, 1e3 * x0[0], 1e3 * r.x[0], 1e3 * x0[1], 1e3 * r.x[1], out["tm11_te11_cyl"], out["target"], r.fun,
           r.nfev, out["time_s"]))
    for kk, v in out["pattern"].items():
        say("  %-24s %s" % (kk, v))
    return out


# ---------------------------------------------------------------------------------------------------------------
# matrices
# ---------------------------------------------------------------------------------------------------------------
def _init_cached(spec_dict, D, choice):
    """Pool initializer: load the solved mode-matching feed into horn's cache, then trade._init."""
    f = os.environ.get("TSP3_FEED_PKL")
    if f:
        d = pickle.load(open(f, "rb"))
        horn._CACHE.update(d["cache"])
        horn._MM_STEP.update(d["mm_step"])
    _ORIG_INIT(spec_dict, D, choice)


_ORIG_INIT = trade._init


def _with_feed(key, model):
    """model: 'analytic'; 'mode_matching' (horn.feed's solve, profile from r1); 'wc175' (the WC175 lead-in horn
    re-tuned by tune_wc175, stored under the same cache key, so the designer uses it as the mode-matching feed)."""
    f = os.path.join(OUT, key, "feed_mm_wc175.pkl" if model == "wc175" else "feed_mm.pkl")
    if model == "analytic":
        os.environ.pop("TSP3_FEED_PKL", None)
        trade._init = _ORIG_INIT
        return "analytic"
    if not os.path.exists(f):
        raise RuntimeError("run the horn / tune step first (%s missing)" % f)
    os.environ["TSP3_FEED_PKL"] = f
    d = pickle.load(open(f, "rb"))
    horn._CACHE.update(d["cache"])                       # replaces any feed of the same key
    horn._MM_STEP.update(d["mm_step"])
    trade._init = _init_cached
    return "mode_matching"


FEEDS = ("analytic", "mode_matching", "wc175")


def same_settings(key, workers=3, say=print):
    """Re-score the TS4 analytic F2 setting of every case with every feed (refine off)."""
    sd, choice, pt = _load(key)
    m0 = json.load(open(os.path.join(TS4, key, "matrix.json")))
    F0 = trade.focusing(m0)
    idx = F0["F2"]["setting_index"]
    settings = [tuple(m0["settings"][i]) for i in dict.fromkeys(idx)]
    out = dict(key=key, n_settings=len(settings), analytic_ts4_kW=F0["F2"]["per_case_kW"])
    for model in FEEDS:
        fm = _with_feed(key, model)
        t0 = time.time()
        m = trade.power_matrix(_spec(sd, fm), D_M, choice, settings=settings, workers=workers, refine=False,
                               say=lambda s: None)
        assert m["labels"] == m0["labels"]
        col = {tuple(s): r for s, r in zip(m["settings"], m["source_W"])}
        per = [col[tuple(m0["settings"][i])][c] / 1e3 for c, i in enumerate(idx)]
        out[model + "_kW"] = [round(x, 3) for x in per]
        out[model + "_time_s"] = round(time.time() - t0, 1)
    json.dump(out, open(os.path.join(_folder(key), "same_settings.json"), "w"), default=float)
    say("%s same-settings: %s" % (key, _same_summary(out)))
    return out


def _rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b)
    return (b[ok] - a[ok]) / a[ok], int(np.count_nonzero(np.isfinite(a) != np.isfinite(b)))


def _same_summary(o):
    r0, n0 = _rel(o["analytic_ts4_kW"], o["analytic_kW"])
    out = dict(repro_max_abs_pct=round(100 * float(np.abs(r0).max()), 3), repro_inf_mismatch=n0)
    for m in FEEDS[1:]:
        if m + "_kW" in o:
            r1, n1 = _rel(o["analytic_kW"], o[m + "_kW"])
            out[m] = dict(mean_pct=round(100 * float(r1.mean()), 3), min_pct=round(100 * float(r1.min()), 3),
                          max_pct=round(100 * float(r1.max()), 3), inf_mismatch=n1,
                          over_1pct=int(np.count_nonzero(np.abs(r1) > DIFF_FLAG)), n_cases=len(r1) + n1)
    return out


def full_matrix(key, workers=3, say=print, model=MATRIX_FEED):
    sd, choice, pt = _load(key)
    f = os.path.join(_folder(key), "matrix_%s.json" % model)
    fm = _with_feed(key, model)
    if os.path.exists(f):
        m = json.load(open(f))
    else:
        m = trade.power_matrix(_spec(sd, fm), D_M, choice, workers=workers, say=say)
        json.dump(m, open(f, "w"), default=float)
    F = trade.focusing(m)
    json.dump(dict(key=key, feed=model, focusing=F, timing=m["timing"], n_settings=len(m["settings"])),
              open(os.path.join(_folder(key), "focusing_%s.json" % model), "w"), indent=1, default=float)
    say("%s %s matrix: %d settings, %.0f s; F2 worst %.2f kW, %d/140" % (
        key, model, len(m["settings"]), m["timing"]["total_s"], F["F2"]["worst_kW"], F["F2"]["n_feasible"]))
    return F


# ---------------------------------------------------------------------------------------------------------------
# table
# ---------------------------------------------------------------------------------------------------------------
def table(say=print):
    for key in KEYS:
        folder = os.path.join(OUT, key)
        _, _, pt = _load(key)
        Fa = pt["focusing"]
        for model in FEEDS[1:]:
            fm = os.path.join(folder, "focusing_%s.json" % model)
            if not os.path.exists(fm):
                continue
            Fm = json.load(open(fm))["focusing"]
            say("\n%s (analytic TS4 -> %s)" % (key, model))
            say("| Method | Worst kW | Feasible /140 | 15-17 km worst kW |")
            say("|---|---|---|---|")
            for k in ("F2", "F1_feas", "F0_feas", "F1", "F0"):
                a, b = Fa[k], Fm[k]
                pc = lambda x, y: "" if not (math.isfinite(x) and math.isfinite(y)) else " (%+.2f %%%s)" % (
                    100 * (y / x - 1), " **>1 %**" if abs(y / x - 1) > DIFF_FLAG else "")
                say("| %s | %.2f -> %.2f%s | %d -> %d | %.2f -> %.2f%s |" % (
                    k, a["worst_kW"], b["worst_kW"], pc(a["worst_kW"], b["worst_kW"]), a["n_feasible"],
                    b["n_feasible"], a["short_worst_kW"], b["short_worst_kW"],
                    pc(a["short_worst_kW"], b["short_worst_kW"])))
            r, n = _rel(Fa["F2"]["per_case_kW"], Fm["F2"]["per_case_kW"])
            say("F2 per case: mean %+.2f %%, range %+.2f .. %+.2f %%, %d cases beyond 1 %%, %d inf mismatches" % (
                100 * r.mean(), 100 * r.min(), 100 * r.max(), np.count_nonzero(np.abs(r) > DIFF_FLAG), n))
        ss = os.path.join(folder, "same_settings.json")
        if os.path.exists(ss):
            say("same settings: %s" % _same_summary(json.load(open(ss))))


def main(argv):
    import warnings
    warnings.simplefilter("ignore")
    cmd = argv[0]
    rest = argv[1:]
    workers = 3
    if rest and rest[0].isdigit():
        workers, rest = int(rest[0]), rest[1:]
    keys = rest or KEYS
    for key in keys:
        if cmd == "horn":
            horn_compare(key)
        elif cmd == "tune":
            tune_wc175(key)
        elif cmd == "same":
            same_settings(key, workers)
        elif cmd == "matrix":
            full_matrix(key, workers)
    if cmd == "table":
        table()
    open(os.path.join(_folder("."), "done_%s_%s" % (cmd, "_".join(k[:4] for k in keys))), "w").write(
        time.strftime("%H:%M:%S\n"))


if __name__ == "__main__":
    main(sys.argv[1:])
