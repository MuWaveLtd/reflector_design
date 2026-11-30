"""Design-review plots 1 (antenna type) and 2 (dish diameter) redone with the new optimisers (report/OPTIMISER.md).

Differences from validation/design_review_sweeps.py + design_review_figures.py (the 10 Nov review):
  * focus settings: settings_search "global" (beamdesign.search.global_search) per case, through the designer's
    own evaluation (designer._operate, Rectenna.rank with its guard checks), not trade.power_matrix's F2
  * mount re-pointing for the offset types (Spec.repoint_max_m = 150 m, optimised with the sub move per case)
  * horn optimised continuously for every type AND dish size (beamdesign.horn_opt, CMA-ES, 32 evaluations, on the
    corner cases, dishes in increasing size, warm-started from the previous dish's optimum), instead of a fixed
    horn or a small grid
  * types: offset Cassegrain (geometry trial 18, the 35 m baseline's), offset Gregorian (first clear trial),
    axisymmetric Cassegrain and regular Gregorian (f/D 0.35; per horn the designer's best sub sizing)

Envelope as the review: 55-75 kft over a 1300 m site, slant 0 / 10 / 20 deg, wing heading 0 and 90 deg (30 cases);
the horn search uses the corner ranges (15.5 / 16.5 / 22.9 km) x slant 0 / 20 deg x both headings (12 cases).
Phase 3 inputs (validation/_specs.phase3_spec, sizing_objective min_power). Every chosen horn is then evaluated on
the full 30 cases, least power and robust (+-0.25 dB, settings_objective "robust").

    python -m validation.design_review_optimised [workers]        (optimise, full check, figures; cached per step)
    python -m validation.design_review_optimised figures
Output: designs/design_review_opt/{horn,full}/*.json, designs/design_review_opt/figures/*.png, summary.json.
Run with NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 (and on Linux NUMBA_THREADING_LAYER=workqueue).
"""
import json
import math
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

from reflector_design.beamdesign import horn_opt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

OUT = os.environ.get("BEAMDESIGN_OUT") or os.path.join(ROOT, "designs", "design_review_opt")
SITE_M, FT = 1300.0, 0.3048
DIAMETERS = [30.0, 32.5, 35.0, 37.5, 40.0]
CORNERS = [(55, 0.0), (55, 20.0), (75, 20.0)]
FULL_ALTS_KFT, FULL_ANGLES = [55, 60, 65, 70, 75], [0.0, 10.0, 20.0]
REPOINT_M = 150.0
BUDGET, POP = 32, 8
CAP_KW = 85.0
# per type: Spec overrides, horn box (theta0 deg, taper dB, S), start horn, template choice (offset Cassegrain: trial 18)
TYPES = {
    "offset_cassegrain": dict(label="Offset Cassegrain", color="#1f5f8b", over=dict(repoint_max_m=REPOINT_M),
                              box=([12.0, 20.0], [6.0, 22.0], [0.05, 0.20]), start=(18.0, 11.5, 0.05),
                              template=(14.0, 12.0, 0.12, 18)),
    "offset_gregorian": dict(label="Offset Gregorian", color="#c4622d", over=dict(repoint_max_m=REPOINT_M),
                             box=([14.0, 30.0], [6.0, 22.0], [0.05, 0.20]), start=(20.0, 14.0, 0.05), template=None),
    "cassegrain": dict(label="Axisymmetric Cassegrain", color="#5b8c3a", over=dict(main_f_over_d=0.35),
                       box=([26.0, 44.0], [6.0, 22.0], [0.05, 0.20]), start=(38.0, 16.0, 0.12), template=None),
    "gregorian": dict(label="Regular Gregorian", color="#8a6bb0", over=dict(main_f_over_d=0.35),
                      box=([26.0, 44.0], [6.0, 22.0], [0.05, 0.20]), start=(38.0, 16.0, 0.12), template=None),
}


def range_m(kft, slant_deg):
    return (kft * 1e3 * FT - SITE_M) / math.cos(math.radians(slant_deg))


def make_spec(ant, ranges=None, angles=(0.0, 20.0), **over):
    from reflector_design.validation._specs import phase3_spec
    t = TYPES[ant]
    th, tp, S = t["box"]
    ranges = ranges or sorted({round(range_m(k, a), 1) for k, a in CORNERS})
    sd = dict(sizing_objective="min_power", slant_ranges_m=list(ranges), slant_angles_deg=list(angles),
              rectenna_headings_deg=[0.0, 90.0], settings_search="global", horn_theta0_deg=th, horn_tapers_db=tp,
              horn_S=S, workers=1)
    sd.update(t["over"])
    sd.update(over)
    return phase3_spec(ant, **sd)


def _save(f, d):
    os.makedirs(os.path.dirname(f), exist_ok=True)
    json.dump(d, open(f, "w"), indent=1, default=float)


def _slim(r):
    keep = ("D", "choice", "horn", "required_source_W", "worst_inband_pct", "meets_target", "value", "error")
    return None if r is None else {k: r[k] for k in keep if k in r}


def optimise(workers):
    """Continuous horn per type and dish (corner cases, least power), warm-started across dishes."""
    from reflector_design.beamdesign import horn_opt
    for ant, t in TYPES.items():
        prev = None
        for D in DIAMETERS:
            f = os.path.join(OUT, "horn", "%s_%g.json" % (ant, D))
            if not os.path.exists(f):
                spec = make_spec(ant, workers=workers)
                start = prev or t["start"]
                extra = [t["start"]] if prev else []
                r = horn_opt.optimise_horn(spec, D, start, method="cma", budget=BUDGET, popsize=POP, workers=workers,
                                           template=t["template"], extra_starts=extra)
                _save(f, dict(antenna=ant, D=D, evaluations=r["evaluations"], secs=r["secs"], best=_slim(r["best"]),
                              history=[_slim(x) for x in r["history"]]))
            d = json.load(open(f))
            b = d["best"]
            prev = tuple(b["horn"]) if b else prev
            print("horn %-18s D %4.1f m: %s (%d evaluations, %.0f s)" % (ant, D, _fmt(b), d["evaluations"], d["secs"]),
                  flush=True)


# per case the best of several global searches (default, larger sample, another scramble seed): one search can land in a
# bad valley of a hard case (a 10 Nov run: offset Gregorian 37.5 m, one case +20 kW; the larger search moved the failure
# to another case), so the review keeps the least power any of them reaches and records the spread
VARIANTS = [(64, 3, 0), (256, 6, 1), (128, 4, 2)]            # (Sobol points, polishes, seed)
FULL_SUB = "full_b3"


def _full_job(args):
    ant, D, choice, objective = args
    from reflector_design.beamdesign import search
    warnings.simplefilter("ignore")
    rows, t0 = [], time.time()
    for ang in FULL_ANGLES:
        spec = make_spec(ant, ranges=[range_m(k, ang) for k in FULL_ALTS_KFT], angles=[ang],
                         settings_objective=objective)
        runs = []
        for n, pol, seed in VARIANTS:
            search.GLOBAL_N, search.GLOBAL_POLISH, search.GLOBAL_SEED = n, pol, seed
            try:
                r = horn_opt._job((spec.to_dict(), D, tuple(choice)))
            finally:
                search.GLOBAL_N, search.GLOBAL_POLISH, search.GLOBAL_SEED = 64, 3, 0
            if "error" in r:
                return dict(antenna=ant, D=D, choice=list(choice), objective=objective, error=r["error"])
            runs.append(r["rows"])
        for i in range(len(runs[0])):
            cand = [rr[i] for rr in runs]
            ok = [c for c in cand if c["inband_pct"] >= 79.95]
            x = min(ok, key=lambda c: c["source_W"]) if ok else max(cand, key=lambda c: c["inband_pct"])
            rows.append(dict(range_km=round(x["range_m"] / 1e3, 2), slant_deg=ang, heading_deg=x["heading_deg"],
                             kW=x["source_W"] / 1e3, inband_pct=x["inband_pct"], aim_dx_m=x.get("aim_dx_m"),
                             variants_kW=[round(c["source_W"] / 1e3, 3) for c in cand]))
    return dict(antenna=ant, D=D, choice=list(choice), objective=objective, secs=round(time.time() - t0, 1),
                worst_kW=max(x["kW"] for x in rows), all_meet=all(x["inband_pct"] >= 79.95 for x in rows),
                worst_h0_kW=max(x["kW"] for x in rows if x["heading_deg"] == 0),
                worst_h90_kW=max(x["kW"] for x in rows if x["heading_deg"] == 90),
                n_under_cap=sum(x["kW"] <= CAP_KW for x in rows), n_cases=len(rows), variants=VARIANTS, rows=rows)


def full(workers):
    jobs = []
    for ant in TYPES:
        for D in DIAMETERS:
            b = json.load(open(os.path.join(OUT, "horn", "%s_%g.json" % (ant, D))))["best"]
            for obj in ("rank", "robust"):
                if b and not os.path.exists(os.path.join(OUT, FULL_SUB, "%s_%g_%s.json" % (ant, D, obj))):
                    jobs.append((ant, D, b["choice"], obj))
    warnings.simplefilter("ignore")
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for j, r in zip(jobs, ex.map(_full_job, jobs)):
            _save(os.path.join(OUT, FULL_SUB, "%s_%g_%s.json" % (j[0], j[1], j[3])), r)
            print("full %-18s D %4.1f m %-6s: %s" % (j[0], j[1], j[3], "error " + r["error"] if "error" in r else
                  "worst %.1f kW (h0 %.1f, h90 %.1f)%s" % (r["worst_kW"], r["worst_h0_kW"], r["worst_h90_kW"],
                                                           "" if r["all_meet"] else " (a case misses 80 %)")),
                  flush=True)


def _fmt(b):
    if not b:
        return "none"
    th, tp, S = b["horn"][:3]
    return "%5.2f deg %5.2f dB S %.3f  %6.1f kW%s" % (th, tp, S, b.get("required_source_W", float("nan")) / 1e3,
                                                     "" if b.get("meets_target") else " (misses target)")


def load_full(ant, D, obj):
    f = os.path.join(OUT, FULL_SUB, "%s_%g_%s.json" % (ant, D, obj))
    return json.load(open(f)) if os.path.exists(f) else None


def figures():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig_dir = os.path.join(OUT, "figures")
    os.makedirs(fig_dir, exist_ok=True)
    summary = dict(type={}, diameter=[])

    # 1. antenna type at 35 m
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    ymax = 10 * math.ceil(max([CAP_KW + 20] + [load_full(a, 35.0, o)["worst_kW"] + 15 for a in TYPES
                                               for o in ("rank", "robust") if load_full(a, 35.0, o)
                                               and "error" not in load_full(a, 35.0, o)]) / 10)
    for ax, obj, title in ((axs[0], "rank", "Least power (no margin)"),
                           (axs[1], "robust", "Robust: holds coverage for ±0.25 dB level error")):
        for i, (ant, t) in enumerate(TYPES.items()):
            d = load_full(ant, 35.0, obj)
            if not d or "error" in d:
                continue
            h0, h90 = d["worst_h0_kW"], d["worst_h90_kW"]
            summary["type"]["%s_%s" % (ant, obj)] = dict(h0=h0, h90=h90, horn=d["choice"][:3] if ant != "cassegrain"
                                                         else d["choice"], n_under=d["n_under_cap"], n=d["n_cases"])
            c = t["color"]
            ax.bar(i - 0.2, h0, 0.38, color=c)
            ax.bar(i + 0.2, h90, 0.38, color=c, alpha=0.45, hatch="//", edgecolor=c)
            ax.text(i - 0.2, h0 + 1.5, "%.0f" % h0, ha="center", fontsize=8)
            ax.text(i + 0.2, h90 + 1.5, "%.0f" % h90, ha="center", fontsize=8)
        ax.axhline(CAP_KW, color="crimson", ls="--", lw=1)
        ax.text(-0.45, CAP_KW + 1.5, "85 kW source", color="crimson", fontsize=8, ha="left")
        ax.set_xticks(range(len(TYPES)))
        ax.set_xticklabels([t["label"].replace(" ", "\n", 1) for t in TYPES.values()], fontsize=8)
        ax.set_title(title, fontsize=10)
        ax.set_ylim(0, ymax)
    axs[0].set_ylabel("Worst-case source power, kW")
    axs[0].legend(handles=[Patch(color="#7a7a7a", label="wing along slant (heading 0)"),
                           Patch(facecolor="#7a7a7a", alpha=0.45, hatch="//", edgecolor="#7a7a7a",
                                 label="wing across slant (heading 90)")], fontsize=8, loc="upper left", frameon=False)
    fig.suptitle("35 m dish, 55–75 kft × 0–20° slant (15 cases per heading): horn optimised per type, "
                 "global focus search,\nmount re-pointing on the offset types", fontsize=10)
    fig.savefig(os.path.join(fig_dir, "1_antenna_type.png"), bbox_inches="tight", dpi=150)
    plt.close(fig)

    # 2. dish diameter
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    for ax, obj, title in ((axs[0], "rank", "Least power (no margin)"),
                           (axs[1], "robust", "Robust (±0.25 dB)")):
        for ant, t in TYPES.items():
            pts = []
            for D in DIAMETERS:
                d = load_full(ant, D, obj)
                if d and "error" not in d:
                    pts.append((D, d["worst_kW"]))
                    summary["diameter"].append(dict(antenna=ant, objective=obj, D=D, worst_kW=d["worst_kW"],
                                                    h0=d["worst_h0_kW"], h90=d["worst_h90_kW"], horn=d["choice"]))
            if pts:
                ax.plot(*zip(*pts), marker="o", color=t["color"], label=t["label"])
        ax.axhline(CAP_KW, color="crimson", ls="--", lw=1)
        ax.set_xlabel("Main dish diameter, m")
        ax.set_title(title, fontsize=10)
        ax.set_xticks(DIAMETERS)
    axs[0].set_ylabel("Worst-case source power, kW (30 cases, both headings)")
    axs[0].legend(fontsize=8, frameon=False)
    fig.suptitle("Dish diameter: horn re-optimised at every size, global focus search, re-pointing on offset types",
                 fontsize=10)
    fig.savefig(os.path.join(fig_dir, "2_dish_diameter.png"), bbox_inches="tight", dpi=150)
    plt.close(fig)
    _save(os.path.join(OUT, "summary.json"), summary)
    print(json.dumps(summary, indent=1, default=float)[:3000])


def main():
    warnings.simplefilter("ignore")
    if len(sys.argv) > 1 and sys.argv[1] == "figures":
        return figures()
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    optimise(workers)
    full(workers)
    figures()


if __name__ == "__main__":
    main()
