"""Figures and tables for the design-review trade path (reads designs/design_review/*, writes
designs/design_review/figures/*.png and summary.json). Missing sweeps are skipped.

    python -m validation.design_review_figures
"""
import glob
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                               # noqa: E402
import numpy as np                                                            # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
OUT = os.path.join(ROOT, "designs", "design_review")
FIG = os.path.join(OUT, "figures")
CAP = 85.0
C_OC, C_OG, C_CA, C_H1, C_GREY = "#1f5f8b", "#c4622d", "#5b8c3a", "#8a6bb0", "#7a7a7a"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 110})


def load(path):
    f = os.path.join(OUT, path)
    return json.load(open(f)) if os.path.exists(f) else None


def worst(rows, **sel):
    v = [r["kW"] for r in rows if all(r[k] == x for k, x in sel.items())]
    return max(v) if v else float("nan")


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name), bbox_inches="tight", dpi=150)
    plt.close(fig)


def fig_type(S):
    names = [("OC_H2", "Offset Cass.\ndual-mode", C_OC), ("OG_H2", "Offset Greg.\ndual-mode", C_OG),
             ("CASS_H2", "Axisym. Cass.\ndual-mode", C_CA), ("OC_H1", "Offset Cass.\nconical", C_H1)]
    rep = load("repoint/repoint.json")
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    S["type"] = {}
    for ax, obj, title in ((axs[0], "least_power", "Least power (no margin)"),
                           (axs[1], "robust", "Robust: holds coverage for ±0.25 dB level error")):
        for i, (k, lab, c) in enumerate(names):
            d = load("type/%s_%s.json" % (k, obj))
            if not d:
                continue
            h0, h90 = worst(d["rows"], heading_deg=0.0), worst(d["rows"], heading_deg=90.0)
            S["type"]["%s_%s" % (k, obj)] = dict(h0=h0, h90=h90, n_under=d["n_under_cap"], n=d["n_cases"])
            ax.bar(i - 0.2, h0, 0.38, color=c)
            ax.bar(i + 0.2, h90, 0.38, color=c, alpha=0.45, hatch="//", edgecolor=c)
            ax.text(i - 0.2, h0 + 2, "%.0f" % h0, ha="center", fontsize=8)
            ax.text(i + 0.2, min(h90, 195) + 2, "%.0f" % h90, ha="center", fontsize=8)
            if k == "OC_H2" and rep:
                key = "repoint_least_kW" if obj == "least_power" else "repoint_robust_kW"
                fixed = [r[key] for r in rep["rows"] if r["heading_deg"] == 90]
                other = [r["kW"] for r in d["rows"] if r["heading_deg"] == 90 and r["alt_kft"] > 66]
                if fixed:
                    w = max(max(fixed), max(other) if other else 0)
                    S["type"]["OC_H2_%s" % obj]["h90_repoint"] = w
                    ax.plot([i + 0.01, i + 0.39], [w, w], color="k", lw=2)
                    ax.text(i + 0.42, w, "with mount\nre-pointing\n%.0f" % w, fontsize=7, va="center")
        ax.axhline(CAP, color="crimson", ls="--", lw=1)
        ax.text(-0.45, CAP + 2, "85 kW source", color="crimson", fontsize=8, ha="left")
        ax.set_xticks(range(len(names)))
        ax.set_xticklabels([n[1] for n in names], fontsize=8)
        ax.set_title(title, fontsize=10)
        ax.set_ylim(0, 200)
    axs[0].set_ylabel("Worst-case source power, kW")
    from matplotlib.patches import Patch
    axs[0].legend(handles=[Patch(color=C_GREY, label="wing along slant (heading 0)"),
                           Patch(facecolor=C_GREY, alpha=0.45, hatch="//", edgecolor=C_GREY,
                                 label="wing across slant (heading 90)")], fontsize=8, loc="upper right", frameon=False)
    fig.suptitle("35 m dish, 55–75 kft × 0–20° slant: worst case over 15 cases per heading", fontsize=11)
    save(fig, "1_antenna_type.png")


def fig_diameter(S):
    fs = glob.glob(os.path.join(OUT, "diameter", "*_corners.json"))
    if not fs:
        return
    rows = [json.load(open(f)) for f in fs]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    S["diameter"] = []
    for ax, sel, title in ((axs[0], 0.0, "Wing along slant (heading 0)"), (axs[1], None, "Both headings")):
        for ant, horn_taper, c, ls, lab in (("offset_cassegrain", 12.0, C_OC, "-", "Offset Cass., 12 dB horn"),
                                             ("offset_cassegrain", 22.0, C_OC, ":", "Offset Cass., 22 dB horn"),
                                             ("offset_gregorian", 14.0, C_OG, "-", "Offset Greg., 14 dB horn"),
                                             ("offset_gregorian", 22.0, C_OG, ":", "Offset Greg., 22 dB horn")):
            pts = sorted((r["D"], worst(r["rows"], heading_deg=sel) if sel is not None else r["worst_kW"])
                         for r in rows if r["antenna"] == ant and r["choice"][1] == horn_taper)
            if pts:
                ax.plot(*zip(*pts), ls=ls, marker="o", color=c, label=lab)
                if sel is None:
                    S["diameter"] += [dict(antenna=ant, taper=horn_taper, D=D, worst_kW=w) for D, w in pts]
        ax.axhline(CAP, color="crimson", ls="--", lw=1)
        ax.set_xlabel("Main dish diameter, m")
        ax.set_title(title, fontsize=10)
        ax.set_ylim(40, 200)
    axs[0].set_ylabel("Worst-case source power, kW (corner cases)")
    axs[0].legend(fontsize=8, frameon=False)
    fig.suptitle("Dish diameter: worst case of 55 kft 0°, 55 kft 20°, 75 kft 20° (least power)", fontsize=11)
    save(fig, "2_dish_diameter.png")


def fig_horn(S):
    fs = glob.glob(os.path.join(OUT, "horn", "*.json"))
    if not fs:
        return
    rows = [json.load(open(f)) for f in fs]
    rows = [r for r in rows if r["choice"][2] == 0.12]
    th = sorted({r["choice"][0] for r in rows})
    tp = sorted({r["choice"][1] for r in rows})
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.0))
    S["horn"] = []
    for ax, f, title in ((axs[0], lambda r: worst(r["rows"], heading_deg=0.0), "Worst case, wing along slant"),
                         (axs[1], lambda r: max(x["kW"] for x in r["rows"] if x["alt_kft"] < 56 and x["heading_deg"] == 90),
                          "Short range, wing across (55 kft, 0° and 20°)")):
        Z = np.full((len(th), len(tp)), np.nan)
        for r in rows:
            Z[th.index(r["choice"][0]), tp.index(r["choice"][1])] = f(r)
        im = ax.imshow(Z, origin="lower", cmap="viridis_r", vmin=np.nanmin(Z), vmax=min(np.nanmax(Z), 140), norm=None,
                       aspect="auto")
        for i in range(len(th)):
            for j in range(len(tp)):
                if np.isfinite(Z[i, j]):
                    ax.text(j, i, "%.0f" % Z[i, j], ha="center", va="center", fontsize=8,
                            color="w" if Z[i, j] > np.nanmin(Z) + 0.5 * (min(np.nanmax(Z), 140) - np.nanmin(Z)) else "k")
        ax.set_xticks(range(len(tp)))
        ax.set_xticklabels(["%g" % t for t in tp])
        ax.set_yticks(range(len(th)))
        ax.set_yticklabels(["%g" % t for t in th])
        ax.set_xlabel("Horn edge taper at the sub rim, dB")
        ax.set_ylabel("Feed half-angle θ0, deg")
        ax.set_title(title, fontsize=10)
        if (14.0 in th) and (12.0 in tp):
            ax.add_patch(plt.Rectangle((tp.index(12.0) - 0.5, th.index(14.0) - 0.5), 1, 1, fill=False, ec="crimson",
                                       lw=2))
        plt.colorbar(im, ax=ax, label="kW")
    for r in rows:
        S["horn"].append(dict(theta0=r["choice"][0], taper=r["choice"][1], h0=worst(r["rows"], heading_deg=0.0),
                              far=max(x["kW"] for x in r["rows"] if x["alt_kft"] > 70), all=r["worst_kW"]))
    fig.suptitle("35 m offset Cassegrain horn sweep (dual-mode, S 0.12); red box = chosen 14°, 12 dB", fontsize=11)
    save(fig, "3_horn_taper.png")


def fig_map(S):
    d = load("map/OC_H2_least_power.json")
    if not d:
        return
    rows = d["rows"]
    alts = sorted({round(r["alt_kft"]) for r in rows})
    sl = sorted({r["slant_deg"] for r in rows})
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.0), sharey=True)
    S["map"] = {}
    for ax, h in ((axs[0], 0.0), (axs[1], 90.0)):
        Z = np.full((len(alts), len(sl)), np.nan)
        for r in rows:
            if r["heading_deg"] == h:
                Z[alts.index(round(r["alt_kft"])), sl.index(r["slant_deg"])] = r["kW"]
        S["map"]["h%g" % h] = dict(alts=alts, slants=sl, kW=Z.tolist())
        im = ax.imshow(np.clip(Z, 0, 150), origin="lower", cmap="RdYlGn_r", vmin=45, vmax=125, aspect="auto",
                       extent=(sl[0] - 2.5, sl[-1] + 2.5, alts[0] - 2.5, alts[-1] + 2.5))
        for i, a in enumerate(alts):
            for j, s in enumerate(sl):
                ax.text(s, a, "%.0f" % Z[i, j], ha="center", va="center", fontsize=7.5)
        ax.contour(sl, alts, Z, levels=[CAP], colors="k", linewidths=1.5)
        ax.axvline(20, color="k", ls=":", lw=1)
        ax.set_xlabel("Slant from vertical, deg")
        ax.set_title("Wing %s slant (heading %g)" % ("along" if h == 0 else "across", h), fontsize=10)
    axs[0].set_ylabel("Aircraft altitude, kft (site 1300 m)")
    plt.colorbar(im, ax=axs, label="Least source power, kW")
    fig.suptitle("35 m offset Cassegrain: power over the envelope (black line = 85 kW, dotted = 20° limit)",
                 fontsize=11)
    save(fig, "4_power_vs_envelope.png")


def fig_covpower(S):
    d = load("covpower/covpower.json")
    if not d:
        return
    fig, ax = plt.subplots(figsize=(7, 4.0))
    cols = {(75, 20.0): C_OC, (75, 0.0): C_CA, (65, 10.0): C_H1, (55, 0.0): C_OG}
    S["covpower"] = []
    for r in d:
        if r["heading_deg"] == 90 and r["alt_kft"] == 55:
            continue
        c = cols[(r["alt_kft"], r["slant_deg"])]
        ax.plot(r["P_kW"], r["coverage_pct"], color=c, ls="-" if r["heading_deg"] == 0 else "--", lw=1.4,
                label="%d kft, %g°, heading %d (least %.0f kW)" % (r["alt_kft"], r["slant_deg"], r["heading_deg"],
                                                                  r["least_kW"]))
        P, C = np.array(r["P_kW"]), np.array(r["coverage_pct"])
        S["covpower"].append(dict(alt=r["alt_kft"], slant=r["slant_deg"], heading=r["heading_deg"], least=r["least_kW"],
                                  cov_at_85=float(C[np.argmin(abs(P - 85))])))
    ax.axhline(80, color=C_GREY, lw=0.8)
    ax.axvline(CAP, color="crimson", ls="--", lw=1)
    ax.set_xlim(40, 120)
    ax.set_ylim(0, 102)
    ax.set_xlabel("Source power, kW (sub held at that case's least-power setting)")
    ax.set_ylabel("Wing cells in 25–40 W/m², %")
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    ax.set_title("Coverage against source power, 35 m offset Cassegrain", fontsize=10)
    save(fig, "5_coverage_vs_power.png")


def main():
    S = {}
    for f in (fig_type, fig_diameter, fig_horn, fig_map, fig_covpower):
        try:
            f(S)
        except Exception as e:                       # one missing / partial sweep must not stop the others
            print("skip %s: %r" % (f.__name__, e))
    rep = load("repoint/repoint.json")
    if rep:
        S["repoint"] = rep["rows"]
    json.dump(S, open(os.path.join(OUT, "summary.json"), "w"), indent=1, default=float)
    print(json.dumps({k: (v if k in ("type",) else "...") for k, v in S.items()}, indent=1, default=float))


if __name__ == "__main__":
    main()
