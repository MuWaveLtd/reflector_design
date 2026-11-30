"""Clean design-review plots at 20 deg slant only (55-75 kft, site 1300 m): worst-case source power per antenna type
and against main dish diameter, for wing heading 0 (span along the slant) and 90 (span across).

    python -m validation.design_review_figures20  ->  designs/design_review/figures20/*.png, summary20.json
"""
import glob
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                               # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "designs", "design_review")
FIG = os.path.join(OUT, "figures20")
CAP = 85.0
H0, H90 = "#1f5f8b", "#c4622d"
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})


def j(p):
    return json.load(open(os.path.join(OUT, p)))


def w20(rows, h):
    return max(r["kW"] for r in rows if r["slant_deg"] == 20.0 and r["heading_deg"] == h)


def best35(prefix, typefile, obj):
    """35 m design with whichever horn already run (type sweep or diameter sweep) has the lower worst case."""
    cands = [j("type/%s_H2_%s.json" % (typefile, obj))["rows"]]
    folder = os.path.join(OUT, "diameter20%s" % ("_robust" if obj == "robust" else ""))
    cands += [json.load(open(f))["rows"] for f in glob.glob(os.path.join(folder, "%s_D35_*.json" % prefix))]
    return min(([w20(r, 0), w20(r, 90)] for r in cands), key=max)


def og_best(obj):
    return best35("OG", "OG", obj)


def bars(S, obj, fname, title):
    rep = {(r["alt_kft"], r["heading_deg"]): r for r in j("repoint/repoint.json")["rows"] if r["slant_deg"] == 20.0}
    key = "repoint_least_kW" if obj == "least_power" else "repoint_robust_kW"
    oc = j("type/OC_H2_%s.json" % obj)["rows"]
    oc_rep = [rep[(r["alt_kft"], 90)][key] if (r["alt_kft"], 90) in rep else r["kW"]
              for r in oc if r["slant_deg"] == 20.0 and r["heading_deg"] == 90]
    items = [("Offset Cassegrain\n(mount re-pointed)", w20(oc, 0), max(oc_rep)),
             ("Offset Gregorian", *og_best(obj)),
             ("Axisymmetric\nCassegrain", *best35("CASS", "CASS", obj))]
    S[obj] = [dict(design=n.replace("\n", " "), h0=a, h90=b) for n, a, b in items]
    fig, ax = plt.subplots(figsize=(9, 4.8))
    x = range(len(items))
    for dx, idx, c, lab in ((-0.2, 1, H0, "Wing along slant (heading 0)"), (0.2, 2, H90, "Wing across slant (heading 90)")):
        v = [it[idx] for it in items]
        ax.bar([i + dx for i in x], v, 0.38, color=c, label=lab)
        for i, y in zip(x, v):
            ax.text(i + dx, y + 1.5, "%.0f" % y, ha="center", fontsize=10)
    ax.axhline(CAP, color="k", ls="--", lw=1)
    ax.annotate(" 85 kW\n source", (1.0, CAP), xycoords=("axes fraction", "data"), va="center", fontsize=9)
    ax.set_xticks(list(x))
    ax.set_xticklabels([it[0] for it in items])
    ax.set_ylabel("Worst-case source power, kW")
    ax.set_ylim(0, max(max(it[1], it[2]) for it in items) * 1.3)
    ax.set_title(title, fontsize=12)
    ax.legend(frameon=False, loc="upper left", fontsize=9, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, fname), dpi=150)
    plt.close(fig)


def diameter(S, folder="diameter20", rkey="repoint_least_kW", fname="diameter_20deg.png", what="least source power, no margin"):
    rows = [json.load(open(f)) for f in glob.glob(os.path.join(OUT, folder, "*.json"))]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.8), sharey=True)
    S[folder] = []
    col = dict(offset_cassegrain=H0, offset_gregorian=H90, cassegrain="#5b8c3a")
    for ant, lab, mk in (("offset_cassegrain", "Offset Cassegrain (re-pointed)", "o"), ("offset_gregorian", "Offset Gregorian", "s"),
                         ("cassegrain", "Axisymmetric Cassegrain", "^")):
        best = {}
        rp = {}
        if ant == "offset_cassegrain":               # chosen 12 dB horn, with mount re-pointing at 55-65 kft
            reps = json.load(open(os.path.join(OUT, "repoint", "repoint_by_D.json")))
            reps += [dict(r, D=35.0) for r in j("repoint/repoint.json")["rows"] if r["slant_deg"] == 20.0]
            rp = {(r["D"], round(r["alt_kft"]), r["heading_deg"]): r[rkey] for r in reps}
        for r in rows:
            if r["antenna"] != ant or (rp and r["choice"][1] != 12.0):
                continue
            if rp:
                r = dict(r)
                for h in (0, 90):
                    r["worst_h%d_kW" % h] = max(min(x["kW"], rp.get((r["D"], round(x["alt_kft"]), h), 1e9))
                                                for x in r["rows"] if x["heading_deg"] == h)
            k = max(r["worst_h0_kW"], r["worst_h90_kW"])     # one design per D: the horn with the best worst case
            if r["D"] not in best or k < best[r["D"]][0]:
                best[r["D"]] = (k, r)
        if not best:
            continue
        Ds = sorted(best)
        for ax, h in zip(axs, (0, 90)):
            v = [best[D][1]["worst_h%d_kW" % h] for D in Ds]
            ax.plot(Ds, v, marker=mk, color=col[ant], lw=2, label=lab)
        S[folder] += [dict(design=lab, D=D, horn=best[D][1]["choice"], h0=best[D][1]["worst_h0_kW"],
                               h90=best[D][1]["worst_h90_kW"]) for D in Ds]
    for ax, h in zip(axs, (0, 90)):
        ax.axhline(CAP, color="k", ls="--", lw=1)
        ax.text(40, CAP + 1.5, "85 kW source", ha="right", fontsize=9)
        ax.set_xlabel("Main dish diameter, m")
        ax.set_title("Wing %s the slant (heading %d)" % ("along" if h == 0 else "across", h), fontsize=11)
        ax.set_xticks([30, 32.5, 35, 37.5, 40])
        ax.grid(axis="y", alpha=0.3)
    fig2, ax2 = plt.subplots(figsize=(8, 4.8))
    for ant, lab, mk in (("Offset Cassegrain (re-pointed)", "Offset Cassegrain (chosen)", "o"),
                         ("Offset Gregorian", "Offset Gregorian", "s"), ("Axisymmetric Cassegrain", "Axisymmetric Cassegrain", "^")):
        pts = sorted((d["D"], max(d["h0"], d["h90"])) for d in S[folder] if d["design"] == ant)
        if pts:
            c = {"o": H0, "s": "#8a8f94", "^": "#5b8c3a"}[mk]
            ax2.plot(*zip(*pts), marker=mk, color=c, lw=3 if mk == "o" else 1.8, ms=8 if mk == "o" else 6, label=lab)
    ax2.axhline(CAP, color="crimson", ls="--", lw=1.2)
    ax2.text(30, CAP + 0.8, "85 kW source", ha="left", fontsize=9, color="crimson")
    ax2.set_xlabel("Main dish diameter, m")
    ax2.set_ylabel("Worst-case source power, kW")
    ax2.set_xticks([30, 32.5, 35, 37.5, 40])
    ax2.grid(axis="y", alpha=0.3)
    ax2.legend(frameon=False, fontsize=10)
    ax2.set_title("20° slant, 55–75 kft, worst of both wing headings (%s)" % what, fontsize=11)
    fig2.tight_layout()
    fig2.savefig(os.path.join(FIG, fname.replace(".png", "_worst.png")), dpi=150)
    plt.close(fig2)
    axs[0].set_ylabel("Worst-case source power, kW")
    axs[0].legend(frameon=False, fontsize=9)
    fig.suptitle("20° slant, 55–75 kft: worst-case source power vs main dish diameter (%s)" % what, fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, fname), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    S = {}
    bars(S, "least_power", "types_20deg_least.png", "35 m dish, 20° slant, 55–75 kft: least source power (no margin)")
    bars(S, "robust", "types_20deg_robust.png", "35 m dish, 20° slant, 55–75 kft: with ±0.25 dB power margin")
    diameter(S)
    if os.path.isdir(os.path.join(OUT, "diameter20_robust")):
        diameter(S, "diameter20_robust", "repoint_robust_kW", "diameter_20deg_robust.png", "with ±0.25 dB margin")
    json.dump(S, open(os.path.join(OUT, "summary20.json"), "w"), indent=1, default=float)
    print(json.dumps(S, indent=1, default=float))
