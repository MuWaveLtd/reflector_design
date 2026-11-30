"""Plots for validation/horn_physics_benchmarks.json: pattern overlays (legacy / upgraded analytic / mode matching,
with the published widths marked), the Wade scatter against HFSS and an error summary.

    python -m validation.horn_physics_plots
"""
import json, os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SRC = os.path.join("validation", "horn_physics_benchmarks.json")
PAT = os.path.join("validation", "horn_physics", "patterns.json")
FIG = os.path.join("validation", "horn_physics")
STY = {"legacy": dict(color="#E69F00", ls="--", lw=1.6, label="legacy analytic"),
       "full": dict(color="#0072B2", ls="-", lw=1.6, label="upgraded analytic"),
       "mm": dict(color="#222222", ls="-", lw=2.4, alpha=0.75, label="mode matching")}


def overlays(cases, pats):
    th = np.asarray(pats["theta_deg"])
    for key, p in pats["patterns"].items():
        case = next((c for c in cases if "%s | %s" % (c["group"], c["case"]) == key), None)
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True, sharey=True)
        for ax, plane in zip(axs, ("E", "H")):
            for model, d in p.items():
                ax.plot(th, d[plane], **STY[model])
            if plane == "E":
                for model, d in p.items():
                    ax.plot(th, d["X"], color=STY[model]["color"], ls=":", lw=1.2)
            ref = case["ref"] if case else {}
            for k, lvl in (("hpbw_" + plane, -3), ("hpbw_" + {"E": "V", "H": "H"}[plane], -3), ("bw10_co", -10),
                           ("hpbw_HFSS", -3), ("bw20_mom", -20), ("fwhm_deg", -3)):
                if ref.get(k):
                    ax.plot([ref[k] / 2], [lvl], "v", color="#D55E00", ms=9, label="published %s" % k)
            ax.set_xlim(0, 90)
            ax.set_ylim(-50, 1)
            ax.grid(alpha=0.3)
            ax.set_xlabel("theta (deg)")
            ax.set_title("%s-plane co-pol%s" % (plane, " (dotted: 45-deg cross-pol)" if plane == "E" else ""), fontsize=10)
        axs[0].set_ylabel("dB re peak")
        h, l = axs[0].get_legend_handles_labels()
        h2, l2 = axs[1].get_legend_handles_labels()
        seen = {}
        for hh, ll in zip(h + h2, l + l2):
            seen.setdefault(ll, hh)
        axs[1].legend(seen.values(), seen.keys(), fontsize=8, loc="upper right")
        fig.suptitle(key + ("  (%s)" % case["solver"] if case else ""), fontsize=11)
        fig.savefig(os.path.join(FIG, "pattern_%s.png" % re.sub(r"[^A-Za-z0-9]+", "_", key).strip("_")), dpi=140)
        plt.close(fig)


def wade(cases):
    w = [c for c in cases if c["group"] == "Wade2006" and "error" not in c]
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.3), constrained_layout=True)
    for ax, (key, ref, lab) in zip(axs, (("directivity_dbi", "gain_dbi", "Gain (dBi)"), ("bw10_co", "bw10_co", "-10 dB width (deg)"),
                                         ("phase_centre_lam", "phase_centre_lam_inside", "Phase centre inside aperture (lambda)"))):
        allv = []
        for model in ("legacy", "full", "mm"):
            x = [c["ref"][ref] for c in w]
            y = [c["models"][model][key] for c in w]
            ax.plot(x, y, "o", ms=5, color=STY[model]["color"], alpha=0.8, label=STY[model]["label"])
            allv += x + y
        lo, hi = min(allv), max(allv)
        ax.plot([lo, hi], [lo, hi], "k-", lw=0.8)
        ax.set_xlabel("Wade 2006 HFSS")
        ax.set_ylabel("model")
        ax.set_title(lab, fontsize=10)
        ax.grid(alpha=0.3)
    axs[0].legend(fontsize=8)
    fig.suptitle("Wade 2006 dual-mode horns (44, HFSS): legacy vs upgraded analytic vs mode matching", fontsize=11)
    fig.savefig(os.path.join(FIG, "wade_scatter.png"), dpi=140)
    plt.close(fig)


def summary(S):
    labels = sorted({re.sub(r" \[.*\]", "", k) for k in S})
    fig, ax = plt.subplots(figsize=(10, 0.42 * len(labels) + 1.5), constrained_layout=True)
    for j, model in enumerate(("legacy", "full", "mm")):
        ys, xs = [], []
        for i, lab in enumerate(labels):
            v = S.get("%s [%s]" % (lab, model))
            if v:
                ys.append(i + (j - 1) * 0.25)
                xs.append(v["rms"])
        ax.barh(ys, xs, height=0.24, color=STY[model]["color"], label=STY[model]["label"])
    ax.set_yticks(range(len(labels)), labels, fontsize=9)
    ax.invert_yaxis()
    ax.set_xscale("log")
    ax.set_xlabel("RMS error against the published value (units in each label)")
    ax.grid(alpha=0.3, axis="x")
    ax.legend(fontsize=9, loc="lower right")
    fig.savefig(os.path.join(FIG, "error_summary.png"), dpi=140)
    plt.close(fig)


def main():
    d = json.load(open(SRC))
    os.makedirs(FIG, exist_ok=True)
    overlays(d["cases"], json.load(open(PAT)))
    wade(d["cases"])
    summary(d["summary"])
    print("wrote", FIG)


if __name__ == "__main__":
    main()
