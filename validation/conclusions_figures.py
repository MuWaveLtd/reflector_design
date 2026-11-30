"""Summary figure for report/CONCLUSIONS.md: how far the fast design model (GO ray trace + Fresnel) is from vector
physical optics when the subreflector is moved, from the scaled-PO logs.

    python -m validation.conclusions_figures
Output: report/figures/conclusions/po_vs_ray_sub_moves.png
"""
import json, math, os
from reflector_design.validation.presentation_results import _fig, _save
from reflector_design.beamdesign.plot_export import PALETTE

LOGS = [  # log, label, subreflector size at the scale run (wavelengths)
    ("designs/presentation_oct/scaledpo_refocus_s025.log", "35 m offset Gregorian, 1/4 scale (sub 17 λ)", 0),
    ("designs/presentation_oct/scaledpo_refocus_s033.log", "35 m offset Gregorian, 1/3 scale (sub 22.5 λ)", 1),
    ("designs/tradeoff_25-40/scaledpo_oc35_refocus_s025.log", "35 m offset Cassegrain, 1/4 scale (sub 34 λ)", 3),
]
OUT = os.path.join("report", "figures", "conclusions")


def main():
    fig, ax, ctx = _fig(wide=False, size=(8.6, 5.6))
    for path, label, c in LOGS:
        if not os.path.exists(path):
            continue
        pts = [json.loads(l) for l in open(path, encoding="utf-8") if l.startswith("{")]
        mv = [math.hypot(*p["sub_move_mm"]) for p in pts]
        err = [p["rms_diff_pct"] for p in pts]
        ax.plot(mv, err, "o", ms=9, color=PALETTE[(c + 1) % len(PALETTE)], label=label)
        alt = {15592.8: 55, 17105.3: 60, 18619.7: 65, 20135.6: 70, 21652.6: 75}
        labels = {}
        for m, e, p in zip(mv, err, pts):                     # merge labels of coincident points
            key = (round(m, 1), round(e, 0))
            labels.setdefault(key, [m, e, []])[2].append(alt.get(round(p["range_full_m"], 1), 0))
        for m, e, a in labels.values():
            ax.annotate(", ".join("%d" % v for v in sorted(a)) + " kft", (m, e), xytext=(7, -14) if 75 in a else (7, 5),
                        textcoords="offset points", fontsize=8.5)
    ax.axhspan(0, 2, color="#009E73", alpha=0.12, label="Within 2 %")
    ax.set_xlabel("Subreflector move |T| (mm)")
    ax.set_ylabel("RMS density difference, PO vs ray model (%)")
    ax.set_title("Scaled PO check of moved subreflectors (an upper bound: the scaled sub is smaller in wavelengths)",
                 fontsize=10, loc="left")
    import matplotlib.ticker as mt
    ax.set_xscale("log")
    ax.set_xlim(8, 400)
    ax.xaxis.set_major_locator(mt.FixedLocator([10, 20, 50, 100, 200]))
    ax.xaxis.set_major_formatter(mt.FormatStrFormatter("%g"))
    ax.xaxis.set_minor_formatter(mt.NullFormatter())
    ax.set_ylim(0, 18)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8.5, loc="upper left")
    os.makedirs(OUT, exist_ok=True)
    _save(fig, os.path.join(OUT, "po_vs_ray_sub_moves.png"))
    ctx.__exit__(None, None, None)
    print("wrote", os.path.join(OUT, "po_vs_ray_sub_moves.png"))


if __name__ == "__main__":
    main()
