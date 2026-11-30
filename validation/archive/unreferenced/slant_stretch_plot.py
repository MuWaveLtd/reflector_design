"""The footprint stretch of the slant on its own, for the 20 km Phase 3 beam: level-wing density S(x cos psi, y) WITHOUT
the cos psi density factor (not physical alone: it adds power; it isolates the geometric stretch along x).
Left: x cut, stretch only. Middle: the 25 W/m^2 contour in 2-D, stretch only. Right: width at >= 25 W/m^2 along x
against psi for stretch only, density drop only, and both (the real case).

    python -m validation.slant_stretch_plot      -> report/figures/phase3/35m_offset_cassegrain_15-30km/slant_stretch.png
"""
import math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reflector_design.validation.csv_heatmaps import read
from validation.slant_effect_plot import DIR, CSV, RAMP, INK, MUTED, BLUE, ORANGE

GREY = "#6b6a64"


def width25(x, d):
    """length along x where d >= 25 (linear interpolation at the two crossings)"""
    i = np.nonzero(d >= 25)[0]
    if not len(i):
        return 0.0
    a, b = i[0], i[-1]
    xa = np.interp(25, [d[a - 1], d[a]], [x[a - 1], x[a]])
    xb = np.interp(25, [d[b + 1], d[b]], [x[b + 1], x[b]])
    return xb - xa


def main():
    meta, S, g = read(CSV)
    cut = S[len(g) // 2]
    angles = (0, 10, 15, 20, 30)
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(17, 5.2), gridspec_kw=dict(width_ratios=[1.1, 0.9, 1]))

    a1.axhspan(25, 40, color="#e9f5ec", lw=0)
    a1.text(-44, 39.3, "25–40 W/m² band", fontsize=8.5, color=MUTED, va="top")
    for p, col in zip(angles, RAMP):
        c = math.cos(math.radians(p))
        a1.plot(g / c, cut, color=col, lw=2, label="%2d°: ≥ 25 W/m² over %.1f m" % (p, width25(g / c, cut)))
    a1.set(xlim=(-45, 45), ylim=(0, 42), xlabel="distance along the slant direction on the level wing (m)",
           ylabel="density (W/m²), stretch only")
    a1.set_title("Stretch only: same peak, wider along x", fontsize=10.5, loc="left")
    a1.legend(loc="lower center", fontsize=8, title="slant angle ψ", title_fontsize=8, edgecolor="#e4e3df")

    for p, col in zip(angles, RAMP):
        c = math.cos(math.radians(p))
        a2.contour(g / c, g, S, levels=[25], colors=[col], linewidths=2)
    a2.plot([], [], color=RAMP[0], lw=2, label="0°")
    a2.plot([], [], color=RAMP[-1], lw=2, label="30°")
    a2.set(xlim=(-20, 20), ylim=(-20, 20), aspect="equal", xlabel="x, slant direction (m)", ylabel="y (m)")
    a2.set_title("25 W/m² contour, stretch only\n(0° dark → 30° light): stretches in x only", fontsize=10.5, loc="left")

    psi = np.arange(0, 35.1, 0.5)
    w_st, w_dr, w_both = [], [], []
    for p in psi:
        c = math.cos(math.radians(p))
        w_st.append(width25(g / c, cut))
        w_dr.append(width25(g, cut * c))
        w_both.append(width25(g / c, cut * c))
    a3.plot(psi, w_st, color=ORANGE, lw=2)
    a3.plot(psi, w_dr, color=BLUE, lw=2)
    a3.plot(psi, w_both, color=INK, lw=2.4)
    a3.text(34.5, w_st[-1] + 0.3, "stretch only", color=INK, ha="right", va="bottom", fontsize=9)
    a3.text(34.5, w_dr[-1] - 0.4, "density drop only", color=INK, ha="right", va="top", fontsize=9)
    a3.text(34.5, w_both[-1] + 0.4, "both (the real case)", color=INK, ha="right", va="bottom", fontsize=9, weight="bold")
    for p in (15, 30):
        k = int(p * 2)
        for w in (w_st, w_dr, w_both):
            a3.plot(p, w[k], "o", ms=5, color=GREY, mec="white", mew=1.2)
            a3.text(p - 0.5, w[k], "%.1f" % w[k], fontsize=7.5, color=MUTED, ha="right", va="center")
    a3.set(xlim=(0, 35), xlabel="slant angle ψ (°)", ylabel="width along x with ≥ 25 W/m² (m)")
    a3.set_title("Which effect wins: width above the 25 W/m² floor", fontsize=10.5, loc="left")

    for a in (a1, a2, a3):
        a.grid(color="#e4e3df", lw=0.6)
        a.set_axisbelow(True)
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
        a.tick_params(labelsize=8.5)
    fig.suptitle("20 km beam on a level wing: the footprint stretch on its own (density factor cos ψ left out)", fontsize=12)
    fig.tight_layout()
    out = os.path.join(DIR, "slant_stretch.png")
    fig.savefig(out, dpi=130, bbox_inches="tight")
    assert abs(w_st[60] - w_st[0] / math.cos(math.radians(30))) < 0.05        # self-check: stretch scales width by 1/cos
    print("widths at 0/15/30 deg: stretch %.1f/%.1f/%.1f, drop %.1f/%.1f/%.1f, both %.1f/%.1f/%.1f m"
          % (w_st[0], w_st[30], w_st[60], w_dr[0], w_dr[30], w_dr[60], w_both[0], w_both[30], w_both[60]))
    print("wrote", out)


if __name__ == "__main__":
    main()
