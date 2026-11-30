"""Effect of the slant angle psi on a level (horizontal) rectenna: density x cos(psi), footprint stretched 1/cos(psi)
along the slant direction (x). Left: both as % against psi. Right: the 20 km CSV's x cut projected onto the level plane
(S cos psi at X = x / cos psi) for several psi, with the 25-40 W/m^2 band.

    python -m validation.slant_effect_plot      -> report/figures/phase3/35m_offset_cassegrain_15-30km/slant_effect.png
"""
import math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reflector_design.validation.csv_heatmaps import read

DIR = os.path.join("report", "figures", "phase3", "35m_offset_cassegrain_15-30km")
CSV = os.path.join(DIR, "rectenna_density_csv", "phase3_powerdensity_20000m.csv")
BLUE, ORANGE = "#2a78d6", "#eb6834"
RAMP = ["#0d366b", "#184f95", "#2a78d6", "#6da7ec", "#b7d3f6"]          # sequential: darker = steeper slant
INK, MUTED = "#1f1f1e", "#6b6a64"


def main():
    psi = np.linspace(0, 35, 351)
    c = np.cos(np.radians(psi))
    drop, stretch = 100 * (1 - c), 100 * (1 / c - 1)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.5, 5.2), gridspec_kw=dict(width_ratios=[1, 1.15]))
    for lo, hi, col, txt in ((0, 10, "#e9f5ec", "negligible\n< 1.5 %"), (10, 15, "#fdf3dc", "marginal"),
                             (15, 35, "#fbe4dc", "re-optimise sub setting and power")):
        a1.axvspan(lo, hi, color=col, lw=0)
        a1.text((lo + hi) / 2, 21.3, txt, ha="center", va="top", fontsize=8.5, color=MUTED)
    a1.plot(psi, stretch, color=ORANGE, lw=2)
    a1.plot(psi, drop, color=BLUE, lw=2)
    a1.text(23.5, 100 * (1 / math.cos(math.radians(25)) - 1) + 0.8, "footprint stretch  1/cos ψ − 1", color=INK,
            ha="right", fontsize=9, rotation=28)
    a1.text(26.5, 100 * (1 - math.cos(math.radians(25))) - 1.6, "density drop  1 − cos ψ", color=INK, ha="left",
            fontsize=9, rotation=24)
    for p in (5, 10, 15, 20, 30):
        k = int(p * 10)
        a1.plot([p, p], [drop[k], stretch[k]], color=MUTED, lw=0.6, ls=":")
        a1.plot(p, drop[k], "o", ms=5, color=BLUE, mec="white", mew=1.2)
        a1.plot(p, stretch[k], "o", ms=5, color=ORANGE, mec="white", mew=1.2)
        a1.text(p + 0.4, stretch[k] + 0.35, "%.1f %%" % stretch[k], fontsize=7.5, color=MUTED)
        a1.text(p + 0.4, drop[k] - 1.0, "%.1f %%" % drop[k], fontsize=7.5, color=MUTED)
    a1.set(xlim=(0, 35), ylim=(0, 22), xlabel="slant angle ψ from vertical (°)", ylabel="change on the level wing (%)")
    a1.set_title("Density drop vs footprint stretch along the slant direction", fontsize=10.5, loc="left")
    sec = a1.secondary_xaxis("top", functions=(lambda p: 20 * np.sin(np.radians(p)), lambda o: np.degrees(np.arcsin(np.clip(o / 20, -1, 1)))))
    sec.set_xlabel("horizontal offset at 20 km slant range (km)", fontsize=8.5, color=MUTED)
    sec.tick_params(labelsize=8, colors=MUTED)

    meta, S, g = read(CSV)
    cut = S[len(g) // 2]
    a2.axhspan(25, 40, color="#e9f5ec", lw=0)
    a2.text(-44, 39.3, "25–40 W/m² band", fontsize=8.5, color=MUTED, va="top")
    for p, col in zip((0, 10, 15, 20, 30), RAMP):
        cp = math.cos(math.radians(p))
        X, D = g / cp, cut * cp
        inb = X[D >= 25]
        a2.plot(X, D, color=col, lw=2, label="%2d°: peak %.1f W/m², ≥ 25 W/m² over %.1f m" % (p, D.max(), inb.max() - inb.min()))
    a2.legend(loc="lower center", bbox_to_anchor=(0.5, 0.02), fontsize=8, frameon=True, framealpha=0.95, edgecolor="#e4e3df",
              title="slant angle ψ", title_fontsize=8)
    a2.set(xlim=(-45, 45), ylim=(0, 42), xlabel="distance along the slant direction on the level wing (m)",
           ylabel="incident density on the level wing (W/m²)")
    a2.set_title("20 km beam on a level wing: cut along the slant direction (y cut unchanged)", fontsize=10.5, loc="left")
    for a in (a1, a2):
        a.grid(color="#e4e3df", lw=0.6)
        a.set_axisbelow(True)
        for s in ("top", "right"):
            a.spines[s].set_visible(a is a1 and s == "top")
        a.tick_params(labelsize=8.5)
    fig.tight_layout()
    out = os.path.join(DIR, "slant_effect.png")
    fig.savefig(out, dpi=130, bbox_inches="tight")
    assert abs(drop[150] - 100 * (1 - math.cos(math.radians(15)))) < 1e-9     # self-check of the sampling
    print("wrote", out)


if __name__ == "__main__":
    main()
