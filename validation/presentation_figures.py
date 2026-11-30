"""Presentation figures (report/figures/present_*.png) for the validated Phase 1 and Phase 3 dual-reflector results.

1. Phase 1: vector-PO power density on and around the 1 m x 1 m rectenna at 15 m (offset Gregorian 0.8 m, conical
   TE11 LHCP horn with its mouth field as the source, sub at the PO-optimised setting, 190 W source).
2. Phase 3: the fixed-focus 30 m offset Gregorian, beam-plane density at the nearest and farthest altitude (GO +
   Fresnel at fixed focus, validated by the scaled PO check).
3. Validation: GO vs PO (a) gain change for a sub move against reflector size, (b) Phase 3 scaled fixed-focus error.
"""
import json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap

OUT = "report/figures"
P1 = "designs/v4_phase1_1m_5-25m_200W/offset_gregorian"
P3 = "designs/v4_phase3_fixed_focus_duals/offset_gregorian"
BAND = (25.0, 35.0)


def band_plot(ax, x, y, S, title, outline=None):
    lev = [0, 5, 10, 15, 20, 25, 35, 45, 60, 80]
    S = np.minimum(S, 79.9)
    cols = ["#f2f2f2", "#dbe7f3", "#b5cde6", "#8cb1d8", "#5f8fc4", "#2e9e5b", "#f0a830", "#e0633a", "#a8322a"]
    cm = ListedColormap(cols)
    im = ax.pcolormesh(x, y, S.T, cmap=cm, norm=BoundaryNorm(lev, cm.N), shading="auto")
    ax.contour(x, y, S.T, levels=list(BAND), colors="k", linewidths=0.8)
    if outline is not None:
        ax.plot(*outline, color="k", lw=1.6)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=10)
    return im


def phase1(folder=P1, R=15.0, T=(69.25e-3, 0.0, -38.87e-3), pw=153.2, inband=94.8, name="present_phase1_dual_15m.png"):
    from reflector_design.validation.phase1_dual_po import _setup
    d, spec, geo, fp, rect, lossC, ua, po_dual, em = _setup(folder)
    xs = np.linspace(-0.9, 0.9, 73)
    Xg, Yg = np.meshgrid(xs, xs, indexing="ij")
    pts = np.stack([geo.H + Xg.ravel(), Yg.ravel(), np.full(Xg.size, geo.z_ap + R)], axis=-1)
    E, H, Pf, n = po_dual.near_field(geo, po_dual.horn_feed(fp), "lhcp", pts, T, source="aperture", fp=fp)
    S = (0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf).reshape(Xg.shape) * lossC * pw
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    sq = ([-0.5, 0.5, 0.5, -0.5, -0.5], [-0.5, -0.5, 0.5, 0.5, -0.5])
    src = pw * 10 ** (spec.line_loss_db / 10)
    im = band_plot(ax, xs, xs, S, "Phase 1: %.1f m offset Gregorian at %.0f m, %.0f W source\n(vector physical optics, LHCP conical TE11 horn)"
                   % (d["dish_diameter_m"], R, src), sq)
    cb = fig.colorbar(im, ax=ax, ticks=[0, 5, 10, 15, 20, 25, 35, 45, 60, 80])
    cb.set_label("power density (W/m²); green = 25–35 band")
    ax.set_xlabel("x (m)  [offset plane]")
    ax.set_ylabel("y (m)")
    ax.text(0, -0.82, "rectenna 1 m × 1 m: %.1f %% of cells in band" % inband, ha="center", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, name), dpi=160)
    plt.close(fig)


def phase3():
    d = json.load(open(P3 + "/design.json", encoding="utf-8"))
    rows = sorted(d["operating"], key=lambda r: r["range_m"])
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 4.4))
    for ax, r in zip(axs, (rows[0], rows[-1])):
        m = r["map"]
        x, y, S = np.asarray(m["x_m"]), np.asarray(m["y_m"]), np.asarray(m["S_W_m2"])
        S = S if S.shape == (len(x), len(y)) else S.T
        w, hgt = d["spec"]["rectenna_side_m"], d["spec"]["rectenna_height_m"]
        c = math.cos(math.radians(r.get("incidence_deg", 0.0)))      # the strip's long axis is foreshortened slightly
        box = ([-w / 2, w / 2, w / 2, -w / 2, -w / 2], [-hgt * c / 2, -hgt * c / 2, hgt * c / 2, hgt * c / 2, -hgt * c / 2])
        im = band_plot(ax, x, y, S, "%.0f kft altitude, slant range %.1f km\n%.0f %% of rectenna in band, source %.1f kW"
                       % (r.get("altitude_m", 0) / 0.3048 / 1e3, r["range_m"] / 1e3, r["inband_pct"], r["source_W"] / 1e3), box)
        ax.set_xlabel("x (m, beam plane)")
        ax.set_ylabel("y (m)")
    fig.colorbar(im, ax=axs, label="power density (W/m²); green = 25–35 band", ticks=[0, 5, 10, 15, 20, 25, 35, 45, 60, 80])
    fig.suptitle("Phase 3: 30 m offset Gregorian, fixed focus, 98.8 kW source", fontsize=11)
    fig.savefig(os.path.join(OUT, "present_phase3_dual.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def validation():
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.8))
    size = [6, 12, 24]
    go = [-1.26, -0.69, -0.42]
    po = [-0.29, -0.28, -0.26]
    ax = axs[0]
    ax.plot(size, go, "o-", label="ray tracing (GO)")
    ax.plot(size, po, "s-", label="physical optics")
    ax.set_xscale("log")
    ax.set_xticks(size)
    ax.set_xticklabels([str(s) for s in size])
    ax.minorticks_off()
    ax.set_xlabel("subreflector size (λ)")
    ax.set_ylabel("gain change for a 15 mm sub move (dB)")
    ax.set_title("Moved sub: GO overstates defocus\nfor small subs (converges as size grows)", fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    ax = axs[1]
    sub = [18.1, 24.1, 144.9]
    err = [4.48, 3.83, None]
    ax.plot(sub[:2], err[:2], "o-", label="measured (scaled PO)")
    k = np.mean([e * s for e, s in zip(err[:2], sub[:2])])
    ss = np.linspace(15, 160, 50)
    ax.plot(ss, k / ss, "--", color="gray", label="∝ 1/size trend")
    ax.plot([144.9], [k / 144.9], "D", color="#2e9e5b", label="Phase 3 full size (%.1f %%)" % (k / 144.9))
    ax.set_xlabel("subreflector size (λ)")
    ax.set_ylabel("GO+Fresnel vs PO, rms (%)")
    ax.set_title("Fixed focus: Phase 3 Gregorian error\n(scaled vector-PO check)", fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "present_validation.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    validation()
    phase3()
    phase1()
    print("ok")
