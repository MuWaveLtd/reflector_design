"""Power density on the level rectenna computed by PyPO for the 35 m offset Cassegrain SCALE MODEL (validation/pypo_crosscheck.py).
Run at scale s (antenna x s, range x s^2) and mapped back: x_full = x_s / s, density_full = density_s * s^2 * horn_W.
The scale model keeps the sub moves at full size, so a large refocus move (55 kft: 325 mm) is relatively 4x larger on the
scaled dish and skews/spreads the spot: these maps are a PyPO-vs-package-PO check on identical inputs, NOT the full-scale
rectenna density (that is the design map, confirmed by full-scale PO to 1-2 %: designs/compare35_newphysics/fullscale_po_oc.log).
The rectenna is level (never tilted): the beam-plane field is put on the horizontal surface with the package's slant
convention (Rectenna.project): radial (elevation-plane, x) axis / cos(psi), density x surface_factor. No lossf applied.

    python -m validation.pypo_rectenna_map [scale]      -> validation/pypo_setup/pypo_rectenna_*.png
"""
import math, os, sys
import numpy as np
import matplotlib

from reflector_design.beamdesign import em
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reflector_design.validation import pypo_crosscheck as X
from reflector_design.beamdesign import po_dual

OUT = os.path.join("validation", "pypo_setup")
ROWS = {15592.8: "55 kft", 21652.6: "75 kft"}


def one(s, R, n=61):
    d, geo, g, fp = X.build(s)
    r = {round(o["range_m"], 1): o for o in d["operating"]}[R]
    T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
    half = 0.75 * max(geo.D, em.cfg.lam * R / geo.D) * s
    xs, ys = g.H + np.linspace(-half, half, n), np.linspace(-half, half, n)
    py = X.pypo_run(g, fp, T, (xs, ys, g.z_ap + R * s * s))
    pts = py["points"]
    E, _, Pf, _ = po_dual.near_field(g, po_dual.horn_feed(fp), X.POL, pts, T, source="aperture", fp=fp)
    k = s * s * r["horn_W"]                                            # W/m^2 at full scale per (W/m^2 per feed W) at scale s
    dp = (py["dens"] * k).reshape(n, n)                                # PyPO grid: index [ix, iy] (gridsize = [len(xs), len(ys)])
    db = (np.sum(np.abs(E) ** 2, 1) / (2 * X.ETA) / Pf * k).reshape(n, n)
    xf = (pts[:, 0].reshape(n, n) - g.H) / s / math.cos(math.radians(r["incidence_deg"]))   # level surface, radial axis
    dp, db = dp * r["surface_factor"], db * r["surface_factor"]
    yf = pts[:, 1].reshape(n, n) / s
    assert np.allclose(pts[:, 0].reshape(n, n)[:, 0], xs), "unexpected PyPO grid ordering"
    return r, xf, yf, dp, db


def main(s=0.25):
    os.makedirs(OUT, exist_ok=True)
    summary = {}
    for R, lab in ROWS.items():
        r, xf, yf, dp, db = one(s, R)
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.6))
        m = a1.pcolormesh(xf, yf, dp, shading="auto", cmap="viridis")
        cs = a1.contour(xf, yf, dp, levels=[25, 35], colors=["w", "r"], linewidths=1.2)
        a1.clabel(cs, fmt="%d W/m²", fontsize=8)
        fig.colorbar(m, ax=a1, label="incident power density (W/m²)")
        a1.set_aspect("equal"); a1.set_xlabel("x on the level rectenna, radial (m)"); a1.set_ylabel("y (m)")
        a1.set_title("PyPO scale model: %s (slant %.1f km), sub move (%.0f, %.0f) mm, horn %.1f kW"
                     % (lab, R / 1e3, r["sub_dx_mm"], r["sub_dz_mm"], r["horn_W"] / 1e3), fontsize=9)
        n = dp.shape[0]
        a2.plot(xf[:, n // 2], dp[:, n // 2], "C0", label="PyPO, x cut")
        a2.plot(xf[:, n // 2], db[:, n // 2], "C0--", label="package PO, x cut")
        a2.plot(yf[n // 2], dp[n // 2], "C1", label="PyPO, y cut")
        a2.plot(yf[n // 2], db[n // 2], "C1--", label="package PO, y cut")
        w = r["map"]["wide"]; W = np.array(w["S_W_m2"]); c = math.cos(math.radians(r["incidence_deg"]))
        i0, j0 = np.unravel_index(W.argmax(), W.shape)
        a2.plot(np.array(w["x_m"]) / c, W[:, j0], "k:", label="design, full scale (x cut)")
        a2.plot(w["y_m"], W[i0], "0.5", ls=":", label="design, full scale (y cut)")
        a2.set_xlim(xf[0, 0], xf[-1, 0])
        a2.axhspan(25, 35, color="g", alpha=0.12, label="25–35 W/m² band")
        a2.set_xlabel("distance from beam axis (m)"); a2.set_ylabel("W/m²"); a2.grid(alpha=0.3); a2.legend(fontsize=8)
        core = dp >= 0.5 * dp.max()
        rms = 100 * math.sqrt(np.mean((dp - db)[core] ** 2)) / dp[core].mean()
        a2.set_title("centre cuts, PyPO vs package PO (rms diff %.2f %% over the -3 dB core)" % rms, fontsize=9)
        fig.suptitle("35 m offset Cassegrain, level rectenna (incidence %.1f deg): PyPO on the x%.2f scale model mapped to full size; "
                     "dotted = the design's full-scale density" % (r["incidence_deg"], s), fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, "pypo_rectenna_%s.png" % lab.replace(" ", "")), dpi=130)
        plt.close(fig)
        summary[lab] = dict(peak_W_m2=round(float(dp.max()), 2), rms_vs_package_pct=round(rms, 2))
        print(lab, summary[lab], flush=True)
    return summary


if __name__ == "__main__":
    main(float(sys.argv[1]) if len(sys.argv) > 1 else 0.25)
