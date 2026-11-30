"""Heat maps and radial cuts of the horn-optimised 35 m offset Cassegrain at the lowest (55 kft) and highest (75 kft)
altitude, in the GUI's plot style (beamdesign.plot_export): power density on the level rectenna plane with the
rectenna panel outlines, the -3 / -10 dB contours of the beam peak and the 25 W/m^2 line.

Design: report/OPTIMISER.md (35 m, horn 18.09 deg / 11.24 dB / S 0.05, trial 18, global search, re-pointing <= 150 m).
Run from the repo root: python -m validation.oc35_opt_maps [slant_deg]   (output: $OC35_MAPS_OUT or designs/oc35_opt_maps)
"""
import os
import sys
import warnings

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
OUT = os.environ.get("OC35_MAPS_OUT") or os.path.join(ROOT, "designs", "oc35_opt_maps")
CHOICE = (18.09, 11.24, 0.05, 18)
ALTS_KFT = (55, 75)
HEADINGS = (0.0, 90.0)
S_LOW = 25.0


def compute(slant):
    from reflector_design.validation import horn_opt_sweep as H
    from reflector_design.beamdesign import designer
    spec = H.make_spec(slant_ranges_m=[round(H.range_m(k, slant), 1) for k in ALTS_KFT], slant_angles_deg=[slant],
                       rectenna_headings_deg=list(HEADINGS), workers=1, repoint_max_m=150.0, **H.BOX)
    return designer._operate(spec, 35.0, CHOICE, keep_profiles=True)[4]["rows"]


def render(rows, slant, out):
    import numpy as np
    from reflector_design.beamdesign import plot_export as pe
    os.makedirs(out, exist_ok=True)
    ranges = sorted({r["range_m"] for r in rows})
    for r in rows:
        kft = ALTS_KFT[ranges.index(r["range_m"])]
        tag = "%dkft_slant%g_heading%g" % (kft, slant, r["heading_deg"])
        what = "%d kft, slant %g°, heading %g°: %.1f kW, aim shift %.0f m" % (
            kft, slant, r["heading_deg"], r["source_W"] / 1e3, r["aim_dx_m"])
        m = r["map"]["wide"]
        xs, ys, S = m["x_m"], m["y_m"], np.asarray(m["S_W_m2"])
        peak = float(S.max())
        # zoom: window just outside the -10 dB contour (and the wing)
        hit = np.argwhere(S >= peak / 10)
        reach = max(abs(np.asarray(xs)[hit[:, 0]]).max(), abs(np.asarray(ys)[hit[:, 1]]).max())
        wing = max(abs(v) for o in (r["panel_footprints"] and [p["pts"] for p in r["panel_footprints"]] or [r["footprint"]])
                   for pt in o for v in pt)
        half_win = 1.12 * max(reach, wing)
        xi = [i for i, x in enumerate(xs) if abs(x) <= half_win]
        yj = [j for j, y in enumerate(ys) if abs(y) <= half_win]
        xs, ys, S = [xs[i] for i in xi], [ys[j] for j in yj], S[np.ix_(xi, yj)]
        outlines = [p["pts"] for p in r["panel_footprints"]] or [r["footprint"]]
        spec = dict(kind="heatmap", x=xs, y=ys, values=S.tolist(), vmin=0, vmax=peak, peak=peak, mode="continuous",
                    outlines=outlines, title="Power density, " + what, xlabel="x (m) from rectenna centre",
                    ylabel="y (m)")
        fig = pe._figure(pe._normalise(spec))
        ax = fig.axes[0]
        if S.min() < S_LOW < peak:
            cs = ax.contour(xs, ys, S.T, levels=[S_LOW], colors="#00d5ff", linewidths=1.4)
            for t in ax.clabel(cs, fmt={S_LOW: "25 W/m²"}, inline=True, fontsize=10):
                t.set_color("#00d5ff")
        fig.savefig(os.path.join(out, "heatmap_%s.png" % tag), dpi=pe.SAVE_DPI, bbox_inches="tight", facecolor="white")
        px = [p[0] for o in outlines for p in o]
        py = [p[1] for o in outlines for p in o]
        long_x = (max(px) - min(px)) >= (max(py) - min(py))       # heading 0: wing along x; heading 90: along y
        cx_ = [[x, float(S[i, len(ys) // 2])] for i, x in enumerate(xs)]
        cy_ = [[y, float(S[len(xs) // 2, j])] for j, y in enumerate(ys)]
        long_pts, short_pts = (cx_, cy_) if long_x else (cy_, cx_)
        half = max(max(px) - min(px), max(py) - min(py)) / 2
        line = dict(kind="line", title="Density along the rectenna spans, " + what,
                    xlabel="distance from rectenna centre (m)",
                    series=[dict(name="along the wing (long span, %s)" % ("x" if long_x else "y"), pts=long_pts, marker=False),
                            dict(name="across the wing (short span, %s)" % ("y" if long_x else "x"), pts=short_pts,
                                 marker=False, dash=True)],
                    x=dict(min=min(xs), max=max(xs)), y=dict(min=0))
        fig = pe._figure(pe._normalise(line))
        ax = fig.axes[0]
        ax.axvspan(-half, half, color="grey", alpha=0.15, label="wing extent (long span)")
        ax.axhline(S_LOW, color="#d03b3b", linewidth=1.2, linestyle=":", label="25 W/m²")
        ax.axhline(peak / 2, color="grey", linewidth=0.8, linestyle=":", label="−3 dB of peak")
        ax.legend(loc="upper right")
        ax.set_ylabel("Power density (W/m²)")
        ax.set_xlabel("distance from rectenna centre (m)")
        fig.savefig(os.path.join(out, "cuts_%s.png" % tag), dpi=pe.SAVE_DPI, bbox_inches="tight", facecolor="white")
        print(tag, "peak %.1f W/m2, in-band %.1f %%, s_min %.1f s_max %.1f" % (peak, r["inband_pct"], r["s_min"], r["s_max"]),
              flush=True)


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    slant = float(sys.argv[1]) if len(sys.argv) > 1 else 0.0
    render(compute(slant), slant, OUT)
