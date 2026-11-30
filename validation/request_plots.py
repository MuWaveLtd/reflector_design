"""Presentation plots (MuWave / mplhep style of beamdesign.plot_export) for the October 2026 requested cases.

Phase 1 (vector physical optics, the conical TE11 LHCP horn's mouth field as the source, the sub at the PO-optimised
setting): power-density heat map on and around the 1 m x 1 m rectenna (continuous and in-band classes), and density
cuts through the centre along x (offset plane) and y, -/+ about the centre, with the band shaded.

Phase 3 (fixed-focus GO + Fresnel maps saved in design.json, the validated regime; wing-panel rectenna, level):
heat maps over the panel footprints at every altitude (continuous and band classes), and span / chord cuts through
the aim point at every altitude.

    python -m validation.request_plots phase1 <design folder> <range m> <sub_dx_mm> <sub_dz_mm> <horn_W> <tag>
    python -m validation.request_plots phase3 <design folder> <tag>
Outputs: report/figures/req_<tag>_*.png
"""
import json, os, sys
import numpy as np
from reflector_design.beamdesign.plot_export import _normalise, _figure

OUT = os.path.join("report", "figures")


def save(plot, name):
    fig = _figure(_normalise(plot))
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, name)
    fig.savefig(path, dpi=200)
    print("wrote", path)


def heat(x, y, S, title, band, outlines, tag, label):
    S = np.asarray(S, dtype=float)
    vmax = float(max(np.nanmax(S), band[1] * 1.15))
    common = dict(kind="heatmap", x=[float(v) for v in x], y=[float(v) for v in y], values=S.tolist(),
                  vmin=0.0, vmax=vmax, peak=float(np.nanmax(S)), band=list(band), outlines=outlines,
                  xlabel="x (m)", ylabel="y (m)")
    save(dict(common, title=title + " - power density", mode="continuous"), "req_%s_%s_heatmap.png" % (tag, label))
    save(dict(common, title=title + " - in-band map (%.0f-%.0f W/m²)" % band, mode="band"), "req_%s_%s_bands.png" % (tag, label))


def cuts(series, title, band, vlines, xlabel, tag, label, ymax=None):
    plot = dict(kind="line", title=title, xlabel=xlabel, ylabel="Power density (W/m²)",
                series=[dict(name=n, pts=[[float(a), float(b)] for a, b in zip(xs, ys)], marker=False) for n, xs, ys in series],
                band=dict(lo=band[0], hi=band[1]), vlines=vlines, y=dict(min=0.0, **({"max": ymax} if ymax else {})))
    save(plot, "req_%s_%s_cuts.png" % (tag, label))


def phase1(folder, R, dx_mm, dz_mm, horn_w, tag):
    from reflector_design.validation.phase1_dual_po import _setup
    d, spec, geo, fp, rect, lossC, ua, po_dual, em = _setup(folder)
    feed = po_dual.horn_feed(fp)
    T = (dx_mm / 1e3, 0.0, dz_mm / 1e3)
    band = (spec.s_lo, spec.s_hi)

    def density(px, py):
        pts = np.stack([geo.H + np.asarray(px), np.asarray(py), np.full(len(px), geo.z_ap + R)], axis=-1)
        E, H, Pf, n = po_dual.near_field(geo, feed, "lhcp", pts, T, source="aperture", fp=fp)
        return 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf * lossC * horn_w
    g = np.linspace(-0.9, 0.9, 73)
    X, Y = np.meshgrid(g, g, indexing="ij")
    S = density(X.ravel(), Y.ravel()).reshape(X.shape)
    sq = [[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]]
    src = horn_w * 10 ** (spec.line_loss_db / 10)
    title = "Phase 1: %.2g m offset Gregorian, %.0f m, %.0f W source" % (d["dish_diameter_m"], R, src)
    heat(g, g, S, title, band, [sq], tag, "rectenna")
    c = np.linspace(-0.9, 0.9, 181)
    sx = density(c, np.zeros_like(c))
    sy = density(np.zeros_like(c), c)
    cuts([("x cut (offset plane), y = 0", c, sx), ("y cut, x = 0", c, sy)],
         title + " - density through the centre", band, [-0.5, 0.5], "Position from rectenna centre (m)", tag, "rectenna")
    inside = (np.abs(X) <= 0.5) & (np.abs(Y) <= 0.5)
    s_in = S[inside]
    print(json.dumps(dict(tag=tag, inband_pct_grid=round(100 * float(np.mean((s_in >= band[0]) & (s_in <= band[1]))), 1),
                          s_min=round(float(s_in.min()), 2), s_max=round(float(s_in.max()), 2), source_W=round(src, 1))))


def phase3(folder, tag):
    d = json.load(open(os.path.join(folder, "design.json"), encoding="utf-8"))
    band = (d["spec"]["s_lo"], d["spec"]["s_hi"])
    rows = sorted(d["operating"], key=lambda r: r.get("altitude_m", r["range_m"]))
    ant = {"offset_cassegrain": "offset Cassegrain", "offset_gregorian": "offset Gregorian", "cassegrain": "Cassegrain"}.get(
        d["spec"]["antenna"], d["spec"]["antenna"])
    span_series, chord_series, span_max = [], [], 0.0
    for r in rows:
        m = r["map"]
        x, y = np.asarray(m["x_m"]), np.asarray(m["y_m"])
        S = np.asarray(m["S_W_m2"], dtype=float)
        S = S if S.shape == (len(x), len(y)) else S.T
        kft = r.get("altitude_m", 0) / 0.3048 / 1e3
        outlines = [p["pts"] for p in (r.get("panel_footprints") or [])] or [r.get("footprint")]
        title = "Phase 3: %.0f m %s, %.0f kft - %.0f %% in band, %.1f kW" % (
            d["dish_diameter_m"], ant, kft, r["inband_pct"], r["source_W"] / 1e3)
        heat(x, y, S, title, band, outlines, tag, "%02.0fkft" % kft)
        long_x = (x[-1] - x[0]) >= (y[-1] - y[0])
        ix, iy = int(np.argmin(np.abs(x))), int(np.argmin(np.abs(y)))
        if long_x:
            span_series.append(("%.0f kft" % kft, x, S[:, iy]))
            chord_series.append(("%.0f kft" % kft, y, S[ix, :]))
        else:
            span_series.append(("%.0f kft" % kft, y, S[ix, :]))
            chord_series.append(("%.0f kft" % kft, x, S[:, iy]))
        fp = r.get("footprint") or []
        span_max = max(span_max, max((max(abs(p[0]), abs(p[1])) for p in fp), default=0.0))
    title = "Phase 3: %.0f m %s, %.1f kW source (required)" % (d["dish_diameter_m"], ant,
                                                               d["performance"]["required_source_W"] / 1e3)
    cuts(span_series, title + " - span cut", band,
         [-span_max, span_max], "Position along the span, beam plane (m)", tag, "span")
    cuts(chord_series, title + " - chord cut", band, [], "Position along the chord, beam plane (m)",
         tag, "chord")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "phase1":
        phase1(a[1], float(a[2]), float(a[3]), float(a[4]), float(a[5]), a[6])
    else:
        phase3(a[1], a[2])
