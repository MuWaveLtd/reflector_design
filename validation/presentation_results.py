"""Figures and data points for the October 2026 presentation.

Each case writes a labelled folder under report/figures/<phase>/ with:
  heatmap.png   power density at the rectenna, the rectenna outline and the -3 dB contour (half the peak density)
  radial.png    density cuts through the rectenna centre (- and + about it), the 25-35 W/m^2 band and the -3 dB line
  results.json  every number, with its definition
and report/figures/<phase>/<case>/summary.md (the same numbers as a table).

Definitions (all cases):
  antenna gain  far-field co-polar (LHCP) gain on the beam peak, dBic, per watt delivered to the horn: every antenna loss
                (sub diffraction/spillover, surface, ohmic, supports) included, the feed-line loss not (it is in the
                horn power). Phase 1/2: vector physical optics (horn mouth Huygens source, the sub at its setting);
                Phase 3: the design tool's GO aperture integral with the textbook loss budget (fixed focus, validated
                against scaled PO, report/PHYSICS_AUDIT_FULL.md Sec. 3).
  EIRP          as the Pasternack EIRP calculator (https://www.pasternack.com/t-calculator-eirp.aspx):
                EIRP (dBm) = transmitter output power (dBm) - cable loss (dB) + antenna gain (dBi), with the cable loss the
                feed-line loss (0.94 dB) and the gain above. (results.json also keeps 4 pi R^2 S_peak, the EIRP a far-field
                link budget would need to give the computed peak density at the rectenna range; not used for EIRP.)
  -3 dB HPBW at the rectenna
                full width of the spot where the density is >= half its peak, along the two cuts through the rectenna
                centre (x: the offset / span plane; y: the cross plane), in metres in the rectenna plane and as the
                angle it subtends at the antenna, 2 atan(w / 2R).

    python -m validation.presentation_results phase1 <design folder> <R> <sub dx mm> <sub dz mm> <source W> <out folder>
    python -m validation.presentation_results phase2 <design folder> <out folder> [PO source W]
    python -m validation.presentation_results phase3 <design folder> <out folder>
"""
import json, math, os, sys
import numpy as np
from reflector_design.beamdesign.plot_export import _dependencies, PALETTE

ETA = 376.730313668
BAND_COLOR, RECT_COLOR = "#009E73", "#56B4E9"


# ----------------------------------------------------------------------------------------------- beam-width helpers
def outer_crossings(pos, vals, thr):
    """(left, right) outermost positions where vals >= thr, linearly interpolated; None if the cut never drops
    below thr at an end, or never reaches it."""
    pos, vals = np.asarray(pos, float), np.asarray(vals, float)
    if vals[0] >= thr or vals[-1] >= thr or vals.max() < thr:
        return None
    i = int(np.argmax(vals >= thr))
    j = len(vals) - 1 - int(np.argmax(vals[::-1] >= thr))
    xl = pos[i - 1] + (thr - vals[i - 1]) * (pos[i] - pos[i - 1]) / (vals[i] - vals[i - 1])
    xr = pos[j] + (vals[j] - thr) * (pos[j + 1] - pos[j]) / (vals[j] - vals[j + 1])
    return float(xl), float(xr)


def width_record(pos, vals, peak, R):
    c = outer_crossings(pos, vals, peak / 2)
    if c is None:
        return dict(width_m=None, width_deg=None, edges_m=None)
    xl, xr = c
    return dict(width_m=round(xr - xl, 3), width_deg=round(math.degrees(math.atan(xr / R) - math.atan(xl / R)), 3),
                edges_m=[round(xl, 3), round(xr, 3)])


# ----------------------------------------------------------------------------------------------------- figures
def _save(fig, path, tries=8):
    """Render to memory, then write; retry if Windows has the old file open (image viewer, indexer)."""
    import io, time
    buf = io.BytesIO()
    fig.savefig(buf, dpi=200, format="png")
    for k in range(tries):
        try:
            with open(path, "wb") as f:
                f.write(buf.getvalue())
            return
        except OSError:
            if k == tries - 1:
                raise
            time.sleep(0.5 * (k + 1))


def _fig(wide=False, size=None):
    mpl, Canvas, Figure, hep = _dependencies()
    rc = {"font.size": 11, "axes.titlesize": 11, "axes.labelsize": 11, "xtick.labelsize": 10, "ytick.labelsize": 10,
          "legend.fontsize": 9.5, "figure.facecolor": "white", "axes.facecolor": "white",
          "axes.prop_cycle": mpl.cycler(color=PALETTE)}
    ctx = mpl.rc_context(rc)
    ctx.__enter__()
    hep.style.use("CMS")
    mpl.rcParams.update(rc)
    fig = Figure(figsize=size or ((12.0, 5.4) if wide else (7.8, 6.4)), dpi=150, facecolor="white", constrained_layout=True)
    Canvas(fig)
    return fig, fig.subplots(), ctx


def heatmap(path, x, y, S, outlines, title, xlabel, ylabel, note, band, aspect_equal=True, outline_label="Rectenna"):
    from matplotlib.lines import Line2D
    import matplotlib.patheffects as pe
    x, y, S = np.asarray(x, float), np.asarray(y, float), np.asarray(S, float)     # S[i, j] at (x[i], y[j])
    fig, ax, ctx = _fig(wide=not aspect_equal, size=(7.3, 6.4) if aspect_equal else None)
    peak = float(np.nanmax(S))
    mesh = ax.pcolormesh(x, y, S.T, shading="gouraud", cmap="inferno", vmin=0.0, vmax=max(peak, band[1]) * 1.02)
    cb = fig.colorbar(mesh, ax=ax, pad=0.02)
    cb.set_label("Power density (W/m²)")
    for v in band:
        cb.ax.axhline(v, color=BAND_COLOR, linewidth=2.0)
    cs = ax.contour(x, y, S.T, levels=[peak / 2], colors="white", linewidths=1.8)
    for lab in ax.clabel(cs, fmt={peak / 2: "−3 dB"}, inline=True, fontsize=10):
        lab.set_path_effects([pe.withStroke(linewidth=2.2, foreground="#222222")])
    for o in outlines:
        ax.plot([p[0] for p in o + o[:1]], [p[1] for p in o + o[:1]], color=RECT_COLOR, linewidth=1.6, linestyle="--")
    ax.legend(handles=[Line2D([], [], color="white", lw=1.8, label="−3 dB contour (%.1f W/m²)" % (peak / 2)),
                       Line2D([], [], color=RECT_COLOR, lw=1.6, ls="--", label=outline_label)],
              loc="upper right", frameon=True, facecolor="#222222", edgecolor="#444444", labelcolor="white", framealpha=0.85)
    ax.text(0.015, 0.02, note, transform=ax.transAxes, ha="left", va="bottom", fontsize=9.5, color="white",
            path_effects=[pe.withStroke(linewidth=2.0, foreground="#222222")])
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=11, loc="left")
    ax.set_aspect("equal" if aspect_equal else "auto", adjustable="box")
    ax.grid(False)
    _save(fig, path)
    ctx.__exit__(None, None, None)
    print("wrote", path)


def radial(path, series, band, peak, edges, title, xlabel, note, edge_label="Rectenna edge", xlim=None):
    """series: [(label, pos, S, crossings or None)]; edges: positions of the rectenna edges (vertical lines)."""
    fig, ax, ctx = _fig(wide=False)
    ax.axhspan(band[0], band[1], color=BAND_COLOR, alpha=0.16, zorder=0, label="Efficient band %g–%g W/m²" % tuple(band))
    ax.axhline(peak / 2, color="#D55E00", linestyle="--", linewidth=1.6, label="−3 dB (½ peak = %.1f W/m²)" % (peak / 2))
    for k, (lab, pos, S, cr) in enumerate(series):
        col = PALETTE[(k + 1) % len(PALETTE)]
        ax.plot(pos, S, color=col, linewidth=2.2, label=lab, linestyle=("-", (0, (5, 3)))[k % 2], zorder=2 + k)
        if cr:
            ax.plot(cr, [peak / 2, peak / 2], "o", color=col, markersize=6, markeredgecolor="white")
    for i, e in enumerate(edges):
        ax.axvline(e, color="#555555", linestyle=":", linewidth=1.4, label=edge_label if i == 0 else None)
    ax.set_ylim(0, max(peak, band[1]) * 1.12)
    ax.set_xlim(*(xlim or (min(p[0] for _, p, _, _ in series), max(p[-1] for _, p, _, _ in series))))
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Power density (W/m²)")
    ax.set_title(title, fontsize=11, loc="left")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)
    ax.text(0.015, 0.02, note, transform=ax.transAxes, ha="left", va="bottom", fontsize=9.5, color="#333333")
    _save(fig, path)
    ctx.__exit__(None, None, None)
    print("wrote", path)


def write_results(out, res, rows, extra=None):
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "results.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    L = ["# " + res["case"], "", res.get("method", ""), "", "| Quantity | Value |", "|---|---|"]
    L += ["| %s | %s |" % r for r in rows]
    L += extra or []
    L += ["", "Definitions: see validation/presentation_results.py (docstring)."]
    with open(os.path.join(out, "summary.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    print("wrote", os.path.join(out, "results.json"))


# ------------------------------------------------------------------------------------------ PO model (Phase 1/2)
class POModel:
    """Vector PO of an offset dual reflector: horn mouth Huygens source -> sub (translated by T) -> main currents."""

    def __init__(self, folder, T_mm=(0.0, 0.0)):
        from reflector_design.validation.phase1_dual_po import _setup
        self.d, self.spec, self.geo, self.fp, self.rect, self.lossC, _, po, em = _setup(folder)
        self.po, lam, geo, fp = po, em.cfg.lam, self.geo, self.fp
        self.T = (T_mm[0] / 1e3, 0.0, T_mm[1] / 1e3)
        feed = po.horn_feed(fp)
        ax = np.array(geo.feed_axis)
        inc, self.Pf = po.horn_aperture_source(fp, np.array(geo.Fp) + fp.pc * ax, ax, "lhcp")
        Xs, Js, dAs = po._sub_currents(geo, feed, "lhcp", lam / 5, self.T, inc)
        main_step = lam / 3 if geo.D / lam > 80 else lam / 4
        self.P, self.Jm, self.dAm = po._main_currents(geo, Xs, Js, dAs, main_step)

    def density(self, px, py, R, p_horn):
        """Incident density (W/m^2) on the plane at range R, points relative to the rectenna centre (aperture centre)."""
        px, py = np.asarray(px, float).ravel(), np.asarray(py, float).ravel()
        obs = np.stack([self.geo.H + px, py, np.full(px.size, self.geo.z_ap + R)], axis=-1)
        E, H = self.po._radiate(self.P, self.Jm, self.dAm, obs)
        return 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / self.Pf * self.lossC * p_horn

    def _gain(self, u, v):
        """co- and cross-hand gain (linear, all antenna losses, per W to the horn) at direction cosines (u, v)."""
        u, v = np.atleast_1d(u).astype(float), np.atleast_1d(v).astype(float)
        th, ph = np.arcsin(np.minimum(np.hypot(u, v), 1.0)), np.arctan2(v, u)
        E, rh = self.po._far(self.P, self.Jm, self.dAm, th, ph)
        co1, xp1 = self.po._ludwig3(rh, th, ph, 0.0)
        ex, ey = np.sum(E * co1, axis=-1), np.sum(E * xp1, axis=-1)
        a, b = (ex - 1j * ey) / math.sqrt(2), (ex + 1j * ey) / math.sqrt(2)
        g = lambda e: 4 * math.pi * np.abs(e) ** 2 / (2 * ETA) / self.Pf * self.lossC
        return g(a), g(b)

    def far_field(self):
        """Peak gain (dBic), its direction, the opposite-hand level, and the far-field HPBW (deg) in u and v."""
        s = math.sin(math.radians(12.0))
        g1 = np.linspace(-s, s, 49)
        U, V = np.meshgrid(g1, g1, indexing="ij")
        a, b = self._gain(U.ravel(), V.ravel())
        hand = 0 if a.max() >= b.max() else 1
        co = (a, b)[hand]
        i = int(np.argmax(co))
        u0, v0 = U.ravel()[i], V.ravel()[i]
        du = g1[1] - g1[0]
        f1 = np.linspace(-du, du, 21)
        U2, V2 = np.meshgrid(u0 + f1, v0 + f1, indexing="ij")
        a2, b2 = self._gain(U2.ravel(), V2.ravel())
        co2, xp2 = ((a2, b2) if hand == 0 else (b2, a2))
        i = int(np.argmax(co2))
        u0, v0, gpk = U2.ravel()[i], V2.ravel()[i], float(co2[i])
        out = dict(gain_dBic=round(10 * math.log10(gpk), 2), peak_u=round(float(u0), 5), peak_v=round(float(v0), 5),
                   peak_theta_deg=round(math.degrees(math.asin(math.hypot(u0, v0))), 3),
                   opposite_hand_dB=round(10 * math.log10(float(xp2[i]) / gpk), 1))
        t = np.linspace(-s, s, 1601)
        for name, (uu, vv) in (("x", (u0 + t, np.full_like(t, v0))), ("y", (np.full_like(t, u0), v0 + t))):
            a3, b3 = self._gain(uu, vv)
            c = outer_crossings(np.degrees(np.arcsin(t)), (a3, b3)[hand], gpk / 2)
            out["hpbw_ff_%s_deg" % name] = round(c[1] - c[0], 3) if c else None
        return out


def po_case(folder, R, T_mm, source_W, fine_map=True):
    m = POModel(folder, T_mm)
    spec, geo = m.spec, m.geo
    p_horn = source_W * 10 ** (-spec.line_loss_db / 10)
    half = spec.rectenna_side_m / 2
    # spot extent from a coarse map, then a fine map sized to hold the -3 dB contour and the rectenna
    c = np.linspace(-6 * half - 1.0, 6 * half + 1.0, 49)
    CX, CY = np.meshgrid(c, c, indexing="ij")
    Sc = m.density(CX, CY, R, p_horn).reshape(CX.shape)
    above = Sc >= Sc.max() / 2
    ext = max(float(np.max(np.abs(CX[above]))), float(np.max(np.abs(CY[above]))), half)
    L = round(1.35 * ext + 0.05, 1)
    if fine_map:
        g = np.linspace(-L, L, 121)
        GX, GY = np.meshgrid(g, g, indexing="ij")
        S = m.density(GX, GY, R, p_horn).reshape(GX.shape)
    else:                                   # data only: the coarse map is enough to locate the peak
        g, S = c, Sc
    cut = np.linspace(-L, L, 481)
    sx = m.density(cut, np.zeros_like(cut), R, p_horn)
    sy = m.density(np.zeros_like(cut), cut, R, p_horn)
    peak = float(max(S.max(), sx.max(), sy.max()))
    cells = np.asarray(m.rect.cells)
    sc = m.density(cells[:, 0], cells[:, 1], R, p_horn)
    area = spec.rectenna_side_m ** 2
    ff = m.far_field()
    G = ff["gain_dBic"]
    eirp = 10 * math.log10(p_horn) + G
    res = dict(source_W=round(source_W, 1), feed_line_loss_dB=spec.line_loss_db, horn_W=round(p_horn, 1),
               range_m=R, dish_m=geo.D, sub_setting_mm=dict(dx=T_mm[0], dz=T_mm[1]),
               far_field=ff, antenna_gain_dBic=G,
               EIRP_dBW=round(eirp, 2), EIRP_dBm=round(eirp + 30, 2), EIRP_kW=round(10 ** (eirp / 10) / 1e3, 3),
               effective_EIRP_at_range_dBW=round(10 * math.log10(4 * math.pi * R ** 2 * peak), 2),
               peak_density_W_m2=round(peak, 2),
               hpbw_at_rectenna=dict(x=width_record(cut, sx, peak, R), y=width_record(cut, sy, peak, R)),
               rectenna=dict(side_m=spec.rectenna_side_m, cells=int(len(sc)),
                             inband_pct=round(100 * float(np.mean((sc >= spec.s_lo) & (sc <= spec.s_hi))), 1),
                             above_band_pct=round(100 * float(np.mean(sc > spec.s_hi)), 1),
                             min_W_m2=round(float(sc.min()), 2), max_W_m2=round(float(sc.max()), 2),
                             mean_W_m2=round(float(sc.mean()), 2), rf_power_W=round(float(sc.mean()) * area, 2)),
               far_field_distance_2D2_over_lambda_m=round(2 * geo.D ** 2 / (299792458.0 / spec.freq_hz), 1))
    return m, res, (g, S), (cut, sx, sy), peak


def po_rows(res):
    h = res["hpbw_at_rectenna"]
    fmt = lambda w: "%.2f m / %.2f°" % (w["width_m"], w["width_deg"]) if w["width_m"] else "beyond the plotted cut"
    r = res["rectenna"]
    p_dbm = 10 * math.log10(res["source_W"]) + 30
    return [("Transmitter output power", "%.1f W = %.2f dBm" % (res["source_W"], p_dbm)),
            ("Cable (feed-line) loss", "%.2f dB" % res["feed_line_loss_dB"]),
            ("Antenna gain (PO, LHCP, all antenna losses)", "%.2f dBi(c)" % res["antenna_gain_dBic"]),
            ("EIRP = P − L + G", "%.2f dBm = %.2f dBW (%.2f kW)" % (res["EIRP_dBm"], res["EIRP_dBW"], res["EIRP_kW"])),
            ("−3 dB HPBW at the rectenna, x (offset plane)", fmt(h["x"])),
            ("−3 dB HPBW at the rectenna, y (cross plane)", fmt(h["y"])),
            ("Far-field HPBW (x / y), for reference", "%s° / %s°" % (res["far_field"]["hpbw_ff_x_deg"], res["far_field"]["hpbw_ff_y_deg"])),
            ("Beam peak density", "%.2f W/m²" % res["peak_density_W_m2"]),
            ("Rectenna area in 25–35 W/m² (above band)", "%.1f %% (%.1f %%)" % (r["inband_pct"], r["above_band_pct"])),
            ("Rectenna density min / mean / max", "%.1f / %.1f / %.1f W/m²" % (r["min_W_m2"], r["mean_W_m2"], r["max_W_m2"])),
            ("RF power incident on the rectenna", "%.1f W" % r["rf_power_W"]),
            ("Opposite-hand (RHCP) level at the peak", "%.1f dB" % res["far_field"]["opposite_hand_dB"])]


def phase1(folder, R, dx, dz, source_W, out):
    m, res, (g, S), (cut, sx, sy), peak = po_case(folder, R, (dx, dz), source_W)
    spec, D = m.spec, m.geo.D
    half = spec.rectenna_side_m / 2
    res.update(case="Phase 1: %.2g m offset Gregorian, %.0f W source, %.0f m" % (D, source_W, R),
               method="Vector physical optics: conical TE11 horn (LHCP) mouth field as Huygens source, PO currents on "
                      "the sub (at the stated setting) and the main dish, exact free-space kernel to the rectenna plane.")
    sq = [[-half, -half], [half, -half], [half, half], [-half, half]]
    hx, hy = res["hpbw_at_rectenna"]["x"], res["hpbw_at_rectenna"]["y"]
    note = "G = %.1f dBi   EIRP = %.1f dBm   −3 dB: %.2f m × %.2f m (%.1f° × %.1f°)" % (
        res["antenna_gain_dBic"], res["EIRP_dBm"], hx["width_m"] or float("nan"), hy["width_m"] or float("nan"),
        hx["width_deg"] or float("nan"), hy["width_deg"] or float("nan"))
    title = "Phase 1: %.1f m offset Gregorian, %.0f W, %.0f m — %.0f %% of rectenna in band" % (D, source_W, R, res["rectenna"]["inband_pct"])
    os.makedirs(out, exist_ok=True)
    heatmap(os.path.join(out, "heatmap.png"), g, g, S, [sq], title, "x, offset plane (m)", "y (m)", note,
            (spec.s_lo, spec.s_hi), outline_label="Rectenna (%.0f m × %.0f m)" % (2 * half, 2 * half))
    radial(os.path.join(out, "radial.png"),
           [("x cut (offset plane), y = 0", cut, sx, hx["edges_m"]), ("y cut, x = 0", cut, sy, hy["edges_m"])],
           (spec.s_lo, spec.s_hi), peak, [-half, half], title, "Distance from the rectenna centre (m)",
           "Dots: −3 dB crossings.  RF on the rectenna %.1f W" % res["rectenna"]["rf_power_W"])
    write_results(out, res, po_rows(res))


def phase2(folder, out, po_source_W=None):
    d = json.load(open(os.path.join(folder, "design.json"), encoding="utf-8"))
    r = d["operating"][0]
    R, src = r["range_m"], r["source_W"]
    m, res, (g, S), (cut, sx, sy), peak = po_case(folder, R, (0.0, 0.0), po_source_W or src, fine_map=False)
    b = r["beam"]
    tool = dict(gain_dBic=b["gain_ff_dBic"], inband_pct=r["inband_pct"], rectenna_W=r["rectenna_W"],
                source_W=src, horn_W=r["horn_W"], s_min=r["s_min"], s_max=r["s_max"],
                bw3_x_m=b["bw3_x_m"], bw3_y_m=b["bw3_y_m"], bw3_x_deg=b["bw3_x_deg"], bw3_y_deg=b["bw3_y_deg"],
                EIRP_dBW=round(10 * math.log10(r["horn_W"]) + b["gain_ff_dBic"], 2),
                required_source_W=d["performance"]["required_source_W"], meets_80pct=d["performance"]["meets_target"],
                sizing=[dict(D=s["D"], required_source_W=s["required_source_W"], inband_pct=s["mean_inband_pct"],
                             meets_target=s["meets_target"]) for s in d["sizing"]])
    res.update(case="Phase 2 scoping: %.0f m %s, %.0f m, %.0f m² square rectenna" % (
        m.geo.D, {"offset_gregorian": "offset Gregorian", "offset_cassegrain": "offset Cassegrain"}.get(d["spec"]["antenna"], d["spec"]["antenna"]), R, d["spec"]["rectenna_side_m"] ** 2),
        method="Design tool (GO + Fresnel, sub fixed at its designed position) and vector PO with the horn mouth "
               "source (the reference). At 160 m the 5 m dish is deep in its radiating near field (R = 0.17 x 2D^2/lambda): "
               "PO gives a narrower, more peaked spot than GO, so the PO source power is the one that maximises the PO "
               "in-band area.", design_tool=tool)
    rows = [("Design tool: source power for the best coverage", "%.0f W (%.0f %% in band; 80 %% target %s)" % (
                src, r["inband_pct"], "met" if tool["meets_80pct"] else "not met")),
            ("Design tool: antenna gain (GO + loss budget)", "%.2f dBi(c)" % tool["gain_dBic"]),
            ("Design tool: EIRP = P − L + G", "%.2f dBm = %.2f dBW" % (tool["EIRP_dBW"] + 30, tool["EIRP_dBW"])),
            ("Design tool: RF power on the rectenna", "%.0f W" % tool["rectenna_W"])] + \
           [("PO — " + k, v) for k, v in po_rows(res)]
    os.makedirs(out, exist_ok=True)
    write_results(out, res, rows)


def phase3(folder, out):
    d = json.load(open(os.path.join(folder, "design.json"), encoding="utf-8"))
    spec = d["spec"]
    band = (spec["s_lo"], spec["s_hi"])
    ant = {"offset_cassegrain": "offset Cassegrain", "offset_gregorian": "offset Gregorian", "cassegrain": "Cassegrain"}[spec["antenna"]]
    ant += "" if spec.get("fixed_focus") else " (sub refocused)"
    D = d["dish_diameter_m"]
    line = spec["line_loss_db"]
    rows_out, table = [], []
    os.makedirs(out, exist_ok=True)
    for r in sorted(d["operating"], key=lambda r: r["altitude_m"]):
        kft = r["altitude_m"] / 0.3048 / 1e3
        R = r["range_m"]
        fm, wm = r["map"], r["map"]["wide"]
        xf, yf = np.asarray(fm["x_m"]), np.asarray(fm["y_m"])
        Sf = np.asarray(fm["S_W_m2"], float)
        Sf = Sf if Sf.shape == (len(xf), len(yf)) else Sf.T
        xw, yw = np.asarray(wm["x_m"]), np.asarray(wm["y_m"])
        Sw = np.asarray(wm["S_W_m2"], float)
        Sw = Sw if Sw.shape == (len(xw), len(yw)) else Sw.T
        peak = float(max(Sw.max(), Sf.max()))
        # cuts through the aim point: the fine rectenna map where it exists, the wide map beyond it
        jx, iy = int(np.argmin(np.abs(yf))), int(np.argmin(np.abs(xf)))
        jw, iw = int(np.argmin(np.abs(yw))), int(np.argmin(np.abs(xw)))
        def merged(pf, sf, pw, sw):
            keep = (pw < pf[0]) | (pw > pf[-1])
            p = np.concatenate([pw[keep], pf]); s = np.concatenate([sw[keep], sf])
            o = np.argsort(p)
            return p[o], s[o]
        px, sx = merged(xf, Sf[:, jx], xw, Sw[:, jw])
        py, sy = merged(yf, Sf[iy, :], yw, Sw[iw, :])
        wx, wy = width_record(px, sx, peak, R), width_record(py, sy, peak, R)
        G = r["beam"]["gain_ff_dBic"]
        eirp = 10 * math.log10(r["horn_W"]) + G
        rec = dict(altitude_kft=round(kft, 1), altitude_m=r["altitude_m"], range_m=round(R, 1),
                   incidence_deg=r["incidence_deg"], source_W=round(r["source_W"], 1), horn_W=round(r["horn_W"], 1),
                   antenna_gain_dBic=G, EIRP_dBW=round(eirp, 2), EIRP_dBm=round(eirp + 30, 2),
                   EIRP_GW=round(10 ** (eirp / 10) / 1e9, 3),
                   effective_EIRP_at_range_dBW=round(10 * math.log10(4 * math.pi * R ** 2 * peak / r["surface_factor"]), 2),
                   peak_density_W_m2=round(peak, 2), hpbw_at_rectenna=dict(span=wx, chord=wy),
                   tool_bw3=dict(x_m=r["beam"]["bw3_x_m"], y_m=r["beam"]["bw3_y_m"], x_deg=r["beam"]["bw3_x_deg"]),
                   inband_pct=r["inband_pct"], rf_on_panels_W=r["rectenna_W"], s_min=r["s_min"], s_max=r["s_max"],
                   sub_move_mm=[r.get("sub_dx_mm", 0.0), r.get("sub_dz_mm", 0.0)])
        rows_out.append(rec)
        outlines = [p["pts"] for p in r["panel_footprints"]]
        span_max = max(abs(p[0]) for o in outlines for p in o)
        ext = max(span_max, wx["edges_m"] and max(abs(e) for e in wx["edges_m"]) or span_max) * 1.3
        sel_x, sel_y = np.abs(xw) <= ext, np.abs(yw) <= ext
        title = "Phase 3: %.0f m %s, %.0f kft (R %.1f km)\n%.0f %% of panels in band, %.1f kW source" % (
            D, ant, kft, R / 1e3, r["inband_pct"], r["source_W"] / 1e3)
        note = "G = %.2f dBi   EIRP = %.1f dBm   −3 dB: %.1f m × %.1f m (%.3f° × %.3f°)" % (
            G, eirp + 30, wx["width_m"], wy["width_m"], wx["width_deg"], wy["width_deg"])
        tag = "%02.0fkft" % kft
        heatmap(os.path.join(out, "heatmap_%s.png" % tag), xw[sel_x], yw[sel_y], Sw[np.ix_(sel_x, sel_y)], outlines,
                title, "Span direction, beam plane (m)", "Chord direction, beam plane (m)", note, band,
                outline_label="Wing rectenna panels (12)")
        radial(os.path.join(out, "radial_%s.png" % tag),
               [("Span cut (through the aim point)", px, sx, wx["edges_m"])],
               band, peak, [-span_max, span_max], title, "Distance from the aim point, beam plane (m)",
               "Dots: −3 dB crossings.  RF on the panels %.0f W" % r["rectenna_W"], edge_label="Panel span ends (±%.1f m)" % span_max,
               xlim=(-ext * 1.4, ext * 1.4))
        table.append("| %.0f kft (R %.1f km) | %.1f kW = %.2f dBm | %.2f dB | %.2f dBi(c) | %.2f dBm = %.2f dBW | %.1f m / %.3f° × %.1f m / %.3f° | %.0f %% | %.0f W |" % (
                          kft, R / 1e3,
                          r["source_W"] / 1e3, 10 * math.log10(r["source_W"]) + 30, line, G, eirp + 30, eirp, wx["width_m"], wx["width_deg"],
                          wy["width_m"], wy["width_deg"], r["inband_pct"], r["rectenna_W"]))
    res = dict(case="Phase 3: %.0f m %s, wing-panel rectenna (level), site %.0f m, %g-%g W/m²" % (
                   D, ant, spec["site_altitude_m"], band[0], band[1]),
               method=("Design tool at fixed focus" if spec.get("fixed_focus") else
                       "Design tool with the subreflector moved (refocused) per altitude") +
                      " (GO ray trace + Fresnel near-field integral, textbook loss budget; checked against scaled vector "
                      "PO, report/PHYSICS_AUDIT_FULL.md). Maps are the incident density on the level panels, plotted in "
                      "the beam-normal plane (panel footprints projected).",
               fixed_focus=bool(spec.get("fixed_focus")),
               required_source_W=d["performance"]["required_source_W"], meets_80pct=d["performance"]["meets_target"],
               feed_line_loss_dB=line, horn=d["choice"], altitudes=rows_out)
    rows = [("Required source power (worst altitude)", "%.1f kW" % (d["performance"]["required_source_W"] / 1e3)),
            ("Feed-line loss", "%.2f dB" % line),
            ("Horn (feed cone deg, edge taper dB, flare S)", ", ".join("%g" % v for v in d["choice"][:3]))]
    note = ("Same dish, sub position and horn at every altitude (fixed focus); only the source power changes."
            if spec.get("fixed_focus") else
            "Same dish and horn at every altitude; the subreflector is moved (refocused) per altitude, see the moves "
            "below, and the source power changes.")
    extra = ["", note + " EIRP = P − L + G (Pasternack calculator form).", "",
             "| Altitude | Transmitter output power P | Cable loss L | Antenna gain G | EIRP | −3 dB HPBW at the rectenna, span × chord | Panel area in band | RF on panels |",
             "|---|---|---|---|---|---|---|---|"] + table
    if not spec.get("fixed_focus"):
        extra += ["", "| Altitude | Sub move, offset-plane x (mm) | Sub move, z (mm) |", "|---|---|---|"] + [
            "| %.0f kft | %+.2f | %+.2f |" % (r["altitude_m"] / 0.3048 / 1e3, r.get("sub_dx_mm", 0.0), r.get("sub_dz_mm", 0.0))
            for r in sorted(d["operating"], key=lambda r: r["altitude_m"])]
    write_results(out, res, rows, extra)


def compare(folders, labels, out):
    """Phase 3 designs side by side: source power, antenna gain and -3 dB width against altitude, plus a table."""
    ds = [json.load(open(os.path.join(f, "design.json"), encoding="utf-8")) for f in folders]
    os.makedirs(out, exist_ok=True)
    fig, ax, ctx = _fig(wide=True)
    import matplotlib.ticker as mt
    ax.remove()
    axs = fig.subplots(1, 3)
    for k, (d, lab) in enumerate(zip(ds, labels)):
        rows = sorted(d["operating"], key=lambda r: r["altitude_m"])
        kft = [r["altitude_m"] / 0.3048 / 1e3 for r in rows]
        col = PALETTE[(k + 1) % len(PALETTE)]
        axs[0].plot(kft, [r["source_W"] / 1e3 for r in rows], "o-", color=col, lw=2.2, label=lab)
        axs[0].axhline(d["performance"]["required_source_W"] / 1e3, color=col, ls=":", lw=1.4)
        axs[1].plot(kft, [r["beam"]["gain_ff_dBic"] for r in rows], "o-", color=col, lw=2.2, label=lab)
        axs[2].plot(kft, [r["beam"]["bw3_x_m"] for r in rows], "o-", color=col, lw=2.2, label=lab)
    for a_, yl in zip(axs, ("Source power (kW)", "Antenna gain (dBi)", "−3 dB width at the rectenna (m)")):
        a_.set_xlabel("HAPS altitude (kft)")
        a_.set_ylabel(yl)
        a_.xaxis.set_major_locator(mt.MultipleLocator(5))
        a_.grid(alpha=0.3)
    axs[2].legend(loc="upper left", fontsize=9)
    axs[0].set_title("Power for 80 % of panels in band\n(dotted: required = worst altitude)", fontsize=10, loc="left")
    axs[1].set_title("Antenna gain", fontsize=10, loc="left")
    axs[2].set_title("Spot −3 dB width (span)", fontsize=10, loc="left")
    _save(fig, os.path.join(out, "fixed_vs_refocused.png"))
    ctx.__exit__(None, None, None)
    print("wrote", os.path.join(out, "fixed_vs_refocused.png"))
    L = ["# Phase 3: 35 m offset Gregorian, fixed focus vs subreflector refocused per altitude", "",
         "Same dish size, rectenna, band (25–35 W/m²), 80 % coverage target, site 1300 m, 2 km offset. The horn is "
         "chosen by each design's own search.", "",
         "| | " + " | ".join(labels) + " |", "|---|" + "---|" * len(labels),
         "| Required source power (worst altitude) | " + " | ".join("**%.1f kW**" % (d["performance"]["required_source_W"] / 1e3) for d in ds) + " |",
         "| Horn (feed cone, edge taper, flare S) | " + " | ".join("%g°, %g dB, %g" % tuple(d["choice"][:3]) for d in ds) + " |",
         "| Aperture efficiency (all losses) | " + " | ".join("%.1f %%" % d["performance"]["aperture_efficiency_pct"] for d in ds) + " |", "",
         "| Altitude | " + " | ".join("%s: source / gain / −3 dB width / sub move (x, z mm)" % l for l in labels) + " |",
         "|---|" + "---|" * len(labels)]
    rows = [sorted(d["operating"], key=lambda r: r["altitude_m"]) for d in ds]
    for i in range(len(rows[0])):
        L.append("| %.0f kft | " % (rows[0][i]["altitude_m"] / 0.3048 / 1e3) + " | ".join(
            "%.1f kW / %.2f dBi / %.1f m / (%+.1f, %+.1f)" % (rr[i]["source_W"] / 1e3, rr[i]["beam"]["gain_ff_dBic"],
                                                          rr[i]["beam"]["bw3_x_m"], rr[i].get("sub_dx_mm", 0.0), rr[i].get("sub_dz_mm", 0.0))
            for rr in rows) + " |")
    open(os.path.join(out, "comparison.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    print("wrote", os.path.join(out, "comparison.md"))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "compare":
        n = (len(a) - 2) // 2
        compare(a[1:1 + n], a[1 + n:1 + 2 * n], a[-1])
        sys.exit()
    if a[0] == "phase1":
        phase1(a[1], float(a[2]), float(a[3]), float(a[4]), float(a[5]), a[6])
    elif a[0] == "phase2":
        phase2(a[1], a[2], float(a[3]) if len(a) > 3 else None)
    else:
        phase3(a[1], a[2])
