"""Helpers shared by the geometry modules."""
import math, cmath
import numpy as np
from .. import em
from ..nearfield import (Rectenna, density_profile, map_window, profile_to_map, fresnel_map, fresnel_grid, fresnel_points,
                         fresnel_points_c, field_profile, image_points, multipath_density)

# ---- constants shared by several types ----------------------------------------------------------------------
WALL = 0.003                          # horn wall thickness (m), build sheets and the horn / feed-line clearance
CLEARANCE_MARGIN = 0.010              # blockage margin (m) between the horn / sub and the ray bundles
DEFAULT_HORN = (32.0, 18.0, 0.12)     # (feed half-angle theta0 deg, edge taper dB, flare parameter S) of a type's default horn
MULTIPATH_GRID_LIMIT = 0.45           # ground reflection: largest grating-lobe phase step (cycles) the aperture grid may have


# ---- ground reflection (range geometry, case.mp) ------------------------------------------------------------
def _split(case, U, V):
    """Vertical and horizontal beam-plane offsets (relative to the rectenna centre) for the case's vertical axis."""
    return (U, V) if case.mp["axis"] == "x" else (V, U)


# (R, needed refinement) for which the aperture grid was too coarse and no refiner was given. designer.design clears it
# before a search and reports what it collected afterwards (a deliberate module-level channel out of the field solvers).
MP_ALIAS = set()


def mp_planar(field, case, cx, cy, U, V, refine=None):
    """Density per W with the ground reflection at beam-plane offsets (U[p], V[p]) from the rectenna centre, for a
    2-D aperture field whose aperture centre is (cx, 0) and whose beam is aimed at (cx, cy).

    The image points lie ~2 hR off the beam axis; a sampled aperture (cell h) has a grating lobe at X/R = lambda/h,
    so the Fresnel sum is only valid there for max|X - x'| h / (lambda R) < 0.5. If the grid is too coarse, `refine`
    (callable: factor -> a finer aperture field of the same setting) is used; without it the case is flagged."""
    R, mp = case.R, case.mp
    vert, hor = _split(case, U, V)
    c_v = 0.0 if mp["axis"] == "x" else cy
    coords, fac, heights = image_points(vert, R, mp, c_v)
    axs, ays, _, h = field
    lam = 2 * math.pi / em.cfg.k
    vx = [cx + c for c in coords] if mp["axis"] == "x" else list(axs)
    vy = list(coords) if mp["axis"] == "y" else list(ays)
    span = max(max(abs(v - a) for v in (min(vx), max(vx)) for a in (axs[0], axs[-1])),
               max(abs(v - a) for v in (min(vy), max(vy)) for a in (ays[0], ays[-1])))
    need = span * h / (lam * R)
    if need > MULTIPATH_GRID_LIMIT:
        factor = min(8, int(math.ceil(need / MULTIPATH_GRID_LIMIT)))
        if refine is not None:
            field = refine(factor)
        if refine is None or need / factor > MULTIPATH_GRID_LIMIT:
            MP_ALIAS.add((round(R, 3), round(need / MULTIPATH_GRID_LIMIT, 2)))
    if mp["axis"] == "x":
        DX, DY = [cx + u for u in U], [cy + v for v in V]
        IX, IY = [cx + c for c in coords], [cy + v for v in V]
    else:
        DX, DY = [cx + u for u in U], [cy + v for v in V]
        IX, IY = [cx + u for u in U], list(coords)
    d = fresnel_points_c(*field, R, DX, DY)
    i = [a * f for a, f in zip(fresnel_points_c(*field, R, IX, IY), fac)]
    return multipath_density(d, i, heights, R, mp, case.pol)


def mp_guard_points(rect, case, R, D, cx=0.0, cy=0.0):
    """Guard points beside the rectenna that lie above the ground, as offsets (U, V) from the rectenna centre."""
    GX, GY = rect.guard_points(R, D, cx, cy, case=case)
    U, V = [x - cx for x in GX], [y - cy for y in GY]
    keep = [i for i in range(len(U)) if case.mp["hR"] + (U[i] if case.mp["axis"] == "x" else V[i]) > 0]
    return [U[i] for i in keep], [V[i] for i in keep]


def mp_axisym(rays, case, U, V):
    """As mp_planar for an axisymmetric aperture whose beam axis passes through the rectenna centre."""
    R, mp = case.R, case.mp
    vert, hor = _split(case, U, V)
    coords, fac, heights = image_points(vert, R, mp, 0.0)
    rd = [math.hypot(u, v) for u, v in zip(U, V)]
    ri = [math.hypot(h, c) for h, c in zip(hor, coords)]
    f = field_profile(rays, R, rd + ri)
    n = len(rd)
    return multipath_density(f[:n], [a * b for a, b in zip(f[n:], fac)], heights, R, mp, case.pol)


def axisym_rays(trace, fp, theta_max, r_block, nray=500, mapping_sign=1, trace_many=None):
    """Trace feed rays theta in (0, theta_max) through `trace(theta) -> (r, L)` and
    return [(r, A e^{-jkL} r dr)] with power conservation (Milligan Eq. 8-84).
    trace_many (optional, numpy): thetas -> (r array, L array, valid mask), the same trace for all rays at once."""
    k = em.cfg.k
    dth = theta_max / nray
    pts = []
    if trace_many is not None:
        ths = [(i + 0.5) * dth for i in range(nray)]
        rr, LL, ok = trace_many(ths)
        pts = [(th, float(r), float(L)) for th, r, L, v in zip(ths, rr, LL, ok) if v]
    for i in range(nray if trace_many is None else 0):
        th = (i + 0.5) * dth
        res = trace(th)
        if res is None:
            continue
        pts.append((th, res[0], res[1]))
    out = []
    for j in range(1, len(pts) - 1):
        th, r, L = pts[j]
        drdth = (pts[j + 1][1] - pts[j - 1][1]) / (pts[j + 1][0] - pts[j - 1][0])
        drdth = abs(drdth) if mapping_sign == 0 else drdth
        if r < r_block or drdth <= 0:
            continue
        p = fp.co_pow(th) * math.sin(th)
        out.append((r, math.sqrt(p * r * drdth / (2 * math.pi)) * dth * cmath.exp(-1j * k * L)))
    out.sort()
    return out


def aperture_efficiency(rays, D):
    s = sum(w for _, w in rays) * 2 * math.pi
    return abs(s) ** 2 / (math.pi * (D / 2) ** 2)


def case_values(rect, field, case, cx, cy=0.0, refine=None):
    """Beam-normal density per W at every rectenna cell (cell order) for a 2-D aperture field, with the
    rectenna centre at (cx, cy) in the beam plane at range case.R. A level, tilted rectenna (slant
    geometry) is evaluated at its cells' projections; for headings of 0 or 90 deg these still form a grid
    (separable Fresnel sum), otherwise the points are summed directly."""
    R = case.R
    if case.mp:                                 # ground reflection (range geometry): direct + image at each cell
        return mp_planar(field, case, cx, cy, [c[0] for c in rect.cells], [c[1] for c in rect.cells], refine)
    if not case.slant:
        X, Y = rect.points(cx, cy)
        return rect.masked(fresnel_grid(*field, R, X, Y))
    cp, sp, c = math.cos(case.phi), math.sin(case.phi), math.cos(case.psi)
    if abs(sp) < 1e-12:                         # height axis radial: X from v (foreshortened), Y from u
        X = [cx + v * cp * c for v in rect.ys]
        Y = [cy + u * cp for u in rect.xs]
        return rect.masked(fresnel_grid(*field, R, X, Y).T)       # m[j][i] -> [i][j]
    if abs(cp) < 1e-12:                         # width axis radial
        X = [cx - u * sp * c for u in rect.xs]
        Y = [cy + v * sp for v in rect.ys]
        return rect.masked(fresnel_grid(*field, R, X, Y))
    pts = rect.project(case)
    return fresnel_points(*field, R, [cx + p[0] for p in pts], [cy + p[1] for p in pts])


def cases_for(spec, distances=None):
    """The cases to evaluate: explicit distances (square to the beam) if given, else the spec's cases."""
    return [spec.case_at(d) for d in distances] if distances else spec.cases()


def case_radii(rect, case):
    """Beam-plane radius of every rectenna cell (cell order) for an axisymmetric beam."""
    return rect.cell_r if not case.slant else [math.hypot(x, y) for x, y in rect.project(case)]


def case_fields(rect, case):
    """Operating-row columns describing the case (slant geometry adds the geometry and the footprint)."""
    if not case.slant:
        return dict(range_m=case.R)
    out = dict(range_m=round(case.R, 3), altitude_m=round(case.altitude, 3), ground_offset_m=round(case.offset, 3),
               height_above_tx_m=round(case.height if case.height is not None else case.altitude, 3),
               elevation_deg=round(90 - math.degrees(case.psi), 3), incidence_deg=round(math.degrees(case.psi), 3),
               heading_deg=round(math.degrees(case.phi), 3), surface_factor=round(case.factor, 5),
               footprint=rect.footprint(case))
    if rect.panels:
        out["panel_footprints"] = rect.panel_footprints(case)
    return out


def panel_cols(m):
    """Per-panel coverage columns of an operating row (panel rectenna), else {}."""
    return {"panels": m["panels"]} if m.get("panels") else {}


def planar_guard(rect, field, R, D, cx, cy=0.0, case=None, refine=None):
    """Largest density per W at the rectenna's guard points (min_power objective), else None."""
    if rect.target is None:
        return None
    if case is not None and case.mp:
        U, V = mp_guard_points(rect, case, R, D, cx, cy)
        return max(mp_planar(field, case, cx, cy, U, V, refine)) if U else 0.0
    GX, GY = rect.guard_points(R, D, cx, cy, case=case)
    xs, ys = sorted(set(GX)), sorted(set(GY))
    grid = fresnel_map(*field, R, xs, ys)
    keep = set(zip(GX, GY))
    return max(grid[i][j] for i, x in enumerate(xs) for j, y in enumerate(ys) if (x, y) in keep)


def mm(x):
    return round(1e3 * x, 4)


def inch(x):
    return round(x / 0.0254, 4)


def both(x):
    return {"mm": mm(x), "in": inch(x)}


def loss_budget(items):
    """items: list of (name, dB, note). Returns dict(total_db, items=[...])."""
    rows = [dict(item=n, loss_dB=round(v, 4), note=nt) for n, v, nt in items]
    return dict(total_db=sum(v for _, v, _ in items), items=rows)


def strut_item(spec, rays, D, r_inner, incidence_deg):
    """Sec. 8-14 strut blockage (or the user's fixed override)."""
    from ..struts import strut_blockage
    if spec.strut_loss_db is not None:
        return ("struts", spec.strut_loss_db, "fixed override from spec")
    sb = strut_blockage(rays, D, r_inner, spec.strut_count, spec.strut_diameter_m, incidence_deg)
    return ("struts", sb["loss_db"], "Sec. 8-14: %d x %.1f mm round struts, rim-attached, IFR_M = %.2f%+.2fj, "
            "area %.2f%% -> Eq. 4-111" % (spec.strut_count, 1e3 * spec.strut_diameter_m, sb["ifr"].real,
                                           sb["ifr"].imag, 100 * sb["area_fraction"]))


def surface_items(spec, f_over_D, e_sub=None, sub_label="sub"):
    """Eq. 8-69 with A from Table 8-6 (path) / 8-7 (normal deviation)."""
    from ..losses import surface_scale_factor, surface_loss_db
    tab = "8-7" if spec.surface_rms_is_normal else "8-6"
    A_main = surface_scale_factor(1.0, f_over_D, spec.surface_rms_is_normal)
    out = [("main surface", surface_loss_db(spec.surface_rms_main_m, A_main),
            "Eq. 8-69, A = %.3f (Table %s, e = 1, f/D %.2f), rms %.2f mm"
            % (A_main, tab, f_over_D, 1e3 * spec.surface_rms_main_m))]
    if e_sub is not None:
        A = surface_scale_factor(e_sub, f_over_D, spec.surface_rms_is_normal)
        extra = " (e outside the table: extrapolated)" if not (0.5 <= e_sub <= 3.0) else ""
        out.append(("%s surface" % sub_label, surface_loss_db(spec.surface_rms_sub_m, A),
                    "Eq. 8-69, A = %.3f (Table %s, e = %.3f)%s, rms %.2f mm"
                    % (A, tab, e_sub, extra, 1e3 * spec.surface_rms_sub_m)))
    return out


def diffraction_item(dl, feff, qualifier="", extra=""):
    """Sub diffraction loss item from losses.diffraction_loss's dict (Milligan Table 8-4, interpolated at the sub
    diameter in wavelengths, the effective f/D and the feed taper). qualifier follows the sub size in the note,
    extra is appended (with the table's own warnings, dl["note"])."""
    note = "Table 8-4 at %.2f lambda%s, f_eff/D %.2f" % (dl["ds_lambda"], qualifier, feff)
    for t in (extra, dl.get("note")):
        if t:
            note += "; " + t
    return ("sub diffraction", dl["loss_db"], note)


def loss_items(spec, f_over_D, mismatch, diffraction=None, e_sub=None, sub_label="sub", blockage=(), extra=(),
               feed="horn"):
    """The loss items every reflector type shares, built once and in one order (REFACTOR_PLAN §7, task T2e):

      sub diffraction  `diffraction`, an item from diffraction_item (Milligan Table 8-4) or the type's own value
                       (physical optics); None for a single reflector
      blockage         the type's blockage items (struts, Sec. 8-14), in the order given
      surface          Ruze, Milligan Eq. 8-69 with A from Table 8-6/8-7 (surface_items): main, and sub if e_sub
      feed mismatch    `mismatch` = (dB, note): Milligan Eq. 8-30 at the stationary point that faces the feed, or 0 dB
                       with the reason when none does (the geometry decides, so the type computes it)
      horn ohmic       spec.horn_ohmic_db ("<feed> ohmic")
      extra            the type's other items (support arm / bracket, shaped-edge penalty, cross-polarisation)

    Returns the item list for loss_budget."""
    items = ([diffraction] if diffraction else []) + list(blockage)
    items += surface_items(spec, f_over_D, e_sub, sub_label)
    items.append(("feed mismatch",) + tuple(mismatch))
    items.append(("%s ohmic" % feed, spec.horn_ohmic_db, "nominal"))
    return items + list(extra)


def _pack_map(xs, ys, grid):
    return dict(x_m=[round(v, 4) for v in xs], y_m=[round(v, 4) for v in ys],
                S_W_m2=[[round(v, 3) for v in col] for col in grid])


def _wide_window(rect, beam, case, n=121):
    """Square full-beam window: half-width = the larger -10 dB spot width (or the beam cut span), at least the rectenna."""
    w = max([v for v in (beam.get("bw10_x_m"), beam.get("bw10_y_m")) if v] or [2 * beam.get("cut_span_m", 1.0)])
    hx, hy = rect.half_extent(case) if case is not None and case.slant else (rect.width / 2, rect.height / 2)
    half = max(w, 1.15 * max(hx, hy))
    g = [-half + 2 * half * i / (n - 1) for i in range(n)]
    return g, g


def _with_wide(rect, beam, case, grid):
    """Rectenna map plus, with a beam record, the full-beam map under 'wide'."""
    xs, ys = map_window(rect, beam=beam, case=case)
    out = _pack_map(xs, ys, grid(xs, ys))
    if beam and not (case is not None and case.mp):
        wx, wy = _wide_window(rect, beam, case)
        out["wide"] = _pack_map(wx, wy, grid(wx, wy))
    return out


def axisym_map(rect, rays, R, lossf, p_horn, beam=None, factor=1.0, case=None):
    """Power-density map (W/m^2) around the rectenna for an axisymmetric aperture, in the beam plane
    (window sized to the -10 dB spot when the row's beam record is given). factor: the case's surface
    factor, so the map shows the density a level rectenna surface would receive (slant geometry).
    With a beam record a wider full-beam map is added under 'wide' (free space only)."""
    def grid(xs, ys):
        if case is not None and case.mp:
            U = [x for x in xs for _ in ys]
            V = [y for _ in xs for y in ys]
            v = mp_axisym(rays, case, U, V)
            n = len(ys)
            return [[lossf * p_horn * factor * v[i * n + j] for j in range(n)] for i in range(len(xs))]
        return profile_to_map(rays, R, xs, ys, lossf * p_horn * factor)
    return _with_wide(rect, beam, case, grid)


def planar_map(rect, field, R, lossf, p_horn, cx, cy=0.0, beam=None, factor=1.0, case=None, refine=None):
    """Power-density map (W/m^2) around a rectenna centred at (cx, cy) for a 2-D aperture field (window
    sized to the -10 dB spot when the row's beam record is given). With a ground-reflection case the map
    includes the reflected wave (and the window stays above the ground). With a beam record a wider
    full-beam map is added under 'wide' (free space only)."""
    def grid(xs, ys):
        if case is not None and case.mp:
            U = [x for x in xs for _ in ys]
            V = [y for _ in xs for y in ys]
            v = mp_planar(field, case, cx, cy, U, V, refine)
            n = len(ys)
            return [[lossf * p_horn * factor * v[i * n + j] for j in range(n)] for i in range(len(xs))]
        axs, ays, A, h = field
        m = fresnel_map(axs, ays, A, h, R, [cx + x for x in xs], [cy + y for y in ys])
        return [[lossf * p_horn * factor * v for v in col] for col in m]
    return _with_wide(rect, beam, case, grid)


def _outer_width(pos, vals, thr):
    """Envelope width of a 1-D cut: distance between the outermost points where vals >= thr, with
    linear interpolation at the crossings (a near-field dip in the middle does not split the beam).
    None if the cut is still above thr at either end of its span, or never reaches it (the peak is
    on the other cut, e.g. an off-centre spot)."""
    if vals[0] >= thr or vals[-1] >= thr or max(vals) < thr:
        return None
    i = next(k for k in range(len(vals)) if vals[k] >= thr)
    j = next(k for k in range(len(vals) - 1, -1, -1) if vals[k] >= thr)
    xl = pos[i - 1] + (thr - vals[i - 1]) * (pos[i] - pos[i - 1]) / (vals[i] - vals[i - 1])
    xr = pos[j] + (vals[j] - thr) * (pos[j + 1] - pos[j]) / (vals[j] - vals[j + 1])
    return xr - xl


def _beam_dict(R, gain_ff, peak, cuts, p_horn, span):
    """Gain and beamwidth record for one operating row. cuts = (pos_x, S_x, pos_y, S_y) in W/m^2."""
    out = dict(gain_ff_dBic=round(em.db10(gain_ff), 2),
               gain_at_range_dBic=round(em.db10(4 * math.pi * R * R * peak / p_horn), 2) if p_horn > 0 else None,
               s_peak_W_m2=round(peak, 2), cut_span_m=round(span, 3))
    px, sx, py, sy = cuts
    for lvl in (3, 10):
        thr = peak * 10 ** (-lvl / 10)
        for ax, pos, vals in (("x", px, sx), ("y", py, sy)):
            w = _outer_width(pos, vals, thr)
            out["bw%d_%s_m" % (lvl, ax)] = round(w, 4) if w is not None else None
            out["bw%d_%s_deg" % (lvl, ax)] = round(math.degrees(2 * math.atan(w / (2 * R))), 3) if w is not None else None
    return out


BEAM_NOTE = ("gain_ff_dBic: far-field gain on the aperture normal at this row's focus setting (all antenna losses, no "
             "feed-line loss). gain_at_range_dBic: 4 pi R^2 S_peak / P_horn, the gain a Friis budget needs to give the "
             "peak density at this range; it tends to gain_ff_dBic in the far field. bw3/bw10: full widths of the spot at "
             "-3/-10 dB from the peak, through the rectenna centre along x (offset plane) and y, in the rectenna plane (m) "
             "and as the angle they subtend at the aperture (deg). Free-space beam: a ground reflection (multipath) "
             "is in the rectenna metric and the maps, not in these figures.")


def _span0(D, R, lam):
    """Initial half-span of a beam cut: the aperture plus about two diffraction beamwidths at R."""
    return max(1.0, 0.75 * D + 2 * R * lam / D)


def axisym_beam(rays, R, lossf, p_horn, n=161):
    """Gain and beamwidth at range R for an axisymmetric aperture (rays as for density_profile)."""
    lam = 2 * math.pi / em.cfg.k
    s = sum(w for _, w in rays) * 2 * math.pi
    gain_ff = 4 * math.pi / lam ** 2 * abs(s) ** 2 * lossf
    rmax = max(r for r, _ in rays)
    span = _span0(2 * rmax, R, lam)
    for it in range(8):
        rhos = [span * i / (n - 1) for i in range(n)]
        prof = [lossf * p_horn * v for v in density_profile(rays, R, rhos)]
        peak = max(prof)
        if prof[-1] < 0.1 * peak or it == 7:
            break
        span *= 2
    pos = [-r for r in reversed(rhos[1:])] + rhos
    vals = list(reversed(prof[1:])) + prof
    return _beam_dict(R, gain_ff, peak, (pos, vals, pos, vals), p_horn, span)


def planar_beam(field, R, lossf, p_horn, cx, cy=0.0, n=161):
    """Gain and beamwidth at range R for a 2-D aperture field (xs, ys, A, h): cuts along x and y
    through the rectenna centre (cx, cy), widened until both fall below -10 dB at their ends."""
    lam = 2 * math.pi / em.cfg.k
    xs, ys, A, h = field
    if hasattr(A, "shape"):                     # numpy field
        s = complex(A.sum()) * h * h
        At = A.T
    else:
        s = sum(sum(r) for r in A) * h * h
        At = [list(col) for col in zip(*A)]
    gain_ff = 4 * math.pi / lam ** 2 * abs(s) ** 2 * lossf
    span = _span0(max(xs[-1] - xs[0], ys[-1] - ys[0]), R, lam)
    for it in range(8):
        g = [-span + 2 * span * i / (n - 1) for i in range(n)]
        sx = [lossf * p_horn * v[0] for v in fresnel_map(xs, ys, A, h, R, [cx + x for x in g], [cy])]
        sy = [lossf * p_horn * v[0] for v in fresnel_map(ys, xs, At, h, R, [cy + y for y in g], [cx])]
        peak = max(max(sx), max(sy))
        if max(sx[0], sx[-1], sy[0], sy[-1]) < 0.1 * peak or it == 7:
            break
        span *= 2
    return _beam_dict(R, gain_ff, peak, (g, sx, g, sy), p_horn, span)


def port_steps(sense, primed=False):
    """HFSS wave-port and CP excitation steps (shared by every design)."""
    ph = "+90" if sense == "LHCP" else "-90"
    x, y, z = ("X'", "Y'", "+Z'") if primed else ("X", "Y", "+Z")
    return [
        "Wave port on the waveguide end face with 2 modes: mode-1 integration line along %s, mode-2 along %s "
        "(the phase rule below assumes this order, with the horn radiating towards %s)." % (x, y, z),
        "Edit Sources: mode 1 and mode 2 EACH at half the 'Port power' in the per-distance table (their sum is the horn input "
        "power), phases 0 deg / %s deg -> %s from the horn." % (ph, sense),
        "Check on the horn alone that Gain%s > Gain%s on boresight; if not, flip the sign of the mode-2 phase."
        % (sense, "RHCP" if sense == "LHCP" else "LHCP"),
    ]


def xyz(v):
    """3-vector (m) -> {'mm': [...], 'in': [...]} for the GUI/JSON."""
    return {"mm": [mm(c) for c in v], "in": [inch(c) for c in v]}


def copol_table(fp):
    """(theta deg array, co-polar power per steradian-weight table |co|^2 / total) of a feed pattern, as numpy arrays
    cached on the pattern (every setting of a design re-reads them)."""
    t = fp.__dict__.get("_copol_np")
    if t is None:
        t = fp.__dict__["_copol_np"] = (np.array(fp.th), np.array([abs(c) ** 2 for c in fp.co]) / fp.total)
    return t


def paraboloid_first_hit(X, r, f):
    """First crossing s of the rays X + s r with the parent paraboloid x^2 + y^2 = 4 f z (numpy or scalars; X and r are
    (x, y, z) triples). Returns (s, hit): s is the nearer root, or the farther one if the nearer is within 1e-6 m
    behind the start; hit is False where the ray misses (negative discriminant or no transverse direction), with s
    then meaningless."""
    f4 = 4 * f
    A = r[0] * r[0] + r[1] * r[1]
    B = 2 * (X[0] * r[0] + X[1] * r[1]) - f4 * r[2]
    C = X[0] * X[0] + X[1] * X[1] - f4 * X[2]
    disc = B * B - 4 * A * C
    hit = (disc >= 0) & (A >= 1e-12)
    with np.errstate(invalid="ignore", divide="ignore"):
        sq = np.sqrt(np.where(hit, disc, 0.0))
        Ad = np.where(hit, A, 1.0)
        s = (-B - sq) / (2 * Ad)
        s = np.where(s <= 1e-6, (-B + sq) / (2 * Ad), s)
    return s, hit


def evaluate_adapter(ad, spec, distances=None, keep_profiles=False, **kw):
    """The thin evaluate() of every type: core.evaluate over the adapter ad (its own rectenna if it has one) and
    the spec's cases (or the explicit distances)."""
    from .. import core                      # core imports this module, so the import is local
    rect = getattr(ad, "rect", None) or Rectenna.from_spec(spec)
    return core.evaluate(ad, spec, rect, cases_for(spec, distances), keep_profiles=keep_profiles, **kw)


def near_field_frame(x0, zap, y_per_m=0.0, note="on the axis"):
    """The describe() 'nf' entry: where the near-field rectangle is centred (x0, m), the aperture plane height (zap, m),
    the lateral offset per metre of range (squint, y_per_m) and the sentence the build sheet prints."""
    return dict(x0=x0, zap=zap, y_per_m=y_per_m, note=note)


def describe_result(variables, curves, horn_build, geometry, nf, horn, polarisation, horn_mouth_height=None,
                    toolkit=None, **extra):
    """The dict every geometry module's describe(spec, geo, fp, info, ev) returns (consumed by designer.finalise and
    writer.build_sheet):

      variables          [(name, value string, description)]: HFSS design variables
      curves             [dict]: surfaces to draw (name, X/Y/Z expressions or points_mm, ranges, end_points, ...)
      horn_build         [str]: HFSS build steps (feed coordinate system, horn, wave port, polarisation note)
      geometry           dict of the labelled geometry numbers of the Geometry table (values float / both(...) / str)
      nf                 near_field_frame(...): where the near-field rectangle is centred
      horn               horn_geometry(fp) dict (or the elliptical-feed record of the fan beam)
      polarisation       one-line statement of the polarisation chain
      horn_mouth_height  both(z) of the horn mouth for axisymmetric types, else None
      toolkit            the HFSS Toolkit parameters (raised Cassegrain only), else None
      extra              optional blocks: toolkit_checks, granet, po_check, profiles
    """
    return dict(variables=variables, curves=curves, horn_build=horn_build, geometry=geometry, toolkit=toolkit, nf=nf,
                horn=horn, horn_mouth_height=horn_mouth_height, polarisation=polarisation, **extra)
