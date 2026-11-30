"""Physical / safety metrics of one design at one focus setting and one case (trade study plan §3 metric 7, TS3).

    physical_metrics(spec, D, choice, setting, case) -> dict

The design is rebuilt the way designer._operate builds it (designer._build + the type's core.Adapter), the aperture
field of `setting` (the adapter's axes: (dx, dz) m for the offset duals, (dz,) m for the axisymmetric Cassegrains)
is traced once, and the metrics below are computed from it. Supported: offset_cassegrain, offset_gregorian (GO ray
trace OffsetGregorian.ray), cassegrain, cassegrain_vertex, cassegrain_shaped, gregorian (meridional trace geo.trace).

Where each number comes from
----------------------------
* blockage        offset duals: no aperture blockage by construction; `clear` is og.clearance_issues (the check
                  behind the operating rows' clear_of_beams). Axisymmetric: the central blockage radius the adapter
                  uses (ad.rb, cassegrain._block: sub or horn shadow), as an area fraction (r_b / (D/2))^2 and as the
                  feed power that lands inside it (Milligan Eq. 8-8/8-10: the scattered part counts as spillover-like
                  loss, the area as lost aperture); struts: the area term of struts.strut_blockage (Milligan Sec. 8-14, Eq. 8-73).
* sub size        diameter / lambda (offset: the rim's longest chord Ds_major and its width across the plane of
                  symmetry Ds_minor; axisymmetric: the built diameter Ds_phys). Warning below 30 lambda: GO sub
                  shaping and the Table 8-4 diffraction estimate are not reliable there (CLAUDE.md physics rule 4).
* horn            horn.horn_geometry(fp, mm_step=False) (the horn table's numbers): aperture diameter, flare length,
                  flare + input waveguide length.
* envelope        bounding box of the reflector, sub and horn outlines in the plane of symmetry as schematic.build
                  draws them (x across the boresight in the offset plane, z along the boresight; main vertex at z = 0),
                  with the sub moved by the setting; the width across that plane is the main dish's D.
* spillover       Milligan Eq. 8-8 with the feed's total (co + cross) power pattern, integrated over the feed rays
                  that miss the (moved) subreflector, and over those that hit it but miss the main reflector (GO).
                  Offset duals: a (u, v) stereographic feed mesh, dOmega = 4 du dv / (1 + u^2 + v^2)^2 (the mesh and
                  the solid-angle weight of the ray-tube mesh), the sub/main hit flags of OffsetGregorian.ray.
                  Axisymmetric: theta grid, sub rim from the built sub, main hits from geo.trace.
                  Bookkeeping check: spill_sub + spill_main + blocked + on_aperture = 1 (returned as `power_check`).
                  The Table 8-4 sub diffraction loss of the loss budget is listed beside it (a separate, GTD, item).
* first sidelobe  highest of the first local maxima outside the main lobe (main lobe = the outermost points at or
                  above half the peak), both sides of two principal cuts through the peak:
                  far field  |sum A exp(j k (x u + y v)) h^2|^2 (planar; the radiation integral, Milligan Eq. 2-21 in
                             the far-field limit) or |2 pi sum w J0(k u r)|^2 (axisymmetric, Eq. 2-21's Hankel form)
                  near field nearfield.fresnel_map / density_profile cuts in the beam-normal plane at the case range
                  through the rectenna centre (the beam aim). Test values: uniform circular aperture -17.57 dB
                  (Milligan Eq. 4-88b), (1 - (r/a)^2)^n, n = 1, 2: -24.6, -30.6 dB (Balanis 3rd ed. Table 7.2).
* outside wing    1 - P_wing / P_beam on the level rectenna plane at the case range: P_wing = Rectenna.eval_values'
                  p_rect / p_horn (level-plane density x cos psi already, case.factor), P_beam = loss factor x the GO
                  co-polar feed power that reaches the aperture (the beam's total power; it all crosses the level
                  plane). `window_check` integrates the Fresnel density over a +-12 lambda R / D window in the
                  beam-normal plane: its ratio to P_beam shows the energy bookkeeping closes (Parseval).
"""
import math
import warnings

import numpy as np
from scipy.special import j0

from . import em
from . import core
from .horn import horn_geometry, use as horn_use
from .nearfield import Rectenna, fresnel_map, density_profile

GO_SUB_MIN_LAMBDA = 30.0          # CLAUDE.md physics rule 4: GO is unreliable for subs below ~30 lambda
OFFSET_DUALS = ("offset_cassegrain", "offset_gregorian")
AXISYM_DUALS = ("cassegrain", "cassegrain_vertex", "cassegrain_shaped", "gregorian")


# ---------------------------------------------------------------------------------------------------------------
# generic helpers (tested on closed forms in tests/test_trade_metrics.py)
# ---------------------------------------------------------------------------------------------------------------
def feed_power_table(fp, co_only=False):
    """(theta rad array, power per steradian / W array) of a FeedPattern: (|co|^2 + |xp|^2) / (2 pi total), the
    normalisation of FeedPattern.co_pow (fp.total = sum over the table of (|co|^2 + |xp|^2) sin theta dtheta)."""
    th = np.radians(np.asarray(fp.th, float))
    p = np.abs(np.asarray(fp.co)) ** 2
    if not co_only:
        p = p + np.abs(np.asarray(fp.xp)) ** 2
    return th, p / fp.total / (2 * math.pi)


def feed_fraction(fp, theta_e, co_only=False):
    """Fraction of the feed power radiated within the cone theta <= theta_e (rad), Milligan Eq. 8-8's ratio for a
    rotationally symmetric (BOR1, CP) feed: the cumulative trapezoid sum of U sin theta dtheta 2 pi, divided by its
    total over the tabulated pattern."""
    th, U = feed_power_table(fp, co_only)
    g = U * np.sin(th) * 2 * math.pi
    cum = np.concatenate(([0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(th))))
    return float(np.interp(theta_e, th, cum) / feed_fraction_total(fp))


def feed_fraction_total(fp):
    th, U = feed_power_table(fp)
    g = U * np.sin(th) * 2 * math.pi
    return float(np.sum(0.5 * (g[1:] + g[:-1]) * np.diff(th)))


def first_sidelobe_db(pos, vals):
    """First and peak sidelobe (dB relative to the peak) of a power cut vals(pos).

    Main lobe = from the first to the last point at or above half the peak (so a focused near-field spot with a dip in
    the middle is one lobe). From each end walk outward down to the first local minimum (the first null) and then up
    to the first local maximum: the first sidelobe. The peak sidelobe is the largest value beyond the first null on
    that side (a shoulder with ripple can put a small first maximum before a larger one). Returns
    (first_dB, first_pos, peak_dB, peak_pos), each the larger of the two sides; None where no side resolves one
    (the cut ends while still falling or rising: widen it)."""
    v = np.asarray(vals, float)
    pk = v.max()
    db = lambda x: 10 * math.log10(x / pk) if x > 0 else -math.inf
    above = np.nonzero(v >= 0.5 * pk)[0]
    first, peak = (None, None), (None, None)
    for start, step in ((above[-1], 1), (above[0], -1)):
        j, n = start, len(v)
        while 0 <= j + step < n and v[j + step] <= v[j]:
            j += step
        if not 0 <= j + step < n:
            continue
        tail = np.arange(j, n) if step > 0 else np.arange(j, -1, -1)
        jp = tail[np.argmax(v[tail])]
        if peak[0] is None or db(v[jp]) > peak[0]:
            peak = (db(v[jp]), float(pos[jp]))
        while 0 <= j + step < n and v[j + step] >= v[j]:
            j += step
        if not 0 <= j + step < n:          # still rising at the end of the cut: not a resolved sidelobe
            continue
        if first[0] is None or db(v[j]) > first[0]:
            first = (db(v[j]), float(pos[j]))
    return first + peak


def far_field_planar(f, lam, D, n_coarse=49, n_fine=401, span=10.0):
    """Far-field power cuts of a planar aperture field f = (xs, ys, A, h): the radiation integral
    F(u, v) = sum A exp(j k (x u + y v)) h^2 (u, v direction sines), two principal cuts through the peak of a coarse
    +-6 lambda/D map. Returns (u_fine, |F|^2 along u at v0, |F|^2 along v at u0)."""
    xs, ys, A, h = f
    A = np.asarray(A, complex)
    x = np.asarray(xs, float) - np.mean(xs)
    y = np.asarray(ys, float) - np.mean(ys)
    k = 2 * math.pi / lam
    u = lam / D * np.linspace(-6, 6, n_coarse)
    F = np.exp(1j * k * np.outer(u, x)) @ A @ np.exp(1j * k * np.outer(y, u))
    i, j = np.unravel_index(np.argmax(np.abs(F)), F.shape)
    u0, v0 = u[i], u[j]
    g = lam / D * np.linspace(-span, span, n_fine)
    cx = np.abs(np.exp(1j * k * np.outer(u0 + g, x)) @ A @ np.exp(1j * k * y * v0)) ** 2
    cy = np.abs(np.exp(1j * k * x * u0) @ A @ np.exp(1j * k * np.outer(y, v0 + g))) ** 2
    return g, cx, cy


def far_field_axisym(rays, lam, D, n=401, span=10.0):
    """Far-field power cut of an axisymmetric field (rays [(r, w)], w = A r dr): |2 pi sum w J0(k u r)|^2, mirrored to
    +-span lambda/D. Returns (u, |F|^2)."""
    r = np.array([v[0] for v in rays])
    w = np.array([v[1] for v in rays], complex)
    k = 2 * math.pi / lam
    u = lam / D * np.linspace(0, span, n)
    F = np.abs(2 * math.pi * (j0(k * np.outer(u, r)) @ w)) ** 2
    return np.concatenate((-u[:0:-1], u)), np.concatenate((F[:0:-1], F))


# ---------------------------------------------------------------------------------------------------------------
# spillover: GO feed-ray bookkeeping per reflector family
# ---------------------------------------------------------------------------------------------------------------
def _spill_offset(geo, fp, T, n=301):
    """Feed power (fractions of the total feed power) missing the moved sub, hitting the sub but missing the main,
    and reaching the aperture (co-polar only, the power the GO aperture field carries)."""
    import copy
    big = copy.copy(geo)
    big.D = 1e9                          # main rim never limits: OffsetGregorian.ray's ok flag is then the sub hit
    th_tab, U_tot = feed_power_table(fp)
    _, U_co = feed_power_table(fp, co_only=True)
    # mesh over the sub cone with margin; the sub moves only a few % of its distance from the feed
    smax = 1.5 * math.tan((geo.theta_e + geo.circ_err) / 2 + math.radians(3))
    us = np.linspace(-smax, smax, n)
    du = us[1] - us[0]
    on_sub = np.zeros((n, n), bool)
    ok = np.zeros((n, n), bool)
    for i, u in enumerate(us):
        for j, v in enumerate(us):
            r = big.ray(u, v, T)
            if r is not None and r[5]:
                on_sub[i, j] = True
                r2 = geo.ray(u, v, T)
                ok[i, j] = r2 is not None and r2[5]
    U, V = np.meshgrid(us, us, indexing="ij")
    rr = U * U + V * V
    th = 2 * np.arctan(np.sqrt(rr))
    dom = 4 / (1 + rr) ** 2 * du * du
    w_tot = np.interp(th, th_tab, U_tot, right=0.0) * dom
    w_co = np.interp(th, th_tab, U_co, right=0.0) * dom
    tot = feed_fraction_total(fp)
    return dict(spill_sub=1 - float(w_tot[on_sub].sum()) / tot, spill_main=float(w_tot[on_sub & ~ok].sum()) / tot,
                blocked=0.0, on_aperture=float(w_tot[ok].sum()) / tot, beam_co=float(w_co[ok].sum()) / tot)


def _spill_axisym(ad, dz, n=4000):
    """As _spill_offset for the axisymmetric Cassegrains: theta grid to 90 deg; a ray past the built sub rim is sub
    spillover, one inside it that geo.trace drops (beyond the GO sub rim, or past the main rim) is main spillover,
    one landing inside the central blockage radius ad.rb is blocked."""
    geo, fp = ad.geo, ad.fp
    if hasattr(geo, "sub"):                      # shaped: tabulated sub profile, rim last
        r_rim, z_rim = geo.sub[-1]
    elif hasattr(geo, "sub_z"):                  # regular Gregorian: ellipsoid
        r_rim = geo.Ds_phys / 2
        z_rim = geo.z_rim
    else:                                        # hyperboloid at the built diameter (as cassegrain._losses)
        r_rim = geo.Ds_phys / 2
        z_rim = geo.z_hc + geo.a * math.sqrt(1 + r_rim ** 2 / geo.b ** 2)
    th_sub = math.atan2(r_rim, z_rim + dz - geo.z_feed)
    th_tab, U_tot = feed_power_table(fp)
    _, U_co = feed_power_table(fp, co_only=True)
    th = (np.arange(n) + 0.5) * (math.pi / 2) / n
    dth = math.pi / 2 / n
    w_tot = np.interp(th, th_tab, U_tot, right=0.0) * np.sin(th) * 2 * math.pi * dth
    w_co = np.interp(th, th_tab, U_co, right=0.0) * np.sin(th) * 2 * math.pi * dth
    sub_hit = th <= th_sub
    r_ap = np.array([(lambda t: np.nan if t is None else t[0])(geo.trace(t, dz)) if s else np.nan
                     for t, s in zip(th, sub_hit)])
    main_hit = ~np.isnan(r_ap)
    blk = main_hit & (np.nan_to_num(r_ap, nan=0.0) < ad.rb)
    ap = main_hit & ~blk
    tot = feed_fraction_total(fp)
    return dict(spill_sub=1 - float(w_tot[sub_hit].sum()) / tot, spill_main=float(w_tot[sub_hit & ~main_hit].sum()) / tot,
                blocked=float(w_tot[blk].sum()) / tot, on_aperture=float(w_tot[ap].sum()) / tot,
                beam_co=float(w_co[ap].sum()) / tot)


# ---------------------------------------------------------------------------------------------------------------
# the metrics
# ---------------------------------------------------------------------------------------------------------------
def build_adapter(spec, D, choice):
    """(geo, fp, info, ad) as designer._operate builds them (same frequency / horn setup as designer.finalise)."""
    from . import designer
    em.set_frequency(spec.freq_hz)
    horn_use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)
    geo, fp, info, ad = designer.build_adapter(spec, D, choice)[:4]
    return geo, fp, info, ad


def _envelope(spec, geo, fp, info, T, hg):
    """Bounding box, in the plane of symmetry, of the main and sub profiles (as schematic.build draws them; the sub
    moved by T) and the horn outline (mouth disc to the end of the input guide, as schematic._horn_outline). Not
    schematic.build itself: its horn outline re-solves the dual-mode step by mode matching (~100 s per horn)."""
    lin = np.linspace(-1.0, 1.0, 201)
    if spec.antenna in OFFSET_DUALS:
        x = geo.H + geo.D / 2 * lin
        pts = list(zip(x, x * x / (4 * geo.f)))
        w0 = (-geo.sigma * geo.u0[0], -geo.sigma * geo.u0[2])
        for a in geo.psie * lin:                       # sub profile: rim-cone directions from F (schematic)
            c, s_ = math.cos(a), math.sin(a)
            P, _ = geo.sub_point_from_F((w0[0] * c + w0[1] * s_, 0.0, -w0[0] * s_ + w0[1] * c))
            pts.append((P[0] + T[0], P[2] + T[2]))
        fa = geo.feed_axis
        mouth, (ax, az) = (geo.Fp[0] + fp.pc * fa[0], geo.Fp[2] + fp.pc * fa[2]), (fa[0], fa[2])
    else:
        if hasattr(geo, "main_z"):                     # shaped: tabulated profiles
            pts = [(sg * r, z) for r, z in zip(geo.main_r, geo.main_z) for sg in (1, -1)]
            pts += [(sg * r, z + T[2]) for r, z in geo.sub for sg in (1, -1)]
        else:
            r = geo.D / 2 * lin
            pts = list(zip(r, r * r / (4 * geo.f)))
            rs = geo.Ds_phys / 2 * lin
            if hasattr(geo, "sub_z"):                  # regular Gregorian: ellipsoid
                pts += [(r_, geo.sub_z(r_) + T[2]) for r_ in rs]
            else:
                pts += list(zip(rs, geo.z_hc + T[2] + geo.a * np.sqrt(1 + rs ** 2 / geo.b ** 2)))
        mouth, (ax, az) = (0.0, info["z_mouth"]), (0.0, 1.0)
    L = hg["flare_length"] + hg["waveguide_length"]
    for s_, r_ in ((0.0, hg["aperture_radius"]), (-L, hg["waveguide_radius"])):
        pts += [(mouth[0] + s_ * ax - sg * r_ * az, mouth[1] + s_ * az + sg * r_ * ax) for sg in (1, -1)]
    xs, zs = [float(p[0]) for p in pts], [float(p[1]) for p in pts]
    return dict(along_boresight_m=round(max(zs) - min(zs), 3), width_offset_plane_m=round(max(xs) - min(xs), 3),
                width_across_m=round(geo.D, 3), x_range_m=[round(min(xs), 3), round(max(xs), 3)],
                z_range_m=[round(min(zs), 3), round(max(zs), 3)])


def _worst(results):
    """Per field of first_sidelobe_db's tuple, the cut with the highest level (positions follow their level)."""
    results = list(results)
    pick = lambda i: max(results, key=lambda t: -math.inf if t[i] is None else t[i])
    a, b = pick(0), pick(2)
    return a[0], a[1], b[2], b[3]


def _db(x):
    return round(10 * math.log10(x), 3) if x > 0 else None


def physical_metrics(spec, D, choice, setting, case, n_spill=None):
    """Physical / safety metrics of design (D, choice) at focus setting `setting` (tuple in the adapter's axes order,
    metres) and operating case `case` (a spec.Case, e.g. spec.cases()[i]). See the module docstring for the source
    of each number. Returns a dict; `warnings` lists validity flags (also issued as RuntimeWarning)."""
    if spec.antenna not in OFFSET_DUALS + AXISYM_DUALS:
        raise ValueError("physical_metrics supports %s, not %s" % (OFFSET_DUALS + AXISYM_DUALS, spec.antenna))
    geo, fp, info, ad = build_adapter(spec, D, choice)
    lam = em.cfg.lam
    offset = spec.antenna in OFFSET_DUALS
    setting = tuple(setting)
    T = (setting[0], 0.0, setting[1]) if offset else (0.0, 0.0, setting[0])
    warn = []
    field = ad.field(setting)
    if field is None:
        raise RuntimeError("setting %s is infeasible for this design" % (setting,))
    field = core._aim(ad, field, case)

    # blockage, sub size
    if offset:
        from .geometries.offset_gregorian import clearance_issues
        issues = clearance_issues(geo, fp, T)
        block = dict(area_fraction=0.0, strut_area_fraction=0.0, clear=not issues, issues=issues or None)
        sub = dict(major_lambda=round(geo.Ds_major / lam, 1), minor_lambda=round(geo.Ds_minor / lam, 1),
                   major_m=round(geo.Ds_major, 3), minor_m=round(geo.Ds_minor, 3))
        ds_min = min(geo.Ds_major, geo.Ds_minor)
        sp = _spill_offset(geo, fp, T, n_spill or 301)
    else:
        # strut shadow area, the area term of struts.strut_blockage (Milligan Eq. 8-73), struts from the sub rim
        strut_area = spec.strut_count * spec.strut_diameter_m * (geo.D / 2 - geo.Ds_phys / 2) / (math.pi * (geo.D / 2) ** 2)
        block = dict(area_fraction=round((ad.rb / (geo.D / 2)) ** 2, 5), radius_m=round(ad.rb, 4),
                     strut_area_fraction=round(strut_area, 5), clear=True, issues=None)
        sub = dict(diameter_lambda=round(geo.Ds_phys / lam, 1), diameter_m=round(geo.Ds_phys, 3))
        ds_min = geo.Ds_phys
        sp = _spill_axisym(ad, setting[0], n_spill or 4000)
    block["feed_power_fraction"] = round(sp["blocked"], 5)
    if ds_min / lam < GO_SUB_MIN_LAMBDA:
        warn.append("subreflector %.1f lambda < %g lambda: GO sub design and the Table 8-4 diffraction estimate are "
                    "not reliable (CLAUDE.md rule 4); check with physical optics" % (ds_min / lam, GO_SUB_MIN_LAMBDA))

    # horn
    hg = horn_geometry(fp, mm_step=False)
    horn = dict(aperture_diameter_m=round(2 * hg["aperture_radius"], 4), flare_length_m=round(hg["flare_length"], 4),
                length_with_waveguide_m=round(hg["flare_length"] + hg["waveguide_length"], 4),
                aperture_diameter_lambda=round(2 * hg["aperture_radius"] / lam, 2))

    # spillover (and the loss budget's GTD sub diffraction beside it)
    diff = next((it for it in ad.budget["items"] if it["item"] == "sub diffraction"), None)
    spill = dict(sub=round(sp["spill_sub"], 5), main=round(sp["spill_main"], 5),
                 total=round(sp["spill_sub"] + sp["spill_main"], 5),
                 sub_dB=_db(1 - sp["spill_sub"]), total_dB=_db(1 - sp["spill_sub"] - sp["spill_main"]),
                 sub_diffraction_table_8_4_dB=diff["loss_dB"] if diff else None,
                 power_check=round(sp["spill_sub"] + sp["spill_main"] + sp["blocked"] + sp["on_aperture"], 5))

    # first sidelobes: far field and near-field cuts at the case range
    R = case.R
    span = 8 * lam * R / D
    g = np.linspace(-span, span, 401)
    if isinstance(field, core.PlanarField):
        uu, fx, fy = far_field_planar(field.f, lam, D)
        ff = _worst(first_sidelobe_db(uu, c) for c in (fx, fy))
        xs, ys, A, h = field.f
        A = np.asarray(A)
        nx = np.array(fresnel_map(xs, ys, A, h, R, list(field.cx + g), [field.cy]))[:, 0]
        ny = np.array(fresnel_map(ys, xs, A.T, h, R, list(field.cy + g), [field.cx]))[:, 0]
        nf = _worst(first_sidelobe_db(g, c) for c in (nx, ny))
        W = 12 * lam * R / D
        gw = np.linspace(-W, W, 241)
        Sw = np.array(fresnel_map(xs, ys, A, h, R, list(field.cx + gw), list(field.cy + gw)))
        p_window = float(Sw.sum()) * (gw[1] - gw[0]) ** 2
    else:
        uu, fr = far_field_axisym(field.rays, lam, D)
        ff = first_sidelobe_db(uu, fr)
        rho = np.linspace(0, span, 201)
        pr = np.array(density_profile(field.rays, R, list(rho)))
        nf = first_sidelobe_db(np.concatenate((-rho[:0:-1], rho)), np.concatenate((pr[:0:-1], pr)))
        rw = np.linspace(0, 12 * lam * R / D, 2401)
        Sr = np.array(density_profile(field.rays, R, list(rw)))
        p_window = float(np.trapezoid(Sr * 2 * math.pi * rw, rw))
    r = lambda x, k: None if x is None else round(x, k)
    lobes = dict(far_field_dB=r(ff[0], 2), far_field_u=r(ff[1], 6), far_field_peak_dB=r(ff[2], 2),
                 near_field_dB=r(nf[0], 2), near_field_offset_m=r(nf[1], 2), near_field_peak_dB=r(nf[2], 2),
                 near_field_peak_offset_m=r(nf[3], 2))
    if ff[0] is None or nf[0] is None:
        warn.append("first sidelobe not resolved in a cut (far %s, near %s)" % (ff[0], nf[0]))

    # power on / outside the wing (level plane)
    rect = getattr(ad, "rect", None) or Rectenna.from_spec(spec)
    ev = field.score(rect, spec, case, ad.lossf)[1]
    on = ev["p_rect"] / ev["p_horn"] if ev["p_horn"] > 0 else 0.0
    beam = ad.lossf * sp["beam_co"]
    wing = dict(on_wing_fraction=round(on / beam, 5), outside_wing_fraction=round(1 - on / beam, 5),
                beam_power_per_horn_W=round(beam, 5), on_wing_per_horn_W=round(on, 5),
                window_check=round(ad.lossf * p_window / beam, 4))

    for w in warn:
        warnings.warn(w, RuntimeWarning, stacklevel=2)
    return dict(antenna=spec.antenna, D=D, choice=list(choice) if choice is not None else None,
                setting_m=list(setting), range_m=round(R, 1),
                slant_deg=round(math.degrees(case.psi), 2) if case.slant else 0.0,
                blockage=block, sub=sub, horn=horn, envelope=_envelope(spec, geo, fp, info, T, hg), spillover=spill,
                first_sidelobe=lobes, wing=wing, warnings=warn)
