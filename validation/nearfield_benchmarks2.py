"""Second set of near-field / power-beaming benchmarks (notes in literature/fem_benchmarks/nearfield/ and
literature/hfss_benchmarks/nearfield/), through the package's propagators:

  jpl_horn   Dickinson & Brown 1975, 57 cm Potter horn, 2.45 GHz, 630 W, rectenna at 1.702 m (measured).
             beamdesign.horn.FeedPattern (dual mode) -> po_dual.horn_aperture_source (exact vector Huygens source,
             po_dual.radiate); the same aperture co-pol field also through nearfield.fresnel_map and a scalar RS sum.
  goldstone  Dickinson 1975, 26 m DSS-13, 2.388 GHz, 24.5 m^2 rectenna at 1.54 km (measured). Tapered circular
             aperture, nearfield.density_profile (Fresnel; quartic term ~1e-4 rad) + RS on axis.
  backer     Backer 2019, HFSS focal shift of 1.216 m / 0.912 m square apertures focused at 10 m / 5 m, 5.8 GHz.
  vaquero    Vaquero 2021, 120 mm transmitarray focused at 150 mm, 28 GHz (CST + measured), incl. offset feeds.
  zheng      Zheng 2024, 2.4 m -10 dB aperture, 2.45 GHz, rectenna at 11 m.
  zhu        Zhu 2026, 1.7 m square focused at 90 m, 37 GHz, beam collection into a 0.4 m-radius disc, 30-100 m.

Each function returns {model, published, difference, verdict}. "Exact" here is the scalar Rayleigh-Sommerfeld (RS1)
sum of physics_audit.rs_exact (generalised to arbitrary points), or for the horn the vector Huygens radiation of
po_dual.radiate. Run times are recorded in the JSON (key runtime_s); every function runs in < 30 s (backer ~15 s,
the rest < 7 s with numba), so all are usable from pytest.

    python -m validation.nearfield_benchmarks2 [name ...]     -> validation/nearfield_benchmarks2.json
"""
import json, math, pathlib, sys, time
import numpy as np

from reflector_design.beamdesign import em, horn
REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign.nearfield import fresnel_map, density_profile

OUT = REPO / "validation" / "nearfield_benchmarks2.json"


# ------------------------------------------------------------------------------------------------ helpers
def rs_points(xs, ys, A, h, P, chunk=3_000_000):
    """Scalar RS1 field (|u|^2 = density per W, normalised like fresnel_map) of the aperture field A on the grid
    xs x ys (cell h, plane z = 0) at points P (M,3) - physics_audit.rs_exact for arbitrary points."""
    k = em.cfg.k
    Xa, Ya = np.meshgrid(xs, ys, indexing="ij")
    Af = np.asarray(A, dtype=complex).ravel()
    m = Af != 0
    Xa, Ya, Af = Xa.ravel()[m], Ya.ravel()[m], Af[m]
    P = np.atleast_2d(np.asarray(P, dtype=float))
    out = np.empty(len(P), dtype=complex)
    st = max(1, chunk // len(Af))
    for i in range(0, len(P), st):
        p = P[i:i + st]
        z = p[:, 2:3]
        r = np.sqrt((p[:, 0:1] - Xa) ** 2 + (p[:, 1:2] - Ya) ** 2 + z * z)
        out[i:i + st] = (Af * (z / r) * (1j * k + 1 / r) * np.exp(-1j * k * (r - z)) / r).sum(1) * h * h / (2 * math.pi)
    return out


def fresnel_axis(xs, ys, A, h, zs):
    return np.array([fresnel_map(xs, ys, A, h, z, [0.0], [0.0])[0][0] for z in zs])


def axis_pts(zs):
    return np.column_stack([np.zeros(len(zs)), np.zeros(len(zs)), zs])


def crossing(x, y, level, i0, step):
    """x where y first drops below level walking from index i0 in direction step (linear interpolation)."""
    i = i0
    while 0 <= i + step < len(y) and y[i + step] >= level:
        i += step
    if not 0 <= i + step < len(y):
        return float("nan")
    j = i + step
    return float(x[i] + (level - y[i]) * (x[j] - x[i]) / (y[j] - y[i]))


def axial_metrics(zs, S, F=None):
    """Axial density S(z): peak position, field ratios, -3 dB (half-power) interval."""
    i = int(np.argmax(S))
    out = dict(z_peak=round(float(zs[i]), 4))
    lo, hi = crossing(zs, S, S[i] / 2, i, -1), crossing(zs, S, S[i] / 2, i, 1)
    out.update(z_3dB_lo=round(lo, 4), z_3dB_hi=round(hi, 4), dof_3dB=round(hi - lo, 4))
    if F is not None:
        out["E_F_over_Epk"] = round(math.sqrt(float(np.interp(F, zs, S)) / S[i]), 4)
    return out


def square_grid(L, n):
    h = L / n
    xs = -L / 2 + (np.arange(n) + 0.5) * h
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    return xs, h, X, Y


def normalise(A, h):
    return A / math.sqrt(float(np.sum(np.abs(A) ** 2)) * h * h)


def cos_ped(X, Y, L, edge_db):
    """Separable cos-on-pedestal amplitude, edge level edge_db (field) at the side centres."""
    c = 10 ** (edge_db / 20)
    return (c + (1 - c) * np.cos(math.pi * X / L)) * (c + (1 - c) * np.cos(math.pi * Y / L))


def horn_illum(X, Y, feed, n_pow):
    """Amplitude on the z = 0 plane of a cos^n_pow (power) feed at `feed` aimed at the origin, with 1/r spreading."""
    f = np.asarray(feed, dtype=float)
    d = np.stack([X - f[0], Y - f[1], -f[2] * np.ones_like(X)], -1)
    r = np.linalg.norm(d, axis=-1)
    ax = -f / np.linalg.norm(f)
    c = np.clip((d @ ax) / r, 0, 1)
    return c ** (n_pow / 2) / r, r


def n_for_gain(g_dbi):
    return 10 ** (g_dbi / 10) / 2 - 1          # cos^n power pattern: D = 2 (n + 1)


def verdict(ok, text):
    return ("PASS: " if ok else "FAIL: ") + text


# ------------------------------------------------------------------------------------------------ 1 JPL horn
def jpl_horn():
    """Two TM11 levels: the package's dual-mode design rule (alpha minimising the cross-polar power, i.e. equal E/H
    patterns, within the -10 dB cone ~12 deg) and Potter's exact E-plane edge cancellation (horn.potter_alpha)."""
    em.set_frequency(2.45e9)
    alphas = np.arange(0.30, 0.90001, 0.01)
    al_x = float(alphas[int(np.argmin([horn._xpol_in_cone(0.285, 0.0, 12.0, x) for x in alphas]))])
    out = {nm: _jpl(al) for nm, al in (("xpol_min_alpha", al_x), ("potter_edge_alpha", horn.potter_alpha()))}
    return dict(model={nm: o[0] for nm, o in out.items()}, published=out["xpol_min_alpha"][1],
                difference={nm: o[2] for nm, o in out.items()},
                verdict=" | ".join("%s: %s" % (nm, o[3]) for nm, o in out.items()))


def _jpl(al):
    lam, k = em.cfg.lam, em.cfg.k
    a, P_rad, z_rx, r_rx = 0.285, 630 * 0.99, 1.702, 0.570
    zs = np.arange(0.25, 1.80001, 0.01)                 # from 0.25 m: beyond the near-aperture axial ripple
    fit = {10: -0.54, 20: -2.17, 30: -4.88, 40: -8.68, 50: -13.57}

    def source(S):
        fp = horn.FeedPattern(a, S, kind="dual_mode", alpha=al, dth=0.25)
        return fp, po_dual.horn_aperture_source(fp, (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), pol="x", step=lam / 12)

    def sz(fields, Pa, pts):
        E, H = fields(pts)
        return 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pa

    def polar(fields, Pa, rmax, nr, nphi=8):
        """Power fraction through the disc rmax at z_rx (x-pol density has quadrant symmetry: phi in 0..90 deg)."""
        rr = (np.arange(nr) + 0.5) * rmax / nr
        pp = (np.arange(nphi) + 0.5) * (math.pi / 2) / nphi
        R, Ph = np.meshgrid(rr, pp, indexing="ij")
        pts = np.column_stack([(R * np.cos(Ph)).ravel(), (R * np.sin(Ph)).ravel(), np.full(R.size, z_rx)])
        s = sz(fields, Pa, pts).reshape(R.shape)
        return float(np.sum(s * R) * (rmax / nr) * (math.pi / 2 / nphi) * 4), rr, s

    scan = []
    for S in (0.0, 0.025, 0.05, 0.075, 0.1, 0.15, 0.2):
        fp, (fields, Pa) = source(S)
        s = sz(fields, Pa, axis_pts(zs)) * P_rad / 10                     # mW/cm^2
        i = int(np.argmax(s))
        coll, _, _ = polar(fields, Pa, r_rx, 60)
        scan.append(dict(S_edge_lag_lambda=S, axial_peak_mW_cm2=round(float(s[i]), 1), z_peak_m=round(float(zs[i]), 3),
                         at_0p5m_mW_cm2=round(float(np.interp(0.5, zs, s)), 1), collection=round(coll, 4)))
    s0 = scan[0]
    s01 = next(r for r in scan if r["S_edge_lag_lambda"] == 0.1)

    # uniform-phase horn in detail: vector profile, total power, arc pattern, scalar Fresnel / RS of the same aperture
    fp, (fields, Pa) = source(0.0)
    tot, _, _ = polar(fields, Pa, 6.0, 600)                               # flux through a 6 m-radius disc at 1.702 m
    rho = np.arange(0.0, 0.601, 0.02)
    prof = {}
    for name, ph in (("E_plane", 0.0), ("H_plane", math.pi / 2), ("diag", math.pi / 4)):
        pts = np.column_stack([rho * math.cos(ph), rho * math.sin(ph), np.full(len(rho), z_rx)])
        prof[name] = sz(fields, Pa, pts)
    mean = (prof["E_plane"] + prof["H_plane"] + 2 * prof["diag"]) / 4    # cos(2 phi) / cos(4 phi) azimuthal average
    db = {key: 10 * np.log10(v / v[0]) for key, v in dict(prof, phi_avg=mean).items()}
    prof_cmp = {r: dict(fit_dB=fit[r], **{key: round(float(np.interp(r / 100, rho, v)), 2) for key, v in db.items()})
                for r in fit}
    dev = max(abs(prof_cmp[r]["phi_avg"] - fit[r]) for r in fit)
    centre = float(prof["E_plane"][0]) * P_rad / 10

    # arc pattern (Fig. 6): radius 1.68 m about a pivot 0.45 m behind the face
    th = np.radians(np.arange(-25, 25.01, 0.1))
    arc = {}
    for name, ux in (("E_plane", (1, 0)), ("H_plane", (0, 1))):
        pts = np.column_stack([1.68 * np.sin(th) * ux[0], 1.68 * np.sin(th) * ux[1], 1.68 * np.cos(th) - 0.45])
        E, H = fields(pts)
        nrm = (pts - [0, 0, -0.45]) / 1.68
        p = 0.5 * np.real(np.sum(np.cross(E, np.conj(H)) * nrm, 1))
        p = p / p.max(); i = int(np.argmax(p))
        w = lambda lev: crossing(np.degrees(th), p, lev, i, 1) - crossing(np.degrees(th), p, lev, i, -1)
        arc[name] = dict(hpbw_deg=round(w(0.5), 2), w10_deg=round(w(0.1), 2))

    # scalar models of the same aperture (co-pol E_x, normalised to the total aperture power)
    xs, h, X, Y = square_grid(2 * a, 2 * int(a / (lam / 12)))
    r = np.hypot(X, Y); phi = np.arctan2(Y, X)
    rr = np.maximum(r, 1e-9 * a)
    u = horn.X11 * rr / a; v = horn.X11_TM * rr / a
    j1u = em.j1_np(u); j1pu = em.j0_np(u) - j1u / u
    j1v = em.j1_np(v); j1pv = em.j0_np(v) - j1v / v
    Aco = 0.5 * (j1u / u + j1pu) + al * 0.5 * (j1pv + j1v / v)            # po_dual.horn_aperture_source coeffs
    Bco = 0.5 * (j1u / u - j1pu) - al * 0.5 * (j1v / v - j1pv)
    inside = r <= a
    Ex, Ey = np.where(inside, Aco + Bco * np.cos(2 * phi), 0), np.where(inside, Bco * np.sin(2 * phi), 0)
    Ex = Ex / math.sqrt(float(np.sum(np.abs(Ex) ** 2 + np.abs(Ey) ** 2)) * h * h)
    fr = fresnel_axis(xs, xs, Ex, h, zs) * P_rad / 10
    rs = np.abs(rs_points(xs, xs, Ex, h, axis_pts(zs))) ** 2 * P_rad / 10
    vec = sz(fields, Pa, axis_pts(zs)) * P_rad / 10
    scal = {}
    for name, s in (("vector_huygens_po_dual", vec), ("scalar_RS", rs), ("scalar_fresnel", fr)):
        i = int(np.argmax(s))
        scal[name] = dict(axial_peak_mW_cm2=round(float(s[i]), 1), z_peak_m=round(float(zs[i]), 3),
                          at_0p5m=round(float(np.interp(0.5, zs, s)), 1), at_rx_centre=round(float(np.interp(z_rx, zs, s)), 1))
    # Fresnel collection over the 0.570 m disc
    xr = np.linspace(-r_rx, r_rx, 115); hr = xr[1] - xr[0]
    Sm = np.asarray(fresnel_map(xs, xs, Ex, h, z_rx, xr, xr))
    XR, YR = np.meshgrid(xr, xr, indexing="ij")
    coll_fr = float(np.sum(Sm[np.hypot(XR, YR) <= r_rx]) * hr * hr)
    scal["scalar_fresnel"]["collection"] = round(coll_fr, 4)
    quartic = k * (2 * a) ** 4 / (8 * 0.5 ** 3)                           # max neglected phase at z = 0.5 m (rad)

    model = dict(alpha=round(al, 4), aperture_power_W=round(Pa, 6), radiated_power_through_6m_disc_W=round(tot, 4),
                 uniform_phase=dict(axial_peak_mW_cm2=s0["axial_peak_mW_cm2"], z_peak_m=s0["z_peak_m"],
                                    at_0p5m_mW_cm2=s0["at_0p5m_mW_cm2"], collection_0p570m=s0["collection"],
                                    rx_centre_mW_cm2=round(centre, 1), profile_dB=prof_cmp, arc_pattern=arc),
                 phase_scan=scan, propagator_comparison=scal,
                 fresnel_quartic_phase_rad_at_0p5m=round(quartic, 2),
                 edge_lag_0p1_dB=round(10 * math.log10(s01["axial_peak_mW_cm2"] / s0["axial_peak_mW_cm2"]), 2))
    published = dict(axial_peak_mW_cm2=1100, z_peak_m=0.5, collection=0.96, profile_fit_dB=fit, arc_hpbw_deg=12.4,
                     arc_w10_deg=24.5, note_edge_lag_0p1_dB=-1.23, note_J0_scalar_RS=dict(peak=1143, z=0.44, coll=0.964))
    difference = dict(axial_peak_pct=round(100 * (s0["axial_peak_mW_cm2"] / 1100 - 1), 1),
                      z_peak_m=round(s0["z_peak_m"] - 0.5, 3), collection=round(s0["collection"] - 0.96, 4),
                      profile_max_dev_dB_to_minus14=round(dev, 2),
                      hpbw_E_H_deg=(round(arc["E_plane"]["hpbw_deg"] - 12.4, 2), round(arc["H_plane"]["hpbw_deg"] - 12.4, 2)),
                      fresnel_vs_vector_peak_pct=round(100 * (scal["scalar_fresnel"]["axial_peak_mW_cm2"] / s0["axial_peak_mW_cm2"] - 1), 1))
    ok = abs(difference["axial_peak_pct"]) < 10 and abs(difference["collection"]) < 0.02 and dev < 0.5
    v = verdict(ok, "alpha %.3f, uniform-phase aperture (exact vector Huygens): peak %.0f mW/cm^2 at %.2f m vs ~1100 at ~0.5 m; "
                "collection %.3f vs 0.96; profile within %.2f dB of the Fig. 15 fit to -14 dB. Edge lag 0.1 lambda costs %.2f dB "
                "(note -1.23 dB). fresnel_map on the same aperture: axial peak %.0f mW/cm^2 at %.2f m (worst-case quartic "
                "term %.1f rad at 0.5 m, but on the axis the error stays small)."
                % (al, s0["axial_peak_mW_cm2"], s0["z_peak_m"], s0["collection"], dev, model["edge_lag_0p1_dB"],
                   scal["scalar_fresnel"]["axial_peak_mW_cm2"], scal["scalar_fresnel"]["z_peak_m"], quartic))
    return model, published, difference, v


# ------------------------------------------------------------------------------------------------ 2 Goldstone
def goldstone():
    em.set_frequency(2.388e9)
    k = em.cfg.k
    a, R = 13.0, 1540.0
    levels = (-1, -3, -6, -8, -10, -14)
    meas_w = dict(zip(levels, (0.22, 0.37, 0.545, 0.745, 0.98, 1.16)))
    # 17 subarrays 1.162 x 1.207 m, 3 wide x 6 high, top-centre missing; beam centred on the 3 x 6 grid centre
    cells = [(c, rw) for c in (-1, 0, 1) for rw in range(6) if not (c == 0 and rw == 5)]
    sub = 12
    ux = (np.arange(sub) + 0.5) / sub - 0.5
    pts = np.array([(c * 1.162 + 1.162 * dx, (rw - 2.5) * 1.207 + 1.207 * dy) for c, rw in cells for dx in ux for dy in ux])
    area = len(cells) * 1.162 * 1.207
    rows = []
    for pw, edge_db, block in [(pw, e, b) for pw in (1, 2) for e in (-8, -10, -12, -16, -20) for b in (0.0, 1.25)]:
        nr = 2600
        r = (np.arange(nr) + 0.5) * a / nr; dr = a / nr
        c = 10 ** (edge_db / 20)
        A = np.where(r >= block, c + (1 - c) * (1 - (r / a) ** 2) ** pw, 0.0)
        A = A / math.sqrt(float(np.sum(A * A * 2 * math.pi * r) * dr))
        rays = list(zip(r, A * r * dr))
        th = np.arange(0.0, 1.4001, 0.0025)
        cut = np.asarray(density_profile(rays, R, (R * np.tan(np.radians(th))).tolist()))
        cdb = 10 * np.log10(cut / cut[0])
        w = {lv: round(2 * crossing(th, cdb, lv, 0, 1), 3) for lv in levels}
        rho_t = np.linspace(0, 5.0, 501)
        prof = np.asarray(density_profile(rays, R, rho_t.tolist()))
        d = np.interp(np.hypot(pts[:, 0], pts[:, 1]), rho_t, prof)
        frac = float(d.mean() * area)
        rows.append(dict(taper_power=pw, edge_dB=edge_db, blockage_radius_m=block, widths_deg=w, collected_frac=round(frac, 4),
                         mean_over_peak=round(float(d.mean() / prof[0]), 3), peak_per_W_m2=round(float(prof[0]), 5),
                         implied_eff=round(0.113 / frac, 3)))
    # Fresnel vs exact RS on the axis (axisymmetric RS1 integral), -12 dB, no blockage
    nr = 26000
    r = (np.arange(nr) + 0.5) * a / nr; dr = a / nr
    c = 10 ** (-12 / 20); A = c + (1 - c) * (1 - (r / a) ** 2)
    A = A / math.sqrt(float(np.sum(A * A * 2 * math.pi * r) * dr))
    rr = np.sqrt(r * r + R * R)
    u = np.sum(A * (R / rr) * (1j * k + 1 / rr) * np.exp(-1j * k * (rr - R)) / rr * r) * dr
    rs0 = abs(u) ** 2
    fr0 = density_profile(list(zip(r, A * r * dr)), R, [0.0])[0]
    ref = next(x for x in rows if x["taper_power"] == 2 and x["edge_dB"] == -12 and x["blockage_radius_m"] == 0.0)
    ref1 = next(x for x in rows if x["taper_power"] == 1 and x["edge_dB"] == -12 and x["blockage_radius_m"] == 0.0)
    wd = {lv: round(ref["widths_deg"][lv] - meas_w[lv], 3) for lv in levels}
    wd1 = {lv: round(ref1["widths_deg"][lv] - meas_w[lv], 3) for lv in levels}
    fr_range = (min(x["collected_frac"] for x in rows if x["blockage_radius_m"] == 0),
                max(x["collected_frac"] for x in rows if x["blockage_radius_m"] == 0))
    model = dict(assumptions="26 m circular aperture, field taper c + (1 - c)(1 - (r/a)^2)^p, p = 1 or 2 (the note's "
                             "widths are reproduced with p = 2), edge c = -8..-20 dB, optional "
                             "1.25 m-radius central blockage, uniform phase (focus at infinity), free space; beam centred on "
                             "the 3x6 grid centre; collected = incident power on the 17 subarray faces (23.84 m^2) per W radiated",
                 cases=rows, fresnel_quartic_phase_rad=round(k * a ** 4 / (8 * R ** 3), 6),
                 axis_density_per_W=dict(fresnel=round(fr0, 7), rs_exact=round(rs0, 7), ratio=round(fr0 / rs0, 5)))
    published = dict(widths_deg=meas_w, collected_frac_of_klystron=0.113, mean_over_peak=0.88,
                     peak_per_W_klystron=5.4e-3, note_ideal_collected=(0.131, 0.137))
    difference = dict(widths_minus_measured_deg_p2_edge12=wd, widths_minus_measured_deg_p1_edge12=wd1, ideal_frac_range_unblocked=fr_range,
                      implied_eff_range=(round(0.113 / fr_range[1], 3), round(0.113 / fr_range[0], 3)))
    ok = all(abs(wd[lv]) <= 0.03 for lv in (-1, -3, -6)) and 0.75 <= 0.113 / ref["collected_frac"] <= 0.95
    v = verdict(ok, "-12 dB collimated aperture, (1-r^2)^2 on pedestal: -1/-3/-6 dB widths %s deg vs 0.22/0.37/0.545 (diff %s); below -8 dB the "
                "measured lobe is wider (shoulder-sensitive, as the note says). Ideal collected %.1f-%.1f %% vs 11.3 %% of "
                "klystron power -> implied end-to-end efficiency %.2f-%.2f (plausible for a 1970s S-band Cassegrain). "
                "A parabolic (p = 1) pedestal is ~7 %% narrower (%s). Fresnel = RS on axis to %.4f." % (
                    "/".join(str(ref["widths_deg"][lv]) for lv in (-1, -3, -6)), [wd[lv] for lv in (-1, -3, -6)],
                    100 * fr_range[0], 100 * fr_range[1], *difference["implied_eff_range"],
                    "/".join(str(ref1["widths_deg"][lv]) for lv in (-1, -3, -6)), fr0 / rs0))
    return dict(model=model, published=published, difference=difference, verdict=v)


# ------------------------------------------------------------------------------------------------ 3 Backer
def _focused_square(L, F, n, amp):
    xs, h, X, Y = square_grid(L, n)
    A = amp(X, Y) * np.exp(1j * em.cfg.k * (np.sqrt(X * X + Y * Y + F * F) - F))
    return xs, h, normalise(A, h)


def backer():
    em.set_frequency(5.8e9)
    lam = em.cfg.lam
    n15 = n_for_gain(15.5)
    out = {}
    for case, L, F, zmin, zmax in (("A", 1.216, 10.0, 2.5, 20.0), ("B", 0.912, 5.0, 1.5, 12.0)):
        n = int(math.ceil(L / (lam / 4)))
        zs = np.arange(zmin, zmax + 1e-9, 0.01)
        rows = {}
        amps = {"uniform": lambda X, Y: np.ones_like(X)}
        for e in (-3, -6):
            amps["cos_ped_%ddB" % e] = lambda X, Y, e=e: cos_ped(X, Y, L, e)
        amps["horn15.5dBi_at_1.9m_on_axis"] = lambda X, Y: horn_illum(X, Y, (0, 0, -1.9), n15)[0]
        for name, amp in amps.items():
            xs, h, A = _focused_square(L, F, n, amp)
            S = np.abs(rs_points(xs, xs, A, h, axis_pts(zs))) ** 2
            m = axial_metrics(zs, S, F)
            if case == "A":
                m["E_20_over_Epk"] = round(math.sqrt(S[-1] / S.max()), 4)
                ipk = int(np.argmax(S)); j = int(np.argmin(S[:ipk])) if ipk > 0 else 0
                m["axial_min_before_peak"] = (round(float(zs[j]), 2), round(math.sqrt(S[j] / S.max()), 3))
                xc = np.arange(0.0, 0.5001, 0.002)
                cut = np.abs(rs_points(xs, xs, A, h, np.column_stack([xc, 0 * xc, np.full(len(xc), F)]))) ** 2
                m["spot_3dB_full_width_at_F"] = round(2 * crossing(xc, cut, cut[0] / 2, 0, 1), 4)
            Sf = fresnel_axis(xs, xs, A, h, zs)
            mf = axial_metrics(zs, Sf, F)
            m["fresnel"] = dict(z_peak=mf["z_peak"], E_F_over_Epk=mf["E_F_over_Epk"], dof=mf["dof_3dB"],
                                peak_ratio_fresnel_rs=round(float(Sf.max() / S.max()), 4))
            rows[name] = m
        out[case] = rows
    pub = dict(A=dict(z_peak=6.036, E_F_over_Epk=0.751, E_20_over_Epk=0.356, z_3dB_lo=4.144, z_3dB_hi=10.66,
                      spot_3dB_full_width_at_F=0.411, axial_min_before_peak=(3.1, 0.35)),
               B=dict(z_peak=3.232, E_F_over_Epk=0.761))
    diff = {c: {nm: {q: round(r[q] - pub[c][q], 4) for q in pub[c] if q in r and not isinstance(pub[c][q], tuple)}
                for nm, r in out[c].items()} for c in out}
    # amplitude is not known (reflectarray, offset horn): HFSS must fall inside the uniform ... -6 dB bracket
    br = lambda c, q: [out[c][nm][q] for nm in ("uniform", "cos_ped_-6dB")]
    inside = lambda c, q, tol: min(br(c, q)) - tol <= pub[c][q] <= max(br(c, q)) + tol
    ok = (inside("A", "z_peak", 0.05) and inside("B", "z_peak", 0.05) and inside("A", "E_F_over_Epk", 0.02)
          and inside("B", "E_F_over_Epk", 0.02) and inside("A", "spot_3dB_full_width_at_F", 0.01))
    u, hA, hB = out["A"]["uniform"], out["A"]["horn15.5dBi_at_1.9m_on_axis"], out["B"]["horn15.5dBi_at_1.9m_on_axis"]
    v = verdict(ok, "ideal focused squares, exact RS, amplitude bracket uniform..-6 dB: A peak %.2f..%.2f m (HFSS 6.036), "
                "E(F)/Epk %.3f..%.3f (0.751), spot %.3f..%.3f m (0.411); B peak %.2f..%.2f m (3.232), E(F)/Epk %.3f..%.3f "
                "(0.761). HFSS has the uniform aperture's focal shift (A %.3f m) and a ~-5 dB taper's spot width, as the "
                "note found; horn-like illumination (edge ~-4 dB): A %.2f m / %.3f / %.3f m, B %.2f m / %.3f. "
                "fresnel_map peak position within %.3f m of RS."
                % (*br("A", "z_peak")[::-1], *br("A", "E_F_over_Epk")[::-1], *br("A", "spot_3dB_full_width_at_F"),
                   *br("B", "z_peak")[::-1], *br("B", "E_F_over_Epk")[::-1], u["z_peak"],
                   hA["z_peak"], hA["E_F_over_Epk"], hA["spot_3dB_full_width_at_F"], hB["z_peak"], hB["E_F_over_Epk"],
                   max(abs(r["fresnel"]["z_peak"] - r["z_peak"]) for c in out for r in out[c].values())))
    return dict(model=dict(assumptions="ideal thin square aperture, exact focusing phase, amplitude uniform / separable "
                                       "cos-on-pedestal / cos^n horn (15.5 dBi) on axis at 1.9 m (the 25 deg offset, "
                                       "quantisation and specular term are not modelled); RS1 scalar, lambda/4 sampling",
                           **out), published=pub, difference=diff, verdict=v)


# ------------------------------------------------------------------------------------------------ 4 Vaquero
def vaquero():
    em.set_frequency(28e9)
    k = em.cfg.k
    L, F, rf = 0.120, 0.150, 0.100
    n = 48                                                                   # 2.5 mm = lambda / 4.3
    xs, h, X, Y = square_grid(L, n)
    nh = n_for_gain(15.0)
    lens = k * (np.sqrt(rf ** 2 + X * X + Y * Y) + np.sqrt(F * F + X * X + Y * Y))   # Eq. 3 transmission phase
    zs = np.arange(0.04, 0.30001, 0.0005)
    rows = {}
    amps = {"horn15dBi_at_100mm": None}
    for e in (0, -6, -10, -14):
        amps["cos_ped_%ddB" % e] = e
    for name, e in amps.items():
        if e is None:
            amp, r = horn_illum(X, Y, (0, 0, -rf), nh)
            A = amp * np.exp(-1j * k * r) * np.exp(1j * lens)
        else:
            A = cos_ped(X, Y, L, e) * np.exp(1j * k * (np.sqrt(X * X + Y * Y + F * F) - F))
        A = normalise(A, h)
        S = np.abs(rs_points(xs, xs, A, h, axis_pts(zs))) ** 2
        m = axial_metrics(zs, S, F)
        mf = axial_metrics(zs, fresnel_axis(xs, xs, A, h, zs), F)
        m = {q: round(1000 * v, 2) if q != "E_F_over_Epk" else v for q, v in m.items()}
        m["fresnel"] = dict(z_peak_mm=round(1000 * mf["z_peak"], 2), dof_mm=round(1000 * mf["dof_3dB"], 2))
        rows[name] = m
    # offset feeds (Table 1 phase centres), lens unchanged: peak in the xz plane
    off = {}
    for th_deg, fpos in ((15, (0.02588, 0, -0.09659)), (20, (0.03422, 0, -0.09397))):
        amp, r = horn_illum(X, Y, fpos, nh)
        A = normalise(amp * np.exp(-1j * k * r) * np.exp(1j * lens), h)
        x0, z0 = -0.03, 0.13
        for half, st in ((0.06, 0.002), (0.003, 0.00025)):                # coarse search, then a fine one round it
            xg, zg = np.arange(x0 - half, x0 + half + 1e-9, st), np.arange(z0 - half, z0 + half + 1e-9, st)
            XG, ZG = np.meshgrid(xg, zg, indexing="ij")
            S = (np.abs(rs_points(xs, xs, A, h, np.column_stack([XG.ravel(), 0 * XG.ravel(), ZG.ravel()]))) ** 2).reshape(XG.shape)
            i, j = np.unravel_index(int(np.argmax(S)), S.shape)
            x0, z0 = xg[i], zg[j]
        off[th_deg] = dict(z_mm=round(1000 * z0, 2), x_mm=round(1000 * x0, 2))
    pub = dict(theta0=dict(CST=dict(z_peak_mm=125.64, dof_mm=79.95), measured=dict(z_peak_mm=130, dof_mm=85)),
               theta15=dict(CST=(116.6, -30), measured=(112.5, -32.5)), theta20=dict(CST=(110.6, -38.89), measured=(97.5, -49.5)))
    hr = rows["horn15dBi_at_100mm"]
    diff = dict(horn_vs_CST=dict(z_peak_mm=round(hr["z_peak"] - 125.64, 2), dof_mm=round(hr["dof_3dB"] - 79.95, 2)),
                horn_vs_measured=dict(z_peak_mm=round(hr["z_peak"] - 130, 2), dof_mm=round(hr["dof_3dB"] - 85, 2)),
                offset15_vs_CST=dict(z_mm=round(off[15]["z_mm"] - 116.6, 1), x_mm=round(off[15]["x_mm"] + 30, 1)),
                offset20_vs_CST=dict(z_mm=round(off[20]["z_mm"] - 110.6, 1), x_mm=round(off[20]["x_mm"] + 38.89, 1)))
    ok = abs(hr["z_peak"] - 128) <= 10 and abs(hr["dof_3dB"] - 82.5) <= 10 and abs(off[15]["x_mm"] + 30) <= 4
    v = verdict(ok, "thin-lens model (Eq. 3 phase, 15 dBi cos^n horn at 100 mm), exact RS: peak %.1f mm (CST 125.6, meas 130), "
                "DoF %.1f mm (80/85); 15 deg feed spot (z, x) = (%.1f, %.1f) mm (CST 116.6, -30). Fresnel peak %.1f mm, DoF %.1f mm "
                "(N = 2.2, Fresnel inadequate here)." % (hr["z_peak"], hr["dof_3dB"], off[15]["z_mm"], off[15]["x_mm"],
                                                         hr["fresnel"]["z_peak_mm"], hr["fresnel"]["dof_mm"]))
    return dict(model=dict(assumptions="120 mm square thin aperture at the lens mid-plane (z origin), amplitude from a cos^n "
                                       "(n = %.1f, 15 dBi) horn with 1/r spreading or separable cos-on-pedestal tapers; "
                                       "no slab transmission loss / angle dependence; scalar RS1, lambda/4.3 sampling" % nh,
                           axial_mm=rows, offset_feed_peak=off),
                published=pub, difference=diff, verdict=v)


# ------------------------------------------------------------------------------------------------ 5 Zheng / Zhu
def zheng():
    em.set_frequency(2.45e9)
    k = em.cfg.k
    a, R = 1.2, 11.0
    nr = 1200
    r = (np.arange(nr) + 0.5) * a / nr; dr = a / nr
    out = {}
    for name, A in (("parabolic_on_pedestal_-10dB", 0.316 + 0.684 * (1 - (r / a) ** 2)),
                    ("gaussian_-10dB", 10 ** (-10 / 20 * (r / a) ** 2)),
                    ("parabolic_on_pedestal_-5dB_field(-10dB_power_reading)", 0.562 + 0.438 * (1 - (r / a) ** 2))):
        A = A / math.sqrt(float(np.sum(A * A * 2 * math.pi * r) * dr))
        rays = list(zip(r, A * r * dr))
        zs = np.arange(3.0, 30.001, 0.05)
        ax_f = np.array([density_profile(rays, z, [0.0])[0] for z in zs])
        rr = np.sqrt(r[None, :] ** 2 + zs[:, None] ** 2)
        Z = zs[:, None]
        ax_rs = np.abs(np.sum(A * (Z / rr) * (1j * k + 1 / rr) * np.exp(-1j * k * (rr - Z)) / rr * r, 1) * dr) ** 2
        rho = np.linspace(0, 2.0, 401)
        p = np.asarray(density_profile(rays, R, rho.tolist()))
        pdb = 10 * np.log10(p / p[0])
        frac_disc = float(np.sum((p * 2 * math.pi * rho)[rho <= a]) * (rho[1] - rho[0]))
        xr = np.linspace(-1.2, 1.2, 121)
        XR, YR = np.meshgrid(xr, xr, indexing="ij")
        frac_sq = float(np.mean(np.interp(np.hypot(XR, YR), rho, p)) * 2.4 ** 2)
        last = lambda s: float(zs[[i for i in range(1, len(s) - 1) if s[i] >= s[i - 1] and s[i] >= s[i + 1]][-1]])
        out[name] = dict(z_last_axial_max_fresnel=round(last(ax_f), 2), z_last_axial_max_rs=round(last(ax_rs), 2),
                         r_minus10dB_at_11m=round(crossing(rho, pdb, -10, 0, 1), 3),
                         level_dB_at_1p2m=round(float(np.interp(1.2, rho, pdb)), 2),
                         r_minus20dB_at_11m=round(crossing(rho, pdb, -20, 0, 1), 3),          # if Fig. 5 is 10 log10 |E|
                         peak_W_m2_for_25W=round(25 * float(p[0]), 2), frac_disc_r1p2=round(frac_disc, 4),
                         frac_square_2p4=round(frac_sq, 4))
    pub = dict(z_axial_peak=11.0, r_minus10dB_at_11m=1.2, peak_W_m2_for_25W_derived=21.0,
               measured_eta_tr=0.468, measured_RF_into_ports_W=24.3, Pt_W=50)
    pp = out["parabolic_on_pedestal_-10dB"]
    diff = dict(z_peak=round(pp["z_last_axial_max_rs"] - 11.0, 2), r10=round(pp["r_minus10dB_at_11m"] - 1.2, 3),
                peak_pct=round(100 * (pp["peak_W_m2_for_25W"] / 21 - 1), 1),
                implied_rx_eff_disc=round(0.468 / pp["frac_disc_r1p2"], 3))
    ok = abs(diff["z_peak"]) < 1.5 and abs(diff["r10"]) < 0.2 and abs(diff["peak_pct"]) < 25
    v = verdict(ok, "uniform-phase 2.4 m, -10 dB pedestal: last axial max %.2f m (RS; paper ~11), -10 dB radius %.2f m (1.2; "
                "a -5 dB field edge gives %.2f m; 1.2 m is at %.1f dB, -20 dB at %.2f m), "
                "peak %.1f W/m^2 per 25 W (derived 21), %.1f %% into the 1.2 m disc -> measured 46.8 %% implies %.2f "
                "receive efficiency." % (pp["z_last_axial_max_rs"], pp["r_minus10dB_at_11m"],
                                          out["parabolic_on_pedestal_-5dB_field(-10dB_power_reading)"]["r_minus10dB_at_11m"],
                                          pp["level_dB_at_1p2m"], pp["r_minus20dB_at_11m"],
                                          pp["peak_W_m2_for_25W"],
                                          100 * pp["frac_disc_r1p2"], diff["implied_rx_eff_disc"]))
    return dict(model=dict(assumptions="circular 2.4 m, uniform phase, -10 dB edge taper (form not given), free space", **out),
                published=pub, difference=diff, verdict=v)


def zhu():
    em.set_frequency(37e9)
    lam = em.cfg.lam
    L, r0 = 1.7, 90.0
    n = int(math.ceil(L / (lam / 2)))
    xs, h, X, Y = square_grid(L, n)
    focus = np.exp(1j * em.cfg.k * (np.sqrt(X * X + Y * Y + r0 * r0) - r0))
    hf = 0.64 * L                                      # horn height h/L = 0.64; cos^n power pattern with spill eff 0.7

    def spill(npow):
        amp, r = horn_illum(X, Y, (0, 0, -hf), npow)
        return float(np.sum(amp ** 2 * (hf / r)) * h * h / (2 * math.pi / (npow + 1)))
    lo, hi = 0.5, 60.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if spill(mid) > 0.7 else (mid, hi)
    n07 = 0.5 * (lo + hi)
    amp_h, r_h = horn_illum(X, Y, (0, 0, -hf), n07)
    amps = {"cos2_reconstructed": np.cos(math.pi / 2 * np.hypot(X, Y) / (math.sqrt(2) * L)) ** 2,
            "horn_h0.64L_spill0.7": amp_h * np.sqrt(hf / r_h)}             # sqrt(projected density) on the plane
    xr = np.linspace(-0.6, 0.6, 161); hr = xr[1] - xr[0]
    XR, YR = np.meshgrid(xr, xr, indexing="ij"); RR = np.hypot(XR, YR)
    pub = {30: 0.77, 75: 0.85, 100: 0.75}
    out, diff = {}, {}
    for nm, amp in amps.items():
        A = normalise(amp * focus, h)
        rows = []
        for z in (30, 40, 50, 60, 65, 75, 90, 100):
            Sm = np.asarray(fresnel_map(xs, xs, A, h, float(z), xr, xr))
            rows.append(dict(z_m=z, eta_b=round(float(np.sum(Sm[RR <= 0.4]) * hr * hr), 4), peak_W_m2_per_W=round(float(Sm.max()), 3)))
        edge = 20 * math.log10(float(amp[n // 2, 0] / amp[n // 2, n // 2]))
        out[nm] = dict(edge_taper_dB=round(edge, 2), rows=rows)
        diff[nm] = {z: round(next(r["eta_b"] for r in rows if r["z_m"] == z) - e, 3) for z, e in pub.items()}
    ok = any(all(abs(d) < 0.05 for d in dd.values()) for dd in diff.values())
    eta = lambda nm: [next(r["eta_b"] for r in out[nm]["rows"] if r["z_m"] == z) for z in pub]
    v = verdict(ok, "1.7 m square focused at 90 m (Fresnel; quartic < 0.01 rad from 30 m): eta_b at 30/75/100 m = %s "
                "(cos^2 reconstructed) / %s (horn at 0.64 L, spill 0.7, edge %.1f dB) vs ~0.77/0.85/0.75 (figure-read). The "
                "amplitude formula is garbled in the source, so this is a plausibility check only."
                % (eta("cos2_reconstructed"), eta("horn_h0.64L_spill0.7"), out["horn_h0.64L_spill0.7"]["edge_taper_dB"]))
    return dict(model=dict(assumptions="exact focusing phase at 90 m; amplitude either the reconstructed cos^2 law or a cos^n "
                                       "(n = %.1f) feed at h = 0.64 L giving spill efficiency 0.7; eta_b = power in the "
                                       "r = 0.4 m disc / aperture power; free space; fresnel_map" % n07, **out),
                published=pub, difference=diff, verdict=v)


BENCH = dict(jpl_horn=jpl_horn, goldstone=goldstone, backer=backer, vaquero=vaquero, zheng=zheng, zhu=zhu)


def main(names=None):
    res = json.load(open(OUT)) if OUT.exists() else {}
    for nm in names or BENCH:
        t = time.time()
        r = BENCH[nm]()
        r["runtime_s"] = round(time.time() - t, 1)
        res[nm] = r
        print(nm, r["runtime_s"], "s:", r["verdict"], flush=True)
        json.dump(res, open(OUT, "w"), indent=1, default=float)
    return res


if __name__ == "__main__":
    main(sys.argv[1:] or None)
