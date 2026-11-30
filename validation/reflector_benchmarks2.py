"""Reflector benchmarks, set 2: offset single / dual cross-polarisation, CP squint, and Cassegrain small-sub PO
efficiency, against published GRASP / PO / measured values. Literature notes (read them for the geometry):

  1. Terada 1995 (VT PhD), dual offset Gregorian, Mizuguchi compensation   literature/fem_benchmarks/reflectors/
     terada1995_dual_offset_gregorian_mizuguchi_grasp.md
  2. Terada 1995, CP squint of an 18.8 lambda offset paraboloid; LP squint of a 6 lambda dish
     terada1995_offset_paraboloid_cp_squint_grasp.md
  3. Rusch 1964 (JPL TR 32-670), PO-scattered small hyperboloid, Cassegrain efficiency
     rusch1964_cassegrain_small_subdish_po_efficiency.md

Tools: beamdesign.po_dual (vector PO: _sub_currents, _main_currents, _feed_EH, _far, _ludwig3, sub_diffraction_db,
single_near_field as a cross-check), beamdesign.geometries (OffsetGregorian, OffsetReflector, CassGeom),
beamdesign.polarisation.trace (GO polarisation), geometries.common.axisym_rays (GO Cassegrain efficiency).
All lengths are in wavelengths (the package's frequency is set so that lambda = 1 m).

Each benchmark function returns dict(model, published, difference, verdict). Run:
    python -m validation.reflector_benchmarks2            -> validation/reflector_benchmarks2.json
    python -m validation.reflector_benchmarks2 terada_squint rusch_taper     (selected functions)
Fast enough for a pytest (< 30 s each on 12 cores with numba): terada_squint, rusch_taper (see FAST).
"""
import json, math, os, sys, time
import numpy as np
from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign import polarisation as pol
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign.geometries.offset import OffsetReflector
from reflector_design.beamdesign.geometries.cassegrain import CassGeom
from reflector_design.beamdesign.geometries.common import axisym_rays, aperture_efficiency
from reflector_design.beamdesign.losses import diffraction_loss
from reflector_design.beamdesign import em

HERE = os.path.dirname(os.path.abspath(__file__))
FAST = ("terada_squint", "rusch_taper")


def lam1():
    em.set_frequency(em.C0)          # lambda = 1 m: every length below is in wavelengths


class GaussFP:
    """Balanced Gaussian feed (E = H, power 10^(-T/10 (theta/te)^2)), duck-typed for the package's GO tracers and
    sub_diffraction_db (th deg, co, xp, E, H, total, dth, pc, co_pow)."""
    def __init__(self, te, T, dth=0.01):
        self.te, self.T, self.dth, self.pc = te, T, dth, 0.0
        self.th = np.arange(0.0, 90.0 + dth / 2, dth)
        self.co = 10 ** (-T / 20 * (self.th / te) ** 2)
        self.E = self.H = self.co.astype(complex)
        self.xp = np.zeros_like(self.co)
        self.total = float(np.sum(self.co ** 2 * np.sin(np.radians(self.th)))) * math.radians(dth)

    def co_pow(self, th):
        return 10 ** (-self.T / 10 * (math.degrees(th) / self.te) ** 2) / self.total


def gauss_gain_dbi(te, T):
    """Directivity of the Gaussian feed (dBi), for the feed-table check."""
    th = np.radians(np.linspace(0, 180, 200001))
    p = 10 ** (-T / 10 * (np.degrees(th) / te) ** 2)
    return 10 * math.log10(2 * p[0] / np.trapezoid(p * np.sin(th), th))


def psie_deg(D, clear, F):
    """Main-rim cone half-angle at the focus for a projected aperture [clear, clear + D] of a paraboloid F."""
    return math.degrees(math.atan((clear + D) / (2 * F)) - math.atan(clear / (2 * F)))


# ------------------------------------------------------------------ PO currents and far-field cuts

def single_offset(D, clear, F, psi_f_deg, feed, pol_, step=None):
    """Offset paraboloid (package OffsetReflector, feed axis overridden to psi_f), PO currents on the dish from a
    feed at the focus (same quadrature and kernel as po_dual.single_near_field). Returns refl, P, J, dA."""
    refl = OffsetReflector(D, clear, psie_deg(D, clear, F))
    assert abs(refl.f - F) < 1e-6 * F, (refl.f, F)
    ps = math.radians(psi_f_deg)
    refl.u, refl.psi0 = (math.sin(ps), 0.0, -math.cos(ps)), ps
    step = step or (1 / 3 if D > 80 else 1 / 4)
    zf = np.array(refl.u)
    xf = np.cross([0.0, 1.0, 0.0], zf); xf /= np.linalg.norm(xf)
    yf = np.cross(zf, xf)
    f, H = refl.f, refl.H
    n = int(D / step) + 1
    xs = H - D / 2 + (np.arange(n) + 0.5) * D / n
    ys = -D / 2 + (np.arange(n) + 0.5) * D / n
    Xg, Yg = np.meshgrid(xs, ys, indexing="ij")
    m = (Xg - H) ** 2 + Yg ** 2 <= (D / 2) ** 2
    x, y = Xg[m], Yg[m]
    P = np.stack([x, y, (x * x + y * y) / (4 * f)], -1)
    nrm = np.stack([-x / (2 * f), -y / (2 * f), np.ones_like(x)], -1)
    jac = np.linalg.norm(nrm, axis=-1)
    nrm /= jac[:, None]
    _, Hi = po_dual._feed_EH(feed, pol_, np.array([0.0, 0.0, f]), xf, yf, zf, P)
    return refl, P, 2 * np.cross(nrm, Hi), jac * (D / n) ** 2


def check_single_vs_package(refl, P, J, dA, feed, pol_, step):
    """Our single-offset currents radiated exactly vs po_dual.single_near_field at 4 near-field points (max rel err)."""
    pts = np.array([[refl.H + dx, dy, refl.z_ap + 40.0] for dx, dy in ((0, 0), (3, 0), (0, 3), (-2, 2))])
    E1, _ = po_dual.radiate(P, J * dA[:, None], pts)
    E2 = po_dual.single_near_field(refl, feed, pol_, pts, 0.0, step)[0]
    return float(np.max(np.abs(E1 - E2)) / np.max(np.abs(E2)))


def dual_currents(o, feed, pol_, sub_step=None, main_step=None, block_r=None):
    sub_step = sub_step or 1 / 5
    main_step = main_step or (1 / 3 if o.D > 80 else 1 / 4)
    Xs, Js, dAs = po_dual._sub_currents(o, feed, pol_, sub_step)
    P, J, dA = po_dual._main_currents(o, Xs, Js, dAs, main_step)
    if block_r:                                        # sub shadow on the main aperture (axisymmetric Cassegrain)
        keep = np.hypot(P[:, 0], P[:, 1]) >= block_r
        P, J, dA = P[keep], J[keep], dA[keep]
    return P, J, dA, len(Xs)


def cuts(P, J, dA, Pf, cp, phis, tdeg):
    """Co / cross gain cuts (dBi) as in po_dual.patterns (Ludwig 3 about the boresight polarisation; CP: the
    boresight hand is co). Returns {phi: (co, xp)} and the co hand ('L'/'R') or the linear reference angle."""
    gain = lambda E: 10 * np.log10(np.maximum(4 * math.pi * np.abs(E) ** 2 / (2 * po_dual.ETA) / Pf, 1e-30))
    E0, rh0 = po_dual._far(P, J, dA, np.array([0.0]), np.array([0.0]))
    if cp:
        ex, ey = E0[0, 0], E0[0, 1]
        hand = "L" if abs(ex - 1j * ey) >= abs(ex + 1j * ey) else "R"
        ref = hand
    else:
        ex, ey = E0[0, 0], E0[0, 1]
        psi = 0.5 * math.atan2(2 * float(np.real(ex * np.conj(ey))), float(abs(ex) ** 2 - abs(ey) ** 2))
        ref = math.degrees(psi)
    out = {}
    tdeg = np.asarray(tdeg, float)
    for phd in phis:
        th = np.radians(np.abs(tdeg))
        ph = np.radians(np.where(tdeg >= 0, phd, phd + 180.0))
        E, rh = po_dual._far(P, J, dA, th, ph)
        if cp:
            c1, x1 = po_dual._ludwig3(rh, th, ph, 0.0)
            a, b = np.sum(E * c1, -1), np.sum(E * x1, -1)
            l, r = (a - 1j * b) / math.sqrt(2), (a + 1j * b) / math.sqrt(2)
            co, xp = (l, r) if hand == "L" else (r, l)
        else:
            cv, xv = po_dual._ludwig3(rh, th, ph, math.radians(ref))
            co, xp = np.sum(E * cv, -1), np.sum(E * xv, -1)
        out[phd] = (gain(co), gain(xp))
    return out, ref


def peak(t, g):
    """Beam-peak angle and level by a parabola through the sampled maximum."""
    i = int(np.clip(np.argmax(g), 1, len(g) - 2))
    y0, y1, y2 = g[i - 1], g[i], g[i + 1]
    den = y0 - 2 * y1 + y2
    d = 0.5 * (y0 - y2) / den if den != 0 else 0.0
    return float(t[i] + d * (t[1] - t[0])), float(y1 - 0.25 * (y0 - y2) * d)


def skirt_mid(t, g, level=10.0):
    """Midpoint of the two -level dB crossings of the main beam (Terada read his 0.7 deg there)."""
    t0, gp = peak(t, g)
    thr = gp - level
    i0 = int(np.argmax(g))
    i = i0
    while i > 0 and g[i] > thr:
        i -= 1
    j = i0
    while j < len(g) - 1 and g[j] > thr:
        j += 1
    lo = t[i] + (thr - g[i]) * (t[i + 1] - t[i]) / (g[i + 1] - g[i])
    hi = t[j - 1] + (thr - g[j - 1]) * (t[j] - t[j - 1]) / (g[j] - g[j - 1])
    return 0.5 * (lo + hi)


def xp_summary(c, phis_sll=(0.0, 90.0), tdeg=None):
    co_pk = max(float(v[0].max()) for v in c.values())
    out = dict(peak_dBi=round(co_pk, 3), xp90_rel_dB=round(float(c[90.0][1].max()) - co_pk, 2),
               xp_all_rel_dB=round(max(float(v[1].max()) for v in c.values()) - co_pk, 2))
    if tdeg is not None:
        for p in phis_sll:
            sl = [s[0] for s in po_dual.sidelobes(tdeg, c[p][0]) if s[0] is not None] if p in c else []
            out["sll_phi%d_dB" % p] = round(-min(sl), 2) if sl else None
    return out


# ------------------------------------------------------------------ GO polarisation (aperture method)

def go_xp90(kind, geo, fp, field, theta_max_deg, tdeg):
    """GO cross-pol (x-polarised feed): per-ray polarisation from polarisation.trace, its y/x ratio interpolated on the package's
    scalar GO aperture field (xs, ys, A, h), both radiated in the phi = 90 deg cut. Peak XP rel. co peak (dB)."""
    from scipy.interpolate import griddata
    s = 1 / math.sqrt(2)
    ex, ey = 0, 0
    for sense in (1, -1):              # trace() is CP-only (x +- j y); the x-polarised feed is their mean
        r = pol.trace(kind, geo, fp, theta_max_deg, 160, 320, sense=sense)
        ex, ey = ex + (r["el"] + r["er"]) / (4 * s), ey + (r["er"] - r["el"]) / (4j * s)
    q = ey / ex
    xs, ys, A, h = field
    X, Y = np.meshgrid(np.asarray(xs), np.asarray(ys), indexing="ij")
    pts = np.stack([r["x"], r["y"]], -1)
    Q = np.nan_to_num(griddata(pts, q.real, (X, Y))) + 1j * np.nan_to_num(griddata(pts, q.imag, (X, Y)))
    A = np.asarray(A)
    k = em.cfg.k
    co, xp = [], []
    for t in tdeg:
        ph = np.exp(1j * k * math.sin(math.radians(t)) * Y)
        co.append(abs(np.sum(A * ph))); xp.append(abs(np.sum(A * Q * ph)))
    co, xp = np.array(co), np.array(xp)
    return round(20 * math.log10(max(xp.max(), 1e-300) / co.max()), 2)


# ------------------------------------------------------------------ Terada geometries

TERADA_B = dict(D=85.5, clear=0.0, F=0.3048 * 171.0, e=0.5603, beta=4.12, c=12.6340, te=13.38, T=10.0)
TERADA_C = dict(TERADA_B, D=115.824, F=0.3048 * 231.648)
GBT_SINGLE = dict(D=100.0, clear=4.0, F=60.0, psi_f=42.77, te=38.96, T=10.0)
GBT_DUAL = dict(D=100.0, clear=4.0, F=60.0, e=0.5278, beta=5.58, c=5.9855, te=15.0, T=10.0)


def terada_dual_geo(p, scale=1.0, dbeta=0.0, dalpha=0.0):
    """Package OffsetGregorian for Terada's main + ellipsoid (c = half the interfocal distance, beta = axis tilt).
    dbeta / dalpha detune the sub axis / feed axis from the Mizuguchi values (alpha held at the compensated value
    when only beta moves). The sub rim stays the package's (the main-rim cone at F), as in Fig. 3.11 presumably."""
    D, clear, F, c = (p[k] * scale for k in ("D", "clear", "F", "c"))
    psie = psie_deg(D, clear, F)
    o = og.OffsetGregorian(D, clear, p["e"], p["beta"], c, None, 1, psie)
    alpha0 = o.alpha
    if dbeta or dalpha:
        o = og.OffsetGregorian(D, clear, p["e"], p["beta"] + dbeta, c, None, 1, psie)
        al = alpha0 + math.radians(dalpha)
        x, _, z = (-o.v[0], 0.0, -o.v[2])
        cs, sn = math.cos(-al), math.sin(-al)
        o.feed_axis = (x * cs + z * sn, 0.0, -x * sn + z * cs)
        o.alpha = al
        Q = np.array(o.rim) - np.array(o.Fp)
        ang = np.arccos(np.clip(Q @ np.array(o.feed_axis) / np.linalg.norm(Q, axis=1), -1, 1))
        o.theta_e, o.circ_err = float(ang.max()), 0.5 * float(ang.max() - ang.min())   # max: PO mesh extent
        p1 = np.cross(o.feed_axis, (0.0, 1.0, 0.0)); p1 /= np.linalg.norm(p1)
        o._p1, o._p2 = tuple(p1), tuple(np.cross(o.feed_axis, p1))
    assert abs(o.f - F) < 1e-6 * F
    return o


def run_dual(p, pol_="x", scale=1.0, dbeta=0.0, dalpha=0.0, span=None, nt=None, go=True, sub_step=None,
             main_step=None):
    o = terada_dual_geo(p, scale, dbeta, dalpha)
    feed = po_dual.gaussian_feed(p["te"], p["T"])
    t0 = time.time()
    P, J, dA, ns = dual_currents(o, feed, pol_, sub_step, main_step)
    span = span or 300.0 / o.D                         # about 3.5 first-null widths
    tdeg = np.linspace(-span, span, nt or 401)
    c, ref = cuts(P, J, dA, po_dual._feed_power(feed), pol_ in ("lhcp", "rhcp"), (0.0, 90.0), tdeg)
    r = xp_summary(c, tdeg=tdeg)
    r.update(eta_ap_pct=round(100 * 10 ** (r["peak_dBi"] / 10) / (math.pi * o.D) ** 2, 2), n_sub=ns, n_main=len(P),
             secs=round(time.time() - t0, 1), theta_e_deg=round(math.degrees(o.theta_e), 3),
             alpha_deg=round(math.degrees(o.alpha), 3))
    r["peak90_deg"] = round(peak(tdeg, c[90.0][0])[0], 4)
    if go and pol_ == "x":
        fp = GaussFP(p["te"], p["T"])
        o.fp = fp
        r["go_xp90_rel_dB"] = go_xp90("offset_gregorian", o, fp, o.aperture_field(n=192),
                                      math.degrees(o.theta_e) * 1.15, tdeg)
    return r, o


def run_single(p, scale=1.0, pol_="x", step=None, check=False):
    feed = po_dual.gaussian_feed(p["te"], p["T"])
    t0 = time.time()
    refl, P, J, dA = single_offset(p["D"] * scale, p["clear"] * scale, p["F"] * scale, p["psi_f"], feed, pol_, step)
    span = 300.0 / refl.D
    tdeg = np.linspace(-span, span, 401)
    c, ref = cuts(P, J, dA, po_dual._feed_power(feed), pol_ in ("lhcp", "rhcp"), (0.0, 90.0), tdeg)
    r = xp_summary(c, tdeg=tdeg)
    r.update(eta_ap_pct=round(100 * 10 ** (r["peak_dBi"] / 10) / (math.pi * refl.D) ** 2, 2), n_main=len(P),
             secs=round(time.time() - t0, 1))
    fp = GaussFP(p["te"], p["T"])
    r["go_xp90_rel_dB"] = go_xp90("offset", refl, fp, refl.aperture_field(fp, 0.0, n=192, squint=False),
                                  p["te"] * 1.6, tdeg)
    if check:
        r["currents_vs_single_near_field_relerr"] = check_single_vs_package(refl, P, J, dA, feed, pol_,
                                                                           step or (1 / 3 if refl.D > 80 else 1 / 4))
    return r


def _verdict(diffs_tol):
    """'pass' if every |difference| <= its tolerance, else 'fail' (listing which)."""
    bad = [k for k, (d, tol) in diffs_tol.items() if d is None or abs(d) > tol]
    return "pass" if not bad else "fail: " + ", ".join(bad)


# ------------------------------------------------------------------ benchmark 1: Terada dual offset Gregorian

def terada_xpol():
    """Peak cross-pol (phi = 90 deg, Ludwig 3) of the single offset paraboloid vs the Mizuguchi dual (1.8 and 2.4 m),
    GRASP7 PO (and measured for the single), plus the GBT pair at a reduced electrical size."""
    lam1()
    A = dict(D=85.5, clear=0.0, F=0.3048 * 171.0, psi_f=43.61, te=39.0, T=10.0)
    A24 = dict(A, D=115.824, F=0.3048 * 231.648)
    o = terada_dual_geo(TERADA_B)
    rim = np.array(o.rim)
    geo = dict(alpha_deg=round(math.degrees(o.alpha), 3), theta_e_deg=round(math.degrees(o.theta_e), 3),
               circ_err_deg=round(math.degrees(o.circ_err), 4), gamma_deg=round(math.degrees(o.alpha) - TERADA_B["beta"], 3),
               Ds_x_lambda=round(float(rim[:, 0].max() - rim[:, 0].min()), 3), Ds_major_lambda=round(o.Ds_major, 3),
               feed_gain_10dB_dBi=round(gauss_gain_dbi(13.38, 10.0), 2), feed_gain_11dB_dBi=round(gauss_gain_dbi(13.38, 11.0), 2),
               single_feed_gain_dBi=round(gauss_gain_dbi(39.0, 10.0), 2))
    m = dict(geometry=geo)
    m["A_single_1.8m"] = run_single(A, check=True)
    m["B_dual_1.8m"], _ = run_dual(TERADA_B)
    m["C_dual_2.4m"], _ = run_dual(TERADA_C)
    m["single_2.4m"] = run_single(A24)
    m["GBT_single_100lambda"] = run_single(GBT_SINGLE)
    m["GBT_dual_scaled"] = {"%g lambda" % (100 * s): run_dual(GBT_DUAL, scale=s, go=False)[0] for s in (0.5, 1.0, 2.0)}
    pub = dict(A_xp=-21.29, A_xp_meas=-22.00, A_xp_prac=-21.27, A_gain=47.52, A_eta=78.27, A_sll=-26.40,
               B_xp=-47.06, B_gain=47.21, B_eta=72.82, B_sll=-24.37, C_xp=-48.19, C_gain=49.85, C_eta=72.96,
               single24_xp=-22.43, GBT_single_xp=-21.56, GBT_dual_xp=-43.01,
               geometry=dict(alpha_deg=14.54, theta_e_deg=13.38, gamma_deg=10.42, Ds_x_lambda=14.180, feed_gain_dBi=22.30))
    d = dict(A_xp=m["A_single_1.8m"]["xp90_rel_dB"] - pub["A_xp"],
             A_xp_vs_meas=m["A_single_1.8m"]["xp90_rel_dB"] - pub["A_xp_meas"],
             A_gain=m["A_single_1.8m"]["peak_dBi"] - pub["A_gain"],
             A_go_xp=m["A_single_1.8m"]["go_xp90_rel_dB"] - pub["A_xp"],
             B_xp=m["B_dual_1.8m"]["xp90_rel_dB"] - pub["B_xp"], B_gain=m["B_dual_1.8m"]["peak_dBi"] - pub["B_gain"],
             C_xp=m["C_dual_2.4m"]["xp90_rel_dB"] - pub["C_xp"], C_gain=m["C_dual_2.4m"]["peak_dBi"] - pub["C_gain"],
             single24_xp=m["single_2.4m"]["xp90_rel_dB"] - pub["single24_xp"],
             GBT_single_xp=m["GBT_single_100lambda"]["xp90_rel_dB"] - pub["GBT_single_xp"],
             improvement_1p8=(m["A_single_1.8m"]["xp90_rel_dB"] - m["B_dual_1.8m"]["xp90_rel_dB"]) - (pub["A_xp"] - pub["B_xp"]),
             alpha_deg=geo["alpha_deg"] - 14.54, theta_e_deg=geo["theta_e_deg"] - 13.38, Ds_x=geo["Ds_x_lambda"] - 14.18)
    d = {k: round(v, 3) for k, v in d.items()}
    v = _verdict(dict(A_xp=(d["A_xp"], 0.5), A_gain=(d["A_gain"], 0.15), B_xp=(d["B_xp"], 3.0), C_xp=(d["C_xp"], 3.0),
                      GBT_single_xp=(d["GBT_single_xp"], 0.5),
                      alpha_deg=(d["alpha_deg"], 0.02), theta_e=(d["theta_e_deg"], 0.02), Ds_x=(d["Ds_x"], 0.02)))
    return dict(model=m, published=pub, difference=d, verdict=v,
                note="tolerances: single XP 0.5 dB, gain 0.15 dB, compensated dual XP 3 dB (a diffraction residual, "
                     "sensitive to rim/edge modelling); feed: 10 dB Gaussian at 13.38 deg (the note's '11-dB beamwidth' "
                     "contradicts the stated 22.30 dBi gain; 10 dB reproduces it). GBT dual cannot be run at 5000 "
                     "lambda; scaled runs show the size trend only (no verdict). single_2.4m: Terada gives no feed table for this "
                     "associated prime-focus reflector; it is modelled as case A scaled (same F/Dp, psi_f, taper), for which "
                     "the XP is size-invariant, so its -22.43 dB is reported but not in the verdict.")


def terada_cp():
    """RHCP feed in the 2.4 m Mizuguchi dual: no squint, circular XP -47.72 dB (Fig. 3.9)."""
    lam1()
    r = {}
    for p_ in ("rhcp", "lhcp"):
        r[p_], o = run_dual(TERADA_C, p_, go=False, span=1.2, nt=481)
    # what an uncompensated single offset paraboloid of the same main would squint (package formula, Eq. 8-48)
    sq_single = math.degrees(math.asin(math.sin(math.radians(43.61)) / (4 * math.pi * TERADA_C["F"])))
    m = dict(rhcp=r["rhcp"], lhcp=r["lhcp"], separation_deg=round(r["rhcp"]["peak90_deg"] - r["lhcp"]["peak90_deg"], 4),
             single_offset_separation_formula_deg=round(2 * sq_single, 4))
    pub = dict(squint_deg=0.0, cp_xp_dB=-47.72)
    d = dict(squint_rhcp_deg=r["rhcp"]["peak90_deg"], cp_xp90=round(r["rhcp"]["xp90_rel_dB"] - pub["cp_xp_dB"], 2),
             cp_xp_all=round(r["rhcp"]["xp_all_rel_dB"] - pub["cp_xp_dB"], 2))
    v = _verdict(dict(squint=(d["squint_rhcp_deg"], 0.01), cp_xp=(d["cp_xp_all"], 3.0)))
    return dict(model=m, published=pub, difference=d, verdict=v,
                note="squint tolerance 0.01 deg (a single offset paraboloid of this main would separate the hands by "
                     "%.3f deg); CP XP 3 dB" % (2 * sq_single))


def terada_detune():
    """Fig. 3.11: XP vs sub-axis detuning beta_d (alpha held) and feed-axis detuning alpha_d, 2.4 m dual, plot read-off."""
    lam1()
    m = {}
    for db_, da_ in ((4, 0), (-4, 0), (8, 0), (-8, 0), (12, 0), (-12, 0), (0, 10), (0, -10)):
        r, _ = run_dual(TERADA_C, dbeta=db_, dalpha=da_)
        m["beta_d=%+d alpha_d=%+d" % (db_, da_)] = dict(po_xp90_rel_dB=r["xp90_rel_dB"], po_xp_all_rel_dB=r["xp_all_rel_dB"],
                                                     go_xp90_rel_dB=r["go_xp90_rel_dB"], peak_dBi=r["peak_dBi"], secs=r["secs"])
    pub = {"|beta_d|=4": (-41.0, -40.0), "|beta_d|=8": (-36.0, -35.0), "|beta_d|=12": (-32.0, -31.0),
           "alpha_d=+10": -40.6, "alpha_d=-10": -44.5}
    d, tol = {}, {}
    for b in (4, 8, 12):
        lo, hi = pub["|beta_d|=%d" % b]
        for s in (+1, -1):
            x = m["beta_d=%+d alpha_d=+0" % (s * b)]["po_xp90_rel_dB"]
            d["beta_d=%+d" % (s * b)] = round(0.0 if lo <= x <= hi else (x - hi if x > hi else x - lo), 2)
            tol["beta_d=%+d" % (s * b)] = (d["beta_d=%+d" % (s * b)], 1.5)
    for a in (10, -10):
        x = m["beta_d=+0 alpha_d=%+d" % a]["po_xp90_rel_dB"]
        d["alpha_d=%+d" % a] = round(x - pub["alpha_d=%+d" % a], 2)
        tol["alpha_d=%+d" % a] = (d["alpha_d=%+d" % a], 2.0)
    return dict(model=m, published=pub, difference=d, verdict=_verdict(tol),
                note="Fig. 3.11 read off a scan to about +-1 dB, line styles for beta_d unassigned (pairs taken as "
                     "|beta_d| = 4/8/12 deg, difference = distance outside the read-off band); tolerance 1.5 dB (beta), "
                     "2 dB (alpha). Detuned sub rim = the package's (main-rim cone at F1), Terada's rim rule unknown.")


def terada_efficiency():
    """Spillover of the 14.18 lambda sub (GRASP 0.51 dB) and eta_ap / XP of the 2.4 m dual at 6 / 14.25 / 30 GHz."""
    lam1()
    o = terada_dual_geo(TERADA_B)
    L, ego, epo = po_dual.sub_diffraction_db(o, GaussFP(13.38, 10.0))
    L11, ego11, epo11 = po_dual.sub_diffraction_db(o, GaussFP(13.38, 11.0))
    m = dict(spill_10dB=dict(go_spill_dB=round(-10 * math.log10(ego), 3), po_spill_dB=round(-10 * math.log10(epo), 3),
                             po_minus_go_dB=round(L, 3)),
             spill_11dB=dict(go_spill_dB=round(-10 * math.log10(ego11), 3), po_spill_dB=round(-10 * math.log10(epo11), 3)))
    sweep = {}
    for fghz in (6.0, 14.25, 30.0):
        r, _ = run_dual(TERADA_C, scale=fghz / 14.25, go=False)
        sweep["%g GHz" % fghz] = dict(Ds_lambda=round(14.18 * fghz / 14.25, 2), gain_dBi=r["peak_dBi"], eta_ap_pct=r["eta_ap_pct"],
                                      xp90_rel_dB=r["xp90_rel_dB"], secs=r["secs"])
    m["frequency_sweep"] = sweep
    pub = dict(spill_dB=0.51, go_spill_note_dB=0.453,
               sweep={"6 GHz": dict(gain=42.11, eta=69.2, xp=-40.59), "14.25 GHz": dict(gain=49.85, eta=72.96, xp=-48.19),
                      "30 GHz": dict(gain=56.41, eta=74.5, xp=-58.15)})
    d = dict(po_spill_dB=round(m["spill_10dB"]["po_spill_dB"] - 0.51, 3), go_spill_dB=round(m["spill_10dB"]["go_spill_dB"] - 0.453, 3))
    for k, v in pub["sweep"].items():
        d[k] = dict(gain_dB=round(sweep[k]["gain_dBi"] - v["gain"], 2), eta_pts=round(sweep[k]["eta_ap_pct"] - v["eta"], 2),
                    xp_dB=round(sweep[k]["xp90_rel_dB"] - v["xp"], 2))
    tol = dict(po_spill=(d["po_spill_dB"], 0.1), go_spill=(d["go_spill_dB"], 0.01))
    tol.update({"gain " + k: (d[k]["gain_dB"], 0.2) for k in pub["sweep"]})
    tol.update({"xp " + k: (d[k]["xp_dB"], 3.0) for k in pub["sweep"]})
    return dict(model=m, published=pub, difference=d, verdict=_verdict(tol),
                note="PO spill = 1 - (sub-scattered power through the main surface)/(feed power): includes sub spillover "
                     "and sub-diffraction spill past the main rim (Terada's definition not stated). Frequency sweep: fixed "
                     "physical geometry, frequency-independent Gaussian feed (assumed). The 30 GHz XP (-54.88 dB) is converged: "
                     "sub step lambda/7 and a +-3 deg span give the same value (checked by hand, ~200 s). PO residual XP "
                     "scales as 20 log10(lambda/Ds) (7.6 dB for 5.97->14.18 lambda, 6.5 dB for 14.18->29.85); Terada's "
                     "30 GHz point (-58.15) falls 3.3 dB faster than that.")


# ------------------------------------------------------------------ benchmark 2: Terada CP squint

def terada_squint():
    """RHCP/LHCP beam separation of the 18.8 lambda just-fully-offset paraboloid (F/D 0.5, psi_f 45 deg, 10 dB at
    35 deg), and LP squint of the 6 lambda version (x-pol feed, plane of symmetry)."""
    lam1()
    p = dict(D=18.8, clear=0.0, F=9.4, psi_f=45.0, te=35.0, T=10.0)
    feed = po_dual.gaussian_feed(35.0, 10.0)
    Pf = po_dual._feed_power(feed)
    tdeg = np.linspace(-6.0, 6.0, 2401)               # the -10 dB skirts are near +-3.3 deg
    res, t0 = {}, time.time()
    for p_ in ("lhcp", "rhcp"):
        refl, P, J, dA = single_offset(p["D"], 0.0, p["F"], 45.0, feed, p_)
        c, hand = cuts(P, J, dA, Pf, True, (90.0,), tdeg)
        co, xp = c[90.0]
        tp, gp = peak(tdeg, co)
        res[p_] = dict(beam_hand=hand, peak_deg=round(tp, 4), skirt10_mid_deg=round(skirt_mid(tdeg, co), 4),
                       peak_dBi=round(gp, 3), xp_rel_dB=round(float(xp.max()) - gp, 2))
    relerr = check_single_vs_package(refl, P, J, dA, feed, "rhcp", 1 / 4)
    sep_pk = abs(res["lhcp"]["peak_deg"] - res["rhcp"]["peak_deg"])
    sep_sk = abs(res["lhcp"]["skirt10_mid_deg"] - res["rhcp"]["skirt10_mid_deg"])
    refl0 = OffsetReflector(18.8, 0.0, psie_deg(18.8, 0.0, 9.4))
    formula = 2 * math.degrees(refl0.g["squint"])           # package Eq. 8-48 (psi0 = rim-cone axis = 45 deg)
    # GO trace squint, as in tests/test_polarisation.py::test_offset_squint_eq_8_48 (phase tilt of the CP aperture field)
    fp = GaussFP(35.0, 10.0)
    r = pol.trace("offset", refl0, fp, 35.0, 60, 120, sense=-1)
    cof = np.where(abs(r["el"]) > abs(r["er"]), r["el"], r["er"])
    msk = r["theta"] < 30
    Am = np.stack([r["x"][msk], r["y"][msk], np.ones(msk.sum())], -1)
    ph = np.angle(cof[msk] / cof[msk][np.argmin(r["theta"][msk])])
    go_sep = 2 * math.degrees(abs(math.asin(np.linalg.lstsq(Am, ph, rcond=None)[0][1] / em.cfg.k)))
    # LP squint, 6 lambda dish, plane of symmetry (phi = 0)
    lp = {}
    td = np.linspace(-6.0, 6.0, 1201)
    feed6 = po_dual.gaussian_feed(35.0, 10.0)
    for p_ in ("x", "y"):
        refl6, P, J, dA = single_offset(6.0, 0.0, 3.0, 45.0, feed6, p_)
        c, _ = cuts(P, J, dA, Pf, False, (0.0,), td)
        tp, gp = peak(td, c[0.0][0])
        lp[p_] = dict(peak_deg=round(tp, 4), peak_dBi=round(gp, 3))
    m = dict(cp=res, separation_peaks_deg=round(sep_pk, 4), separation_skirts_deg=round(sep_sk, 4),
             formula_separation_deg=round(formula, 4), go_trace_separation_deg=round(go_sep, 4),
             lp_6lambda=lp, lp_squint_x_minus_y_deg=round(lp["x"]["peak_deg"] - lp["y"]["peak_deg"], 4),
             currents_vs_single_near_field_relerr=relerr, secs=round(time.time() - t0, 1))
    pub = dict(separation_grasp_deg=0.700, separation_formula_deg=0.686, separation_measured_deg=0.750,
               peak_gain_dBi=33.88, cp_xp_below_dB=42.71, lp_squint_deg=-0.45, lp_gain_dBi=23.9)
    d = dict(sep_vs_grasp=round(sep_pk - 0.700, 4), sep_vs_formula=round(sep_pk - 0.686, 4), sep_skirt_vs_grasp=round(sep_sk - 0.700, 4),
             sep_vs_measured=round(sep_pk - 0.750, 4), formula_vs_thesis=round(formula - 0.686, 4),
             go_vs_formula=round(go_sep - formula, 4),
             gain=round(max(res["lhcp"]["peak_dBi"], res["rhcp"]["peak_dBi"]) - 33.88, 3),
             lp_squint_magnitude=round(abs(m["lp_squint_x_minus_y_deg"]) - 0.45, 4),
             lp_gain=round(lp["x"]["peak_dBi"] - 23.9, 3))
    v = _verdict(dict(sep_skirts_vs_grasp=(d["sep_skirt_vs_grasp"], 0.025), sep_peaks_vs_formula=(d["sep_vs_formula"], 0.015), formula=(d["formula_vs_thesis"], 0.002), gain=(d["gain"], 0.15),
                      lp_squint=(d["lp_squint_magnitude"], 0.05)))
    return dict(model=m, published=pub, difference=d, verdict=v,
                note="separation tolerance 0.025 deg vs GRASP (a plot annotation read between the -10 dB skirts, +-0.01 deg) "
                     "and 0.015 deg vs the formula; reflector-only field (adding the feed's direct radiation changes the "
                     "separation by < 0.0001 deg); LP squint compared in "
                     "magnitude (Terada's sign convention not stated); feed direct radiation not included (as po_dual)")


# ------------------------------------------------------------------ benchmark 3: Rusch Cassegrain

RUSCH = {"min-blocking 12.75": dict(D=201.67, F=87.33, Ds=12.75, zf=41.00, te=8.5, e=1.2954),
         "G1 19.51": dict(D=201.67, F=87.33, Ds=19.51, zf=41.00, te=13.5, e=1.5146),
         "G1 2x 39.0": dict(D=403.34, F=174.66, Ds=39.02, zf=82.0, te=13.5, e=1.5146)}


def rusch_geo(p):
    """Axisymmetric Cassegrain as the package's OffsetGregorian with sigma = -1, H = 0 and g = 0 (the hyperboloid
    near-F branch, foci F and the feed at F - 2c z)."""
    psie = math.degrees(2 * math.atan(p["D"] / (4 * p["F"])))
    c = (p["F"] - p["zf"]) / 2
    # H = 1e-9 D, not 0: offset_design divides by H (psic); the geometry is axisymmetric to 1e-9
    o = og.OffsetGregorian(p["D"], -p["D"] / 2 * (1 - 2e-9), p["e"], 0.0, c, None, -1, psie)
    o.Ds_phys = 2 * float(np.max(np.hypot(np.array(o.rim)[:, 0], np.array(o.rim)[:, 1])))
    return o


def rusch_case(p, T, main_step=1.0, sub_step=None):
    o = rusch_geo(p)
    feed = po_dual.gaussian_feed(p["te"], T)
    t0 = time.time()
    P, J, dA, ns = dual_currents(o, feed, "x", sub_step, main_step, block_r=o.Ds_phys / 2)
    E, _ = po_dual._far(P, J, dA, np.array([0.0]), np.array([0.0]))
    G = 4 * math.pi * float(np.sum(np.abs(E[0]) ** 2)) / (2 * po_dual.ETA) / po_dual._feed_power(feed)
    eta_po = G / (math.pi * p["D"]) ** 2
    fp = GaussFP(p["te"], T)
    cg = CassGeom.for_sub_diameter(p["D"], p["F"] / p["D"], p["te"], o.Ds_phys)
    rays = axisym_rays(lambda th: cg.trace(th, 0.0), fp, math.radians(p["te"]) * 1.3, o.Ds_phys / 2, nray=2000)
    eta_go = aperture_efficiency(rays, p["D"])
    rays_nb = axisym_rays(lambda th: cg.trace(th, 0.0), fp, math.radians(p["te"]) * 1.3, 0.0, nray=2000)
    o.fp = fp
    eta_go_og = abs(o.aperture_integral()) ** 2 / (math.pi * (p["D"] / 2) ** 2)     # OffsetGregorian GO, no blockage
    dl = diffraction_loss(o.Ds_phys, 1 / (4 * math.tan(math.radians(p["te"]) / 2)), T, "cassegrain")
    return dict(Ds_lambda=round(o.Ds_phys, 3), theta_e_deg=round(math.degrees(o.theta_e), 3), e_cassgeom=round(cg.e, 4),
                eta_po_pct=round(100 * eta_po, 2), eta_go_pct=round(100 * eta_go, 2),
                eta_go_noblock_cassgeom_pct=round(100 * aperture_efficiency(rays_nb, p["D"]), 2),
                eta_go_noblock_offsetgregorian_pct=round(100 * eta_go_og, 2),
                go_minus_po_dB=round(10 * math.log10(eta_go / eta_po), 3), table84_loss_dB=round(dl["loss_db"], 3),
                table84_note=dl["note"], n_sub=ns, n_main=len(P), secs=round(time.time() - t0, 1))


def rusch_taper():
    """G1 (19.51 lambda sub) efficiency vs sub-edge taper 3 / 9 / 13 / 18 dB (Rusch Fig. 25, C_E)."""
    lam1()
    pub = {3: 45.02, 9: 73.66, 13: 73.86, 18: 69.36}
    Tmean = {3: 3.05, 9: 9.34, 13: 13.46, 18: 18.34}          # mean of Rusch's actual E/H edge tapers
    m = {"%d dB (model %.2f dB)" % (k, Tmean[k]): rusch_case(RUSCH["G1 19.51"], Tmean[k]) for k in pub}
    d = {k: round(v["eta_po_pct"] - pub[int(k.split()[0])], 2) for k, v in m.items()}
    v = _verdict({k: (x, 1.5) for k, x in d.items()})
    return dict(model=m, published=pub, difference=d, verdict=v,
                note="tolerance 1.5 efficiency points: the Potter dual-mode horn is replaced by a balanced Gaussian with "
                     "the mean of Rusch's E/H edge tapers (his horn pattern is not given); main step lambda (see "
                     "rusch_convergence)")


def rusch_subsize():
    """Efficiency vs sub size 12.75 / 19.51 / 39 lambda at 9 dB (Rusch Figs. 29-30) and the GO - PO diffraction loss
    against the package's Table 8-4 value."""
    lam1()
    pub = {"min-blocking 12.75": 73.12, "G1 19.51": 73.66, "G1 2x 39.0": 75.42}
    m = {k: rusch_case(RUSCH[k], 9.34) for k in pub}
    d = {k: round(m[k]["eta_po_pct"] - v, 2) for k, v in pub.items()}
    d["trend_12.75_to_39_pts"] = round((m["G1 2x 39.0"]["eta_po_pct"] - m["min-blocking 12.75"]["eta_po_pct"]) - (75.42 - 73.12), 2)
    v = _verdict({k: (x, 1.5 if k in pub else 1.0) for k, x in d.items()})
    return dict(model=m, published=pub, difference=d, verdict=v,
                note="Rusch has no GO baseline; go_minus_po_dB is the package's GO (CassGeom rays, sub blockage) over "
                     "PO for the same Gaussian, to compare with table84_loss_dB")


def convergence():
    """Sampling convergence: Terada B (sub lambda/5 -> lambda/7, main lambda/3 -> lambda/4.5) and Rusch min-blocking
    (main lambda -> lambda/2, sub lambda/5 -> lambda/7)."""
    lam1()
    out = {}
    for name, ss, ms in (("B default (sub 1/5, main 1/3)", None, None), ("B sub 1/7", 1 / 7, None), ("B main 1/4.5", None, 1 / 4.5)):
        r, _ = run_dual(TERADA_B, go=False, sub_step=ss, main_step=ms)
        out[name] = {k: r[k] for k in ("peak_dBi", "xp90_rel_dB", "xp_all_rel_dB", "sll_phi0_dB", "sll_phi90_dB", "n_sub", "n_main", "secs")}
    p = RUSCH["min-blocking 12.75"]
    for name, ms, ss in (("Rusch main 1", 1.0, None), ("Rusch main 1/2", 0.5, None), ("Rusch sub 1/7", 1.0, 1 / 7)):
        r = rusch_case(p, 9.34, ms, ss)
        out[name] = {k: r[k] for k in ("eta_po_pct", "n_sub", "n_main", "secs")}
    A = dict(D=85.5, clear=0.0, F=0.3048 * 171.0, psi_f=43.61, te=39.0, T=10.0)
    for name, st in (("A main 1/3", None), ("A main 1/5", 1 / 5)):
        r = run_single(A, step=st)
        out[name] = {k: r[k] for k in ("peak_dBi", "xp90_rel_dB", "sll_phi0_dB", "sll_phi90_dB", "n_main")}
    spread = dict(B_xp_dB=round(max(abs(out[k]["xp90_rel_dB"] - out["B default (sub 1/5, main 1/3)"]["xp90_rel_dB"]) for k in out if k.startswith("B")), 3),
                  B_gain_dB=round(max(abs(out[k]["peak_dBi"] - out["B default (sub 1/5, main 1/3)"]["peak_dBi"]) for k in out if k.startswith("B")), 4),
                  rusch_eta_pts=round(max(abs(out[k]["eta_po_pct"] - out["Rusch main 1"]["eta_po_pct"]) for k in out if k.startswith("Rusch")), 3),
                  A_xp_dB=round(abs(out["A main 1/5"]["xp90_rel_dB"] - out["A main 1/3"]["xp90_rel_dB"]), 3))
    v = _verdict(dict(B_xp=(spread["B_xp_dB"], 0.5), B_gain=(spread["B_gain_dB"], 0.02), rusch=(spread["rusch_eta_pts"], 0.1),
                      A_xp=(spread["A_xp_dB"], 0.1)))
    return dict(model=out, published=None, difference=spread, verdict=v, note="self-convergence, no published value")


BENCHMARKS = dict(terada_xpol=terada_xpol, terada_cp=terada_cp, terada_detune=terada_detune,
                  terada_efficiency=terada_efficiency, terada_squint=terada_squint, rusch_taper=rusch_taper,
                  rusch_subsize=rusch_subsize, convergence=convergence)


def _clean(x):
    if isinstance(x, dict):
        return {str(k): _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    return x


def main(names=None):
    path = os.path.join(HERE, "reflector_benchmarks2.json")
    out = json.load(open(path, encoding="utf-8")) if names and os.path.exists(path) else {}
    for n in names or BENCHMARKS:
        t0 = time.time()
        r = BENCHMARKS[n]()
        r["secs_total"] = round(time.time() - t0, 1)
        out[n] = _clean(r)
        print("%-18s %-60s %.0f s" % (n, r["verdict"][:60], r["secs_total"]), flush=True)
        json.dump(out, open(path, "w", encoding="utf-8"), indent=1)
    return out


if __name__ == "__main__":
    main(sys.argv[1:] or None)
