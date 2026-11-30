"""Validation support (used by validation/ scripts and tests, not by design runs): polarisation purity: axial ratio (AR) of the CP horn, of the reflector aperture field, and of the beam at the rectenna.

Textbook basis
--------------
* Polarisation ellipse and axial ratio of two orthogonal phasor components (Balanis, Antenna Theory 3rd ed.,
  Sec. 2.12.2, Eqs. 2-66 and 2-67):
      OA = [ (Ex^2 + Ey^2 + sqrt(Ex^4 + Ey^4 + 2 Ex^2 Ey^2 cos 2dphi)) / 2 ]^1/2,   OB = same with the minus sign,
      AR = OA / OB.
* The same ellipse from its circular components (Milligan, Modern Antenna Design 2nd ed., Sec. 1-11; Balanis Sec. 2.12):
      AR = (|E_L| + |E_R|) / | |E_L| - |E_R| |,  cross-polar ratio |E_x / E_co| = (AR - 1) / (AR + 1).
* Circular basis for the e^{+j w t} convention used throughout beamdesign, wave travelling along k:
      L = (u + j v)/sqrt(2), R = (u - j v)/sqrt(2), with u x v = k  (IEEE sense: RHCP turns clockwise viewed along k).
      E_L = E . conj(L) = (E_u - j E_v)/sqrt(2), E_R = (E_u + j E_v)/sqrt(2).  (po_dual.py uses the same.)
* CP feed from two TE11 polarisations in quadrature (Balanis Sec. 13.? / Milligan Sec. 7-?): with E- and H-plane
  patterns E(theta), H(theta), the x-polarised feed radiates E cos(phi) th - H sin(phi) ph and the y-polarised feed
  E sin(phi) th + H cos(phi) ph, so x + j y gives
      E = e^{j phi} [ E(theta) th + j H(theta) ph ],
  i.e. co = (E + H)/2, cross = (E - H)/2 e^{j 2 phi} in the BOR1 (Ludwig-3) sense, and the feed AR is
      AR_feed(theta) = (|E + H| + |E - H|) / (|E + H| - |E - H|)          (independent of phi).
  A polariser with amplitude imbalance g and phase error delta is modelled as x + j g e^{j delta} y.
* Geometrical-optics reflection at a perfect conductor (Balanis Sec. 15.4.1, aperture-distribution method; Silver):
      E_r = -E_i + 2 (n . E_i) n,
  applied ray by ray: feed -> (subreflector) -> main -> aperture plane. For a paraboloid every reflected ray is
  parallel to the axis, so the aperture field is transverse and its circular components give the aperture AR.
  This reproduces (benchmarked in validation/polarisation_benchmark.py):
    - zero cross-polarisation from a balanced (E = H, Huygens) feed in an axisymmetric paraboloid;
    - pure CP but a squinted beam from an offset paraboloid (Chu and Turrin 1973; Milligan Eq. 8-48);
    - zero squint for an offset dual that meets the Mizugutch condition (Milligan Eqs. 8-85/8-86).
* The co- and cross-polar aperture fields are propagated separately with the package's Fresnel model (the paraxial
  kernel acts on each transverse component alike), giving AR point by point on the rectenna.

The geometry adaptors cover the offset paraboloid, offset Gregorian/Cassegrain, axisymmetric Cassegrain and regular
Gregorian.
"""
import math
import numpy as np
from .po_dual import feed_frame, sub_hit

# ------------------------------------------------------------------ ellipse algebra (Balanis 2-66/2-67, Milligan 1-11)


def ar_from_xy(ex, ey):
    """AR (linear, >= 1) from two orthogonal complex components (Balanis Eqs. 2-66, 2-67)."""
    ex, ey = np.asarray(ex, complex), np.asarray(ey, complex)
    a, b = np.abs(ex), np.abs(ey)
    dphi = np.angle(ey) - np.angle(ex)
    root = np.sqrt(np.maximum(a ** 4 + b ** 4 + 2 * a * a * b * b * np.cos(2 * dphi), 0.0))
    oa = np.sqrt(0.5 * (a * a + b * b + root))
    ob = np.sqrt(np.maximum(0.5 * (a * a + b * b - root), 0.0))
    with np.errstate(divide="ignore"):
        return np.where(ob > 0, oa / np.maximum(ob, 1e-300), np.inf)


def cp_components(ex, ey):
    """(E_L, E_R) for a wave along +z (x, y transverse), e^{+jwt}."""
    ex, ey = np.asarray(ex, complex), np.asarray(ey, complex)
    s = 1 / math.sqrt(2)
    return s * (ex - 1j * ey), s * (ex + 1j * ey)


def ar_from_cp(el, er):
    """AR (linear, >= 1) from circular components (Milligan Sec. 1-11)."""
    a, b = np.abs(el), np.abs(er)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(np.abs(a - b) > 0, (a + b) / np.abs(a - b), np.inf)


def ar_from_xpol(ratio):
    """AR from the cross/co amplitude ratio |E_x/E_co| (< 1)."""
    r = np.abs(ratio)
    return (1 + r) / (1 - r)


def xpol_from_ar(ar):
    """Cross/co amplitude ratio from AR (linear)."""
    return (ar - 1) / (ar + 1)


def db(ar):
    return 20 * np.log10(ar)


def ar_from_stokes(ex, ey):
    """AR from Stokes parameters, sin 2chi = V / I (independent cross-check)."""
    ex, ey = np.asarray(ex, complex), np.asarray(ey, complex)
    I = np.abs(ex) ** 2 + np.abs(ey) ** 2
    V = 2 * np.imag(np.conj(ex) * ey)
    chi = 0.5 * np.arcsin(np.clip(V / I, -1, 1))
    t = np.abs(np.tan(chi))
    with np.errstate(divide="ignore"):
        return np.where(t > 0, 1 / np.maximum(t, 1e-300), np.inf)


# ------------------------------------------------------------------ CP horn


def polariser(ar_db=0.0, imbalance_db=None, phase_err_deg=0.0):
    """Complex weight w of the y-polarised channel: feed = x + j w y. Either give imbalance/phase, or an on-axis AR
    (realised as a pure phase error, the usual polariser defect)."""
    if imbalance_db is not None or phase_err_deg:
        g = 10 ** ((imbalance_db or 0.0) / 20)
        return g * np.exp(1j * math.radians(phase_err_deg))
    if ar_db <= 0:
        return 1.0 + 0j
    r = xpol_from_ar(10 ** (ar_db / 20))            # |cross/co| on axis; x + j w y with w = e^{j d}: |1-w|/|1+w| = tan(d/2)
    return np.exp(1j * 2 * math.atan(r))


def feed_ar_db(fp, theta_deg, w=1.0 + 0j):
    """AR (dB) of a CP horn (FeedPattern with complex fp.E, fp.H) versus angle off its axis, for polariser weight w.
    Worst case over phi when w != 1."""
    th = np.asarray(theta_deg, float)
    E = np.interp(th, fp.th, np.real(fp.E)) + 1j * np.interp(th, fp.th, np.imag(fp.E))
    H = np.interp(th, fp.th, np.real(fp.H)) + 1j * np.interp(th, fp.th, np.imag(fp.H))
    worst = np.zeros_like(th)
    for ph in np.linspace(0, math.pi, 37):
        et = E * math.cos(ph) + 1j * w * E * math.sin(ph)
        ep = -H * math.sin(ph) + 1j * w * H * math.cos(ph)
        worst = np.maximum(worst, db(ar_from_xy(et, ep)))
    return worst


def _interp_c(x, xp, fpc):
    return np.interp(x, xp, np.real(fpc)) + 1j * np.interp(x, xp, np.imag(fpc))


def feed_vector(fp, d, frame, w=1.0 + 0j, sense=1):
    """Far-field E vector (global xyz, complex) of the CP horn in directions d (N,3); frame = (xf, yf, zf).
    sense +1: x + j w y (LHCP along the axis); -1: x - j w y (RHCP)."""
    xf, yf, zf = (np.asarray(v, float) for v in frame)
    dx, dy, dz = d @ xf, d @ yf, d @ zf
    th = np.arccos(np.clip(dz, -1, 1)); ph = np.arctan2(dy, dx)
    E = _interp_c(np.degrees(th), fp.th, fp.E); H = _interp_c(np.degrees(th), fp.th, fp.H)
    ct, st, cp_, sp = np.cos(th), np.sin(th), np.cos(ph), np.sin(ph)
    th_hat = (ct * cp_)[:, None] * xf + (ct * sp)[:, None] * yf - st[:, None] * zf
    ph_hat = -sp[:, None] * xf + cp_[:, None] * yf
    ww = w * sense
    e_th = E * cp_ + 1j * ww * E * sp
    e_ph = -H * sp + 1j * ww * H * cp_
    return e_th[:, None] * th_hat + e_ph[:, None] * ph_hat, th


def balanced_feed(fp=None):
    """A Huygens (E = H) feed with fp's co-pol pattern: a reference with zero intrinsic cross-polarisation."""
    class _B:
        pass
    b = _B()
    b.th = list(fp.th)
    co = [(e + h) / 2 for e, h in zip(fp.E, fp.H)]
    b.E, b.H = co, co
    return b


def reflect(E, n):
    """PEC reflection of field vectors E (N,3) at unit normals n (N,3): E_r = -E + 2 (n.E) n."""
    return -E + 2 * np.sum(n * E, axis=1)[:, None] * n


# ------------------------------------------------------------------ ray tracing through the reflectors


def _unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def trace(geo_kind, g, fp, theta_max_deg, n_th=90, n_ph=180, w=1.0 + 0j, sense=1, T=None):
    """Trace a (theta, phi) fan of feed rays to the main aperture plane.
    Returns aperture x, y (main frame, metres), feed theta (deg), and the aperture field circular components
    (E_L, E_R) for propagation along +z, normalised per ray (polarisation state only; amplitude comes from the
    package's scalar aperture field). T: an offset dual's sub translation (the refocus setting): the rays then meet
    the moved sub exactly (po_dual.sub_hit) and the main dish by a general line-paraboloid intersection, with the
    true surface normals (the focal-point shortcuts below no longer hold)."""
    move = T                                         # T is reused below for the theta grid
    p = describe(geo_kind, g)
    xf, yf, zf = p["frame"]
    th = np.radians(np.linspace(0.05, theta_max_deg, n_th))
    ph = np.linspace(0, 2 * math.pi, n_ph, endpoint=False)
    T, P = np.meshgrid(th, ph, indexing="ij")
    T, P = T.ravel(), P.ravel()
    d1 = (np.sin(T) * np.cos(P))[:, None] * xf + (np.sin(T) * np.sin(P))[:, None] * yf + np.cos(T)[:, None] * zf
    E, thf = feed_vector(fp, d1, p["frame"], w, sense)
    F = p["F"]; f = p["f"]
    if move is not None and geo_kind in ("offset_gregorian", "offset_cassegrain"):
        X, n1 = sub_hit(g, d1, move)
        d2 = d1 - 2 * np.sum(d1 * n1, axis=1)[:, None] * n1
        E = reflect(E, n1)
        # main dish z = (x^2 + y^2) / 4f: the nearest positive root of the ray X + t d2
        qa = (d2[:, 0] ** 2 + d2[:, 1] ** 2) / (4 * f)
        qb = (X[:, 0] * d2[:, 0] + X[:, 1] * d2[:, 1]) / (2 * f) - d2[:, 2]
        qc = (X[:, 0] ** 2 + X[:, 1] ** 2) / (4 * f) - X[:, 2]
        with np.errstate(invalid="ignore", divide="ignore"):
            sq = np.sqrt(qb * qb - 4 * qa * qc)
            roots = np.stack([(-qb - sq) / (2 * qa), (-qb + sq) / (2 * qa)], -1)
            roots = np.where(roots > 1e-9, roots, np.inf)
            t = roots.min(axis=1)
        Pm = X + t[:, None] * d2
        n2 = _unit(np.stack([-Pm[:, 0] / (2 * f), -Pm[:, 1] / (2 * f), np.ones(len(Pm))], -1))
        E = reflect(E, n2)
        el, er = cp_components(E[:, 0], E[:, 1])
        ok = np.isfinite(t) & np.isfinite(X[:, 0])
        return dict(x=Pm[ok, 0], y=Pm[ok, 1], theta=np.degrees(thf[ok]), el=el[ok], er=er[ok], start=X[ok])
    if p["sub"] is None:
        d2 = d1
        start = np.broadcast_to(p["Fp"], d1.shape)
    else:
        Fp = p["Fp"]; a, c, kind = p["sub"]
        Dv = Fp - F
        t = 2 * (a * a - c * c) / (d1 @ Dv + 2 * a)
        X = Fp + t[:, None] * d1
        d2 = _unit(F - X) if kind == "ellipse" else _unit(X - F)
        n1 = _unit(d2 - d1)
        E = reflect(E, n1)
        start = X
    # main paraboloid z = (x^2 + y^2)/(4 f), focus F = (0, 0, f): rays leave F (or appear to) along d2
    rho = 2 * f / (1 - d2[:, 2])
    Pm = F + rho[:, None] * d2
    d3 = np.array([0.0, 0.0, 1.0])
    n2 = _unit(d3[None, :] - d2)
    E = reflect(E, n2)
    el, er = cp_components(E[:, 0], E[:, 1])
    ok = np.isfinite(rho) & (rho > 0)
    return dict(x=Pm[ok, 0], y=Pm[ok, 1], theta=np.degrees(thf[ok]), el=el[ok], er=er[ok], start=start[ok] if start.ndim == 2 else start)


def describe(kind, g):
    """Foci, feed frame and sub quadric for each geometry family (main paraboloid z = r^2/4f, focus (0,0,f))."""
    f = float(g.f)
    F = np.array([0.0, 0.0, f])
    if kind in ("offset", "offset_fanbeam"):
        u = np.array(g.u, float)
        ex = np.array(getattr(g, "ex", (math.cos(g.psi0), 0.0, math.sin(g.psi0))), float)
        ey = np.cross(u, ex); ey /= np.linalg.norm(ey)
        ex = np.cross(ey, u)
        return dict(F=F, Fp=F, f=f, frame=(ex, ey, u), sub=None)
    if kind in ("offset_gregorian", "offset_cassegrain"):
        return dict(F=np.array(g.F, float), Fp=np.array(g.Fp, float), f=f, frame=feed_frame(g.feed_axis),
                    sub=(abs(float(g.a)), abs(float(g.c)), "ellipse" if g.sigma > 0 else "hyperbola"))
    if kind == "cassegrain":
        Fp = np.array([0.0, 0.0, f - 2 * g.c])
        return dict(F=F, Fp=Fp, f=f, frame=(np.array([1.0, 0, 0]), np.array([0, 1.0, 0]), np.array([0, 0, 1.0])),
                    sub=(float(g.a), float(g.c), "hyperbola"))
    if kind == "gregorian":                         # regular Gregorian: ellipsoid, feed at its far focus
        Fp = np.array([0.0, 0.0, f - 2 * g.c])
        return dict(F=F, Fp=Fp, f=f, frame=(np.array([1.0, 0, 0]), np.array([0, 1.0, 0]), np.array([0, 0, 1.0])),
                    sub=(float(g.a), float(g.c), "ellipse"))
    if kind == "prime":
        return dict(F=F, Fp=F, f=f, frame=(np.array([1.0, 0, 0]), np.array([0, -1.0, 0]), np.array([0, 0, -1.0])), sub=None)
    raise ValueError(kind)


def aperture_ratio(geo_kind, g, fp, xs, ys, theta_max_deg, w=1.0 + 0j, sense=1, n_th=120, n_ph=240, T=None):
    """Cross/co ratio (complex) of the aperture field on the grid xs, ys, and which hand is co ('L' or 'R');
    T: the offset dual's sub translation (see trace)."""
    from scipy.interpolate import griddata
    r = trace(geo_kind, g, fp, theta_max_deg, n_th, n_ph, w, sense, T)
    co_L = np.sum(np.abs(r["el"]) ** 2) >= np.sum(np.abs(r["er"]) ** 2)
    co, xp = (r["el"], r["er"]) if co_L else (r["er"], r["el"])
    q = xp / co
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    pts = np.stack([r["x"], r["y"]], -1)
    qr = griddata(pts, np.real(q), (X, Y), method="linear")
    qi = griddata(pts, np.imag(q), (X, Y), method="linear")
    Q = np.nan_to_num(qr) + 1j * np.nan_to_num(qi)
    return Q, ("L" if co_L else "R"), r


def rectenna_ar(case_values, rect, field, Q, case, cx, cy=0.0):
    """AR (dB) at every rectenna point from the co field (package aperture field) and the cross field A*Q."""
    xs, ys, A, h = field
    co = np.asarray(case_values(rect, (xs, ys, A, h), case, cx, cy))
    xp = np.asarray(case_values(rect, (xs, ys, np.asarray(A) * Q, h), case, cx, cy))
    ratio = np.sqrt(np.maximum(xp, 0) / np.maximum(co, 1e-300))
    return db(ar_from_xpol(np.minimum(ratio, 0.999999))), co, xp
