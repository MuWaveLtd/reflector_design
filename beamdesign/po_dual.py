"""Vector physical optics (PO) for the offset dual reflectors: co- and cross-polar far-field patterns.

The design tool's offset Gregorian / Cassegrain model is scalar geometric optics. With the Mizugutch tilts GO has
no cross-polarisation at all, so it cannot predict the residual cross-pol that the finite subreflector's diffraction
leaves (Granet 2002, Figs. 6b-9b: about 35-44 dB below the peak). This module computes it, and the co-polar gain
with the sub's diffraction included, by a two-step PO calculation:

1. Feed: a body-of-revolution source at the feed phase centre F', E = E_E(theta) cos(phi) theta^ - E_H(theta)
   sin(phi) phi^ for x polarisation in the feed frame (Ludwig 3), y polarisation rotated by 90 deg, CP as their
   (x -/+ j y)/sqrt 2 combinations. E_E = E_H gives Granet's "theoretical Gaussian feed"; a horn uses its own E- and
   H-plane patterns (beamdesign.horn), phase-referred to its phase centre.
2. Subreflector: PO current J = 2 n^ x H_inc on the lit side, sampled on a stereographic feed-ray mesh inside the
   sub's rim (a circle in that mesh), area elements from the mesh Jacobian.
3. Main reflector: the sub currents' magnetic field at every main-dish sample (full free-space kernel, no far-zone
   approximation between the reflectors), then J = 2 n^ x H on the paraboloid inside its circular projected rim.
4. Far field of the main currents, E ~ -j k eta / (4 pi) (I - r^r^) . sum J e^{j k r^.r'} dA, as gain (dBi, per the
   feed's radiated power) in co- and cross-polar Ludwig-3 components about the boresight polarisation.

Neglected: the feed's direct radiation onto the main dish and the main dish's field back onto the sub (both small
for these offset geometries), edge (fringe) currents beyond PO, and the horn's own body. Sampling defaults: lambda/5
on the sub and lambda/4 on the main dish (lambda/3 above 80 lambda); cost grows as (D/lambda)^2 x (Ds/lambda)^2.
The source-to-observer sums (radiate) run as a compiled numba kernel when numba is installed (about 50x the numpy
version, same result to 1e-15); without numba, or with BEAMDESIGN_NO_NUMBA=1, the numpy version is used.
"""
import math, os
from . import em
from .nearfield import _np as np

ETA = 376.730313668

try:
    if os.environ.get("BEAMDESIGN_NO_NUMBA") == "1":
        raise ImportError
    import numba as _nb

    @_nb.njit(parallel=True, cache=True)
    def _radiate_nb(P, J, M, obs, k, eta, want_e):
        """E, H at obs of electric (J) and magnetic (M; ignored unless len(M) == len(P)) current elements at P."""
        no, ns = obs.shape[0], P.shape[0]
        E = np.zeros((no, 3), np.complex128)
        H = np.zeros((no, 3), np.complex128)
        has_m = M.shape[0] == ns
        for m in _nb.prange(no):
            ex = ey = ez = hx = hy = hz = 0j
            for n in range(ns):
                rx, ry, rz = obs[m, 0] - P[n, 0], obs[m, 1] - P[n, 1], obs[m, 2] - P[n, 2]
                R = math.sqrt(rx * rx + ry * ry + rz * rz)
                ux, uy, uz = rx / R, ry / R, rz / R
                kR = k * R
                g = (math.cos(kR) - 1j * math.sin(kR)) / (4 * math.pi * R)
                q = (1j * k + 1 / R) * g
                a1 = 1 + 1 / (1j * kR) - 1 / (kR * kR)
                a2 = 1 + 3 / (1j * kR) - 3 / (kR * kR)
                jx, jy, jz = J[n, 0], J[n, 1], J[n, 2]
                hx += q * (jy * uz - jz * uy); hy += q * (jz * ux - jx * uz); hz += q * (jx * uy - jy * ux)
                if want_e:
                    JR = jx * ux + jy * uy + jz * uz
                    c = -1j * k * eta * g
                    ex += c * (a1 * jx - a2 * JR * ux); ey += c * (a1 * jy - a2 * JR * uy); ez += c * (a1 * jz - a2 * JR * uz)
                if has_m:
                    mx, my, mz = M[n, 0], M[n, 1], M[n, 2]
                    if want_e:
                        ex += q * (uy * mz - uz * my); ey += q * (uz * mx - ux * mz); ez += q * (ux * my - uy * mx)
                    MR = mx * ux + my * uy + mz * uz
                    c = -1j * k / eta * g
                    hx += c * (a1 * mx - a2 * MR * ux); hy += c * (a1 * my - a2 * MR * uy); hz += c * (a1 * mz - a2 * MR * uz)
            E[m, 0] = ex; E[m, 1] = ey; E[m, 2] = ez
            H[m, 0] = hx; H[m, 1] = hy; H[m, 2] = hz
        return E, H

    @_nb.njit(parallel=True, cache=True)
    def _far_nb(P, JdA, rh, k):
        """N(rh) = sum JdA exp(j k P.rh) for each direction rh (n, 3): array (n, 3) complex."""
        no, ns = rh.shape[0], P.shape[0]
        N = np.zeros((no, 3), np.complex128)
        for m in _nb.prange(no):
            nx = ny = nz = 0j
            for n in range(ns):
                a = k * (P[n, 0] * rh[m, 0] + P[n, 1] * rh[m, 1] + P[n, 2] * rh[m, 2])
                e = math.cos(a) + 1j * math.sin(a)
                nx += e * JdA[n, 0]; ny += e * JdA[n, 1]; nz += e * JdA[n, 2]
            N[m, 0] = nx; N[m, 1] = ny; N[m, 2] = nz
        return N
except ImportError:
    _radiate_nb = None
    _far_nb = None


def gaussian_feed(theta_e_deg, taper_db=12.0):
    """Granet's theoretical feed: E_E = E_H = 10^(-T/20 (theta/theta_e)^2), real (phase centre at F')."""
    def f(th):
        a = 10 ** (-taper_db / 20 * (np.degrees(th) / theta_e_deg) ** 2)
        return a.astype(complex), a.astype(complex)
    return f


def horn_feed(fp):
    """E- and H-plane patterns of a beamdesign.horn.FeedPattern, phase-referred to its phase centre (fp.pc behind
    the mouth, where the geometry puts F')."""
    th0 = np.radians(np.asarray(fp.th, dtype=float))
    E0, H0 = np.asarray(fp.E, dtype=complex), np.asarray(fp.H, dtype=complex)
    k = em.cfg.k

    def f(th):
        ph = np.exp(1j * k * fp.pc * np.cos(th))
        E = np.interp(th, th0, E0.real, right=0.0) + 1j * np.interp(th, th0, E0.imag, right=0.0)
        H = np.interp(th, th0, H0.real, right=0.0) + 1j * np.interp(th, th0, H0.imag, right=0.0)
        return E * ph, H * ph
    return f


def _feed_power(feed):
    """P = (1 / 2 eta) integral (|E_theta|^2 + |E_phi|^2) dOmega = (pi / 2 eta) integral (|E_E|^2 + |E_H|^2) sin(theta) dtheta."""
    th = np.linspace(0.0, math.pi, 20001)
    E, H = feed(th)
    w = (np.abs(E) ** 2 + np.abs(H) ** 2) * np.sin(th)
    return math.pi / (2 * ETA) * float(np.sum((w[1:] + w[:-1]) * np.diff(th)) / 2)


def feed_frame(axis):
    """Right-handed unit frame (x, y, z) of a feed whose boresight is `axis`: z along it, x = y_world x z (so the
    feed's y stays close to world y), y = z x x."""
    z = np.array(axis, dtype=float)
    z /= np.linalg.norm(z)
    x = np.cross([0.0, 1.0, 0.0], z)
    x /= np.linalg.norm(x)
    return x, np.cross(z, x), z


def _dish_samples(f, H, D, n):
    """Midpoint grid of n x n cells over the circular projected rim (centre x = H, diameter D) of the paraboloid
    z = r^2 / 4f: points P (N,3), unit normals (N,3), area Jacobian (N,) and projected cell area (m^2). The element
    of surface area is jac * cell."""
    xs = H - D / 2 + (np.arange(n) + 0.5) * D / n
    ys = -D / 2 + (np.arange(n) + 0.5) * D / n
    Xg, Yg = np.meshgrid(xs, ys, indexing="ij")
    m = (Xg - H) ** 2 + Yg ** 2 <= (D / 2) ** 2
    x, y = Xg[m], Yg[m]
    P = np.stack([x, y, (x * x + y * y) / (4 * f)], axis=-1)
    nrm = np.stack([-x / (2 * f), -y / (2 * f), np.ones_like(x)], axis=-1)
    jac = np.linalg.norm(nrm, axis=-1)
    nrm /= jac[:, None]
    return P, nrm, jac, (D / n) ** 2


def _pol_weights(pol):
    """(cx, cy) for the feed polarisation: E = cx * (x-pol field) + cy * (y-pol field)."""
    s = 1 / math.sqrt(2)
    return {"x": (1.0, 0.0), "y": (0.0, 1.0), "lhcp": (s, 1j * s), "rhcp": (s, -1j * s)}[pol]


def foci_shifts(T):
    """(shift of the main focus F, shift of the feed focus F') for a sub setting T: 3 numbers move the sub rigidly
    (both foci), 6 numbers move each focus on its own (a tilted sub; the focal distance must be kept)."""
    T = np.asarray(T, float)
    return (T[:3], T[3:]) if T.size == 6 else (T, T)


def sub_hit(geo, d, T=(0.0, 0.0, 0.0)):
    """Where feed rays (unit directions d (..., 3) from the feed at F') meet the sub translated by T (its foci F + T,
    F' + T; the feed stays at F'), and the sub's unit normal there, towards the feed. NaN where a ray misses.
    The quadric |X - F| + sigma' |X - F'| = 2a written as a quadratic in the ray parameter (eccentricity form);
    for the hyperboloid, the branch on the main focus's side."""
    Fp = np.array(geo.Fp, float)
    T1, T2 = foci_shifts(T)
    F, Fq = np.array(geo.F, float) + T1, Fp + T2
    w = (Fq - F) / (2 * geo.c)
    p = Fp - 0.5 * (F + Fq)
    pw, pp = float(p @ w), float(p @ p)
    e2, b2, sg = geo.e ** 2, geo.a ** 2 - geo.c ** 2, geo.sigma
    dw = d @ w
    A = 1 - e2 * dw * dw
    B = 2 * (d @ p - e2 * pw * dw)
    C = pp - e2 * pw * pw - b2
    sq = np.sqrt(np.maximum(B * B - 4 * A * C, 0.0))
    with np.errstate(invalid="ignore", divide="ignore"):
        if sg > 0:
            t = (-B + sq) / (2 * A)
        else:
            r1, r2 = (-B - sq) / (2 * A), (-B + sq) / (2 * A)
            ok1, ok2 = (r1 > 1e-9) & (pw + r1 * dw < 0), (r2 > 1e-9) & (pw + r2 * dw < 0)
            t = np.where(ok1 | ok2, np.minimum(np.where(ok1, r1, 1e300), np.where(ok2, r2, 1e300)), np.nan)
        X = Fp + t[..., None] * d
        a_, bq = X - F, X - Fq
        nv = sg * a_ / np.linalg.norm(a_, axis=-1, keepdims=True) + bq / np.linalg.norm(bq, axis=-1, keepdims=True)
        nv /= np.linalg.norm(nv, axis=-1, keepdims=True)
        nv *= np.sign(np.sum(nv * (Fp - X), axis=-1, keepdims=True))
    return X, nv


def _sub_currents(geo, feed, pol, step, T=(0.0, 0.0, 0.0), incident=None):
    """PO current samples on the sub, physically translated by T (the focus setting; the feed stays at F'):
    points (N,3), J (N,3) complex, dA (N,). The rim is the main-rim cone about -sigma u0 from the moved focus F + T,
    as in the GO tracer (at T = 0 it is the circular feed cone of half-angle theta_e)."""
    xf, yf, zf = feed_frame(geo.feed_axis)
    Fp0, F0 = np.array(geo.Fp), np.array(geo.F)
    T1, T2 = foci_shifts(T)
    F = F0 + T1                                    # the moved sub's focus
    Fp = Fp0                                       # the feed
    sg = geo.sigma
    dv = Fp0 - F0                                   # feed-to-sub distance along the feed axis (sets the mesh step)
    Ls = max((4 * geo.a ** 2 - float(dv @ dv)) / (4 * geo.a + 2 * float(zf @ dv)), 1e-3)
    umax = 1.25 * math.tan(geo.theta_e / 2) + 0.05 + 2 * float(max(np.linalg.norm(T1), np.linalg.norm(T2))) / Ls
    du = step / (2 * Ls)
    n = int(2 * umax / du) + 3
    us = np.linspace(-umax, umax, n)
    U, V = np.meshgrid(us, us, indexing="ij")
    r2 = U * U + V * V
    q = 1 / (1 + r2)
    d = np.stack([((1 - r2) * zf[i] + 2 * U * xf[i] + 2 * V * yf[i]) * q for i in range(3)], axis=-1)
    X, nv = sub_hit(geo, d, T)
    # inside the rim: the main-rim cone about -sigma u0 from the (moved) focus, as in the GO tracer
    a0 = X - F
    with np.errstate(invalid="ignore"):
        inside = (-sg * (a0 @ np.array(geo.u0)) / np.linalg.norm(a0, axis=-1) >= math.cos(geo.psie)) & np.isfinite(X[..., 0])
    Xu = np.gradient(X, us, axis=0)
    Xv = np.gradient(X, us, axis=1)
    dA = np.linalg.norm(np.cross(Xu, Xv), axis=-1) * (us[1] - us[0]) ** 2
    m = inside & np.isfinite(dA)                    # gradients next to missed rays are NaN (fix from the other PC)
    if incident is not None:                        # near-field source (the horn's mouth currents)
        _, H = incident(X[m])
        return X[m], 2 * np.cross(nv[m], H), dA[m]
    _, H = _feed_EH(feed, pol, Fp, xf, yf, zf, X)      # incident field from the feed (Ludwig 3 x / y in the feed frame)
    J = 2 * np.cross(nv, H)
    m = m & np.all(np.isfinite(J), axis=-1)
    return X[m], J[m], dA[m]


def _main_currents(geo, Xs, Js, dAs, step, chunk_pairs=2.0e6):
    """PO current on the main dish from the sub currents' field (with geo.main_map's path error, if set)."""
    n = int(geo.D / step) + 1
    P, nrm, jac, cell = _dish_samples(geo.f, geo.H, geo.D, n)
    dA = jac * cell
    _, Hm = radiate(Xs, Js * dAs[:, None], P, chunk_pairs, want_e=False)
    Jm = 2 * np.cross(nrm, Hm)
    mp = getattr(geo, "main_map", None)
    if mp is not None:     # a main-dish deformation: phase-only, the currents stay on the design surface (as in GO)
        Jm = Jm * np.exp(-1j * em.cfg.k * mp.path(P))[:, None]
    return P, Jm, dA


def horn_mouth_field(fp, u, v, pol="lhcp"):
    """Horn mouth field components (ex, ey) along the feed frame's x and y at mouth coordinates (u, v) (m, from the
    mouth centre; zero outside the radius fp.a), per the model in horn_aperture_source."""
    from .horn import te11_ab, tm11_ab
    a = fp.a
    u, v = np.asarray(u, float), np.asarray(v, float)
    rho, phi = np.hypot(u, v), np.arctan2(v, u)
    r = np.maximum(rho, 1e-9 * a)                    # J1(u)/u -> 1/2 on the axis
    A, B = te11_ab(r, a)
    al = getattr(fp, "alpha", 0.0) or 0.0
    if al:
        At, Bt = tm11_ab(r, a)
        A, B = A + al * At, B + al * Bt
    ph = np.exp(-2j * math.pi * fp.S * (rho / a) ** 2) * (rho <= a)
    ex_x, ey_x = (A + B * np.cos(2 * phi)) * ph, (B * np.sin(2 * phi)) * ph            # x-polarised mouth field
    ex_y, ey_y = (-B * np.sin(2 * phi)) * ph, (A - B * np.cos(2 * phi)) * ph           # y-polarised (rotated 90 deg)
    cx, cy = _pol_weights(pol)
    return cx * ex_x + cy * ex_y, cx * ey_x + cy * ey_y


def horn_aperture_source(fp, origin, axis, pol="lhcp", step=None):
    """The horn's mouth field as Huygens equivalent currents, for sources whose targets lie in the horn's near field.

    Aperture field (beamdesign.horn, the same model that gives the horn's patterns): x polarisation
    E_x = A(rho) + B(rho) cos 2phi, E_y = B(rho) sin 2phi with the TE11 (+ alpha TM11) coefficients, times the flare
    phase exp(-j 2 pi S (rho/a)^2); y polarisation rotated 90 deg; CP as (x -/+ j y)/sqrt 2. H = z x E / eta,
    J = z x H, M = -z x E on the mouth disc (radius fp.a, centre at origin = phase centre + pc along the axis).
    Returns a callable X -> (E, H) at points X (N,3) and the aperture power (W)."""
    lam = em.cfg.lam
    step = step or lam / 10
    xf, yf, zf = feed_frame(axis)
    a = fp.a
    n = int(2 * a / step) + 1
    us = -a + (np.arange(n) + 0.5) * 2 * a / n
    U, V = np.meshgrid(us, us, indexing="ij")
    m = np.hypot(U, V) <= a
    dA = np.full(int(m.sum()), (2 * a / n) ** 2)
    ex, ey = horn_mouth_field(fp, U[m], V[m], pol)
    Ea = ex[:, None] * xf + ey[:, None] * yf
    Ha = np.cross(zf, Ea) / ETA
    J, M = np.cross(zf, Ha), -np.cross(zf, Ea)
    P = np.asarray(origin, dtype=float) + U[m][:, None] * xf + V[m][:, None] * yf
    power = float(np.sum(np.abs(Ea) ** 2) / (2 * ETA) * dA[0])

    def fields(X, chunk_pairs=2.0e6):
        return radiate(P, J * dA[:, None], X, chunk_pairs, MdA=M * dA[:, None])
    return fields, power


def near_field(geo, feed, pol, points, T=(0.0, 0.0, 0.0), sub_step=None, main_step=None, chunk_pairs=2.0e6,
               source="far", fp=None):
    """Exact (no Fresnel / far-zone approximation) E and H at observation points (M,3) from the main dish's PO
    currents, the sub translated by T. Returns (E, H, P_feed): E, H complex (M,3) per the feed's radiated power
    P_feed (W); the incident power density per watt on a surface with normal n is Re(E x H*) . n / (2 P_feed)."""
    lam = em.cfg.lam
    sub_step = sub_step or lam / 5
    main_step = main_step or (lam / 3 if geo.D / lam > 80 else lam / 4)
    incident, Pf = None, None
    if source == "aperture":                       # the horn's mouth currents (near-field feed)
        ax = np.array(geo.feed_axis)
        incident, Pf = horn_aperture_source(fp, np.array(geo.Fp) + fp.pc * ax, ax, pol)
    Xs, Js, dAs = _sub_currents(geo, feed, pol, sub_step, T, incident)
    P, Jm, dAm = _main_currents(geo, Xs, Js, dAs, main_step, chunk_pairs)
    E, H = radiate(P, Jm * dAm[:, None], points, chunk_pairs)
    return E, H, (Pf if Pf is not None else _feed_power(feed)), dict(n_sub=int(len(Xs)), n_main=int(len(P)))


def radiate(P, JdA, points, chunk_pairs=2.0e6, MdA=None, want_e=True):
    """Exact E and H at observation points (M,3) of electric (JdA) and optional magnetic (MdA) surface-current
    elements (N,3) at P (N,3). want_e=False skips E (returned as zeros) where only H is needed."""
    k = em.cfg.k
    P = np.ascontiguousarray(P, dtype=float)
    obs = np.ascontiguousarray(points, dtype=float)
    JdA = np.ascontiguousarray(JdA, dtype=complex)
    if _radiate_nb is not None:
        M = np.zeros((0, 3), complex) if MdA is None else np.ascontiguousarray(MdA, dtype=complex)
        return _radiate_nb(P, JdA, M, obs, k, ETA, want_e)
    E = np.zeros(obs.shape, dtype=complex)
    H = np.zeros(obs.shape, dtype=complex)
    ch = max(1, int(chunk_pairs // max(1, len(P))))
    for i0 in range(0, len(obs), ch):
        Rv = obs[i0:i0 + ch, None, :] - P[None, :, :]
        R = np.linalg.norm(Rv, axis=-1)
        Rh = Rv / R[..., None]
        g = np.exp(-1j * k * R) / (4 * math.pi * R)
        kR = k * R
        a1 = 1 + 1 / (1j * kR) - 1 / kR ** 2
        a2 = 1 + 3 / (1j * kR) - 3 / kR ** 2
        q = (1j * k + 1 / R) * g
        H[i0:i0 + ch] = np.sum(q[..., None] * np.cross(JdA[None, :, :], Rh), axis=1)
        if want_e:
            JR = np.sum(JdA[None, :, :] * Rh, axis=-1)
            E[i0:i0 + ch] = -1j * k * ETA * np.sum(g[..., None] * (a1[..., None] * JdA[None] - (a2 * JR)[..., None] * Rh), axis=1)
        if MdA is not None:
            MR = np.sum(MdA[None] * Rh, axis=-1)
            if want_e:
                E[i0:i0 + ch] += np.sum(q[..., None] * np.cross(Rh, MdA[None]), axis=1)
            H[i0:i0 + ch] -= 1j * k / ETA * np.sum(g[..., None] * (a1[..., None] * MdA[None] - (a2 * MR)[..., None] * Rh), axis=1)
    return E, H


def _feed_EH(feed, pol, Fp, xf, yf, zf, X):
    """Feed field (E, H) at points X (..., 3) for a source at Fp with frame (xf, yf, zf)."""
    k = em.cfg.k
    b_ = X - Fp
    R = np.linalg.norm(b_, axis=-1)
    rh = b_ / R[..., None]
    th = np.arccos(np.clip(rh @ zf, -1, 1))
    ph = np.arctan2(rh @ yf, rh @ xf)
    th_hat = np.cos(th)[..., None] * (np.cos(ph)[..., None] * xf + np.sin(ph)[..., None] * yf) - np.sin(th)[..., None] * zf
    ph_hat = -np.sin(ph)[..., None] * xf + np.cos(ph)[..., None] * yf
    EE, EH = feed(th)
    cx, cy = _pol_weights(pol)
    c, s = np.cos(ph)[..., None], np.sin(ph)[..., None]
    E = (cx * (EE[..., None] * c * th_hat - EH[..., None] * s * ph_hat) + cy * (EE[..., None] * s * th_hat + EH[..., None] * c * ph_hat))
    E = E * (np.exp(-1j * k * R) / R)[..., None]
    return E, np.cross(rh, E) / ETA


def _radiate(P, Jm, dAm, obs, chunk_pairs=2.0e6):
    """Exact E and H at observation points from surface currents (full free-space kernel)."""
    k = em.cfg.k
    JdA = Jm * dAm[:, None]
    E = np.zeros(obs.shape, dtype=complex)
    H = np.zeros(obs.shape, dtype=complex)
    ch = max(1, int(chunk_pairs // max(1, len(P))))
    for i0 in range(0, len(obs), ch):
        Rv = obs[i0:i0 + ch, None, :] - P[None, :, :]
        R = np.linalg.norm(Rv, axis=-1)
        Rh = Rv / R[..., None]
        g = np.exp(-1j * k * R) / (4 * math.pi * R)
        kR = k * R
        a1 = 1 + 1 / (1j * kR) - 1 / kR ** 2
        a2 = 1 + 3 / (1j * kR) - 3 / kR ** 2
        JR = np.sum(JdA[None, :, :] * Rh, axis=-1)
        E[i0:i0 + ch] = -1j * k * ETA * np.sum(g[..., None] * (a1[..., None] * JdA[None] - (a2 * JR)[..., None] * Rh), axis=1)
        H[i0:i0 + ch] = np.sum(((1j * k + 1 / R) * g)[..., None] * np.cross(JdA[None, :, :], Rh), axis=1)
    return E, H


def single_near_field(refl, feed, pol, points, d=0.0, main_step=None, source="far", fp=None):
    """Offset single reflector (beamdesign.geometries.offset.OffsetReflector): PO currents on the paraboloid from
    the feed at the focus slid by d along its axis, exact field at the points. Returns (E, H, P_feed, info).
    source "far": the horn's far-field pattern from its phase centre; "aperture": the horn's mouth currents (fp
    required), needed when the dish is in the horn's near field (Phase 1: 0.8 m dish, slides to 174 mm)."""
    lam = em.cfg.lam
    main_step = main_step or (lam / 3 if refl.D / lam > 80 else lam / 4)
    xf, yf, zf = feed_frame(refl.u)
    Fd = np.array([d * refl.u[0], 0.0, refl.f + d * refl.u[2]])
    n = int(refl.D / main_step) + 1
    P, nrm, jac, cell = _dish_samples(refl.f, refl.H, refl.D, n)
    if source == "aperture":
        incident, Pf = horn_aperture_source(fp, Fd + fp.pc * zf, zf, pol)
        _, Hi = incident(P)
    else:
        _, Hi = _feed_EH(feed, pol, Fd, xf, yf, zf, P)
        Pf = _feed_power(feed)
    Jm = 2 * np.cross(nrm, Hi)
    E, Hh = radiate(P, Jm * (jac * cell)[:, None], np.asarray(points, dtype=float))      # Numba kernel (= _radiate to 1e-14)
    return E, Hh, Pf, dict(n_main=int(len(P)))


def _far(P, J, dA, th, ph):
    """Far field r E (V) in directions (th, ph) (radians, arrays of equal shape)."""
    k = em.cfg.k
    rh = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], axis=-1)
    JdA = J * dA[:, None]
    if _far_nb is not None:
        N = _far_nb(np.ascontiguousarray(P, dtype=float), np.ascontiguousarray(JdA, dtype=complex),
                    np.ascontiguousarray(rh), k)
    else:
        N = np.stack([np.exp(1j * k * (P @ r)) @ JdA for r in rh])
    out = -1j * k * ETA / (4 * math.pi) * (N - np.sum(N * rh, axis=-1, keepdims=True) * rh)
    return out, rh


def _ludwig3(rh, th, ph, psi):
    """Ludwig-3 co / cross unit vectors for a reference polarisation at angle psi from x."""
    c, s = np.cos(ph - psi), np.sin(ph - psi)
    th_hat = np.stack([np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)], axis=-1)
    ph_hat = np.stack([-np.sin(ph), np.cos(ph), np.zeros_like(ph)], axis=-1)
    co = c[:, None] * th_hat - s[:, None] * ph_hat
    xp = s[:, None] * th_hat + c[:, None] * ph_hat
    return co, xp


def patterns(geo, feed, pol="x", cuts_deg=(0.0, 45.0, 90.0), theta_max_deg=4.0, n_theta=161, sub_step=None,
             main_step=None):
    """Co- and cross-polar gain cuts (dBi) of an offset dual reflector by PO.

    Returns dict(theta_deg, cuts={phi: dict(co_dBi, xp_dBi)}, peak_dBi, xp_peak_dBi, xp_peak_rel_dB, ref, n_sub, n_main).
    Theta runs over -theta_max..theta_max (negative = the phi + 180 deg half of the cut). For linear polarisation the
    co-polar reference is the boresight field's direction (Ludwig 3); for CP, the boresight hand (cross = the
    other hand)."""
    lam = em.cfg.lam
    sub_step = sub_step or lam / 5
    main_step = main_step or (lam / 3 if geo.D / lam > 80 else lam / 4)
    Xs, Js, dAs = _sub_currents(geo, feed, pol, sub_step)
    P, Jm, dAm = _main_currents(geo, Xs, Js, dAs, main_step)
    Pf = _feed_power(feed)
    gain = lambda E: 10 * np.log10(np.maximum(4 * math.pi * (np.abs(E) ** 2 / (2 * ETA)) / Pf, 1e-30))
    E0, rh0 = _far(P, Jm, dAm, np.array([0.0]), np.array([0.0]))
    cp = pol in ("lhcp", "rhcp")
    if cp:
        ref = None
    else:
        ex, ey = E0[0, 0], E0[0, 1]                  # major axis of the boresight polarisation ellipse
        psi = 0.5 * math.atan2(2 * float(np.real(ex * np.conj(ey))), float(abs(ex) ** 2 - abs(ey) ** 2))
        ref = math.degrees(psi)
    tdeg = np.linspace(-theta_max_deg, theta_max_deg, n_theta)
    cuts = {}
    xp_peak = -1e9
    co_peak = -1e9
    hand = None
    for phd in cuts_deg:
        th = np.radians(np.abs(tdeg))
        ph = np.radians(np.where(tdeg >= 0, phd, phd + 180.0))
        E, rh = _far(P, Jm, dAm, th, ph)
        if cp:
            co1, xp1 = _ludwig3(rh, th, ph, 0.0)
            ex, ey = np.sum(E * co1, axis=-1), np.sum(E * xp1, axis=-1)
            l = (ex - 1j * ey) / math.sqrt(2)          # one hand
            r = (ex + 1j * ey) / math.sqrt(2)          # the other
            if hand is None:
                hand = "a" if np.max(np.abs(l)) >= np.max(np.abs(r)) else "b"
            co, xp = (l, r) if hand == "a" else (r, l)
        else:
            cov, xpv = _ludwig3(rh, th, ph, math.radians(ref))
            co, xp = np.sum(E * cov, axis=-1), np.sum(E * xpv, axis=-1)
        g_co, g_xp = gain(co), gain(xp)
        cuts[phd] = dict(co_dBi=[round(float(v), 3) for v in g_co], xp_dBi=[round(float(v), 3) for v in g_xp])
        co_peak, xp_peak = max(co_peak, float(g_co.max())), max(xp_peak, float(g_xp.max()))
    return dict(theta_deg=[round(float(t), 5) for t in tdeg], cuts=cuts, peak_dBi=round(co_peak, 3),
                xp_peak_dBi=round(xp_peak, 3), xp_peak_rel_dB=round(xp_peak - co_peak, 2), ref_pol_deg=ref,
                n_sub=int(len(Xs)), n_main=int(len(P)), feed_power_W=Pf)


def sidelobes(theta_deg, g_dBi):
    """(first-sidelobe level dB below the peak, its |angle| deg) on each side of the main lobe of one cut."""
    t, g = np.asarray(theta_deg), np.asarray(g_dBi)
    i0 = int(np.argmax(g))
    out = []
    for step in (-1, 1):
        i = i0
        while 0 < i + step < len(g) - 1 and g[i + step] <= g[i]:
            i += step                                   # down the main lobe to the first minimum
        j = i
        while 0 < j + step < len(g) - 1 and g[j + step] >= g[j]:
            j += step                                   # up to the first sidelobe peak
        out.append((round(float(g[i0] - g[j]), 2), round(abs(float(t[j])), 3)) if j != i else (None, None))
    return out


def sub_diffraction_db(geo, fp, n_side=150):
    """Subreflector diffraction loss (dB) of an offset dual by physical optics: PO currents on the sub (at its designed
    position) radiate exactly onto the main dish, and the power through the main surface (eta_PO, per feed watt) is
    compared with geometric optics, which puts all the feed power (co + cross) inside the sub-rim cone theta_e onto
    the main (eta_GO). Returns (loss_dB, eta_GO, eta_PO). Converged to 0.01 dB in the sub and main sampling on the
    6-lambda Phase 1 sub (validation/sub_diffraction_po.py)."""
    feed = horn_feed(fp)
    Pf = _feed_power(feed)
    X, J, dA = _sub_currents(geo, feed, "lhcp", em.cfg.lam / 5)
    P, nrm, jac, cell = _dish_samples(geo.f, geo.H, geo.D, n_side)
    E, Hf = radiate(X, J * dA[:, None], P)
    S = 0.5 * np.real(np.cross(E, np.conj(Hf)))
    eta_po = float(np.sum(-np.sum(S * nrm, axis=1) * jac) * cell) / Pf     # flux into the dish
    te = math.degrees(geo.theta_e)
    eta_go = sum((abs(c) ** 2 + abs(x_) ** 2) * math.sin(math.radians(t))
                 for c, x_, t in zip(fp.co, fp.xp, fp.th) if t <= te) * math.radians(fp.dth) / fp.total
    return 10 * math.log10(eta_go / eta_po), eta_go, eta_po

