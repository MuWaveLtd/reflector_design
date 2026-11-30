"""Dual-shaped Cassegrain (Milligan Sec. 8-20.4; Galindo, Williams): both reflectors of an on-axis Cassegrain are
shaped so that the feed pattern maps onto a PRESCRIBED aperture power distribution with uniform phase (GO).

Synthesis (axisymmetric, in the meridian plane, feed phase centre at z_feed, main vertex at z = 0):
  * power conservation (Eq. 8-110 with R1 = 0): the feed angle theta maps to the aperture radius r(theta) with
        int_0^theta G sin / int_0^theta_e G sin  =  int_0^r P r' dr' / int_0^a P r' dr'
  * equal path: rho + t + (z_A - z_m) = C for every ray (feed -> sub point S at distance rho -> main point M -> plane);
    with S = (rho sin theta, z_feed + rho cos theta) and the reflected ray leaving S at angle gamma from +z, the main
    point must lie at radius r(theta), which gives  tan(gamma/2) = K / (r - S_x),  K = C - rho - z_A + S_z;
  * reflection law at the sub in polar form (Milligan Eq. 8-96 for this geometry): d rho / d theta = rho cot((gamma - theta)/2).
The ODE is integrated with RK4 from the sub vertex; the main reflector points M = S + t (sin gamma, cos gamma) follow,
and reflect every ray parallel to the axis (Malus). The reference classical Cassegrain (paraboloid + hyperboloid,
f/D 0.35, equal-blockage sub, Sec. 8-13.1) fixes the feed position, sub vertex, dish diameter and the feed cone; with
the classical mapping the synthesis returns the classical surfaces (a unit test checks this).

Aperture distribution family (power, relative to the centre): parabola on a pedestal, edge level `ap_taper_dB`
(> 0: tapered; 0: uniform; < 0: brighter towards the rim). Focus control: subreflector axial shift, traced exactly
through the tabulated (shaped) surfaces. Losses: as the classical Cassegrain (Table 8-4 diffraction at the sub size,
struts, surface, Eq. 8-30 feed mismatch at the shaped sub's actual vertex curvature, horn ohmic).

Approximations (review round 2): GO synthesis only - with a sub of 5-10 lambda diffraction erodes part of the
shaping gain (see _losses); the horn shadow on the main uses the classical prime-focus formula (traced shadow 2-4 mm
wider: 0.1-0.3 % efficiency); the mapping starts at r = 0, so the feed power aimed at the sub-shadowed centre
(about 2 % for a uniform aperture) is counted as lost (R1 = r_block in Eq. 8-110 would avoid it); the main profile
is equal-path to the plane z_A = the reference rim height, which lies a few mm below the shaped rim."""
import math, bisect
from functools import lru_cache
import numpy as np
from ..horn import feed, horn_geometry
from ..losses import diffraction_loss, kildal_optimum, stationary_point_reflection, mismatch_loss_db
from .. import em
from . import cassegrain as cg
from .common import (port_steps, axisym_rays, mm, both, loss_budget, strut_item, loss_items, diffraction_item,
                     evaluate_adapter, describe_result, near_field_frame)

F_OVER_D = 0.35          # reference classical f/D unless Spec.main_f_over_d is set (see f_over_d)
NSYN = 3000              # feed-angle steps of the synthesis (the sub and main profiles have NSYN + 1 points)
AP_CDF_STEPS = 2000      # steps of the aperture-distribution cumulative power
AP_TAPERS = (-3.0, 0.0, 3.0, 6.0, 10.0)
DEFAULT_CHOICE = (32.0, 12.0, 0.12, 3.0)     # (theta0 deg, taper dB, S, aperture edge taper dB) of make's default
VERTEX_FIT_FRACTION = 100    # the vertex curvature is fitted on the first n / VERTEX_FIT_FRACTION profile points (at least 4)


def aperture_power(ap_taper_db):
    """Prescribed aperture power distribution P(x), x = r/a (centre = 1)."""
    T = ap_taper_db
    if T >= 0:
        e = 10 ** (-T / 10)
        return lambda x: e + (1 - e) * (1 - x * x)
    g = 10 ** (-T / 10)
    return lambda x: 1 + (g - 1) * x * x


@lru_cache(maxsize=None)
def _aperture_cdf(ap_taper_db):
    """(x, cumulative power) of the prescribed aperture distribution over x = r/a on AP_CDF_STEPS steps, the cumulative
    normalised to 1 at the rim (cached: it depends on the edge level only)."""
    P = aperture_power(ap_taper_db)
    m = AP_CDF_STEPS
    xs = [i / m for i in range(m + 1)]
    ca = [0.0]
    for i in range(m):
        xm = 0.5 * (xs[i] + xs[i + 1])
        ca.append(ca[-1] + P(xm) * xm / m)
    return tuple(xs), tuple(v / ca[-1] for v in ca)


def _power_mapping(fp, th, A, ap_taper_db):
    """Aperture radius r(theta) (list over the feed angles th) that maps the feed's power within theta onto the same
    fraction of the prescribed aperture power within r (the power-conservation condition, Eq. 8-110 with R1 = 0)."""
    cf = [0.0]
    for i in range(len(th) - 1):
        tm = 0.5 * (th[i] + th[i + 1])
        cf.append(cf[-1] + fp.co_pow(tm) * math.sin(tm) * (th[i + 1] - th[i]))
    cf = [v / cf[-1] for v in cf]
    xs, ca = _aperture_cdf(ap_taper_db)
    m = AP_CDF_STEPS

    def r_of(frac):
        j = min(max(bisect.bisect_left(ca, frac), 1), m)
        w = (frac - ca[j - 1]) / (ca[j] - ca[j - 1]) if ca[j] > ca[j - 1] else 0.0
        return A * (xs[j - 1] + w * (xs[j] - xs[j - 1]))
    return [r_of(v) for v in cf]


def _equal_path_profiles(ref, th, rmap):
    """The shaped sub and main profiles for the aperture radius rmap[i] of each feed angle th[i] (the equal-path synthesis
    in the module docstring: RK4 on the polar reflection law from the sub vertex). Returns (sub, main, C) with the
    profiles as lists of (r, z) points and C the constant path length."""
    n = len(th) - 1
    te = ref.theta0
    zf, zsv = ref.z_feed, ref.z_subvertex
    zA = ref.depth                            # aperture plane = the reference rim height
    rho0 = zsv - zf
    C = rho0 + zsv + zA                       # axial ray: feed -> sub vertex -> main vertex (z = 0) -> plane

    def gamma(t, rho, r):
        Sx, Sz = rho * math.sin(t), zf + rho * math.cos(t)
        K = C - rho - zA + Sz
        if K <= 0:
            raise RuntimeError("shaping failed: no equal-path ray (K <= 0)")
        return 2 * math.atan2(K, r - Sx)

    def rmap_at(t):
        x = t / te * n
        i = min(int(x), n - 1)
        w = x - i
        return rmap[i] * (1 - w) + rmap[i + 1] * w

    def f(t, rho):
        g = gamma(t, rho, rmap_at(t))
        return rho / math.tan((g - t) / 2)

    rho = rho0
    sub, main = [], []
    for i in range(n + 1):
        t = th[i]
        g = gamma(t, rho, rmap[i])
        Sx, Sz = rho * math.sin(t), zf + rho * math.cos(t)
        K = C - rho - zA + Sz
        tt = K / (1 - math.cos(g))
        sub.append((Sx, Sz))
        main.append((Sx + tt * math.sin(g), Sz + tt * math.cos(g)))
        if i < n:
            h = th[i + 1] - t
            k1 = f(t, rho)
            k2 = f(t + h / 2, rho + h / 2 * k1)
            k3 = f(t + h / 2, rho + h / 2 * k2)
            k4 = f(t + h, rho + h * k3)
            rho += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    if any(main[i + 1][0] <= main[i][0] for i in range(1, n)):
        raise RuntimeError("shaping failed: the main reflector profile folds")
    return sub, main, C


class ShapedCassegrain:
    """Geometry with the CassGeom attributes the shared loss/blockage code reads, plus tabulated shaped surfaces:
    sub and main are lists of (r, z) points (feed angle i * theta0 / n, i = 0..n; z from the main vertex at z = 0)."""

    def __init__(self, ref, fp, ap_taper_db, mapping=None, n=NSYN):
        self.ref = ref
        for k in ("D", "f", "psi0", "theta0", "e", "M", "c", "a", "b", "z_feed", "z_hc", "z_subvertex", "ext"):
            setattr(self, k, getattr(ref, k))
        self.ap_taper = ap_taper_db
        th = [ref.theta0 * i / n for i in range(n + 1)]
        rmap = _power_mapping(fp, th, ref.D / 2, ap_taper_db) if mapping is None else [mapping(t) for t in th]
        self.depth = ref.depth
        self.sub, self.main, self.C = _equal_path_profiles(ref, th, rmap)
        self.Ds = 2 * self.sub[-1][0]
        self.Ds_phys = self.Ds + ref.ext
        self.main_r = [p[0] for p in self.main]
        self.main_z = [p[1] for p in self.main]
        self._SX, self._SZ = np.array([p[0] for p in self.sub]), np.array([p[1] for p in self.sub])
        self._MR, self._MZ = np.array(self.main_r), np.array(self.main_z)
        self.z_main_rim = self.main[-1][1]
        self.Rv = self._vertex_curvature(n)

    def _vertex_curvature(self, n):
        """Sub vertex radius of curvature (for Eq. 8-30): least squares fit of z - zsv = r^2 / (2 Rv) near the vertex
        (Rv > 0 for a sub convex towards the feed, as b^2/a classically)."""
        sub, zsv = self.sub, self.z_subvertex
        k = max(4, n // VERTEX_FIT_FRACTION)
        num = sum(sub[i][0] ** 4 for i in range(1, k))
        den = 2 * sum((sub[i][1] - zsv) * sub[i][0] ** 2 for i in range(1, k))
        return num / den if abs(den) > 1e-300 else 1e9

    # -- tabulated-surface helpers -------------------------------------------------------------------------
    def _sub_at(self, s):
        """Sub point and unit tangent at fractional table index s."""
        n = len(self.sub) - 1
        i = min(max(int(s), 0), n - 1)
        w = s - i
        (x0, z0), (x1, z1) = self.sub[i], self.sub[i + 1]
        tx, tz = x1 - x0, z1 - z0
        L = math.hypot(tx, tz)
        return (x0 + w * tx, z0 + w * tz), (tx / L, tz / L)

    def _main_z(self, r):
        n = len(self.main_r) - 1
        if r <= self.main_r[0]:
            j = 1
        else:
            j = min(max(bisect.bisect_left(self.main_r, r), 1), n)
        r0, r1 = self.main_r[j - 1], self.main_r[j]
        z0, z1 = self.main_z[j - 1], self.main_z[j]
        w = (r - r0) / (r1 - r0)
        return z0 + w * (z1 - z0), (r1 - r0, z1 - z0)

    def trace(self, theta, dz_sub=0.0, path=None):
        """Feed ray at angle theta through the sub (shifted axially by dz_sub) and the main reflector to the aperture
        plane: (|r| at the plane, path length) or None if it misses either reflector."""
        zf = self.z_feed
        n = len(self.sub) - 1
        ang = lambda s: math.atan2(self._sub_at(s)[0][0], self._sub_at(s)[0][1] + dz_sub - zf)
        if theta > ang(n):
            return None
        lo, hi = 0.0, float(n)
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if ang(mid) < theta:
                lo = mid
            else:
                hi = mid
        (sx, sz), (tx, tz) = self._sub_at(0.5 * (lo + hi))
        sz += dz_sub
        dr, dzz = math.sin(theta), math.cos(theta)
        t1 = math.hypot(sx, sz - zf)
        nr, nz = -tz, tx
        dot = dr * nr + dzz * nz
        d2r, d2z = dr - 2 * dot * nr, dzz - 2 * dot * nz
        if d2r <= 1e-12:
            if sx < 1e-9:                        # the axial ray: straight down to the vertex
                d2r = 0.0
            else:
                return None
        # intersection with the main profile: h(t) = z_ray - z_main(r_ray) changes sign
        def h(t):
            return sz + t * d2z - self._main_z(sx + t * d2r)[0]
        tmax = 4 * (self.z_subvertex + self.D)
        if d2r > 0:
            tmax = min(tmax, (self.main_r[-1] - sx) / d2r)
        if h(0.0) * h(tmax) > 0:
            return None
        lo, hi = 0.0, tmax
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if h(lo) * h(mid) <= 0:
                hi = mid
            else:
                lo = mid
        t2 = 0.5 * (lo + hi)
        r2, z2 = sx + t2 * d2r, sz + t2 * d2z
        if r2 > self.D / 2 + 1e-12:
            return None
        _, (mr, mz) = self._main_z(r2)
        L = math.hypot(mr, mz)
        nr, nz = -mz / L, mr / L
        dot = d2r * nr + d2z * nz
        d3r, d3z = d2r - 2 * dot * nr, d2z - 2 * dot * nz
        t3 = (self.depth - z2) / d3z
        if path is not None:
            path.extend([(0.0, zf), (sx, sz), (r2, z2), (r2 + t3 * d3r, self.depth)])
        return abs(r2 + t3 * d3r), t1 + t2 + t3


def _trace_many(self, thetas, dz_sub=0.0):
    """numpy version of trace() for many feed angles at once: exact ray / polyline intersections with the
    tabulated sub (shifted by dz_sub) and main reflector (same piecewise-linear surfaces as trace(), so the
    results agree with its converged bisections). Returns (r at the aperture plane, path, valid mask)."""
    th = np.asarray(thetas, dtype=float)
    zf = self.z_feed
    SX = self._SX
    SZ = self._SZ + dz_sub
    A = np.arctan2(SX, SZ - zf)                                     # polar angle of every sub vertex from the feed
    ok = th <= A[-1]
    n = len(SX) - 1
    i = np.clip(np.searchsorted(A, th) - 1, 0, n - 1)
    dr, dzz = np.sin(th), np.cos(th)
    x0, z0 = SX[i], SZ[i] - zf
    ex, ez = SX[i + 1] - SX[i], SZ[i + 1] - SZ[i]
    den = ex * dzz - ez * dr
    den = np.where(np.abs(den) < 1e-300, 1e-300, den)
    w = -(x0 * dzz - z0 * dr) / den                                  # (S_i + w dS - F) x d = 0
    sx, sz = x0 + w * ex, SZ[i] + w * ez
    L = np.hypot(ex, ez)
    tx, tz = ex / L, ez / L
    t1 = np.hypot(sx, sz - zf)
    nr, nz = -tz, tx
    dot = dr * nr + dzz * nz
    d2r, d2z = dr - 2 * dot * nr, dzz - 2 * dot * nz
    axial = sx < 1e-9
    d2r = np.where(axial & (d2r <= 1e-12), 0.0, d2r)
    ok &= (d2r > 1e-12) | axial
    # main reflector: first sign change of z_ray(r) - z_main(r) over the main vertices beyond the sub point
    MR, MZ = self._MR, self._MZ
    safe = np.where(d2r > 1e-12, d2r, 1.0)
    slope = d2z / safe
    f = (sz[:, None] + (MR[None, :] - sx[:, None]) * slope[:, None]) - MZ[None, :]
    f = np.where(MR[None, :] >= sx[:, None], f, np.nan)
    f0, f1 = f[:, :-1], f[:, 1:]
    crossing = ((f0 <= 0) & (f1 >= 0)) | ((f0 >= 0) & (f1 <= 0))      # sign change or a zero (NaN: no crossing)
    has = crossing.any(axis=1)
    jj = np.where(has, crossing.argmax(axis=1), 0)                    # the first crossing along the main profile
    fa, fb = f[np.arange(len(th)), jj], f[np.arange(len(th)), jj + 1]
    u = np.where(has, fa / np.where(fa - fb == 0, 1e-300, fa - fb), 0.0)
    r2 = MR[jj] + u * (MR[jj + 1] - MR[jj])
    r2 = np.where(axial, sx, r2)
    z2 = np.where(axial, np.interp(sx, MR, MZ), sz + (r2 - sx) * slope)
    ok &= has | axial
    ok &= r2 <= self.D / 2 + 1e-12
    t2 = np.hypot(r2 - sx, z2 - sz)
    jm = np.clip(np.searchsorted(MR, r2) - 1, 0, len(MR) - 2)
    mr, mz = MR[jm + 1] - MR[jm], MZ[jm + 1] - MZ[jm]
    Lm = np.hypot(mr, mz)
    nr, nz = -mz / Lm, mr / Lm
    nd = np.hypot(d2r, d2z)
    d2r, d2z = d2r / nd, d2z / nd
    dot = d2r * nr + d2z * nz
    d3r, d3z = d2r - 2 * dot * nr, d2z - 2 * dot * nz
    t3 = (self.depth - z2) / np.where(np.abs(d3z) < 1e-300, 1e-300, d3z)
    return np.abs(r2 + t3 * d3r), t1 + t2 + t3, ok


def _mismatch(geo, fp):
    rho0 = geo.z_subvertex - geo.z_feed
    G = 10 ** (fp.gain_dbic() / 10)
    gam = stationary_point_reflection(G, rho0, geo.Rv, geo.Rv)
    ff = 2 * (2 * fp.a) ** 2 / em.cfg.lam
    note = "Eq. 8-30 at the shaped sub vertex: rho0 %.1f mm, vertex radius of curvature %.1f mm" % (1e3 * rho0, 1e3 * geo.Rv)
    if rho0 < ff:
        note += "; sub is in the horn's near field (rho0 < 2D^2/lambda = %.0f mm), so this is an upper estimate" % (1e3 * ff)
    return dict(gamma=gam, return_loss_db=-20 * math.log10(gam), loss_db=mismatch_loss_db(gam), note=note)


SHAPED_PENALTY_DB = 0.2     # extra diffraction allowance for uniform / edge-bright shaped apertures (see _losses)


def _losses(spec, geo, fp, taper, rays):
    feff = 1 / (4 * math.tan(geo.theta0 / 2))
    # Table 8-4 is charged at the REFERENCE (classical) sub size, not the slightly larger shaped sub: an independent
    # scalar-PO check (review round 2) found GO + Table 8-4 flatters a shaped 5-6 lambda sub by 0.2-0.5 dB for uniform
    # or edge-bright apertures (bright sub edge), so those also carry SHAPED_PENALTY_DB. A vector-PO check of the
    # classical subs (validation/PO_SUBREFLECTOR.md) shows Table 8-4 is an upper bound on the pure diffraction loss
    # but about matches it once the horn's near field is included, so it is kept as a combined allowance.
    dl = diffraction_loss(min(geo.Ds_phys, geo.ref.Ds_phys), feff, taper, "cassegrain")
    if geo.ap_taper <= 3.0:
        dl = dict(dl, loss_db=dl["loss_db"] + SHAPED_PENALTY_DB,
                  note=((dl.get("note") or "") + "; +%.1f dB for the bright shaped sub edge (aperture edge %.0f dB)"
                        % (SHAPED_PENALTY_DB, geo.ap_taper)).lstrip("; "))
    inc = math.degrees(math.atan2(geo.D / 2 - geo.Ds_phys / 2, geo.sub[-1][1] - geo.z_main_rim))
    mis = _mismatch(geo, fp)
    items = loss_items(spec, geo.f / geo.D, (mis["loss_db"], mis["note"] + "; |Gamma| = %.3f" % mis["gamma"]),
                       diffraction_item(dl, feff, " (the reference classical sub)",
                                        "GO-only shaping with a sub under 10 lambda: check with PO/HFSS"),
                       geo.e, blockage=[strut_item(spec, rays, geo.D, geo.Ds_phys / 2, inc)])
    return dl, mis, loss_budget(items)


def f_over_d(spec):
    """f/D of the reference classical Cassegrain: Spec.main_f_over_d, else F_OVER_D (0.35)."""
    return spec.main_f_over_d or F_OVER_D


def make(spec, D, choice=None):
    """choice = (theta0, taper_dB, S, ap_taper_dB): horn and prescribed aperture distribution.
    The reference classical Cassegrain has f/D = f_over_d(spec) and an equal-blockage sub, or the GO sub diameter
    Spec.sub_diameter_m when set. A forced sub is not clamped: if the horn mouth reaches it or the synthesis fails,
    RuntimeError is raised (the designer records the candidate as infeasible)."""
    theta0, taper, S, apt = tuple(choice)[:4] if choice else DEFAULT_CHOICE
    fd = f_over_d(spec)
    fp = feed(theta0, taper, S)
    Ds, sizing = cg.forced_sub_diameter(spec, D), "sub_diameter_m"
    if Ds is None:
        Ds, sizing = cg._equal_blockage_ds(spec, D, fp, theta0, fd), "equal_blockage"
        if Ds is None:
            raise RuntimeError("no feasible raised-horn Cassegrain for D = %.2f m" % D)
    ref = cg.CassGeom.for_sub_diameter(D, fd, theta0, Ds)
    z_mouth = ref.z_feed + fp.pc
    if z_mouth > ref.z_subvertex - 0.5 * em.cfg.lam:
        raise RuntimeError("horn mouth too close to the sub" + (" (sub_diameter_m %.3f m is infeasible here)" % Ds
                                                                 if sizing == "sub_diameter_m" else ""))
    geo = ShapedCassegrain(ref, fp, apt)
    return geo, fp, dict(theta0=theta0, taper=taper, S=S, ap_taper=apt, z_mouth=z_mouth, sizing=sizing, ext_lam=0.0,
                         kildal=kildal_optimum(D, math.radians(theta0), ref.psi0, 10 ** (-abs(taper) / 10)))


AP_REF = (3.0, 10.0)      # stage-1 aperture distributions (edge level, dB): a mild and a strong taper


class Adapter(cg.Adapter):
    """core.Adapter of the dual-shaped Cassegrain: the classical Cassegrain's loop (sub shift dz_sub on
    cassegrain._dz_grid, blockage from cassegrain._block) with this module's tabulated tracer (_trace_many for the
    ray lists, trace as its scalar reference) and loss budget (_losses). The per-setting rays use mapping_sign=0 (|dr/dtheta|), because the shaped
    mapping r(theta) need not be monotonic once the sub is shifted; the dz_sub = 0 rays for the loss budget and eta
    keep the default sign, as before the refactor."""
    losses = staticmethod(_losses)
    mapping_sign = 0

    def rays(self, dz, **kw):
        geo = self.geo
        return axisym_rays(lambda th: geo.trace(th, dz), self.fp, geo.theta0 * 1.3, self.rb,
                           trace_many=lambda ths: _trace_many(geo, ths, dz), **kw)

    # ---- choice space: choice = (theta0, taper_dB, S, ap_taper_dB) (make); the raised Cassegrain's sub-sizing
    # choices and prefilter (cassegrain.Adapter) do not apply ----
    @staticmethod
    def horn_of(choice):
        return None if choice is None else tuple(choice[:3])

    @classmethod
    def fixed_choices(cls, spec, D):
        return [None]

    @classmethod
    def stage1(cls, spec, D, tried, merit):
        """Horn feed angle x taper at the reference flare and the reference aperture distributions (AP_REF), horns
        within the size limits; the aperture distribution is then swept in stage 2 around the best horn (2.5x fewer
        candidates than a full grid)."""
        S_mid = min(spec.horn_S, key=lambda s: (abs(s - cls.S_REF), s))
        return [(th, tp, S_mid, at) for th in spec.horn_theta0_deg for tp in spec.horn_tapers_db for at in AP_REF
                if cls.horn_fits(spec, (th, tp, S_mid))]

    @classmethod
    def stage2(cls, spec, D, tried, merit):
        """Around the best stage-1 choice: every aperture distribution, every flare S and the taper +-2 dB (horns
        within the size limits)."""
        th, tp, S, at = max(tried, key=merit)["choice"][:4]
        out = [(th, tp, S, a) for a in AP_TAPERS if abs(a - at) > 1e-9]
        out += [(th, tp, s, at) for s in spec.horn_S if abs(s - S) > 1e-9]
        out += [(th, t, S, at) for t in (tp - 2.0, tp + 2.0) if 3.0 <= t <= 30.0]
        return [c for c in out if cls.horn_fits(spec, c[:3])]

    @classmethod
    def choice_columns(cls, spec, D, choice):
        return dict(aperture_taper_dB=choice[3])


adapter = Adapter     # adapter(spec, geo, fp, info): the core.Adapter for core.evaluate (refactor plan report/archive/REFACTOR_PLAN.md §2a)


def evaluate(spec, geo, fp, info, distances=None, keep_profiles=False):
    """Operating table over the cases (distances: optional override of the spec's ranges); the shared loop in
    core.evaluate. Returns dict(mean, rows, eta, extra, budget, diff, r_block, shadow, mismatch, diffraction)."""
    return evaluate_adapter(Adapter(spec, geo, fp, info), spec, distances, keep_profiles)


def describe(spec, geo, fp, info, ev):
    hg = horn_geometry(fp)
    z_mouth = info["z_mouth"]
    L, Lw = hg["flare_length"], hg["waveguide_length"]
    hole = (fp.a - (fp.a - hg["waveguide_radius"]) * min(z_mouth, L) / L) + cg.WALL + 0.002
    step = max(1, len(geo.sub) // 120)
    last = (len(geo.sub) - 1) % step != 0          # append the rim only if the stride missed it (no duplicate points)
    pt = lambda q: [round(mm(q[0]), 4), round(mm(q[1]), 4)]
    sub_pts = [pt(q) for q in geo.sub[::step]] + ([pt(geo.sub[-1])] if last else [])
    main_pts = [[round(mm(hole), 4), round(mm(geo._main_z(hole)[0]), 4)]] + \
               [pt(q) for q in geo.main[::step] if q[0] > hole] + ([pt(geo.main[-1])] if last else [])
    variables = [
        ("dz_sub", "0mm", "subreflector axial focus shift (operating table)"),
        ("zm", "%.4fmm" % mm(z_mouth), "horn mouth height"),
        ("ah", "%.4fmm" % mm(fp.a), "horn aperture radius"),
        ("aw", "%.4fmm" % mm(hg["waveguide_radius"]), "circular waveguide radius"),
        ("Lh", "%.4fmm" % mm(L), "horn flare length"),
        ("Lw", "%.4fmm" % mm(Lw), "waveguide length"),
        ("tw", "%.1fmm" % mm(cg.WALL), "wall thickness"),
    ]
    curves = [
        dict(name="Main reflector (shaped, tabulated profile)", points_mm=main_pts, sweep="360 deg about Z",
             t_meaning="(r, z) profile points in mm, from the centre hole to the rim; draw a spline through them "
                       "(or import main_profile.csv) and sweep it about Z"),
        dict(name="Subreflector (shaped, tabulated profile)", points_mm=sub_pts, sweep="360 deg about Z",
             t_meaning="(r, z) profile points in mm from the vertex to the rim, at dz_sub = 0 (move the swept body "
                       "by dz_sub along Z per range)"),
    ]
    horn_build = [
        "Cone: base centre (0, 0, zm - Lh), axis Z, lower radius aw, upper radius ah, height Lh",
        "Cylinder: base centre (0, 0, zm - Lh - Lw), radius aw, height Lw",
        "Unite; give the metal a wall of tw. Port face at z = zm - Lh - Lw = %.2f mm." % mm(z_mouth - L - Lw),
        "The reflectors are SHAPED (no closed-form equation): build each from its tabulated (r, z) profile (spline through "
        "the points in the build sheet or the profile CSV files) swept 360 deg about Z; the main reflector has a centre hole "
        "of radius %.2f mm for the horn." % mm(hole),
    ] + port_steps("LHCP") + ["TWO reflections keep the CP sense: the horn radiates LHCP; read GainLHCP on the full model."]
    geometry = dict(primary_diameter=both(geo.D), reference_focal_length=both(geo.f), reference_f_over_D=f_over_d(spec),
                    aperture_power_taper_dB=info["ap_taper"], main_rim_height=both(geo.z_main_rim),
                    primary_hole_radius=both(hole), sub_diameter=both(geo.Ds_phys), sub_vertex_height=both(geo.z_subvertex),
                    sub_rim_height=both(geo.sub[-1][1]), sub_vertex_radius_of_curvature=both(geo.Rv),
                    feed_focus_height=both(geo.z_feed), blockage_radius=both(ev["r_block"]),
                    blockage_pct_of_diameter=round(100 * ev["r_block"] / (geo.D / 2), 1),
                    feed_half_angle_deg=info["theta0"], feed_edge_taper_db=-abs(info["taper"]),
                    reference_hyperboloid_eccentricity=round(geo.e, 6), aperture_plane_z=both(geo.depth),
                    feed_coupling_from_sub_dB=round(-ev["mismatch"]["return_loss_db"], 2))
    return describe_result(variables, curves, horn_build, geometry, near_field_frame(0.0, geo.depth), hg,
                           "LHCP from the horn (two reflections)", both(z_mouth),
                           profiles=dict(main_mm=main_pts, sub_mm=sub_pts))
