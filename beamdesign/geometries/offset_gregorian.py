"""Offset Gregorian dual reflector (Milligan Sec. 8-17, Eqs. 8-85..8-87); with sigma = -1 the classical offset
Cassegrain (Granet 2002), see offset_cassegrain.py.
Ellipsoidal (sigma = +1) or hyperboloidal (sigma = -1) sub with foci at the main focus F and the feed phase
centre Fp, axis tilt and feed tilt satisfying the Mizugutch condition exactly
(M tan(beta/2) = tan(alpha/2)), so the feed sees a circular cone and CP squint cancels. The tilts come from
Granet's closed form (Eqs. 5-7: a 1-D root in beta for the wanted feed cone), cross-checked against the
circular-cone condition traced on the rim.

Focus control: the subreflector is translated in the plane of symmetry (dx, dz)
with the horn and main dish fixed. The aperture field for a moved sub comes from
an exact GO trace of the physically translated ellipsoid (feed -> sub, inside its
real rim -> paraboloid -> aperture plane) with ray-tube amplitudes. It does NOT
use the "virtual focus" approximation (a point source at a displaced focus): a
translated ellipsoid is astigmatic and, for the larger moves, folds the ray map
(a caustic crosses the aperture), which a point-source model misses. See
validation/GREGORIAN_VALIDATION.md."""
import math
from collections import namedtuple
import numpy as np
from .. import em
from ..em import add, sub, mul, dot, cross, unit, rotate_towards
from ..horn import feed, horn_geometry
from ..losses import diffraction_loss
from . import _og_kernels as _ogk
from .. import core
from ..nearfield import Rectenna, fresnel_map
from ..losses import stationary_point_reflection, mismatch_loss_db
from .offset import offset_design, max_clearance
from .. import surface_map
from .common import (mm, both, loss_budget, loss_items, diffraction_item, port_steps, xyz, WALL, CLEARANCE_MARGIN,
                     DEFAULT_HORN, copol_table, paraboloid_first_hit, evaluate_adapter, describe_result,
                     near_field_frame, cases_for)

THETA_E, TAPER, S_HORN = DEFAULT_HORN
THETA_E_CASS = 20.0   # offset Cassegrain default feed cone: magnification tan(psie/2)/tan(theta_e/2) ~ 2 (e ~ 3)
PSIE_MAIN = 40.0
SUB_FRAC, CLEAR_FRAC = 0.10, 0.05     # large-dish sub diameter / lower-rim clearance as fractions of D
NAP = 96          # aperture grid cells across D
MESH = 101        # feed-ray mesh points per side in (u, v)
# cap of that re-trace: a setting that lights almost no rays (a sub moved far off, a degenerate horn / geometry from
# the continuous horn search) would otherwise ask for a mesh of 15,000^2 rays and gigabytes; the 35 m designs need
# about 200
MESH_MAX = 1001
RAYS_PER_CELL = 3.0  # aperture_field's default mesh: at least this many valid rays per lit grid cell. With fewer, the ray
                     # lattice (spacing d) aliases against the grid (cell h): a spurious lobe at lambda (1/d - 1/h). At
                     # MESH = 101 on the 35 m OC dish (0.43 rays/cell) it sat at ~2.8 deg and held ~13 % of sum |A|^2 h^2;
                     # 2 rays/cell leaves 1.2 % beyond 0.74 deg, 3 gives 0.36 % (PO, po_dual: 0.33 %; 8 rays/cell: 0.32 %)
                     # (validation/GO_RAY_SAMPLING.md)
SMAX = 0.45       # initial mesh half-width in tan(theta/2) (theta ~ 48 deg); grown if valid rays reach the border
MESH_GROW, MESH_TRIES = 1.25, 6       # the mesh half-width grows by this factor, at most this many times, while valid rays reach its border
N_RIM = 72        # points of the sub rim: the main-rim cone sampled at this many azimuths from the main focus
CELL_BORDER = 0.08                    # aperture grid: a border of this fraction of n empty cells around the dish
PROBE_C = 0.1                         # half focal distance (m) of the probe geometry whose rim is rescaled to the wanted sub size
FEED_STATIONS, FEED_AZIMUTHS = 41, 24  # clearance check: stations along the horn + feed line, points around each
FEED_LINE_RUN = 0.40                  # clearance check: feed line (m) behind the horn's waveguide that must also be clear
FEED_LINE_RADIUS = 0.05               # radius (m) of that feed line
BISECT_STEPS = 60                     # clearance check: bisection steps for the ray / main-dish hit
# coarse sub-move seeds, in units of mv lambda (Adapter.seeds): the walk-free line from SEED_LINE_START in SEED_LINE_STEP
# steps (33 points: -0.6 .. 2.6), and with refine a 2-D grid along it (19 points, -0.6 .. 3.0 in SEED_GRID_STEP steps) times
# across it (2 * SEED_ACROSS_HALF + 1 points of SEED_ACROSS_STEP: +-1.2)
SEED_LINE_START, SEED_LINE_STEP, SEED_LINE_N = -0.6, 0.1, 33
SEED_GRID_STEP, SEED_GRID_N = 0.2, 19
SEED_ACROSS_STEP, SEED_ACROSS_HALF = 0.3, 4

_RIM_DIRS = {}    # (u0, psie, sigma, n) -> (n, 3) array of rim-cone directions from F (they depend only on the main dish)


def _rim_dirs(o, n=N_RIM):
    """Rim-cone directions from F as an (n, 3) array: about -u0 for the Gregorian (the sub is beyond the focus), about
    +u0 for the Cassegrain (between the focus and the dish). Cached: they depend only on the main dish."""
    key = (round(o.u0[0], 12), round(o.u0[2], 12), round(o.psie, 12), n, o.sigma)
    if key not in _RIM_DIRS:
        _RIM_DIRS[key] = np.array([rotate_towards(mul(o.u0, -o.sigma), o.psie, 2 * math.pi * k / n) for k in range(n)])
    return _RIM_DIRS[key]


_Mesh = namedtuple("_Mesh", "Qx Qy L sx sy ok geom r2 ds")     # one traced (u, v) mesh, see OffsetGregorian._trace_mesh


class OffsetGregorian:
    """sigma = +1: ellipsoid sub beyond the main focus (Gregorian); sigma = -1: the near-F branch of a hyperboloid
    between the main focus and the dish (Cassegrain), |X - Fp| - |X - F| = 2a (Granet Eq. 30).

    Attributes (SI, radians): D, f, H the main dish (aperture diameter, parent focal length, aperture-centre offset);
    F, Fp the main focus and the feed phase centre; e, c, a the sub's eccentricity, half focal distance and semi-axis;
    beta the sub axis tilt (alias g, kept for older scripts); alpha the feed tilt; psie the main rim-cone half-angle;
    theta_e / circ_err the feed cone half-angle to the sub rim and its non-circularity, both traced on the rim."""
    main_map = None     # surface_map.SurfaceMap: a main-dish deformation, applied per ray at its dish point (evaluate sets it)

    def __init__(self, D, clearance, e, g_deg, c, fp, sigma=1, psie_deg=None):
        psie_deg = PSIE_MAIN if psie_deg is None else psie_deg
        m = offset_design(D, clearance, psie_deg)
        self.m, self.fp, self.sigma = m, fp, sigma
        self.D, self.f, self.H = D, m["f"], m["H"]
        self.psi0 = m["psi0"]
        self.psie = math.radians(psie_deg)
        self.u0 = (math.sin(self.psi0), 0.0, -math.cos(self.psi0))
        self.F = (0.0, 0.0, self.f)
        self.e, self.c = e, c
        self.a = c / e
        self.beta = math.radians(g_deg)
        self.v = (-math.sin(self.beta), 0.0, -math.cos(self.beta))
        self.Fp = add(self.F, mul(self.v, 2 * c))
        self.z_ap = m["z_hi"]
        self.M = (1 + e) / (1 - e)
        self.alpha = 2 * math.atan(self.M * math.tan(self.beta / 2))
        base = mul(self.v, -1.0)
        x, _, z = base
        cs, sn = math.cos(-self.alpha), math.sin(-self.alpha)
        self.feed_axis = (x * cs + z * sn, 0.0, -x * sn + z * cs)
        self._set_rim_and_cone()
        p1 = unit(cross(self.feed_axis, (0.0, 1.0, 0.0)))
        self._p1, self._p2 = p1, cross(self.feed_axis, p1)
        self._cos_psie = math.cos(self.psie)

    @property
    def g(self):
        """The sub axis tilt beta (rad), under its old name (OffsetReflector.g is a different thing: its design dict)."""
        return self.beta

    def _set_rim_and_cone(self):
        """The sub rim (the sub points on the N_RIM rim-cone rays from F) and the feed cone it subtends at Fp: its mean
        half-angle theta_e and non-circularity circ_err (half the spread of the angles from the feed axis)."""
        W = _rim_dirs(self)
        d = np.array(sub(self.Fp, self.F))
        if self.sigma > 0:
            t = (4 * self.a ** 2 - d @ d) / (4 * self.a - 2 * (W @ d))
        else:
            t = (d @ d - 4 * self.a ** 2) / (4 * self.a + 2 * (W @ d))
        P = np.array(self.F) + W * t[:, None]
        self.rim = [tuple(r) for r in P.tolist()]
        Q = P - np.array(self.Fp)
        cosang = (Q @ np.array(self.feed_axis)) / np.sqrt((Q * Q).sum(axis=1))
        angs = np.arccos(np.clip(cosang, -1.0, 1.0))
        amax, amin = float(angs.max()), float(angs.min())
        self.theta_e = 0.5 * (amax + amin)
        self.circ_err = 0.5 * (amax - amin)

    def _smax0(self):
        """Initial half-width of the (u, v) feed mesh in tan(theta/2). The Gregorian keeps SMAX (sized for its
        26-38 deg feed cones); the Cassegrain's narrower cones (14-22 deg) start at 1.6 tan(theta_e/2) so the mesh
        puts a similar number of rays on the sub (it still grows if valid rays reach its border)."""
        return SMAX if self.sigma > 0 else max(0.05, 1.6 * math.tan(self.theta_e / 2))

    def sub_point_from_F(self, w):
        """Sub point on the ray F + t w (t > 0): |X-F| + |X-Fp| = 2a (ellipsoid) or |X-Fp| - |X-F| = 2a."""
        d = sub(self.Fp, self.F)
        if self.sigma > 0:
            t = (4 * self.a ** 2 - dot(d, d)) / (4 * self.a - 2 * dot(w, d))
        else:
            t = (dot(d, d) - 4 * self.a ** 2) / (4 * self.a + 2 * dot(w, d))
        return add(self.F, mul(w, t)), t

    @property
    def Ds_major(self):
        """Longest chord of the sub rim (computed on demand: the geometry solver builds thousands of trial
        geometries and only needs the rim cone)."""
        if not hasattr(self, "_ds_major"):
            self._ds_major = max(math.dist(P, Q) for P in self.rim for Q in self.rim)
        return self._ds_major

    @property
    def Ds_minor(self):
        ys = [P[1] for P in self.rim]
        return max(ys) - min(ys)

    def ray(self, u, v, T=(0.0, 0.0, 0.0)):
        """Trace one feed ray through the sub translated by T.

        (u, v) are stereographic feed coordinates about the feed axis, tan(theta/2) = sqrt(u^2+v^2);
        the Mizugutch geometry maps them linearly onto the aperture at T = 0 (equivalent paraboloid).
        Returns (Qx, Qy, L, sx, sy, ok): the aperture-plane hit point, the total path from the feed,
        the transverse direction of the outgoing ray (the eikonal gradient on the plane), and whether
        the ray hits both the sub (inside its rim, which moves with it) and the main dish. Returns
        None if the ray misses the surfaces entirely."""
        ax, p1, p2 = self.feed_axis, self._p1, self._p2
        r2 = u * u + v * v
        q = 1.0 / (1.0 + r2)
        dx = ((1 - r2) * ax[0] + 2 * u * p1[0] + 2 * v * p2[0]) * q
        dy = ((1 - r2) * ax[1] + 2 * u * p1[1] + 2 * v * p2[1]) * q
        dz = ((1 - r2) * ax[2] + 2 * u * p1[2] + 2 * v * p2[2]) * q
        Fp, F = self.Fp, self.F
        F1x, F1y, F1z = F[0] + T[0], F[1] + T[1], F[2] + T[2]
        F2x, F2y, F2z = Fp[0] + T[0], Fp[1] + T[1], Fp[2] + T[2]
        # ellipsoid |X-F1| + |X-F2| = 2a written about its centre C and unit axis w:
        # |X-C|^2 - e^2 ((X-C).w)^2 = b^2, solved for X = Fp + t d (the feed is inside: one root t > 0)
        wx, wy, wz = (F2x - F1x) / (2 * self.c), (F2y - F1y) / (2 * self.c), (F2z - F1z) / (2 * self.c)
        px, py, pz = Fp[0] - 0.5 * (F1x + F2x), Fp[1] - 0.5 * (F1y + F2y), Fp[2] - 0.5 * (F1z + F2z)
        pw, dw = px * wx + py * wy + pz * wz, dx * wx + dy * wy + dz * wz
        e2 = self.e * self.e
        A = 1 - e2 * dw * dw
        B = 2 * (px * dx + py * dy + pz * dz - e2 * pw * dw)
        C = px * px + py * py + pz * pz - e2 * pw * pw - (self.a ** 2 - self.c ** 2)
        sg = self.sigma
        if sg > 0:
            t = (-B + math.sqrt(max(B * B - 4 * A * C, 0.0))) / (2 * A)
        else:     # hyperboloid: the nearest crossing on the branch nearer F ((X - centre) . w < 0)
            disc = B * B - 4 * A * C
            if disc < 0 or abs(A) < 1e-15:
                return None
            sq = math.sqrt(disc)
            ts = sorted(r for r in ((-B - sq) / (2 * A), (-B + sq) / (2 * A)) if r > 1e-9 and pw + r * dw < 0)
            if not ts:
                return None
            t = ts[0]
        Xx, Xy, Xz = Fp[0] + t * dx, Fp[1] + t * dy, Fp[2] + t * dz
        ax_, ay_, az_ = Xx - F1x, Xy - F1y, Xz - F1z
        n1 = math.sqrt(ax_ * ax_ + ay_ * ay_ + az_ * az_)
        bx_, by_, bz_ = Xx - F2x, Xy - F2y, Xz - F2z
        n2 = math.sqrt(bx_ * bx_ + by_ * by_ + bz_ * bz_)
        mu = self.u0
        on_sub = -sg * (ax_ * mu[0] + ay_ * mu[1] + az_ * mu[2]) / n1 >= self._cos_psie    # rim cone about -sigma u0 from F + T
        nx, ny, nz = sg * ax_ / n1 + bx_ / n2, sg * ay_ / n1 + by_ / n2, sg * az_ / n1 + bz_ / n2
        nn = math.sqrt(nx * nx + ny * ny + nz * nz)
        nx, ny, nz = nx / nn, ny / nn, nz / nn
        kk = 2 * (dx * nx + dy * ny + dz * nz)
        rx, ry, rz = dx - kk * nx, dy - kk * ny, dz - kk * nz
        # first crossing with the paraboloid x^2 + y^2 = 4 f z
        f4 = 4 * self.f
        A = rx * rx + ry * ry
        B = 2 * (Xx * rx + Xy * ry) - f4 * rz
        C = Xx * Xx + Xy * Xy - f4 * Xz
        disc = B * B - 4 * A * C
        if disc < 0 or A < 1e-12:
            return None
        sq = math.sqrt(disc)
        s = (-B - sq) / (2 * A)
        if s <= 1e-6:
            s = (-B + sq) / (2 * A)
        Px, Py, Pz = Xx + s * rx, Xy + s * ry, Xz + s * rz
        on_main = (Px - self.H) ** 2 + Py * Py <= (self.D / 2) ** 2
        mx, my = -Px / (2 * self.f), -Py / (2 * self.f)
        mn = math.sqrt(mx * mx + my * my + 1.0)
        mx, my, mz = mx / mn, my / mn, 1.0 / mn
        kk = 2 * (rx * mx + ry * my + rz * mz)
        sx, sy, sz = rx - kk * mx, ry - kk * my, rz - kk * mz
        if sz <= 1e-6:
            return None
        s2 = (self.z_ap - Pz) / sz
        return (Px + s2 * sx, Py + s2 * sy, t + s + s2, sx, sy, on_sub and on_main)


    def _trace_mesh(self, T1, T2, smax, nmesh, sub_path=None):
        """Trace the nmesh x nmesh (u, v) feed mesh of half-width smax through the sub whose foci are F + T1 and
        Fp + T2 (the same equations as ray(), vectorised). sub_path(X, cos_inc) -> extra path (m) per ray for a sub
        surface error (X: sub hit points (..., 3), cos_inc: cosine of the incidence angle; a normal displacement
        delta adds 2 delta cos_inc); self.main_map adds 2 delta cos(psi/2) at each ray's main-dish point.
        Returns a _Mesh: aperture-plane hit (Qx, Qy), path L, outgoing transverse direction (sx, sy), ok (ray hits
        the sub inside its rim and the main dish), geom (the trace itself is defined), r2 = u^2 + v^2 and the step ds."""
        Fp, F = self.Fp, self.F
        F1 = (F[0] + T1[0], F[1] + T1[1], F[2] + T1[2])
        F2 = (Fp[0] + T2[0], Fp[1] + T2[1], Fp[2] + T2[2])
        w = tuple((F2[i] - F1[i]) / (2 * self.c) for i in range(3))
        p = tuple(Fp[i] - 0.5 * (F1[i] + F2[i]) for i in range(3))
        pw = sum(p[i] * w[i] for i in range(3))
        pp = sum(p[i] * p[i] for i in range(3))
        e2 = self.e * self.e
        b2 = self.a ** 2 - self.c ** 2
        mu = self.u0
        sg = self.sigma
        ax, p1, p2 = self.feed_axis, self._p1, self._p2
        ds = 2 * smax / (nmesh - 1)
        us = -smax + ds * np.arange(nmesh)
        U, V = np.meshgrid(us, us, indexing="ij")
        r2 = U * U + V * V
        q = 1.0 / (1.0 + r2)
        d = [((1 - r2) * ax[i] + 2 * U * p1[i] + 2 * V * p2[i]) * q for i in range(3)]
        # sub: first crossing of the feed ray Fp + t d with the quadric |X-C|^2 - e^2 ((X-C).w)^2 = b^2
        dw = d[0] * w[0] + d[1] * w[1] + d[2] * w[2]
        A = 1 - e2 * dw * dw
        B = 2 * (p[0] * d[0] + p[1] * d[1] + p[2] * d[2] - e2 * pw * dw)
        C = pp - e2 * pw * pw - b2
        if sg > 0:
            t = (-B + np.sqrt(np.maximum(B * B - 4 * A * C, 0.0))) / (2 * A)
            hit = True
        else:     # hyperboloid: nearest crossing on the branch nearer F
            disc0 = B * B - 4 * A * C
            sq0 = np.sqrt(np.maximum(disc0, 0.0))
            with np.errstate(invalid="ignore", divide="ignore"):
                Ad0 = np.where(np.abs(A) < 1e-15, 1e-15, A)
                rt1, rt2 = (-B - sq0) / (2 * Ad0), (-B + sq0) / (2 * Ad0)
            ok1 = (rt1 > 1e-9) & (pw + rt1 * dw < 0) & (disc0 >= 0)
            ok2 = (rt2 > 1e-9) & (pw + rt2 * dw < 0) & (disc0 >= 0)
            big = 1e300
            t = np.minimum(np.where(ok1, rt1, big), np.where(ok2, rt2, big))
            hit = ok1 | ok2
            t = np.where(hit, t, 1.0)
        X = [Fp[i] + t * d[i] for i in range(3)]
        a_ = [X[i] - F1[i] for i in range(3)]
        b_ = [X[i] - F2[i] for i in range(3)]
        n1 = np.sqrt(a_[0] ** 2 + a_[1] ** 2 + a_[2] ** 2)
        n2 = np.sqrt(b_[0] ** 2 + b_[1] ** 2 + b_[2] ** 2)
        on_sub = (-sg * (a_[0] * mu[0] + a_[1] * mu[1] + a_[2] * mu[2]) / n1 >= self._cos_psie) & hit
        # reflect at the sub, then at the parent paraboloid, then on to the aperture plane
        nv = [sg * a_[i] / n1 + b_[i] / n2 for i in range(3)]
        nn = np.sqrt(nv[0] ** 2 + nv[1] ** 2 + nv[2] ** 2)
        nv = [c / nn for c in nv]
        kk = 2 * (d[0] * nv[0] + d[1] * nv[1] + d[2] * nv[2])
        kk_sub = kk
        r = [d[i] - kk * nv[i] for i in range(3)]
        s, geom = paraboloid_first_hit(X, r, self.f)
        with np.errstate(invalid="ignore", divide="ignore"):
            P = [X[i] + s * r[i] for i in range(3)]
            on_main = (P[0] - self.H) ** 2 + P[1] ** 2 <= (self.D / 2) ** 2
            mx, my = -P[0] / (2 * self.f), -P[1] / (2 * self.f)
            mn = np.sqrt(mx * mx + my * my + 1.0)
            mx, my, mz = mx / mn, my / mn, 1.0 / mn
            kk = 2 * (r[0] * mx + r[1] * my + r[2] * mz)
            sx, sy, sz = r[0] - kk * mx, r[1] - kk * my, r[2] - kk * mz
            geom &= sz > 1e-6
            s2 = (self.z_ap - P[2]) / np.where(geom, sz, 1.0)
        Qx, Qy, L = P[0] + s2 * sx, P[1] + s2 * sy, t + s + s2
        if sub_path is not None:
            L = L + sub_path(np.stack(X, axis=-1), np.abs(0.5 * kk_sub))
        if self.main_map is not None:
            with np.errstate(invalid="ignore"):
                L = L + self.main_map.path(np.stack(P, axis=-1))
        return _Mesh(Qx, Qy, L, sx, sy, geom & on_sub & on_main, geom, r2, ds)

    def _tube_amplitudes(self, m, nmesh):
        """Ray-tube amplitudes of a traced mesh: A dA = sqrt(U dOmega dA), U the feed co-pol power per steradian per
        watt, dOmega = 4 du dv / (1 + r^2)^2 and dA / (du dv) = |d(Qx, Qy)/d(u, v)| from central differences (one-sided
        at the mesh edge; all four neighbours must be traced). Returns (Qx, Qy, L, sx, sy, amp) of the valid rays
        and du*dv."""
        idx = np.arange(nmesh)
        i0, i1 = np.maximum(idx - 1, 0), np.minimum(idx + 1, nmesh - 1)
        di = (i1 - i0) * m.ds
        xu = (m.Qx[i1, :] - m.Qx[i0, :]) / di[:, None]
        yu = (m.Qy[i1, :] - m.Qy[i0, :]) / di[:, None]
        xv = (m.Qx[:, i1] - m.Qx[:, i0]) / di[None, :]
        yv = (m.Qy[:, i1] - m.Qy[:, i0]) / di[None, :]
        nb = m.geom[i1, :] & m.geom[i0, :] & m.geom[:, i1] & m.geom[:, i0]
        keep = m.ok & nb
        th_deg = np.degrees(2 * np.arctan(np.sqrt(m.r2)))
        th_tab, table = copol_table(self.fp)
        cp = np.interp(th_deg, th_tab, table, right=0.0)
        amp = np.sqrt(cp / (2 * math.pi) * 4 / (1 + m.r2) ** 2 * np.abs(xu * yv - xv * yu))
        return (m.Qx[keep], m.Qy[keep], m.L[keep], m.sx[keep], m.sy[keep], amp[keep]), m.ds * m.ds

    def _amp_prefactor(self, smax, nmesh):
        """The feed factor cp / (2 pi) * 4 / (1 + r^2)^2 of _tube_amplitudes on the (smax, nmesh) mesh. It depends on
        the mesh and the feed pattern only, not on the sub move, so it is cached on the geometry (a few meshes)."""
        cache = self.__dict__.setdefault("_pref_cache", {})
        key = (smax, nmesh, id(self.fp))
        hit = cache.get(key)
        if hit is None:
            ds = 2 * smax / (nmesh - 1)
            us = -smax + ds * np.arange(nmesh)
            U, V = np.meshgrid(us, us, indexing="ij")
            r2 = U * U + V * V
            th_deg = np.degrees(2 * np.arctan(np.sqrt(r2)))
            th_tab, table = copol_table(self.fp)
            cp = np.interp(th_deg, th_tab, table, right=0.0)
            hit = (cp / (2 * math.pi) * 4 / (1 + r2) ** 2, self.fp)
            if len(cache) >= 128:
                cache.clear()
            cache[key] = hit
        return hit[0]

    def _ray_arrays(self, T, nmesh, sub_path=None):
        """The valid rays of the (u, v) mesh with their ray-tube amplitudes (numpy). The mesh grows until no valid ray
        lies on its border. T: the sub translation (dx, dy, dz), or 6 numbers when each focus moves on its own (a tilted
        sub); see _trace_mesh for sub_path and main_map. Returns (Qx, Qy, L, sx, sy, amp) arrays and du*dv."""
        T1, T2 = (T[:3], T[3:]) if len(T) == 6 else (T, T)
        smax = self._smax0()
        if _ogk.HAVE_NUMBA:      # the compiled trace: same arithmetic, bit for bit (beamdesign/geometries/_og_kernels.py)
            want = sub_path is not None or self.main_map is not None
            for _ in range(MESH_TRIES):
                Qx, Qy, L, sx, sy, ok, geom, X, P, kk_sub, ds = _ogk.trace_rays(self, T1, T2, smax, nmesh, want)
                if not (ok[0, :].any() or ok[-1, :].any() or ok[:, 0].any() or ok[:, -1].any()):
                    break
                smax *= MESH_GROW
            if sub_path is not None:
                L = L + sub_path(X, np.abs(0.5 * kk_sub))
            if self.main_map is not None:
                with np.errstate(invalid="ignore"):
                    L = L + self.main_map.path(P)
            return _ogk.tubes(Qx, Qy, L, sx, sy, ok, geom, ds, self._amp_prefactor(smax, nmesh)), ds * ds
        for _ in range(MESH_TRIES):
            mesh = self._trace_mesh(T1, T2, smax, nmesh, sub_path)
            ok = mesh.ok
            if not (ok[0, :].any() or ok[-1, :].any() or ok[:, 0].any() or ok[:, -1].any()):
                break
            smax *= MESH_GROW
        return self._tube_amplitudes(mesh, nmesh)

    def aperture_integral(self, T=(0.0, 0.0, 0.0)):
        """Integral of the aperture field over the aperture plane (for the aperture efficiency).
        A finer mesh than the field maps: the rim-edge quadrature then converges to < 0.05%."""
        k = em.cfg.k
        (_, _, L, _, _, amp), w = self._ray_arrays(T, 2 * MESH - 1)
        return complex(w * (amp * np.exp(-1j * k * L)).sum())

    def aperture_field(self, T=(0.0, 0.0, 0.0), n=NAP, nmesh=None, sub_path=None):
        """GO aperture field (sqrt(W/m^2) per W at the horn) on a regular grid in the aperture plane,
        for the sub translated by T. Ray tubes are deposited cloud-in-cell on the 4 nearest cells, each
        with the eikonal phase step to that cell centre; overlapping sheets of a folded ray map add
        coherently. A[i][j] h^2 is the integral of the field over cell (i, j), so A is a quadrature
        representation for the radiation (Fresnel) integral, not a pointwise sample: sum |A|^2 h^2 is
        not the aperture power when rays are sparser than cells (use _ray_arrays for that).
        nmesh None (default): start at MESH and refine until there are >= RAYS_PER_CELL valid rays per dish cell
        (pi/4 n^2 cells), so the ray lattice does not alias against the grid; an explicit nmesh is used as given.
        Returns xs, ys, A, h (A[i][j] at xs[i], ys[j]; trimmed to the lit cells)."""
        k = em.cfg.k
        (qx, qy, L, sx, sy, amp), w = self._ray_arrays(T, nmesh or MESH, sub_path)
        if nmesh is None:
            need = RAYS_PER_CELL * math.pi / 4 * n * n
            if len(qx) < need:     # rays scale as nmesh^2; one re-trace with a 5 % margin
                nm = min(int(math.ceil(MESH * math.sqrt(1.05 * need / max(len(qx), 1)))) | 1, MESH_MAX)
                (qx, qy, L, sx, sy, amp), w = self._ray_arrays(T, nm, sub_path)
        h = self.D / n
        m = int(math.ceil(CELL_BORDER * n))
        x0, y0 = self.H - self.D / 2 - m * h, -self.D / 2 - m * h
        N = n + 2 * m
        xs = x0 + (np.arange(N) + 0.5) * h
        ys = y0 + (np.arange(N) + 0.5) * h
        if _ogk.HAVE_NUMBA:      # the same deposit compiled (bit for bit); only the complex exp stays in numpy
            idx, fw, Lc = _ogk.cic_prepare(qx, qy, L, sx, sy, amp, x0, y0, h, w / (h * h), xs, ys, N)
            ph = np.exp(-1j * k * Lc)
            Are, Aim = _ogk.cic_sum(idx, fw, ph.real, ph.imag, N * N)
            A = np.empty((N, N), dtype=complex)
            A.real, A.imag = Are.reshape(N, N), Aim.reshape(N, N)
            return _trim_lit(xs, ys, A, h)
        fx, fy = (qx - x0) / h - 0.5, (qy - y0) / h - 0.5
        ci, cj = np.floor(fx).astype(int), np.floor(fy).astype(int)
        inside = (ci >= 0) & (ci < N - 1) & (cj >= 0) & (cj < N - 1)
        qx, qy, L, sx, sy, amp, fx, fy, ci, cj = (v[inside] for v in (qx, qy, L, sx, sy, amp, fx, fy, ci, cj))
        al, be = fx - ci, fy - cj
        wa = (w / (h * h)) * amp
        # cloud-in-cell deposit: the four corners' contributions in the order np.add.at would add them (corner by
        # corner, ray by ray), summed by one bincount per real/imaginary part (the same sequential sums, ~5x faster)
        idx, val = [], []
        for di, dj, f in ((0, 0, (1 - al) * (1 - be)), (1, 0, al * (1 - be)), (0, 1, (1 - al) * be), (1, 1, al * be)):
            Lc = L + sx * (xs[ci + di] - qx) + sy * (ys[cj + dj] - qy)
            idx.append((ci + di) * N + (cj + dj))
            val.append(f * wa * np.exp(-1j * k * Lc))
        idx, val = np.concatenate(idx), np.concatenate(val)
        A = np.empty((N, N), dtype=complex)
        A.real = np.bincount(idx, val.real, N * N).reshape(N, N)
        A.imag = np.bincount(idx, val.imag, N * N).reshape(N, N)
        return _trim_lit(xs, ys, A, h)


def _trim_lit(xs, ys, A, h):
    """aperture_field's return value: the grid trimmed to the lit cells (A != 0)."""
    lit = A != 0
    rows, cols = np.where(lit.any(axis=1))[0], np.where(lit.any(axis=0))[0]
    if not len(rows):
        return [float(xs[0])], [float(ys[0])], [[0j]], h
    i0, i1, j0, j1 = rows[0], rows[-1] + 1, cols[0], cols[-1] + 1
    return xs[i0:i1], ys[j0:j1], A[i0:i1, j0:j1], h


_SOLVE_CACHE = {}     # (clearance / D, feed cone, sigma, psie) -> (e, beta deg) or None: the Mizugutch solution is scale invariant


def mizugutch_solve(D, clearance, theta_e, sigma=1, psie_deg=None):
    """(e, beta_deg) for a feed half-angle theta_e (deg) on the main dish (D, clearance, main-rim cone psie_deg,
    default PSIE_MAIN), from Granet's closed form (Eqs. 1-2, 5-7: the main dish has aperture centre h = H and
    focal length F = f, and beta is the 1-D root of theta_e(beta)). None if no physical sub exists."""
    from .. import granet
    m = offset_design(D, clearance, PSIE_MAIN if psie_deg is None else psie_deg)
    beta = granet.solve_beta(sigma, D, m["f"], m["H"], theta_e)
    if beta is None:
        return None
    e, _ = granet.mizugutch(sigma, beta, granet.main_angles(D, m["f"], m["H"])[0])
    return e, beta


def _circular_tilt(D, clearance, e, fp, lo=3.0, hi=70.0, sigma=1):
    """Axis tilt beta (deg) that makes the feed cone circular for eccentricity e (the numerical Mizugutch search
    that mizugutch_solve replaced; kept as an independent check, see tests and validation/granet_benchmark.py)."""
    memo = {}

    def err(g):
        if g not in memo:
            memo[g] = OffsetGregorian(D, clearance, e, g, PROBE_C, fp, sigma).circ_err
        return memo[g]
    grid = [lo + (hi - lo) * i / 40 for i in range(41)]
    vals = [err(g) for g in grid]
    i = min(range(len(grid)), key=lambda k: vals[k])
    a, b = grid[max(0, i - 1)], grid[min(len(grid) - 1, i + 1)]
    gr = (math.sqrt(5) - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a)
    for _ in range(40):
        if err(c) < err(d):
            b = d
        else:
            a = c
        c, d = b - gr * (b - a), a + gr * (b - a)
    return 0.5 * (a + b)


def geometry_trials(D, sigma=1, searched=True):
    """[(lower-rim clearance, sub rim chord, main-rim cone deg)] tried in order by make().

    Gregorian: sub size and lower-rim clearance fixed in wavelengths for small dishes (0.31 m / 0.15 m at
    5.79 GHz), scaling with D for large ones (sub 10% of D, cf. the GBT's 8 m sub on 100 m; clearance 5% of D) so
    the horn and feed line fit beside the ray bundles; in a horn search (searched) larger clearances and subs
    follow, for when the horn or feed line blocks the ray bundles (typical of 1.2-6 m dishes, where the ~2.5 lambda
    horn is large next to a 6 lambda sub and a 2.9 lambda clearance). Cassegrain: cassegrain_trials()."""
    if sigma < 0:
        return cassegrain_trials(D)
    lam = em.cfg.lam
    cmax = 0.6 * max_clearance(D, PSIE_MAIN)
    clearance0 = min(max(2.9 * lam, CLEAR_FRAC * D), cmax)
    Ds0 = max(6.0 * lam, SUB_FRAC * D)
    trials = [(clearance0, Ds0, PSIE_MAIN)]
    if searched:
        trials += [(min(max(cf * D, clearance0), cmax), max(sf * D, Ds0), PSIE_MAIN)
                   for cf, sf in ((0.10, 0.15), (0.10, 0.20), (0.15, 0.15), (0.15, 0.20), (0.15, 0.25), (0.20, 0.25))]
    return trials


def _build_trial(D, trial, theta_e, sigma, fp):
    """The geometry of one geometry trial (clearance, sub rim chord, main-rim cone deg; see geometry_trials) for the feed
    cone theta_e (deg): the Mizugutch solution (cached, it is scale invariant), then the sub scaled to the wanted rim
    chord. Raises RuntimeError if no physical sub exists or the traced rim does not give back the feed cone, circular
    (the independent check of the closed form). Shared by make and geometry_variants."""
    clearance, Ds, psie = trial
    kind = "Gregorian" if sigma > 0 else "Cassegrain"
    key = (round(clearance / D, 10), round(theta_e, 9), sigma, psie)
    if key not in _SOLVE_CACHE:
        _SOLVE_CACHE[key] = mizugutch_solve(D, clearance, theta_e, sigma, psie)
    if _SOLVE_CACHE[key] is None:
        raise RuntimeError("no Mizugutch offset %s with a %.1f deg feed cone for D = %.2f m" % (kind, theta_e, D))
    e, beta = _SOLVE_CACHE[key]
    probe = OffsetGregorian(D, clearance, e, beta, PROBE_C, fp, sigma, psie)
    geo = OffsetGregorian(D, clearance, e, beta, PROBE_C * Ds / probe.Ds_major, fp, sigma, psie)
    if abs(math.degrees(geo.theta_e) - theta_e) > 0.01 or math.degrees(geo.circ_err) > 0.01:
        raise RuntimeError("no Mizugutch offset %s with a %.1f deg feed cone for D = %.2f m" % (kind, theta_e, D))
    return geo


def make(spec, D, choice=None, sigma=1):
    """choice = (theta0, taper_dB, S[, k]): the horn; theta0 is the feed cone to the sub rim (the Mizugutch solve
    makes the cone circular at this angle). With a choice (horn search) a geometry whose horn or feed line
    blocks the ray bundles is rejected. Without k the first geometry trial (geometry_trials) that solves and is
    clear is used; with k exactly trial k (the horn search's stage 2 compares the clear trials, see
    geometry_variants). sigma = -1 builds the offset Cassegrain."""
    theta_e, taper, S = tuple(choice)[:3] if choice else ((THETA_E, TAPER, S_HORN) if sigma > 0 else (THETA_E_CASS, TAPER, S_HORN))
    k_forced = choice[3] if choice and len(choice) > 3 and choice[3] is not None else None
    fp = feed(theta_e, taper, S)

    # The default sizes (wavelength-fixed for small dishes, scaling with D for large ones) are tried first; if the
    # horn or feed line then blocks the ray bundles (typical of 1.2-6 m dishes, where the ~2.5 lambda horn is large
    # next to a 6 lambda sub and a 2.9 lambda clearance), the clearance and sub grow in steps of D until it fits.
    # Designs that fitted before are unchanged.
    trials = geometry_trials(D, sigma, bool(choice))
    if k_forced is not None:
        k_forced = int(k_forced)
        if not 0 <= k_forced < len(trials):
            raise RuntimeError("geometry trial %d does not exist for D = %.2f m" % (k_forced, D))
        trials = [trials[k_forced]]
    geo, err = None, None
    for trial in trials:
        try:
            g = _build_trial(D, trial, theta_e, sigma, fp)
        except RuntimeError as exc:          # no Mizugutch solution at this size: try the next one
            err = exc
            continue
        # the offset Cassegrain's sub sits in the main-rim cone, so blockage is checked for every geometry
        if (choice or sigma < 0) and clearance_issues(g, fp):
            continue
        lim = limit_violations(spec, g)
        if lim:
            err = RuntimeError("outside the design limits: %s" % "; ".join(lim))
            continue
        geo = g
        break
    if geo is None:
        if err is not None and len(trials) == 1:
            raise err
        raise RuntimeError("horn %.0f deg / %.0f dB / S %.2f: no %sgeometry without blockage of the ray bundles%s"
                           % (theta_e, taper, S, "" if sigma > 0 else "offset Cassegrain ",
                              (" (%s)" % err) if err is not None else ""))
    clearance, Ds, psie = trial
    return geo, fp, dict(theta0=theta_e, taper=taper, S=S, clearance=clearance, Ds=Ds, psie=psie)


def limit_violations(spec, geo):
    """Granet parameters outside the spec's design limits (max_length_m, max_height_m, min_feed_clearance_m,
    min_sub_clearance_m), as readable strings; [] if none are set or all hold."""
    lims = [(k, getattr(spec, k, None)) for k in ("max_length_m", "max_height_m", "min_feed_clearance_m", "min_sub_clearance_m")]
    if all(v is None for _, v in lims):
        return []
    try:
        g = granet_parameters(geo)
    except ValueError as exc:
        return [str(exc)]
    out = []
    for (k, v), (gk, name, sign) in zip(lims, (("Lt", "length Lt", 1), ("Ht", "height Ht", 1),
                                              ("df_mr", "feed clearance d_f-mr", -1), ("dsr_mr", "sub clearance d_sr-mr", -1))):
        if v is not None and sign * (g[gk] - v) > 1e-9:
            out.append("%s %.3f m %s %.3f m" % (name, g[gk], ">" if sign > 0 else "<", v))
    return out


def geometry_variants(spec, D, horn, sigma=1, limit=6):
    """Indices k of the geometry trials (other than make()'s default, the first clear one) that solve and are
    clear for this horn (theta0, taper, S): stage 2 of the horn search evaluates them, so the clearance / sub size
    is chosen on coverage and power rather than by trial order. For the Cassegrain only the first clear trial of
    each (sub size, main-rim cone) pair is kept. At most `limit`."""
    theta_e, taper, S = horn
    try:
        fp = feed(theta_e, taper, S)
    except ValueError:
        return []
    trials = geometry_trials(D, sigma, True)
    clear, groups = [], set()
    for k, trial in enumerate(trials):
        clearance, Ds, psie = trial
        grp = (round(Ds / D, 6), psie) if sigma < 0 else (round(clearance, 9), round(Ds, 9))    # Gregorian: drop repeats
        if grp in groups:
            continue
        try:
            geo = _build_trial(D, trial, theta_e, sigma, fp)
        except RuntimeError:
            continue
        if clearance_issues(geo, fp) or limit_violations(spec, geo):
            continue
        groups.add(grp)
        clear.append(k)
    return clear[1:1 + limit]


# Offset Cassegrain sizing. The sub sits in the main-rim cone between the focus and the dish, so it clears the
# outgoing beam only if its upper edge stays below the dish's lower edge (Granet's d_sr-mr > 0): that needs a large
# offset (Granet's examples: clearance 0.29-0.39 D) and a narrower main-rim cone than the Gregorian's 40 deg (his:
# 23-27 deg). Trials run from the largest sub (least diffraction) and smallest clearance; the first geometry with
# a Mizugutch solution and no blockage is used.
PSIE_CASS = (30.0, 25.0)
CASS_SUB_FRACS = (0.20, 0.15, 0.10)
CASS_CLEAR_FRACS = (0.20, 0.25, 0.30, 0.35, 0.40, 0.45)
CASS_MIN_SUB_LAMBDA = 4.0


def cassegrain_trials(D):
    lam = em.cfg.lam
    out = []
    for sf in CASS_SUB_FRACS:
        for psie in PSIE_CASS:
            cmax = 0.9 * max_clearance(D, psie)
            for cf in CASS_CLEAR_FRACS:
                t = (min(cf * D, cmax), max(CASS_MIN_SUB_LAMBDA * lam, sf * D), psie)
                if t not in out:
                    out.append(t)
    return out


def sub_move_axis(o, R=10.0):
    """Unit sub-move direction (dx, 0, dz) that spreads the spot without walking it.

    In an offset dish a focus move in a general direction steers the beam as well as defocusing it
    (the move adds a phase that is linear across the offset aperture). This finds the move angle that
    keeps the power centroid of a +-1 m cut (scaled with D) through the spot at range R in place, by
    bisection on the angle, for a 1.5 lambda move with the exact aperture field. Of the two opposite
    roots it keeps the one whose positive moves widen the spot. It only seeds the coarse search;
    the final settings are optimised in (dx, dz) directly."""
    t0 = 1.5 * em.cfg.lam
    half = max(o.D / 0.85, 2.5 * R * em.cfg.lam / o.D)        # the cut spans the spot at this range
    xg = [(i - 20) * half / 20 for i in range(41)]
    X = [o.H + x for x in xg]

    def cut(T):
        v = [r[0] for r in fresnel_map(*o.aperture_field(T), R, X, [0.0])]
        sw = sum(v)
        c = sum(x * w for x, w in zip(xg, v)) / sw
        return c, math.sqrt(sum((x - c) ** 2 * w for x, w in zip(xg, v)) / sw)

    def move(g):
        return (t0 * math.cos(g), 0.0, t0 * math.sin(g))
    c0 = cut((0.0, 0.0, 0.0))[0]

    def walk(g):
        return cut(move(g))[0] - c0
    step = math.radians(30.0)
    grid = [-math.pi + step * i for i in range(12)]
    vals = [walk(g) for g in grid]
    roots = []
    for i in range(12):
        lo, hi, flo, fhi = grid[i], grid[i] + step, vals[i], vals[(i + 1) % 12]
        if (flo > 0) == (fhi > 0):
            continue
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            fm = walk(mid)
            if (fm > 0) == (flo > 0):
                lo, flo = mid, fm
            else:
                hi = mid
        roots.append(0.5 * (lo + hi))
    if not roots:
        raise RuntimeError("no walk-free subreflector move direction found")
    g = max(roots, key=lambda r: cut(move(r))[1])
    return (math.cos(g), 0.0, math.sin(g))


class Adapter(core.Adapter):
    """The offset Gregorian / Cassegrain for the shared evaluation loop (core.evaluate, REFACTOR_PLAN §2a).

    A setting s = (dx, dz) (m) is a subreflector translation T = (dx, 0, dz) in the plane of symmetry; its aperture
    field is traced exactly (OffsetGregorian.aperture_field). The coarse settings are a line along the walk-free move
    axis (-0.6 to 2.6 mv lambda in 0.1 mv lambda steps; dish sizing), or with refine a 2-D grid about it (-0.6 to
    3.0 mv lambda along, +-1.2 mv lambda across) plus that line, after which core.pattern_search walks each range down
    to 0.02 lambda (1 mm at 5.79 GHz). A fixed-focus design has the single setting (0, 0) and no search.

    The setting stays (dx, dz), not the walk-free (along, across): the golden rows carry sub_dx_mm / sub_dz_mm and the
    core pattern search steps in dx, dz (REFACTOR_STATUS interface notes). search.py (settings_search refine /
    dense) works in the walk-free frame instead: search_axes, u_to_setting, setting_to_u."""
    row_order = ("settings", "extras", "metrics")    # today's OG/OC column order (writer.py prints in row-key order)

    def __init__(self, spec, geo, fp, info, distances=None, refine=None, keep_profiles=False):
        lam = em.cfg.lam
        self.spec, self.geo, self.fp, self.D = spec, geo, fp, geo.D
        self.rect = Rectenna.from_spec(spec)
        self.cases = cases_for(spec, distances)
        # a main-dish surface map in the spec is set on geo and enters every field and the efficiency
        geo.main_map = surface_map.from_spec(spec, geo)

        # loss budget: sub diffraction (Milligan Table 8-4, or physical optics for the final design), surface (Ruze),
        # feed mismatch (Eq. 8-30) and horn ohmic (no sub bracket allowance: it was an unjustified 0.05 dB, removed Nov 2026)
        feff = 1 / (4 * math.tan(math.radians(info["theta0"]) / 2))
        greg = geo.sigma > 0
        dl = diffraction_loss(info["Ds"], feff, info["taper"], "Gregorian (ellipsoid)" if greg else "cassegrain")
        fd_parent = geo.f / (2 * (geo.H + geo.D / 2))
        diff = diffraction_item(dl, feff)
        if spec.sub_diffraction == "po" and keep_profiles:
            # shortcut: the horn search ranks candidates with the table value; only the final design gets the PO value
            from ..po_dual import sub_diffraction_db
            L, ego, epo = sub_diffraction_db(geo, fp)
            dl = dict(dl, loss_db=L)
            diff = ("sub diffraction", L, "physical optics: %.4f of the feed power on the main dish vs %.4f by GO "
                    "(po_dual.sub_diffraction_db)" % (epo, ego))
        # Eq. 8-30: the ellipsoid's vertices are never in the used section; the hyperboloid's near vertex can be
        mis = (0.0, "Eq. 8-30: the ellipsoid's vertices lie outside the used offset section, so no stationary point "
                    "faces the feed") if greg else cassegrain_vertex_mismatch(geo, fp)[1:]
        items = loss_items(spec, fd_parent, mis, diff, geo.e, "ellipsoid sub" if greg else "hyperboloid sub")
        if geo.main_map is not None:
            items[1] = items[1][:2] + (items[1][2] + "; random (small-scale) part only: the deterministic map (%s) is applied "
                                       "explicitly in the aperture field" % geo.main_map.label,)
        self.budget = loss_budget(items)
        self.lossf = 10 ** (-self.budget["total_db"] / 10)
        # eta through the one path (Field.efficiency) on a field traced with the finer ray mesh that
        # OffsetGregorian.aperture_integral uses (2 MESH - 1: the rim-edge quadrature converges to < 0.05 %)
        f0 = core.PlanarField(geo.aperture_field(nmesh=2 * MESH - 1), geo.H)
        self.eta = f0.efficiency(math.pi * (geo.D / 2) ** 2) * self.lossf

        self.fixed = spec.fixed_focus
        rng = [c.R for c in self.cases]
        # calibrate the walk-free move axis at the design's own (geometric-mean) range: a residual beam tilt walks the
        # spot by tilt x R, so an axis found at 10 m can still walk the spot metres away at 160 m
        self.ua = (1.0, 0.0, 0.0) if self.fixed else sub_move_axis(geo, R=math.sqrt(min(rng) * max(rng)))
        self.refine = (keep_profiles if refine is None else refine) and not self.fixed
        # Search-range heuristic: larger (D >~ 1.2 m) designs get proportionally larger sub moves. (The defocus a move
        # produces depends on the magnification and the needed defocus on D^2/(lambda R), not on the sub size as such;
        # the heuristic covers the Phase 1-3 designs. The walk-free axis is exact only at its calibration range; the
        # final design's 2-D refinement corrects the residual walk at the other ranges.)
        self.mv = max(1.0, info["Ds"] / (6.0 * lam))
        # bounds for search.py only (core.evaluate ignores them): a box enclosing every coarse seed (|T| <= 3.23 mv
        # lambda) with margin for the pattern search
        mv_lam = self.mv * lam
        r = 4.0 * mv_lam
        self.axes = [("dx", "sub_dx_mm", -r, r), ("dz", "sub_dz_mm", -r, r)]
        # search frame for search.py (refine / dense; REFACTOR_STATUS T6b): u = (along, across) the walk-free axis ua,
        # over the box of the 2-D seed grid (along -0.6..3.0, across +-1.2 mv lambda). At 15-17 km the best move is
        # 130-400 mm along -ua (over-focusing, designs/slant_scan/dense.json) in a valley only a few cm wide along
        # the axis, which a scan in (dx, dz) at 70 mm spacing steps over (86 kW instead of 59 kW at 15 km 0 deg).
        # dense_n gives <= 5 mm along (validation/slant_dense_scan.py's line step, which resolves the valley; for the
        # 35 m OC at 5.8 GHz, mv lambda = 0.875 m, n = 632); never fewer than the generic 101. A fixed-focus design has a
        # zero-width frame, so refine / dense never move its sub.
        span = 0.0 if self.fixed else mv_lam
        self.search_axes = [("along", -0.6 * span, 3.0 * span), ("across", -1.2 * span, 1.2 * span)]
        self.dense_n = max(101, int(math.ceil(3.6 * mv_lam / 0.005)) + 1)
        self.summary = dict(diff=dl["loss_db"], sub_axis_deg=math.degrees(math.atan2(self.ua[2], self.ua[0])),
                            diffraction=dl)

    def seeds(self, cases, refine):
        """Coarse settings in today's order: the walk-free line, or (refine) the 2-D grid then the line, so the final
        design never starts below the setting that sized it. Duplicates are dropped keeping the first."""
        if self.fixed:
            return [(0.0, 0.0)]
        lam, mv, ua, key = em.cfg.lam, self.mv, self.ua, core._round5
        line = [key((t * ua[0], t * ua[2])) for t in [mv * lam * (SEED_LINE_START + SEED_LINE_STEP * i) for i in range(SEED_LINE_N)]]
        if not refine:
            return line
        pu = (-ua[2], 0.0, ua[0])                     # across the walk-free axis, in the plane of symmetry
        grid = [key((t * ua[0] + p * pu[0], t * ua[2] + p * pu[2]))
                for t in [mv * lam * (SEED_LINE_START + SEED_GRID_STEP * i) for i in range(SEED_GRID_N)]
                for p in [mv * lam * SEED_ACROSS_STEP * j for j in range(-SEED_ACROSS_HALF, SEED_ACROSS_HALF + 1)]]
        return list(dict.fromkeys(grid + line))

    def steps(self):
        """Pattern-search steps (m): 0.1 and 0.04 mv lambda, then 0.02 lambda. None for a fixed-focus design."""
        lam = em.cfg.lam
        return () if self.fixed else (0.1 * self.mv * lam, 0.04 * self.mv * lam, 0.02 * lam)

    def field(self, s, n=None):
        """PlanarField of the sub moved by T = (dx, 0, dz), aimed at the aperture centre (H, 0); n overrides the
        grid size. The upsampler re-traces on a finer grid for ground-reflection image points."""
        T, geo = (s[0], 0.0, s[1]), self.geo
        f = geo.aperture_field(T) if n is None else geo.aperture_field(T, n=n)
        return core.PlanarField(f, geo.H, 0.0, lambda fct: geo.aperture_field(T, n=NAP * fct), self.rect, geo.D)

    def centre(self, case):
        return (self.geo.H, 0.0)

    def extras(self, case, s, field, ev):
        # geometry only (no field trace): does the moved sub stay clear of the feed and main-dish beams?
        return dict(clear_of_beams=not clearance_issues(self.geo, self.fp, (s[0], 0.0, s[1])))

    def to_settings(self, s):
        return dict(sub_dx_mm=mm(s[0]), sub_dz_mm=mm(s[1]))

    def u_to_setting(self, u):
        """(dx, dz) of the sub move along * ua + across * pu (pu = ua turned +90 deg in the plane of symmetry)."""
        (ux, _, uz), (a, c) = self.ua, u
        return (a * ux - c * uz, a * uz + c * ux)

    def setting_to_u(self, s):
        """(along, across) of the sub move (dx, dz): projections on ua and pu."""
        (ux, _, uz), (dx, dz) = self.ua, s
        return (dx * ux + dz * uz, -dx * uz + dz * ux)

    def psi_main_deg(self):
        return math.degrees(self.geo.psie)

    # ---- choice space: choice = (theta0, taper_dB, S[, k]) (make), k = a geometry trial (geometry_trials). The
    # geometry depends on the feed cone theta0, not on the taper or flare, so the horn search has three stages ----
    @staticmethod
    def _sigma(spec):
        return 1 if spec.antenna == "offset_gregorian" else -1

    @classmethod
    def search_stages(cls):
        return [cls.stage1, cls.stage2, cls.stage3]

    @classmethod
    def stage2(cls, spec, D, tried, merit):
        """Around the best stage-1 horn: the flare and taper of core.Adapter.stage2, then the other clear geometry
        trials (lower-rim clearance, sub size, main-rim cone; geometry_variants) of the best horn, so that choice is
        made on coverage / power, not by trial order; then the clear trials of the best stage-1 horn of every other
        feed cone as well (a cone that loses on the default clearance can win on another one)."""
        best = max(tried, key=merit)
        th, tp, S = best["choice"][:3]
        out = super().stage2(spec, D, tried, merit)
        out += [(th, tp, S, k) for k in geometry_variants(spec, D, (th, tp, S), cls._sigma(spec))]
        for th0 in sorted({r["choice"][0] for r in tried} - {th}):
            r = max((x for x in tried if x["choice"][0] == th0), key=merit)
            h3 = tuple(r["choice"][:3])
            out += [h3 + (k,) for k in geometry_variants(spec, D, h3, cls._sigma(spec))]
        return out

    @classmethod
    def stage3(cls, spec, D, tried, merit):
        """On the best result on a non-default geometry trial (whether or not it beats the default geometry): the
        whole taper x flare grid (a geometry is fixed by the feed cone, so the best taper on the default geometry
        need not be the best on this one), then +-2 dB about its taper; horns within the size limits."""
        var = [r for r in tried if len(r["choice"]) > 3]
        if not var:
            return []
        th, tp, S, k = max(var, key=merit)["choice"][:4]
        horns = [(th, t, s) for t in spec.horn_tapers_db for s in spec.horn_S]
        horns += [(th, t, S) for t in (tp - 2.0, tp + 2.0) if 3.0 <= t <= 30.0]
        return [h + (k,) for h in horns if cls.horn_fits(spec, h)]

    @classmethod
    def choice_columns(cls, spec, D, choice):
        k = choice[3] if len(choice) > 3 else None
        if k is None:
            return dict(geometry_trial="default (first clear)")
        c, Ds, cone = geometry_trials(D, cls._sigma(spec), True)[k]
        return dict(geometry_trial="clearance %.2f D, sub %.2f D, rim cone %g deg" % (c / D, Ds / D, cone))


adapter = Adapter     # adapter(spec, geo, fp, info, distances=None, refine=None, keep_profiles=False): refine None means
#                       keep_profiles (the final design); keep_profiles also switches on the physical-optics sub
#                       diffraction when spec.sub_diffraction == "po"


def evaluate(spec, geo, fp, info, distances=None, keep_profiles=False, refine=None):
    """Operating table (today's signature and return dict), computed by the shared loop core.evaluate with this
    module's Adapter; see Adapter for the settings, the coarse seeds and the pattern search. The source power is
    tuned at every setting at every range."""
    ad = Adapter(spec, geo, fp, info, distances, refine, keep_profiles)
    return evaluate_adapter(ad, spec, distances, keep_profiles, refine=ad.refine)


def describe(spec, geo, fp, info, ev):
    hg = horn_geometry(fp)
    ax = geo.feed_axis
    mouth = add(geo.Fp, mul(ax, fp.pc))
    b, a = geo.beta, geo.alpha
    greg = geo.sigma > 0
    conic = "ellipse" if greg else "hyperbola"
    H86 = -2 * geo.f * (math.tan(b / 2) - geo.M * math.tan(a / 2)) / (1 + geo.M * math.tan(b / 2) * math.tan(a / 2))
    variables = [
        ("D", "%.4fmm" % mm(geo.D), "main projected aperture"),
        ("f", "%.4fmm" % mm(geo.f), "main focal length"),
        ("H", "%.4fmm" % mm(geo.H), "aperture-centre offset"),
        ("psi0", "%.6f" % geo.psi0, "main rim-cone axis (rad)"),
        ("psie", "%.6f" % geo.psie, "main rim-cone half-angle (rad)"),
        ("a", "%.4fmm" % mm(geo.a), "ellipse semi-major axis" if greg else "hyperbola semi-transverse axis"),
        ("c", "%.4fmm" % mm(geo.c), "%s half focal distance" % conic),
        ("beta", "%.6f" % geo.beta, "sub axis tilt, F->Fp from -Z towards -X (rad)"),
        ("xF", "%.4fmm" % mm(geo.Fp[0]), "feed phase centre x"),
        ("zF", "%.4fmm" % mm(geo.Fp[2]), "feed phase centre z"),
        ("zap", "%.4fmm" % mm(geo.z_ap), "aperture plane (highest main-rim point); ranges are measured from here"),
        ("sub_dx", "0mm", "subreflector shift x (operating table)"),
        ("sub_dz", "0mm", "subreflector shift z (operating table)"),
        ("ah", "%.4fmm" % mm(fp.a), "horn aperture radius"),
        ("aw", "%.4fmm" % mm(hg["waveguide_radius"]), "waveguide radius"),
        ("Lh", "%.4fmm" % mm(hg["flare_length"]), "flare length"),
        ("Lw", "%.4fmm" % mm(hg["waveguide_length"]), "waveguide length"),
        ("pc", "%.4fmm" % mm(fp.pc), "phase centre behind the mouth"),
        ("tw", "3mm", "wall thickness"),
    ]
    if greg:      # rim cone about -u0 from F
        wx = "(-sin(psi0)*cos(_u)-cos(psi0)*sin(_u)*cos(_v))"
        wy = "(-sin(_u)*sin(_v))"
        wz = "(cos(psi0)*cos(_u)-sin(psi0)*sin(_u)*cos(_v))"
        T = "((4*a^2-4*c^2)/(4*a-4*c*(-sin(beta)*%s-cos(beta)*%s)))" % (wx, wz)
        helpers = ("point = F + t*w, with w the unit ray from F (wx, wy, wz) and t = (4a^2-4c^2)/(4a-4c*(w . (F'-F)/2c)); "
                   "written out in full because HFSS design variables cannot depend on _u/_v")
    else:         # rim cone about +u0 from F; near-F branch |X-F'| - |X-F| = 2a
        wx = "(sin(psi0)*cos(_u)+cos(psi0)*sin(_u)*cos(_v))"
        wy = "(sin(_u)*sin(_v))"
        wz = "(-cos(psi0)*cos(_u)+sin(psi0)*sin(_u)*cos(_v))"
        T = "((4*c^2-4*a^2)/(4*a+4*c*(-sin(beta)*%s-cos(beta)*%s)))" % (wx, wz)
        helpers = ("point = F + t*w, with w the unit ray from F (wx, wy, wz) and t = (4c^2-4a^2)/(4a+4c*(w . (F'-F)/2c)) "
                   "(the hyperboloid branch nearer F); written out in full because HFSS design variables cannot depend on _u/_v")
    # check points: sub-cone axis (_u = 0) and the rim at _v = 0 / pi
    pts = [geo.sub_point_from_F(rotate_towards(mul(geo.u0, -geo.sigma), ang, ph))[0] for ang, ph in ((0.0, 0.0), (geo.psie, 0.0), (geo.psie, math.pi))]
    curves = [
        dict(name="Main reflector (SURFACE)", X="H + _u*1mm*cos(_v)", Y="_u*1mm*sin(_v)",
             Z="((H + _u*1mm*cos(_v))^2 + (_u*1mm*sin(_v))^2)/(4*f)", u_start=0, u_end=mm(geo.D / 2),
             v_start=0, v_end="2*pi", t_meaning="_u radius in mm, _v azimuth (rad)", sweep="none",
             end_points=[[mm(geo.H - geo.D / 2), 0, mm((geo.H - geo.D / 2) ** 2 / (4 * geo.f))],
                         [mm(geo.H + geo.D / 2), 0, mm(geo.z_ap)]],
             end_note="lowest and highest rim points (_u = D/2, _v = pi and 0)"),
        dict(name="Subreflector (SURFACE, expressions written out in full)", structure=helpers,
             X="%s*%s + sub_dx" % (T, wx), Y="%s*%s" % (T, wy), Z="f + %s*%s + sub_dz" % (T, wz),
             u_start=0, u_end=round(geo.psie, 6), v_start=0, v_end="2*pi",
             t_meaning="_u angle from the sub-cone axis (rad, no units), _v azimuth (rad)", sweep="none",
             end_points=[[mm(p[0]), mm(p[1]), mm(p[2])] for p in pts],
             end_note="_u = 0; _u = psie, _v = 0; _u = psie, _v = pi (with sub_dx = sub_dz = 0)"),
    ]
    port = add(geo.Fp, mul(ax, fp.pc - hg["flare_length"] - hg["waveguide_length"]))
    horn_build = [
        "Relative CS 'FeedCS' (fixed numbers, not driven by variables): origin (xF, 0, zF) = feed phase centre F'; "
        "X-axis (%.6f, 0, %.6f); Y-axis (0, 1, 0) -> +Z' = feed axis (%.6f, 0, %.6f) pointing at the subreflector."
        % (ax[2], -ax[0], ax[0], ax[2]),
        "In FeedCS: cone from z' = pc - Lh (radius aw) to z' = pc (radius ah); waveguide from z' = pc - Lh - Lw to pc - Lh; wall tw. "
        "Mouth centre (%.2f, 0, %.2f) mm, port face centre (%.2f, 0, %.2f) mm (global)."
        % (mm(mouth[0]), mm(mouth[2]), mm(port[0]), mm(port[2])),
    ] + port_steps("LHCP", primed=True) + [
        "TWO reflections keep the CP sense: the horn radiates LHCP; read GainLHCP on the full model.",
    ]
    geometry = dict(main_diameter=both(geo.D), main_focal_length=both(geo.f), centre_offset=both(geo.H),
                    lower_rim_clearance=both(info["clearance"]), psi0_deg=round(math.degrees(geo.psi0), 4),
                    psi_e_deg=round(math.degrees(geo.psie), 4), aperture_plane_z=both(geo.z_ap),
                    sub_eccentricity=round(geo.e, 6), magnification=round(geo.M, 4), **{conic + "_2a": both(2 * geo.a)},
                    sub_axis_tilt_beta_deg=round(math.degrees(geo.beta), 4), feed_tilt_alpha_deg=round(math.degrees(geo.alpha), 4),
                    sub_rim_chord=both(geo.Ds_major), sub_rim_width=both(geo.Ds_minor), feed_half_angle_deg=round(math.degrees(geo.theta_e), 4),
                    feed_cone_noncircularity_deg=round(math.degrees(geo.circ_err), 6),
                    feed_phase_centre_xyz=xyz(geo.Fp), horn_mouth_centre_xyz=xyz(mouth), port_face_centre_xyz=xyz(port),
                    feed_axis_unit="(%.6f, 0, %.6f)" % (ax[0], ax[2]),
                    mizugutch_check=("M*tan(beta/2) = %.6f, tan(alpha/2) = %.6f (Eq. 8-85, |M| convention)" % (abs(geo.M) * math.tan(b / 2), math.tan(a / 2))
                                     if greg else "M*tan(beta/2) = %.6f, tan(alpha/2) = %.6f (Eq. 8-85, M = (1+e)/(1-e) < 0 for the hyperboloid)"
                                     % (geo.M * math.tan(b / 2), math.tan(a / 2))),
                    **(dict(eq_8_86_H=both(H86)) if greg else {}),
                    blockage_check_nominal=clearance_issues(geo, fp) or "clear",
                    sub_move_axis_deg=round(ev["sub_axis_deg"], 3))
    nf = near_field_frame(geo.H, geo.z_ap, note="centred on the aperture axis x = H (no CP squint)")
    return describe_result(variables, curves, horn_build, geometry, nf, hg,
                           "LHCP from the horn (two reflections); Mizugutch -> no CP squint",
                           granet=granet_block(geo, spec), po_check=po_check(geo, fp, ev))


PO_MAX_LAMBDA = 60.0      # the PO check runs on dishes up to this size (cost grows as (D/lambda)^2 (Ds/lambda)^2)


def po_check(geo, fp, ev=None):
    """Vector physical-optics check of the nominal design (sub at its design position, the horn's own E/H patterns,
    LHCP): PO gain against the GO gain, the opposite-hand cross-polarisation the scalar GO model cannot predict,
    and the first sidelobe. Skipped above PO_MAX_LAMBDA."""
    from .. import po_dual
    lam = em.cfg.lam
    if geo.D / lam > PO_MAX_LAMBDA or po_dual.np is None:
        return dict(skipped="dish %.0f lambda is above the %.0f lambda limit of the physical-optics check"
                            % (geo.D / lam, PO_MAX_LAMBDA))
    span = max(1.0, 3 * 70.0 / (geo.D / lam))          # about three 3 dB beamwidths
    r = po_dual.patterns(geo, po_dual.horn_feed(fp), "lhcp", cuts_deg=(0.0, 45.0, 90.0), theta_max_deg=span,
                         n_theta=241)
    go = 10 * math.log10(4 * math.pi / lam ** 2 * abs(geo.aperture_integral()) ** 2)
    sl = [x for c in r["cuts"].values() for x in po_dual.sidelobes(r["theta_deg"], c["co_dBi"]) if x[0] is not None]
    diff = (ev or {}).get("diff")
    return dict(po_gain_dBic=round(r["peak_dBi"], 2), go_gain_dBic=round(go, 2), po_minus_go_dB=round(r["peak_dBi"] - go, 2),
                table_8_4_charged_dB=None if diff is None else round(diff, 2),
                cross_pol_peak_dB=round(r["xp_peak_rel_dB"], 1),
                first_sidelobe_dB=round(-min(x[0] for x in sl), 1) if sl else None,
                cuts=dict(theta_deg=r["theta_deg"], co_dBic={str(int(k)): v["co_dBi"] for k, v in r["cuts"].items()},
                          xp_dBic={str(int(k)): v["xp_dBi"] for k, v in r["cuts"].items()}),
                samples="%d sub x %d main" % (r["n_sub"], r["n_main"]),
                note="Vector PO (beamdesign/po_dual.py): feed -> PO currents on the sub -> their field on the main dish -> "
                     "PO currents -> far field; the horn's E/H patterns, LHCP; cross-pol = the opposite hand, peak over the "
                     "0/45/90 deg cuts relative to the co-polar peak. The scalar GO model has no cross-pol for a Mizugutch "
                     "geometry; this is the residual from the sub's diffraction and the horn's own E/H difference. "
                     "po_minus_go is the diffraction effect the loss budget covers with Table 8-4. Checked against "
                     "Granet's PO examples: peak gain within 0.25 dB (one example 0.65 dB), cross-pol within about 1-4 dB.")


def granet_block(geo, spec=None):
    """Granet (2002) Table 1 parameters for the design sheet (lengths in mm, angles in deg, in his coordinates:
    origin at the main focus, z along the main axis) and the sub cut for CAD."""
    from .. import granet
    g = granet_parameters(geo)
    rows = []
    for k, v, u, desc in granet.table(g, unit="m", digits=9):
        if u == "m":
            rows.append([k, round(1e3 * v, 3), "mm", desc])
        else:
            rows.append([k, round(v, 6) if u == "" else round(v, 4), u, desc])
    kind = "ellipsoid" if geo.sigma > 0 else "hyperboloid (branch nearer the main focus)"
    cut = ("CAD alternative to the parametric surface: sub = %s with foci O (main focus) and F0 (feed phase centre), "
           "cut by an elliptic cylinder along the sub axis z_sr (O -> -F0 direction, tilted beta = %.4f deg from the "
           "main axis), centred at C_sr = (x %.3f, 0, z %.3f) mm in the sub system with axes Ds_x %.3f x Ds_y %.3f mm "
           "(Granet Figs. 3-5, Eqs. 38-39)." % (kind, g["beta"], 1e3 * g["xC"], 1e3 * g["zC"], 1e3 * g["Dsx"], 1e3 * g["Dsy"]))
    pts = granet.points(g)
    # Table 2 points (y = 0): in Granet's frame (origin at the main focus O) and in the HFSS frame of this sheet
    # (origin at the main vertex, so z_HFSS = z_Granet + f); R0..R2 lie on z_Granet = max(0, z_Q0, z_Q1, z_Q2)
    points = [[k, round(1e3 * pts[k][0], 3), round(1e3 * pts[k][1], 3), round(1e3 * pts[k][0], 3),
               round(1e3 * (pts[k][1] + geo.f), 3), granet.POINT_DESCRIPTIONS[k]] for k in granet.POINT_ORDER]
    limits = []
    for k, gk, name, sign in (("max_length_m", "Lt", "Lt (length)", 1), ("max_height_m", "Ht", "Ht (height)", 1),
                              ("min_feed_clearance_m", "df_mr", "d_f-mr (feed clearance)", -1),
                              ("min_sub_clearance_m", "dsr_mr", "d_sr-mr (sub clearance)", -1)):
        v = getattr(spec, k, None) if spec is not None else None
        if v is not None:
            limits.append([name, round(1e3 * g[gk], 1), ("<= " if sign > 0 else ">= ") + "%.1f" % (1e3 * v),
                           bool(sign * (g[gk] - v) <= 1e-9)])
    return dict(type="Gregorian" if geo.sigma > 0 else "Cassegrain", sigma=geo.sigma, rows=rows, cut=cut, points=points,
                limits=limits,
                envelope_mm=[round(1e3 * g["Lt"], 1), round(1e3 * g["Ht"], 1)],
                note="Granet (2002), IEEE AP Magazine 44(3), Table 1 and Appendix A (Eq. 38 as corrected in beamdesign/granet.py). "
                     "Lt x Ht is the reflector envelope only (the horn body is not included). Ds_x is the rim projected on the "
                     "plane normal to the sub axis, so it is smaller than the sub rim chord.")


def _feed_line_points(o, fp, hg, line_run):
    """(n, 3) points on the outer wall of the horn and the feed line behind it, FEED_STATIONS along its axis x
    FEED_AZIMUTHS around it (station-major), as the clearance check samples them."""
    ax = o.feed_axis
    p1 = unit(cross(ax, (0.0, 1.0, 0.0)))
    p2 = cross(ax, p1)
    mouth = add(o.Fp, mul(ax, fp.pc))
    L, a_in, Lw = hg["flare_length"], hg["waveguide_radius"], hg["waveguide_length"]
    total = L + Lw + line_run
    dm = hg.get("dual_mode")
    phis = [2 * math.pi * kk / FEED_AZIMUTHS for kk in range(FEED_AZIMUTHS)]
    cs = np.array([math.cos(ph) for ph in phis])
    sn = np.array([math.sin(ph) for ph in phis])
    pts = []
    for i in range(FEED_STATIONS):
        s = total * i / (FEED_STATIONS - 1)
        if dm:                                   # dual mode: cone a -> rs, phasing cylinder rs, then the narrow input
            Lf = dm["flare_from_step_length"]
            r = (fp.a - (fp.a - dm["step_radius"]) * s / Lf) if s <= Lf else (
                dm["step_radius"] if s <= L else (a_in if s <= L + Lw else FEED_LINE_RADIUS))
        else:
            r = (fp.a - (fp.a - a_in) * s / L) if s <= L else (a_in if s <= L + Lw else FEED_LINE_RADIUS)
        c = add(mouth, mul(ax, -s))
        rr = r + WALL
        a_, b_ = rr * cs, rr * sn
        pts.append(np.stack([c[j] + (p1[j] * a_ + p2[j] * b_) for j in range(3)], axis=-1))
    return np.concatenate(pts)


def _main_dish_hit_distance(o, w):
    """Distance along each unit ray F + t w (w: (n, 3)) to the parent paraboloid, by BISECT_STEPS bisections of the side
    of the surface the ray is on (bracketed for any dish size)."""
    F = np.array(o.F)
    lo, hi = np.zeros(len(w)), np.full(len(w), 4.0 * (o.f + o.D))
    for _ in range(BISECT_STEPS):
        mid = 0.5 * (lo + hi)
        P = F + w * mid[:, None]
        above = P[:, 2] > (P[:, 0] ** 2 + P[:, 1] ** 2) / (4 * o.f)
        lo, hi = np.where(above, mid, lo), np.where(above, hi, mid)
    return lo


def _blocked_labels(o, Q, margin):
    """What each point Q (n, 3) of the horn / feed line obstructs, as a list of labels (None: nothing). The checks apply
    in this order and the first that holds names the point: at the focus; in the rim cone and between the focus (the
    sub for the Cassegrain) and the main dish (the rays from the focus / sub to the main dish); Gregorian: in the
    back cone between the focus and the sub (rays from the sub to the focus); Cassegrain: through the main dish;
    inside the outgoing beam above the dish."""
    F, u0 = np.array(o.F), np.array(o.u0)
    d = Q - F
    dist = np.sqrt(d[:, 0] * d[:, 0] + d[:, 1] * d[:, 1] + d[:, 2] * d[:, 2])
    labels = np.full(len(Q), None, dtype=object)
    free = np.ones(len(Q), bool)                       # points without a label yet
    at_focus = dist < 1e-9
    labels[at_focus], free[at_focus] = "focus", False
    with np.errstate(invalid="ignore", divide="ignore"):
        w = d / dist[:, None]
        tol = o.psie + margin / np.maximum(dist, 0.05)
        FFp = sub(o.Fp, o.F)
        dd = dot(FFp, FFp)
        wd = w[:, 0] * FFp[0] + w[:, 1] * FFp[1] + w[:, 2] * FFp[2]
        t_sub = (4 * o.a ** 2 - dd) / (4 * o.a - 2 * wd) if o.sigma > 0 else (dd - 4 * o.a ** 2) / (4 * o.a + 2 * wd)
        cos_main = w[:, 0] * u0[0] + w[:, 1] * u0[1] + w[:, 2] * u0[2]
        in_cone = free & (np.arccos(np.clip(cos_main, -1, 1)) < tol)
    if in_cone.any():
        lo = _main_dish_hit_distance(o, w[in_cone])
        near = 0.0 if o.sigma > 0 else t_sub[in_cone] - margin
        rays = (near < dist[in_cone]) & (dist[in_cone] < lo)     # real rays from the focus (Gregorian) / sub (Cassegrain)
        hit = np.nonzero(in_cone)[0][rays]
        labels[hit] = "focus->main rays" if o.sigma > 0 else "sub->main rays"
        free[hit] = False
    if o.sigma > 0:
        with np.errstate(invalid="ignore"):
            back = np.arccos(np.clip(w[:, 0] * -u0[0] + w[:, 1] * -u0[1] + w[:, 2] * -u0[2], -1, 1)) < tol
        hit = free & back & (dist < t_sub)
        labels[hit], free[hit] = "sub->focus rays", False
    x, y, z = Q[:, 0], Q[:, 1], Q[:, 2]
    over_dish = (x - o.H) ** 2 + y ** 2
    parab = (x ** 2 + y ** 2) / (4 * o.f)
    if o.sigma < 0:
        hit = free & (over_dish < (o.D / 2 + margin) ** 2) & (z < parab + margin)
        labels[hit], free[hit] = "through the main dish", False
    hit = free & (over_dish < (o.D / 2 + margin) ** 2) & (z > parab)
    labels[hit] = "outgoing beam"
    return labels


def _count(labels):
    """{label: number of points}, in order of first appearance, for the points that have one."""
    out = {}
    for b in labels:
        if b:
            out[b] = out.get(b, 0) + 1
    return out


def _feed_line_issues(o, fp, line_run, margin):
    """The part of clearance_issues that does not depend on the sub translation T: what the horn and the feed line obstruct
    (_blocked_labels over _feed_line_points). Cached on the geometry for the feed pattern fp (the horn search asks the
    same question of one geometry repeatedly); returns the cached dict, which callers must not modify."""
    cache = o.__dict__.setdefault("_feed_line_cache", {})
    key = (line_run, margin)
    if key not in cache or cache[key][0] is not fp:
        hg = horn_geometry(fp, mm_step=False)      # first-order dual-mode length is enough for the blockage check
        cache[key] = (fp, _count(_blocked_labels(o, _feed_line_points(o, fp, hg, line_run), margin)))
    return cache[key][1]


def _cassegrain_clearances(o):
    """(d_f-mr, d_sr-mr) of Granet Eqs. 10-11 for the offset Cassegrain geometry (m), or the ValueError text if the
    geometry is non-physical; cached on the geometry."""
    if "_cass_clearance" not in o.__dict__:
        try:
            g = granet_parameters(o)
            o._cass_clearance = (g["df_mr"], g["dsr_mr"])
        except ValueError as exc:
            o._cass_clearance = str(exc)
    return o._cass_clearance


def clearance_issues(o, fp, T=(0.0, 0.0, 0.0), line_run=FEED_LINE_RUN, margin=CLEARANCE_MARGIN):
    """Obstructions of the ray bundles as {description: count}; {} means clear. Horn and feed-line points
    (_blocked_labels), the sub rim inside the outgoing beam when the sub is moved by T, and for the Cassegrain Granet's
    d_f-mr / d_sr-mr conditions (with the feed and the sub both below the main dish's lower edge the feed -> sub rays
    cannot cross the main dish)."""
    issues = dict(_feed_line_issues(o, fp, line_run, margin))
    rim = np.array(o.rim) + np.asarray(T, float)
    n = int(np.count_nonzero((rim[:, 0] - o.H) ** 2 + rim[:, 1] ** 2 < (o.D / 2 + margin) ** 2))
    if n:
        issues["sub in outgoing beam"] = n
    if o.sigma < 0:
        cl = _cassegrain_clearances(o)
        if isinstance(cl, str):
            issues["non-physical (%s)" % cl] = 1
            return issues
        if cl[0] < margin:
            issues["feed level with the main dish (d_f-mr)"] = 1
        if cl[1] - abs(T[0]) < margin:
            issues["sub level with the main dish (d_sr-mr)"] = 1
    return issues


def cassegrain_vertex_mismatch(geo, fp):
    """Eq. 8-30 for the offset Cassegrain: the hyperboloid's near vertex (on the F -> Fp line, c - a from F) is the
    only stationary-phase point that can face the feed; it counts only if it lies inside the used section (the
    rim cone about u0 from F). Returns a loss-budget item (name, dB, note)."""
    w = unit(sub(geo.Fp, geo.F))
    if math.acos(max(-1.0, min(1.0, dot(w, geo.u0)))) >= geo.psie:
        return ("feed mismatch", 0.0, "Eq. 8-30: the hyperboloid vertex lies outside the used offset section, so no "
                                      "stationary point faces the feed")
    rho0, Rv = geo.c + geo.a, (geo.c ** 2 - geo.a ** 2) / geo.a
    th = math.acos(max(-1.0, min(1.0, dot(geo.feed_axis, mul(w, -1.0)))))
    G = max(2 * fp.co_pow(th), 1e-12)                    # feed gain towards the vertex (co_pow / 2 pi per sr per W)
    gam = stationary_point_reflection(G, rho0, Rv, Rv)
    return ("feed mismatch", mismatch_loss_db(gam), "Eq. 8-30 at the hyperboloid vertex (inside the used section): "
            "rho0 %.1f mm, R %.1f mm, feed gain %.1f dBi towards it (%.1f deg off axis), |Gamma| %.4f"
            % (1e3 * rho0, 1e3 * Rv, 10 * math.log10(G), math.degrees(th), gam))


def granet_parameters(o):
    """Granet (2002) Table 1 parameters of this geometry (lengths in m, angles in deg), from his Appendix A with
    our main dish (Dm = D, F = f, h = H), sub tilt beta = g and sub size a = c / e (Option 2, Ls from a)."""
    from .. import granet
    t0 = granet.main_angles(o.D, o.f, o.H)[0]
    b = o.beta
    q0 = (o.e ** 2 - 1) / (o.e * math.cos(b - math.radians(t0)) + 1)
    return granet.design(o.sigma, 2, Dm=o.D, F=o.f, h=o.H, beta=math.degrees(o.beta), Ls=o.a * (2 + q0))
