"""Classical Cassegrain (paraboloid + hyperboloid) geometry, GO ray trace and
radiating-near-field power density.

Geometry follows Milligan Sec. 8-1 and 8-13:
  psi0 = 2 atan(1/(4 f/D))                                 (8-2)
  e    = sin((psi0+theta0)/2) / sin((psi0-theta0)/2)        (8-63, Cassegrain)
  M    = (e+1)/(e-1),  f_eff = M f                          (8-64)
  feed phase centre at Lm = f - 2c from the main vertex, subreflector vertex
  at Ls = a + c from the feed                               (Sec. 8-13)
Feed blockage is projected as in Fig. 8-15.

Coordinates: z along boresight (towards the target), main-reflector vertex
at z = 0, paraboloid r^2 = 4 f z (Eq. 8-1), focus at z = f.

The aperture field is found by tracing rays feed -> (axially shifted)
hyperboloid -> paraboloid -> aperture plane (rim plane), conserving power
in each ray tube (P(theta) sin theta d theta = A(r) r dr, cf. Eq. 8-84).
Shifting the subreflector along the axis by `dz_sub` re-focuses the beam at
a finite range (near-field focusing), the dual-reflector form of the axial
defocusing of Sec. 8-4.

Power density in the radiating near field uses the Fresnel approximation of
Eq. (2-21) for an axisymmetric aperture:
  U(rho, R) = (k/R) Int A(r) e^{j Phi(r)} e^{-j k r^2 / 2R} J0(k rho r / R) r dr
with the aperture normalised so that S [W/m^2] = P_radiated * |U|^2.
"""
import math
import cmath
from reflector_design.design.rfmath import K, LAM, j0
import reflector_design.design.horn as hornmod


class Cassegrain:
    def __init__(self, D, f_over_D, theta0_deg, Ds):
        self.D = D
        self.f = f_over_D * D
        self.psi0 = 2 * math.atan(1 / (4 * f_over_D))
        self.theta0 = math.radians(theta0_deg)
        p, t = self.psi0, self.theta0
        self.e = math.sin((p + t) / 2) / math.sin((p - t) / 2)
        self.M = (self.e + 1) / (self.e - 1)
        self.Ds = Ds
        # Scale c so the GO subreflector rim (ray from F at psi0) has radius Ds/2.
        r_unit = self._sub_rim_radius(1.0)
        self.c = (Ds / 2) / r_unit
        self.a = self.c / self.e
        self.b = math.sqrt(self.c ** 2 - self.a ** 2)
        self.z_feed = self.f - 2 * self.c          # feed phase centre (Lm)
        self.z_hc = self.f - self.c                # hyperbola centre
        self.z_subvertex = self.z_hc + self.a      # Ls = a + c from feed
        self.depth = D ** 2 / (16 * self.f)

    def _sub_rim_radius(self, c):
        a = c / self.e
        b2 = c * c - a * a
        zc = self.f - c
        # ray from F=(0,f) towards the dish at angle psi0 from -z: (r,z)=(t sin, f - t cos)
        s, co = math.sin(self.psi0), math.cos(self.psi0)
        # ((f - t co) - zc)^2/a^2 - (t s)^2/b2 = 1 ; let u = f - zc = c
        A = co * co / (a * a) - s * s / b2
        B = -2 * c * co / (a * a)
        C = c * c / (a * a) - 1
        disc = B * B - 4 * A * C
        roots = [(-B - math.sqrt(disc)) / (2 * A), (-B + math.sqrt(disc)) / (2 * A)]
        t = min(x for x in roots if x > 0)
        return t * s

    def sub_profile(self, n=60):
        """(r, z) points of the hyperboloid (unshifted) from vertex to rim."""
        pts = []
        for i in range(n + 1):
            r = (self.Ds / 2) * i / n
            z = self.z_hc + self.a * math.sqrt(1 + r * r / self.b ** 2)
            pts.append((r, z))
        return pts

    def main_profile(self, n=120, r_in=0.0):
        pts = []
        for i in range(n + 1):
            r = r_in + (self.D / 2 - r_in) * i / n
            pts.append((r, r * r / (4 * self.f)))
        return pts

    # ---- ray trace ---------------------------------------------------------
    def trace(self, theta, dz_sub=0.0, dz_feed=0.0):
        """Trace a meridional ray leaving the feed at angle theta (rad, from +z).
        Returns (r_aperture, path_length, ok) or None if the ray misses."""
        zf = self.z_feed + dz_feed
        zc = self.z_hc + dz_sub
        a2, b2 = self.a ** 2, self.b ** 2
        dr, dzz = math.sin(theta), math.cos(theta)
        # point = (t dr, zf + t dzz) on ((z-zc)^2/a2 - r^2/b2 = 1), z > zc
        w = zf - zc
        A = dzz * dzz / a2 - dr * dr / b2
        B = 2 * w * dzz / a2
        C = w * w / a2 - 1
        disc = B * B - 4 * A * C
        if disc < 0:
            return None
        cands = [(-B - math.sqrt(disc)) / (2 * A), (-B + math.sqrt(disc)) / (2 * A)]
        cands = [t for t in cands if t > 1e-9 and (zf + t * dzz) > zc]
        if not cands:
            return None
        t1 = min(cands)
        r1, z1 = t1 * dr, zf + t1 * dzz
        if r1 > self.Ds / 2 + 1e-12:
            return None  # spills past the subreflector rim
        # normal (gradient) of hyperboloid
        nr, nz = -2 * r1 / b2, 2 * (z1 - zc) / a2
        nn = math.hypot(nr, nz)
        nr, nz = nr / nn, nz / nn
        dot = dr * nr + dzz * nz
        d2r, d2z = dr - 2 * dot * nr, dzz - 2 * dot * nz
        # intersect paraboloid z = r^2/(4f)
        f = self.f
        A = d2r * d2r / (4 * f)
        B = 2 * r1 * d2r / (4 * f) - d2z
        C = r1 * r1 / (4 * f) - z1
        if abs(A) < 1e-15:
            t2 = -C / B
        else:
            disc = B * B - 4 * A * C
            if disc < 0:
                return None
            cands = [(-B - math.sqrt(disc)) / (2 * A), (-B + math.sqrt(disc)) / (2 * A)]
            cands = [t for t in cands if t > 1e-9]
            if not cands:
                return None
            t2 = min(cands)
        r2, z2 = r1 + t2 * d2r, z1 + t2 * d2z
        if abs(r2) > self.D / 2:
            return None  # spills past the main-reflector rim
        nr, nz = -r2 / (2 * f), 1.0
        nn = math.hypot(nr, nz)
        nr, nz = nr / nn, nz / nn
        dot = d2r * nr + d2z * nz
        d3r, d3z = d2r - 2 * dot * nr, d2z - 2 * dot * nz
        t3 = (self.depth - z2) / d3z
        r3 = r2 + t3 * d3r
        return abs(r3), t1 + t2 + t3, abs(r2)


def horn_for_taper(theta0_deg, taper_db=-12.0, S=0.12):
    """Size a smooth-wall TE11 conical horn so the CP co-polar pattern
    (incl. obliquity) is taper_db at theta0. Returns aperture radius a (m)."""
    lo, hi = 0.4 * LAM, 6 * LAM
    th = [theta0_deg]
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        co, xp, E, H = hornmod.cp_patterns(mid, S, [0.0, theta0_deg], nr=80)
        lvl = 20 * math.log10(abs(co[1]) / abs(co[0]))
        if lvl > taper_db:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


class FeedPattern:
    """Tabulated CP feed pattern (co & cross) vs theta in degrees."""

    def __init__(self, a, S, dth=0.1, thmax=90.0):
        self.a, self.S = a, S
        n = int(thmax / dth) + 1
        self.th = [i * dth for i in range(n)]
        self.co, self.xp, self.E, self.H = hornmod.cp_patterns(a, S, self.th, nr=100)
        self.dth = dth
        self.total = sum((abs(c) ** 2 + abs(x) ** 2) * math.sin(math.radians(t))
                         for c, x, t in zip(self.co, self.xp, self.th)) * math.radians(dth)
        # phase centre (CP co-pol), behind aperture
        self.pc = hornmod.phase_center(self.th, self.co, -12.0)

    def co_pow(self, theta_rad):
        """|co|^2 normalised to total radiated power (co+cross, 0..90 deg)."""
        x = math.degrees(theta_rad) / self.dth
        i = int(x)
        if i >= len(self.th) - 1:
            return 0.0
        w = x - i
        v = (1 - w) * abs(self.co[i]) ** 2 + w * abs(self.co[i + 1]) ** 2
        return v / self.total

    def xol(self):
        num = sum(abs(c) ** 2 * math.sin(math.radians(t)) for c, t in zip(self.co, self.th))
        return num * math.radians(self.dth) / self.total

    def frac_within(self, theta_deg):
        num = sum((abs(c) ** 2) * math.sin(math.radians(t))
                  for c, t in zip(self.co, self.th) if t <= theta_deg)
        return num * math.radians(self.dth) / self.total


def aperture_rays(cas, feed, dz_sub=0.0, nray=1200, r_block=0.0):
    """Return list of (r, weight_complex) for integration over r of
    A(r) e^{j Phi} r dr  -> sum of weight * kernel(r).
    Also returns fraction of feed power reaching the unblocked aperture."""
    thmax = min(math.radians(89.0), cas.theta0 * 1.6)
    dth = thmax / nray
    pts = []
    for i in range(nray):
        th = (i + 0.5) * dth
        res = cas.trace(th, dz_sub)
        if res is None:
            continue
        r, L, _ = res
        pts.append((th, r, L))
    out = []
    pw = 0.0
    for j in range(1, len(pts) - 1):
        th, r, L = pts[j]
        drdth = (pts[j + 1][1] - pts[j - 1][1]) / (pts[j + 1][0] - pts[j - 1][0])
        if r < r_block or drdth <= 0:
            continue
        p = feed.co_pow(th) * math.sin(th)          # power per d theta (phi-integrated / 2pi)
        # A r dr = sqrt(p r drdth / (2 pi)) dtheta, |A|^2 2 pi r dr = p dtheta
        amp = math.sqrt(p * r * drdth / (2 * math.pi)) * dth
        out.append((r, amp * cmath.exp(-1j * K * L)))
        pw += p * dth
    return out, pw


def aperture_efficiency(cas, rays):
    """On-axis far-field aperture efficiency relative to pi (D/2)^2 (per unit
    feed power), includes spillover, taper, phase, blockage, cross-pol."""
    s = sum(w for r, w in rays) * 2 * math.pi
    return abs(s) ** 2 / (math.pi * (cas.D / 2) ** 2)


def density_profile(rays, R, rhos):
    """Power density per watt of feed power at range R (m from rim plane)."""
    out = []
    base = [(r, w * cmath.exp(-1j * K * r * r / (2 * R))) for r, w in rays]
    for rho in rhos:
        s = 0j
        q = K * rho / R
        for r, w in base:
            s += w * j0(q * r)
        out.append(abs(K / R * s) ** 2)
    return out
