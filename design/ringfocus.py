"""Displaced-axis (ring-focus) Gregorian dual reflector -- Milligan Sec. 8-16.

Meridional half-plane (r >= 0), z towards the target:
  main reflector  z = (r - Ds/2)^2 / (4 f),  Ds/2 <= r <= D/2  (ring vertex at r = Ds/2)
  ring focus      F2 = (Ds/2, f)
  feed            F1 = (0, z_feed) on the axis
  subreflector    ellipse with foci F1, F2 spanning r = 0 .. Ds/2
The feed boresight ray (theta = 0) is sent to the main rim and the feed edge
ray (theta0) to the ring vertex, so GO rays leaving the main reflector miss
the subreflector (non-excitation blockage of the central r < Ds/2 only).

The geometry is solved directly from these ray conditions and cross-checked
against the closed-form Eqs. (8-81)-(8-83).
"""
import math
import cmath
from reflector_design.design.rfmath import K, LAM


def _norm(x, y):
    n = math.hypot(x, y)
    return x / n, y / n


class RingFocus:
    def __init__(self, D, f, theta0_deg, Ds):
        self.D, self.f, self.Ds = D, f, Ds
        self.theta0 = math.radians(theta0_deg)
        rv = Ds / 2
        self.rv = rv
        self.F2 = (rv, f)
        rim = (D / 2, (D / 2 - rv) ** 2 / (4 * f))
        self.rim = rim
        # sub centre S0: on the line rim -> F2 extended to r = 0
        sl = (f - rim[1]) / (rv - D / 2)         # dz/dr of that line
        self.S0 = (0.0, f + sl * (0 - rv))
        # Solve for z_feed (and sub edge z_e on the line r = rv) such that
        # tan(theta0) = rv / (z_e - z_feed) and the ellipse sums match.
        def mismatch(zf):
            ze = zf + rv / math.tan(self.theta0)
            s0 = abs(self.S0[1] - zf) + math.hypot(self.S0[0] - rv, self.S0[1] - f)
            se = math.hypot(rv, ze - zf) + abs(ze - f)
            return s0 - se
        lo, hi = -5.0 * D, self.S0[1] - 1e-6
        flo = mismatch(lo)
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            fm = mismatch(mid)
            if (fm > 0) == (flo > 0):
                lo, flo = mid, fm
            else:
                hi = mid
        self.z_feed = 0.5 * (lo + hi)
        self.z_edge = self.z_feed + rv / math.tan(self.theta0)
        self.F1 = (0.0, self.z_feed)
        self.two_a = abs(self.S0[1] - self.z_feed) + math.hypot(rv, self.S0[1] - f)
        self.depth = (D / 2 - rv) ** 2 / (4 * f)
        self.psi0 = 2 * math.atan((D - Ds) / (4 * f))

    def closed_form_check(self):
        """Eqs. (8-81)-(8-83) of Milligan."""
        D, Ds, f, t0 = self.D, self.Ds, self.f, self.theta0
        Lm = f * D / (D - Ds) - Ds / 4 * (math.cos(t0) + 1) / math.sin(t0)
        tanphi = 2 / ((math.cos(t0) + 1) / math.sin(t0) - 4 * f / (D - Ds))
        phi = math.atan(tanphi)
        c = Ds / (4 * math.sin(phi))
        a = Ds / 8 * ((math.cos(t0) + 1) / math.sin(t0) + 4 * f / (D - Ds))
        return dict(Lm=Lm, phi_deg=math.degrees(phi), c=c, a=a)

    def geometry_summary(self):
        F1, F2 = self.F1, self.F2
        c = 0.5 * math.hypot(F2[0] - F1[0], F2[1] - F1[1])
        a = self.two_a / 2
        tilt = math.degrees(math.atan2(F2[0] - F1[0], F2[1] - F1[1]))
        return dict(z_feed=self.z_feed, a=a, c=c, ecc=c / a, axis_tilt_deg=tilt,
                    z_sub_vertex=self.S0[1], z_sub_edge=self.z_edge)

    def _sub_point(self, theta, dz=0.0, dzf=0.0):
        """Point on the (axially shifted by dz) ellipse along a ray from the
        feed (itself axially shifted by dzf)."""
        F1s = (self.F1[0], self.F1[1] + dz)
        F2s = (self.F2[0], self.F2[1] + dz)
        ux, uz = math.sin(theta), math.cos(theta)
        z0 = self.z_feed + dzf
        # ray from the (shifted) feed (0, z0); solve |P-F1s|+|P-F2s| = 2a by bisection
        def g(t):
            px, pz = t * ux, z0 + t * uz
            return math.hypot(px - F1s[0], pz - F1s[1]) + math.hypot(px - F2s[0], pz - F2s[1]) - self.two_a
        lo, hi = 1e-6, 20 * self.D
        # g(lo) < 0 (inside ellipse) when the feed sits inside; find bracket
        if g(lo) > 0:
            return None
        while g(hi) < 0:
            hi *= 2
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if g(mid) < 0:
                lo = mid
            else:
                hi = mid
        t = 0.5 * (lo + hi)
        P = (t * ux, z0 + t * uz)
        n1 = _norm(P[0] - F1s[0], P[1] - F1s[1])
        n2 = _norm(P[0] - F2s[0], P[1] - F2s[1])
        n = _norm(n1[0] + n2[0], n1[1] + n2[1])
        return P, t, n

    def trace(self, theta, dz_sub=0.0, dz_feed=0.0):
        res = self._sub_point(theta, dz_sub, dz_feed)
        if res is None:
            return None
        P, t1, n = res
        if P[0] > self.rv + 1e-12:
            return None  # past the subreflector rim -> spillover
        dr, dz = math.sin(theta), math.cos(theta)
        dot = dr * n[0] + dz * n[1]
        d2r, d2z = dr - 2 * dot * n[0], dz - 2 * dot * n[1]
        # intersect main: z = (r - rv)^2/(4f)
        f, rv = self.f, self.rv
        r1, z1 = P
        A = d2r * d2r / (4 * f)
        B = 2 * (r1 - rv) * d2r / (4 * f) - d2z
        C = (r1 - rv) ** 2 / (4 * f) - z1
        disc = B * B - 4 * A * C
        if disc < 0:
            return None
        cands = [(-B - math.sqrt(disc)) / (2 * A), (-B + math.sqrt(disc)) / (2 * A)] if abs(A) > 1e-15 else [-C / B]
        cands = [s for s in cands if s > 1e-9 and (r1 + s * d2r) >= rv - 1e-9]
        if not cands:
            return None
        t2 = min(cands)
        r2, z2 = r1 + t2 * d2r, z1 + t2 * d2z
        if r2 > self.D / 2 or r2 < rv:
            return None
        nr, nz = _norm(-(r2 - rv) / (2 * f), 1.0)
        dot = d2r * nr + d2z * nz
        d3r, d3z = d2r - 2 * dot * nr, d2z - 2 * dot * nz
        t3 = (self.depth - z2) / d3z
        r3 = r2 + t3 * d3r
        return r3, t1 + t2 + t3, r2

    def sub_profile(self, n=60):
        pts = []
        for i in range(n + 1):
            th = self.theta0 * i / n
            P, _, _ = self._sub_point(th)
            pts.append(P)
        return pts

    def main_profile(self, n=120):
        return [(self.rv + (self.D / 2 - self.rv) * i / n,
                 ((self.D / 2 - self.rv) * i / n) ** 2 / (4 * self.f)) for i in range(n + 1)]


def aperture_rays_rf(geo, feed, dz_sub=0.0, nray=800, dz_feed=0.0):
    dth = geo.theta0 * 1.3 / nray
    pts = []
    for i in range(nray):
        th = (i + 0.5) * dth
        res = geo.trace(th, dz_sub, dz_feed)
        if res is None:
            continue
        r, L, _ = res
        pts.append((th, r, L))
    out = []
    for j in range(1, len(pts) - 1):
        th, r, L = pts[j]
        drdth = abs((pts[j + 1][1] - pts[j - 1][1]) / (pts[j + 1][0] - pts[j - 1][0]))
        p = feed.co_pow(th) * math.sin(th)
        amp = math.sqrt(p * r * drdth / (2 * math.pi)) * dth
        out.append((r, amp * cmath.exp(-1j * K * L)))
    out.sort()
    return out, None


if __name__ == "__main__":
    g = RingFocus(1.0, 0.27, 23.54, 0.2)
    print(g.geometry_summary())
    print(g.closed_form_check())
    for th in [0.001, 5, 10, 15, 20, 23.5]:
        print(th, g.trace(math.radians(th)))
