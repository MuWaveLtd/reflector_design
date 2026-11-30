"""Offset Gregorian dual reflector (Milligan Sec. 8-17, Eqs. 8-85..8-87).

Coordinates (metres): main paraboloid z = (x^2+y^2)/(4f), focus F = (0,0,f),
projected aperture = circle of diameter D centred at (H, 0); beam along +z.
Subreflector = ellipsoid with foci F and the feed phase centre Fp
(|P-F| + |P-Fp| = 2a), so every GO ray is focused exactly. Fp = F + 2c v,
v = (-sin g, 0, -cos g) (feed below-left of F, sub above-left).

Free choices:
  e  (eccentricity)  -> set so the feed half-angle to the sub rim is 32 deg
                        (same horn, -18 dB edge taper)
  g  (axis tilt)     -> set so the sub rim is a circular cone from the feed
                        (Mizugutch condition, Eq. 8-85, solved numerically)
  c  (half focal distance) -> sets the sub size (scale about F)

Aperture power density (GO): U(theta_f) (rho_F/rho_f)^2 / rho_m^2, where
rho_f = |P_s - Fp|, rho_F = |P_s - F|, rho_m = |P_m - F| (an ellipsoid maps
solid angle at Fp to solid angle at F in the ratio rho_F^2/rho_f^2; a
paraboloid maps solid angle at F to aperture area as rho_m^2).
Focus control: the subreflector translates; its effect is a displacement of
the virtual focus F' (found by exact ray tracing), which then defocuses the
main reflector exactly as the moving horn did on the single offset dish.
"""
import math, cmath, json, os
from reflector_design.design.rfmath import LAM, K
from reflector_design.design.offset_reflector import feed, fresnel_map, eval_cells, rect_points, LINE_DB
from reflector_design.design.offset_geometry import offset_design
from reflector_design.design.tables import diffraction_loss_db, surface_loss_db

THETA_E = 32.0


def unit(v):
    n = math.sqrt(sum(c * c for c in v))
    return tuple(c / n for c in v)


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def mul(a, s):
    return tuple(x * s for x in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def rotate_towards(axis, ang, phi):
    """Unit vector at polar angle ang about 'axis', azimuth phi (axis in xz-plane)."""
    ax = unit(axis)
    p1 = unit(cross(ax, (0.0, 1.0, 0.0)))
    if dot(p1, p1) < 1e-12:
        p1 = (1.0, 0.0, 0.0)
    p2 = cross(ax, p1)
    return unit(add(add(mul(ax, math.cos(ang)), mul(p1, math.sin(ang) * math.cos(phi))), mul(p2, math.sin(ang) * math.sin(phi))))


class OffsetGregorian:
    def __init__(self, D, psi_e_main_deg, clearance, e, g_deg, c, feed_axis="mizugutch"):
        m = offset_design(D, clearance, psi_e_main_deg)
        self.m = m
        self.D, self.f, self.H = D, m["f"], m["H"]
        self.psi0 = math.radians(m["psi0_deg"])
        self.psie = math.radians(psi_e_main_deg)
        self.u0 = (math.sin(self.psi0), 0.0, -math.cos(self.psi0))   # F -> main (rim-cone axis)
        self.F = (0.0, 0.0, self.f)
        self.e, self.c = e, c
        self.a = c / e
        g = math.radians(g_deg)
        self.g = g
        self.v = (-math.sin(g), 0.0, -math.cos(g))
        self.Fp = add(self.F, mul(self.v, 2 * c))
        self.z_ap = m["rim_z_high"]
        self.M = (1 + e) / (1 - e)
        if feed_axis == "mizugutch":
            self._mizugutch_axis()
        else:
            self._feed_axis()

    def _mizugutch_axis(self):
        """Feed axis from Eq. (8-85): tan(alpha/2) = M tan(beta/2), alpha measured from
        the subreflector axis (Fp -> F direction) and beta = g (sub axis vs main axis)."""
        alpha = 2 * math.atan(self.M * math.tan(self.g / 2))
        self.alpha = alpha
        base = mul(self.v, -1.0)
        x, _, z = base
        c, s = math.cos(-alpha), math.sin(-alpha)
        self.feed_axis = (x * c + z * s, 0.0, -x * s + z * c)
        rim = [self.sub_point_from_F(w)[0] for w in self.rim_dirs()]
        angs = [math.acos(max(-1, min(1, dot(self.feed_axis, unit(sub(P, self.Fp)))))) for P in rim]
        self.theta_e = 0.5 * (max(angs) + min(angs))
        self.circ_err = 0.5 * (max(angs) - min(angs))
        self.rim = rim
        ys = [P[1] for P in rim]
        self.Ds_major = max(math.dist(P, Q) for P in rim for Q in rim)
        self.Ds_minor = max(ys) - min(ys)

    # ---- subreflector -----------------------------------------------------
    def sub_point_from_F(self, w):
        """Sub point along direction w from F (unshifted ellipsoid)."""
        d = sub(self.Fp, self.F)
        t = (4 * self.a ** 2 - dot(d, d)) / (4 * self.a - 2 * dot(w, d))
        return add(self.F, mul(w, t)), t

    def rim_dirs(self, n=72):
        return [rotate_towards(mul(self.u0, -1.0), self.psie, 2 * math.pi * k / n) for k in range(n)]

    def _feed_axis(self):
        rim = [self.sub_point_from_F(w)[0] for w in self.rim_dirs()]
        dirs = [unit(sub(P, self.Fp)) for P in rim]
        ax = unit(tuple(sum(d[i] for d in dirs) for i in range(3)))
        # refine: minimise spread of angles (minimax) with a small in-plane search
        def spread(axv):
            angs = [math.acos(max(-1, min(1, dot(axv, d)))) for d in dirs]
            return max(angs) - min(angs), 0.5 * (max(angs) + min(angs))
        best = (spread(ax), ax)
        base = math.atan2(ax[0], ax[2])
        for k in range(-200, 201):
            t = base + math.radians(k * 0.02)
            cand = (math.sin(t), 0.0, math.cos(t))
            s = spread(cand)
            if s[0] < best[0][0]:
                best = (s, cand)
        (sp, half), ax = best
        self.feed_axis = ax
        self.theta_e = half
        self.circ_err = sp / 2
        self.rim = rim
        xs = [P[0] for P in rim]; zs = [P[2] for P in rim]; ys = [P[1] for P in rim]
        self.Ds_major = max(math.dist(P, Q) for P in rim for Q in rim)
        self.Ds_minor = max(ys) - min(ys)

    # ---- aperture field with virtual focus displacement --------------------
    def aperture_field(self, dF=(0.0, 0.0, 0.0), n=64):
        fp = feed()
        a = self.D / 2
        h = self.D / n
        xs = [self.H - a + (i + 0.5) * h for i in range(n)]
        ys = [-a + (j + 0.5) * h for j in range(n)]
        Fv = add(self.F, dF)
        A = []
        for x in xs:
            row = []
            for y in ys:
                if (x - self.H) ** 2 + y * y > a * a:
                    row.append(0j); continue
                z = (x * x + y * y) / (4 * self.f)
                Pm = (x, y, z)
                rm = math.dist(Pm, Fv)
                w = unit(sub(Fv, Pm))                     # from focus back towards the sub
                Ps, rF = self.sub_point_from_F(w)
                rf = math.dist(Ps, self.Fp)
                th = math.acos(max(-1, min(1, dot(unit(sub(Ps, self.Fp)), self.feed_axis))))
                U = fp.co_pow(th) / (2 * math.pi)
                amp = math.sqrt(U) * (rF / rf) / rm
                L = rm + (self.z_ap - z)
                row.append(amp * cmath.exp(-1j * K * L))
            A.append(row)
        return xs, ys, A, h

    def efficiency(self):
        xs, ys, A, h = self.aperture_field()
        s = sum(sum(r) for r in A) * h * h
        p = sum(sum(abs(v) ** 2 for v in r) for r in A) * h * h
        return abs(s) ** 2 / (math.pi * (self.D / 2) ** 2), p

    # ---- exact trace through a translated subreflector ---------------------
    def virtual_focus(self, T, nray=60):
        """Least-squares convergence point of rays Fp -> sub(shifted by T) -> reflected."""
        F1, F2 = add(self.F, T), add(self.Fp, T)
        lines = []
        for k in range(nray):
            ang = self.theta_e * (0.3 + 0.6 * ((k * 7) % nray) / nray)
            d = rotate_towards(self.feed_axis, ang, 2 * math.pi * k / nray)
            lo, hi = 1e-4, 10.0
            gfun = lambda t: math.dist(add(self.Fp, mul(d, t)), F1) + math.dist(add(self.Fp, mul(d, t)), F2) - 2 * self.a
            if gfun(lo) > 0:
                continue
            for _ in range(70):
                mid = 0.5 * (lo + hi)
                if gfun(mid) < 0: lo = mid
                else: hi = mid
            P = add(self.Fp, mul(d, lo))
            nrm = unit(add(unit(sub(P, F1)), unit(sub(P, F2))))
            r = sub(d, mul(nrm, 2 * dot(d, nrm)))
            lines.append((P, unit(r)))
        # solve sum (I - rr^T)(X - P) = 0
        Mx = [[0.0] * 3 for _ in range(3)]; bv = [0.0] * 3
        for P, r in lines:
            for i in range(3):
                for j in range(3):
                    mij = (1.0 if i == j else 0.0) - r[i] * r[j]
                    Mx[i][j] += mij
                    bv[i] += mij * P[j]
        # 3x3 solve (Cramer)
        def det(m):
            return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                    + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
        dm = det(Mx)
        X = []
        for k in range(3):
            mk = [row[:] for row in Mx]
            for i in range(3):
                mk[i][k] = bv[i]
            X.append(det(mk) / dm)
        return tuple(X)


def solve_design(D, psi_e_main, clearance, Ds_target, e_rng=(0.20, 0.50), g_rng=(5.0, 60.0)):
    """Mizugutch-constrained design: find (e, g) giving a circular feed cone of
    THETA_E about the Eq. (8-85) feed axis, then scale c for the sub size."""
    def score(e, g):
        o = OffsetGregorian(D, psi_e_main, clearance, e, g, 0.1)
        return abs(math.degrees(o.theta_e) - THETA_E) + 4 * math.degrees(o.circ_err), o
    best = None
    for i in range(31):
        e = e_rng[0] + (e_rng[1] - e_rng[0]) * i / 30
        for j in range(56):
            g = g_rng[0] + (g_rng[1] - g_rng[0]) * j / 55
            sc, o = score(e, g)
            if best is None or sc < best[0]:
                best = (sc, e, g)
    _, e, g = best
    de, dg = 0.01, 1.0
    for _ in range(40):
        improved = False
        for ee, gg in ((e + de, g), (e - de, g), (e, g + dg), (e, g - dg)):
            if 0.01 < ee < 0.95 and 0.5 < gg < 89:
                sc, _ = score(ee, gg)
                if sc < best[0]:
                    best = (sc, ee, gg); e, g = ee, gg; improved = True
        if not improved:
            de, dg = de / 2, dg / 2
    o = OffsetGregorian(D, psi_e_main, clearance, e, g, 0.1)
    c = 0.1 * Ds_target / o.Ds_major
    return OffsetGregorian(D, psi_e_main, clearance, e, g, c)


if __name__ == "__main__":
    for psie in (36.0, 40.0, 45.0):
        o = solve_design(0.8, psie, 0.05, 0.31)
        eta, p = o.efficiency()
        M = (1 + o.e) / (1 - o.e)
        beta = math.degrees(math.atan2(-o.v[0], -o.v[2]))
        alpha = math.degrees(o.alpha)
        print("psie %.0f f %.3f H %.3f e %.3f M %.3f g %.2f c %.4f theta_e %.2f circ %.3f deg  Ds %.0f x %.0f mm  eta %.1f%% intercept %.1f%%  Fp %s axis %s"
              % (psie, o.f, o.H, o.e, M, math.degrees(o.g), o.c, math.degrees(o.theta_e), math.degrees(o.circ_err),
                 1e3 * o.Ds_major, 1e3 * o.Ds_minor, 100 * eta, 100 * p, tuple(round(1e3 * x, 1) for x in o.Fp), tuple(round(x, 4) for x in o.feed_axis)))


# ---------------------------------------------------------------------------
# blockage / clearance checks
WALL = 0.003
WG_EXTRA = 0.060      # straight WC150 behind the cone
LINE_RUN = 0.40       # feed-line run (polariser, circulators) checked behind the horn


def horn_samples(o, slide_feed=0.0, n_ax=40, n_phi=24, include_line=True):
    """Points on the horn outer surface (and the feed-line run behind it)."""
    fp = feed()
    ax = o.feed_axis
    p1 = unit(cross(ax, (0.0, 1.0, 0.0))); p2 = cross(ax, p1)
    mouth = add(o.Fp, mul(ax, fp.pc + slide_feed))
    L_cone = 0.19865
    a_in = 0.01905
    pts = []
    total = L_cone + WG_EXTRA + (LINE_RUN if include_line else 0.0)
    for i in range(n_ax + 1):
        s = total * i / n_ax                      # distance back from the mouth
        if s <= L_cone:
            r = fp.a - (fp.a - a_in) * s / L_cone
        elif s <= L_cone + WG_EXTRA:
            r = a_in
        else:
            r = 0.05                              # assume ~100 mm envelope for polariser/circulators
        c = add(mouth, mul(ax, -s))
        for k in range(n_phi):
            ph = 2 * math.pi * k / n_phi
            pts.append(add(c, add(mul(p1, (r + WALL) * math.cos(ph)), mul(p2, (r + WALL) * math.sin(ph)))))
    return pts


def blocks(o, Q, margin=0.010):
    """Return a label if point Q obstructs a ray bundle, else None."""
    F = o.F
    d = sub(Q, F); dist = math.sqrt(dot(d, d))
    if dist < 1e-9:
        return "focus"
    w = mul(d, 1 / dist)
    # F -> main bundle
    if math.acos(max(-1, min(1, dot(w, o.u0)))) < o.psie + margin / max(dist, 0.05):
        # distance from F to the main surface along w
        lo, hi = 0.0, 3.0
        for _ in range(60):
            mid = 0.5 * (lo + hi); P = add(F, mul(w, mid))
            if P[2] > (P[0] ** 2 + P[1] ** 2) / (4 * o.f): lo = mid
            else: hi = mid
        if dist < lo:
            return "F->main rays"
    # sub -> F bundle
    if math.acos(max(-1, min(1, dot(w, mul(o.u0, -1.0))))) < o.psie + margin / max(dist, 0.05):
        _, t = o.sub_point_from_F(w)
        if dist < t:
            return "sub->F rays"
    # outgoing beam column above the main
    if (Q[0] - o.H) ** 2 + Q[1] ** 2 < (o.D / 2 + margin) ** 2 and Q[2] > (Q[0] ** 2 + Q[1] ** 2) / (4 * o.f):
        return "outgoing beam"
    # feed -> sub bundle (horn body behind the mouth cannot be inside it, check line run only)
    return None


def check(o, slide_feed=0.0, T=(0.0, 0.0, 0.0)):
    issues = {}
    for Q in horn_samples(o, slide_feed):
        b = blocks(o, Q)
        if b:
            issues[b] = issues.get(b, 0) + 1
    # subreflector (shifted by T) against the outgoing beam and F->main bundle
    for P in o.rim:
        Q = add(P, T)
        if (Q[0] - o.H) ** 2 + Q[1] ** 2 < (o.D / 2 + 0.01) ** 2:
            issues["sub in outgoing beam"] = issues.get("sub in outgoing beam", 0) + 1
    return issues


CLEARANCE_G = 0.15
DS_G = 0.31
PSIE_MAIN_G = 40.0


D_G = 0.85


def final_design(D=D_G):
    """Mizugutch design with a circular 32 deg feed cone (coarse grid + local refine)."""
    best = None
    for i in range(41):
        e = 0.30 + 0.15 * i / 40
        for j in range(41):
            g = 18.0 + 16.0 * j / 40
            o = OffsetGregorian(D, PSIE_MAIN_G, CLEARANCE_G, e, g, 0.1)
            sc = abs(math.degrees(o.theta_e) - THETA_E) + 4 * math.degrees(o.circ_err)
            if best is None or sc < best[0]:
                best = (sc, e, g)
    sc0, e, g = best
    de, dg = 0.002, 0.2
    for _ in range(30):
        moved = False
        for ee, gg in ((e + de, g), (e - de, g), (e, g + dg), (e, g - dg)):
            o = OffsetGregorian(D, PSIE_MAIN_G, CLEARANCE_G, ee, gg, 0.1)
            sc = abs(math.degrees(o.theta_e) - THETA_E) + 4 * math.degrees(o.circ_err)
            if sc < best[0]:
                best = (sc, ee, gg); e, g = ee, gg; moved = True
        if not moved:
            de, dg = de / 2, dg / 2
    o = OffsetGregorian(D, PSIE_MAIN_G, CLEARANCE_G, e, g, 0.1)
    c = 0.1 * DS_G / o.Ds_major
    return OffsetGregorian(D, PSIE_MAIN_G, CLEARANCE_G, e, g, c)


def focus_jacobian(o, d=0.005):
    F0 = o.virtual_focus((0.0, 0.0, 0.0))
    Jx = mul(sub(o.virtual_focus((d, 0.0, 0.0)), F0), 1 / d)
    Jz = mul(sub(o.virtual_focus((0.0, 0.0, d)), F0), 1 / d)
    return F0, Jx, Jz


def sub_motion_for(o, s, F0=None, Jx=None, Jz=None, iters=30, dang=0.0):
    """Sub translation T (xz-plane) that moves the virtual focus by s along the slide axis.
    Damped Newton with a finite-difference Jacobian re-evaluated each step."""
    target = add(o.F, mul(slide_axis(o, dang), s))
    T = [0.0, 0.0]
    d = 0.003
    for _ in range(iters):
        Fv = o.virtual_focus((T[0], 0.0, T[1]))
        r = sub(target, Fv)
        if math.hypot(r[0], r[2]) < 2e-4:
            break
        fx = mul(sub(o.virtual_focus((T[0] + d, 0.0, T[1])), Fv), 1 / d)
        fz = mul(sub(o.virtual_focus((T[0], 0.0, T[1] + d)), Fv), 1 / d)
        a11, a12, a21, a22 = fx[0], fz[0], fx[2], fz[2]
        det = a11 * a22 - a12 * a21
        dT0 = (r[0] * a22 - a12 * r[2]) / det
        dT1 = (a11 * r[2] - a21 * r[0]) / det
        step = math.hypot(dT0, dT1)
        lim = 0.02
        if step > lim:
            dT0, dT1 = dT0 * lim / step, dT1 * lim / step
        T = [T[0] + dT0, T[1] + dT1]
    Fv = o.virtual_focus((T[0], 0.0, T[1]))
    return (T[0], 0.0, T[1]), Fv


def focus_spread(o, T, Fv, nray=60):
    """RMS miss distance of reflected rays around the virtual focus (aberration)."""
    F1, F2 = add(o.F, T), add(o.Fp, T)
    tot, n = 0.0, 0
    for k in range(nray):
        ang = o.theta_e * (0.3 + 0.6 * ((k * 7) % nray) / nray)
        dd = rotate_towards(o.feed_axis, ang, 2 * math.pi * k / nray)
        lo, hi = 1e-4, 10.0
        gf = lambda t: math.dist(add(o.Fp, mul(dd, t)), F1) + math.dist(add(o.Fp, mul(dd, t)), F2) - 2 * o.a
        if gf(lo) > 0:
            continue
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            if gf(mid) < 0: lo = mid
            else: hi = mid
        P = add(o.Fp, mul(dd, lo))
        nrm = unit(add(unit(sub(P, F1)), unit(sub(P, F2))))
        r = unit(sub(dd, mul(nrm, 2 * dot(dd, nrm))))
        q = sub(Fv, P)
        perp = sub(q, mul(r, dot(q, r)))
        tot += dot(perp, perp); n += 1
    return math.sqrt(tot / n)


def slide_axis(o, dang_deg):
    ang = o.psi0 + math.radians(dang_deg)
    return (math.sin(ang), 0.0, -math.cos(ang))


def walk_free_angle(o):
    """Virtual-focus move direction (offset from psi0, deg) with zero beam walk at 10 m."""
    xg = [(i - 20) * 0.05 for i in range(41)]
    def cx(dang):
        xs, ys, A, h = o.aperture_field(mul(slide_axis(o, dang), 0.15))
        m = fresnel_map(xs, ys, A, h, 10.0, [o.H + x for x in xg], [0.0])
        v = [r[0] for r in m]
        return sum(x * w for x, w in zip(xg, v)) / sum(v)
    lo, hi = 0.0, 20.0
    flo = cx(lo)
    for _ in range(14):
        mid = 0.5 * (lo + hi); fm = cx(mid)
        if (fm > 0) == (flo > 0): lo, flo = mid, fm
        else: hi = mid
    return 0.5 * (lo + hi)


def sweep_g(o, P_src, ranges, slides, dang=0.0):
    from reflector_design.design.offset_reflector import EXTRA_DB
    feff = 1 / (4 * math.tan(math.radians(THETA_E) / 2))
    diff = diffraction_loss_db(DS_G / LAM, feff, 18)
    extra = EXTRA_DB + surface_loss_db(0.3e-3, LAM, 0.85) + diff
    lossf = 10 ** (-extra / 10)
    p_horn_max = P_src * 10 ** (-LINE_DB / 10)
    X, Y = rect_points(o.H)
    ua = slide_axis(o, dang)
    fields = {s: o.aperture_field(mul(ua, s)) for s in slides}
    rows = []
    for R in ranges:
        best = None
        for s, (xs, ys, A, h) in fields.items():
            m = fresnel_map(xs, ys, A, h, R, X, Y)
            vals = [lossf * v for r in m for v in r]
            ev = eval_cells(vals, p_horn_max)
            key = (round(ev['f_band'], 6), ev['p_rect'])
            if best is None or key > best[0]:
                best = (key, s, ev, m)
        _, s, ev, m = best
        tot = sum(v for r in m for v in r)
        cxo = sum(X[i] * v for i, r in enumerate(m) for v in r) / tot - o.H
        rows.append(dict(range_m=R, virtual_slide_mm=round(1e3 * s, 1), inband_pct=round(100 * ev['f_band'], 1),
                         source_W=round(ev['p_horn'] * 10 ** (LINE_DB / 10), 1), rectenna_W=round(ev['p_rect'], 1),
                         s_min=round(ev['s_min'], 1), s_max=round(ev['s_max'], 1), centroid_x_mm=round(1e3 * cxo, 1)))
    return rows, extra
