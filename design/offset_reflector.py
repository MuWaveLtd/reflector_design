"""Offset-fed paraboloid (Milligan Sec. 8-11): exact 3-D geometry, feed
placement, aperture field, 2-D Fresnel near field over the 1 m x 1 m
rectenna, and feed-slide focus search.

Coordinates (metres, HFSS uses mm):
  paraboloid  z = (x^2 + y^2) / (4 f), vertex at origin, focus F = (0, 0, f)
  aperture    circle of diameter D centred at (H, 0) in the xy-plane, H = D' + D/2
  beam        travels +z; the rectenna is centred on x = H, y = 0 at z = z_ap + R
  feed        phase centre at F, pointing along the rim-cone axis psi0 from -z
              towards +x (Eq. 8-35), so the rim is a circular cone of half-angle
              psi_e = 32 deg about the feed axis (equal -18 dB taper all round)
Aperture field from GO: power density on the aperture = U(theta) / rho^2
(rho = focus-to-dish distance, dA = rho^2 dOmega for a paraboloid, Sec. 8-2).
Focus control: the horn slides by d along a fixed direction through the focus
(default: its own pointing axis psi0; + = towards the dish). Axial defocus along
the parent-paraboloid axis is avoided: on an offset aperture it adds a linear
phase (beam walk). The incident spherical wave from the moved phase centre F'
sets amplitude sqrt(U(theta'))/rho' and the path |P - F'| + (z_ap - z_P) sets
the aperture phase (Sec. 8-4).
"""
import math, cmath, json, os
from reflector_design.design.rfmath import LAM, K, db10
from reflector_design.design.cassegrain import FeedPattern, horn_for_taper
from reflector_design.design.tables import surface_loss_db
from reflector_design.design.offset_geometry import offset_design
import reflector_design.design.txline as txline

ROOT = os.path.dirname(os.path.abspath(__file__)) + "/.."
PSI_E = 32.0
TAPER = 18.0
LINE_DB = txline.budget()[1][1]
EXTRA_DB = surface_loss_db(0.5e-3, LAM) + 0.03 + 0.05      # surface, horn ohmic, feed support arm
NAP = 64                                                     # aperture grid per side
NREC = 20                                                    # rectenna cells per side (1 m)
S_LO, S_HI = 25.0, 35.0

_FEED = None


def feed():
    global _FEED
    if _FEED is None:
        _FEED = FeedPattern(horn_for_taper(PSI_E, -TAPER, 0.12), 0.12)
    return _FEED


WALL = 0.003
MARGIN = 0.010   # horn mouth must stay this far outside the reflected-beam column


class OffsetReflector:
    def __init__(self, D, clearance=0.10):
        g = offset_design(D, clearance, PSI_E)
        self.g = g
        self.D, self.f, self.H = D, g["f"], g["H"]
        self.psi0 = math.radians(g["psi0_deg"])
        # feed axis unit vector (from focus towards the dish)
        self.ax = (math.sin(self.psi0), 0.0, -math.cos(self.psi0))
        self.z_ap = g["rim_z_high"]                      # aperture plane = highest rim point
        fp = feed()
        self.pc = fp.pc

    def surface_z(self, x, y):
        return (x * x + y * y) / (4 * self.f)

    def max_slide(self, which="psi0"):
        """Largest slide towards the dish that keeps the horn mouth outside the
        reflected beam column x >= H - D/2 (mouth rim incl. wall + MARGIN)."""
        fp = feed()
        u = self.slide_dir(which)
        perp = math.cos(self.psi0)          # in-plane extent of the mouth rim along x
        x_lim = self.H - self.D / 2 - MARGIN
        return (x_lim - (fp.a + WALL) * perp) / u[0] - fp.pc

    def slide_dir(self, which="psi0"):
        ang = self.psi0 if which == "psi0" else math.radians(self.g["feed_tilt_psif_deg"])
        return (math.sin(ang), 0.0, -math.cos(ang))

    def aperture_field(self, d_feed=0.0, n=NAP, which="psi0"):
        """Return (xs, ys, A[i][j] complex) on an n x n grid covering the
        aperture circle; |A|^2 in W/m^2 per watt of feed power."""
        fp = feed()
        a = self.D / 2
        h = self.D / n
        xs = [self.H - a + (i + 0.5) * h for i in range(n)]
        ys = [-a + (j + 0.5) * h for j in range(n)]
        F = (0.0, 0.0, self.f)
        u = self.slide_dir(which)
        Fd = (d_feed * u[0], 0.0, F[2] + d_feed * u[2])
        A = []
        for x in xs:
            row = []
            for y in ys:
                if (x - self.H) ** 2 + y * y > a * a:
                    row.append(0j)
                    continue
                z = self.surface_z(x, y)
                vx, vy, vz = x - Fd[0], y - Fd[1], z - Fd[2]
                rho = math.sqrt(vx * vx + vy * vy + vz * vz)
                cth = (vx * self.ax[0] + vy * self.ax[1] + vz * self.ax[2]) / rho
                th = math.acos(max(-1.0, min(1.0, cth)))
                U = fp.co_pow(th) / (2 * math.pi)        # W/sr per W of feed power (co-pol)
                amp = math.sqrt(U) / rho
                L = math.sqrt((x - Fd[0]) ** 2 + (y - Fd[1]) ** 2 + (z - Fd[2]) ** 2) + (self.z_ap - z)
                row.append(amp * cmath.exp(-1j * K * L))
            A.append(row)
        return xs, ys, A, h

    def efficiency(self):
        xs, ys, A, h = self.aperture_field(0.0)
        s = sum(sum(r) for r in A) * h * h
        p = sum(sum(abs(v) ** 2 for v in r) for r in A) * h * h
        eta = abs(s) ** 2 / (math.pi * (self.D / 2) ** 2)
        return eta, p


def fresnel_map(xs, ys, A, h, R, X, Y):
    """Power density per W on points X (list) x Y (list) at range R."""
    ex = [[cmath.exp(-1j * K * (xo - xp) ** 2 / (2 * R)) for xp in xs] for xo in X]
    ey = [[cmath.exp(-1j * K * (yo - yp) ** 2 / (2 * R)) for yp in ys] for yo in Y]
    # T[i'][yo] = sum_j' A[i'][j'] ey[yo][j']
    T = [[sum(a * e for a, e in zip(Ai, eyo)) for eyo in ey] for Ai in A]
    c = (K / (2 * math.pi * R)) * h * h
    out = []
    for exo in ex:
        row = []
        for jo in range(len(Y)):
            s = 0j
            for e, Ti in zip(exo, T):
                s += e * Ti[jo]
            row.append(abs(c * s) ** 2)
        out.append(row)
    return out


def rect_points(cx, n=NREC, side=1.0):
    X = [cx - side / 2 + (i + 0.5) * side / n for i in range(n)]
    Y = [-side / 2 + (j + 0.5) * side / n for j in range(n)]
    return X, Y


def eval_cells(vals, p_max):
    """vals: density per W at the horn for every rectenna cell."""
    s = sorted(vals)
    n = len(s)
    best = None
    j = 0
    for i in range(n):
        if s[i] <= 0:
            continue
        p = S_LO / s[i]
        if p > p_max:
            continue
        while j < n and s[j] <= s[i] * (S_HI / S_LO) * (1 + 1e-12):
            j += 1
        if best is None or (j - i) > best[0] or ((j - i) == best[0] and p > best[1]):
            best = (j - i, p)
    if best is None:
        cnt, p = 0, p_max
    else:
        cnt, p = best
    S = [p * v for v in s]
    return dict(f_band=cnt / n, p_horn=p, s_min=S[0], s_max=S[-1], p_rect=sum(S) / n)


CLEARANCE = 0.20   # lower-rim clearance chosen so the horn can slide ~170 mm towards the dish


def sweep(D, P_src, ranges, shifts, which="psi0", clearance=CLEARANCE):
    o = OffsetReflector(D, clearance)
    shifts = [d for d in shifts if d <= o.max_slide(which) + 1e-9]
    lossf = 10 ** (-EXTRA_DB / 10)
    p_horn_max = P_src * 10 ** (-LINE_DB / 10)
    X, Y = rect_points(o.H)
    fields = {d: o.aperture_field(d, which=which) for d in shifts}
    rows = []
    for R in ranges:
        best = None
        for d, (xs, ys, A, h) in fields.items():
            m = fresnel_map(xs, ys, A, h, R, X, Y)
            vals = [lossf * v for r in m for v in r]
            e = eval_cells(vals, p_horn_max)
            key = (round(e['f_band'], 6), e['p_rect'])
            if best is None or key > best[0]:
                best = (key, d, e, m)
        _, d, e, m = best
        # beam centroid offset (x) over the square at the chosen setting
        tot = sum(v for r in m for v in r)
        cxo = sum(X[i] * v for i, r in enumerate(m) for v in r) / tot - o.H
        rows.append(dict(range_m=R, feed_slide_mm=round(1e3 * d, 1), inband_pct=round(100 * e['f_band'], 1),
                         source_W=round(e['p_horn'] * 10 ** (LINE_DB / 10), 1), rectenna_W=round(e['p_rect'], 1),
                         s_min=round(e['s_min'], 1), s_max=round(e['s_max'], 1), centroid_x_mm=round(1e3 * cxo, 1)))
    return o, rows


if __name__ == "__main__":
    for D in (0.8, 1.2):
        o = OffsetReflector(D)
        eta, p = o.efficiency()
        print("D %.1f f %.4f H %.3f psi0 %.2f  aperture eff %.1f%% (excl. extra %.2f dB), intercepted %.1f%%"
              % (D, o.f, o.H, math.degrees(o.psi0), 100 * eta, EXTRA_DB, 100 * p))


def run_all():
    shifts = [round(-0.100 + 0.005 * i, 3) for i in range(61)]          # -100 .. +200 mm (blockage-limited)
    ranges = [5, 7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25]
    out = {}
    for name, D, P in (("offset_D800", 0.8, 200.0), ("offset_D1200", 1.2, 100.0)):
        o, rows = sweep(D, P, ranges, shifts)
        out[name] = dict(D=D, P=P, rows=rows)
        print(name)
        for r in rows:
            print("  ", r)
    return out
