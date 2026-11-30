"""SMA near-field holography benchmark: a 6 m Cassegrain refocused on a 92.4 GHz tower transmitter at R = 250 m by an
AXIAL SUBREFLECTOR SHIFT (the refocus mechanism of our designs). Sources: SMA memos 85/86/102/116/147, Sridharan et
al. (URSI 2002), astro-ph/0606514; note literature/fem_benchmarks/nearfield/holography_sma_1996.md.

Published (memo ray traces with BEAM4, computed, not measured): the tightest geometric focus at the feed with the
subreflector moved about 40 mm (traces at 35 / 40 / 45 mm; 39 mm used), i.e. 40 +- 2.5 mm.

Geometry from the memos: D = 6.0 m, f = 2.52 m (f/D 0.42), magnification M = 33.33, Cassegrain focus to sub vertex
4.847 m, prime focus to sub vertex 145.4 mm (so a + c = 4.847, c - a = 0.1454), sub diameter 0.35 m, ~11 dB edge taper.
The package's own Cassegrain geometry (beamdesign.geometries.cassegrain.CassGeom, built from these numbers) moves the
sub; two focus criteria:
  spot   reverse rays from the tower (main-dish radii 0.75-3 m, as plotted in the memo) through the main dish and the
         moved sub to the fixed feed plane: the extent (largest crossing radius, what a ray plot shows) and the
         area-weighted rms radius; the memo does not define its "tightest focus", and rms with rays uniform in radius
         gives 36.4 mm instead, so the target is matched to its 5 mm trace spacing
  path   forward rays (CassGeom.trace) from the feed through the moved sub and the main dish to the tower: the
         illumination-weighted rms path error (the criterion that matters for a coherent beam)
and the paraxial estimate (f^2 / (R - f)) / (1 + 1 / M^2) for comparison.

    python -m validation.sma_holography      -> validation/sma_holography.json
"""
import json, math, os
import numpy as np
from reflector_design.beamdesign.geometries.cassegrain import CassGeom

D, FD, M = 6.0, 0.42, 33.33
A_PLUS_C, C_MINUS_A = 4.847, 0.1454
R_TOWER = 250.0                        # from the main-dish vertex
TAPER_DB = 11.0
PUBLISHED_SPOT_MM = (37.5, 42.5)


def build():
    c = (A_PLUS_C + C_MINUS_A) / 2
    psi0 = 2 * math.atan(1 / (4 * FD))
    e = (M + 1) / (M - 1)
    lo, hi = 0.1, math.degrees(psi0) - 0.1                  # e = sin((psi0 + t)/2) / sin((psi0 - t)/2), solve for t
    for _ in range(100):
        t = (lo + hi) / 2
        ee = math.sin((psi0 + math.radians(t)) / 2) / math.sin((psi0 - math.radians(t)) / 2)
        lo, hi = (t, hi) if ee < e else (lo, t)
    return CassGeom(D, FD, (lo + hi) / 2, c)


def path_rms(geo, dz, n=600):
    q = TAPER_DB / (-20 * math.log10(math.cos(geo.theta0)))
    rows = []
    for th in np.linspace(1e-4, geo.theta0, n):
        pl = []
        if geo.trace(th, dz, path=pl) is None:
            continue
        (r0, z0), (r1, z1), (r2, z2) = pl[0], pl[1], pl[2]
        L = math.hypot(r1 - r0, z1 - z0) + math.hypot(r2 - r1, z2 - z1) + math.hypot(r2, R_TOWER - z2)
        rows.append((L, math.cos(th) ** (2 * q) * math.sin(th)))      # feed power per d(theta)
    L, w = np.array(rows).T
    e = L - np.sum(w * L) / np.sum(w)
    return math.sqrt(np.sum(w * e * e) / np.sum(w)), float(e.max() - e.min())


def spot(geo, dz, n=46):
    """Reverse rays tower -> main dish -> moved sub -> feed plane, rays uniform in aperture area over r = 0.75-3 m:
    (extent, rms) of the crossing radii."""
    f, zc, a2, b2 = geo.f, geo.z_hc + dz, geo.a ** 2, geo.b ** 2
    xs = []
    for r in np.sqrt(np.linspace(0.75 ** 2, 3.0 ** 2, n)):
        P = np.array([r, r * r / (4 * f)])
        d = P - np.array([0.0, R_TOWER]); d /= np.linalg.norm(d)
        nv = np.array([-r / (2 * f), 1.0]); nv /= np.linalg.norm(nv)
        d = d - 2 * (d @ nv) * nv                                       # off the paraboloid, towards the sub
        A = d[1] ** 2 / a2 - d[0] ** 2 / b2
        B = 2 * (P[1] - zc) * d[1] / a2 - 2 * P[0] * d[0] / b2
        C = (P[1] - zc) ** 2 / a2 - P[0] ** 2 / b2 - 1
        disc = B * B - 4 * A * C
        ts = [t for t in ((-B - math.sqrt(disc)) / (2 * A), (-B + math.sqrt(disc)) / (2 * A))
              if t > 1e-9 and P[1] + t * d[1] > zc] if disc >= 0 else []
        if not ts:
            continue
        Q = P + min(ts) * d
        m = np.array([-2 * Q[0] / b2, 2 * (Q[1] - zc) / a2]); m /= np.linalg.norm(m)
        d2 = d - 2 * (d @ m) * m
        xs.append(Q[0] + (geo.z_feed - Q[1]) / d2[1] * d2[0])          # crossing of the feed plane
    xs = np.abs(np.array(xs))
    return float(xs.max()), float(math.sqrt(np.mean(xs ** 2)))


def main():
    geo = build()
    dzs = np.arange(0.0, 0.0601, 0.0002)
    sp = np.array([spot(geo, dz) for dz in dzs])
    path = [path_rms(geo, dz) for dz in dzs]
    i, k, j = int(np.argmin(sp[:, 0])), int(np.argmin(sp[:, 1])), int(np.argmin([p[0] for p in path]))
    par = geo.f ** 2 / (R_TOWER - geo.f) / (1 + 1 / M ** 2)
    res = dict(geometry=dict(D=D, f=geo.f, M=round(geo.M, 3), e=round(geo.e, 5), theta0_deg=round(math.degrees(geo.theta0), 3),
                             sub_diameter_m=round(geo.Ds, 4), a=round(geo.a, 4), c=round(geo.c, 4)),
               R_m=R_TOWER, published_spot_optimum_mm=PUBLISHED_SPOT_MM,
               spot_extent_optimum_mm=round(1e3 * dzs[i], 1), spot_rms_optimum_mm=round(1e3 * dzs[k], 1),
               spot_rms_at_optimum_mm=round(1e3 * sp[k, 1], 1),
               path_optimum_mm=round(1e3 * dzs[j], 1), path_rms_at_optimum_mm=round(1e3 * path[j][0], 3),
               path_pp_at_optimum_mm=round(1e3 * path[j][1], 3), paraxial_mm=round(1e3 * par, 2))
    print(json.dumps(res))
    json.dump(res, open(os.path.join("validation", "sma_holography.json"), "w"), indent=1)
    return res


if __name__ == "__main__":
    main()
