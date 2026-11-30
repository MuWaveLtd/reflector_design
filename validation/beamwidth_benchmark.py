"""Benchmark the reflector models' far-field beams against published radio-telescope beamwidths.

The half-power beamwidth of a reflector, in units of lambda/D, is set by its aperture illumination, mainly the
edge taper. Published references (all online):
  * Green Bank Telescope (GBT, 100 m offset Gregorian, Mizuguchi-compensated, unblocked): measured FWHM
    ~12.60'/f_GHz with Gregorian feeds of 14 +- 2 dB edge taper, i.e. HPBW = 1.222 lambda/D; the observatory's
    resolution formula is FWHM = (1.02 + 0.0135 Te_dB) lambda/D. GBT Proposer's Guide, Table 1 and Sec. 4.1.1,
    https://www.gb.nrao.edu/scienceDocs/GBTpg.pdf
  * Goldsmith, Quasioptical Systems (IEEE Press 1998): HPBW = (1.02 + 0.0135 Te_dB) lambda/D for an unblocked
    aperture with Gaussian illumination of edge taper Te.
  * ALMA 12 m (Cassegrain, f/D 0.4, 0.75 m subreflector blockage, design edge taper 12 dB): measured primary
    beam FWHM ~1.13 lambda/D, which ALMA notes matches a 10 dB (not 12 dB) taper with the 0.75 m blockage.
    https://help.almascience.org/kb/articles/what-primary-beam-does-casa-use-for-alma-12-m-antennas-and-what-is-the-actual-alma-12-m-antenn
The model beams are computed from each model's own GO aperture field (the field the near-field code
propagates), in the far field (no Fresnel phase), and their HPBW is compared with these.

The edge taper Te in the references is the total illumination at the rim (feed pattern plus spherical
spreading). Here it is the feed taper plus the spreading of the equivalent paraboloid, 40 log10 sec(theta0/2)
(the Gregorian and Cassegrain both map the feed cone onto the aperture like a paraboloid of feed half-angle
theta0); for the single offset paraboloid it is computed at the four rim points from |A| ~ sqrt(U(theta))/rho.

    python validation/beamwidth_benchmark.py
"""
import contextlib, math, pathlib, sys

from reflector_design.beamdesign.geometries import cassegrain as cg, offset as of
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from reflector_design.beamdesign import em
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign.geometries.common import axisym_rays

F, D = 5.79e9, 3.0


@contextlib.contextmanager
def no_clearance_check():
    """The horn-size packaging check is irrelevant to the illumination being tested; disable it only here (a
    module-level patch leaked into every later og.make in the same process, e.g. the test suite)."""
    saved = og.clearance_issues
    og.clearance_issues = lambda *args, **kw: False      # any signature (evaluate passes geo, fp, T)
    try:
        yield
    finally:
        og.clearance_issues = saved


def goldsmith(te_db):
    return 1.02 + 0.0135 * te_db


def hpbw(us, p):
    """Full width at half maximum of a sampled power pattern p(u) (u = sin theta), about its peak."""
    p = np.asarray(p) / max(p)
    i0 = int(np.argmax(p))
    r = next(i for i in range(i0, len(p)) if p[i] < 0.5)
    l = next(i for i in range(i0, -1, -1) if p[i] < 0.5)
    ur = us[r - 1] + (p[r - 1] - 0.5) / (p[r - 1] - p[r]) * (us[r] - us[r - 1])
    ul = us[l + 1] - (p[l + 1] - 0.5) / (p[l + 1] - p[l]) * (us[l + 1] - us[l])
    return math.asin(ur) - math.asin(ul)


def planar_k(field):
    """HPBW / (lambda/D) in the x (offset) and y planes for a 2-D aperture field (xs, ys, A, h)."""
    k = em.cfg.k
    xs, ys, A = np.asarray(field[0]), np.asarray(field[1]), np.asarray(field[2])
    us = np.linspace(-2.5, 2.5, 2001) * em.cfg.lam / D
    ex = np.exp(1j * k * np.outer(us, xs)) @ A.sum(axis=1)       # cut along x (phi = 0)
    ey = np.exp(1j * k * np.outer(us, ys)) @ A.sum(axis=0)       # cut along y (phi = 90)
    unit = em.cfg.lam / D
    return hpbw(us, np.abs(ex) ** 2) / unit, hpbw(us, np.abs(ey) ** 2) / unit


def axisym_k(rays):
    k = em.cfg.k
    r = np.array([v[0] for v in rays])
    w = np.array([v[1] for v in rays])
    us = np.linspace(-2.5, 2.5, 2001) * em.cfg.lam / D
    e = em.j0_np(k * np.outer(np.abs(us), r)) @ w
    return hpbw(us, np.abs(e) ** 2) / (em.cfg.lam / D)


def offset_edge_taper(geo, fp):
    """Mean rim illumination (dB below the aperture centre) of the single offset paraboloid, |A| ~ sqrt(U)/rho."""
    def amp(x, y):
        z = geo.surface_z(x, y)
        vx, vy, vz = x, y, z - geo.f
        rho = math.sqrt(vx * vx + vy * vy + vz * vz)
        th = math.acos((vx * geo.u[0] + vz * geo.u[2]) / rho)
        return math.sqrt(fp.co_pow(th)) / rho
    a, H = geo.D / 2, geo.H
    c = amp(H, 0.0)
    return sum(-20 * math.log10(amp(x, y) / c) for x, y in ((H - a, 0), (H + a, 0), (H, a), (H, -a))) / 4


def run():
    with no_clearance_check():
        return _run()


def _run():
    em.set_frequency(F)
    spec = Spec(power_w=200.0, freq_hz=F, distances_m=[100.0], antenna="offset_gregorian", horn_search=False).validate()
    out = []
    for taper in (8, 10, 12, 14, 16, 18, 20):
        sp = 40 * math.log10(1 / math.cos(math.radians(32.0) / 2))
        # offset Gregorian (Mizuguchi), feed cone 32 deg
        geo, fp, info = og.make(spec, D, (32.0, float(taper), 0.12))
        kx, ky = planar_k(geo.aperture_field((0.0, 0.0, 0.0), n=160))
        out.append(("offset_gregorian", taper, taper + 40 * math.log10(1 / math.cos(geo.theta_e / 2)), kx, ky, 0.0))
        # single offset paraboloid, rim cone 32 deg, no CP squint (beam on the aperture normal)
        geo, fp, info = of.make(spec, D, (32.0, float(taper), 0.12))
        kx, ky = planar_k(geo.aperture_field(fp, 0.0, n=160, squint=False))
        out.append(("offset", taper, offset_edge_taper(geo, fp), kx, ky, 0.0))
        # raised Cassegrain, f/D 0.40 (ALMA), with and without the sub/feed blockage
        built = cg.make_raised(spec, D, "equal_blockage", 0.0, 32.0, float(taper), 0.12, 0.40)
        geo, fp, info = built
        rb, _ = cg._block(geo, fp, info["z_mouth"])
        for blk in (rb, 0.0):
            rays = axisym_rays(lambda th: geo.trace(th, 0.0), fp, geo.theta0 * 1.3, blk, nray=1500)
            kk = axisym_k(rays)
            out.append(("cassegrain" + ("" if blk else " (no blockage)"), taper, taper + sp, kk, kk, 2 * blk / D))
    # ALMA-like: f/D 0.40, blockage 0.75 m / 12 m = 0.0625 D, total edge taper 10 and 12 dB
    sp = 40 * math.log10(1 / math.cos(math.radians(32.0) / 2))
    for te in (10.0, 12.0):
        geo, fp, info = cg.make_raised(spec, D, "equal_blockage", 0.0, 32.0, te - sp, 0.12, 0.40)
        rays = axisym_rays(lambda th: geo.trace(th, 0.0), fp, geo.theta0 * 1.3, 0.0625 * D / 2, nray=1500)
        kk = axisym_k(rays)
        out.append(("cassegrain (ALMA blockage)", round(te - sp, 1), te, kk, kk, 0.0625))
    return out


def main():
    rows = run()
    print("HPBW in units of lambda/D (D = %.1f m, %.2f GHz, %.0f lambda); Te = total edge illumination (dB)" % (D, F / 1e9, D / em.cfg.lam))
    print("%-28s %6s %6s %8s %8s %10s %8s" % ("model", "feed", "Te", "k_x", "k_y", "Goldsmith", "block"))
    for m, t, te, kx, ky, b in rows:
        print("%-28s %6.1f %6.2f %8.3f %8.3f %10.3f %8.3f" % (m, t, te, kx, ky, goldsmith(te), b))
    print("\nGBT measured: 12.60'/f_GHz at Te 14 +- 2 dB -> k = %.3f (100 m, unblocked offset Gregorian)"
          % (12.60 / 60 * math.pi / 180 / (0.299792458 / 100)))
    print("ALMA measured: k ~ 1.13 (12 m Cassegrain, f/D 0.4, blockage 0.0625 D, design taper 12 dB)")


if __name__ == "__main__":
    main()
