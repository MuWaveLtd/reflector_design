"""Compare subreflector / dual-reflector architectures on the 1 m^2 rectenna
metric. Every geometry is reduced to the GO mapping it imposes between feed
angle theta and aperture radius r (Milligan Eq. 8-84 / 8-110):

    G_f(theta) sin(theta) d(theta) = P(r) r dr

so the same horn family, loss model, focus search and rectenna evaluation
apply to all of them.

  cass    classical Cassegrain (hyperboloid, Sec. 8-13): r = 2 f_e tan(theta/2),
          scattered central blockage max(Ds/2, horn shadow) (Fig. 8-15)
  ade     ring-focus / displaced-axis Gregorian, crossed rays (Sec. 8-16):
          feed boresight -> rim; non-excited hole r < 90 mm  [current design]
  adc     displaced-axis, non-crossed (Sec. 8-16 'other two cases'):
          feed boresight -> inner edge; hole r < 90 mm
  offset  offset Gregorian (Sec. 8-17): r = 2 f_e tan(theta/2), no blockage
  offset1 offset single paraboloid (Sec. 8-11): same mapping, no subreflector
          (no diffraction loss), feed moved for focus
  shaped  dual shaped reflector (Sec. 8-20.4): any aperture power P(r);
          here a truncated Gaussian family, no blockage (offset shaped)

Focusing is applied as an ideal quadratic aperture phase k c r^2 / 2 (the
first-order effect of the subreflector/horn shifts used in rectenna_study.py);
the ring-focus case is cross-checked against its full ray-traced result.
"""
import math, cmath, json, os, sys
from multiprocessing import Pool
from reflector_design.design.rfmath import LAM, K, j0, db10
from reflector_design.design.cassegrain import FeedPattern, horn_for_taper, Cassegrain
from reflector_design.design.ringfocus import RingFocus
from reflector_design.design.tables import diffraction_loss_db, surface_loss_db
import reflector_design.design.rectenna_study as rs
import reflector_design.design.txline as txline

THETA0 = 32.0
T0 = math.radians(THETA0)
RV = 0.090
DISHES = [0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2]
RANGES = rs.RANGES
TAPERS = [10, 14, 18, 22]
GAUSS_EDGE_DB = [0, 4, 8, 12, 16, 20]             # shaped: aperture edge power taper
CURV = [round(-0.40 + 0.02 * i, 3) for i in range(41)]   # 1/m
NR = 170
LINE_DB = txline.budget()[1][1]
SURF = surface_loss_db(0.5e-3, LAM) + surface_loss_db(0.3e-3, LAM, 0.85)
FEFF = 1 / (4 * math.tan(T0 / 2))

_FEEDS = {}


def feed(taper):
    if taper not in _FEEDS:
        _FEEDS[taper] = FeedPattern(horn_for_taper(THETA0, -taper, 0.12), 0.12)
    return _FEEDS[taper]


def cass_blockage(D, fp):
    """Ds that equalises sub and feed-shadow blockage (Sec. 8-13.1), f/D 0.35."""
    best = None
    for i in range(20, 121):
        Ds = i * 0.005
        try:
            c = Cassegrain(D, 0.35, THETA0, Ds)
        except Exception:
            continue
        z_ap = c.z_feed + fp.pc
        rr = fp.a + 0.003
        if c.f - z_ap <= 0:
            continue
        alpha = math.atan(rr / (c.f - z_ap))
        rb = max(Ds / 2, 2 * c.f * math.tan(alpha / 2), rr)
        if best is None or rb < best[0]:
            best = (rb, Ds)
    return best


def mapping(geom, D, taper):
    """Return (theta(r) function, r_lo, r_hi, blocked_radius, Ds, struts_dB)."""
    a = D / 2
    tt = math.tan(T0 / 2)
    if geom == "offset1":
        th = lambda r: 2 * math.atan(r / a * tt)
        return th, 0.0, a, 0.0, None, 0.05
    if geom in ("cass", "offset"):
        th = lambda r: 2 * math.atan(r / a * tt)
        if geom == "cass":
            rb, Ds = cass_blockage(D, feed(taper))
            return th, 0.0, a, rb, Ds, 0.15
        return th, 0.0, a, 0.0, max(0.35 * D, 0.18), 0.05
    if geom == "adc":
        th = lambda r: 2 * math.atan((r - RV) / (a - RV) * tt)
        return th, RV, a, 0.0, 0.18, 0.15
    if geom == "ade":
        g = RingFocus(D, 0.25 * D, THETA0, 2 * RV)
        tab = []
        n = 400
        for i in range(n + 1):
            t = T0 * i / n
            res = g.trace(max(t, 1e-6))
            if res:
                tab.append((res[0], t))
        tab.sort()
        def th(r):
            if r <= tab[0][0]:
                return tab[0][1]
            for (r1, t1), (r2, t2) in zip(tab, tab[1:]):
                if r1 <= r <= r2:
                    return t1 + (t2 - t1) * (r - r1) / (r2 - r1)
            return tab[-1][1]
        return th, tab[0][0], tab[-1][0], 0.0, 0.18, 0.15
    raise ValueError(geom)


def aperture(geom, D, param):
    """Uniform r-grid aperture: list of (r, A*r*dr) real weights, plus loss dB
    (everything outside the aperture model) and descriptive info."""
    a = D / 2
    if geom == "shaped":
        fp = feed(18)
        pw = fp.frac_within(THETA0)                 # co-pol power reaching the aperture
        alpha = param / 10 * math.log(10) / 2       # edge POWER taper param dB
        dr = a / NR
        rows = [((i + 0.5) * dr, math.exp(-alpha * ((i + 0.5) * dr / a) ** 2)) for i in range(NR)]
        norm = sum(v * v * 2 * math.pi * r * dr for r, v in rows)
        scale = math.sqrt(pw / norm)
        w = [(r, scale * v * r * dr) for r, v in rows]
        Ds = max(0.35 * D, 0.18)
        loss = diffraction_loss_db(Ds / LAM, FEFF, 18) + 0.05 + SURF + 0.03
        return w, loss, dict(Ds=Ds, block=0.0)
    fp = feed(param)
    th, r_lo, r_hi, rb, Ds, strut = mapping(geom, D, param)
    dr = (r_hi - r_lo) / NR
    w = []
    for i in range(NR):
        r = r_lo + (i + 0.5) * dr
        if r < rb:
            continue
        t1, t2 = th(r - dr / 2), th(r + dr / 2)
        dth = abs(t2 - t1)
        p = fp.co_pow(0.5 * (t1 + t2)) * math.sin(0.5 * (t1 + t2)) * dth   # power in annulus
        A = math.sqrt(p / (2 * math.pi * r * dr))
        w.append((r, A * r * dr))
    diff = 0.0 if Ds is None else diffraction_loss_db(Ds / LAM, FEFF, param)
    loss = diff + strut + surface_loss_db(0.5e-3, LAM) + 0.03 if Ds is None else diff + strut + SURF + 0.03
    return w, loss, dict(Ds=Ds, block=rb)


def far_eff(w, D):
    s = sum(x for _, x in w) * 2 * math.pi
    return abs(s) ** 2 / (math.pi * (D / 2) ** 2)


def run_case(args):
    geom, D, param = args
    w, loss, info = aperture(geom, D, param)
    lossf = 10 ** (-loss / 10)
    eta = far_eff(w, D) * lossf
    out = []
    for R in RANGES:
        q = K / R
        # kernel per rho: J0 and Fresnel phase, shared by every curvature
        kern = [[j0(q * rho * r) for r, _ in w] for rho in rs.RHOS]
        fres = [cmath.exp(-1j * K * r * r / (2 * R)) for r, _ in w]
        best = {}
        for c in CURV:
            ap = [x * f * cmath.exp(1j * K * c * r * r / 2) for (r, x), f in zip(w, fres)]
            prof = []
            for kr in kern:
                s = 0j
                for kk, v in zip(kr, ap):
                    s += kk * v
                prof.append(lossf * abs(q * s) ** 2)
            for P in rs.SOURCES:
                m = rs.rectenna_eval(prof, P * 10 ** (-LINE_DB / 10))
                key = (round(m['f_band'], 6), m['p_rect'])
                if P not in best or key > best[P][0]:
                    best[P] = (key, c, m, prof[0])
        for P, (_, c, m, pk) in best.items():
            out.append(dict(geom=geom, D=D, param=param, R=R, P=P, curv=c, f_band=m['f_band'],
                            p_rect=m['p_rect'], p_src=m['p_horn'] * 10 ** (LINE_DB / 10),
                            s_min=m['s_min'], s_max=m['s_max']))
    return dict(geom=geom, D=D, param=param, loss_db=loss, eta=eta, info=info, rows=out)


if __name__ == "__main__":
    cases = []
    for D in DISHES:
        for g in ("cass", "ade", "adc", "offset", "offset1"):
            for t in TAPERS:
                cases.append((g, D, t))
        for e in GAUSS_EDGE_DB:
            cases.append(("shaped", D, e))
    for t in TAPERS:
        feed(t)
    with Pool(4) as pool:
        res = pool.map(run_case, cases, chunksize=1)
    json.dump(res, open("../results/geometry_compare.json", "w"))
    print("cases", len(res))
