"""Rectenna-based sweep (1 m x 1 m square, centred on the beam axis).

For every dish diameter D, range R and subreflector shift dz, the radial
power-density profile is computed (ring-focus design family, Sec. 8-16) and
then evaluated over the square. The source power is treated as continuously
adjustable up to its rating; the transmission-line loss (txline.py) sits
between source and horn.

Metric per (D, R, source): maximise the fraction of the rectenna area with
25 <= S <= 35 W/m^2 (tie-break: more power on the rectenna).
"""
import math, json, os
from multiprocessing import Pool
from reflector_design.design.rfmath import LAM, db10
from reflector_design.design.cassegrain import FeedPattern, horn_for_taper, density_profile
from reflector_design.design.ringfocus import RingFocus, aperture_rays_rf
from reflector_design.design.tables import diffraction_loss_db, surface_loss_db
import reflector_design.design.txline as txline

THETA0, TAPER, HORN_S, F_OVER_D, DS = 32.0, 18.0, 0.12, 0.25, 0.180
STRUT_DB, HORN_OHMIC_DB = 0.15, 0.03
EPS_MAIN, EPS_SUB = 0.5e-3, 0.3e-3
DISHES = [round(0.4 + 0.1 * i, 1) for i in range(13)]          # 0.4 .. 1.6 m
RANGES = [5, 7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25]
DZ = [round(-0.072 + 0.008 * i, 3) for i in range(17)]         # sub shift -72 .. +56 mm
DZF = [round(-0.080 + 0.020 * i, 3) for i in range(9)]         # horn shift -80 .. +80 mm
CLEAR = 0.085   # max (dz_feed - dz_sub): keeps >= 13 mm between horn mouth and sub vertex
SOURCES = [100.0, 200.0]
S_LO, S_HI = 25.0, 35.0
SIDE = 1.0
NCELL = 20                                                      # 20x20 cells over the square
RHO_STEP = 0.01
RHOS = [i * RHO_STEP for i in range(0, 76)]                     # to 0.75 m (corner 0.707)

_, LINE = txline.budget()                                       # (best, typ, worst) dB
LINE_DB = LINE[1]

# rectenna sample radii (cell centres, one quadrant suffices by symmetry)
CELL_R = []
for i in range(NCELL // 2):
    for j in range(NCELL // 2):
        x = (i + 0.5) * SIDE / NCELL
        y = (j + 0.5) * SIDE / NCELL
        CELL_R.append(math.hypot(x, y))
CELL_AREA = (SIDE / NCELL) ** 2 * 4      # each quadrant cell represents 4 cells


def antenna_extra_db(D):
    feff = 1 / (4 * math.tan(math.radians(THETA0) / 2))
    return (diffraction_loss_db(DS / LAM, feff, TAPER) + STRUT_DB + HORN_OHMIC_DB
            + surface_loss_db(EPS_MAIN, LAM) + surface_loss_db(EPS_SUB, LAM, 0.85))


def interp(prof, r):
    x = r / RHO_STEP
    i = int(x)
    if i >= len(prof) - 1:
        return prof[-1]
    w = x - i
    return prof[i] * (1 - w) + prof[i + 1] * w


def rectenna_eval(prof_per_w_horn, p_horn_max):
    """prof: S per watt *at the horn*. Choose horn power p <= p_horn_max to
    maximise in-band area. Returns dict."""
    s = sorted(interp(prof_per_w_horn, r) for r in CELL_R)
    n = len(s)
    best = None
    j = 0
    for i in range(n):                         # window [s[i], s[i]*1.4]
        if s[i] <= 0:
            continue
        p = S_LO / s[i]
        if p > p_horn_max:
            continue
        while j < n and s[j] <= s[i] * (S_HI / S_LO) * (1 + 1e-12):
            j += 1
        cnt = j - i
        # within the same count prefer the highest power (more delivered)
        if best is None or cnt > best[0] or (cnt == best[0] and p > best[1]):
            best = (cnt, p)
    if best is None:
        # cannot reach 25 W/m^2 anywhere: report full power
        p = p_horn_max
        cnt = 0
    else:
        cnt, p = best
    S = [p * v for v in s]
    return dict(f_band=cnt / n, p_horn=p, s_min=S[0], s_max=S[-1],
                p_rect=sum(S) / n * SIDE * SIDE, s_mean=sum(S) / n)


FEED = None


def _feed():
    global FEED
    if FEED is None:
        a = horn_for_taper(THETA0, -TAPER, HORN_S)
        FEED = FeedPattern(a, HORN_S)
    return FEED


def _best_for(profs, P):
    p_horn_max = P * 10 ** (-LINE_DB / 10)
    best = None
    for key_dz, prof in profs.items():
        m = rectenna_eval(prof, p_horn_max)
        key = (round(m['f_band'], 6), m['p_rect'])
        if best is None or key > best[0]:
            best = (key, key_dz, m)
    return best


def run_dish(D):
    feed = _feed()
    g = RingFocus(D, F_OVER_D * D, THETA0, DS)
    lossf = 10 ** (-antenna_extra_db(D) / 10)
    cache = {}

    def rays_for(dzs, dzf):
        k = (round(dzs, 4), round(dzf, 4))
        if k not in cache:
            if dzf - dzs > CLEAR:
                cache[k] = None
            else:
                r, _ = aperture_rays_rf(g, feed, dzs, 400, dzf)
                cache[k] = r if len(r) > 50 else None
        return cache[k]

    out = []
    for R in RANGES:
        profs = {}
        for dzs in DZ:
            for dzf in DZF:
                r = rays_for(dzs, dzf)
                if r is not None:
                    profs[(dzs, dzf)] = [lossf * v for v in density_profile(r, R, RHOS)]
        for P in SOURCES:
            _, (dzs0, dzf0), _ = _best_for(profs, P)
            # local refinement
            loc = dict(profs)
            for a in (-0.004, 0.0, 0.004):
                for b in (-0.010, 0.0, 0.010):
                    k = (round(dzs0 + a, 4), round(dzf0 + b, 4))
                    if k in loc:
                        continue
                    r = rays_for(*k)
                    if r is not None:
                        loc[k] = [lossf * v for v in density_profile(r, R, RHOS)]
            _, (dzs, dzf), m = _best_for(loc, P)
            p_horn_max = P * 10 ** (-LINE_DB / 10)
            out.append(dict(D=D, R=R, P_source=P, dz_sub_mm=round(1e3 * dzs, 1), dz_feed_mm=round(1e3 * dzf, 1),
                            f_band=m['f_band'], p_source_needed=m['p_horn'] * 10 ** (LINE_DB / 10), p_horn=m['p_horn'],
                            s_min=m['s_min'], s_max=m['s_max'], s_mean=m['s_mean'], p_rect=m['p_rect'],
                            peak_full_power=max(p_horn_max * pr[0] for pr in profs.values())))
    return out


if __name__ == "__main__":
    with Pool(4) as pool:
        res = pool.map(run_dish, DISHES)
    rows = [r for rr in res for r in rr]
    os.makedirs('../results', exist_ok=True)
    json.dump(dict(line_loss_db=LINE, rows=rows), open('../results/rectenna_sweep.json', 'w'), indent=0)
    for P in SOURCES:
        print("\n=== %d W source (%.0f W at horn). cells: in-band %% of 1 m^2 | W on rectenna | source W used" % (P, P * 10 ** (-LINE_DB / 10)))
        print("R    " + "".join(" D=%.1f          " % D for D in DISHES))
        for R in RANGES:
            line = "%4.1f " % R
            for D in DISHES:
                r = next(x for x in rows if x['D'] == D and x['R'] == R and x['P_source'] == P)
                line += " %3.0f|%3.0f|%3.0f      " % (100 * r['f_band'], r['p_rect'], r['p_source_needed'])
            print(line)
