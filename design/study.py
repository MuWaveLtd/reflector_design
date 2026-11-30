"""Near-field feasibility sweep: ring-focus dual reflector, both sources,
D = 0.6..1.5 m, R = 5..25 m, subreflector axial focus search."""
import math, json, csv, os
from multiprocessing import Pool
from reflector_design.design.rfmath import LAM, db10
from reflector_design.design.cassegrain import FeedPattern, horn_for_taper, density_profile
from reflector_design.design.ringfocus import RingFocus, aperture_rays_rf
from reflector_design.design.tables import diffraction_loss_db, surface_loss_db
import reflector_design.design.txline as txline
LINE_DB = txline.budget()[1][1]   # typical source->horn loss (dB)

THETA0, TAPER, HORN_S, F_OVER_D = 32.0, 18.0, 0.12, 0.25
DISHES = [0.6, 0.8, 1.0, 1.2, 1.5]
RANGES = [5, 7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25]
SOURCES = [100.0, 200.0]
DZ = [i * 0.002 for i in range(-25, 21)]      # -50 .. +40 mm subreflector shift
RHOS = [i * 0.01 for i in range(0, 251)]       # 0 .. 2.5 m
S_LO, S_HI = 25.0, 35.0

STRUT_DB, HORN_OHMIC_DB = 0.15, 0.03   # feed-line/mismatch losses now in txline.py
EPS_MAIN, EPS_SUB = 0.5e-3, 0.3e-3


def sub_diameter(D):
    return max(0.15 * D, 0.180)


def extra_loss_db(D):
    Ds = sub_diameter(D)
    feff = 1 / (4 * math.tan(math.radians(THETA0) / 2))
    return (diffraction_loss_db(Ds / LAM, feff, TAPER) + STRUT_DB + HORN_OHMIC_DB
            + surface_loss_db(EPS_MAIN, LAM) + surface_loss_db(EPS_SUB, LAM, 0.85))


def disc_metrics(prof, P):
    """prof: S per watt vs RHOS. Returns metrics at full power and with
    optimal power back-off (p <= P)."""
    S = [P * v for v in prof]
    peak = S[0] if S else 0
    # contiguous disc where 25 <= S <= 35 at full power
    r_band = 0.0
    if S_LO <= S[0] <= S_HI:
        for rho, s in zip(RHOS, S):
            if S_LO <= s <= S_HI:
                r_band = rho
            else:
                break
    # contiguous disc with S >= 25
    r25 = 0.0
    if S[0] >= S_LO:
        for rho, s in zip(RHOS, S):
            if s >= S_LO:
                r25 = rho
            else:
                break
    # with power back-off: largest disc whose max/min <= 35/25 and reachable
    r_bo, p_bo = 0.0, 0.0
    mx, mn = 0.0, float('inf')
    for rho, v in zip(RHOS, prof):
        mx, mn = max(mx, v), min(mn, v)
        if mn <= 0 or mx / mn > S_HI / S_LO:
            break
        p_need = S_LO / mn
        if p_need <= P:
            r_bo = rho
            p_bo = min(P, S_HI / mx)
    # power landing in the in-band disc (full power)
    pin = 0.0
    for i in range(1, len(RHOS)):
        if RHOS[i] > r_band:
            break
        pin += 0.5 * (S[i] + S[i - 1]) * math.pi * (RHOS[i] ** 2 - RHOS[i - 1] ** 2)
    return dict(peak=peak, r_band=r_band, r25=r25, r_backoff=r_bo, p_backoff=p_bo, p_in_band=pin)


def run_dish(D):
    a = horn_for_taper(THETA0, -TAPER, HORN_S)
    feed = FeedPattern(a, HORN_S)
    g = RingFocus(D, F_OVER_D * D, THETA0, sub_diameter(D))
    lossf = 10 ** (-(extra_loss_db(D) + LINE_DB) / 10)   # P below is the *source* power
    raysets = {}
    for dz in DZ:
        rays, _ = aperture_rays_rf(g, feed, dz, nray=600)
        if len(rays) > 50:
            raysets[dz] = rays
    out = []
    for R in RANGES:
        profs = {dz: [lossf * v for v in density_profile(rays, R, RHOS)] for dz, rays in raysets.items()}
        for P in SOURCES:
            best, best_key = None, None
            for dz, prof in profs.items():
                m = disc_metrics(prof, P)
                # rank: in-band disc at full power, then >=25 disc, then backoff disc
                key = (m['r_band'], m['r25'], m['r_backoff'], -abs(dz))
                if best is None or key > best_key:
                    best, best_key = dict(m, dz=dz), key
            m0 = disc_metrics(profs[0.0], P)
            # also the most compact focus (max peak)
            dz_pk = max(profs, key=lambda d: profs[d][0])
            out.append(dict(D=D, R=R, P=P, dz_best_mm=1e3 * best['dz'], **{k: best[k] for k in best if k != 'dz'},
                            peak_at_dz0=m0['peak'], dz_maxpeak_mm=1e3 * dz_pk, peak_max=P * profs[dz_pk][0],
                            extra_loss_db=extra_loss_db(D)))
        # save the profile at the best focus for the longest-range plots
    return out


if __name__ == "__main__":
    with Pool(4) as pool:
        res = pool.map(run_dish, DISHES)
    rows = [r for rr in res for r in rr]
    os.makedirs('../results', exist_ok=True)
    with open('../results/feasibility_sweep.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in rows and r.items()})
    for P in SOURCES:
        print("\n=== Source %d W  (cells: peak_max W/m2 | r(25-35, full P) cm | r(>=25) cm | dz mm)" % P)
        print("R(m)  " + "".join("     D=%.1f m          " % D for D in DISHES))
        for R in RANGES:
            line = "%5.1f " % R
            for D in DISHES:
                r = next(x for x in rows if x['D'] == D and x['R'] == R and x['P'] == P)
                line += " %5.0f|%3.0f|%3.0f|%+4.0f  " % (r['peak_max'], 100 * r['r_band'], 100 * r['r25'], r['dz_best_mm'])
            print(line)
