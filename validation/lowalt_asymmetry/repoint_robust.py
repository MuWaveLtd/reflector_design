"""Re-pointing check across 55-66 kft, 20 deg slant, both headings: least AND robust (+-0.25 dB) source power,
best over a 2-D sub grid with the aim re-pointed along x to the best shift (per objective). Fixed-aim values on the
same grid for reference."""
import json, math, os, sys, time

from reflector_design.beamdesign import robust
sys.path.insert(0, os.getcwd())  # run from the repo root: python validation/lowalt_asymmetry/<script>.py
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from reflector_design.beamdesign import trade
ALTS = [55, 60, 64]; PSI = 20.0
G = None
def init():
    global G
    d = json.load(open(trade.DESIGNS["offset_cassegrain"]+"/design.json"))
    R = [(a*304.8-1300)/math.cos(math.radians(PSI)) for a in ALTS]
    spec = trade.envelope_spec(d["spec"], d["dish_diameter_m"], ranges=R, angles=[PSI], headings=[0.0, 90.0])
    ad, rect, cases = trade.build(spec, d["dish_diameter_m"], d["choice"])
    G = (spec, ad, rect, cases, 10**(spec.line_loss_db/10))
def PR(f, c, sh):
    spec, ad, rect, cases, line = G
    v = np.asarray(f.shifted(sh, 0.0).values(c))*ad.lossf*c.factor
    p = trade.case_power(spec, v)[0]
    pr = robust.score(v, spec.s_lo, spec.s_hi, spec.coverage_target_pct/100, trade.ROBUST_DB)["p_min_tol_w"]*line
    return p, pr
def work(u):
    spec, ad, rect, cases, line = G
    s = ad.u_to_setting(u); f = ad.field(s)
    if f is None: return None
    f.rect = rect; f.cx, f.cy = ad.centre(cases[0])
    out = []
    for c in cases:
        p0, r0 = PR(f, c, 0.0)
        bl, br = (p0, 0.0), (r0, 0.0)
        c0 = -370.0*u[1]
        for sh in list(np.arange(c0-24, c0+24.1, 3.0)):
            p, r = PR(f, c, sh)
            if p < bl[0]: bl = (p, sh)
            if r < br[0]: br = (r, sh)
        for b, j in ((bl[1], 0), (br[1], 1)):
            for sh in np.arange(b-2, b+2.01, 0.5):
                p, r = PR(f, c, sh)
                if p < bl[0]: bl = (p, sh)
                if r < br[0]: br = (r, sh)
        out.append((p0, r0, bl[0], bl[1], br[0], br[1]))
    return (u, s, out)
if __name__ == "__main__":
    os.makedirs("designs/lowalt_asymmetry", exist_ok=True)
    U = [(float(a), float(b)) for a in np.arange(-0.35, 0.051, 0.025) for b in np.arange(-0.25, 0.051, 0.025)]
    t = time.time()
    with ProcessPoolExecutor(4, initializer=init) as ex:
        res = [r for r in ex.map(work, U, chunksize=8) if r]
    init(); spec, ad, rect, cases, line = G
    summ = []
    for ci, c in enumerate(cases):
        def arg(j): return min(range(len(res)), key=lambda i: res[i][2][ci][j])
        a0, a1, a2, a4 = arg(0), arg(1), arg(2), arg(4)
        mm = lambda i: [round(1e3*x, 1) for x in res[i][1]]
        r = dict(alt=round((c.R*math.cos(c.psi)+1300)/304.8, 1), range_km=round(c.R/1e3, 3), heading=round(math.degrees(c.phi)),
                 fixed_least_kW=res[a0][2][ci][0]/1e3, fixed_robust_kW=res[a1][2][ci][1]/1e3,
                 repoint_least_kW=res[a2][2][ci][2]/1e3, repoint_least_mm=mm(a2), repoint_least_shift_m=res[a2][2][ci][3],
                 repoint_robust_kW=res[a4][2][ci][4]/1e3, repoint_robust_mm=mm(a4), repoint_robust_shift_m=res[a4][2][ci][5])
        print(r, flush=True); summ.append(r)
    S = "designs/lowalt_asymmetry/"
    json.dump(summ, open(S+"repoint_robust2.json", "w"), default=float, indent=1)
    print("secs", time.time()-t)
