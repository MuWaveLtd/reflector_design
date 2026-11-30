"""Bound: what would an ADJUSTABLE across-plane (y) focus buy the 35 m OC at low altitude? Aperture phase
-k d y^2 / 2 (d per case, free) on top of each walk-free-line sub setting (aperture-method approximation, as
validation/og_astig.py). Least and robust power per case."""
import json, math, os, sys, time

from reflector_design.beamdesign import core, em, robust
sys.path.insert(0, os.getcwd())  # run from the repo root: python validation/lowalt_asymmetry/<script>.py
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from reflector_design.beamdesign import trade
ALTS = [55, 58, 61, 64, 67, 70, 75]; PSI = 20.0
DS = [round(x, 7) for x in np.arange(-6e-4, 6.01e-4, 2e-5)]
G = None
def init():
    global G
    d = json.load(open(trade.DESIGNS["offset_cassegrain"]+"/design.json"))
    R = [(a*304.8-1300)/math.cos(math.radians(PSI)) for a in ALTS]
    spec = trade.envelope_spec(d["spec"], d["dish_diameter_m"], ranges=R, angles=[PSI], headings=[0.0, 90.0])
    ad, rect, cases = trade.build(spec, d["dish_diameter_m"], d["choice"])
    G = (spec, ad, rect, cases)
def work(u):
    spec, ad, rect, cases = G
    s = ad.u_to_setting(u); f = ad.field(s)
    if f is None: return None
    xs, ys, A, h = f.f; y = np.asarray(ys); k = em.cfg.k
    out = []
    for dd in DS:
        A2 = np.asarray(A, complex) * np.exp(-0.5j*k*dd*y*y)[None, :]
        g = core.PlanarField((xs, ys, A2, h), f.cx, f.cy, None, rect, f.D)
        row = []
        for c in cases:
            v = trade._densities(ad, rect, g, c)
            p = trade.case_power(spec, v)[0]
            pr = robust.score(v, spec.s_lo, spec.s_hi, spec.coverage_target_pct/100, trade.ROBUST_DB)["p_min_tol_w"]
            line = 10**(spec.line_loss_db/10)
            row.append((p, pr*line))
        out.append(row)
    return (u, s, out)
if __name__ == "__main__":
    os.makedirs("designs/lowalt_asymmetry", exist_ok=True)
    U = [(float(a), 0.0) for a in np.arange(-0.50, 0.601, 0.01)]
    t = time.time()
    with ProcessPoolExecutor(4, initializer=init) as ex:
        res = [r for r in ex.map(work, U, chunksize=4) if r]
    init(); spec, ad, rect, cases = G
    i0 = DS.index(0.0); summ = []
    # per fixed d: best robust per case (sub still free on the line) -> worst over cases
    tab = {}
    for di, dd in enumerate(DS):
        tab[dd] = [min(r[2][di][ci][1] for r in res)/1e3 for ci in range(len(cases))]
    lab = [(round((c.R*math.cos(c.psi)+1300)/304.8), round(math.degrees(c.phi))) for c in cases]
    json.dump(dict(cases=lab, per_d=tab), open("designs/lowalt_asymmetry/astig2_perd.json","w"), default=float)
    for dd in DS[::3]: print("d", dd, "worst robust", round(max(tab[dd]),1), [round(x,1) for x in tab[dd]], flush=True)
    for ci, c in enumerate(cases):
        def best(j, dsel):
            cands = [(r[2][di][ci][j], r[0][0], DS[di]) for r in res for di in dsel]
            return min(cands)
        b0, b1 = best(0, [i0]), best(0, range(len(DS)))
        r0, r1 = best(1, [i0]), best(1, range(len(DS)))
        r = dict(alt=round((c.R*math.cos(c.psi)+1300)/304.8), range_km=round(c.R/1e3,3), heading=round(math.degrees(c.phi)),
                 least_line_kW=b0[0]/1e3, least_astig_kW=b1[0]/1e3, least_astig=(b1[1], b1[2]),
                 robust_line_kW=r0[0]/1e3, robust_astig_kW=r1[0]/1e3, robust_astig=(r1[1], r1[2]),
                 edge_waves=round(r1[2]*(17.5**2)/2/em.cfg.lam, 3))
        print(r, flush=True); summ.append(r)
    json.dump(summ, open("designs/lowalt_asymmetry/astig2.json","w"), default=float, indent=1)
    print("secs", time.time()-t)
