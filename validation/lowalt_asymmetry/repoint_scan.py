"""Does mount re-pointing (absorbing the beam walk of an off-line sub move) let the 35 m OC reach a better
low-altitude heading-90 spot?  For each (along, across) sub setting: least power with the fixed aim (as the design
tool) and with the aim re-pointed along x (offset plane) to the best shift."""
import json, math, os, sys, time
sys.path.insert(0, os.getcwd())  # run from the repo root: python validation/lowalt_asymmetry/<script>.py
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from reflector_design.beamdesign import trade
ALTS = [int(a) for a in sys.argv[1].split(",")] if len(sys.argv) > 1 else [55, 60]
PSI = 20.0
G = None
def init():
    global G
    d = json.load(open(trade.DESIGNS["offset_cassegrain"]+"/design.json"))
    R = [(a*304.8-1300)/math.cos(math.radians(PSI)) for a in ALTS]
    spec = trade.envelope_spec(d["spec"], d["dish_diameter_m"], ranges=R, angles=[PSI], headings=[0.0, 90.0])
    ad, rect, cases = trade.build(spec, d["dish_diameter_m"], d["choice"])
    G = (spec, ad, rect, cases)
def P(spec, ad, f, c, sh):
    v = np.asarray(f.shifted(sh, 0.0).values(c))*ad.lossf*c.factor
    return trade.case_power(spec, v)[0]
def work(u):
    spec, ad, rect, cases = G
    s = ad.u_to_setting(u); f = ad.field(s)
    if f is None: return None
    f.rect = rect; ad_c = ad.centre(cases[0]); f.cx, f.cy = ad_c
    out = []
    for c in cases:
        p0 = P(spec, ad, f, c, 0.0)
        c0 = -370.0*u[1]
        best = (p0, 0.0)
        for sh in np.arange(c0-30, c0+30.1, 1.5):
            p = P(spec, ad, f, c, sh)
            if p < best[0]: best = (p, sh)
        b = best[1]
        for sh in np.arange(b-1.5, b+1.51, 0.25):
            p = P(spec, ad, f, c, sh)
            if p < best[0]: best = (p, sh)
        out.append((p0, best[0], best[1]))
    return (u, s, out)
if __name__ == "__main__":
    os.makedirs("designs/lowalt_asymmetry", exist_ok=True)
    al = np.arange(-0.50, 0.601, 0.02); ac = np.arange(-0.40, 0.401, 0.02)
    U = [(float(a), float(b)) for a in al for b in ac]
    t = time.time()
    with ProcessPoolExecutor(4, initializer=init) as ex:
        res = [r for r in ex.map(work, U, chunksize=16) if r]
    init(); spec, ad, rect, cases = G
    summ = []
    for ci, c in enumerate(cases):
        i0 = min(range(len(res)), key=lambda i: res[i][2][ci][0])
        i1 = min(range(len(res)), key=lambda i: res[i][2][ci][1])
        # best with re-point but restricted to across == 0 (walk-free line) for reference
        r = dict(range_km=c.R/1e3, heading=round(math.degrees(c.phi)),
                 fixed_aim_kW=res[i0][2][ci][0]/1e3, fixed_u=res[i0][0], fixed_s_mm=[round(1e3*x,1) for x in res[i0][1]],
                 repoint_kW=res[i1][2][ci][1]/1e3, repoint_u=res[i1][0], repoint_s_mm=[round(1e3*x,1) for x in res[i1][1]],
                 repoint_shift_m=res[i1][2][ci][2])
        print(r, flush=True); summ.append(r)
    json.dump(dict(alts=ALTS, summary=summ, grid=[(r[0], [o for o in r[2]]) for r in res]),
              open("designs/lowalt_asymmetry/repoint_%s.json" % "_".join(map(str, ALTS)), "w"), default=float)
    print("secs", time.time()-t)
