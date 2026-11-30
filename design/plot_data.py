"""Collect every data series used by the design-process charts into
results/plot_data.json, and write per-design rectenna operating tables."""
import math, json, csv, os
from reflector_design.design.rfmath import LAM, db10
from reflector_design.design.cassegrain import FeedPattern, horn_for_taper, density_profile
from reflector_design.design.ringfocus import RingFocus, aperture_rays_rf
import reflector_design.design.rectenna_study as rs
import reflector_design.design.trade as tc
import reflector_design.design.trade_rf as tr
import reflector_design.design.txline as txline

ROOT = os.path.dirname(os.path.abspath(__file__)) + "/.."
OUT = {}

# 1. line budget ------------------------------------------------------------
rows, tot = txline.budget()
OUT["line_budget"] = dict(items=[dict(name=k, best=v[0], typ=v[1], worst=v[2]) for k, v in rows],
                          total=dict(best=tot[0], typ=tot[1], worst=tot[2]))

# 2. horn -------------------------------------------------------------------
feed = rs._feed()
co0 = abs(feed.co[0])
lv = lambda p: round(20 * math.log10(max(abs(p) / co0, 1e-6)), 2)
idx = range(0, len(feed.th), 10)
OUT["horn_pattern"] = dict(theta=[round(feed.th[i], 1) for i in idx], E=[lv(feed.E[i]) for i in idx],
                           H=[lv(feed.H[i]) for i in idx], co=[lv(feed.co[i]) for i in idx],
                           cross=[lv(feed.xp[i]) for i in idx])
hs = {}
for taper in (12, 15, 18):
    hs[str(taper)] = [[t, round(2e3 * horn_for_taper(t, -taper, rs.HORN_S), 1)] for t in range(20, 42, 2)]
OUT["horn_size_vs_theta0"] = hs

# 3. geometry trade ---------------------------------------------------------
feeds_c = {t: FeedPattern(horn_for_taper(t, -12.0, 0.12), 0.12) for t in (20, 24, 28, 32)}
feeds_r = {}
for t in (24, 28, 32):
    for taper in (12, 15, 18):
        feeds_r[(t, taper)] = FeedPattern(horn_for_taper(t, -taper, 0.12), 0.12)
eff_c, eff_r = [], []
for D in [0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6]:
    best = None
    for t, f in feeds_c.items():
        for k in range(6, 25):
            r = tc.evaluate(D, t, k * 0.5, feeds_c)
            if r and (best is None or r['total_db'] > best['total_db']):
                best = r
    eff_c.append([D, round(best['total_db'], 3), round(best['block_pct'], 1)])
    best = None
    for (t, taper), f in feeds_r.items():
        for dsD in [0.12, 0.15, 0.18, 0.21, 0.24, 0.27, 0.30, 0.36]:
            r = tr.evaluate(D, 0.25, t, taper, dsD, f)
            if r and (best is None or r['total_db'] > best['total_db']):
                best = r
    eff_r.append([D, round(best['total_db'], 3)])
OUT["eff_vs_D"] = dict(classical=eff_c, ringfocus=eff_r)
tap = []
for taper in range(10, 23):
    f = FeedPattern(horn_for_taper(32, -taper, 0.12), 0.12)
    r = tr.evaluate(0.8, 0.25, 32, taper, 0.225, f)
    if r:
        tap.append([taper, round(r['eta_db'], 3), round(r['total_db'], 3), round(2e3 * f.a, 1)])
OUT["eff_vs_taper_D08"] = tap

# 4. rectenna sweep ---------------------------------------------------------
sw = json.load(open(ROOT + "/results/rectenna_sweep.json"))
OUT["sweep"] = dict(dishes=rs.DISHES, ranges=rs.RANGES, line_loss_db=sw["line_loss_db"],
                    rows=[{k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()} for r in sw["rows"]])


def row(D, R, P):
    return next(x for x in sw["rows"] if x['D'] == D and x['R'] == R and x['P_source'] == P)


mind = {}
for P, ths in ((100.0, (0.4, 0.5)), (200.0, (0.5, 0.75))):
    for th in ths:
        line = []
        for R in rs.RANGES:
            ok = [D for D in rs.DISHES if row(D, R, P)['f_band'] >= th]
            line.append([R, min(ok) if ok else None])
        mind["%d_%d" % (P, round(100 * th))] = line
OUT["min_dish"] = mind

# 5. recommended designs: operating settings + radial profiles ---------------
REC = {"A_D1200": (1.2, 100.0), "B_D800": (0.8, 200.0), "B2_D900": (0.9, 200.0)}
OUT["designs"] = {}
for name, (D, Pmain) in REC.items():
    g = RingFocus(D, rs.F_OVER_D * D, rs.THETA0, rs.DS)
    lossf = 10 ** (-rs.antenna_extra_db(D) / 10)
    ops, profs = [], {}
    for P in (100.0, 200.0):
        for R in rs.RANGES:
            r = row(D, R, P)
            ops.append(dict(P_source=P, R=R, dz_sub_mm=r['dz_sub_mm'], dz_feed_mm=r['dz_feed_mm'],
                            inband_pct=round(100 * r['f_band'], 1), source_W=round(r['p_source_needed'], 1),
                            rectenna_W=round(r['p_rect'], 1), s_min=round(r['s_min'], 1), s_max=round(r['s_max'], 1)))
            if P == Pmain and R in (5, 10, 15, 20, 25):
                rays, _ = aperture_rays_rf(g, feed, r['dz_sub_mm'] / 1e3, 600, r['dz_feed_mm'] / 1e3)
                rh = [i * 0.02 for i in range(0, 76)]
                pr = density_profile(rays, R, rh)
                ph = r['p_horn']
                profs[str(R)] = [[round(x, 2), round(ph * lossf * v, 2)] for x, v in zip(rh, pr)]
    OUT["designs"][name] = dict(D=D, P_main=Pmain, ops=ops, profiles=profs)
    if True:
        with open(ROOT + "/hfss/%s/rectenna_operating_table.csv" % name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(ops[0].keys()))
            w.writeheader(); w.writerows(ops)

json.dump(OUT, open(ROOT + "/results/plot_data.json", "w"))
print("ok", os.path.getsize(ROOT + "/results/plot_data.json"), "bytes")
print("eff_vs_D", OUT["eff_vs_D"])
print("taper", OUT["eff_vs_taper_D08"])
print("min dish", OUT["min_dish"])
for n, d in OUT["designs"].items():
    print(n, [(o['P_source'], o['R'], o['inband_pct'], o['rectenna_W'], o['source_W'], o['dz_sub_mm'], o['dz_feed_mm']) for o in d['ops'] if o['P_source'] == d['P_main']])
