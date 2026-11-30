"""Add architecture-comparison series to results/plot_data.json."""
import json, math, os
import reflector_design.design.compare_geometries as cg
from reflector_design.design.offset_geometry import offset_design

ROOT = os.path.dirname(os.path.abspath(__file__)) + "/.."
res = json.load(open(ROOT + "/results/geometry_compare.json"))
Rs = cg.RANGES
LABEL = {"ade": "Ring focus (current)", "cass": "Classical Cassegrain", "adc": "Displaced-axis, non-crossed",
         "offset": "Offset Gregorian", "offset1": "Offset single reflector", "shaped": "Shaped dual (ideal)"}
ORDER = ["ade", "cass", "adc", "offset", "offset1", "shaped"]
fb = lambda c, R, P: next(x for x in c['rows'] if x['R'] == R and x['P'] == P)


def best(g, D, P):
    cs = [c for c in res if c['geom'] == g and c['D'] == D]
    return max(cs, key=lambda c: sum(fb(c, R, P)['f_band'] for R in Rs))


arch = dict(order=ORDER, label=LABEL, dishes=cg.DISHES, ranges=Rs)
arch["mean_vs_D"] = {str(P): {g: [[D, round(100 * sum(fb(best(g, D, P), R, P)['f_band'] for R in Rs) / len(Rs), 1)] for D in cg.DISHES] for g in ORDER} for P in (200, 100)}
arch["vs_range_D09"] = {g: dict(param=best(g, 0.9, 200)['param'], pts=[[R, round(100 * fb(best(g, 0.9, 200), R, 200)['f_band'], 1)] for R in Rs]) for g in ORDER}
arch["vs_range_D08_100W_D12"] = {g: [[R, round(100 * fb(best(g, 1.2, 100), R, 100)['f_band'], 1)] for R in Rs] for g in ORDER}
illum = {}
for g in ORDER:
    b = best(g, 0.9, 200)
    w, loss, info = cg.aperture(g, 0.9, b['param'])
    dr = None
    pts = []
    for i, (r, x) in enumerate(w):
        if i + 1 < len(w):
            dr = w[i + 1][0] - r
        pts.append([r, x / (r * dr)])
    pk = max(v for _, v in pts)
    prof = [[round(r, 4), round(20 * math.log10(max(v / pk, 1e-4)), 2)] for r, v in pts]
    hole = 0.0 if not pts else pts[0][0]
    if hole > 0.02:
        prof = [[0.0, None], [round(hole - 0.001, 4), None]] + prof
    illum[g] = dict(param=b['param'], pts=prof[::3] + [prof[-1]], eta=round(100 * b['eta'], 1), loss=round(b['loss_db'], 2),
                    block=round(b['info']['block'], 3))
arch["illum_D09"] = illum
arch["offset_geometry"] = [offset_design(D) for D in (0.8, 0.9, 1.2)]
data = json.load(open(ROOT + "/results/plot_data.json"))
data["arch"] = arch
json.dump(data, open(ROOT + "/results/plot_data.json", "w"))
for g in ORDER:
    print(g, illum[g]['param'], illum[g]['eta'], arch["mean_vs_D"]["200"][g])
