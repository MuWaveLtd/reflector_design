"""-3 dB beam radius vs propagation distance for the 35 m offset Cassegrain, for each focusing case (sub position).
GO aperture field + Fresnel (nearfield.fresnel_grid), plane normal to the beam axis. Run with PYTHONPATH set."""
import json, math, os, time, sys
import numpy as np
from scipy import ndimage
from reflector_design.beamdesign import pypo_link as pl
from reflector_design.beamdesign.nearfield import fresnel_grid
FOLDER = r"D:\rd-opt-runs\designs\oc35_optimised\offset_cassegrain_35m"
OUT = os.path.dirname(os.path.abspath(__file__))
d, spec, geo, fp = pl.load(FOLDER)
cases = [("unmoved sub (infinity)", None, (0.0, 0.0, 0.0))]
mv = json.load(open(os.path.join(OUT, "moves_slant0.json")))
for r in [x for x in mv if x["heading_deg"] == 0.0] + [x for x in d["operating"] if (x.get("heading_deg") or 0.0) == 0.0]:
    km = r["range_m"] / 1e3
    if any(c[1] is not None and abs(c[1] - km) < 0.01 for c in cases): continue
    cases.append(("focused at %.2f km (dx %.0f, dz %.0f mm)" % (km, r["sub_dx_mm"], r["sub_dz_mm"]), km, (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)))
cases.sort(key=lambda c: (c[1] is not None, c[1] or 0))
cases = [(a, c) for a, b, c in cases]
Z = np.arange(14.0, 26.01, 0.1) * 1e3
H = geo.H
res = {}
for name, T in cases:
    t0 = time.time(); xs, ys, A, h = geo.aperture_field(T); out = []
    for z in Z:
        gc = np.arange(-400.0, 400.01, 2.0)               # coarse scan to find the peak (a large sub move steers the beam)
        Sc = np.nan_to_num(fresnel_grid(xs, ys, A, h, z, H + gc, gc)); ic, jc = np.unravel_index(np.argmax(Sc), Sc.shape)
        g = np.arange(-60.0, 60.01, 0.5)
        X, Y = H + gc[ic] + g, gc[jc] + g
        S = np.asarray(fresnel_grid(xs, ys, A, h, z, X, Y)); S = np.nan_to_num(S)
        i, j = np.unravel_index(np.argmax(S), S.shape); pk = S[i, j]
        inside = S >= pk / 2
        lab, _ = ndimage.label(S >= pk / 2); inside = lab == lab[i, j]      # the connected half-power lobe holding the peak
        area = inside.sum() * 0.25
        def half_width(line):
            k = np.where(inside_line(line))[0]
            return 0.5 * (k.max() - k.min() + 1) * 0.5
        inside_line = lambda ln: ln >= pk / 2
        px, py = np.where(inside[:, j])[0], np.where(inside[i, :])[0]
        half_width = lambda *_: 0.0
        out.append(dict(z_km=z / 1e3, peak_x_m=float(gc[ic]), peak_y_m=float(gc[jc]), r_area=math.sqrt(area / math.pi), rx=0.25 * (px.max() - px.min() + 1) , ry=0.25 * (py.max() - py.min() + 1),
                        peak=float(pk), edge_ok=bool(not (inside[0].any() or inside[-1].any() or inside[:, 0].any() or inside[:, -1].any()))))
    res[name] = out
    print(name, "%.0f s" % (time.time() - t0), [round(o["r_area"], 1) for o in out], flush=True)
json.dump(res, open(os.path.join(OUT, "beam_radius.json"), "w"), indent=1)
