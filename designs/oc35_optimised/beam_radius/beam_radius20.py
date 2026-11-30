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
mv = json.load(open(os.path.join(OUT, "moves_slant20.json")))
cases = [("focus for %.0f kft (%.2f km): dx %.0f, dz %.0f mm" % ((r["range_m"] * 0.9396926 + 1300) / 304.8, r["range_m"] / 1e3, r["sub_dx_mm"], r["sub_dz_mm"]), r["range_m"] / 1e3,
          (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)) for r in mv if r["heading_deg"] == 0.0]
cases = [(a, c) for a, b, c in cases]
Z = np.arange(15.0, 24.01, 0.1) * 1e3
H = geo.H
res = {}
for name, T in cases:
    t0 = time.time(); xs, ys, A, h = geo.aperture_field(T); out = []
    for z in Z:
        half = 150.0
        g = np.arange(-half, half + 1e-9, 0.5)            # beam-normal plane, 0.5 m cells
        X, Y = H + g, g
        S = np.asarray(fresnel_grid(xs, ys, A, h, z, X, Y)); S = np.nan_to_num(S)
        i, j = np.unravel_index(np.argmax(S), S.shape); pk = S[i, j]
        lab, _ = ndimage.label(S >= pk / 2); inside = lab == lab[i, j]      # the connected half-power lobe holding the peak
        area = inside.sum() * 0.25
        def half_width(line):
            k = np.where(inside_line(line))[0]
            return 0.5 * (k.max() - k.min() + 1) * 0.5
        inside_line = lambda ln: ln >= pk / 2
        px, py = np.where(inside[:, j])[0], np.where(inside[i, :])[0]
        half_width = lambda *_: 0.0
        out.append(dict(z_km=z / 1e3, r_area=math.sqrt(area / math.pi), rx=0.25 * (px.max() - px.min() + 1) , ry=0.25 * (py.max() - py.min() + 1),
                        peak=float(pk), edge_ok=bool(not (inside[0].any() or inside[-1].any() or inside[:, 0].any() or inside[:, -1].any()))))
    res[name] = out
    print(name, "%.0f s" % (time.time() - t0), [round(o["r_area"], 1) for o in out], flush=True)
json.dump(res, open(os.path.join(OUT, "beam_radius20.json"), "w"), indent=1)
