import json, os, numpy as np
from reflector_design.beamdesign import pypo_link as pl
from reflector_design.beamdesign.nearfield import fresnel_grid
OUT = os.path.dirname(os.path.abspath(__file__))
d, spec, geo, fp = pl.load(r"D:\rd-opt-runs\designs\oc35_optimised\offset_cassegrain_35m")
g = np.arange(-70, 70.01, 0.25); H = geo.H
def prof(T, z):
    xs, ys, A, h = geo.aperture_field(T); S = np.nan_to_num(np.asarray(fresnel_grid(xs, ys, A, h, z, H + g, g)))
    i, j = np.unravel_index(np.argmax(S), S.shape); pk = S[i, j]; S = S / pk
    return S[:, j], S[i, :], pk, g[i], g[j]
rows = [(a, r) for a, f in (("slant0", "moves_slant0.json"), ("slant20", "moves_slant20.json")) for r in json.load(open(os.path.join(OUT, f)))]
out = []
for a, r in rows:
    z = r["range_m"]; T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
    u = prof((0.0, 0.0, 0.0), z); m = prof(T, z)
    dx, dy = np.abs(u[0] - m[0]).max(), np.abs(u[1] - m[1]).max()
    out.append(dict(set=a, range_km=z / 1e3, heading=r["heading_deg"], dx_mm=r["sub_dx_mm"], dz_mm=r["sub_dz_mm"], maxdiff_x=float(dx), maxdiff_y=float(dy), peak_gain_pct=100 * (m[2] / u[2] - 1)))
    print("%s %.2f km h%d (%.0f/%.0f mm): max |dprofile| x %.2f y %.2f, peak %+.0f%%" % (a, z / 1e3, r["heading_deg"], r["sub_dx_mm"], r["sub_dz_mm"], dx, dy, 100 * (m[2] / u[2] - 1)), flush=True)
json.dump(out, open(os.path.join(OUT, "scan_change.json"), "w"), indent=1)
