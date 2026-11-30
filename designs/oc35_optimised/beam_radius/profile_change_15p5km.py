import json, os, numpy as np
from reflector_design.beamdesign import pypo_link as pl
from reflector_design.beamdesign.nearfield import fresnel_grid
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT = os.path.dirname(os.path.abspath(__file__))
d, spec, geo, fp = pl.load(r"D:\rd-opt-runs\designs\oc35_optimised\offset_cassegrain_35m")
r = [x for x in json.load(open(os.path.join(OUT, "moves_slant0.json"))) if x["heading_deg"] == 0.0 and abs(x["range_m"] - 15464) < 1][0]
z = r["range_m"]; g = np.arange(-100, 100.01, 0.5); H = geo.H
cases = [("sub not moved", (0, 0, 0), "#7a7a7a", "--"), ("sub moved to focus (dx %.0f, dz %.0f mm)" % (r["sub_dx_mm"], r["sub_dz_mm"]), (r["sub_dx_mm"] / 1e3, 0, r["sub_dz_mm"] / 1e3), "#1f5f8b", "-")]
fig = plt.figure(figsize=(12, 8)); axs = [fig.add_subplot(2, 3, k + 1) for k in range(6)]
res = {}
for n, (lab, T, c, ls) in enumerate(cases):
    xs, ys, A, h = geo.aperture_field(T); gc = np.arange(-500.0, 500.01, 2.0); Sc = np.nan_to_num(fresnel_grid(xs, ys, A, h, z, H + gc, gc)); ic, jc = np.unravel_index(np.argmax(Sc), Sc.shape)
    S = np.nan_to_num(np.asarray(fresnel_grid(xs, ys, A, h, z, H + gc[ic] + g, gc[jc] + g))); off = (float(gc[ic]), float(gc[jc]))
    i, j = np.unravel_index(np.argmax(S), S.shape); pk = S[i, j]; N = S / pk; res[lab] = dict(peak=float(pk), peak_offset_from_axis_m=off)
    im = axs[n].pcolormesh(g - g[i], g - g[j], 10 * np.log10(np.maximum(N.T, 1e-4)), vmin=-30, vmax=0, cmap="viridis", shading="auto")
    axs[n].contour(g - g[i], g - g[j], N.T, [0.5], colors="w", linewidths=1); axs[n].set_aspect("equal"); axs[n].set_xlim(-80, 80); axs[n].set_ylim(-80, 80)
    axs[n].set_title(lab, fontsize=9); axs[n].set_xlabel("x, m"); axs[n].set_ylabel("y, m")
    for k, cut in enumerate((N[:, j], N[i, :])):
        axs[3 + k].plot(g - (g[i] if k == 0 else g[j]), cut, color=c, ls=ls, lw=1.6, label=lab)
        axs[5].plot(g - (g[i] if k == 0 else g[j]), 10 * np.log10(np.maximum(cut, 1e-4)), color=c, ls=ls if k == 0 else ":", lw=1.2)
fig.colorbar(im, ax=axs[2]); axs[2].remove() if False else None
for k, nm in ((3, "x cut through peak"), (4, "y cut through peak")):
    axs[k].set_title(nm, fontsize=9); axs[k].set_xlim(-80, 80); axs[k].axhline(0.5, color="crimson", ls=":", lw=0.8); axs[k].set_ylabel("density / peak"); axs[k].set_xlabel("m from peak")
axs[3].legend(fontsize=7, frameon=False); axs[5].set_title("dB re peak (x solid/dashed, y dotted)", fontsize=9); axs[5].set_ylim(-30, 1); axs[5].set_xlim(-80, 80)
axs[2].axis("off")
fig.suptitle("35 m offset Cassegrain at 15.46 km (55 kft, slant 0), heading 0: sub not moved vs moved to focus\n(density maps in dB re each peak, white = half power; GO + Fresnel)", fontsize=10)
fig.savefig(os.path.join(OUT, "profile_change_15p5km.png"), dpi=140, bbox_inches="tight"); print(json.dumps(res))
