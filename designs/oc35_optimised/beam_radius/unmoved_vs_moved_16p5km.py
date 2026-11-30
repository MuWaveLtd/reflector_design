import json, os, numpy as np
from reflector_design.beamdesign import pypo_link as pl
from reflector_design.beamdesign.nearfield import fresnel_grid
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT = os.path.dirname(os.path.abspath(__file__))
d, spec, geo, fp = pl.load(r"D:\rd-opt-runs\designs\oc35_optimised\offset_cassegrain_35m")
r = [x for x in d["operating"] if abs(x["range_m"] - 16456.4) < 1 and (x.get("heading_deg") or 0) == 0.0][0]
z = r["range_m"]; g = np.arange(-70, 70.01, 0.25); H = geo.H
cases = [("sub not moved", (0.0, 0.0, 0.0), "#7a7a7a", "--"), ("sub moved to focus (dx %.0f, dz %.0f mm)" % (r["sub_dx_mm"], r["sub_dz_mm"]), (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3), "#1f5f8b", "-")]
fig, ax = plt.subplots(2, 2, figsize=(11, 7.5), gridspec_kw=dict(height_ratios=[3, 2])); out = {}
for lab, T, c, ls in cases:
    xs, ys, A, h = geo.aperture_field(T); S = np.nan_to_num(np.asarray(fresnel_grid(xs, ys, A, h, z, H + g, g)))
    i, j = np.unravel_index(np.argmax(S), S.shape); pk = S[i, j]; S = S / pk; w = []
    for k, (cut, c0) in enumerate(((S[:, j], g[i]), (S[i, :], g[j]))):
        gg = g - c0; ax[0, k].plot(gg, cut, color=c, ls=ls, lw=1.8, label=lab); ax[1, k].plot(gg, 10 * np.log10(np.maximum(cut, 1e-6)), color=c, ls=ls, lw=1.4)
        kk = np.where(cut >= 0.5)[0]; w.append(0.5 * (kk.max() - kk.min()) * 0.25)
    out[lab] = dict(half_width_3dB_m=w, peak_density_per_W=float(pk), peak_at_m=[float(g[i]), float(g[j])])
    print(lab, "half-power half-width x %.2f y %.2f m, peak (W/m2 per W) %.3e at x %.1f y %.1f" % (w[0], w[1], pk, g[i], g[j]))
for k, nm in enumerate(("x (offset plane)", "y")):
    ax[0, k].set_title("cut along %s through the peak" % nm, fontsize=10); ax[0, k].axhline(0.5, color="crimson", ls=":", lw=0.8)
    ax[1, k].axhline(-3, color="crimson", ls=":", lw=0.8); ax[0, k].set_xlim(-45, 45); ax[1, k].set_xlim(-45, 45); ax[1, k].set_ylim(-30, 1)
    ax[0, k].set_ylabel("density / peak"); ax[1, k].set_ylabel("dB re peak"); ax[1, k].set_xlabel("distance from the peak, m")
ax[0, 0].legend(fontsize=8, frameon=False)
fig.suptitle("35 m offset Cassegrain at 16.46 km (55 kft, 20 deg slant): sub not moved vs moved to focus\n(density normalised to each curve's own peak; GO + Fresnel, heading 0; red dotted = half power)", fontsize=10)
fig.savefig(os.path.join(OUT, "density_unmoved_vs_moved_16p5km.png"), dpi=150, bbox_inches="tight"); json.dump(out, open(os.path.join(OUT, "unmoved_vs_moved_16p5km.json"), "w"), indent=1)
