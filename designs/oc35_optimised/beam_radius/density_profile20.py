"""Density profile normalised to the peak at each case's own range (20 deg slant, 55-75 kft), x and y cuts through the peak.
GO aperture field + Fresnel on the beam-normal plane (no loss factors, no cos psi)."""
import json, os, numpy as np
from reflector_design.beamdesign import pypo_link as pl
from reflector_design.beamdesign.nearfield import fresnel_grid
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT = os.path.dirname(os.path.abspath(__file__))
d, spec, geo, fp = pl.load(r"D:\rd-opt-runs\designs\oc35_optimised\offset_cassegrain_35m")
mv = [r for r in json.load(open(os.path.join(OUT, "moves_slant20.json"))) if r["heading_deg"] == 0.0]
g = np.arange(-70, 70.01, 0.25); H = geo.H; res = {}
fig, ax = plt.subplots(2, 2, figsize=(11, 7.5), gridspec_kw=dict(height_ratios=[3, 2]))
cm = plt.get_cmap("viridis")
for n, r in enumerate(mv):
    z = r["range_m"]; kft = (z * 0.9396926 + 1300) / 304.8; c = cm(0.9 * n / (len(mv) - 1))
    xs, ys, A, h = geo.aperture_field((r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3))
    gc = np.arange(-400.0, 400.01, 2.0); Sc = np.nan_to_num(fresnel_grid(xs, ys, A, h, z, H + gc, gc)); ic, jc = np.unravel_index(np.argmax(Sc), Sc.shape)
    S = np.nan_to_num(np.asarray(fresnel_grid(xs, ys, A, h, z, H + gc[ic] + g, gc[jc] + g))); i, j = np.unravel_index(np.argmax(S), S.shape); S = S / S[i, j]
    lab = "%.0f kft (%.2f km)" % (kft, z / 1e3); res[lab] = dict(x_m=g.tolist(), cut_x=S[:, j].tolist(), cut_y=S[i, :].tolist(), peak_at_m=[float(g[i]), float(g[j])])
    for k, (cut, nm) in enumerate(((S[:, j], "x (offset plane)"), (S[i, :], "y"))):
        gg = g - (g[i] if k == 0 else g[j])
        ax[0, k].plot(gg, cut, color=c, lw=1.5, label=lab)
        ax[1, k].plot(gg, 10 * np.log10(np.maximum(cut, 1e-6)), color=c, lw=1.2)
        ax[0, k].set_title("cut along %s through the peak" % nm, fontsize=10)
for k in range(2):
    ax[0, k].axhline(0.5, color="crimson", ls="--", lw=0.8); ax[0, k].set_xlim(-45, 45); ax[1, k].set_xlim(-45, 45)
    ax[1, k].set_ylim(-30, 1); ax[1, k].axhline(-3, color="crimson", ls="--", lw=0.8); ax[1, k].set_xlabel("distance from the peak in the beam-normal plane, m")
    ax[0, k].set_ylabel("density / peak"); ax[1, k].set_ylabel("dB re peak")
ax[0, 0].legend(fontsize=8, frameon=False)
fig.suptitle("35 m offset Cassegrain, 20 deg slant: density profile normalised to the peak at each case's own range\n(sub position set for that range; GO + Fresnel, heading 0; red dashed = half power)", fontsize=10)
fig.savefig(os.path.join(OUT, "density_profile_20deg_55-75kft.png"), dpi=150, bbox_inches="tight")
json.dump(res, open(os.path.join(OUT, "density_profile20.json"), "w"))
