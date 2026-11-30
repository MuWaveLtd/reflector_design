import json, os, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(OUT, "beam_radius20.json")))
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, (a, b) = plt.subplots(2, 1, figsize=(8.5, 8), sharex=True, gridspec_kw=dict(height_ratios=[3, 2]))
ks = list(R); ref = {o["z_km"]: o["r_area"] for o in R[ks[0]]}; cm = plt.get_cmap("viridis")
for i, k in enumerate(ks):
    c = cm(0.9 * i / (len(ks) - 1)); z = [o["z_km"] for o in R[k]]; r = [o["r_area"] for o in R[k]]
    a.plot(z, r, color=c, lw=1.6, label=k); b.plot(z, [x - ref[zz] for x, zz in zip(r, z)], color=c, lw=1.4)
    km = float(k.split("(")[1].split(" km")[0]); a.axvline(km, color=c, lw=0.6, ls=":")
a.set_ylabel("-3 dB beam radius, m (connected half-power lobe)"); a.legend(fontsize=8, frameon=False, loc="upper left")
b.set_ylabel("radius minus the 55 kft focus, m"); b.set_xlabel("propagation distance, km"); b.axhline(0, color="grey", lw=0.6)
a.set_title("35 m offset Cassegrain, 20 deg slant, focus set for 55-75 kft: -3 dB beam radius vs distance\n(GO aperture field + Fresnel, heading 0; dotted = distance each sub position is set for)", fontsize=10)
fig.savefig(os.path.join(OUT, "beam_radius_20deg_55-75kft.png"), dpi=150, bbox_inches="tight")
