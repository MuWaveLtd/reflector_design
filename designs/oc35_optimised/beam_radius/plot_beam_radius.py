import json, os, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(OUT, "beam_radius.json")))
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, (a, b) = plt.subplots(2, 1, figsize=(8.5, 8.5), sharex=True, gridspec_kw=dict(height_ratios=[3, 2]))
base = {o["z_km"]: o["r_area"] for o in R[list(R)[0]]}
cm = plt.get_cmap("viridis"); n = len(R) - 1
for i, (k, v) in enumerate(R.items()):
    z = [o["z_km"] for o in v]; r = [o["r_area"] for o in v]
    unm = i == 0; c = "k" if unm else cm(0.9 * (i - 1) / max(n - 1, 1))
    a.plot(z, r, "--" if unm else "-", color=c, lw=1.6, label=k)
    if not unm:
        km = float(k.split("at ")[1].split(" km")[0]); a.axvline(km, color=c, lw=0.6, ls=":")
k0 = list(R)[1]; z0 = [o["z_km"] for o in R[k0]]
b.plot(z0, [o["rx"] for o in R[k0]], color="#c4622d", label="x half-width of the half-power lobe")
b.plot(z0, [o["ry"] for o in R[k0]], color="#1f5f8b", label="y half-width of the half-power lobe")
b.plot([o["z_km"] for o in R[list(R)[0]]], [o["rx"] for o in R[list(R)[0]]], "k--", lw=1, label="unmoved sub (x = y)")
b.legend(fontsize=8, frameon=False, title="15.46 km case (448 / 131 mm move)", title_fontsize=8)
a.set_ylabel("-3 dB beam radius, m (connected half-power lobe)"); a.legend(fontsize=7.5, frameon=False, loc="upper left")
b.set_ylabel("half-width, m"); b.set_xlabel("propagation distance, km")
a.set_title("35 m offset Cassegrain: -3 dB (half-power) beam radius vs distance, every focusing case\n(GO aperture field + Fresnel; dotted verticals = distance each sub position is set for)", fontsize=10)
fig.savefig(os.path.join(OUT, "beam_radius_vs_distance.png"), dpi=150, bbox_inches="tight")
