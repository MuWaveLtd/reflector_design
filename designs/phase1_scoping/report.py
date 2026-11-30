import csv, glob, json, os, re
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
T = "D:/reflector_design/designs/phase1_scoping"
def rows(f): return list(csv.DictReader(open(f)))
def load(pat):
    out = {}
    for f in sorted(glob.glob(T + "/" + pat + "/operating_table.csv")):
        d = float(re.search(r"_D([\d.]+)", f.replace("\\", "/")).group(1)); out[d] = rows(f)
    return out
P = [("Offset Cassegrain, dual-mode horn, fixed guess (18 deg / 16 dB / S 0.12)", "oc_dm_fixed_D*"),
     ("Offset Cassegrain, conical horn, CMA-optimised", "oc_conopt_D*"),
     ("Offset Gregorian, dual-mode horn, fixed guess (38 deg / 20 dB / S 0.19)", "og_dm_fixed_D*"),
     ("Offset Gregorian, conical horn, CMA-optimised", "og_conopt_D*")]
fig, ax = plt.subplots(2, 2, figsize=(13, 9), sharex=True, sharey=True)
md = []
for a, (title, pat) in zip(ax.flat, P):
    data = load(pat)
    for d, r in data.items():
        a.plot([float(x["range_m"]) for x in r], [float(x["inband_pct"]) for x in r], "o-", ms=4, label="D=%.1f m" % d)
    a.axhline(80, color="k", ls=":", lw=1); a.set_title(title, fontsize=9); a.grid(alpha=.3); a.legend(fontsize=7, ncol=2)
    md.append("### %s\n\n| D (m) | 10 m | 15 m | 20 m | 25 m | 30 m | min |\n|---|---|---|---|---|---|---|" % title)
    for d, r in data.items():
        v = [float(x["inband_pct"]) for x in r]
        md.append("| %.1f | %s | %.1f |" % (d, " | ".join("%.1f%% / %.0f W / %.1f,%.1f" % (float(x["inband_pct"]), float(x["source_W"]), float(x["sub_dx_mm"]), float(x["sub_dz_mm"])) for x in r), min(v)))
    md.append("")
fin = rows(T + "/oc_dm_opt_D3.2_FINAL/operating_table.csv"); con = rows(T + "/oc_conopt_opt_D3.2/operating_table.csv")
ax[0][0].plot([float(x["range_m"]) for x in fin], [float(x["inband_pct"]) for x in fin], "k-s", lw=2.5, label="FINAL 3.2 m, horn-optimised")
ax[0][0].legend(fontsize=7, ncol=2)
for a in ax[1]: a.set_xlabel("distance (m)")
for a in ax[:, 0]: a.set_ylabel("in-band (%)")
fig.tight_layout(); fig.savefig(T + "/phase1_inband_vs_distance.png", dpi=130)
S = json.load(open(T + "/oc_D3.2_sub_study/sub_study.json"))["rows"]
dd = json.load(open(T + "/oc_dm_opt_D3.2_FINAL/design.json")); g = dd["geometry"]
open(T + "/_tables.md", "w").write("\n".join(md))
sub = ["| range (m) | in-band % | sub dx (mm) | sub dz (mm) | along axis (mm) | across (mm) | loss pts @1 mm along/across/x/z | @5 mm along/across/x/z |", "|---|---|---|---|---|---|---|---|"]
for s in S:
    L = s["loss"]
    sub.append("| %g | %.1f | %.1f | %.1f | %.1f | %.1f | %s | %s |" % (s["R"], s["inband"], s["dx"], s["dz"], s["along"], s["across"],
               "/".join("%.1f" % L["%s_1" % k] for k in ("along", "across", "x", "z")), "/".join("%.1f" % L["%s_5" % k] for k in ("along", "across", "x", "z"))))
open(T + "/_sub_table.md", "w").write("\n".join(sub))
print("\n".join(sub)); print(dd["choice"], dd["horn"].get("aperture_radius"), g["sub_rim_chord"], g["sub_rim_width"], g["magnification"], g["sub_move_axis_deg"], g["hyperbola_2a"])
al = [s["along"] for s in S]; print("along", min(al), max(al), "dx", min(s["dx"] for s in S), max(s["dx"] for s in S), "dz", min(s["dz"] for s in S), max(s["dz"] for s in S))
print("loss 1mm max", max(max(s["loss"][k] for k in s["loss"] if k.endswith("_1")) for s in S), "2mm", max(max(s["loss"][k] for k in s["loss"] if k.endswith("_2")) for s in S), "0.5", max(max(s["loss"][k] for k in s["loss"] if k.endswith("_0.5")) for s in S))
