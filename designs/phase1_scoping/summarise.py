import csv, glob, os, re, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = "D:/rd-phase1-out"
T = {"offset_gregorian": "Gregorian", "offset_cassegrain": "Cassegrain"}
runs = {}
for f in glob.glob(OUT + "/offset_*/operating_table.csv"):
    m = re.search(r"(offset_\w+?)_rp([\d.]+)_D([\d.]+)", f.replace("\\", "/"))
    if not os.path.exists(os.path.dirname(f).replace("\\", "/") + ".done") and not os.path.exists(OUT + "/" + os.path.basename(os.path.dirname(f)) + ".done"):
        continue
    t, rp, d = m.group(1), m.group(2), float(m.group(3))
    runs[(t, rp, d)] = list(csv.DictReader(open(f)))
def md():
    L = []
    for (t, rp, d), rows in sorted(runs.items(), key=lambda k: (k[0][0], k[0][1], k[0][2])):
        L.append("| %s | %s | %.1f | " % (T[t], "0.3 m" if rp != "0" else "off", d) +
                 " | ".join("%s%% / %s W / %s,%s" % (r["inband_pct"], r["source_W"], r["sub_dx_mm"], r["sub_dz_mm"]) for r in rows) + " |")
    h = "| type | repoint | D (m) | 10 m | 15 m | 20 m | 25 m | 30 m |\n|---|---|---|---|---|---|---|---|\n"
    return h + "\n".join(L)
if __name__ == "__main__":
    print(md())
    if "--plot" in sys.argv:
        fig, ax = plt.subplots(2, 2, figsize=(11, 8), sharex=True, sharey=True)
        for i, rp in enumerate(["0", "0.3"]):
            for j, t in enumerate(T):
                a = ax[i][j]
                for (tt, r, d), rows in sorted(runs.items()):
                    if tt == t and r == rp:
                        a.plot([float(x["range_m"]) for x in rows], [float(x["inband_pct"]) for x in rows], "o-", label="D=%.1f m" % d)
                a.set_title("%s, repoint %s" % (T[t], "0.3 m" if rp != "0" else "off")); a.grid(alpha=.3); a.legend(fontsize=8)
        for a in ax[1]: a.set_xlabel("distance (m)")
        for a in ax[:, 0]: a.set_ylabel("in-band (%)")
        fig.tight_layout(); fig.savefig(OUT + "/phase1_dish_sweep2.png", dpi=130)
