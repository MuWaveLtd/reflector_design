"""Bar chart (35 m, by type) and line chart (by dish) from ONE data source: full_b3 rank files, both headings, no margin.
Every plotted value is also written to values.csv."""
import os, csv, json
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import reflector_design.validation.design_review_optimised as m
OUT = os.path.dirname(os.path.abspath(__file__))
SRC = r"D:\reflector_design\designs\design_review_opt\full_b3"
def val(a, D): return json.load(open(os.path.join(SRC, "%s_%g_rank.json" % (a, D))))["worst_kW"]
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
rows = [(a, D, val(a, D)) for a in m.TYPES for D in m.DIAMETERS]
with open(os.path.join(OUT, "values.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["type", "D_m", "worst_kW_both_headings_no_margin"]); w.writerows([(a, D, round(v, 2)) for a, D, v in rows])
fig, ax = plt.subplots(figsize=(6.2, 4.4))
for i, (a, t) in enumerate(m.TYPES.items()):
    v = val(a, 35.0); ax.bar(i, v, 0.6, color=t["color"]); ax.text(i, v + 1, "%.1f" % v, ha="center", fontsize=9)
ax.set_xticks(range(4)); ax.set_xticklabels([t["label"].replace(" ", "\n", 1) for t in m.TYPES.values()], fontsize=8)
ax.set_ylabel("Worst-case source power, kW"); ax.set_ylim(0, 100); ax.set_title("35 m dish: worst of all 30 cases (both wing headings),\nleast power (no margin)", fontsize=10)
fig.savefig(os.path.join(OUT, "bar_35m_by_type.png"), dpi=150, bbox_inches="tight")
fig, ax = plt.subplots(figsize=(6.5, 4.6)); ys = []
for a, t in m.TYPES.items():
    p = [(D, val(a, D)) for D in m.DIAMETERS]; ys += [y for _, y in p]
    ax.plot(*zip(*p), marker="o", color=t["color"], label=t["label"])
    for D, y in p:
        if D in (30.0, 35.0, 40.0): ax.annotate("%.1f" % y, (D, y), textcoords="offset points", xytext=(0, 6), ha="center", fontsize=7, color=t["color"])
ax.set_ylim(min(ys) - 5, max(ys) + 6); ax.set_xticks(m.DIAMETERS); ax.set_xlabel("Main dish diameter, m")
ax.set_ylabel("Worst-case source power, kW"); ax.legend(fontsize=8, frameon=False); ax.set_title("Power vs dish diameter: worst of all 30 cases (both wing headings),\nleast power (no margin)", fontsize=10)
fig.savefig(os.path.join(OUT, "line_power_vs_dish.png"), dpi=150, bbox_inches="tight")
