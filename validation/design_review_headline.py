"""Headline design-review plot: 35 m, 20 deg slant, 55-75 kft, worst case over BOTH wing headings, without and with
the +-0.25 dB margin, per antenna type (values from designs/design_review/summary20.json).

    python -m validation.design_review_headline -> designs/design_review/figures20/headline_35m.png
"""
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "designs", "design_review")


def main():
    S = json.load(open(os.path.join(OUT, "summary20.json")))
    names = [d["design"] for d in S["least_power"]]
    least = [max(d["h0"], d["h90"]) for d in S["least_power"]]
    marg = [max(d["h0"], d["h90"]) for d in S["robust"]]
    lab = {"Offset Cassegrain (mount re-pointed)": "Offset Cassegrain\n(chosen)", "Offset Gregorian": "Offset Gregorian",
           "Axisymmetric Cassegrain": "Axisymmetric\nCassegrain"}
    plt.rcParams.update({"font.size": 12, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(figsize=(9, 5))
    x = range(len(names))
    ax.bar([i - 0.2 for i in x], least, 0.38, color="#9db7c9", label="Least power (no margin)")
    ax.bar([i + 0.2 for i in x], marg, 0.38, color=["#1f5f8b" if i == 0 else "#7a8791" for i in x],
           label="With ±0.25 dB margin")
    for i in x:
        ax.text(i - 0.2, least[i] + 1.5, "%.0f" % least[i], ha="center", fontsize=11)
        ax.text(i + 0.2, marg[i] + 1.5, "%.0f" % marg[i], ha="center", fontsize=12, fontweight="bold")
        ax.text(i + 0.2, marg[i] + 7, "+%.0f %%" % (100 * (marg[i] / least[i] - 1)), ha="center", fontsize=9, color="#555")
    ax.axhline(85, color="crimson", ls="--", lw=1.2)
    ax.annotate(" 85 kW\n source", (1.0, 85), xycoords=("axes fraction", "data"), va="center", fontsize=10, color="crimson")
    ax.set_xticks(list(x))
    ax.set_xticklabels([lab[n] for n in names])
    ax.set_ylabel("Worst-case source power, kW")
    ax.set_ylim(0, 130)
    ax.legend(frameon=False, loc="upper left", fontsize=10, ncol=2)
    ax.set_title("35 m dish, 20° slant, 55–75 kft, worst of both wing headings", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "figures20", "headline_35m.png"), dpi=150)
    print(list(zip(names, least, marg)))


if __name__ == "__main__":
    main()
