"""Heatmaps drawn from delivered Phase 3 density CSVs (read back from the files, as the receiving team would), one panel
per file on a common colour scale, with the 25 and 40 W/m^2 band edges.

    python -m validation.csv_heatmaps <csv folder> <out png> [--asym]   (--asym: S(x,y) - S(-x,y) per file)
"""
import glob, math, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read(path):
    lines = open(path, encoding="utf-8").read().splitlines()
    k = lines.index("#POWER DATA")
    meta = {l.split(",")[0].strip(): l.split(",")[1].strip() for l in lines[1:k]}
    S = np.loadtxt(lines[k + 1:], delimiter=",")                       # S[row = y, column = x]
    n, c = int(meta["GRID X SIZE"]), int(meta["RECTENNA CENTRE COLUMN"])
    cell = math.sqrt(float(meta["CELL AREA"]))
    assert S.shape == (int(meta["GRID Y SIZE"]), n)
    return meta, S, (np.arange(n) - (c - 1)) * cell


def main(folder, out):
    files = sorted(glob.glob(os.path.join(folder, "phase3_powerdensity_*.csv")),
                   key=lambda p: float(read_meta(p)["PROPAGATION DISTANCE"]))
    data = [read(p) for p in files]
    vmax = max(S.max() for _, S, _ in data)
    nc = 4
    nr = math.ceil(len(data) / nc)
    fig, axs = plt.subplots(nr, nc, figsize=(4.1 * nc, 3.9 * nr), squeeze=False)
    for ax, (meta, S, g) in zip(axs.flat, data):
        im = ax.imshow(S, origin="lower", extent=[g[0], g[-1], g[0], g[-1]], cmap="inferno", vmin=0, vmax=vmax)
        ax.contour(g, g, S, levels=[25, 40], colors=["cyan", "white"], linewidths=0.9)
        ax.set_title("%.0f km, %.1f kW, peak %.1f W/m²" % (float(meta["PROPAGATION DISTANCE"]) / 1e3,
                                                           float(meta["TRANSMITTER POWER"]) / 1e3, S.max()), fontsize=9)
        ax.set_xlim(-40, 40); ax.set_ylim(-40, 40)
        ax.tick_params(labelsize=7)
    for ax in axs.flat[len(data):]:
        ax.axis("off")
    for ax in axs[-1]:
        ax.set_xlabel("x (m)", fontsize=8)
    for ax in axs[:, 0]:
        ax.set_ylabel("y (m)", fontsize=8)
    fig.colorbar(im, ax=axs, shrink=0.6, label="incident power density, W/m² (cyan 25, white 40)")
    fig.suptitle("35 m offset Cassegrain, incident power density read from the CSVs (plane at right angles to the beam)", fontsize=12)
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print("wrote", out)


def main_asym(folder, out):
    """x-asymmetry per file: S(x, y) - S(-x, y) in % of the peak (diverging, common scale), with the 25 W/m^2 contour
    (solid) and its mirror in x (dashed), and the beam centroid shift."""
    files = sorted(glob.glob(os.path.join(folder, "phase3_powerdensity_*.csv")),
                   key=lambda p: float(read_meta(p)["PROPAGATION DISTANCE"]))
    data = [read(p) for p in files]
    D = [100 * (S - S[:, ::-1]) / S.max() for _, S, _ in data]          # columns are x, centred on the middle column
    lim = max(abs(d).max() for d in D)
    nc = 5
    nr = math.ceil(len(data) / nc)
    fig, axs = plt.subplots(nr, nc, figsize=(3.7 * nc, 3.8 * nr), squeeze=False)
    for ax, (meta, S, g), d in zip(axs.flat, data, D):
        im = ax.imshow(d, origin="lower", extent=[g[0], g[-1], g[0], g[-1]], cmap="RdBu_r", vmin=-lim, vmax=lim)
        ax.contour(g, g, S, levels=[25], colors="k", linewidths=1.0)
        ax.contour(-g, g, S, levels=[25], colors="k", linewidths=1.0, linestyles="--")
        w = S * (S >= S.max() / 2)
        cx = float((w.sum(0) * g).sum() / w.sum())
        ax.axvline(0, color="0.5", lw=0.6, ls=":")
        ax.set_title("%.0f km: max %.1f %%, shift %+.2f m" % (float(meta["PROPAGATION DISTANCE"]) / 1e3, abs(d).max(), cx), fontsize=9)
        ax.set_xlim(-30, 30); ax.set_ylim(-30, 30)
        ax.tick_params(labelsize=7)
    for ax in axs.flat[len(data):]:
        ax.axis("off")
    for ax in axs[-1]:
        ax.set_xlabel("x (m)", fontsize=8)
    for ax in axs[:, 0]:
        ax.set_ylabel("y (m)", fontsize=8)
    fig.colorbar(im, ax=axs, shrink=0.6, label="S(x, y) − S(−x, y), % of peak (0 = symmetric in x)")
    fig.suptitle("x-asymmetry of each file (red: more power at +x, blue: at −x). Solid: 25 W/m² contour; dashed: its mirror in x",
                 fontsize=11)
    fig.savefig(out, dpi=110, bbox_inches="tight")
    assert all(np.allclose(S, S[::-1, :], atol=1e-3) for _, S, _ in data)     # self-check: exactly symmetric in y
    print("wrote", out)


def read_meta(path):
    meta = {}
    for l in open(path, encoding="utf-8"):
        if l.startswith("#POWER DATA"):
            break
        if not l.startswith("#"):
            meta[l.split(",")[0].strip()] = l.split(",")[1].strip()
    return meta


if __name__ == "__main__":
    (main_asym if "--asym" in sys.argv else main)(*[a for a in sys.argv[1:] if a != "--asym"])
