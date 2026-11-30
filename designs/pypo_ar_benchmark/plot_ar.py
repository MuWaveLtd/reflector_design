"""Plots from the saved npz of ar_bench.py (run with PYTHONPATH set to a checkout holding beamdesign/validation)."""
import os, sys, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
os.environ.setdefault("AR_DESIGN", r"D:\rd-opt-runs\designs\oc35_optimised\offset_cassegrain_35m")
import reflector_design.validation.pypo_crosscheck as C
C.DESIGN = os.environ["AR_DESIGN"]
d, geo, g, fp = C.build(0.25)
A = np.array([g.H, 0.0, g.z_ap]); OUT = os.path.dirname(os.path.abspath(__file__))
def ar(E, pts):
    r = pts - A; rh = r / np.linalg.norm(r, axis=1)[:, None]
    e1 = np.array([1., 0, 0]) - (rh[:, 0])[:, None] * rh; e1 /= np.linalg.norm(e1, axis=1)[:, None]; e2 = np.cross(rh, e1)
    a, b = np.sum(E * e1, 1), np.sum(E * e2, 1)
    L, R = np.abs(a + 1j * b) / 2 ** .5, np.abs(a - 1j * b) / 2 ** .5
    return 20 * np.log10((L + R) / np.maximum(abs(L - R), 1e-12)), np.maximum(L, R)
Rs = [16456, 22944]
fig, ax = plt.subplots(2, 2, figsize=(11, 7), sharex=True)
for j, R in enumerate(Rs):
    for i, cut in enumerate(("xcut", "ycut")):
        z = np.load(os.path.join(OUT, "R%d_%s.npz" % (R, cut))); s = z["sel"]; p = z["pts"][s]
        ang = np.degrees(np.arctan2((p[:, 0] if cut == "xcut" else p[:, 1]) - (A[0] if cut == "xcut" else 0.0), p[:, 2] - A[2]))
        o = np.argsort(ang); a = ax[i, j]
        a2 = a.twinx()
        for lab, k, c in (("PyPO", "Epypo", "#1f5f8b"), ("package PO", "Epkg", "#c4622d")):
            arv, co = ar(z[k][s], p)
            a.plot(ang[o], arv[o], "-o", ms=2.5, lw=0.8, color=c, label=lab)
            a2.plot(ang[o], 20 * np.log10(co[o] / co.max()), color=c, lw=0.6, alpha=0.35)
        a.axhline(3, color="crimson", ls="--", lw=1); a.set_ylim(0, 30); a2.set_ylim(-120, 0)
        a.set_title("%.2f km, %s (heading 0)" % (R / 1e3 * 0 + {16456: 16.46, 22944: 22.94}[R], cut)); a.set_ylabel("AR, dB (solid)")
        a2.set_ylabel("co-pol level, dB (faint)")
        if i == 1: a.set_xlabel("angle off boresight, deg")
        if i == 0 and j == 0: a.legend(frameon=False, fontsize=8)
fig.suptitle("Axial ratio of the output beam, 35 m offset Cassegrain at 1/4 scale: PyPO vs package PO\n(3 dB limit dashed; faint lines = co-pol level, so AR over deep nulls is not meaningful)", fontsize=10)
fig.savefig(os.path.join(OUT, "ar_cuts.png"), dpi=140, bbox_inches="tight"); plt.close(fig)
fig, ax = plt.subplots(2, 3, figsize=(12, 7))
for j, R in enumerate(Rs):
    z = np.load(os.path.join(OUT, "R%d_map.npz" % R)); p = z["pts"]
    xs, ys = np.unique(np.round(p[:, 0], 9)), np.unique(np.round(p[:, 1], 9))
    ix = np.searchsorted(xs, np.round(p[:, 0], 9)); iy = np.searchsorted(ys, np.round(p[:, 1], 9))
    ims = []
    for k, lab in enumerate(("Epypo", "Epkg")):
        v, _ = ar(z[lab], p); M = np.full((len(ys), len(xs)), np.nan); M[iy, ix] = v; ims.append(M)
        h = ax[j, k].pcolormesh((xs - A[0]), ys, M, vmin=0, vmax=6, cmap="viridis", shading="auto")
        ax[j, k].set_title("%s, %.2f km: AR dB" % (("PyPO", "package PO")[k], {16456: 16.46, 22944: 22.94}[R])); ax[j, k].set_aspect("equal")
        ax[j, k].set_xlabel("x, m (1/4 scale)"); ax[j, k].set_ylabel("y, m")
    fig.colorbar(h, ax=ax[j, 1], shrink=0.8)
    h = ax[j, 2].pcolormesh(xs - A[0], ys, ims[1] - ims[0], vmin=-2, vmax=2, cmap="RdBu_r", shading="auto"); ax[j, 2].set_aspect("equal")
    ax[j, 2].set_title("package - PyPO, dB"); fig.colorbar(h, ax=ax[j, 2], shrink=0.8)
fig.suptitle("AR over the rectenna-sized map (21 x 21 points)", fontsize=10)
fig.savefig(os.path.join(OUT, "ar_maps.png"), dpi=140, bbox_inches="tight")
