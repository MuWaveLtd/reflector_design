"""Figures of Pereira & Carvalho 2022 recreated with the package (validation/pereira_link.py), the paper's own data
(digitised, validation/pereira/pereira2022_digitised.json) overlaid as markers."""
import json, math, os
import numpy as np
import matplotlib

from reflector_design.beamdesign import em, horn
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reflector_design.beamdesign import horn_mm
from reflector_design.validation.pereira_link import OUT, A_H, RH_H, R_WG, F, L, feed

PAPER = dict(marker="o", ms=3.5, ls="none", color="0.25", label="Pereira 2022 (measured, digitised)")


def profile():
    ang = math.asin(A_H / RH_H)
    return [(0.0, R_WG), (0.05224, R_WG), (0.05224 + (A_H - R_WG) / math.tan(ang), A_H)]


def fig1b(res, ax):
    lam = 299792458 / 5.8e9
    w0, din, f = 0.04902, 0.87270, F
    zc = math.pi * w0 ** 2 / lam
    win = w0 * math.sqrt(1 + (din / zc) ** 2)
    Rin = din * (1 + (zc / din) ** 2)
    Rout = 1 / (1 / f - 1 / Rin)
    q = math.pi * win ** 2 / (lam * Rout)
    w1 = win / math.sqrt(1 + q ** 2)
    d1 = Rout / (1 + 1 / q ** 2)
    zr1 = math.pi * w1 ** 2 / lam
    z = np.linspace(0, L, 300)
    ax.plot(z, w1 * np.sqrt(1 + ((z - d1) / zr1) ** 2), "C0-", lw=1, label="QO theory (paper's parameters)")
    zh = np.linspace(0, din, 100)
    wh = w0 * np.sqrt(1 + ((din - zh) / zc) ** 2)
    ax.plot(zh, wh, "C0-", lw=1); ax.plot(L - zh, wh, "C0-", lw=1)
    d = res["axis"]["dish"]
    zz = [r["z"] for r in d]
    ax.plot(zz, [r["w_x"] for r in d], "C3--", label="package PO, $w_x$ (1/e$^2$ power)")
    ax.plot(zz, [r["w_y"] for r in d], "C1:", label="package PO, $w_y$ (offset plane)")
    h = res["axis"]["horn"]
    dd = res["axis"]["mouth_to_dish_centre_m"]
    ax.plot([dd - r["s"] for r in h], [r["w"] for r in h], "C2-.", label="package horn near field (mouth → dish)")
    ax.plot([L - dd + r["s"] for r in h], [r["w"] for r in h], "C2-.")
    ax.set(xlabel="z (m)", ylabel="beam radius w (m)", title="Fig. 1b: beam radius through the link", ylim=(0, 0.35))
    ax.annotate("QO waist %.3f m at %.2f m" % (w1, d1), (d1, w1), (3.3, 0.12), fontsize=7, arrowprops=dict(arrowstyle="->"))
    hp = res["axis"]["horn_pickup"]
    zz, fr = np.array([r["z"] for r in hp]), np.array([r["frac"] for r in hp])
    zpk = zz[int(np.argmax(fr))]
    a2 = ax.twinx()
    a2.plot(zz, 10 * np.log10(fr / fr.max()), "k-", lw=0.9, alpha=0.7, label="package PO: power a receiving horn picks up (right axis)")
    a2.set_ylabel("horn pickup (dB re peak)", fontsize=8); a2.set_ylim(-6, 0.5)
    a2.axvline(2.45, color="0.3", lw=0.8, ls="--")
    a2.text(2.47, -4.4, "measured focus 2.45 m", fontsize=7)
    a2.plot([zpk], [0], "kv", ms=5)
    top = zz[fr >= fr.max() * 10 ** -0.03]
    a2.text(zpk + 0.05, -0.45, "pickup peak %.2f m\n(within 0.3 dB: %.1f-%.1f m)" % (zpk, top.min(), top.max()), fontsize=7)
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7, loc="lower left")


def fig2(axb, axd):
    th = np.arange(0, 90.01, 0.5)
    em.set_frequency(5.8e9)
    r = horn_mm.solve(profile(), 5.8e9, n_evan=8, thetas=th)
    g0 = r.gain_dbi()
    for P, nm, st in ((r.E, "E-plane", "C0-"), (r.H, "H-plane", "C3-")):
        axb.plot(th, g0 + 20 * np.log10(np.abs(P) / abs(P[0]) + 1e-12), st, label="mode matching, %s" % nm)
    fp = feed(5.8e9)
    E, H = horn.principal_patterns(fp.a, fp.S, th.tolist(), nr=200)
    E, H = np.asarray(E), np.asarray(H)
    # analytic directivity from the patterns: 4 pi |co(0)|^2 / integral
    w = (np.abs(E) ** 2 + np.abs(H) ** 2) / 2 * np.sin(np.radians(th))
    ga = 10 * np.log10(2 * abs(E[0]) ** 2 / (np.sum(w) * math.radians(0.5)))
    axb.plot(th, ga + 20 * np.log10(np.abs(E) / abs(E[0])), "C0:", label="analytic (full), E-plane")
    axb.plot(th, ga + 20 * np.log10(np.abs(H) / abs(H[0])), "C3:", label="analytic (full), H-plane")
    axb.axhline(19.7, color="0.3", lw=0.8, ls="--")
    axb.text(60, 20.3, "CST peak 19.7 dB (Fig. 2b)", fontsize=7)
    axb.set(xlim=(0, 90), ylim=(-25, 25), xlabel="θ (deg)", ylabel="gain (dBi)",
            title="Fig. 2b: horn pattern (MM %.2f dBi, analytic %.2f dBi)" % (g0, ga))
    axb.legend(fontsize=7, loc="lower left")
    fs = np.arange(4.6, 6.61, 0.05)
    s11 = []
    for f in fs:
        em.set_frequency(f * 1e9)
        s11.append(20 * math.log10(abs(horn_mm.solve(profile(), f * 1e9, n_evan=8, thetas=np.array([0.0])).s11) + 1e-30))
    dg = json.load(open(os.path.join(OUT, "pereira2022_digitised.json")))
    for k, c in (("S11_tx", "0.25"), ("S22_rx", "0.6")):
        d = np.asarray(dg["fig2d_return_loss_dB"][k])
        axd.plot(d[:, 0], d[:, 1], marker="o", ms=2.5, ls="none", color=c, label="measured %s (digitised)" % k)
    axd.plot(fs, s11, "C0-", label="mode matching: guide + flare only\n(the coax probe is not modelled)")
    axd.set(xlabel="frequency (GHz)", ylabel="return loss (dB)", ylim=(-50, 0), title="Fig. 2d: horn return loss")
    axd.legend(fontsize=7)


def fig3b(res, dg, ax):
    d = np.asarray(dg["fig3b_S21_dB"])
    ax.plot(d[:, 0], d[:, 1], **PAPER)
    for pol, st, nm in (("y", "C0-", "E vertical"), ("x", "C3--", "E horizontal")):
        m = np.asarray(res["freq"][pol])
        ax.plot(m[:, 0], m[:, 1], st, label="package PO link, %s" % nm)
    m = np.asarray(res["freq"]["y"])
    g = dg["fig2d_return_loss_dB"]
    mis = [10 * math.log10((1 - 10 ** (np.interp(f, *np.asarray(g["S11_tx"]).T) / 10)) *
                           (1 - 10 ** (np.interp(f, *np.asarray(g["S22_rx"]).T) / 10))) for f in m[:, 0]]
    ax.plot(m[:, 0], m[:, 1] + np.asarray(mis), "C2-.", label="PO link × measured horn mismatch (Fig. 2d)")
    ax.axvline(4.55, color="0.6", lw=0.6); ax.text(4.57, -11.5, "TE11 cutoff\n(r = 19.3 mm)", fontsize=7)
    ax.set(xlabel="frequency (GHz)", ylabel="S21 (dB)", ylim=(-12, 0), xlim=(4.5, 7.1), title="Fig. 3b: link S21 vs frequency")
    ax.legend(fontsize=7, loc="lower center")


def fig5(res, dg, axa, axb):
    for k, ax, lab, dk in (("dx", axa[0], "Rx horn X offset (cm)", "fig5a_X_cm"), ("dz", axa[1], "Tx horn Z offset (cm)", "fig5a_Z_cm"),
                           ("elev", axb[0], "Tx vertical angle (deg)", "fig5b_vert_deg"), ("yaw", axb[1], "Tx horizontal angle (deg)", "fig5b_horiz_deg")):
        d = np.asarray(dg[dk])
        ax.plot(d[:, 0], d[:, 1], **PAPER)
        for pol, st, nm in (("y", "C0-", "E vertical"), ("x", "C3--", "E horizontal")):
            m = np.asarray(res[k][pol])
            ax.plot(m[:, 0], m[:, 1], st, label="package PO link, %s" % nm)
        ax.axhline(-3.01, color="0.6", lw=0.6)
        ax.set(xlabel=lab, ylabel="S21 (dB)", ylim=(-10, -1.5))
        ax.legend(fontsize=7, loc="lower center")
    axa[0].set_title("Fig. 5a: position sensitivity")
    axb[0].set_title("Fig. 5b: attitude sensitivity")
    axb[0].axvline(res["horn"]["elev_nominal_deg"], color="0.6", lw=0.6, ls=":")


def main():
    res = json.load(open(os.path.join(OUT, "pereira_link.json")))
    dg = json.load(open(os.path.join(OUT, "pereira2022_digitised.json")))
    fig, ax = plt.subplots(figsize=(7, 4.2)); fig1b(res, ax); fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig1b_beam_radius.png"), dpi=150)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.4)); fig2(*ax); fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig2_horn.png"), dpi=150)
    fig, ax = plt.subplots(figsize=(8, 4.4)); fig3b(res, dg, ax); fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig3b_s21_vs_frequency.png"), dpi=150)
    fig, ax = plt.subplots(2, 2, figsize=(12, 8)); fig5(res, dg, ax[:, 0], ax[:, 1]); fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig5_sensitivity.png"), dpi=150)
    # Table 5: efficiency reduction at +-5 from the best value of each sweep
    t5 = {}
    for k, s in (("dz", "Z_cm"), ("dx", "X_cm"), ("elev", "vert_deg"), ("yaw", "horiz_deg")):
        m = np.asarray(res[k]["y"]); x, v = m[:, 0], 10 ** (m[:, 1] / 10)
        i = int(np.argmax(v)); x0 = x[i]
        t5[s] = {str(dd): round(100 * (1 - np.interp(x0 + dd, x, v) / v[i]), 1) for dd in (-5, 5) if x[0] <= x0 + dd <= x[-1]}
        t5[s]["optimum_at"] = float(x0)
    json.dump(dict(table5_model_pct=t5, table5_paper_pct=dg["table5_efficiency_reduction_pct"]),
              open(os.path.join(OUT, "table5_model.json"), "w"), indent=1)
    print(json.dumps(t5))


if __name__ == "__main__":
    main()
