"""Radiation patterns of Granet's (2002) four examples: our vector PO (beamdesign.po_dual) and the design tool's GO
aperture field against his Figs. 6b-9b ("theoretical Gaussian feed with a -12 dB taper at theta_e").

Figure readings (from the printed plots, about +-0.5 dB and +-0.1 deg): peak gain (also quoted in the captions),
first sidelobe level and angle (the E/H/45-plane curves differ by up to ~2 dB; the range is given) and the
cross-polar peak.

Run: python -m validation.granet_patterns   (about 3-4 minutes: the 100 lambda examples dominate)
"""
import math, time
import numpy as np
from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign import em
from reflector_design.validation.granet_benchmark import TABLE5, granet_option1, build_ours, GaussianFeed

# read off Figs. 6b-9b: (peak dBi, first sidelobe dBi range, its |angle| deg range, cross-pol peak dBi, plot range deg)
FIGURES = {
    1: dict(fig="6b", peak=48.3, sl=(23.0, 23.5), sl_deg=(0.95, 1.1), xp=7.0, span=4.0),
    2: dict(fig="7b", peak=48.7, sl=(24.5, 25.0), sl_deg=(1.0, 1.1), xp=4.5, span=4.0),
    3: dict(fig="8b", peak=40.9, sl=(17.0, 18.0), sl_deg=(2.3, 2.5), xp=6.0, span=6.0),
    4: dict(fig="9b", peak=36.1, sl=(11.5, 13.2), sl_deg=(4.6, 4.9), xp=-2.5, span=6.0),
}


def go_cut(o, phi_deg, tdeg):
    """Far-field gain cut (dBi) of the design tool's GO aperture field (per watt of feed power)."""
    lam, k = em.cfg.lam, em.cfg.k
    xs, ys, A, h = o.aperture_field()
    X, Y = np.meshgrid(np.asarray(xs), np.asarray(ys), indexing="ij")
    A = np.asarray(A)
    out = []
    for t in tdeg:
        th, ph = math.radians(abs(t)), math.radians(phi_deg if t >= 0 else phi_deg + 180)
        s = np.sum(A * np.exp(1j * k * math.sin(th) * (X * math.cos(ph) + Y * math.sin(ph)))) * h * h
        out.append(10 * math.log10(max(4 * math.pi / lam ** 2 * abs(s) ** 2 * ((1 + math.cos(th)) / 2) ** 2, 1e-30)))
    return out


def run(ex):
    lam = em.cfg.lam
    p = TABLE5[ex]
    g = granet_option1(**{k: p[k] for k in ("sigma", "Dm", "F", "h", "beta", "Dsx")})
    f = FIGURES[ex]
    o, _ = build_ours(ex, g, lam, GaussianFeed(g["theta_e"]))
    t0 = time.time()
    r = po_dual.patterns(o, po_dual.gaussian_feed(g["theta_e"]), "x", cuts_deg=(0.0, 45.0, 90.0),
                         theta_max_deg=f["span"], n_theta=int(f["span"] * 50) + 1)
    sl = [s for c in r["cuts"].values() for s in po_dual.sidelobes(r["theta_deg"], c["co_dBi"]) if s[0] is not None]
    go = [po_dual.sidelobes(r["theta_deg"], go_cut(o, phi, r["theta_deg"])) for phi in (0.0, 90.0)]
    go_sl = [s for c in go for s in c if s[0] is not None]
    return dict(ex=ex, fig=f, po=r, sl=sl, go_sl=go_sl, secs=time.time() - t0)


def main():
    saved = og.PSIE_MAIN
    try:
        print("| Ex. | Type | Peak: PO / Granet (dBi) | 1st sidelobe below peak: PO / GO / Granet (dB) | at (deg): PO / Granet "
              "| Cross-pol peak below peak: PO / Granet (dB) | PO samples sub x main | time |")
        print("|---|---|---|---|---|---|---|---|")
        for ex in (1, 2, 3, 4):
            r = run(ex)
            f, po = r["fig"], r["po"]
            lv = [s[0] for s in r["sl"]]
            ang = [s[1] for s in r["sl"]]
            golv = [s[0] for s in r["go_sl"]]
            gsl = (f["peak"] - f["sl"][1], f["peak"] - f["sl"][0])
            print("| %d | %s | %.2f / %.1f | %.1f-%.1f / %.1f-%.1f / %.1f-%.1f | %.2f-%.2f / %.2f-%.2f | %.1f / %.1f | %d x %d | %.0f s |"
                  % (ex, "Cassegrain" if TABLE5[ex]["sigma"] < 0 else "Gregorian", po["peak_dBi"], f["peak"],
                     min(lv), max(lv), min(golv), max(golv), gsl[0], gsl[1], min(ang), max(ang), f["sl_deg"][0], f["sl_deg"][1],
                     -po["xp_peak_rel_dB"], f["peak"] - f["xp"], po["n_sub"], po["n_main"], r["secs"]), flush=True)
    finally:
        og.PSIE_MAIN = saved


if __name__ == "__main__":
    main()
