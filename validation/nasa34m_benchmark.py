"""Benchmark against the DSN 34 m beam-waveguide antennas: W. A. Imbriale, "Large Antennas of the Deep Space
Network" (JPL DESCANSO, 2002), Ch. 7 (DSS-13 R&D BWG antenna) and Ch. 8 (DSS-24/25/26). Values read from the figures
(110 dpi renders, about +-0.3 dB / +-0.2 deg / +-0.003 in efficiency).

TIER 1 - the JPL 29-dBi X-band feed horn (Figs. 7-9, 7-10; text p. 176-177): 48.3 cm aperture, 204.2 cm long, flare
6.25417 deg, 8.45 GHz. The JPL standard horns are corrugated (Ch. 7 Sec. 7.4.4), groove geometry not given, so the
aperture field is the ideal balanced hybrid HE11: J0(2.405 rho/a) with the spherical phase of the cone. The field is
computed with the exact Kirchhoff radiation integral (exact distance, (1 + cos chi)/2 obliquity) on spheres of radius
r = 10.8 m and 6.6 m centred on the near-field phase centre, which is chosen (as JPL's Z_PC) to maximise the Milligan
Eq. 8-7 phase efficiency inside the design cone. Efficiency = spillover x phase efficiency, as in the figures.
    Fig. 7-9  (r 10.8 m): -18.7 dB at 8.7 deg, eff 0.964 there, max ~0.978 near 11.5 deg, Z_PC ~126.5 cm
    Fig. 7-10 (r 6.6 m):  -23.6 dB at 10.4 deg, eff 0.965 there, max 0.967 at 9.8 deg, Z_PC ~138.9 cm
    Fig. 7-8: flare 5.5/5.0/4.5 deg with D 43.2/40.6/38.1 cm all near -18.2 dB at 8.7 deg and -22 dB at 10.4 deg
    Nominal gains: 29 dBi (48.3 cm) and 22 dBi (the same taper cut at 17.98 cm, Fig. 7-40 / p. 190)

TIER 2 - the 34 m antenna with that horn at F1 (the measured "horn at F1" configuration, Figs. 7-19, Tables 7-1/8-2):
    100 % gain at 8.45 GHz 69.57 dBi; dual-shaped design, spillover only: 69.21 dBi (Table 7-1, HEF);
    predicted F1 68.54 dBi, measured 68.34 (DSS-13) / 68.33 dBi (DSS-24, 75.25 %, incl. surface, blockage, ohmic);
    Fig. 7-19 pattern: peak ~69 dBi, first nulls ~+-0.075 deg, first sidelobes ~48.5 dBi at ~+-0.1 deg.
Geometry from Fig. 8-2: D 34 m, sub 3.429 m, feed half-angle 8.16 deg, sub rim 11.957 m and main rim 7.299 m above F1;
a classical Cassegrain through those points gives F = 11.476 m (f/D 0.338), M = 10.38. The shaped profiles are not
published, so two bounds are computed with the tier-1 horn pattern at 10.8 m (JPL's synthesis input):
  * classical Cassegrain: aperture field from the GO energy mapping rho = 2 F M tan(theta/2) (the package's method);
  * ideal dual-shaped: uniform aperture amplitude, with the feed's spillover and phase efficiency at 8.16 deg.
Both with the sub's central shadow (r < 1.7145 m) blocked; no struts, surface error or ohmic loss.

    python -m validation.nasa34m_benchmark      -> validation/nasa34m_benchmark.{log,json,png}
"""
import json, math
import numpy as np
from scipy.special import j0

C0 = 299_792_458.0
F = 8.45e9
LAM = C0 / F
K = 2 * math.pi / LAM
X01 = 2.404826
FLARE = math.radians(6.25417)
OUT = "validation/nasa34m_benchmark"


def aperture(a, flare=FLARE, n_r=160, n_p=192):
    """HE11 aperture of a conical horn (radius a, half-angle flare): points (x, y), weights dS, complex field."""
    L = a / math.tan(flare)                                    # apex to aperture plane
    r, wr = np.polynomial.legendre.leggauss(n_r)
    r = 0.5 * a * (r + 1)
    wr = 0.5 * a * wr
    p = np.linspace(0, 2 * math.pi, n_p, endpoint=False)
    R, P = np.meshgrid(r, p, indexing="ij")
    dS = (wr[:, None] * R) * (2 * math.pi / n_p)
    A = j0(X01 * R / a) * np.exp(-1j * K * (np.sqrt(L * L + R * R) - L))
    return R * np.cos(P), R * np.sin(P), dS, A


def sphere_field(ap, r, z0, th_deg):
    """Field (complex, e^{+jkr} r removed) on a sphere of radius r about the axial point z0 behind the aperture."""
    X, Y, dS, A = ap
    x, y, w = X.ravel(), Y.ravel(), (A * dS).ravel()
    out = []
    for t in np.radians(np.atleast_1d(th_deg)):
        px, pz = r * math.sin(t), -z0 + r * math.cos(t)
        Rd = np.sqrt((px - x) ** 2 + y ** 2 + pz ** 2)
        obl = 0.5 * (1 + pz / Rd)
        out.append(np.sum(w * np.exp(-1j * K * Rd) / Rd * obl) * r * np.exp(1j * K * r))
    return np.array(out)


def eff_curve(th, U, th_max_list):
    """spillover (to th0, of the forward hemisphere) x phase efficiency (Milligan Eq. 8-7, tan(th/2) weight)."""
    t = np.radians(th)
    p = np.abs(U) ** 2 * np.sin(t)
    tot = np.trapezoid(p, t)
    res = []
    for t0 in th_max_list:
        m = t <= math.radians(t0)
        spill = np.trapezoid(p[m], t[m]) / tot
        w = U[m] * np.tan(t[m] / 2)
        pel = abs(np.sum(w)) ** 2 / np.sum(np.abs(w)) ** 2
        res.append(spill * pel)
    return np.array(res)


def best_pc(ap, r, th0, lo=0.6, hi=2.2):
    """Axial point behind the aperture maximising the phase efficiency inside th0 at range r."""
    th = np.linspace(0.05, th0, 40)
    t = np.radians(th)

    def pel(z0):
        w = sphere_field(ap, r, z0, th) * np.tan(t / 2)
        return abs(np.sum(w)) ** 2 / np.sum(np.abs(w)) ** 2
    zs = np.arange(lo, hi + 1e-9, 0.05)
    v = [pel(z) for z in zs]
    i = int(np.argmax(v))
    from scipy.optimize import minimize_scalar
    s = minimize_scalar(lambda z: -pel(z), bounds=(zs[max(0, i - 1)], zs[min(len(zs) - 1, i + 1)]), method="bounded")
    return float(s.x)


def directivity(a, flare=FLARE):
    X, Y, dS, A = aperture(a, flare)
    return 10 * math.log10(4 * math.pi * abs(np.sum(A * dS)) ** 2 / (LAM ** 2 * np.sum(np.abs(A) ** 2 * dS)))


def level(th, U, t0):
    return float(20 * np.log10(np.interp(t0, th, np.abs(U)) / abs(U[0])))


def tier1():
    ap = aperture(0.483 / 2)
    th = np.concatenate([np.arange(0, 20, 0.05), np.arange(20, 90.01, 0.5)])     # fine where the cones are
    res = {}
    for r, t0, ref in ((10.8, 8.7, dict(taper=-18.7, eff=0.964, pc_cm=126.5, eff_max=0.978, eff_max_at=11.5)),
                       (6.6, 10.4, dict(taper=-23.6, eff=0.965, pc_cm=138.9, eff_max=0.967, eff_max_at=9.8))):
        z_opt = best_pc(ap, r, t0)
        z0 = ref["pc_cm"] / 100            # JPL's curves are about their quoted Z_PC (checked: they reproduce only there)
        U = sphere_field(ap, r, z0, th)
        grid = np.arange(7.0, 14.01, 0.1)
        ec = eff_curve(th, U, grid)
        ec_opt = eff_curve(th, sphere_field(ap, r, z_opt, th), grid)
        res["r_%gm" % r] = dict(phase_centre_cm=round(z0 * 100, 1), own_optimum_pc_cm=round(z_opt * 100, 1),
                                eff_at_own_optimum=round(float(np.interp(t0, grid, ec_opt)), 4),
                                taper_db=round(level(th, U, t0), 2), at_deg=t0,
                                eff=round(float(np.interp(t0, grid, ec)), 4), eff_max=round(float(ec.max()), 4),
                                eff_max_at_deg=round(float(grid[np.argmax(ec)]), 2), paper=ref,
                                phase_rel_deg_4_6_11=[round(float((np.degrees(np.angle((np.interp(x, th, U.real) + 1j * np.interp(x, th, U.imag)) / U[0])) + 180) % 360 - 180), 1)
                                                      for x in (4, 6, 11)], paper_phase_rel_deg_4_6_11=[-3.5, -1.5, -26] if r > 10 else [-2.5, -1.0, None],
                                curve=dict(th=th[:300].tolist(), db=(20 * np.log10(np.abs(U[:300]) / abs(U[0]))).round(3).tolist(),
                                           eff_th=grid.tolist(), eff=ec.round(4).tolist()))
        print("r %.1f m (sphere about the paper Z_PC; own optimum %.1f cm): phase centre %.1f cm (paper ~%.1f); taper at %.1f deg %.2f dB (paper %.1f); eff there %.4f (paper %.3f); "
              "max %.4f at %.1f deg (paper %.3f at %.1f)" % (r, z_opt * 100, z0 * 100, ref["pc_cm"], t0, res["r_%gm" % r]["taper_db"], ref["taper"],
                                                        res["r_%gm" % r]["eff"], ref["eff"], ec.max(), grid[np.argmax(ec)],
                                                        ref["eff_max"], ref["eff_max_at"]), flush=True)
    fam = {}
    for fl, D in ((5.5, 0.432), (5.0, 0.406), (4.5, 0.381)):
        a2 = aperture(D / 2, math.radians(fl))
        z0 = best_pc(a2, 10.8, 8.7)
        U = sphere_field(a2, 10.8, z0, np.arange(0, 12.01, 0.1))
        fam["flare %.1f deg, D %.1f cm" % (fl, D * 100)] = dict(at_8p7=round(level(np.arange(0, 12.01, 0.1), U, 8.7), 2),
                                                               at_10p4=round(level(np.arange(0, 12.01, 0.1), U, 10.4), 2))
    print("Fig. 7-8 family at 10.8 m (paper ~-18.2 dB at 8.7 deg, ~-22 dB at 10.4 deg):", fam, flush=True)
    g29, g22 = directivity(0.483 / 2), directivity(0.1798 / 2)
    print("far-field directivity: 48.3 cm %.2f dBi (nominal 29), 17.98 cm %.2f dBi (nominal 22)" % (g29, g22), flush=True)
    res.update(fig7_8_family=fam, directivity_dbi={"48.3 cm (nominal 29)": round(g29, 2), "17.98 cm (nominal 22)": round(g22, 2)})
    return res, ap


def tier2(ap, z0):
    D, Fm, Rs, th_e = 34.0, 11.476, 3.429 / 2, math.radians(8.16)
    M = (D / (4 * Fm)) / math.tan(th_e / 2)
    Fe = M * Fm
    th = np.linspace(1e-4, 90.0, 3601)
    U = sphere_field(ap, 10.8, z0, th)                     # feed pattern at the mean sub distance, as JPL used
    t = np.radians(th)
    P_tot = 2 * math.pi * np.trapezoid(np.abs(U) ** 2 * np.sin(t), t)
    m = t <= th_e
    rho = 2 * Fe * np.tan(t[m] / 2)
    A = U[m] * np.sqrt(np.sin(t[m]) / (rho * Fe / np.cos(t[m] / 2) ** 2))   # |A|^2 rho drho = |U|^2 sin dth
    A[rho < Rs] = 0.0
    G_cl = 4 * math.pi / LAM ** 2 * abs(2 * math.pi * np.trapezoid(A * rho, rho)) ** 2 / P_tot
    spill = 2 * math.pi * np.trapezoid(np.abs(U[m]) ** 2 * np.sin(t[m]), t[m]) / P_tot
    w = U[m] * np.tan(t[m] / 2)
    pel = abs(np.sum(w)) ** 2 / np.sum(np.abs(w)) ** 2
    G100 = (math.pi * D / LAM) ** 2
    block = (1 - (Rs / (D / 2)) ** 2) ** 2                   # uniform aperture with a central shadow
    G_sh = G100 * spill * pel * block
    u = np.radians(np.linspace(0, 0.35, 701))
    rr = np.linspace(Rs, D / 2, 2000)

    def patt(Arho):
        return np.array([abs(2 * math.pi * np.trapezoid(Arho * j0(K * rr * math.sin(x)) * rr, rr)) for x in u])
    Acl = np.interp(rr, rho, np.abs(A)) * np.exp(1j * np.interp(rr, rho, np.unwrap(np.angle(np.where(np.abs(A) > 0, A, 1)))))
    p_cl = patt(Acl)
    p_sh = patt(np.ones_like(rr))
    db = lambda p, G: 10 * math.log10(G) + 20 * np.log10(p / p[0] + 1e-12)
    out = dict(F_m=Fm, f_over_D=round(Fm / D, 4), M=round(M, 3), G100_dbi=round(10 * math.log10(G100), 2),
               feed_spill_at_8p16=round(float(spill), 4), feed_pel_at_8p16=round(float(pel), 4), blockage=round(block, 4),
               classical_dbi=round(10 * math.log10(G_cl), 2), ideal_shaped_dbi=round(10 * math.log10(G_sh), 2),
               paper=dict(shaped_spill_only=69.21, predicted_F1=68.54, measured_DSS13=68.34, measured_DSS24=68.33))
    for name, p, G in (("classical", p_cl, G_cl), ("ideal_shaped", p_sh, G_sh)):
        d = db(p, G)
        i_null = int(np.argmax(np.diff(d) > 0))                 # first minimum
        i_sl = i_null + int(np.argmax(d[i_null:i_null + 200]))
        out[name + "_pattern"] = dict(first_null_deg=round(float(np.degrees(u[i_null])), 4),
                                      first_sidelobe_deg=round(float(np.degrees(u[i_sl])), 4),
                                      first_sidelobe_dbi=round(float(d[i_sl]), 2), sidelobe_rel_db=round(float(d[i_sl] - d[0]), 2))
    out["paper_pattern"] = dict(peak_dbi=69, first_null_deg=0.075, first_sidelobe_deg=0.1, first_sidelobe_dbi=48.5)
    print("tier 2:", {k: v for k, v in out.items()}, flush=True)
    return out, np.degrees(u), db(p_cl, G_cl), db(p_sh, G_sh)


def main():
    t1, ap = tier1()
    t2, ud, dcl, dsh = tier2(ap, t1["r_10.8m"]["phase_centre_cm"] / 100)          # paper Z_PC at 10.8 m
    json.dump(dict(tier1=t1, tier2=t2), open(OUT + ".json", "w"), indent=1)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(17, 5))
    for key, col, pts in (("r_10.8m", "#2a78d6", [(8.7, -18.7)]), ("r_6.6m", "#eb6834", [(10.4, -23.6)])):
        c = t1[key]["curve"]
        a1.plot(c["th"], c["db"], color=col, lw=2, label="model, %s" % key.replace("r_", "r = "))
        for x, y in pts:
            a1.plot(x, y, "o", ms=8, mfc="none", mec=col, mew=2, label="paper %s: %.1f dB at %.1f°" % (key.replace("r_", "r = "), y, x))
    a1.set(xlim=(0, 15), ylim=(-32, 1), xlabel="angle from horn axis (°)", ylabel="normalised gain (dB)")
    a1.set_title("Tier 1: 29-dBi JPL horn, near-field pattern", fontsize=10.5, loc="left")
    a1.legend(fontsize=8)
    for key, col, pts in (("r_10.8m", "#2a78d6", [(8.7, 0.964), (11.5, 0.978)]), ("r_6.6m", "#eb6834", [(10.4, 0.965), (9.8, 0.967)])):
        c = t1[key]["curve"]
        a2.plot(c["eff_th"], c["eff"], color=col, lw=2, label="model, %s" % key.replace("r_", "r = "))
        for x, y in pts:
            a2.plot(x, y, "o", ms=8, mfc="none", mec=col, mew=2)
    a2.set(xlim=(7, 14), ylim=(0.90, 1.0), xlabel="half-angle subtended (°)", ylabel="spillover × phase efficiency")
    a2.set_title("Tier 1: efficiency (circles: paper)", fontsize=10.5, loc="left")
    a2.legend(fontsize=8)
    a3.plot(ud, dcl, color="#2a78d6", lw=1.8, label="classical Cassegrain, %.2f dBi" % t2["classical_dbi"])
    a3.plot(ud, dsh, color="#1baf7a", lw=1.8, ls="--", label="ideal shaped, %.2f dBi" % t2["ideal_shaped_dbi"])
    a3.plot([0, 0.075, 0.1], [69, 30, 48.5], "o", ms=8, mfc="none", mec="#1f1f1e", mew=2, label="paper Fig. 7-19 (peak, null, sidelobe)")
    a3.axhline(68.33, color="#6b6a64", ls=":", lw=1)
    a3.text(0.2, 68.6, "measured F1 gain 68.33 dBi (DSS-24)", fontsize=8, color="#6b6a64")
    a3.set(xlim=(0, 0.3), ylim=(10, 72), xlabel="angle off boresight (°)", ylabel="gain (dBi)")
    a3.set_title("Tier 2: 34 m antenna, horn at F1, 8.45 GHz", fontsize=10.5, loc="left")
    a3.legend(fontsize=8, loc="lower left")
    for a in (a1, a2, a3):
        a.grid(color="#e4e3df", lw=0.6)
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT + ".png", dpi=130, bbox_inches="tight")
    print("wrote", OUT + ".png")


if __name__ == "__main__":
    main()
