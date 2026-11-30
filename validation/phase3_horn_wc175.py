"""Phase 3 feed horn on a 44.418 mm (WC175-size) circular input guide: full-wave mode-matching optimisation and patterns.

Target (designs/slant_scan/base_5p8, 5.8 GHz): smooth-wall dual-mode (Potter) horn, CP co-pol taper -12 dB at the 14 deg
sub edge, aperture radius ah and flare kept from the design. Profile (z along the horn, r = inner radius):
    input guide aw (22.209 mm) -> linear taper over Lt to r1 -> r1 for 0.3 lambda -> step to rs -> cylinder rs over Lp
    -> cone rs -> ah over Lf (the design's flare from the step).
The flare's generalised scattering matrix is computed once per frequency (beamdesign.horn_mm building blocks) and the
short front end is re-cascaded for each trial, so (r1, Lp, Lt) can be optimised with full-wave patterns. Aluminium
walls (sigma 3.5e7 S/m) for the ohmic loss. Mouth reflection and outer-wall currents are not modelled (2 ah = 5.1 lambda).

Objective: least peak cross-pol (RHCP) inside the 14 deg cone with the co-pol taper at 14 deg within 0.5 dB of -12 dB;
then the taper length Lt for S11. Then a 5.7-5.9 GHz check, the pattern CSV/plot and the HFSS dimensions.

    python -u -m validation.phase3_horn_wc175      -> validation/phase3_horn_wc175.{log,json,csv,png}
"""
import csv, json, math, time
import numpy as np
from scipy.optimize import minimize
from reflector_design.beamdesign import horn_mm
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.horn_mm import Modes, junction, flip, line, star, HornResult, radiate, staircase
from reflector_design.beamdesign import designer, em, horn

C0 = 299_792_458.0
AW = 0.044418 / 2
SIGMA = 3.5e7
F0 = 5.8e9
THETA0, TAPER = 14.0, -12.0
OUT = "validation/phase3_horn_wc175"
X11, X01, X11TM = 1.841184, 2.404826, 3.831706


def design():
    d = json.load(open("designs/slant_scan/base_5p8/design.json", encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    horn.use(spec.horn_type, spec.feed_model)
    _, fp, _ = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]))
    v = {r["name"]: r["value"] for r in csv.DictReader(open("designs/slant_scan/base_5p8/hfss_variables.csv"))}
    mm = lambda k: float(v[k].replace("mm", "")) / 1e3
    return fp, dict(ah=mm("ah"), r1=mm("r1"), rs=mm("rs"), Lp=mm("Lp"), Lf=mm("Lh") - mm("Lp"))


class Horn:
    """Cascade: front end (varied) * flare (cached per frequency)."""

    def __init__(self, g, freq):
        self.g, self.f = g, freq
        self.k, self.lam = 2 * math.pi * freq / C0, C0 / freq
        self.kc_max = self.k + 8 * math.pi / g["ah"]
        self.rs_surf = math.sqrt(2 * math.pi * freq * horn_mm.MU0 / (2 * SIGMA))
        self.cache = {}
        secs = staircase([(0.0, g["rs"]), (g["Lf"], g["ah"])], self.lam / 40)
        prev = self.modes(g["rs"])
        S = line(prev, 0.0)                           # starts at exactly rs, where the front end ends
        for r, L in secs:
            m = self.modes(r)
            S = star(S, junction(prev, m) if r >= prev.r else flip(junction(m, prev)))
            S = star(S, line(m, L, self.rs_surf))
            prev = m
        self.flare, self.m_ap = S, prev

    def modes(self, r):
        r = round(r, 9)
        if r not in self.cache:
            self.cache[r] = Modes(r, self.k, self.kc_max)
        return self.cache[r]

    def solve(self, r1, Lp, Lt, thetas=None):
        g, lam = self.g, self.lam
        prof = [(0.0, AW), (0.25 * lam, AW), (0.25 * lam + Lt, r1), (0.55 * lam + Lt, r1)]
        secs = staircase(prof, lam / 40) + [(g["rs"], Lp)]
        m_in = prev = self.modes(secs[0][0])
        S = line(prev, secs[0][1], self.rs_surf)
        for r, L in secs[1:]:
            m = self.modes(r)
            S = star(S, junction(prev, m) if r >= prev.r else flip(junction(m, prev)))
            S = star(S, line(m, L, self.rs_surf))
            prev = m
        S = star(S, self.flare)                       # front end ends at radius rs = the flare's first section
        b, r = S[2][:, 0], S[0][:, 0]
        p_in = float(np.real(m_in.y[0]))
        p_ref = float(np.sum(np.abs(r) ** 2 * np.real(m_in.y) * m_in.prop)) / p_in
        p_out = float(np.sum(np.abs(b) ** 2 * np.real(self.m_ap.y) * self.m_ap.prop)) / p_in
        res = HornResult(freq=self.f, k=self.k, a=g["ah"], modes=self.m_ap, amp=b, s11=complex(r[0]), refl_power=p_ref,
                         loss_power=max(0.0, 1 - p_ref - p_out))
        radiate(res, thetas)
        return res


def metrics(res):
    fp = horn.FeedPattern.from_mm(res, theta0_deg=THETA0)
    m = horn._pattern_metrics(fp, cone=THETA0)
    co = np.abs(np.array(fp.co))
    i = int(round(THETA0 / fp.dth))
    lam = C0 / res.freq
    return dict(s11_db=round(20 * math.log10(abs(res.s11) + 1e-30), 2), gain_dbic=m["gain_dbic"],
                taper_14_db=round(float(20 * np.log10(co[i] / co[0])), 2), xpol_peak_db=m["xpol_peak_db"],
                ar_max_14_db=m["ar_max_cone_db"], bw10_E=m["bw10_E"], bw10_H=m["bw10_H"],
                spill_beyond_14_pct=round(100 * (1 - fp.frac_within(THETA0) / fp.xol()), 2) if fp.xol() else None,
                xpol_loss_db=round(-10 * math.log10(fp.xol()), 3), ohmic_loss_db=round(-10 * math.log10(1 - res.loss_power), 3),
                pc_mm=round(fp.pc * 1e3, 1), pc_E_mm=round(fp.pc_E * 1e3, 1), pc_H_mm=round(fp.pc_H * 1e3, 1),
                tm11_te11=round(abs(res.tm11_te11()), 4), lam_mm=round(lam * 1e3, 3)), fp


def cost(x, hz, Lt):
    r1, Lp = x
    if not (AW < r1 < 0.995 * X11TM / hz.k and 0.0 < Lp):
        return 1e3
    m, _ = metrics(hz.solve(r1, Lp, Lt))
    return m["xpol_peak_db"] + 4.0 * max(0.0, abs(m["taper_14_db"] - TAPER) - 0.5)


def te11_power_handling(a, P):
    """Peak |E| (V/m, at the guide centre) for TE11 power P (W) in a circular guide of radius a at F0, and the aluminium
    wall attenuation (dB/m): Pozar Eqs. 3.133-3.135 / Marcuvitz."""
    k = 2 * math.pi * F0 / C0
    kc = X11 / a
    beta = math.sqrt(k * k - kc * kc)
    eta = 376.730313668
    rho, phi = np.meshgrid(np.linspace(1e-6, a, 400), np.linspace(0, 2 * np.pi, 400), indexing="ij")
    from scipy.special import j1, jvp
    Er = j1(kc * rho) / (kc * rho) * np.sin(phi)
    Ep = jvp(1, kc * rho) * np.cos(phi)
    Zte = eta * k / beta
    p = 0.5 * np.trapezoid(np.trapezoid((Er ** 2 + Ep ** 2) * rho, phi[0], axis=1), rho[:, 0]) / Zte
    E0 = math.sqrt(P / p) * float(np.max(np.sqrt(Er ** 2 + Ep ** 2)))
    rs = math.sqrt(2 * math.pi * F0 * horn_mm.MU0 / (2 * SIGMA))
    alpha = rs / (a * eta * beta / k) * ((kc / k) ** 2 + 1 / (X11 ** 2 - 1))
    return E0, 8.686 * alpha


def main():
    t0 = time.time()
    fp_target, g = design()
    print("design target: ah %.2f mm, rs %.2f, r1 %.2f, Lp %.2f, flare %.1f mm; analytic gain %.2f dBic, pc %.1f mm"
          % (g["ah"] * 1e3, g["rs"] * 1e3, g["r1"] * 1e3, g["Lp"] * 1e3, g["Lf"] * 1e3, fp_target.gain_dbic(), fp_target.pc * 1e3))
    hz = Horn(g, F0)
    print("flare GSM %.0f s" % (time.time() - t0), flush=True)
    lam = hz.lam
    Lt0 = 2 * lam
    m0, _ = metrics(hz.solve(g["r1"], g["Lp"], Lt0))
    print("as designed (r1, Lp) with the WC175 input and a 2 lambda taper:", m0, flush=True)
    # (r1, Lp): Lp is periodic in the TE11-TM11 beat length; start from the design and its +- half beat
    beat = 2 * math.pi / (math.sqrt(hz.k ** 2 - (X11 / g["rs"]) ** 2) - math.sqrt(hz.k ** 2 - (X11TM / g["rs"]) ** 2))
    best = None
    for Lp0 in (g["Lp"], g["Lp"] + beat / 2, max(0.005, g["Lp"] - beat / 2)):
        r = minimize(cost, [g["r1"], Lp0], args=(hz, Lt0), method="Nelder-Mead",
                     options=dict(xatol=2e-5, fatol=0.02, maxiter=80, initial_simplex=[[g["r1"], Lp0], [g["r1"] * 0.96, Lp0], [g["r1"], Lp0 + 0.006]]))
        print("  start Lp %.1f mm -> r1 %.2f mm, Lp %.2f mm, cost %.2f (%d evals)" % (Lp0 * 1e3, r.x[0] * 1e3, r.x[1] * 1e3, r.fun, r.nfev), flush=True)
        if best is None or r.fun < best.fun:
            best = r
    r1, Lp = best.x
    print("taper length scan (S11 at 5.8 GHz):", flush=True)
    sc = {}
    for n in (0.5, 1, 1.5, 2, 3, 4, 5):
        sc[n] = metrics(hz.solve(r1, Lp, n * lam))[0]["s11_db"]
        print("  Lt %.1f lambda (%.0f mm): S11 %.1f dB" % (n, n * lam * 1e3, sc[n]), flush=True)
    n_best = min((n for n in sc if sc[n] <= min(sc.values()) + 1.0))     # shortest within 1 dB of the best
    Lt = n_best * lam
    final, fp = metrics(hz.solve(r1, Lp, Lt, thetas=np.arange(0, 180.01, 0.5)))
    print("FINAL at 5.8 GHz:", final, flush=True)
    band = {}
    for f in (5.7e9, 5.75e9, 5.85e9, 5.9e9):
        em.set_frequency(f)
        band["%.2f" % (f / 1e9)] = metrics(Horn(g, f).solve(r1, Lp, Lt))[0]
        print("  %.2f GHz:" % (f / 1e9), band["%.2f" % (f / 1e9)], flush=True)
    em.set_frequency(F0)
    E0, att = te11_power_handling(AW, 70e3)
    L_total = 0.25 * lam + Lt + 0.3 * lam + Lp + g["Lf"]  # noqa: F841
    geom = dict(input_guide_diameter_mm=round(2 * AW * 1e3, 3), input_guide_radius_aw_mm=round(AW * 1e3, 3),
                taper_length_Lt_mm=round(Lt * 1e3, 2), pre_step_radius_r1_mm=round(r1 * 1e3, 3),
                pre_step_length_mm=round(0.3 * lam * 1e3, 2), step_radius_rs_mm=round(g["rs"] * 1e3, 3),
                phasing_length_Lp_mm=round(Lp * 1e3, 3), flare_length_from_phasing_mm=round(g["Lf"] * 1e3, 2),
                aperture_radius_ah_mm=round(g["ah"] * 1e3, 3),
                flare_half_angle_deg=round(math.degrees(math.atan((g["ah"] - g["rs"]) / g["Lf"])), 3),
                total_length_from_taper_start_mm=round((Lt + 0.3 * lam + Lp + g["Lf"]) * 1e3, 1),
                phase_centre_behind_mouth_mm=final["pc_mm"])
    guide = dict(te11_cutoff_GHz=round(X11 * C0 / (2 * math.pi * AW) / 1e9, 3), tm01_cutoff_GHz=round(X01 * C0 / (2 * math.pi * AW) / 1e9, 3),
                 te21_cutoff_GHz=round(3.054237 * C0 / (2 * math.pi * AW) / 1e9, 3),
                 tm11_cutoff_radius_mm=round(X11TM / hz.k * 1e3, 3), te11_peak_E_at_70kW_kV_per_m=round(E0 / 1e3, 1),
                 al_attenuation_dB_per_m=round(att, 4), heat_per_m_at_70kW_W=round(70e3 * (1 - 10 ** (-att / 10)), 1))
    print("GEOMETRY:", geom)
    print("INPUT GUIDE:", guide)
    json.dump(dict(geometry=geom, input_guide=guide, at_5p8=final, band=band, as_designed=m0, taper_scan=sc,
                   target=dict(theta0_deg=THETA0, taper_db=TAPER)), open(OUT + ".json", "w"), indent=1)
    th = np.array(fp.th)
    co, xp = np.array(fp.co), np.array(fp.xp)
    nrm = math.sqrt(fp.total)
    gco = 20 * np.log10(np.abs(co) / nrm + 1e-30) + 10 * math.log10(2)
    gxp = 20 * np.log10(np.abs(xp) / nrm + 1e-30) + 10 * math.log10(2)
    gE = 20 * np.log10(np.abs(np.array(fp.E)) / nrm + 1e-30) + 10 * math.log10(2) - 3.0103
    gH = 20 * np.log10(np.abs(np.array(fp.H)) / nrm + 1e-30) + 10 * math.log10(2) - 3.0103
    with open(OUT + ".csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["theta_deg", "LHCP_co_dBic", "RHCP_cross_dBic", "Eplane_lin_dBi", "Hplane_lin_dBi"])
        for row in zip(th, gco, gxp, gE, gH):
            w.writerow(["%.2f" % row[0]] + ["%.3f" % x for x in row[1:]])
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.8))
    a1.plot(th, gco, color="#2a78d6", lw=2, label="LHCP co-pol")
    a1.plot(th, gxp, color="#eb6834", lw=2, label="RHCP cross-pol")
    a1.axvline(THETA0, color="#6b6a64", ls=":", lw=1)
    a1.text(THETA0 + 0.5, gco.max() - 3, "sub edge 14°\ntaper %.1f dB" % final["taper_14_db"], fontsize=8.5, color="#6b6a64")
    a1.set(xlim=(0, 90), ylim=(gco.max() - 60, gco.max() + 3), xlabel="θ from horn axis (°)", ylabel="gain (dBic)")
    a1.set_title("CP gain (same in every φ plane): %.2f dBic, peak cross-pol %.1f dB in the 14° cone"
                 % (final["gain_dbic"], final["xpol_peak_db"]), fontsize=10, loc="left")
    a1.legend(fontsize=8.5)
    a2.plot(th, gE, color="#2a78d6", lw=2, label="E-plane (linear)")
    a2.plot(th, gH, color="#1baf7a", lw=2, ls="--", label="H-plane (linear)")
    a2.axvline(THETA0, color="#6b6a64", ls=":", lw=1)
    a2.set(xlim=(0, 90), ylim=(gco.max() - 60, gco.max() + 3), xlabel="θ (°)", ylabel="gain, one linear component (dBi)")
    a2.set_title("Principal planes (equal E/H = low CP cross-pol)", fontsize=10, loc="left")
    a2.legend(fontsize=8.5)
    for a in (a1, a2):
        a.grid(color="#e4e3df", lw=0.6)
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
    fig.suptitle("Phase 3 dual-mode horn on a 44.418 mm input guide, 5.8 GHz (mode matching, aluminium walls)", fontsize=11.5)
    fig.tight_layout()
    fig.savefig(OUT + ".png", dpi=130, bbox_inches="tight")
    assert final["s11_db"] < -20 and abs(final["taper_14_db"] - TAPER) < 1.5      # self-check of the optimum
    print("done in %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
