"""Benchmarks against published (mostly HFSS) designs saved in literature/hfss_benchmarks/.

    python -m validation.literature_benchmarks [nf|horn|refl|all]     -> validation/literature_benchmarks.json

nf   : NRL Fresnel-zone power beaming (Hutson & Rodenbeck 2021, Tables 2-3) and Yi et al. 2020 (HFSS, 5.8 GHz,
       collection efficiency at 10 m), both through the package's Fresnel propagator (nearfield.fresnel_map).
horn : Wade 2006 dual-mode horn table (HFSS), Topal & Grigorie 2026 conical CP horn (HFSS vs CST),
       ANSYS HFSS Potter-horn example, through beamdesign.horn (TE11 / TE11+TM11 aperture model).
refl : SR40-A offset paraboloid (HFSS FE-BI and 3 other codes vs measurement) and the Mishra-Sharma W-band offset
       paraboloid (GRASP / HFSS-IE), through the package's offset GO aperture field.
"""
import json, math, pathlib, sys
import numpy as np

from reflector_design.beamdesign import em, horn
REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from reflector_design.beamdesign import polarisation as pol
from reflector_design.beamdesign.nearfield import fresnel_map
from scipy.special import i0

OUT = REPO / "validation" / "literature_benchmarks.json"
res = json.load(open(OUT)) if OUT.exists() else {}


def save():
    json.dump(res, open(OUT, "w"), indent=1, default=float)


# ----------------------------------------------------------------------------------------------- near field
def collected(side_tx, n_tx, P, R, rx_side, taper, n_rx=200, focus=True, circle=False):
    """Power (W) in a square receiver of side rx_side at range R, from a square aperture (side side_tx, n_tx^2
    samples, total power P) with amplitude taper(r) and spherical focus at R."""
    h = side_tx / n_tx
    xs = -side_tx / 2 + (np.arange(n_tx) + 0.5) * h
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    r = np.hypot(X, Y)
    amp = taper(r)
    if circle:
        amp = np.where(r <= side_tx / 2, amp, 0.0)
    ph = em.cfg.k * (np.sqrt(r * r + R * R) - R) if focus else 0.0
    A = amp * np.exp(1j * ph)
    A *= math.sqrt(P / (np.sum(np.abs(A) ** 2) * h * h))
    hr = rx_side / n_rx
    xr = -rx_side / 2 + (np.arange(n_rx) + 0.5) * hr
    S = np.asarray(fresnel_map(xs, xs, A, h, R, xr, xr))
    return float(S.sum() * hr * hr), float(S.max())


def bench_nf():
    out = {}
    # NRL: 10 GHz, 2 m square, 135 x 135, 100 W, 2 m square Rx at 50-200 m
    em.set_frequency(10e9)
    uni = lambda r: np.ones_like(r)
    T2 = {50: (68.34, 81.71), 100: (62.24, 72.94), 150: (46.70, 50.52), 200: (32.25, 33.80)}
    rows = []
    for z, (unf, foc) in T2.items():
        pu, _ = collected(2.0, 135, 100.0, z, 2.0, uni, focus=False)
        pf, pk = collected(2.0, 135, 100.0, z, 2.0, uni, focus=True)
        rows.append(dict(z_m=z, nrl_unfocused_W=unf, code_unfocused_W=round(pu, 2), nrl_focused_W=foc, code_focused_W=round(pf, 2),
                         err_unf_pct=round(100 * (pu / unf - 1), 2), err_foc_pct=round(100 * (pf / foc - 1), 2), peak_W_m2=round(pk, 2)))
    out["NRL_table2_uniform"] = rows
    L = 2 * math.sqrt(2.0)
    kai = {50: 2.3614, 100: 0.90223, 150: 0.55764, 200: 0.34474}
    gau = {50: 0.50798, 100: 0.90261, 150: 1.2470, 200: 1.8042}
    ref = {50: (96.74, 96.68), 100: (77.77, 77.76), 150: (51.45, 51.45), 200: (33.98, 33.99)}
    rows = []
    for z in kai:
        a = kai[z]
        pk_, _ = collected(2.0, 135, 100.0, z, 2.0, lambda r: i0(math.pi * a * np.sqrt(np.clip(1 - (2 * r / L) ** 2, 0, None))) / i0(math.pi * a))
        s = gau[z]
        pg1, _ = collected(2.0, 135, 100.0, z, 2.0, lambda r: np.exp(-r * r / (2 * s * s)))
        pg2, _ = collected(2.0, 135, 100.0, z, 2.0, lambda r: np.exp(-r * r / (s * s)))
        rows.append(dict(z_m=z, nrl_kaiser_W=ref[z][0], code_kaiser_W=round(pk_, 2), err_kaiser_pct=round(100 * (pk_ / ref[z][0] - 1), 2),
                         nrl_gauss_W=ref[z][1], code_gauss_exp_r2_2s2_W=round(pg1, 2), code_gauss_exp_r2_s2_W=round(pg2, 2)))
    out["NRL_table3_optimised"] = rows
    print(json.dumps(out, indent=0)[:2500], flush=True)
    # Yi et al. 2020: 5.8 GHz, 10 dB Gaussian (Eq. 1), focus 10 m, 50 W, squares 0.5/0.75/1.0 m
    em.set_frequency(5.8e9)
    ref = {0.5: (53.79, 33.76), 0.75: (79.44, 50.9), 1.0: (88.24, 56.88)}
    rows = []
    for Ltx, n in ((1.0, 120), (1.55, 186)):
        g = lambda r, Ltx=Ltx: np.exp(-math.log(10) * (10 / 20) * r * r / (Ltx / 2) ** 2)
        for rx, (sim, meas) in ref.items():
            p, pk = collected(Ltx, n, 50.0, 10.0, rx, g)
            rows.append(dict(tx_side_m=Ltx, rx_side_m=rx, yi_hfss_sim_pct=sim, yi_measured_pct=meas, code_pct=round(2 * p, 2),
                             diff_vs_sim_points=round(2 * p - sim, 2), peak_W_m2=round(pk, 1), mean_W_m2=round(p / rx ** 2, 1)))
    out["Yi2020_collection"] = rows
    print(json.dumps(rows, indent=0), flush=True)
    res["nearfield"] = out
    save()


# ----------------------------------------------------------------------------------------------- horns
X11, X11TM = 1.8412, 3.8317


def beta(chi, r, k):
    v = k * k - (chi / r) ** 2
    return math.sqrt(v) if v > 0 else 0.0


def diff_phase(r0, r1, length, k, n=400):
    """integral of (beta_TE11 - beta_TM11) dz along a linear taper r0 -> r1 over `length`."""
    s = 0.0
    for i in range(n):
        r = r0 + (r1 - r0) * (i + 0.5) / n
        s += (beta(X11, r, k) - beta(X11TM, r, k)) * length / n
    return s


def pattern_metrics(a, S, alpha, lam):
    th = np.arange(0, 90.01, 0.1)
    E, H = horn.principal_patterns(a, S, th.tolist(), nr=120, alpha=alpha)
    E, H = np.array(E), np.array(H)
    co = (E + H) / 2

    def width(p, lvl):
        d = 20 * np.log10(np.abs(p) / np.abs(p[0]) + 1e-30)
        i = np.argmax(d < lvl)
        return 2 * (th[i - 1] + (d[i - 1] - lvl) / (d[i - 1] - d[i]) * (th[i] - th[i - 1]))
    total = np.sum((np.abs(co) ** 2 + np.abs((E - H) / 2) ** 2) * np.sin(np.radians(th))) * np.radians(0.1)
    gain = 10 * math.log10(2 * np.abs(co[0]) ** 2 / total)
    return dict(gain_dBi=gain, bw10_E=width(E, -10), bw10_H=width(H, -10), bw10_co=width(co, -10),
                hpbw_E=width(E, -3), hpbw_H=width(H, -3)), th, E, H


def phase_centre(th, co, half_deg, lam, k, dmax):
    """Practical (Eq. 8-7 style) phase centre over 0..half_deg, searched without the package's 3 lambda cap."""
    m = (th > 0) & (th <= half_deg)
    t, p = np.radians(th[m]), co[m]
    w = np.abs(p) * np.tan(t / 2)
    ds = np.linspace(-1.0 * lam, dmax, 4000)
    pel = [abs(np.sum(p * np.tan(t / 2) * np.exp(1j * k * d * np.cos(t)))) ** 2 / np.sum(w) ** 2 for d in ds]
    return ds[int(np.argmax(pel))]


def bench_horn():
    out = {}
    em.set_frequency(10e9)
    lam, k = em.cfg.lam, em.cfg.k
    # ---- Wade 2006: step 1.016 -> 1.3 lambda dia, flare from r = 0.65 lambda to the aperture
    nominal = {1.5: 2.238, 1.6: 2.41, 1.7: 2.57, 1.8: 2.755, 2.0: 3.1, 2.3: 3.62, 2.75: 4.4, 3.0: 4.85, 4.0: 6.55, 5.0: 8.25, 6.0: 10.0}
    W = {  # (Ø, factor) -> (PC, G, BW10)   PC in lambda: - inside the aperture
        (1.5, 1.0): (-0.10, 11.5, 95), (1.6, 1.0): (-0.07, 11.9, 91), (1.7, 1.0): (-0.02, 12.6, 83), (1.8, 1.0): (-0.11, 13.5, 74),
        (2.0, 1.0): (-0.17, 14.3, 67), (2.3, 1.0): (-0.23, 15.6, 58), (2.75, 1.0): (-0.46, 17.0, 49), (3.0, 1.0): (-0.70, 17.9, 44),
        (4.0, 1.0): (-1.2, 20.2, 33), (5.0, 1.0): (-3.4, 21.7, 28), (6.0, 1.0): (-6, 22.3, 25),
        (1.5, 0.9): (0.03, 11.5, 94), (1.6, 0.9): (0.13, 12.1, 87), (1.7, 0.9): (0.07, 12.9, 77), (1.8, 0.9): (0.03, 13.5, 74),
        (2.0, 0.9): (0, 14.7, 65), (2.3, 0.9): (0, 15.9, 56), (2.75, 0.9): (-0.15, 17.4, 47), (3.0, 0.9): (-0.25, 18.2, 42),
        (4.0, 0.9): (-0.9, 20.6, 32), (5.0, 0.9): (-2.8, 22.3, 26), (6.0, 0.9): (-6, 23.1, 24),
        (1.5, 0.8): (0.16, 12.0, 85), (1.6, 0.8): (0.18, 12.3, 84), (1.7, 0.8): (0.04, 12.9, 75), (1.8, 0.8): (0.13, 14.0, 78),
        (2.0, 0.8): (0.13, 14.7, 64), (2.3, 0.8): (0.13, 15.9, 55), (2.75, 0.8): (0, 17.7, 44), (3.0, 0.8): (-0.2, 18.4, 40),
        (4.0, 0.8): (-1, 20.8, 30), (5.0, 0.8): (-3.5, 22.2, 25), (6.0, 0.8): (-7, 23.1, 23),
        (1.5, 1.1): (-0.21, 10.7, 107), (1.6, 1.1): (-0.14, 11.9, 92), (1.7, 1.1): (-0.21, 12.5, 86), (1.8, 1.1): (-0.34, 13.0, 80),
        (2.0, 1.1): (-0.37, 14.3, 67), (2.3, 1.1): (-0.5, 15.4, 59)}
    r0 = 0.65 * lam
    al_step = horn._overlap(0.508 * lam, r0)
    rows = []
    for (dia, fac), (pc_w, g_w, bw_w) in sorted(W.items()):
        a = dia / 2 * lam
        Lf = nominal[dia] * fac * lam
        Lnom = nominal[dia] * lam
        apex = Lf * a / (a - r0)
        S = a * a / (2 * lam * math.hypot(apex, a))
        carry = math.sqrt(beta(X11, a, k) * beta(X11TM, a, k) / (beta(X11, r0, k) * beta(X11TM, r0, k)))
        dphi = diff_phase(r0, a, Lf, k) - diff_phase(r0, a, Lnom, k)
        alpha = al_step * carry * complex(math.cos(dphi), math.sin(dphi))       # in phase at nominal flare
        m, th, E, H = pattern_metrics(a, S, alpha, lam)
        co = (E + H) / 2
        pc = phase_centre(th, co, max(m["bw10_co"] / 2, 10), lam, k, 12 * lam)
        fp = horn.FeedPattern(a, S, dth=0.25, theta0_deg=m["bw10_co"] / 2, kind="dual_mode", alpha=alpha) if abs(alpha.imag) < 1e-12 else None
        rows.append(dict(dia_lam=dia, flare_factor=fac, S=round(S, 3), alpha=round(abs(alpha), 3), alpha_phase_deg=round(math.degrees(dphi), 1),
                         wade_gain=g_w, code_gain=round(m["gain_dBi"], 2), d_gain=round(m["gain_dBi"] - g_w, 2),
                         wade_bw10=bw_w, code_bw10_E=round(m["bw10_E"], 1), code_bw10_H=round(m["bw10_H"], 1), code_bw10_co=round(m["bw10_co"], 1),
                         wade_pc_lam=pc_w, code_pc_lam=round(-pc / lam, 2),
                         package_pc_lam=None if fp is None else round(-fp.pc / lam, 2)))
        print(rows[-1], flush=True)
    out["Wade2006_dualmode"] = dict(alpha_step=al_step, rows=rows)
    # conical TE11-only versions of the same apertures (what the package's plain conical horn would give)
    # ---- Topal & Grigorie 2026, 10 GHz conical horn, CP
    rows = []
    for label, slant in (("stated slant 65.5 mm", 65.5e-3), ("r_in 10.25 mm, 22.5 deg", (36.7e-3 - 10.25e-3) / math.sin(math.radians(22.5)) + 10.25e-3 / math.sin(math.radians(22.5)))):
        a = 36.7e-3
        R = slant if label.startswith("stated") else 36.7e-3 / math.sin(math.radians(22.5))
        S = a * a / (2 * lam * R)
        m, th, E, H = pattern_metrics(a, S, 0.0, lam)
        fp = horn.FeedPattern(a, S, dth=0.25)
        ar = pol.feed_ar_db(fp, np.arange(0, 60, 0.25))
        ar3 = float(np.arange(0, 60, 0.25)[np.argmax(ar >= 3)])
        rows.append(dict(case=label, S=round(S, 3), code_gain=round(m["gain_dBi"], 2), hfss_gain=16.43, cst_gain=14.8,
                         code_hpbw_E=round(m["hpbw_E"], 1), code_hpbw_H=round(m["hpbw_H"], 1), hfss_hpbw=30, cst_hpbw=29.6,
                         code_AR_3dB_halfangle=ar3, hfss_AR_3dB_halfangle=18))
    out["Topal2026_conical_CP"] = rows
    print(rows, flush=True)
    # ---- ANSYS Potter example (lambda_c taken at 31 GHz; step rB -> rC; flare rC -> rD over hD; in phase)
    em.set_frequency(31e9)
    lam, k = em.cfg.lam, em.cfg.k
    rows = []
    for g_t, rB, rC, hD, rD, bw, xp in ((13, 0.687, 0.805, 2.3, 0.822, 79.2, -38), (15, 0.833, 0.961, 4.1, 1.02, 60.2, -36), (20, 0.982, 1.117, 6.2, 1.963, 33.6, -37.5)):
        a, r0 = rD * lam, rC * lam
        apex = hD * lam * a / (a - r0) if a > r0 else 1e9
        S = a * a / (2 * lam * math.hypot(apex, a))
        carry = math.sqrt(beta(X11, a, k) * beta(X11TM, a, k) / (beta(X11, r0, k) * beta(X11TM, r0, k)))
        al = horn._overlap(rB * lam, r0) * carry
        m, th, E, H = pattern_metrics(a, S, al, lam)
        mc, *_ = pattern_metrics(a, S, 0.0, lam)
        xpk = float(np.max(np.abs(E - H)[th < 60] / np.abs(E + H)[0]))
        rows.append(dict(target_gain=g_t, S=round(S, 3), alpha=round(al, 3), code_gain=round(m["gain_dBi"], 2), hfss_bw10=bw,
                         code_bw10_co=round(m["bw10_co"], 1), code_bw10_E=round(m["bw10_E"], 1), code_bw10_H=round(m["bw10_H"], 1),
                         code_peak_xpol_45_dB=round(20 * math.log10(xpk), 1), hfss_xpol=xp,
                         conical_only_bw10_E=round(mc["bw10_E"], 1), conical_only_bw10_H=round(mc["bw10_H"], 1)))
    out["ANSYS_Potter"] = rows
    print(rows, flush=True)
    res["horns"] = out
    save()


# ----------------------------------------------------------------------------------------------- reflectors
class CosQ:
    """Feed with co-pol field cos^q(theta) (theta < 90), in the FeedPattern interface used by aperture_field."""
    def __init__(self, q):
        self.th = list(np.arange(0, 90.01, 0.1))
        self.co = [math.cos(math.radians(t)) ** q for t in self.th]
        self.total = sum(c * c * math.sin(math.radians(t)) for c, t in zip(self.co, self.th)) * math.radians(0.1)
        self.pc = 0.0

    def co_pow(self, t):
        return float(np.interp(math.degrees(t), self.th, np.array(self.co) ** 2, right=0.0)) / self.total


def offset_directivity(D, clearance, f, q, point_deg=None, n=256):
    from reflector_design.beamdesign.geometries.offset import OffsetReflector
    lo, hi = 5.0, 89.0
    for _ in range(60):                               # psi_e that gives focal length f
        mid = 0.5 * (lo + hi)
        if OffsetReflector(D, clearance, mid).f > f:
            lo = mid
        else:
            hi = mid
    g = OffsetReflector(D, clearance, 0.5 * (lo + hi))
    if point_deg is not None:
        p = math.radians(point_deg)
        g.u = (math.sin(p), 0.0, -math.cos(p))
    xs, ys, A, h = g.aperture_field(CosQ(q), 0.0, n=n, squint=False)
    A = np.asarray(A)
    lam = em.cfg.lam
    Dm = 4 * math.pi / lam ** 2 * abs(A.sum() * h * h) ** 2
    spill = float(np.sum(np.abs(A) ** 2) * h * h)
    return 10 * math.log10(Dm), spill, g


def q_for_taper(taper_db, half_deg):
    return taper_db / (-20 * math.log10(math.cos(math.radians(half_deg))))


def bench_refl():
    out = {}
    # ---- SR40-A: D = 0.4 m projected, F = 0.2 m, clearance 0.05 m; feed unknown -> taper sweep at the rim cone
    rows = []
    for f_hz, meas, hfss in ((10.7e9, 30.99, 31.04), (18e9, 35.30, 35.53)):
        em.set_frequency(f_hz)
        _, _, g = offset_directivity(0.4, 0.05, 0.2, 2.0)
        # rim half-angle about the bisector from the geometry
        ge = g.g
        th_lo = 2 * math.atan((ge["H"] - 0.2) / (2 * ge["f"]))
        th_hi = 2 * math.atan((ge["H"] + 0.2) / (2 * ge["f"]))
        half = math.degrees(0.5 * (th_hi - th_lo))
        sweep = []
        for taper in (6, 8, 10, 12, 14, 16, 18):
            dB, sp, _ = offset_directivity(0.4, 0.05, 0.2, q_for_taper(taper, half))
            sweep.append(dict(edge_taper_dB=taper, code_directivity=round(dB, 2), spillover_eff=round(sp, 3)))
        rows.append(dict(freq_GHz=f_hz / 1e9, rim_half_angle_deg=round(half, 1), measured=meas, hfss_febi=hfss, sweep=sweep))
    out["SR40A"] = rows
    print(json.dumps(rows, indent=0), flush=True)
    # ---- Mishra & Sharma: D = 0.1 m, F = 0.025 m, clearance 0, feed aimed 90 deg, -12 dB at 65 deg (q ~ 1.6)
    rows = []
    for f_hz, grasp in ((79e9, 35.7), (83e9, 36.2), (86e9, 36.6)):
        em.set_frequency(f_hz)
        q = q_for_taper(12.0, 65.0)
        d90, sp90, _ = offset_directivity(0.1, 0.0, 0.025, q, point_deg=90.0)
        dbis, spb, _ = offset_directivity(0.1, 0.0, 0.025, q)
        rows.append(dict(freq_GHz=f_hz / 1e9, q=round(q, 2), grasp_dBic=grasp, code_dir_feed_at_90deg=round(d90, 2), spill_eff_90=round(sp90, 3),
                         code_dir_feed_at_bisector=round(dbis, 2), d_vs_grasp=round(d90 - grasp, 2)))
    out["Mishra_Sharma"] = rows
    print(json.dumps(rows, indent=0), flush=True)
    res["reflectors"] = out
    save()


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("nf", "all"):
        bench_nf()
    if what in ("horn", "all"):
        bench_horn()
    if what in ("refl", "all"):
        bench_refl()


def bench_extra():
    """Mishra-Sharma with the package's own TE11 model of their open-waveguide feed (a = 1.63 mm), and
    Pereira & Carvalho 2022 (CST + measured 5.8 GHz double-reflector WPT link)."""
    out = res.get("extra", {})
    rows = []
    for f_hz, grasp, meas in (() if out.get("Mishra_Sharma_TE11_feed") else ((79e9, 35.7, 32.92), (83e9, 36.2, 33.77), (86e9, 36.6, 34.36))):
        em.set_frequency(f_hz)
        fp = horn.FeedPattern(1.63e-3, 0.0, dth=0.1)
        th = np.array(fp.th); co = np.abs(np.array(fp.co)) ** 2
        lvl = 10 * np.log10(co / co[0])
        t12 = float(th[np.argmax(lvl < -12)])
        from reflector_design.beamdesign.geometries.offset import OffsetReflector
        lo, hi = 5.0, 89.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if OffsetReflector(0.1, 0.0, mid).f > 0.025 else (lo, mid)
        g = OffsetReflector(0.1, 0.0, 0.5 * (lo + hi))
        g.u = (1.0, 0.0, 0.0)                                     # feed aimed at the aperture centre (90 deg)
        xs, ys, A, h = g.aperture_field(fp, 0.0, n=256, squint=False)
        A = np.asarray(A)
        Dm = 10 * math.log10(4 * math.pi / em.cfg.lam ** 2 * abs(A.sum() * h * h) ** 2)
        rows.append(dict(freq_GHz=f_hz / 1e9, feed_minus12dB_halfangle=t12, paper_feed_12dB=65, code_dir_dBic=round(Dm, 2),
                         grasp_dBic=grasp, d_vs_grasp=round(Dm - grasp, 2), measured_gain=meas))
    if rows:
        out["Mishra_Sharma_TE11_feed"] = rows
    print(rows, flush=True)

    # ---- Pereira & Carvalho 2022: conical horn a = 108.93 mm, Rh = 305.87 mm; reflector f = 726.75 mm, ~1.06 m;
    # horn waist at d_in = 872.70 mm from the reflector; 5 m between two identical reflectors, focus at 2.5 m
    em.set_frequency(5.8e9)
    lam = em.cfg.lam
    a, Rh = 0.10893, 0.30587
    S = a * a / (2 * lam * Rh)
    fp = horn.FeedPattern(a, S, dth=0.1)
    D, f, din = 1.059, 0.72675, 0.87270
    from reflector_design.beamdesign.geometries.offset import OffsetReflector
    lo, hi = 5.0, 89.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if OffsetReflector(D, -D / 2 + 1e-6, mid).f > f else (lo, mid)
    g = OffsetReflector(D, -D / 2 + 1e-6, 0.5 * (lo + hi))               # centred (H = 0) paraboloid, feed on axis
    res_p = dict(horn_S=round(S, 3), horn_gain_code=round(fp.gain_dbic(), 2), horn_gain_paper_CST=19.0)
    for label, d in (("feed phase centre at d_in", -(din - f)), ("horn aperture at d_in - z0", -(din - 0.08719 - f))):
        xs, ys, A, h = g.aperture_field(fp, d, n=200, squint=False)
        A = np.asarray(A)
        spill = float(np.sum(np.abs(A) ** 2) * h * h)
        zs = np.arange(1.0, 6.01, 0.05)
        onaxis = [float(np.asarray(fresnel_map(xs, ys, A, h, z, [0.0], [0.0]))[0][0]) for z in zs]
        zpk = float(zs[int(np.argmax(onaxis))])
        # end-to-end coupling for the mirror-symmetric system, evaluated at the mid plane z = 2.5 m
        n = 161
        xm = np.linspace(-1.2, 1.2, n); hm = xm[1] - xm[0]
        E = np.asarray(fresnel_points_c_grid(xs, ys, A, h, 2.5, xm))
        coup = abs(np.sum(E * E) * hm * hm) ** 2 / (np.sum(np.abs(E) ** 2) * hm * hm) ** 2
        p_mid = float(np.sum(np.abs(E) ** 2) * hm * hm)
        eta = spill * coup * (p_mid / spill)                     # spill(Tx) x mode coupling (incl. power reaching the window)  # noqa: F841
        res_p[label] = dict(feed_offset_m=round(-d, 4), spillover_eff=round(spill, 4), onaxis_peak_m=zpk,
                            coupling_midplane=round(coup, 4), beam_eff_no_ohmic=round(spill * coup, 4))
    res_p.update(measured_peak_m=2.45, qo_theory_peak_m=2.5, measured_beam_eff=0.6375, paper_eff_less_horns=round(0.6375 / 0.98 ** 2, 4),
                 note="paper: reflector 'focus' efficiency 0.815 measured / 0.74 manufacturer; collection assumed 1")
    out["Pereira2022"] = res_p
    print(json.dumps(res_p, indent=1), flush=True)
    res["extra"] = out
    save()


def fresnel_points_c_grid(xs, ys, A, h, R, xm):
    from reflector_design.beamdesign.nearfield import fresnel_points_c
    X, Y = np.meshgrid(xm, xm, indexing="ij")
    return np.asarray(fresnel_points_c(xs, ys, A, h, R, X.ravel(), Y.ravel())).reshape(X.shape)


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "extra":
    bench_extra()
