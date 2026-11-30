"""Horn-physics benchmarks: legacy analytic model, upgraded analytic model and full mode matching (horn_mm) against
published FEM / MoM / mode-matching / measured results. Every horn is rebuilt from its published geometry; nothing is
fitted to the target. Assumptions forced by missing information are recorded with each case.

Sources (notes in literature/hfss_benchmarks/horns/ and literature/fem_benchmarks/horns/):
  Wade 2006 (HFSS, 44 dual-mode horns), Topal 2026 (HFSS/CST conical CP), ANSYS Potter example (HFSS),
  Pereira 2022 (CST conical, 5.8 GHz), Cheng 2016 (FEKO + measured conical), De Miguel 2019 (CST sine^2 profiles),
  Zeng 2010 (mode matching + measured spline horn), Leech 2011 (MM + HFSS + measured multi-flare),
  Yamasaki 2021 (CHAMP + measured corrugated), Lambert 1990 (BOR-MoM + measured corrugated), Reitzig 1968 (step).

    python -m validation.horn_physics_benchmarks [workers]      -> validation/horn_physics_benchmarks.json
    python -m validation.horn_physics_benchmarks plots           -> validation/horn_physics/*.png
"""
import json, math, os, sys
import numpy as np

from reflector_design.beamdesign import em, horn

OUT_JSON = os.path.join("validation", "horn_physics_benchmarks.json")
OUT_PAT = os.path.join("validation", "horn_physics", "patterns.json")
FIG = os.path.join("validation", "horn_physics")
C0 = 299_792_458.0
IN = 0.0254
TH = np.arange(0, 90.001, 0.25)


# ------------------------------------------------------------------------------------------------- metrics
def metrics(freq, E, H, pc_half=None, a=None):
    """Pattern metrics on 0..90 deg (same definitions for every model)."""
    from reflector_design.beamdesign.horn_mm import HornResult
    k = 2 * math.pi * freq / C0
    r = HornResult(freq=freq, k=k, a=a or 0.0, modes=None, amp=None, s11=0j, refl_power=0.0, loss_power=0.0,
                   th=TH, E=np.asarray(E, complex), H=np.asarray(H, complex))
    bw10 = r.width_deg(r.co, -10)
    ar = r.ar_db()
    i3 = int(np.argmax(ar >= 3.0))
    out = dict(directivity_dbi=r.directivity_dbi(), hpbw_E=r.width_deg(r.E, -3), hpbw_H=r.width_deg(r.H, -3),
               hpbw_co=r.width_deg(r.co, -3), bw10_E=r.width_deg(r.E, -10), bw10_H=r.width_deg(r.H, -10), bw10_co=bw10,
               bw20_E=r.width_deg(r.E, -20), bw20_H=r.width_deg(r.H, -20),
               sll_E=r.sidelobe_db(r.E), sll_H=r.sidelobe_db(r.H), xpol_peak_db=r.xpol_peak_db(),
               ar3db_half_deg=float(TH[i3]) if i3 else None)
    half = pc_half or max(bw10 / 2, 5.0)
    pc, _ = r.phase_centre(half)
    out["phase_centre_m"] = pc
    out["phase_centre_lam"] = pc * freq / C0
    return {k_: (round(float(v), 4) if isinstance(v, (int, float, np.floating)) and v is not None and np.isfinite(v) else v)
            for k_, v in out.items()}


def analytic(freq, a, S, alpha=0.0, physics="full", pc_half=None):
    from reflector_design.beamdesign import horn
    em.set_frequency(freq)
    horn.use_physics(physics)
    try:
        E, H = horn.principal_patterns(a, S, TH.tolist(), nr=200, alpha=alpha)
        m = metrics(freq, E, H, pc_half, a)
        co = [(e + h) / 2 for e, h in zip(E, H)]
        pc, _ = horn.practical_phase_center(TH.tolist(), co, pc_half or max(m["bw10_co"] / 2, 5.0))   # the package's own search
        m["phase_centre_m"], m["phase_centre_lam"] = round(pc, 5), round(pc * freq / C0, 4)
    finally:
        horn.use_physics("full")
    return m, (np.asarray(E), np.asarray(H))


def mm(profile, freq, pc_half=None, n_evan=8, dz=None):
    from reflector_design.beamdesign import horn_mm
    r = horn_mm.solve(profile, freq, n_evan=n_evan, dz=dz, thetas=TH)
    m = metrics(freq, r.E, r.H, pc_half, r.a)
    m.update(s11_db=round(20 * math.log10(abs(r.s11) + 1e-30), 2), gain_ap_dbi=round(r.directivity_ap_dbi(), 3),
             tm11_te11=round(abs(r.tm11_te11()), 4), tm11_te11_phase_deg=round(math.degrees(np.angle(r.tm11_te11())), 1))
    return m, (r.E, r.H), r


def slant_S(a, apex_slant, freq):
    return a * a / (2 * (C0 / freq) * apex_slant)


def pat(E, H):
    """Patterns for plotting (co-pol E/H normalised dB and the 45-deg cross-pol), every 0.5 deg."""
    E, H = np.asarray(E), np.asarray(H)
    s = slice(None, None, 2)
    d = lambda p: np.round(20 * np.log10(np.abs(p) / abs(p[0]) + 1e-30), 3)[s].tolist()
    return dict(E=d(E), H=d(H), X=np.round(20 * np.log10(np.abs(E - H) / 2 / abs((E[0] + H[0]) / 2) + 1e-30), 3)[s].tolist())


# ------------------------------------------------------------------------------------------------- cases
def case_wade(dia, fac, ref):
    """Wade 2006 dual-mode: 1.016 lambda guide (0.5 lambda, assumed), step to 1.3 lambda, flare (axial, assumed)."""
    from reflector_design.beamdesign import horn
    f = 10e9
    lam = C0 / f
    nominal = {1.5: 2.238, 1.6: 2.41, 1.7: 2.57, 1.8: 2.755, 2.0: 3.1, 2.3: 3.62, 2.75: 4.4, 3.0: 4.85, 4.0: 6.55, 5.0: 8.25, 6.0: 10.0}
    a, r0 = dia / 2 * lam, 0.65 * lam
    Lf, Lnom = nominal[dia] * fac * lam, nominal[dia] * lam
    prof = [(0, 0.508 * lam), (0.5 * lam, 0.508 * lam), (0.5 * lam, r0), (0.5 * lam + Lf, a)]
    m_mm, pm, r = mm(prof, f, n_evan=8)
    half = max(m_mm["bw10_co"] / 2, 10)
    apex = Lf * a / (a - r0)
    S = slant_S(a, math.hypot(apex, a), f)
    # legacy: first-order step ratio carried with the power rule, in phase at the nominal flare (as before)
    em.set_frequency(f)
    k = em.cfg.k
    b = lambda chi, rr: math.sqrt(max(k * k - (chi / rr) ** 2, 0.0))
    dphi = lambda L: sum((b(horn.X11, r0 + (a - r0) * (i + .5) / 400) - b(horn.X11_TM, r0 + (a - r0) * (i + .5) / 400)) * L / 400 for i in range(400))
    carry = math.sqrt(b(horn.X11, a) * b(horn.X11_TM, a) / (b(horn.X11, r0) * b(horn.X11_TM, r0)))
    horn.use_physics("legacy")
    al_leg = horn._overlap(0.508 * lam, r0) * carry * np.exp(1j * (dphi(Lf) - dphi(Lnom)))
    horn.use_physics("full")
    m_leg, pl = analytic(f, a, S, al_leg, "legacy", half)
    em.set_frequency(f)
    al_new = horn.alpha_from_cyl(a, S, r.tm11_te11())              # upgraded path: alpha from mode matching (spherical basis)
    m_new, pn = analytic(f, a, S, al_new, "full", half)
    pc_w, g_w, bw_w = ref
    return dict(group="Wade2006", case="D%.2gl_f%.1f" % (dia, fac), solver="HFSS", freq_GHz=10,
                ref=dict(gain_dbi=g_w, bw10_co=bw_w, phase_centre_lam_inside=-pc_w),
                models=dict(legacy=m_leg, full=m_new, mm=m_mm),
                assumptions=["1.016-lambda guide 0.5 lambda long, pure TE11", "flare length axial", "PEC",
                             "phase centre over the -10 dB half-width (Wade's definition not stated)"],
                patterns=dict(legacy=pat(*pl), full=pat(*pn), mm=pat(*pm)) if (dia, fac) in ((2.0, 1.0), (6.0, 1.0)) else None)


def case_topal(variant):
    f = 10e9
    a = 36.7e-3
    if variant == "r10.25":
        r_in, ang = 10.25e-3, math.radians(22.5)
        L = (a - r_in) / math.tan(ang)
        note = "feed r = 10.25 mm (BY89 inner), 22.5 deg cone, axial length 63.9 mm"
    else:
        r_in, L = 11.9e-3, 60e-3
        ang = math.atan((a - r_in) / L)
        note = "feed r = 11.9 mm, stated axial length 60 mm"
    prof = [(0, r_in), (20e-3, r_in), (20e-3 + L, a)]
    m_mm, pm, _ = mm(prof, f)
    S = slant_S(a, a / math.sin(ang), f)
    m_leg, pl = analytic(f, a, S, 0.0, "legacy")
    m_new, pn = analytic(f, a, S, 0.0, "full")
    return dict(group="Topal2026", case=variant, solver="HFSS / CST", freq_GHz=10,
                ref=dict(gain_dbi_HFSS=16.43, gain_dbi_CST=14.8, hpbw_HFSS=30.0, hpbw_CST=29.6, ar3db_half_deg_HFSS=18.0),
                models=dict(legacy=m_leg, full=m_new, mm=m_mm),
                assumptions=[note, "20 mm feed guide, pure TE11 (CP = two TE11 in quadrature)", "PEC, no flange",
                             "HPBW plane not stated: compared with the co-pol (CP) HPBW"],
                patterns=dict(legacy=pat(*pl), full=pat(*pn), mm=pat(*pm)))


def case_potter(target, row):
    """ANSYS Potter example: lambda_c = c/31 GHz; A cylinder, B taper rA->rB, step rB->rC, C cylinder, D flare."""
    from reflector_design.beamdesign import horn
    f = 31e9
    lam = C0 / f
    hB, rB, hC, rC, hD, rD, xp, bw = row
    rA, hA = 0.51, 0.5
    z1, z2, z3 = hA, hA + hB, hA + hB + hC
    prof = [(0, rA * lam), (z1 * lam, rA * lam), (z2 * lam, rB * lam), (z2 * lam, rC * lam), (z3 * lam, rC * lam), ((z3 + hD) * lam, rD * lam)]
    m_mm, pm, r = mm(prof, f)
    a, r0 = rD * lam, rC * lam
    apex = hD * lam * a / (a - r0) if a > r0 else 1e9
    S = slant_S(a, math.hypot(apex, a), f)
    em.set_frequency(f)
    k = em.cfg.k
    b = lambda chi, rr: math.sqrt(max(k * k - (chi / rr) ** 2, 0.0))
    horn.use_physics("legacy")
    al = horn._overlap(rB * lam, r0) * math.sqrt(b(horn.X11, a) * b(horn.X11_TM, a) / (b(horn.X11, r0) * b(horn.X11_TM, r0)))
    horn.use_physics("full")
    m_leg, pl = analytic(f, a, S, al, "legacy")
    em.set_frequency(f)
    m_new, pn = analytic(f, a, S, horn.alpha_from_cyl(a, S, r.tm11_te11()), "full")
    return dict(group="ANSYS_Potter", case="%d dBi" % target, solver="HFSS", freq_GHz=31,
                ref=dict(gain_dbi_target=target, bw10_co=bw, xpol_db=xp),
                models=dict(legacy=m_leg, full=m_new, mm=m_mm),
                assumptions=["lambda_c = c/31 GHz", "rX = radius at the end of section X, hX its axial length",
                             "B is a taper rA->rB, the step rB->rC at the B/C interface, C a cylinder", "PEC",
                             "legacy: TM11 in phase at the aperture (no phasing model)"],
                patterns=dict(legacy=pat(*pl), full=pat(*pn), mm=pat(*pm)))


def case_pereira():
    from reflector_design.beamdesign import horn
    f = 5.8e9
    a, Rh = 0.10893, 0.30587
    em.set_frequency(f)
    r_wg = horn.circular_waveguide()["radius"]
    ang = math.asin(a / Rh)
    prof = [(0, r_wg), (0.05224, r_wg), (0.05224 + (a - r_wg) / math.tan(ang), a)]
    m_mm, pm, _ = mm(prof, f)
    S = slant_S(a, Rh, f)
    m_leg, pl = analytic(f, a, S, 0.0, "legacy")
    m_new, pn = analytic(f, a, S, 0.0, "full")
    return dict(group="Pereira2022", case="conical 5.8 GHz", solver="CST", freq_GHz=5.8,
                ref=dict(gain_dbi_CST=19.0),
                models=dict(legacy=m_leg, full=m_new, mm=m_mm),
                assumptions=["Rh = apex slant (sqrt(Rh^2 - a^2) = Lh exactly)", "feed guide radius %.1f mm (not given: "
                             "the package's f/fc = 1.17 guide), length lw = 52.24 mm" % (1e3 * r_wg), "PEC"],
                patterns=dict(legacy=pat(*pl), full=pat(*pn), mm=pat(*pm)))


def case_cheng():
    f = 8.5e9
    a, r_in, L = 0.12353, 0.014, 0.51114
    prof = [(0, r_in), (0.03, r_in), (0.03 + L, a)]
    m_mm, pm, _ = mm(prof, f)
    S = slant_S(a, 0.57647 / math.cos(math.atan((a - r_in) / L)), f)      # apex slant (apex 576.47 mm axial)
    m_leg, pl = analytic(f, a, S, 0.0, "legacy")
    m_new, pn = analytic(f, a, S, 0.0, "full")
    return dict(group="Cheng2016", case="conical 8.5 GHz", solver="FEKO MLFMM (+ measured HPBW)", freq_GHz=8.5,
                ref=dict(gain_dbi=24.19, hpbw_E=9.1, hpbw_H=10.6, sll_E=-19.3, sll_H=-38.7, meas_hpbw_E=9.1, meas_hpbw_H=10.4),
                models=dict(legacy=m_leg, full=m_new, mm=m_mm),
                assumptions=["30 mm r = 14 mm feed guide, pure TE11 (FEKO initial design: waveguide port)", "PEC, thin wall",
                             "E/H labels per the note (E = 9.1 deg / -19.3 dB)"],
                patterns=dict(legacy=pat(*pl), full=pat(*pn), mm=pat(*pm)))


DEMIGUEL = {0.0: ((-24, -38, -31.5), (-12.4, -19.0, -14.7), (-17.1, -17.4, -18.4)),
            0.3: ((-26, -36, -31), (-12.1, -17.2, -14.2), (-17.5, -17.4, -18.4)),
            0.5: ((-25, -33.5, -35.7), (-11.4, -16.1, -12.1), (-17.6, -16.2, -18.6)),
            1.0: ((-27.5, -33.5, -31), (-9.1, -4.2, -8.9), (-15.5, -15.1, -18.9))}


def case_demiguel(A, fi):
    f = (10e9, 15e9, 20e9)[fi]
    r11, r12, L = 0.010, 0.060, 0.200
    lg = 0.02
    zs = np.linspace(0, L, 801)
    r = r11 + (r12 - r11) * ((zs / L) * (1 - A) + A * np.sin(np.pi * zs / (2 * L)) ** 2)
    prof = [(0, r11)] + [(lg + z, rr) for z, rr in zip(zs, r)]
    m_mm, pm, _ = mm(prof, f)
    rl, sll, xp = (v[fi] for v in DEMIGUEL[A])
    out = dict(group="DeMiguel2019", case="A=%g, %g GHz" % (A, f / 1e9), solver="CST FEM", freq_GHz=f / 1e9,
               ref=dict(rl_db=rl, sll_db=sll, xpol_db=xp), models=dict(mm=m_mm),
               assumptions=["20 mm r = 10 mm feed guide, pure TE11 (TM11 propagates there at 20 GHz but is not excited)",
                            "PEC, thin wall, no flange; SLL = worst first sidelobe of E/H; XP = peak 45-deg cross-pol",
                            "mode-matching RL is the throat/flare reflection only (matched mouth)"],
               patterns=dict(mm=pat(*pm)) if fi == 1 else None)
    if A == 0.0:
        S = slant_S(r12, r12 / math.sin(math.atan((r12 - r11) / L)), f)
        m_leg, pl = analytic(f, r12, S, 0.0, "legacy")
        m_new, pn = analytic(f, r12, S, 0.0, "full")
        out["models"].update(legacy=m_leg, full=m_new)
        if fi == 1:
            out["patterns"].update(legacy=pat(*pl), full=pat(*pn))
    return out


ZENG = [(0.0, 3.33), (7.0, 5.77), (14.0, 7.91), (21.0, 9.90), (28.0, 10.86), (35.0, 11.13), (42.0, 11.27), (49.0, 11.66),
        (56.0, 11.90), (63.0, 11.96), (70.0, 12.24), (77.0, 12.44), (84.0, 12.76), (91.0, 13.70), (98.0, 15.40),
        (105.0, 17.01), (112.0, 17.71), (119.0, 20.05), (126.0, 21.75), (133.0, 21.91), (140.0, 21.92)]


def case_zeng(f_ghz, spline):
    from scipy.interpolate import PchipInterpolator, CubicSpline
    z, r = np.array(ZENG).T * 1e-3
    zz = np.linspace(0, z[-1], 1121)
    rr = (PchipInterpolator(z, r) if spline == "pchip" else CubicSpline(z, r, bc_type="natural"))(zz)
    prof = [(0, 3.334e-3)] + [(5e-3 + a_, b_) for a_, b_ in zip(zz, rr)]
    f = f_ghz * 1e9
    m_mm, pm, _ = mm(prof, f, dz=(C0 / 26.36e9) / 20)
    ref_d = {33: 21.3, 39: 22.0, 45: 24.2}[f_ghz]
    return dict(group="Zeng2010", case="%d GHz, %s" % (f_ghz, spline), solver="mode matching (James) + measured", freq_GHz=f_ghz,
                ref=dict(directivity_dbi=ref_d, xpol_db_max=-30.0, rl_db_max=-28.0, fwhm_approx=14.0),
                models=dict(mm=m_mm),
                assumptions=["20-point spline of the 560-point as-built profile, %s interpolation" % spline,
                             "5 mm r = 3.334 mm feed guide, TE11, PEC, no flange", "staircase lambda_c/20 as the paper"],
                patterns=dict(mm=pat(*pm)) if spline == "pchip" else None)


def case_leech(f_ghz):
    pts = [(0.0, 0.62), (1.479, 1.486), (2.691, 1.812), (26.691, 3.652)]
    prof = [(0, 0.62e-3)] + [(0.5e-3 + z * 1e-3, r * 1e-3) for z, r in pts]
    f = f_ghz * 1e9
    m_mm, pm, _ = mm(prof, f)
    return dict(group="Leech2011", case="%d GHz" % f_ghz, solver="mode matching + HFSS + measured", freq_GHz=f_ghz,
                ref=dict(fwhm_deg=14.7 if f_ghz == 230 else None, xpol_db_max=-27.0, sll_db_max=-25.0),
                models=dict(mm=m_mm),
                assumptions=["section lengths axial", "0.5 mm R0 feed guide, TE11, PEC"],
                patterns=dict(mm=pat(*pm)) if f_ghz == 230 else None)


def corrugated(r_guide, l_guide, cone_len, half_angle, slots):
    """Wall profile of a corrugated cone: feed guide, then per slot a groove (depth d, width w) and a tooth
    (p - w) on a tooth-tip cone r_t(z) = r_guide + z tan(half_angle). slots: [(d, w, p)]."""
    t = math.tan(half_angle)
    rt = lambda z: r_guide + z * t
    prof = [(0, r_guide), (l_guide, r_guide)]
    z = 0.0
    for d, w, p in slots:
        if z + p > cone_len + 1e-12:
            break
        z0 = l_guide + z
        prof += [(z0, rt(z) + d), (z0 + w, rt(z + w) + d), (z0 + w, rt(z + w)), (z0 + p, rt(z + p))]
        z += p
    if z < cone_len:
        prof.append((l_guide + cone_len, rt(cone_len)))
    return prof


def case_yamasaki(f_ghz, depth):
    conv = [(0.481e-3, 0.129e-3, 0.465e-3), (0.457e-3, 0.214e-3, 0.308e-3), (0.432e-3, 0.119e-3, 0.170e-3),
            (0.383e-3, 0.205e-3, 0.309e-3), (0.396e-3, 0.275e-3, 0.374e-3)]
    n_fl = 80
    flare = [((0.396e-3 if depth == "const" else 0.396e-3 + (0.26e-3 - 0.396e-3) * i / (n_fl - 1)), 0.25e-3, 0.40e-3) for i in range(n_fl)]
    prof = corrugated(0.455e-3, 3.0e-3, 28.44e-3, math.radians(7.07), conv + flare)
    f = f_ghz * 1e9
    m_mm, pm, _ = mm(prof, f, n_evan=6)
    ref = {230: (6.2, 6.3, -38, 6.0, 6.1, -30), 285: (5.0, 5.1, -43, 5.0, 5.0, -28), 345: (4.1, 4.3, -33, 4.1, 4.3, -28)}[f_ghz]
    return dict(group="Yamasaki2021", case="%d GHz, depth %s" % (f_ghz, depth), solver="CHAMP (MM) + measured", freq_GHz=f_ghz,
                ref=dict(hpbw_V=2 * ref[0], hpbw_H=2 * ref[1], xpol_db=ref[2], meas_hpbw_V=2 * ref[3], meas_hpbw_H=2 * ref[4],
                         meas_xpol_db=ref[5], published_hpbw_V=ref[0], published_hpbw_H=ref[1]),
                models=dict(mm=m_mm),
                assumptions=["flare depth profile not published: %s (0.396 mm%s)" % (depth, "" if depth == "const" else " -> 0.26 mm linear"),
                             "w = groove width, pitch = groove + tooth, depth radial from the tooth-tip cone",
                             "V/H taken as E/H",
                             "published 'HPBW' read as a half-width (compared x2): the paper's own aperture beam radius "
                             "2.57 mm gives a Gaussian FWHM of 10.9 deg at 230 GHz, so a 6.2 deg full width is not possible"],
                patterns=dict(mm=pat(*pm)) if f_ghz == 230 and depth == "const" else None)


def case_lambert(f_ghz):
    r_g, a = 0.590 * IN, 3.964 * IN
    ang = math.radians(8.51)
    L = (a - r_g) / math.tan(ang)
    pitch, w = 0.1967 * IN, 0.151 * IN
    n = int(L / pitch)
    slots = [((0.590 + (0.307 - 0.590) * min(i, 20) / 20) * IN, w, pitch) for i in range(n)]
    prof = corrugated(r_g, 0.5 * IN, L, ang, slots)
    f = f_ghz * 1e9
    m_mm, pm, _ = mm(prof, f, n_evan=6)
    return dict(group="Lambert1990", case="%d GHz" % f_ghz, solver="BOR-MoM (8 GHz) + measured", freq_GHz=f_ghz,
                ref=dict(bw20_mom=36.0 if f_ghz == 8 else None, bw20_meas=40.0 if f_ghz == 8 else None,
                         phase_centre_m_inside=4.5625 * IN),
                models=dict(mm=m_mm),
                assumptions=["overall length inferred from the cone (%.2f in, %d slots)" % (L / IN, n),
                             "throat depth linear 0.590 -> 0.307 in over slots 1-21", "0.5 in feed guide, TE11, PEC",
                             "measured phase centre frequency unstated: compared at every frequency"],
                patterns=dict(mm=pat(*pm)) if f_ghz == 8 else None)


def case_reitzig():
    from reflector_design.beamdesign import horn_mm
    f = 8.2e9
    lam = C0 / f
    a, b = 24e-3, 0.77 * 24e-3
    r = horn_mm.solve([(0, b), (0.5 * lam, b), (0.5 * lam, a), (1.5 * lam, a)], f, n_evan=8, thetas=[0.0])
    em.set_frequency(f)
    horn.use_physics("legacy")
    ov = horn._overlap(b, a)
    horn.use_physics("full")
    k = em.cfg.k
    beat = 2 * math.pi / (math.sqrt(k * k - (horn.X11 / a) ** 2) - math.sqrt(k * k - (horn.X11_TM / a) ** 2))
    return dict(group="Reitzig1968", case="step b/a = 0.77, 8.2 GHz", solver="analytic + measured", freq_GHz=8.2,
                ref=dict(tm11_te11_needed=0.38, beat_length_mm_measured=73.0),
                models=dict(legacy=dict(tm11_te11=round(ov, 4)), mm=dict(tm11_te11=round(abs(r.tm11_te11()), 4),
                                                                          s11_db=round(20 * math.log10(abs(r.s11)), 2)),
                            beat=dict(beat_length_mm=round(1e3 * beat, 2))),
                assumptions=["step only (the horn-reflector is not reproducible)", "ratio taken 1 lambda after the step"],
                patterns=None)


WADE = {  # (diameter lambda, flare factor) -> (phase centre lambda (- inside), gain dBi, -10 dB width deg)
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
POTTER = {13: (0.585, 0.687, 0.661, 0.805, 2.3, 0.822, -38, 79.2), 15: (3.062, 0.833, 1.5, 0.961, 4.1, 1.02, -36, 60.2),
          20: (4.057, 0.982, 2.076, 1.117, 6.2, 1.963, -37.5, 33.6)}


def jobs():
    j = [("wade", (d, f, v)) for (d, f), v in sorted(WADE.items())]
    j += [("topal", (v,)) for v in ("r10.25", "l60")]
    j += [("potter", (t, POTTER[t])) for t in POTTER]
    j += [("pereira", ()), ("cheng", ()), ("reitzig", ())]
    j += [("demiguel", (A, fi)) for A in DEMIGUEL for fi in range(3)]
    j += [("zeng", (fg, s)) for fg in (33, 39, 45) for s in ("pchip", "natural")]
    j += [("leech", (fg,)) for fg in (210, 230, 250)]
    j += [("yamasaki", (fg, dep)) for fg in (230, 285, 345) for dep in ("const", "taper")]
    j += [("lambert", (fg,)) for fg in (8, 10, 12)]
    return j


def run_one(job):
    name, args = job
    try:
        return globals()["case_" + name](*args)
    except Exception as e:                                            # keep the batch going; report the failure
        return dict(group=name, case=repr(args), error=repr(e))


def run(workers):
    from concurrent.futures import ProcessPoolExecutor
    res = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for k, r in enumerate(ex.map(run_one, jobs())):
            res.append(r)
            print("[%d] %s %s %s" % (k + 1, r["group"], r["case"], "ERROR " + r["error"] if "error" in r else ""), flush=True)
    pats = {"%s | %s" % (r["group"], r["case"]): r.pop("patterns") for r in res if r.get("patterns")}
    for r in res:
        r.pop("patterns", None)
    os.makedirs(FIG, exist_ok=True)
    json.dump(dict(theta_deg=TH[::2].tolist(), patterns=pats), open(OUT_PAT, "w"))
    json.dump(dict(cases=res, summary=summarise(res)), open(OUT_JSON, "w"), indent=1)
    print(json.dumps(summarise(res), indent=1))


# ------------------------------------------------------------------------------------------------- summary
def _err(r, model, key, refkey, sign=1.0):
    v, ref = r["models"].get(model, {}).get(key), r["ref"].get(refkey)
    return None if v is None or ref is None else sign * v - ref


def summarise(res):
    ok = [r for r in res if "error" not in r]
    S = {}

    def stat(label, vals):
        v = np.array([x for x in vals if x is not None], float)
        if len(v):
            S[label] = dict(n=int(len(v)), mean=round(float(v.mean()), 3), rms=round(float(np.sqrt((v ** 2).mean())), 3),
                            max_abs=round(float(np.abs(v).max()), 3))
    for model in ("legacy", "full", "mm"):
        w = [r for r in ok if r["group"] == "Wade2006"]
        stat("Wade gain dB [%s]" % model, [_err(r, model, "directivity_dbi", "gain_dbi") for r in w])
        stat("Wade -10dB width deg [%s]" % model, [_err(r, model, "bw10_co", "bw10_co") for r in w])
        stat("Wade phase centre lam [%s]" % model, [_err(r, model, "phase_centre_lam", "phase_centre_lam_inside") for r in w])
        p = [r for r in ok if r["group"] == "ANSYS_Potter"]
        stat("Potter -10dB width deg [%s]" % model, [_err(r, model, "bw10_co", "bw10_co") for r in p])
        stat("Potter cross-pol dB [%s]" % model, [_err(r, model, "xpol_peak_db", "xpol_db") for r in p])
        c = [r for r in ok if r["group"] == "Cheng2016"]
        stat("Cheng gain dB [%s]" % model, [_err(r, model, "directivity_dbi", "gain_dbi") for r in c])
        stat("Cheng HPBW E/H deg [%s]" % model, [_err(r, model, "hpbw_E", "hpbw_E") for r in c] + [_err(r, model, "hpbw_H", "hpbw_H") for r in c])
        stat("Cheng SLL E dB [%s]" % model, [_err(r, model, "sll_E", "sll_E") for r in c])
        t = [r for r in ok if r["group"] == "Topal2026"]
        stat("Topal gain vs HFSS dB [%s]" % model, [_err(r, model, "directivity_dbi", "gain_dbi_HFSS") for r in t])
        stat("Topal gain vs CST dB [%s]" % model, [_err(r, model, "directivity_dbi", "gain_dbi_CST") for r in t])
        stat("Topal H-plane HPBW vs HFSS deg [%s]" % model, [_err(r, model, "hpbw_H", "hpbw_HFSS") for r in t])
        stat("Topal AR3dB half-angle deg [%s]" % model, [_err(r, model, "ar3db_half_deg", "ar3db_half_deg_HFSS") for r in t])
        pe = [r for r in ok if r["group"] == "Pereira2022"]
        stat("Pereira gain dB [%s]" % model, [_err(r, model, "directivity_dbi", "gain_dbi_CST") for r in pe])
        dm = [r for r in ok if r["group"] == "DeMiguel2019"]
        stat("DeMiguel SLL dB [%s]" % model, [None if r["models"].get(model) is None else
                                               max(r["models"][model]["sll_E"], r["models"][model]["sll_H"]) - r["ref"]["sll_db"] for r in dm])
        stat("DeMiguel XP dB [%s]" % model, [_err(r, model, "xpol_peak_db", "xpol_db") for r in dm])
    z = [r for r in ok if r["group"] == "Zeng2010"]
    stat("Zeng directivity dB [mm]", [_err(r, "mm", "directivity_dbi", "directivity_dbi") for r in z])
    y = [r for r in ok if r["group"] == "Yamasaki2021"]
    stat("Yamasaki HPBW deg [mm]", [_err(r, "mm", "hpbw_E", "hpbw_V") for r in y] + [_err(r, "mm", "hpbw_H", "hpbw_H") for r in y])
    return S


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "summary":                                      # re-summarise the saved cases
        d = json.load(open(OUT_JSON))
        d["summary"] = summarise(d["cases"])
        json.dump(d, open(OUT_JSON, "w"), indent=1)
        print(json.dumps(d["summary"], indent=1))
    elif a and a[0] == "plots":
        from reflector_design.validation.horn_physics_plots import main as plots
        plots()
    else:
        run(int(a[0]) if a else 10)
