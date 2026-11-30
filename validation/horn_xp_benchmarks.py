"""Horn cross-pol / beam benchmarks for the mode-matching solver (beamdesign.horn_mm) against four published horns.
Every horn is rebuilt from its published geometry (notes in literature/fem_benchmarks/horns/); nothing is fitted.

XP definition (all cases): Ludwig-3 cross-pol in the 45-deg plane of a BOR1 horn, XP(th) = |E - H| / 2, peak over
0..90 deg, in dB relative to the co-pol peak |E(0) + H(0)| / 2 (= HornResult.xpol_peak_db()).

  withington()  JPL Potter step horn, measured XP vs f 8.1-9.0 GHz         ~23 s per frequency (one solve)
  leech()       Leech 2011 / Kittara 2008 multi-flare, MM XP 190-280 GHz   ~35 s per frequency
  bharat()      Mhaske 2022 BHARAT taper+step horn, FEKO E/H patterns       one solve (see 'elapsed_s')
  kittara2007() Kittara 2007 Potter horns A (step near TM11 cutoff) and B   small horns, a few s per frequency
  convergence() n_evan 8 vs 12, dz lambda/40 vs lambda/80 on Withington 8.5 GHz and Leech 230 GHz

Each benchmark takes `freqs=` and `workers=`; for a pytest, call it with one frequency and workers=1, e.g.
withington(freqs=[8.5e9], workers=1) or kittara2007(freqs_a=[700e9], freqs_b=[], workers=1) (< 30 s each);
bharat() is a single solve. `elapsed_s` in the JSON records the measured time of each call.

    python -m validation.horn_xp_benchmarks [workers]   -> validation/horn_xp_benchmarks.json, validation/horn_xp/*.png
"""
import json, math, os, sys, time
import numpy as np

C0 = 299_792_458.0
TH = np.arange(0, 90.001, 0.25)
OUT_JSON = os.path.join("validation", "horn_xp_benchmarks.json")
FIG = os.path.join("validation", "horn_xp")


def _r(x, n=2):
    return None if x is None or not np.isfinite(x) else round(float(x), n)


def solve(profile, f, n_evan=8, dz_lam=40):
    from reflector_design.beamdesign import horn_mm
    return horn_mm.solve(profile, f, n_evan=n_evan, dz=C0 / f / dz_lam, thetas=TH)


def xp_point(args):
    """(profile, f, n_evan, dz_lam) -> peak XP, its angle, |TM11/TE11| and S11 (top level: picklable for the pool)."""
    profile, f, n_evan, dz_lam = args
    t = time.time()
    r = solve(profile, f, n_evan, dz_lam)
    x = 20 * np.log10(np.abs(r.xp) / abs(r.co[0]) + 1e-30)
    i = int(np.argmax(x))
    return dict(f_GHz=round(f / 1e9, 4), xp_db=_r(x[i]), xp_theta_deg=float(TH[i]), tm11_te11=_r(abs(r.tm11_te11()), 4),
                tm11_te11_phase_deg=_r(math.degrees(np.angle(r.tm11_te11())), 1),
                s11_db=_r(20 * math.log10(abs(r.s11) + 1e-30)), elapsed_s=_r(time.time() - t, 1))


def sweep(profile, freqs, workers=1, n_evan=8, dz_lam=40):
    jobs = [(profile, f, n_evan, dz_lam) for f in freqs]
    if workers <= 1 or len(jobs) == 1:
        return [xp_point(j) for j in jobs]
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=min(workers, len(jobs))) as ex:
        return list(ex.map(xp_point, jobs))


def compare(model, ref):
    """Point-by-point model - published (dB) where both exist."""
    d = [m - p for m, p in zip(model, ref) if m is not None and p is not None]
    d = np.array(d)
    return dict(mean_db=_r(d.mean()), rms_db=_r(np.sqrt((d ** 2).mean())), max_abs_db=_r(np.abs(d).max()),
                corr=_r(np.corrcoef([m for m, p in zip(model, ref) if p is not None],
                                    [p for p in ref if p is not None])[0, 1], 3))


def _min_parabola(fs, xs):
    """Frequency of the XP minimum: parabola through the sampled minimum and its neighbours."""
    i = int(np.argmin(xs))
    if 0 < i < len(xs) - 1:
        c = np.polyfit(fs[i - 1:i + 2], xs[i - 1:i + 2], 2)
        if c[0] > 0:
            return float(-c[1] / (2 * c[0]))
    return float(fs[i])


# ------------------------------------------------------------------------------------------------ 1 Withington 1983
WITH_REF = {8.1: -17, 8.2: -20, 8.3: -21, 8.4: -26, 8.5: -32, 8.6: -33, 8.7: -28, 8.8: -24, 8.9: -21, 9.0: -19}


def withington_profile(l_in=0.040):
    """Input r 17.386 mm (l_in long), step to 22.200 mm at the cone throat, 6.27-deg cone 616.46 mm (axial) to 89.878."""
    z0 = l_in
    return [(0.0, 17.386e-3), (z0, 17.386e-3), (z0, 22.200e-3), (z0 + 616.46e-3, 89.878e-3)]


def withington(freqs=None, workers=1):
    t = time.time()
    freqs = freqs or [f * 1e9 for f in np.round(np.arange(8.0, 9.0001, 0.05), 3)]
    pts = sweep(withington_profile(), freqs, workers)
    fs = np.array([p["f_GHz"] for p in pts])
    xs = np.array([p["xp_db"] for p in pts])
    on = [p for p in pts if round(p["f_GHz"], 2) in WITH_REF]
    model = [p["xp_db"] for p in on]
    ref = [WITH_REF[round(p["f_GHz"], 2)] for p in on]
    out = dict(name="Withington, Reilly & Bathker 1983 (JPL TDA 42-75), X-band Potter step horn, measured",
               xp_definition="peak Ludwig-3 45-deg XP over 0..90 deg re co-pol peak",
               published=dict(f_GHz=list(WITH_REF), xp_db=list(WITH_REF.values()), xp_min_f_GHz="8.5-8.6 (-32/-33 dB)",
                              tm11_cutoff_at_step_GHz=8.235),
               model=dict(points=pts), table=[dict(f_GHz=p["f_GHz"], model_db=p["xp_db"], measured_db=WITH_REF[round(p["f_GHz"], 2)],
                                                   diff_db=_r(p["xp_db"] - WITH_REF[round(p["f_GHz"], 2)])) for p in on],
               assumptions=["cone starts at the step plane (no phasing cylinder, per Fig. 4)", "40 mm input guide, pure TE11",
                            "PEC, thin wall, no flange; matched mouth (no aperture reflection)", "lengths axial"],
               limits=["measurement (1983 range) dynamic range and probe purity undocumented: depth at the null may be range limited",
                       "XP definition implied (45-deg plane, peak)"])
    if len(pts) >= 3:
        fmin = _min_parabola(fs, xs)
        out["differences"] = dict(compare(model, ref), model_min_f_GHz=_r(fmin, 3), model_min_db=_r(xs.min()),
                                  min_f_shift_MHz=_r(1e3 * (fmin - 8.55), 0))
        ok_loc = 8.45 <= fmin <= 8.70
        d = out["differences"]
        out["verdict"] = ("agree" if ok_loc and d["rms_db"] <= 3 else "partial" if ok_loc or d["rms_db"] <= 4 else "disagree") + \
            ": XP minimum %.3f GHz (published 8.5-8.6), %.1f dB (published -32/-33); curve rms %.1f dB, corr %.2f" % (
                fmin, xs.min(), d["rms_db"], d["corr"])
    out["elapsed_s"] = _r(time.time() - t, 1)
    return out


# ------------------------------------------------------------------------------------------------ 2 Leech 2011 / Kittara 2008
LEECH_F = [190, 193.3, 196.7, 200, 203.3, 206.7, 210, 213.3, 216.7, 220, 223.3, 226.7, 230, 233.3, 236.7, 240, 243.3,
           246.7, 250, 253.3, 256.7, 260, 263.3, 266.7, 270, 273.3, 276.7, 280]
LEECH_XP = [-18.9, -19.9, -21.2, -22.9, -24.7, -26.0, -27.2, -28.9, -29.3, -29.5, -30.6, -32.9, -35.0, -34.6, -31.8, -29.6,
            -27.8, -27.3, -26.4, -26.2, -25.2, -24.3, -23.6, -22.0, -21.0, -19.8, -18.8, -18.3]
LEECH_GEOM = {  # (R0, R1, R2, R3, L1, L2, L3) mm
    "aa2011": (0.62, 1.486, 1.812, 3.652, 1.479, 1.212, 24.0),                    # A&A Table 2 (= horn_physics case_leech)
    "kittara2008": tuple(v * 1.30344 for v in (0.467, 1.140, 1.389, 2.800, 1.134, 0.929, 18.400)),   # Table I x lambda0(230 GHz)
}


def leech_profile(geom="aa2011"):
    R0, R1, R2, R3, L1, L2, L3 = LEECH_GEOM[geom]
    pts = [(0.0, R0), (L1, R1), (L1 + L2, R2), (L1 + L2 + L3, R3)]
    return [(0, R0 * 1e-3)] + [(0.5e-3 + z * 1e-3, r * 1e-3) for z, r in pts]


def leech(freqs=None, workers=1, geom="aa2011"):
    t = time.time()
    freqs = freqs or [f * 1e9 for f in LEECH_F]
    pts = sweep(leech_profile(geom), freqs, workers)
    lut = dict(zip(LEECH_F, LEECH_XP))
    ref = [lut.get(min(LEECH_F, key=lambda x: abs(x - p["f_GHz"])), None) if min(abs(x - p["f_GHz"]) for x in LEECH_F) < 0.05
           else None for p in pts]
    model = [p["xp_db"] for p in pts]
    out = dict(name="Leech et al. 2011 A&A 532 A61 multi-flare horn; MM XP curve of Kittara et al. 2008 ISSTT Fig. 4",
               geometry=dict(key=geom, R_L_mm=[round(v, 4) for v in LEECH_GEOM[geom]]),
               xp_definition="peak Ludwig-3 45-deg XP over 0..90 deg re co-pol peak",
               published=dict(f_GHz=LEECH_F, xp_db=LEECH_XP, min="-35.0 dB at 230 GHz (Fig. 4); Fig. 3 230 GHz panel -38.5 dB",
                              readoff="+-0.3 dB (+-0.5 dB on grid lines)"),
               model=dict(points=pts),
               table=[dict(f_GHz=p["f_GHz"], model_db=p["xp_db"], published_db=q, diff_db=_r(p["xp_db"] - q) if q is not None else None)
                      for p, q in zip(pts, ref)],
               assumptions=["section lengths axial", "0.5 mm R0 input guide, TE11, PEC, thin wall, matched mouth"],
               limits=["Kittara 2008 R0 = 0.609 mm vs A&A 0.62 mm (run both geometries)",
                       "published curve is itself MM (Kittara code), so this is a cross-MM check"])
    if sum(q is not None for q in ref) >= 3:
        fs = np.array([p["f_GHz"] for p in pts])
        xs = np.array(model)
        fmin = _min_parabola(fs, xs)
        d = dict(compare(model, ref), model_min_f_GHz=_r(fmin, 2), model_min_db=_r(xs.min()))
        out["differences"] = d
        ok_loc = abs(fmin - 230) <= 5
        out["verdict"] = ("agree" if ok_loc and d["rms_db"] <= 1.5 else "partial" if ok_loc or d["rms_db"] <= 3 else "disagree") + \
            ": minimum %.1f GHz / %.1f dB (published 230 / -35.0); rms %.2f dB, max |diff| %.1f dB, corr %.3f" % (
                fmin, xs.min(), d["rms_db"], d["max_abs_db"], d["corr"])
    out["elapsed_s"] = _r(time.time() - t, 1)
    return out


# ------------------------------------------------------------------------------------------------ 3 Mhaske 2022 BHARAT
BH_TH = [0, 4, 8, 10, 12, 16, 20, 24, 28, 30, 32, 34, 36, 38, 40, 44, 48, 52, 60, 64, 70, 80, 90]
BH_E = [0, -0.6, -2.6, -4.1, -5.9, -10.1, -14.1, -17.5, -22.7, -27.2, -34.3, -36.0, -30.7, -28.2, -27.4, -28.8, -34.1, -59.6,
        -33.8, -33.3, -35.0, -40.0, -45.2]
BH_H = [0, -0.6, -2.4, -3.8, -5.5, -10.1, -15.9, -20.3, -22.0, -23.1, -24.8, -27.1, -30.0, -33.6, -36.5, -36.4, -35.6, -37.7,
        -46.4, -50.1, -47.6, -48.7, -52.1]
BH_REF = dict(hpbw_E=17.1, hpbw_H=17.7, bw10_E=31.8, bw10_H=31.8, null_E_deg=34.0, null_E_db=-36.0, sl1_E_deg=40.0, sl1_E_db=-27.4,
              gain_dbi=20.6, fwhm_text=16.5, meas_hpbw_E=15.9, meas_bw10_E=31.8)


def bharat_profile():
    return [(0.0, 76.2e-3), (0.200, 76.2e-3), (0.348, 110e-3), (0.348, 136e-3), (1.848, 442e-3)]


def _first_null_lobe(d):
    i = 1
    while i < len(d) - 1 and not (d[i] < d[i - 1] and d[i] <= d[i + 1]):
        i += 1
    j = i + 1
    while j < len(d) - 1 and not (d[j] > d[j - 1] and d[j] >= d[j + 1]):
        j += 1
    return float(TH[i]), float(d[i]), float(TH[j]), float(d[j])


def bharat(n_evan=8, dz_lam=40):
    t = time.time()
    f = 1420.4e6
    r = solve(bharat_profile(), f, n_evan, dz_lam)
    dE = 20 * np.log10(np.abs(r.E) / abs(r.E[0]))
    dH = 20 * np.log10(np.abs(r.H) / abs(r.H[0]))
    nE, nEd, sE, sEd = _first_null_lobe(dE)
    m = dict(hpbw_E=r.width_deg(r.E, -3), hpbw_H=r.width_deg(r.H, -3), bw10_E=r.width_deg(r.E, -10), bw10_H=r.width_deg(r.H, -10),
             null_E_deg=nE, null_E_db=nEd, sl1_E_deg=sE, sl1_E_db=sEd, gain_dbi=r.gain_dbi(),
             directivity_ap_dbi=r.directivity_ap_dbi(), xp_peak_db=r.xpol_peak_db(), s11_db=20 * math.log10(abs(r.s11)),
             tm11_te11=abs(r.tm11_te11()), tm11_te11_phase_deg=math.degrees(np.angle(r.tm11_te11())))
    m = {k: _r(v) for k, v in m.items()}
    diff = {k: _r(m[k] - BH_REF[k]) for k in ("hpbw_E", "hpbw_H", "bw10_E", "bw10_H", "null_E_deg", "null_E_db", "sl1_E_deg",
                                               "sl1_E_db", "gain_dbi")}
    iE = [int(np.argmin(np.abs(TH - a))) for a in BH_TH]
    pE, pH = dE[iE], dH[iE]
    rows = [dict(th=a, E_model=_r(e), E_feko=b, H_model=_r(h), H_feko=c) for a, e, b, h, c in zip(BH_TH, pE, BH_E, pH, BH_H)]
    main = [k for k, a in enumerate(BH_TH) if a <= 30]                      # main beam
    near = [k for k, a in enumerate(BH_TH) if a <= 48]                      # to the first E-plane lobe
    rms = lambda idx: _r(np.sqrt(np.mean(np.concatenate([(pE[idx] - np.array(BH_E)[idx]) ** 2, (pH[idx] - np.array(BH_H)[idx]) ** 2]))))
    diff.update(pattern_rms_db_0_30deg=rms(main), pattern_rms_db_0_48deg=rms(near))
    w_ok = all(abs(diff[k]) <= 1.0 for k in ("hpbw_E", "hpbw_H", "bw10_E", "bw10_H"))
    sl_ok = abs(diff["sl1_E_db"]) <= 2.0 and abs(diff["sl1_E_deg"]) <= 2.0
    g_ok = abs(diff["gain_dbi"]) <= 0.5
    verdict = ("agree" if w_ok and sl_ok and g_ok else "partial" if sum((w_ok, sl_ok, g_ok)) >= 2 else "disagree") + \
        ": widths E/H -3 dB %.1f/%.1f (FEKO 17.1/17.7), -10 dB %.1f/%.1f (31.8/31.8); E SL %.1f dB at %.1f deg (-27.4 at 40); gain %.2f (20.6)" % (
            m["hpbw_E"], m["hpbw_H"], m["bw10_E"], m["bw10_H"], m["sl1_E_db"], m["sl1_E_deg"], m["gain_dbi"])
    return dict(name="Mhaske et al. 2022 (arXiv:2208.06070) BHARAT taper+step horn, 1420.4 MHz, FEKO",
                published=BH_REF, model=m, differences=diff, verdict=verdict, pattern_table=rows,
                assumptions=["200 mm r = 76.2 mm guide, pure TE11 port (FEKO has the coax probe and backshort)",
                             "taper 148 mm to r = 110, step to 136, cone 1500 mm (axial) to r = 442", "PEC, thin wall, no flange",
                             "gain = aperture-power directivity less input mismatch (matched mouth)"],
                limits=["FEKO includes probe excitation and outside-wall/rim currents (back lobe, far lobes beyond ~50 deg)",
                        "FEKO solver settings unstated; digitised vector curves are exact to < 0.1 dB"],
                elapsed_s=_r(time.time() - t, 1))


# ------------------------------------------------------------------------------------------------ 4 Kittara 2007
KIT_A = {680: -22.2, 700: -25.6, 720: -26.5}
KIT_B = {660: -28.9, 720: -31.6, 760: -31.4}
KIT_RL_A = {660: -25.8, 680: -25.8, 700: -26.5, 720: -27.0, 740: -28.4, 760: -28.7}
KIT_RL_B = {660: -31.9, 680: -29.8, 700: -29.6, 720: -30.4, 740: -32.3, 760: -35.9}


def kittara_profile(horn):
    if horn == "A":
        return [(0.0, 0.2058e-3), (0.5e-3, 0.2058e-3), (0.5e-3, 0.2693e-3), (0.5e-3 + 4.564e-3, 1.500e-3)]
    return [(0.0, 0.1752e-3), (0.5e-3, 0.1752e-3), (0.5e-3 + 0.7163e-3, 0.6145e-3), (0.5e-3 + 11.972e-3, 1.500e-3)]


def kittara2007(freqs_a=None, freqs_b=None, workers=1):
    t = time.time()
    freqs_a = [f * 1e9 for f in (640, 660, 670, 680, 690, 700, 720, 740, 760)] if freqs_a is None else freqs_a
    freqs_b = [f * 1e9 for f in (660, 700, 720, 760)] if freqs_b is None else freqs_b
    out = dict(name="Kittara et al. 2007 IJIMW 28:1103 GA Potter horns at 700 GHz (MM; values read off figures +-0.7 dB)",
               xp_definition="peak Ludwig-3 45-deg XP over 0..90 deg re co-pol peak", horns={},
               assumptions=["0.5 mm input guide, TE11, PEC, thin wall, matched mouth", "lengths axial (checked: horn A angle 15.09 deg)"],
               limits=["published XP read off pattern figures (+-0.7 dB); published solver is MM (cross-MM check)",
                       "published RL presumably includes the mouth; this model's S11 is throat-only"])
    verdicts = []
    for horn, freqs, ref, rl in (("A", freqs_a, KIT_A, KIT_RL_A), ("B", freqs_b, KIT_B, KIT_RL_B)):
        if not freqs:
            continue
        pts = sweep(kittara_profile(horn), freqs, workers)
        tab = [dict(f_GHz=p["f_GHz"], xp_model_db=p["xp_db"], xp_theta_deg=p["xp_theta_deg"], xp_published_db=ref.get(round(p["f_GHz"])),
                    xp_diff_db=_r(p["xp_db"] - ref[round(p["f_GHz"])]) if round(p["f_GHz"]) in ref else None,
                    s11_model_db=p["s11_db"], rl_published_db=rl.get(round(p["f_GHz"])), tm11_te11=p["tm11_te11"]) for p in pts]
        d = [r["xp_diff_db"] for r in tab if r["xp_diff_db"] is not None]
        h = dict(table=tab)
        if d:
            h["differences"] = dict(mean_db=_r(np.mean(d)), max_abs_db=_r(np.max(np.abs(d))))
            v = "agree" if max(map(abs, d)) <= 1.5 else "partial" if max(map(abs, d)) <= 3 else "disagree"
            h["verdict"] = "%s: XP diffs %s dB" % (v, ", ".join("%+.1f" % x for x in d))
            verdicts.append("horn %s %s" % (horn, h["verdict"]))
        out["horns"][horn] = h
    out["verdict"] = "; ".join(verdicts)
    out["elapsed_s"] = _r(time.time() - t, 1)
    return out


# ------------------------------------------------------------------------------------------------ convergence
def convergence(workers=1):
    t = time.time()
    cases = [("withington 8.5 GHz", withington_profile(), 8.5e9), ("leech 230 GHz", leech_profile(), 230e9),
             ("kittara A 680 GHz", kittara_profile("A"), 680e9)]
    settings = [(8, 40), (12, 40), (8, 80)]
    jobs = [(p, f, ne, dl) for _, p, f in cases for ne, dl in settings]
    if workers > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=min(workers, len(jobs))) as ex:
            res = list(ex.map(xp_point, jobs))
    else:
        res = [xp_point(j) for j in jobs]
    out = {}
    for k, (name, _, _) in enumerate(cases):
        rows = res[3 * k:3 * k + 3]
        out[name] = {"n_evan=%d, dz=lam/%d" % s: dict(xp_db=r["xp_db"], tm11_te11=r["tm11_te11"], s11_db=r["s11_db"], elapsed_s=r["elapsed_s"])
                     for s, r in zip(settings, rows)}
        out[name]["max_xp_change_db"] = _r(max(abs(r["xp_db"] - rows[0]["xp_db"]) for r in rows))
    out["elapsed_s"] = _r(time.time() - t, 1)
    return out


# ------------------------------------------------------------------------------------------------ plots / main
def plots(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(FIG, exist_ok=True)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    w = res["withington"]
    ax[0].plot([p["f_GHz"] for p in w["model"]["points"]], [p["xp_db"] for p in w["model"]["points"]], "-", label="horn_mm")
    ax[0].plot(list(WITH_REF), list(WITH_REF.values()), "o", label="measured (Withington 1983)")
    ax[0].axvline(8.235, ls=":", c="gray", label="TM11 cutoff at step")
    ax[0].set(xlabel="f (GHz)", ylabel="peak 45-deg XP (dB)", title="JPL Potter step horn")
    for key, lab in (("leech", "horn_mm, A&A 2011 geometry"), ("leech_kittara2008_geom", "horn_mm, Kittara 2008 geometry")):
        if key in res:
            ax[1].plot([p["f_GHz"] for p in res[key]["model"]["points"]], [p["xp_db"] for p in res[key]["model"]["points"]], "-", label=lab)
    ax[1].plot(LEECH_F, LEECH_XP, "o", ms=4, label="Kittara 2008 MM (Fig. 4)")
    ax[1].set(xlabel="f (GHz)", ylabel="peak 45-deg XP (dB)", title="Leech multi-flare horn")
    for a in ax:
        a.grid(alpha=.3)
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "xp_vs_frequency.png"), dpi=110)
    fig, ax = plt.subplots(figsize=(6, 4))
    b = res["bharat"]["pattern_table"]
    ax.plot(BH_TH, BH_E, "o", c="C0", ms=4, label="FEKO E")
    ax.plot(BH_TH, BH_H, "s", c="C1", ms=4, label="FEKO H")
    ax.plot(BH_TH, [r["E_model"] for r in b], "-", c="C0", label="horn_mm E")
    ax.plot(BH_TH, [r["H_model"] for r in b], "-", c="C1", label="horn_mm H")
    ax.set(xlabel="theta (deg)", ylabel="dB", ylim=(-60, 2), title="BHARAT 1420 MHz")
    ax.grid(alpha=.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "bharat_patterns.png"), dpi=110)


def main(workers=10):
    t = time.time()
    res = dict(withington=withington(workers=workers), leech=leech(workers=workers),
               leech_kittara2008_geom=leech(workers=workers, geom="kittara2008"), bharat=bharat(),
               kittara2007=kittara2007(workers=workers), convergence=convergence(workers=workers))
    res["verdicts"] = {k: v["verdict"] for k, v in res.items() if isinstance(v, dict) and "verdict" in v}
    res["elapsed_s"] = _r(time.time() - t, 1)
    json.dump(res, open(OUT_JSON, "w"), indent=1)
    plots(res)
    print(json.dumps(res["verdicts"], indent=1))
    print(json.dumps(res["convergence"], indent=1))


if __name__ == "__main__":
    main(int(sys.argv[1]) if sys.argv[1:] else 10)
