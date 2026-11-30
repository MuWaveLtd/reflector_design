"""Tracking architecture study for the Phase 3 link (35 m offset Cassegrain, designs/compare35_newphysics/
offset_cassegrain, re-tuned sub settings): pointing error per axis against the 0.0025 deg (1 sigma) allocation of
report/TOLERANCES.md sec. 5, and the requirements that follow. Report: report/TRACKING.md.

  1 geometry   per altitude and speed: range, LOS rate, az-el and X-Y axis rates/accelerations, orbit bank angle
  2 servo      time-domain type-2 mount loop on the orbit (rate/acceleration limits, rate feed-forward) for both mounts
  3 wind       gust torque PSD into the mount servo and the structure; a time-domain realisation as a cross-check
  4 fine steer GO (the design's model): sub tilts about pivots on and off the foci; the spot shift and the coverage
               with the rectenna re-centred on the moved spot (= steering without defocusing), per altitude
  5 sensors    rectenna panel powers as a beam-position sensor (Cramer-Rao bound on x from the 12 panel powers, y by a
               dither = conscan by sub nutation); pilot-beacon monopulse link budget
  6 budgets    open loop (program track on telemetry), beacon tracker, hybrid (mount + sub fine loop on the rectenna)
  7 requirements: fine-loop bandwidth vs latency, mount bandwidth, beacon EIRP, sensor accuracy

    python -m validation.tracking_study [--no-go] [--keep-steer: reuse the saved fine-steer scan]  -> validation/tracking_study.json, report/figures/tracking/*.png
"""
import json, math, os, sys, time
import numpy as np
from reflector_design.beamdesign import tracking as tk

DEG = math.pi / 180
ALLOC = 0.0025 * DEG                                     # per axis, 1 sigma (TOLERANCES.md sec. 5)
ALT_KFT = (55, 60, 65, 70, 75)
SPEEDS = (15.0, 25.0, 40.0, 60.0)
RADIUS = 2000.0                                          # orbit radius = the 2 km ground offset, centred on the site
SITE = 1300.0
F = np.logspace(-4, 2.5, 6000)
OUT = "validation/tracking_study.json"
FIG = "report/figures/tracking"

# Assumptions (stated in the report). Mount: J about each axis, a 35 m container-deployed dish, ~80 t moving mass at
# ~10 m radius of gyration; first locked-rotor mode f_lr. Beam compliance K_struct: dish + sub support deflection per
# N m of wind moment; the default makes the 10 m/s mean moment (0.54 MN m) deflect the beam 0.01 deg.
J = 8e6
F_LR = 2.0
K_STRUCT = tk.wind_torque(10.0) / (0.01 * DEG)
F_STRUCT = 2.0
TURB = 0.15                                              # gust intensity sigma_u / U at dish height
AIRCRAFT = dict(sigma_m=5.0, tau_s=10.0)                 # lateral path deviation (turbulence, autopilot), assumed
RTK = dict(sigma_m=0.1, tau_s=30.0)                      # rectenna position knowledge: RTK/PPP + INS + lever arm
OPEN_BIAS_DEG = {"pointing model residual (gravity, axes, encoders, foundation)": 0.003,
                 "thermal drift between calibrations": 0.002,
                 "mean-wind deflection, 70 % modelled (10 m/s)": 0.003,
                 "refraction residual": 0.0002}
SENSOR = dict(rate_hz=100.0, eps=0.002, eps_cal=0.01, latency_s=0.03)   # rectenna panel power telemetry
FOREAFT_M = (2.0, 5.0, 8.0)                              # fore/aft detector offsets from the wing (chord direction)
FOREAFT_USE_M = 5.0
CONSCAN = dict(dither_m=0.5, nutation_hz=10.0)          # y: sub nutation, demodulated once per cycle
MOUNT = dict(wn_hz=0.5, wr_hz=2.0)                       # type-2 position loop and rate loop (needs f_lr >= ~2 Hz)
FINE_ACT_HZ = 5.0                                        # sub tip-tilt small-signal bandwidth
BEACON = dict(f_hz=8.0e9, D_rx=1.2, T_sys=300.0, loss_db=3.0, eirp_dbw=-10.0, latency_s=0.005, boresight_deg=0.003,
              calibrated_boresight_deg=0.0005)


def geometry():
    rows = []
    for kft in ALT_KFT:
        for v in SPEEDS:
            dt = 0.05
            t = np.arange(0, 2 * math.pi * RADIUS / v, dt)
            u, R = tk.look(tk.orbit(t, kft * 304.8, v, RADIUS, SITE))
            az, el = tk.axis_angles(u, "azel")
            X, Y = tk.axis_angles(u, "xy")
            r_az, a_az = tk.derivs(az, dt)
            r_x, a_x = tk.derivs(X, dt)
            r_y, a_y = tk.derivs(Y, dt)
            c = slice(5, -5)
            rows.append(dict(alt_kft=kft, v_m_s=v, range_m=round(float(R[0]), 0), el_deg=round(float(np.degrees(el[0])), 2),
                             los_rate_deg_s=round(math.degrees(v / R[0]), 4), bank_deg=round(tk.bank_deg(v, RADIUS), 1),
                             azel_az_rate_deg_s=round(float(np.degrees(np.abs(r_az[c]).max())), 3),
                             xy_rate_deg_s=round(float(np.degrees(max(np.abs(r_x[c]).max(), np.abs(r_y[c]).max()))), 3),
                             xy_acc_deg_s2=round(float(np.degrees(max(np.abs(a_x[c]).max(), np.abs(a_y[c]).max()))), 5)))
    return rows


def servo_orbit(kft=55, v=60.0, mount="azel", wn=2 * math.pi * 0.3, wr=2 * math.pi * F_LR, ff=True, rate_max=3 * DEG, acc_max=1 * DEG,
                seed=0, dt=0.01, T=240.0):
    """Mount following the orbit + aircraft path deviations, rate feed-forward from telemetry (RTK error added).
    Returns the sky-projected error (rad) rms per axis after the start-up transient."""
    rng = np.random.default_rng(seed)
    t = np.arange(0, T, dt)
    p = tk.orbit(t, kft * 304.8, v, RADIUS, SITE)
    n = len(t)
    ph = v / RADIUS * t
    radial = np.stack([np.cos(ph), np.sin(ph), 0 * t], -1)
    along = np.stack([-np.sin(ph), np.cos(ph), 0 * t], -1)
    dev = (tk.gauss_markov(rng, n, dt, AIRCRAFT["sigma_m"], AIRCRAFT["tau_s"], 2)[:, None] * radial
           + tk.gauss_markov(rng, n, dt, AIRCRAFT["sigma_m"], AIRCRAFT["tau_s"], 2)[:, None] * along)
    truth = p + dev
    known = truth + tk.gauss_markov(rng, n, dt, RTK["sigma_m"], RTK["tau_s"], 2)[:, None] * np.array([1.0, 0.0, 0.0]) \
        + tk.gauss_markov(rng, n, dt, RTK["sigma_m"], RTK["tau_s"], 2)[:, None] * np.array([0.0, 1.0, 0.0])
    a1t, a2t = tk.axis_angles(tk.look(truth)[0], mount)
    a1k, a2k = tk.axis_angles(tk.look(known)[0], mount)
    a1t, a1k = np.unwrap(a1t), np.unwrap(a1k)
    out = []
    for ref_k, ref_t in ((a1k, a1t), (a2k, a2t)):
        ffr = np.gradient(ref_k, dt) if ff else None
        th, _ = tk.simulate(ref_k, dt, wn, wr=wr, rate_ff=ffr, rate_max=rate_max, acc_max=acc_max,
                            w0=float(np.gradient(ref_k[:50], dt).mean()))   # start on track (acquisition not modelled)
        out.append(ref_t - th)
    e1, e2 = out[0] * np.cos(a2t), out[1]
    k = int(30 / dt)
    return dict(mount=mount, v=v, alt_kft=kft, ff=ff, rms_cross_deg=float(np.degrees(e1[k:].std())),
                rms_axis2_deg=float(np.degrees(e2[k:].std())), peak_deg=float(np.degrees(np.abs(np.r_[e1[k:], e2[k:]]).max())),
                peak_rate_deg_s=float(np.degrees(np.abs(np.gradient(a1k, dt)).max())))


def wind_time_check(U=10.0, wn=2 * math.pi * 0.3, seed=1, dt=0.01, T=1200.0):
    """Gust torque realisation (random-phase synthesis of the PSD) through the time-domain servo vs the PSD rms."""
    rng = np.random.default_rng(seed)
    n = int(T / dt)
    fk = np.fft.rfftfreq(n, dt)[1:]
    amp = np.sqrt(tk.wind_torque_psd(fk, U, TURB) * (fk[1] - fk[0]))
    tq = np.fft.irfft(np.r_[0, amp * np.exp(2j * np.pi * rng.uniform(size=len(fk)))], n)
    tq *= math.sqrt(float(np.sum(amp ** 2))) / tq.std()     # random-phase synthesis: variance = integral of the PSD
    _, e = tk.simulate(np.zeros(n), dt, wn, wr=10 * wn, torque=tq, J=J)
    psd = tk.rms(F, np.abs(tk.mount_torque_tf(F, wn, J, wr=10 * wn)) ** 2 * tk.wind_torque_psd(F, U, TURB))
    return dict(U=U, torque_rms_kNm=float(tq.std() / 1e3), servo_rms_deg_time=float(np.degrees(e[int(60 / dt):].std())),
                servo_rms_deg_psd=float(np.degrees(psd)))


# ---------------------------------------------------------------- GO parts
def go_setup():
    from reflector_design.validation import tolerance_study as ts
    from reflector_design.beamdesign.pypo_link import rim_points
    C = ts.setup(ts.DESIGN)
    rt = ts.retuned_settings(ts.DESIGN)
    for r in C["rows"]:
        r["sub_dx_mm"], r["sub_dz_mm"] = rt[round(r["altitude_m"] / 0.3048 / 1e3)]
    return ts, C, rim_points(C["geo"], 72).mean(0)


def pivoted(geo, T, P, axis, deg, rot):
    """6-number T: the sub at setting T rotated by deg about an axis through the point P (each focus moves)."""
    R = rot(axis, math.radians(deg))
    T = np.asarray(T, float)
    out = []
    for Fq in (np.asarray(geo.F, float), np.asarray(geo.Fp, float)):
        out += list(np.asarray(P) + R @ (Fq + T - np.asarray(P)) - Fq)
    return tuple(out)


def best_cov(ts, C, fld, case, pop, guess, half=1.5):
    """Best coverage at the operating power over rectenna centres near guess (grid), and that centre."""
    best = (-1.0, None)
    for dx in np.linspace(-half, half, 7):
        for dy in np.linspace(-half, half, 5):
            c = ts.coverage(C, ts.vals(C, fld, case, guess[0] + dx, guess[1] + dy), pop)
            if c > best[0]:
                best = (c, (guess[0] + dx, guess[1] + dy))
    return best


def fine_steer(ts, C, centre, tilts=(0.02, 0.05, 0.1, 0.2, 0.3)):
    from reflector_design.beamdesign import em
    geo = C["geo"]
    F_, Fp = np.asarray(geo.F, float), np.asarray(geo.Fp, float)
    pivots = {"sub centre": centre, "main focus F": F_, "feed focus F'": Fp}
    rows = []
    for case, r in zip(C["cases"], C["rows"]):
        T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
        fld = geo.aperture_field(T)
        v0 = ts.vals(C, fld, case)
        pop = ts.p_operating(C, v0)
        half = 1.2 * max(geo.D, em.cfg.lam * case.R / geo.D) * 0.75
        c0 = np.array(ts.spot_centroid(geo, fld, case, half))
        b0 = best_cov(ts, C, fld, case, pop, (0.0, 0.0))
        row = dict(alt_kft=round(r["altitude_m"] / 304.8), range_m=round(case.R), coverage_aimed=round(ts.coverage(C, v0, pop), 4),
                   coverage_best_centre=round(b0[0], 4), best_centre_m=[round(x, 2) for x in b0[1]], steer=[])
        for pname, P in pivots.items():
            for axis, lab in (((0, 1, 0), "tilt about y (steers x, span)"), ((1, 0, 0), "tilt about x (steers y, chord)")):
                for deg in tilts:
                    fq = geo.aperture_field(pivoted(geo, T, P, axis, deg, ts.rot))
                    d = np.array(ts.spot_centroid(geo, fq, case, half)) - c0
                    b = best_cov(ts, C, fq, case, pop, (b0[1][0] + d[0], b0[1][1] + d[1]))
                    row["steer"].append(dict(pivot=pname, motion=lab, tilt_deg=deg, shift_m=[round(float(x), 2) for x in d],
                                             beam_deg=round(math.degrees(float(np.hypot(*d)) / case.R), 4),
                                             coverage_recentred=round(b[0], 4), loss_pts=round(100 * (b0[0] - b[0]), 2)))
        rows.append(row)
        print("fine steer %d kft done" % row["alt_kft"], flush=True)
    return rows


def rectenna_sensor(ts, C, a_dither=(0.1, 0.25, 0.5, 1.0)):
    """Beam position from the 12 panel powers. x: Cramer-Rao bound with an unknown common level, relative noise
    eps per panel and sample. y: chord gradient is ~0 at the centre, so dither +-a (sub nutation) and use the
    normalised total-power difference; slope per m and the coverage cost of the dither."""
    geo, rect = C["geo"], C["rect"]
    out = []
    for case, r in zip(C["cases"], C["rows"]):
        T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
        fld = geo.aperture_field(T)
        v0 = ts.vals(C, fld, case)
        pop = ts.p_operating(C, v0)

        def panels(cx, cy):
            v = ts.vals(C, fld, case, cx, cy)
            return np.array([v[ix].mean() * p["area_m2"] for ix, p in zip(rect.panel_cells, rect.panels)])
        h = 0.25
        d = (np.log(panels(h, 0)) - np.log(panels(-h, 0))) / (2 * h)       # d ln P_k / dx
        dc = d - d.mean()                                                   # the unknown level removes the mean
        sx = SENSOR["eps"] / math.sqrt(float(dc @ dc))                      # m, per sample
        bias_x = SENSOR["eps_cal"] / math.sqrt(float(dc @ dc))              # m, panel-gain mismatch (worst-case sum)
        dy = []
        for a in a_dither:
            def D(y0):
                Pp, Pm = panels(0, y0 + a).sum(), panels(0, y0 - a).sum()
                return (Pp - Pm) / (Pp + Pm)
            slope = (D(0.2) - D(-0.2)) / 0.4                               # per m of y error
            covs = [ts.coverage(C, ts.vals(C, fld, case, 0, s * a), pop) for s in (1, -1)]
            dy.append(dict(dither_m=a, slope_per_m=round(slope, 5), sigma_y_m_per_sample=round(SENSOR["eps"] * math.sqrt(2) / 2 / abs(slope), 3),
                           coverage_at_peak_dither=[round(c, 4) for c in covs]))
        # y without a dither: two small power detectors fore and aft (nose / tail) at chord offsets +-L: the beam's
        # chord-wise gradient is ~0 on the wing but not L metres off it (amplitude comparison, like monopulse)
        from reflector_design.beamdesign.nearfield import fresnel_map
        fa = []
        for L in FOREAFT_M:
            def lnr(y0):
                m = np.asarray(fresnel_map(*fld, case.R, [geo.H], [y0 - L, y0 + L]))[0]
                return math.log(m[1] / m[0])
            sl = (lnr(0.1) - lnr(-0.1)) / 0.2                                # d ln(S+/S-) / dy, per m
            fa.append(dict(L_m=L, slope_per_m=round(sl, 5), sigma_y_m_per_sample=round(SENSOR["eps"] * math.sqrt(2) / abs(sl), 4),
                           cal_bias_y_m=round(SENSOR["eps_cal"] / abs(sl), 3)))     # a 1 % gain mismatch between the two
        out.append(dict(alt_kft=round(r["altitude_m"] / 304.8), range_m=round(case.R), coverage_aimed=round(ts.coverage(C, v0, pop), 4),
                        y_fore_aft=fa,
                        dlnP_dx_per_m=[round(float(x), 4) for x in d], sigma_x_m_per_sample=round(sx, 4),
                        sigma_x_deg_per_sample=round(math.degrees(sx / case.R), 6), cal_bias_x_m=round(bias_x, 3),
                        y_dither=dy))
        print("rectenna sensor %d kft done" % out[-1]["alt_kft"], flush=True)
    return out


# ---------------------------------------------------------------- budgets
def beacon_link(eirp_dbw, R):
    G = tk.dish_gain_dbi(BEACON["D_rx"], BEACON["f_hz"])
    cn0 = tk.cn0_dbhz(eirp_dbw, R, BEACON["f_hz"], G, BEACON["T_sys"], BEACON["loss_db"])
    th3 = tk.beamwidth(BEACON["D_rx"], BEACON["f_hz"])
    return cn0, th3, tk.monopulse_noise_psd(th3, cn0)


def mount_psds(R, U, wn, wr, sigma_m=None):
    p = tk.wind_psds(F, U, TURB, J, wn, K_STRUCT, F_STRUCT, wr)
    p["telemetry (RTK/INS)"] = tk.gm_psd(F, (RTK["sigma_m"] if sigma_m is None else sigma_m) / R, RTK["tau_s"], 2)
    p["aircraft motion, servo lag"] = np.abs(tk.mount_sensitivity(F, wn, wr=wr)) ** 2 * tk.gm_psd(F, AIRCRAFT["sigma_m"] / R, AIRCRAFT["tau_s"], 2)
    return p


def fine_wn(delay):
    """Fine-loop wn: the largest with 45 deg phase margin for this latency and the sub actuator, capped at 1 Hz."""
    return min(tk.max_wn_for_delay(delay, 45.0, wr=2 * np.pi * FINE_ACT_HZ), 2 * np.pi * 1.0)


def budgets(R, U, x_sigma_m, y_sigma_m, x_bias_m=0.0, yfa_sigma_m=None, yfa_bias_m=0.0):
    """Per-axis error budgets (deg) of each architecture at range R and mean wind U."""
    wn, wr = 2 * np.pi * MOUNT["wn_hz"], 2 * np.pi * MOUNT["wr_hz"]
    bias = {k: v * DEG * (U / 10.0) ** 2 if "wind" in k else v * DEG for k, v in OPEN_BIAS_DEG.items()}
    mp = mount_psds(R, U, wn, wr)
    act = 2 * np.pi * FINE_ACT_HZ
    unseen = ("wind gust, structure", "mean-wind deflection, 70 % modelled (10 m/s)")
    cn0, th3, Nb = beacon_link(BEACON["eirp_dbw"], R)
    fb = dict(wn=fine_wn(BEACON["latency_s"]), delay=BEACON["latency_s"], wr=act)
    fr = dict(wn=fine_wn(SENSOR["latency_s"]), delay=SENSOR["latency_s"], wr=act)
    dc = SENSOR["latency_s"] + 0.5 / CONSCAN["nutation_hz"]
    fc = dict(wn=min(fine_wn(dc), 2 * np.pi * CONSCAN["nutation_hz"] / 10), delay=dc, wr=act)
    res = {"open loop: program track on RTK/INS telemetry": tk.budget(F, mp, bias)}
    res["beacon monopulse, separate tracking antenna"] = tk.budget(
        F, mp, bias, fine=fb, sensor_psd=Nb, sensor_bias=BEACON["boresight_deg"] * DEG, unseen=unseen)
    res["beacon monopulse, boresight calibrated by rectenna conscan"] = tk.budget(
        F, mp, bias, fine=fb, sensor_psd=Nb, sensor_bias=BEACON["calibrated_boresight_deg"] * DEG, unseen=unseen[:1])
    res["x (span): sub fine loop on rectenna panel imbalance"] = tk.budget(
        F, mp, bias, fine=fr, sensor_psd=tk.white_psd(x_sigma_m / R, SENSOR["rate_hz"]), sensor_bias=x_bias_m / R)
    if yfa_sigma_m is not None:
        res["y (chord): fore/aft power detectors +-%g m" % FOREAFT_USE_M] = tk.budget(
            F, mp, bias, fine=fr, sensor_psd=tk.white_psd(yfa_sigma_m / R, SENSOR["rate_hz"]), sensor_bias=yfa_bias_m / R)
    yb = tk.budget(F, mp, bias, fine=fc, sensor_psd=tk.white_psd(y_sigma_m / R, CONSCAN["nutation_hz"]))
    yb["dither (beam nutation)"] = CONSCAN["dither_m"] / math.sqrt(2) / R
    res["y (chord): conscan by sub nutation, rectenna power"] = yb
    loops = {"beacon": fb, "rectenna x": fr, "conscan y": fc}
    return dict(loops_wn_hz={k: round(v["wn"] / 2 / np.pi, 3) for k, v in loops.items()},
                arch={k: dict(parts_deg={a: round(math.degrees(b), 5) for a, b in v.items()}, total_deg=round(math.degrees(tk.total(v)), 5))
                      for k, v in res.items()})


def requirements():
    lat = [0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.1, 0.2]
    out = dict(max_fine_wn_hz_vs_latency=[dict(latency_ms=1e3 * d, **{"actuator %s" % (("%g Hz" % a) if a else "ideal"):
                                                                     round(tk.max_wn_for_delay(d, 45.0, wr=2 * np.pi * a if a else None) / 2 / np.pi, 3)
                                                                     for a in (5.0, 10.0, None)}) for d in lat])
    # mount loop: phase margin and gust error (rigid body, encoder) vs wn and rate-loop bandwidth
    out["mount_trade"] = [dict(wn_hz=w, wr_hz=r, pm_deg=round(tk.phase_margin_deg(2 * np.pi * w, wr=2 * np.pi * r), 1),
                               **{"gust_servo_deg_%g" % U: round(math.degrees(tk.rms(F, tk.wind_psds(F, U, TURB, J, 2 * np.pi * w, K_STRUCT, F_STRUCT, 2 * np.pi * r)["wind gust, servo"])), 5)
                                  for U in (5.0, 10.0, 15.0)})
                          for w in (0.1, 0.2, 0.3, 0.5, 0.7) for r in (1.0, 2.0, 3.0)]
    # fine-loop wn needed so that the gust residual (servo + structure) stays <= 0.4 of the allocation, 30 ms latency
    need = []
    for U in (5.0, 10.0, 15.0, 20.0):
        mp = tk.wind_psds(F, U, TURB, J, 2 * np.pi * MOUNT["wn_hz"], K_STRUCT, F_STRUCT, 2 * np.pi * MOUNT["wr_hz"])
        row = dict(wind_m_s=U, open_loop_gust_deg=round(math.degrees(tk.total({k: tk.rms(F, v) for k, v in mp.items()})), 5), fine_wn_hz=None)
        for fh in (0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 1.0):
            r = tk.budget(F, mp, fine=dict(wn=2 * np.pi * fh, delay=SENSOR["latency_s"], wr=2 * np.pi * FINE_ACT_HZ))
            if tk.phase_margin_deg(2 * np.pi * fh, wr=2 * np.pi * FINE_ACT_HZ, delay=SENSOR["latency_s"]) < 40:
                break
            if tk.total(r) <= 0.4 * ALLOC:
                row.update(fine_wn_hz=fh, gust_residual_deg=round(math.degrees(tk.total(r)), 5))
                break
        need.append(row)
    out["fine_wn_for_gusts"] = need
    # open loop alone: the beam-compliance stiffness needed (structure term) at 10 m/s
    ks = []
    for Kmul in (1, 2, 5, 10, 20, 50):
        mp = tk.wind_psds(F, 10.0, TURB, J, 2 * np.pi * MOUNT["wn_hz"], K_STRUCT * Kmul, F_STRUCT * math.sqrt(Kmul), 2 * np.pi * MOUNT["wr_hz"])
        ks.append(dict(K_Nm_per_rad=float("%.3g" % (K_STRUCT * Kmul)), mean_deflection_10ms_deg=round(0.01 / Kmul, 5),
                       gust_rms_deg={k: round(math.degrees(tk.rms(F, v)), 5) for k, v in mp.items()}))
    out["open_loop_stiffness"] = ks
    # beacon EIRP for a thermal angle noise <= 0.1 allocation in a 2 Hz loop (Bn ~ 3 Hz)
    eirps = []
    for e in (-40, -30, -20, -10, 0, 10):
        cn0, th3, Nb = beacon_link(e, 21653.0)
        eirps.append(dict(eirp_dbw=e, cn0_dbhz=round(cn0, 1), theta3_deg=round(math.degrees(th3), 2),
                          sigma_deg_Bn3Hz=round(math.degrees(math.sqrt(Nb * 3.0)), 6)))
    out["beacon"] = eirps
    return out


def plots(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(FIG, exist_ok=True)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for U in (5.0, 10.0, 15.0):
        S = tk.wind_torque_psd(F, U, TURB)
        ax[0].loglog(F, S, label="%g m/s" % U)
    ax[0].set(xlabel="Hz", ylabel="gust torque PSD, (N m)$^2$/Hz", title="Wind gust torque (assumed spectrum)")
    ax[0].legend(); ax[0].grid(True, which="both", alpha=0.3)
    for fh in (0.3, 1.0, 2.0):
        S, T = tk.sensitivity(tk.loop_gain(F, 2 * np.pi * fh, wr=2 * np.pi * 5, delay=0.03))
        ax[1].loglog(F, np.abs(S), label="|S|, wn %g Hz" % fh)
    ax[1].set(xlabel="Hz", ylabel="error / disturbance", title="Fine-loop sensitivity, 30 ms latency", ylim=(1e-4, 3))
    ax[1].legend(); ax[1].grid(True, which="both", alpha=0.3)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "wind_and_loop.png"), dpi=130); plt.close(fig)
    if res.get("fine_steer"):
        fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
        for k, mot in enumerate(("tilt about y (steers x, span)", "tilt about x (steers y, chord)")):
            for row in res["fine_steer"]:
                pts = [s for s in row["steer"] if s["motion"] == mot and s["pivot"] == "sub centre"]
                ax[k].plot([s["beam_deg"] for s in pts], [s["loss_pts"] for s in pts], "o-", label="%d kft" % row["alt_kft"])
            ax[k].set(xlabel="beam steer, deg", ylabel="coverage loss after re-centring, points", title="Sub " + mot)
            ax[k].axhline(1, color="0.5", lw=0.8); ax[k].grid(True, alpha=0.3); ax[k].legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(FIG, "fine_steer.png"), dpi=130); plt.close(fig)
    fig, ax = plt.subplots(figsize=(12, 3.8))
    winds = list(res["budgets"])
    archs = list(res["budgets"][winds[0]]["55 kft"]["arch"])
    w = 0.8 / len(archs)
    for k, a in enumerate(archs):
        ax.bar(np.arange(len(winds)) + (k - len(archs) / 2 + 0.5) * w, [res["budgets"][u]["55 kft"]["arch"][a]["total_deg"] for u in winds], w, label=a)
    ax.axhline(0.0025, color="k", lw=1, ls="--", label="allocation 0.0025 deg / axis")
    ax.set(xticks=range(len(winds)), xticklabels=["wind " + u for u in winds], ylabel="1 sigma per axis, deg", yscale="log",
           title="Pointing error by tracking architecture, 55 kft (15.6 km)")
    ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1)); ax.grid(True, axis="y", which="both", alpha=0.3)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "budgets.png"), dpi=130); plt.close(fig)


def main(go=True, keep_steer=False):
    t0 = time.time()
    res = dict(allocation_deg=0.0025, assumptions=dict(J_kgm2=J, f_locked_rotor_hz=F_LR, K_struct_Nm_rad=K_STRUCT, f_struct_hz=F_STRUCT,
                                                        turbulence_intensity=TURB, aircraft=AIRCRAFT, rtk=RTK, open_bias_deg=OPEN_BIAS_DEG,
                                                        rectenna_sensor=SENSOR, conscan=CONSCAN, beacon=BEACON, mount=MOUNT, fine_actuator_hz=FINE_ACT_HZ, orbit_radius_m=RADIUS))
    res["geometry"] = geometry()
    print("geometry done", flush=True)
    res["servo_orbit"] = [servo_orbit(kft, v, m, ff=ff) for kft in (55, 75) for v in (15.0, 60.0) for m in ("azel", "xy") for ff in (True, False)]
    print("servo done (%.0f s)" % (time.time() - t0), flush=True)
    res["wind_time_check"] = [wind_time_check(U) for U in (5.0, 10.0, 15.0)]
    res["requirements"] = requirements()
    sens = {}
    if go:
        ts, C, centre = go_setup()
        res["rectenna_sensor"] = rectenna_sensor(ts, C)
        old = json.load(open(OUT, encoding="utf-8")).get("fine_steer") if keep_steer and os.path.isfile(OUT) else None
        res["fine_steer"] = old or fine_steer(ts, C, centre)
        for r in res["rectenna_sensor"]:
            sens[r["alt_kft"]] = (r["sigma_x_m_per_sample"],
                                  next(d["sigma_y_m_per_sample"] for d in r["y_dither"] if d["dither_m"] == CONSCAN["dither_m"]),
                                  r["cal_bias_x_m"], *next((d["sigma_y_m_per_sample"], d["cal_bias_y_m"]) for d in r["y_fore_aft"] if d["L_m"] == FOREAFT_USE_M))
    res["budgets"] = {"%g m/s" % U: {"%d kft" % kft: budgets(R, U, *sens.get(kft, (0.05, 0.5, 0.0, None, 0.0)))
                                     for kft, R in ((55, 15593.0), (75, 21653.0))} for U in (5.0, 10.0, 15.0)}
    res["elapsed_s"] = round(time.time() - t0)
    json.dump(res, open(OUT, "w"), indent=1)
    plots(res)
    return res


if __name__ == "__main__":
    main("--no-go" not in sys.argv, "--keep-steer" in sys.argv)
