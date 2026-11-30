"""Generate the two recommended designs, their HFSS build data and
near-field density profiles."""
import math, json, csv, os
import reflector_design.design.study as study
from reflector_design.design.rfmath import LAM, K, db10, FREQ
import reflector_design.design.horn as hornmod
from reflector_design.design.cassegrain import FeedPattern, horn_for_taper, density_profile
from reflector_design.design.ringfocus import RingFocus, aperture_rays_rf
from reflector_design.design.study import (THETA0, TAPER, HORN_S, F_OVER_D, sub_diameter, extra_loss_db,
                   disc_metrics, STRUT_DB, HORN_OHMIC_DB, EPS_MAIN, EPS_SUB)
from reflector_design.design.tables import diffraction_loss_db, surface_loss_db

ROOT = os.path.dirname(os.path.abspath(__file__)) + "/.."
WC150_RADIUS = 0.0381 / 2          # WC150 circular waveguide (TE11 fc 4.61 GHz, TM01 fc 6.02 GHz)
WALL = 0.003
DESIGNS = {"A_D1200": 1.2, "B_D800": 0.8, "B2_D900": 0.9}
RANGES = [5, 7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25]
RHOS = [i * 0.01 for i in range(0, 201)]


def horn_geometry(a, S, pc):
    R = a * a / (2 * LAM * S)                 # slant radius (apex to aperture rim)
    alpha = math.asin(a / R)                  # flare half-angle
    L_flare = (a - WC150_RADIUS) / math.tan(alpha)
    apex_to_ap = R * math.cos(alpha)
    return dict(aperture_diameter_mm=2e3 * a, aperture_diameter_lambda=2 * a / LAM,
                slant_radius_mm=1e3 * R, flare_half_angle_deg=math.degrees(alpha),
                throat_diameter_mm=2e3 * WC150_RADIUS, flare_axial_length_mm=1e3 * L_flare,
                apex_to_aperture_mm=1e3 * apex_to_ap, quadratic_phase_S=S,
                phase_centre_behind_aperture_mm=1e3 * pc, wall_mm=1e3 * WALL)


def main():
    a = horn_for_taper(THETA0, -TAPER, HORN_S)
    feed = FeedPattern(a, HORN_S)
    pcE = hornmod.phase_center(feed.th, feed.E, -12)
    pcH = hornmod.phase_center(feed.th, feed.H, -12)
    hg = horn_geometry(a, HORN_S, feed.pc)
    hg.update(phase_centre_E_plane_mm=1e3 * pcE, phase_centre_H_plane_mm=1e3 * pcH,
              cp_edge_taper_at_theta0_dB=-TAPER, theta0_deg=THETA0,
              cross_pol_loss_dB=-db10(feed.xol()))
    # feed pattern table
    lvl = lambda p, p0: 20 * math.log10(max(abs(p) / abs(p0), 1e-9))
    os.makedirs(ROOT + "/hfss", exist_ok=True)
    with open(ROOT + "/hfss/horn_pattern_model.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["theta_deg", "E_plane_dB", "H_plane_dB", "CP_co_dB", "CP_cross_dB"])
        for i in range(0, len(feed.th), 10):
            w.writerow([round(feed.th[i], 1), round(lvl(feed.E[i], feed.E[0]), 2), round(lvl(feed.H[i], feed.H[0]), 2),
                        round(lvl(feed.co[i], feed.co[0]), 2), round(lvl(feed.xp[i], feed.co[0]), 2)])
    # horn wall profile (r, z) relative to the aperture plane (z=0 at mouth, negative towards throat)
    with open(ROOT + "/hfss/horn_profile.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["z_mm_rel_aperture", "r_inner_mm"])
        L = hg["flare_axial_length_mm"]
        w.writerow([round(-L - 60, 3), round(1e3 * WC150_RADIUS, 3)])   # 60 mm straight WC150 section
        for i in range(21):
            z = -L + L * i / 20
            r = 1e3 * WC150_RADIUS + (1e3 * a - 1e3 * WC150_RADIUS) * i / 20
            w.writerow([round(z, 3), round(r, 3)])

    summary = {"frequency_GHz": FREQ / 1e9, "wavelength_mm": LAM * 1e3, "horn": hg, "designs": {}}
    for name, D in DESIGNS.items():
        Ds = sub_diameter(D)
        g = RingFocus(D, F_OVER_D * D, THETA0, Ds)
        gs = g.geometry_summary()
        cf = g.closed_form_check()
        z_h = g.z_feed + feed.pc
        # far-field efficiency budget
        rays, _ = aperture_rays_rf(g, feed, 0.0, nray=1500)
        s = sum(w for r, w in rays) * 2 * math.pi
        eta_ap = abs(s) ** 2 / (math.pi * (D / 2) ** 2)
        spill = 1 - feed.frac_within(THETA0) / feed.xol()
        feff = 1 / (4 * math.tan(math.radians(THETA0) / 2))
        losses = dict(cross_pol_XOL_dB=-db10(feed.xol()), sub_spillover_dB=-db10(1 - spill),
                      taper_phase_and_central_hole_dB=-db10(eta_ap) + db10(feed.xol()) + db10(1 - spill),
                      diffraction_Table8_4_dB=diffraction_loss_db(Ds / LAM, feff, TAPER),
                      struts_dB=STRUT_DB, horn_ohmic_dB=HORN_OHMIC_DB,
                      surface_main_0p5mm_dB=surface_loss_db(EPS_MAIN, LAM),
                      surface_sub_0p3mm_dB=surface_loss_db(EPS_SUB, LAM, 0.85))
        tot = sum(losses.values())
        gain = 10 * math.log10((math.pi * D / LAM) ** 2) - tot
        # focus table (1 mm resolution) and profiles
        lossf = 10 ** (-(extra_loss_db(D) + study.LINE_DB) / 10)   # per watt of SOURCE power
        dzs = [i * 0.001 for i in range(-10, 46)]
        rs = {dz: aperture_rays_rf(g, feed, dz, nray=700)[0] for dz in dzs}
        rs = {k: v for k, v in rs.items() if len(v) > 50}
        focus_rows, prof_rows = [], []
        for R in RANGES:
            best_dz, best_pk, best_prof = None, -1, None
            for dz, rays_dz in rs.items():
                pk = lossf * density_profile(rays_dz, R, [0.0])[0]
                if pk > best_pk:
                    best_dz, best_pk = dz, pk
            prof_f = [lossf * v for v in density_profile(rs[best_dz], R, RHOS)]
            prof_0 = [lossf * v for v in density_profile(rs[0.0], R, RHOS)]
            row = dict(range_m=R, dz_sub_maxpeak_mm=round(1e3 * best_dz, 1))
            for P in (100, 200):
                m = disc_metrics_local(prof_f, P)
                row.update({"peak_%dW" % P: round(P * prof_f[0], 1),
                            "r_ge25_%dW_cm" % P: round(100 * m['r25'], 1),
                            "r_inband_%dW_cm" % P: round(100 * m['r_band'], 1),
                            "backoff_power_%dW" % P: round(m['p_backoff'], 1),
                            "r_inband_backoff_%dW_cm" % P: round(100 * m['r_backoff'], 1)})
            focus_rows.append(row)
            for rho, v, v0 in zip(RHOS, prof_f, prof_0):
                prof_rows.append([R, round(rho, 3), round(100 * v, 3), round(200 * v, 3), round(100 * v0, 3), round(200 * v0, 3)])
        d = os.path.join(ROOT, "hfss", name)
        os.makedirs(d, exist_ok=True)
        with open(d + "/main_reflector_profile.csv", "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["r_mm", "z_mm"])
            for r, z in g.main_profile(120):
                w.writerow([round(1e3 * r, 4), round(1e3 * z, 4)])
        with open(d + "/subreflector_profile.csv", "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["r_mm", "z_mm"])
            for r, z in g.sub_profile(80):
                w.writerow([round(1e3 * r, 4), round(1e3 * z, 4)])
        with open(d + "/focus_table.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(focus_rows[0].keys())); w.writeheader(); w.writerows(focus_rows)
        os.makedirs(ROOT + "/results", exist_ok=True)
        with open(ROOT + "/results/density_profiles_%s.csv" % name, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["range_m", "rho_m", "S_100W_focused", "S_200W_focused", "S_100W_dz0", "S_200W_dz0"])
            w.writerows(prof_rows)
        geo = dict(D_mm=1e3 * D, f_mm=1e3 * g.f, f_over_D=F_OVER_D, Ds_mm=1e3 * Ds, ring_vertex_radius_mm=1e3 * g.rv,
                   main_depth_mm=1e3 * g.depth, psi0_deg=math.degrees(g.psi0), theta0_deg=THETA0,
                   feed_phase_centre_z_mm=1e3 * g.z_feed, horn_aperture_z_mm=1e3 * z_h,
                   horn_throat_z_mm=1e3 * (z_h - hg["flare_axial_length_mm"] / 1e3),
                   ring_focus_r_mm=1e3 * g.rv, ring_focus_z_mm=1e3 * g.f,
                   sub_vertex_z_mm=1e3 * gs["z_sub_vertex"], sub_rim_z_mm=1e3 * gs["z_sub_edge"],
                   ellipse_a_mm=1e3 * gs["a"], ellipse_c_mm=1e3 * gs["c"], ellipse_e=gs["ecc"],
                   ellipse_axis_tilt_deg=gs["axis_tilt_deg"],
                   closed_form_8_81_83=dict(Lm_mm=1e3 * cf["Lm"], phi_deg=cf["phi_deg"], c_mm=1e3 * cf["c"], a_mm=1e3 * cf["a"]),
                   clearance_horn_to_sub_mm=1e3 * (gs["z_sub_vertex"] - z_h))
        summary["designs"][name] = dict(geometry=geo, losses_dB=losses, total_loss_dB=tot,
                                        aperture_efficiency_pct=100 * 10 ** (-tot / 10),
                                        far_field_gain_dBic=gain, fraunhofer_2D2_over_lambda_m=2 * D * D / LAM,
                                        focus_table=focus_rows)
        print("\n==", name, json.dumps(geo, indent=1))
        print(" losses", {k: round(v, 3) for k, v in losses.items()}, "total %.2f dB, eff %.1f%%, gain %.2f dBic" % (tot, 100 * 10 ** (-tot / 10), gain))
        for r in focus_rows:
            print(" ", r)
    print("\nhorn", json.dumps(hg, indent=1))
    with open(ROOT + "/results/design_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1)


def disc_metrics_local(prof, P):
    import reflector_design.design.study as study
    saved = study.RHOS
    study.RHOS = RHOS
    try:
        return disc_metrics(prof, P)
    finally:
        study.RHOS = saved


if __name__ == "__main__":
    main()
