"""Phase 1-3 design horns under the upgraded horn physics, and mode-matching-designed dual-mode replacements.

For each design horn (conical, built to the legacy model): what the legacy model claimed, what the upgraded analytic
model and full mode matching (horn_mm) say for the SAME built horn (gain, edge taper at theta0, phase centre,
cross-pol, AR over the cone and within +-30 deg). Then a dual-mode replacement designed with full physics (TM11 level
from dual_mode_alpha, step and phasing section from mode matching), verified by mode matching.

    python -m validation.horn_phase_designs      -> validation/horn_phase_designs.json
"""
import json, math, os
import numpy as np
from reflector_design.beamdesign import horn_mm
from reflector_design.beamdesign import em, horn

HORNS = [  # label, (theta0 deg, edge taper dB, S)
    ("Phase 1: 0.7 m offset Gregorian (200 W, 20 m)", (38.0, 14.0, 0.12)),
    ("Phase 2: 5 m offset Gregorian (160 m)", (38.0, 24.0, 0.12)),
    ("Phase 3: Cassegrain (Kildal)", (22.0, 18.0, 0.12)),
    ("Phase 3: offset Cassegrain", (22.0, 16.0, 0.12)),
    ("Phase 3: offset single", (22.0, 20.0, 0.12)),
    ("Phase 3: 35 m offset Gregorian, refocused", (32.0, 20.0, 0.12)),
]
OUT = os.path.join("validation", "horn_phase_designs.json")


def evaluate(fp, theta0):
    m = horn._pattern_metrics(fp, cone=theta0)
    co = np.abs(np.asarray(fp.co))
    i = int(round(theta0 / fp.dth))
    m.update(taper_at_theta0_db=round(float(20 * np.log10(co[i] / co[0])), 2), phase_centre_lam=round(fp.pc / em.cfg.lam, 3))
    return m


def one(label, args):
    theta0, taper, S = args
    em.set_frequency(5.79e9)
    horn.use_physics("legacy")
    fp_leg = horn.feed(theta0, taper, S, "conical")
    hg = horn.horn_geometry(fp_leg)
    leg = evaluate(fp_leg, theta0)
    horn.use_physics("full")
    full = evaluate(horn.FeedPattern(fp_leg.a, S, theta0_deg=theta0), theta0)
    res = horn_mm.solve(horn.horn_profile(hg), em.cfg.freq, n_evan=8)
    mmv = evaluate(horn.FeedPattern.from_mm(res, theta0_deg=theta0), theta0)
    mmv.update(gain_dbic_aperture_power=round(res.gain_dbi(), 3), s11_db=round(20 * math.log10(abs(res.s11) + 1e-30), 2))
    # dual-mode replacement, full physics: alpha for least cross-pol in the cone, step/phasing by mode matching; the
    # flare phase error S is lowered (longer, gentler flare, less junction-generated TM11) until AR < 3 dB within
    # +-30 deg (co-pol above -20 dB) by mode matching; the shortest compliant horn is proposed
    tried = []
    rep = None
    for S_dm in (S, 0.08, 0.05):
        if S_dm > S:
            continue
        fp_dm = horn.feed(theta0, taper, S_dm, "dual_mode")
        hg_dm = horn.horn_geometry(fp_dm)
        chk = horn.mm_check(fp_dm, hg_dm)
        dm = hg_dm["dual_mode"]
        rep = dict(S=S_dm, alpha=round(abs(fp_dm.alpha), 4), aperture_diameter_mm=round(2e3 * fp_dm.a, 1),
                   step_radius_mm=round(1e3 * dm["step_radius"], 2), pre_step_radius_mm=round(1e3 * dm["pre_step_radius"], 2),
                   phasing_length_mm=round(1e3 * dm["phasing_length"], 2), flare_length_mm=round(1e3 * hg_dm["flare_length"], 1),
                   flare_half_angle_deg=round(hg_dm["flare_half_angle_deg"], 2), model=chk["model"], mode_matching=chk["mode_matching"],
                   s11_db=chk["s11_db"], tm11_te11_aperture=chk["tm11_te11_aperture"],
                   tm11_target_cyl=round(abs(horn.cyl_from_alpha(fp_dm.a, S_dm, fp_dm.alpha)), 4),
                   ar_ok_30deg=bool(chk["mode_matching"]["ar_max_30_above_m20db"] < 3.0))
        tried.append(dict(S=S_dm, ar_30_above_m20db=rep["mode_matching"]["ar_max_30_above_m20db"], flare_length_mm=rep["flare_length_mm"]))
        if rep["ar_ok_30deg"]:
            break
    rep["tried"] = tried
    return dict(label=label, theta0_deg=theta0, taper_db=taper, S=S,
                built_horn=dict(aperture_diameter_mm=round(2e3 * fp_leg.a, 1), flare_length_mm=round(1e3 * hg["flare_length"], 1),
                                flare_half_angle_deg=round(hg["flare_half_angle_deg"], 2)),
                legacy=leg, full=full, mode_matching=mmv,
                shift_mm_vs_legacy={k: round(mmv[k] - leg[k], 3) for k in leg if isinstance(leg[k], (int, float))},
                dual_mode_replacement=rep)


def main():
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=min(6, len(HORNS))) as ex:
        out = list(ex.map(one, *zip(*HORNS)))
    json.dump(out, open(OUT, "w"), indent=1)
    for r in out:
        l, f, m, d = r["legacy"], r["full"], r["mode_matching"], r["dual_mode_replacement"]
        print("%s %s" % (r["label"], r["built_horn"]))
        for k in ("gain_dbic", "taper_at_theta0_db", "phase_centre_lam", "xpol_peak_db", "ar_max_cone_db", "ar_max_30_above_m20db"):
            print("   %-20s legacy %8.3f | full %8.3f | mode matching %8.3f" % (k, l[k], f[k], m[k]))
        print("   dual-mode (S %.2f): alpha %.3f, D %.1f mm, flare %.0f mm, MM AR cone %.2f dB, +-30 deg (co > -20 dB) %.2f dB (ok %s), xpol %.1f dB, gain %.2f dBic, S11 %.1f dB, tried %s"
              % (d["S"], d["alpha"], d["aperture_diameter_mm"], d["flare_length_mm"], d["mode_matching"]["ar_max_cone_db"],
                 d["mode_matching"]["ar_max_30_above_m20db"], d["ar_ok_30deg"], d["mode_matching"]["xpol_peak_db"],
                 d["mode_matching"]["gain_dbic"], d["s11_db"], d["tried"]))


if __name__ == "__main__":
    main()
