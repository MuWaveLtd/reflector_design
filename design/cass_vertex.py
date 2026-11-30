"""Classical Cassegrain with the horn mouth flush with the main-reflector vertex
(design family 'CV'). Constraint: the hyperboloid's second focus (feed focus)
is the horn phase centre, which lies pc behind the mouth, so
    z_feed = f - 2c = -pc   ->   2c = f + pc       (Milligan Sec. 8-13, Lm = f - 2c)
For a given D, f/D and feed half-angle theta0, the eccentricity follows from
Eq. (8-63) and the subreflector diameter is then fixed by c (Eq. 8-67)."""
import math, cmath, json, os
from multiprocessing import Pool
from reflector_design.design.rfmath import LAM, K, db10
from reflector_design.design.cassegrain import Cassegrain, FeedPattern, horn_for_taper, density_profile
from reflector_design.design.tables import diffraction_loss_db, surface_loss_db
import reflector_design.design.rectenna_study as rs
import reflector_design.design.txline as txline

LINE_DB = txline.budget()[1][1]
WALL = 0.003
RANGES = [5, 7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25]
DZS = [round(-0.040 + 0.004 * i, 3) for i in range(26)]      # sub shift -40..+60 mm (horn fixed)
_FEEDS = {}


HORN_S = 0.12
A_WG = 0.01778      # circular waveguide radius: ID 1.400 in (35.56 mm); TE11 fc 4.94 GHz, TM01 fc 6.45 GHz
L_WG = 0.025        # straight guide behind the flare (about lambda_g/4; TE21 decays ~e^-3 over it)


def feed(theta0, taper, S=None):
    S = HORN_S if S is None else S
    k = (theta0, taper, S)
    if k not in _FEEDS:
        _FEEDS[k] = FeedPattern(horn_for_taper(theta0, -taper, S), S)
    return _FEEDS[k]


def build(D, fD, theta0, taper):
    fp = feed(theta0, taper)
    f = fD * D
    c_target = (f + fp.pc) / 2
    # Cassegrain() scales c from Ds; find Ds giving c = c_target (c is linear in Ds)
    probe = Cassegrain(D, fD, theta0, 0.1)
    Ds = 0.1 * c_target / probe.c
    cas = Cassegrain(D, fD, theta0, Ds)
    # horn mouth at z = 0 (vertex); blockage: sub radius, horn mouth radius, horn shadow (Fig. 8-15)
    rr = fp.a + WALL
    alpha = math.atan(rr / (cas.f - 0.0))
    shadow = max(2 * cas.f * math.tan(alpha / 2), rr)
    r_block = max(Ds / 2, shadow)
    feff = 1 / (4 * math.tan(math.radians(theta0) / 2))
    diff = diffraction_loss_db(Ds / LAM, feff, taper)
    extra = diff + 0.15 + surface_loss_db(0.5e-3, LAM) + surface_loss_db(0.3e-3, LAM, 0.85) + 0.03
    ok = cas.z_subvertex > 0.05 and Ds < D / 2
    return cas, fp, dict(D=D, fD=fD, theta0=theta0, taper=taper, Ds=Ds, r_block=r_block, shadow=shadow,
                         diff=diff, extra=extra, ok=ok, horn_a=fp.a, pc=fp.pc)


def rays(cas, fp, r_block, dzs, nray=500):
    thmax = cas.theta0 * 1.3
    dth = thmax / nray
    pts = []
    for i in range(nray):
        th = (i + 0.5) * dth
        res = cas.trace(th, dzs, 0.0)
        if res is None:
            continue
        pts.append((th, res[0], res[1]))
    out = []
    for j in range(1, len(pts) - 1):
        th, r, L = pts[j]
        drdth = (pts[j + 1][1] - pts[j - 1][1]) / (pts[j + 1][0] - pts[j - 1][0])
        if r < r_block or drdth <= 0:
            continue
        p = fp.co_pow(th) * math.sin(th)
        out.append((r, math.sqrt(p * r * drdth / (2 * math.pi)) * dth * cmath.exp(-1j * K * L)))
    return out


def efficiency(cas, fp, info):
    rr = rays(cas, fp, info["r_block"], 0.0)
    s = sum(w for _, w in rr) * 2 * math.pi
    return abs(s) ** 2 / (math.pi * (info["D"] / 2) ** 2) * 10 ** (-info["extra"] / 10)


def rectenna(args):
    D, fD, theta0, taper = args
    cas, fp, info = build(D, fD, theta0, taper)
    lossf = 10 ** (-info["extra"] / 10)
    pmax = 200.0 * 10 ** (-LINE_DB / 10)
    raysets = {dz: rays(cas, fp, info["r_block"], dz) for dz in DZS}
    raysets = {k: v for k, v in raysets.items() if len(v) > 50}
    rows = []
    for R in RANGES:
        best = None
        for dz, rr in raysets.items():
            prof = [lossf * v for v in density_profile(rr, R, rs.RHOS)]
            m = rs.rectenna_eval(prof, pmax)
            key = (round(m["f_band"], 6), m["p_rect"])
            if best is None or key > best[0]:
                best = (key, dz, m, prof)
        _, dz, m, prof = best
        rows.append(dict(range_m=R, dz_sub_mm=round(1e3 * dz, 1), inband_pct=round(100 * m["f_band"], 1),
                         source_W=round(m["p_horn"] * 10 ** (LINE_DB / 10), 1), rectenna_W=round(m["p_rect"], 1),
                         s_min=round(m["s_min"], 1), s_max=round(m["s_max"], 1),
                         profile=[round(m["p_horn"] * v, 2) for v in prof]))
    info["eta"] = efficiency(cas, fp, info)
    return dict(info=info, rows=rows, mean=sum(r["inband_pct"] for r in rows) / len(rows))


if __name__ == "__main__":
    cands = []
    for D in (1.0, 1.1, 1.2):
        for fD in (0.25, 0.30, 0.35, 0.40, 0.50):
            for th in (12, 14, 16, 18, 20, 24, 28, 32):
                for tp in (12, 15, 18):
                    cas, fp, info = build(D, fD, th, tp)
                    if not info["ok"]:
                        continue
                    info["eta"] = efficiency(cas, fp, info)
                    cands.append(info)
    cands.sort(key=lambda x: -x["eta"])
    print("feasible candidates:", len(cands))
    for c in cands[:15]:
        print("D %.1f f/D %.2f th0 %d taper %d  Ds %.0f mm (%.1f lam)  block %.0f mm (%.0f%%)  horn dia %.0f mm  diff %.2f  eta %.1f%%"
              % (c["D"], c["fD"], c["theta0"], c["taper"], 1e3 * c["Ds"], c["Ds"] / LAM, 1e3 * c["r_block"],
                 100 * c["r_block"] / (c["D"] / 2), 2e3 * c["horn_a"], c["diff"], 100 * c["eta"]))
    json.dump(cands, open("/tmp/claude-0/-home-user-reflector-design/aa3a8779-b51d-5dc0-aa67-149a86bacb72/scratchpad/cv_cands.json", "w"))


def write_package(D=1.0, fD=0.25, theta0=18, taper=12, name="cassegrain_vertexfeed_D1000", S=None, results_name="cassegrain_vertexfeed_design.json"):
    import csv, shutil
    ROOT = os.path.dirname(os.path.abspath(__file__)) + "/.."
    global HORN_S
    if S is not None:
        HORN_S = S
    cas, fp, info = build(D, fD, theta0, taper)
    res = rectenna((D, fD, theta0, taper))
    d = os.path.join(ROOT, "hfss", name)
    os.makedirs(d, exist_ok=True)
    S = HORN_S
    Rsl = fp.a ** 2 / (2 * LAM * S)
    ang = math.asin(fp.a / Rsl)
    a_in = A_WG
    L = (fp.a - a_in) / math.tan(ang)
    rr = rays(cas, fp, info["r_block"], 0.0)
    s = sum(w for _, w in rr) * 2 * math.pi
    eta0 = abs(s) ** 2 / (math.pi * (D / 2) ** 2)
    g_nodiff = 10 * math.log10(eta0 * (math.pi * D / LAM) ** 2)
    g_hfss = g_nodiff - info["diff"]
    g_all = g_nodiff - info["extra"]
    sub_rim_z = cas.z_hc + cas.a * math.sqrt(1 + (info["Ds"] / 2) ** 2 / cas.b ** 2)
    hole = fp.a + WALL + 0.002
    mm, inch = 1e3, 1 / 0.0254
    geo = dict(
        toolkit_inputs=dict(primary_diameter_mm=mm * D, primary_focal_length_mm=mm * cas.f, secondary_eccentricity=cas.e,
                            interfocal_distance_mm=mm * 2 * cas.c,
                            primary_diameter_in=inch * D, primary_focal_length_in=inch * cas.f, interfocal_distance_in=inch * 2 * cas.c),
        main=dict(D_mm=mm * D, f_mm=mm * cas.f, f_over_D=fD, depth_mm=mm * cas.depth, centre_hole_radius_mm=mm * hole),
        sub=dict(diameter_mm=mm * info["Ds"], a_mm=mm * cas.a, b_mm=mm * cas.b, c_mm=mm * cas.c, e=cas.e, M=cas.M,
                 centre_z_mm=mm * cas.z_hc, vertex_z_mm=mm * cas.z_subvertex, rim_z_mm=mm * sub_rim_z),
        horn=dict(aperture_radius_mm=mm * fp.a, aperture_radius_in=inch * fp.a, flare_half_angle_deg=math.degrees(ang),
                  flare_length_mm=mm * L, flare_length_in=inch * L, waveguide_radius_mm=mm * a_in, waveguide_radius_in=inch * a_in,
                  waveguide_length_mm=mm * L_WG, waveguide_length_in=inch * L_WG, slant_radius_mm=mm * Rsl, apex_to_mouth_mm=mm * Rsl * math.cos(ang), wall_mm=3.0, wall_in=3.0 / 25.4,
                  quadratic_phase_S=S, phase_centre_behind_mouth_mm=mm * fp.pc, phase_centre_behind_mouth_in=inch * fp.pc,
                  mouth_z_mm=0.0, phase_centre_z_mm=-mm * fp.pc, throat_z_mm=-mm * L, port_z_mm=-mm * (L + L_WG),
                  edge_taper_dB=-taper, theta0_deg=theta0, cross_pol_loss_dB=-db10(fp.xol())),
        blockage=dict(radius_mm=mm * info["r_block"], pct_of_diameter=100 * info["r_block"] / (D / 2)),
        performance=dict(aperture_efficiency_pct=100 * res["info"]["eta"], gain_dBic_all_losses=g_all,
                         expected_hfss_gain_dBic=g_hfss, gain_dBic_no_diffraction=g_nodiff,
                         diffraction_loss_dB=info["diff"], extra_loss_dB=info["extra"], line_loss_dB=LINE_DB,
                         mean_inband_pct=res["mean"]))
    json.dump(geo, open(d + "/geometry.json", "w"), indent=1)
    with open(d + "/main_reflector_profile.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["r_mm", "z_mm"])
        for i in range(121):
            r = hole + (D / 2 - hole) * i / 120
            w.writerow([round(mm * r, 4), round(mm * r * r / (4 * cas.f), 4)])
    with open(d + "/subreflector_profile.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["r_mm", "z_mm"])
        for i in range(81):
            r = (info["Ds"] / 2) * i / 80
            w.writerow([round(mm * r, 4), round(mm * (cas.z_hc + cas.a * math.sqrt(1 + r * r / cas.b ** 2)), 4)])
    keys = ["range_m", "dz_sub_mm", "inband_pct", "source_W", "rectenna_W", "s_min", "s_max"]
    with open(d + "/operating_table.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(keys)
        for r in res["rows"]:
            w.writerow([r[k] for k in keys])
    with open(d + "/density_profiles.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["range_m", "rho_m", "S_W_per_m2"])
        for r in res["rows"]:
            for rho, v in zip(rs.RHOS, r["profile"]):
                w.writerow([r["range_m"], round(rho, 3), v])
    with open(d + "/horn_pattern_model.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["theta_deg", "E_plane_dB", "H_plane_dB", "CP_co_dB", "CP_cross_dB"])
        c0 = abs(fp.co[0])
        lv = lambda p: round(20 * math.log10(max(abs(p) / c0, 1e-9)), 2)
        for i in range(0, len(fp.th), 10):
            w.writerow([round(fp.th[i], 1), round(lv(fp.E[i]) - lv(fp.E[0]), 2), round(lv(fp.H[i]) - lv(fp.H[0]), 2), lv(fp.co[i]), lv(fp.xp[i])])
    out = dict(geometry=geo, ops=[{k: v for k, v in r.items() if k != "profile"} for r in res["rows"]],
               profiles={str(r["range_m"]): r["profile"] for r in res["rows"]})
    json.dump(out, open(ROOT + "/results/" + results_name, "w"), indent=1)
    return out
