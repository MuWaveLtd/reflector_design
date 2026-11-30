"""Classical (on-axis) Cassegrain design C100 for the 200 W source, and its
HFSS package. Milligan Sec. 8-13: paraboloid main + hyperboloid sub, feed on axis.

Main f/D = 0.35, feed half-angle theta0 = 32 deg (same horn, -18 dB CP taper),
subreflector sized for equal sub/feed-shadow blockage (Sec. 8-13.1).
Focus control: subreflector axial shift dz_sub and horn axial shift dz_feed
(both along the axis), optimised per range on the 1 m^2 rectenna metric with
the exact GO ray trace (cassegrain.Cassegrain.trace)."""
import math, cmath, json, csv, os
from multiprocessing import Pool
from reflector_design.design.rfmath import LAM, K, FREQ, db10
from reflector_design.design.cassegrain import Cassegrain, FeedPattern, horn_for_taper, density_profile
from reflector_design.design.tables import diffraction_loss_db, surface_loss_db
import reflector_design.design.rectenna_study as rs
import reflector_design.design.txline as txline

ROOT = os.path.dirname(os.path.abspath(__file__)) + "/.."
NAME = "cassegrain_D1000"
D, FD, THETA0, TAPER, DS = 1.0, 0.35, 32.0, 18.0, 0.220
WALL = 0.003
LINE_DB = txline.budget()[1][1]
RANGES = [5, 7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25]
DZS = [round(-0.040 + 0.004 * i, 3) for i in range(26)]     # sub shift  -40 .. +60 mm
DZF = [round(-0.060 + 0.010 * i, 3) for i in range(13)]     # horn shift -60 .. +60 mm
RHOS = rs.RHOS
_FEED = None


def feed():
    global _FEED
    if _FEED is None:
        _FEED = FeedPattern(horn_for_taper(THETA0, -TAPER, 0.12), 0.12)
    return _FEED


def design():
    c = Cassegrain(D, FD, THETA0, DS)
    fp = feed()
    z_mouth = c.z_feed + fp.pc
    rr = fp.a + WALL
    alpha = math.atan(rr / (c.f - z_mouth))
    shadow = max(2 * c.f * math.tan(alpha / 2), rr)          # Fig. 8-15 projected feed blockage
    r_block = max(DS / 2, shadow)
    feff = 1 / (4 * math.tan(math.radians(THETA0) / 2))
    diff = diffraction_loss_db(DS / LAM, feff, TAPER)
    extra = diff + 0.15 + surface_loss_db(0.5e-3, LAM) + surface_loss_db(0.3e-3, LAM, 0.85) + 0.03
    return c, dict(z_mouth=z_mouth, shadow=shadow, r_block=r_block, diff=diff, extra=extra)


def rays(c, r_block, dzs, dzf, nray=500):
    fp = feed()
    thmax = c.theta0 * 1.3
    dth = thmax / nray
    pts = []
    for i in range(nray):
        th = (i + 0.5) * dth
        res = c.trace(th, dzs, dzf)
        if res is None:
            continue
        r, L, _ = res
        pts.append((th, r, L))
    out = []
    for j in range(1, len(pts) - 1):
        th, r, L = pts[j]
        drdth = (pts[j + 1][1] - pts[j - 1][1]) / (pts[j + 1][0] - pts[j - 1][0])
        if r < r_block or drdth <= 0:
            continue
        p = fp.co_pow(th) * math.sin(th)
        amp = math.sqrt(p * r * drdth / (2 * math.pi)) * dth
        out.append((r, amp * cmath.exp(-1j * K * L)))
    return out


def job(R):
    c, info = design()
    lossf = 10 ** (-info["extra"] / 10)
    p_horn_max = 200.0 * 10 ** (-LINE_DB / 10)
    zsv = c.z_subvertex
    best = None
    for dzs in DZS:
        for dzf in DZF:
            # horn mouth must stay >= 0.5 lambda below the (shifted) sub vertex
            if info["z_mouth"] + dzf > zsv + dzs - 0.5 * LAM:
                continue
            rr = rays(c, info["r_block"], dzs, dzf)
            if len(rr) < 50:
                continue
            prof = [lossf * v for v in density_profile(rr, R, RHOS)]
            m = rs.rectenna_eval(prof, p_horn_max)
            key = (round(m["f_band"], 6), m["p_rect"])
            if best is None or key > best[0]:
                best = (key, dzs, dzf, m, prof)
    _, dzs, dzf, m, prof = best
    return dict(range_m=R, dz_sub_mm=round(1e3 * dzs, 1), dz_feed_mm=round(1e3 * dzf, 1),
                inband_pct=round(100 * m["f_band"], 1), source_W=round(m["p_horn"] * 10 ** (LINE_DB / 10), 1),
                rectenna_W=round(m["p_rect"], 1), s_min=round(m["s_min"], 1), s_max=round(m["s_max"], 1),
                profile=[round(m["p_horn"] * v, 2) for v in prof])


if __name__ == "__main__":
    c, info = design()
    fp = feed()
    print("e %.4f M %.3f c %.4f a %.4f b %.4f f %.3f z_feed %.4f z_mouth %.4f z_subvertex %.4f sub rim z?  shadow %.1f mm r_block %.1f mm diff %.2f dB extra %.2f dB depth %.4f"
          % (c.e, c.M, c.c, c.a, c.b, c.f, c.z_feed, info["z_mouth"], c.z_subvertex, 1e3 * info["shadow"], 1e3 * info["r_block"], info["diff"], info["extra"], c.depth))
    rr = rays(c, info["r_block"], 0.0, 0.0)
    s = sum(w for _, w in rr) * 2 * math.pi
    eta = abs(s) ** 2 / (math.pi * (D / 2) ** 2) * 10 ** (-info["extra"] / 10)
    print("antenna efficiency %.1f%%  gain %.2f dBic" % (100 * eta, 10 * math.log10(eta * (math.pi * D / LAM) ** 2)))


def write_package():
    import shutil
    c, info = design()
    fp = feed()
    d = os.path.join(ROOT, "hfss", NAME)
    os.makedirs(d, exist_ok=True)
    sc = "/tmp/claude-0/-home-user-reflector-design/aa3a8779-b51d-5dc0-aa67-149a86bacb72/scratchpad/"
    sub_only = json.load(open(sc + "cass_rows_subonly.json"))
    both = json.load(open(sc + "cass_rows.json"))
    L_cone = 0.19865
    r_in = 0.01905
    z_mouth = info["z_mouth"]
    # radius of the horn outer wall where it crosses the main-reflector vertex plane
    s0 = z_mouth                                  # distance from mouth down to z = 0
    r_at_vertex = (fp.a - (fp.a - r_in) * min(s0, L_cone) / L_cone) + WALL
    r_hole = math.ceil(1e3 * (r_at_vertex + 0.004)) / 1e3
    sub_rim_z = c.z_hc + c.a * math.sqrt(1 + (DS / 2) ** 2 / c.b ** 2)
    rr = rays(c, info["r_block"], 0.0, 0.0)
    s = sum(w for _, w in rr) * 2 * math.pi
    eta = abs(s) ** 2 / (math.pi * (D / 2) ** 2)
    eta_all = eta * 10 ** (-info["extra"] / 10)
    g_all = 10 * math.log10(eta_all * (math.pi * D / LAM) ** 2)
    g_hfss = 10 * math.log10(eta * 10 ** (-info["diff"] / 10) * (math.pi * D / LAM) ** 2)
    g_nodiff = 10 * math.log10(eta * (math.pi * D / LAM) ** 2)
    geo = dict(D_mm=1e3 * D, f_mm=1e3 * c.f, f_over_D=FD, main_depth_mm=1e3 * c.depth, main_hole_radius_mm=1e3 * r_hole,
               psi0_deg=math.degrees(c.psi0), theta0_deg=THETA0,
               sub_diameter_mm=1e3 * DS, sub_eccentricity=c.e, magnification_M=c.M, hyperbola_a_mm=1e3 * c.a,
               hyperbola_b_mm=1e3 * c.b, hyperbola_c_mm=1e3 * c.c, hyperbola_centre_z_mm=1e3 * c.z_hc,
               sub_vertex_z_mm=1e3 * c.z_subvertex, sub_rim_z_mm=1e3 * sub_rim_z,
               feed_phase_centre_z_mm=1e3 * c.z_feed, horn_mouth_z_mm=1e3 * z_mouth,
               horn_throat_z_mm=1e3 * (z_mouth - L_cone), waveguide_port_z_mm=1e3 * (z_mouth - L_cone - 0.060),
               horn_mouth_to_sub_vertex_mm=1e3 * (c.z_subvertex - z_mouth),
               blockage_radius_mm=1e3 * info["r_block"], feed_shadow_radius_mm=1e3 * info["shadow"],
               aperture_efficiency_pct=100 * eta_all, gain_dBic_all_losses=g_all,
               expected_hfss_gain_dBic=g_hfss, gain_dBic_no_diffraction=g_nodiff,
               diffraction_loss_dB=info["diff"], extra_loss_dB=info["extra"], line_loss_dB=LINE_DB)
    json.dump(geo, open(d + "/geometry.json", "w"), indent=1)
    with open(d + "/main_reflector_profile.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["r_mm", "z_mm"])
        for i in range(121):
            r = r_hole + (D / 2 - r_hole) * i / 120
            w.writerow([round(1e3 * r, 4), round(1e3 * r * r / (4 * c.f), 4)])
    with open(d + "/subreflector_profile.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["r_mm", "z_mm"])
        for i in range(81):
            r = (DS / 2) * i / 80
            w.writerow([round(1e3 * r, 4), round(1e3 * (c.z_hc + c.a * math.sqrt(1 + r * r / c.b ** 2)), 4)])
    keys = ["range_m", "dz_sub_mm", "dz_feed_mm", "inband_pct", "source_W", "rectenna_W", "s_min", "s_max"]
    for fname, rows in (("operating_table.csv", sub_only), ("operating_table_sub_and_horn.csv", both)):
        with open(d + "/" + fname, "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(keys)
            for r in rows:
                w.writerow([r[k] for k in keys])
    with open(d + "/density_profiles.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["range_m", "rho_m", "S_W_per_m2"])
        for r in sub_only:
            for rho, v in zip(RHOS, r["profile"]):
                w.writerow([r["range_m"], round(rho, 3), v])
    shutil.copy(os.path.join(ROOT, "hfss", "horn_pattern_model.csv"), d + "/horn_pattern_model.csv")
    json.dump(dict(geometry=geo, ops=[{k: v for k, v in r.items() if k != "profile"} for r in sub_only],
                   ops_both=[{k: v for k, v in r.items() if k != "profile"} for r in both]),
              open(ROOT + "/results/cassegrain_design.json", "w"), indent=1)
    print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in geo.items()}, indent=1))
