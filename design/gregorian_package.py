"""Write the HFSS package for the offset Gregorian design (G85)."""
import math, json, csv, os
from reflector_design.design.rfmath import LAM, FREQ
from reflector_design.design.offset_gregorian import *
from reflector_design.design.offset_reflector import EXTRA_DB
from reflector_design.design.offset_package import write_stl as _unused  # noqa: F401 (same STL format)

ROOT = os.path.dirname(os.path.abspath(__file__)) + "/.."
NAME = "offset_gregorian_D850"
RANGES = [5, 7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25]
SLIDES = [round(-0.100 + 0.010 * i, 3) for i in range(41)]


def stl(path, tri_pts):
    with open(path, "w") as fh:
        fh.write("solid s\n")
        for t in tri_pts:
            ax, ay, az = (t[1][k] - t[0][k] for k in range(3))
            bx, by, bz = (t[2][k] - t[0][k] for k in range(3))
            n = (ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx)
            nn = math.sqrt(sum(c * c for c in n)) or 1
            fh.write("  facet normal %.6e %.6e %.6e\n    outer loop\n" % tuple(c / nn for c in n))
            for p in t:
                fh.write("      vertex %.5f %.5f %.5f\n" % p)
            fh.write("    endloop\n  endfacet\n")
        fh.write("endsolid s\n")
    return len(tri_pts)


def grid_tris(P, nu, nv, u_max):
    tris = []
    for i in range(nu):
        u0, u1 = u_max * i / nu, u_max * (i + 1) / nu
        for j in range(nv):
            v0, v1 = 2 * math.pi * j / nv, 2 * math.pi * (j + 1) / nv
            p00, p01, p10, p11 = P(u0, v0), P(u0, v1), P(u1, v0), P(u1, v1)
            if i > 0:
                tris.append((p00, p10, p01))
            tris.append((p01, p10, p11))
    return tris


def main():
    o = final_design()
    fp = feed()
    d = os.path.join(ROOT, "hfss", NAME)
    os.makedirs(d, exist_ok=True)
    da = walk_free_angle(o)
    rows, extra = sweep_g(o, 200.0, RANGES, SLIDES, da)
    for r in rows:
        T, Fv = sub_motion_for(o, r["virtual_slide_mm"] / 1e3, dang=da)
        r["sub_dx_mm"] = round(1e3 * T[0], 1)
        r["sub_dz_mm"] = round(1e3 * T[2], 1)
        r["aberration_rms_mm"] = round(1e3 * focus_spread(o, T, Fv), 2) if abs(T[0]) + abs(T[2]) > 0 else 0.0
        r["clear_of_beams"] = not check(o, T=T)
    with open(d + "/operating_table.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    eta, pint = o.efficiency()
    lossf = 10 ** (-extra / 10)
    gain = 10 * math.log10(eta * lossf * (math.pi * o.D / LAM) ** 2)
    ax = o.feed_axis
    mouth = add(o.Fp, mul(ax, fp.pc))
    # Milligan Eq. 8-85 / 8-86 cross-checks
    b, a = o.g, o.alpha
    H86 = -2 * o.f * (math.tan(b / 2) - o.M * math.tan(a / 2)) / (1 + o.M * math.tan(b / 2) * math.tan(a / 2))
    sub_vertex_dir = mul(o.u0, -1.0)
    Psv, tsv = o.sub_point_from_F(sub_vertex_dir)
    geo = dict(
        main=dict(D_mm=1e3 * o.D, f_mm=1e3 * o.f, H_mm=1e3 * o.H, lower_rim_clearance_mm=1e3 * CLEARANCE_G,
                  psi0_deg=math.degrees(o.psi0), psi_e_deg=PSIE_MAIN_G, rim_z_low_mm=1e3 * o.m["rim_z_low"],
                  rim_z_high_mm=1e3 * o.m["rim_z_high"], rim_ellipse_mm=[1e3 * o.m["rim_major_axis"], 1e3 * o.D],
                  focus_mm=[0.0, 0.0, 1e3 * o.f]),
        sub=dict(type="ellipsoid (Gregorian)", focus1_mm=[0.0, 0.0, 1e3 * o.f], focus2_feed_mm=[round(1e3 * x, 4) for x in o.Fp],
                 a_mm=1e3 * o.a, c_mm=1e3 * o.c, eccentricity=o.e, magnification_M=o.M,
                 axis_tilt_beta_deg=math.degrees(o.g), rim_major_mm=1e3 * o.Ds_major, rim_minor_mm=1e3 * o.Ds_minor,
                 centre_point_mm=[round(1e3 * x, 3) for x in Psv], centre_distance_from_F_mm=1e3 * tsv),
        feed=dict(phase_centre_mm=[round(1e3 * x, 4) for x in o.Fp], axis_unit=[round(x, 6) for x in ax],
                  axis_angle_from_z_deg=math.degrees(math.atan2(ax[0], ax[2])), alpha_mizugutch_deg=math.degrees(o.alpha),
                  theta_e_deg=math.degrees(o.theta_e), cone_noncircularity_deg=math.degrees(o.circ_err),
                  horn_mouth_centre_mm=[round(1e3 * x, 3) for x in mouth], polarisation_from_horn="LHCP (two reflections)"),
        focus_control=dict(walk_free_virtual_axis_deg_from_minus_z=math.degrees(o.psi0) + da,
                           note="subreflector translates in the xz-plane; see operating_table.csv"),
        checks=dict(eq_8_85_M_tan_beta_2=o.M * math.tan(b / 2), eq_8_85_tan_alpha_2=math.tan(a / 2),
                    eq_8_86_H_mm=1e3 * H86, design_H_mm=1e3 * o.H, feed_power_intercepted_pct=100 * pint),
        performance=dict(aperture_efficiency_pct=100 * eta * lossf, far_field_gain_dBic=gain, extra_loss_dB=extra,
                         sub_diameter_lambda=DS_G / LAM))
    json.dump(geo, open(d + "/geometry.json", "w"), indent=1)
    # surfaces ----------------------------------------------------------------
    Pm = lambda u, v: tuple(1e3 * c for c in (o.H + u * math.cos(v), u * math.sin(v),
                                                ((o.H + u * math.cos(v)) ** 2 + (u * math.sin(v)) ** 2) / (4 * o.f)))
    def Ps(u, v):
        P, _ = o.sub_point_from_F(rotate_towards(mul(o.u0, -1.0), u, v))
        return tuple(1e3 * c for c in P)
    n1 = stl(d + "/main_reflector.stl", grid_tris(Pm, 40, 144, o.D / 2))
    n2 = stl(d + "/subreflector.stl", grid_tris(Ps, 24, 96, o.psie))
    with open(d + "/main_rim_points.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["x_mm", "y_mm", "z_mm"])
        for k in range(361):
            w.writerow([round(c, 4) for c in Pm(o.D / 2, math.radians(k))])
    with open(d + "/sub_rim_points.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["x_mm", "y_mm", "z_mm"])
        for k in range(361):
            w.writerow([round(c, 4) for c in Ps(o.psie, math.radians(k))])
    with open(d + "/subreflector_points.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["x_mm", "y_mm", "z_mm"])
        for i in range(13):
            for k in range(0, 360, 10):
                w.writerow([round(c, 4) for c in Ps(o.psie * i / 12, math.radians(k))])
    # density maps ------------------------------------------------------------
    X = [o.H - 1.0 + (i + 0.5) * 0.05 for i in range(40)]
    Y = [-1.0 + (j + 0.5) * 0.05 for j in range(40)]
    ua = slide_axis(o, da)
    maps = {}
    for r in rows:
        if r["range_m"] not in (5, 10, 15, 20, 25):
            continue
        xs, ys, A, h = o.aperture_field(mul(ua, r["virtual_slide_mm"] / 1e3))
        m = fresnel_map(xs, ys, A, h, r["range_m"], X, Y)
        ph = r["source_W"] * 10 ** (-LINE_DB / 10)
        maps[str(r["range_m"])] = [[round(ph * lossf * v, 2) for v in row] for row in m]
    with open(d + "/density_maps.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["range_m", "x_rel_mm", "y_mm", "S_W_per_m2"])
        for R, m in maps.items():
            for i, row in enumerate(m):
                for j, v in enumerate(row):
                    w.writerow([R, round(1e3 * (X[i] - o.H), 1), round(1e3 * Y[j], 1), v])
    out = dict(geometry=geo, ops=rows, maps=dict(x=[round(x - o.H, 3) for x in X], y=[round(y, 3) for y in Y], maps=maps),
               stl_triangles=[n1, n2])
    json.dump(out, open(ROOT + "/results/offset_gregorian_design.json", "w"))
    print(json.dumps(geo, indent=1))
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
