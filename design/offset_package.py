"""Write the HFSS package for the offset reflector designs."""
import math, json, csv, os
from reflector_design.design.rfmath import LAM, FREQ
import reflector_design.design.offset_reflector as orf
from reflector_design.design.offset_reflector import OffsetReflector, sweep, fresnel_map, feed, EXTRA_DB, LINE_DB, CLEARANCE

ROOT = os.path.dirname(os.path.abspath(__file__)) + "/.."
DESIGNS = (("offset_D800", 0.8, 200.0), ("offset_D1200", 1.2, 100.0))
RANGES = [5, 7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25]
SHIFTS = [round(-0.100 + 0.005 * i, 3) for i in range(61)]
MAP_R = [5, 10, 15, 20, 25]


def write_stl(path, o, nu=40, nv=144):
    a = o.D / 2
    def P(u, v):
        x = o.H + u * math.cos(v); y = u * math.sin(v)
        return (1e3 * x, 1e3 * y, 1e3 * o.surface_z(x, y))
    tris = []
    for i in range(nu):
        u0, u1 = a * i / nu, a * (i + 1) / nu
        for j in range(nv):
            v0, v1 = 2 * math.pi * j / nv, 2 * math.pi * (j + 1) / nv
            p00, p01, p10, p11 = P(u0, v0), P(u0, v1), P(u1, v0), P(u1, v1)
            if i > 0:
                tris.append((p00, p10, p01))
            tris.append((p01, p10, p11))
    with open(path, "w") as fh:
        fh.write("solid offset_reflector\n")
        for t in tris:
            ax, ay, az = (t[1][k] - t[0][k] for k in range(3))
            bx, by, bz = (t[2][k] - t[0][k] for k in range(3))
            n = (ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx)
            nn = math.sqrt(sum(c * c for c in n)) or 1
            fh.write("  facet normal %.6e %.6e %.6e\n    outer loop\n" % tuple(c / nn for c in n))
            for p in t:
                fh.write("      vertex %.5f %.5f %.5f\n" % p)
            fh.write("    endloop\n  endfacet\n")
        fh.write("endsolid offset_reflector\n")
    return len(tris)


def main():
    fp = feed()
    summary = {}
    maps_out = {}
    for name, D, P in DESIGNS:
        o = OffsetReflector(D, CLEARANCE)
        d = os.path.join(ROOT, "hfss", name)
        os.makedirs(d, exist_ok=True)
        eta, pint = o.efficiency()
        lossf = 10 ** (-EXTRA_DB / 10)
        gain = 10 * math.log10(eta * lossf * (math.pi * D / LAM) ** 2)
        smax = o.max_slide()
        u = o.slide_dir()
        # geometry -----------------------------------------------------------
        g = o.g
        geo = dict(D_mm=1e3 * D, f_mm=1e3 * o.f, H_mm=1e3 * o.H, lower_rim_clearance_mm=1e3 * CLEARANCE,
                   psi0_deg=math.degrees(o.psi0), psi_e_deg=orf.PSI_E, psif_deg=g["feed_tilt_psif_deg"],
                   rim_plane_tilt_psic_deg=g["rim_plane_psic_deg"],
                   rim_z_low_mm=1e3 * g["rim_z_low"], rim_z_high_mm=1e3 * g["rim_z_high"],
                   aperture_plane_z_mm=1e3 * o.z_ap, rim_ellipse_mm=[1e3 * g["rim_major_axis"], 1e3 * D],
                   focus_mm=[0.0, 0.0, 1e3 * o.f], feed_axis_unit=[round(c, 6) for c in u],
                   horn_mouth_centre_mm=[1e3 * fp.pc * u[0], 0.0, 1e3 * (o.f + fp.pc * u[2])],
                   max_slide_towards_dish_mm=1e3 * smax, cp_squint_deg=g["squint_deg"],
                   cp_squint_at_25m_cm=g["squint_at_25m_cm"],
                   aperture_efficiency_pct=100 * eta * lossf, far_field_gain_dBic=gain,
                   feed_power_intercepted_pct=100 * pint, extra_antenna_loss_dB=EXTRA_DB)
        # point clouds ---------------------------------------------------------
        with open(d + "/reflector_surface_points.csv", "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["x_mm", "y_mm", "z_mm"])
            n = 41
            for i in range(n):
                for j in range(n):
                    x = o.H - D / 2 + D * i / (n - 1); y = -D / 2 + D * j / (n - 1)
                    if (x - o.H) ** 2 + y * y <= (D / 2) ** 2 + 1e-12:
                        w.writerow([round(1e3 * x, 4), round(1e3 * y, 4), round(1e3 * o.surface_z(x, y), 4)])
        with open(d + "/rim_points.csv", "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["x_mm", "y_mm", "z_mm"])
            for k in range(361):
                v = math.radians(k)
                x = o.H + D / 2 * math.cos(v); y = D / 2 * math.sin(v)
                w.writerow([round(1e3 * x, 4), round(1e3 * y, 4), round(1e3 * o.surface_z(x, y), 4)])
        ntri = write_stl(d + "/reflector_surface.stl", o)
        # operating table ------------------------------------------------------
        _, rows = sweep(D, P, RANGES, SHIFTS)
        with open(d + "/operating_table.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
        # density maps (2 m x 2 m) at selected ranges -------------------------
        X = [o.H - 1.0 + (i + 0.5) * 0.05 for i in range(40)]
        Y = [-1.0 + (j + 0.5) * 0.05 for j in range(40)]
        maps = {}
        for r in rows:
            if r["range_m"] not in MAP_R:
                continue
            xs, ys, A, h = o.aperture_field(r["feed_slide_mm"] / 1e3)
            m = fresnel_map(xs, ys, A, h, r["range_m"], X, Y)
            ph = r["source_W"] * 10 ** (-LINE_DB / 10)
            maps[str(r["range_m"])] = [[round(ph * lossf * v, 2) for v in row] for row in m]
        with open(d + "/density_maps.csv", "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["range_m", "x_rel_mm", "y_mm", "S_W_per_m2"])
            for R, m in maps.items():
                for i, row in enumerate(m):
                    for j, v in enumerate(row):
                        w.writerow([R, round(1e3 * (X[i] - o.H), 1), round(1e3 * Y[j], 1), v])
        maps_out[name] = dict(x=[round(x - o.H, 3) for x in X], y=[round(y, 3) for y in Y], maps=maps)
        json.dump(geo, open(d + "/geometry.json", "w"), indent=1)
        summary[name] = dict(D=D, P=P, geometry=geo, ops=rows, stl_triangles=ntri)
        print(name, json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in geo.items()}))
        for r in rows:
            print("  ", r)
    h = dict(aperture_diameter_mm=2e3 * fp.a, phase_centre_behind_mouth_mm=1e3 * fp.pc)
    json.dump(dict(designs=summary, horn=h, maps=maps_out, line_loss_db=LINE_DB, freq_GHz=FREQ / 1e9),
              open(ROOT + "/results/offset_design.json", "w"))


if __name__ == "__main__":
    main()
