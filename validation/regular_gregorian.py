"""Validation of the regular (axisymmetric) Gregorian, beamdesign/geometries/gregorian.py (validation/REGULAR_GREGORIAN.md).

No new physics: the type is the raised-horn Cassegrain path with an ellipsoidal sub. Each check compares it with a
value it did not produce:

  V1  Granet (1998) Fig. 6, a published Gregorian geometry
  V2  Milligan Sec. 8-13.1 equal-blockage example: the Gregorian sub is "about 6 cm larger" than the 0.894 m
      Cassegrain sub; Milligan's own quadratic (sigma = +1) for 2c
  V3  the equivalent paraboloid (Milligan Fig. 8-14): r = 2 M f tan(theta/2), constant path, inverted field
  V4  an independent 3-D GO tracer: the on-axis limit of offset_gregorian.OffsetGregorian (offset H = 0, no tilts):
      unblocked aperture efficiency, sub at rest and moved along the axis
  V5  focusing: the range the moved sub focuses at, from the aperture phase of both tracers, against the paraxial
      image shift dz (1 + 1/M^2) of the ellipse (longitudinal magnification 1/M^2) and the paraboloid's f^2 / R
      (the same rule as the hyperboloid, writer.py's Cassegrain note)
  V6  physical optics, two separately written codes: beamdesign.po_dual on the on-axis OffsetGregorian, and
      validation/po_subreflector.py's polar quadrature with an ellipsoid sub mesh: sub spillover + diffraction loss
      against Milligan Table 8-4 (an upper bound for a concave sub)
  V7  null test: the same D, f/D, feed angle and sub size as the raised Cassegrain give the same unblocked efficiency
      (both are the same equivalent paraboloid)
  V8  end to end: Phase 3 slant cases at 35 m, Gregorian against the raised Cassegrain (least power, coarse
      and dense sub search)

    python -m validation.regular_gregorian            # V1-V5, V7, V8 (~2 min)
    python -m validation.regular_gregorian --po       # adds V6 (~5 min)
Writes validation/regular_gregorian.json (gitignored).
"""
import argparse, math, time, warnings

import numpy as np

from reflector_design.beamdesign import em
from reflector_design.beamdesign.horn import feed
from reflector_design.beamdesign.losses import diffraction_loss
from reflector_design.beamdesign.geometries.common import axisym_rays, aperture_efficiency
from reflector_design.beamdesign.geometries.cassegrain import CassGeom
from reflector_design.beamdesign.geometries.gregorian import GregGeom
from reflector_design.beamdesign.geometries.offset_gregorian import OffsetGregorian
from reflector_design.beamdesign import designer
from reflector_design.validation._common import ROOT, save_json

FREQ = 5.8e9


def on_axis_og(g, fp):
    """The same antenna as the 3-D offset tracer sees it: offset H = 0 (clearance -D/2), sub tilt 0, rim cone psi0."""
    return OffsetGregorian(g.D, -g.D / 2, g.e, 0.0, g.c, fp, sigma=1, psie_deg=math.degrees(g.psi0))


def v1_granet():
    F = 3.0928
    g = GregGeom(10.0, F / 10.0, 15.0, (F - 1.0) / 2)
    got = dict(Lm=g.z_feed, Ls=g.a + g.c, Ds=g.Ds, a=g.a, c=g.c)
    ref = dict(Lm=1.0, Ls=2.5, Ds=1.1898, a=1.4535, c=1.0464)
    return dict(got=got, paper=ref, max_abs_diff_m=max(abs(got[k] - ref[k]) for k in ref))


def v2_equal_blockage():
    th0 = math.degrees(2 * math.atan(1 / (4 * 1.5)))
    f, D = 3.0, 10.0
    out = {}
    for name, cls in (("cassegrain", CassGeom), ("gregorian", GregGeom)):
        def mismatch(Ds):
            geo = cls.for_sub_diameter(D, 0.3, th0, Ds)
            return 4 * f * math.tan(math.atan(0.415 / 2 / (2 * geo.c)) / 2) - Ds
        lo, hi = 0.1, 3.0
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if (mismatch(mid) > 0) == (mismatch(lo) > 0) else (lo, mid)
        Ds = 0.5 * (lo + hi)
        out[name] = dict(Ds=Ds, two_c=2 * cls.for_sub_diameter(D, 0.3, th0, Ds).c)
    t = math.tan(math.radians(th0))                                   # tan(theta0) in the quadratic
    for name, s in (("cassegrain", -1), ("gregorian", 1)):          # Milligan's quadratic in X1, Dpc = 0, Df = 0.415
        A = 8 * f * D - s * t * (16 * f * f - D * D)
        X1 = math.sqrt(16 * 0.415 * f * f * D * t / A)
        out[name]["two_c_quadratic"] = 2 * X1 * A / (32 * f * D * t)
    out["book"] = dict(cassegrain_Ds=0.894, cassegrain_two_c=1.386, gregorian_Ds_minus_cassegrain=0.06)
    out["gregorian_minus_cassegrain_Ds"] = out["gregorian"]["Ds"] - out["cassegrain"]["Ds"]
    return out


def v3_equivalent_paraboloid():
    g = GregGeom(5.0, 0.35, 20.0, 0.4)
    err_r, Ls, inverted = 0.0, [], True
    for th in np.linspace(0.01, g.theta0, 50):
        path = []
        r, L = g.trace(th, 0.0, path)
        err_r = max(err_r, abs(r - 2 * g.M * g.f * math.tan(th / 2)))
        Ls.append(L)
        inverted &= path[-1][0] < 0
    return dict(max_radius_err_m=err_r, path_spread_m=max(Ls) - min(Ls), inverted=bool(inverted), M=g.M, e=g.e)


def v4_tracer(cases=((2.0, 32.0, 10.0), (5.0, 20.0, 12.0), (35.0, 32.0, 31.0)), dzs=(0.0, 0.01, -0.01, 0.05)):
    lam = em.cfg.lam
    rows = []
    for D, th0, ds_lam in cases:
        fp = feed(th0, 12.0, 0.12)
        g = GregGeom.for_sub_diameter(D, 0.35, th0, ds_lam * lam)
        og = on_axis_og(g, fp)
        for dz in dzs:
            e_ax = aperture_efficiency(axisym_rays(lambda t: g.trace(t, dz), fp, g.theta0 * 1.3, 0.0, nray=2000,
                                                   mapping_sign=0), D)
            e_og = abs(og.aperture_integral((0.0, 0.0, dz))) ** 2 / (math.pi * (D / 2) ** 2)
            rows.append(dict(D=D, theta0=th0, sub_lambda=ds_lam, dz_mm=1e3 * dz, eta_axisym=e_ax, eta_3d=e_og,
                             diff_pct=100 * (e_og / e_ax - 1)))
    return rows


def _focus_range(r, L):
    """Range R of the converging spherical wave that fits the aperture phase: L(r) - L0 = -(sqrt(R^2 + r^2) - R)
    ~ -r^2 / (2R) (least squares in r^2 over the inner 80 % of the aperture, where the fit is paraxial)."""
    r, L = np.asarray(r), np.asarray(L)
    A = np.stack([np.ones_like(r), r * r], 1)
    c0, c1 = np.linalg.lstsq(A, L, rcond=None)[0]
    return -1 / (2 * c1)


def v5_focusing(D=35.0, th0=32.0, ds_lam=31.0, dzs=(0.002, 0.005, 0.01)):
    """Focus range of the moved sub from the aperture phase, fitted over the inner 5 % of the radius (paraxial: compare
    with f^2 / (dz (1 + 1/M^2))) and over the inner 40 % (the deep f/D 0.35 dish's spherical aberration shifts this
    best-fit sphere; the two tracers must still agree)."""
    lam = em.cfg.lam
    fp = feed(th0, 12.0, 0.12)
    g = GregGeom.for_sub_diameter(D, 0.35, th0, ds_lam * lam)
    og = on_axis_og(g, fp)
    rows = []
    for dz in dzs:
        rr, LL = [], []
        for th in np.linspace(0.001, g.theta0, 4000):
            res = g.trace(th, dz)
            if res and res[0] < 0.4 * D:
                rr.append(res[0]); LL.append(res[1])
        rr, LL = np.array(rr), np.array(LL)
        (qx, qy, L, *_), _w = og._ray_arrays((0.0, 0.0, dz), 201)
        q = np.hypot(qx, qy)
        row = dict(dz_mm=1e3 * dz, R_paraxial_km=g.f ** 2 / (dz * (1 + 1 / g.M ** 2)) / 1e3)
        for tag, frac in (("inner5", 0.05), ("inner40", 0.4)):
            m, n = rr < frac * D, q < frac * D
            row["R_axisym_%s_km" % tag] = _focus_range(rr[m], LL[m]) / 1e3
            row["R_3d_%s_km" % tag] = _focus_range(q[n], L[n]) / 1e3
        rows.append(row)
    return dict(D=D, f=g.f, M=g.M, rows=rows)


def v7_null_vs_cassegrain():
    lam = em.cfg.lam
    fp = feed(32.0, 18.0, 0.12)
    rows = []
    for D in (2.0, 5.0, 35.0):
        g = GregGeom.for_sub_diameter(D, 0.35, 32.0, 12 * lam)
        c = CassGeom.for_sub_diameter(D, 0.35, 32.0, 12 * lam)
        eg = aperture_efficiency(axisym_rays(lambda t: g.trace(t), fp, g.theta0 * 1.3, 0.0, nray=2000), D)
        ec = aperture_efficiency(axisym_rays(lambda t: c.trace(t), fp, c.theta0 * 1.3, 0.0, nray=2000), D)
        rows.append(dict(D=D, eta_gregorian=eg, eta_cassegrain=ec, diff_pct=100 * (eg / ec - 1),
                         two_c_gregorian=2 * g.c, two_c_cassegrain=2 * c.c, e_gregorian=g.e, e_cassegrain=c.e))
    return rows


def v8_end_to_end(D=35.0, modes=("coarse", "dense")):
    """Least source power (phase3_spec: min_power, >= 80 % in 25-40 W/m^2) per fixed choice, best choice kept, for
    each settings search mode. Keys "<type> <mode>"."""
    from reflector_design.validation._specs import phase3_spec
    out = {}
    for ant, mode in [(a, m) for m in modes for a in ("cassegrain", "gregorian")]:
        spec = phase3_spec(ant, dish_diameter_m=D, slant_ranges_m=[15000.0, 20000.0, 24000.0], slant_angles_deg=[0.0, 20.0],
                           rectenna_headings_deg=[0.0], workers=1, settings_search=mode)
        t = time.time()
        best = None
        for ch in designer._space(spec).fixed_choices(spec, D):
            geo, fp, info, ad, ev = designer._operate(spec, D, ch)
            need = designer.power_need(spec, ev["rows"])
            row = dict(choice=list(ch), eta=ev["eta"], required_source_W=need["required_source_W"],
                       sub_diameter_m=geo.Ds_phys, r_block_m=ev["r_block"],
                       losses={it["item"]: round(it["loss_dB"], 3) for it in ev["budget"]["items"]},
                       rows=[dict(range_m=r["range_m"], elevation_deg=r["elevation_deg"], dz_sub_mm=r["dz_sub_mm"],
                                  source_W=r["source_W"], inband_pct=r["inband_pct"]) for r in ev["rows"]])
            if best is None or row["required_source_W"] < best["required_source_W"]:
                best = row
        best["secs"] = time.time() - t
        out["%s %s" % (ant, mode)] = best
    return out


# ---------------------------------------------------------------------------------------------------- V6 (PO)
def greg_sub_mesh(geo, h):
    """Ellipsoid z = z_c + a sqrt(1 - r^2/b^2), r <= Ds/2 (the far half, facing the feed at z_feed)."""
    from reflector_design.validation.po_subreflector import disk_rule, param_surface
    Rs = geo.Ds_phys / 2

    def X(rho, phi):
        r = rho * Rs
        return np.stack([r * np.cos(phi), r * np.sin(phi), geo.z_hc + geo.a * np.sqrt(1 - (r / geo.b) ** 2)], axis=1)
    rho, phi, w = disk_rule(Rs, h)
    return param_surface(X, rho, phi, w, np.array([0.0, 0.0, geo.z_feed]))


def v6_po(cases=((2.0, 32.0, 12.0, 6.0), (2.0, 32.0, 12.0, 10.0), (2.0, 22.0, 12.0, 10.0))):
    from reflector_design.beamdesign import po_dual as pd
    from reflector_design.validation import po_subreflector as ps
    lam = em.cfg.lam
    rows = []
    for D, th0, taper, ds_lam in cases:
        fp = feed(th0, taper, 0.12)
        g = GregGeom.for_sub_diameter(D, 0.35, th0, ds_lam * lam)
        feff = 1 / (4 * math.tan(g.theta0 / 2))
        t84 = diffraction_loss(g.Ds, feff, taper, "gregorian (ellipsoid)")["loss_db"]
        t = time.time()
        loss_a, eta_go_a, eta_po_a = pd.sub_diffraction_db(on_axis_og(g, fp), fp)          # code A: po_dual
        ta = time.time() - t
        t = time.time()
        sub = greg_sub_mesh(g, lam / 12)                                                   # code B: polar quadrature
        main = ps.main_mesh(g.f, 0.0, g.D, lam / 2.5)
        Fp, ax = np.array([0.0, 0.0, g.z_feed]), np.array([0.0, 0.0, 1.0])
        feeds = [ps.make_feed(m, fp, Fp, ax, 1) for m in ("ff0", "ff")]
        res = ps.po_dual(sub, main, g.D, feeds)
        go_frac = ps.cone_fraction(fp, g.theta0)
        go_eta = aperture_efficiency(axisym_rays(lambda th: g.trace(th), fp, g.theta0 * 1.3, 0.0, nray=2000), D)
        tb = time.time() - t
        rows.append(dict(D=D, theta0=th0, taper=taper, sub_lambda=ds_lam, table_8_4_dB=t84,
                         po_dual_power_loss_dB=loss_a, po_dual_secs=ta,
                         quad_power_loss_dB={m: 10 * math.log10(go_frac / r["p_main"]) for m, r in zip(("ff0", "ff"), res)},
                         quad_gain_loss_dB={m: 10 * math.log10(go_eta / r["eta_co"]) for m, r in zip(("ff0", "ff"), res)},
                         quad_xpd_dB={m: r["xpd_db"] for m, r in zip(("ff0", "ff"), res)}, quad_secs=tb))
        print("  V6 D %.0f m th0 %.0f sub %.0f lam: Table 8-4 %.3f dB; PO power loss po_dual %.3f dB, quadrature ff %.3f dB; "
              "PO gain loss (ff0) %.3f dB" % (D, th0, ds_lam, t84, loss_a, rows[-1]["quad_power_loss_dB"]["ff"],
                                             rows[-1]["quad_gain_loss_dB"]["ff0"]), flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--po", action="store_true", help="also run V6 (physical optics, ~5 min)")
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    em.set_frequency(FREQ)
    out = {}
    out["V1_granet_fig6"] = r = v1_granet()
    print("V1 Granet 1998 Fig. 6: max |diff| %.1e m" % r["max_abs_diff_m"], {k: round(v, 5) for k, v in r["got"].items()})
    out["V2_equal_blockage"] = r = v2_equal_blockage()
    print("V2 Milligan 8-13.1: Cassegrain Ds %.4f m (book 0.894), 2c %.4f (1.386); Gregorian Ds %.4f m (+%.3f m, book "
          "~0.06), 2c %.4f (quadratic %.4f)" % (r["cassegrain"]["Ds"], r["cassegrain"]["two_c"], r["gregorian"]["Ds"],
                                               r["gregorian_minus_cassegrain_Ds"], r["gregorian"]["two_c"],
                                               r["gregorian"]["two_c_quadratic"]))
    out["V3_equivalent_paraboloid"] = r = v3_equivalent_paraboloid()
    print("V3 equivalent paraboloid: radius err %.1e m, path spread %.1e m, inverted %s" % (
        r["max_radius_err_m"], r["path_spread_m"], r["inverted"]))
    out["V4_3d_tracer"] = rows = v4_tracer()
    print("V4 3-D tracer: worst |diff| %.3f %%" % max(abs(x["diff_pct"]) for x in rows))
    for x in rows:
        print("   D %4.0f m sub %4.0f lam dz %+5.0f mm: axisym %.4f  3-D %.4f  (%+.3f %%)" % (
            x["D"], x["sub_lambda"], x["dz_mm"], x["eta_axisym"], x["eta_3d"], x["diff_pct"]))
    out["V5_focusing"] = r = v5_focusing()
    print("V5 focusing (35 m, f %.2f m, M %.3f):" % (r["f"], r["M"]))
    for x in r["rows"]:
        print("   dz %4.1f mm: paraxial %.2f km; inner 5 %%: axisym %.2f, 3-D %.2f km; inner 40 %%: axisym %.2f, 3-D %.2f km" % (
            x["dz_mm"], x["R_paraxial_km"], x["R_axisym_inner5_km"], x["R_3d_inner5_km"], x["R_axisym_inner40_km"],
            x["R_3d_inner40_km"]))
    out["V7_null_vs_cassegrain"] = rows = v7_null_vs_cassegrain()
    for x in rows:
        print("V7 D %4.0f m: unblocked eta Gregorian %.4f, Cassegrain %.4f (%+.3f %%)" % (
            x["D"], x["eta_gregorian"], x["eta_cassegrain"], x["diff_pct"]))
    out["V8_end_to_end_35m"] = r = v8_end_to_end()
    for ant, x in r.items():
        print("V8 %-17s %s: eta %.3f, required %.0f W, sub %.2f m, blockage r %.2f m, %.0f s" % (
            ant, x["choice"], x["eta"], x["required_source_W"], x["sub_diameter_m"], x["r_block_m"], x["secs"]))
        print("    losses", x["losses"])
        for row in x["rows"]:
            print("    %5.0f m %4.0f deg dz %7.2f mm  %9.0f W  %5.1f %%" % (
                row["range_m"], row["elevation_deg"], row["dz_sub_mm"], row["source_W"], row["inband_pct"]))
    if args.po:
        out["V6_po"] = v6_po()
    save_json(out, ROOT / "validation" / "regular_gregorian.json")
    print("wrote validation/regular_gregorian.json")


if __name__ == "__main__":
    main()
