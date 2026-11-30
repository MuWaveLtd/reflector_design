"""Phase 1 re-plan: does a scaled replica of the Phase 3 35 m offset Cassegrain reproduce the Phase 3 beam?

Replica: the Phase 3 geometry scaled by s = D / 35 m at the same wavelength, the same horn, the range scaled by s^2
(the Fresnel number is unchanged) and the Phase 3 sub moves unchanged in mm (the aperture phase error of a move
depends on T / lambda, not on the scale). For each Phase 3 operating row it compares, on the same grid in units of D
(u = x / D, v = y / D, +-0.9):
  P3 GO   full-scale GO aperture field + Fresnel (the Phase 3 design model; full-scale PO agrees to 1-2 %,
          designs/compare35_newphysics/fullscale_po_oc.log)
  P1 PO   vector PO of the replica (horn mouth field, LHCP, exact radiation): what a Phase 1 test would measure
  P1 GO   GO + Fresnel of the replica (isolates the sub's diffraction: PO vs GO at Phase 1 size)
Densities are compared as S s^2 (at fixed N the density per watt scales as 1/D^2). Reported: rms difference over the
-3 dB core of the P3 map, the ratio of means there, and the best in-band share (25-40 W/m^2) along the wing line
(v = 0, |u| <= 0.5: the wing span is ~D) with the source power that gives it, P1 / s^2 for comparison with P3.
Normal incidence and no wing chord: the slant geometry's cos(psi) factor (0.99) and the 0.95 m chord are left out.

    python -m validation.phase1_replan_similarity 2 3   > validation/phase1_replan_similarity.log
"""
import sys, json, math, time
import numpy as np
from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.horn import use
from reflector_design.beamdesign.nearfield import fresnel_map
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign import designer, em

P3 = "designs/compare35_newphysics/offset_cassegrain"
U = np.linspace(-0.9, 0.9, 37)


def best_inband(S, lo=25.0, hi=40.0):
    """(best fraction of S*p in [lo, hi], the p that gives it (least such p)) over a fine log grid of p."""
    ps = np.exp(np.linspace(math.log(lo / S.max()) - 0.01, math.log(hi / max(S.min(), S.max() * 1e-4)), 4000))
    f = np.array([np.mean((S * p >= lo) & (S * p <= hi)) for p in ps])
    i = int(np.argmax(f))
    return float(f[i]), float(ps[i])


def main():
    Ds = [float(a) for a in sys.argv[1:]] or [2.0, 3.0]
    d = json.load(open(P3 + "/design.json", encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    use(spec.horn_type, spec.feed_model)
    lam = em.cfg.lam
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]))
    feed = po_dual.horn_feed(fp)
    wing = np.abs(U) <= 0.5
    j0 = len(U) // 2
    ref = {}
    for r in d["operating"]:                                   # Phase 3 reference maps (GO + Fresnel, full scale)
        T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
        ref[r["range_m"]] = np.asarray(fresnel_map(*geo.aperture_field(T), r["range_m"], list(geo.H + U * geo.D), list(U * geo.D)))
    for D in Ds:
        s = D / geo.D
        g = og.OffsetGregorian(D, info["clearance"] * s, geo.e, math.degrees(geo.g), geo.c * s, fp, geo.sigma, info["psie"])
        print("replica D %.2f m (s %.4f): sub %.1f lam, blockage %s" % (D, s, g.Ds_major / lam, og.clearance_issues(g, fp) or "clear"), flush=True)
        for r in d["operating"]:
            T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
            R1 = r["range_m"] * s * s
            S3 = ref[r["range_m"]]
            xs, ys = list(g.H + U * D), list(U * D)
            G1 = np.asarray(fresnel_map(*g.aperture_field(T), R1, xs, ys)) * s * s
            Xg, Yg = np.meshgrid(np.asarray(xs), np.asarray(ys), indexing="ij")
            pts = np.stack([Xg.ravel(), Yg.ravel(), np.full(Xg.size, g.z_ap + R1)], axis=-1)
            t0 = time.time()
            E, H, Pf, n = po_dual.near_field(g, feed, "lhcp", pts, T, source="aperture", fp=fp)
            C1 = (0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf).reshape(Xg.shape) * s * s
            core = S3 >= 0.5 * S3.max()

            def cmp(M):
                return dict(rms_pct=round(100 * float(np.sqrt(np.mean((M - S3)[core] ** 2)) / S3[core].mean()), 1),
                            mean_ratio=round(float(M[core].mean() / S3[core].mean()), 3))
            f3, p3 = best_inband(S3[wing, j0])
            f1, p1 = best_inband(C1[wing, j0])
            print(json.dumps(dict(range_P3_m=round(r["range_m"]), range_P1_m=round(R1, 2), move_mm=[r["sub_dx_mm"], r["sub_dz_mm"]],
                                  move_over_sub_pct=round(100 * math.hypot(T[0], T[2]) / g.Ds_major),
                                  P1_PO_vs_P3=cmp(C1), P1_GO_vs_P3=cmp(G1), P1_PO_vs_P1_GO_rms_pct=round(100 * float(np.sqrt(np.mean((C1 - G1)[core] ** 2)) / G1[core].mean()), 1),
                                  wing_line_inband_pct=dict(P3_GO=round(100 * f3, 1), P1_PO=round(100 * f1, 1)),
                                  horn_W_for_it=dict(P3=round(p3), P1=round(p1 * s * s, 1), P1_over_s2=round(p1)),
                                  po_s=round(time.time() - t0, 1))), flush=True)


if __name__ == "__main__":
    main()
