"""Scaled vector-PO check of a Phase 3 offset dual reflector at fixed focus (sub at its designed position).

Shrinking the antenna by s at the same wavelength, the range by s^2 and the transverse coordinates by s keeps the
aperture-to-rectenna Fresnel diffraction problem the same (D^2 / (lambda R) is unchanged), while the subreflector
becomes s times SMALLER in wavelengths, i.e. its diffraction - the effect GO misses - gets worse. So the GO+Fresnel
vs PO difference found at reduced scale is an upper bound on the error at full scale.

Compares, on a beam-normal grid covering the spot at each (scaled) range, the design tool's GO aperture field +
Fresnel integral against vector PO (horn E/H patterns, LHCP, exact radiation): normalised rms difference, the ratio
of the mean density over the central spot, and the ratio of the peaks.

With --moves, each operating row's subreflector move T (from design.json) is applied in both models, unchanged in
size: the aperture phase error of a sub move depends on T in wavelengths and on the angles, not on the scale, so the
scaled problem has the same defocus while the sub is s times smaller in wavelengths (an upper bound again).
Caveat: holding T fixed also makes the move 1/s times larger relative to the sub, so the feed illumination of the
sub is far more lopsided than at full scale. For the offset Cassegrain 35 m row at 55 kft (T = +201, -69 mm) the PO
deficit is 13.8 % at s = 0.25 and 7.7 % at s = 0.35 (mesh-converged), i.e. ~ s^-1.7, extrapolating to 1-2 % at
full scale (the deleted scratch tree work/session_2026-10-14/po_conv, in git history). A large-move row's scaled error is a loose bound, not a defect.

    python -m validation.phase3_scaled_po <design folder> <scale> [--moves] [ranges_m ...]
"""
import sys, json, math, time
import numpy as np
from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.horn import use
from reflector_design.beamdesign.nearfield import fresnel_map
from reflector_design.beamdesign.geometries import offset_gregorian as og
from reflector_design.beamdesign import designer, em


def main():
    folder, s = sys.argv[1], float(sys.argv[2])
    moves = "--moves" in sys.argv
    extra = [a for a in sys.argv[3:] if a != "--moves"]
    d = json.load(open(folder + "/design.json", encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    use(spec.horn_type, spec.feed_model)
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]) if d.get("choice") else None)
    g = og.OffsetGregorian(geo.D * s, info["clearance"] * s, geo.e, math.degrees(geo.g), geo.c * s, fp, geo.sigma, info["psie"])
    lam = em.cfg.lam
    rows = {round(r["range_m"], 1): r for r in d["operating"]}
    ranges = [float(x) for x in extra] or sorted(rows)
    print("full scale: D %.1f m (%.0f lam), sub %.1f lam | scaled x%.3g: D %.2f m (%.0f lam), sub %.1f lam"
          % (geo.D, geo.D / lam, geo.Ds_major / lam, s, g.D, g.D / lam, g.Ds_major / lam), flush=True)
    feed = po_dual.horn_feed(fp)
    for R in ranges:
        r = rows.get(round(R, 1), {})
        T = (r.get("sub_dx_mm", 0.0) / 1e3, 0.0, r.get("sub_dz_mm", 0.0) / 1e3) if moves else (0.0, 0.0, 0.0)
        field = g.aperture_field(T)
        Rs = R * s * s
        # spot size ~ max(D, lambda R / D) at full scale -> grid over +-0.75 of the larger, scaled by s
        half = 0.75 * max(geo.D, lam * R / geo.D) * s
        xs = list(g.H + np.linspace(-half, half, 41))
        ys = list(np.linspace(-half, half, 41))
        A = np.asarray(fresnel_map(*field, Rs, xs, ys))
        Xg, Yg = np.meshgrid(np.asarray(xs), np.asarray(ys), indexing="ij")
        pts = np.stack([Xg.ravel(), Yg.ravel(), np.full(Xg.size, g.z_ap + Rs)], axis=-1)
        t0 = time.time()
        E, H, Pf, n = po_dual.near_field(g, feed, "lhcp", pts, T)
        C = (0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf).reshape(Xg.shape)
        lossd = 10 ** (-d["loss_budget"]["items"][0]["loss_dB"] / 10) if d["loss_budget"]["items"][0]["item"] == "sub diffraction" else 1.0
        Ad = A * lossd                                # GO with the Table 8-4 diffraction factor, as the tool uses it
        core = A >= 0.5 * A.max()                     # the -3 dB spot
        def w3(M):
            """-3 dB width (m, full-scale units) along x through the peak, from the 41-point grid"""
            i, j = np.unravel_index(int(np.argmax(M)), M.shape)
            row_ = M[:, j] >= M[i, j] / 2
            return round((row_.sum()) * (xs[1] - xs[0]) / s, 1)
        print(json.dumps(dict(range_full_m=R, range_scaled_m=round(Rs, 2), sub_move_mm=[round(1e3 * T[0], 2), round(1e3 * T[2], 2)],
                              w3_GO_m=w3(Ad), w3_PO_m=w3(C),
                              rms_diff_pct=round(100 * float(np.sqrt(np.mean((C - Ad)[core] ** 2)) / np.mean(Ad[core])), 2),
                              mean_ratio_PO_over_GO=round(float(C[core].mean() / Ad[core].mean()), 4),
                              peak_ratio_PO_over_GO=round(float(C.max() / Ad.max()), 4),
                              po_samples="%d x %d" % (n["n_sub"], n["n_main"]), po_s=round(time.time() - t0, 1))), flush=True)


if __name__ == "__main__":
    main()
