"""Physics audit of the design model: GO aperture field + Fresnel integral, against
(B) the same GO aperture field with the exact Rayleigh-Sommerfeld (RS1) integral (isolates the Fresnel
    approximation), and
(C) vector physical optics: PO currents on the (moved) subreflector from the horn's E/H patterns, their exact
    field on the main dish, PO currents there, and the exact radiated field at the rectenna cells (no aperture
    plane, no GO, no Fresnel approximation; beamdesign.po_dual.near_field).

For each operating row of a saved design (range, sub move, horn power) it compares, on the rectenna cells:
  * the density pattern (normalised rms difference, peak ratio),
  * the in-band coverage at the design's horn power: A uses the design's full loss budget; B the same; C the budget
    without the Table 8-4 sub-diffraction item (PO contains the sub's diffraction) - so C - A tests both the shape
    and the diffraction allowance.

    python -m validation.physics_audit designs/v4_phase1_1m_5-25m_200W_dualmode_horn/offset_gregorian [...]
"""
import json, math, sys, time
import numpy as np
from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.horn import use as horn_use
from reflector_design.beamdesign.nearfield import Rectenna, fresnel_map
from reflector_design.beamdesign import designer, em


def rs_exact(xs, ys, A, h, R, X, Y):
    """Scalar Rayleigh-Sommerfeld (first kind) field of the aperture field A at (X[i], Y[j], z = R), normalised like
    the tool's Fresnel field (|u|^2 = density per W): u = (1 / 2 pi) sum A (R / r) (jk + 1/r) e^{-jk r} / r h^2,
    phase-referred by e^{jkR} / j."""
    k = em.cfg.k
    xs, ys, A = np.asarray(xs), np.asarray(ys), np.asarray(A, dtype=complex)
    Xa, Ya = np.meshgrid(xs, ys, indexing="ij")
    out = np.zeros((len(X), len(Y)), dtype=complex)
    for i, x in enumerate(X):
        for j, y in enumerate(Y):
            r = np.sqrt((x - Xa) ** 2 + (y - Ya) ** 2 + R * R)
            out[i, j] = np.sum(A * (R / r) * (1j * k + 1 / r) * np.exp(-1j * k * (r - R)) / r) * h * h / (2 * math.pi) / 1j
    return out


def coverage(d, p, lossf, rect):
    s = p * lossf * np.asarray(d)
    return float(np.mean((s >= rect.s_lo) & (s <= rect.s_hi)))


def audit(folder, rows=None, sub_step=None, main_step=None, quiet=False):
    d = json.load(open(folder + "/design.json", encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    horn_use(spec.horn_type, spec.feed_model)
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]) if d.get("choice") else None)
    rect = Rectenna.from_spec(spec)
    lb = d.get("loss_budget") or {}
    total = lb.get("total_db", lb.get("total_dB", 0.0))
    diff = next((it["loss_dB"] for it in lb.get("items", []) if it["item"] == "sub diffraction"), 0.0)
    lossA = 10 ** (-total / 10)
    lossC = 10 ** (-(total - diff) / 10)
    feed = po_dual.horn_feed(fp)
    out = []
    for r in d["operating"]:
        if rows is not None and round(r["range_m"], 3) not in rows:
            continue
        R = r["range_m"]
        p = r["horn_W"]
        single = spec.antenna == "offset"
        if single:                                  # offset single: horn slide d; rectenna on the squinted CP spot
            T = (r.get("horn_slide_mm", 0.0) / 1e3, 0.0, 0.0)
            yc = R * math.tan(geo.g["squint"])
            field = geo.aperture_field(fp, T[0])
        else:
            T = (r.get("sub_dx_mm", 0.0) / 1e3, 0.0, r.get("sub_dz_mm", 0.0) / 1e3)
            yc = 0.0
            field = geo.aperture_field(T)
        X, Y = rect.points(geo.H, yc)
        X, Y = list(X), list(Y)
        mA = np.asarray(fresnel_map(*field, R, X, Y))
        uB = rs_exact(*field, R, X, Y)
        mB = np.abs(uB) ** 2
        t0 = time.time()
        best = None
        for sgn in ((1, -1) if single else (1,)):   # PO squints physically: use the side its spot is on
            Xg, Yg = np.meshgrid(np.asarray(X), sgn * np.asarray(Y), indexing="ij")
            pts = np.stack([Xg.ravel(), Yg.ravel(), np.full(Xg.size, geo.z_ap + R)], axis=-1)
            if single:
                E, H, Pf, n = po_dual.single_near_field(geo, feed, "rhcp", pts, T[0], main_step)   # RHCP horn -> LHCP out
                n = dict(n, n_sub=0)
            else:
                E, H, Pf, n = po_dual.near_field(geo, feed, "lhcp", pts, T, sub_step, main_step)
            Sz = 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf
            if best is None or Sz.mean() > best[0].mean():
                best = (Sz, E, Pf, Xg.shape)
        Sz, E, Pf, shp = best
        mC = Sz.reshape(shp)
        mE = (np.sum(np.abs(E) ** 2, axis=-1) / (2 * po_dual.ETA) / Pf).reshape(shp)
        mask = np.asarray(rect.mask)
        a, b, c = mA[mask], mB[mask], mC[mask]
        nrm = lambda u, v: float(np.sqrt(np.mean((u - v) ** 2)) / np.mean(v))
        row = dict(range_m=R, sub_move_mm=(round(T[0] * 1e3, 1), round(T[2] * 1e3, 1)), horn_W=p,
                   tool_inband_pct=r["inband_pct"],
                   A_inband_pct=round(100 * coverage(a, p, lossA, rect), 1),
                   B_inband_pct=round(100 * coverage(b, p, lossA, rect), 1),
                   C_inband_pct=round(100 * coverage(c, p, lossC, rect), 1),
                   B_vs_A_rms_pct=round(100 * nrm(a, b), 2), C_vs_A_rms_pct=round(100 * nrm(a * lossA, c * lossC), 2),
                   C_over_A_mean=round(float(np.mean(c * lossC) / np.mean(a * lossA)), 4),
                   C_over_A_peak=round(float(np.max(c * lossC) / np.max(a * lossA)), 4),
                   poynting_vs_E2_pct=round(100 * float(np.max(np.abs(mE[mask] - c)) / np.max(c)), 2),
                   po_samples="%d x %d" % (n["n_sub"], n["n_main"]), po_s=round(time.time() - t0, 1))
        out.append(row)
        if not quiet:
            print(row, flush=True)
    return dict(design=folder, antenna=spec.antenna, D=d["dish_diameter_m"], lam=em.cfg.lam, diffraction_dB=diff,
                total_dB=total, rows=out)


if __name__ == "__main__":
    for f in sys.argv[1:]:
        res = audit(f)
        print(json.dumps(dict((k, v) for k, v in res.items() if k != "rows")))
