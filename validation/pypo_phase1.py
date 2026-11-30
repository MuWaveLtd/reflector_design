"""Phase 1 designs validated against PyPO at FULL scale (5.79 GHz, 0.8 m offset Gregorian, 5-25 m: no scale model).

For every operating row: the design's sub move and horn power, the rectenna's own 20 x 20 cells (1 m^2, normal to the
beam, centred on the aperture axis at z_ap + R). Three models on identical cells:
  design     the stored row (GO aperture field + Fresnel, loss budget incl. the Table 8-4 sub diffraction)
  PyPO       independent C++ PO: horn mouth field -> ellipsoid sub -> paraboloid -> rectenna (validation/pypo_crosscheck)
  package    beamdesign.po_dual.near_field (the same horn mouth field as source)
PO densities are Poynting z per feed watt x the loss budget WITHOUT its sub-diffraction item (PO contains diffraction)
x the row's horn_W, as validation/phase1_dual_po.py. Reported: in-band % (25-35 W/m^2), s_min, s_max, PyPO vs package.

    python -m validation.pypo_phase1      -> validation/pypo_phase1.json, validation/pypo_setup/pypo_phase1_*.png
"""
import json, os, time
import numpy as np
import matplotlib

from reflector_design.beamdesign import designer, em, horn
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reflector_design.validation import pypo_crosscheck as X
from reflector_design.beamdesign.pypo_link import pypo_single, POL_SINGLE
from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.nearfield import Rectenna

DESIGNS = {"offset Gregorian, dual-mode horn": "designs/v4_phase1_1m_5-25m_200W_dualmode_horn/offset_gregorian",
           "offset Gregorian, conical horn": "designs/v4_phase1_1m_5-25m_200W/offset_gregorian",
           "offset single, dual-mode horn": "designs/v4_phase1_1m_5-25m_200W_dualmode_horn/offset",
           "offset single, conical horn": "designs/v4_phase1_1m_5-25m_200W/offset"}
OUT = os.path.join("validation", "pypo_setup")


def load(folder):
    d = json.load(open(os.path.join(folder, "design.json"), encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    horn.use(spec.horn_type, spec.feed_model)
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]))
    lb = d["loss_budget"]                                  # single reflector: no sub-diffraction item, so lossC = the whole budget
    diff = sum(i["loss_dB"] for i in lb["items"] if i["item"] == "sub diffraction")
    return d, spec, geo, fp, 10 ** (-(lb["total_db"] - diff) / 10), diff


def metrics(S, lo, hi):
    return dict(inband_pct=round(100 * float(np.mean((S >= lo) & (S <= hi))), 1), s_min=round(float(S.min()), 2),
                s_max=round(float(S.max()), 2))


def po_settings(log):
    """PO-optimised rows from a validation/phase1_dual_po.py run (its JSON lines): {range: row}."""
    rows = [json.loads(l) for l in open(log, encoding="utf-8") if l.startswith("{")]
    return {r["range_m"]: r for r in rows}


def run(folder, settings=None):
    """settings: PO-optimised rows (po_settings) replacing each row's sub move and horn power; their claimed
    in-band / s_min / s_max become the reference ('design') column, and only their ranges are run."""
    d, spec, geo, fp, lossC, diff_db = load(folder)
    if settings:
        ops = []
        for r in d["operating"]:
            if r["range_m"] in settings:
                o = settings[r["range_m"]]
                ops.append(dict(r, sub_dx_mm=o["sub_dx_mm"], sub_dz_mm=o["sub_dz_mm"], horn_W=o["horn_W"],
                                inband_pct=o["inband_pct"], s_min=o["s_min"], s_max=o["s_max"]))
        assert len(ops) == len(settings), "PO settings for ranges the design does not have"
        d = dict(d, operating=ops)
    rect = Rectenna.from_spec(spec)
    Xc, Yc = (np.asarray(v) for v in rect.points(geo.H, 0.0))
    mask = np.asarray(rect.mask, bool)
    assert mask.all(), "expected a full square rectenna"
    rows = []
    single = spec.antenna == "offset"
    for r in d["operating"]:
        R = r["range_m"]
        assert abs(r["nf_x_mm"] / 1e3 - geo.H) < 1e-4 and abs(r["nf_z_mm"] / 1e3 - (geo.z_ap + R)) < 1e-3, "rectenna not where expected"
        if single:            # horn slide d; rectenna on the CP-squinted spot, on the side PO puts it (validation/physics_audit.py)
            dsl = r["horn_slide_mm"] / 1e3
            yc = r["nf_y_mm"] / 1e3
            best = None
            for sgn in (1, -1):
                Yg = np.asarray(rect.points(geo.H, sgn * yc)[1])
                s_py, pts = pypo_single(geo, fp, dsl, (Xc, Yg, geo.z_ap + R))
                if best is None or s_py.mean() > best[0].mean():
                    best = (s_py, pts, Yg)
            s_py, pts, Yc = best
            t0 = time.time()
            pol_s = POL_SINGLE                                 # RHCP horn: one reflection gives LHCP out (report/SQUINT_FIX.md)
            E, H, Pf, _ = po_dual.single_near_field(geo, po_dual.horn_feed(fp), pol_s, pts, dsl, source="aperture", fp=fp)
            Ef, Hf, Pff, _ = po_dual.single_near_field(geo, po_dual.horn_feed(fp), pol_s, pts, dsl)   # far-field point feed
            s_ff = 0.5 * np.real(np.cross(Ef, np.conj(Hf)))[:, 2] / Pff
            py = dict(secs=round(time.time() - t0, 1))
            T = (dsl, 0.0, 0.0)
        else:
            T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
            py = X.pypo_run(geo, fp, T, (Xc, Yc, geo.z_ap + R))
            pts = py["points"]
            s_py = py["poynting_z"] / X.ETA                    # PyPO carries H in units of E (eta H)
            E, H, Pf, _ = po_dual.near_field(geo, po_dual.horn_feed(fp), X.POL, pts, T, source="aperture", fp=fp)
            s_ff = None
        assert np.allclose(pts[:, :2], np.stack(np.meshgrid(Xc, Yc, indexing="ij"), -1).reshape(-1, 2), atol=1e-9), "PyPO grid != cells"
        s_bd = 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf
        k = lossC * r["horn_W"]
        Sp, Sb = s_py * k, s_bd * k
        rows.append(dict(range_m=R, horn_W=r["horn_W"], move_mm=[round(1e3 * T[0], 2), round(1e3 * T[2], 2)],
                         design=dict(inband_pct=r["inband_pct"], s_min=r["s_min"], s_max=r["s_max"]),
                         pypo=metrics(Sp, spec.s_lo, spec.s_hi), package_po=metrics(Sb, spec.s_lo, spec.s_hi),
                         pypo_vs_package_rms_pct=round(100 * float(np.sqrt(np.mean((Sp - Sb) ** 2)) / Sb.mean()), 2),
                         package_po_farfield_feed=None if s_ff is None else metrics(s_ff * k, spec.s_lo, spec.s_hi),
                         secs=py["secs"], S_pypo=Sp.reshape(len(Xc), len(Yc))))
        print(folder.split("/")[-2][:30], R, {k: rows[-1][k] for k in ("design", "pypo", "package_po", "pypo_vs_package_rms_pct", "secs")}, flush=True)
    return d, spec, geo, rows, Xc, Yc, diff_db


CASES = dict(DESIGNS)
CASES["offset Gregorian, dual-mode horn, PO-optimised sub moves"] = (DESIGNS["offset Gregorian, dual-mode horn"], "validation/phase1_dual_po_dualmode.log")
CASES["0.7 m Gregorian, 200 W, 20 m, PO-optimised (req_oct8)"] = ("designs/req_oct8/p1_200W_20m", "validation/phase1_dual_po_req20m.log")


def main():
    os.makedirs(OUT, exist_ok=True)
    out = dict(note=__doc__.split("\n\n")[0], designs={})
    fig, axes = plt.subplots(2, 3, figsize=(17, 9.5))
    for a, (lab, case) in zip(axes.ravel(), CASES.items()):
        folder, log = (case, None) if isinstance(case, str) else case
        d, spec, geo, rows, Xc, Yc, diff_db = run(folder, po_settings(log) if log else None)
        Rs = [r["range_m"] for r in rows]
        ref = "PO optimiser's own result" if log else "design (GO + Fresnel)"
        curves = [("design", "k-o", ref), ("package_po", "C0--s", "package PO (horn mouth currents)"), ("pypo", "C3:^", "PyPO (horn mouth currents)")]
        if rows[0]["package_po_farfield_feed"]:
            curves.append(("package_po_farfield_feed", "C2-.d", "package PO, far-field point feed"))
        for key, sty, name in curves:
            a.plot(Rs, [r[key]["inband_pct"] for r in rows], sty, ms=4, label=name)
        a.set_ylim(0, 102); a.set_xlabel("range (m)"); a.set_ylabel("cells in 25–35 W/m² (%)"); a.grid(alpha=0.3); a.legend(fontsize=7)
        a.set_title("%s, %.2f m\nPyPO vs package PO: %.2f–%.2f %% rms" % (lab, d["dish_diameter_m"],
                    min(r["pypo_vs_package_rms_pct"] for r in rows), max(r["pypo_vs_package_rms_pct"] for r in rows)), fontsize=9)
        for r in rows:
            r.pop("S_pypo")
        out["designs"][lab] = dict(folder=folder, settings=log or "design rows", table_8_4_sub_diffraction_dB=diff_db,
                                   mean_inband_pct={k: round(float(np.mean([r[k]["inband_pct"] for r in rows])), 1)
                                                    for k, _, _ in curves}, rows=rows)
        print(lab, out["designs"][lab]["mean_inband_pct"], flush=True)
    fig.suptitle("Phase 1 (5.79 GHz, 200 W, 1 m² rectenna): coverage at each case's settings, full scale", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "pypo_phase1_coverage.png"), dpi=130)
    json.dump(out, open(os.path.join("validation", "pypo_phase1.json"), "w"), indent=1)
    return out


if __name__ == "__main__":
    main()
