"""Axial ratio of the recommended Phase 1-3 antennas: feed horn, aperture, and at the rectenna (every point, every range).

    python -m validation.polarisation_designs        (writes validation/polarisation_designs.json)

Phase 1: 0.7 m offset Gregorian (designs/phase1_20m_dual_fixed), 20 m: GO polarisation tracing + Fresnel, and the
         full vector PO with the horn aperture source (the reference at this size).
Phase 2: 5 m offset single (designs/v4_phase2_1x5m_160m_ground/offset), 160 m: GO tracing + Fresnel.
Phase 3: 35 m axisymmetric Cassegrain, 35 m offset Cassegrain, 35 m offset single at fixed focus, 55-75 kft:
         GO tracing + Fresnel (dishes of 600 lambda; the regime where GO is exact for polarisation).
Each also with a polariser defect of 0.5 and 1 dB on-axis AR, to show the hardware term.
"""
import json, math, pathlib, sys
import numpy as np

from reflector_design.beamdesign import designer, em, horn
REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO)); sys.path.insert(0, str(REPO / "validation"))
from reflector_design.beamdesign import polarisation as pol
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.nearfield import Rectenna
from reflector_design.beamdesign.geometries.common import case_values

out = {}


def stats(ar):
    ar = np.asarray(ar)
    return dict(mean=round(float(ar.mean()), 3), max=round(float(ar.max()), 3), p95=round(float(np.percentile(ar, 95)), 3),
                frac_below_3dB=round(float(np.mean(ar < 3.0)), 4))


def horn_stats(fp, cone_deg):
    th = np.arange(0, 60.01, 0.5)
    a = pol.feed_ar_db(fp, th)
    return dict(boresight=round(float(a[0]), 3), at_cone_edge=round(float(np.interp(cone_deg, th, a)), 3), cone_deg=round(cone_deg, 2),
                max_within_30deg=round(float(a[th <= 30].max()), 3), theta_where_AR_reaches_3dB=round(float(th[np.argmax(a >= 3.0)]), 1) if (a >= 3).any() else None)


def run_design(name, kind, geo, fp, spec, rect, field, cx, thmax, cone, sense=1):
    xs, ys = np.asarray(field[0]), np.asarray(field[1])
    res = dict(horn=horn_stats(fp, cone), rectenna={})
    for pol_ar in (0.0, 0.5, 1.0):
        w = pol.polariser(pol_ar)
        Q, hand, r = pol.aperture_ratio(kind, geo, fp, xs, ys, thmax, w=w, sense=sense)
        rows = []
        for case in spec.cases():
            ar, co, xp = pol.rectenna_ar(case_values, rect, field, Q, case, cx)
            s = stats(ar); s["range_m"] = round(case.R, 1); s["cross_dB_power_weighted"] = round(float(10 * np.log10(np.sum(xp) / np.sum(co))), 2)
            rows.append(s)
        res["rectenna"]["polariser_AR_%gdB" % pol_ar] = rows
        if pol_ar == 0.0:
            A = np.abs(np.asarray(field[2])) ** 2
            res["aperture_hand"] = hand
            res["aperture_cross_dB_power_weighted"] = round(float(10 * np.log10(np.sum(A * np.abs(Q) ** 2) / np.sum(A))), 2)
    print(name, json.dumps(res)[:700], flush=True)
    out[name] = res


# ---------------- Phase 1
from reflector_design.validation.phase1_dual_po import _setup
d, spec, geo, fp, rect, lossC, ua, po_dual, _em = _setup(str(REPO / "designs/phase1_20m_dual_fixed/offset_gregorian"))
lam = em.cfg.lam
T = (-1.67e-3, 0.0, 1.98e-3)                                # the PO trim of the recommended design
field = geo.aperture_field(T, n=160)
field = (np.asarray(field[0]), np.asarray(field[1]), np.asarray(field[2], complex), field[3])
thm = math.degrees(geo.theta_e) * 1.02
run_design("phase1_0.7m_offset_gregorian_20m", "offset_gregorian", geo, fp, spec, rect, field, geo.H, thm, math.degrees(geo.theta_e))
# PO reference at the rectenna (trimmed sub)
R = spec.cases()[0].R
X, Y = rect.points(geo.H, 0.0)
Xg, Yg = np.meshgrid(np.asarray(X), np.asarray(Y), indexing="ij")
pts = np.stack([Xg.ravel(), Yg.ravel(), np.full(Xg.size, geo.z_ap + R)], -1)
mask = np.asarray(rect.mask).ravel()
for pol_ar in (0.0, 0.5, 1.0):
    feed = po_dual.horn_feed(fp)
    if pol_ar == 0.0:
        E, H, Pf, _ = po_dual.near_field(geo, feed, "lhcp", pts, T, lam / 5, lam / 3, source="aperture", fp=fp)
        el, er = pol.cp_components(E[:, 0], E[:, 1])
        ar = pol.db(pol.ar_from_cp(el, er))[mask]
        out["phase1_0.7m_offset_gregorian_20m"]["PO_rectenna"] = dict(stats(ar), cross_dB_power_weighted=round(float(
            10 * np.log10(np.sum(np.abs(er[mask]) ** 2) / np.sum(np.abs(el[mask]) ** 2))), 2))
        print("phase1 PO", out["phase1_0.7m_offset_gregorian_20m"]["PO_rectenna"], flush=True)


# ---------------- Phase 2
def load(folder):
    dd = json.load(open(folder / "design.json", encoding="utf-8"))
    sp = Spec(**{k: v for k, v in dd["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(sp.freq_hz); horn.use(sp.horn_type, sp.feed_model)
    g, f_, info = designer._build(sp, dd["dish_diameter_m"], tuple(dd["choice"]))
    return dd, sp, g, f_, info


dd, sp2, g2, fp2, info2 = load(REPO / "designs/v4_phase2_1x5m_160m_ground/offset")
f2 = g2.aperture_field(fp2, 0.0, n=200, squint=True)
f2 = (np.asarray(f2[0]), np.asarray(f2[1]), np.asarray(f2[2], complex), f2[3])
cone2 = float(dd["choice"][0])
run_design("phase2_5m_offset_single_160m", "offset", g2, fp2, sp2, Rectenna.from_spec(sp2), f2, g2.H, cone2 * 1.05, cone2, sense=-1)

# ---------------- Phase 3
sys.path.insert(0, "" + str(REPO / "work/session_2026-10-14/sweep") + "")
import sweeplib as S
for name, ant, D, choice, sense in (("phase3_35m_cassegrain", "cassegrain", 35.0, ("kildal", 2.0, 22.0, 18.0, 0.12), 1),
                                    ("phase3_35m_offset_cassegrain", "offset_cassegrain", 35.0, (22.0, 16.0, 0.12), 1),
                                    ("phase3_35m_offset_single", "offset", 35.0, (22.0, 20.0, 0.12), -1)):
    c = S.Ctx(ant, D, choice)
    f = c.field()
    f = (np.asarray(f[0]), np.asarray(f[1]), np.asarray(f[2], complex), f[3])
    if ant == "cassegrain":
        cone = choice[2]
    elif ant == "offset":
        cone = choice[0]
    else:
        cone = math.degrees(c.geo.theta_e)
    run_design(name, ant, c.geo, c.fp, c.spec, c.rect, f, c.cx, cone * 1.05, cone, sense=sense)

json.dump(out, open(REPO / "validation/polarisation_designs.json", "w"), indent=1, default=float)
