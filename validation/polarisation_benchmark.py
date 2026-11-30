"""Benchmarks for beamdesign.polarisation (axial ratio).

    python -m validation.polarisation_benchmark            (writes validation/polarisation_results.json)

P1  Ellipse algebra: Balanis Eqs. 2-66/2-67 (OA/OB) vs circular components (Milligan Sec. 1-11) vs Stokes V/I.
P2  AR <-> cross-polar level table (Milligan Sec. 1-11): AR 0.5, 1, 2, 3, 6 dB.
P3  CP horn AR(theta) from the code's TE11 aperture model vs the analytic TE11 patterns (Balanis Table 12.2 forms),
    and the balanced (Huygens) feed limit AR = 0 dB.
P4  Axisymmetric paraboloid (prime focus): a balanced feed gives zero aperture cross-polarisation; a real horn's
    aperture cross-pol equals its BOR1 cross-pol (E - H)/(E + H) at the mapped angle (Ludwig 1973; Balanis 15.4).
P5  Axisymmetric Cassegrain: same two properties through two reflections (equivalent-paraboloid principle).
P6  Offset paraboloid, balanced CP feed: pure CP aperture field (Chu and Turrin 1973) with a linear phase whose slope
    gives the beam squint of Milligan Eq. 8-48, sin(theta_s) = lambda sin(psi0) / (4 pi f).
P7  Offset Gregorian that meets the Mizugutch condition (Milligan Eqs. 8-85/8-86, Granet 2002): balanced linear feed
    gives no cross-polarisation and a balanced CP feed gives no squint.
P8  Phase 1 offset Gregorian: GO polarisation tracing + Fresnel vs full vector PO (horn aperture source) at the
    rectenna, 20 m.
"""
import json, math, pathlib, sys, time
import numpy as np

from reflector_design.beamdesign import em, horn
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from reflector_design.beamdesign import polarisation as pol
from scipy.special import j1, jvp


def rep(k, v):
    out[k] = v
    print(k, json.dumps(v, default=float)[:900])

# P4 / P5 axisymmetric reflectors


class _G:
    pass

# P6 offset paraboloid squint
from reflector_design.beamdesign.geometries import offset as offmod

# P7 Mizugutch offset Gregorian (Phase 1 design)
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from reflector_design.validation.phase1_dual_po import _setup

# P8 GO polarisation + Fresnel vs vector PO at the Phase 1 rectenna (20 m), sub at the design position
from reflector_design.beamdesign.geometries.common import case_values


def main():
    global out, v
    em.set_frequency(5.79e9)
    LAM, K = em.cfg.lam, em.cfg.k
    out = {}
    rng = np.random.default_rng(3)


    # P1
    ex = rng.normal(size=2000) + 1j * rng.normal(size=2000)
    ey = rng.normal(size=2000) + 1j * rng.normal(size=2000)
    a1 = pol.ar_from_xy(ex, ey); a2 = pol.ar_from_cp(*pol.cp_components(ex, ey)); a3 = pol.ar_from_stokes(ex, ey)
    special = {"LHCP x+jy": float(pol.db(pol.ar_from_xy(1, 1j))), "RHCP x-jy": float(pol.db(pol.ar_from_xy(1, -1j))),
               "linear": float(pol.ar_from_xy(1, 0)), "2:1 ellipse in phase quadrature": float(pol.ar_from_xy(2, 1j)),
               "equal amplitude, 45 deg phase": float(pol.ar_from_xy(1, np.exp(1j * math.pi / 4)))}
    rep("P1_ellipse_algebra", dict(max_rel_diff_OA_OB_vs_CP=float(np.max(np.abs(a1 / a2 - 1))),
                                   max_rel_diff_Stokes_vs_CP=float(np.max(np.abs(a3 / a2 - 1))), special=special,
                                   expected_45deg=float(1 / math.tan(math.pi / 8))))
    # equal amplitudes with phase delta: AR = cot(delta/2)  (Balanis Eq. 2-66 with Ex = Ey)

    # P2
    rows = []
    for ar_db, ref in ((0.5, -30.8), (1.0, -24.8), (2.0, -18.8), (3.0, -15.3), (6.0, -9.5)):
        x = pol.xpol_from_ar(10 ** (ar_db / 20))
        rows.append(dict(AR_dB=ar_db, cross_dB=round(20 * math.log10(x), 2), textbook_dB=ref,
                         back_to_AR_dB=round(float(pol.db(pol.ar_from_xpol(x))), 6)))
    rep("P2_AR_vs_crosspol", rows)

    # P3 horn
    x11 = 1.8412
    rows = []
    for a_lam in (0.8, 1.2, 2.0):
        fp = horn.FeedPattern(a_lam * LAM, 0.0, dth=0.25)
        th = np.arange(0, 60.01, 2.0)
        code = pol.feed_ar_db(fp, th)
        u = 2 * math.pi * a_lam * np.sin(np.radians(th)); u[0] = 1e-9
        Ea = j1(u) / u
        Ha = jvp(1, u) / (1 - (u / x11) ** 2)
        Ea, Ha = Ea / Ea[0], Ha / Ha[0]
        ana = pol.db(pol.ar_from_cp(Ea + Ha, Ea - Ha))                     # Huygens aperture (same obliquity both planes)
        Hg = Ha * np.cos(np.radians(th))
        ana_gp = pol.db(pol.ar_from_cp(Ea + Hg, Ea - Hg))                  # ground-plane form (Balanis Table 12.2)
        rows.append(dict(a_lambda=a_lam, theta_deg=list(th), code_AR_dB=[round(float(v), 3) for v in code],
                         analytic_AR_dB=[round(float(v), 3) for v in ana], analytic_groundplane_AR_dB=[round(float(v), 3) for v in ana_gp]))
    bal = pol.balanced_feed(horn.FeedPattern(1.2 * LAM, 0.0))
    rep("P3_horn_AR", dict(cases=rows, balanced_feed_max_AR_dB=float(np.max(pol.feed_ar_db(bal, np.arange(0, 60, 1.0))))))


    fp_real = horn.feed(32.0, 12.0, 0.12)
    for name, kind, g, thmax in (("P4_prime_focus", "prime", None, 60.0), ("P5_cassegrain", "cassegrain", None, 22.0)):
        if kind == "prime":
            g = _G(); g.f = 1.0
            fpr = fp_real
        else:
            from reflector_design.beamdesign.geometries.cassegrain import CassGeom
            g = CassGeom(10.0, 0.35, 22.0, 0.6)
            fpr = horn.feed(22.0, 14.0, 0.12)
        rb = pol.trace(kind, g, pol.balanced_feed(fpr), thmax)
        rr = pol.trace(kind, g, fpr, thmax)
        q_bal = np.abs(np.minimum(np.abs(rb["el"]), np.abs(rb["er"])) / np.maximum(np.abs(rb["el"]), np.abs(rb["er"])))
        co = np.where(np.abs(rr["el"]) > np.abs(rr["er"]), rr["el"], rr["er"]); xp = np.where(np.abs(rr["el"]) > np.abs(rr["er"]), rr["er"], rr["el"])
        th = rr["theta"]
        E = pol._interp_c(th, fpr.th, fpr.E); H = pol._interp_c(th, fpr.th, fpr.H)
        feed_ratio = np.abs(E - H) / np.abs(E + H)
        ap_ratio = np.abs(xp) / np.abs(co)
        lit = th <= min(thmax, 40.0)                       # inside the feed's main lobe (beyond its CP null the hand flips)
        ap_ratio, feed_ratio = ap_ratio[lit], feed_ratio[lit]
        rmax = float(np.max(np.hypot(rr["x"], rr["y"])))
        rep(name, dict(balanced_feed_max_cross_over_co=float(q_bal.max()),
                       real_horn_max_abs_diff_ratio=float(np.max(np.abs(ap_ratio - feed_ratio))),
                       real_horn_max_AR_dB_in_lobe=float(pol.db(pol.ar_from_xpol(ap_ratio.max()))), aperture_radius_m=rmax))
    geo, fp6, info = offmod.make(None, 0.8, (32.0, 12.0, 0.12))
    r = pol.trace("offset", geo, pol.balanced_feed(fp6), 32.0, n_th=80, n_ph=160, sense=-1)
    co = np.where(np.abs(r["el"]) > np.abs(r["er"]), r["el"], r["er"]); xp = np.where(np.abs(r["el"]) > np.abs(r["er"]), r["er"], r["el"])
    hand = "L" if np.sum(np.abs(r["el"])) > np.sum(np.abs(r["er"])) else "R"
    m = r["theta"] < 30.0
    A = np.stack([r["x"][m], r["y"][m], np.ones(m.sum())], -1)
    ph = np.angle(co[m] / co[m][np.argmin(r["theta"][m])])
    coef, *_ = np.linalg.lstsq(A, ph, rcond=None)
    resid = ph - A @ coef
    sq_go = math.degrees(math.asin(coef[1] / K)); sq_m = math.degrees(geo.g["squint"])
    r2 = pol.trace("offset", geo, pol.balanced_feed(fp6), 32.0, n_th=80, n_ph=160, sense=+1)
    co2 = np.where(np.abs(r2["el"]) > np.abs(r2["er"]), r2["el"], r2["er"])
    ph2 = np.angle(co2[m] / co2[m][np.argmin(r2["theta"][m])]); coef2, *_ = np.linalg.lstsq(A, ph2, rcond=None)
    rep("P6_offset_squint", dict(aperture_hand_for_RHCP_feed=hand, max_cross_over_co=float(np.max(np.abs(xp / co))),
                                 go_squint_deg=sq_go, opposite_feed_squint_deg=math.degrees(math.asin(coef2[1] / K)),
                                 milligan_8_48_deg=sq_m, ratio=sq_go / sq_m, phase_fit_rms_deg=float(np.degrees(np.std(resid)))))
    REPO = pathlib.Path(__file__).resolve().parents[1]
    d, spec, geo7, fp7, rect, lossC, ua, po_dual, _em = _setup(str(REPO / "designs/phase1_20m_dual_fixed/offset_gregorian"))
    thm = math.degrees(geo7.theta_e) * 1.02
    rb = pol.trace("offset_gregorian", geo7, pol.balanced_feed(fp7), thm)
    co = np.where(np.abs(rb["el"]) > np.abs(rb["er"]), rb["el"], rb["er"]); xp = np.where(np.abs(rb["el"]) > np.abs(rb["er"]), rb["er"], rb["el"])
    A = np.stack([rb["x"], rb["y"], np.ones(len(rb["x"]))], -1)
    ph = np.angle(co / co[np.argmin(rb["theta"])]); coef, *_ = np.linalg.lstsq(A, ph, rcond=None)
    # linear feed: x only (w = 0)
    rl = pol.trace("offset_gregorian", geo7, pol.balanced_feed(fp7), thm, w=0.0)
    el, er = rl["el"], rl["er"]
    exa, eya = (el + er) / math.sqrt(2), 1j * (el - er) / math.sqrt(2)     # back to x, y
    ludwig_cross = np.max(np.minimum(np.abs(exa), np.abs(eya)) / np.maximum(np.abs(exa), np.abs(eya)))
    # check the trace lands on the design's aperture circle
    rr_ = np.hypot(rb["x"] - geo7.H, rb["y"]); inside = rb["theta"] <= math.degrees(geo7.theta_e)
    rep("P7_mizugutch_offset_gregorian", dict(balanced_CP_max_cross_over_co=float(np.max(np.abs(xp / co))),
                                              balanced_CP_squint_deg=math.degrees(math.asin(coef[1] / K)),
                                              balanced_linear_max_cross_over_co=float(ludwig_cross),
                                              aperture_edge_radius_m=float(np.max(rr_[inside])), design_radius_m=geo7.D / 2))
    t0 = time.time()
    R = 20.0
    X, Y = rect.points(geo7.H, 0.0)
    Xg, Yg = np.meshgrid(np.asarray(X), np.asarray(Y), indexing="ij")
    pts = np.stack([Xg.ravel(), Yg.ravel(), np.full(Xg.size, geo7.z_ap + R)], -1)
    mask = np.asarray(rect.mask).ravel()
    feed = po_dual.horn_feed(fp7)
    Epo, Hpo, Pf, _n = po_dual.near_field(geo7, feed, "lhcp", pts, (0.0, 0.0, 0.0), LAM / 5, LAM / 3, source="aperture", fp=fp7)
    el_po, er_po = pol.cp_components(Epo[:, 0], Epo[:, 1])
    ar_po = pol.db(pol.ar_from_cp(el_po, er_po))[mask]
    field = geo7.aperture_field((0.0, 0.0, 0.0), n=160)
    xs, ys = np.asarray(field[0]), np.asarray(field[1])
    Q, hand, _ = pol.aperture_ratio("offset_gregorian", geo7, fp7, xs, ys, thm)
    case = spec.cases()[0]
    ar_go, co_go, xp_go = pol.rectenna_ar(case_values, rect, field, Q, case, geo7.H)
    rep("P8_phase1_GO_vs_PO", dict(range_m=R, aperture_hand=hand, PO_AR_dB_mean=float(ar_po.mean()), PO_AR_dB_max=float(ar_po.max()),
                                   GO_AR_dB_mean=float(np.mean(ar_go)), GO_AR_dB_max=float(np.max(ar_go)),
                                   PO_cross_dB_mean=float(10 * np.log10(np.mean(np.abs(er_po[mask]) ** 2) / np.mean(np.abs(el_po[mask]) ** 2))),
                                   GO_cross_dB_mean=float(10 * np.log10(np.mean(xp_go) / np.mean(co_go))), secs=time.time() - t0,
                                   PO_AR_dB_points=[round(float(v), 4) for v in ar_po], GO_AR_dB_points=[round(float(v), 4) for v in ar_go]))
    json.dump(out, open(pathlib.Path(__file__).with_name("polarisation_results.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
