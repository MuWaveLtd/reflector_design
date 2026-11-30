"""Independent cross-check of the physical-optics model used for the Phase 1 dual-reflector results.

Two separately written vector-PO implementations are compared on the same design, at fixed focus:
  A. beamdesign/po_dual.py      (stereographic sub mesh, horn mouth Huygens source `horn_aperture_source`)
  B. validation/po_subreflector.py (polar Gauss-Legendre sub/main quadrature, its own ApertureFeed "nf" source,
     its own radiation kernel) - written for the earlier subreflector-diffraction study, shares only the geometry.
and against the design tool (GO aperture field + Fresnel integral).

Checks:
 1. density per watt of horn power on the 1 m^2 rectenna cells: A vs B, and both vs GO + Fresnel;
 2. power bookkeeping: Poynting flux through a large plane at the range (A and B) divided by the feed power,
    against the feed power inside the GO sub cone (the GO intercept) - i.e. energy conservation of the PO chain;
 3. |E|^2 / 2 eta against the Poynting vector on the rectenna (the "local plane wave" density assumption).

    python -m validation.po_crosscheck designs/req_oct8/p1_200W_20m 20
"""
import json, math, sys, time
import numpy as np
from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.horn import use
from reflector_design.beamdesign.nearfield import fresnel_map, Rectenna
from reflector_design.beamdesign import designer, em
import reflector_design.validation.po_subreflector as P


def main():
    folder, R = sys.argv[1], float(sys.argv[2])
    d = json.load(open(folder + "/design.json", encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    use(spec.horn_type, spec.feed_model)
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]))
    lam = em.cfg.lam
    rect = Rectenna.from_spec(spec)
    X, Y = rect.points(geo.H, 0.0)
    Xg, Yg = np.meshgrid(np.asarray(X), np.asarray(Y), indexing="ij")
    mask = np.asarray(rect.mask)
    cells = np.stack([Xg.ravel(), Yg.ravel(), np.full(Xg.size, geo.z_ap + R)], axis=-1)
    half = 3.0 * max(1.0, lam * R / geo.D)                       # large plane: many beamwidths
    g = np.linspace(-half, half, 121)
    PX, PY = np.meshgrid(g, g, indexing="ij")
    plane = np.stack([geo.H + PX.ravel(), PY.ravel(), np.full(PX.size, geo.z_ap + R)], axis=-1)
    dA = (g[1] - g[0]) ** 2

    # A: po_dual, horn mouth source, LHCP, sub at the designed position
    t0 = time.time()
    feedA = po_dual.horn_feed(fp)
    EA, HA, PfA, nA = po_dual.near_field(geo, feedA, "lhcp", np.vstack([cells, plane]), (0.0, 0.0, 0.0), source="aperture", fp=fp)
    SA = 0.5 * np.real(np.cross(EA, np.conj(HA)))[:, 2] / PfA
    E2A = np.sum(np.abs(EA) ** 2, axis=-1) / (2 * po_dual.ETA) / PfA
    tA = time.time() - t0
    # B: po_subreflector (independent quadrature and source), CP sense +1
    t0 = time.time()
    sp, sn, sa = P.og_sub_mesh(geo, lam / 12)
    feedB = P.make_feed("nf", fp, geo.Fp, geo.feed_axis, 1)
    Ei, Hi = feedB.fields(sp)
    mp, mN = P.main_mesh(geo.f, geo.H, geo.D, lam / 3)
    _, Hm = P.radiate(mp, sp, J=(2 * np.cross(sn, Hi) * sa[:, None])[None])
    Jm = 2 * np.cross(mN, Hm[0])
    EB, HB = P.radiate(np.vstack([cells, plane]), mp, J=Jm[None])
    SB = P.poynting(EB[0], HB[0])[:, 2]                          # per W of the feed (ApertureFeed normalisation)
    tB = time.time() - t0
    nc = len(cells)
    # GO + Fresnel (the design tool), per W of the feed's co-polar power model
    xa, ya, A, h = geo.aperture_field()
    SG = np.asarray(fresnel_map(xa, ya, A, h, R, list(np.asarray(X)), list(np.asarray(Y)))).ravel()
    SGp = np.asarray(fresnel_map(xa, ya, A, h, R, list(geo.H + g), list(g))).ravel()

    m = mask.ravel()
    a, b, c = SA[:nc][m], SB[:nc][m], SG[m]
    rms = lambda u, v: float(np.sqrt(np.mean((u - v) ** 2)) / np.mean(v))
    cone = P.cone_fraction(fp, math.radians(info["theta0"]))
    out = dict(
        design=folder, D_m=geo.D, range_m=R, sub_lambda=round(geo.Ds_major / lam, 1),
        rectenna_mean_density_per_W=dict(PO_A=float(a.mean()), PO_B=float(b.mean()), GO_Fresnel=float(c.mean())),
        PO_A_vs_PO_B_rms_pct=round(100 * rms(a, b), 2), PO_A_over_PO_B_mean=round(float(a.mean() / b.mean()), 4),
        PO_A_vs_GO_rms_pct=round(100 * rms(a, c), 2), PO_A_over_GO_mean=round(float(a.mean() / c.mean()), 4),
        flux_through_plane_over_feed=dict(PO_A=round(float(SA[nc:].sum() * dA), 4), PO_B=round(float(SB[nc:].sum() * dA), 4),
                                          GO_Fresnel=round(float(SGp.sum() * dA), 4)),
        GO_intercept_feed_fraction_in_cone=round(float(cone), 4),
        poynting_vs_E2_max_pct=round(100 * float(np.max(np.abs(E2A[:nc][m] - a)) / a.max()), 3),
        plane_half_width_m=half, seconds=dict(A=round(tA, 1), B=round(tB, 1)))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
