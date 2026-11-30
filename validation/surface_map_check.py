"""Validation of the main-dish surface map (beamdesign/surface_map.py) in the design tool; report/SURFACE_MAPS.md.

  1 GO vs PO with a Zernike map, sub fixed: the map's density change by GO (aperture field + Fresnel) against vector
    PO (po_dual.near_field), on the Phase 1 0.8 m offset Gregorian at 10 m and on the 35 m offset Cassegrain scaled
    x1/6 (validation/phase3_scaled_po.py) at 70 kft
  2 the 35 m offset Cassegrain (designs/compare35_newphysics/offset_cassegrain) with a 2 mm rms defocus map through
    the design tool's own evaluation: required source power per altitude with the sub at the design settings
    (fixed) and with the tool's sub search (refocused), against report/TOLERANCES.md section 1

    python -m validation.surface_map_check     -> validation/surface_map_check.log (stdout)
"""
import json, math, time
import numpy as np
from reflector_design.beamdesign import surface_map
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.nearfield import fresnel_map
from reflector_design.beamdesign import designer, em, horn, po_dual

P1 = "designs/v4_phase1_1m_5-25m_200W_dualmode_horn/offset_gregorian"
P3 = "designs/compare35_newphysics/offset_cassegrain"
MAP1 = {"defocus": 2.0, "astigmatism 0": 1.5, "coma y": 1.5}


def load(folder, **over):
    d = json.load(open(folder + "/design.json", encoding="utf-8"))
    sd = dict(d["spec"], **over)
    spec = Spec(**{k: v for k, v in sd.items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    horn.use_physics("full")
    horn.use(spec.horn_type, spec.feed_model)
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]))
    return d, spec, geo, fp, info


def go_po(geo, fp, R, half, label, n=41):
    """GO aperture field + Fresnel against vector PO (horn E/H patterns, LHCP) on a beam-normal grid, sub fixed
    (T = 0: GO + Fresnel and PO agree there, report/PHYSICS_AUDIT_FULL.md Sec. 2), with and without MAP1."""
    T = (0.0, 0.0, 0.0)
    g = np.linspace(-half, half, n)
    X, Y = np.meshgrid(geo.H + g, g, indexing="ij")
    pts = np.stack([X.ravel(), Y.ravel(), np.full(X.size, geo.z_ap + R)], -1)
    feed = po_dual.horn_feed(fp)
    out = {}
    for name, mp in (("no map", None), ("map", surface_map.SurfaceMap(geo.D, geo.H, geo.f, zernike=MAP1))):
        geo.main_map = mp
        S_go = np.asarray(fresnel_map(*geo.aperture_field(T), R, list(geo.H + g), list(g))).ravel()
        E, H, Pf, _ = po_dual.near_field(geo, feed, "lhcp", pts, T)
        S_po = 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf
        out[name] = (S_go, S_po)
    geo.main_map = None
    core = out["no map"][0] >= 0.5 * out["no map"][0].max()
    print("%s, R %.1f m, map %s, -3 dB core of the unmapped spot:" % (label, R, MAP1))
    for name, (sg, sp) in out.items():
        print("  %-6s rms(PO - GO) / mean %.1f %%, mean PO/GO %.4f, peak PO/GO %.4f"
              % (name, 100 * float(np.sqrt(np.mean((sp - sg)[core] ** 2)) / sg[core].mean()), sp[core].mean() / sg[core].mean(),
                 sp.max() / sg.max()))
    (g0, p0), (g1, p1) = out["no map"], out["map"]
    print("  map / no map: mean over the core GO %.4f PO %.4f; peak GO %.4f PO %.4f"
          % (g1[core].mean() / g0[core].mean(), p1[core].mean() / p0[core].mean(), g1.max() / g0.max(), p1.max() / p0.max()))


def go_po_cases():
    d, spec, geo, fp, info = load(P1)
    go_po(geo, fp, 10.0, max(geo.D, em.cfg.lam * 10.0 / geo.D), "Phase 1 0.8 m offset Gregorian (sub %.1f lambda)" % (geo.Ds_major / em.cfg.lam))
    from reflector_design.beamdesign.geometries import offset_gregorian as og
    s = 1 / 6.0                       # validation/phase3_scaled_po.py: antenna x s, range x s^2, same Fresnel problem
    d, spec, geo, fp, info = load(P3)
    gs = og.OffsetGregorian(geo.D * s, info["clearance"] * s, geo.e, math.degrees(geo.g), geo.c * s, fp, geo.sigma, info["psie"])
    R = math.hypot(21336.0, 2000.0)
    go_po(gs, fp, R * s * s, 0.75 * max(geo.D, em.cfg.lam * R / geo.D) * s,
          "35 m offset Cassegrain scaled x1/6 (sub %.1f lambda), 70 kft" % (gs.Ds_major / em.cfg.lam))


def gain_vs_defocus():
    """Phase 1 0.8 m Gregorian boresight gain, GO (aperture_integral) and PO (patterns), against a pure defocus map."""
    d, spec, geo, fp, info = load(P1)
    lam = em.cfg.lam
    for dz in (0.0, -1.0, 1.0, -2.0, 2.0):
        geo.main_map = surface_map.SurfaceMap(geo.D, geo.H, geo.f, zernike={"defocus": dz}) if dz else None
        go = 10 * math.log10(4 * math.pi / lam ** 2 * abs(geo.aperture_integral()) ** 2)
        po = po_dual.patterns(geo, po_dual.horn_feed(fp), "lhcp", cuts_deg=(0.0,), theta_max_deg=1.0, n_theta=21)["peak_dBi"]
        print("Phase 1 gain, defocus %+g mm: GO %.3f dBic, PO %.3f dBic" % (dz, go, po))
    geo.main_map = None


def p3(dz_mm=2.0):
    from reflector_design.beamdesign.geometries import offset_cassegrain as oc
    out = {}
    for name, over in (("nominal", {}), ("defocus %g mm" % dz_mm, dict(main_surface_zernike={"defocus": dz_mm}))):
        d, spec, geo, fp, info = load(P3, **over)
        t0 = time.time()
        ev = oc.evaluate(spec, geo, fp, info, refine=True)
        fixed = fixed_rows(spec, geo, fp, info, d["operating"])
        out[name] = (ev, fixed)
        print("%s: evaluate %.0f s; eta %.4f; main surface item: %s" % (name, time.time() - t0, ev["eta"], ev["budget"]["items"][1]["note"]))
    (e0, f0), (e1, f1) = out.values()
    print("alt_kft  P0_kW  fixed_kW (x) in-band %  refocused_kW (x) in-band %  sub (dx, dz) mm design -> refocused")
    for r0, r1, a, b in zip(e0["rows"], e1["rows"], f0, f1):
        print("%5.0f  %7.2f  %7.2f (%.3f) %5.1f  %7.2f (%.3f) %5.1f   (%.1f, %.1f) -> (%.1f, %.1f)"
              % (r0["altitude_m"] / 304.8, r0["source_W"] / 1e3, b[0] / 1e3, b[0] / a[0], b[1], r1["source_W"] / 1e3,
                 r1["source_W"] / r0["source_W"], r1["inband_pct"], r0["sub_dx_mm"], r0["sub_dz_mm"], r1["sub_dx_mm"], r1["sub_dz_mm"]))
    print("required source power (max over altitudes): nominal %.2f kW, map %.2f kW (x %.3f)"
          % (max(r["source_W"] for r in e0["rows"]) / 1e3, max(r["source_W"] for r in e1["rows"]) / 1e3,
             max(r["source_W"] for r in e1["rows"]) / max(r["source_W"] for r in e0["rows"])))


def scan55(dz_mm=2.0):
    """55 kft with the defocus map: settings near the design's own shifted along the walk-free axis (the tool's
    coarse grid misses this narrow feasible valley, see report/SURFACE_MAPS.md)."""
    from reflector_design.beamdesign.geometries import offset_gregorian as og
    d, spec, geo, fp, info = load(P3, main_surface_zernike={"defocus": dz_mm})
    s = Spec(**dict(spec.to_dict(), fixed_focus=True))
    for dx, dz in [(-325, 112), (-400, 140), (-450, 155), (-505, 145), (-505, 175), (-505, 205), (-560, 195)]:
        r = og.evaluate(s, _Shifted(geo, (dx / 1e3, 0.0, dz / 1e3)), fp, info)["rows"][0]
        print("55 kft, defocus %g mm, sub (%d, %d) mm: %.2f kW, in band %.1f %%" % (dz_mm, dx, dz, r["source_W"] / 1e3, r["inband_pct"]))


def fixed_rows(spec, geo, fp, info, saved_rows):
    """Source power per case with the sub at the saved design settings, scored as evaluate scores (fixed focus)."""
    from reflector_design.beamdesign.geometries import offset_gregorian as og
    from reflector_design.beamdesign.geometries.common import cases_for
    s = Spec(**dict(spec.to_dict(), fixed_focus=True))
    out = []
    for case, r in zip(cases_for(spec, None), saved_rows):
        T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
        ev = og.evaluate(s, _Shifted(geo, T), fp, info, distances=None)
        x = next(x for x in ev["rows"] if abs(x["range_m"] - round(case.R, 1)) < 0.2)
        out.append((x["source_W"], x["inband_pct"]))
    return out


class _Shifted:
    """geo with its 'design position' at T: evaluate's fixed-focus setting T = 0 then means the sub at T."""
    def __init__(self, geo, T):
        self._g, self._T = geo, T

    def __getattr__(self, k):
        return getattr(self._g, k)

    def __setattr__(self, k, v):
        if k in ("_g", "_T"):
            object.__setattr__(self, k, v)
        else:
            setattr(self._g, k, v)

    def aperture_field(self, T=(0.0, 0.0, 0.0), **kw):
        return self._g.aperture_field(tuple(a + b for a, b in zip(T, self._T)), **kw)


if __name__ == "__main__":
    go_po_cases()
    gain_vs_defocus()
    p3()
    scan55()
