"""Independent cross-check of the package's vector PO with PyPO (Moerman et al., JOSS 2023; github.com/PyPO-dev/PyPO),
a separate C++ physical-optics code, on the recommended Phase 3 antenna (the 35 m offset Cassegrain) scaled down as in
validation/phase3_scaled_po.py (antenna x s, range x s^2, sub moves unchanged), with the row's own sub move.

Identical input, independent solvers:
  feed      the horn's mouth field (po_dual.horn_mouth_field, LHCP) sampled on PyPO's own mouth-plane grid; PyPO turns
            it into Huygens currents itself (BindBeam.calcCurrents 'full': J = n x H, M = -n x E, as the package).
            PyPO carries H in units of E (eta H, its EH output has Re(E x H*)/2 = eta |E|^2/2eta), so the mouth H given
            to it is z x E, not z x E / eta (with SI H its electric current is eta times too small and the feed
            radiates half the field)
  sub       PyPO hyperboloid from the moved foci (F + T, F' + T) and eccentricity; its rim is the package's rim
            (main-rim cone from the moved focus) fitted by PyPO's elliptical uv grid (fit residual reported)
  main      PyPO paraboloid, circular projected aperture (radius D/2, centre H) via the grid centre
  output    E on a beam-normal plane at the scaled range; density |E|^2 / 2 eta per feed watt, both codes, on the
            same points (PyPO's grid); plus the design tool's GO + Fresnel on those points
PyPO is not a dependency of the package: set PYPO_SRC to its src folder (built with CMake; see the session notes).
The PyPO model builders live in beamdesign/pypo_link.py (shared with the GUI).

    python -m validation.pypo_crosscheck [scale] [range_m ...]      -> validation/pypo_crosscheck.json
"""
import json, math, os, sys, time
import numpy as np

from reflector_design.beamdesign import po_dual  # noqa: E402
from reflector_design.beamdesign.spec import Spec                    # noqa: E402
from reflector_design.beamdesign.nearfield import fresnel_map        # noqa: E402
from reflector_design.beamdesign.geometries import offset_gregorian as og   # noqa: E402
from reflector_design.beamdesign.pypo_link import (System, frame, rim_points, fit_ellipse, add_sub, add_feed, pypo_run,   # noqa: E402,F401
                                  MM, ETA, POL, THREADS, pypo)
from reflector_design.beamdesign import designer, em, horn
pypo()                                              # puts PyPO on sys.path for scripts that import it directly

DESIGN = "designs/compare35_newphysics/offset_cassegrain"


def build(s):
    d = json.load(open(os.path.join(DESIGN, "design.json"), encoding="utf-8"))
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    horn.use(spec.horn_type, spec.feed_model)
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]))
    g = og.OffsetGregorian(geo.D * s, info["clearance"] * s, geo.e, math.degrees(geo.g), geo.c * s, fp, geo.sigma, info["psie"])
    return d, geo, g, fp


def xpol_db(E, core):
    """RHCP / LHCP power over the spot for propagation along +z (polarisation.cp_components)."""
    from reflector_design.beamdesign.polarisation import cp_components
    el, er = cp_components(E[:, 0], E[:, 1])
    return round(float(10 * np.log10(np.sum(np.abs(er[core]) ** 2) / np.sum(np.abs(el[core]) ** 2))), 2)


def compare(a, b, core):
    return dict(rms_diff_pct=round(100 * float(np.sqrt(np.mean((a - b)[core] ** 2)) / np.mean(b[core])), 2),
                mean_ratio=round(float(a[core].mean() / b[core].mean()), 4), peak_ratio=round(float(a.max() / b.max()), 4))


def main(s=0.25, ranges=None, write=True):
    d, geo, g, fp = build(s)
    lam = em.cfg.lam
    rows = {round(r["range_m"], 1): r for r in d["operating"]}
    ranges = ranges or [21652.6, 15592.8]
    out = dict(design=DESIGN, scale=s, pol=POL, pypo_version=__import__("PyPO").__version__, cases=[])
    for R in ranges:
        r = rows[round(R, 1)]
        T = (r["sub_dx_mm"] / 1e3, 0.0, r["sub_dz_mm"] / 1e3)
        Rs = R * s * s
        half = 0.75 * max(geo.D, lam * R / geo.D) * s
        xs = g.H + np.linspace(-half, half, 41)
        ys = np.linspace(-half, half, 41)
        py = pypo_run(g, fp, T, (xs, ys, g.z_ap + Rs))
        pts = py["points"]
        t0 = time.time()
        E, Hh, Pf, nn = po_dual.near_field(g, po_dual.horn_feed(fp), POL, pts, T, source="aperture", fp=fp)
        t_bd = round(time.time() - t0, 1)
        bd = np.sum(np.abs(E) ** 2, 1) / (2 * ETA) / Pf
        field = g.aperture_field(T)
        X = sorted(set(np.round(pts[:, 0], 9))); Y = sorted(set(np.round(pts[:, 1], 9)))
        A = np.asarray(fresnel_map(*field, Rs, X, Y))
        gox = {x: i for i, x in enumerate(X)}; goy = {y: j for j, y in enumerate(Y)}
        go = np.array([A[gox[round(p[0], 9)], goy[round(p[1], 9)]] for p in pts])
        core = py["dens"] >= 0.5 * py["dens"].max()
        case = dict(range_full_m=R, range_scaled_m=round(Rs, 2), sub_move_mm=[r["sub_dx_mm"], r["sub_dz_mm"]],
                    pypo_vs_beamdesign_PO=compare(py["dens"], bd, core), pypo_vs_GO_Fresnel=compare(py["dens"], go, core),
                    beamdesign_PO_vs_GO_Fresnel=compare(bd, go, core),
                    cross_pol_dB=dict(pypo=xpol_db(py["E"], core), beamdesign_PO=xpol_db(E, core)),
                    pypo_poynting_vs_E2=round(float(np.mean(py["poynting_z"][core] / py["dens"][core])), 4),
                    source_power_ratio_pypo_over_bd=round(py["p_src"] / Pf, 5),
                    pypo=dict(secs=py["secs"], n_sub=py["n_sub"], n_main=py["n_main"], sub_area_m2=round(py["sub_area_m2"], 4), rim_fit=py["rim_fit"]),
                    beamdesign=dict(secs=t_bd, n_sub=nn["n_sub"], n_main=nn["n_main"]))
        out["cases"].append(case)
        print(json.dumps(case), flush=True)
    if write:
        json.dump(out, open(os.path.join("validation", "pypo_crosscheck.json"), "w"), indent=1)
    return out


if __name__ == "__main__":
    a = sys.argv[1:]
    main(float(a[0]) if a else 0.25, [float(x) for x in a[1:]] or None)
