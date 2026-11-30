"""Link to PyPO (Moerman et al., JOSS 2023; github.com/PyPO-dev/PyPO), an independent C++ physical-optics code.

PyPO is optional. It is found through PYPO_SRC (its built src folder) or as an installed package; without it the rest
of beamdesign is unaffected and available() says why.

What it is used for (validation/PYPO_ASSESSMENT.md):
  geometry(folder)   PyPO's own surface grids of a design (horn mouth, sub, main) plus a GO ray fan, for a 3-D view
  estimate(folder)   source-target pairs and run time of a full-scale PyPO run of every operating case
  run(folder)        every operating case through PyPO and through the package PO (the same horn mouth currents),
                     on the design's own rectenna map points, against the design's GO + Fresnel map

Rules (from the validation work):
  * full scale only: a scale model keeps sub moves and the horn at full size and distorts the spot
  * the source is the horn's mouth field (po_dual.horn_mouth_field), never a point feed: Phase 1 dishes sit in the
    horn's near field
  * PO densities use the loss budget without its sub-diffraction item (PO contains diffraction) and the case's surface
    factor (level rectenna: the beam-plane density x cos^(1+q) psi; the rectenna is never tilted)
  * free space only: ground reflection (Phase 2 multipath) is outside PyPO
  * PyPO carries H in units of E (eta H): the mouth H given to it is z x E, and its Poynting vector is divided by eta
  * PyPO's ellipsoid is one sheet (z > 0 over its local xy plane): the frame is set so the sub lies on it; its
    xy-grid ellipsoid area element is wrong (|grad F| dx dy), so only uv grids are used
"""
import json, math, os, sys, time
import numpy as np
from . import po_dual
from . import designer
from . import em
from . import horn
from .spec import Spec
from .writer import FT_M

MM = 1e3
ETA = po_dual.ETA
POL = "lhcp"                # horn sense, offset duals (two reflections keep it: LHCP out)
POL_SINGLE = "rhcp"         # horn sense, offset single (one reflection reverses it: LHCP out; offset.describe)
THREADS = os.cpu_count() or 4
PAIRS_PER_S = 6e7           # PyPO source-target pairs per second on 12 CPU threads (measured on the 35 m cross-check)
WORKER_START_S = 3.0                         # the GUI's job process: interpreter, numpy/Numba and PyPO imports
CASE_SETUP_S = dict(dual=2.0, single=0.5)   # fixed set-up per case (rim fit, horn currents, package PO), measured
RESULTS = "pypo"            # sub-folder of a design: geometry.json, results.json
RIM_BISECTIONS = 50        # rim_points: bisection steps on the feed angle
MAX_MAP = 101               # at most this many map points per axis (the design map is strided)

KIND = {"offset_gregorian": "dual", "offset_cassegrain": "dual", "offset": "single"}
WHY_NOT = {
    "cassegrain": "axisymmetric Cassegrain: the sub and the raised horn block the main beam, and PyPO has no blockage",
    "cassegrain_vertex": "axisymmetric Cassegrain: the sub blocks the main beam, and PyPO has no blockage",
    "gregorian": "regular Gregorian: the sub and the horn block the main beam, and PyPO has no blockage "
                 "(beamdesign.po_dual runs on its unblocked on-axis geometry, validation/REGULAR_GREGORIAN.md)",
    "ring_focus": "ring-focus Gregorian: axisymmetric with central blockage, and its displaced-axis surfaces are not PyPO quadrics",
    "cassegrain_shaped": "shaped reflectors: PyPO has quadric surfaces only",
    "offset_fanbeam": "the fan-beam feed is idealised (no horn mouth field to give PyPO)",
}

_mods = None


def pypo():
    """PyPO modules, imported once; {'error': ...} when it cannot be imported."""
    global _mods
    if _mods is None:
        src = os.environ.get("PYPO_SRC", r"D:\PyPO-src\src")
        if os.path.isdir(src) and src not in sys.path:
            sys.path.insert(0, src)
        try:
            import PyPO
            from PyPO.System import System
            import PyPO.PyPOTypes as PTypes
            import PyPO.BindBeam as BBeam
            _mods = dict(System=System, PTypes=PTypes, BBeam=BBeam, version=getattr(PyPO, "__version__", "?"))
        except Exception as exc:                          # not installed, not built, DLLs missing
            _mods = dict(error="%s: %s" % (type(exc).__name__, exc))
    return _mods


def available():
    m = pypo()
    return "System" in m, m.get("error"), m.get("version")


def System(**kw):
    return pypo()["System"](**kw)


# ----------------------------------------------------------------------------- geometry helpers
def frame(g):
    """Feed frame (xf, yf, zf) of a dual's feed axis (po_dual.feed_frame)."""
    return po_dual.feed_frame(g.feed_axis)


def single_frame(geo):
    """Feed frame of an offset single reflector (feed axis geo.u)."""
    return po_dual.feed_frame(geo.u)


def rim_points(g, n=360):
    """The package's sub rim at T = 0: on each feed azimuth, the feed angle where the PO 'inside' test switches
    (bisection, all n azimuths at once). Returns (n, 3) points on the sub."""
    xf, yf, zf = frame(g)
    F = np.array(g.F, float); u0 = np.array(g.u0, float)
    ph = np.linspace(0, 2 * math.pi, n, endpoint=False)
    radial = np.cos(ph)[:, None] * xf + np.sin(ph)[:, None] * yf          # (n, 3) transverse unit vectors

    def direction(th):
        return np.cos(th)[:, None] * zf + np.sin(th)[:, None] * radial

    def inside(th):
        X, _ = po_dual.sub_hit(g, direction(th))
        a0 = X - F
        with np.errstate(invalid="ignore"):
            return np.isfinite(X[:, 0]) & (-g.sigma * (a0 @ u0) / np.linalg.norm(a0, axis=1) >= math.cos(g.psie))
    lo, hi = np.zeros(n), np.full(n, 2 * g.theta_e)
    for _ in range(RIM_BISECTIONS):
        mid = (lo + hi) / 2
        ok = inside(mid)
        lo, hi = np.where(ok, mid, lo), np.where(ok, hi, mid)
    return po_dual.sub_hit(g, direction(lo))[0]


def fit_ellipse(x, y):
    """Least-squares conic fit -> centre, semi-axes (short, long), angle of the short axis (rad)."""
    D = np.stack([x * x, x * y, y * y, x, y, np.ones_like(x)], 1)
    A, B, C, Dd, E, Fc = np.linalg.svd(D)[2][-1]
    M = np.array([[A, B / 2], [B / 2, C]])
    c = np.linalg.solve(2 * M, [-Dd, -E])
    k = -(Fc + Dd * c[0] / 2 + E * c[1] / 2)
    w, V = np.linalg.eigh(M / k)
    ax = 1 / np.sqrt(w)                                      # eigh: ascending w -> descending axes
    i_s = int(np.argmin(ax))
    return c, float(ax.min()), float(ax.max()), float(math.atan2(V[1, i_s], V[0, i_s]))


def add_sub(sysm, g, el, rim):
    """Hyperboloid (Cassegrain, e > 1) or ellipsoid (Gregorian, e < 1) sub from its foci; rim: the sub's rim points (mm).
    Hyperboloid: PyPO's flipped sheet, as placed by its focus mode. Ellipsoid: PyPO generates the sheet z > 0 over its
    local xy plane, and a near-spherical offset sub (Phase 1: e 0.32) straddles the equator normal to the focal axis, so
    the frame is set here: local x on the focal axis (orient 'x': semi-axes a, b, b), local z towards the rim's centroid
    (the sub is then one graph over local xy); normals flipped to face the foci. (PyPO's xy-grid ellipsoid area element
    is |grad F| dx dy, not the surface Jacobian: use uv grids only.)"""
    if g.e > 1:
        sysm.addHyperbola(dict(el, flip=True))
        return
    sysm.addEllipse(dict(el, orient="x", flip=True))
    f1, f2 = np.asarray(el["focus_1"], float), np.asarray(el["focus_2"], float)
    c0, ex = (f1 + f2) / 2, (f1 - f2) / np.linalg.norm(f1 - f2)
    p = rim.mean(0) - c0
    ez = p - (p @ ex) * ex; ez /= np.linalg.norm(ez)
    M = np.eye(4)
    M[:3, 0], M[:3, 1], M[:3, 2], M[:3, 3] = ex, np.cross(ez, ex), ez, c0
    sysm.system[el["name"]]["transf"] = M


def _place_mouth(sysm, name, zf, origin):
    beta = math.degrees(math.atan2(zf[0], zf[2]))
    sysm.rotateGrids(name, np.array([0.0, beta, 0.0]), pivot=np.zeros(3))
    sysm.translateGrids(name, np.asarray(origin, float) * MM)


def add_feed(sysm, fp, phase_centre, xf, yf, zf, pol=POL):
    """Horn mouth plane (the package's mouth position: phase centre + pc along the feed axis) carrying the horn's mouth
    field (po_dual.horn_mouth_field) as PyPO currents 'src'. Returns the feed power (W)."""
    m = pypo()
    lam = em.cfg.lam
    k_mm = 2 * math.pi / (lam * MM)
    a = fp.a
    n = int(2 * a / (lam / 10)) | 1
    sysm.addPlane(dict(name="mouth", gmode="xy", lims_x=np.array([-a, a]) * MM, lims_y=np.array([-a, a]) * MM, gridsize=np.array([n, n])))
    origin = np.asarray(phase_centre, float) + fp.pc * zf
    _place_mouth(sysm, "mouth", zf, origin)
    gr = sysm.generateGrids("mouth")
    nrm = np.stack([gr.nx, gr.ny, gr.nz], -1)
    assert np.allclose(nrm, zf, atol=1e-9), "mouth plane normal is not the feed axis"
    P = np.stack([gr.x, gr.y, gr.z], -1) / MM - origin
    ex, ey = po_dual.horn_mouth_field(fp, P @ xf, P @ yf, pol)
    E = ex[..., None] * xf + ey[..., None] * yf
    H = np.cross(zf, E)                      # PyPO's convention: H in units of E (eta H), as its own EH output
    flds = m["PTypes"].fields(E[..., 0], E[..., 1], E[..., 2], H[..., 0], H[..., 1], H[..., 2])
    flds.setMeta("mouth", k_mm)
    cur = m["BBeam"].calcCurrents(flds, sysm.system["mouth"], "full")
    cur.setMeta("mouth", k_mm)
    sysm.fields["src"], sysm.currents["src"] = flds, cur
    return float(np.sum(np.sum(np.abs(E) ** 2, -1) / (2 * ETA) * gr.area) / 1e6)       # area in mm^2


def sub_layout(g, sysm):
    """The sub's uv-grid outline in PyPO's frame: fitted rim ellipse (centre, short/long semi-axes, angle, eccentricity,
    fit residual in lambda) and the rim points (mm)."""
    lam = em.cfg.lam
    F, Fq = np.array(g.F, float), np.array(g.Fp, float)
    rim = rim_points(g) * MM
    add_sub(sysm, g, dict(name="sub0", pmode="focus", gmode="uv", focus_1=F * MM, focus_2=Fq * MM, ecc=float(g.e),
                          lims_u=np.array([0.0, 1.0]), lims_v=np.array([0.0, 360.0]), gridsize=np.array([3, 3])), rim)
    Minv = np.linalg.inv(sysm.system["sub0"]["transf"])
    sysm.removeElement("sub0")
    loc = (Minv @ np.c_[rim, np.ones(len(rim))].T).T[:, :3]
    assert np.all(loc[:, 2] > 0), "sub rim is not on the sheet PyPO generates (local z > 0)"
    c, s_ax, l_ax, ang = fit_ellipse(loc[:, 0], loc[:, 1])
    ecc_uv = math.sqrt(1 - (s_ax / l_ax) ** 2)
    rel = loc[:, :2] - c
    v = np.arctan2(rel[:, 1], rel[:, 0]) - ang
    r_fit = s_ax / np.sqrt(1 - ecc_uv ** 2 * np.sin(v) ** 2)
    res = float(np.max(np.abs(np.hypot(rel[:, 0], rel[:, 1]) - r_fit)) / (lam * MM))
    return dict(c=c, s_ax=s_ax, l_ax=l_ax, ang=ang, ecc_uv=ecc_uv, residual_lambda=res, rim=rim)


def add_dual(sysm, g, T, lay, sub_grid, main_grid):
    """Sub (moved rigidly by T, m) and main dish of an offset dual, with the given uv grid sizes."""
    F, Fq = np.array(g.F, float), np.array(g.Fp, float)
    T = np.asarray(T, float)
    add_sub(sysm, g, dict(name="sub", pmode="focus", gmode="uv", focus_1=(F + T) * MM, focus_2=(Fq + T) * MM,
                          ecc=float(g.e), lims_u=np.array([0.0, lay["s_ax"]]), lims_v=np.array([0.0, 360.0]), ecc_uv=lay["ecc_uv"],
                          rot_uv=math.degrees(lay["ang"]), gcenter=np.array(lay["c"][:2]), gridsize=np.array(sub_grid)), lay["rim"] + T * MM)
    add_main(sysm, g, main_grid)


def add_main(sysm, g, main_grid):
    sysm.addParabola(dict(name="main", pmode="focus", gmode="uv", vertex=np.zeros(3), focus_1=np.array([0.0, 0.0, g.f * MM]),
                          lims_u=np.array([0.0, g.D / 2 * MM]), lims_v=np.array([0.0, 360.0]), gcenter=np.array([g.H * MM, 0.0]),
                          gridsize=np.array(main_grid)))


def po_grids(g, lay=None, sub_div=5, main_div=3):
    """PO sampling: lambda/sub_div on the sub, lambda/main_div on the main dish (the validated defaults)."""
    lam = em.cfg.lam
    stepm = lam * MM / main_div
    D = g.D * MM
    main = [int(D / 2 / stepm) + 2, int(math.pi * D / stepm) + 4]
    if lay is None:
        return None, main
    step = lam * MM / sub_div
    return [int(lay["l_ax"] / step) + 2, int(2 * math.pi * lay["l_ax"] / step) + 4], main


def _observe(sysm, chain, xs, ys, z):
    """Run the PO chain (target names in order, from 'src') and return E, H and the points on an xy plane at z (m)."""
    sysm.addPlane(dict(name="obs", gmode="xy", lims_x=np.array([xs[0], xs[-1]]) * MM, lims_y=np.array([ys[0], ys[-1]]) * MM,
                       gridsize=np.array([len(xs), len(ys)])))
    sysm.translateGrids("obs", np.array([0.0, 0.0, z * MM]))
    src = "src"
    for t in chain:
        sysm.runPO(dict(t_name=t, s_current=src, mode="JM", name_JM="JM_" + t, device="CPU", nThreads=THREADS))
        src = "JM_" + t
    sysm.runPO(dict(t_name="obs", s_current=src, mode="EH", name_EH="EH_obs", device="CPU", nThreads=THREADS))
    eh, go = sysm.fields["EH_obs"], sysm.generateGrids("obs")
    pts = np.stack([go.x, go.y, go.z], -1).reshape(-1, 3) / MM
    Eo = np.stack([eh.Ex, eh.Ey, eh.Ez], -1).reshape(-1, 3)
    Ho = np.stack([eh.Hx, eh.Hy, eh.Hz], -1).reshape(-1, 3)
    return Eo, Ho, pts


def pypo_run(g, fp, T, obs, sub_div=5, main_div=3, sub_rot_deg=None, sub_pivot=None):
    """Offset dual through PyPO at full scale: horn mouth -> sub (moved by T) -> main -> xy plane obs = (xs, ys, z).
    Densities per feed W: dens = |E|^2/2 eta, poynting_z = Re(E x H*)_z / 2 in PyPO's units (divide by eta for W/m^2).
    sub_rot_deg: optional rigid rotation of the (moved) sub, degrees about x, y, z (PyPO's rotateGrids), about
    sub_pivot (m; default: the moved sub's rim centroid)."""
    sysm = System(verbose=False)
    xf, yf, zf = frame(g)
    p_src = add_feed(sysm, fp, g.Fp, xf, yf, zf)
    assert np.allclose(g.F, [0.0, 0.0, g.f]), "main focus is not at (0, 0, f)"
    lay = sub_layout(g, sysm)
    add_dual(sysm, g, T, lay, *po_grids(g, lay, sub_div, main_div))
    if sub_rot_deg is not None:
        piv = (lay["rim"].mean(0) / MM + np.asarray(T, float)) if sub_pivot is None else np.asarray(sub_pivot, float)
        sysm.rotateGrids("sub", np.asarray(sub_rot_deg, float), pivot=piv * MM)
    t0 = time.time()
    Eo, Ho, pts = _observe(sysm, ["sub", "main"], *obs)
    gsub, gmain = sysm.generateGrids("sub"), sysm.generateGrids("main")
    c = lay["c"]
    return dict(points=pts, E=Eo, dens=np.sum(np.abs(Eo) ** 2, 1) / (2 * ETA) / p_src,
                poynting_z=0.5 * np.real(np.cross(Eo, np.conj(Ho)))[:, 2] / p_src, p_src=p_src, secs=round(time.time() - t0, 1),
                n_sub=int(gsub.x.size), n_main=int(gmain.x.size), sub_area_m2=float(np.sum(gsub.area)) / 1e6,
                rim_fit=dict(centre_mm=[round(float(c[0]), 2), round(float(c[1]), 2)], short_mm=round(lay["s_ax"], 2),
                             long_mm=round(lay["l_ax"], 2), rot_deg=round(math.degrees(lay["ang"]), 3), ecc_uv=round(lay["ecc_uv"], 5),
                             max_residual_lambda=round(lay["residual_lambda"], 4)))


def pypo_single(geo, fp, d, obs, main_div=4):
    """Offset single reflector through PyPO: horn mouth currents (phase centre at the focus slid by d along the feed axis
    geo.u, as po_dual.single_near_field) -> paraboloid -> xy plane obs. Returns (Poynting z per feed W in W/m^2, points)."""
    sysm = System(verbose=False)
    xf, yf, zf = single_frame(geo)
    Fd = np.array([d * geo.u[0], 0.0, geo.f + d * geo.u[2]])
    p_src = add_feed(sysm, fp, Fd, xf, yf, zf, POL_SINGLE)
    add_main(sysm, geo, po_grids(geo, None, main_div=main_div)[1])
    Eo, Ho, pts = _observe(sysm, ["main"], *obs)
    return 0.5 * np.real(np.cross(Eo, np.conj(Ho)))[:, 2] / ETA / p_src, pts      # PyPO H is eta H


# ----------------------------------------------------------------------------- designs
def load(folder):
    with open(os.path.join(folder, "design.json"), encoding="utf-8") as fh:
        d = json.load(fh)
    spec = Spec(**{k: v for k, v in d["spec"].items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    horn.use(spec.horn_type, spec.feed_model, spec.horn_input_radius_m)
    geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(d["choice"]) if d.get("choice") else None)
    return d, spec, geo, fp


def support(spec):
    """(supported, reason)"""
    if spec.antenna not in KIND:
        return False, WHY_NOT.get(spec.antenna, "antenna type not linked to PyPO")
    if spec.multipath:
        return False, "ground reflection: PyPO computes free-space fields only"
    return True, None


def _move(kind, r):
    """Rigid sub move T (m) for a dual, horn slide d (m) for a single, from an operating row."""
    if kind == "dual":
        return (r.get("sub_dx_mm", 0.0) / 1e3, 0.0, r.get("sub_dz_mm", 0.0) / 1e3)
    return r.get("horn_slide_mm", 0.0) / 1e3


def _map_axes(r):
    m = r.get("map") or {}
    if not m.get("x_m") or not m.get("y_m"):
        return None
    sx = max(1, math.ceil(len(m["x_m"]) / MAX_MAP)); sy = max(1, math.ceil(len(m["y_m"]) / MAX_MAP))
    return np.arange(0, len(m["x_m"]), sx), np.arange(0, len(m["y_m"]), sy)


def estimate(folder):
    """Source-target pairs and seconds for a PyPO run of every operating case (package PO adds about a tenth)."""
    d, spec, geo, fp = load(folder)
    ok, why = support(spec)
    if not ok:
        return dict(supported=False, reason=why)
    kind = KIND[spec.antenna]
    lam = em.cfg.lam
    n_feed = (int(2 * fp.a / (lam / 10)) | 1) ** 2
    n_sub = 0
    if kind == "dual":
        main = po_grids(geo, None, main_div=3)[1]
        n_main = main[0] * main[1]
        rim = rim_points(geo, 72)
        l_ax = 0.5 * max(np.linalg.norm(rim - p, axis=1).max() for p in rim) * MM       # half the rim's longest chord
        step = lam * MM / 5
        n_sub = (int(l_ax / step) + 2) * (int(2 * math.pi * l_ax / step) + 4)
    else:
        main = po_grids(geo, None, main_div=4)[1]
        n_main = main[0] * main[1]
    cases = []
    for r in d.get("operating") or []:
        ax = _map_axes(r)
        n_obs = len(ax[0]) * len(ax[1]) if ax else 0
        pairs = (n_feed * n_sub + n_sub * n_main + n_main * n_obs) if kind == "dual" else (n_feed * n_main + n_main * n_obs)
        # shortcut: + a measured set-up time per case (dual: the rim fit twice, about 2 s at Phase 1 size); recalibrate
        # PAIRS_PER_S / CASE_SETUP_S on another machine if the GUI's estimates drift
        secs = pairs / PAIRS_PER_S + CASE_SETUP_S[kind]
        cases.append(dict(range_m=r.get("range_m"), n_obs=n_obs, pairs=float(pairs), secs=round(secs, 1)))
    return dict(supported=True, kind=kind, n_feed=n_feed, n_sub=n_sub, n_main=n_main, cases=cases,
                total_s=round(WORKER_START_S + 1.1 * sum(c["secs"] for c in cases), 1), maps=all(c["n_obs"] for c in cases) and bool(cases))


def _footprint_mask(r, spec, X, Y):
    """Map points (beam plane, relative to the rectenna centre) inside the rectenna: its panel outlines, its projected
    footprint (slant) or its shape (range geometry)."""
    polys = [p["pts"] for p in r.get("panel_footprints") or []] or ([r["footprint"]] if r.get("footprint") else [])
    if polys:
        inside = np.zeros(X.shape, bool)
        for poly in polys:
            P = np.asarray(poly, float)
            x0, y0 = P[:, 0], P[:, 1]
            x1, y1 = np.roll(x0, -1), np.roll(y0, -1)
            c = np.zeros(X.shape, bool)
            for a, b, cc, dd in zip(x0, y0, x1, y1):           # even-odd ray casting
                cross = ((b > Y) != (dd > Y)) & (X < (cc - a) * (Y - b) / np.where(dd == b, 1e-300, dd - b) + a)
                c ^= cross
            inside |= c
        return inside
    w = spec.rectenna_side_m
    if (spec.rectenna_shape or "square") == "circle":
        return np.hypot(X, Y) <= w / 2
    hgt = spec.rectenna_height_m or w
    return (np.abs(X) <= w / 2 + 1e-9) & (np.abs(Y) <= hgt / 2 + 1e-9)


def _stats(S, inside, lo, hi):
    v = S[inside]
    return dict(inband_pct=round(100 * float(np.mean((v >= lo) & (v <= hi))), 1), s_min=round(float(v.min()), 2),
                s_max=round(float(v.max()), 2), s_mean=round(float(v.mean()), 2))


def _centroid(S, X, Y):
    """Power centroid (mm) of the map's -3 dB core, relative to the rectenna centre: an aiming error shows here (e.g. a
    CP squint the design aimed the wrong way); the core keeps spot-shape differences from looking like aiming errors."""
    w = np.where(S >= 0.5 * S.max(), S, 0.0)
    return [round(1e3 * float(np.sum(w * X.ravel()) / w.sum()), 1), round(1e3 * float(np.sum(w * Y.ravel()) / w.sum()), 1)]


def _rms(a, b, inside):
    return round(100 * float(np.sqrt(np.mean((a - b)[inside] ** 2)) / np.mean(b[inside])), 2)


def run(folder, log=print, out_dir=None):
    """Every operating case through PyPO and the package PO; writes <folder>/pypo/results.json and returns it."""
    ok, err, version = available()
    if not ok:
        raise RuntimeError("PyPO is not available (%s)" % err)
    d, spec, geo, fp = load(folder)
    ok, why = support(spec)
    if not ok:
        raise RuntimeError(why)
    kind = KIND[spec.antenna]
    lb = d.get("loss_budget") or {}
    total = lb.get("total_db", 0.0)
    diff = sum(i["loss_dB"] for i in lb.get("items", []) if i["item"] == "sub diffraction")
    lossC = 10 ** (-(total - diff) / 10)
    cases = spec.cases()
    rows = d.get("operating") or []
    if len(cases) != len(rows):
        raise RuntimeError("the design's operating rows do not match its cases")
    feed = po_dual.horn_feed(fp)
    out = dict(pypo_version=version, created=time.time(), kind=kind, source="horn mouth currents (po_dual.horn_mouth_field)",
               sampling=dict(sub="lambda/5", main="lambda/3" if kind == "dual" else "lambda/4"),
               loss_factor=round(lossC, 5), loss_note="loss budget without its sub-diffraction item (PO contains diffraction)",
               s_lo=spec.s_lo, s_hi=spec.s_hi, cases=[])
    t_all = time.time()
    for i, (r, case) in enumerate(zip(rows, cases)):
        ax = _map_axes(r)
        if ax is None:
            log("case %d: no stored map, skipped" % (i + 1))
            continue
        m = r["map"]
        ix, iy = ax
        xr, yr = np.asarray(m["x_m"])[ix], np.asarray(m["y_m"])[iy]
        Sd = np.asarray(m["S_W_m2"], float)[np.ix_(ix, iy)].ravel()
        cx, cy, cz = r["nf_x_mm"] / 1e3, r["nf_y_mm"] / 1e3, r["nf_z_mm"] / 1e3
        mv = _move(kind, r)
        t0 = time.time()
        if kind == "dual":
            py = pypo_run(geo, fp, mv, (cx + xr, cy + yr, cz))
            s_py, pts = py["poynting_z"] / ETA, py["points"]
            E, H, Pf, _ = po_dual.near_field(geo, feed, POL, pts, mv, source="aperture", fp=fp)
        else:
            s_py, pts = pypo_single(geo, fp, mv, (cx + xr, cy + yr, cz))
            E, H, Pf, _ = po_dual.single_near_field(geo, feed, POL_SINGLE, pts, mv, source="aperture", fp=fp)
        s_pk = 0.5 * np.real(np.cross(E, np.conj(H)))[:, 2] / Pf
        k = lossC * r["horn_W"] * case.factor
        Sp, Sk = s_py * k, s_pk * k
        X, Y = np.meshgrid(xr, yr, indexing="ij")
        inside = _footprint_mask(r, spec, X, Y).ravel()
        if not inside.any():
            log("case %d: no map point inside the rectenna, skipped" % (i + 1))
            continue
        c = dict(row=i, range_m=r.get("range_m"), altitude_m=r.get("altitude_m"), ground_offset_m=r.get("ground_offset_m"),
                 move_mm=[round(1e3 * v, 2) for v in mv] if kind == "dual" else round(1e3 * mv, 2), horn_W=r["horn_W"],
                 factor=round(case.factor, 5), secs=round(time.time() - t0, 1), n_inside=int(inside.sum()),
                 design_row=dict(inband_pct=r.get("inband_pct"), s_min=r.get("s_min"), s_max=r.get("s_max")),
                 design=_stats(Sd, inside, spec.s_lo, spec.s_hi), package_po=_stats(Sk, inside, spec.s_lo, spec.s_hi),
                 pypo=_stats(Sp, inside, spec.s_lo, spec.s_hi),
                 rms_pct=dict(pypo_vs_package=_rms(Sp, Sk, inside), pypo_vs_design=_rms(Sp, Sd, inside), package_vs_design=_rms(Sk, Sd, inside)),
                 spot_centroid_mm=dict(pypo=_centroid(Sp, X, Y), design=_centroid(Sd, X, Y)),
                 map=dict(x_m=[round(float(v), 4) for v in xr], y_m=[round(float(v), 4) for v in yr],
                          pypo=np.round(Sp.reshape(len(xr), len(yr)), 3).tolist(), package_po=np.round(Sk.reshape(len(xr), len(yr)), 3).tolist(),
                          design=np.round(Sd.reshape(len(xr), len(yr)), 3).tolist()))
        out["cases"].append(c)
        log("case %d/%d (%s): PyPO %.1f %% in band, package PO %.1f %%, design map %.1f %%; PyPO vs package %.2f %% rms (%.0f s)"
            % (i + 1, len(rows), _case_label(r), c["pypo"]["inband_pct"], c["package_po"]["inband_pct"], c["design"]["inband_pct"],
               c["rms_pct"]["pypo_vs_package"], c["secs"]))
    out["secs"] = round(time.time() - t_all, 1)
    _write_json(out_dir or folder, "results.json", out)
    _write_json(out_dir or folder, "geometry.json", geometry(folder, loaded=(d, spec, geo, fp)))
    return out


def _case_label(r):
    if r.get("altitude_m") is not None:
        return "%.0f ft, offset %.1f km" % (r["altitude_m"] / FT_M, (r.get("ground_offset_m") or 0) / 1e3)
    return "%g m" % r.get("range_m", 0)


def _write_json(folder, name, obj):
    p = os.path.join(folder, RESULTS)
    os.makedirs(p, exist_ok=True)
    tmp = os.path.join(p, name + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, separators=(",", ":"))
    os.replace(tmp, os.path.join(p, name))


def read_json(folder, name):
    p = os.path.join(folder, RESULTS, name)
    if not os.path.isfile(p):
        return None
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


# ----------------------------------------------------------------------------- 3-D geometry for the GUI
def _grid(sysm, name):
    g = sysm.generateGrids(name)
    return [np.round(np.asarray(a) / MM, 5).tolist() for a in (g.x, g.y, g.z)]


def _ray_fan(kind, geo, fp, n=9):
    """GO rays in the offset plane, feed -> (sub ->) main -> 0.6 D past the dish, at the nominal setting."""
    rays = []
    if kind == "dual":
        xf, _, zf = frame(geo)
        F0, half = np.array(geo.Fp, float), 0.97 * geo.theta_e
    else:
        xf, _, zf = single_frame(geo)
        F0 = np.array([0.0, 0.0, geo.f])
        rim = [np.array([geo.H + s * geo.D / 2, 0.0, (geo.H + s * geo.D / 2) ** 2 / (4 * geo.f)]) - F0 for s in (-1, 1)]
        half = 0.97 * min(math.acos(np.clip(v @ zf / np.linalg.norm(v), -1, 1)) for v in rim)   # feed axis to the dish rim
    f = geo.f
    for th in np.linspace(-half, half, n):
        d = math.cos(th) * zf + math.sin(th) * xf
        path = [F0]
        X0 = F0
        if kind == "dual":
            Xs, nv = po_dual.sub_hit(geo, d[None, :])
            Xs, nv = Xs[0], nv[0]
            if not np.isfinite(Xs[0]):
                continue
            d = d - 2 * (d @ nv) * nv
            path.append(Xs)
            X0 = Xs
        qa = (d[0] ** 2 + d[1] ** 2) / (4 * f); qb = (X0[0] * d[0] + X0[1] * d[1]) / (2 * f) - d[2]
        qc = (X0[0] ** 2 + X0[1] ** 2) / (4 * f) - X0[2]
        roots = [x.real for x in np.roots([qa, qb, qc]) if abs(x.imag) < 1e-9 and x.real > 1e-6]
        if not roots:
            continue
        Pm = X0 + min(roots) * d
        if (Pm[0] - geo.H) ** 2 + Pm[1] ** 2 > (geo.D / 2) ** 2 * 1.0001:
            continue
        path += [Pm, Pm + np.array([0.0, 0.0, 0.6 * geo.D])]
        rays.append(np.round(np.array(path), 5).tolist())
    return rays


def geometry(folder, loaded=None):
    """PyPO's surface grids of the design at display resolution (horn mouth disc, sub, main dish; metres), a GO ray fan
    and the foci, for the GUI's 3-D view."""
    if not available()[0]:
        raise RuntimeError("PyPO is not available (%s)" % available()[1])
    d, spec, geo, fp = loaded or load(folder)
    ok, why = support(spec)
    if not ok and spec.antenna not in KIND:
        raise RuntimeError(why)
    kind = KIND[spec.antenna]
    lam = em.cfg.lam
    sysm = System(verbose=False)
    xf, yf, zf = frame(geo) if kind == "dual" else single_frame(geo)
    pc = np.array(geo.Fp, float) if kind == "dual" else np.array([0.0, 0.0, geo.f])
    sysm.addPlane(dict(name="horn", gmode="uv", lims_u=np.array([0.0, fp.a]) * MM, lims_v=np.array([0.0, 360.0]), gridsize=np.array([4, 24])))
    _place_mouth(sysm, "horn", zf, pc + fp.pc * zf)
    els = [dict(name="horn", label="horn mouth (%.0f mm)" % (2e3 * fp.a), role="feed")]
    info = dict(D_m=geo.D, f_m=geo.f, H_m=geo.H, lam_mm=lam * MM, horn_mouth_mm=2e3 * fp.a)
    if kind == "dual":
        lay = sub_layout(geo, sysm)
        add_dual(sysm, geo, (0.0, 0.0, 0.0), lay, [10, 48], [16, 72])
        els.append(dict(name="sub", label="%s (%.2f m, %.1f \u03bb)" % ("ellipsoid sub" if geo.e < 1 else "hyperboloid sub",
                                                                       2 * lay["l_ax"] / MM, 2 * lay["l_ax"] / (lam * MM)), role="sub"))
        info.update(sub_long_m=2 * lay["l_ax"] / MM, sub_lambda=2 * lay["l_ax"] / (lam * MM), sub_e=geo.e, rim_fit_residual_lambda=lay["residual_lambda"])
        points = [dict(label="F (main focus)", xyz=list(map(float, geo.F))), dict(label="F\u2032 (feed focus)", xyz=list(map(float, geo.Fp)))]
    else:
        add_main(sysm, geo, [16, 72])
        points = [dict(label="F (focus)", xyz=[0.0, 0.0, float(geo.f)])]
    els.append(dict(name="main", label="main paraboloid (%.2f m)" % geo.D, role="main"))
    for e in els:
        e["x"], e["y"], e["z"] = _grid(sysm, e["name"])
    try:
        rays = _ray_fan(kind, geo, fp)
    except Exception:                                  # the view is still useful without rays
        rays = []
    return dict(antenna=spec.antenna, kind=kind, pypo_version=available()[2], elements=els, rays=rays, points=points, info=info,
                note="PyPO's own surface grids at display resolution (the PO run samples %s)"
                     % ("\u03bb/5 on the sub and \u03bb/3 on the main dish" if kind == "dual" else "\u03bb/4 on the dish"))
