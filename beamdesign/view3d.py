"""3-D scene of a saved design for the GUI's "3-D view" tab: the reflectors and horn, a geometric-optics ray bundle and a
model of the beam from the aperture to the rectenna. Needs numpy only (no PyPO, no cadquery).

  scene(folder)        surfaces (metres, the design frame: z on the main reflector's axis, the beam direction), rays,
                       foci and the list of operating cases
  beam(folder, i)      the beam of operating case i (also the GUI's "Beam profile" tab: the planes with their altitude), computed with the design's own aperture field and Fresnel solver
                       (the same path the design scored: tolerance.Design -> core.PlanarField -> nearfield.fresnel_map)

Surfaces
  offset dual (offset Cassegrain / Gregorian)   main: the offset paraboloid section z = (x^2 + y^2) / 4f over the circle of
                                                diameter D centred at x = H; sub: the quadric met by the feed rays inside
                                                the package's own rim (the po_dual.sub_hit / 'inside' test of the PO code)
  offset single                                 main as above; the horn at the focus
  axisymmetric types                            the design's meridian schematic (the side view of the Overview tab),
                                                revolved about z; ring focus and shaped reflectors included
  horn (every type)                             the schematic horn outline revolved about the feed axis
  fan beam                                      cross-section lines only (no surface model)

Beam
  For each plane at distance z beyond the aperture plane the near-field density is evaluated on a grid around the beam
  (two passes: a wide grid finds the beam, a tight grid resolves it). The -3 dB and -10 dB outlines (relative to the
  plane's own peak) are traced on 48 azimuths from the beam's centroid. Absolute densities are beam-normal W/m^2 at the
  case's operating horn power with the saved loss budget (surface items excluded, as tolerance.Design scores). The
  rectenna cells are scored at the same power with the level-plane factor, exactly as the design's coverage.
  Planes closer than the Fresnel limit (0.62 sqrt(D^3 / lambda), Milligan Eq. 2-21 region) or where the aperture
  sampling under-resolves the Fresnel kernel are not computed: the viewer joins the aperture rim to the first plane and
  marks that stretch as the near zone.
  env: the beam envelope of the "Dish & site" view, smooth where the -3 / -10 dB outlines are not: per distance the
  radius holding 50 % and 75 % of the RADIATED power (elliptical, axes x and y: the designs are symmetric about x-z),
  from the same aperture field resampled 6x (cubic; the GO phase changes <= 0.15 rad per cell) so the Fresnel kernel
  is resolved from the Fresnel-region limit outwards; z = 0 is |A|^2 itself. Checked against an exact-distance
  Rayleigh-Sommerfeld sum (validation/beam_envelope_check.py). The -3 dB edge jumps in the first few km where Fresnel
  ripples on the flat-topped near-zone beam cross half power; power fractions do not (agreement within 3.2 % at
  0.6-19.5 km on the 35 m offset Cassegrain).
"""
import json
import math
import os
import threading
from collections import OrderedDict

import numpy as np

from . import em
from .nearfield import fresnel_map
from .geometries.common import paraboloid_first_hit

N_AZ = 48             # azimuths of a beam outline
N_PLANES = 40         # beam planes per case
N_GRID = 65           # tight grid per beam plane; every other point (33 x 33, 0-255) is sent as the slice map, and the
                      # whole grid (65 x 65) as map_full for the Beam profile tab
N_GRID_WIDE = 61      # first (wide) grid per beam plane, which finds the beam
LEVELS_DB = (-3.0, -10.0)
ENV_FRACS = (("p50", 0.5), ("p75", 0.75))   # envelope of the Dish & site view: shares of the radiated power
ENV_AZ = 48
MAX_RECT_BINS = 1600  # rectenna cells are averaged into at most this many bins for display
MAX_CACHED_DESIGNS = 6    # re-built designs (with their scene, beams and densities) kept, least recently used first out
OFFSET_TYPES = ("offset_gregorian", "offset_cassegrain", "offset")

_lock = threading.Lock()
_compute = threading.RLock()   # em.cfg and the horn model are module-global: one design is computed at a time
_cache = OrderedDict()   # (folder, mtime) -> {"design": tolerance.Design or exception, "json": design.json dict,
#                          "scene": dict, "beam": {i: dict}, "dens": {i: (S array, lo, hi) or None}}


def _entry(folder):
    """The cache entry of the folder's current design.json (an older version of the same file is dropped, and the
    least recently used designs beyond MAX_CACHED_DESIGNS)."""
    p = os.path.join(folder, "design.json")
    key = (os.path.abspath(folder), os.path.getmtime(p))
    with _lock:
        for k in [k for k in _cache if k[0] == key[0] and k != key]:
            del _cache[k]
        ent = _cache.setdefault(key, {"beam": {}, "dens": {}})
        _cache.move_to_end(key)
        while len(_cache) > MAX_CACHED_DESIGNS:
            _cache.popitem(last=False)
        return ent


def design_json(folder):
    """The folder's design.json as a dict, parsed once per file version (callers must not modify it)."""
    ent = _entry(folder)
    if "json" not in ent:
        with open(os.path.join(folder, "design.json"), encoding="utf-8") as fh:
            ent["json"] = json.load(fh)
    return ent["json"]


def _design(folder, ent):
    """tolerance.Design of the folder (the design re-built), or the exception that stopped it."""
    if "design" not in ent:
        from . import tolerance
        try:
            ent["design"] = tolerance.Design(folder)
        except Exception as exc:                                  # old files, types without an adapter, ...
            ent["design"] = exc
    return ent["design"]


def _r(a, nd=4):
    return np.round(np.asarray(a, float), nd).tolist()


# ----------------------------------------------------------------------------------------------- surfaces
def _revolve(profile, n_az=64, axis=(0.0, 0.0, 1.0), origin=(0.0, 0.0, 0.0), ref=(1.0, 0.0, 0.0)):
    """Grid (x, y, z lists [n_profile][n_az]) of a (t, r) profile revolved about the axis through origin."""
    a = np.asarray(axis, float); a /= np.linalg.norm(a)
    e1 = np.asarray(ref, float) - (np.asarray(ref, float) @ a) * a
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(a, e1)
    ph = np.linspace(0, 2 * math.pi, n_az, endpoint=False)
    t, r = np.asarray(profile, float).T
    P = (np.asarray(origin, float)[None, None, :] + t[:, None, None] * a
         + r[:, None, None] * (np.cos(ph)[None, :, None] * e1 + np.sin(ph)[None, :, None] * e2))
    return P


def _thin(pts, n):
    pts = np.asarray(pts, float)
    if len(pts) <= n:
        return pts
    return pts[np.unique(np.linspace(0, len(pts) - 1, n).round().astype(int))]


def _half_profile(pts_mm, n=28):
    """(r, z) in metres of the x >= 0 half of a meridian polyline (mm), ordered by r."""
    p = np.asarray(pts_mm, float) / 1e3
    p = p[p[:, 0] >= -1e-9]
    p = p[np.argsort(p[:, 0], kind="stable")]
    return _thin(p, n)


def _element(P, role, label, closed=True):
    return dict(role=role, label=label, closed=closed, x=_r(P[..., 0]), y=_r(P[..., 1]), z=_r(P[..., 2]))


def _horn(sc, axis):
    """Horn outline (schematic, mm, plane y = 0) revolved about the feed axis."""
    part = next((p for p in sc.get("parts", []) if p["kind"] == "horn"), None)
    if not part or len(part["pts"]) < 3:
        return None
    P = np.asarray(part["pts"], float) / 1e3                      # (x, z)
    a2 = np.array([axis[0], axis[2]], float); a2 /= np.linalg.norm(a2)
    o2 = P.mean(0)
    t = (P - o2) @ a2
    nrm = np.array([-a2[1], a2[0]])
    o2 = o2 + nrm * np.mean((P - o2) @ nrm)                       # centre the axis between the two walls
    rr = np.abs((P - o2) @ nrm)
    prof = sorted({(round(float(ti), 5), round(float(ri), 5)) for ti, ri in zip(t, rr)})
    # keep the outer wall: for each axial station the largest radius
    st = {}
    for ti, ri in prof:
        st[ti] = max(st.get(ti, 0.0), ri)
    prof = sorted(st.items())
    if len(prof) < 2:
        return None
    origin = (o2[0], 0.0, o2[1])
    ref = np.cross([0.0, 1.0, 0.0], axis) if abs(axis[1]) < 0.99 else [1.0, 0.0, 0.0]
    if np.linalg.norm(ref) < 1e-9:
        ref = [1.0, 0.0, 0.0]
    return _revolve(prof, 32, axis, origin, ref)


def _offset_main(geo, n_r=18, n_az=72):
    rho = np.linspace(0, geo.D / 2, n_r)
    ph = np.linspace(0, 2 * math.pi, n_az, endpoint=False)
    x = geo.H + rho[:, None] * np.cos(ph)[None, :]
    y = rho[:, None] * np.sin(ph)[None, :] + 0 * x
    return np.stack([x, y, (x * x + y * y) / (4 * geo.f)], -1)


def _feed_frame(geo):
    from .pypo_link import frame
    return frame(geo)


def _inside(geo, X):
    """The PO code's sub-rim test (pypo_link.rim_points): the ray reflected at X heads into the main reflector's cone."""
    F, u0 = np.array(geo.F, float), np.array(geo.u0, float)
    a0 = X - F
    with np.errstate(invalid="ignore"):
        ok = -geo.sigma * (a0 @ u0) / np.linalg.norm(a0, axis=-1) >= math.cos(geo.psie)
    return np.isfinite(X[..., 0]) & ok


def _dirs(geo, th, ph):
    xf, yf, zf = _feed_frame(geo)
    th, ph = np.asarray(th, float), np.asarray(ph, float)
    return (np.cos(th)[..., None] * zf + np.sin(th)[..., None] * (np.cos(ph)[..., None] * xf + np.sin(ph)[..., None] * yf))


def _rim_angles(geo, ph):
    """Feed angle of the sub rim on each feed azimuth (vectorised bisection of the PO 'inside' test)."""
    from .po_dual import sub_hit
    lo, hi = np.zeros(len(ph)), np.full(len(ph), 2 * geo.theta_e)
    for _ in range(40):
        mid = (lo + hi) / 2
        X, _ = sub_hit(geo, _dirs(geo, mid, ph))
        ins = _inside(geo, X)
        lo, hi = np.where(ins, mid, lo), np.where(ins, hi, mid)
    return lo


def _offset_sub(geo, n_t=10, n_az=64):
    from .po_dual import sub_hit
    ph = np.linspace(0, 2 * math.pi, n_az, endpoint=False)
    th_rim = _rim_angles(geo, ph)
    t = np.linspace(0, 1, n_t)
    X, _ = sub_hit(geo, _dirs(geo, t[:, None] * th_rim[None, :], np.broadcast_to(ph, (n_t, n_az))))
    return X


def _main_hit(geo, X0, d):
    """First crossing of rays X0 + t d with the parent paraboloid x^2 + y^2 = 4 f z (t > 0); NaN where a ray misses."""
    t, hit = paraboloid_first_hit(X0.T, d.T, geo.f)
    return X0 + np.where(hit, t, np.nan)[:, None] * d


def _offset_rays(geo, dual, z_ap, n_az=12, fracs=(0.0, 0.55, 0.95)):
    """3-D GO rays: feed -> (sub ->) main -> aperture plane and 0.12 D beyond, at the nominal setting."""
    rays = []
    if dual:
        from .po_dual import sub_hit
        ph = np.linspace(0, 2 * math.pi, n_az, endpoint=False)
        th_rim = _rim_angles(geo, ph)
        TH = np.concatenate([[0.0]] + [fr * th_rim for fr in fracs if fr > 0])
        PH = np.concatenate([[0.0]] + [ph for fr in fracs if fr > 0])
        d = _dirs(geo, TH, PH)
        Fp = np.array(geo.Fp, float)
        Xs, nv = sub_hit(geo, d)
        d2 = d - 2 * np.sum(d * nv, -1)[:, None] * nv
        Pm = _main_hit(geo, Xs, d2)
        starts = [np.broadcast_to(Fp, Xs.shape), Xs]
    else:
        F = np.array([0.0, 0.0, geo.f])
        ph = np.linspace(0, 2 * math.pi, n_az, endpoint=False)
        pts = [(geo.H, 0.0)] + [(geo.H + fr * geo.D / 2 * math.cos(p), fr * geo.D / 2 * math.sin(p)) for fr in fracs if fr > 0 for p in ph]
        x, y = np.array(pts).T
        Pm = np.stack([x, y, (x * x + y * y) / (4 * geo.f)], -1)
        starts = [np.broadcast_to(F, Pm.shape)]
    top = z_ap + 0.12 * geo.D
    for i in range(len(Pm)):
        P = Pm[i]
        if not np.all(np.isfinite(P)) or (P[0] - geo.H) ** 2 + P[1] ** 2 > (geo.D / 2) ** 2 * 1.0001:
            continue
        path = [s[i] for s in starts] + [P, np.array([P[0], P[1], top])]
        rays.append(_r(path))
    return rays


def _axisym_rays(sc, n_az=8):
    out = []
    for ray in sc.get("rays", []):
        R = np.asarray(ray, float) / 1e3
        for ph in np.linspace(0, 2 * math.pi, n_az, endpoint=False):
            out.append(_r(np.stack([R[:, 0] * math.cos(ph), R[:, 0] * math.sin(ph), R[:, 1]], -1)))
    return out


def _v(x):
    """mm value of a design.json {'mm': ...} entry."""
    return x["mm"] / 1e3 if isinstance(x, dict) and "mm" in x else None


class _Scene:
    """What the surface builders below fill in: elements (surfaces / horn), rays, labelled points, notes, plane-of-symmetry
    sections, and the aperture plane height z_ap with the aperture centre and radius."""

    def __init__(self, dish_m):
        self.els, self.rays, self.points, self.notes, self.sections = [], [], [], [], []
        self.z_ap, self.ap_centre, self.ap_radius = None, (0.0, 0.0), (dish_m or 1.0) / 2

    def has_main(self):
        return any(e["role"] == "main" for e in self.els)


def scene(folder):
    """3-D scene of the design in the folder (cached until design.json changes)."""
    with _compute:
        return _scene(folder)


def _feed_axis(d):
    """Unit feed axis from the design's geometry block ('(x, y, z)' string), else the z axis."""
    fa = (d.get("geometry") or {}).get("feed_axis_unit")
    if isinstance(fa, str):
        try:
            return tuple(float(v) for v in fa.strip("() ").split(","))
        except ValueError:
            pass
    return (0.0, 0.0, 1.0)


def _add_offset_surfaces(sc, geo, ant):
    """Offset dish (and the sub of a dual): surfaces, foci and the GO rays."""
    dual = ant != "offset"
    sc.els.append(_element(_offset_main(geo), "main", "main reflector (offset paraboloid, %.2f m)" % geo.D))
    sc.z_ap = float(getattr(geo, "z_ap", 0.0) or np.max(_offset_main(geo)[..., 2]))
    sc.ap_centre, sc.ap_radius = (float(geo.H), 0.0), geo.D / 2
    if dual:
        kind = "ellipsoid" if geo.e < 1 else "hyperboloid"
        sc.els.append(_element(_offset_sub(geo), "sub", "subreflector (%s, e %.3f)" % (kind, geo.e)))
        sc.points += [dict(label="F (main focus)", xyz=_r(geo.F)), dict(label="F′ (feed phase centre)", xyz=_r(geo.Fp))]
    else:
        sc.points.append(dict(label="F (focus)", xyz=[0.0, 0.0, round(float(geo.f), 4)]))
    try:
        sc.rays = _offset_rays(geo, dual, sc.z_ap)
    except Exception as exc:                                  # the view is still useful without rays
        sc.notes.append("rays not drawn (%s)" % exc)


def _add_fanbeam_surfaces(sc, geo):
    """Elliptical-rim offset paraboloid of the fan beam (no sub, no rays)."""
    rho = np.linspace(0, 1, 18)[:, None]
    ph = np.linspace(0, 2 * math.pi, 96, endpoint=False)[None, :]
    x = geo.H + geo.Dx / 2 * rho * np.cos(ph)
    y = geo.Dy / 2 * rho * np.sin(ph)
    sc.els.append(_element(np.stack([x, y, geo.surface_z(x, y)], -1), "main",
                           "main reflector (elliptical-rim offset paraboloid, %.1f x %.1f m)" % (geo.Dx, geo.Dy)))
    sc.z_ap = float(getattr(geo, "z_ap", 0.0))
    sc.ap_centre, sc.ap_radius = (float(geo.H), 0.0), max(geo.Dx, geo.Dy) / 2
    sc.points.append(dict(label="F (focus)", xyz=[0.0, 0.0, round(float(geo.f), 4)]))
    sc.notes.append("the fan-beam feed is idealised (Milligan Sec. 8-20.3): the horn drawn is the schematic outline")


def _add_axisym_surfaces(sc, schem, dish_m):
    """Axisymmetric types: the schematic's reflector profiles revolved about z, its rays and points."""
    mains = [p for p in schem["parts"] if p["kind"] == "reflector"]
    subs = [p for p in schem["parts"] if p["kind"] == "sub"]
    if mains:
        prof = _half_profile(np.concatenate([np.asarray(p["pts"]) for p in mains]))
        sc.els.append(_element(_revolve(prof[:, ::-1], 72), "main", "main reflector (%.2f m)" % (dish_m or 2 * prof[-1, 0])))
        sc.z_ap = float(prof[np.argmax(prof[:, 0]), 1])
        sc.ap_radius = float(prof[:, 0].max())
    if subs:
        prof = _half_profile(np.concatenate([np.asarray(p["pts"]) for p in subs]))
        sc.els.append(_element(_revolve(prof[:, ::-1], 72), "sub", "subreflector (%.2f m)" % (2 * prof[:, 0].max())))
    sc.rays = _axisym_rays(schem)
    sc.points = [dict(label=p["name"], xyz=[p["xy"][0] / 1e3, 0.0, p["xy"][1] / 1e3]) for p in schem.get("points", [])]


def _add_sections(sc, d, schem):
    """No surface model: the plane-of-symmetry cross-section lines of the schematic, and the aperture height from it."""
    for p in schem.get("parts", []):
        if p["kind"] == "horn":
            continue
        P = np.asarray(p["pts"], float) / 1e3
        sc.sections.append(_r(np.stack([P[:, 0], 0 * P[:, 0], P[:, 1]], -1)))
    if sc.z_ap is None:
        allz = [q[1] / 1e3 for p in schem.get("parts", []) if p["kind"] == "reflector" for q in p["pts"]]
        sc.z_ap = max(allz) if allz else 0.0
    sc.ap_centre = ((_v((d.get("geometry") or {}).get("centre_offset")) or 0.0), 0.0)


def _scene(folder):
    ent = _entry(folder)
    if "scene" in ent:
        return ent["scene"]
    d = design_json(folder)
    sp, schem = d["spec"], d.get("schematic") or {}
    ant = sp["antenna"]
    dish = d.get("dish_diameter_m")
    sc = _Scene(dish)
    des = _design(folder, ent)
    geo = None if isinstance(des, Exception) else des.geo
    offset = ant in OFFSET_TYPES
    if offset and geo is not None:
        _add_offset_surfaces(sc, geo, ant)
    elif ant == "offset_fanbeam" and geo is not None and hasattr(geo, "surface_z"):
        _add_fanbeam_surfaces(sc, geo)
    elif not offset and ant != "offset_fanbeam" and schem.get("parts"):
        _add_axisym_surfaces(sc, schem, dish)
    elif offset:
        sc.notes.append("the design could not be re-built (%s): only the plane-of-symmetry cross-section is drawn" % des)
    else:
        sc.notes.append("no surface model for this type: the plane-of-symmetry cross-section is drawn")
    if not sc.has_main() and schem.get("parts"):
        _add_sections(sc, d, schem)
    axis = _feed_axis(d)
    hP = _horn(schem, axis if offset or ant == "offset_fanbeam" else (0.0, 0.0, 1.0))
    if hP is not None:
        mouth = _v((d.get("horn") or {}).get("aperture_radius"))
        sc.els.append(_element(hP, "feed", "feed horn (mouth %.0f mm)" % (2e3 * mouth) if mouth else "feed (schematic outline)"))
    rows = d.get("operating") or []
    cases = [dict(i=i, range_m=r.get("range_m"), label=case_label(r, sp), source_W=r.get("source_W"),
                  inband_pct=r.get("inband_pct"), incidence_deg=r.get("incidence_deg"), heading_deg=r.get("heading_deg"))
             for i, r in enumerate(rows)]
    beam_ok = not isinstance(des, Exception)
    ent["scene"] = out = dict(
        antenna=ant, dish_m=dish, lam_m=round(299792458.0 / sp["freq_hz"], 6), elements=sc.els, rays=sc.rays,
        sections=sc.sections, points=sc.points, z_ap=round(sc.z_ap or 0.0, 4), ap_centre=_r(sc.ap_centre),
        ap_radius=round(sc.ap_radius, 4), cases=cases, band=[sp.get("s_lo"), sp.get("s_hi")],
        beam_available=beam_ok and bool(rows), beam_error=None if beam_ok else "%s: %s" % (type(des).__name__, des),
        notes=sc.notes)
    return out


def case_label(row, sp, plain=False):
    """Short label of an operating case, shared by the 3-D view (default, with the angle symbols) and the power flow
    (plain=True: ASCII words, with the altitude of a slant case): '15 km · ψ 20.0° · φ 90°' or
    'alt 18 km, range 15 km, psi 20.0 deg, heading 90 deg'."""
    R = row.get("range_m") or 0
    s = "%.3g km" % (R / 1e3) if R >= 1000 else "%.3g m" % R
    slant = sp.get("geometry") == "slant"
    if plain:
        if slant and row.get("altitude_m") is not None:
            s = "alt %.3g km, range %s" % (row["altitude_m"] / 1e3, s)
        if slant and row.get("incidence_deg") is not None:
            s += ", psi %.1f deg" % row["incidence_deg"]
        if slant and row.get("heading_deg"):
            s += ", heading %.0f deg" % row["heading_deg"]
    elif row.get("incidence_deg") is not None and slant:
        s += " · ψ %.1f°" % row["incidence_deg"]
        if row.get("heading_deg"):
            s += " · φ %.0f°" % row["heading_deg"]
    return s


# ----------------------------------------------------------------------------------------------- beam
def _outline(m, X, Y, c, level, n_az=N_AZ):
    """Outermost radius on each azimuth from c where the grid m (normalised to 1 at its peak) is >= level."""
    h = X[1] - X[0]
    rmax = math.hypot(X[-1] - X[0], Y[-1] - Y[0]) / 2 + abs(c[0] - (X[0] + X[-1]) / 2) + abs(c[1] - (Y[0] + Y[-1]) / 2)
    rs = np.arange(0, rmax, h / 2)
    ph = np.linspace(0, 2 * math.pi, n_az, endpoint=False)
    px = c[0] + rs[None, :] * np.cos(ph)[:, None]
    py = c[1] + rs[None, :] * np.sin(ph)[:, None]
    fi, fj = (px - X[0]) / h, (py - Y[0]) / h
    ok = (fi >= 0) & (fi <= len(X) - 1) & (fj >= 0) & (fj <= len(Y) - 1)
    i0 = np.clip(np.floor(fi).astype(int), 0, len(X) - 2); j0 = np.clip(np.floor(fj).astype(int), 0, len(Y) - 2)
    a, b = np.clip(fi - i0, 0, 1), np.clip(fj - j0, 0, 1)
    v = (m[i0, j0] * (1 - a) * (1 - b) + m[i0 + 1, j0] * a * (1 - b) + m[i0, j0 + 1] * (1 - a) * b + m[i0 + 1, j0 + 1] * a * b)
    above = (v >= level) & ok
    idx = np.where(above.any(1), above.shape[1] - 1 - np.argmax(above[:, ::-1], 1), 0)
    return rs[idx] + np.where(above.any(1), h / 4, 0.0)


def _plane(f, z, centre, W, n):
    xs, ys, A, h = f
    X = np.linspace(centre[0] - W, centre[0] + W, n)
    Y = np.linspace(centre[1] - W, centre[1] + W, n)
    return X, Y, np.asarray(fresnel_map(xs, ys, A, h, z, X, Y), float)


def _env_radii(GX, GY, m, ptot):
    """Centre and per-azimuth outlines of the elliptical radii holding the ENV_FRACS shares of the radiated power ptot.
    Centre: power centre of the main lobe (>= 10 % of the peak); shape: second moments of the inner 60 % of the power,
    along x and y. Both are independent of how much far halo the window holds."""
    dA = (GX[1, 0] - GX[0, 0]) * (GY[0, 1] - GY[0, 0])
    w = m * dA / ptot
    lobe = m >= 0.1 * m.max()
    cx, cy = float((GX * w)[lobe].sum() / w[lobe].sum()), float((GY * w)[lobe].sum() / w[lobe].sum())
    dx, dy = GX - cx, GY - cy
    def resid(L):         # log sqrt(axis ratio) of the core cut by the ellipse exp(L), minus L (zero when consistent)
        q = math.exp(L)
        rho = np.hypot(dx / q, dy * q); o = np.argsort(rho.ravel()); cs = np.cumsum(w.ravel()[o])
        wc = w * (rho <= rho.ravel()[o][min(np.searchsorted(cs, 0.6), len(o) - 1)])
        return 0.25 * math.log((wc * dx * dx).sum() / (wc * dy * dy).sum()) - L
    # a round cut biases an elliptical beam towards round; the measured ratio is nearly linear in the cut's (log), so
    # a few secant steps find the self-consistent ellipse
    L0, L1 = 0.0, resid(0.0)
    r0, r1 = L1, resid(L1)
    for _ in range(4):
        if abs(r1) < 1e-4 or r1 == r0:
            break
        L0, L1, r0 = L1, L1 - r1 * (L1 - L0) / (r1 - r0), r1
        r1 = resid(L1)
    q = math.exp(L1)
    rho = np.hypot(dx / q, dy * q); o = np.argsort(rho.ravel()); cs = np.cumsum(w.ravel()[o])
    ph = np.linspace(0, 2 * math.pi, ENV_AZ, endpoint=False)
    out = {}
    for key, f in ENV_FRACS:
        Rf = rho.ravel()[o][min(np.searchsorted(cs, f), len(o) - 1)]
        out[key] = _r(Rf / np.hypot(np.cos(ph) / q, np.sin(ph) * q), 3)
    return [round(cx, 3), round(cy, 3)], out, float(w.sum())


def _envelope(xs, ys, A, h, aperture, aim, R, z_from):
    """Envelope (ENV_FRACS radii) at z = 0 and from z_from to 1.25 R; see the module notes."""
    from scipy.ndimage import zoom
    ptot = float(np.sum(np.abs(A) ** 2) * h * h)
    GX, GY = np.meshgrid(xs, ys, indexing="ij")
    c, rr, _ = _env_radii(GX, GY, np.abs(A) ** 2, ptot)
    env = [dict(z=0.0, c=c, **rr)]
    up = 6
    xf = np.linspace(xs[0], xs[-1], (len(xs) - 1) * up + 1); yf = np.linspace(ys[0], ys[-1], (len(ys) - 1) * up + 1)
    zf = (len(xf) / len(xs), len(yf) / len(ys))
    Af = zoom(A.real, zf, order=3) + 1j * zoom(A.imag, zf, order=3)
    hf = float(xf[1] - xf[0])
    zs = np.unique(np.concatenate([np.linspace(z_from, min(3 * z_from + 2000.0, R), 16), np.linspace(min(3 * z_from + 2000.0, R), 1.25 * R, 24)]))
    W = 1.3 * (max(xs[-1] - xs[0], ys[-1] - ys[0]) / 2)
    for z in zs:
        c0 = (aperture[0] + (aim[0] - aperture[0]) * z / R, aperture[1] + (aim[1] - aperture[1]) * z / R)
        n = int(min(401, max(121, 2 * W / 0.3)))           # radii are shares of ptot, so the window only has to hold them
        X = np.linspace(c0[0] - W, c0[0] + W, n); Y = np.linspace(c0[1] - W, c0[1] + W, n)
        m = np.asarray(fresnel_map(xf, yf, Af, hf, z, X, Y), float)
        GX, GY = np.meshgrid(X, Y, indexing="ij")
        c, rr, _ = _env_radii(GX, GY, m, ptot)
        env.append(dict(z=round(float(z), 1), c=c, **rr))
        W = max(1.3 * (max(xs[-1] - xs[0], ys[-1] - ys[0]) / 2), 2.5 * max(rr["p75"]))
    return env


def _setting(des, row):
    """The saved focus setting of an operating row: the adapter's search axes, or the single slide of the offset and
    fan-beam adapters (which declare no search axes; their slide key is ad.slide_key)."""
    if des.ad.axes:
        return des.setting(row)
    key = getattr(des.ad, "slide_key", None)
    return (row[key] / 1e3,) if key and key in row else ()


def _case_state(folder, i):
    """(entry, design, operating row, case, field of the saved setting) of operating case i of the folder's design. Raises
    RuntimeError if the design cannot be re-built or its saved setting is infeasible, ValueError for a bad case index.
    The caller holds _compute (em.cfg and the horn model are module-global)."""
    ent = _entry(folder)
    des = _design(folder, ent)
    if isinstance(des, Exception):
        raise RuntimeError("the design could not be re-built: %s" % des)
    if not 0 <= i < len(des.rows):
        raise ValueError("no operating case %d" % i)
    row, case = des.rows[i], des.cases[i]
    from . import horn
    em.set_frequency(des.spec.freq_hz)                           # another design may have changed the globals since
    horn.use(des.spec.horn_type, des.spec.feed_model, des.spec.horn_input_radius_m)
    fld = des.field(_setting(des, row), case)
    if fld is None:
        raise RuntimeError("the saved setting of this case is infeasible in the re-built design")
    return ent, des, row, case, fld


def _operating_power(des, row):
    """(horn power W, loss factor) of an operating row: the loss factor is the whole saved loss budget (Design.loss leaves
    out the surface items), so density per horn W x lossf x p_horn is the beam-normal density."""
    p_horn = float(row.get("horn_W") or (row.get("source_W", 0) / des.line))
    return p_horn, des.loss * 10 ** (-des.surface_items_db / 10)


def _densities(ent, i, des, row, case, fld):
    """(S, lo, hi) of case i, cached in the design's entry: S the level-plane density (W/m^2) on every rectenna cell
    (cell order) at the row's operating power, lo / hi the density band."""
    if i not in ent["dens"]:
        p_horn, lossf = _operating_power(des, row)
        ent["dens"][i] = (np.asarray(fld.values(case), float) * lossf * case.factor * p_horn, des.lo, des.hi)
    return ent["dens"][i]


def rectenna_densities(folder, i):
    """(S, lo, hi) for operating case i of the folder's design (see _densities): the same numbers the design's coverage
    uses, computed once per design file and case. Raises as _case_state does."""
    with _compute:
        ent = _entry(folder)
        if i not in ent["dens"]:
            ent, des, row, case, fld = _case_state(folder, i)
            _densities(ent, i, des, row, case, fld)
        return ent["dens"][i]


def beam(folder, i):
    """Beam model of operating case i (cached): planes from the near-zone limit to 1.25 R."""
    with _compute:
        return _beam(folder, i)


def _wide_to_tight_plane(f, z, c, D, lam, ext, hx, hy):
    """One beam plane at distance z: a wide grid finds the beam, a tight grid resolves it. Returns (X, Y, m) of the tight
    grid centred on the aim point c with half-width W2 (m is the density per horn W)."""
    W1 = ext / 2 + 3 * lam * z / D + max(hx, hy)
    X, Y, m = _plane(f, z, c, W1, N_GRID_WIDE)
    pk = m.max()
    if not pk > 0:
        return None
    msk = m >= pk * 10 ** (-1.3)
    GX, GY = np.meshgrid(X, Y, indexing="ij")
    rad = float(np.max(np.hypot(GX[msk] - c[0], GY[msk] - c[1])))
    W2 = max(1.35 * rad, 4 * (X[1] - X[0]), 0.02 * D)
    return _plane(f, z, c, W2, N_GRID)


def _plane_record(X, Y, m, z, c, scale, alt):
    """The beam model's record of one plane from its tight grid: normalised map (0-255, whole and every other point), the
    centroid of the -3 dB core, the -3 / -10 dB outlines and the peak (W/m^2)."""
    pk = float(m.max())
    mn = m / pk
    GX, GY = np.meshgrid(X, Y, indexing="ij")
    core = mn >= 0.5
    cc = (float((GX * mn)[core].sum() / mn[core].sum()), float((GY * mn)[core].sum() / mn[core].sum()))
    outl = [_outline(mn, X, Y, cc, 10 ** (L / 10)) for L in LEVELS_DB]
    ip = np.unravel_index(np.argmax(m), m.shape)
    return dict(z=round(float(z), 3), c=_r(cc), aim=_r(c), peak=round(pk * scale, 4), peak_xy=_r([X[ip[0]], Y[ip[1]]]),
                r3=_r(outl[0], 3), r10=_r(outl[1], 3), grid=[round(float(X[0]), 3), round(float(Y[0]), 3), round(float(2 * (X[1] - X[0])), 5)],
                map=np.round(mn[::2, ::2] * 255).astype(int).tolist(),
                map_full=np.round(mn * 255).astype(int).tolist(), alt=alt)


def _rectenna_bins(rect, S):
    """The rectenna's cells with densities S averaged into at most MAX_RECT_BINS bins for display: each bin is
    [u0, u1, v0, v1, mean density], its extent that of its cells grown by half a cell."""
    cells = np.asarray(rect.cells, float)
    u, v = cells[:, 0], cells[:, 1]
    span_u, span_v = np.ptp(u) or 1e-3, np.ptp(v) or 1e-3
    cell = float(getattr(rect, "cell", 0) or 0) or math.sqrt(span_u * span_v / max(len(u), 1))
    b = max(cell, math.sqrt(len(u) * cell * cell / MAX_RECT_BINS))
    nu, nv = max(1, int(math.ceil(span_u / b))), max(1, int(math.ceil(span_v / b)))
    bu, bv = span_u / nu, span_v / nv
    iu = np.minimum(((u - u.min()) / bu).astype(int), nu - 1)
    iv = np.minimum(((v - v.min()) / bv).astype(int), nv - 1)
    key = iu * nv + iv
    sums, cnt = np.bincount(key, S, nu * nv), np.bincount(key, None, nu * nv)
    order = np.argsort(key, kind="stable")                       # cells grouped by bin: one reduceat per extent
    first = np.concatenate([[0], np.cumsum(cnt[cnt > 0])[:-1]])
    used = np.nonzero(cnt)[0]
    lo_u, hi_u = np.minimum.reduceat(u[order], first), np.maximum.reduceat(u[order], first)
    lo_v, hi_v = np.minimum.reduceat(v[order], first), np.maximum.reduceat(v[order], first)
    return [[round(float(a - cell / 2), 4), round(float(b_ + cell / 2), 4), round(float(c - cell / 2), 4),
             round(float(d_ + cell / 2), 4), round(float(sums[k] / cnt[k]), 3)]
            for k, a, b_, c, d_ in zip(used, lo_u, hi_u, lo_v, hi_v)]


def _beam(folder, i):
    ent = _entry(folder)
    if i in ent["beam"]:
        return ent["beam"][i]
    ent, des, row, case, fld = _case_state(folder, i)
    xs, ys, A, h = fld.f
    A = np.asarray(A, complex)
    f = (np.asarray(xs, float), np.asarray(ys, float), A, h)
    lam, D, R = em.cfg.lam, des.ad.D, case.R
    p_horn, lossf = _operating_power(des, row)
    scale = lossf * p_horn                                       # density per horn W -> beam-normal W/m^2
    # aperture: the power-weighted centre of the field, the beam's start
    w = np.abs(A) ** 2
    ax0 = float((w.sum(1) @ f[0]) / w.sum()); ay0 = float((w.sum(0) @ f[1]) / w.sum())
    ext = max(f[0][-1] - f[0][0], f[1][-1] - f[1][0]) + h
    cx, cy = fld.cx, fld.cy

    def centre(z):
        return (ax0 + (cx - ax0) * z / R, ay0 + (cy - ay0) * z / R)

    alt_rx, h_rx = row.get("altitude_m"), row.get("height_above_tx_m")

    def alt(z):
        """Altitude (m, the spec's datum) of the beam axis at distance z: slant rows only (straight line to the rectenna)."""
        if alt_rx is None or h_rx is None:
            return None
        return round(float(alt_rx - h_rx + z * h_rx / R), 1)

    hx, hy = des.rect.half_extent(case)
    W_far = ext / 2 + 3 * lam * R / D
    z_fres = 0.62 * math.sqrt(ext ** 3 / lam)                       # Milligan Eq. 2-21 region (radiating near field)
    z_samp = 2 * h * (ext + 2 * W_far) / lam                         # kernel phase step k |X - x'| h / z < pi
    z0 = min(max(z_fres, z_samp), 0.5 * R)
    zs = np.unique(np.append(np.linspace(z0, 1.25 * R, N_PLANES - 1), R))      # always a plane at the rectenna
    planes = []
    for z in zs:
        c = centre(z)
        grid = _wide_to_tight_plane(f, z, c, D, lam, ext, hx, hy)
        if grid is not None:
            planes.append(_plane_record(*grid, z, c, scale, alt(z)))
    # rectenna cells at the operating power (level-plane density, as the design's coverage)
    S, lo, hi = _densities(ent, i, des, row, case, fld)
    inband = float(np.mean((S >= lo) & (S <= hi)) * 100)
    panels = [dict(name=p["name"], rect=_r(rr)) for p, rr in zip(des.rect.panels or [], getattr(des.rect, "panel_rects", []) or [])]
    out = dict(i=i, label=case_label(row, des.d["spec"]), R=round(R, 3), psi_deg=round(math.degrees(case.psi), 4) if case.slant else 0.0,
               phi_deg=round(math.degrees(case.phi), 4) if case.slant else 0.0, slant=bool(case.slant), aim=_r([cx, cy]),
               aperture=_r([ax0, ay0]), alt_site=alt(0.0), alt_rx=alt(R), z_near=round(float(z0), 3), z_fresnel=round(z_fres, 3), p_horn_W=round(p_horn, 3),
               source_W=row.get("source_W"), loss_dB=round(-10 * math.log10(lossf), 3), planes=planes,
               env=_envelope(f[0], f[1], A, h, (ax0, ay0), (cx, cy), R, z_fres),
               sub_move_mm=[row.get(k) for k in ("sub_dx_mm", "sub_dz_mm")] if "sub_dx_mm" in row else None,
               rect=dict(bins=_rectenna_bins(des.rect, S), panels=panels, cells=len(des.rect.cells), band=[lo, hi],
                         inband_pct=round(inband, 2), inband_saved_pct=row.get("inband_pct"),
                         s_min=round(float(S.min()), 3), s_max=round(float(S.max()), 3)))
    ent["beam"][i] = out
    return out
