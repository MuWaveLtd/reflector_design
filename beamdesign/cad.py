"""STEP export of a saved design's reflectors and horn, for mechanical design (needs cadquery).

Run on demand only (the GUI's CAD export); the design run never calls it. Files go to <design folder>/CAD/, one per part:
the reflectors are thin sheets (faces, no thickness), the horn is a solid wall of HORN_WALL_MM. Units are mm.

  positioned  each part in the main-vertex frame (origin at the main reflector's parent vertex, +Z on its axis)
  surface     each part in its own local frame, no position or rotation applied:
              main reflector     as positioned (its frame is the main vertex; an offset section keeps its offset from it)
              axisymmetric sub   vertex at the origin, axis +Z
              offset Gregorian sub   the ellipsoid's own frame (centre at the origin, major axis +Z)
              horn               port face centred at the origin, axis +Z towards the mouth

The shapes are for footprint and general form (splines through sampled profiles), not for surface tolerance."""
import json, math, os, re

SUPPORTED = ("cassegrain", "cassegrain_vertex", "cassegrain_shaped", "offset_gregorian", "offset_cassegrain", "gregorian")
MODES = ("positioned", "surface", "both")
CAD_DIR = "CAD"
HORN_WALL_MM = 3.0
NPTS = 120


def _cq():
    try:
        import cadquery as cq
    except ImportError as exc:
        raise RuntimeError("STEP export needs cadquery (pip install cadquery)") from exc
    return cq


def _vars(d):
    """Numeric HFSS variables of a design (expressions such as 'Lf/2' are skipped), in mm or radians."""
    out = {}
    for name, val, _ in d["hfss"]["variables"]:
        try:
            out[name] = float(re.sub(r"[a-zA-Z]+$", "", str(val).strip()))
        except ValueError:
            pass
    return out


def _revolved_face(cq, pts):
    """Sheet made by revolving a spline through (r, z) points about Z."""
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol
    from OCP.gp import gp_Ax1, gp_Pnt, gp_Dir
    edge = cq.Edge.makeSpline([cq.Vector(r, 0.0, z) for r, z in pts])
    rev = BRepPrimAPI_MakeRevol(edge.wrapped, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)))
    return cq.Shape.cast(rev.Shape())


def _sample(r0, r1, fz, n=NPTS):
    return [(r0 + (r1 - r0) * i / (n - 1), fz(r0 + (r1 - r0) * i / (n - 1))) for i in range(n)]


def _clean(pts, tol=1e-9):
    """Drop repeated points and points in the middle of a straight run."""
    out = []
    for p in pts:
        if out and math.hypot(p[0] - out[-1][0], p[1] - out[-1][1]) < 1e-9:
            continue
        out.append(p)
    i = 1
    while i < len(out) - 1:
        a, b, c = out[i - 1], out[i], out[i + 1]
        if abs((b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0])) < tol:
            del out[i]
        else:
            i += 1
    return out


def _offset_polyline(pts, t):
    """The open (r, z) polyline shifted by t to its right-hand side (the wall side), mitred at the joints; the end
    points slide along their segment back to the original end planes (flat port and mouth faces)."""
    segs = []
    for (r0, z0), (r1, z1) in zip(pts, pts[1:]):
        L = math.hypot(r1 - r0, z1 - z0)
        dr, dz = (r1 - r0) / L, (z1 - z0) / L
        segs.append(((r0 + t * dz, z0 - t * dr), (dr, dz)))

    def to_z(seg, zt):
        (pr, pz), (dr, dz) = seg
        return (pr, pz) if abs(dz) < 1e-12 else (pr + (zt - pz) / dz * dr, zt)

    out = [to_z(segs[0], pts[0][1])]
    for (p1, d1), (p2, d2) in zip(segs, segs[1:]):
        cross = d1[0] * d2[1] - d1[1] * d2[0]
        s = ((p2[0] - p1[0]) * d2[1] - (p2[1] - p1[1]) * d2[0]) / cross
        out.append((p1[0] + s * d1[0], p1[1] + s * d1[1]))
    out.append(to_z(segs[-1], pts[-1][1]))
    return out


def _horn_solid(cq, h):
    """Horn in its local frame: port face at z = 0, axis +Z, wall HORN_WALL_MM on the outside of the saved inner profile."""
    mm = lambda k: h[k]["mm"]
    aw, ah, Lw, L = mm("waveguide_radius"), mm("aperture_radius"), mm("waveguide_length"), mm("flare_length")
    if h.get("type") == "dual_mode":
        r1, rs, Lp = mm("pre_step_radius"), mm("step_radius"), mm("phasing_section_length")
        inner = [(aw, 0.0), (aw, Lw / 2), (r1, Lw), (rs, Lw), (rs, Lw + Lp), (ah, Lw + L)]
    else:
        inner = [(aw, 0.0), (aw, Lw), (ah, Lw + L)]
    inner = _clean(inner)
    outer = _offset_polyline(inner, HORN_WALL_MM)
    poly = inner + outer[::-1]
    return cq.Workplane("XZ").polyline(poly).close().revolve(360, (0, 0, 0), (0, 1, 0)).val(), Lw + L


def _place_z_axis(cq, shape, axis, origin):
    """Rotate +Z onto `axis` (unit vector), then move the origin to `origin`."""
    ax, ay, az = axis
    cx, cy = -ay, ax                                   # z x axis
    n = math.hypot(cx, cy)
    if n > 1e-12:
        shape = shape.rotate(cq.Vector(0, 0, 0), cq.Vector(cx, cy, 0), math.degrees(math.atan2(n, az)))
    elif az < 0:
        shape = shape.rotate(cq.Vector(0, 0, 0), cq.Vector(1, 0, 0), 180.0)
    return shape.translate(cq.Vector(*origin))


def _unit(v):
    n = math.sqrt(sum(x * x for x in v))
    return tuple(x / n for x in v)


def _axisymmetric(cq, d):
    """Cassegrain family and the regular Gregorian: main and sub as revolved sheets, horn on the axis."""
    c0, c1 = d["hfss"]["curves"][0], d["hfss"]["curves"][1]
    v = _vars(d)
    if "points_mm" in c0:
        main_pts, sub_pts = [tuple(p) for p in c0["points_mm"]], [tuple(p) for p in c1["points_mm"]]
    elif d["spec"]["antenna"] == "gregorian":          # ellipsoid (e < 1): its far half, facing the feed
        cc = v["Lf"] / 2
        aa = cc / v["ecc"]
        bb = math.sqrt(aa * aa - cc * cc)
        zc = v["Fm"] - cc + v.get("dz_sub", 0.0)
        main_pts = _sample(c0["t_start"], c0["t_end"], lambda r: r * r / (4 * v["Fm"]))
        sub_pts = _sample(0.0, c1["t_end"], lambda r: zc + aa * math.sqrt(max(0.0, 1 - (r / bb) ** 2)))
    else:
        cc = v["Lf"] / 2
        aa = cc / v["ecc"]
        bb = math.sqrt(cc * cc - aa * aa)
        zv = v["Fm"] - cc + aa + v.get("dz_sub", 0.0)
        main_pts = _sample(c0["t_start"], c0["t_end"], lambda r: r * r / (4 * v["Fm"]))
        sub_pts = _sample(0.0, c1["t_end"], lambda r: zv + aa * (math.sqrt(1 + (r / bb) ** 2) - 1))
    main = _revolved_face(cq, main_pts)
    z0 = sub_pts[0][1]
    sub_pos = _revolved_face(cq, sub_pts)
    sub_surf = _revolved_face(cq, [(r, z - z0) for r, z in sub_pts])
    h = d["horn"]
    zm = (h.get("mouth_height_above_main_vertex") or {}).get("mm", v.get("zm"))
    horn, length = _horn_solid(cq, h)
    horn_pos = _place_z_axis(cq, horn, (0, 0, 1), (0, 0, zm - length))
    return {"main_reflector": (main, main), "subreflector": (sub_pos, sub_surf), "horn": (horn_pos, horn)}


def _gregorian(cq, d):
    """Offset Gregorian: paraboloid section (rim a vertical cylinder about x = H) and the used ellipsoid section.
    Also the offset Cassegrain (design["spec"]["antenna"] == "offset_cassegrain"): the same main dish, the sub is the
    convex hyperboloid branch that wraps the main focus F (vertex c - a from F towards the feed focus Fp = F + 2c w,
    w = (-sin beta, 0, -cos beta) = design.json's "F->Fp"), cut by the main rim cone from F, which opens towards the
    dish (for the Gregorian the sub lies beyond F, so the cone opens away from the dish)."""
    cass = d["spec"]["antenna"] == "offset_cassegrain"
    v = _vars(d)
    D, f, H, psi0, psie, a, c, beta = (v[k] for k in ("D", "f", "H", "psi0", "psie", "a", "c", "beta"))
    dx, dz = v.get("sub_dx", 0.0), v.get("sub_dz", 0.0)
    r0, r1 = max(0.0, H - D / 2), H + D / 2
    dish = _revolved_face(cq, _sample(r0, r1, lambda r: r * r / (4 * f)))
    cyl = cq.Solid.makeCylinder(D / 2, r1 * r1 / (4 * f) + 20.0, cq.Vector(H, 0, -10.0), cq.Vector(0, 0, 1))
    main = dish.intersect(cyl)

    if cass:                                           # hyperbola: local z along w from the centre; the branch at z < 0
        b = math.sqrt(c * c - a * a)
        rmax = 10.0 * c
        ell = _revolved_face(cq, [(r, -a * math.sqrt(1 + (r / b) ** 2)) for r in (rmax * i / (NPTS - 1) for i in range(NPTS))])
    else:
        b = math.sqrt(a * a - c * c)
        ell = _revolved_face(cq, [(b * math.sin(p), a * math.cos(p)) for p in (math.pi * i / (NPTS - 1) for i in range(NPTS))])
    tilt = math.degrees(beta) + 180.0                  # local +Z (focus to focus) onto (-sin beta, 0, -cos beta)
    wax = (-math.sin(beta), 0.0, -math.cos(beta))
    F = (dx, 0.0, f + dz)
    C = (F[0] + c * wax[0], 0.0, F[2] + c * wax[2])
    ell_pos = ell.rotate(cq.Vector(0, 0, 0), cq.Vector(0, 1, 0), tilt).translate(cq.Vector(*C))
    h = 1.5 * (a + c) if not cass else 6.0 * c * (1.0 + math.tan(psie)) + D   # the Cassegrain branch reaches ~0.7 m from F (rim cone to 79 deg)
    sgn = 1.0 if cass else -1.0
    cone = cq.Solid.makeCone(0.0, h * math.tan(psie), h, cq.Vector(*F), cq.Vector(sgn * math.sin(psi0), 0, -sgn * math.cos(psi0)))
    sub_pos = ell_pos.intersect(cone)
    sub_surf = sub_pos.translate(cq.Vector(-C[0], 0, -C[2])).rotate(cq.Vector(0, 0, 0), cq.Vector(0, 1, 0), -tilt)

    g = d["geometry"]
    mouth, port = g["horn_mouth_centre_xyz"]["mm"], g["port_face_centre_xyz"]["mm"]
    horn, _ = _horn_solid(cq, d["horn"])
    horn_pos = _place_z_axis(cq, horn, _unit([m - p for m, p in zip(mouth, port)]), port)
    return {"main_reflector": (main, main), "subreflector": (sub_pos, sub_surf), "horn": (horn_pos, horn)}


def build_parts(design, cq=None):
    """{part: (positioned shape, surface shape)} for a design dict (design.json); cq: the cadquery module (imported
    when omitted)."""
    cq = cq or _cq()
    ant = design["spec"]["antenna"]
    if ant not in SUPPORTED:
        raise ValueError("STEP export is not available for '%s' (supported: %s)" % (ant, ", ".join(SUPPORTED)))
    return _gregorian(cq, design) if ant in ("offset_gregorian", "offset_cassegrain") else _axisymmetric(cq, design)


def list_files(folder):
    d = os.path.join(folder, CAD_DIR)
    if not os.path.isdir(d):
        return []
    return [dict(name=f, bytes=os.path.getsize(os.path.join(d, f))) for f in sorted(os.listdir(d))
            if f.lower().endswith(".step") and os.path.isfile(os.path.join(d, f))]


def export_folder(folder, mode="both"):
    """Write the STEP files of the design in `folder` into <folder>/CAD/ (overwriting earlier ones); returns list_files()."""
    if mode not in MODES:
        raise ValueError("mode must be one of %s" % (MODES,))
    with open(os.path.join(folder, "design.json"), encoding="utf-8") as fh:
        design = json.load(fh)
    cq = _cq()
    parts = build_parts(design, cq)
    out = os.path.join(folder, CAD_DIR)
    os.makedirs(out, exist_ok=True)
    prefix = os.path.basename(os.path.normpath(folder))
    for name, (pos, surf) in parts.items():
        for label, shape in (("positioned", pos), ("surface", surf)):
            if mode not in (label, "both"):
                continue
            path = os.path.join(out, "%s_%s_%s.step" % (prefix, name, label))
            tmp = path + ".tmp"
            cq.exporters.export(shape, tmp, exportType="STEP")
            os.replace(tmp, path)
    return list_files(folder)
