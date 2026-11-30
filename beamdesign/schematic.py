"""Side-view (x-z plane) schematics for the GUI: reflector profiles, horn outline,
foci and a few geometric-optics rays. Coordinates in mm, z along boresight."""
import math
from .em import add, sub, mul, unit
from .horn import horn_geometry


def _mm(pts):
    return [[round(1e3 * x, 2), round(1e3 * z, 2)] for x, z in pts]


def _horn_outline(mouth, axis, fp):
    """Horn outline in the x-z plane: mouth centre (x, z), unit axis (ax, az) pointing out of the mouth."""
    hg = horn_geometry(fp)
    L, Lw, aw = hg["flare_length"], hg["waveguide_length"], hg["waveguide_radius"]
    ax, az = axis
    nx, nz = -az, ax
    pc = lambda s, r: (mouth[0] + s * ax + r * nx, mouth[1] + s * az + r * nz)
    a = fp.a
    return [pc(0, a), pc(-L, aw), pc(-L - Lw, aw), pc(-L - Lw, -aw), pc(-L, -aw), pc(0, -a), pc(0, a)]


def _pack(parts, points, rays, extent_note=""):
    return dict(parts=[dict(name=n, kind=k, pts=_mm(p)) for n, k, p in parts],
                points=[dict(name=n, xy=[round(1e3 * x, 2), round(1e3 * z, 2)]) for n, (x, z) in points],
                rays=[_mm(r) for r in rays], note=extent_note)


def cassegrain(geo, fp, info):
    D, f = geo.D, geo.f
    hole = fp.a + 0.003 if info["z_mouth"] <= 1e-9 else 0.0
    main = [(r, r * r / (4 * f)) for r in [-D / 2 + D * i / 200 for i in range(201)]]
    mainL = [p for p in main if p[0] <= -hole] if hole else main
    mainR = [p for p in main if p[0] >= hole] if hole else []
    rs = geo.Ds_phys / 2
    subp = [(r, geo.z_hc + geo.a * math.sqrt(1 + r * r / geo.b ** 2)) for r in [-rs + 2 * rs * i / 80 for i in range(81)]]
    horn = _horn_outline((0.0, info["z_mouth"]), (0.0, 1.0), fp)
    rays = []
    for k in (-0.9, -0.55, -0.2, 0.2, 0.55, 0.9):
        pth = []
        geo.trace(abs(k) * geo.theta0, 0.0, pth)
        if pth:
            rays.append([(math.copysign(1, k) * x, z) for x, z in pth])
    parts = [("main reflector", "reflector", mainL)] + ([("main reflector", "reflector", mainR)] if mainR else []) + \
            [("subreflector", "sub", subp), ("horn", "horn", horn)]
    pts = [("F (main focus)", (0.0, f)), ("feed phase centre", (0.0, geo.z_feed))]
    return _pack(parts, pts, rays)


def ring_focus(geo, fp, info):
    D, f, rv = geo.D, geo.f, geo.rv
    side = [(r, (r - rv) ** 2 / (4 * f)) for r in [rv + (D / 2 - rv) * i / 100 for i in range(101)]]
    subp = []
    for i in range(61):
        th = geo.theta0 * i / 60
        res = geo._sub_point(th)
        if res:
            subp.append(res[0])
    subfull = [(-x, z) for x, z in reversed(subp)] + subp
    z_mouth = geo.z_feed + fp.pc
    horn = _horn_outline((0.0, z_mouth), (0.0, 1.0), fp)
    rays = []
    for k in (-0.85, -0.5, -0.15, 0.15, 0.5, 0.85):
        pth = []
        geo.trace(abs(k) * geo.theta0, 0.0, 0.0, pth)
        if pth:
            rays.append([(math.copysign(1, k) * x, z) for x, z in pth])
    parts = [("main reflector", "reflector", side), ("main reflector", "reflector", [(-x, z) for x, z in side]),
             ("subreflector", "sub", subfull), ("horn", "horn", horn)]
    pts = [("ring focus", (rv, f)), ("ring focus", (-rv, f)), ("feed phase centre", (0.0, geo.z_feed))]
    return _pack(parts, pts, rays)


def _parab_hit(P, d, f):
    """First intersection t > 0 of P + t d with z = (x^2+y^2)/(4f), in 3-D."""
    A = (d[0] ** 2 + d[1] ** 2) / (4 * f)
    B = 2 * (P[0] * d[0] + P[1] * d[1]) / (4 * f) - d[2]
    C = (P[0] ** 2 + P[1] ** 2) / (4 * f) - P[2]
    if abs(A) < 1e-15:
        return -C / B
    disc = B * B - 4 * A * C
    if disc < 0:
        return None
    ts = [t for t in ((-B - math.sqrt(disc)) / (2 * A), (-B + math.sqrt(disc)) / (2 * A)) if t > 1e-9]
    return min(ts) if ts else None


def offset(geo, fp, info):
    f, H, D = geo.f, geo.H, geo.D
    dish = [(x, x * x / (4 * f)) for x in [H - D / 2 + D * i / 150 for i in range(151)]]
    parent = [(x, x * x / (4 * f)) for x in [-0.25 * D + (H - D / 2 + 0.25 * D) * i / 60 for i in range(61)]]
    u = geo.u
    F = (0.0, f)
    horn = _horn_outline((F[0] + fp.pc * u[0], F[1] + fp.pc * u[2]), (u[0], u[2]), fp)
    rays = []
    for x in [H - 0.45 * D, H - 0.2 * D, H + 0.05 * D, H + 0.3 * D, H + 0.47 * D]:
        z = x * x / (4 * f)
        rays.append([F, (x, z), (x, geo.z_ap)])
    parts = [("parent paraboloid", "guide", parent), ("offset reflector", "reflector", dish), ("horn", "horn", horn)]
    pts = [("F (focus, feed phase centre)", F)]
    return _pack(parts, pts, rays, "cross-section in the plane of symmetry (y = 0)")


def offset_gregorian(geo, fp, info):
    """Offset Gregorian (sigma = +1) or offset Cassegrain (sigma = -1)."""
    f, H, D = geo.f, geo.H, geo.D
    sg = getattr(geo, "sigma", 1)
    dish = [(x, x * x / (4 * f)) for x in [H - D / 2 + D * i / 150 for i in range(151)]]
    w0 = mul(geo.u0, -sg)
    subp = []
    for i in range(61):
        a = -geo.psie + 2 * geo.psie * i / 60
        c, s = math.cos(a), math.sin(a)
        w = (w0[0] * c + w0[2] * s, 0.0, -w0[0] * s + w0[2] * c)
        P, _ = geo.sub_point_from_F(w)
        subp.append((P[0], P[2]))
    fa = geo.feed_axis
    horn = _horn_outline((geo.Fp[0] + fp.pc * fa[0], geo.Fp[2] + fp.pc * fa[2]), (fa[0], fa[2]), fp)
    rays = []
    for k in (-0.85, -0.4, 0.0, 0.4, 0.85):
        a = k * geo.psie
        c, s = math.cos(a), math.sin(a)
        w = (w0[0] * c + w0[2] * s, 0.0, -w0[0] * s + w0[2] * c)
        P, _ = geo.sub_point_from_F(w)
        d = mul(unit(sub(geo.F, P)), sg)      # Gregorian: through the real focus; Cassegrain: away from the virtual one
        t = _parab_hit(P, d, f)
        if t is None:
            continue
        M = add(P, mul(d, t))
        rays.append([(geo.Fp[0], geo.Fp[2]), (P[0], P[2]), (M[0], M[2]), (M[0], geo.z_ap)])
    parts = [("offset main reflector", "reflector", dish),
             ("ellipsoidal subreflector" if sg > 0 else "hyperboloidal subreflector", "sub", subp), ("horn", "horn", horn)]
    pts = [("F (main focus)", (0.0, f)), ("F' (feed phase centre)", (geo.Fp[0], geo.Fp[2]))]
    return _pack(parts, pts, rays, "cross-section in the plane of symmetry (y = 0)")


def offset_fanbeam(geo, fp, info):
    """Side view (offset plane) of the elongated offset reflector; the feed is drawn as a box of its nominal size."""
    f, H, Dx = geo.f, geo.H, geo.Dx
    dish = [(x, geo.surface_z(x, 0.0)) for x in [H - Dx / 2 + Dx * i / 150 for i in range(151)]]
    parent = [(x, x * x / (4 * f)) for x in [-0.25 * Dx + (H - Dx / 2 + 0.25 * Dx) * i / 60 for i in range(61)]]
    u = geo.u
    F = (0.0, f)
    a = fp.a
    p = (-u[2], u[0])
    feed = [(F[0] + a * p[0], F[1] + a * p[1]), (F[0] - a * p[0], F[1] - a * p[1]),
            (F[0] - a * p[0] - 2 * a * u[0], F[1] - a * p[1] - 2 * a * u[2]),
            (F[0] + a * p[0] - 2 * a * u[0], F[1] + a * p[1] - 2 * a * u[2]), (F[0] + a * p[0], F[1] + a * p[1])]
    rays = []
    for x in [H - 0.45 * Dx, H - 0.2 * Dx, H + 0.05 * Dx, H + 0.3 * Dx, H + 0.47 * Dx]:
        z = geo.surface_z(x, 0.0)
        rays.append([F, (x, z), (x, geo.z_ap)])
    parts = [("parent paraboloid", "guide", parent), ("fan-beam reflector (offset plane)", "reflector", dish),
             ("feed (elliptical beam)", "horn", feed)]
    pts = [("F (focus, feed phase centre)", F)]
    return _pack(parts, pts, rays, "cross-section in the plane of symmetry (y = 0); the aperture is %.3g x %.3g m"
                 % (geo.Dx, geo.Dy))


def cassegrain_shaped(geo, fp, info):
    """Side view of the dual-shaped Cassegrain (tabulated profiles)."""
    main = [(x, z) for x, z in geo.main]
    mainL = [(-x, z) for x, z in reversed(main)]
    subp = [(-x, z) for x, z in reversed(geo.sub)] + list(geo.sub)
    horn = _horn_outline((0.0, info["z_mouth"]), (0.0, 1.0), fp)
    rays = []
    for k in (-0.9, -0.55, -0.2, 0.2, 0.55, 0.9):
        pth = []
        geo.trace(abs(k) * geo.theta0, 0.0, pth)
        if pth:
            rays.append([(math.copysign(1, k) * x, z) for x, z in pth])
    parts = [("main reflector (shaped)", "reflector", mainL), ("main reflector (shaped)", "reflector", main),
             ("subreflector (shaped)", "sub", subp), ("horn", "horn", horn)]
    pts = [("feed phase centre", (0.0, geo.z_feed))]
    return _pack(parts, pts, rays, "meridian cross-section; both reflectors shaped for the prescribed aperture distribution")


def gregorian(geo, fp, info):
    """Regular (axisymmetric) Gregorian: the ellipsoid's far half beyond the main focus; rays cross the axis at F."""
    D, f = geo.D, geo.f
    hole = fp.a + 0.003 if info["z_mouth"] <= 1e-9 else 0.0
    main = [(r, r * r / (4 * f)) for r in [-D / 2 + D * i / 200 for i in range(201)]]
    mainL = [p for p in main if p[0] <= -hole] if hole else main
    mainR = [p for p in main if p[0] >= hole] if hole else []
    rs = geo.Ds_phys / 2
    subp = [(r, geo.sub_z(r)) for r in [-rs + 2 * rs * i / 80 for i in range(81)]]
    horn = _horn_outline((0.0, info["z_mouth"]), (0.0, 1.0), fp)
    rays = []
    for k in (-0.9, -0.55, -0.2, 0.2, 0.55, 0.9):
        pth = []
        geo.trace(abs(k) * geo.theta0, 0.0, pth)
        if pth:
            rays.append([(math.copysign(1, k) * x, z) for x, z in pth])
    parts = [("main reflector", "reflector", mainL)] + ([("main reflector", "reflector", mainR)] if mainR else []) + \
            [("subreflector", "sub", subp), ("horn", "horn", horn)]
    pts = [("F (main focus)", (0.0, f)), ("feed phase centre", (0.0, geo.z_feed))]
    return _pack(parts, pts, rays)


def build(antenna, geo, fp, info):
    fn = {"cassegrain": cassegrain, "cassegrain_vertex": cassegrain, "ring_focus": ring_focus,
          "offset": offset, "offset_gregorian": offset_gregorian, "offset_cassegrain": offset_gregorian,
          "offset_fanbeam": offset_fanbeam,
          "cassegrain_shaped": cassegrain_shaped, "gregorian": gregorian}[antenna]
    try:
        return fn(geo, fp, info)
    except Exception as exc:                 # a schematic must never break a design
        return dict(parts=[], points=[], rays=[], note="schematic unavailable: %s" % exc)
