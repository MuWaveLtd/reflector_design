"""Pereira & Carvalho 2022 (Sci. Rep. 12:20894, CC BY 4.0): the 5.8 GHz double-reflector WPT link rebuilt as a full
vector PO chain, and the paper's figures recreated with the package's models over the paper's own (digitised) data.

Link model (no Gaussian-beam or far-zone approximation anywhere):
  Tx horn   the paper's conical horn (a = 108.93 mm, slant 305.87 mm) as Huygens mouth currents
            (po_dual.horn_aperture_source; the dish is in the horn's near field: 2D^2/lambda = 1.8 m > d_in)
  dish 1    PO currents J = 2 n x H_inc on the offset paraboloid, f = 726.75 mm, projected aperture 1058.97 mm
  link      exact radiation of the dish currents to the mid plane, 5 m between the dish centres
  S21       reciprocity: S21 = (1 / 4 P) * integral over the mid plane of (E1 x H2 - E2 x H1) . z, with the Rx side the
            mirror image of the Tx side (so its mid-plane fields are the mirrored Tx fields); |S21|^2 is the
            power-transfer efficiency, spillover, taper, phase and diffraction included
Offset geometry (not given in the paper): a 1145.31 mm physical height on a 1058.97 mm projected circle gives
H D / (2 f) = 436.3 mm, so the projected aperture centre is H = 598.8 mm above the axis; the feed then looks at the
dish centre 44.8 deg above horizontal (the paper's best "vertical angle" is ~49 deg).
Feed guide radius (not given): 19.3 mm, from the TE11 cutoff at 4.55 GHz where the measured S11 -> 0 dB and S21
collapses (Figs. 2d, 3b). It only enters the frequency sweep's cutoff.
Horn placement (Table 4): the horn's Gaussian waist at d_in = 872.70 mm from the dish centre, z0 = 87.19 mm inside the
mouth, so the mouth is d_in - z0 from the dish centre on the line from the focus to the dish centre (0.146 m = one
Rayleigh range beyond f: that is what focuses the beam at L/2; a feed at the focus collimates it).
Sweeps: the Tx horn moves (Z, X) or turns (vertical/horizontal angle) and the Rx stays at its nominal pose, so the
Rx mid-plane field is the mirrored NOMINAL Tx field. Pivot for the angle sweeps (not given): the back end of the
feed guide (the tripod clamp, Fig. 4), 287 mm behind the mouth.

    python -m validation.pereira_link [run|plots]     -> validation/pereira/pereira_link.json and the figure PNGs
"""
import json, math, os, sys
import numpy as np
from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign import em, horn

OUT = os.path.join("validation", "pereira")
A_H, RH_H, R_WG = 0.10893, 0.30587, 0.0193
F, D = 0.72675, 1.05897
HC = math.sqrt(1.14531 ** 2 - D ** 2) * 2 * F / D            # projected aperture centre height
L = 5.0
TH0 = 35.0                                                   # feed half-cone to the rim for the practical phase centre
D_IN, Z0 = 0.87270, 0.08719
BACK = 0.05224 + (A_H - R_WG) / math.tan(math.asin(A_H / RH_H))   # guide back end behind the mouth (tripod pivot)
_NOM = {}


def feed(freq):
    em.set_frequency(freq)
    horn.use_physics("full")
    return horn.FeedPattern(A_H, A_H ** 2 / (2 * em.cfg.lam * RH_H), theta0_deg=TH0)


def dish_mesh(step):
    n = int(D / step) + 1
    xs = -D / 2 + (np.arange(n) + 0.5) * D / n
    X, Y = np.meshgrid(xs, HC + xs, indexing="ij")
    m = X ** 2 + (Y - HC) ** 2 <= (D / 2) ** 2
    x, y = X[m], Y[m]
    P = np.stack([x, y, (x * x + y * y) / (4 * F)], -1)
    nrm = np.stack([-x / (2 * F), -y / (2 * F), np.ones_like(x)], -1)
    jac = np.linalg.norm(nrm, axis=-1)
    return P, nrm / jac[:, None], jac * (D / n) ** 2


def horn_pose(dz=0.0, dx=0.0, elev=None, yaw=0.0, fp=None):
    """The paper's nominal pose (mouth at d_in - z0 from the dish centre, axis through the focus and the dish centre),
    then turned to elevation elev (deg above horizontal) and yaw (deg) about the pivot BACK behind the mouth, then
    moved by (dx, dz). Returns the mouth centre, the axis and the nominal elevation."""
    C = np.array([0.0, HC, HC * HC / (4 * F)])
    u0 = C - np.array([0.0, 0.0, F]); u0 /= np.linalg.norm(u0)
    e0 = math.degrees(math.atan2(u0[1], -u0[2]))
    e, y = math.radians(e0 if elev is None else elev), math.radians(yaw)
    ax = np.array([math.cos(e) * math.sin(y), math.sin(e), -math.cos(e) * math.cos(y)])
    pivot = C - (D_IN - Z0 + BACK) * u0
    return pivot + BACK * ax + np.array([dx, 0.0, dz]), ax, e0


def tx_midplane(freq, pol="y", grid=None, **pose):
    fp = feed(freq)
    lam = em.cfg.lam
    mouth, ax, e0 = horn_pose(fp=fp, **pose)
    inc, Pf = po_dual.horn_aperture_source(fp, mouth, ax, pol)
    P, n, dA = dish_mesh(lam / 4)
    _, Hi = inc(P)
    J = 2 * np.cross(n, Hi)
    zc = HC * HC / (4 * F)
    if grid is None:
        g = np.linspace(-0.7, 0.7, 71)
        GX, GY = np.meshgrid(g, HC + g, indexing="ij")
        grid = np.stack([GX.ravel(), GY.ravel(), np.full(GX.size, zc + L / 2)], -1)
    E, H = po_dual.radiate(P, J * dA[:, None], grid)
    return E, H, Pf, grid, (P, J * dA[:, None]), e0


def s21(E1, H1, Pf, grid, ref=None):
    """Coupling to the mirror-image Rx through the mid plane z = const (mirror: E -> (Ex, Ey, -Ez), H -> (-Hx, -Hy, Hz)).
    ref = the nominal Tx (E, H) whose mirror image is the Rx; default the same field (Tx and Rx both nominal)."""
    Er, Hr = (E1, H1) if ref is None else ref
    E2 = Er * np.array([1, 1, -1]); H2 = Hr * np.array([-1, -1, 1])
    gx = np.unique(grid[:, 0]); dA = (gx[1] - gx[0]) ** 2
    integ = np.sum((np.cross(E1, H2) - np.cross(E2, H1))[:, 2]) * dA
    return abs(integ) / (4 * Pf)


def link_db(freq, pol="y", **pose):
    key = (freq, pol)
    if key not in _NOM:
        _NOM[key] = tx_midplane(freq, pol)[:4]
    E, H, Pf, grid = tx_midplane(freq, pol, **pose)[:4] if pose else _NOM[key]
    return 20 * math.log10(s21(E, H, Pf, grid, ref=_NOM[key][:2]))


def axis_profile(freq, pol="y"):
    """|E|^2 along the beam axis (x = 0, y = HC) from dish 1, and the 1/e^2 beam radius along z."""
    fp = feed(freq)
    lam = em.cfg.lam
    mouth, ax, _ = horn_pose(fp=fp)
    inc, Pf = po_dual.horn_aperture_source(fp, mouth, ax, pol)
    P, n, dA = dish_mesh(lam / 4)
    _, Hi = inc(P)
    JdA = 2 * np.cross(n, Hi) * dA[:, None]
    zc = HC * HC / (4 * F)
    zs = np.linspace(0.3, L, 48)
    xs = np.linspace(-0.6, 0.6, 121)
    rows = []
    for z in zs:
        pts = np.stack([xs, np.full_like(xs, HC), np.full_like(xs, zc + z)], -1)
        pts = np.concatenate([pts, np.stack([np.zeros_like(xs), HC + xs, np.full_like(xs, zc + z)], -1)])
        E, _ = po_dual.radiate(P, JdA, pts)
        I = np.sum(np.abs(E) ** 2, -1) / (2 * po_dual.ETA * Pf)
        Ix, Iy = I[:len(xs)], I[len(xs):]
        w = []
        for Ic in (Ix, Iy):
            i0 = int(np.argmax(Ic)); thr = Ic[i0] * math.exp(-2)
            r = [abs(xs[j] - xs[i0]) for j in range(1, len(xs)) if (Ic[j - 1] - thr) * (Ic[j] - thr) <= 0]
            w.append(float(np.mean(sorted(r)[:2])) if len(r) >= 2 else float("nan"))
        rows.append(dict(z=float(z), axis_W_m2=float(Ix[len(xs) // 2]), w_x=w[0], w_y=w[1]))
    # horn segment: beam radius on planes normal to the horn axis between the mouth and the dish
    hs = []
    xf = np.cross([0.0, 1.0, 0.0], ax); xf /= np.linalg.norm(xf); yf = np.cross(ax, xf)
    for s in np.linspace(0.02, 0.8, 27):
        pts = mouth + s * ax + xs[:, None] * yf
        E, _ = inc(pts)
        I = np.sum(np.abs(E) ** 2, -1)
        i0 = int(np.argmax(I)); thr = I[i0] * math.exp(-2)
        r = [abs(xs[j] - xs[i0]) for j in range(1, len(xs)) if (I[j - 1] - thr) * (I[j] - thr) <= 0]
        hs.append(dict(s=float(s), w=float(np.mean(sorted(r)[:2])) if len(r) >= 2 else float("nan")))
    return dict(dish=rows, horn=hs, mouth_to_dish_centre_m=D_IN - Z0, horn_pickup=horn_pickup(P, JdA, Pf, pol))


def horn_pickup(P, JdA, Pf, pol="y"):
    """What the paper measured for the single-reflector focus: the power a receiving copy of the horn picks up,
    facing the dish, moved along the beam. Received fraction = |<G, E>|^2 / (2 eta <G, G> P_feed) with G the horn's
    own Gaussian mode as it arrives at the mouth plane (Table 2: waist 49.02 mm, 87.19 mm inside the mouth, i.e.
    w = 57.1 mm and a wave converging onto the waist), centred on the beam's intensity centroid in each plane."""
    lam = em.cfg.lam
    k = 2 * math.pi / lam
    w0 = 0.04902
    zc = math.pi * w0 ** 2 / lam
    w = w0 * math.sqrt(1 + (Z0 / zc) ** 2)
    Rc = Z0 * (1 + (zc / Z0) ** 2)
    zc0 = HC * HC / (4 * F)
    g = np.linspace(-0.3, 0.3, 61)
    GX, GY = np.meshgrid(g, g, indexing="ij")
    ci = 0 if pol == "x" else 1
    out = []
    for z in np.arange(0.8, L + 1e-9, 0.1):
        pts = np.stack([GX.ravel(), HC + GY.ravel(), np.full(GX.size, zc0 + z)], -1)
        E, _ = po_dual.radiate(P, JdA, pts)
        I = np.sum(np.abs(E) ** 2, -1)
        cx, cy = np.sum(I * GX.ravel()) / I.sum(), np.sum(I * GY.ravel()) / I.sum()
        r2 = (GX.ravel() - cx) ** 2 + (GY.ravel() - cy) ** 2
        G = np.exp(-r2 / w ** 2 + 1j * k * r2 / (2 * Rc))
        dA = (g[1] - g[0]) ** 2
        frac = abs(np.sum(np.conj(G) * E[:, ci]) * dA) ** 2 / (2 * po_dual.ETA * np.sum(np.abs(G) ** 2) * dA * Pf)
        out.append(dict(z=round(float(z), 3), frac=float(frac)))
    return out


def gamma2(digit, key, f_ghz):
    d = np.asarray(digit["fig2d_return_loss_dB"][key])
    return 10 ** (np.interp(f_ghz, d[:, 0], d[:, 1]) / 10)


def _job(args):
    kind, x, pol = args
    if kind == "freq":
        return kind, x, pol, link_db(x * 1e9, pol)
    kw = {"dz": dict(dz=x / 100), "dx": dict(dx=x / 100), "elev": dict(elev=x), "yaw": dict(yaw=x)}[kind]
    return kind, x, pol, link_db(5.8e9, pol, **kw)


def run():
    from concurrent.futures import ProcessPoolExecutor
    jobs = [("freq", f, p) for f in np.round(np.arange(4.6, 7.11, 0.1), 2) for p in ("y", "x")]
    jobs += [("dz", z, p) for z in range(-12, 13, 2) for p in ("y", "x")]
    jobs += [("dx", z, p) for z in np.arange(-8, 8.1, 1.0) for p in ("y", "x")]
    jobs += [("elev", a, p) for a in range(30, 66, 2) for p in ("y", "x")]
    jobs += [("yaw", a, p) for a in range(0, 43, 3) for p in ("y", "x")]
    res = {}
    with ProcessPoolExecutor(max_workers=3) as ex:          # each solve is already multithreaded (numba)
        for kind, x, pol, v in ex.map(_job, jobs):
            res.setdefault(kind, {}).setdefault(pol, []).append([float(x), round(v, 3)])
            print(kind, pol, x, round(v, 3), flush=True)
    for k in res:
        for p in res[k]:
            res[k][p].sort()
    res["axis"] = axis_profile(5.8e9)
    fp = feed(5.8e9)
    res["horn"] = dict(pc_m=fp.pc, S=fp.S, elev_nominal_deg=horn_pose(fp=fp)[2], dish_centre_height_m=HC,
                       mouth_to_dish_centre_m=D_IN - Z0, pivot_behind_mouth_m=BACK)
    json.dump(res, open(os.path.join(OUT, "pereira_link.json"), "w"), indent=1)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    what = sys.argv[1] if len(sys.argv) > 1 else "run"
    if what == "run":
        run()
    if what == "axis":                                   # only the beam-axis profile and the horn pickup
        path = os.path.join(OUT, "pereira_link.json")
        res = json.load(open(path)); res["axis"] = axis_profile(5.8e9); json.dump(res, open(path, "w"), indent=1)
    if what in ("run", "axis", "plots"):
        from reflector_design.validation.pereira_plots import main as plots
        plots()
