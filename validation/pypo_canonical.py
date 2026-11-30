"""Tier A PyPO benchmarks: canonical cases with a closed-form answer, solved by both PO codes (validation/PYPO_BENCHMARKS_2.md).

Each case is a three-way check: an analytic reference, our PO (po_dual.radiate, the numba kernel the design checks use)
and PyPO 1.2.1 (Moerman et al., JOSS 2023), each with its own sampling grid. No horn model is involved, so nothing is
shared between the two codes except the problem statement.

  A1  uniform circular aperture (radius 30 lambda), on-axis field from 0.04 to 3 a^2/lambda.
      Source: the magnetic-current equivalent of the aperture field, M = -2 n x E, J = 0 (Balanis 3rd ed. Eqs. 12-3,
      12-4 with image theory over a conducting plane; PyPO's "PMC" current mode). For x-polarised E0 the on-axis field
      integrates in closed form. The ring at radius r gives dE_x = E0 z (jk + 1/R) e^{-jkR} / R^2 r dr, and with
      r dr = R dR the integrand is -d/dR (e^{-jkR} / R), so
          E_x(z) = E0 [e^{-jkz} - (z / R_a) e^{-jk R_a}],   R_a = sqrt(z^2 + a^2)                          (exact)
      (the Rayleigh-Sommerfeld result of Osterberg & Smith, JOSA 51, 1050, 1961). Fresnel limit (Milligan 2nd ed.
      Eq. 2-21, as tests/test_unified_scoring.py): |E|^2 = 4 E0^2 sin^2(k a^2 / 4z).
  A2  Gaussian beam (W0 = 3 lambda, waist at the focus) reflected by a 90-deg offset paraboloid (f = 1 m, so the
      focus-to-mirror distance and the mirror's focal length are both F = 2 m). Gaussian beam optics (Milligan Sec. 7-5:
      W(z) = W0 sqrt(1 + (z/b)^2), b = k W0^2 / 2; thin-lens q-parameter transform of Kogelnik & Li, Appl. Opt. 5, 1550,
      1966): input waist at d_in = F gives the output waist at d_out = F with W0' = lambda F / (pi W0).
      PyPO makes its source with its own createGaussian; ours is Milligan Eq. 7-31 at z = 0 with M = -2 n x E.
  A3  uniform aperture with a converging spherical phase, focused at F with Fresnel numbers N = a^2 / (lambda F) of
      0.5, 1 and 3 (Phase 3 runs at N ~ 0.3). The on-axis maximum lies short of F (focal shift, Li & Wolf, Opt. Commun.
      39, 211, 1981). References: the Fresnel closed form |E|^2 = (k a^2 / 2z)^2 E0^2 sinc^2(u / 4) with
      u = k a^2 (1/z - 1/F) (the A1 integral with the focusing phase), and the exact on-axis integral of A1 with the
      focusing phase, by 1-D quadrature (no closed form).
  A4  truncated Gaussian aperture distributions: taper and spillover efficiency against Milligan Eq. 4-87 and
      Table 4-29, by PyPO's calcTaper / calcSpillover and by our geometries.common.aperture_efficiency.

    python -m validation.pypo_canonical [A1 A2 A3 A4]       -> validation/pypo_canonical.json
"""
import json, math, os, sys, time
import numpy as np

from reflector_design.beamdesign import po_dual
from reflector_design.beamdesign.geometries import common
from reflector_design.beamdesign.pypo_link import pypo, System, MM
from reflector_design.beamdesign import em

FREQ = 5.8e9
THREADS = os.cpu_count() or 4
OUT = os.path.join("validation", "pypo_canonical.json")


def setup():
    em.set_frequency(FREQ)
    m = pypo()
    if "System" not in m:
        raise SystemExit("PyPO not available: " + m.get("error", "?"))
    return m


# ----------------------------------------------------------------------------- shared helpers
def polar_disc(a, step, z=0.0):
    """Midpoint polar grid of a disc of radius a (m) in the plane z: points (N,3), area elements (N,)."""
    nr = max(4, int(math.ceil(a / step)))
    dr = a / nr
    P, dA = [], []
    for i in range(nr):
        r = (i + 0.5) * dr
        nph = max(8, int(math.ceil(2 * math.pi * r / step)))
        ph = (np.arange(nph) + 0.5) * 2 * math.pi / nph
        P.append(np.stack([r * np.cos(ph), r * np.sin(ph), np.full(nph, z)], -1))
        dA.append(np.full(nph, r * dr * 2 * math.pi / nph))
    return np.concatenate(P), np.concatenate(dA)


def axis_points(z):
    return np.stack([np.zeros_like(z), np.zeros_like(z), z], -1)


def pypo_axis(sysm, name, z):
    """A PyPO target of points on the z axis (m): an xy grid of 2 x N nodes with zero x extent along y (PyPO's xy and
    uv grids are node-based: lims are the first and last nodes; a 1 x N grid gives NaN), rotated +90 deg about x (y -> z).
    Returns the N distinct points; pypo_E takes the first N of the 2N (both columns coincide)."""
    zmm = np.asarray(z) * MM
    sysm.addPlane(dict(name=name, gmode="xy", lims_x=np.zeros(2), lims_y=np.array([zmm[0], zmm[-1]]), gridsize=np.array([2, len(zmm)])))
    sysm.rotateGrids(name, np.array([90.0, 0.0, 0.0]), pivot=np.zeros(3))
    g = sysm.generateGrids(name)
    pts = np.stack([g.x, g.y, g.z], -1).reshape(-1, 3)[:len(zmm)] / MM
    assert np.allclose(pts[:, :2], 0.0, atol=1e-9) and np.allclose(pts[:, 2], z, rtol=1e-9), "axis grid misplaced"
    return pts


def uv_radial(a, step, edge=None):
    """PyPO uv grids are node-based in u (nodes u_i = i du from 0 to lims_u[1], InterfaceReflector.cpp Plane_uv) with
    area u du dv at every node. Its PO kernel (CPU/Propagation.h) gives the first and last u nodes half weight (the
    trapezoid rule), so for runPO lims_u = [0, R] is a disc of radius R. Its Python side (generateGrids areas, and
    Efficiencies.calcSpillover / calcTaper) uses the full weights, i.e. a disc of radius R + du/2 (5 nodes on R = 100
    sum to 1.25 pi R^2). For those Python-side sums this returns (lims_u[1], nu, R) so that the summed disc has radius
    a exactly (du = a / (nu - 1/2)) and, if edge is given, a cell boundary falls at radius edge too (edge = (j + 1/2) du)."""
    if edge is None:
        nu = int(math.ceil(a / step)) + 1
        du = a / (nu - 0.5)
    else:
        j = int(math.ceil(edge / step))
        du = edge / (j + 0.5)
        nu = int(round(a / du + 0.5))
        a = (nu - 0.5) * du
    return a - du / 2, nu, a


def pypo_E(sysm, src, target):
    sysm.runPO(dict(t_name=target, s_current=src, mode="EH", name_EH="EH_" + target, device="CPU", nThreads=THREADS))
    eh = sysm.fields["EH_" + target]
    g = sysm.generateGrids(target)
    pts = np.stack([g.x, g.y, g.z], -1).reshape(-1, 3) / MM
    E = np.stack([eh.Ex, eh.Ey, eh.Ez], -1).reshape(-1, 3)
    if target.startswith("axis"):
        n = len(pts) // 2
        return E[:n], pts[:n]
    return E, pts


def pypo_disc_source(m, sysm, name, a, step, efield, shrunk=False):
    """PyPO uv disc (radius a, m) in the xy plane carrying E = efield(x, y) (N,3 complex), H = 0, PMC currents
    (M = -2 n x E, J = 0). Returns the grid's area (m^2)."""
    lam_mm = em.cfg.lam * MM
    if shrunk:                                         # lims_u = a - du/2: right for Python-side sums, du/2 short in runPO
        u1, nu, _ = uv_radial(a, step)
    else:                                              # PyPO's own convention: runPO integrates exactly radius a
        nu = int(math.ceil(a / step)) + 1
        u1 = a
    nv = int(math.ceil(2 * math.pi * a / step)) + 4
    sysm.addPlane(dict(name=name, gmode="uv", lims_u=np.array([0.0, u1 * MM]), lims_v=np.array([0.0, 360.0]), gridsize=np.array([nu, nv])))
    g = sysm.generateGrids(name)
    x, y = g.x / MM, g.y / MM
    E = efield(x, y)
    Z = np.zeros_like(E[..., 0])
    fl = m["PTypes"].fields(E[..., 0], E[..., 1], E[..., 2], Z, Z, Z)
    k_mm = 2 * math.pi / lam_mm
    fl.setMeta(name, k_mm)
    cur = m["BBeam"].calcCurrents(fl, sysm.system[name], "PMC")
    cur.setMeta(name, k_mm)
    sysm.fields["src_" + name], sysm.currents["src_" + name] = fl, cur
    return float(np.sum(g.area)) / 1e6, cur


def ours_disc(a, step, efield, obs):
    """Our PO: the same disc on our own polar grid, M = -2 z x E, J = 0, radiated by po_dual.radiate."""
    P, dA = polar_disc(a, step)
    E = efield(P[:, 0], P[:, 1])
    M = -2 * np.cross(np.array([0.0, 0.0, 1.0]), E)
    Eo, _ = po_dual.radiate(P, np.zeros_like(M), obs, MdA=M * dA[:, None])
    return Eo, float(dA.sum())


def stats(got, ref, floor=0.05):
    """Density ratio statistics where the reference is above floor x its peak (avoids the nulls)."""
    g, r = np.abs(got) ** 2, np.abs(ref) ** 2
    m = r >= floor * r.max()
    q = g[m] / r[m]
    return dict(max_abs_dev_pct=round(100 * float(np.max(np.abs(q - 1))), 3), rms_dev_pct=round(100 * float(np.sqrt(np.mean((q - 1) ** 2))), 3),
                rms_of_peak_pct=round(100 * float(np.sqrt(np.mean((g - r) ** 2)) / r.max()), 3))


def extrema(z, s):
    """Interior local maxima and minima of a sampled curve, refined by a parabola through the 3 samples."""
    out = dict(max=[], min=[])
    for i in range(1, len(s) - 1):
        for kind, ok in (("max", s[i] > s[i - 1] and s[i] >= s[i + 1]), ("min", s[i] < s[i - 1] and s[i] <= s[i + 1])):
            if ok:
                y0, y1, y2 = s[i - 1], s[i], s[i + 1]
                den = y0 - 2 * y1 + y2
                t = 0.5 * (y0 - y2) / den if den else 0.0
                out[kind].append(float(z[i] + t * (z[i + 1] - z[i - 1]) / 2))
    return out


# ----------------------------------------------------------------------------- A1
def case_A1(m, step_div=8):
    lam, k = em.cfg.lam, em.cfg.k
    a = 30 * lam
    zr = a * a / lam                                   # last axial maximum (Fresnel: k a^2 / 4z = pi / 2)
    z = np.linspace(0.04 * zr, 3.0 * zr, 600)
    step = lam / step_div
    efield = lambda x, y: np.stack([np.ones_like(x), np.zeros_like(x), np.zeros_like(x)], -1).astype(complex)
    Ra = np.sqrt(z * z + a * a)
    exact = np.exp(-1j * k * z) - z / Ra * np.exp(-1j * k * Ra)
    fresnel = 2 * np.abs(np.sin(k * a * a / (4 * z)))
    t0 = time.time()
    sysm = System(verbose=False)
    area_py, _ = pypo_disc_source(m, sysm, "ap", a, step, efield)
    pts = pypo_axis(sysm, "axis", z)
    Epy, pts = pypo_E(sysm, "src_ap", "axis")
    o = np.argsort(pts[:, 2]); Epy = Epy[o]
    t_py = time.time() - t0
    sysm2 = System(verbose=False)                      # disc shrunk by du/2: shows runPO's trapezoid edge weights
    area_nv, _ = pypo_disc_source(m, sysm2, "ap", a, step, efield, shrunk=True)
    pypo_axis(sysm2, "axis", z)
    Env, p2 = pypo_E(sysm2, "src_ap", "axis")
    Env = Env[np.argsort(p2[:, 2])]
    t0 = time.time()
    Ebd, area_bd = ours_disc(a, step, efield, axis_points(z))
    t_bd = time.time() - t0
    s_ex, s_py, s_bd = np.abs(exact) ** 2, np.sum(np.abs(Epy) ** 2, 1), np.sum(np.abs(Ebd) ** 2, 1)
    ex_ext, py_ext, bd_ext = extrema(z, s_ex), extrema(z, s_py), extrema(z, s_bd)

    def pos_err(a_list, b_list):
        n = min(len(a_list), len(b_list))
        return round(100 * max(abs(p - q) / q for p, q in zip(a_list[:n], b_list[:n])), 4) if n else None
    far = z > 0.5 * zr                                 # Fresnel is only good where (a/z)^2 is small
    return dict(
        case="A1 uniform circular aperture, on axis", a_lambda=30, step=f"lambda/{step_div}", z_m=[round(float(z[0]), 2), round(float(z[-1]), 2)],
        last_max_fresnel_m=round(zr, 3), python_area_ratio_pypo=round(area_py / (math.pi * a * a), 6), area_ratio_ours=round(area_bd / (math.pi * a * a), 6),
        pypo_vs_exact=stats(Epy[:, 0], exact), ours_vs_exact=stats(Ebd[:, 0], exact), pypo_vs_ours=stats(Epy[:, 0], Ebd[:, 0]),
        pypo_shrunk_disc=dict(python_area_ratio=round(area_nv / (math.pi * a * a), 6), vs_exact=stats(Env[:, 0], exact)),
        fresnel_vs_exact_far=stats(fresnel[far], exact[far]),
        cross_components_rel=dict(pypo=float(np.max(np.abs(Epy[:, 1:])) / np.max(np.abs(Epy[:, 0]))), ours=float(np.max(np.abs(Ebd[:, 1:])) / np.max(np.abs(Ebd[:, 0])))),
        n_max=len(ex_ext["max"]), n_min=len(ex_ext["min"]),
        last_max_exact_m=round(max(ex_ext["max"]), 3),
        extrema_position_err_pct=dict(pypo_max=pos_err(py_ext["max"], ex_ext["max"]), pypo_min=pos_err(py_ext["min"], ex_ext["min"]),
                                      ours_max=pos_err(bd_ext["max"], ex_ext["max"]), ours_min=pos_err(bd_ext["min"], ex_ext["min"])),
        secs=dict(pypo=round(t_py, 1), ours=round(t_bd, 1)))


# ----------------------------------------------------------------------------- A3
def focused_exact(z, a, F, n=200000):
    """Exact on-axis E_x of the M-only uniform aperture with focusing phase e^{+jk(sqrt(r^2+F^2) - F)} (A1's ring
    integral, midpoint rule in r; the integrand is smooth, n chosen so that 2 n points resolve every Fresnel zone)."""
    k = em.cfg.k
    r = (np.arange(n) + 0.5) * a / n
    dr = a / n
    ph = np.exp(1j * k * (np.sqrt(r * r + F * F) - F))
    out = np.empty(len(z), complex)
    for i, zz in enumerate(z):
        R = np.sqrt(r * r + zz * zz)
        out[i] = zz * np.sum((1j * k + 1 / R) * np.exp(-1j * k * R) / (R * R) * ph * r) * dr
    return out


def case_A3(m, N, step_div=8):
    lam, k = em.cfg.lam, em.cfg.k
    a = 30 * lam
    F = a * a / (lam * N)
    z = np.linspace(0.15 * F, 1.6 * F, 400)
    step = lam / step_div
    efield = lambda x, y: np.stack([np.exp(1j * k * (np.sqrt(x * x + y * y + F * F) - F)), np.zeros_like(x), np.zeros_like(x)], -1)
    u = k * a * a * (1 / z - 1 / F)
    fres = (k * a * a / (2 * z)) * np.abs(np.sinc(u / (4 * math.pi)))          # np.sinc(x) = sin(pi x)/(pi x)
    exact = focused_exact(z, a, F)
    t0 = time.time()
    sysm = System(verbose=False)
    pypo_disc_source(m, sysm, "ap", a, step, efield)
    pypo_axis(sysm, "axis", z)
    Epy, pts = pypo_E(sysm, "src_ap", "axis")
    Epy = Epy[np.argsort(pts[:, 2])]
    t_py = time.time() - t0
    Ebd, _ = ours_disc(a, step, efield, axis_points(z))
    s = dict(exact=np.abs(exact) ** 2, fresnel=fres ** 2, pypo=np.abs(Epy[:, 0]) ** 2, ours=np.abs(Ebd[:, 0]) ** 2)

    def peak(v):
        i = int(np.argmax(v))
        y0, y1, y2 = v[i - 1], v[i], v[i + 1]
        t = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
        return float(z[i] + t * (z[1] - z[0])), float(y1 - 0.25 * (y0 - y2) * t)
    pk = {kk: peak(v) for kk, v in s.items()}
    return dict(case="A3 focused uniform aperture, on axis", N=N, F_m=round(F, 3), a_lambda=30,
                peak_z_over_F={kk: round(v[0] / F, 5) for kk, v in pk.items()},
                peak_density_rel_exact={kk: round(v[1] / pk["exact"][1], 5) for kk, v in pk.items()},
                pypo_vs_exact=stats(Epy[:, 0], exact), ours_vs_exact=stats(Ebd[:, 0], exact), pypo_vs_ours=stats(Epy[:, 0], Ebd[:, 0]),
                fresnel_vs_exact=stats(fres, exact), secs_pypo=round(t_py, 1))


# ----------------------------------------------------------------------------- A2
def paraboloid_grid(f, H, D, step):
    """Offset paraboloid z = (x^2 + y^2) / 4f inside the circle |(x - H, y)| <= D/2 (as po_dual._main_currents)."""
    n = int(D / step) + 1
    xs = H - D / 2 + (np.arange(n) + 0.5) * D / n
    ys = -D / 2 + (np.arange(n) + 0.5) * D / n
    Xg, Yg = np.meshgrid(xs, ys, indexing="ij")
    msk = (Xg - H) ** 2 + Yg ** 2 <= (D / 2) ** 2
    x, y = Xg[msk], Yg[msk]
    P = np.stack([x, y, (x * x + y * y) / (4 * f)], -1)
    nrm = np.stack([-x / (2 * f), -y / (2 * f), np.ones_like(x)], -1)
    jac = np.linalg.norm(nrm, axis=-1)
    return P, nrm / jac[:, None], jac * (D / n) ** 2


def fit_w(x, s):
    """1/e field radius and centre of a Gaussian cut s(x) = |E|^2 by a weighted quadratic fit of ln s within 1/e^2."""
    msk = s >= math.exp(-2) * s.max()
    c = np.polyfit(x[msk], np.log(s[msk]), 2, w=np.sqrt(s[msk]))
    return math.sqrt(-2 / c[0]), -c[1] / (2 * c[0])


def fit_waist(d, w, lam):
    """W(d)^2 = W0^2 (1 + ((d - d0) / b)^2), b = pi W0^2 / lambda (Milligan Sec. 7-5): least squares for (W0, d0)."""
    from scipy.optimize import least_squares
    def res(p):
        b = math.pi * p[0] ** 2 / lam
        return p[0] * np.sqrt(1 + ((d - p[1]) / b) ** 2) - w
    r = least_squares(res, [w.min(), d[np.argmin(w)]])
    return float(r.x[0]), float(r.x[1]), float(np.sqrt(np.mean(r.fun ** 2)))


def case_A2(m, theta0_deg=90.0, w0_lam=3.0, F=2.0, sub_div=10, main_div=5):
    """Gaussian beam, waist at the focus, aimed at the paraboloid point seen at theta0 from the axis; the mirror's
    focal length for the beam is the focus-to-point distance F (= f / cos^2(theta0/2)), so f = F cos^2(theta0/2).
    theta0 = 0 is the on-axis (vertex) case, where the thin-lens result holds to O((W/F)^2); PO ignores the
    source's blockage of the reflected beam in both codes."""
    lam = em.cfg.lam
    w0 = w0_lam * lam
    t0r = math.radians(theta0_deg)
    f = F * math.cos(t0r / 2) ** 2
    H = 2 * f * math.tan(t0r / 2)
    zm = H * H / (4 * f)
    foc = np.array([0.0, 0.0, f])
    dhat = (np.array([H, 0.0, zm]) - foc) / F
    beta = math.degrees(math.atan2(dhat[0], dhat[2]))
    e1 = np.array([math.cos(math.radians(beta)), 0.0, -math.sin(math.radians(beta))])   # x rotated by beta about y
    zc = math.pi * w0 * w0 / lam
    w_m = w0 * math.sqrt(1 + (F / zc) ** 2)
    D = 6 * w_m / max(math.cos(t0r / 2), 0.5)          # projected aperture: footprint stretched by the incidence
    w0_out = lam * F / (math.pi * w0)                  # Kogelnik & Li thin lens, d_in = F -> d_out = F
    b_out = math.pi * w0_out ** 2 / lam
    d = np.array([0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0])
    half = 2.2 * w0_out * np.sqrt(1 + ((d - F) / b_out) ** 2)
    nobs = 61
    R_src = 2.5 * w0
    # ---- PyPO: its own Gaussian on a plane, rotated so the beam runs from the focus towards the mirror point
    t0 = time.time()
    sysm = System(verbose=False)
    lam_mm = lam * MM
    ns = int(2 * R_src / (lam / sub_div)) | 1
    sysm.addPlane(dict(name="waist", gmode="xy", lims_x=np.array([-R_src, R_src]) * MM, lims_y=np.array([-R_src, R_src]) * MM, gridsize=np.array([ns, ns])))
    sysm.createGaussian(dict(name="G", lam=lam_mm, w0x=w0 * MM, w0y=w0 * MM, n=1, E0=1, dxyz=0, pol=np.array([0, 1, 0])), "waist")
    sysm.rotateGrids("waist", np.array([0.0, beta, 0.0]), pivot=np.zeros(3))
    sysm.translateGrids("waist", foc * MM)
    gw = sysm.generateGrids("waist")
    assert np.allclose(np.stack([gw.nx, gw.ny, gw.nz], -1).reshape(-1, 3), dhat, atol=1e-9), "waist plane normal is not the beam axis"
    stepm = lam * MM / main_div
    sysm.addParabola(dict(name="mirror", pmode="focus", gmode="uv", vertex=np.zeros(3), focus_1=foc * MM,
                          lims_u=np.array([0.0, D / 2 * MM]), lims_v=np.array([0.0, 360.0]), gcenter=np.array([H * MM, 0.0]),
                          gridsize=np.array([int(D / 2 * MM / stepm) + 2, int(math.pi * D * MM / stepm) + 4])))
    sysm.runPO(dict(t_name="mirror", s_current="G", mode="JM", name_JM="JM_mirror", device="CPU", nThreads=THREADS))
    w_py, w_bd, rms_cut = [], [], []
    obs_all = []
    for i, dd in enumerate(d):
        nm = "obs%d" % i
        xs = np.linspace(-half[i], half[i], nobs)
        sysm.addPlane(dict(name=nm, gmode="xy", lims_x=np.array([xs[0], xs[-1]]) * MM, lims_y=np.array([xs[0], xs[-1]]) * MM, gridsize=np.array([nobs, nobs])))
        sysm.translateGrids(nm, np.array([H, 0.0, zm + dd]) * MM)
        sysm.runPO(dict(t_name=nm, s_current="JM_mirror", mode="EH", name_EH="EH_" + nm, device="CPU", nThreads=THREADS))
        eh = sysm.fields["EH_" + nm]
        g = sysm.generateGrids(nm)
        pts = np.stack([g.x, g.y, g.z], -1).reshape(-1, 3) / MM
        S = (np.abs(eh.Ex) ** 2 + np.abs(eh.Ey) ** 2 + np.abs(eh.Ez) ** 2).reshape(-1)
        obs_all.append((pts, S))
    t_py = time.time() - t0
    # ---- ours: Milligan Eq. 7-31 at z = 0 (waist: planar phase, E0 exp(-rho^2/W0^2)), M = -2 n x E, n = dhat
    t0 = time.time()
    us = -R_src + (np.arange(ns) + 0.5) * 2 * R_src / ns
    U, V = np.meshgrid(us, us, indexing="ij")
    U, V = U.ravel(), V.ravel()
    Ps = foc + U[:, None] * e1 + V[:, None] * np.array([0.0, 1.0, 0.0])
    Es = np.stack([np.zeros_like(U), np.exp(-(U * U + V * V) / (w0 * w0)), np.zeros_like(U)], -1).astype(complex)
    Ms = -2 * np.cross(dhat, Es)
    dAs = np.full(len(U), (2 * R_src / ns) ** 2)
    Pm, nm_, dAm = paraboloid_grid(f, H, D, lam / main_div)
    _, Hm = po_dual.radiate(Ps, np.zeros_like(Ms), Pm, MdA=Ms * dAs[:, None], want_e=False)
    Jm = 2 * np.cross(nm_, Hm)
    S_bd_all = []
    for pts, _ in obs_all:
        Eo, _ = po_dual.radiate(Pm, Jm * dAm[:, None], pts)
        S_bd_all.append(np.sum(np.abs(Eo) ** 2, 1))
    t_bd = time.time() - t0
    for i, ((pts, Spy), Sbd) in enumerate(zip(obs_all, S_bd_all)):
        G = pts.reshape(nobs, nobs, 3)
        x = G[:, 0, 0] - H
        y = G[0, :, 1]
        c = nobs // 2
        Sp, Sb = Spy.reshape(nobs, nobs), Sbd.reshape(nobs, nobs)
        wpx, _ = fit_w(x, Sp[:, c]); wpy, _ = fit_w(y, Sp[c, :])
        wbx, _ = fit_w(x, Sb[:, c]); wby, _ = fit_w(y, Sb[c, :])
        w_py.append((wpx, wpy)); w_bd.append((wbx, wby))
        core = Sp >= 0.1 * Sp.max()
        rms_cut.append(round(100 * float(np.sqrt(np.mean((Sp[core] / Sp.max() * Sb.max() / Sb[core] - 1) ** 2))), 3))
    w_py, w_bd = np.array(w_py), np.array(w_bd)
    fits = {}
    for nm, w in (("pypo_x", w_py[:, 0]), ("pypo_y", w_py[:, 1]), ("ours_x", w_bd[:, 0]), ("ours_y", w_bd[:, 1])):
        W0, d0, r = fit_waist(d, w, lam)
        fits[nm] = dict(W0_mm=round(W0 * 1e3, 2), W0_err_pct=round(100 * (W0 / w0_out - 1), 3), d0_m=round(d0, 4),
                        d0_err_pct_of_F=round(100 * (d0 - F) / F, 3), fit_rms_mm=round(r * 1e3, 3))
    return dict(case="A2 Gaussian beam on a paraboloid", theta0_deg=theta0_deg, W0_in_mm=round(w0 * 1e3, 2), F_m=F, f_m=round(f, 4),
                W_at_mirror_mm=round(w_m * 1e3, 1), W_over_F=round(w_m / F, 4), mirror_D_m=round(D, 3),
                expected=dict(W0_out_mm=round(w0_out * 1e3, 2), d0_m=F, b_out_m=round(b_out, 3)),
                fits=fits, w_cuts_mm=dict(d_m=d.tolist(), pypo=np.round(w_py * 1e3, 2).tolist(), ours=np.round(w_bd * 1e3, 2).tolist()),
                normalised_shape_rms_pct_pypo_vs_ours=rms_cut, secs=dict(pypo=round(t_py, 1), ours=round(t_bd, 1)))


# ----------------------------------------------------------------------------- A4
# Milligan Table 4-29 (circular Gaussian distribution e^{-rho r^2}, |r| <= 1): edge taper dB, ATL dB
TABLE_4_29 = [(4.30, 0.09), (7.18, 0.24), (9.60, 0.41), (10.67, 0.50), (11.67, 0.59), (13.42, 0.76), (14.93, 0.92),
              (16.23, 1.06), (17.32, 1.18), (17.81, 1.23), (18.75, 1.34), (21.43, 1.65), (24.42, 2.00)]


def case_A4(m, n_ours=4000):
    lam = em.cfg.lam
    a = 10 * lam
    rows = []
    for taper_db, atl_tab in TABLE_4_29:
        rho = taper_db / 8.686                         # Milligan Eq. 4-86
        atl = 2 * (1 - math.exp(-rho)) ** 2 / (rho * (1 - math.exp(-2 * rho)))   # Eq. 4-87
        spill = 1 - math.exp(-2 * rho)                 # power of e^{-2 rho r^2} inside r = 1
        w0 = a / math.sqrt(rho)                        # E = exp(-r^2 / w0^2) in metres
        # PyPO: its own Gaussian on a plane of radius 3 w0 (to well below -70 dB), aperture radius a
        sysm = System(verbose=False)
        st = lam / 8
        u1, nu, R = uv_radial(3 * w0, st, edge=a)      # a cell boundary exactly on the aperture rim
        sysm.addPlane(dict(name="pl", gmode="uv", lims_u=np.array([0.0, u1 * MM]), lims_v=np.array([0.0, 360.0]),
                           gridsize=np.array([nu, int(2 * math.pi * R / st) + 4])))
        sysm.createGaussian(dict(name="G", lam=lam * MM, w0x=w0 * MM, w0y=w0 * MM, n=1, E0=1, dxyz=0, pol=np.array([1, 0, 0])), "pl")
        from PyPO.Enums import FieldComponents, AperShapes
        ap = dict(shape=AperShapes.ELL, center=np.zeros(2), outer=np.array([a, a]) * MM, inner=np.zeros(2))
        sp_py = sysm.calcSpillover("G", FieldComponents.Ex, ap)
        tp_py = sysm.calcTaper("G", FieldComponents.Ex, ap)
        # ours: rays (r, A r dr) of the same distribution, 1 W over the untruncated plane (common.uniform-ray convention)
        A0 = math.sqrt(2 / (math.pi * w0 * w0))        # int |A|^2 2 pi r dr = 1 over the infinite plane
        dr = a / n_ours
        rays = [((i + 0.5) * dr, A0 * math.exp(-((i + 0.5) * dr / w0) ** 2) * (i + 0.5) * dr * dr) for i in range(n_ours)]
        eta_bd = common.aperture_efficiency(rays, 2 * a)
        rows.append(dict(edge_taper_dB=taper_db, ATL_dB_table=atl_tab, ATL_dB_eq=round(-10 * math.log10(atl), 4),
                         ATL_dB_pypo=round(-10 * math.log10(tp_py), 4), spill_eq=round(spill, 6), spill_pypo=round(sp_py, 6),
                         aperture_eff_eq=round(atl * spill, 6), aperture_eff_pypo=round(tp_py * sp_py, 6), aperture_eff_ours=round(eta_bd, 6)))
    dev = lambda key_a, key_b: max(abs(r[key_a] - r[key_b]) for r in rows)
    return dict(case="A4 truncated Gaussian: taper and spillover", rows=rows,
                max_dev=dict(eq_vs_table_dB=round(dev("ATL_dB_eq", "ATL_dB_table"), 4), pypo_vs_eq_ATL_dB=round(dev("ATL_dB_pypo", "ATL_dB_eq"), 4),
                             pypo_vs_eq_spill=round(dev("spill_pypo", "spill_eq"), 6), ours_vs_eq_aperture_eff=round(dev("aperture_eff_ours", "aperture_eff_eq"), 6),
                             pypo_vs_eq_aperture_eff=round(dev("aperture_eff_pypo", "aperture_eff_eq"), 6)))


def main(which=("A1", "A2", "A3", "A4"), write=True):
    m = setup()
    out = dict(pypo_version=m.get("version"), freq_hz=FREQ, threads=THREADS, cases={})
    if os.path.exists(OUT) and write:
        out["cases"] = json.load(open(OUT)).get("cases", {})
    for w in which:
        if w == "A1":
            out["cases"]["A1"] = case_A1(m)
        elif w == "A2":
            out["cases"]["A2"] = [case_A2(m, th) for th in (0.0, 45.0, 90.0)]
        elif w == "A3":
            out["cases"]["A3"] = [case_A3(m, N) for N in (0.5, 1.0, 3.0)]
        elif w == "A4":
            out["cases"]["A4"] = case_A4(m)
        print(json.dumps({w: out["cases"][w]}), flush=True)
        if write:
            json.dump(out, open(OUT, "w"), indent=1)
    return out


if __name__ == "__main__":
    main(tuple(sys.argv[1:]) or ("A1", "A2", "A3", "A4"))
