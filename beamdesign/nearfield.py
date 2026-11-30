"""Radiating near-field power density (Fresnel approximation of Milligan
Eq. 2-21) and the square-rectenna in-band metric. numpy does every sum (matrix products); em.j0_sum is the
compiled Bessel sum of the axisymmetric profile."""
import math, cmath, threading
import numpy as _np
from . import em

USE_NUMPY = True        # constant since the pure-Python fallbacks were removed; horn.py and the GUI still read it


def _ray_sum(rays, R, rhos):
    """(q, s, rho array) of the Fresnel-Bessel sum of an axisymmetric aperture: s_i = sum_j w_j e^{-jk r_j^2/2R} J0(q rho_i r_j),
    q = k / R, over rays = [(r, weight)]; None if there are no rays."""
    if not rays:
        return None
    k = em.cfg.k
    q = k / R
    r = _np.array([v[0] for v in rays], dtype=float)
    w = _np.array([v[1] for v in rays], dtype=complex) * _np.exp(-1j * k * r * r / (2 * R))
    rho = _np.asarray(rhos, dtype=float)
    return q, em.j0_sum(q * rho, r, w), rho


def field_profile(rays, R, rhos):
    """Axisymmetric aperture: complex field (sqrt(W/m^2) per sqrt(W), Fresnel kernel exp(-jk(...)^2/2R), the
    common exp(-jkR) dropped) at range R and radii rhos; |field|^2 is the density of density_profile."""
    t = _ray_sum(rays, R, rhos)
    if t is None:
        return [0j] * len(rhos)
    q, s, rho = t
    return (q * s * _np.exp(-1j * em.cfg.k * rho ** 2 / (2 * R))).tolist()


def density_profile(rays, R, rhos):
    """Axisymmetric aperture: rays = [(r, weight)] with weight = A e^{jPhi} r dr.
    Returns power density per watt (W/m^2/W) at range R and radii rhos."""
    t = _ray_sum(rays, R, rhos)
    if t is None:
        return [0.0] * len(rhos)
    q, s, _ = t
    return (_np.abs(q * s) ** 2).tolist()


def fresnel_map(xs, ys, A, h, R, X, Y):
    """2-D aperture field A[i][j] on grid xs, ys (cell h): density per W at X x Y (nested lists, [X][Y]).

    The kernel is separable, so the double sum is two matrix contractions E = ex A ey^T; the order of the two
    products is chosen by cost (a single-row cut X x [y] is several times cheaper with A ey^T first)."""
    return fresnel_grid(xs, ys, A, h, R, X, Y).tolist()


KERNEL_CACHE_SIZE = 64       # point sets whose Fresnel kernel columns fresnel_grid keeps (see _fresnel_kernel)
_KERNEL_CACHE = {}
_KERNEL_LOCK = threading.Lock()


def _fresnel_kernel(P, xs, k, R):
    """exp(-j k (P - xs)^2 / (2 R)) as a (len(P), len(xs)) array. Each column depends on one grid coordinate only, so
    the columns are cached per (k, R, points) and grid coordinate: the fields of one design are trimmed from the same
    grid and the cases reuse their points, so a search computes each column once. The exp is elementwise, so a cached
    column is the value the full computation gives."""
    with _KERNEL_LOCK:                      # the GUI scores in request threads
        return _fresnel_kernel_locked(P, xs, k, R)


def _fresnel_kernel_locked(P, xs, k, R):
    key = (k, R, P.tobytes())
    cols = _KERNEL_CACHE.get(key)
    if cols is None:
        if len(_KERNEL_CACHE) >= KERNEL_CACHE_SIZE:
            del _KERNEL_CACHE[next(iter(_KERNEL_CACHE))]
        cols = _KERNEL_CACHE[key] = {}
    xl = xs.tolist()
    miss = [x for x in xl if x not in cols]
    if miss:
        if len(cols) > 4096:                # a grid that keeps moving (no reuse): start again
            cols.clear()
            miss = list(dict.fromkeys(xl))
        xm = _np.asarray(miss, dtype=float)
        e = _np.exp(-1j * k * (P[:, None] - xm[None, :]) ** 2 / (2 * R))
        for i, x in enumerate(miss):
            cols[x] = e[:, i]
    return _np.stack([cols[x] for x in xl], axis=1)


def fresnel_grid(xs, ys, A, h, R, X, Y):
    """fresnel_map as a numpy array (the scoring path keeps arrays; the values are the same)."""
    k = em.cfg.k
    xs, ys, X, Y = (_np.asarray(v, dtype=float) for v in (xs, ys, X, Y))
    ex = _fresnel_kernel(X, xs, k, R)
    ey = _fresnel_kernel(Y, ys, k, R)
    A = _np.asarray(A, dtype=complex)
    nx, ny, NX, NY = len(xs), len(ys), len(X), len(Y)
    if NX * nx * ny + NX * ny * NY <= nx * ny * NY + NX * nx * NY:      # multiplications: (ex A) ey^T vs ex (A ey^T)
        E = (ex @ A) @ ey.T
    else:
        E = ex @ (A @ ey.T)
    E = (k / (2 * math.pi * R)) * h * h * E
    return E.real ** 2 + E.imag ** 2


def fresnel_points_c(xs, ys, A, h, R, PX, PY):
    """Complex field (common exp(-jkR) dropped) of a 2-D aperture field at arbitrary points; |.|^2 = density per W."""
    k = em.cfg.k
    c = (k / (2 * math.pi * R)) * h * h
    xs, ys, PX, PY = (_np.asarray(v, dtype=float) for v in (xs, ys, PX, PY))
    ex = _np.exp(-1j * k * (PX[:, None] - xs[None, :]) ** 2 / (2 * R))
    ey = _np.exp(-1j * k * (PY[:, None] - ys[None, :]) ** 2 / (2 * R))
    return (c * _np.einsum("pi,ip->p", ex, _np.asarray(A, dtype=complex) @ ey.T)).tolist()


def fresnel_points(xs, ys, A, h, R, PX, PY):
    """Like fresnel_map but at arbitrary points (PX[p], PY[p]) (no grid): density per W at each point.
    Used for a tilted rectenna whose projected cells do not form a grid in the beam plane."""
    return [v.real ** 2 + v.imag ** 2 for v in fresnel_points_c(xs, ys, A, h, R, PX, PY)]


# ---- ground reflection (two-ray image method, Milligan Sec. 1-18) ------------------------------------------
def reflection_coefficients(psi, eps_r, sigma):
    """Milligan Eq. 1-64: voltage reflection coefficients (rho_h, rho_v) of soil at grazing angle psi (rad), with
    eps_c = eps_r - j x, x = sigma / (omega eps0) = 17975 sigma / f(MHz). Both tend to -1 at grazing incidence."""
    x = 17975.0 * sigma / (em.cfg.freq / 1e6)
    ec = complex(eps_r, -x)
    sn, c2 = math.sin(psi), math.cos(psi) ** 2
    rt = cmath.sqrt(ec - c2)
    return (sn - rt) / (sn + rt), (ec * sn - rt) / (ec * sn + rt)


def multipath_density(direct, image, heights, R, mp, pol):
    """Density per W at points from the direct field and the raw image field (see image_points), for the
    rectenna polarisation pol. heights: each point's height above the ground (m).

    The CP beam is (h + j v)/sqrt(2); the ground reflects the h and v components with rho_h and rho_v
    (grazing angle psi = atan((hT + h)/R) to each point), so the reflected wave is (rho_h + rho_v)/2 of the same
    hand plus (rho_h - rho_v)/2 of the opposite hand (convention of Eq. 1-64: both -> -1 at grazing).
      incident: total density (|d + rho_h i|^2 + |d + rho_v i|^2) / 2
      cp:       same-hand density |d + (rho_h + rho_v)/2 i|^2
      linear_h / linear_v: |d + rho i|^2 (the 1/2 a linear element captures of the CP power is in Case.factor).
    The reflected wave's polarisation vectors are taken parallel to the direct wave's (error ~ 1 - cos of the angle
    between the rays: 0.07 % at 160 m with 3 m mounts), no element pattern or obliquity is applied to the reflected
    arrival, and the ground is flat and smooth (Milligan Sec. 1-18)."""
    out = []
    for d, i, hp in zip(direct, image, heights):
        rh, rv = reflection_coefficients(math.atan2(mp["hT"] + hp, R), mp["eps_r"], mp["sigma"])
        if pol == "cp":
            v = abs(d + 0.5 * (rh + rv) * i) ** 2
        elif pol == "linear_h":
            v = abs(d + rh * i) ** 2
        elif pol == "linear_v":
            v = abs(d + rv * i) ** 2
        else:
            v = 0.5 * (abs(d + rh * i) ** 2 + abs(d + rv * i) ** 2)
        out.append(v)
    return out


def image_points(vertical, R, mp, c_v=0.0):
    """Image geometry for points whose vertical offsets from the rectenna centre are `vertical` (m).

    The beam (field function E0, evaluated relative to the aperture centre in the untilted frame) is aimed at the
    rectenna centre, which sits at vertical coordinate c_v of that frame. With the aperture centre at height hT and
    the rectenna centre at hR above flat ground, the Fresnel algebra of a tilted, mirrored aperture gives
        E_total(v) = E0(c_v + v) + rho * E0(c_v - 2 hR - v) * exp(2jk s (hR + v)),   s = (hR - hT - c_v) / R
    (Fresnel algebra; for a point source the image - direct phase is 2 hT (hR + v) / R). The paraxial form loses
    accuracy when the reflected ray is steep (short range, high mounts), so the factor also carries a central-ray
    correction: the exact two-ray path difference and 1/r amplitude ratio replace that paraxial value. R is the
    beam-plane (slant) range; the exact geometry places the point at horizontal distance X and height hp with the
    beam tilted by theta = asin((hR - hT)/sqrt(R^2 + c_v^2)) - atan(c_v/R) (brute-force check: < 0.6 % of the peak
    density for 1-5 m apertures at 160 m with unequal mounts). Returns (image vertical coordinates in the untilted
    frame, image factors, point heights)."""
    k = em.cfg.k
    hT, hR = mp["hT"], mp["hR"]
    s = (hR - hT - c_v) / R
    coords = [c_v - 2 * hR - v for v in vertical]
    th = math.asin(max(-1.0, min(1.0, (hR - hT) / math.hypot(R, c_v)))) - math.atan2(c_v, R)
    ct, st = math.cos(th), math.sin(th)
    out, heights = [], []
    for v in vertical:
        X = R * ct - (c_v + v) * st
        hp = hT + R * st + (c_v + v) * ct
        Ld, Li = math.hypot(X, hp - hT), math.hypot(X, hp + hT)
        corr = (Ld / Li) * cmath.exp(-1j * k * ((Li - Ld) - 2 * hT * (hR + v) / R))
        out.append(cmath.exp(2j * k * s * (hR + v)) * corr)
        heights.append(hp)
    return coords, out, heights


SHAPES = ("square", "rectangle", "circle", "panels")
GUARD_FACTOR = 1.25     # min_power: no point beside the rectenna may exceed GUARD_FACTOR x s_hi
MAX_PANEL_CELLS = 60000


class Rectenna:
    """Rectenna aperture and the in-band metric.

    shape 'square' (side = width), 'rectangle' (width x height) or 'circle'
    (diameter = width). The aperture is sampled on a uniform grid of cells
    (about `ncell` across the larger dimension); a cell counts if its centre is
    inside the shape. The metric is the share of cells whose power density lies
    in [s_lo, s_hi] W/m^2, with the source power tuned (see eval_values).

    shape 'panels': flat rectangles in one plane (rectenna_panels; x chord, y span, origin = beam aim point),
    sampled on one uniform grid (default: smallest chord / 16 across the chord, <= 0.1 m along the span; `cell` sets
    both); the delivered power uses the exact panel areas, and eval_values also reports each panel's coverage.
    """

    def __init__(self, side=1.0, s_lo=25.0, s_hi=35.0, ncell=20, shape="square", height=None, target=None,
                 panels=None, cell=None):
        if shape not in SHAPES:
            raise ValueError("rectenna shape must be one of %s" % (SHAPES,))
        self.shape, self.s_lo, self.s_hi = shape, s_lo, s_hi
        self.target = target          # min_power objective: required in-band fraction (None: maximise coverage)
        self.panels = None
        if shape == "panels":
            self._init_panels(panels, cell)
            return
        w = float(side)
        h = float(height) if (shape == "rectangle" and height) else w
        self.width, self.height, self.side = w, h, w
        # about ncell^2 cells by area, at least 8 across the short side (a 1 m square: 20 x 20, unchanged)
        c = min(math.sqrt(w * h) / ncell, min(w, h) / 8) if shape == "rectangle" else max(w, h) / ncell
        c = max(c, math.sqrt(w * h / 4000.0))           # never more than ~4000 cells
        self.nx, self.ny = max(2, int(round(w / c))), max(2, int(round(h / c)))
        self.cw, self.ch = w / self.nx, h / self.ny
        self.xs = [-w / 2 + (i + 0.5) * self.cw for i in range(self.nx)]
        self.ys = [-h / 2 + (j + 0.5) * self.ch for j in range(self.ny)]
        r2 = (w / 2) ** 2
        self.mask = [[(shape != "circle") or (x * x + y * y <= r2 * (1 + 1e-12)) for y in self.ys] for x in self.xs]
        self.cells = [(x, y) for i, x in enumerate(self.xs) for j, y in enumerate(self.ys) if self.mask[i][j]]
        self.cell_r = [math.hypot(x, y) for x, y in self.cells]
        self.area = math.pi * w * w / 4 if shape == "circle" else w * h
        self.half_diag = max(self.cell_r) + 0.5 * math.hypot(self.cw, self.ch)
        self.rho_step = max(w, h) / 100.0
        self.rhos = [i * self.rho_step for i in range(int(1.06 * self.half_diag / self.rho_step) + 2)]

    shortfall_penalty = None              # Spec.coverage_shortfall_penalty_pct (None: hard target)

    @classmethod
    def from_spec(cls, spec):
        r = cls(spec.rectenna_side_m, spec.s_lo, spec.s_hi, shape=spec.rectenna_shape,
                height=spec.rectenna_height_m, target=spec.inband_target,
                panels=getattr(spec, "rectenna_panels", None), cell=getattr(spec, "rectenna_cell_m", None))
        r.shortfall_penalty = getattr(spec, "coverage_shortfall_penalty_pct", None)
        return r

    def _init_panels(self, panels, cell):
        from . import rectenna_panels as rp
        self.panels = rp.normalise(panels if panels is not None else rp.preset())
        self.panel_rects = [rp.rect(p) for p in self.panels]
        x0, x1 = min(r[0] for r in self.panel_rects), max(r[1] for r in self.panel_rects)
        y0, y1 = min(r[2] for r in self.panel_rects), max(r[3] for r in self.panel_rects)
        if cell:
            cx = cy = float(cell)
        else:                    # chord edges set the sampled area, so sample the chord finer than the slowly varying span
            cx = min(r[1] - r[0] for r in self.panel_rects) / 16
            cy = min(0.1, min(r[3] - r[2] for r in self.panel_rects) / 16)
        c = min(cx, cy)
        self.nx, self.ny = max(2, int(math.ceil((x1 - x0) / cx - 1e-9))), max(2, int(math.ceil((y1 - y0) / cy - 1e-9)))
        self.cw, self.ch = (x1 - x0) / self.nx, (y1 - y0) / self.ny
        self.xs = [x0 + (i + 0.5) * self.cw for i in range(self.nx)]
        self.ys = [y0 + (j + 0.5) * self.ch for j in range(self.ny)]

        def owner(x, y):
            for k, r in enumerate(self.panel_rects):
                if r[0] <= x < r[1] and r[2] <= y < r[3]:
                    return k
            return -1
        own = [[owner(x, y) for y in self.ys] for x in self.xs]
        self.mask = [[k >= 0 for k in col] for col in own]
        self.cells = [(x, y) for i, x in enumerate(self.xs) for j, y in enumerate(self.ys) if own[i][j] >= 0]
        self.cell_panel = [own[i][j] for i in range(self.nx) for j in range(self.ny) if own[i][j] >= 0]
        if len(self.cells) > MAX_PANEL_CELLS:
            raise ValueError("the panel rectenna needs %d cells at %.3f m; use a larger rectenna_cell_m (at most %d cells)"
                             % (len(self.cells), c, MAX_PANEL_CELLS))
        empty = [p["name"] for k, p in enumerate(self.panels) if k not in set(self.cell_panel)]
        if empty:
            raise ValueError("rectenna panel(s) %s smaller than one %.3f m cell; reduce rectenna_cell_m" % (", ".join(empty), c))
        self.panel_cells = [[n for n, k in enumerate(self.cell_panel) if k == p] for p in range(len(self.panels))]
        self._panel_idx = [_np.asarray(ix) for ix in self.panel_cells]
        self.cell_r = [math.hypot(x, y) for x, y in self.cells]
        self.width, self.height = x1 - x0, y1 - y0
        self.side = self.width
        self.bbox = (x0, x1, y0, y1)
        self.area = rp.total_area(self.panels)
        self.sampled_area = len(self.cells) * self.cw * self.ch
        self.half_diag = max(self.cell_r) + 0.5 * math.hypot(self.cw, self.ch)
        self.rho_step = max(self.width, self.height) / 400.0
        self.rhos = [i * self.rho_step for i in range(int(1.06 * self.half_diag / self.rho_step) + 2)]

    def panel_stats(self, vals, p):
        """Per-panel coverage at horn power p for densities-per-W `vals` (cell order)."""
        lo, hi = self.s_lo * (1 - 1e-9), self.s_hi * (1 + 1e-9)
        out = []
        S = p * _np.asarray(vals, dtype=float)
        for pn, ix in zip(self.panels, self._panel_idx):
            s = S[ix]
            n = len(s)
            inb, tot, smin, smax = int(((s >= lo) & (s <= hi)).sum()), float(s.sum()), float(s.min()), float(s.max())
            mean = tot / n
            out.append(dict(name=pn["name"], side=pn["side"], area_m2=pn["area_m2"], cells=n,
                            inband_pct=round(100.0 * inb / n, 1), s_min=round(smin, 2),
                            s_mean=round(mean, 2), s_max=round(smax, 2),
                            rectenna_W=round(mean * pn["area_m2"], 2)))
        return out

    def _with_panels(self, res, vals):
        if self.panels:
            res["panels"] = self.panel_stats(vals, res["p_horn"])
            res["p_rect"] = sum(q["rectenna_W"] for q in res["panels"])
            res["s_mean"] = res["p_rect"] / self.area
        return res

    def describe(self):
        d = dict(shape=self.shape, area_m2=round(self.area, 6), cells=len(self.cells),
                 cell_mm=[round(1e3 * self.cw, 2), round(1e3 * self.ch, 2)])
        if self.shape == "panels":
            from . import rectenna_panels as rp
            d.update(sampled_area_m2=round(self.sampled_area, 4), chord_extent_m=round(self.width, 4),
                     span_m=round(self.height, 4), bbox_m=[round(v, 4) for v in self.bbox],
                     panels=[dict(p, chord_m=round(rp.chord(p), 4), cells=len(ix))
                             for p, ix in zip(self.panels, self.panel_cells)])
            return d
        if self.shape == "circle":
            d["diameter_m"] = self.width
        else:
            d.update(width_m=self.width, height_m=self.height)
        return d

    def points(self, cx=0.0, cy=0.0):
        return [cx + x for x in self.xs], [cy + y for y in self.ys]

    _mask_arr = None

    def masked(self, grid):
        """Flatten a [x][y] grid over the cells inside the shape (cell order: x outer, y inner)."""
        if self._mask_arr is None:
            self._mask_arr = _np.asarray(self.mask, dtype=bool)
        return _np.asarray(grid)[self._mask_arr].tolist()

    def eval_values(self, vals, p_horn_max, guard=None):
        """vals: density per W at the horn over the rectenna cells.

        Coverage objective (target None): choose the horn power p <= p_horn_max that maximises the
        in-band fraction (tie: more power). min_power objective: the least p whose in-band fraction
        reaches the target ('meets'); if no p <= p_horn_max does, fall back to the best coverage.
        A power p puts the band [s_lo, s_hi] over the cells with p*v in it; for the window that starts
        at sorted cell i, p = s_lo / s[i] and the count is the number of cells up to s_hi/s_lo * s[i].

        guard (min_power only): the largest density per W on a coarse grid BESIDE the rectenna. A setting
        whose main beam lies off the rectenna can hold the cells in band with a flank of the beam at a huge
        power; such a setting puts a hot spot above GUARD_FACTOR x s_hi beside the rectenna and is rejected
        (it cannot 'meet' the target, and the fallback power is capped so the spot stays below that)."""
        s = _np.sort(_np.asarray(vals, dtype=float))
        n = len(s)
        ratio = self.s_hi / self.s_lo
        counts = _np.searchsorted(s, s * ratio * (1 + 1e-12), side="right") - _np.arange(n)
        counts = _np.where(s > 0, counts, 0)
        best, meets = None, False
        if guard is not None and guard > 0:
            p_horn_max = min(p_horn_max, GUARD_FACTOR * self.s_hi / guard)
        pos = s > 0
        p_all = _np.where(pos, self.s_lo / _np.where(pos, s, 1.0), _np.inf)
        ok = pos & (p_all <= p_horn_max)
        if self.target is not None:
            need = max(1, math.ceil(self.target * n - 1e-9))
            idx = _np.nonzero(ok & (counts >= need))[0]
            if len(idx):
                i = int(idx[-1])
                best, meets = (int(counts[i]), float(p_all[i])), True
        if best is None:
            idx = _np.nonzero(ok)[0]
            if len(idx):
                i = int(idx[_np.argmax(counts[idx])])
                best = (int(counts[i]), float(p_all[i]))
        cnt, p = (0, p_horn_max) if best is None else best
        S = p * s
        tot = float(S.sum())
        return self._with_panels(dict(f_band=cnt / n, p_horn=p, s_min=float(S[0]), s_max=float(S[-1]),
                                      p_rect=tot / n * self.area, s_mean=tot / n, meets=meets,
                                      s_beside=None if guard is None else guard * p), vals)

    def eval_at(self, vals, p):
        """eval_values' metric dict at a GIVEN horn power p (W) instead of the chosen one: the robust operating
        point (core.evaluate with Spec.settings_objective "robust" / "margin"). meets: the min_power target holds."""
        s = sorted(float(v) for v in vals)
        n = len(s)
        lo, hi = self.s_lo * (1 - 1e-9), self.s_hi * (1 + 1e-9)
        S = [p * v for v in s]
        cnt = sum(1 for x in S if lo <= x <= hi)
        tot = sum(S)
        meets = self.target is not None and cnt >= max(1, math.ceil(self.target * n - 1e-9))
        return self._with_panels(dict(f_band=cnt / n, p_horn=p, s_min=S[0], s_max=S[-1], p_rect=tot / n * self.area,
                                      s_mean=tot / n, meets=meets, s_beside=None), vals)

    # ---- slant geometry: the rectenna seen in the plane normal to the beam --------------------------
    def project(self, case):
        """Beam-plane (X, Y) of every cell centre relative to the rectenna centre, in cell order.

        Range geometry: identity. Slant geometry (level rectenna): a cell at (u, v) in rectenna axes has
        radial / cross-radial components a = v cos(phi) - u sin(phi), b = v sin(phi) + u cos(phi); seen
        along the beam, the radial component is foreshortened by cos(psi). Beam-plane X lies in the vertical
        plane of the beam (the antenna's elevation plane), Y across it."""
        if not case.slant:
            return list(self.cells)
        cp, sp, c = math.cos(case.phi), math.sin(case.phi), math.cos(case.psi)
        return [((v * cp - u * sp) * c, v * sp + u * cp) for u, v in self.cells]

    def footprint(self, case, n=36):
        """Outline of the rectenna in the beam plane (relative to its centre), as [[X, Y], ...]."""
        if self.shape == "circle":
            r = self.width / 2
            pts = [(r * math.cos(2 * math.pi * i / n), r * math.sin(2 * math.pi * i / n)) for i in range(n)]
        elif self.shape == "panels":
            x0, x1, y0, y1 = self.bbox
            pts = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
        else:
            hw, hh = self.width / 2, self.height / 2
            pts = [(-hw, -hh), (hw, -hh), (hw, hh), (-hw, hh)]
        return self._project_pts(pts, case)

    def _project_pts(self, pts, case):
        if case.slant:
            cp, sp, c = math.cos(case.phi), math.sin(case.phi), math.cos(case.psi)
            pts = [((v * cp - u * sp) * c, v * sp + u * cp) for u, v in pts]
        return [[round(x, 4), round(y, 4)] for x, y in pts]

    def panel_footprints(self, case):
        """Beam-plane outline of every panel (panels shape), else None."""
        if not self.panels:
            return None
        return [dict(name=p["name"], pts=self._project_pts([(r[0], r[2]), (r[1], r[2]), (r[1], r[3]), (r[0], r[3])], case))
                for p, r in zip(self.panels, self.panel_rects)]

    def half_extent(self, case):
        """Half-widths of the beam-plane bounding box of the rectenna."""
        fp = self.footprint(case)
        return max(abs(p[0]) for p in fp), max(abs(p[1]) for p in fp)

    def guard_points(self, R, D, cx=0.0, cy=0.0, n=15, case=None):
        """Coarse grid around the rectenna (outside its footprint plus one cell) for the min_power guard:
        half-width = the rectenna's larger side + 3 R lambda / D, so a beam steered a few beamwidths away
        is still sampled at about 2.5 points per beamwidth."""
        lam = 2 * math.pi / em.cfg.k
        e = max(self.width, self.height) + 3 * R * lam / D
        g = [-e + 2 * e * i / (n - 1) for i in range(n)]
        if case is not None and case.slant:
            hx, hy = self.half_extent(case)
            hx, hy = hx + max(self.cw, self.ch), hy + max(self.cw, self.ch)
        else:
            hx, hy = self.width / 2 + self.cw, self.height / 2 + self.ch
        pts = [(x, y) for x in g for y in g if abs(x) > hx or abs(y) > hy]
        return [cx + x for x, _ in pts], [cy + y for _, y in pts]

    def rank(self, ev):
        """Sort key for focus settings (larger is better): coverage objective -> (in-band, rectenna power);
        min_power -> settings that meet the target by least power, then the rest by coverage."""
        if self.target is None:
            return (round(ev["f_band"], 6), ev["p_rect"])
        if self.shortfall_penalty is not None:          # soft target: power, charged for the coverage shortfall
            short = max(0.0, self.target - ev["f_band"]) * 100
            return (1, -ev["p_horn"] * (1 + self.shortfall_penalty / 100 * short), 0.0)
        if ev["meets"]:
            return (1, -ev["p_horn"], 0.0)
        return (0, round(ev["f_band"], 6), ev["p_rect"])


def map_window(rect, n=41, scale=1.6, beam=None, case=None):
    """Square display window centred on the rectenna (relative coordinates, m).

    By default 1.6 x the rectenna's larger side. With a beam record (gain/beamwidth, see
    geometries.common) the window grows to hold the -10 dB spot (1.2 x its width, so the dB-drop
    contours close), on a finer grid (101 points) so a thin rectenna stays resolved.

    Panel rectenna: a rectangular window around the panels' beam-plane footprint (not the beam spot), with about
    0.1 m pixels along the span and at least 5 pixels across the narrowest chord."""
    if rect.panels and case is not None and case.slant:
        hx, hy = rect.half_extent(case)
        long_h, short_h = max(hx, hy), min(hx, hy)
        hl, hs = 1.08 * long_h + 0.5, max(2.5 * short_h, long_h / 6)
        min_chord = min(r[1] - r[0] for r in rect.panel_rects)
        nl = min(601, max(101, int(2 * hl / 0.1) + 1))
        ns = min(161, max(41, int(2 * hs / (min_chord / 5)) + 1))
        gl = [-hl + 2 * hl * i / (nl - 1) for i in range(nl)]
        gs = [-hs + 2 * hs * i / (ns - 1) for i in range(ns)]
        return (gl, gs) if hx >= hy else (gs, gl)
    half = 0.5 * scale * max(rect.width, rect.height)
    if beam:
        w10 = max([v for v in (beam.get("bw10_x_m"), beam.get("bw10_y_m")) if v] or [2 * beam.get("cut_span_m", 0)])
        if 0.6 * w10 > half:
            half, n = 0.6 * w10, max(n, 101)
    if case is not None and case.mp:            # ground reflection: finer grid (fringes) and nothing below the ground
        n = max(n, 101)
        lim = 0.999 * case.mp["hR"]
        if half > lim:
            gv = [-lim + (half + lim) * i / (n - 1) for i in range(n)]
            g = [-half + 2 * half * i / (n - 1) for i in range(n)]
            return (gv, g) if case.mp["axis"] == "x" else (g, gv)
    g = [-half + 2 * half * i / (n - 1) for i in range(n)]
    return g, g


PROFILE_STEPS = 120     # radial samples of the axisymmetric profile behind profile_to_map


def profile_to_map(rays, R, xs, ys, scale):
    """Axisymmetric density map [x][y]: scale * |E|^2 density at (x, y) relative to the axis (the radial profile of
    density_profile on PROFILE_STEPS + 2 radii, linearly interpolated at each point's radius)."""
    rmax = math.hypot(max(abs(v) for v in xs), max(abs(v) for v in ys))
    step = rmax / PROFILE_STEPS
    rhos = _np.arange(PROFILE_STEPS + 2) * step
    prof = _np.array(density_profile(rays, R, rhos.tolist()))
    r = _np.hypot(_np.asarray(xs, dtype=float)[:, None], _np.asarray(ys, dtype=float)[None, :])
    return (scale * _np.interp(r, rhos, prof)).tolist()
