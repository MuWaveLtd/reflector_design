"""Loss tables and budgets from Milligan, Modern Antenna Design 2e.

* Table 8-4  subreflector diffraction loss (GTD, CP feed, Cassegrain)
* Kildal's optimum subreflector size and blockage x diffraction efficiency (Sec. 8-13.2)
* Tables 8-6 / 8-7 and Eq. (8-69) dual-reflector surface-error loss
* Eq. (8-30) feed mismatch caused by a reflector stationary-phase point (Sec. 8-9)
"""
import math
from . import em

# ---------------------------------------------------------------- Table 8-4
T84_FD = [0.75, 1.00, 1.5, 2.0, 2.5, 3.0]
T84_10 = {6: [0.67, 0.81, 1.02, 1.43, 1.85, 2.28], 8: [0.55, 0.68, 0.78, 1.09, 1.41, 1.75],
          10: [0.48, 0.58, 0.64, 0.89, 1.14, 1.40], 12: [0.43, 0.51, 0.55, 0.76, 0.97, 1.17],
          14: [0.39, 0.46, 0.48, 0.67, 0.84, 1.01], 16: [0.36, 0.42, 0.43, 0.60, 0.75, 0.88],
          20: [0.31, 0.37, 0.36, 0.50, 0.62, 0.72], 30: [0.24, 0.27, 0.25, 0.37, 0.45, 0.49],
          40: [0.20, 0.24, 0.20, 0.30, 0.36, 0.39], 60: [0.16, 0.20, 0.12, 0.22, 0.27, 0.28],
          100: [0.11, 0.15, 0.09, 0.17, 0.20, 0.22]}
T84_15 = {6: [0.53, 0.66, 0.91, 1.29, 1.72, 2.17], 8: [0.42, 0.54, 0.68, 0.96, 1.29, 1.64],
          10: [0.36, 0.45, 0.55, 0.77, 1.02, 1.30], 12: [0.32, 0.39, 0.46, 0.65, 0.85, 1.07],
          16: [0.26, 0.31, 0.36, 0.49, 0.63, 0.78], 20: [0.22, 0.27, 0.29, 0.40, 0.51, 0.62],
          50: [0.12, 0.15, 0.13, 0.19, 0.22, 0.24], 100: [0.07, 0.10, 0.11, 0.12, 0.14, 0.14]}


def _interp_clamped(xs, ys, x):
    x = min(max(x, xs[0]), xs[-1])
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            w = (x - xs[i]) / (xs[i + 1] - xs[i])
            return ys[i] * (1 - w) + ys[i + 1] * w
    return ys[-1]


def _t84(tab, ds_lam, feff_d):
    """One taper table: interpolate in f/D (clamped), log-log in diameter.
    Below 6 lambda the 6->10 lambda power law of the same column is continued."""
    keys = sorted(tab)
    col = [_interp_clamped(T84_FD, tab[k], feff_d) for k in keys]
    if ds_lam <= keys[0]:
        i10 = keys.index(10)
        p = math.log(col[0] / col[i10]) / math.log(keys[i10] / keys[0])
        return col[0] * (keys[0] / ds_lam) ** p
    if ds_lam >= keys[-1]:
        return col[-1]
    for i in range(len(keys) - 1):
        if keys[i] <= ds_lam <= keys[i + 1]:
            w = math.log(ds_lam / keys[i]) / math.log(keys[i + 1] / keys[i])
            return math.exp(math.log(col[i]) * (1 - w) + math.log(col[i + 1]) * w)


def diffraction_loss(ds_m, feff_over_d, taper_db, sub_type="cassegrain"):
    """Subreflector diffraction loss from Table 8-4.

    Returns dict(loss_db, ds_lambda, extrapolated, upper_bound, note).
    * taper is clamped to the table's 10-15 dB range (the book gives no data outside it)
    * below 6 lambda the loss is extrapolated (flagged)
    * Table 8-4 is for a Cassegrain (convex) sub; for Gregorian / ring-focus (concave)
      subs the book states the loss is lower, so the value is flagged as an upper bound.
    """
    ds_lam = ds_m / em.cfg.lam
    t = min(max(abs(taper_db), 10.0), 15.0)
    w = (t - 10.0) / 5.0
    loss = _t84(T84_10, ds_lam, feff_over_d) * (1 - w) + _t84(T84_15, ds_lam, feff_over_d) * w
    notes = []
    extrap = ds_lam < 6.0
    if extrap:
        notes.append("sub %.2f lambda is below Table 8-4's 6 lambda: extrapolated" % ds_lam)
    if abs(taper_db) > 15.0 or abs(taper_db) < 10.0:
        notes.append("feed taper %.0f dB clamped to the table's %.0f dB" % (abs(taper_db), t))
    if not (T84_FD[0] <= feff_over_d <= T84_FD[-1]):
        notes.append("effective f/D %.2f outside 0.75-3.0: clamped" % feff_over_d)
    upper = sub_type != "cassegrain"
    if upper:
        notes.append("Table 8-4 is for a convex (Cassegrain) sub; a concave %s sub has lower loss "
                     "(Sec. 8-13.2), so this is an upper bound" % sub_type)
    return dict(loss_db=max(0.0, loss), ds_lambda=ds_lam, extrapolated=extrap, upper_bound=upper,
                note="; ".join(notes))


def diffraction_loss_db(ds_m, feff_over_d, taper_db, sub_type="cassegrain"):
    return diffraction_loss(ds_m, feff_over_d, taper_db, sub_type)["loss_db"]


# ---------------------------------------------------------------- Kildal (Sec. 8-13.2)
def kildal_optimum(D, theta0_rad, psi0_rad, edge_power):
    """Kildal's optimum subreflector diameter d (m) and the blockage x diffraction
    efficiency at that size. edge_power = power illumination at the sub edge (0.1 = 10 dB)."""
    lam = em.cfg.lam
    E = edge_power
    d_over_D = (math.cos(theta0_rad / 2) ** 4 / ((4 * math.pi) ** 2 * math.sin(psi0_rad)) * E * lam / D) ** 0.2
    sE = math.sqrt(E)
    Cb = -math.log(sE) / (1 - sE)
    eta = (1 - Cb * (1 + 4 * math.sqrt(1 - d_over_D)) * d_over_D ** 2) ** 2
    return dict(d=d_over_D * D, d_over_D=d_over_D, d_lambda=d_over_D * D / lam,
                eta_block_diff=eta, loss_db=-10 * math.log10(eta))


# ---------------------------------------------------------------- surface error
_E6 = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0]
_FD6 = [0.25, 0.30, 0.35, 0.40, 0.45, 0.50]
T86 = [[1.259, 1.183, 1.136, 1.105, 1.083, 1.068], [1.203, 1.143, 1.107, 1.082, 1.066, 1.053],
       [1.148, 1.105, 1.078, 1.060, 1.048, 1.039], [1.096, 1.068, 1.051, 1.039, 1.031, 1.026],
       [1.046, 1.033, 1.024, 1.019, 1.015, 1.012], [1.000, 1.000, 1.000, 1.000, 1.000, 1.000],
       [0.919, 0.941, 0.956, 0.965, 0.972, 0.977], [0.821, 0.868, 0.900, 0.921, 0.937, 0.948],
       [0.707, 0.780, 0.830, 0.865, 0.891, 0.910], [0.632, 0.718, 0.780, 0.824, 0.857, 0.882],
       [0.580, 0.674, 0.743, 0.794, 0.832, 0.860]]
_E7 = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0, 3.0]
T87 = [[0.872, 0.898, 0.918, 0.933, 0.944, 0.953], [0.834, 0.868, 0.894, 0.914, 0.929, 0.940],
       [0.796, 0.839, 0.871, 0.895, 0.913, 0.928], [0.759, 0.811, 0.849, 0.877, 0.899, 0.915],
       [0.725, 0.784, 0.828, 0.860, 0.885, 0.904], [0.693, 0.759, 0.808, 0.844, 0.872, 0.893],
       [0.637, 0.715, 0.772, 0.815, 0.847, 0.872], [0.569, 0.660, 0.727, 0.778, 0.816, 0.846],
       [0.490, 0.592, 0.671, 0.730, 0.777, 0.812], [0.402, 0.512, 0.600, 0.670, 0.725, 0.768]]


def _interp_lin(xs, ys, x):
    """Linear interpolation, linear extrapolation from the end segments."""
    if x <= xs[0]:
        i = 0
    elif x >= xs[-1]:
        i = len(xs) - 2
    else:
        i = max(k for k in range(len(xs) - 1) if xs[k] <= x)
    w = (x - xs[i]) / (xs[i + 1] - xs[i])
    return ys[i] * (1 - w) + ys[i + 1] * w


def surface_scale_factor(e, f_over_D, normal=False):
    """Scale factor A of Eq. (8-69) from Table 8-6 (path-length deviation) or
    Table 8-7 (normal deviation), by reflector eccentricity e (parabola e = 1)
    and main-reflector f/D (clamped to 0.25-0.5). e outside the table is
    extrapolated linearly."""
    es, tab = (_E7, T87) if normal else (_E6, T86)
    fd = min(max(f_over_D, _FD6[0]), _FD6[-1])
    col = [_interp_lin(_FD6, row, fd) for row in tab]
    return _interp_lin(es, col, e)


def surface_loss_db(eps_rms_m, A=1.0):
    """Eq. (8-69): 685.8 A (eps/lambda)^2 dB."""
    return 685.8 * A * (eps_rms_m / em.cfg.lam) ** 2


# ---------------------------------------------------------------- feed mismatch (Sec. 8-9)
def stationary_point_reflection(feed_gain_lin, rho0, R1, R2):
    """|Gamma| at the feed from one stationary-phase point, Eq. (8-30).
    rho0 = distance feed phase centre -> point; R1, R2 = principal radii of
    curvature (negative for a surface concave towards the feed, e.g. -2f at a
    paraboloid vertex, which reduces to Eq. 8-31)."""
    k = em.cfg.k
    return feed_gain_lin / (4 * k * rho0) * math.sqrt(abs(R1 * R2 / ((R1 + rho0) * (R2 + rho0))))


def mismatch_loss_db(gamma):
    return -10 * math.log10(max(1e-12, 1 - gamma ** 2))
