"""Digitised design tables from Milligan, Modern Antenna Design 2e."""

# Table 8-4: Cassegrain diffraction loss (dB) vs subreflector diameter (lambda)
# and effective f/D, for 10-dB and 15-dB feed edge taper.
T84_FD = [0.75, 1.00, 1.5, 2.0, 2.5, 3.0]
T84_10 = {6: [0.67, 0.81, 1.02, 1.43, 1.85, 2.28], 8: [0.55, 0.68, 0.78, 1.09, 1.41, 1.75],
          10: [0.48, 0.58, 0.64, 0.89, 1.14, 1.40], 12: [0.43, 0.51, 0.55, 0.76, 0.97, 1.17],
          14: [0.39, 0.46, 0.48, 0.67, 0.84, 1.01], 16: [0.36, 0.42, 0.43, 0.60, 0.75, 0.88],
          20: [0.31, 0.37, 0.36, 0.50, 0.62, 0.72]}
T84_15 = {6: [0.53, 0.66, 0.91, 1.29, 1.72, 2.17], 8: [0.42, 0.54, 0.68, 0.96, 1.29, 1.64],
          10: [0.36, 0.45, 0.55, 0.77, 1.02, 1.30], 12: [0.32, 0.39, 0.46, 0.65, 0.85, 1.07],
          16: [0.26, 0.31, 0.36, 0.49, 0.63, 0.78], 20: [0.22, 0.27, 0.29, 0.40, 0.51, 0.62]}


def _interp(xs, ys, x):
    if x <= xs[0]:
        # linear extrapolation below the table (flagged by caller)
        return ys[0] + (ys[1] - ys[0]) * (x - xs[0]) / (xs[1] - xs[0])
    if x >= xs[-1]:
        return ys[-1]
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            w = (x - xs[i]) / (xs[i + 1] - xs[i])
            return ys[i] * (1 - w) + ys[i + 1] * w


def _t84(tab, ds_lam, feff_d):
    keys = sorted(tab)
    col = [_interp(T84_FD, tab[k], feff_d) for k in keys]
    return _interp(keys, col, ds_lam)


def diffraction_loss_db(ds_lam, feff_d, taper_db=12.0):
    """Interpolate Table 8-4 between the 10-dB and 15-dB tapers (dB, positive)."""
    l10, l15 = _t84(T84_10, ds_lam, feff_d), _t84(T84_15, ds_lam, feff_d)
    w = (taper_db - 10.0) / 5.0
    return l10 * (1 - w) + l15 * w


def surface_loss_db(eps_rms_m, lam, A=1.0):
    """Eq. (8-69): PEL(dB) = -685.8 A (eps/lambda)^2 (eps = path-length rms)."""
    return 685.8 * A * (eps_rms_m / lam) ** 2
