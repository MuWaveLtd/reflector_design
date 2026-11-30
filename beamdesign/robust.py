"""Robust, power-independent scoring of a beam on the rectenna.

Coverage at a single tuned power puts the beam against an edge of the band, so any error moves area out of band
(zero margin). Here the beam SHAPE is scored separately from the power SETTING:

  spread(frac)   : the narrowest density ratio (dB) that contains `frac` of the rectenna area
  margin(frac)   : band width (dB) - spread. A design with margin M keeps `frac` in band for any common gain or
                   power error within +-M/2 (power, horn gain, atmosphere, range, model level)
  centred power  : the horn power that puts that window in the geometric middle of the band
  robust coverage: best coverage against the band narrowed by +-delta at each edge (worst case over a common error
                   of +-delta)

All inputs are density per watt at the horn (W/m^2 per W) at equal-area sample points.
"""
import math
import numpy as np


def _logs(vals):
    v = np.asarray(vals, float)
    v = v[v > 0]
    return np.sort(10 * np.log10(v)), len(np.asarray(vals))


def _spread(L, n, frac):
    """(spread dB, window centre dB) from the sorted logs L of n samples: the narrowest window holding frac of n."""
    k = int(math.ceil(frac * n))
    if k > len(L) or k < 1:
        return math.inf, float("nan")
    w = L[k - 1:] - L[:len(L) - k + 1]
    i = int(np.argmin(w))
    return float(w[i]), float(0.5 * (L[i] + L[i + k - 1]))


def spread_db(vals, frac=0.8):
    """(spread dB, window centre dB) of the narrowest log-density window holding `frac` of all samples."""
    L, n = _logs(vals)
    return _spread(L, n, frac)


def band_db(s_lo, s_hi):
    return 10 * math.log10(s_hi / s_lo)


def score(vals, s_lo=25.0, s_hi=35.0, frac=0.8, delta_db=0.25, sigma_db=0.15):
    """Robust score of one beam (one range / altitude). Returns a dict; powers are horn watts."""
    B = band_db(s_lo, s_hi)
    L, n = _logs(vals)
    sp, c = _spread(L, n, frac)
    mid = 10 * math.log10(math.sqrt(s_lo * s_hi))
    out = dict(spread_db=sp, margin_db=B - sp, p_centre_w=10 ** ((mid - c) / 10) if np.isfinite(c) else math.inf)
    # least horn power that keeps `frac` in band for any common error within +-delta
    k = int(math.ceil(frac * n))
    if k <= len(L):
        w = L[k - 1:] - L[:len(L) - k + 1]
        ok = np.where(w <= B - 2 * delta_db)[0]
        out["p_min_tol_w"] = 10 ** ((10 * math.log10(s_lo) + delta_db - L[ok].max()) / 10) if len(ok) else math.inf
    else:
        out["p_min_tol_w"] = math.inf
    # robust coverage: band narrowed by delta each side, best power
    lo, hi = 10 * math.log10(s_lo) + delta_db, 10 * math.log10(s_hi) - delta_db
    if hi > lo:
        # slide: count of L + g in [lo, hi] maximised over g; check windows starting at each sample
        j = np.searchsorted(L, L + (hi - lo), side="right")
        best = int(np.max(j - np.arange(len(L))))
        i = int(np.argmax(j - np.arange(len(L))))
        out["robust_cov"] = best / n
        out["p_robust_w"] = 10 ** ((lo - L[i]) / 10)
    else:
        out["robust_cov"], out["p_robust_w"] = 0.0, math.inf
    return out


def coverage_vs_shift(vals, p_horn, s_lo=25.0, s_hi=35.0, shifts_db=None):
    """Coverage at p_horn * 10^(shift/10) for each shift (dB)."""
    L, n = _logs(vals)
    shifts = np.linspace(-1.5, 1.5, 301) if shifts_db is None else np.asarray(shifts_db)
    a, b = 10 * math.log10(s_lo) - 10 * math.log10(p_horn), 10 * math.log10(s_hi) - 10 * math.log10(p_horn)
    cov = (np.searchsorted(L, b - shifts, side="right") - np.searchsorted(L, a - shifts, side="left")) / n
    return shifts, cov


def design_score(per_case, cap_horn_w, line_db, delta_db=0.25):
    """Combine per-altitude scores for fixed hardware with power set per altitude.
    Design margin = worst altitude margin; required source power = worst altitude centred power.
    If the centred power exceeds the cap at some altitude, the usable margin there shrinks: the window can only sit
    as high as the cap allows (margin left = 2 x distance from window top... computed as below)."""
    m_eff = []
    for s in per_case:
        m = s["margin_db"]
        if s["p_centre_w"] > cap_horn_w:
            short = 10 * math.log10(s["p_centre_w"] / cap_horn_w)        # window sits `short` dB below centre
            m = m - 2 * short                                          # symmetric tolerance left
        m_eff.append(m)
    src = [s["p_centre_w"] * 10 ** (line_db / 10) for s in per_case]
    tol = [s["p_min_tol_w"] * 10 ** (line_db / 10) for s in per_case]
    return dict(margin_db=min(s["margin_db"] for s in per_case), margin_at_cap_db=min(m_eff),
                p_source_tol_max_w=max(tol), p_source_tol_w=tol,
                p_source_max_w=max(src), p_source_w=src,
                robust_cov_min=min(s["robust_cov"] for s in per_case))
