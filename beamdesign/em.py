"""Frequency context and special functions (scalar Bessel functions in Python, numpy versions of them, and the Bessel sum
of the radiation integrals, compiled with numba when it is installed).

All electromagnetic code reads the wavelength / wavenumber from ``cfg`` at
run time, so a design can be made at any frequency. Frequency settings are
execution-context local; worker processes still set their own frequency.
"""
import math
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass

C0 = 299_792_458.0


@dataclass(frozen=True)
class _Frequency:
    freq: float
    lam: float
    k: float


_DEFAULT_FREQUENCY = _Frequency(5.79e9, C0 / 5.79e9, 2 * math.pi / (C0 / 5.79e9))
_FREQUENCY = ContextVar("beamdesign_frequency", default=_DEFAULT_FREQUENCY)


class _Cfg:
    """Compatibility view of the current execution context's frequency settings."""

    def __getattr__(self, name):
        if name in ("freq", "lam", "k"):
            return getattr(_FREQUENCY.get(), name)
        raise AttributeError(name)


cfg = _Cfg()


def set_frequency(freq_hz):
    if not (1e8 <= freq_hz <= 3e11):
        raise ValueError("frequency %.3g Hz outside 100 MHz - 300 GHz" % freq_hz)
    freq = float(freq_hz)
    lam = C0 / freq
    _FREQUENCY.set(_Frequency(freq, lam, 2 * math.pi / lam))
    return cfg


@contextmanager
def frequency_context(freq_hz):
    """Temporarily set the frequency in this thread or async context."""
    if not (1e8 <= freq_hz <= 3e11):
        raise ValueError("frequency %.3g Hz outside 100 MHz - 300 GHz" % freq_hz)
    freq = float(freq_hz)
    lam = C0 / freq
    token = _FREQUENCY.set(_Frequency(freq, lam, 2 * math.pi / lam))
    try:
        yield cfg
    finally:
        _FREQUENCY.reset(token)


def _snapshot_context():
    return _FREQUENCY.get()


def _restore_context(frequency):
    _FREQUENCY.set(frequency)


def j0(x):
    """Bessel J0, Abramowitz & Stegun 9.4.1/9.4.3 (|err| < 5e-8)."""
    ax = abs(x)
    if ax <= 3.0:
        y = (x / 3.0) ** 2
        return (1 - 2.2499997 * y + 1.2656208 * y ** 2 - 0.3163866 * y ** 3
                + 0.0444479 * y ** 4 - 0.0039444 * y ** 5 + 0.0002100 * y ** 6)
    y = 3.0 / ax
    f0 = (0.79788456 - 0.00000077 * y - 0.00552740 * y ** 2 - 0.00009512 * y ** 3
          + 0.00137237 * y ** 4 - 0.00072805 * y ** 5 + 0.00014476 * y ** 6)
    t0 = (ax - 0.78539816 - 0.04166397 * y - 0.00003954 * y ** 2 + 0.00262573 * y ** 3
          - 0.00054125 * y ** 4 - 0.00029333 * y ** 5 + 0.00013558 * y ** 6)
    return f0 * math.cos(t0) / math.sqrt(ax)


def j1(x):
    """Bessel J1, Abramowitz & Stegun 9.4.4/9.4.6."""
    ax = abs(x)
    if ax <= 3.0:
        y = (x / 3.0) ** 2
        return x * (0.5 - 0.56249985 * y + 0.21093573 * y ** 2 - 0.03954289 * y ** 3
                    + 0.00443319 * y ** 4 - 0.00031761 * y ** 5 + 0.00001109 * y ** 6)
    y = 3.0 / ax
    f1 = (0.79788456 + 0.00000156 * y + 0.01659667 * y ** 2 + 0.00017105 * y ** 3
          - 0.00249511 * y ** 4 + 0.00113653 * y ** 5 - 0.00020033 * y ** 6)
    t1 = (ax - 2.35619449 + 0.12499612 * y + 0.00005650 * y ** 2 - 0.00637879 * y ** 3
          + 0.00074348 * y ** 4 + 0.00079824 * y ** 5 - 0.00029166 * y ** 6)
    r = f1 * math.cos(t1) / math.sqrt(ax)
    return r if x >= 0 else -r


def j2(x):
    if abs(x) < 1e-6:
        return x * x / 8.0
    return 2.0 * j1(x) / x - j0(x)


def j0_np(x):
    """j0 on a numpy array (same Abramowitz & Stegun coefficients, evaluated by Horner's rule: about 4x faster
    than the power form, identical to ~1e-15)."""
    import numpy as np
    x = np.asarray(x, dtype=float)
    ax = np.abs(x)
    out = np.empty_like(ax)
    s = ax <= 3.0
    y = ax[s] * (1.0 / 3.0)
    y *= y
    out[s] = 1 + y * (-2.2499997 + y * (1.2656208 + y * (-0.3163866 + y * (0.0444479 + y * (-0.0039444 + y * 0.0002100)))))
    a = ax[~s]
    y = 3.0 / a
    f0 = 0.79788456 + y * (-0.00000077 + y * (-0.00552740 + y * (-0.00009512 + y * (0.00137237 + y * (-0.00072805 + y * 0.00014476)))))
    t0 = a - 0.78539816 + y * (-0.04166397 + y * (-0.00003954 + y * (0.00262573 + y * (-0.00054125 + y * (-0.00029333 + y * 0.00013558)))))
    out[~s] = f0 * np.cos(t0) / np.sqrt(a)
    return out


def _j0_sum_np(a, r, w):
    """j0_sum by numpy: the J0 matrix (len(a) x len(r)) times w."""
    import numpy as np
    return j0_np(np.outer(a, r)) @ w


try:      # optional compiled j0_sum; BEAMDESIGN_NO_NUMBA=1 (as in po_dual) skips numba
    import os as _os
    if _os.environ.get("BEAMDESIGN_NO_NUMBA") == "1":
        raise ImportError
    import numba as _nb
    from numpy import empty as _np_empty

    @_nb.njit(cache=True)
    def _j0_sum_nb(a, r, wr, wi):
        """j0_sum without the J0 matrix: one pass per output, J0 by the coefficients and Horner order of j0_np
        (same values to rounding, ~1e-15)."""
        n, m = a.shape[0], r.shape[0]
        sr = _np_empty(n)
        si = _np_empty(n)
        for i in range(n):
            acc_r = acc_i = 0.0
            for j in range(m):
                ax = abs(a[i] * r[j])
                if ax <= 3.0:
                    y = ax * (1.0 / 3.0)
                    y *= y
                    v = 1 + y * (-2.2499997 + y * (1.2656208 + y * (-0.3163866 + y * (0.0444479 + y * (-0.0039444 + y * 0.0002100)))))
                else:
                    y = 3.0 / ax
                    f0 = 0.79788456 + y * (-0.00000077 + y * (-0.00552740 + y * (-0.00009512 + y * (0.00137237 + y * (-0.00072805 + y * 0.00014476)))))
                    t0 = ax - 0.78539816 + y * (-0.04166397 + y * (-0.00003954 + y * (0.00262573 + y * (-0.00054125 + y * (-0.00029333 + y * 0.00013558)))))
                    v = f0 * math.cos(t0) / math.sqrt(ax)
                acc_r += v * wr[j]
                acc_i += v * wi[j]
            sr[i] = acc_r
            si[i] = acc_i
        return sr, si
except ImportError:
    _j0_sum_nb = None


def j0_sum(a, r, w):
    """s[i] = sum_j J0(a[i] r[j]) w[j] (numpy arrays: a, r real, w complex) -- the Hankel/J0 ray sum of
    nearfield.density_profile and field_profile. Compiled (numba) when available: ~10x the numpy matrix product on
    the 12-panel wing (2973 radii x 360 rays: 4 ms vs 40 ms) because the J0 matrix is never built; same A&S
    coefficients, so the result agrees with the numpy path to ~1e-15 relative."""
    import numpy as np
    if _j0_sum_nb is None:
        return _j0_sum_np(a, r, w)
    w = np.asarray(w, dtype=complex)
    sr, si = _j0_sum_nb(np.ascontiguousarray(a, dtype=float), np.ascontiguousarray(r, dtype=float),
                        np.ascontiguousarray(w.real), np.ascontiguousarray(w.imag))
    return sr + 1j * si


def j1_np(x):
    """j1 on a numpy array (same coefficients)."""
    import numpy as np
    x = np.asarray(x, dtype=float)
    ax = np.abs(x)
    out = np.empty_like(ax)
    s = ax <= 3.0
    xs = x[s]
    y = xs * (1.0 / 3.0)
    y *= y
    out[s] = xs * (0.5 + y * (-0.56249985 + y * (0.21093573 + y * (-0.03954289 + y * (0.00443319 + y * (-0.00031761 + y * 0.00001109))))))
    a = ax[~s]
    y = 3.0 / a
    f1 = 0.79788456 + y * (0.00000156 + y * (0.01659667 + y * (0.00017105 + y * (-0.00249511 + y * (0.00113653 + y * -0.00020033)))))
    t1 = a - 2.35619449 + y * (0.12499612 + y * (0.00005650 + y * (-0.00637879 + y * (0.00074348 + y * (0.00079824 + y * -0.00029166)))))
    r = f1 * np.cos(t1) / np.sqrt(a)
    out[~s] = np.where(x[~s] >= 0, r, -r)
    return out


def j2_np(x):
    """j2 on a numpy array: 2 J1(x)/x - J0(x), with x^2/8 for |x| < 1e-6 (as j2)."""
    import numpy as np
    x = np.asarray(x, dtype=float)
    small = np.abs(x) < 1e-6
    xs = np.where(small, 1.0, x)
    return np.where(small, x * x / 8.0, 2.0 * j1_np(xs) / xs - j0_np(xs))


def db10(x):
    return 10 * math.log10(x) if x > 0 else -999.0


# small 3-vector helpers -------------------------------------------------------
def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def mul(a, s):
    return tuple(x * s for x in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def unit(v):
    n = math.sqrt(sum(c * c for c in v))
    return tuple(c / n for c in v)


def rotate_towards(axis, ang, phi):
    """Unit vector at polar angle ang about 'axis' (in the xz-plane), azimuth phi."""
    ax = unit(axis)
    p1 = unit(cross(ax, (0.0, 1.0, 0.0)))
    p2 = cross(ax, p1)
    return unit(add(add(mul(ax, math.cos(ang)), mul(p1, math.sin(ang) * math.cos(phi))),
                    mul(p2, math.sin(ang) * math.sin(phi))))
