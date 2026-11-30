"""Pure-Python special functions and constants (no numpy dependency).

Bessel J0/J1 use Abramowitz & Stegun 9.4.1-9.4.6 polynomial approximations
(|error| < 1e-7), which hold for any real argument.
"""
import cmath
import math

C0 = 299_792_458.0
FREQ = 5.79e9
LAM = C0 / FREQ
K = 2 * math.pi / LAM


def j0(x):
    ax = abs(x)
    if ax <= 3.0:
        y = (x / 3.0) ** 2
        return (1 - 2.2499997 * y + 1.2656208 * y**2 - 0.3163866 * y**3
                + 0.0444479 * y**4 - 0.0039444 * y**5 + 0.0002100 * y**6)
    y = 3.0 / ax
    f0 = (0.79788456 - 0.00000077 * y - 0.00552740 * y**2 - 0.00009512 * y**3
          + 0.00137237 * y**4 - 0.00072805 * y**5 + 0.00014476 * y**6)
    t0 = (ax - 0.78539816 - 0.04166397 * y - 0.00003954 * y**2 + 0.00262573 * y**3
          - 0.00054125 * y**4 - 0.00029333 * y**5 + 0.00013558 * y**6)
    return f0 * math.cos(t0) / math.sqrt(ax)


def j1(x):
    ax = abs(x)
    if ax <= 3.0:
        y = (x / 3.0) ** 2
        return x * (0.5 - 0.56249985 * y + 0.21093573 * y**2 - 0.03954289 * y**3
                    + 0.00443319 * y**4 - 0.00031761 * y**5 + 0.00001109 * y**6)
    y = 3.0 / ax
    f1 = (0.79788456 + 0.00000156 * y + 0.01659667 * y**2 + 0.00017105 * y**3
          - 0.00249511 * y**4 + 0.00113653 * y**5 - 0.00020033 * y**6)
    t1 = (ax - 2.35619449 + 0.12499612 * y + 0.00005650 * y**2 - 0.00637879 * y**3
          + 0.00074348 * y**4 + 0.00079824 * y**5 - 0.00029166 * y**6)
    r = f1 * math.cos(t1) / math.sqrt(ax)
    return r if x >= 0 else -r


def j2(x):
    if abs(x) < 1e-6:
        return x * x / 8.0
    return 2.0 * j1(x) / x - j0(x)


def db10(x):
    return 10 * math.log10(x) if x > 0 else -999.0


def db20(x):
    return 20 * math.log10(abs(x)) if abs(x) > 0 else -999.0


def cexpj(phi):
    return cmath.exp(1j * phi)
