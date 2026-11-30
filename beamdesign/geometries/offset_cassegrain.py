"""Classical offset Cassegrain dual reflector (Granet 2002, sigma = -1; Milligan Sec. 8-17).

Hyperboloidal sub (the branch nearer the main focus F) between the main focus and an offset paraboloid, with the
feed phase centre at the other focus F'; the sub axis tilt beta and feed tilt alpha satisfy the Mizugutch
condition (Granet Eqs. 5-6), so the feed sees a circular cone, GO cross-polarisation vanishes and CP does not
squint. No blockage: the feed and the sub both sit below the main dish's lower edge (Granet's d_f-mr, d_sr-mr > 0).

Everything except the sub surface is shared with the offset Gregorian (offset_gregorian.OffsetGregorian with
sigma = -1): the exact GO trace through the translated sub and the main dish, the focus control by sub translation
with the walk-free move axis calibrated per design, the loss budget (Table 8-4 applies directly to a convex
Cassegrain sub, and Eq. 8-30 is charged if the hyperboloid vertex falls inside the used section) and the HFSS
build sheet with Granet's construction parameters.

Compared with the Gregorian: the sub is convex and sits between the focus and the dish, so for the same feed cone
the geometry is shorter; the feed cone is narrower for the same main dish (magnification
|M| = (e+1)/(e-1) > 1 with e > 1), so the default feed half-angle is 20 deg rather than 32 deg.
"""
from . import offset_gregorian as _og
from .offset_gregorian import evaluate, describe, clearance_issues, granet_parameters, OffsetGregorian  # noqa: F401

SIGMA = -1
THETA_E = _og.THETA_E_CASS


def make(spec, D, choice=None):
    """As offset_gregorian.make with sigma = -1 (choice = (theta0, taper_dB, S), theta0 the feed half-angle)."""
    return _og.make(spec, D, choice, sigma=SIGMA)
