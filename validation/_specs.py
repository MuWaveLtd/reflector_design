"""The fixed Phase 3 inputs and Spec builders shared by the validation scripts (CLAUDE.md "Fixed project decisions").

Constants live here once; a script that needs a different value passes it as an override. Citation: CLAUDE.md fixed
decisions (5.8 GHz, 0.75 dB feed line, WC175 input guide, 15-24 km slant range, 0-30 deg, 25-40 W/m^2, 85 kW cap).
"""
from beamdesign.spec import Spec
from beamdesign.presets import (PHASE3_ANGLES_DEG, PHASE3_BAND_W_M2, PHASE3_FREQ_HZ, PHASE3_HEADINGS_DEG,
                                PHASE3_LINE_LOSS_DB, PHASE3_RANGES_KM, PHASE3_SOURCE_CAP_W,
                                PHASE3_WC175_RADIUS_M)

from validation._common import load_json

PHASE3_RANGES_M = [1e3 * k for k in PHASE3_RANGES_KM]     # slant ranges 15..24 km
BAND_W_M2 = PHASE3_BAND_W_M2                              # in-band power density window (s_lo, s_hi)
SOURCE_CAP_W = PHASE3_SOURCE_CAP_W
WC175_RADIUS_M = PHASE3_WC175_RADIUS_M

# power_w is the source budget the search may use (not limiting; required power is reported); distances_m is the
# placeholder the slant geometry ignores (Spec requires the field). sizing_objective min_power: the Phase 3 metric is the
# least source power that holds >= 80 % in band; the coverage objective with this unlimited power_w ranks settings by
# in-band share at any power and lets a fine settings search pick megawatt settings (validation/REGULAR_GREGORIAN.md).
PHASE3_FIXED = dict(power_w=1e9, distances_m=[PHASE3_RANGES_M[0]], freq_hz=PHASE3_FREQ_HZ,
                    line_loss_db=PHASE3_LINE_LOSS_DB, horn_input_radius_m=WC175_RADIUS_M,
                    s_lo=BAND_W_M2[0], s_hi=BAND_W_M2[1], coverage_target_pct=80.0,
                    sizing_objective="min_power")


def _fields(d):
    """Keep only the keys that are Spec fields."""
    return {k: v for k, v in d.items() if k in Spec.__dataclass_fields__}


def phase3_spec(antenna, validate=True, **over):
    """Spec of `antenna` with the fixed Phase 3 inputs and the slant envelope; `over` overrides any field.
    The default envelope is PHASE3_RANGES_M x PHASE3_ANGLES_DEG x PHASE3_HEADINGS_DEG."""
    sd = dict(PHASE3_FIXED, antenna=antenna, geometry="slant", slant_ranges_m=list(PHASE3_RANGES_M),
              slant_angles_deg=list(PHASE3_ANGLES_DEG), rectenna_headings_deg=list(PHASE3_HEADINGS_DEG))
    sd.update(over)
    spec = Spec(**_fields(sd))
    return spec.validate() if validate else spec


def spec_from_saved(design, validate=True, **over):
    """Spec of a saved design (a design.json path or its loaded dict) with `over` applied; keys that are not Spec
    fields (older saves) are dropped."""
    d = load_json(design) if isinstance(design, (str, bytes)) or hasattr(design, "__fspath__") else design
    spec = Spec(**_fields(dict(d["spec"], **over)))
    return spec.validate() if validate else spec
