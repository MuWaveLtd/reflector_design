"""Shared fixed design inputs used by the CLI and engineering studies."""

PHASE3_FREQ_HZ = 5.8e9
PHASE3_LINE_LOSS_DB = 0.75
PHASE3_BAND_W_M2 = (25.0, 40.0)
PHASE3_SOURCE_CAP_W = 85e3
PHASE3_TARGET_PCT = 80.0
PHASE3_WC175_RADIUS_M = 0.022209
PHASE3_RANGES_KM = tuple(float(k) for k in range(15, 25))
PHASE3_ANGLES_DEG = (0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0)
PHASE3_HEADINGS_DEG = (0.0, 90.0)
