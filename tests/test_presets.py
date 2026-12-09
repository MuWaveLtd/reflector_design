from beamdesign.__main__ import PHASE3 as CLI_PHASE3
from beamdesign.presets import (PHASE3_ANGLES_DEG, PHASE3_BAND_W_M2, PHASE3_FREQ_HZ, PHASE3_HEADINGS_DEG,
                                PHASE3_LINE_LOSS_DB, PHASE3_RANGES_KM, PHASE3_SOURCE_CAP_W,
                                PHASE3_TARGET_PCT, PHASE3_WC175_RADIUS_M)
from validation._specs import PHASE3_FIXED


def test_phase3_cli_and_validation_share_fixed_inputs():
    assert CLI_PHASE3["freq"] == PHASE3_FREQ_HZ
    assert CLI_PHASE3["line_loss"] == PHASE3_LINE_LOSS_DB
    assert CLI_PHASE3["band"] == list(PHASE3_BAND_W_M2)
    assert CLI_PHASE3["power"] == PHASE3_SOURCE_CAP_W
    assert CLI_PHASE3["target"] == PHASE3_TARGET_PCT
    assert CLI_PHASE3["horn_input_radius"] == PHASE3_WC175_RADIUS_M
    assert CLI_PHASE3["slant_range"] == list(PHASE3_RANGES_KM)
    assert CLI_PHASE3["slant_angle"] == list(PHASE3_ANGLES_DEG)
    assert CLI_PHASE3["headings"] == list(PHASE3_HEADINGS_DEG)
    assert PHASE3_FIXED["freq_hz"] == PHASE3_FREQ_HZ
    assert PHASE3_FIXED["line_loss_db"] == PHASE3_LINE_LOSS_DB
    assert PHASE3_FIXED["horn_input_radius_m"] == PHASE3_WC175_RADIUS_M
