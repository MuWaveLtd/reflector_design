"""Fast checks of the independent PO subreflector validation tool (validation/po_subreflector.py)."""
import math
import pathlib
import sys


sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "validation"))
import po_subreflector as po  # noqa: E402


def setup_module():
    po.em.set_frequency(po.FREQ)


def test_kernel_matches_hertzian_dipole():
    r = po.check_dipole()
    assert r["errE"] < 1e-9 and r["errH"] < 1e-9 and r["errM"] < 1e-9
    assert abs(r["power_ratio"] - 1) < 1e-4


def test_flat_plate_energy_conservation():
    """PO reflected power from a 6-lambda disk equals the incident power to < 1 %, near and far hemispheres agree."""
    fp = po.feed(32.0, 22.0, 0.08)
    row = po.check_plate(fp, 3.0, 4.8, models=("ff0",), far_n=(40, 96))[0]
    assert abs(row["pinc"] / row["go"] - 1) < 1e-3          # incident flux = GO cone power
    assert abs(row["far"] / row["pinc"] - 1) < 0.01         # reflected = incident (edge diffraction < 1 %)
    assert abs(row["near"] / row["far"] - 1) < 2e-3         # flux conserved between near and far hemispheres


def test_prime_focus_po_equals_aperture_integration():
    eta_po, eta_go = po.check_prime_focus(D=1.0, h_main=po.em.cfg.lam / 2.5)
    assert abs(10 * math.log10(eta_go / eta_po)) < 0.01


def test_offset_gregorian_phase1_diffraction_below_table84():
    """Phase 1 offset Gregorian (0.9 m, horn 32/22/0.08), coarse but converged mesh (V3: lambda/8 and lambda/16
    agree to 1e-6): the PO incident power equals the GO cone power, the PO power reaching the main dish is
    0.1-0.35 dB below GO, and the PO boresight gain loss is positive but below the Table 8-4 value the code adds."""
    lam = po.em.cfg.lam
    c = po.og_case((32.0, 22.0, 0.08), h_sub=lam / 8, h_main=lam / 2, models=("ff0",), senses=(1,), cone=False)
    r = c["res"][("ff0", 1)]
    assert abs(r["p_sub"] / c["go_frac"] - 1) < 1e-3
    power_db = 10 * math.log10(c["go_frac"] / r["p_main"])
    gain_db = 10 * math.log10(c["go_eta"] / r["eta_co"])
    assert 0.1 < power_db < 0.35
    assert 0.05 < gain_db < c["t84"]["loss_db"]
    assert r["xpd_db"] > 40
