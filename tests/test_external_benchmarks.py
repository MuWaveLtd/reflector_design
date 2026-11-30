"""Fast external benchmarks (each < ~10 s), pinned to the published values, so a change that breaks agreement with
measurements or other solvers fails here. The full sets (slow cases, plots) are run by
validation/{nearfield_benchmarks2, reflector_benchmarks2, horn_xp_benchmarks}.py; verdicts in validation/BENCHMARKS.md.
"""
import os, unittest

import pytest

pytestmark = pytest.mark.slow


class NearField(unittest.TestCase):
    def test_jpl_dualmode_horn_link(self):
        """Dickinson & Brown 1975 (measured): 0.57 m dual-mode horn, 2.45 GHz, 630 W, rectenna at 1.70 m."""
        from reflector_design.validation.nearfield_benchmarks2 import jpl_horn
        m = jpl_horn()["model"]["xpol_min_alpha"]["uniform_phase"]
        self.assertAlmostEqual(m["axial_peak_mW_cm2"] / 1100.0, 1.0, delta=0.10)      # ~1100 mW/cm^2 at ~0.5 m
        self.assertAlmostEqual(m["collection_0p570m"], 0.96, delta=0.01)
        for r, v in m["profile_dB"].items():                                          # Fig. 15 Gaussian fit, to -14 dB
            self.assertAlmostEqual(v["phi_avg"], v["fit_dB"], delta=0.4, msg=r)

    def test_goldstone_26m_cuts(self):
        """Dickinson 1975 (measured): DSS-13 26 m at 2.388 GHz, 1.54 km; azimuth widths at -1/-3/-6 dB."""
        from reflector_design.validation.nearfield_benchmarks2 import goldstone
        cases = goldstone()["model"]["cases"]
        c = next(c for c in cases if c["taper_power"] == 2 and c["edge_dB"] == -12 and c["blockage_radius_m"] == 0.0)
        for lev, meas in ((-1, 0.22), (-3, 0.37), (-6, 0.545)):
            self.assertAlmostEqual(c["widths_deg"][lev], meas, delta=0.03, msg=lev)

    def test_vaquero_lens_focal_shift(self):
        """Vaquero 2021 (CST + measured): 120 mm lens at 28 GHz focused at 150 mm; peak 125.6 (CST) / 130 mm (meas),
        z origin ambiguous by +-10 mm."""
        from reflector_design.validation.nearfield_benchmarks2 import vaquero
        a = vaquero()["model"]["axial_mm"]["horn15dBi_at_100mm"]
        self.assertTrue(120.0 <= a["z_peak"] <= 140.0, a)
        self.assertTrue(75.0 <= a["dof_3dB"] <= 95.0, a)                              # 80 (CST) / 85 (meas)


class Reflector(unittest.TestCase):
    def test_terada_cp_squint(self):
        """Terada 1995 (GRASP7 PO): 18.8 lambda offset paraboloid, RHCP-LHCP separation 0.686 (formula) / 0.700 deg;
        linear-pol squint of a 6 lambda dish -0.45 deg."""
        from reflector_design.validation.reflector_benchmarks2 import terada_squint
        m = terada_squint()["model"]
        self.assertAlmostEqual(m["separation_peaks_deg"], 0.686, delta=0.02)
        self.assertAlmostEqual(m["lp_6lambda"]["x"]["peak_deg"], -0.45, delta=0.02)
        self.assertAlmostEqual(m["cp"]["lhcp"]["peak_dBi"], 33.88, delta=0.05)


class Horn(unittest.TestCase):
    def test_bharat_dualmode_feko(self):
        """Mhaske 2022 (FEKO): BHARAT 1420 MHz dual-mode horn. H-plane widths and gain agree; the E-plane sidelobe
        region (-10 to -30 dB) does not (rim/outer-wall diffraction not modelled), so it is not pinned."""
        from reflector_design.validation.horn_xp_benchmarks import bharat
        r = bharat()
        m = r["model"] if "model" in r else r
        self.assertAlmostEqual(m["hpbw_H"], 17.7, delta=0.5)
        self.assertAlmostEqual(m["bw10_H"], 31.8, delta=0.5)
        self.assertAlmostEqual(m["gain_dbi"], 20.6, delta=0.4)



PYPO = os.path.isdir(os.environ.get("PYPO_SRC", r"D:\PyPO-src\src"))


@pytest.mark.pypo
@unittest.skipUnless(PYPO, "PyPO not built (set PYPO_SRC to its src folder)")
class PyPOCrossCheck(unittest.TestCase):
    def test_offset_cassegrain_tenth_scale(self):
        """Independent PO code (PyPO) on the recommended 35 m offset Cassegrain at 1/10 scale, 75 kft sub setting:
        same feed field, independent sub/main currents and radiation. Agreed to 0.5 % rms (0.07 % at 1/4 scale)."""
        from reflector_design.validation.pypo_crosscheck import main
        c = main(0.1, [21652.6], write=False)["cases"][0]
        self.assertLess(c["pypo_vs_beamdesign_PO"]["rms_diff_pct"], 1.0)
        self.assertAlmostEqual(c["pypo_vs_beamdesign_PO"]["mean_ratio"], 1.0, delta=0.01)
        self.assertAlmostEqual(c["source_power_ratio_pypo_over_bd"], 1.0, delta=0.002)

    def test_phase1_gregorian_po_optimised_20m(self):
        """Phase 1, full scale: the 0.7 m Gregorian at its PO-optimised 20 m sub setting, ellipsoid sub in PyPO.
        PO optimiser 92 % in band; PyPO 91 %, 0.77 % rms from the package PO."""
        from reflector_design.validation.pypo_phase1 import run, po_settings
        rows = run("designs/req_oct8/p1_200W_20m", po_settings("validation/phase1_dual_po_req20m.log"))[3]
        self.assertLess(rows[0]["pypo_vs_package_rms_pct"], 1.5)
        self.assertAlmostEqual(rows[0]["pypo"]["inband_pct"], 92.0, delta=3.0)

    def test_phase1_single_horn_near_field(self):
        """Phase 1 offset single (0.8 m, dual-mode horn): PyPO and the package PO with the horn's mouth currents agree
        (< 2 % rms); the far-field point feed overstates 10 m coverage (98 % vs 78 % in band)."""
        from reflector_design.validation.pypo_phase1 import run, DESIGNS
        rows = {r["range_m"]: r for r in run(DESIGNS["offset single, dual-mode horn"])[3]}
        self.assertLess(max(r["pypo_vs_package_rms_pct"] for r in rows.values()), 2.0)
        r = rows[10.0]
        self.assertGreater(r["package_po_farfield_feed"]["inband_pct"] - r["pypo"]["inband_pct"], 10.0)


class CanonicalPO(unittest.TestCase):
    """validation/pypo_canonical.py (Tier A, PYPO_BENCHMARKS_2.md): our PO against closed forms, no PyPO needed."""

    def test_uniform_aperture_on_axis_exact(self):
        """M-only uniform circular aperture (30 lambda radius): on-axis E_x = E0 [e^{-jkz} - (z/R_a) e^{-jkR_a}]
        (Osterberg & Smith 1961), 0.04-3 a^2/lambda. Measured: 0.06 % rms, 0.64 % max (away from the nulls)."""
        import math
        import numpy as np
        from reflector_design.beamdesign import em
        from reflector_design.validation import pypo_canonical as pc
        em.set_frequency(pc.FREQ)
        lam, k = em.cfg.lam, em.cfg.k
        a = 30 * lam
        z = np.linspace(0.04, 3.0, 200) * a * a / lam
        one = lambda x, y: np.stack([np.ones_like(x), 0 * x, 0 * x], -1).astype(complex)
        E, area = pc.ours_disc(a, lam / 8, one, pc.axis_points(z))
        Ra = np.sqrt(z * z + a * a)
        st = pc.stats(E[:, 0], np.exp(-1j * k * z) - z / Ra * np.exp(-1j * k * Ra))
        self.assertAlmostEqual(area / (math.pi * a * a), 1.0, delta=1e-4)
        self.assertLess(st["rms_dev_pct"], 0.2)
        self.assertLess(st["max_abs_dev_pct"], 1.0)

    def test_truncated_gaussian_efficiency_milligan(self):
        """Milligan Eq. 4-87 against its own Table 4-29 (independent tabulation) and our aperture_efficiency on the
        same distribution: spillover x taper = 2 (1 - e^-rho)^2 / rho."""
        import math
        from reflector_design.beamdesign.geometries import common
        from reflector_design.validation.pypo_canonical import TABLE_4_29
        for taper_db, atl_tab in TABLE_4_29:
            rho = taper_db / 8.686
            atl = 2 * (1 - math.exp(-rho)) ** 2 / (rho * (1 - math.exp(-2 * rho)))
            self.assertAlmostEqual(-10 * math.log10(atl), atl_tab, delta=0.006, msg=taper_db)
            a, n = 1.0, 2000
            w0 = a / math.sqrt(rho)
            A0 = math.sqrt(2 / (math.pi * w0 * w0))
            rays = [((i + 0.5) * a / n, A0 * math.exp(-((i + 0.5) * a / n / w0) ** 2) * (i + 0.5) * (a / n) ** 2) for i in range(n)]
            self.assertAlmostEqual(common.aperture_efficiency(rays, 2 * a), atl * (1 - math.exp(-2 * rho)), delta=1e-5)


@unittest.skipUnless(PYPO, "PyPO not built (set PYPO_SRC to its src folder)")
class PyPOCanonical(unittest.TestCase):
    """Tier A three-way checks with PyPO (validation/pypo_canonical.py; ~15 s each on 4 threads)."""

    def test_uniform_aperture_on_axis(self):
        """PyPO's own disc (lims_u = [0, a]; runPO's trapezoid u weights make that radius a) vs the exact on-axis
        field: measured 0.12 % rms; 9 maxima / 9 minima at the exact positions (<= 0.03 %)."""
        from reflector_design.validation import pypo_canonical as pc
        r = pc.case_A1(pc.setup())
        self.assertLess(r["pypo_vs_exact"]["rms_dev_pct"], 0.3)
        self.assertLess(r["extrema_position_err_pct"]["pypo_min"], 0.1)
        self.assertLess(r["ours_vs_exact"]["rms_dev_pct"], 0.2)
        self.assertGreater(r["pypo_shrunk_disc"]["vs_exact"]["rms_dev_pct"], 2.0)      # the edge-weight convention

    def test_focal_shift_N1(self):
        """Uniform aperture focused at F, Fresnel number 1: the on-axis peak sits at 0.598 F (focal shift); both codes
        within 0.05 % of the exact on-axis integral's peak position and 0.1 % of its value."""
        from reflector_design.validation import pypo_canonical as pc
        r = pc.case_A3(pc.setup(), 1.0)
        for code in ("pypo", "ours"):
            self.assertAlmostEqual(r["peak_z_over_F"][code], r["peak_z_over_F"]["exact"], delta=5e-4)
            self.assertAlmostEqual(r["peak_density_rel_exact"][code], 1.0, delta=1e-3)
        self.assertAlmostEqual(r["peak_z_over_F"]["exact"], 0.598, delta=0.002)


class NASA34m(unittest.TestCase):
    """Imbriale, Large Antennas of the DSN, Fig. 7-10: JPL 29-dBi horn at r = 6.6 m about Z_PC 138.9 cm."""

    def test_29dbi_horn_at_6p6m(self):
        import numpy as np
        from reflector_design.validation.nasa34m_benchmark import aperture, sphere_field, eff_curve, level, directivity
        th = np.concatenate([np.arange(0, 20, 0.05), np.arange(20, 90.01, 0.5)])
        U = sphere_field(aperture(0.483 / 2), 6.6, 1.389, th)
        self.assertAlmostEqual(level(th, U, 10.4), -23.6, delta=1.2)          # read -23.6 dB at 10.4 deg
        self.assertAlmostEqual(float(eff_curve(th, U, [10.4])[0]), 0.965, delta=0.005)
        self.assertAlmostEqual(directivity(0.483 / 2), 29.0, delta=1.0)       # nominal 29 dBi
