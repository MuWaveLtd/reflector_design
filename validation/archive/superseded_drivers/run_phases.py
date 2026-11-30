"""Phase 2 / Phase 3 sizing runs (and the fixed-power 'study50kw'): every antenna model, least source power for >= 90 % of the rectenna in band
(25-35 W/m^2) at every range. Outputs go to designs/phase2_.../<antenna> and designs/phase3_.../<antenna>.

    python validation/run_phases.py [phase2|phase3 ...]
"""
import os, subprocess, sys, time, pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
WORKERS = int(os.environ.get("BEAMDESIGN_WORKERS", max(1, (os.cpu_count() or 2) - 1)))
ANTENNAS = ["offset", "offset_gregorian", "cassegrain", "cassegrain_vertex", "ring_focus"]
ALL7 = ANTENNAS + ["cassegrain_shaped", "offset_fanbeam"]
ALL8 = ALL7 + ["offset_cassegrain"]      # + the classical offset Cassegrain (Granet 2002)
P1 = dict(dist=["5", "7.5", "10", "12.5", "15", "17.5", "20", "22.5", "25"], unit="m", width="1", height=None, power="200",
          objective="coverage", dishes=["0.6", "0.7", "0.8", "0.9", "1.0", "1.2", "1.4", "1.6", "1.8", "2.0"])
P2 = dict(dist=["160"], unit="m", width="1", height="5", dishes=["1", "1.5", "2", "2.5", "3", "3.5", "4", "4.5", "5", "5.5", "6"],
          dishes_by={"offset_fanbeam": ["3", "4", "5", "6", "7", "8"]})
P3 = dict(alt=["55000", "60000", "65000", "70000", "75000"], off=["2"], unit="ft", off_unit="km", site="1300", width="1",
          height="25.5", dishes=["20", "25", "30", "35", "40", "45", "50"],
          dishes_by={"offset_fanbeam": ["35", "50", "60", "70", "80", "100"], "offset_gregorian": ["20", "25", "30", "35", "40"]})
PHASES = {
    # v4 (after the textbook-gap gauntlet): every antenna type, new options; see report/FINAL_DESIGNS_V4.md
    "p1v4": dict(P1, folder="designs/v4_phase1_1m_5-25m_200W", antennas=[a for a in ALL8 if a != "offset_fanbeam"]),
    "p1v4dm": dict(P1, folder="designs/v4_phase1_1m_5-25m_200W_dualmode_horn", horn_type="dual_mode",
                   antennas=["offset", "offset_gregorian", "cassegrain", "cassegrain_shaped"]),
    "p2v4": dict(P2, folder="designs/v4_phase2_1x5m_160m_ground", antennas=ALL8),
    "p2v4mp": dict(P2, folder="designs/v4_phase2_1x5m_160m_ground_reflection_3m_mounts", extra=["--multipath", "--tx-height", "3",
                   "--rx-height", "3", "--vertical-axis", "x"], antennas=["offset", "offset_fanbeam", "cassegrain"]),
    # Phase 3 dual reflectors with the subreflector fixed at its designed position (validated regime, see
    # report/PHYSICS_AUDIT.md)
    "p3ff": dict(P3, folder="designs/v4_phase3_fixed_focus_duals", extra=["--fixed-focus"],
                 antennas=["offset_gregorian", "offset_cassegrain", "cassegrain", "cassegrain_shaped"]),
    "p3v4": dict(P3, folder="designs/v4_phase3_1x25.5m_55-75kft_2km_site1300m",
                 antennas=["offset", "offset_fanbeam", "cassegrain", "offset_gregorian", "cassegrain_shaped", "offset_cassegrain"]),
    "phase2": dict(folder="designs/phase2_1x5m_100-150m", dist=["100", "110", "120", "130", "140", "150"], unit="m",
                   width="1", height="5", dishes=["0.5", "0.75", "1", "1.25", "1.5", "2", "2.5", "3", "3.5", "4", "4.5", "5"]),
    "phase3": dict(folder="designs/phase3_1x29m_50-75kft", dist=["50000", "55000", "60000", "65000", "70000", "75000"], unit="ft",
                   width="1", height="29", dishes=["5", "7.5", "10", "12.5", "15", "20", "25", "30", "35", "40", "50"]),
    # Phase 3 with the aircraft offset: level 1 x 25.5 m rectenna (long axis towards the transmitter), 55-75 kft,
    # 0-20 km ground offset, least power for >= 90 % in band at every case, per-design horn search
    "phase3slant": dict(folder="designs/phase3_slant_1x25.5m_55-75kft_0-20km", alt=["55000", "60000", "65000", "70000", "75000"],
                        off=["0", "2.5", "5", "7.5", "10", "12.5", "15", "17.5", "20"], unit="ft", off_unit="km",
                        width="1", height="25.5", dishes=["20", "25", "30", "35", "40", "50"]),
    # FINAL Phase 1: 200 W, 1 m square, 5-25 m, best coverage, per-design horn search, wider dish range
    "phase1final": dict(folder="designs/phase1_final_1m_5-25m_200W", dist=["5", "7.5", "10", "12.5", "15", "17.5", "20", "22.5", "25"],
                        unit="m", width="1", height=None, power="200", objective="coverage",
                        dishes=["0.5", "0.6", "0.7", "0.8", "0.9", "1.0", "1.1", "1.2", "1.4", "1.6", "1.8", "2.0"]),
    # Phase 1 again with the horn search widened to short horns (S up to 0.40, ~ the optimum-gain horn)
    "phase1short": dict(folder="designs/phase1_final_shorthorns_1m_5-25m_200W", dist=["5", "7.5", "10", "12.5", "15", "17.5", "20", "22.5", "25"],
                        unit="m", width="1", height=None, power="200", objective="coverage",
                        horn_s=["0.08", "0.12", "0.16", "0.20", "0.25", "0.30", "0.40"],
                        dishes=["0.5", "0.6", "0.7", "0.8", "0.9", "1.0", "1.1", "1.2", "1.4", "1.6", "1.8", "2.0"]),
    # Phase 2 at ground level: single 160 m range, 1 x 5 m rectenna facing the beam, least power for >= 90 % in band
    "phase2_160m": dict(folder="designs/phase2_1x5m_160m_ground", dist=["160"], unit="m", width="1", height="5",
                        dishes=["1", "1.5", "2", "2.5", "3", "3.5", "4", "4.5", "5", "5.5", "6"]),
    # Phase 3 final geometry at a fixed 50 kW source: best coverage per antenna (as the earlier 50 kW study)
    "phase3at50kw": dict(folder="designs/phase3_final_50kW_coverage", alt=["55000", "60000", "65000", "70000", "75000"],
                         off=["2"], unit="ft", off_unit="km", site="1300", width="1", height="25.5", power="50000",
                         objective="coverage", dishes=["20", "25", "30", "35", "40", "45", "50"]),
    # FINAL Phase 3: aircraft at 55-75 kft MSL, 2 km ground offset, transmitter site at 1300 m MSL, level 1 x 25.5 m
    # rectenna (long axis towards the transmitter), least power for >= 90 % in band at every altitude
    "phase3final": dict(folder="designs/phase3_final_1x25.5m_55-75kft_2km_site1300m", alt=["55000", "60000", "65000", "70000", "75000"],
                        off=["2"], unit="ft", off_unit="km", site="1300", width="1", height="25.5",
                        dishes=["20", "25", "30", "35", "40", "45", "50"]),
    # fixed 50 kW source, best coverage (not least power), 15.4-20 km, 20-35 m dishes, Phase 3 rectenna
    "study50kw": dict(folder="designs/study_15-20km_50kW", dist=["15.4", "16.4", "17.4", "18.4", "19.4", "20"], unit="km",
                      width="1", height="29", dishes=["20", "22.5", "25", "27.5", "30", "32.5", "35"],
                      power="50000", objective="coverage"),
}

if __name__ == "__main__":
    # args: phase names, optionally restricted as phase3:cassegrain,ring_focus
    for arg in (sys.argv[1:] or list(PHASES)):
        ph, _, only = arg.partition(":")
        c = PHASES[ph]
        for a in (only.split(",") if only else c.get("antennas", ANTENNAS)):
            t = time.time()
            out = ROOT / c["folder"] / a
            where = (["--altitude", *c["alt"], "--ground-offset", *c["off"], "--offset-unit", c["off_unit"],
                      "--site-altitude", c.get("site", "0")] if "alt" in c else ["--distance", *c["dist"]])
            rect = ["--rectenna-side", c["width"]] + (["--rectenna-height", c["height"]] if c.get("height") else [])
            dishes = c.get("dishes_by", {}).get(a, c["dishes"])
            extra = list(c.get("extra", [])) + (["--horn-type", c["horn_type"]] if c.get("horn_type") else [])
            cmd = [sys.executable, "-m", "beamdesign", "--power", c.get("power", "1e9"), "--freq", "5.79GHz", *where,
                   "--distance-unit", c["unit"], "--antenna", a, *rect,
                   "--objective", c.get("objective", "min_power"), "--target", "90", "--dishes", *dishes, "--workers", str(WORKERS),
                   "--out", str(out)] + (["--horn-s", *c["horn_s"]] if "horn_s" in c else []) + extra
            r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
            tail = (r.stdout + r.stderr).strip().splitlines()[-3:]
            print("%s %-18s %4.0fs rc=%d | %s" % (ph, a, time.time() - t, r.returncode, " / ".join(tail)), flush=True)
    print("ALL DONE")
