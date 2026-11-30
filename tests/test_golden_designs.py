"""Golden design results: re-evaluate reference designs (their saved dish, horn and geometry choice) and compare the
operating table with tests/golden_designs.json, so a change anywhere in the physics or the search that moves a
design's power or coverage fails here instead of passing silently.

This file is the safety net of the refactor (report/archive/REFACTOR_PLAN.md, task T0 and §7 "Blockers fixed" item 1): a pure
refactor must reproduce every golden bit for bit (floats to REL, settings and in-band exactly, row-key order exactly).
It covers every reflector type through four kinds of golden (one parametrised test per golden, id = key):

  1. evaluate        the type module's evaluate() on the saved design (refine=True for offset Gregorian/Cassegrain,
                     the final-design search), keyed by the design folder.
  2. sizing path     offset Gregorian/Cassegrain again with refine=False: the coarse sub-move search the designer runs
                     on every candidate while sizing (designer._eval_job), keyed "<folder> refine=False".
  3. finalise        designer.evaluate_existing -> finalise on two fast designs: operating rows with the columns finalise
                     adds, a fingerprint of the beam/map/profile entries, the HFSS variables and the design.json key set,
                     keyed "finalise <folder>". This is what the writer, the GUI and the HFSS sheets consume.
  4. export          the Phase 3 CSV export (validation/phase3_csv_export), keyed "export".

Per row the golden keeps every scalar column (settings such as horn_slide_mm, feed_slide_mm, sub_dx_mm/sub_dz_mm,
dz_sub_mm/dz_feed_mm; inband_pct, source_W, rectenna_W, s_min, s_max; the slant-geometry columns) in the row's own
order, and per design the ordered list of row keys (beam/map/profile entries excluded: the finalise golden
fingerprints them). List/dict columns (footprint, panel_footprints, panels) are checked for presence and order only.

    python tests/test_golden_designs.py --update      (after an intended change: rewrite the golden file; prints
                                                       each golden's evaluation time)
    python tests/test_golden_designs.py --tolerance-baseline   (rewrite tests/tolerance_baseline_compare35_oc.json)

Runtime of each golden: report/archive/REFACTOR_STATUS.md (whole file ~1 min; `-n auto` / `-k <folder>` work).
"""
import json, os, sys, time

import pytest

import numpy as np

from reflector_design.beamdesign import designer, em
from reflector_design.tests.helpers import ROOT, load_design
from reflector_design.beamdesign import horn
from reflector_design.beamdesign.spec import Spec
from reflector_design.beamdesign.nearfield import Rectenna

GOLDEN = os.path.join(ROOT, "tests", "golden_designs.json")
TOL_BASELINE = os.path.join(ROOT, "tests", "tolerance_baseline_compare35_oc.json")
P1 = "designs/phase1_final_1m_5-25m_200W/"
MP = "designs/v4_phase2_1x5m_160m_ground_reflection_3m_mounts/"
DESIGNS = ["designs/req_oct8/p1_200W_20m",                         # small offset Gregorian, 2-D sub search
           "designs/compare35_newphysics/offset_cassegrain",       # recommended Phase 3 design
           "designs/compare35_newphysics/cassegrain",              # axisymmetric, blockage, 1-D sub search
           "designs/compare35_newphysics/offset_gregorian",        # concave sub, long dual-mode horn
           P1 + "offset",                                          # single offset dish, horn slide per range
           P1 + "ring_focus",                                      # ring focus, sub and feed moves
           P1 + "cassegrain_vertex",                               # vertex-fed axisymmetric Cassegrain
           "designs/v4_phase1_1m_5-25m_200W/cassegrain_shaped",    # dual-shaped synthesis
           "designs/v4_phase2_1x5m_160m_ground/offset_fanbeam",    # elliptical fan beam, multipath off
           "designs/compare35_newphysics/ring_focus",              # ring focus in the slant (altitude/offset) geometry
           MP + "offset_fanbeam",                                  # fan beam with the ground reflection (multipath)
           MP + "cassegrain"]                                      # axisymmetric with the ground reflection
SIZING_TYPES = ("offset_gregorian", "offset_cassegrain")           # types whose evaluate() takes refine=
FINALISE = [P1 + "offset", P1 + "cassegrain_vertex"]               # fast designs for the finalise golden
EXPORT = "designs/tradeoff_25-40/offset_cassegrain_refocus_35m"    # the design the delivered Phase 3 CSVs came from
REL = 1e-5     # the code is deterministic; this only allows for last-bit differences between BLAS builds
# columns compared exactly: the chosen mechanical settings and the coverage they give (a setting found one grid step
# away is a different design even if its power is within REL)
EXACT = {"horn_slide_mm", "feed_slide_mm", "sub_dx_mm", "sub_dz_mm", "dz_sub_mm", "dz_feed_mm", "clear_of_beams",
         "inband_pct", "inband_if_not_aimed_pct"}


def _is_array(k):
    """Row entries that are a whole beam, map or radial profile (finalise only), not table columns."""
    return k in ("beam", "map") or k.startswith("profile_")


def _plain(x):
    """JSON round trip: tuples -> lists, numpy scalars -> Python, so computed and stored values compare alike."""
    return json.loads(json.dumps(x, default=lambda o: o.item()))


def _load(folder):
    return json.load(open(os.path.join(ROOT, folder, "design.json"), encoding="utf-8"))


def _row_keys(row):
    return [k for k in row if not _is_array(k)]


def _columns(row):
    return {k: v for k, v in row.items() if not _is_array(k) and not isinstance(v, (list, dict, tuple))}


def evaluate(folder, refine=None):
    """The type module's evaluate() on the saved design. refine=None: refine=True for offset Gregorian/Cassegrain
    (as before T0) and the module default otherwise; refine=False: the designer's sizing path."""
    spec, geo, fp, info = load_design(folder)
    kw = dict(refine=True if refine is None else refine) if spec.antenna in SIZING_TYPES else {}
    ev = designer._module(spec).evaluate(spec, geo, fp, info, **kw)
    p = designer.power_need(spec, ev["rows"])
    return _plain(dict(required_source_W=p["required_source_W"], eta=ev["eta"], row_keys=_row_keys(ev["rows"][0]),
                       rows=[_columns(r) for r in ev["rows"]]))


def _grid_print(m):
    """Compact fingerprint of a density map {x_m, y_m, S_W_m2}: shape, extent, sum and peak."""
    S = np.asarray(m["S_W_m2"], float)
    return dict(shape=list(S.shape), x=[m["x_m"][0], m["x_m"][-1]], y=[m["y_m"][0], m["y_m"][-1]],
                sum=float(S.sum()), max=float(S.max()))


def finalise_golden(folder):
    """designer.evaluate_existing (-> finalise, the full design output) on a saved design: operating rows with
    every finalise column, beam metrics, map/profile fingerprints, HFSS variables and the design.json key set
    (elapsed_s dropped: it varies run to run)."""
    horn.use_physics("full")
    out = designer.evaluate_existing(_load(folder))
    rows = []
    for r in out["operating"]:
        row = dict(_columns(r), beam=r["beam"], map=_grid_print(r["map"]), map_wide=_grid_print(r["map"]["wide"]))
        if "profile_W_m2" in r:                    # axisymmetric types carry a radial profile
            row["profile"] = dict(n=len(r["profile_W_m2"]), rho_max=r["profile_rho_m"][-1],
                                  sum=float(np.sum(r["profile_W_m2"])), max=float(np.max(r["profile_W_m2"])))
        rows.append(row)
    return _plain(dict(design_keys=sorted(k for k in out if k != "elapsed_s"), row_keys=_row_keys(out["operating"][0]),
                       required_source_W=out["performance"]["required_source_W"], rows=rows,
                       hfss_variables=out["hfss"]["variables"]))


# Physics-option goldens (T3b): saved designs re-evaluated with a spec override. They pin that each option does what
# it should: the WC175 input guide (44.418 mm diameter) changes the horn BUILD geometry only (same operating rows as the
# OC refine=False golden), and a forced 3.5 m sub on a 35 m shaped Cassegrain replaces the equal-blockage sizing.
# The regular Gregorian (added 10 Nov 2026, report/REFACTOR_CHANGES.md) is pinned the same way, on the saved 35 m
# Cassegrain's spec and horn with an equal-blockage ellipsoidal sub.
OPTION_GOLDENS = {   # key: (folder, spec overrides, choice or None)
    "wc175 designs/compare35_newphysics/offset_cassegrain":
        ("designs/compare35_newphysics/offset_cassegrain", dict(horn_input_radius_m=0.022209), None),
    "shaped35 sub3.5 designs/compare35_newphysics/cassegrain":
        ("designs/compare35_newphysics/cassegrain", dict(antenna="cassegrain_shaped", sub_diameter_m=3.5),
         (38.0, 16.0, 0.12, 3.0)),
    "gregorian designs/compare35_newphysics/cassegrain":           # the regular Gregorian on the 35 m Cassegrain's spec
        ("designs/compare35_newphysics/cassegrain", dict(antenna="gregorian"), ("equal_blockage",)),
}


def evaluate_with(folder, overrides, choice=None):
    """evaluate() of a saved design with spec overrides (the T3b physics options); also pins the horn build geometry
    (mm_step=False: the full mode-matching step of the compare35 dual-mode horn takes ~20 min)."""
    import warnings
    d = _load(folder)
    sd = dict(d["spec"])
    sd.update(overrides)
    spec = Spec(**{k: v for k, v in sd.items() if k in Spec.__dataclass_fields__}).validate()
    em.set_frequency(spec.freq_hz)
    horn.use_physics("full")
    horn.use(spec.horn_type, spec.feed_model or "analytic", spec.horn_input_radius_m)
    try:
        geo, fp, info = designer._build(spec, d["dish_diameter_m"], tuple(choice or d["choice"]))
        kw = dict(refine=False) if spec.antenna in SIZING_TYPES else {}
        ev = designer._module(spec).evaluate(spec, geo, fp, info, **kw)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")            # WC175 also passes TM01 at 5.8 GHz; horn.py warns about it
            hg = horn.horn_geometry(fp, mm_step=False)
    finally:
        horn.use(spec.horn_type)                       # do not leak the guide into later goldens
    p = designer.power_need(spec, ev["rows"])
    return _plain(dict(required_source_W=p["required_source_W"], eta=ev["eta"], row_keys=_row_keys(ev["rows"][0]),
                       rows=[_columns(r) for r in ev["rows"]],
                       horn={k: hg[k] for k in ("waveguide_radius", "waveguide_length", "flare_length", "aperture_radius")},
                       sub_diameter=getattr(geo, "Ds_phys", None)))


def goldens():
    """{golden key: function computing it}, in a fixed order (the golden file is written in this order)."""
    g = {f: (lambda f=f: evaluate(f)) for f in DESIGNS}
    g.update({f + " refine=False": (lambda f=f: evaluate(f, refine=False)) for f in DESIGNS
              if os.path.exists(os.path.join(ROOT, f, "design.json")) and _load(f)["spec"]["antenna"] in SIZING_TYPES})
    g.update({"finalise " + f: (lambda f=f: finalise_golden(f)) for f in FINALISE})
    g.update({k: (lambda v=v: evaluate_with(*v)) for k, v in OPTION_GOLDENS.items()})
    return g


def export_checks():
    """The Phase 3 CSV export at a 1 m cell (same grid extent rule, same physics): grid size and the check values the
    receiving team recomputes. The grid's auto half-width and the densities are what shifted silently before."""
    import tempfile
    from reflector_design.validation import phase3_csv_export
    with tempfile.TemporaryDirectory() as out:
        argv = sys.argv
        sys.argv = ["x", os.path.join(ROOT, EXPORT), out, "auto", "1.0"]
        try:
            phase3_csv_export.main()
        finally:
            sys.argv = argv
        cv = json.load(open(os.path.join(out, "check_values.json")))["files"]
    return {f: dict(rows=v["file"]["data_rows"], peak_W_m2=v["peak_W_m2"], radius_mean_m=v["minus_3dB"]["radius_mean_m"],
                    grid_power_W=v["grid_power_W"]) for f, v in cv.items()}


def tolerance_baseline():
    """The T5 tolerance baseline (REFACTOR_PLAN §4 T5: "same seed: reduced-N tolerance JSON on compare35 OC matches
    pre-refactor to 1e-6"). Produced on refactor/T0 (code = refactor/integration 17ca4ba) by
    validation.tolerance_study.main(<temporary copy of designs/compare35_newphysics/offset_cassegrain>) with the module
    constants N_MC = 4 and N_COMBINED = 4 (script defaults 40 and 100) and everything else as in the script, including
    its own fixed seeds np.random.default_rng(1) (main surface), (2) (sub surface), (3) (combined). The folder is
    copied because main() writes tolerances.json next to design.json. Not run by the tests (~2.5 min); T5 compares
    its ported study against this file."""
    import shutil, tempfile
    from reflector_design.validation import tolerance_study as ts
    with tempfile.TemporaryDirectory() as tmp:
        shutil.copy(os.path.join(ROOT, "designs/compare35_newphysics/offset_cassegrain/design.json"), tmp)
        ts.N_MC, ts.N_COMBINED = 4, 4
        out = ts.main(tmp)
    out["design"] = "designs/compare35_newphysics/offset_cassegrain"
    out["baseline_note"] = ("validation.tolerance_study.main with N_MC=4, N_COMBINED=4, the script's seeds 1/2/3; "
                            "see tests/test_golden_designs.py tolerance_baseline()")
    json.dump(_plain(out), open(TOL_BASELINE, "w"), indent=1)


def check(got, ref, path):
    """Recursive comparison: dict key order exact, list lengths exact, floats to REL except the EXACT columns,
    everything else (strings, bools, ints) exactly."""
    if isinstance(ref, dict):
        assert list(got) == list(ref), path
        for k in ref:
            check(got[k], ref[k], path + "/" + k)
    elif isinstance(ref, list):
        assert len(got) == len(ref), path
        for i, (g, r) in enumerate(zip(got, ref)):
            check(g, r, "%s/%d" % (path, i))
    elif isinstance(ref, float) and path.rsplit("/", 1)[-1] not in EXACT:
        assert abs(got - ref) <= REL * abs(ref) + 1e-12, "%s: %r != %r" % (path, got, ref)
    else:
        assert got == ref, path


_GOLDENS = goldens()


@pytest.mark.slow
@pytest.mark.parametrize("key", list(_GOLDENS))
def test_design_unchanged(key, golden_design):
    folder = key.split(" ")[-1] if key.startswith("finalise") else key.split(" refine=False")[0]
    if key not in OPTION_GOLDENS:
        golden_design(folder)
    else:
        golden_design(OPTION_GOLDENS[key][0])
    with open(GOLDEN) as fh:
        gold = json.load(fh)
    check(_GOLDENS[key](), gold[key], key)


@pytest.mark.slow
def test_export_unchanged(golden_design):
    golden_design(EXPORT)
    with open(GOLDEN) as fh:
        ref = json.load(fh)["export"]
    got = export_checks()
    assert sorted(got) == sorted(ref)
    for f in ref:
        assert got[f]["rows"] == ref[f]["rows"], f                                  # grid extent
        for k in ("peak_W_m2", "radius_mean_m", "grid_power_W"):                    # 3-decimal values in the files
            assert abs(got[f][k] - ref[f][k]) <= max(2e-3, 1e-5 * abs(ref[f][k])), (f, k)


def test_soft_coverage_target_rank():
    """Hard target: a setting that meets 80 % beats one 0.17 points short at half the power. Soft target
    (1.25 % of power per point): the near miss wins, and a setting that meets is ranked by its power alone."""
    r = Rectenna(target=0.80)
    meets = dict(f_band=0.80, p_horn=116e3, meets=True, p_rect=1.0)
    near = dict(f_band=0.7983, p_horn=45.9e3, meets=False, p_rect=1.0)
    assert r.rank(meets) > r.rank(near)
    r.shortfall_penalty = 1.25
    assert r.rank(near) > r.rank(meets)
    assert r.rank(meets) == (1, -116e3, 0.0)
    assert -r.rank(near)[1] == pytest.approx(45.9e3 * (1 + 0.0125 * 0.17), abs=5e-4)


if __name__ == "__main__":
    if "--update" in sys.argv:
        g = {}
        for key, fn in goldens().items():
            t = time.time()
            g[key] = fn()
            print("    %-84s %5.1f" % (key, time.time() - t), flush=True)
        t = time.time()
        g["export"] = export_checks()
        print("    %-84s %5.1f" % ("export (5 CSVs at 1 m)", time.time() - t))
        json.dump(g, open(GOLDEN, "w"), indent=1)
        print("wrote", GOLDEN)
    elif "--tolerance-baseline" in sys.argv:
        tolerance_baseline()
        print("wrote", TOL_BASELINE)
    else:
        sys.exit(pytest.main([__file__, "-q"]))
