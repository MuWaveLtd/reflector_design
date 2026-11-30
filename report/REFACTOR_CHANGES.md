# Refactor changes that move results

The only place golden changes are explained (report/PROJECT_INSTRUCTIONS.md §5, REFACTOR_PLAN §3). Each entry: what
changed, why, the before/after of every golden, and the evidence that the new value is the right one. The coordinator
is the only writer of `tests/golden_designs.json`; every entry below has been applied on refactor/integration.

## Summary

The refactor (tasks T0-T10, October 2026) changed the stored goldens (`tests/golden_designs.json`) three times; every
other task was a pure refactor that reproduced every golden bit for bit (floats to REL 1e-5, settings and in-band
exact, row-key order exact).

| When | Commit | Golden change | Required power moved | Reason |
|---|---|---|---|---|
| T0 | 5d94612 | regenerated from the unchanged code with more designs and fields (17 design goldens: 12 designs, 3 refine=False, 2 finalise; plus the export) | none: the previous fields reproduced with 0 mismatches; two `--update` runs byte-identical | safety net for every type before the refactor |
| T2e | 63fb6f7 | 5 subtests updated (compare35 cassegrain, P1 ring focus, P1 vertex, v4 shaped, finalise vertex) | compare35 cassegrain 78749.0 -> 78748.8 W (-0.00025 %), compare35 ring 222911.2 -> 222911.3 W (+0.00004 %); all others 0 | exact-radius axisymmetric scoring removes the old profile-interpolation error (O(h^2), evidence below) |
| T3b | c08c7db | 2 goldens added (WC175 guide on the compare35 OC; 35 m shaped with a 3.5 m sub) | none (existing goldens unchanged) | pin the new physics options |

Not changed: `settings_search` stays `"coarse"` by default (REFACTOR_PLAN open decision 2 allowed a switch to
`"refine"` after T6 with a golden update; it was not made), so T6, T6b, T7, T8 and T9 left every golden unchanged.
Dense-search results (T6b, T7) are checked against `designs/slant_scan/dense.json`, not against goldens.

## T0 — golden safety net (branch refactor/T0, commit 5d94612)

`tests/test_golden_designs.py` was extended from 4 designs to every reflector type before any code moved: offset,
ring focus (1 m and 35 m slant), vertex Cassegrain, shaped Cassegrain, fan beam with and without ground reflection,
multipath Cassegrain; OG/OC and the P1 OG also with refine=False; finalise-level goldens on the P1 offset and vertex
(finalise columns, beam metrics, map/profile fingerprints, HFSS variables, design.json key set); the Phase 3 CSV
export. Each row now stores every scalar column and the ordered row-key list (before: only `range_m`, `source_W`,
`inband_pct`). The file was regenerated from the unchanged code: every previously stored field was reproduced with
0 mismatches and two `--update` runs were byte-identical, so no result moved. Gate: 3 passed, 22 subtests, 56.5 /
57.5 / 57.6 s over three runs (the golden file takes ~57 s since T0, not the 22-27 s quoted before).

## T2e — one scoring contract, one loss-item builder, one eta path (branch refactor/T2e)

### What changed

1. **Scoring (REFACTOR_PLAN §7 "one scoring contract").** Every field is scored by `core.Field.score`:
   `values(case)` at every rectenna cell and `guard(case)` at the guard points feed one `Rectenna.eval_values`
   call. `core.AxisymField` now evaluates the radial Hankel form (`nearfield.density_profile`, the Fresnel integral
   of Milligan Eq. 2-21) at the **exact beam-plane radius of every cell** and at the **same planar guard points as
   `PlanarField`** (`Rectenna.guard_points`). Before, it sampled the profile on `Rectenna.rhos` (step = rectenna
   side / 100, panels / 400) and interpolated linearly to the cells (`Rectenna.eval_profile`), and the guard was a
   separate 40-point radial profile (`common.axisym_guard`). Removed: the `exact` flag and the interpolating branch of
   `AxisymField.score`, `common.axisym_guard`, `common.best_setting`, `common.op_row` (no callers left).
   Ground-reflection cases already evaluated the cells directly (`common.mp_axisym`) and are unchanged.
   Cells at the same radius share one Hankel evaluation (radii rounded to 1 nm; 400 cells -> 47 radii on a 1 m
   square, 11634 -> 2973 on the 12-panel wing at heading 0), cached per case in `core._cell_radii`.
2. **Losses (§7 "one loss function").** `common.loss_items` builds the items every type shares, in one order: sub
   diffraction (`common.diffraction_item`, Milligan Table 8-4 through `losses.diffraction_loss`), the type's blockage
   items (struts, Sec. 8-14), surface (Ruze, Eq. 8-69 with Tables 8-6/8-7), feed mismatch (Eq. 8-30), horn ohmic,
   then the type's own extras. The adapters pass only type-specific inputs. All loss values and totals are
   bit-identical on all 12 golden designs (checked by dumping every adapter's budget before and after). Changes:
   the offset dish and fan beam list "feed mismatch" (0 dB) before "horn/feed ohmic" and the support arm last
   (same values; the total is bit-identical because adding 0.0 is exact); the Table 8-4 note no longer ends with
   "; " when the table has no warning (OG/OC, ring focus).
3. **One eta path (§7).** `core.Field.efficiency(area) = |Field.integral()|^2 / area`; every adapter sets
   `eta = field.efficiency(area) x lossf` (cassegrain, vertex, shaped, ring focus: `AxisymField(rays0)`; offset,
   fan beam: the unsquinted field; OG/OC: a `PlanarField` traced with the finer ray mesh `nmesh = 2 MESH - 1` that
   `OffsetGregorian.aperture_integral` used, as a resolution parameter). The OG/OC grid sum equals the old direct
   ray sum to 4e-16 (eta 0.7559246547893078 -> ...081 on compare35 OC); all other etas are bit-identical.

### Physics differences between types that are kept (not unified, with the reason)

| Item | Types | Why it differs |
|---|---|---|
| Sub diffraction (Table 8-4) | cassegrain, vertex, ring, OG/OC; none for offset / fan beam | single reflectors have no sub |
| Table 8-4 at the reference classical sub size + 0.2 dB for aperture edge <= 3 dB | shaped | scalar-PO check (review round 2): GO + Table 8-4 flatters a shaped 5-6 lambda sub by 0.2-0.5 dB (comment in `cassegrain_shaped._losses`) |
| Sub diffraction by physical optics (`spec.sub_diffraction == "po"`, final design only) | OG/OC | type-agnostic PO hook is a follow-up (§7) |
| Feed mismatch Eq. 8-30 at the hyperboloid vertex, boresight gain | cassegrain, vertex (shaped: its own vertex curvature) | the vertex is on the feed axis |
| Feed mismatch Eq. 8-30 at the hyperboloid near vertex, only if inside the used section, gain towards it | OC | offset section: the vertex may be outside it |
| Feed mismatch 0 dB | OG (ellipsoid vertices outside the used section), offset / fan beam (paraboloid vertex outside the section), ring focus (conical tip on axis) | no stationary point faces the feed |
| Struts (Sec. 8-14) | axisymmetric types | offset types are unblocked; they carry a nominal 0.05 dB support arm / sub bracket instead |
| Ruze f/D | offset types: parent f/D; axisymmetric: f/D | Table 8-6/8-7 are for the parent paraboloid |
| Feed cross-polarisation 0 dB (idealised cos^q feed) | fan beam | the only type with an idealised (not horn) feed |

### Golden before / after

Measured with `python tests/test_golden_designs.py --update` in the T2e worktree (then `git checkout
tests/golden_designs.json`). Settings (sub_dx/dz, dz_sub, dz_feed, slides), `inband_pct` and `clear_of_beams` are
unchanged on every golden. Planar goldens are identical (only the OC eta moved by 4e-16).

| Golden | required_source_W before -> after | change | rows with a different source_W (row: before -> after, W) |
|---|---|---|---|
| designs/req_oct8/p1_200W_20m | 198.0 -> 198.0 | 0 | none |
| designs/compare35_newphysics/offset_cassegrain | 73980.0 -> 73980.0 | 0 | none |
| designs/compare35_newphysics/cassegrain | 78749.0 -> 78748.8 | -0.00025 % | 2: 64267.0 -> 64266.9; 3: 71139.8 -> 71139.7; 4: 78749.0 -> 78748.8 |
| designs/compare35_newphysics/offset_gregorian | 80983.7 -> 80983.7 | 0 | none |
| designs/phase1_final_1m_5-25m_200W/offset | 199.8 -> 199.8 | 0 | none |
| designs/phase1_final_1m_5-25m_200W/ring_focus | 199.7 -> 199.7 | 0 | 1: 155.7 -> 155.8; 6: 189.0 -> 189.1; 7: 199.6 -> 199.7 |
| designs/phase1_final_1m_5-25m_200W/cassegrain_vertex | 198.6 -> 198.6 | 0 | 1: 162.7 -> 162.8; 2: 194.9 -> 195.0 |
| designs/v4_phase1_1m_5-25m_200W/cassegrain_shaped | 199.5 -> 199.5 | 0 | none (s_min/s_max/rectenna_W change in the 2nd decimal) |
| designs/v4_phase2_1x5m_160m_ground/offset_fanbeam | 747.0 -> 747.0 | 0 | none |
| designs/compare35_newphysics/ring_focus | 222911.2 -> 222911.3 | +0.00004 % | 0: 222911.2 -> 222911.3; 3: 84364.4 -> 84364.2; 4: 92586.9 -> 92586.8 |
| designs/v4_phase2_.../offset_fanbeam (multipath) | 719.7 -> 719.7 | 0 | none |
| designs/v4_phase2_.../cassegrain (multipath) | 2012.1 -> 2012.1 | 0 | none (ground reflection: cells were already exact) |
| p1_200W_20m / compare35 OC / compare35 OG, refine=False | unchanged | 0 | none |
| finalise .../offset | 199.8 -> 199.8 | 0 | none |
| finalise .../cassegrain_vertex | 198.6 -> 198.6 | 0 | as the vertex row above; beam s_peak, map and profile sums scale with the row's horn power (e.g. row 1 s_peak 68.75 -> 68.81 W/m2, s_max 66.12 -> 66.21) |
| export (Phase 3 CSVs, OC) | unchanged | 0 | none |

Goldens that fail the current file at REL 1e-5 (5 of 17 subtests; the coordinator's `--update` replaces them): compare35
cassegrain (rectenna_W rows 3-4, 751.32 -> 751.33 and 734.01 -> 734.02 W; its source_W changes are inside REL), P1 ring
focus, P1 vertex, v4 shaped, finalise vertex (row source_W, rectenna_W, s_min, s_max, beam/map/profile prints). The
compare35 ring focus changes are inside REL. Golden file under pytest: 56.1 s before, 65.9 s after. **Required power rises on one golden by 0.00004 %** (compare35 ring focus, 0.1 W in 222.9 kW, one rounding
step), below the 0.01 % algorithm-change limit. Per-row rises of up to 0.06 % (P1 ring row 1, vertex row 1) do not
change any required power; they are the interpolation error removed (below), not a search regression.

### Why the values moved, and why the new ones are right

The old values carried the linear-interpolation error of a profile sampled every `rho_step`. Measured
max |interpolated - exact| / peak density at one middle setting, for the old step and steps /2, /4, /8:

| Design, range | rho_step | /1 | /2 | /4 | /8 |
|---|---|---|---|---|---|
| P1 vertex (1 m square), 5 m | 10 mm | 9.2e-4 | 1.9e-4 | 5.6e-5 | 1.2e-5 |
| P1 vertex, 25 m | 10 mm | 1.2e-4 | 2.5e-5 | 6.7e-6 | 1.6e-6 |
| compare35 cassegrain (12 panels, slant), 15.6 km | 88 mm | 6.2e-6 | 1.6e-6 | 3.9e-7 | 9.7e-8 |
| compare35 cassegrain, 21.7 km | 88 mm | 3.2e-6 | 8.0e-7 | 2.0e-7 | 5.0e-8 |
| compare35 ring focus, 15.6 km | 88 mm | 7.3e-6 | 1.8e-6 | 4.5e-7 | 1.1e-7 |

The error falls ~4x per halving (O(h^2), linear interpolation) and tends to the exact values, so the exact-radius
values are the limit the old method approximated. Errors of 1e-4 to 1e-3 of the peak at the 1 m designs' short
ranges move the band-edge cells and hence the tuned horn power by up to 0.1 W in 160-200 W; at 35 m the error is
~5e-6 and the change is one 0.1 W rounding step. Linear interpolation cuts concave peaks, so s_max rises (P1 vertex
row 0: 87.01 -> 87.13 W/m2). This is smaller than the plan's 0.1-1 % guess because the profile grid was already fine
(side/100, panels side/400).

Independent checks (tests/test_unified_scoring.py, 6 tests, 1.5 s):

* **Identity**: on-axis density of a 1 W uniform circular aperture (a = 0.5 m, 2000 rays) through
  `AxisymField.values` at the centre cell vs the closed form of the Fresnel integral (Milligan Eq. 2-21 integrated on
  axis) S(0) = 4P/(pi a^2) sin^2(k a^2 / 4R), whose maximum is FCC OET Bulletin 65 Sec. 2's 16P/(pi D^2):
  ratio - 1 = 1.1e-6, 4.1e-7, 1.4e-7, 2.6e-8 at R = 2.9, 4.8 (last maximum), 8.2, 19.3 m.
* **Far field**: all 1681 cells of an 80 m rectenna at R = 20 x 2D^2/lambda = 774 m vs Balanis Eq. (12-60), the
  Airy pattern (2 pi a / lambda)^2 [2 J1(v)/v]^2 / (4 pi R^2) with J1 from scipy, out past the first null
  (v up to 4.33): max error 3.2e-5 of the peak.
* **Cross-solver**: the same aperture on a 240 x 240 grid through `PlanarField` (2-D Fresnel sum,
  `nearfield.fresnel_map`) at R = 5 m: cells agree to 2.2e-4 of the peak, guard maximum ratio 1.0010 (staircase rim).
* **Null**: the unique-radius cache equals a cell-by-cell `density_profile` to < 1e-8 (square, and a slant panel case
  at heading 30 deg through `Rectenna.project`); a zero field gives zero values and guard. The multipath cassegrain
  golden, whose cells were already evaluated directly, is unchanged.
* **Convergence**: the table above, asserted (monotone, err(/1)/err(/8) > 30, err(/8) < 1e-4) on the P1 vertex.

The guard (min_power objective only) now uses the planar guard grid (15 x 15 points within the rectenna's larger side
+ 3 R lambda / D, outside the footprint plus a cell) instead of 40 radii out to sqrt(2) x side + 3 R lambda / D. No
golden uses min_power, so no golden shows it; the cross-solver test pins it against the planar guard.

### Cost

Wall time of one evaluation (--update, user PC, other threads running): compare35 cassegrain 2.2 -> 13.7 s,
compare35 ring focus 1.2 -> 4.3 s (12-panel wing, 11634 cells -> 2973 radii x ~360 rays per score instead of 214
profile radii); 1 m designs unchanged or faster (47 radii instead of 76: vertex 0.5 s, ring 1.2 s, shaped 2.7 s).
The axisymmetric types on the panel rectenna are ~5x slower per evaluation in the designer too. Follow-up if that
matters for the trade study: a numba kernel for the J0 sum, or a coarser `rectenna_cell_m` for the search.

## T3b — physics options wired: horn input guide, main f/D, sub diameter (branch refactor/T3b)

All three `Spec` options default to None, which leaves every result bit-identical: tests/test_golden_designs.py
passes unchanged (3 tests, 22 subtests) after merging refactor/integration 2026-10-23, as do test_core,
test_search, test_spec_envelope, test_external_benchmarks, test_beamdesign, test_gui and test_horn_mm
(123 + 44 tests). No golden moves; two new goldens are proposed below.

### What each option does

* **`horn_input_radius_m`** (WC175: 44.418 mm diameter -> 0.022209 m). `horn.use(kind, model, guide_radius)`
  sets it; `feed()` keys its cache on it and stores it on the FeedPattern (`fp.guide_radius`); `horn_geometry(fp)`
  builds the horn from `circular_waveguide(radius=fp.guide_radius)`, so every `describe` (offset, OG/OC,
  cassegrain, shaped, ring focus), the designer's horn_fits/horn_table, the HFSS sheet (`aw`, `Lw`), the CAD export
  and the schematic use it without call-site changes. The designer passes `spec.horn_input_radius_m` in its three
  `horn_use` calls.
  * Physics: the **analytic pattern does not depend on the guide** (aperture field TE11 [+TM11] with spherical
    phase: a, S, alpha only, Milligan Sec. 7-2/7-9), so operating tables do not move. Build geometry moves: the
    guide radius, the quarter-guide-wavelength input section (lambda_g 99.57 -> 70.67 mm at 5.79 GHz), and for a
    **conical** horn the flare length, which starts at the guide radius (shorter by dr / tan(flare half-angle)). For
    a **dual-mode** horn the flare and step are set from the pre-step radius r1, and the guide only tapers to r1, so
    only `aw`, `Lw` and `input_taper_from` change. With `feed_model="mode_matching"` the conical profile starts at the
    guide: measured (32 deg, 18 dB, S 0.12, 5.8 GHz) gain 16.547 -> 16.545 dBic, -10 dB width 49.41 -> 49.43 deg,
    phase centre 25.5 -> 25.6 mm; dual-mode mode matching unchanged (17.118 dBic, -36.49 dB cross-pol).
  * Checks: WC175 TE11 cutoff 3.956 GHz (f/fc 1.466 at 5.8 GHz, 1.464 at 5.79 GHz). **WC175 is overmoded for TM01 at
    5.8 GHz** (TM01 cutoff 5.166 GHz, margin -10.9 %): `circular_waveguide` warns; TM01 (m = 0) is not excited by
    TE11 (m = 1) in an axisymmetric horn, so it is not an error. A guide below TE11 cutoff, or one not narrower than
    the horn aperture, raises ValueError (`horn_fits` then rejects the horn).
* **`main_f_over_d`**: classical raised Cassegrain (was fixed 0.35), vertex Cassegrain (0.25) and the shaped design's
  reference classical Cassegrain (0.35; also written as `reference_f_over_D` in its geometry). An explicit
  `f_over_D` argument (validation scripts pass 0.40) still wins. Not for ring focus (out of scope, plan §7).
* **`sub_diameter_m`** (GO sub diameter): raised Cassegrain and shaped. It replaces the equal-blockage sizing (and
  the Kildal alternative, which `candidates_raised` then drops); `info["sizing"]` is `"sub_diameter_m"`. Never
  clamped: a sub not smaller than the dish raises RuntimeError; a sub so small that the horn mouth reaches it returns
  None (classical, as before for any infeasible size) or raises RuntimeError naming the forced sub (shaped). The
  designer records both as infeasible candidates (error rows). Ignored by the vertex Cassegrain (its sub follows
  from 2c = f + pc).

### Measured before/after (proposed goldens; one evaluation each, user PC, other threads running)

1. **WC175 guide on the Phase 3 offset Cassegrain** (designs/compare35_newphysics/offset_cassegrain, dual-mode horn,
   5.79 GHz), evaluate refine=False and evaluate_existing -> finalise:
   operating rows identical (source W 61612 / 56654 / 61373 / 67369 / 73996, in-band 80.0 % each, eta 0.755925;
   finalise required 73980 W both ways). HFSS: `aw` 17.7519 -> 22.2090 mm, `Lw` 24.9352 -> 17.7258 mm, `Lh`
   1035.1815 mm and `ah` 131.4497 mm unchanged. Reason: the guide is build geometry only for a dual-mode horn.
   Cost warning: the first `horn_geometry(fp)` with mm_step=True on this horn (full mode-matching step design) took
   ~1400 s with the machine loaded (finalise likewise); a golden should pin the horn with mm_step=False.
2. **35 m dual-shaped Cassegrain with a larger sub** (spec of designs/compare35_newphysics/cassegrain with
   antenna = cassegrain_shaped, choice (38, 16, 0.12, 3.0), 5 slant ranges 15.6-21.7 km):

   | sub | GO ref sub | shaped sub | eta | source W per range | required |
   |---|---|---|---|---|---|
   | equal blockage | 0.512 m (~10 lambda) | 0.5645 m | 0.7875 | 305157 / 230755 / 142080 / 71034 / 77086 | 305.2 kW |
   | 1.5 m | 1.5 m | 1.6551 m | 0.8482 | 313396 / 269644 / 151301 / 64949 / 70596 | 313.4 kW |
   | 3.5 m (0.1 D, ~68 lambda) | 3.5 m | 3.8771 m | 0.8449 | 388943 / 326595 / 199445 / 65288 / 70896 | 388.9 kW |

   Reason: the equal-blockage sub at 35 m is only ~10 lambda (GO shaping unreliable below ~30 lambda; Table 8-4 +
   SHAPED_PENALTY charged). A 3.5 m sub puts the design in GO's validity range and raises eta by 5.7 points (far
   ranges need 8 % less power), but the three nearest ranges need more power (not investigated; the sub-move refocusing
   of a shaped pair is the first suspect), so the required source power rises. Both forced subs keep every range at
   80.0 %.

### Goldens added by the coordinator (commit c08c7db)

Both measured as above; the existing 17 goldens were unchanged after the merge (3 passed, 22 subtests).

| Golden | required_source_W | Pins |
|---|---|---|
| `wc175 designs/compare35_newphysics/offset_cassegrain` | 73996.3 W (rows identical to the OC refine=False golden) | guide radius 17.752 -> 22.209 mm, guide length 24.935 -> 17.726 mm, flare 1041.272 mm unchanged (horn pinned with mm_step=False) |
| `shaped35 sub3.5 designs/compare35_newphysics/cassegrain` | 388943.2 W | forced 3.5 m GO sub: shaped sub 3.877 m, eta 0.8449 (equal-blockage design: 305.2 kW) |

## GO ray sampling: aperture_field ray mesh scaled to >= 3 rays per cell (9 Nov 2026)

Algorithm change (physics resolution), validation/GO_RAY_SAMPLING.md. `OffsetGregorian.aperture_field` used a fixed
101 x 101 feed-ray mesh: 0.43 rays per aperture cell on the 35 m dishes, which aliased into a spurious lobe at ~2.8 deg
holding ~13 % of sum |A|^2 h^2 (PO shows no such lobe). It now re-traces with enough rays for RAYS_PER_CELL = 3
(also on the upsampled grids). The old field read 0.06-0.27 % low in rectenna least power; required power now rises
0.11-0.14 %, above the 0.01 % algorithm-change limit, because the old value was the less accurate one.

| Golden | required_source_W | source W per row | sub (dx, dz) mm that moved |
|---|---|---|---|
| `designs/compare35_newphysics/offset_cassegrain` | 73980.0 -> 74079.6 (+0.135 %) | 58870 -> 59036 / 56301 -> 56405 / 61281 -> 61242 / 67212 -> 67243 / 73980 -> 74080 | (-324.69, 112.24) -> (-324.59, 112.52); (-162.86, 59.24) -> (-162.81, 60.42); (-80.91, 30.66) -> (-84.01, 31.77); (-82.99, 31.7) -> (-81.93, 30.73); (-80.91, 30.66) -> (-81.93, 30.73) |
| `designs/compare35_newphysics/offset_gregorian` | 80983.7 -> 81091.5 (+0.133 %) | 53988 -> 54016 / 58877 -> 58866 / 65462 -> 65468 / 72811 -> 72816 / 80984 -> 81092 | (-17.68, 15.6) -> (-18.72, 16.64) |
| `designs/compare35_newphysics/offset_cassegrain refine=False` and `wc175 ...` | 73996.3 -> 74079.6 (+0.113 %) | 61612 -> 61797 / 56654 -> 56781 / 61373 -> 61385 / 67369 -> 67243 / 73996 -> 74080 | each row ~0.1-0.3 mm (one step) |
| `designs/compare35_newphysics/offset_gregorian refine=False` | 84572.0 -> 84675.7 (+0.123 %) | 57100 -> 57135 / 62699 -> 62750 / 69196 -> 69264 / 76506 -> 76591 / 84572 -> 84676 | none |
| `export` (Phase 3 CSVs) | | peak W/m^2 -0.01 to -0.08 %, grid power -0.005 to -0.055 % | |

All other goldens unchanged (eta last-bit differences of the --update run restored). Golden evaluation time: OC
5.0 -> 14.5 s, OG 6.8 -> 24.6 s, OC refine=False 0.8 -> 2.3 s (the ray trace is ~15x larger).

## Regular (axisymmetric) Gregorian added (10 Nov 2026)

New antenna type `gregorian` (beamdesign/geometries/gregorian.py, validation/REGULAR_GREGORIAN.md). Additive: the 19
existing goldens and the export are unchanged (21 passed before the new entry). One golden added:

| Golden | required_source_W | Pins |
|---|---|---|
| `gregorian designs/compare35_newphysics/cassegrain` | 80530.5 W | the saved 35 m Cassegrain's spec and 38 deg / 16 dB horn with an equal-blockage ellipsoidal sub: eta 0.6569, sub 1.709 m (the saved Kildal Cassegrain: 78748.8 W, eta 0.6821) |

Shared-code changes, none of which moves a golden: `cassegrain.prefilter` takes the loss function as an argument
(default unchanged); `offset.offset_design` guards H = 0 (only the on-axis cross-check reaches it).

## Sub support bracket allowance removed (10 Nov 2026)

The offset Gregorian / Cassegrain carried a flat 0.05 dB "sub support bracket" item ("nominal; outside the projected
aperture"): no calculation behind it, and its own note says the bracket is outside the aperture, so it cannot block the
beam. Gabriel asked for it to be removed (10 Nov 2026). `offset_gregorian.py` no longer adds it. The single offset and
fan-beam types keep their 0.05 dB feed support arm (not asked about). Struts (Sec. 8-14) are unchanged: centre-fed only.

| Golden | required_source_W |
|---|---|
| `designs/req_oct8/p1_200W_20m` (and refine=False) | 198.0 -> 195.7 |
| `designs/compare35_newphysics/offset_cassegrain` (refine=True, refine=False, wc175) | 74079.6 -> 73231.6 (-1.14 %) |
| `designs/compare35_newphysics/offset_gregorian` | 81091.5 -> 80163.2 (-1.14 %) |
| `designs/compare35_newphysics/offset_gregorian refine=False` | 84675.7 -> 83706.4 (-1.14 %) |

All other goldens unchanged (last-bit eta differences of the --update run restored).
