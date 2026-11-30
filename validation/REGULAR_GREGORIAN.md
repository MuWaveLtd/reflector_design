# Regular (axisymmetric) Gregorian: validation

**Verdict.** The new antenna type `gregorian` (`beamdesign/geometries/gregorian.py`) is validated. It adds no new
physics. It is the raised-horn Cassegrain code path with the hyperboloid replaced by an ellipsoid (Granet's sigma = +1).
It reproduces:

* a published Gregorian geometry (Granet 1998, Fig. 6) to the paper's printed digits;
* Milligan's equal-blockage example;
* the equivalent paraboloid exactly.

It also agrees with two separately written codes:

* the 3-D offset-Gregorian GO tracer, within 0.33 % in aperture efficiency;
* two vector-PO codes, which agree with each other within 0.01 dB.

Table 8-4 stays an upper bound for its sub diffraction loss. The margin is smaller in gain terms (0.06–0.15 dB) than
in power terms (0.3–0.5 dB).

Re-run with `python -m validation.regular_gregorian --po` (about 1 min, plus about 1 min for the PO). It writes
`validation/regular_gregorian.json` (gitignored). The fast checks are pinned in `tests/test_gregorian.py` (8 tests,
about 2 s). One golden design, `gregorian designs/compare35_newphysics/cassegrain`, is pinned in
`tests/test_golden_designs.py`. All runs are at 5.8 GHz unless stated.

## Method (what the type does)

| Step | Source | Implementation |
|---|---|---|
| Eccentricity, magnification | Milligan Eqs. 8-63, 8-64 (Gregorian forms): e = sin½(ψ0 − θ0) / sin½(ψ0 + θ0) < 1, M = (1 + e)/(1 − e) | `GregGeom.__init__` |
| Feed and sub placement | Milligan Sec. 8-13: Lm = f − 2c, Ls = a + c | `z_feed`, `z_subvertex` |
| Sub diameter | Eq. 8-67 (the main-rim ray through F, continued to the ellipse) | `GregGeom.Ds` |
| Sub sizing | Equal blockage (Sec. 8-13.1), Kildal's optimum (Sec. 8-13.2), or `Spec.sub_diameter_m` | `make`, `_equal_blockage_ds` |
| Rim extension | Sec. 8-13.2: "does not work with a Gregorian reflector" | not used (`Spec.sub_rim_extensions_lambda` ignored) |
| Ray trace | Feed → ellipse (far root: the feed is inside it) → paraboloid → aperture plane. Rays cross the axis at F, so the radius is \|r\| | `GregGeom.trace` |
| Aperture field | Power conservation, Milligan Eq. 8-84 | `common.axisym_rays` (unchanged) |
| Blockage | Larger of the sub radius and the horn shadow seen from F | `cassegrain._block` (unchanged) |
| Focus | The sub's axial shift dz_sub, traced exactly; the same coarse grid and ±300 mm dense frame as the Cassegrain | `Adapter` (subclass of `cassegrain.Adapter`) |
| Loss budget | Table 8-4 flagged as an upper bound; Eq. 8-30 at the far ellipse vertex (ρ0 = a + c, R = −b²/a); struts (Sec. 8-14); Tables 8-6/8-7 at e < 1 | `_losses` with `common.loss_items` (unchanged) |

One deliberate difference from the Cassegrain is the equal-blockage scan. The Cassegrain scans subs of 2–9.9 λ. The
Gregorian scans up to 0.45 D. For the same sub, the Gregorian's feed sits closer to F (2c is smaller), so its horn
shadow is larger. On a 35 m dish the equal-blockage sub is 1.60 m (31 λ). A 9.9 λ cap would have left a 2.6 m blockage
radius.

## Results

### V1. Granet (1998) Fig. 6

The inputs are Dm 10 m, Lm 1 m, Ls 2.5 m and θe 15°.

| | Paper | Code |
|---|---|---|
| F (m) | 3.0928 (input to the code) | |
| Ds (m) | 1.1898 | 1.18988 |
| a (m) | 1.4535 | 1.45357 |
| c, half focal distance (m) | 1.0464 | 1.0464 |
| Ls = a + c (m) | 2.5 | 2.49997 |

The largest difference is 8e-5 m, which is the paper's 4-digit rounding of F.

### V2. Milligan Sec. 8-13.1 equal-blockage example

The example uses a 10 m dish at f/D 0.3 and 3.9 GHz, effective f/D 1.5 (θ0 = 18.9°), and a 0.415 m horn at the feed
focus.

| | Book | Code |
|---|---|---|
| Cassegrain sub | 0.894 m, 2c = 1.386 m | 0.8937 m, 2c = 1.3853 m |
| Gregorian sub | "about 6 cm larger" | 0.9514 m (+5.8 cm) |
| Gregorian 2c, Milligan's quadratic with σ = +1 | 1.3044 m | 1.3003 m (the quadratic is the book's closed-form approximation; 0.3 %) |

### V3. Equivalent paraboloid (Milligan Fig. 8-14)

On a 5 m dish (θ0 20°, M 2.49), 50 rays land at r = 2Mf tan(θ/2). The radius agrees to 5e-15 m and the path lengths
agree to 5e-13 m, which is a plane wave. Every ray lands on the opposite side of the axis (the Gregorian inversion).

### V4. Independent 3-D GO tracer

The on-axis limit of `offset_gregorian.OffsetGregorian` (offset H = 0, sub and feed tilts 0, rim cone ψ0) is the
same antenna, traced by separate code (stereographic ray tubes in 3-D). It reproduces the feed position and the feed
cone; the cone's non-circularity is 1e-10.

The table gives the unblocked GO aperture efficiency, 12 dB / 0.12 horn, f/D 0.35:

| D | Sub | dz_sub | Axisymmetric | 3-D | Difference |
|---|---|---|---|---|---|
| 2 m | 10 λ | 0 / +10 / −10 / +50 mm | 0.7281 / 0.6756 / 0.6422 / 0.0704 | 0.7285 / 0.6750 / 0.6417 / 0.0703 | +0.06 / −0.10 / −0.08 / −0.05 % |
| 5 m | 12 λ | same | 0.7313 / 0.6885 / 0.6751 / 0.1127 | 0.7300 / 0.6871 / 0.6729 / 0.1130 | −0.18 / −0.21 / −0.33 / +0.25 % |
| 35 m | 31 λ | same | 0.7281 / 0.6737 / 0.6664 / 0.0580 | 0.7285 / 0.6727 / 0.6668 / 0.0581 | +0.06 / −0.15 / +0.07 / +0.08 % |

`offset.offset_design` needed one guard for this check (`psic` divided by H). It does not affect any offset design.

### V5. Focusing by the sub's axial shift

This check uses the 35 m dish, f 12.25 m and M 2.491. It fits the range R of the converging wave to the aperture
phase. It compares the result with the paraxial rule. For the paraxial rule:

* the ellipse's longitudinal magnification is 1/M², so the feed image moves dz (1 + 1/M²);
* the paraboloid then focuses at R = f² / (dz (1 + 1/M²)).

This is the same rule as for the hyperboloid (see the Cassegrain note in `writer.py`).

| dz_sub | Paraxial | Fit, inner 5 % of radius: axisym / 3-D | Fit, inner 40 %: axisym / 3-D |
|---|---|---|---|
| 2 mm | 64.6 km | 64.9 / 65.0 km | 80.3 / 83.3 km |
| 5 mm | 25.9 km | 26.0 / 26.0 km | 32.1 / 33.4 km |
| 10 mm | 12.9 km | 13.0 / 13.0 km | 16.1 / 16.7 km |

The inner fit matches paraxial optics within 0.5 %. Over 40 % of the radius, the deep f/D 0.35 dish's spherical
aberration moves the best-fit sphere by about 25 %. The two tracers agree within 4 % there; the gap is the fit, not
the trace, because V4 agrees within 0.15 %. A positive dz_sub (sub moved away from the dish) focuses nearer, as for
the Cassegrain. The Cassegrain trace gives the same ranges to 0.1 %.

### V6. Physical optics (sub spillover and diffraction)

Two separately written PO codes run on the same geometries. They share only the geometry:

* **Code A**, `beamdesign.po_dual.sub_diffraction_db`, runs on the on-axis `OffsetGregorian`.
* **Code B**, the polar-quadrature PO of `validation/po_subreflector.py`, uses a new ellipsoid sub mesh
  (`greg_sub_mesh` in the script).

Both use 2 m dishes, f/D 0.35 and a 12 dB horn.

| Feed θ0 | Sub | Table 8-4 (code) | PO power loss, A / B (ff) | PO gain loss, B (ff0: pure diffraction) |
|---|---|---|---|---|
| 32° | 6 λ | 0.680 dB | 0.202 / 0.204 dB | 0.529 dB |
| 32° | 10 λ | 0.479 dB | 0.153 / 0.144 dB | 0.424 dB |
| 22° | 10 λ | 0.571 dB | 0.148 / 0.158 dB | 0.431 dB |

* The two codes agree within 0.01 dB on the power reaching the main dish.
* The **gain** loss is what Table 8-4 lumps together (main spillover, phase and amplitude errors; Milligan p. 413). It
  is 0.06–0.15 dB below the table, so the table remains an upper bound for the concave sub.
* For the offset Gregorian the margin was 0.27–0.45 dB (PO_SUBREFLECTOR.md). On axis it is smaller.
* Boresight cross-polarisation is below −200 dB, the axisymmetric null (a CP feed in a body of revolution).

### V7. Null test against the Cassegrain

The test uses the same D, f/D 0.35, θ0 32°, an 18 dB horn and a 12 λ sub, without blockage. The Gregorian and the
raised Cassegrain both give 0.6593 at 2 m, 5 m and 35 m (differences below 0.001 %). This is expected: both are the
same equivalent paraboloid.

### V8. End to end: 35 m, Phase 3 cases

The cases are 15, 20 and 24 km at 0° and 20° slant, heading 0. The spec is Phase 3 (`validation._specs.phase3_spec`:
0.75 dB line, WC175 guide, least source power holding at least 80 % of the wing in 25–40 W/m²), with the default
32° / 18 dB horn. Each type uses its best fixed choice. Run with the coarse and with the dense focus search.

| | Choice | Aperture efficiency | Sub | Blockage radius | Required source power, coarse | Dense |
|---|---|---|---|---|---|---|
| Raised Cassegrain | Kildal + 1 λ rim | 0.607 | 1.53 m | 0.76 m | 101.1 kW | 100.9 kW |
| Regular Gregorian | equal blockage | 0.604 | 1.60 m | 0.80 m | 101.2 kW | 100.9 kW |

Source power per case (W, dense; the worst case is 24 km at 20°):

| Case | Cassegrain dz, mm | Cassegrain W | Gregorian dz, mm | Gregorian W |
|---|---|---|---|---|
| 15 km, 0° | −13.00 | 77 489 | −12.40 | 76 433 |
| 15 km, 20° | −3.00 | 61 205 | −2.60 | 61 101 |
| 20 km, 0° | 8.00 | 74 480 | 10.00 | 74 548 |
| 20 km, 20° | 8.00 | 76 356 | 10.00 | 76 399 |
| 24 km, 0° | 8.00 | 97 296 | 7.67 | 97 334 |
| 24 km, 20° | 8.00 | 100 914 | 7.67 | 100 937 |

The two types need the same power within 0.05 % in every case. Dense saves 0.2–4 % on coarse per case and is never
worse (up to the rounding of the coarse start to the search lattice, 0.01 %; `tests/test_gregorian.py`). These numbers
are with the default horn; neither type's horn was searched.

The losses are not the same in two items, both from the book:

* The sub surface loss is 0.027 dB against 0.018 dB. Tables 8-6/8-7 give an ellipse a larger factor; e = 0.43 is
  below the tables' 0.5 and is linearly extrapolated.
* The feed mismatch is 0.024 dB against 0.012 dB. The concave vertex sends more power back to the feed (Eq. 8-30).

The golden `gregorian designs/compare35_newphysics/cassegrain` uses the saved 35 m Cassegrain's spec and its
38° / 16 dB horn. It needs 80.5 kW (eta 0.657, 1.71 m equal-blockage sub), against the saved Kildal Cassegrain's
78.7 kW (eta 0.682).

### Design-review sweeps (least power and ±0.25 dB robust)

Run on `validation/design_review_sweeps.py` (`beamdesign.trade.power_matrix`, least source power per case with a free
sub move, as for every type there). The Gregorian point uses f/D 0.35, the Cassegrain's 38° / 16 dB dual-mode horn and
the equal-blockage sub; Kildal's optimum is smaller than the Gregorian's equal-blockage sub here, so `gregorian.make`
rejects it. The Cassegrain is the review's Kildal + 1 λ point, re-run on the same code. Worst case over the case set,
kW (cases within the 85 kW cap in brackets):

| Sweep | Cases | Cassegrain | Gregorian |
|---|---|---|---|
| type, least power, 35 m | full (30) | 86.9 (29/30) | 87.0 (29/30) |
| type, robust ±0.25 dB, 35 m | full (30) | 111.6 (17/30) | 111.3 (17/30) |
| 20° slant, least power, 30 m | 10 | 111.1 (5) | 111.4 (4) |
| 32.5 m | 10 | 97.5 (7) | 97.7 (7) |
| 35 m | 10 | 86.9 (9) | 87.0 (9) |
| 37.5 m | 10 | 79.0 (10) | 79.2 (10) |
| 40 m | 10 | 89.9 (9) | 89.8 (9) |
| 20° slant, robust, 30 m | 10 | 117.7 (4) | 118.0 (4) |
| 32.5 m | 10 | 103.2 (5) | 103.4 (5) |
| 35 m | 10 | 111.5 (5) | 111.3 (5) |
| 37.5 m | 10 | 118.5 (7) | 117.9 (7) |
| 40 m | 10 | 118.3 (5) | 118.6 (5) |

The two types agree within 0.5 % at every point, as the identical equivalent paraboloid predicts (V7). The Gregorian
offers no power advantage over the axisymmetric Cassegrain at the same f/D and horn; its only gain is the real focus
between the reflectors (a place for a spatial filter or a cold stop), which this project does not need. Neither horn
was re-searched for the Gregorian. 108 s for all 24 points on 4 cores
(`python -m validation.design_review_sweeps greg20`, plus the `type` sweep's GREG_H2 points).

## Limits

* GO is unreliable for subs below about 30 λ (CLAUDE.md rule 4). The PO checks are at 6–10 λ on 2 m dishes; the 35 m
  subs are about 31 λ.
* Table 8-4 is kept as the diffraction value, as for every dual type. PO says it is 0.06–0.15 dB conservative in gain
  for this sub.
* PyPO cannot be used, for the same reason as for the Cassegrain: it has no blockage (`pypo_link.WHY_NOT`).
* The ellipse eccentricity of the default 35 m design (0.43) is below Tables 8-6/8-7. The surface-error factor is
  linearly extrapolated; the effect is a few thousandths of a dB at the default surface errors.

## Dense search and the coverage objective (fixed in the spec helper)

The first version of V8 left `sizing_objective` at its default, "coverage", with Phase 3's unlimited `power_w`
(1e9 W). That objective ranks focus settings by the in-band share at any horn power up to `power_w`, and then by
rectenna power, not by source power. The coarse grid stays near focus, so it hid the problem. The dense scan covers
±300 mm and found strongly defocused settings that hold 100 % of the wing in band, but only at megawatts. For example,
the Cassegrain at 15 km, 20° moved the sub 197 mm and needed 4.7 MW, against 0.16 MW coarse. Earlier runs gave
236 mm and 10.7 MW (Cassegrain, 20 km, 20°) and 98 mm and 1.13 MW (Gregorian, 15 km, 0°).

Measured at that case (rank key = (in-band share, rectenna W); least horn power to 100 %):

| dz, mm | In-band share | Rectenna W | Horn W |
|---|---|---|---|
| −26.9 (coarse pick) | 1.000 | 878.9 | 136 547 |
| +121.6 | 1.000 | 885.7 | 1 319 932 |
| +197.0 (dense pick) | 1.000 | 884.3 | 3 931 987 |

The search did what it was asked. The fix is the objective: `phase3_spec` now sets `sizing_objective="min_power"`
(the Phase 3 metric), and `Spec.validate` warns when a refine or dense search runs with the coverage objective and
`power_w` ≥ 1 MW. With min_power, dense is never worse than coarse (table above). Nothing in `search.py` changed.
The design-review sweeps were not affected: they score least power through `beamdesign.trade`.
