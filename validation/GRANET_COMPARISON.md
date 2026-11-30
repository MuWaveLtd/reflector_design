# Offset Gregorian vs Granet (2002)

C. Granet, "Designing Classical Offset Cassegrain or Gregorian Dual-Reflector Antennas from Combinations of
Prescribed Geometric Parameters", *IEEE Antennas and Propagation Magazine* 44(3), June 2002, pp. 114–123.
(`literature/granet2002.pdf`, not in the repository.)

Script: `python -m validation.granet_benchmark`. Regression test: `tests/test_beamdesign.py::GranetOffsetDual`.

## What the paper gives

The paper describes a classical offset Cassegrain (σ = −1, hyperboloid) or Gregorian (σ = +1, ellipsoid) antenna.

- **Mizugutch condition:** every design satisfies it. That is the geometric-optics condition for zero cross-polarisation and, for CP, no beam squint.
- **Main reflector:** a paraboloid with a circular projected aperture.
- **Subreflector:** its rim is the intersection of the feed cone (half-angle θe) with the sub surface. That curve is a planar ellipse (Jamnejad & Rahmat-Samii).
- **Parameters:** 21 in all (Table 1). The designer gives 5 (Table 3, 12 options, always including Dm and β). The other 16 follow in closed form from Appendix A, Eqs. 1–39, in the order of Tables 4a/4b.
- **Physicality:** check that F, e, a, f, Dsx, Dsy, Ht, Lt, Ls, Lm and h are all positive.
- **Worked examples:** Table 5 has four, two Cassegrain and two Gregorian, with gains from a PO pattern computation using a Gaussian feed tapered to −12 dB at θe.

## Results

### 1. Transcription check (Appendix A, Option 1 → Table 5)

All 17 derived outputs of all four examples are reproduced to a relative error of ≤ 3×10⁻⁵. This needed two corrections to the printed Eq. 38 (the sub-aperture centre C_sr):

| Eq. 38 term | Printed | What works | Evidence |
|---|---|---|---|
| z_Csr | −a √(1 + x²/(f²−a²)) − f | **+a** √(…) − f | Matches the sub surface of Sec. 3.2 and all four Table 5 values. The printed sign gives errors of 200–550%. |
| x_Csr | pairs ‖F0P1‖ with sin(α+θe) | Correct only for the Gregorian | For a Cassegrain (no ray inversion) the pairing flips, and Nos. 1 and 3 come out 15% off. Using the rim radius ρ(φ) of Sec. 3.2 at φ = 0, π fits all four examples. |

### 2. Our `OffsetGregorian` built with Granet's Gregorian examples

The test builds our model with the same main dish (Dm, F, h; main-rim cone half-angle (θL−θU)/2) and the same sub (e, β = our `g`, f = our `c`). Quantities are in wavelengths unless marked °.

| Quantity | Ex. 2 ours | Ex. 2 Granet | Ex. 4 ours | Ex. 4 Granet |
|---|---|---|---|---|
| Feed cone θe (°) | 11.91308 | 11.9131 | 11.50497 | 11.50497 |
| Feed-cone non-circularity (°) | 5e-14 | 0 | 5e-14 | 0 |
| Feed axis vs Eq. 6 z_f (°) | 0 | — | 0 | — |
| Central ray → aperture centre (Eq. 28) | 1e-14 | 0 | 4e-15 | 0 |
| Ls | 41.24976 | 41.2498 | 30.54596 | 30.54596 |
| Lm | 109.24919 | 109.249 | 34.03933 | 34.03933 |
| Ds_x (projected) | 15.00000 | 15.0 | 10.00000 | 10.0 |
| Ds_y | 16.7156* | 16.7281 | 11.95998 | 11.9600 |
| C_sr x | −10.39468 | −10.395 | −9.10828 | −9.1083 |
| d_f-mr | 11.35701 | 11.3570 | 8.23661 | 8.23661 |
| d_sr-mr | 10.23260 | 10.2326 | 9.20998 | 9.20998 |
| Sub rim P1, P2 (x, z) | exact to 1e-4 | Table 2 | exact to 1e-4 | Table 2 |

\* Our rim is sampled at 72 points. With 720 points Ds_y is 16.7280 and with 7200 it is 16.7281, so the −0.075% is sampling error (0.3 mm on a 0.5 m sub). Every other difference is at the rounding of Granet's printed values.

Our Mizugutch construction is different from Granet's but equivalent:

- **Ours:** solve numerically for the tilt that makes the feed cone circular, with the feed tilt from M·tan(β/2) = tan(α/2) (Milligan 8-85).
- **Granet's:** closed-form Eqs. 5–7 and 28–29.

Both satisfy the same condition, the feed axis maps to the centre of the main aperture.

### 3. Our numerical solve (as in `make()`) recovers Granet's sub

Given Granet's main dish and θe, our circular-cone tilt search plus the bisection on e returns:

- Ex. 2: e = 0.492773, β = 5.4000°
- Ex. 4: e = 0.544610, β = 5.6000°

Both match Table 5 to all printed digits.

### 4. Gain with Granet's feed (−12 dB Gaussian at θe)

| | GO aperture gain | Aperture efficiency | Table 8-4 sub diffraction | GO − diffraction | Granet (PO) |
|---|---|---|---|---|---|
| Ex. 2 (100λ) | 49.02 dBi | 80.9% | 0.63 dB (sub 17.2λ) | **48.39 dBi** | 48.7 dBi |
| Ex. 4 (24λ) | 36.65 dBi | 81.4% | 0.87 dB (sub 12.7λ) | **35.79 dBi** | 36.1 dBi |

Our loss budget (GO plus Milligan Table 8-4) comes out 0.31 dB under the PO gain in both cases. This independently confirms what the design sheets already say: Table 8-4 is for a convex Cassegrain sub, so for a concave ellipsoid it is an upper bound on the loss (Milligan Sec. 8-13.2; see also `PO_SUBREFLECTOR.md`). The bias is conservative and about the same size for 17λ and 13λ subs.

## Differences in convention and scope (not errors)

| Topic | Granet | This tool | Effect |
|---|---|---|---|
| Inputs | 5 of 21 (always Dm, β), closed form | D, lower-rim clearance, main-rim cone ψe (Gregorian 40°, Cassegrain 25–30°), horn cone θe, sub size → β from Granet's Eqs. 5–7 (a 1-D root), e and α in closed form | The same family of geometries, parametrised by what the horn search varies (θe) instead of β. |
| Sub size | Ds_x: rim ellipse **projected** on the plane normal to the sub axis | `sub_rim_chord` = true rim-ellipse major axis (3-D) | Ex. 2: 17.2λ (ours) vs 15.0λ (Granet's Ds_x) for the same sub. Our "sub = 10% of D" rule and the Table 8-4 lookup use the larger, physical chord. |
| Feed cone | θe ≈ 10–12° (large Gaussian feed, F/D ≈ 0.75–1.1) | θe from the horn search, typically about 32° with ψe = 40° | A more compact geometry with a smaller horn. Granet's examples are long-focus designs. |
| Clearance checks | Scalar vertical distances d_f-mr, d_sr-mr | `clearance_issues`: horn body and feed line against the ray bundles | Ours is stricter; it accounts for the horn's size. |
| Reported outputs | Ls, Lm, Lt, Ht, C_sr, Ds_x, Ds_y | Foci, a, c, β, α, rim chord and width, HFSS surface expressions | Granet's envelope (Lt × Ht) and central-ray lengths are not on our design sheets (see below). |

## Implemented from the paper (October 2026)

1. **Closed form, all 12 design options:** `beamdesign/granet.py` (`design(sigma, option, **five_parameters)`,
   command line `python -m beamdesign.granet`).
   * Every option reproduces all four Table 5 examples (48 cases) to within 3.3e-4. That is the rounding of the
     printed inputs.
   * Non-physical designs are rejected as in Sec. 4: F, e, a, f, Ds_x, Ds_y, Ht, Lt, Ls, Lm or h not positive, the
     wrong eccentricity range, or a feed cone that reaches the hyperboloid's asymptote.
   * Eq. 38 is used with the two corrections above. Eq. 14 is not used: it disagrees with Eq. 13 and Table 5 by
     about 0.6λ, and the procedures of Tables 4a/4b use Eq. 13.
2. **Closed-form Mizugutch solve:** `offset_gregorian.mizugutch_solve`, a 1-D root in β of Eqs. 5–7 for the horn's
   feed cone. It replaces the nested numerical circular-cone search, which is kept as `_circular_tilt` for the
   cross-check.
   * For 26° and 32° feed cones the result is identical to the old search (to 1e-6).
   * For 38° cones the closed form finds valid geometries where the old search failed at the default clearance, so
     those designs previously fell through to larger clearances.
   * To keep the clearance choice from depending on trial order, the horn search's stage 2 now also evaluates the
     best horn on each other clear geometry trial (clearance, sub size).
3. **Classical offset Cassegrain:** `antenna = "offset_cassegrain"` (σ = −1).
   * `OffsetGregorian(sigma = -1)` traces the near-F branch of the hyperboloid. All four Table 5 examples match:
     Cassegrains 1 and 3 to 1e-4λ, including Ls, Lm, C_sr, d_f-mr, d_sr-mr and the rim points.
   * GO gain with Granet's Gaussian feed, minus Table 8-4, gives 48.35 / 40.94 dBi against his PO 48.3 / 40.9 dBi.
     Table 8-4 is for convex Cassegrain subs, so this agreement within 0.05 dB is the expected result. For the
     Gregorians it is 0.31 dB conservative.
   * Sizing follows Granet's geometry: the sub must sit below the dish's lower edge (d_sr-mr > 0), so the trials use
     clearance 0.2–0.45 D, a 25–30° main-rim cone and a sub of 0.1–0.2 D. The default feed cones are 14–22°: a
     Cassegrain's feed cone must be narrower than its main-rim cone. Blockage, including Granet's d_f-mr / d_sr-mr,
     is checked for every geometry.
   * Eq. 8-30 mismatch is charged if the hyperboloid vertex lies inside the used section.
   * Below about 20λ (1 m at 5.8 GHz) the horn is as large as the sub and no unblocked geometry exists.
4. **Construction parameters on every offset dual design sheet:** the design JSON `granet` block, a "Granet (2002)
   construction parameters" section in HFSS_BUILD.md, and a GUI panel on the HFSS tab with an Equations-page entry.
   It covers all 21 parameters, the reflector envelope Lt × Ht, and the sub's CAD cut (an elliptic cylinder along
   z_sr centred at C_sr with axes Ds_x × Ds_y).

### Effect on the project designs (v4 studies rerun)

| Study | Offset Gregorian (before → now) | Offset Cassegrain (new) |
|---|---|---|
| Phase 1, 200 W, 5–25 m (coverage) | dual-mode horn 93.1 % → **95.1 %** (0.8 m); conical 0.9 m 93.1 % → 0.8 m 91.4 % (smallest dish within the coverage tolerance) | 1.0 m: 52.9 %. Too small: about 19 λ, so the sub is about 4 λ and as large as the horn |
| Phase 2, 160 m (least power) | 1.50 kW at 6 m → **1.31 kW** at 5 m | 2.98 kW at 1.5 m |
| Phase 3, 55–75 kft (least power) | 96.8 → **96.5 kW** at 30 m | **71.7 kW** at 40 m, the best dual reflector (raised Cassegrain 78.6 kW) |

The Gregorian changes come from three things:

- the closed-form solve, which finds the 38° geometries;
- the horn search comparing the clear geometry trials;
- the final focus search now including the sizing line.

See `report/FINAL_DESIGNS_V4.md`.

## Implemented later from the paper

### Design limits from Granet's options

The spec fields `max_length_m` (Lt), `max_height_m` (Ht), `min_feed_clearance_m` (d_f-mr) and
`min_sub_clearance_m` (d_sr-mr) let an offset dual design be driven by the prescribed parameters of his Options
3–7 and 10–12. They are set with `--max-length`, `--max-height`, `--min-feed-clearance` and `--min-sub-clearance`,
or in the GUI form. Geometry trials outside the limits are skipped like blocked ones, and the design sheet reports
each limit as met or not.

### Table 2 points on the design sheet

F0, P0–P2, Q0–Q2 and R0–R2 are listed in both frames: Granet's (origin at the main focus) and HFSS (origin at the
main vertex). They appear in the build sheet and on the GUI's HFSS tab.

### Vector physical optics (`beamdesign/po_dual.py`)

The model computes PO currents on the sub from the feed, then PO currents on the main dish from the sub currents'
field (full kernel), then the far field in Ludwig-3 co- and cross-polar components.
`python -m validation.granet_patterns` checks it against his Figs. 6b–9b with his Gaussian feed:

| Ex. | Peak gain, ours / Granet (dBi) | First sidelobe below peak, ours / Granet (dB) | Angle, ours / Granet (deg) | Cross-pol below peak, ours / Granet (dB) |
|---|---|---|---|---|
| 1 Cassegrain | 48.54 / 48.3 | 25.2–26.3 / 24.8–25.3 | 1.12 / 0.95–1.10 | 37.8 (x-pol) – 40.7 (y-pol) / 41.3 |
| 2 Gregorian | 48.59 / 48.7 | 25.3–25.9 / 23.7–24.2 | 1.12 / 1.00–1.10 | 48.9 – 41.7 / 44.2 |
| 3 Cassegrain | 41.55 / 40.9 | 25.4–27.1 / 22.9–23.9 | 2.52 / 2.30–2.50 | 33.9 – 34.6 / 34.9 |
| 4 Gregorian | 36.05 / 36.1 | 25.0–28.2 / 22.9–24.6 | 4.56–5.04 / 4.60–4.90 | 37.7 – 33.6 / 38.6 |

Notes on the comparison:

* **Convergence:** halving both sample spacings changes the peak by 0.004 dB and the sidelobes by 0.1 dB.
* **Gain:** within 0.25 dB except Example 3 (+0.65 dB).
* **Sidelobes:** ours are 1–3 dB lower than Granet's. A −10 dB feed taper reproduces his sidelobes (and lowers the
  gain by 0.1 dB), so his feed definition is the likely difference.
* **Cross-polarisation:** none in the plane of symmetry, as he shows. The level depends on the feed polarisation,
  which he does not state; his values lie within, or about 1 dB outside, our x- and y-polarised results.

Every offset dual design up to 60λ now gets this check with its own horn (E/H patterns, LHCP): `po_check` in the
design JSON, a build-sheet section, and a panel on the Losses tab. For example, on the Phase 1 0.8 m Gregorian:

| Phase 1 0.8 m Gregorian | PO − GO | Table 8-4 charges | Opposite-hand cross-pol |
|---|---|---|---|
| Conical horn | −0.38 dB | 0.59 dB | −22 dB |
| Dual-mode horn | −0.11 dB | 0.53 dB | −38.5 dB |

The scalar GO model cannot show this cross-polarisation difference.

### GUI calculator

The Calculator page in the top bar covers all 12 options for both types, with the paper's examples as presets. It
shows all 21 parameters and the Table 2 points with copy buttons, backed by `POST /api/granet`. Each design's
Granet panel has an "Open in calculator" button.

Still not done: printing the Eq. 31 equal-path check per design (it is covered by tests).
