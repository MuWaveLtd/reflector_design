# Final designs v4: after the textbook-gap gauntlet

This round implemented the gaps found in `report/TEXTBOOK_REVIEW.md`. Each one was independently reviewed by agents
over two rounds, the findings were fixed, and all three phases were re-run with every antenna type.

**Studies:** `designs/v4_*`. In the GUI each is a Study page with a ranked table and charts.

**Tools:**
* re-run: `python validation/run_phases.py p1v4 p1v4dm p2v4 p2v4mp p3v4`;
* tables: `python validation/summarise_v4.py`;
* tests: 73 pass (`python -m unittest discover -s tests`).

## What was added

| Textbook gap | Implementation | Independent check |
|---|---|---|
| Shaped reflectors, Milligan 8-20.3 | `offset_fanbeam`: elliptical-rim offset reflector, long across the strip, idealised elliptical CP feed, optional quadratic (astigmatic) correction | Energy conservation 0.1 %, feed normalisation exact; Phase 2/3 results reproduced and consistent with the separable-aperture estimate and the τ floor |
| Dual shaped reflectors, Milligan 8-20.4 | `cassegrain_shaped`: GO synthesis (power mapping, equal path, reflection ODE) for a prescribed aperture distribution | Reproduces the classical surfaces to 1e-10 m; aperture matches the prescription to 0.09 %; scalar PO shows GO flatters a 5–6 λ sub, now charged |
| Multipath, Milligan 1-17/1-18 | Two-ray image in the Fresnel framework, Eq. 1-64 grounds, exact-path correction, aperture-grid refinement, guard above ground | Brute-force exact sums: < 0.6 % of peak at 160 m |
| Polarisation, Milligan 1-11 | `rectenna_polarization`: incident / cp / linear_h / linear_v | Exact vector projection agrees to 1e-14 |
| Multimode horn, Milligan 7-9 | `horn_type dual_mode`: TE11 + TM11, TM11 level for minimum cross-pol, step/phasing geometry by mode matching | Brute-force aperture integration agrees to 1e-6; ~13–15 % TM11 like an HE11 mode; E-plane sidelobes −40 dB |
| Front-to-back, Milligan 8-10 | `back_radiation`: F/B, back-lobe density at D and 10 D, distances to 10 and 1 W/m² | Reproduces Milligan's example (43.8 dB) |
| Balanis Fig. 15.28 | `validation/balanis_fig15_28.py` | Within the flatness of the optimum; the chart's horns are pyramidal, so compared by beamwidth equivalence |
| Physical optics, Milligan 2-4 | `validation/po_subreflector.py`, `PO_SUBREFLECTOR.md` | Table 8-4 bounds the pure diffraction loss and matches it once the horn's near field is included, so it is kept as a combined allowance |
| Granet (2002), classical offset dual reflectors | `beamdesign/granet.py` (all 12 design options), closed-form Mizugutch solve for both offset duals, new `offset_cassegrain`, Granet's 21 construction parameters and the sub's CAD cut on every offset dual design sheet and in the GUI | All 12 options reproduce Granet's Table 5; our traced geometry matches his four examples to 1e-4 λ; GO gain − Table 8-4 matches his PO gains (Cassegrain within 0.05 dB). See `validation/GRANET_COMPARISON.md` |
| (from the reviews) | τ floor for elliptical apertures, slide-range fix (the true focus was cut off at −2 λ), offset Gregorian sizes for 1.2–6 m dishes, its move axis calibrated at the design range, min-power fallback ranking fix, many integration fixes | Round-2 reviews: physics, backend smoke matrix (38 runs) and GUI (74 designs × 5 tabs) |

**GUI:** every feature is wired in. New in the GUI:
* Studies dashboard and per-study ranked comparison;
* multi-antenna runs into a study folder, and "Re-evaluate all";
* the τ floor live in the form;
* ground-reflection inputs, rectenna polarisation and horn type;
* fan-beam feed and shaped-profile panels, and back-radiation figures;
* accessibility and formatting fixes.

## Phase 1: 200 W, 1 m² rectenna, 5–25 m (best coverage)

| Antenna | Dish | Mean in band | Worst range | Horn |
|---|---|---|---|---|
| **Offset Gregorian, dual-mode horn** | **0.80 m** | **95.1 %** | **77.5 %** | dual-mode 38° / 22 dB / S 0.08 |
| Offset Gregorian | 0.80 m | 91.4 % | 63.0 % | 38° / 18 dB / S 0.08 |
| Offset single, dual-mode horn | 0.80 m | 92.0 % | 67.0 % | dual-mode 32° / 12 dB |
| Offset single | 0.80 m | 90.4 % | 66.0 % | 32° / 12 dB / S 0.12 |
| Cassegrain (raised horn) | 2.00 m | 84.0 % | 51.0 % | 38° / 10 dB |
| Shaped Cassegrain | 2.00 m | 80.6–82.1 % | 39–41 % | aperture 10 dB |
| Cassegrain (vertex feed), ring focus | 2.00 m | 69.9 %, 67.4 % | | |
| Offset Cassegrain | 1.00 m | 52.9 % | 19.0 % | 18° / 14 dB / S 0.12 |

**Recommendation:** the offset Gregorian with a dual-mode horn, 0.80 m, 95.1 % mean coverage.
* Equal E/H patterns, so the CP quality is better.

**Changes since the first v4 run (Granet update, October 2026):**
* The Mizugutch geometry now comes from Granet's closed form. It finds valid 38° feed-cone geometries that the old
  numerical search missed.
* The horn search now also compares the clear clearance / sub-size trials.
* The final focus search now includes the sizing line, so a final design never needs more power than it was sized at.
* Effect on the Gregorian:
  * Dual-mode horn: 93.1 % → 95.1 %.
  * Conical horn: 0.80 m at 91.4 % instead of 0.90 m at 93.1 %. The sizing rule takes the smallest dish within the
    coverage tolerance, and 0.80 m now qualifies.
* **Offset Cassegrain (new):** a 1 m dish (about 19 λ) is too small. The sub must sit below the dish's lower edge,
  so it is only about 4 λ, and the horn is about as large as the sub. The result is poor (52.9 %), and below about
  20 λ no unblocked geometry exists.

**Shaping does not help here:** the shaped Cassegrain is not better than the classical one at Phase 1 size. The sub is
only about 6 λ and the coverage objective favours a defocused beam.

## Phase 2: 160 m, ground level, 1 × 5 m rectenna (least power for ≥ 90 %)

| Antenna | Size | Source power | × τ floor |
|---|---|---|---|
| **Offset fan-beam** | **5.0 × 1.25 m** | **747 W** | 1.61 |
| Offset Gregorian | 5.0 m | 1.31 kW | 7.2 |
| Offset single | 5.0 m | 1.55 kW | 8.4 |
| Shaped Cassegrain | 5.5 m | 1.77 kW | 10.4 |
| Cassegrain (raised horn) | 5.0 m | 1.87 kW | 10.2 |
| Cassegrain (vertex feed) | 5.5 m | 2.16 kW | 12.7 |
| Ring focus | 6.0 m | 2.29 kW | 14.3 |
| Offset Cassegrain | 1.5 m | 2.98 kW | 2.6 |

**With the ground reflection (3 m mounts, average ground):**
* The fan-beam still meets 90 % (6.0 × 1.5 m, 720 W). Its long side is vertical, so its beam is narrow vertically and
  barely lights the ground.
* The round dishes miss the target (88.4 % and 87.4 %).
* Mounting heights of about 8 m make the ground effect negligible for every type.

**Recommendation:** the fan-beam, 5 × 1.25 m, about 750 W, about half the round-dish power.
* Its feed is an elliptical-beam CP feed (26°, 14 dB edge taper, aspect 4).
* That feed still has to be designed; an array feed like Lee et al. 2026 is one option.
* If you want a round dish: the offset Gregorian at 5 m (1.31 kW) or the offset single at 5 m (1.55 kW).
* The offset Cassegrain sizes to only 1.5 m (2.98 kW).
  * Its clear geometries need a large offset and a sub of at most 0.2 D, and its feed cone is narrow (14–22°).
  * At 160 m a bigger dish does not pay back in this rectenna's band.

## Phase 3: 55–75 kft MSL, 2 km ground offset, transmitter at 1300 m, 1 × 25.5 m rectenna

| Antenna | Size | Source power | × τ floor |
|---|---|---|---|
| **Offset fan-beam** | **100 × 25 m** | **29.0 kW** | 1.58 |
| Offset fan-beam | 80 × 26.7 m (aspect 3) | 34.6 kW | — |
| Offset fan-beam | 60–70 m long side | 43.0–43.6 kW | — |
| Offset single | 50 m | 70.3 kW | 3.84 |
| Offset Cassegrain | 40 m | 71.7 kW | 2.52 |
| Cassegrain (raised horn) | 40 m | 78.6 kW | 2.77 |
| Offset Gregorian | 30 m | 96.5 kW | 1.92 |
| Shaped Cassegrain | 25 m | 123 kW | 1.71 |

**The fan-beam is the only way under 50 kW.**
* 60–70 m long apertures need about 43 kW; 100 × 25 m needs 29 kW.
* The 100 m design has an 86 m focal length and an 8° × 33° fan-beam feed: a large ground structure.
* Round dishes flatten out at about 70 kW, because the round spot must stay about 34 m wide to cover the strip.
* Of the dual reflectors, the new offset Cassegrain is the best round dish: 71.7 kW at 40 m.
  * It is unblocked and Mizugutch-corrected, and its envelope is 36.7 × 47.6 m.
  * The raised-horn Cassegrain needs 78.6 kW and the offset Gregorian 96.5 kW.

## Caveats

**Model limits:**
* Everything is GO + Fresnel aperture integration. Physical optics (or HFSS for the smaller designs) is the next
  check, especially for:
  * the Phase 1 5 m range;
  * the shaped Cassegrain's 6 λ sub.
* The fan-beam feed is idealised. Its cross-polarisation, the size of its real radiating aperture and how it is
  supported must come from an actual feed design.

**Ground reflection:**
* It needs the real mounting heights and the ground type.
* The fringes can be finer than the rectenna's cell pitch at tall mounts; there is a warning for this.

**Rectenna polarisation:** the 25–35 W/m² band is incident power density (confirmed 2026-10-03), which is what all
these runs use; the rectenna polarisation option only matters if the band is ever redefined as captured density.

**Back radiation:** the figures are Milligan's on-axis estimate; check them against the exposure limit that applies to
you.
