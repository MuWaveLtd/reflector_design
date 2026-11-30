# Power-beaming reflector design: conclusions

*October 2026. 5.79 GHz, LHCP, conical TE11 horn, 0.94 dB feed line. Written as slide points, each with its figure.
The figures are generated locally into `report/figures/` (not committed); the commands to regenerate them are at the
end.*

---

## Slide 1: Headline results

| Phase | Design | Result |
|---|---|---|
| 1 | 0.7 m offset Gregorian, 200 W, 20 m | **92 %** of the 1 m² rectenna at 25–35 W/m², 28.8 W RF on it |
| 1 | Same dish, 80 W, 10 m | 47 % in band, 24.8 W RF on it (centre slightly above 35 W/m²) |
| 2 | 5 m offset Gregorian, 160 m, 5 m² rectenna (scoping) | About **535 W** source, 45 dBi, 101 dBm EIRP |
| 3 | 35 m offset Gregorian, sub refocused per altitude, 55–75 kft | **88 kW** for 80 % of the wing panels at 25–40 W/m² at every altitude (verified) |
| 3 | 35 m offset Cassegrain, sub refocused | 81 kW (not yet verified at 55 kft) |

* A dual reflector meets Phase 1 at 20 m with 200 W.
* Phase 3 needs about **80–90 kW at 35 m**. Most of the saving from a bigger dish is gone above about 35–37.5 m.

---

## Slide 2: How the results were calculated, and why they can be trusted

* **Fast design model:** horn → ray trace through both reflectors → aperture field → near-field (Fresnel) propagation
  → textbook loss budget. This is the standard aperture method (Balanis Sec. 15.4.1; Milligan Ch. 8).
* **Validated against:**
  * a measured near-field power-beaming link (JPL Goldstone, 1975): 11.3 % measured vs 11.2–12.0 % modelled;
  * measured telescope beams (GBT, ALMA);
  * textbook formulas (Balanis, Milligan);
  * published PO results (Granet 2002);
  * two independent physical-optics (PO) codes.
* **One limit found and handled:** the ray model is wrong when a *small* subreflector (under about 30 λ) is moved to
  refocus.
  * Phase 1 and Phase 2 results therefore come from full vector PO, with the horn's own mouth field as the source.
  * Phase 3 subreflectors are 68–169 λ. A scaled PO check bounds the ray-model error.
* **Scaled PO check of moved subreflectors (figure):**
  * small moves (under about 25 mm) are within 1 %;
  * moves of 35–55 mm show up to 9 % at 1/4 scale and 6 % at 1/3 scale, which extrapolates to about 2 % at full size;
  * the offset Cassegrain's 200 mm moves are 3 % at 60 kft but 16 % at 55 kft. The 55 kft case is unresolved and may
    be a PO meshing artefact.

**Figure:** `figures/conclusions/po_vs_ray_sub_moves.png`

![PO vs ray model](figures/conclusions/po_vs_ray_sub_moves.png)

---

## Slide 3: Phase 1, 0.7 m offset Gregorian at 20 m with 200 W

* 92 % of the 1 m × 1 m rectenna at 25–35 W/m² (21–33 W/m²), **28.8 W** RF incident.
* Antenna gain **30.1 dBi**; EIRP **82.2 dBm** (200 W = 53.0 dBm, −0.94 dB line, +30.1 dBi).
* −3 dB spot at the rectenna: **1.83 m × 1.80 m (5.2°)**, close to the far-field HPBW (20 m ≈ 2D²/λ).
* The opposite hand (RHCP) is −45 dB at the rectenna, so a plain conical TE11 horn keeps LHCP clean.
* Tolerances:
  * subreflector position ±1 mm costs up to 4 points of coverage;
  * pointing 0.14° costs up to 2 points.

**Figures:** `figures/phase1/200W_0.7m_dish_20m/heatmap.png`, `.../radial.png`

![Phase 1 200 W heat map](figures/phase1/200W_0.7m_dish_20m/heatmap.png)
![Phase 1 200 W cuts](figures/phase1/200W_0.7m_dish_20m/radial.png)

---

## Slide 4: Phase 1, the same dish with 80 W at 10 m

* With the subreflector re-set by PO, **47 %** of the rectenna is in band (2.5 % above). Centre 35.6 W/m², edges about 8 W/m².
* **24.8 W** RF incident. Gain 28.9 dBi, EIRP 77.0 dBm. −3 dB spot 1.12 m × 1.09 m (6.4° × 6.2°).
* 80 W cannot fill a 1 m² rectenna at 25 W/m² at 10 m: the spot is smaller than the rectenna. A 0.5 m dish is worse
  (2.8 % in band, 19.3 W).
* **Conclusion:** use 200 W at 20 m for the Phase 1 demonstration. 80 W is only viable on a smaller rectenna or with a
  lower density target.

**Figures:** `figures/phase1/80W_0.7m_dish_10m/heatmap.png`, `.../radial.png`

![Phase 1 80 W heat map](figures/phase1/80W_0.7m_dish_10m/heatmap.png)

---

## Slide 5: Phase 2 scoping, 5 m dish at 160 m

* 5 m offset Gregorian, fixed focus, 5 m² square rectenna (2.24 m side), 25–35 W/m².
* **Best estimate (PO):**
  * about **535 W** source, 45.1 dBi, EIRP **101.4 dBm**;
  * −3 dB spot 2.87 m (1.03°);
  * 64 % of the rectenna in band (13 % above), **144 W** RF incident.
* At 160 m the 5 m dish is deep in its near field (0.17 × 2D²/λ). There PO shows a narrower, peakier spot than the
  ray model, which predicted 75 % in band at 621 W. PO numbers are quoted.
* 80 % in band was not reached at 5 m. A size trade-off and PO-based refocus would be the next step.

*(Data only: `figures/phase2/5m_offset_gregorian_160m/summary.md`.)*

---

## Slide 6: Phase 3, the problem

* **Rectenna:** 12 wing panels, 25.6 m² over a 35 m span but only about 1 m of chord. They are assumed level.
* **Geometry:** 55–75 kft, 2 km horizontal offset, transmitter at 1300 m. Slant range 15.6–21.7 km; the beam
  arrives 5.3–7.4° from vertical.
* **Requirement:** at least 80 % of the panel area at **25–40 W/m²** at **every** altitude. The transmitter power may
  change with altitude; the required power is the worst altitude's.
* **Physical limit:**
  * a 35 m dish cannot make a spot narrower than about λR/D = 23–32 m, but the wing is only about 1 m wide;
  * so most of the beam passes beside the wing: about 0.7–0.8 kW lands on the panels out of 60–90 kW transmitted;
  * this is set by diffraction, not by the design.

---

## Slide 7: Phase 3 trade-off, dish size against power

* 48 designs: 25–45 m × three dual-reflector types × fixed or refocused subreflector, each with its own horn search.
* **Best power at each size:**
  * 25 m: 133 kW;
  * 30 m: 99 kW;
  * 32.5 m: 89 kW;
  * **35 m: 88 kW** (offset Gregorian, verified; 81 kW offset Cassegrain, unverified);
  * 37.5 m: 75–84 kW;
  * 40 m: 73–88 kW.
* **Diminishing returns above about 35 m.** Each 2.5 m of diameter saves about 15–20 kW up to 32.5 m, then only a few kW.
* **Fixed focus** bottoms out at about 92 kW (32.5–35 m) and gets worse for bigger dishes: a big fixed dish cannot
  spread its beam enough at 55 kft.
* **Refocusing** (moving the subreflector per altitude) keeps the curve falling.

**Figure:** `figures/phase3/tradeoff_25-40Wm2/power_vs_diameter.png` (table: `tradeoff.md`)

![Power vs diameter](figures/phase3/tradeoff_25-40Wm2/power_vs_diameter.png)

---

## Slide 8: Phase 3 at 35 m, the three candidate designs

| 35 m design | Source power needed | Moves | Confidence |
|---|---|---|---|
| Offset Gregorian, fixed focus | 92.4 kW | none | Verified; simplest hardware |
| **Offset Gregorian, sub refocused** | **88.2 kW** | ≤ 16 mm | **Verified (recommended)** |
| Offset Cassegrain, sub refocused | 81.0 kW | 100–220 mm | 60 kft verified (3 %); 55 kft open (worst case about 87 kW) |

* The recommended design needs 61 kW at 55 kft rising to 88 kW at 75 kft. Gain 64.1–64.3 dBi; EIRP 141.2–142.6 dBm.
* Its −3 dB spot grows from 30.5 m to 41.7 m. All 12 panels sit near or inside the −3 dB contour.
* **Peak density stays at or below 40 W/m²** at every altitude, and RF on the panels is about 0.7–0.8 kW.
* Under the stricter 25–35 W/m² band the same dish needs 102–137 kW (refocused or fixed). The 40 W/m² cap is worth
  about 15–35 % of the transmitter power.

**Figures:**
* comparison: `figures/phase3/comparison_35m_25-40Wm2/fixed_vs_refocused.png`;
* recommended design: `figures/phase3/35m_offset_gregorian_refocused_25-40Wm2/heatmap_55kft.png`, `heatmap_75kft.png`,
  `radial_55kft.png`, `radial_75kft.png`.

![35 m comparison](figures/phase3/comparison_35m_25-40Wm2/fixed_vs_refocused.png)
![35 m Gregorian 55 kft](figures/phase3/35m_offset_gregorian_refocused_25-40Wm2/heatmap_55kft.png)
![35 m Gregorian 75 kft](figures/phase3/35m_offset_gregorian_refocused_25-40Wm2/heatmap_75kft.png)

---

## Slide 9: Why refocusing helps, and why the Cassegrain is promising

* Without refocusing, the dish must be set up for the hardest altitude. The spot then grows from 31 m to 42 m between
  55 and 75 kft, and the power rises with it.
* Moving the subreflector a few mm per altitude reshapes the beam to suit each range.
* The offset Cassegrain's large moves also make the spot **oval**: at 55 kft it is 32 m along the span and 28 m along
  the chord. Less power falls beside the wing.
* That is the effect a shaped reflector would aim for. A first bound showed no shaping gain at 25 m; larger dishes
  were not finished.

**Figure:** `figures/phase3/35m_offset_cassegrain_refocused_25-40Wm2/heatmap_55kft.png`

![Offset Cassegrain 55 kft](figures/phase3/35m_offset_cassegrain_refocused_25-40Wm2/heatmap_55kft.png)

---

## Slide 10: Sensitivities and what is not modelled

* **Pointing:** the tracking must hold about **0.01°** (a 3 m spot shift costs about 2 points of coverage; 5 m costs
  5–6).
* **Dish surface:** 0.5 mm rms is assumed. 1 mm costs about 0.2 dB (4 %), 2 mm about 1 dB.
* **Weather:** rain can cost up to about 1 dB at 5.8 GHz on these paths; gaseous loss is negligible. Neither is in the
  numbers.
* **Not modelled:** aircraft roll, pitch and blockage; panel dihedral and wing bending (panels taken level); ground
  multipath at the Phase 1 site; rectenna re-radiation.
* **Model accuracy:**
  * Phase 1 and Phase 2: about ±3–4 % (two PO codes), plus ±0.15 dB on the absolute horn power;
  * Phase 3: within about 2 % for fixed focus and small subreflector moves.

---

## Slide 11: Deliverables and next steps

* **Hand-off data for the rectenna team:**
  * per-altitude CSVs of incident power density on a 0.1 m grid out to the −3 dB radius plus the wing half-span;
  * metadata, a README, and check values for verifying the read (−3 dB radius, grid power, spot values).
  * Located in each Phase 3 design folder under `rectenna_density_csv/`.
* **Next steps:**
  1. Settle the offset Cassegrain 55 kft PO result (possible meshing artefact). If it holds, 35 m needs 81 kW.
  2. Finish the shaped-beam bound for 30–45 m to see whether a non-circular beam is worth designing.
  3. Replace the in-band proxy with the rectenna team's efficiency-versus-density curve, so designs are scored on DC
     power.
  4. Full-wave (HFSS) check of the Phase 1 antenna before hardware.
  5. Phase 2: size trade-off with PO-based refocusing to reach 80 % in band.

---

### Regenerating the figures

```
python -m validation.presentation_results phase1 designs/req_oct8/p1_200W_20m 20 2.59 0 200 report/figures/phase1/200W_0.7m_dish_20m
python -m validation.presentation_results phase1 designs/req_oct8/p1_200W_20m 10 41.42 -33.66 80 report/figures/phase1/80W_0.7m_dish_10m
python -m validation.presentation_results phase2 designs/presentation_oct/phase2_offset_gregorian_5m_160m report/figures/phase2/5m_offset_gregorian_160m 535
python -m validation.phase3_tradeoff report designs/tradeoff_25-40 report/figures/phase3/tradeoff_25-40Wm2
python -m validation.presentation_results phase3 designs/tradeoff_25-40/offset_gregorian_refocus_35m report/figures/phase3/35m_offset_gregorian_refocused_25-40Wm2
python -m validation.conclusions_figures
```
