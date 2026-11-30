# Phases 2 and 3: RF power and dish size for long-strip rectennas

**Requirement.** Same density band as Phase 1, 25–35 W/m² at 5.79 GHz, LHCP. A design meets it when **≥ 90% of the
rectenna area is in band at every distance**.

| | Rectenna | Distances |
|---|---|---|
| **Phase 2** | 1 m × 5 m (5 m²) | 100–150 m, in 10 m steps |
| **Phase 3** | 1 m × 29 m (29 m²) | 50 000–75 000 ft (15.24–22.86 km), in 5000 ft steps |

**What was run.**
* All five antenna models, each sized for the **least source power** (`--objective min_power --target 90`).
* Phase 2 dish candidates: 0.5–5 m. Phase 3: 5–50 m.
* Feed-line loss: 0.94 dB, the Phase 1 value. "Source power" is before that loss; "into horn" is after it.
* Outputs: `designs/phase2_1x5m_100-150m/<antenna>/` and `designs/phase3_1x29m_50-75kft/<antenna>/`. Each has a build
  sheet, an operating table and a beam table.
* Regenerate with `python validation/run_phases.py`. Re-tabulate with `python validation/summarise_phases.py`.

## Answer

| | Best model | Dish | Source power needed | Into horn | RF on the rectenna |
|---|---|---|---|---|---|
| **Phase 2** | Offset single reflector | **1.25 m** | **3.0 kW** | 2.4 kW | 142–153 W (28–31 W/m² mean) |
| **Phase 3** | Offset single reflector | **30 m** | **116 kW** | 94 kW | 809–891 W (28–31 W/m² mean) |

The offset single reflector needs the least power in both phases. The raised Cassegrain is close: 3.7 kW at 3 m for
Phase 2, and 122 kW at 30 m for Phase 3.

**Phase 2: a bigger dish does not help these models.**
* Above 1.5 m, every model except the Cassegrains misses the 90% target at some distance. The raised-horn
  Cassegrain meets it up to 3 m; the vertex-fed one at 2–3.5 m and at 5 m.
* At 100–150 m a 1.25–1.5 m dish's own beam is already about the right width: −3 dB spot 6.4–7.9 m.
* A larger dish is in its near field there. Its focus control must spread the beam, and the horn slide or
  subreflector travel runs out first.

**Phase 3: a bigger dish stops helping at about 30 m.**
* Power falls as roughly 1/D² up to 30 m, then flattens: 113 kW at 40 m and 50 m.
* At 22.9 km the spot must stay at least 29 m long, so a larger dish only has to be defocused back to that size.

## Why the power is so high: a round beam on a thin strip

All five models have circular apertures, so they make round beams.
* **What a round beam must do:** keep 25–35 W/m² (a 1.4:1 band) out to the strip's corners, so it is about as wide
  as the strip is long in *both* directions.
* **Where the power goes:** most of it lands beside the 1 m-wide strip.
* **How much reaches the strip:** only **5.9%** of the horn power in Phase 2 and **0.9%** in Phase 3. The rest is
  spread around the rectenna at roughly the same density, which matters for safety.

**The Phase 3 power is set by physics, not by the model.**
* The density needs an effective radiated power of about 35·4πR² ≈ 2×10¹¹ W (113 dBW) at 22.9 km.
* 63.2 dBi of gain at that range then needs about 94 kW into the horn.
* An independent 30 m × 30 m aperture estimate (`validation/elongated_aperture_bound.py`) gives 93 kW. The two agree.

**An elongated aperture would help Phase 2 a lot, and Phase 3 only at absurd sizes.** The estimate uses an idealised
rectangular aperture with separate focus in x and y. It is a bound, not a design: none of the five models can make an
elongated beam.
* **Phase 2:** a 6 m × 0.75 m aperture needs about **1.0 kW**, against 3.0 kW for the best round dish. Its beam is
  narrow across the 1 m width and wide along the 5 m length, so about 22% of the power reaches the strip instead of
  6%. A cylindrical or shaped reflector of that kind is worth a dedicated design if Phase 2 power matters.
* **Phase 3:**
  * The 1 m width at 15–23 km is far below the diffraction limit of any practical antenna, so only extra aperture
    across the strip helps.
  * A 60 m × 30 m aperture needs about 47 kW, and 120 m × 30 m about 23 kW.

## Phase 2 details (1 m × 5 m, 100–150 m)

| Antenna | Dish (m) | Source power needed | Into horn | Worst distance in band | RF on rectenna (min) | Horn→rectenna | Gain, nominal (dBic) |
|---|---|---|---|---|---|---|---|
| Offset single | 1.25 | **3.0 kW** | 2.4 kW | 90.1% | 142 W | 5.9% | 35.58 |
| Cassegrain (raised horn) | 3.00 | **3.7 kW** | 3.0 kW | 90.1% | 144 W | 5.0% | 42.19 |
| Cassegrain (vertex feed) | 3.50 | **4.0 kW** | 3.2 kW | 90.1% | 134 W | 4.4% | 44.06 |
| Offset Gregorian | 1.00 | **4.8 kW** | 3.9 kW | 90.1% | 136 W | 3.5% | 33.09 |
| Ring focus | 0.75 | **8.1 kW** | 6.5 kW | 90.1% | 134 W | 2.1% | 30.90 |

Source power needed for each dish size. "—" means the dish misses the 90% target at some distance; the worst distance's
in-band share is in brackets.

| Antenna | 0.5 m | 0.75 m | 1 m | 1.25 m | 1.5 m | 2 m | 2.5 m | 3 m | 3.5 m | 4 m | 4.5 m | 5 m |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Offset single | 15.4 kW | 7.2 kW | 4.3 kW | **3.0 kW** | 3.0 kW | — (85%) | — (82%) | — (86%) | — (82%) | — (77%) | — (72%) | — (64%) |
| Cassegrain (raised horn) | 41.9 kW | 14.7 kW | 7.6 kW | 6.9 kW | 6.2 kW | 5.4 kW | 4.7 kW | 3.7 kW | — (89%) | — (82%) | — (80%) | — (73%) |
| Cassegrain (vertex feed) | 33.4 kW | 11.6 kW | 9.9 kW | 14.1 kW | 19.2 kW | 12.9 kW | 9.5 kW | 6.3 kW | 4.0 kW | — (82%) | — (72%) | 6.6 kW |
| Offset Gregorian | 17.5 kW | 8.2 kW | 4.9 kW | — (74%) | — (60%) | — (46%) | — (36%) | — (29%) | — (25%) | — (22%) | — (21%) | — (22%) |
| Ring focus | 18.8 kW | 8.1 kW | 32.4 kW | — (73%) | — (57%) | — (65%) | — (52%) | — (49%) | — (53%) | — (54%) | — (54%) | — (58%) |

**Offset 1.25 m, per distance**

| Distance (m) | 100 | 110 | 120 | 130 | 140 | 150 |
|---|---|---|---|---|---|---|
| Source (W) | 2842 | 2596 | 2232 | 2420 | 2694 | 2993 |
| RF on rectenna (W) | 152 | 152 | 153 | 149 | 145 | 142 |
| Density min–max (W/m²) | 23.1–34.9 | 23.1–34.8 | 23.2–34.9 | 23.4–33.6 | 23.6–32.3 | 23.8–31.2 |
| Gain at the range (dBic) | 32.8 | 34.0 | 35.5 | 35.6 | 35.6 | 35.6 |
| −3 dB spot, x × y (m) | 6.6 × 6.6 | 6.5 × 6.5 | 6.4 × 6.4 | 6.8 × 6.8 | 7.3 × 7.3 | 7.9 × 7.9 |

The end ranges set the amplifier size: 3.0 kW at 150 m and 2.8 kW at 100 m. At 120 m the design needs only 2.2 kW.
Single-reflector CP squint walks the spot by 0.31–0.47 m. Aim the dish as the build sheet says; without aiming the
in-band share falls to 85–88%.

## Phase 3 details (1 m × 29 m, 50 000–75 000 ft)

| Antenna | Dish (m) | Source power needed | Into horn | Worst distance in band | RF on rectenna (min) | Horn→rectenna | Gain, nominal (dBic) |
|---|---|---|---|---|---|---|---|
| Offset single | 30 | **116.3 kW** | 93.7 kW | 90.0% | 809 W | 0.9% | 63.23 |
| Cassegrain (raised horn) | 30 | **122.2 kW** | 98.4 kW | 90.0% | 810 W | 0.8% | 63.01 |
| Offset Gregorian | 30 | **126.8 kW** | 102.1 kW | 90.0% | 818 W | 0.8% | 62.64 |
| Cassegrain (vertex feed) | 25 | **160.8 kW** | 129.5 kW | 90.0% | 795 W | 0.6% | 61.71 |
| Ring focus | 20 | **203.6 kW** | 164.0 kW | 90.0% | 780 W | 0.5% | 60.54 |

Source power needed for each dish size. "—" means the dish misses the 90% target; the worst distance's in-band share is
in brackets.

| Antenna | 5 m | 7.5 m | 10 m | 12.5 m | 15 m | 20 m | 25 m | 30 m | 35 m | 40 m | 50 m |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Offset single | 3.51 MW | 1.57 MW | 891 kW | 576 kW | 406 kW | 236 kW | 158 kW | **116 kW** | 114 kW | 113 kW | 113 kW |
| Cassegrain (raised horn) | 4.13 MW | 1.80 MW | 1.01 MW | 638 kW | 441 kW | 253 kW | 168 kW | 122 kW | 129 kW | 132 kW | 132 kW |
| Offset Gregorian | 4.03 MW | 1.76 MW | 1.02 MW | 662 kW | 466 kW | 273 kW | 184 kW | 134 kW | — (88%) | — (63%) | — (57%) |
| Cassegrain (vertex feed) | 3.76 MW | 1.63 MW | 907 kW | 582 kW | 408 kW | 237 kW | 161 kW | 351 kW | 376 kW | 348 kW | 339 kW |
| Ring focus | 3.04 MW | 1.34 MW | 756 kW | 489 kW | 345 kW | 204 kW | — (83%) | — (68%) | — (60%) | — (57%) | — (57%) |

**Offset 30 m, per distance**

| Distance | 50 000 ft (15.2 km) | 55 000 ft | 60 000 ft | 65 000 ft | 70 000 ft | 75 000 ft (22.9 km) |
|---|---|---|---|---|---|---|
| Source (kW) | 100.0 | 76.3 | 82.6 | 92.9 | 104.1 | 116.3 |
| RF on rectenna (W) | 888 | 891 | 863 | 840 | 823 | 809 |
| Density min–max (W/m²) | 23.3–34.9 | 23.1–35.0 | 23.4–33.3 | 23.6–31.9 | 23.8–30.8 | 24.0–30.0 |
| Gain at the range (dBic) | 61.0 | 63.0 | 63.2 | 63.2 | 63.2 | 63.2 |
| −3 dB spot, x × y (m) | 38 × 38 | 37 × 37 | 40 × 40 | 44 × 44 | 47 × 47 | 50 × 50 |

**The far end sets the amplifier size: 116 kW at 75 000 ft.**
* At 50 000 ft the 30 m dish has to be defocused to spread its beam, so it needs 100 kW rather than the 52 kW that a
  constant far-field gain would give.
* A 20–25 m dish is worth considering if the near end matters more. It needs 158–236 kW at 75 000 ft.

**Practical notes**
* **CP squint:** the walk is 1.4–2.1 m at these distances, so the dish must be aimed. Unaimed, the in-band share is
  88–90%.

## Caveats

* **Surface accuracy.** The surface rms is the Phase 1 default (0.5 mm main, 0.3 mm sub). A real 30 m dish is more
  likely 1–2 mm rms. At 1.5 mm, Eq. 8-69 adds about 0.5 dB over the 0.5 mm default, which is roughly 12% more power. Set it under Advanced in
  the GUI, or with `surface_rms_main_m`.
* **Model range.** Internal choices are scaled from the 1 m-class designs: f/D, the 32° / 18 dB feed, the sub sizes
  in wavelengths and the clearances.
  * For 20–50 m dishes they are reasonable, but not optimised for that size.
  * For a 30 m Cassegrain, a larger subreflector than the GO minimum would cut diffraction loss.
  * Use these figures for sizing, not as a final design.
* **Least power sits at the band edges.** The least-power solution puts the coolest in-band cell exactly at 25 W/m².
  Allow margin for pointing error, atmospheric loss and model error. At 5.8 GHz the slant path to 15–23 km costs
  about 0.05–0.1 dB in clear air, and up to about 0.5 dB through rain near the ground.
* **The guard is what keeps these results honest.** With an unlimited power limit, the least-power search could
  otherwise hold the cells in band with the flank of a beam steered off the rectenna: 1.2 MW from a 2 m Gregorian in
  Phase 2. The search now rejects any setting that puts more than 1.25 × 35 W/m² beside the rectenna
  (`beamdesign/nearfield.py`, `GUARD_FACTOR`).
* **Exposure and airspace.** Densities of about 25–35 W/m² extend well beyond the rectenna: a 6–8 m spot in Phase 2,
  and 40–50 m at 15–23 km in Phase 3. That is above the 10 W/m² general-public limit, and Phase 3 crosses controlled
  airspace.

## Study: 15.4–20 km, 20–35 m dish, 50 kW source

**Inputs.**
* Same rectenna as Phase 3: 1 m × 29 m at 25–35 W/m².
* A fixed **50 kW source**, which is 40.3 kW into the horn after the 0.94 dB feed line.
* Distances 15.4, 16.4, 17.4, 18.4, 19.4 and 20 km.
* Dish candidates 20, 22.5, 25, 27.5, 30, 32.5 and 35 m.
* Goal: the most rectenna area in band at this power (the coverage objective).
* Outputs are in `designs/study_15-20km_50kW/<antenna>/`. Re-run with `python validation/run_phases.py study50kw`.

### Answer: the ring focus with the largest dish, 35 m

| Antenna (35 m) | Mean in band | Worst / best distance | RF on rectenna | Peak density on the rectenna | Gain, nominal |
|---|---|---|---|---|---|
| **Ring focus** | **57.1%** | **44.0%** / 64.7% | 673–793 W | 28.0–35.0 W/m² | 65.44 dBic |
| Offset single | 40.9% | 0.0% / 72.0% | 586–829 W | 22.9–35.0 W/m² | 64.57 dBic |
| Cassegrain (vertex feed) | 39.8% | 0.0% / 66.4% | 585–801 W | 23.6–35.0 W/m² | 64.72 dBic |
| Cassegrain (raised horn) | 36.2% | 0.0% / 70.7% | 559–824 W | 21.9–35.0 W/m² | 64.38 dBic |
| Offset Gregorian | 33.7%\* | 0.0% / 68.1% | 547–812 W | 21.7–35.0 W/m² | 63.98 dBic |

\* The final 2-D subreflector search gives 33.7%. The dish-sizing sweep below (1-D) gives 27.5%.

Mean in band by dish size. The biggest dish wins for every antenna, and nothing below 27.5 m reaches 25 W/m² at
these distances.

| Antenna | 20 m | 22.5 m | 25 m | 27.5 m | 30 m | 32.5 m | 35 m |
|---|---|---|---|---|---|---|---|
| Ring focus | 0% | 0% | 0% | 11.8% | 26.3% | 42.6% | **57.1%** |
| Offset single | 0% | 0% | 0% | 0% | 9.6% | 26.2% | 40.9% |
| Cassegrain (vertex feed) | 0% | 0% | 0% | 0% | 12.2% | 25.8% | 39.8% |
| Cassegrain (raised horn) | 0% | 0% | 0% | 0% | 6.6% | 18.6% | 36.2% |
| Offset Gregorian | 0% | 0% | 0% | 0% | 0% | 16.9% | 27.5% |

**Ring focus, 35 m, per distance**

| Distance | 15.4 km | 16.4 km | 17.4 km | 18.4 km | 19.4 km | 20.0 km |
|---|---|---|---|---|---|---|
| In band | 57.8% | 61.2% | 64.7% | 62.3% | 52.6% | 44.0% |
| Source set to | 42.3 kW | 43.7 kW | 48.1 kW | 50.0 kW | 50.0 kW | 50.0 kW |
| Density min–max (W/m²) | 11.9–35.0 | 13.4–35.0 | 15.0–35.0 | 15.7–33.1 | 15.3–29.8 | 15.0–28.0 |
| RF on rectenna | 750 W | 773 W | 793 W | 770 W | 707 W | 673 W |
| Gain at range | 64.9 dBic | 65.3 | 65.4 | 65.4 | 65.4 | 65.4 |
| −3 dB spot | 24 × 24 m | 25 × 25 | 26 × 26 | 28 × 28 | 29 × 29 | 30 × 30 |

### Why the ring focus wins here but not in Phase 3

**At 50 kW the problem is power-limited.**
* 50 kW at the source, with 65 dBi of gain, puts only about 28 W/m² at the centre of the spot at 20 km.
* So the design with the most gain puts the most area above 25 W/m².
* The ring focus reaches **77.6% aperture efficiency**, against 61–66% for the others, so it has 0.7–1.5 dB more gain.
  * Its geometry sends the strong centre of the horn beam to the dish's outer rim, which illuminates the aperture
    more evenly.
  * At 35 m its subreflector is 101λ, so diffraction loss is negligible (0.085 dB).
  * This aperture-distribution model was checked against Milligan Table 8-10 (spillover within 0.004 dB, taper
    loss within 0.03 dB).
* The offset dish, by contrast, falls to 0% at 19.4–20 km: its peak density there is only 23–24 W/m².

**At higher power the ranking reverses.** Searching for the least power that gives ≥ 90% in band at every distance,
with the dish fixed at 35 m:

| Antenna (35 m) | Source power for ≥ 90% at 15.4–20 km |
|---|---|
| Offset single | **111 kW** (largest at 15.4–16.4 km, where it has to defocus) |
| Ring focus | **cannot reach 90% at any power**: 60–77% in band at most |

The ring focus beam is high-gain but not flat enough across 29 m to hold the 1.4:1 band, which is why the offset dish
won Phase 3.

### Recommendation

* **If 50 kW is a hard limit:** use a **35 m ring focus**.
  * It keeps 44–65% of the strip in band at every distance and puts 670–790 W on the rectenna.
  * It is the only design that keeps some of the strip in band at 20 km.
  * Every design's coverage is still rising at 35 m, so a larger ring focus would do better.
* **If the 25–35 W/m² band must cover ≥ 90% of the strip:** no design does it at 50 kW. Plan on a **35 m offset
  reflector with about 111 kW**; Phase 3 found 116 kW for 30 m out to 22.9 km.
* **Caveats:**
  * Each model uses the Phase 1 horn (18 dB edge taper), tuned for even coverage on the 1 m² rectenna.
  * An offset or Cassegrain with a horn re-optimised for gain (about 10–12 dB taper) would close part of the 0.9 dB
    gap to the ring focus. That trade is not in the current models.
  * The ring focus needs a 5.25 m subreflector, held about 9–10 m above the vertex.
