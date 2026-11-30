# Final designs: Phase 1 and Phase 3

All runs:
* 5.79 GHz, LHCP;
* target band 25–35 W/m² on the rectenna surface;
* feed-line loss 0.94 dB;
* every antenna model run, each with its own horn search (smooth-wall conical TE11).

Regenerate with `python validation/run_phases.py phase1final phase3final`, and the tables with
`python validation/summarise_final.py`.

The **τ floor** is the least source power that *any* dish of that size could use, from the Goubau–Schwering
beam-collection ceiling (`beamdesign/tau.py`). It is a hard physical bound that no design beats.

---

## Phase 1: 200 W, 1 m × 1 m rectenna, 5–25 m

**Goal:** the best mean in-band coverage at 200 W, over 9 ranges (5–25 m in 2.5 m steps) and dishes of 0.5–2.0 m.

| Antenna | Dish | Mean in band | Worst range | Horn (θ0 / taper / S) | Gain | τ floor |
|---|---|---|---|---|---|---|
| **Offset Gregorian** | **0.90 m** | **92.9%** | 73.5% (5 m) | 32° / 22 dB / 0.08 | 31.9 dBic | 88 W |
| Offset single | 0.80 m | 90.8% | 67.0% (5 m) | 32° / 12 dB / 0.12 | 32.1 dBic | 108 W |
| Cassegrain (raised horn) | 2.00 m | 84.0% | 51.0% (25 m) | 38° / 10 dB / 0.08 | 39.1 dBic | 33 W |
| Cassegrain (vertex feed) | 2.00 m | 69.9% | 34.0% | 18° / 10 dB / 0.08 | 38.8 dBic | 33 W |
| Ring focus | 2.00 m | 67.4% | 27.0% | 32° / 8 dB / 0.12 | 39.2 dBic | 33 W |

### Recommended: offset Gregorian, 0.90 m (`designs/phase1_final_1m_5-25m_200W/offset_gregorian/`)

**Main dish:**
* D = 900 mm, f = 448.5 mm;
* centre offset H = 600.0 mm, lower-rim clearance 150 mm;
* rim cone ψe = 40°.

**Ellipsoidal subreflector:**
* rim chord 310.7 mm;
* e = 0.355, 2a = 514.3 mm, magnification 2.10;
* axis tilt β = 28.07°, feed tilt α = 55.42°;
* the Mizugutch condition holds exactly (0.525225 = 0.525225), so there is no CP squint;
* the nominal blockage check is clear.

**Horn:**
* aperture Ø 127.7 mm (2.5 λ), flare 352 mm, 7.46° half-angle;
* S = 0.08, 22 dB taper at the 32° cone, 17.1 dBic.

**Focus control:** the subreflector moves with range:

| Range | 5 m | 7.5 m | 10 m | 12.5 m | 15 m | 17.5 m | 20 m | 22.5 m | 25 m |
|---|---|---|---|---|---|---|---|---|---|
| Sub dx / dz (mm) | 68.3 / −83.6 | 69.5 / −58.0 | 58.5 / −48.7 | 47.9 / −39.6 | 35.3 / −31.6 | 25.5 / −21.9 | 13.9 / −13.9 | 1.0 / −1.0 | −11.6 / 11.1 |
| In band | 73.5% | 91.5% | 95.5% | 95.0% | 95.0% | 95.5% | 96.5% | 97.0% | 97.0% |
| Source set to | 197 W | 200 W | 195 W | 198 W | 199 W | 198 W | 200 W | 185 W | 200 W |
| Density min–max (W/m²) | 10.2–36.7 | 18.0–34.8 | 21.1–35.0 | 22.6–35.0 | 22.1–34.9 | 22.7–34.9 | 22.5–34.9 | 23.1–34.9 | 23.2–34.1 |
| RF on rectenna | 27 W | 30 W | 30 W | 30 W | 30 W | 30 W | 30 W | 30 W | 30 W |
| τ / η_max | 3.08 / 100% | 2.05 / 98.5% | 1.54 / 90.7% | 1.23 / 78.1% | 1.03 / 65.2% | 0.88 / 53.9% | 0.77 / 44.7% | 0.69 / 37.4% | 0.62 / 31.6% |

**Notes:**
* **200 W is enough:** the τ floor for this dish is 88 W, and the design uses 2.26 × that, which is normal headroom.
* **Weakest range:** 5 m (73.5%), where the beam has to be spread hardest.
* **Simpler alternative:** the offset single dish (0.80 m, 90.8%) is a single reflector with a sliding horn. It has
  a 0.34° CP squint to aim out.
* **Gregorian dish sizes ≥ 1.2 m:** no feasible geometry was found.

**Check in HFSS first:**
* the 5 m row, where the subreflector move is largest and closest to a caustic;
* the 6 λ subreflector's diffraction loss. The model uses Table 8-4 as an upper bound, with the 22 dB taper clamped
  to 15 dB.

### Horn length: the search widened to short horns

The search was re-run with S = 0.08–0.40 (S ≈ 0.375 is the optimum-gain conical horn):
`designs/phase1_final_shorthorns_1m_5-25m_200W/`, `python validation/run_phases.py phase1short`.

**Result:** all five models kept their horns.

**Why short horns don't win here:** phase error broadens the horn pattern, so a short horn needs a larger aperture
to hold a heavy taper.
* At 22 dB, a horn with S ≥ 0.16 needs a 186–224 mm aperture.
* That is too wide to sit beside the ray paths in the 0.90 m Gregorian.

Lighter-taper compact horns do fit. The search did not reach them (it sweeps S only at the winning taper), so they
were evaluated directly on the 0.90 m dish with the full model (`validation/compact_horn_trade.py`):

| Horn (θ0 / taper / S) | Aperture | Flare (+ 25 mm waveguide) | Mean in band | Worst range |
|---|---|---|---|---|
| 32° / 22 dB / 0.08 (chosen) | 128 mm | 352 mm | **92.9%** | 73.5% |
| 32° / 22 dB / 0.12 | 134 mm | 262 mm | 92.2% | 75.0% |
| 32° / 20 dB / 0.12 | 127 mm | 230 mm | 92.3% | 77.0% |
| **32° / 18 dB / 0.12 (compact)** | **121 mm** | **205 mm** | **91.8%** | **79.5%** |
| 32° / 20 dB / 0.16 | 137 mm | 202 mm | 89.7% | 74.5% |
| 32° / 18 dB / 0.16 | 126 mm | 166 mm | 90.1% | 76.5% |
| 32° / 18 dB / 0.20 | 136 mm | 158 mm | 87.6% | 71.0% |

**Compact alternative:** 32° / 18 dB / S 0.12, with full build files in
`.../offset_gregorian_compact_horn/`.
* **Horn:** 121 mm aperture (2.34 λ), 205 mm flare (4.0 λ), 11.8° flare half-angle, 16.5 dBic.
* **Coverage:** 1.1 points lower on the mean, and the best worst-range of all (79.5% at 5 m).
* **Proportions:** close to commercial C-band conical horns.
* **Retuning:** the subreflector moves are slightly larger (106 / −87 mm at 5 m).

**Solver fix:** the horn taper solver now returns the smallest aperture that reaches the taper. Phase error makes
the level non-monotonic, and plain bisection could return a larger root. This changes 4 of 135 grid horns (22–24 dB
only), none of which is a chosen design.

---

## Phase 3: 1 m × 25.5 m rectenna, aircraft at 55–75 kft, 2 km ground offset, transmitter at 1300 m

**Geometry:**
* altitudes are MSL and the transmitter aperture is at 1300 m MSL, so the height above the transmitter is
  15.46–21.56 km;
* with the 2 km ground offset, the slant range is **15.59–21.65 km** at **82.6–84.7° elevation**;
* the level rectenna has its long axis towards the transmitter (heading 0);
* the beam tracks the rectenna;
* coverage is evaluated on the projected rectenna.

**Goal:** the least source power with ≥ 90% of the rectenna in band at every altitude, over dishes of 20–50 m.

| Antenna | Dish | Source power needed | τ floor (same dish) | ÷ floor | Horn (θ0 / taper / S) | Gain |
|---|---|---|---|---|---|---|
| **Offset single** | 45 m | **73.6 kW** | 22.5 kW | 3.27× | 38° / 22 dB / 0.12 | 66.1 dBic |
| **Offset single (recommended size)** | **35 m** | **77.5 kW** | 37.0 kW | 2.10× | 26° / 18 dB / 0.08 | 64.7 dBic |
| Cassegrain (raised horn) | 40 m | 78.6 kW | 28.4 kW | 2.77× | 38° / 22 dB / 0.12 | 65.0 dBic |
| Offset Gregorian | 30 m | 97.1 kW | 50.2 kW | 1.93× | 26° / 14 dB / 0.08 | 63.5 dBic |
| Cassegrain (vertex feed) | 30 m | 108.7 kW | 50.2 kW | 2.16× | 16° / 12 dB / 0.08 | 63.3 dBic |
| Ring focus | 25 m | 120.0 kW | 72.2 kW | 1.66× | 38° / 14 dB / 0.08 | 62.6 dBic |

**Source power needed by dish size** ("—" means it misses 90% at some altitude):

| Antenna | 20 m | 25 m | 30 m | 35 m | 40 m | 45 m | 50 m |
|---|---|---|---|---|---|---|---|
| Offset single | 186.5 kW | 125.1 kW | 92.1 kW | 77.5 kW | 74.1 kW | 73.6 kW | 70.3 kW |
| Cassegrain (raised horn) | 201.9 kW | 134.6 kW | 98.2 kW | 82.7 kW | 78.6 kW | 79.0 kW | 75.7 kW |
| Offset Gregorian | 198.5 kW | 133.5 kW | 99.7 kW | — (78%) | — (70%) | — (60%) | — (59%) |
| Cassegrain (vertex feed) | 210.3 kW | 140.5 kW | 108.7 kW | 221.8 kW | 245.0 kW | 229.7 kW | 250.7 kW |
| Ring focus | 177.6 kW | 120.0 kW | 148.2 kW | 281.7 kW | 310.9 kW | 261.1 kW | 283.7 kW |
| *τ floor* | 112.6 kW | 72.2 kW | 50.2 kW | 37.0 kW | 28.4 kW | 22.5 kW | 18.3 kW |

### Why the power stops falling above about 35 m

To keep the 25.5 m strip within the 1.4:1 band, the round spot must stay about **34 m wide at −3 dB** at every
altitude (measured on the 45 m design: 33–34 m).
* **Up to 35 m:** the dish's natural beam is about that size, so extra aperture buys gain.
* **Above 35 m:** the beam has to be defocused back to the same spot, so the extra aperture is wasted.

The τ floor keeps falling with dish area, but the round-beam design flattens at about 70–78 kW. The ratio to the
floor grows from 2.1× to 3.3×. That gap is the cost of a round beam on a long, thin strip.

The way past it is an elongated (fan-beam) aperture, wider across the strip. The earlier bound gave about 47 kW for
60 m × 30 m (`report/PHASES_2_3.md`).

### Recommended: offset single reflector, 35 m (`designs/phase3_final_1x25.5m_55-75kft_2km_site1300m/offset_35m_practical/`)

**Main dish:**
* D = 35.0 m projected aperture, f = 35.83 m;
* centre offset H = 17.70 m, lower-rim clearance 0.20 m;
* rim cone ψe = 26°, rim ellipse 36.05 × 35.0 m.

**Horn:**
* Ø 144 mm, flare 470 mm, S = 0.08;
* 18 dB taper at 26°, 18.1 dBic.

**CP squint:** 0.003° (negligible: 1.1 m sideways walk at 21.7 km; the aim correction is in the build sheet).

**Source power: 77.5 kW** (62.4 kW into the horn). The amplifier is turned down at the middle altitudes:

| Altitude (MSL) | 55 kft | 60 kft | 65 kft | 70 kft | 75 kft |
|---|---|---|---|---|---|
| Slant range | 15.59 km | 17.11 km | 18.62 km | 20.14 km | 21.65 km |
| Horn slide (mm) | +129.4 | +15.5 | −88.0 | −82.8 | −72.5 |
| Source set to | 77.5 kW | 61.0 kW | 61.9 kW | 69.3 kW | 77.5 kW |
| In band | 90.0% | 90.0% | 90.0% | 90.0% | 90.0% |
| Density min–max (W/m²) | 23.0–34.9 | 22.7–35.0 | 22.7–33.5 | 23.1–32.1 | 23.3–31.1 |
| RF on rectenna | 781 W | 782 W | 762 W | 742 W | 727 W |

**Why 35 m rather than 45 m:**
* 45 m saves only 3.9 kW (5%) for 65% more aperture area.
* The 45 m dish is the least-power choice if aperture size costs nothing (`.../offset/`).

**Structural reality: a 35–45 m offset dish needs a GBT-style feed arm.**
* The feed sits at the focus, about 36 m (35 m dish) or about 29 m (45 m dish) from the parent vertex.

**The conventional large-dish alternative is the 40 m raised-horn Cassegrain (78.6 kW, +1.4% power):**
* f/D 0.35 (f = 14.0 m);
* 1.45 m hyperboloid sub at 13.6 m on struts;
* horn on a 12.9 m central tower;
* 4% blockage.

That puts the feed and sub much closer to the dish. Full design in `.../cassegrain/`.

**The offset Gregorian:**
* At 30 m it is 97 kW.
* Above 30 m its subreflector-move focus control can't keep 90% in band (59–78%). I have not investigated whether
  a larger focus range would fix this.
* Its sub and clearance now scale with D for large dishes (sub 10% of D, clearance 5% of D, like the GBT's
  proportions). The fixed 6 λ sub made every horn block the beam on 20–50 m dishes.

**Check before building:**
* the Fresnel/GO model at this scale (580–790 λ) is the right tool, since HFSS can't run a full-wave model of a
  35 m dish; physical optics (e.g. GRASP) is the independent check;
* the rectenna element pattern at 5–7° incidence is negligible at these elevations;
* the atmospheric loss is set to 0 dB here (about 0.05 dB zenith at 5.8 GHz in clear air), but rain or cloud would
  need a margin.
