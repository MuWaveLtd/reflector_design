# Feed line: source container to horn (Phase 3)

*October 2026. 5.79 GHz, LHCP, 60–75 kW CW at the horn. Model: `beamdesign/feedline.py`; tests: `tests/test_feedline.py`; table: `python -m beamdesign.feedline`.*

## Summary

* **Recommended Phase 3 value: `line_loss_db = 0.75` dB** (low 0.55, high 1.45).
* Layout: source container at the foot of the feed tower; a straight vertical run of oversized round guide (100 mm bore, TE11) up the tower; single-mode WR187 only at the two ends for the bends, coupler and polariser.
* A standard single-mode line up the tower costs more than the old 0.94 dB: 1.4 dB in copper WR187, 1.8 dB in aluminium WR187, 2.3 dB in WR159. It also overheats at 75 kW CW unless water-cooled.
* Effect on Phase 3: required source power falls from 73.98 kW to **70.81 kW** (−4.3 %, −3.2 kW). The antenna is unchanged.
* Boundary: `source_W` is the power at the **container output flange**. Circulators, the combiner and the harmonic filter are on the source side and not counted here. (The old 0.94 dB was "WR159 + circulators + polariser" for Phase 1.)
* `Spec.line_loss_db` stays at 0.94 dB. That value comes from Phase 1 and includes the circulators. Set 0.75 dB per design for Phase 3.

## Where the horn is

From `designs/compare35_newphysics/offset_cassegrain/design.json` (`geometry`): the main vertex is the origin and z is up.

| Point | x (m) | z (m) |
|---|---|---|
| Horn port face | −2.69 | 25.15 |
| Feed phase centre F′ | −2.09 | 25.92 |
| Main lower rim | 7.00 | 0.35 |

The feed axis is (0.61, 0, 0.79), about 38° from vertical. The horn is fixed and the sub-reflector moves, so the line needs no rotary joint and no flexible waveguide. Ground is taken as 2 m below the vertex, so the port face is about 27 m above the ground.

## Model

**Guide.** Conductor loss only; air-filled guide has no dielectric loss.

* Rectangular TE10: Pozar Eq. 3.96, α = R_s (2bπ² + a³k²) / (a³ b β k η).
* Circular TE11: Pozar Eq. 3.133. The test cross-checks it against the (f_c/f) form in Balanis, *Advanced Engineering Electromagnetics*, Ch. 9.
* Corrugated HE11: the ideal balanced-hybrid estimate (Doane 1985; Clarricoats & Olver Ch. 3). The wall field vanishes to first order, so the loss scales like TE01, times 2 for the fin area. This is an order-of-magnitude figure.
* Surface resistance: R_s = √(πfμ₀/σ). Conductivity: Cu 5.8e7 S/m; Al 6061-T6 2.5e7 S/m. 6061 is the alloy in the ATM aluminium tables, and it reproduces them.
* Roughness: Hammerstad–Bekkadal, K = 1 + (2/π) atan(1.4 (Δ/δ)²). The skin depth δ at 5.79 GHz is 0.87 µm in Cu and 1.33 µm in 6061. The rms roughness Δ is 0.2 / 0.4 / 1.0 µm for low / likely / high, giving K = 1.02–1.69.

**Check against published data.** ATM, "Rectangular waveguide information", gives theoretical attenuation in dB/100 ft at the band edges. The model matches it within 1.5 %.

| Guide | Material | f (GHz) | ATM | model |
|---|---|---|---|---|
| WR159 | Cu | 4.90 / 7.05 | 1.533 / 1.160 | 1.532 / 1.145 |
| WR159 | Al 6061 | 4.90 / 7.05 | 2.334 / 1.744 | 2.334 / 1.744 |
| WR187 | Cu | 5.85 | 0.967 | 0.955 |

There is a second, independent check. arXiv 1612.07977 gives 3.635 mNp/m for copper WR187 at C-band; the model gives 3.638 mNp/m at 5.712 GHz.

At 5.79 GHz, with the likely roughness:

| Guide | dB/m | Heat at 75 kW (W/m) | Notes |
|---|---|---|---|
| WR159 Al 6061 | 0.069 | 1180 | band centre |
| WR187 Al 6061 | 0.052 | 890 | TE20 cut-off 6.31 GHz, 9 % margin |
| WR187 Cu | 0.037 | 640 | |
| Round 100 mm Al, TE11 | 0.0081 | 140 | overmoded; straight runs only |
| Corrugated 100 mm Al, HE11 | 0.0052 | 90 | needs HE11↔TE11 converters |

**Components.** Each value is the loss over and above the guide length the component occupies (`COMPONENTS`).

| Component | Low / likely / high (dB) | Source |
|---|---|---|
| CP polariser (septum or ridge) | 0.03 / 0.05 / 0.10 | <0.1 dB, US 8248178; 0.07–0.08 dB measured, L-BASS (arXiv 2506.03900) |
| Rect → square/round transition | 0.01 / 0.02 / 0.03 | VSWR ≤ 1.05 catalogue parts |
| Dual directional coupler | 0.01 / 0.02 / 0.05 | main-line loss; coupled arms −50 dB |
| Pressure window | 0.01 / 0.03 / 0.05 | Microtech 219822 (WR159) 0.03 dB; Sylatech PW12003 (WR187) 0.05 dB |
| Rigid E/H bend, each | 0.005 / 0.01 / 0.03 | VSWR ≤ 1.05 |
| Flange joint, each | 0.002 / 0.005 / 0.01 | CPR/cover with conductive gasket |
| Flexible section | 0 / 0 / 0.10 | high case only; a fixed horn needs none |
| Taper to oversized guide, each | 0.01 / 0.03 / 0.10 | includes mode conversion |
| Mismatch, line + horn | VSWR 1.05 / 1.10 / 1.20 → 0.003 / 0.010 / 0.036 | −10 log(1−\|Γ\|²) |

There is one flange every 3 m of straight, plus one per component. Every layout carries one window, one polariser, one transition and one coupler.

## Layouts

| Layout | Run | Bends | WR159 Al | WR187 Al | WR187 Cu | Round 100 mm TE11 | Corrugated HE11 |
|---|---|---|---|---|---|---|---|
| Source on the feed platform | 4 m | 2 | 0.35 / 0.46 / 0.87 | 0.28 / 0.40 / 0.78 | 0.22 / 0.34 / 0.72 | — | — |
| **Container at the tower foot** | 30 m | 4 | 2.06 / 2.32 / 3.39 | 1.58 / 1.81 / 2.72 | 1.11 / 1.38 / 2.26 | **0.54 / 0.75 / 1.44** | 0.46 / 0.67 / 1.34 |
| Container 30 m away | 60 m | 6 | 4.04 / 4.46 / 6.29 | 3.08 / 3.45 / 4.95 | 2.13 / 2.57 / 4.03 | 0.80 / 1.07 / 1.94 | 0.64 / 0.91 / 1.72 |

All values are low / likely / high in dB. The oversized options include 4 m of single-mode WR187 Al at the ends and two tapers.

The recommended likely case is 0.75 dB. Its parts:

| Part | dB |
|---|---|
| Round guide, 26 m | 0.21 |
| WR187, 4 m | 0.21 |
| 20 flange joints | 0.10 |
| Tapers | 0.06 |
| Polariser | 0.05 |
| Bends | 0.04 |
| Window | 0.03 |
| Coupler | 0.02 |
| Transition | 0.02 |
| Mismatch | 0.01 |

**Why this layout.**

1. The platform option has the lowest loss, but it puts a 75 kW magnetron plant, its power supplies and its cooling on a 27 m tower beside the feed. It is kept only as the lower bound.
2. Loss in a standard guide scales with run length, and a 30 m single-mode run already costs 1.4–1.8 dB. That is 20–30 % more source power than the oversized line, about 14–19 kW of extra heat at 75 kW.
3. The vertical run is straight, so an overmoded round guide works there. Bends, the coupler and the polariser stay in single-mode WR187 at the ends, where the modes are controlled.
4. The high case, 1.45 dB, is also roughly what a water-cooled copper WR187 line would cost (1.38 dB likely). So the range covers falling back to a standard guide.

## Power handling at 60–75 kW CW

* **Breakdown is not the limit.** In WR187 at 75 kW the peak field is 3.6 kV/cm matched, or 4.3 kV/cm at VSWR 1.5 (Pozar Eq. 3.90, factor 1 + |Γ|). Air at 1 atm breaks down at about 30 kV/cm. The theoretical breakdown power is therefore 5.3 MW in WR187 and 3.7 MW in WR159. ATM's derated peak ratings are 3.3 MW and 2.8 MW. The highest field in the line is at the horn throat, the 35.5 mm round guide at 15 % above TE11 cut-off. Check it in HFSS together with the polariser.
* **Heat is the limit.** ATM's recommended CW ratings at 1 atm are 14.5 kW for Al WR187 and 18 kW for Cu, i.e. 4–5 times below 75 kW. A WR187 line dissipates 0.6–0.9 kW/m. Free convection from a WR187 wall sheds only about 1.5 W/(m·K), so the line would need water cooling. The 100 mm round guide dissipates about 140 W/m, which forced air can remove.
* **Pressurisation.** Use dry air or N₂ at 0.2–0.5 bar gauge. It keeps moisture out and gives breakdown margin at flanges and dust. The catalogue windows are rated to about 2 bar gauge (29–30 psig). One pressure window is needed at the horn end, because the horn is open to the air or behind a radome.
* **Arc and reflected-power protection.** The directional coupler and an arc detector should trip the source. Reflected power ends in the circulator loads, which belong to the source.
* **Polarisation purity.** In the oversized round guide, ovality or twist couples the two TE11 polarisations. That is why the polariser sits at the top, after the run.

## Effect on Phase 3

`designs/compare35_newphysics/offset_cassegrain_lineloss/` re-evaluates the Phase 3 design with `evaluate_existing(d, {"line_loss_db": 0.75})`. The dish, sub-reflector, horn and settings are unchanged.

| Altitude | Source power, 0.94 dB | Source power, 0.75 dB | Change | In-band |
|---|---|---|---|---|
| 16 764 m (55 kft) | 58.87 kW | 56.35 kW | −4.3 % | 80.0 % |
| 18 288 m (60 kft) | 56.30 kW | 53.89 kW | −4.3 % | 80.0 % |
| 19 812 m (65 kft) | 61.28 kW | 58.66 kW | −4.3 % | 80.0 % |
| 21 336 m (70 kft) | 67.21 kW | 64.33 kW | −4.3 % | 80.0 % |
| 22 860 m (75 kft) | 73.98 kW | **70.81 kW** | −4.3 % | 80.0 % |

The rebuilt geometry matches the saved file, so the run reported no geometry-change warning.

Horn power and coverage are unchanged; only the source power moves, by a factor of 10^(−0.019) = 0.957. At the low and high ends of the range (0.55 / 1.45 dB) the required source power would be 67.6 / 83.2 kW.

## Open issues

* Circulator and combiner loss are now on the source side; the user's source budget must include them.
* The ground level and tower height are assumptions; the loss changes by about 0.008 dB per metre of round guide.
* The HE11 figure is an estimate. A corrugated line would also need HE11↔TE11 converters, unless the horn itself is corrugated.
* Elliptical waveguide (one continuous run, few flanges) is an alternative for long runs. It is not modelled here.

## Sources

* D. M. Pozar, *Microwave Engineering*, 4th ed., Eqs. 3.90, 3.96, 3.133.
* R. E. Collin, *Foundations for Microwave Engineering*, Sec. 3.7–3.8.
* C. A. Balanis, *Advanced Engineering Electromagnetics*, Ch. 9 (circular-guide attenuation).
* J. L. Doane, "Propagation and mode coupling in corrugated and smooth-wall circular waveguides", *Infrared and Millimeter Waves* 13 (1985).
* P. J. B. Clarricoats and A. D. Olver, *Corrugated Horns for Microwave Antennas* (1984), Ch. 3.
* E. Hammerstad and Ø. Bekkadal, *Microstrip Handbook* (1975): roughness factor.
* [ATM, rectangular waveguide information](https://www.atmmicrowave.com/tech-notes/rectangular-waveguide-information/): attenuation, CW and peak ratings.
* [arXiv 1612.07977](https://arxiv.org/pdf/1612.07977): WR187 copper attenuation.
* [Microtech 219822](https://everythingrf.com/products/waveguide-pressure-windows/microtech-inc/712-259-219822) and [Sylatech PW12003](https://www.everythingrf.com/products/waveguide-pressure-windows/sylatech-limited/712-856-pw12003): pressure windows.
* [US 8248178](https://patents.google.com/patent/US8248178) and [L-BASS, arXiv 2506.03900](https://arxiv.org/pdf/2506.03900): polariser loss.
* Milligan, *Modern Antenna Design*, does not treat feed lines. The antenna-side budget (horn ohmic 0.03 dB, etc.) stays in `loss_budget` and is not repeated here.
