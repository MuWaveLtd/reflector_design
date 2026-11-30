# Solar heating and thermal deformation: 35 m offset Cassegrain (Phase 3)

18 Oct 2026. `validation/thermal_study.py` on `designs/compare35_newphysics/offset_cassegrain`, with the re-tuned
(max-margin) sub settings from `robustness.log` as the baseline. Log: `validation/thermal_study.log`. Every case,
its Zernike content, sub move and power ratios: `validation/thermal_maps/summary.json`. Deformation maps:
`validation/thermal_maps/*.csv`, in the `beamdesign/surface_map.py` format.

**Bottom line**
* **One case breaks the budget: a front-to-back temperature gradient in the backup structure.** It bends the dish
  and gives almost pure defocus, 0.28 mm rms per kelvin for a steel truss 2 m deep.
* **The sub can absorb it.** With the sub re-focused, every construction stays within 2 % of its undeformed power.
  With the sub left at its setting, unpainted, aged-paint and all-aluminium dishes need 89–120 kW at low sun, above the 85 kW cap.
* **Bending of the sub/feed boom is mainly a pointing error:** 0.03–0.04° per kelvin across a 1 m steel boom.
  The closed tracking loop must take it out; beam quality hardly changes.
* **White diffuse paint is required** on every sunlit part, for both reasons above. The paint also keeps the dish
  from concentrating the sun onto the feed: a specular surface would put about 2600 suns on the horn.
* **A CFRP backup and boom remove the problem:** at most 1 % power penalty and 0.01° of thermal pointing, with no refocusing.

## 1. Model

| Step | Model | Source / check |
|---|---|---|
| Temperatures | Steady energy balance. Panels have two nodes: front skin and back, coupled by a conductance K (30 W/m²K for Al, 10 for CFRP; assumed). Truss tubes have one node, lit from one side: ΔT = α_s G / (π (h_c + h_r)). Convection h_c = 5.7 + 3.8 v. Clear-sky temperature from Swinbank. Air 293 K by day, 283 K by night. Direct sun 1000 W/m² at noon and 700 W/m² at 15° elevation (1300 m site). | Duffie & Beckman (McAdams h); Swinbank 1963 |
| Coatings (α_s, ε) | White paint new (0.25, 0.90); white paint aged (0.40, 0.90); etched Al (0.40, 0.20); galvanised steel (0.65, 0.25); bare black CFRP (0.90, 0.85). | Henninger 1984 gives white paints α 0.15–0.39; the others are assumed |
| Uniform soak | u = e (P − B), with B the backup hub at the aperture centre | **homology:** a pure scaling leaves the optics perfect |
| Linear gradient g | u = α[(g·r) r − ½ r² g], rotation w = α g × r | the stress-free field of a free body with a linear temperature (Timoshenko & Goodier); checked numerically (strain = α (g·r) I, w = ½ curl u) |
| Backup front-to-back | The shell curvature changes by κ = α ΔT / h, with h = 2 m. u = −½ κ s² along the hub normal (s = in-plane distance from the hub); the hub is clamped. | |
| Boom bending | The same linear field across the boom depth (1 m), taken at its tip. The feed and the sub ride rigidly on the tip frame; the boom runs 35.2 m from the hub to the sub, with the feed 7.9 m off its axis. | |
| Panel curl | Each 2 m panel is supported at its corners and bows as a spherical cap, curvature α ΔT_p / t_p with t_p = 50 mm. A warm front bulges toward the focus. | |
| Frame | Everything is expressed in the feed's frame. The output is a main-dish normal map (+ away from the focus) plus a sub translation. The sub's own expansion becomes the rest of the antenna contracting about the sub centre. | **checks:** a rigid motion gives 0; uniform expansion of one material gives 0 (to 10⁻¹² m) |
| Beam | The tolerance-study GO + Fresnel machinery: least source power for 80 % of the wing in a band narrowed by 0.1 dB each side. The tracking loop re-points (rectenna offset searched). Two cases: (a) the sub fixed at its setting plus the thermal move; (b) the sub re-focused (walk-free axis, y, and the normal, re-pointing at each trial). Panel curl is scored on the 0.12 m grid. | Ruze check on panel curl (§4) |

**Steel-equivalent kelvin.** The shape scans use one strain, α ΔT, written as kelvin of steel (α = 12 × 10⁻⁶ /K).
Divide by 2 for aluminium (23.6 × 10⁻⁶). Multiply by 12 for CFRP (1.0 × 10⁻⁶ assumed, quasi-isotropic high modulus; the range is 0.5–2 × 10⁻⁶).

## 2. Temperatures (wind 3 m/s; 1 m/s gives about ×1.5, 8 m/s about ×0.55)

| Coating | Panel front above air (noon) | Panel front − back (noon) | Panel at night (clear sky) | Sunlit tube, low sun / noon |
|---|---|---|---|---|
| White paint, new | +4.9 K | 2.1 K | −2.5 K (front − back −1.0 K) | 2.5 / 3.6 K |
| White paint, aged | +9.2 K | 3.9 K | −2.5 K | 4.0 / 5.7 K |
| Etched Al | +12.3 K | 5.3 K | −0.6 K | 4.9 / 7.0 K |
| Galvanised steel | +19.9 K | 8.6 K | −0.8 K | 7.8 / 11.2 K |
| Bare black CFRP | +23.4 K | 10.0 K | −2.3 K | 9.1 / 13.1 K |

**Time constants** (thin wall, wind 1–3 m/s):
* steel tube, 8 mm wall: 23–35 min;
* Al tube, 4 mm wall: 7–11 min;
* Al skin, 2 mm: 4–6 min;
* CFRP, 3 mm: 3–5 min.

**Cross-checks.** On the CTIO 4 m dome, titanium-oxide white paint held near ambient by day, while a grey coating ran up to about 20 K hot. Our white panel runs +3 to +7 K, consistent with that.

**From temperatures to load cases.** This step is engineering judgement.
* **Low sun (15°, from +x)** lights the back chords while the panels shade the front: front-to-back ΔT = −(rise of a sunlit tube).
  The same tube rise is used across the dish (side to side) and across the boom. The boom mean is half the rise above the backup's.
* **Noon** heats the panels (curl), warms the backup's front chords by 0.2 × the panel-back rise, and lights the top of the boom.
* **Night:** the front radiates to the sky.
* **Soak:** air ±10 K from the rigging temperature in every scenario.

## 3. Deformation shapes and their beam effect

Per kelvin of steel-equivalent ΔT. "Fixed" and "re-focused" are the worst required-power ratios over 65–75 kft, taking the worse of both signs.
The 75 kft altitude is the power-limited one, at 74 kW against the 85 kW cap.

| Load | Dish rms after tilt, per K | Shape | Thermal sub move vs feed | Thermal pointing (75 kft) | Fixed at 3 / 10 / 30 K | Re-focused at 3 / 10 / 30 K |
|---|---|---|---|---|---|---|
| Uniform soak, one material | 0 | none (homology) | 0 | 0 | 1.000 | 1.000 |
| Boom vs backup (axial) | 0.003 mm | tilt; the cluster moves 0.42 mm/K along the boom | 0.10 mm/K | ≈ 0 | 1.002 / 1.008 / 1.024 | 1.000 |
| Sub vs structure (own expansion) | 0.004 mm | defocus (tiny) | 0.10 mm/K | ≈ 0 | 1.000 | 1.000 |
| **Backup front-to-back (h = 2 m)** | **0.275 mm** | **defocus** (astigmatism 0.022, coma x 0.009 mm) | 0 | ≈ 0 | **1.04 / 1.43 / ≫2** | **1.006 / 1.026 / 1.11** |
| Backup side to side (x) | 0.005 mm | defocus (tiny) | 0 | ≈ 0 | 1.002 / 1.007 / 1.019 | 1.000 |
| Backup side to side (y) | < 0.001 mm | astigmatism 45 (tiny) | 0 | 0 | 1.000 | 1.000 |
| **Boom across depth, offset plane** | 0.089 mm (tilt 3.1 mm) | **pointing**; defocus 0.085, astigmatism 0.026 | 0 | **0.037°/K** | 1.005 / 1.027 / 1.17 | 1.002 / 1.004 / 1.017 |
| **Boom across depth, y** | 0.016 mm (tilt 2.6 mm) | **pointing**; astigmatism 45 | 0 | **0.032°/K** | 1.001 / 1.013 / 1.12 | 1.001 / 1.007 / 1.043 |
| Panel curl (2 m × 50 mm) | 0.049 mm (0.096 mm per K of an Al panel) | panel-periodic | 0 | 0 | 1.002 / 1.015 / 1.13 | the same (not focusable) |

**The front-to-back gradient is the one that matters, and the reason is the mechanism.** A warm front face lengthens
the concave side, so the dish opens and its focal length grows. A warm back does the opposite. This is a defocus, and its size scales with
α ΔT R² / h. At 55 kft the fixed sub is more sensitive: 1 K of steel already costs 5.6 %, and 3 K costs 19 %. Re-focusing moves the sub
30–70 mm for 3 K (z ≈ +49 mm at 75 kft) and up to about 140 mm for 10 K. That is inside the 400 mm long-stroke stage, but beyond a ±20–50 mm hexapod.

**Why expansion of the boom hardly matters.** In this offset geometry the feed and sub ride together. An axial
or lateral move of that cluster relative to the dish mostly scans the beam. TOLERANCES.md already finds this: sub
errors act "mainly as pointing errors". The tracking loop removes the scan, so a 30 K mismatch between the boom and
the backup (for example a CFRP boom on a steel truss with a 20 K soak, about 18 K steel-equivalent) still costs ≤ 2.5 % at 65–75 kft.

**Allowed values at a 3 % thermal share of the power budget** (65–75 kft; the 55–60 kft fixed-sub values are 2–3× tighter):

| Load | Steel, fixed / re-focused | Aluminium, fixed / re-focused | CFRP, fixed / re-focused |
|---|---|---|---|
| Backup front-to-back ΔT (h = 2 m) | **0.9 K / 11 K** | **0.5 K / 6 K** | 11 K / > 100 K |
| Boom across 1 m depth (beam quality only) | 11 K / > 30 K | 5 K / > 15 K | > 100 K |
| Boom across 1 m depth (pointing: 0.005° budget) | **0.14 K** | **0.07 K** | **1.7 K** |
| Panel front − back (2 m × 50 mm) | 14 K | **7 K** | 170 K |
| Boom vs backup, sub vs structure, side to side | > 30 K | > 15 K | > 300 K |

## 4. Constructions under day and night scenarios

Worst fixed-sub ratio over 55–75 kft (and over 65–75 kft), the source power that needs, the re-focused ratio over
65–75 kft, and the thermal pointing shift at 75 kft (21.65 km).

| Construction | Scenario | Dish rms after tilt | Fixed: 55–75 (65–75) | Fixed: source kW | Re-focused | Thermal pointing |
|---|---|---|---|---|---|---|
| Al panels (white) on steel truss (white), steel boom, Al sub | low sun | 0.53 mm (defocus) | 1.153 (1.105) | 80.6 | 0.998 | 0.093° |
| | noon | 0.47 mm (defocus 0.41, astigmatism 0.11, panels 0.20) | 1.014 | 75.0 | 1.004 | 0.133° |
| | night | 0.11 mm | 1.014 (1.010) | 74.2 | 1.002 | ≈ 0 |
| Same, aged paint (α 0.40) | low sun | 0.83 mm | **1.272** (1.193) | **88.9** | 1.001 | 0.147° |
| | noon | 0.82 mm | 1.033 | 75.8 | 1.012 | 0.211° |
| Etched Al on galvanised steel (no paint) | low sun | 1.58 mm | **1.712** (1.531) | **119.7** | 1.010 | 0.289° |
| | noon | 1.38 mm | 1.062 | 77.7 | 1.018 | 0.416° |
| All aluminium (white) | low sun | 0.96 mm | **1.356** (1.256) | **94.8** | 1.001 | 0.184° |
| | noon | 0.93 mm | 1.030 | 76.2 | 1.006 | 0.262° |
| | night | 0.18 mm | 1.030 (1.019) | 74.2 | 1.002 | ≈ 0 |
| **All CFRP (white)** | low sun / noon / night | 0.04 / 0.04 / 0.01 mm | 1.011 / 1.001 / 1.001 | 74.3 | 1.000 | 0.008 / 0.011° |
| Al panels on steel truss, CFRP boom | low sun | 0.70 mm | 1.141 (1.091) | 79.7 | 0.997 | 0.008° |
| | night | 0.12 mm | 1.026 (1.017) | 74.1 | 1.002 | ≈ 0 |
| Mesh on CFRP truss, bare black | low sun / noon | 0.05 / 0.25 mm | 1.019 / 1.005 | 74.6 | 1.000 | 0.028 / 0.039° |
| Mesh on steel truss (white) | low sun / noon | 0.19 / 0.76 mm | 1.069 / 1.026 | 76.2 | 1.006 | 0.092 / 0.132° |

**Which cases break the budget** (85 kW cap with the sub fixed): low sun on an aged-paint, unpainted or
all-aluminium dish. Every one of them is recovered by re-focusing (≤ 1.02).

**The white steel/Al baseline uses 80.6 kW at low sun with the sub fixed.** That leaves 5 % to the cap, before any other error.
Daytime re-focusing returns it to ≤ 1.004.

## 5. Independent checks

| Check | Result |
|---|---|
| Rigid motion of the whole antenna | map and sub move = 0 (10⁻¹² m) |
| Uniform expansion of one material (homology) | map = 0, power ratio 1.000 at 10 K |
| Linear temperature field | strain = α (g·r) I and w = ½ curl u, by finite differences |
| Front-to-back defocus against the closed form κR²/(4√3) | 0.265 mm/K analytic; 0.275 computed (s measured in the tilted tangent plane) |
| Panel curl against Ruze (Milligan Eq. 8-69; the 2δ·cos(ψ/2) path factor) | 0.49 mm rms: GO + Fresnel 1.012–1.018, Ruze 1.012. 1.46 mm: 1.12–1.13 against 1.116. The panel-periodic error scatters at λ/L ≈ 1.5°, far off the wing, so Ruze applies. Balanis' Ruze treatment of random surface error is the textbook cross-check. |
| Maps read back through `beamdesign/surface_map.py` | identical to the model at sample points |
| Scale against GBT (100 m steel, white) | On a sunny morning the daytime large-scale error was 0.33 mm (illumination-weighted, half-path rms; Nikolic et al. 2007). Our κR²/h scaling makes that an effective front-to-back gradient of about 1 K. Our white low-sun case assumes 2.5 K, so it is probably **pessimistic by 2–3×**. |
| IRAM 30 m | 3.3 K between the counterweight and the reference gave about 90 µm of astigmatism. Active control (BUS ≤ 1 K) cut it to 15 µm (Peñalver, Greve & Bremer 2002). Our model has no mount or counterweight path, so it understates thermal astigmatism, which the sub cannot correct. At this scale it is about 30 µm/K, against the ≤ 1 mm astigmatism allocation. |

## 6. Requirements

1. **Coating.** Diffuse white (TiO₂-type) paint, α_s ≤ 0.30 when new, on the panels, the backup, the boom and the sub support.
   * Repaint before α_s reaches 0.40. With aged paint the fixed-sub case breaks the cap.
   * No bare, etched or black surfaces in the sun. CFRP must be painted too.
   * **The paint must be diffuse.** A specular dish concentrates sunlight 58× on the sub and about 2600× at the feed when the sun is near boresight (sun image 0.69 m at the feed focus).
   * Even with paint, specify a **solar-avoidance cone of about 5° around boresight**. The beam at 83–85° elevation can reach the sun only at sites within about 12° of the subsolar latitude, near noon.
2. **Material.**
   * **CFRP backup and boom** (the ALMA approach): ≤ 1 % penalty and ≤ 0.01° thermal pointing, with no daytime re-focusing.
   * **White Al panels on a white steel truss** are acceptable *with* daytime re-focusing.
   * **All-aluminium** is the worst choice (α twice steel's).
   * **Mixing materials between the boom and the backup is harmless** in this offset geometry.
3. **Gradient limits** (h = 2 m backup, 1 m boom, 2 m × 50 mm panels):

   | Item | Without re-focusing | With re-focusing |
   |---|---|---|
   | Backup front-to-back | ≤ 0.9 K steel, ≤ 0.5 K Al | ≤ 11 K steel, ≤ 6 K Al |
   | Panel front-to-back | ≤ 7 K (Al) | |

   * **Front-to-back.** A deeper backup relaxes this in proportion to h.
   * **Panel front-to-back.** White paint gives about 2 K.
   * **Boom.** Its gradient matters for **pointing**: 0.035°/K for steel. Clad the boom (white GFRP sunshade, as on the ALMA Vertex BUS) or build it in CFRP.
4. **Re-focusing** (steel or aluminium structure):
   * **Required by day**, mainly in the morning and evening when the low sun lights the back structure.
   * **Size of the move:** 50–70 mm along the walk-free axis for white paint, up to 150 mm unpainted.
   * **How often.** The fixed-sub allowance is 0.9 K, while the sun builds about 2.5 K in 1–2 h and clouds change it within one member time constant (5–35 min). So update **every 10–20 min**, or **continuously** from a thermistor-driven model, as the IRAM and GBT thermal models do. A slow RF trim on the beacon power can sit on top.
   * **At night the gradients are small:** ≤ 1–3 % with the sub fixed.
5. **Pointing.** Thermal bending of the boom moves the beam by 0.09–0.13° (white steel) and 0.4° (unpainted). That is 20–80× the 0.005° pointing budget.
   * It is slow (hours), so the **closed tracking loop** already required by TOLERANCES.md removes it, provided its capture range is at least ±0.5°.
   * An open-loop pointing model cannot hold it.
6. **Thermal control** of a steel or aluminium backup (white cladding of the back, ventilation) is an alternative to CFRP. IRAM holds its BUS within 1 K this way. Cladding mainly removes the low-sun case, which is the dominant one.

## 7. Maps (`validation/thermal_maps/`)

**Format.** CSV `x_m,y_m,normal_mm` (+ away from the focus) in the antenna frame, in the feed's frame of reference.
Each map includes the tilt that the tracking loop removes.
* **Grid:** 0.5 m, or 0.25 m (8 points per panel) where panel curl is included.
* **Sub move:** the thermal sub translation relative to the feed is `sub_thermal_move_mm` in `summary.json`. Apply it together with the map. It is ≤ 1.7 mm in all cases.

| File | Case |
|---|---|
| `shape_*_steel3K.csv` | each unit shape at 3 K steel-equivalent (`shape_uniform_soak_*_steel10K.csv`: the homology check, zero) |
| `c1…c8_{low,noon,clear}.csv` | constructions 1–8 in the order of §4, for low sun, noon and clear night |

## Still not covered

* **Temperatures** are steady one- and two-node estimates. The scenario gradients are judgement, and the GBT scaling suggests they are pessimistic. A transient thermal FE model of the chosen structure should replace them.
* **Structure:**
  * a constant-depth shell clamped at the hub;
  * no elevation structure, counterweight or four-point interface (the source of thermal astigmatism at IRAM);
  * no moving shadow of the sub and boom (a cool patch of about 5 m);
  * no thermal distortion of the sub itself beyond uniform expansion;
  * no horn expansion;
  * no wind coupling.
* **Search noise.** At 55–60 kft the least-power optimum is flat, so the re-focused figures there carry ±2–3 % search noise. The allowances use 65–75 kft.
* **Not yet done:**
  * a ray trace of solar concentration with a measured BRDF of the chosen paint;
  * the site latitude, which sets how close the sun comes to the beam.

## Sources

* Nikolic, Prestage, Balser, Chandler & Hills (2007), *Out-of-focus holography at the Green Bank Telescope*, A&A; arXiv:astro-ph/0612249.
* Salas et al. (2022), *Evaluating a strategy for measuring deformations of the primary reflector of the GBT using a terrestrial laser scanner*, arXiv:2203.04133.
* Peñalver, Greve & Bremer (2002), *First results of the IRAM 30-m telescope improved thermal control system*, IRAM Newsletter 54 (web-archives.iram.fr/ARN/dec02/node7.html).
* Mangum et al. (2006), *Evaluation of the ALMA prototype antennas*, PASP 118; arXiv:astro-ph/0609329. Etched panels scatter solar heat, a rhodium-coated variant, CFRP BUS, about 0.6–0.8 µm rms per K.
* Reichert et al. (2024), *Technical requirements flow-down for the AtLAST concept design*, arXiv:2406.08611 (thermal cladding; night operation preferred).
* Greve & Bremer (2010), *Thermal Design and Thermal Behaviour of Radio Telescopes and their Enclosures*, Springer ASSL 364 (general reference; not consulted in detail).
* Henninger (1984), *Solar absorptance and thermal emittance of some common spacecraft thermal-control coatings*, NASA RP-1121.
* CTIO / NOIRLab, *The new skin of the 4.0-m dome* (white TiO₂ paint against a grey coating).
* Swinbank (1963), Q. J. R. Meteorol. Soc. 89, clear-sky long-wave radiation.
* Duffie & Beckman, *Solar Engineering of Thermal Processes* (wind heat-transfer coefficient after McAdams).
* Timoshenko & Goodier, *Theory of Elasticity*, thermal stress chapter (a linear temperature field in a free body is stress-free).
* Milligan, *Modern Antenna Design*, 2nd ed., Sec. 8-11 and Eq. 8-69 (Ruze; normal-to-path factor), as used in `validation/tolerance_study.py`. Cross-check: Balanis, *Antenna Theory*, reflector surface-error discussion.
