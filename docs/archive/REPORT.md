> **Superseded (revision 9, Phase 1/2 era: 5.79 GHz, 25-35 W/m^2, 1 m rectenna). Kept for the record only; do not quote its designs. Current state: `HANDOFF_README.md`, `report/FINAL_DESIGNS_V4.md`, `report/TRADE_RESULTS.md`. Entry map: `docs/INDEX.md`.**

# 5.79 GHz LHCP power-beaming reflector: feasibility study and design

**Revision 9** adds the short-horn vertex-fed Cassegrain v3 (Section 0g).
**Revision 8** adds vertex-fed Cassegrain v2 (Section 0f).
**Revision 7** adds the vertex-fed Cassegrain (Section 0e).
**Revision 6** adds the classical Cassegrain practice package (Section 0d).
**Revision 5** adds the offset Gregorian (subreflector) design and its HFSS package (Section 0c).
**Revision 4** adds the offset-reflector design and its HFSS package (Section 0b).
**Revision 3** adds an architecture comparison (Section 0), which changes the recommended layout.
**Revision 2:** 1 m × 1 m square rectenna, feed-line losses included, and the dish
minimised at every range. Design method: T. A. Milligan, *Modern Antenna Design*,
2nd ed. (Wiley/IEEE, 2005). Section, equation and table numbers refer to that book.

**Charts for presenting the design process:** the published chart page; its source is
`report/design_charts.html`. Presentation figures and data (heat maps, density cuts, gain, EIRP,
beamwidths) are generated locally into `report/figures/<phase>/` by
`validation/presentation_results.py`; they are results, so they are not committed.

---

## 0. Revision 3: architecture comparison. The ring focus is not the best choice for this rectenna.

Six dish layouts were compared on the 1 m² in-band metric. Each used the same horn family, losses,
focus search and power optimisation, with the feed taper optimised per layout (`design/compare_geometries.py`,
results in `results/geometry_compare.json`, charts in Step 8 of the chart page).

**Average % of the rectenna in band over 5–25 m, 200 W source**

| Layout (Milligan section) | D = 0.7 m | 0.8 m | 0.9 m | 1.0 m | 1.2 m | Gain efficiency at 0.9 m* |
|---|---|---|---|---|---|---|
| Ring focus, displaced-axis Gregorian (8-16), current | 44 | 52 | 53 | 56 | 56 | 57–65% |
| Classical Cassegrain (8-13) | 35 | 49 | 59 | 62 | 64 | 35–49% |
| Displaced-axis, non-crossed (8-16) | 42 | 56 | 66 | 69 | 70 | 53–58% |
| Offset Gregorian (8-17) | 59 | 84 | 90 | 91 | 93 | 52–60% |
| **Offset single reflector (8-11)** | **70** | **92** | **93** | **93** | **95** | 57–71% |
| Shaped dual reflector, ideal (8-20.4) | 67 | 87 | 91 | 91 | 92 | 54–76% |

\* Range over feed tapers 10–22 dB, including all antenna losses (feed line excluded).

**Offset single reflector, 0.8 m, 200 W, % in band by range:** 69 (5 m), 94, 99, 94, 90, 94, 97, 99, 94 (25 m),
with 28–30 W on the rectenna at every range. With 100 W, a 1.2 m offset reflector reaches 71% at 25 m
(ring focus: 52%).

Why the ranking comes out this way:

* **Ripple-free beams come from smooth, hole-free apertures.** A truncated Gaussian-like illumination radiates a
  near-Gaussian beam that keeps its shape through the near field (Sec. 7-5). A central hole (ring focus,
  non-crossed displaced-axis), scattered blockage (Cassegrain) or edge-heavy illumination (ring focus) all add
  Fresnel ripple. Ripple is what pushes the square outside the narrow 25–35 W/m² (1.4:1) window.
* **The ring focus optimises the wrong thing.** It maximises gain (Sec. 8-16), which suits a point target, not even
  coverage over 1 m².
* **Shaping is not worth it.** The ideal shaped dual reflector is no better than a plain offset reflector with an 18 dB
  feed taper. The Gaussian taper is already close to the best smooth distribution for this metric.
* **Dropping the subreflector helps.** It removes the ~0.5–0.64 dB subreflector diffraction loss (Table 8-4) and the
  strut blockage, which is the margin between the offset Gregorian and the offset single reflector. A subreflector
  still makes sense if the feed must sit behind the dish, or if a longer effective focal length is wanted to cut squint.
* **CP squint is small.** An offset paraboloid squints a CP beam by asin(λ sinψ0 / 4πf) (Eq. 8-48), 0.26° for 0.8 m,
  about 11 cm at 25 m. It does not depolarise a single-sense beam, so you correct it by aiming.

**Caveats.** The comparison above applies focus as an ideal aperture phase. The full 3-D design below replaces
it with the real horn slide.

## 0b. Revision 4: offset reflector design and HFSS package (recommended)

Full build sheet: [`hfss/HFSS_BUILD_OFFSET.md`](../../hfss/HFSS_BUILD_OFFSET.md). Model: `design/offset_reflector.py`
(exact 3-D paraboloid and rim, GO aperture field U(θ)/ρ² from the moved phase centre, 2-D Fresnel integral over the
real 1 m × 1 m square). Package writer: `design/offset_package.py`.

| | **O8: D = 0.8 m (200 W)** | **O12: D = 1.2 m (100 W)** |
|---|---|---|
| Parent focal length f | 549.1 mm | 880.7 mm |
| Aperture-centre offset H / lower-rim clearance | 600 / 200 mm | 800 / 200 mm |
| Feed axis ψ0 (rim-cone axis, Eq. 8-35) | 52.64° | 44.96° |
| Rim ellipse, height low / high | 912 × 800 mm, 18.2 / 455.3 mm | 1318 × 1200 mm, 11.4 / 556.4 mm |
| Horn | same 121.3 mm smooth TE11 horn, −18 dB at 32°, **radiating RHCP** | same |
| Horn slide range used | −40 to +170 mm (limit +170) | −45 to +180 mm (limit +185) |
| Efficiency / gain (antenna only) | 62.3% / 31.7 dBic | 62.8% / 35.2 dBic |
| CP squint (lateral at 25 m) | 0.34° (15 cm, ±y) | 0.19° (8 cm) |

**% of the 1 m² rectenna at 25–35 W/m² (line loss included)**

| Range (m) | 5 | 7.5 | 10 | 12.5 | 15 | 17.5 | 20 | 22.5 | 25 |
|---|---|---|---|---|---|---|---|---|---|
| O8, 200 W | 41 | 76 | 94 | 96.5 | 93.5 | 95.5 | 98 | 99.5 | 92.5 |
| O8 W on rectenna | 22.7 | 28.0 | 29.9 | 30.1 | 30.1 | 30.0 | 30.5 | 30.9 | 28.0 |
| O12, 100 W | 35.5 | 57 | 85.5 | 68.5 | 55 | 54.5 | 60 | 66 | 72.5 |
| Ring focus 0.9 m, 200 W (for comparison) | 82 | 22 | 23 | 31 | 41 | 53 | 67 | 80 | 89 |

Design decisions made on the way, all checked in the model:

* **The focus control is a slide along the horn's own axis.** Sliding along the parent-paraboloid axis adds a
  linear phase across the offset aperture and walks the beam 40–180 mm sideways. Along the horn axis, the spot
  centroid stays within 17 mm.
* **The horn slides towards the dish (to spread the beam), never away.** Sliding away over-focuses the beam
  through a waist before the rectenna and gives 28–46% in band at 5–10 m.
* **The rim clearance is 200 mm, not 100 mm.** At 100 mm the horn enters the reflected beam after 44 mm of travel.
  At 200 mm it has 170 mm of travel, at a cost of 0.8 points of efficiency and 0.08° more squint. 300 mm buys
  only the 5 m case (41% → 52%).
* **Polarisation:** there is one reflection, so the horn must radiate **RHCP** for LHCP at the rectenna (Sec. 7-4).
  This is the opposite of the two-reflection ring focus. Set the inline polariser accordingly.
* **5 m is the weak point**, because the slide is at its travel limit. The density there is still within 6–35 W/m²
  (41% of the square in band) with the source turned down to 50 W.

The scalar model does not include CP squint (a ±y spot shift of about 15 cm at 25 m) or the small lopsided
taper effects HFSS will show. Aim to compensate. The ring-focus material in Sections 1–10 is kept as the baseline.

## 0c. Revision 5: offset Gregorian with subreflector (design G85) and HFSS package

> **Update (v3, exact subreflector-focus model).**
> * **Superseded:** the operating table, subreflector moves and coverage figures in this section came from a
>   "virtual focus" approximation. That model is inaccurate at 5–17.5 m: with those settings and powers the real
>   coverage is 61–66% at 5–10 m.
> * **Current figures:** `designs/v3_exact_focus/` (catalogue in `CATALOGUE.md`). The model now traces the
>   translated ellipsoid exactly. Mean coverage is **91.3%**: 82, 85, 91.5, 93, 94, 95, 96, 97, 88.5% at
>   5…25 m. The independent tracer in `validation/` confirms these.
> * **Background:** `validation/GREGORIAN_VALIDATION.md`.
> * The geometry, horn and HFSS model below are unchanged.

Build sheet: [`hfss/HFSS_BUILD_OFFSET_GREGORIAN.md`](../../hfss/HFSS_BUILD_OFFSET_GREGORIAN.md). Model: `design/offset_gregorian.py`.
Package writer: `design/gregorian_package.py`.

**Geometry (Milligan Sec. 8-17).** The main dish is an offset paraboloid, D = 0.85 m, f = 416.4 mm, H = 575 mm
(150 mm lower-rim clearance), with a 40° rim cone. The subreflector is an ellipsoid with foci at the main focus and
the feed phase centre: 2a = 512.2 mm, e = 0.3638 (M = 2.143), axis tilted β = 27.54°, rim 310 × 291 mm (6.0λ).
The feed tilt α = 55.43° satisfies the **Mizugutch condition (Eq. 8-85) exactly** (0.52530 = 0.52530). Eq. 8-86
reproduces the centre offset (575.000 mm). The feed then sees the subreflector rim as a circular 31.98° cone, so
**the same horn gives the same −18 dB taper**. With two reflections the horn radiates **LHCP**, and the Mizugutch
geometry removes the CP beam squint that the single offset dish has (0.34°).

**Layout check.** The horn, a 400 mm × 100 mm feed-line envelope behind it and the subreflector (at every focus
setting) were tested against the feed→sub, sub→focus and focus→main ray bundles and the outgoing beam. Nothing is
blocked. At 100 mm clearance the horn clipped the focus→main rays, which is why the clearance is 150 mm.

**Focus control.** The subreflector moves in the xz-plane, and the virtual focus moves 2–3× as far. The move is
aimed so the virtual focus travels along a walk-free axis 72.6° from −Z. Along the main rim-cone axis instead, the
spot walks up to 255 mm. The horn and main dish stay fixed.

**% of the 1 m² rectenna in band (200 W, line loss included)**

| Range (m) | 5 | 7.5 | 10 | 12.5 | 15 | 17.5 | 20 | 22.5 | 25 |
|---|---|---|---|---|---|---|---|---|---|
| **Offset Gregorian G85 (0.85 m)** | **69.5** | **95** | **95.5** | **90** | 82 | 79 | 89 | 97 | 88.5 |
| Sub move dx / dz (mm) | +70/−72 | +64/−61 | +55/−48 | +46/−38 | +37/−30 | +31/−23 | 0/0 | 0/0 | −5/+4 |
| W on rectenna | 29.2 | 30.2 | 29.8 | 29.3 | 28.8 | 28.7 | 29.3 | 30.0 | 27.7 |
| Offset single dish O8 (0.8 m) | 41 | 76 | 94 | 96.5 | 93.5 | 95.5 | 98 | 99.5 | 92.5 |

**Single offset dish vs offset Gregorian**

| | Single offset O8 | Offset Gregorian G85 |
|---|---|---|
| Main dish | 0.80 m | 0.85 m |
| Parts | dish + sliding horn | dish + subreflector on a 2-axis stage, fixed horn |
| Average in band, 5–25 m | 87.4% | 87.3% |
| Short range (5–7.5 m) | 41–76% | 69.5–95% |
| 15–17.5 m | 93.5–95.5% | 79–82% |
| CP squint | 0.34° (15 cm at 25 m) | cancelled (Mizugutch) |
| Horn polarisation | RHCP | LHCP |
| Antenna efficiency / gain | 62.3% / 31.7 dBic | 56.8% / 31.8 dBic (0.53 dB sub diffraction) |

Choose the Gregorian if 5–10 m tests matter or the squint is a nuisance. Choose the single dish for the simplest
hardware and the best 15–25 m coverage.

**Uncertainties.** The 6λ subreflector's diffraction loss (Table 8-4, about 0.5 dB) is an estimate, so solve it with IE/MoM in
HFSS, not SBR+. At 5–7.5 m the subreflector move leaves 12–14 mm RMS aberration (about λ/4), so the treatment of the
move as a virtual-focus shift is weakest there, and those rows should be verified first.

## 0d. Revision 6: classical Cassegrain practice package (design C100, 200 W)

Build sheet: [`hfss/HFSS_BUILD_CASSEGRAIN.md`](../../hfss/HFSS_BUILD_CASSEGRAIN.md), a step-by-step practice walkthrough with an
expected result at each step. Model and writer: `design/cassegrain_package.py`.

* **Geometry (Sec. 8-13):** a 1.0 m paraboloid (f = 350 mm, f/D 0.35, 35 mm central hole) and a 220 mm hyperboloid
  subreflector (a = 45.65, b = 96.64, c = 106.88 mm, e = 2.341, M = 2.49, vertex at z = 288.8 mm). The same horn
  is on the axis, with its mouth at z = 156.4 mm, and radiates LHCP. Blockage radius is 112 mm (horn shadow ≈ sub
  radius, Sec. 8-13.1).
* **Performance:** antenna efficiency 42.6% (31.95 dBic) with all losses, including the 0.60 dB Table 8-4
  diffraction estimate. In HFSS, expect about 32.2 dBic.
* **Rectenna, 200 W, with only the subreflector shifting** (exact GO ray trace, line loss included):
  45, 53, 54, 49, 52, 60, 69, 82, 79% in band at 5…25 m (average 60%). The subreflector shifts smoothly from −40 mm
  (7.5 m) to +12 mm (25 m). Adding a horn shift raises the average to 63%.
* This confirms the comparison ranking with a full ray trace: the Cassegrain is feasible and reaches 25 m with
  200 W, but it holds about 25 points less of the rectenna in band than the offset designs. Use it to learn the HFSS
  workflow, which carries straight over to `HFSS_BUILD_OFFSET.md` and `HFSS_BUILD_OFFSET_GREGORIAN.md`.

## 0e. Revision 7: Cassegrain with the horn at the dish centre (design CV100)

Build sheet: [`hfss/HFSS_BUILD_CASSEGRAIN_VERTEXFEED.md`](../../hfss/HFSS_BUILD_CASSEGRAIN_VERTEXFEED.md). Model: `design/cass_vertex.py`.

The horn mouth is flush with the main vertex, which matches how the Ansys Antenna Toolkit places the feed. The
hyperboloid's feed focus must then be the horn phase centre, behind the vertex, so 2c = f + pc. A full re-trade was
run: D 1.0–1.2 m, f/D 0.25–0.5, feed half-angle 12–32°, taper 12–18 dB, horn flare, each evaluated with the ray-traced
1 m² rectenna metric.

* **Toolkit inputs:** primary D = 1000 mm (39.370 in), f = 250 mm (9.843 in), eccentricity 1.37638, interfocal
  distance 294.700 mm (11.602 in). This gives a 191.5 mm subreflector with its vertex 209.7 mm above the main vertex.
* **Horn (new):** aperture radius 3.503 in, flare half-angle 8.03°, WC150 radius 0.750 in, waveguide 2.362 in,
  wall 0.118 in, flare 19.52 in long. It gives −12 dB at ±18° and sits entirely behind the dish.
* **Performance:** 19% blockage, efficiency 44.4% (32.1 dBic). On the rectenna at 200 W: 56, 86, 32, 33, 40, 52,
  61, 74, 75% at 5…25 m (average 57%).
* **Compared with the raised-horn C100 (average 60%)** it costs about 3 points, and needs a longer, larger horn.
  The original 121 mm horn does not suit a vertex feed (28–42% coverage). The 3.7λ subreflector's diffraction
  loss (1.33 dB, Table 8-4 extrapolated) is the main uncertainty.

## 0f. Revision 8: vertex-fed Cassegrain v2 (shorter horn, single-mode circular guide)

Build sheet: [`hfss/HFSS_BUILD_CASSEGRAIN_VERTEXFEED_V2.md`](../../hfss/HFSS_BUILD_CASSEGRAIN_VERTEXFEED_V2.md). It supersedes Section 0e's horn.

* **Waveguide:** circular ID 1.400 in (35.56 mm). TE11 cutoff is 4.94 GHz and TM01 cutoff 6.45 GHz (11.5% margin).
  The earlier 38.1 mm bore was only 4% below TM01.
* **Horn:** re-traded jointly with the Cassegrain, because 2c = f + pc couples them. Flare-length limits of
  200/250/300/400/600 mm give 47/49/52/55/58% average coverage. The chosen horn is Ø135.2 mm, 266 mm (10.48 in) long,
  10.60° half-angle, −10 dB at ±22°, 17.45 dBic. It matches Milligan Eq. 7-19 and Tables 7-4/7-5.
* **Reflectors:** D = 1000 mm, f = 250 mm, e = 1.48256, 2c = 275.368 mm, subreflector Ø222.5 mm with its vertex at 205.2 mm.
* **Performance:** efficiency 45.4% (32.2 dBic), 22% blockage. Average rectenna coverage at 200 W is 52%
  (51, 75, 26, 29, 37, 48, 57, 69, 75% at 5…25 m).

## 0g. Revision 9: vertex-fed Cassegrain v3 (short horn)

Build sheet: [`hfss/HFSS_BUILD_CASSEGRAIN_VERTEXFEED_V3.md`](../../hfss/HFSS_BUILD_CASSEGRAIN_VERTEXFEED_V3.md). The horn is
Ø113 mm with a 126 mm flare (151 mm overall incl. 25 mm of ID 1.400 in guide), a 17.0° half-angle and −8 dB at ±24°.
It is checked against Milligan Eq. 7-19 and Table 7-5. Reflectors: e = 1.53986, 2c = 273.336 mm, subreflector
Ø243.4 mm, 24% blockage. Average rectenna coverage at 200 W is 46% (v2 with a 266 mm horn: 52%). Horn length trades
against coverage because, with the mouth flush at the vertex, a shorter horn's deeper phase centre enlarges the
subreflector (2c = f + pc).

## 1. Answer up front

Target: the largest possible share of a **1 m × 1 m rectenna** held at **25–35 W/m²**,
at ranges of 5–25 m. The source power can be trimmed, and the feed line costs 0.94 dB.

| | **200 W source** (161 W at horn) | **100 W source** (80.5 W at horn) |
|---|---|---|
| Smallest dish that works at 25 m | **0.9 m**: 89% of the rectenna in band, 29 W delivered | **1.2 m**: 52% in band, 25 W delivered |
| Smallest dish if the far limit is 20 m | 0.7 m (88%) | 1.0 m (52%) |
| Recommended single dish for 5–25 m | **0.9 m** (Design B2) | **1.2 m** (Design A) |
| Weak ranges with that dish | 7.5–15 m (22–41% in band) | 10–17.5 m (13–30%) |

The main conclusions:

1. **Full 1 m² coverage at 25 m needs about 160 W leaving the dish.** A Gaussian-like spot that
   stays within 25–35 W/m² out to the rectenna corners (0.71 m from the axis) has
   a 1/e² radius of about 1.7 m. That means a lot of power falls outside the square. 200 W
   (161 W at the horn) gets to 89%. 100 W tops out at about 50% at every range beyond 12.5 m.
2. **The smallest dish grows roughly in proportion to range** (about 0.036 m per metre with 200 W):
   0.6 m at 15–17.5 m, 0.7 m at 20 m, 0.8 m at 22.5 m and 0.9 m at 25 m. In this
   regime the rectenna sits in the dish's main lobe, so the beamwidth must match the square.
3. **There is a second working region: a large dish at short range.** At 5–12.5 m a
   1.1–1.6 m dish puts the rectenna inside its near-field "column" and reaches 80–94%.
4. **Between the two regions (7.5–12.5 m for a 0.8–0.9 m dish) coverage drops to about 20–30%.**
   The Fresnel number a²/λR is about 0.3–0.6 there, and the near-field ripple
   across the square is larger than the 35/25 = 1.4 ratio the band allows. Moving the
   subreflector and the horn (both optimised) improves this but does not remove it. No single dish
   is good at every range. A dish sized for 25 m will under-perform at 7.5–15 m.

## 2. Feed-line loss budget

The budget is in `design/txline.py`. WR159 conductor loss comes from the TE10 formula (aluminium,
×1.25 for roughness, 0.067 dB/m). The other entries are typical catalogue values for WR159
high-power parts.

| Item | Best | Typical | Worst (dB) |
|---|---|---|---|
| WR159, 1.5 m | 0.08 | 0.10 | 0.15 |
| Circulator #1 | 0.15 | 0.25 | 0.35 |
| Circulator #2 / isolator | 0.15 | 0.25 | 0.35 |
| Inline polariser (septum/iris) | 0.10 | 0.15 | 0.30 |
| WR159 → circular transition | 0.03 | 0.05 | 0.10 |
| Flanges (≈ 8) | 0.04 | 0.08 | 0.16 |
| Cumulative mismatch (VSWR ≈ 1.25) | 0.02 | 0.05 | 0.10 |
| Polarisation mismatch (AR 1–3 dB) | 0.00 | 0.01 | 0.06 |
| **Total** | **0.57** | **0.94** | **1.57** |
| Power at horn, 100 W / 200 W | 87.7 / 175 W | **80.5 / 161 W** | 69.6 / 139 W |

All results use the typical column. The worst-case column puts 0.63 dB (14%) less power at the horn, which lowers the
long-range coverage and delivered power accordingly.

## 3. Method

1. **Horn:** TE11 conical-horn aperture model (Sec. 7-2, Eqs. 7-16 to 7-18). It reproduces
   Table 7-4's 10 dB beamwidths to four decimals. The CP pattern is (E ± H)/2.
2. **Reflectors:** an exact geometric-optics ray trace from feed to subreflector to main
   dish to aperture plane, conserving power in each ray tube (Eq. 8-84). The ring-focus
   geometry (Sec. 8-16) is solved from the ray conditions and matches Eqs. 8-81 to 8-83
   exactly. The classical Cassegrain uses Sec. 8-13 and the Fig. 8-15 blockage model.
3. **Antenna losses:** spillover, taper, phase, blockage and cross-pol come from the
   integration. On top of that: diffraction (Table 8-4), surface error (Eq. 8-69, 0.5 / 0.3 mm rms),
   0.15 dB for struts and 0.03 dB horn ohmic loss.
4. **Near field:** every case is inside 2D²/λ, so the power density is a Fresnel integral of
   the ray-traced aperture field (Eq. 2-21). It matches the analytic uniform-aperture result
   4·I0·sin²(πa²/2λz) to 4+ digits.
5. **Rectenna metric:** the density is evaluated on a 20 × 20 grid over the 1 m square. For every
   dish, range and source, the search optimises the subreflector shift (−72 to +60 mm), the horn
   shift (−80 to +80 mm, with the horn mouth kept clear of the subreflector) and the source
   power (≤ rating) to maximise the area at 25–35 W/m². Ties go to the setting with more power
   on the rectenna.

Range is measured from the main-reflector rim plane. The code is in `design/` and uses
only the Python standard library.

## 4. Design window: % of the 1 m² rectenna in band

Bold marks the best dish at each range.

**200 W source**

| D (m) | 5 m | 7.5 m | 10 m | 12.5 m | 15 m | 17.5 m | 20 m | 22.5 m | 25 m |
|---|---|---|---|---|---|---|---|---|---|
| 0.4 | 25 | 44 | 63 | 8 | 0 | 0 | 0 | 0 | 0 |
| 0.5 | 18 | 33 | 52 | 69 | 52 | 0 | 0 | 0 | 0 |
| 0.6 | 20 | 27 | 39 | 57 | **75** | **79** | 13 | 0 | 0 |
| 0.7 | 39 | 20 | 32 | 46 | 61 | **79** | **88** | 47 | 0 |
| 0.8 | 79 | 19 | 27 | 37 | 51 | 64 | 80 | **88** | 67 |
| 0.9 | 82 | 22 | 23 | 31 | 41 | 53 | 67 | 80 | **89** |
| 1.0 | 64 | 82 | 22 | 26 | 35 | 44 | 56 | 67 | 82 |
| 1.1 | 81 | **93** | 30 | 24 | 30 | 37 | 48 | 59 | 69 |
| 1.2 | 87 | 83 | 71 | 21 | 28 | 33 | 41 | 51 | 62 |
| 1.3 | 87 | 81 | 86 | 23 | 25 | 30 | 35 | 44 | 53 |
| 1.4 | **88** | 78 | 93 | 44 | 23 | 27 | 33 | 40 | 46 |
| 1.5 | 87 | 81 | **94** | 81 | 25 | 26 | 30 | 35 | 42 |
| 1.6 | 82 | 83 | 89 | **92** | 29 | 25 | 26 | 31 | 35 |

**100 W source**

| D (m) | 5 m | 7.5 m | 10 m | 12.5 m | 15 m | 17.5 m | 20 m | 22.5 m | 25 m |
|---|---|---|---|---|---|---|---|---|---|
| 0.4 | 20 | 34 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 0.6 | 12 | 24 | 36 | 37 | 0 | 0 | 0 | 0 | 0 |
| 0.7 | 9 | 17 | 29 | **40** | 37 | 0 | 0 | 0 | 0 |
| 0.8 | 33 | 15 | 24 | 34 | **44** | 37 | 0 | 0 | 0 |
| 0.9 | 38 | 13 | 20 | 28 | 37 | **49** | 37 | 0 | 0 |
| 1.0 | 56 | 11 | 15 | 22 | 31 | 41 | **52** | 35 | 0 |
| 1.1 | 51 | 11 | 15 | 20 | 28 | 35 | 44 | **52** | 31 |
| 1.2 | 52 | 34 | 13 | 17 | 24 | 30 | 39 | 48 | **52** |
| 1.4 | 82 | **68** | 15 | 15 | 20 | 25 | 30 | 35 | 44 |
| 1.5 | **87** | 64 | 20 | 15 | 17 | 21 | 27 | 33 | 37 |
| 1.6 | 82 | 51 | **60** | 15 | 15 | 20 | 24 | 29 | 33 |

The full sweep (all dishes, settings, min/max density, W on the rectenna and source power) is in
`results/rectenna_sweep.json`.

**Peak-density reach, line loss included** (max range with ≥ 25 W/m² on axis at full power):
100 W: 0.6 m → 14.5 m, 0.8 m → 19.7 m, 1.0 m → 24.9 m, 1.2 m → > 25 m (36 W/m² at 25 m).
200 W: 0.6 m → 20.5 m, 0.8 m → > 25 m (31 W/m²), 0.9 m → > 25 m. Data: `results/feasibility_sweep.csv`.

## 5. Geometry choice: ring focus over classical Cassegrain

| D | Classical Cassegrain | Ring-focus Gregorian | Ring-focus advantage |
|---|---|---|---|
| 0.5 m | −3.87 dB (31% blockage) | −2.02 dB | 1.85 dB |
| 0.8 m | −3.07 dB (23%) | −1.67 dB | 1.41 dB |
| 0.9 m | −3.06 dB (23%) | −1.61 dB | 1.45 dB |
| 1.2 m | −2.79 dB (19%) | −1.54 dB | 1.26 dB |

In the ring-focus geometry the rays leaving the main dish pass around the
subreflector (Sec. 8-16), so the centre is a non-excited hole rather than scattered blockage. The
feed edge taper has a broad optimum at 19–21 dB. The design uses 18 dB, which is within 0.03 dB of
that optimum and gives a smaller horn.

## 6. Designs

All three use main f/D = 0.25, θ0 = 32°, Ds = 180 mm (3.5λ) and the same horn. Full HFSS inputs
are in [`hfss/HFSS_BUILD.md`](../../hfss/HFSS_BUILD.md). Each design folder also has
`rectenna_operating_table.csv`, which lists the subreflector shift, horn shift and source power
for every range.

| | **B2: D = 0.9 m** (200 W, recommended) | B: D = 0.8 m (200 W, ≤ 22.5 m) | **A: D = 1.2 m** (100 W) |
|---|---|---|---|
| Focal length / depth | 225 / 144.0 mm | 200 / 120.1 mm | 300 / 216.8 mm |
| Central hole radius | 90 mm | 90 mm | 90 mm |
| Sub vertex / rim height | 245.3 / 268.3 mm | 223.2 / 245.2 mm | 314.7 / 340.0 mm |
| Ellipse 2a, e, axis tilt | 213.2 mm, 0.633, 41.8° | 215.0 mm, 0.622, 42.3° | 209.9 mm, 0.655, 40.9° |
| Feed phase centre / horn mouth z | 124.3 / 144.5 mm | 101.1 / 121.3 mm | 196.0 / 216.2 mm |
| Antenna efficiency (excl. line) | 64.7 % | 63.8 % | 66.1 % |

**Design B2, 200 W, operating points** (the full table is in `hfss/B2_D900/rectenna_operating_table.csv`):

| Range | 5 m | 7.5 m | 10 m | 12.5 m | 15 m | 17.5 m | 20 m | 22.5 m | 25 m |
|---|---|---|---|---|---|---|---|---|---|
| In band | 82% | 22% | 23% | 31% | 41% | 53% | 67% | 80% | 89% |
| W on rectenna | 28 | 34 | 36 | 30 | 25 | 30 | 28 | 29 | 29 |
| Source set to (W) | 159 | 193 | 198 | 185 | 179 | 195 | 178 | 174 | 195 |

## 7. Feed horn (smooth wall)

A conical TE11 horn fed from WC150 (Ø 38.1 mm). Aperture Ø 121.3 mm (2.34λ), flare 198.7 mm
long at an 11.8° half-angle, −18 dB CP taper at ±32°, phase centre 20.2 mm behind the mouth.
16.5 dBic on its own. The E/H mismatch costs 0.29 dB of cross-polar power compared with a
corrugated horn. A Potter stepped horn (Sec. 7-9) would recover most of that without
corrugations. The horn radiates LHCP; two PEC reflections (Sec. 7-4) leave the output LHCP.

The horn alone was also checked as a short-range mode with the subreflector removed. It gives
at most 23 W/m² at 5 m with 200 W, so it is not useful.

## 8. Caveats

* **Subreflector diffraction** (0.64 dB) is extrapolated below 6λ in Table 8-4. It is the
  largest single uncertainty, about ±0.5 dB, and HFSS (IE/MoM) should settle it.
* **The in-band share is sensitive to ripple.** At ranges where the coverage is below about 50%,
  small model errors move it noticeably. The power delivered to the rectenna (25–36 W) is the more robust figure.
* Ground reflections are excluded, as requested.
* **Exposure:** 25–35 W/m² is above the 10 W/m² ICNIRP/FCC general-public limit, so the test
  area needs controlled access. Expect 52–58 dBW EIRP; check the ISM-band test-site rules.

## 9. Next steps that would change the answer

1. **Shaped subreflector for a flat-top spot** (Sec. 8-20.4). This targets uniform density over
   the square and would lift the in-band share in the 7.5–15 m gap and at 100 W.
2. **Interchangeable subreflectors or main dishes**, if the test plan allows a hardware change between short- and long-range runs.
3. **Exact component part numbers** for the circulators and polariser, to replace the typical loss column.

## 10. Files

| Path | Content |
|---|---|
| `report/design_charts.html` | Design-process charts (page) |
| `validation/presentation_results.py` → `report/figures/<phase>/` (local) | Presentation figures and data points |
| `hfss/HFSS_BUILD.md` | Variables, equation-based curves, horn, LHCP port, solver plan |
| `hfss/{A_D1200,B_D800,B2_D900}/` | Main and sub profiles, peak-focus table, rectenna operating table |
| `hfss/horn_profile.csv`, `hfss/horn_pattern_model.csv` | Horn wall profile and predicted patterns |
| `results/rectenna_sweep.json` | 1 m² rectenna sweep, 13 dishes × 9 ranges × 2 sources |
| `results/feasibility_sweep.csv` | Peak-density sweep (line loss included) |
| `results/plot_data.json`, `results/design_summary.json` | Chart data and design numbers |
| `design/*.py` | Models. In `design/`: `python3 rectenna_study.py`, `python3 final_designs.py`, `python3 plot_data.py`, `python3 build_page.py` |
