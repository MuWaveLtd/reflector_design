> **Superseded. This audit was a snapshot taken before the physics fixes and the refactor; its statements that no code has been changed and its confidence ranks no longer describe the repository. Current physics audit: `report/PHYSICS_AUDIT_FULL.md`. Entry map: `docs/INDEX.md`.**

# Physics audit of `beamdesign` against Milligan, *Modern Antenna Design* 2e

**Scope.** Every physical model in `beamdesign/` (and the `design/` scripts it was ported from) was
mapped to the textbook section, equation or table it should follow. For each one:

* the code was re-read against the printed equation or table;
* numerical checks were run where possible;
* a confidence rank was assigned.

Status: the audit only. No code has been changed.

**Confidence scale**

| Rank | Meaning |
|---|---|
| **High** | Matches the book exactly, or is verified numerically against it. |
| **Med** | Physically sound, but uses an approximation or a method the book does not use. Small effect on results. |
| **Low** | Departs from the book in a way that changes results, or relies on an extrapolation or assumption the book does not support. |

## 1. Checks run for this audit

| Check | Result |
|---|---|
| TE11 horn principal patterns vs Table 7-4 (10 dB k-space values) | 4-decimal match (existing test) |
| Phase centre vs Table 7-5, S = 0.12 | E: 0.103 R vs 0.109 R (−6%). H: 0.039 R vs 0.042 R (−7%). Equals 1–2 mm, ≈ λ/30 |
| GO power conservation, offset single (D 0.8 m) | aperture power 0.8908 vs feed co-pol inside the rim cone 0.8912 (0.04%) |
| GO power conservation, offset Gregorian (D 0.85 m), two reflections | 0.8908 vs 0.8912 (0.04%) |
| Feed power lost by stopping the pattern at θ = 90° | co-pol at 90° is −43 dB, so negligible |
| Mizugutch Eq. 8-85, Eq. 8-86 (G85) | exact (existing test) |
| Fresnel near field vs the analytic uniform-disc result | match (existing test) |
| Cassegrain virtual-focus motion per unit subreflector shift | ray trace 1.20 (paraxial theory 1 + 1/M² = 1.16); see item F5 |
| CP squint, offset single (Eq. 8-48) | 0.342°, i.e. **149 mm beam walk at 25 m**, not in the field model |
| Feed mismatch from the subreflector (Eq. 8-30, hand calculation) | C100: \|Γ\| ≈ 0.35 (RL ≈ 9 dB). See item F2 |

## 2. Confidence by model component

### Feed horn (`horn.py`, Sec. 7-2)

| Aspect | Book reference | Conf. | Comment |
|---|---|---|---|
| TE11 aperture field + quadratic phase | Eq. 7-16, S = a²/(2λR) | High | Exact. |
| E/H principal patterns | Eqs. 7-17, 7-18 | High | Matches Table 7-4. |
| CP co/cross = (E ± H)/2 | Sec. 7-2 + Sec. 8-3 (XOL in Eq. 8-11) | High | Standard TE11 result. Cross-pol power counted as loss, as Eq. 8-11 does. |
| Gain / directivity | Eq. 7-19 | High | Numerically integrated over 0–90°. Backlobe ≈ −43 dB, negligible. |
| Sizing the horn for a taper at θ0 | Table 7-4 / Eq. 7-20 method | High | Solves the same Eqs. 7-17/18 directly instead of reading Table 7-4. Equivalent and more general. |
| Phase centre | Table 7-5; "practical phase centre" Sec. 8-4 | Med | Weighted LSQ fit over −12 dB, 6–7% short of Table 7-5. Book defines it as minimum PEL over the reflector cone (Eq. 8-7). 1–2 mm effect, absorbed by the focus control. |
| Flare angle, slant radius, flare length | geometry of Sec. 7-2 | High | Exact cone geometry. |
| Circular-waveguide size, waveguide length | not in Milligan | n/a | First principles (TE11/TM01 cutoffs). Correct, but not textbook. |

### Reflector geometry

| Aspect | Book reference | Conf. | Comment |
|---|---|---|---|
| Paraboloid, f/D ↔ ψ0 | Eqs. 8-1, 8-2 | High | |
| Cassegrain e, M | Eqs. 8-63, 8-64 | High | |
| Hyperboloid a, b, c, sub diameter | Eqs. 8-52…8-58, 8-67 | High | Ds found by numeric rim intersection, equivalent to Eq. 8-67. |
| Raised-horn sizing: equal feed shadow and sub blockage | Sec. 8-13.1, Fig. 8-15 | High | Shadow 4f tan(α/2) as in the book's Dfb. Uses the true mouth position (book: "account for Dpc"). |
| Vertex-fed 2c = f + pc | Sec. 8-13 | High | |
| Ring focus | Eqs. 8-81…8-83 | High (geometry), Med (aperture distribution) | Distribution not cross-checked against Fig. 8-17 / Table 8-10. |
| Offset paraboloid f, H, ψ0, ψe | Eqs. 8-35…8-38 | High | |
| Offset Gregorian Mizugutch axis, H | Eqs. 8-85, 8-86, 8-87 | High | |

### Aperture fields (GO) and near field

| Aspect | Book reference | Conf. | Comment |
|---|---|---|---|
| GO amplitude mapping, axisymmetric | Eq. 8-84 / 8-110 power conservation | High | |
| GO amplitude, offset (√P/ρ) and Gregorian (√P·ρF/ρf/ρm) | Sec. 8-11, 8-17 (energy conservation) | High | Verified to 0.04% above. |
| Defocus / focus control by exact ray path | Sec. 8-4 (Eq. 8-14 is the book's quadratic estimate) | High as GO | More exact than Eq. 8-14. GO validity for subs of only 3.5–6λ is the weak point (Sec. 8-13.2). |
| Blockage: aperture field zeroed inside the shadow | Eq. 4-111 (scattered case), Table 4-40 | Med-High | Same as Eq. 4-111, the book's "more severe case". Struts not in the field model. |
| CP polarisation sense through reflections | Sec. 7-4 / 8-11 | High | One reflection → RHCP horn. Two → LHCP horn. |
| CP squint, offset single | Eq. 8-48 | **Low** | Reported in the outputs, but the scalar field model assumes no squint. See F1. |
| Reflector cross-pol (offset single) | Sec. 8-11 | Low | Scalar model. HFSS will show it. |
| Radiating near field | Eq. 2-21, Fresnel form | High for R ≥ 5 m | Fresnel phase error ≤ 0.2 rad at 5 m. No range guard for shorter distances (F8). |

### Loss budget (`losses.py`, `_losses` in each geometry)

| Aspect | Book reference | Conf. | Comment |
|---|---|---|---|
| Subreflector diffraction loss | Table 8-4 | **Low** | See F3. |
| Main-reflector surface loss, A = 1 | Eq. 8-69, Table 8-6 (e = 1) | High | Assumes ε is the path-length error. |
| Subreflector surface loss, A = 0.85 | Tables 8-6 / 8-7 | Low (tiny impact) | See F6. |
| Struts, fixed 0.15 dB | Sec. 8-14 (IFR + Eq. 4-111) | Low | See F4. |
| Feed mismatch caused by the subreflector | Sec. 8-9, Eq. 8-30 | **Missing** | See F2. |
| 0.03 dB horn ohmic; 0.05 dB offset support arm | not in the book | Med | Nominal, documented in REPORT.md only. |
| Line loss 0.94 dB (WR159, circulators, polariser) | not in Milligan (Pozar + datasheet values) | Med | Outside the book's scope. |

### Not from the book (by design)

These are not textbook items and need no textbook fix. They are listed so it's clear they are not
Milligan-based:

* The rectenna in-band metric and the power-tuning rule.
* Clearance and slide scalings: 3.86λ and 0.6·max (offset), 2.9λ and Ds 6λ (Gregorian), the
  ring-focus Ds rule.
* Choosing the smallest dish within 2% of the best coverage.

## 3. What needs fixing to match the textbook (in priority order)

### F1. CP beam squint of the offset single reflector is not modelled (Eq. 8-48). Impact: HIGH
* The model calculates the squint (0.342° for O8) but radiates a perfectly centred spot.
* At 25 m that is a **149 mm sideways walk** (in y, perpendicular to the offset plane). That is
  15% of the rectenna side, enough to drop the 25 m coverage well below the 87% claimed.
* **Fix:** apply Eq. 8-48 as a linear phase tilt across the aperture, sin ψs·k·y, with the sign set
  by LHCP. Or move the rectenna centre by R·tan ψs and report that as an aiming offset.
* The offset Gregorian is not affected (Mizugutch, Eq. 8-85).

### F2. Feed mismatch from the subreflector vertex not computed (Sec. 8-9, Eq. 8-30). Impact: HIGH for the Cassegrains
* The sub vertex is a stationary-phase point facing the horn.
* Eq. 8-30 (with ρ1 = ρ2 = b²/a, ρ0 = a + c and the horn gain) gives:
  * C100: |Γ| ≈ 0.35 (RL ≈ 9 dB, about 12% reflected).
  * Vertex-fed design: |Γ| ≈ 0.3.
* These are upper-end estimates, because the sub sits in the horn's near field (ρ0 ≈ 3–4λ). They
  are still far above the "−15 dB" assumed in the HFSS sheets.
* With CP the return comes back in the opposite sense. Whether it reaches the circulator load or
  rings between the polariser and the sub depends on the polariser, which matters at 200 W.
* **Fix:**
  * Add Eq. 8-30 to `cassegrain.py` and `ring_focus.py` (the ring focus has no on-axis specular
    point, which is one of its advantages).
  * Report RL and mismatch loss in `design.json`.
  * Add a vertex-plate option as the book suggests.
* The offset designs have no stationary point facing the feed, so they are negligible.

### F3. Subreflector diffraction loss: Table 8-4 is used outside its range. Impact: MEDIUM-HIGH for the dual reflectors
1. **Below 6λ the loss is extrapolated linearly.** All the subs here are 3.5–6λ (C100 4.2λ, CV 3.7λ,
   G85 6.0λ). The table itself falls off roughly as Ds^-0.65, so a power-law extrapolation gives
   about 15% more loss than the linear one at 3.7λ. The book gives no data here at all.
   * **Fix:** flag these results as extrapolated in the outputs.
   * **Fix:** use the book's own remedies. Size the sub with Kildal's formula (Sec. 8-13.2, now
     unused) and extend the sub rim 1–2λ beyond the GO edge, which the book says cuts Cassegrain
     diffraction loss "significantly". Then re-trade blockage against diffraction as in Table 8-5.
2. **Taper is extrapolated beyond 15 dB.** The raised Cassegrain uses an 18 dB taper, so the
   weight is 1.6 and the loss falls below the 15 dB table.
   * **Fix:** clamp at the 15 dB table (conservative).
3. **Rows are missing.** The table in `losses.py` stops at 20λ; the book continues to 30, 40, 60,
   100λ (10 dB) and 50, 100λ (15 dB). Above 20λ the code holds the 20λ value, which overstates the
   loss at higher frequencies or larger subs.
   * **Fix:** add the rows. This doesn't affect the present 5.79 GHz designs.
4. **Wrong family for Gregorian and ring focus.** Table 8-4 is for a Cassegrain (convex)
   subreflector. The book says the Gregorian "already has a lower diffraction loss". The G85 figure
   (0.53 dB) and the ring-focus figures are therefore pessimistic.
   * **Fix:** label them as upper bounds.
5. **Applied as a uniform scalar.** Diffraction is a single power factor on the near-field map. In
   reality it reshapes the edge illumination. This can't be fixed within the book's methods; HFSS-IE
   is the check.

### F4. Strut loss fixed at 0.15 dB (Sec. 8-14). Impact: MEDIUM
* The book's method: induced-field ratio (IFR) × projected strut area, then Eq. 4-111. It also
  counts strut sections in the spherical-wave region between the sub and the main.
* For three 10 mm (λ/5) round struts on a 1 m dish, IFR > 1 and a rough estimate is 0.2–0.3 dB.
* **Fix:** add a strut model with these inputs: number, radius, attachment radius. Use IFR from the
  book's circular-strut curves, and the cross-pol rule (3 struts: 20 log Axp + 2.5 dB).

### F5. Subreflector-shift focusing uses the ray trace, not the Sec. 8-13.3 rule. Impact: LOW (information only)
* As printed, the book says a hyperboloid translation is equivalent to a virtual-feed move
  "reduced by (M−1)/M" (0.60 for C100).
* The exact ray trace gives a factor of 1.20 (paraxial theory: 1 + 1/M² = 1.16).
* The code's ray trace is the more exact method, and nothing in the code depends on the printed
  rule.
* If you hand-check the `dz_sub` operating tables against that rule, they will disagree by about
  2×. Trust the trace and the HFSS sweep.
* No code fix is needed. Just note this in the HFSS sheets.

### F6. Subreflector surface loss uses a fixed A = 0.85 (Tables 8-6 / 8-7). Impact: VERY LOW (< 0.03 dB at ε = 0.3 mm)
* **Fix:** look up A by eccentricity and main f/D.
  * Table 8-6 (path-length ε): C100 (e 2.34, f/D 0.35) gives 0.80; the vertex-fed design gives
    about 0.82.
  * Ellipsoids (e < 1) are worse than paraboloids: G85 (e 0.36) gives ≥ 1.26 (extrapolated below
    the table's e = 0.5).
* Use Table 8-7 instead if the spec's `surface_rms_*` are normal-direction manufacturing
  tolerances. That also applies to the main reflector: A = 0.69–0.89 by f/D in the e = 1 row, in
  place of A = 1.
* Add a `surface_rms_is_normal` flag to `Spec`.

### F7. Phase centre is a LSQ fit, not the book's practical phase centre (Sec. 8-4, Eq. 8-7). Impact: LOW
* **Fix:** find the axial point that minimises PEL over the cone the reflector subtends. Check it
  against Table 7-5 in the tests (now 6–7% low).
* This moves the nominal horn position by 1–2 mm. The focus optimisation absorbs it, but the HFSS
  sheet's "phase centre" figure becomes the book's definition.

### F8. No validity guard on the near-field range (Eq. 2-21 in Fresnel form). Impact: LOW now, HIGH if misused
* The package accepts any distance. Below about 3 m for these apertures, the Fresnel approximation
  (and the separable 2-D offset transform) breaks down.
* **Fix:** warn when k·(|x−x′|max)⁴/(8R³) > π/8. Optionally use the full Eq. 2-21 kernel (exact
  1/r and obliquity) for short ranges.

### F9. Ring-focus aperture distribution not validated (Sec. 8-16, Fig. 8-17 / Table 8-10). Impact: LOW
* **Fix:** add a regression test that reproduces one book case.

## 4. Summary

* **The core physics is right, and for the most part verified numerically:** horn patterns and
  gain, all reflector geometry (Cassegrain, ring focus, offset, offset Gregorian with Mizugutch),
  GO power mapping, blockage and the Fresnel near field.
* **The weak parts are the corrections the book supplies but the code applies loosely or not at
  all:**
  * offset CP squint (F1)
  * Cassegrain feed mismatch (F2)
  * diffraction loss outside Table 8-4's range (F3)
  * strut loss (F4)
* F1 and F2 can change the conclusions:
  * F1 lowers the offset-single coverage at long range unless the rectenna is aimed for it.
  * F2 is a 200 W power-handling concern for both Cassegrains.
* Both strengthen the case for the offset Gregorian, which none of the high-impact findings affect.

## 5. Fix status (applied after the v1 designs were saved to `designs/v1_pre_audit/`)

| # | Fix | Status | Where | Effect on the 5.79 GHz / 200 W designs |
|---|---|---|---|---|
| F1 | Offset CP squint, Eq. 8-48 | **Done** | `offset.py`: aperture phase tilt; aimed and unaimed coverage; aim correction in the output | O8: 86% if the dish is tilted 0.34°. If not, 25 m falls from 92.5% to 84%. |
| F2 | Sub-vertex feed mismatch, Eq. 8-30 | **Done** | `losses.stationary_point_reflection`, `cassegrain.feed_mismatch`; reported as \|Γ\| and RL, counted as loss | C100: \|Γ\| 0.34, RL 9.5 dB, 0.52 dB (upper estimate). CV v3: 0.12, RL 18 dB. Ring focus, offset, Gregorian: none (no stationary point). |
| F3 | Table 8-4 range | **Done** | `losses.diffraction_loss`: all rows added, log-log interpolation, taper clamped to 10–15 dB, power-law extrapolation below 6λ (flagged), upper-bound flag for concave subs. Kildal optimum reported. Rim extensions of 1–2λ tried (Cassegrains) and chosen by gain. | Diffraction rose 0.1–0.25 dB for the 18 dB-taper designs. On these 19λ dishes the rim extension and Kildal sizing both lose to the GO size, because the horn shadow already sets the sub size. |
| F4 | Struts, Sec. 8-14 | **Done** | `struts.py`: round-strut IFR from the canonical cylinder solution, IFR_M for CP, Eq. 8-73 area × IFR, Eq. 4-111 on the aperture field | 3 × 10 mm struts: 0.14–0.16 dB (was a fixed 0.15). Override with `strut_loss_db`. |
| F5 | (M−1)/M sub-shift rule | **Noted** | build sheets say not to hand-check `dz_sub` with the printed rule | none (the ray trace is used) |
| F6 | Sub surface factor A | **Done** | `losses.surface_scale_factor` (Tables 8-6/8-7). `surface_rms_is_normal` selects the table. | ≤ 0.03 dB |
| F7 | Practical phase centre, Eq. 8-7 | **Done** | `horn.practical_phase_center`; the horn is placed by it, and the LSQ / E / H centres are still reported | C100 horn: 29.1 mm, was 20.2 (PEL gain 0.008 dB). Moves the C100 sub to 227.8 mm and the CV v3 2c to 271.3 mm. My audit's "1–2 mm" estimate was too low for the ±32° horn. |
| F8 | Fresnel validity guard | **Done** | `designer.fresnel_warnings` → `warnings` in `design.json` and the build sheet | no warnings at 5–25 m |
| F9 | Ring-focus validation | **Done** | test against Table 8-10 with a cos^N(θ/2) feed | SPL within 0.004 dB and ATL within 0.03 dB of the book, for Ds/D = 0.1 and 0.2 and 10–18 dB tapers |
| F10 | Offset Gregorian focus control (added after the audit; see `validation/GREGORIAN_VALIDATION.md`) | **Done** | `offset_gregorian.py`: the virtual-focus point-source field is replaced by an exact trace of the translated ellipsoid (rim included, ray-tube amplitudes valid through ray-map folds); (dx, dz) optimised directly | G85: the v2 table's settings gave 61–66% at 5–10 m instead of the claimed 70–94%. v3 (`designs/v3_exact_focus/`): mean 91.3%, independently re-traced within 1.5 points |

Tests: 16 pass (`python -m unittest discover -s tests`). The new tests cover:
* Table 8-4 points
* Tables 8-6/8-7
* the Eq. 8-31 book example (|Γ| = 1.59 λ/D)
* Kildal on the Sec. 8-13 example
* strut IFR limits
* the practical phase centre against Table 7-5
* Table 8-10
* the O8 squint walk

New outputs: `designs/v2_post_audit/` (catalogue in `CATALOGUE.md`). The hand-built `hfss/` sheets and
`designs/v1_pre_audit/` are unchanged.
