# Validation of the offset Gregorian (G85) variable focus and the near-field power-density model

Scope: `beamdesign/geometries/offset_gregorian.py`, `beamdesign/nearfield.py`, and the v2 design
`designs/v2_post_audit/offset_gregorian/design.json` (D = 0.85 m, 200 W, 5.79 GHz).
Textbooks: Milligan, *Modern Antenna Design* 2e (the project's reference) and Balanis, *Antenna Theory* 3e (for comparison).

Method: an **independent** numpy ray tracer (`exact_gregorian.py`). It traces feed → **physically translated**
ellipsoid (with its real rim) → paraboloid → aperture plane. It uses exact path lengths and ray-tube (Jacobian) amplitudes.
It then propagates with the Fresnel kernel and also with the **exact Rayleigh-Sommerfeld** integral. The only
things taken from `beamdesign` are the geometry numbers and the horn power pattern. No field code is reused.
Re-run it with `python validation/run_gregorian_validation.py` (add `--reopt` for check 6). Figure: `gregorian_focus_validation.png`.

> **Status: fixed in `beamdesign` (section 5).** The findings below describe the v2 design and its virtual-focus model.
> The current G85 operating table is `designs/v3_exact_focus/offset_gregorian/`.

## Verdict

| Part | Status |
|---|---|
| Reflector geometry, Mizugutch condition (Eqs. 8-85/86) | **Correct.** Verified exactly. |
| GO aperture field at the nominal sub position | **Correct.** Matches the exact trace to 0.1%. |
| Near-field propagation (Fresnel form of Milligan Eq. 2-21) | **Correct.** Within 2.2% of exact Rayleigh-Sommerfeld at 5 m, and within 0.5% at 12.5 m and beyond. Power is conserved. |
| Variable focus (sub translation → "virtual focus" model) | **Not accurate at 5–10 m, and the operating table is unreliable at 5–17.5 m.** See below. |
| Achievable coverage | **Similar to the claim.** Re-optimised on the exact trace, the mean is 89% vs 85.7% claimed. It is lower at 5–7.5 m (66.5% and 84.5%) and higher at 12.5–25 m. |

## 1. How and why the focus varies

* **Why the beam must be refocused.** At 20–22.5 m the collimated beam (sub at its nominal position) is about the right size
  for the 1 m square. Closer in, the "column" of the beam is too concentrated and ripply. It has to be spread with a
  *diverging* wavefront. At 25 m it is slightly converged.
* **How a fixed feed is refocused.** The ellipsoid's two foci are the main focus F and the feed phase centre F′.
  Translating the sub by T = (dx, 0, dz) moves both foci by T, while the feed stays put. The feed is therefore −T away from
  the ellipsoid's own focus. The ellipsoid re-images it to a new point, the **virtual focus**, near F + (2–3)·|T|. The factor
  is 2–3 because the magnification is |M| = 2.1 (axial magnification ≈ M²). Moving the virtual focus *towards* the main dish
  does two things to the beam:
  * it diverges;
  * it lights a smaller patch of the dish (at 5 m, roughly x = 0.43–0.76 m of the 0.14–0.99 m dish; red rays in the figure).
* **Why the move is in x *and* z.** The move stays in the plane of symmetry (y = 0). The GUI side view draws this plane as a
  2-D "x–y" sketch, but it is the model's **x–z** plane. A y-move would steer the beam sideways. Within that plane the
  virtual focus must travel along one particular line, the **walk-free axis**, 71.0° from −z. It points roughly from F
  towards the centre of the used part of the dish.
  * The main dish is an *offset* piece of a paraboloid. Moving the focus along the paraboloid's own axis (z) adds a phase
    that is **linear across the offset aperture**, which steers the beam: about 255 mm of walk.
  * Milligan's ψ0 line (59°, the rim-cone axis, Sec. 8-11) does not work either. That ray lands at
    x = 2f·tan(ψ0/2) = 479 mm, 87 mm short of the aperture centre H = 567 mm. A focus shift along it therefore still
    leaves a tilt.
  * The code finds the 71° axis numerically (`walk_free_angle`). Physically, it is the direction that turns the focus shift
    into pure curvature, with no tilt, over the illuminated aperture.
  * Because the axis is inclined, both sub_dx and sub_dz change together. Their ratio is set by that axis and by the
    ellipsoid's imaging.

## 2. Checks and results

**Check 1 (nominal geometry).**
* Aperture power: exact 0.89110 vs feed co-pol within 32° 0.89119.
* Aperture efficiency: exact 0.6625 vs code 0.6620.
* Path-length spread across the aperture: 0 (an ideal Gregorian).

**Check 2 (Mizugutch).**
* Feed cones at 5°, 10°, 20° and 32° map to exact circles centred on x = H. The radius spread is below 10⁻⁹ µm.
* So the equivalent paraboloid is axisymmetric about the aperture centre, which is the condition that cancels CP squint.
* Its equivalent focal length is 741.1 mm = D / (4 tan(θe/2)).
* Note the sign convention: Milligan's M = (e+1)/(e−1) is negative for an ellipse, and the code uses |M|. The geometry is
  correct either way.

**Check 3 (propagation).** Ratio of Fresnel to exact Rayleigh-Sommerfeld density over the 1 m square:

| Range | Centre | Worst (corner) | Power through a large plane / aperture power |
|---|---|---|---|
| 5 m | 1.0008 | 1.022 | 0.874 (sub moved: some spill past the sub rim) |
| 12.5 m | 1.0004 | 1.0044 | 0.901 |
| 20 m | 1.0003 | 1.0017 | 0.889 / 0.891 |
| 25 m | 1.0002 | 1.0015 | 0.872 (a 12 m window truncates the tails) |

The Fresnel model slightly over-predicts the corner density at 5 m, by up to 2%. That is because it drops the 1/r and
obliquity factors. This is small next to the 1.4:1 band.

**Checks 4/5 (variable focus).**
* The exact trace uses the sub move from the table. Each row is compared with the code's virtual-focus model.
* "Path error" is the exact path minus the code's virtual-focus path at the same aperture point. λ = 51.8 mm.
* The last three columns are the share of the 1 m² rectenna in the 25–35 W/m² band.

| Range (m) | Sub dx/dz (mm) | Virtual slide (mm) | Path error rms (mm) | Peak density, exact/code | Table | Exact, table power | Exact, power re-tuned |
|---|---|---|---|---|---|---|---|
| 5 | +70 / −73 | 290 | 14.2 | 0.96 | 70.5 | **61.0** | 63.0 |
| 7.5 | +63 / −61 | 217 | 6.8 | 1.16 | 94.0 | **65.5** | 82.0 |
| 10 | +53 / −48 | 155 | 3.1 | 1.13 | 93.5 | **65.5** | 87.0 |
| 12.5 | +44 / −37 | 114 | 1.8 | 1.05 | 88.0 | 80.5 | 88.0 |
| 15 | +38 / −31 | 93 | 1.3 | 0.97 | 80.5 | 86.5 | 86.5 |
| 17.5 | +27 / −21 | 62 | 0.8 | 0.89 | 76.5 | 72.5 | 87.5 |
| 20, 22.5 | 0 / 0 | 0 | 0 | 1.00 | 89, 97 | 89, 97 | 89, 97 |
| 25 | −11 / +7 | −21 | 0.2 | 0.99 | 82.5 | 79.5 | 79.5 |

**Why it is wrong: the moved ellipsoid is astigmatic.**
* The code models the moved sub as an ideal point source at the virtual focus, which gives a spherical wavefront.
* A translated ellipsoid does not image the feed to a point. The in-plane (x) and out-of-plane (y) rays focus at different
  places.
* Fitting the exact aperture path with separate x and y curvatures leaves only 0.1–0.4 mm rms, so astigmatism is
  essentially the whole error:

| Range | Wavefront radius x / y, code (m) | Wavefront radius x / y, exact (m) |
|---|---|---|
| 5 m | 0.74 / 0.94 | 2.54 / 1.23 |
| 7.5 m | 1.15 / 1.40 | 2.90 / 1.55 |
| 10 m | 1.83 / 2.19 | 3.55 / 2.12 |
| 15 m | 3.41 / 4.06 | 5.31 / 3.64 |

* In the offset plane (x) the real beam spreads much less than the code assumes. The spot is elliptical, narrow in x, with a
  hotter centre (red in the figure's 7.5 m and 10 m maps).
* Two further approximations add to this, and both get worse with larger moves:
  * The code's amplitude mapping uses the unmoved sub and has no sub-rim cut-off.
  * The sub move comes from a least-squares ray-crossing point, and at large moves the rays no longer cross at one point.
* Balanis (Sec. 15.4.2, Cassegrain reflectors) warns of this directly: the virtual-feed concept "is not convenient for an accurate
  quantitative analysis".
* Milligan's sub-translation rule (Sec. 8-13.3) is stated only for small moves ("nearly equivalent"). The 5–10 m
  settings move the virtual focus by 3–5.6 λ.

**Check 6 (re-optimised on the exact trace).**
* The sub dx/dz is searched on a 2 mm grid, and the source power is re-tuned (≤ 200 W).
* Saved in `reoptimised_sub_moves.json`.
* The exact search is free in 2-D. The code searched only along the 71° axis, which is part of why the exact result is
  higher at 15–20 m.

| Range (m) | 5 | 7.5 | 10 | 12.5 | 15 | 17.5 | 20 | 22.5 | 25 |
|---|---|---|---|---|---|---|---|---|---|
| Sub dx / dz (mm) | +58/−99 | +67/−61 | +55/−52 | +44/−41 | +34/−31 | +23/−21 | +14/−12 | −2/+2 | −9/+10 |
| % in band (exact) | 66.5 | 84.5 | 91.5 | 92.5 | 93.5 | 95.0 | 96.5 | 97.0 | 87.0 |
| % in band (table) | 70.5 | 94.0 | 93.5 | 88.0 | 80.5 | 76.5 | 89.0 | 97.0 | 82.5 |
| Source (W) | 191 | 200 | 200 | 198 | 199 | 200 | 200 | 187 | 200 |

These rows are still a scalar GO model, so they share its limits:
* No diffraction from the 6λ sub edge.
* No reflector cross-pol.
* A 20 × 20-cell metric that is sensitive to ripple.

## 3. Theory cross-check: Milligan vs Balanis

| Item | Milligan 2e | Balanis 3e | Finding |
|---|---|---|---|
| Radiating near-field integral | Eq. 2-21: keeps the r′² phase terms | Eqs. 4-41 to 4-53: binomial expansion, third term kept, fourth term limited to π/8 | Same approximation. The code's planar form is the paraxial Fresnel kernel, (k/2πR)∫A e^{−jkρ²/2R}. |
| Region of validity | Sec. 2-2: L/λ ≥ r/L ≥ 1 | Eq. 4-55b: 0.62√(D³/λ) ≤ r < 2D²/λ = 2.1–27.9 m for D = 0.85 m | All ranges (5–25 m) are in the Fresnel region. The code's quartic-term guard (π/8) is the same criterion. Balanis also says to use the sum of the transmit and receive sizes for a receiving *aperture*. That does not apply here, because density is evaluated point by point; the exact RS check covers the off-axis corners. |
| Power normalisation / gain | Aperture-efficiency form (Sec. 4) | Same aperture-integral form | Verified by power conservation (check 3), so S is in W/m² per watt at the horn. |
| GO energy conservation | Eq. 8-84 | Ch. 15 GO aperture method | Verified independently: Jacobian trace vs the code's √P·ρF/(ρf·ρm). |
| Offset Gregorian, Mizugutch | Sec. 8-17, Eqs. 8-85 to 8-87 | Not covered (the Ch. 15 equivalent-parabola concept is consistent) | Verified exactly (check 2). |
| Feed displacement / defocus | Sec. 8-4 and 8-6 (BDF); Sec. 8-11: scan by moving the feed ⟂ to the ψ0 line | Sec. 15.4.1G "Phase Errors": defocusing is a phase error | Consistent. The 71° walk-free axis is an empirical choice that the geometry above justifies. Milligan's ψ0 rule is for *lateral scanning*, not defocus. |
| Sub translation ≈ virtual-feed move | Sec. 8-13.3: Cassegrain only, "nearly equivalent", (M−1)/M | Sec. 15.4.2: virtual feed is qualitative only | Used far outside the small-move regime. This is the source of the 5–17.5 m discrepancies. |

## 4. Recommendations (as written before the fix; 1 and 2 are now done, see section 5)

1. **Do not use the v2 operating table's sub moves and source powers at 5–17.5 m.**
   * At 7.5–10 m the table's power would leave only about 65% of the rectenna in band, with the centre at 39–40 W/m².
   * Use the re-optimised moves in `reoptimised_sub_moves.json`, or regenerate the table after fix 2.
2. **Replace the virtual-focus aperture field in `offset_gregorian.py` with the exact sub-translation trace,** and optimise
   (dx, dz) directly.
   * The trace in `exact_gregorian.py` takes about 1 s per setting with numpy.
   * A pure-Python port would be slower but feasible.
3. **Verify in HFSS (IE/MoM),** with the 5 m and 7.5 m rows first. The exact GO still ignores diffraction from the 6λ sub,
   and at 5 m the sub only lights about half the dish.
4. The 5 m case is fundamentally hard for this layout. Even optimised, it reaches 66.5%, against 70.5% claimed, at
   191 W.

## 5. Fix applied (v3)

`beamdesign/geometries/offset_gregorian.py` now computes the aperture field for a moved subreflector by an exact GO
trace in pure Python, with no new dependencies.

**How the field is computed**
* **Ray parametrisation:** feed rays are parametrised by stereographic coordinates (u, v), with tan(θ/2) = √(u² + v²).
  At the nominal position the Mizugutch geometry maps them linearly onto the aperture.
* **The trace:** each ray is traced analytically.
  * It is intersected with the translated ellipsoid, a quadric about its moved foci.
  * The sub-rim test is the physical rim cone, which moves with the sub.
  * It is then reflected and intersected with the paraboloid (main-rim test), and propagated to the aperture plane.
* **Ray-tube amplitudes:** each ray carries A·dA = √(U·dΩ·dA). dA/d(u,v) comes from mesh differences. This is Eq. 8-84
  energy conservation per tube. It stays finite where the ray map folds, and the overlapping sheets add coherently.
* **Gridding for the existing Fresnel routine:** rays are deposited cloud-in-cell on the aperture grid, each with its
  eikonal phase step to the cell centre. The existing separable `fresnel_map` then propagates the field.

**How the settings are chosen**
* (dx, dz) is optimised directly.
* **Dish sizing:** a 1-D sweep along a walk-free axis. That axis keeps the Fresnel spot centroid fixed at 10 m; it is
  −39.3° from +x, towards −z, for G85.
* **Final design:** a 2-D grid, because 5 m has two separate optima, then a pattern search down to 1 mm.

**Checks**
* **Pure-Python field vs the independent numpy tracer** (different integration route): within 0.7% at every v2
  setting, including the folded 5 m and 7.5 m maps.
* **Tests added** (`GregorianExactFocus`, 31 tests pass):
  * reference densities at 10 m and at the folded 5 m setting, within 1.5%;
  * energy conservation through a 10 m × 10 m plane at 20 m;
  * aperture efficiency.
* **The reference tests can tell the two models apart:** the old virtual-focus field differs by 13% at 10 m.
* **The regenerated table, re-traced independently** at its own settings and powers (`--verify`), reproduces every row
  within 1 point (Fresnel) and 1.5 points (exact Rayleigh-Sommerfeld).

| Range (m) | 5 | 7.5 | 10 | 12.5 | 15 | 17.5 | 20 | 22.5 | 25 | Mean |
|---|---|---|---|---|---|---|---|---|---|---|
| v3 table | 82.0 | 85.0 | 91.5 | 93.0 | 94.0 | 95.0 | 96.0 | 97.0 | 88.5 | 91.3 |
| Independent check, Fresnel | 82.0 | 84.5 | 91.5 | 92.0 | 93.5 | 95.0 | 95.5 | 96.0 | 87.5 | 90.8 |
| Independent check, exact RS | 81.0 | 83.5 | 90.5 | 92.0 | 92.5 | 94.5 | 95.0 | 96.5 | 87.5 | 90.3 |

**Aperture efficiency**
* The converged nominal GO efficiency is 0.6608 before losses. The old analytic grid gave 0.6620, and my coarser numpy
  run gave 0.6625. Both were quadrature error at the rim.
* The design's efficiency is therefore 55.4% (31.68 dBic), against 55.5% before.

**What remains (unchanged by the fix)**
* The model is scalar GO + Fresnel: no edge diffraction from the 6λ sub, and no cross-pol.
* The 5 m setting lights part of the dish and sits near a caustic.
* The tabulated power puts the hottest cell at the 35 W/m² band edge.
* Verify in HFSS, with the 5 m and 7.5 m rows first.
