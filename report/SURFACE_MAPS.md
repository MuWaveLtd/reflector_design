# Main-dish surface maps (structural deformations) in the design tool

18 Oct 2026. Code: `beamdesign/surface_map.py`. Hooks: `OffsetGregorian._ray_arrays` (GO) and
`po_dual._main_currents` (PO). Spec fields: `main_surface_map`, `main_surface_zernike`. Tests:
`tests/test_surface_map.py`. Validation: `validation/surface_map_check.py`, with its log in
`validation/surface_map_check.log`.

## Why

The loss budget used to treat every main-dish error as a Ruze loss (Milligan Eq. 8-69). That is right for
small-scale random error, because the scattered power leaves the rectenna. Structure-scale deformations work
differently. Gravity at elevation, thermal gradients and deployment (defocus, coma, astigmatism) change the **shape**
of the deliberately defocused near-field spot, and moving the sub can partly compensate them
(`report/TOLERANCES.md` section 1). They must therefore go into the field itself.

## Input

Both inputs use the antenna frame:
* x lies in the offset plane, y across it, and z along boresight;
* the paraboloid is x² + y² = 4 f z;
* the projected aperture is a circle of diameter D centred at (H, 0). H, D and f are in the design sheet (`geometry`
  and `hfss.variables`).

**`normal`** is the deviation along the surface normal, in mm. It is positive **away from the focus**, i.e. behind
the design surface, where the reflected path gets longer.

* **CSV** (`main_surface_map`: a file path, relative to the working directory). It has a header row
  `x_m,y_m,normal_mm` and one row per point over the projected aperture, in any order (FE nodes are fine). Values
  are interpolated linearly on the points' Delaunay triangulation and are zero outside their hull.
* **Zernike** (`main_surface_zernike`: `{mode: rms_mm}`). Each term is rms-normalised (Noll) over the projected
  aperture circle, so the value is the rms normal error of that term. The radius is ρ = |(x − H, y)|/(D/2), the
  angle θ = atan2(y, x − H), and the terms are zero outside ρ = 1. The modes are `piston`, `tilt x`, `tilt y`,
  `defocus`, `astigmatism 0`, `astigmatism 45`, `coma x`, `coma y`, `trefoil 0`, `trefoil 30` and `spherical`.
  These are the same shapes and normalisation (zero mean, unit rms) as `validation/tolerance_study.zernike`.

If both inputs are given, they are summed. Both are validated in `Spec.validate`: the file must be readable with
numeric columns and at least 3 points, the modes must be known and the values finite with |rms| ≤ 100 mm, and only
the offset duals (`offset_gregorian`, `offset_cassegrain`) are accepted.

**Handing over structural FE output:**
1. Export the deformed main-dish nodes in the antenna frame above.
2. Remove the rigid-body motion that the pointing loop will take out. This means piston, and tilt if the beam is
   steered closed-loop. Keep everything else, including focal-length change. The tool applies exactly what it is
   given, so tilt stays in and steers the beam.
3. Convert each node's displacement **u** into the normal component. The normal at (x, y) is
   **n** = (−x/2f, −y/2f, 1)/|…|, which points towards the focus, so `normal_mm` = −**u**·**n**.
4. Write one row per node. The x, y used are the undeformed node positions, which is adequate for mm deformations.
   One file per load case (elevation, thermal case, after deployment) gives one evaluation per case.

## What the tool does with it

* **GO** (`OffsetGregorian._ray_arrays`): each ray gets an extra path of 2 δ(P) cos(ψ/2) at its own main-dish hit
  point P, with cos(ψ/2) = √(f/(f + z)) (Ruze's normal-to-path factor). This covers every aperture field the tool
  builds: the coarse and refined sub search, the maps, the guard points, and the aperture efficiency
  (`aperture_integral`, so `eta` and gain include the deformation).
* **PO** (`po_dual._main_currents`): the main-dish currents get exp(−j k · path) at their points. The surface is
  phase-only, as in GO, and the currents stay on the design surface. This reaches `near_field`, `patterns` and the
  design sheet's `po_check`.
* **Search:** `offset_gregorian.evaluate` (and so `offset_cassegrain`) attaches the map to the geometry
  (`geo.main_map`). The sub-move search then re-focuses against the deformed dish. `designer.evaluate_existing(d,
  {"main_surface_zernike": {...}})` and a full design run pass it through unchanged.
* **Loss budget:** the `main surface` Ruze item stays, with `surface_rms_main_m` meaning the **residual random
  (small-scale) part only**. Its note says that the deterministic map is applied explicitly. The map's own effect
  shows in the field, the efficiency and the required power, not as a budget line.
* **Without a map** nothing changes: `geo.main_map` is None and every code path is the same. The golden tests pass
  unchanged.

## Validation

| Check | Result |
|---|---|
| Zero map (defocus 0 mm) | GO field bit-identical (`np.array_equal`); golden designs pass unchanged |
| Constant extra path | GO and PO fields multiplied by exp(−jkc) exactly, so the density is unchanged. A normal **piston** is *not* a constant path (2δ cos(ψ/2) varies over the dish), so it is a small defocus. It is kept as a mode for completeness |
| Zernike normalisation | rms over the aperture 2.00 mm for 2 mm, zero mean (5 modes) |
| CSV against analytic | defocus + coma sampled on a 3 cm grid and interpolated, within 0.02 mm |

**GO against PO with a map** (defocus 2 + astigmatism 0° 1.5 + coma y 1.5 mm rms, sub fixed, where GO and PO agree
without a map). "Mean" is the core mean (−3 dB core of the unmapped spot); the last two columns are the density ratio
map / no map.

| Case | rms(PO − GO), no map | rms(PO − GO), with map | Mean, GO | Mean, PO | Peak, GO | Peak, PO |
|---|---|---|---|---|---|---|
| 35 m offset Cassegrain scaled ×1/6 (sub 17 λ), 70 kft | 9.8 % | 6.6 % | 0.585 | 0.609 | 0.571 | 0.607 |
| Phase 1 0.8 m Gregorian (sub 6 λ), 10 m | 6.3 % | 19.6 % | 0.707 | 0.802 | 0.701 | 0.794 |

Mechanism for the Phase 1 gap: a 6 λ sub puts the main dish in its diffraction far field. PO's nominal illumination is
then itself slightly defocused, so a defocus map partly cancels it.

The Phase 1 boresight gain against pure defocus shows this (`surface_map_check.gain_vs_defocus`; GO / PO, dBic):

| Defocus | GO | PO |
|---|---|---|
| 0 | 31.87 | 31.75 |
| ±1 mm | 31.75 / 31.75 | 31.18 / 32.04 |
| ±2 mm | 31.37 / 31.37 | 30.31 / 32.05 |

* **The curvatures agree.** The mean loss of the ± pair is 0.13 dB (GO) and 0.14 dB (PO) at 1 mm, and 0.50 dB and
  0.57 dB at 2 mm, so the map enters both models the same way.
* **PO's optimum is offset by about +1.5 mm.** This is the known small-sub regime limit
  (`report/PHYSICS_AUDIT_FULL.md` section 2), not a map error.
* **The scaled Phase 3 case agrees to 4–6 %**, and its sub is 6× smaller in wavelengths than at full scale, so this
  is an upper bound.

**35 m offset Cassegrain, 2 mm rms defocus**, through the tool's own `evaluate`. The ratio is the required source power
over the power without the map (TOLERANCES.md in brackets).

| Altitude | No map | Sub at the design setting | Tool's own sub search |
|---|---|---|---|
| 55 kft | 58.9 kW | 75.7 % in band (infeasible) | 99.8 kW (1.70), see below |
| 60 kft | 56.3 kW | 79.0 % (infeasible) | 59.3 kW (1.05) |
| 65 kft | 61.3 kW | 1.265 (1.27) | 64.2 kW (1.048) (1.11) |
| 70 kft | 67.2 kW | 1.242 (1.24) | 70.6 kW (1.050) (1.11) |
| 75 kft | 74.0 kW | 1.232 (1.23) | 77.7 kW (1.050) (1.08) |

* **With the sub at the design setting**, TOLERANCES is reproduced to 0.01.
* **With the tool's sub search**, the result is *better* than TOLERANCES' 1.08–1.11. The tool's 2-D grid finds a
  move of about (−170, +59) mm along the walk-free axis, against TOLERANCES' local 3-axis search from the design
  setting, about (−90, +31) mm.
* **Efficiency** drops from 0.756 to 0.625 (−0.83 dB). Ruze with the same rms gives 0.89 dB; the taper weights the rim, where defocus is largest, less.

## Open issues

* **The 55 kft search miss.** At 55 kft the tool's coarse search misses the refocused setting and settles at
  (63, −17) mm for 99.8 kW, so the design-level required power reads 1.35× instead of about 1.05×. A scan
  (`surface_map_check.scan55`) shows that feasible settings exist:
  * (−450, 155) mm: 56.9 kW, 80 % in band, a ratio of 0.97 (the defocus helps the nearest altitude);
  * (−505, 175) mm: 60.6 kW, 80 % in band.

  The cause is the search, not the map. The feasible valley is only about ±15 mm wide across the move axis: at
  55 kft this design's best coverage at any power is exactly the target (TOLERANCES.md). The walk-free line passes
  about 15 mm beside the valley, and the 2-D grid spacing across it is 262 mm.

  I tried a second pattern-search start at the best-coverage coarse point. It did not help, so I reverted it.
  Possible fixes:
  * seed the search with the design's saved settings (plus the map's defocus shift);
  * add a finer across-axis grid near the line.

  Either would need the golden designs re-checked.
* The CSV map is in metres for one dish size. Automatic dish sizing with a CSV applies the same absolute map to each
  candidate dish (it is zero outside the points). Zernike maps scale with D.
* There is no sub-reflector map in the Spec yet (the `sub_path` hook exists for studies), and no GUI form field: the
  JSON spec only.
