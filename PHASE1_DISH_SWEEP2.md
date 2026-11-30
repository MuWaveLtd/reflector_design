# Phase 1 dish sweep 2 (quick results, GO + Fresnel model, no PO)

150 W source cap, 5.79 GHz, 1 m x 1 m square rectenna, flat/level, distances 10/15/20/25/30 m, band 25-35 W/m^2
(default), `--settings-search global`, no repoint, feed-line loss default (0.94 dB). Built with the worktree branch
`claude/project-thread-v56ptq` (global-search fix). Cells below: in-band % / source W / sub dx,dz (mm).

## Result

**Final design: offset Cassegrain, D = 3.2 m, dual-mode horn (CMA-optimised)** in `oc_dm_opt_D3.2_FINAL/`.
Mean in-band 94.5 %, aperture efficiency 68.1 %, 86 / 88.5 / 100 / 98 / 100 % at 10 / 15 / 20 / 25 / 30 m, source
137 / 136 / 147 / 144 / 147 W. Horn choice (theta0 18 deg, taper 14 dB, S 0.12, geometry trial 7): aperture radius
109.7 mm, flare 742 mm, flare half-angle 6.5 deg, guide radius 17.75 mm (the HFSS sheet in the folder has the dual-mode
step dimensions). The conical CMA-optimised horn at 3.2 m gives 94.1 % mean (86 / 88 / 99.5 / 98 / 99 %), 62.1 % efficiency
and needs more power (149-150 W at 10-20 m), so the dual-mode horn is the pick.

**Diameter rule (Cassegrain):** the smallest dish whose fixed-horn (dual-mode, 18 deg / 16 dB / S 0.12) design keeps
>= 80 % in band at every one of the five distances. 3.1 m misses by 1 point (79 % at 10 m); 3.2 m passes with a 82 %
minimum. The margin at 3.2 m is thin and the pick depends on the horn guess. 3.3 m (84.5 % minimum) is the safer
alternative. Dishes of 1.4-2.5 m, the range first swept, are too small for a Cassegrain: its convex sub diffracts and
shadows more, and no dish up to 2.5 m reaches the target (best conical-optimised mean 70 % at 2.5 m).

**The Cassegrain is not stuck at the unmoved sub seed.** An in-band scan along the walk-free sub axis (-3..+3 spans,
D = 1.8 m) peaks at only 36 % at 10 m and 56 % at 30 m, and the global, dense and refine searches agree. Small dishes
simply cannot do it.

**Gregorian comparison:** offset Gregorian reaches the target at much smaller dishes (conical-optimised: 1.6, 1.8 and
2.0 m all keep >= 80 % at all distances; 2.2 m fails at 78 %), see the tables. A 3.2 m Cassegrain has 2.5 times the
aperture area of a 2.0 m Gregorian.

## Caveats (read these)

* **Cassegrain sub is about 12.4 lambda (rim chord 640 mm, width 335 mm in the geometry file). Geometrical optics is
  unreliable for subs below about 30 lambda, so the coverage numbers here are probably OPTIMISTIC and must be
  confirmed with physical optics (PyPO).** No PO was run, as requested. The design's own sub-diffraction loss
  (Table 8-4 at 12.4 lambda) is 0.44 dB.
* Near-field warning in the design: at R = 10 m the Fresnel phase error is 0.43 rad (> pi/8); the near-field model is
  not reliable below 10.3 m for this aperture.
* The fixed-horn sweeps use a best-guess horn, not a per-dish optimum; only the 3.2 m design was horn-optimised.
* The first 24-run horn-optimised sweep with repoint was stopped part-way (12 no-repoint runs finished; the repoint
  runs never ran). A quoting bug had also made the first batch overwrite one folder; the finished folders listed here
  are from the fixed rerun.
* In-band is evaluated on a 400-cell grid, so values move in 0.25-0.5 % steps.

## In-band vs distance

![in-band vs distance](phase1_inband_vs_distance.png)

(One line per dish; dotted line = 80 %; the black line is the final 3.2 m horn-optimised design.)

## Sub-reflector movement (final design, 3.2 m, 10-30 m in 2.5 m steps)

Same horn as the final design, global settings search at every distance (`oc_D3.2_sub_study/sub_study.json`).
Loss columns: in-band points lost (at the 150 W cap, re-aimed at the rectenna centre) when the sub is off its optimum by
that distance, worst of +/-, along / across the walk-free axis and along x / z.

| range (m) | in-band % | sub dx (mm) | sub dz (mm) | along axis (mm) | across (mm) | loss pts @1 mm along/across/x/z | @5 mm along/across/x/z |
|---|---|---|---|---|---|---|---|
| 10 | 83.5 | -8.7 | -2.9 | -7.1 | -5.8 | 0.5/0.5/0.0/1.0 | 1.0/1.5/1.0/1.5 |
| 12.5 | 85.0 | 46.2 | 56.9 | 22.6 | 69.7 | 0.5/0.5/0.5/0.5 | 0.5/1.0/1.0/0.5 |
| 15 | 88.5 | 11.4 | 23.1 | 2.3 | 25.6 | 0.0/1.0/0.0/1.0 | 1.5/3.0/1.0/3.0 |
| 17.5 | 94.5 | 39.4 | 21.6 | 28.9 | 34.3 | 0.5/0.5/0.0/0.5 | 3.5/4.5/1.5/9.0 |
| 20 | 97.5 | -5.9 | 0.7 | -5.8 | -1.5 | 1.0/1.0/1.0/1.0 | 1.5/2.0/1.5/1.5 |
| 22.5 | 96.0 | -18.4 | 4.6 | -18.9 | -2.4 | 1.0/1.0/1.0/1.5 | 3.5/3.0/2.0/3.0 |
| 25 | 96.5 | -18.5 | 4.8 | -19.0 | -2.2 | 0.5/1.0/0.5/1.0 | 2.5/1.5/1.0/3.5 |
| 27.5 | 99.0 | -11.1 | 6.0 | -12.5 | 1.6 | 0.5/1.0/1.0/1.0 | 1.0/1.5/1.0/1.0 |
| 30 | 98.0 | -11.1 | 6.0 | -12.5 | 1.6 | 0.5/0.0/0.0/0.0 | 1.0/1.5/0.0/1.5 |

**Travel.** Total sub travel over 10-30 m is about 48 mm along the walk-free axis (axis direction -21.6 deg from x
in the x-z plane; range -19 to +29 mm) and in dx -18 to +46 mm, dz -3 to +57 mm. The axis is the walk-free direction
(the beam does not walk across the rectenna as the sub moves along it). The optimum is not a smooth function of range
(12.5 m needs about +23 mm along and +70 mm across, 15 m only +2 mm along): the in-band landscape is shallow, so
several settings are within a point or two of each other. I did not test a smooth monotonic schedule, which would
probably cost 1-3 points but is easier to drive.

**Precision.** +/-0.5 mm costs at most 1.0 in-band point; +/-1 mm costs at most 1.5 points (typically 0.5-1);
+/-2 mm up to 1.5-3 points; +/-5 mm up to 9 points (z at 17.5 m; typically 1-4.5). A 1 mm step and about +/-1 mm
positioning tolerance on the sub (all three axes, including the across-axis and z directions) keeps the loss within
about 1.5 points. The precision is the same on every axis within a factor of two. This does not include the sub's
surface error, thermal drift or mount compliance, and it is a GO result (see caveat).

## STEP CAD

`STEP/` (written with `beamdesign/cad.py`, extended in the worktree to support offset_cassegrain; shapes are for
footprint and form, splines through sampled profiles, not surface tolerance):

* `oc_D3.2_dualmode_main_reflector.step`, `oc_D3.2_dualmode_subreflector.step` (positioned, sub at the 20 m setting
  dx 7.8 mm, dz -0.61 mm of the final five-distance design), `oc_D3.2_dualmode_horn.step`
* `oc_D3.2_dualmode_assembly_sub_at_20m.step` (main + sub + horn)
* `oc_D3.2_dualmode_subreflector_local_frame.step` (the sub in its own frame)

The sub bounding box matches the design's own rim (x 37-677 mm on the fixed-horn variant, y +/-142 mm). The 9-distance
study's own 20 m setting is dx -5.9 mm, dz +0.7 mm (a different, equally good optimum); the CAD sub uses 7.8 / -0.61.

## Folders (this directory; every folder holds design.json, operating_table.csv, HFSS_BUILD.md, CSVs)

* `oc_dm_opt_D3.2_FINAL`, `oc_conopt_opt_D3.2`: horn-optimised 3.2 m Cassegrain (dual-mode / conical)
* `oc_dm_fixed_D<d>`: Cassegrain, dual-mode fixed horn, D = 1.8-4.0 m (1.4 and 1.6 m: no feasible design with that horn)
* `oc_conopt_D<d>`: Cassegrain, conical CMA-optimised, D = 1.4-2.5 m
* `og_dm_fixed_D<d>`, `og_conopt_D<d>`: Gregorian, dual-mode fixed horn / conical optimised, D = 1.4-2.5 m
* `oc_D3.2_sub_study/sub_study.json`

## Tables (in-band % / source W / sub dx,dz mm)

### Offset Cassegrain, dual-mode horn, fixed guess (18 deg / 16 dB / S 0.12)

| D (m) | 10 m | 15 m | 20 m | 25 m | 30 m | min |
|---|---|---|---|---|---|---|
| 1.8 | 33.0% / 42 W / -0.1,-0.1 | 29.0% / 100 W / 1.6,-0.9 | 33.0% / 148 W / 73.3,-3.0 | 47.0% / 149 W / 55.7,-5.6 | 61.5% / 148 W / 45.0,-3.7 | 29.0 |
| 2.0 | 50.0% / 52 W / 15.4,10.9 | 34.0% / 80 W / 0.2,-0.5 | 31.0% / 100 W / 1.0,-0.3 | 40.5% / 149 W / 66.4,-10.0 | 53.0% / 148 W / 53.6,-8.2 | 31.0 |
| 2.2 | 53.0% / 61 W / 12.4,5.6 | 48.0% / 60 W / -0.1,-0.3 | 36.0% / 95 W / -0.3,0.2 | 35.0% / 101 W / 0.7,-0.2 | 46.5% / 149 W / 66.7,-6.6 | 35.0 |
| 2.5 | 73.5% / 87 W / 15.2,4.0 | 72.5% / 78 W / 5.7,4.0 | 56.5% / 76 W / -7.3,-11.9 | 42.0% / 104 W / 1.3,-3.0 | 40.0% / 106 W / 1.4,-0.3 | 40.0 |
| 2.8 | 81.0% / 111 W / 50.9,33.2 | 81.0% / 98 W / 14.6,0.9 | 89.0% / 98 W / -1.1,-0.8 | 70.0% / 96 W / 0.0,-0.1 | 52.0% / 107 W / -0.2,0.1 | 52.0 |
| 3.0 | 79.0% / 136 W / 85.0,44.4 | 81.0% / 114 W / 13.2,0.6 | 90.5% / 108 W / 3.7,2.0 | 95.5% / 113 W / 1.8,1.5 | 68.0% / 107 W / 0.5,-0.2 | 68.0 |
| 3.1 | 79.0% / 129 W / 82.0,68.0 | 83.5% / 124 W / 27.9,6.6 | 91.5% / 116 W / 7.1,3.1 | 97.0% / 120 W / 0.2,0.2 | 85.0% / 111 W / -2.1,-4.6 | 79.0 |
| 3.2 | 82.0% / 133 W / 101.2,72.7 | 83.5% / 135 W / 34.9,8.0 | 93.0% / 124 W / 10.0,-1.6 | 97.0% / 124 W / 0.5,0.5 | 95.5% / 125 W / 0.2,-4.7 | 82.0 |
| 3.3 | 84.5% / 117 W / 1.5,-0.9 | 83.5% / 121 W / -8.7,-41.9 | 90.5% / 125 W / 20.2,14.2 | 97.0% / 130 W / -1.2,-0.6 | 99.0% / 135 W / 2.1,1.1 | 83.5 |
| 3.4 | 88.0% / 117 W / 2.8,2.7 | 79.5% / 143 W / 58.1,44.1 | 87.5% / 128 W / 30.8,24.5 | 97.0% / 137 W / 2.1,1.6 | 99.5% / 141 W / 1.9,2.6 | 79.5 |
| 3.5 | 88.0% / 144 W / 36.3,18.1 | 91.5% / 131 W / -15.7,-50.5 | 84.5% / 139 W / 51.7,33.0 | 98.0% / 145 W / 5.3,0.8 | 99.5% / 147 W / 0.3,0.9 | 84.5 |
| 4.0 | 95.0% / 150 W / -36.1,-54.5 | 95.5% / 150 W / -54.4,-96.6 | 84.0% / 130 W / -56.7,59.9 | 89.5% / 125 W / -64.8,43.5 | 98.0% / 150 W / -25.2,19.6 | 84.0 |

### Offset Cassegrain, conical horn, CMA-optimised

| D (m) | 10 m | 15 m | 20 m | 25 m | 30 m | min |
|---|---|---|---|---|---|---|
| 1.4 | 21.0% / 134 W / 0.0,-0.0 | 32.5% / 139 W / 75.2,-11.1 | 49.0% / 149 W / 46.5,-13.6 | 65.5% / 150 W / 32.0,-8.9 | 81.0% / 150 W / -11.3,4.1 | 21.0 |
| 1.6 | 24.5% / 110 W / 14.5,-14.0 | 28.5% / 141 W / 77.9,-33.6 | 41.0% / 147 W / 71.5,-28.4 | 55.0% / 148 W / 54.1,-22.1 | 67.5% / 145 W / 31.9,-8.8 | 24.5 |
| 1.8 | 54.0% / 65 W / -3.6,-2.4 | 32.0% / 133 W / -0.8,0.5 | 33.0% / 144 W / 79.1,-11.1 | 43.5% / 150 W / 59.4,-8.4 | 56.0% / 145 W / 35.4,-8.1 | 32.0 |
| 2.0 | 52.5% / 66 W / 25.8,14.6 | 40.0% / 104 W / 0.7,-0.5 | 31.0% / 127 W / 0.7,-0.2 | 39.0% / 150 W / 88.0,-14.4 | 49.5% / 149 W / 65.7,-13.6 | 31.0 |
| 2.2 | 95.5% / 127 W / -5.1,-4.7 | 88.5% / 119 W / -1.1,-0.8 | 47.0% / 150 W / -0.0,0.1 | 29.5% / 149 W / 99.1,-16.0 | 37.5% / 149 W / 79.0,-9.4 | 29.5 |
| 2.5 | 88.5% / 140 W / 3.1,5.3 | 77.0% / 117 W / -0.6,-1.4 | 90.5% / 128 W / 12.1,-12.1 | 53.5% / 150 W / 36.1,-42.6 | 40.5% / 150 W / 54.3,-26.4 | 40.5 |

### Offset Gregorian, dual-mode horn, fixed guess (38 deg / 20 dB / S 0.19)

| D (m) | 10 m | 15 m | 20 m | 25 m | 30 m | min |
|---|---|---|---|---|---|---|
| 1.4 | 79.0% / 149 W / 63.4,-78.4 | 88.0% / 149 W / 60.6,-49.8 | 85.5% / 150 W / 36.6,-37.4 | 86.0% / 149 W / 21.0,-23.1 | 89.0% / 149 W / 8.9,-9.8 | 79.0 |
| 1.6 | 78.0% / 148 W / 63.9,-86.9 | 83.0% / 148 W / 62.5,-60.0 | 88.0% / 150 W / 48.8,-42.1 | 85.0% / 150 W / 29.8,-30.5 | 86.0% / 150 W / 16.8,-18.9 | 78.0 |
| 1.8 | 74.5% / 146 W / 68.3,-89.3 | 77.5% / 150 W / 60.2,-71.8 | 86.0% / 150 W / 59.8,-46.4 | 85.5% / 150 W / 38.1,-35.5 | 84.0% / 150 W / 23.9,-24.9 | 74.5 |
| 2.0 | 57.0% / 150 W / 81.6,-82.8 | 73.5% / 150 W / 64.7,-76.9 | 78.5% / 149 W / 60.1,-56.1 | 87.0% / 150 W / 49.8,-37.8 | 84.0% / 150 W / 28.0,-30.4 | 57.0 |
| 2.2 | 52.5% / 59 W / 2.1,12.1 | 56.5% / 131 W / 75.0,-70.6 | 71.5% / 150 W / 55.6,-66.8 | 80.5% / 148 W / 53.2,-44.0 | 85.5% / 150 W / 39.0,-30.3 | 52.5 |
| 2.5 | 75.0% / 87 W / -0.4,24.0 | 69.0% / 76 W / -0.0,0.8 | 62.0% / 81 W / 9.4,-6.6 | 70.0% / 149 W / 72.1,-33.1 | 81.0% / 150 W / 57.2,-29.4 | 62.0 |

### Offset Gregorian, conical horn, CMA-optimised

| D (m) | 10 m | 15 m | 20 m | 25 m | 30 m | min |
|---|---|---|---|---|---|---|
| 1.4 | 75.5% / 148 W / 72.6,-69.5 | 86.5% / 150 W / 62.5,-41.6 | 83.5% / 150 W / 37.7,-28.1 | 84.0% / 150 W / 17.3,-15.5 | 88.0% / 149 W / 1.3,-1.1 | 75.5 |
| 1.6 | 83.0% / 150 W / 72.8,-79.3 | 86.5% / 149 W / 63.3,-52.0 | 84.0% / 150 W / 44.2,-34.9 | 81.0% / 150 W / 26.7,-24.3 | 84.0% / 150 W / 13.9,-13.7 | 81.0 |
| 1.8 | 86.5% / 149 W / 76.6,-81.1 | 83.5% / 150 W / 69.0,-50.5 | 95.0% / 150 W / 42.2,-29.6 | 85.5% / 150 W / 25.9,-21.7 | 82.5% / 149 W / 14.3,-13.3 | 82.5 |
| 2.0 | 83.0% / 149 W / 90.2,-87.6 | 83.5% / 148 W / 88.7,-45.7 | 94.5% / 128 W / 31.3,-22.9 | 95.0% / 150 W / 25.6,-17.4 | 83.5% / 150 W / 14.3,-12.5 | 83.0 |
| 2.2 | 78.5% / 150 W / 91.3,-110.1 | 78.0% / 149 W / 92.0,-58.8 | 95.0% / 108 W / 20.4,-15.1 | 99.5% / 149 W / 25.7,-15.4 | 89.0% / 150 W / 14.3,-12.5 | 78.0 |
| 2.5 | 86.5% / 114 W / 6.7,17.9 | 88.5% / 118 W / 25.3,-6.1 | 93.0% / 111 W / 5.2,-2.4 | 83.0% / 145 W / 25.1,-14.1 | 70.0% / 150 W / 26.9,-13.7 | 70.0 |
