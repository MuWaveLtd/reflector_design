# GO aperture field: ray sampling and power outside the main beam (9 Nov 2026)

Scripts: `validation/go_ray_sampling/` (run from the repo root). Design: designs/compare35_newphysics/offset_cassegrain.
Figure: `validation/go_ray_sampling/far_field_cuts.png` (GO old mesh, GO 801, PO; cuts phi = 0 and 90 deg).

## Finding
`OffsetGregorian.aperture_field` (offset Gregorian and offset Cassegrain) deposits GO ray tubes cloud-in-cell on an
`n = NAP = 96` grid. With the old fixed feed-ray mesh (`MESH = 101` per side) the 35 m OC dish got 3018 valid rays
for ~7000 lit cells: **0.43 rays per cell**, rays ~0.56 m apart on 0.365 m cells. The ray lattice's grating lobe
(lambda / 0.56 m = 5.3 deg) folds back through the grid period (lambda / h = 8.1 deg) to ~2.8 deg, where a spurious
-15 dB lobe held **~13 % of sum |A|^2 h^2**. The amplitude looked speckled (median |A| 0.22 of max).
It was not caustics or the over-focused sub: at the same setting the lobe vanishes once rays are dense.

| ray mesh | rays / cell | sum |A|^2 h^2 | power > 0.74 deg (FFT) | |sum A h^2| |
|---|---|---|---|---|
| 101 (old default) | 0.43 | 1.065 | 13.4 % | 20.024 |
| 201 | 1.7 | 0.932 | 1.1 % | 20.021 |
| 401 | 6.8 | 0.926 | 0.38 % | 20.021 |

PO check (`far_field_po_vs_go.py`, our po_dual, sub lambda/5, main lambda, 113k x 359k samples; po_dual matches PyPO
to 0.04-0.06 % rms in Tier C). Far field on a polar grid to 3.5 deg, share beyond each angle:

| | > 0.3 deg | > 0.74 deg | > 1.5 deg | > 3 deg |
|---|---|---|---|---|
| GO, mesh 101 | 14.6 % | 13.6 % | 13.4 % | 0.16 % |
| GO, mesh 801 | 1.43 % | 0.31 % | 0.08 % | 0.006 % |
| PO | 1.56 % | 0.33 % | 0.11 % | 0.014 % |

Rays per cell needed (FFT power beyond 0.74 / 0.3 deg): 2 -> 1.16 / 2.29 %, **3 -> 0.36 / 1.51 %**, 4 -> 0.33 / 1.48 %,
8 -> 0.32 / 1.47 %. Cost per field (35 m, n = 96): 2 ms (101) -> 18 ms (2/cell) -> 29 ms (3/cell) -> 45 ms (4/cell).

## Fix
`aperture_field(nmesh=None)` now traces at MESH, and if there are fewer than `RAYS_PER_CELL = 3` valid rays per dish
cell (pi/4 n^2) re-traces once with the mesh scaled to reach it (+5 %). The upsampler (`n = NAP x fct`, ground
reflection) gets the same rule, so finer grids get proportionally more rays. An explicit `nmesh` is used as given.
`validation/tolerance_study.FINE` drops its fixed `nmesh = 3 MESH` (0.43 rays/cell at 3 NAP) for the rule.
Not changed: the eta field (`2 MESH - 1`, only its integral is used, which is mesh-independent to 0.01 %) and
`aperture_integral`. Small dishes already had enough rays (p1_200W_20m golden unchanged).

## Effect on results (before the fix -> after)
Rectenna least horn power, 5 OC cases at their saved settings (`mesh_vs_power.py`): old mesh was 0.06-0.27 % low.
Guard-point maximum (`mesh_vs_guard.py`): within 0.1 %. Tier C GO vs PO (`mesh_vs_tierc_po.py`, ours_bn PO):

| case | GO old kW | GO converged kW | PO kW |
|---|---|---|---|
| C1a 55 kft 20 deg | 51.386 | 51.473 | 51.136 |
| C1b 75 kft 20 deg | 78.746 | 78.911 | 79.056 |
| C3 75 kft 45 deg | 156.256 | 156.664 | 158.066 |

Goldens (tests/golden_designs.json, rewritten): see report/REFACTOR_CHANGES.md "GO ray sampling". Required source power
+0.11 to +0.14 % on the 35 m offset Cassegrain and Gregorian goldens; per-row source power -0.19 to +0.30 %; sub
settings move by one search step or less (largest 3 mm); Phase 3 CSV export peaks -0.01 to -0.08 %. All other goldens
unchanged. Golden runtimes: OC 5.0 -> 14.5 s, OG 6.8 -> 24.6 s, OC refine=False 0.8 -> 2.3 s (whole file ~1 min).
