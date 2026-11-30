# Low-altitude beam asymmetry: fix tests (7 Nov 2026)

35 m offset Cassegrain H2 baseline (designs/compare35_newphysics/offset_cassegrain), 5.8 GHz, 0.75 dB line,
80 % of the wing in 25-40 W/m^2, 20 deg slant, site 1300 m. GO + Fresnel design model; no PO/HFSS check yet.
Run from the repo root; outputs go to designs/lowalt_asymmetry/ (not committed). Set NUMBA_NUM_THREADS=1:
the scripts use 4 worker processes, and numba's default threads oversubscribe the cores (a 6 min run took >30 min).

| Script | Question | Run time (4 workers) |
|---|---|---|
| repoint_scan.py 55,60 | Least power with the aim re-pointed along x (beam-plane shift) over a 20 mm sub grid | 372 s |
| repoint_robust.py | Least and robust (+-0.25 dB) power with re-pointing, 55/60/64 kft, both headings | 591 s |
| yfocus_scan.py | Adjustable across-plane focus: aperture phase -k d y^2/2 per case, sub on the walk-free line; also the best FIXED d | 1200 s |
| spot_shape.py | -3 dB widths and lopsidedness of the chosen settings at 55 kft | ~10 s |

## Results (robust kW; sweep = designs/slant20_55-75kft/results.json)

| Alt (kft) | Heading | Sweep (today) | Re-pointed mount | Adjustable y-focus |
|---|---|---|---|---|
| 55 | 0 | 68.8 | 66.8 | 63.6 |
| 55 | 90 | 196.0 | 69.7 (shift 101 m, sub -298/-155 mm) | 68.9 (d -1.8e-4 /m, 0.53 lambda edge) |
| 60 | 90 | 189.9 | 73.6 | 72.7 |
| 64 | 90 | 153.9 | 74.0 | 73.8 |
| 67-75 | both | 70.3-86.5 | not run | unchanged (d ~ -2e-5) |

Best FIXED d over 55-75 kft x both headings: worst case 107.2 kW (d +1.2e-4) against 86.5 kW today at 75 kft, so a
static astigmatic shaping does not work; the focus must be adjustable.

Spot shape at 55 kft (x = offset plane; lopsided = max |S - mirror| as % of peak):

| Setting | Heading | -3 dB x / y (m) | Lopsided in x |
|---|---|---|---|
| today | 0 | 34.5 / 28.0 | 4.4 % |
| today | 90 | 40.5 / 32.0 | 7.1 % |
| re-pointed | 0 | 33.5 / 28.0 | 4.6 % |
| re-pointed | 90 | 28.0 / 36.0 | 1.9 % |
| y-focus | 0 | 34.0 / 27.0 | 1.4 % |
| y-focus | 90 | 27.5 / 36.0 | 0.2 % |
| nominal -67/+25 mm | - | 28.5 / 28.0 | 0.3 % |

Write-up with the option table: the "Phase 3 low-altitude beam asymmetry: causes and fixes" Claude Doc in the project.
