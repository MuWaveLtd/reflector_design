# PO check of the trade-study leader: 35 m offset Gregorian H2 (TSP6)

TS4 follow-up 3 (report/TRADE_RESULTS.md §9). This is the same full-scale vector-PO check that TS4 ran on the
offset Cassegrain (TRADE_RESULTS.md §6), now on the winner, `offset_gregorian_H2` (20°, 14 dB, S 0.05).

## Method

`validation/trade_po_og.py` applies the method of `trade_study.po_check` to a list of cases and writes one JSON
and one npz per case to `designs/trade_po/offset_gregorian_H2/`.
* The design is the TS4 screening result `D:\rd-TS4\designs\trade\offset_gregorian_H2` (design.json, matrix.json,
  point.json).
* Each case uses its own F2 sub setting from the 140-case matrix.
* GO is the design model (`core` field, aimed per case) at all 11634 wing cells.
* PO is `po_dual.near_field` at full scale, with the analytic horn E/H patterns, LHCP, on the same beam-normal
  cell projections.
* PO is scaled by the loss budget without its "sub diffraction" item (0.122 dB), because PO contains that
  diffraction. Both fields are multiplied by case.factor.
* Sampling: 93–96 k sub × 3.24 M main points.
* Each case ran as one process with all numba threads, on a PC with no other jobs.
* Target: 80 % of the wing within 25–40 W/m²; line loss 0.75 dB.

## Results

| Case | Sub (dx, dz) mm | GO kW | PO kW (PO/GO) | Mean density PO/GO | Peak PO/GO | rms diff | Best in-band GO / PO | PO in-band at the GO power | Runtime s |
|---|---|---|---|---|---|---|---|---|---|
| 15 km 0°, heading 0 | (35.9, −44.2) | 85.73 | **83.99 (−2.0 %)** | 1.015 | 1.011 | 1.51 % | 80.3 / 80.8 % | 71.5 % | 2660 |
| 15 km 0°, heading 90 | (30.7, −39.5) | 76.64 | **75.28 (−1.8 %)** | 1.011 | 1.007 | 1.15 % | 80.3 / 81.0 % | 75.2 % | 2658 |
| 15 km 30°, heading 0 | (−18.1, 24.0) | 45.65 | **45.77 (+0.3 %)** | 0.991 | 0.984 | 1.28 % | 80.0 / 81.3 % | 79.8 % | 2971 |
| 15 km 30°, heading 90 (15–17 km worst) | (30.7, −39.5) | 88.49 | **86.92 (−1.8 %)** | 1.011 | 1.007 | 1.15 % | 80.3 / 81.0 % | 75.1 % | 3365 |
| 24 km 30°, heading 90 (matrix worst) | (−13.1, 17.8) | 93.17 | **93.56 (+0.4 %)** | 0.991 | 0.986 | 1.08 % | 100 / 100 % | 79.2 % | 3087 |

The GO kW equal the matrix F2 values for every case, so the check reproduces the screening model exactly.

## Findings

* **GO and PO agree to 1.1–1.5 % rms**, with mean density ratios 0.991–1.015. This is the expected 1–2 % band
  (CLAUDE.md, EXTERNAL_BENCHMARKS.md) and slightly tighter than the OC (1.0 / 2.5 %).
* **Source power moves by −2.0 % to +0.4 %.** The 15 km 0° heading 0 case sits on the 2 % line. The PO power is
  lower there, so GO is conservative.
* **The ranking does not move.**
  * Worst case over the matrix: 93.2 → 93.6 kW (+0.4 %). The runners-up are at 98.5–101 kW (5–8 % behind), and the
    OC is at 156.5 kW / unreachable in PO.
  * 15–17 km worst: 88.5 → 86.9 kW (−1.8 %).
* **Unlike the OC at 15 km 30° heading 90, nothing becomes unreachable.** The OG's best in-band share is 80.0–80.3 %
  in GO, a knife edge like the OC's. In PO it rises to 80.8–81.3 % instead of falling. So the target stays
  reachable in PO at every case checked.
* **Feasible count (sensitivity, not a ranking change).** 15 km 0° heading 0 is 85.73 kW in GO, just over the
  85 kW cap, and 83.99 kW in PO. In PO that case is feasible, so the F2 count would be 133/140 instead of 132. This
  is within model accuracy either way.
* **"PO in-band at the GO power" (71–80 %) is not a model disagreement.** Least power puts the coverage on a cliff,
  so the in-band share swings by several percent for a 1 % density change. Where PO is 1–1.5 % hotter (the 15 km 0°
  cases), the hottest cells pass 40 W/m² at the GO power. This metric only says the operating power must come from
  the as-built field, not the model. It does not show a 5–9 % coverage error.

## Surprise: 15 km 30° heading 90 is 15 km 0° heading 90 scaled

These two cases use the same F2 setting. Their GO and PO densities are proportional cell by cell (ratio
0.8660–0.8662, against cos 30° = 0.8660), so their powers differ by exactly 1/cos 30°.

The reason is the geometry. At heading 90 the slant foreshortens only the wing chord (`Rectenna.project`:
X = −u cos ψ, Y = v). The chord is short against the beam's variation scale, so the field is the same. One of the
two PO runs was therefore redundant. It is kept as a consistency check: the PO solver gives the same ratio to
2e-4. In the matrix, the heading-90 slant cases at one range are close to cos ψ-scaled copies of each other. This is
worth knowing before spending PO or HFSS time on them.

## Runtime

2658–3365 s per case (15 km 0°: 2660 s; 30° cases: 2970–3370 s), 4.1 h (14 741 s) in total for the 5 cases. One process, all
numba threads, on a PC with no other jobs.

Reproduce: `python validation/trade_po_og.py [design_folder] [km:deg:heading ...]` (default: the 5 cases above,
resumable).
