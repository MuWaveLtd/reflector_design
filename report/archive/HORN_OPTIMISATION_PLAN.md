# Plan: optimise the feed horn for each design

**Feasibility.** This can be done. The code already has the structure for it, and the gain at stake is large enough
to matter.

## Where things stand

The horn is a smooth-wall conical TE11 horn.
* **It is defined by three numbers:**
  * the half-angle θ₀ it must illuminate (the rim of the dish or subreflector);
  * the edge taper there, in dB;
  * the flare phase S = a²/(2λR), which sets the horn length.
* **The model is accurate.** It is within 0.03 dB of Milligan Table 7-4, and within 0.5–1% of Balanis Table 12.2
  beamwidths (`validation/BALANIS_BENCHMARK.md`).

| Design | Horn today | Searched? |
|---|---|---|
| Offset single, offset Gregorian, ring focus, raised Cassegrain | θ₀ = 32°, 18 dB, S = 0.12, fixed | No. All tuned for Phase 1 coverage of the 1 m² rectenna. |
| Vertex-fed Cassegrain | θ₀ 16–28°, taper 8–12 dB, S 0.08–0.24 | **Yes**, jointly with the geometry: candidates, then a prefilter by efficiency, then a full evaluation |

**What is at stake.** Measured with the current models at 35 m: changing only the edge taper changes the aperture
efficiency (GO, before other losses) by:

| Taper | 8 dB | 10 dB | 12 dB | 14 dB | 18 dB (now) | 22 dB |
|---|---|---|---|---|---|---|
| Offset single | 72.1% | **73.3%** | 72.6% | 70.9% | 65.6% | 58.2% |
| Ring focus | 70.7% | 75.7% | 78.8% | 80.5% | **81.5%** | 79.7% |

* **Offset dish:** a 10 dB horn gives **+0.5 dB of gain**, about 11% less power when power-limited (Phase 3, the
  50 kW study). The horn also gets 23% smaller.
* **Ring focus:** already near its optimum.
* **Different designs need different horns.** Balanis Fig. 15.20 makes the same point: the best taper depends on the
  geometry.
* **Different goals need different horns too.** Power-limited, far-field cases want the taper that gives the most
  gain (about 10–12 dB). Near-field coverage of a small rectenna wants a more Gaussian beam (the 18 dB of Phase 1).
  The best horn depends on the design goal, not only on the antenna type.

## What changes

### 1. Make the horn a design choice for every antenna

* **Choice tuple.** Extend the vertex Cassegrain's "choice" mechanism to all five antennas. The designer already runs
  one job per (dish, choice) and keeps the best per dish:
  * `choice = (theta0, taper_dB, S, horn_type)`;
  * plus each geometry's own existing extras, such as the Cassegrain rim extension.
* **Default grid (user-adjustable):**

  | Parameter | Values |
  |---|---|
  | Taper | 8, 10, 12, 14, 16, 18, 22 dB |
  | S | 0.08, 0.12, 0.20, 0.28 |
  | θ₀ | where the geometry allows it (see table below) |

* **What θ₀ does in each geometry:**

  | Antenna | θ₀ is | Free? |
  |---|---|---|
  | Offset single | the rim-cone half-angle, so it sets f for a given D and offset | Yes |
  | Offset Gregorian | the feed cone to the subreflector; the Mizugutch solve depends only on θ₀ | Yes |
  | Ring focus | the feed angle to the sub rim | Yes |
  | Raised Cassegrain | the sub half-angle; changes sub size and blockage | Yes |
  | Vertex-fed Cassegrain | already searched | — |

* **Horn types:** smooth TE11 first. Corrugated (HE11, Milligan Sec. 7-11 / Table 7-6, Balanis Sec. 13.6) and Potter
  dual-mode (Milligan Sec. 7-9) can be added later. They remove the 0.29 dB cross-polar loss of the TE11 horn,
  which is +0.29 dB for every design, and give equal E- and H-plane patterns with a stable phase centre.

### 2. Make the search affordable: two stages and caching

* **Stage 1, prefilter (cheap):**
  * Build the geometry once per (D, θ₀) and swap in each horn pattern.
  * Score each horn on the goal:
    * far-field gain (least-power / fixed-power goals);
    * or the in-band coverage at 2–3 representative ranges with a coarse focus sweep (coverage goal).
  * Keep the best 3 per dish.
* **Stage 2:** full evaluation (all ranges, all focus settings) of the 3 survivors.
* **Stage 3:** the existing final refinement on the chosen design only.

**Estimated cost** (5.79 GHz, 4 workers): offset or ring focus 1–3 min per design, Cassegrains 3–6 min, offset
Gregorian 10–20 min (10–11 min now with the fixed horn). Without the geometry cache and prefilter, the Gregorian would take hours, so
that cache is the critical step.

### 3. Constraints and physics checks to carry with each horn

* **Horn size:**
  * Max flare length and max aperture, generalising today's vertex-only `max_horn_length_m`.
  * The circular-waveguide size stays single-mode TE11 (existing).
* **Clearances:** the existing checks are re-run for each horn, since a bigger horn is a bigger obstruction:
  * the offset horn against the outgoing beam;
  * the Gregorian horn and feed line against the ray bundles;
  * the Cassegrain horn shadow, which sets the sub size by equal blockage.
* **Subreflector diffraction (Milligan Table 8-4):** the table covers 10–15 dB tapers only. Tapers outside that range
  are clamped and flagged, which matters because the gain-optimal taper is about 10 dB.
* **Phase centre:** placed by the practical phase centre (Milligan Eq. 8-7). Extend the Table 7-5 check across the
  S range searched; today only S = 0.12 is tested.
* **Power handling:**
  * New check: for the 100 kW-class designs, flag CW power handling of the circular guide, polariser and horn throat
    against the source power.
  * This is a catalogue / thermal limit, not textbook physics, so it will be a user-set limit with a warning.

### 4. Outputs and GUI

* **Data:** `design.json` gets a `horn_search` table: every candidate horn with its score, length, aperture and
  reason (kept, pruned, or infeasible), plus the chosen horn.
* **Build sheet:** a "Horn trade" section.
* **GUI, New design form (Advanced section):**
  * horn search on/off;
  * taper, S and θ₀ ranges;
  * horn types;
  * max horn length and aperture.
* **GUI, results:** a "Horn" panel on the Overview with the chosen horn and a chart of gain or coverage against
  taper.
* **Re-evaluate** keeps the chosen horn, as it does today with the design choice.

### 5. Validation

* **Unit tests:**
  * Milligan Table 7-4 across all S (done: `BalanisBenchmarks`), and Table 7-5 across the S range.
  * Balanis Eqs. 15-59/15-61/15-62: efficiency, spillover and taper split (done for cosⁿ feeds). Add the same split
    for actual TE11 horn patterns at several tapers, checked against a direct integration.
  * Milligan Table 8-10 for the ring focus at the tapers searched (existing test covers 10–18 dB).
* **Independent re-trace:** re-trace each optimised design with the independent tracer
  (`validation/exact_gregorian.py` for the Gregorian) and the exact Rayleigh-Sommerfeld check.
* **Re-run the studies:** Phase 1 (1 m², 5–25 m), Phase 2, Phase 3 and the 50 kW study. Report the change against the
  fixed-horn results, especially whether the 50 kW ranking changes.

## Phases and effort

| Step | Work | Effort |
|---|---|---|
| 1 | Horn choice tuple and geometry caching for offset and ring focus; stage-1 prefilter; tests | 1 session |
| 2 | Raised Cassegrain and offset Gregorian (the θ₀-dependent geometry cache) | 1 session |
| 3 | Constraints (size, diffraction-table flags, power-handling warning) and outputs | 0.5 session |
| 4 | GUI controls and the horn panel | 0.5 session |
| 5 | Re-run all studies, independent re-trace, report | 0.5–1 session (mostly run time) |
| Optional | Corrugated / Potter horn models (new pattern model, validated against Milligan Table 7-6 / Balanis Sec. 13.6) | 1 session |

## Decisions needed before starting

1. **What the horn should optimise for.**
   * Recommended: use the design's own goal (best coverage, or least power), so the same search serves both.
   * The alternative is always maximising far-field gain, which is simpler but wrong for near-field coverage.
2. **Horn types.** Smooth TE11 only for now, or include corrugated horns as well? Corrugated horns give +0.29 dB
   everywhere and suit high-power, high-efficiency designs, but are heavier to build.
3. **Size and power limits** to enforce: maximum horn length and aperture, and the CW power rating of the feed chain
   (relevant to the 100 kW designs).
4. **Run-time budget.** Is 10–20 min for an offset Gregorian design acceptable, or should the default grid be
   coarser?
