# Speed: where the time goes and what was done (10 Nov 2026)

Asked: "can anything be done to speed up the code in general". Basis: the PR #8 tip (`33fe543`, GO ray mesh >= 3 rays
per cell), which made 35 m offset-dual evaluations about 3x slower. Rule for this round: only changes that leave every
result **byte-identical**; anything that moves numbers is listed as an option for Gabriel to approve.

Machine for every number below: the 4-core cloud sandbox (Python 3.13, numpy 2.5.3, scipy 1.18.1, numba 0.68.1),
BLAS one thread. "Before" = PR #8 tip, "after" = this branch, same box, run alone unless stated.

## 1. Results

| Workload | Before | After | Gain |
|---|---|---|---|
| Full 35 m offset Cassegrain design search (`designer.design`, the saved spec, workers = 4) | 476 s | 86 s | 5.5x |
| … of which the horn mode-matching check in `finalise` (`horn.horn_geometry` -> `_mm_step`) | 379 s | 9.7 s | 39x |
| Dense Phase 3 envelope, one angle x 10 ranges (`validation.envelope_study.job`, OC, `dense`) | 460 s | 93 s | 4.9x |
| 35 m OC golden (`evaluate`, refine) | 15.2 s | 4.2 s (6.4 s on 1 thread) | 3.6x |
| 35 m OG golden (`evaluate`, refine) | 22.9 s | 5.4 s (8.2 s on 1 thread) | 4.2x |
| One 35 m field (`aperture_field`, ~23 000 valid rays of a 277 x 277 mesh) | ~29 ms | 4.6 ms (4 threads) | 6x |
| `tests/test_golden_designs.py -n 4` | 29 s | 14.5 s | 2x |
| Full suite `pytest -n 4 tests` | 155 s (552 passed) | 75 s (558 passed, incl. the 5 new kernel tests) | 2.1x |

Identity checks (all byte-equal, not "within tolerance"):

* the golden evaluate output (all rows, every column, full float precision) of the 35 m OC, 35 m OG and the small OG,
  with and without refine, dumped as JSON from both trees: `cmp` equal;
* the dense envelope rows (10 cases, settings and powers): equal;
* the horn geometry dict of the 35 m OC horn check: equal;
* `tests/test_golden_designs.py` (21) and the full suite pass; new `tests/test_og_kernels.py` checks the compiled
  trace, deposit and kernel cache against the numpy code bit for bit (random sub moves, both sub types, tilted sub,
  sub surface error, main-dish Zernike map).

## 2. Where the time went (profiles, before)

**35 m OC golden (15.7 s under cProfile).** 73 % in `OffsetGregorian.aperture_field`: the numpy ray trace
`_trace_mesh` 8.0 s (769 traces: a probe at 101 x 101, then the re-trace at ~277 x 277 for 3 rays per cell),
`paraboloid_first_hit` 1.3 s, tube amplitudes 1.4 s, `np.add.at` deposit 1.2 s. The trace is ~80 whole-mesh numpy
temporaries of 77 000 doubles each, so it is memory bound. Scoring was most of the rest (4.2 s): `fresnel_map` 1.4 s,
and 2 s of Python list work (`tolist`, a Python double-loop transpose of the density grid for slant cases, list
comprehensions, `asarray` back). 49 of 383 fields were traced twice (the per-case pattern searches visit each other's
settings).

**Full 35 m OC design search (459 s).** The search itself was only 62 s. `finalise` took 396 s, 384 s of it the
full-wave horn check: `horn._mm_step` iterates `horn_mm.solve` 77 times on the same horn, changing only the input
radius and the phasing length, so the ~780 flare steps are the same every time. Their GSMs are cached
(`horn_mm._junction`, `lru_cache(512)`), but 512 < 780 and the steps are visited in a cycle, so an LRU never hits:
0 hits in 56 993 calls, each one 6.6 ms of scipy `jvp` (Bessel derivative).

**Dense envelope.** 13 000 fields for 13 300 scores (one field per scored setting): ~60 % field tracing, ~30 %
scoring, the rest search overhead.

**GUI loading** is not a bottleneck: `/api/design` 4–21 ms (lite / full, 3.3 MB), `/api/designs` 2.0 s on the first
call (scans ~200 saved designs, then cached), `/api/view3d` 1.6 s, beam 0.12 s, Sankey / margins / files < 2 ms.

**PO.** `po_dual` already runs a compiled, multi-threaded kernel; a full-scale Tier C case takes 1.3–1.4 h against
PyPO's 18 h (validation/PYPO_BENCHMARKS_2.md). Not changed here (see option G).

## 3. What changed (all byte-identical)

1. **Compiled offset-dual trace** (`beamdesign/geometries/_og_kernels.py`). One numba kernel per ray does the sub
   hit, both reflections, the aperture-plane hit, the ray-tube Jacobian and amplitude, written in the same operation
   order as the numpy code. It uses only +, -, *, / and sqrt, which are correctly rounded in both, and numba does not
   fuse multiply-adds without fastmath, so the numbers are identical. The feed factor of the amplitude (arctan,
   interp) is still computed by numpy, once per mesh (it does not depend on the sub move). The numpy code stays as
   the reference and the fallback (`BEAMDESIGN_NO_NUMBA=1`).
2. **Compiled deposit.** The cloud-in-cell deposit gathers indices, weights and paths in the order `np.add.at`
   added them and sums in that order; only the complex `exp` stays in numpy.
3. **Threads.** The trace runs mesh rows on numba's threads in the main process (1.5x on 4 cores) and on one thread in
   pool and pytest-xdist workers, where threads on top of processes were slower (goldens `-n 4`: 19.8 s with 4
   threads per worker, 14.5 s with 1). `BEAMDESIGN_THREADS=n` overrides.
4. **Field reuse in `core.evaluate`**: the last 64 fields are kept by setting, so a setting another case already traced
   is not traced again (383 -> 334 traces on the OC golden).
5. **Array scoring path**: `nearfield.fresnel_grid` returns the array (`fresnel_map` still returns lists); `case_values`
   transposes with numpy; `Field.score` scales with numpy. Same IEEE products, no list round trips.
6. **Fresnel kernel cache**: the columns exp(-j k (X - x)^2 / 2R) are cached per (k, R, points) and grid coordinate
   (the fields of one design are trimmed from the same grid), thread-safe for the GUI.
7. **Horn mode-matching cache**: `_junction` 512 -> 4096 entries, `_modes` 256 -> 2048 (peak memory unchanged at
   147 MB for the 35 m horn check).

## 4. Further options (ranked; none done)

| | Option | Expected gain | Effort | Effect on results |
|---|---|---|---|---|
| A | One process pool for all stages of a design search, seeded with the main process's horn cache (workers now start cold every stage and redo `dual_mode_alpha`, ~0.6 s per horn) | 10–20 s of the 86 s design search | small | none |
| B | Compile the analytic horn patterns (`horn._principal_patterns_full`: 71 000 calls, 15 s per design search; small arrays, so Python overhead) | most of those 15 s | medium | last-bit changes (Bessel / trig in a different library); expected to keep the goldens within REL 1e-5 with no setting moving, to be checked. Needs your OK |
| C | One ray mesh per design instead of a probe + re-trace for every setting (the mesh size now varies by a few lines between settings) | ~12 % of each trace, and a smoother objective | small | moves numbers slightly (the mesh no longer depends on the setting). Needs your OK |
| D | Coarse-to-fine sampling: search at ~1.5 rays/cell, re-score the chosen setting at 3 rays/cell | ~2x on 35 m offset-dual searches | small | settings may move by a search step (PR #8 showed fewer rays shift the optimum). Needs your OK |
| E | Cases of one evaluation in parallel processes (each case's search is independent) | up to ~3x for a single interactive evaluation (GUI) | medium | none; no gain for envelope runs and design searches, which already run in parallel |
| F | Faster PO kernel (`po_dual._radiate_nb`: reciprocals and sin/cos once per pair) | estimate 1.3–2x on PO checks (Tier C case ~1.3 h -> ~0.8 h) | small | ~1e-15 relative (PO is not in the goldens; PO benchmarks pinned to tolerances) |
| G | GUI design list: cache the scan on disk | 2 s -> < 0.1 s on the first load only | small | none |

Recommendation: A next (free, no numbers move). B and C are worth doing together if you are happy for the goldens
to be rewritten at the 1e-12 level; D only if the search speed of 35 m duals still matters after this.
