# PyPO assessment: what it is, and where this model matches it

17 Oct 2026. PyPO 1.2.1 (github.com/PyPO-dev/PyPO, commit 2a05f84; Moerman et al., JOSS 2023), built natively on
Windows with MinGW GCC 16.2; its own test suite passes (248 tests, GPU tests skipped: no CUDA on this machine).
Scripts: `validation/pypo_crosscheck.py`, `pypo_phase1.py`, `pypo_rectenna_map.py`, `pypo_setup_plot.py`.

**Bottom line.**
* **Where the two codes take the same input, they agree.** This covers the same horn mouth field, geometry, sub move and horn slide.
  * The 35 m offset Cassegrain at ¼ scale agrees to **0.07 % rms**.
  * The Phase 1 full-size designs agree to **0.1–3 % rms**, and to within **4 points** of rectenna coverage.
* **Where this model disagrees with PyPO, PyPO is pointing at our approximations, not at a PyPO fault.** The two cases are GO through small subs, and a horn treated as a point source in its own near field.
* **PyPO cannot check:**
  * the horn model, which is a shared input;
  * blockage, struts, surface error and ground reflection;
  * Phase 3 at full size on this machine, which would take about 12 h per altitude.

## 1. What PyPO is

| | PyPO |
|---|---|
| Method | Vector physical optics. A Huygens source on a plane produces currents. Each reflector gets PO currents (perfect conductor, J = 2n×H), and the field is radiated by the exact integral at any distance, near or far. |
| Surfaces | Quadrics only: paraboloid, hyperboloid, ellipsoid, plane. Grids are xy or uv with an elliptical outline, offset centre and rotation. |
| Sources | Gaussian beams, point and uniform sources, or a user field on a plane. Here, our horn mouth field. |
| Chaining | Sequential, element to element (feed → sub → main → plane). There are no multiple bounces back. |
| Shadowing | None, except that source points whose normal faces away from the target are skipped. |
| Not modelled | Edge (fringe or PTD) currents, blockage of one element by another, struts, surface errors and shaped surfaces, lossy surfaces, ground, horn interiors. |
| Extras | Ray tracer, hybrid ray-PO, Gaussian fitting, spillover, taper, cross-pol and HPBW utilities, GUI, CUDA kernels. |
| Speed here | About 6×10⁷ source-target pairs per second on 12 CPU threads, roughly 10× slower than our Numba kernel. |

**How independent it is of our code.**

| Part | Independent? |
|---|---|
| Feed currents built from the mouth field | Yes (PyPO's `calcCurrents`) |
| Sub and main surfaces, normals and area elements | Yes (PyPO's grids) |
| Sub and main currents, all radiation integrals | Yes (PyPO's C++) |
| Horn mouth field (TE11 + TM11, flare phase, LHCP) | **No.** `po_dual.horn_mouth_field` is passed to both codes. |
| Sub outline (main-rim cone from the moved focus) | **Partly.** Our rim points, fitted by PyPO's elliptical grid (fit residual 0.0 λ). |
| Sub move and horn slide, rectenna cells, loss budget, power | **No.** These are the design's own settings. |

So PyPO checks the electromagnetic solver, the reflector geometry and currents, and the propagation. It does not check the horn model or the design inputs.

## 2. PyPO conventions and faults found

| Item | What happens | Effect here |
|---|---|---|
| H in units of E (ηH) | PyPO's EH output has Re(E×H*)/2 = η·S. A feed built from SI H radiates half the field. | Caught as an exact 0.501 field ratio. The mouth H is passed as ẑ×E, and PyPO's Poynting vector is divided by η. |
| Back-facing sources skipped | Sources with n·R̂ < 0 contribute nothing. | Normals must face the target: `flip=True` on the hyperboloid and on the ellipsoid. |
| Ellipsoid is one half only | PyPO generates z = +c·√(…) over its local xy plane. | The Phase 1 sub (e = 0.32) straddles the equator, so the frame is set explicitly (focal axis along local x, local z towards the sub). A guard checks the rim lies on the generated sheet. |
| **Bug: ellipsoid xy-grid area element** | `Ellipse_xy` uses \|∇F\| dx dy, not the surface Jacobian \|∇F\| / \|∂F/∂z\| dx dy. | Not used: the uv grid computes the area element from the cross product, which is correct. Worth reporting upstream. |
| Units | mm throughout. | Converted at the interface. |
| uv grid seam | Cell-centred in v, so plots show a one-cell wedge at 360°. | Plotting only. |
| Default sampling | λ/5 on the sub and λ/3 on the main is not fully converged at short range. Refining to λ/10 and λ/8 moves PyPO's 5 m density by 1.2 %; ours (λ/5, λ/4) moves by 0.3 %. | Within the agreement figures below. |

## 3. Where the model matches PyPO

All comparisons put identical inputs on identical points. Values are density per feed watt on the observation plane.

| Case | Size | PyPO vs our PO | Coverage difference | Other |
|---|---|---|---|---|
| 35 m offset Cassegrain, 75 kft (move −81/+31 mm) | ¼ scale, 25 λ sub | **0.07 % rms**, mean 0.9996, peak 0.9999 | — | Cross-pol −51.3 vs −51.2 dB; source power within 0.06 % |
| Same, 55 kft (move −325/+112 mm) | ¼ scale | **0.07 % rms**, mean 0.9994 | — | Cross-pol −42.9 vs −43.1 dB |
| Same, 75 kft | 1/10 scale, 10 λ sub | 0.51 % rms | — | Regression test |
| Phase 1 offset Gregorian, conical horn, design settings | Full size, 0.8 m, 6 λ sub | 0.5–3.0 % rms | ≤ 1.7 points | Both PO codes: 28.6 / 28.5 % mean (design: 91.4 %) |
| Phase 1 offset Gregorian, dual-mode horn, design settings | Full size | 0.6–2.4 % rms | ≤ 2.4 points | 23.3 / 23.6 % (design: 95.1 %) |
| Same, PO-optimised sub moves | Full size | 0.7–2.6 % rms | ≤ 2.0 points | 75.2 / 74.1 % (optimiser: 75.3 %) |
| 0.7 m Gregorian, 200 W, 20 m, PO-optimised | Full size | 0.77 % rms | 1.0 point | 92.0 / 91.0 % |
| Phase 1 offset single, dual-mode horn, horn mouth currents | Full size, slides to 174 mm | 0.2–1.0 % rms | ≤ 3.0 points | 79.1 / 80.4 % |
| Phase 1 offset single, conical horn, horn mouth currents | Full size | 0.1–1.7 % rms | ≤ 3.8 points | 84.2 / 84.9 % |

**Grid convergence.** Phase 1 conical Gregorian, both codes refined to λ/10 on the sub and λ/8 on the main:

| Range | Both codes at defaults | Both codes refined |
|---|---|---|
| 5 m | 2.35 % | 1.15 % |
| 25 m | 0.49 % | 0.16 % |

* **Open item: the 1.1 % left at 5 m is not explained.** It does not come from the rim fit (0.0 λ) or from grid density, and it falls with range. Candidates are edge-cell weighting on the two codes' grids, and PyPO's back-face skip on a strongly defocused 6 λ sub.
* **Effect:** a few points of coverage at most.

## 4. Where the model does NOT match PyPO, and why

| Our model | Against PyPO | Cause | Status |
|---|---|---|---|
| GO aperture field + Fresnel through a **moved small sub** (the design tool, Phase 1 Gregorian) | 91–95 % claimed vs 23–29 % (PyPO), 4–17 % in band at 5–20 m, peaks to 290 W/m² | GO overstates what a sub move does for subs under about 30 λ. A 6 λ sub cannot spread the spot. | Already found in `docs/archive/PHYSICS_AUDIT.md`; PyPO confirms it independently. Use PO-chosen moves. |
| PO with the horn as a **far-field point source** (single reflector, `single_near_field(source="far")`) | 1–15 % rms; coverage too high by up to 19.5 points (dual-mode horn) and 8.8 points (conical) at 10–15 m | The 0.8 m dish is in the horn's near field, made worse by slides up to 174 mm. | Fixed: `source="aperture"` agrees with PyPO to 0.2–1 %. At the design's horn powers coverage drops to 80.4 % and 84.9 % mean. Re-choosing power with the near-field feed recovers some of it (99 % at 10 m in a spot check). |
| **Scale model** (¼ size, full-size sub moves) read as full-size density | 55 kft: 30 W/m², off-centre, vs 39 W/m² centred at full size | The wavelength and sub moves don't scale, so the move is relatively 4× larger on the scaled dish. Not a code difference: PyPO and our PO agree on the scale model. | Use scale models only to compare codes. Full-size densities come from the full-size design map, which our full-scale PO confirms to 1–2 %. |

## 5. What PyPO has not checked

| Item | Why not | What would check it |
|---|---|---|
| The horn mouth field itself | Shared input | Full-wave (HFSS/CST) horn, or measured horn patterns |
| Axisymmetric Cassegrain, ring focus | No sub blockage of the main beam in PyPO | Add the blockage by hand, or use GRASP |
| Phase 3 at full size | About 12 h per altitude on CPU; no CUDA | GPU build, or rely on our full-scale PO (1–2 % vs the design) |
| Phase 2 (5 m dish, 160 m, ground) | Not run; ground reflection is outside PyPO | Phase 2 PyPO run in free space only |
| Edge diffraction (PTD), struts, surface error | Neither code models them | GRASP (PO + PTD), measurement |
| Rectenna side: cell response, incidence, polarisation | Out of scope for both | Rectenna measurement |

## 6. What this means for using the model

| Use | Status |
|---|---|
| Our PO solver (`po_dual.near_field`, `single_near_field(source="aperture")`) | Confirmed by a second, independently written code to ≤ 3 % at Phase 1 size and 0.07 % at Phase 3-like size. Fit for decisions within the horn-model caveat. |
| The design tool's GO + Fresnel maps | Valid at Phase 3 fixed focus and small sub moves (full-scale PO 1–2 %). **Not valid** for small subs under about 30 λ that are moved to shape the spot (Phase 1 and 2 duals). |
| Single-reflector designs chosen with the far-field feed | Optimistic; re-choose slide and power with the near-field feed. |

## 7. In the GUI (18 Oct 2026)

`beamdesign/pypo_link.py` holds the PyPO model builders that the validation scripts and the GUI now share. The GUI's
**PyPO check** tab shows PyPO's surface grids in 3-D and runs every operating case through PyPO and through our PO on
the design's own rectenna map points (`beamdesign/README.md`).

**Correction (18 Oct 2026): the "wrong-sign squint" first reported here was an error in the cross-check, not the design.**
* **The design is right.** It specifies an RHCP horn on the offset single dish; one reflection gives LHCP out, which
  squints towards +y, where the design aims (Eq. 8-48 magnitude).
* **The error:** the PyPO and package-PO checks fed the single dish with an LHCP horn. That radiates RHCP (99.9 %),
  which squints the other way (-92 mm at 25 m), so the spot appeared 68–274 mm from the aim.
* **Fixed:** `pypo_link.POL_SINGLE = "rhcp"`, used for the single dish in PyPO, in the package PO of `run` and in
  `validation/pypo_phase1.py`. The duals keep an LHCP horn (two reflections).
* **With the right horn:** the spot core is within about 20 mm of the aim, and PyPO coverage of the Phase 1 conical
  single is 73–95 % at 12.5–25 m, up from 65–76 %. Evidence: `report/SQUINT_FIX.md`, `tests/test_squint.py`.
* **Unchanged:** the single-reflector numbers in section 3 and `validation/pypo_phase1.py`'s earlier results, because
  that script put the rectenna on the side where the spot actually was.
