# CP squint of the offset single reflector: sign check and fix

## Summary

The design model was right. The PO cross-checks were wrong. `beamdesign/pypo_link.py` (PyPO and the package PO) and `validation/physics_audit.py` fed the single offset paraboloid with an **LHCP** horn. The build sheet specifies an **RHCP** horn: one reflection reverses the sense, so the dish radiates LHCP. An LHCP horn therefore gives RHCP out. That beam squints the opposite way (Milligan p. 404: "opposite senses of circular polarization squint in opposite directions"). So the cross-checks put the spot at -y, the mirror image of the design's +y aim.

## Mechanism

The feed axis is tilted by psi0 from the aperture normal. Seen from the feed frame, the reflected (pure CP) aperture field's polarisation vector rotates by an angle tau(y) that grows linearly across the aperture, perpendicular to the offset plane. For CP, rotating the polarisation by tau is the same as a phase shift of -/+ tau, with the sign set by the hand: LHCP (x + j y) rotated by tau equals exp(-j tau) (x + j y). A linear phase in y tilts the beam in y. The slope sin(psi0)/(2f) gives Milligan Eq. 8-48:

    psi_s = asin(lambda sin psi0 / (4 pi f))

Milligan (p. 403, Fig. 8-10) gives the magnitude only, calls it approximate, and shows the LHC and RHC peaks on opposite sides. The sign has to come from a vector calculation. The GO trace also shows a small (x - H)·y phase term, a squint that varies along the offset plane. This term makes the beam slightly asymmetric: in the far field the half-power centroid is 0.21 deg, against a peak of 0.33 deg.

## Evidence

Design: `designs/v4_phase1_1m_5-25m_200W/offset` (0.8 m dish, f = 549 mm, psi0 = 52.6 deg, 5.79 GHz). Conventions: IEEE, exp(j w t), LHCP = (x + j y)/sqrt 2 along +z. Feed frame: z' = geo.u, from the focus to the dish.

| check | RHCP horn -> LHCP out | LHCP horn -> RHCP out | Eq. 8-48 |
|---|---|---|---|
| GO vector reflection trace (aperture phase fit) | +0.335 deg | -0.335 deg | 0.342 deg |
| package PO, far field (3 km), point feed at focus | +0.326 deg peak | -0.326 deg | |
| package PO, far field, horn mouth currents | +0.271 deg peak | -0.271 deg | |
| package PO near field, design slides: -3 dB core vs aim, at 5 / 15 / 25 m | +7 / +6 / -5 mm | about -2 x aim | aim +30 / +89 / +149 mm |

Is the magnitude of the aim worth changing? Package PO coverage (RHCP horn) on the 1 m rectenna, with the aim set to s · R tan(psi_s):

| R (m) | s = 1 | 0.8 | 0.6 | 0.3 | 0 | -1 (old PyPO case) |
|---|---|---|---|---|---|---|
| 12.5 | 72.2 | 72.5 | 71.8 | 71.0 | 70.0 | 63.2 |
| 20 | 93.2 | 92.8 | 92.8 | 90.8 | 87.8 | 77.2 |
| 25 | 87.2 | 87.2 | 87.2 | 84.0 | 81.0 | 67.8 |

Coverage barely changes between s = 0.6 and s = 1 (within 0.5 points), because the spot is about 2 m wide at these ranges. The horn near-field reduction (0.27 vs 0.34 deg) costs nothing measurable. **Eq. 8-48 stays as the aim**: there is no case for a PO-derived aim.

## Fix

- `beamdesign/pypo_link.py`: new `POL_SINGLE = "rhcp"` for the single offset, used in `pypo_single` (via `add_feed(..., pol)`) and in the package PO comparison of `run`. The duals keep `POL = "lhcp"`: two reflections keep the sense.
- `validation/physics_audit.py`: the single offset uses an RHCP horn. Its side search already gave the right coverage, but for the mirrored hand.
- Text only: `beamdesign/geometries/offset.py` (module docstring and build-sheet `aim_correction`: the sign is now verified, no longer "confirm in HFSS") and `beamdesign/gui/static/equations.js` (squint card).
- No physics change. `offset_fanbeam.py` uses the same RHCP-feed / +y convention and is unchanged. The Mizuguchi duals do not squint (they keep zero squint in their own tests and benchmarks).
- `validation/pypo_phase1.py` and `validation/phase1_single_po.py` still pass "lhcp" and search the side. Their coverage is right, but they report the RHCP mirror image.

## Before and after (PyPO, `designs/squint_fix_check/offset/pypo/results.json`)

| R (m) | design map | PyPO before | PyPO after | PyPO core y vs rectenna centre, before / after (mm) |
|---|---|---|---|---|
| 5 | 67.1 | 62.6 | 63.7 | -68 / +9 |
| 10 | 100.0 | 96.8 | 99.4 | -124 / +4 |
| 12.5 | 85.0 | 65.3 | 73.3 | -166 / +20 |
| 15 | 86.2 | 65.4 | 75.4 | -189 / +10 |
| 17.5 | 91.7 | 72.2 | 86.6 | -212 / +5 |
| 20 | 92.5 | 75.0 | 90.7 | -234 / -4 |
| 22.5 | 97.8 | 76.2 | 94.7 | -257 / -11 |
| 25 | 97.1 | 68.2 | 87.2 | -274 / -24 |

PyPO and the package PO agree to 0.2-1.7 % rms. A gap of 10-12 points to the design map remains at 12.5-15 m and at 25 m. It is not an aiming error: coverage is flat in the aim. It comes from the spot shape (the horn near field and the slid feed against the Fresnel aperture model), and it is a separate issue. PyPO also puts the core 20-50 mm towards -x in the offset plane at 5-10 m and 25 m.

## Regression test

`tests/test_squint.py` takes about 9 s and checks two things:

- In the far field (point feed at the focus), the LHCP-out peak is on +y and within 10 % of Eq. 8-48, and the LHCP horn's peak mirrors it.
- At 5, 15 and 25 m with the design's slides (mouth currents), the -3 dB core of the LHCP spot is within 30 mm of the design's aim, and on the +y side of y = 0.
