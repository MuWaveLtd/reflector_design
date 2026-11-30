# Textbook re-review: what the code uses, and what it has missed

**Sources:**
* Milligan, *Modern Antenna Design*, 2nd ed. (the primary source);
* Balanis, *Antenna Theory*, 3rd ed.;
* Lee et al., "Circularly Polarized X-Band Fan-Beam Antenna and Its Application to Offset Reflector Systems",
  *Sensors* 26, 1301 (2026), added to `literature/`.

Every relevant section heading of both books (Milligan chapters 1, 2, 4, 7, 8; Balanis chapters 2, 4, 12, 13, 15)
was checked against the references cited in `beamdesign/`, `validation/` and the README.

## Already implemented and checked

**Milligan:**
* Sec. 2-2 / Eq. 2-21 (near field);
* 4-23 (blockage);
* 7-2 with Tables 7-4/7-5 (TE11 conical horn);
* 8-1 to 8-4 (paraboloid, spillover/taper, phase-error loss, axial defocus);
* 8-7 with Tables 8-6/8-7 (surface errors);
* 8-9 (feed mismatch);
* 8-11 (offset reflector, CP squint Eq. 8-48);
* 8-13, 8-13.1, 8-13.2, 8-13.3 (dual reflectors, blockage, Table 8-4 diffraction, Kildal, tolerances);
* 8-14 (struts);
* 8-16 (ring focus, Table 8-10);
* 8-17 (offset Gregorian, Mizugutch Eqs. 8-85/8-86).

**Balanis:**
* Eq. 2-118 (Friis);
* 4.4 (field regions);
* Table 12.2 (TE11 aperture);
* Eq. 13-59 (conical horn directivity);
* Eqs. 15-55 to 15-68 (aperture efficiency, phase-error bound, Ruze).

The details are in `validation/BALANIS_BENCHMARK.md` and `validation/GREGORIAN_VALIDATION.md`.

## Missed, in order of impact on the three phases

### 1. Shaped reflectors (Milligan Sec. 8-20.3, 8-20.4, 8-21): the textbook method for both open problems

The code only uses conic-section reflectors and changes the spot by defocusing. Milligan gives the standard
synthesis methods.

**8-20.3, doubly curved reflector:**
* A beam that is a pencil beam in one plane and shaped in the other, from a single feed.
* Built from parabolic "ribs" (Eqs. 8-106/8-107).
* This is the textbook answer to the **long, thin rectenna** in Phases 2 and 3: narrow across the strip and spread
  along it. Today that is achieved only by a round spot that wastes most of the power beside the strip (Phase 2: 12%
  of horn power on the rectenna; Phase 3: under 2%).

**8-20.4, dual shaped reflectors (Galindo; Lee et al., Eq. 8-110):**
* Shapes both surfaces of an offset dual reflector to give any chosen aperture amplitude and phase.
* Uses the ray-tube power mapping already in the Gregorian tracer.
* An equivalent-ellipsoid fit keeps the Mizugutch cross-pol condition.
* This is the textbook route to a **flat-top spot** (Phase 1) without relying on defocus alone.

**8-21, optimisation synthesis:**
* Distorts conic reflectors with Zernike or B-spline functions (Eqs. 8-115 to 8-117) and minimises a pattern cost.
* The near-field rectenna metric already in the code could serve as that cost.

**The new paper** shows the cheapest version: an offset reflector (D = 50 cm, f/D 0.8) fed by a CP fan-beam
primary.
* The feed beam is 28° × 12–14.5°, and the reflector beam comes out 3.95° × 2.15°, about a 1.8:1 elongation.
* An elliptical feed pattern on a round dish elongates the spot along the strip while keeping it narrow across.
* That suits Phase 2 (5:1). It is far short of Phase 3's 25:1 on its own.

**Earlier bound for comparison** (`validation/elongated_aperture_bound.py`, separable aperture with independent focus
in x and y):
* Phase 2 (100–150 m): about 1.0 kW elongated vs 3.0 kW round.
* Phase 3: 60 × 30 m needs about 47 kW, and 120 × 30 m about 23 kW.

### 2. Multipath and propagation over soil (Milligan Sec. 1-17, 1-18, Eqs. 1-62 to 1-65, Table 1-3): matters for Phase 2

All runs assume free space. In Phase 2 (160 m, ground level) the ground reflection can be large.
* **Reflection coefficient:** at grazing angles of a few degrees, the reflection coefficients of both polarizations
  approach −1 (Sec. 1-18, Fig. 1-9).
* **Ripple:** Eq. 1-62 gives the peak-to-peak ripple from a reflected signal *MP* dB below the direct one.

| *MP* | −20 dB | −15 dB | −10 dB |
|---|---|---|---|
| Ripple, peak to peak | 1.7 dB | 3.1 dB | 5.7 dB |

* **Against the band:** 25–35 W/m² is only 1.46 dB wide, so even a reflection 20 dB down can push parts of the
  rectenna out of band.
* **Fringe spacing:** the fringes across the rectenna have period λd/(2h_T). For example, with h_T = h_R = 3 m and
  d = 160 m, the period is 1.4 m, a fifth of the 5 m rectenna.
* **Free-space region:** Milligan's breakpoint d = 4h_T h_R/λ (695 m for 3 m heights) puts 160 m firmly in the
  region of significant multipath ripple.

**Needed:**
* the antenna and rectenna heights and the ground type;
* then a two-ray (image) term in the near-field sum, using Eq. 1-64 for ρ_h and ρ_v;
* or a design measure: higher mounts, a ground screen or absorber at the specular point, or a slight up-tilt.

The Goldstone measurement also showed beam asymmetry that the report put down to ground reflection.

### 3. Rectenna polarization (Milligan Sec. 1-11.4 to 1-11.6, Eqs. 1-45/1-46; Balanis Sec. 2.12)

The model counts the co-polar CP power density, and the horn's cross-pol loss (0.29–0.30 dB) is in the gain budget.
How much of that the *rectenna* captures depends on its element polarization:
* a CP rectenna of the same hand captures all of it, less the axial-ratio mismatch of Eq. 1-46;
* a linearly polarized rectenna captures half (−3 dB).

**To confirm:** whether the 25–35 W/m² band is incident density (as modelled) or captured density. If it is captured
density with linear elements, every power figure doubles.

### 4. Multimode (Potter) horn (Milligan Sec. 7-9; Balanis Sec. 13.8): fits the smooth-wall restriction

* A step in a smooth circular guide adds a phased TM11 mode.
* That equalises the E- and H-plane patterns, lowers E-plane sidelobes and cross-pol, and brings the two phase
  centres together.
* Ours differ by about 14 mm (22.5 vs 8.6 mm on the Phase 1 horn), and cross-pol costs about 0.3 dB.
* It is narrowband, which is fine at a single 5.79 GHz, and cheaper than a corrugated horn.
* It is not in the horn model, which is TE11 only.

### 5. Unused benchmark: Balanis Fig. 15.28

* A design chart for *uncorrugated* (smooth-wall) horn feeds that maximise reflector aperture efficiency.
* It is graph-only; reading it means rendering the page.
* It would be an independent check of the horn sizes the search picks.

### 6. Independent analysis methods (Milligan Sec. 2-4 physical optics, 2-7 GTD; Balanis Sec. 15.4.1 B/E, 12.10)

Milligan notes (Sec. 8-20) that GO only designs a reflector: the actual pattern needs aperture diffraction, induced
currents (PO) or GTD.
* The code's aperture-integration step is one of those, but subreflector diffraction is taken from Table 8-4, an
  upper bound.
* A PO model of the subreflector (Sec. 2-4.2) would replace that bound. It matters most for Phase 1's 6 λ sub.
* It is cheaper than HFSS and could live in the code.

### 7. Dragonian dual reflector (Milligan Sec. 8-18): a dual-reflector option not yet modelled

* An offset Cassegrain with a hyperboloid curving towards the main dish (magnification M < 1) and a long main focal
  length.
* Dragone's generalised Mizugutch condition removes cross-pol.
* The feed sits beyond the main rim, clear of the beam.
* Our two candidate dual reflectors both have packaging problems:
  * the Gregorian's horn blocks the rays at 1.2–6 m;
  * the Cassegrain has central blockage.

  That makes the Dragonian worth a look for a single dual-reflector architecture across all three phases.

### 8. Front-to-back ratio (Milligan Sec. 8-10, Eqs. 8-33/8-34): safety at kW levels

* F/B = G + T + K − G_f estimates the radiation behind the dish.
* It is not computed, but is useful for exposure planning at 1.6 kW (Phase 2) and about 78 kW (Phase 3).
* A rolled or serrated rim, or an absorber-lined shroud, reduces it (Sec. 8-10).

### Lower priority, noted for completeness

* **Milligan 7-5 (Gaussian beam):** a quasi-optical cross-check for the short Phase 1 ranges. Already covered by the
  exact Rayleigh–Sommerfeld checks.
* **Milligan 8-5 (astigmatism):** covered by the exact trace of the moved Gregorian sub.
* **Milligan 8-6 (feed scanning):** lateral feed moves to steer the beam, with coma. Only relevant if fine pointing
  is done with the feed rather than the mount.
* **Milligan 4-24 (quadratic phase error), 4-25 (beam efficiency):** the code computes these quantities exactly; the
  τ ceiling is the beam-efficiency bound.
* **Balanis 15.4.1 D (front-fed reflector cross-pol):** the offset designs use the Mizugutch condition (Gregorian) or
  report the CP squint (offset single), and the horn's own cross-pol is in the budget.

## Outside both textbooks

The textbooks do not cover these, but they will matter for a real build:
* CW power handling of the feed waveguide and horn at 1.6–78 kW;
* RF exposure limits around the transmitter and beside the rectenna;
* atmospheric and rain loss for Phase 3 (set to 0 dB in the runs).
