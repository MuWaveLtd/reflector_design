# Tracking: architecture, error budget and requirements (Phase 3, 35 m offset Cassegrain)

18 Oct 2026. Model `beamdesign/tracking.py` (tests `tests/test_tracking.py`). Study `validation/tracking_study.py`, which
writes `validation/tracking_study.json`, `validation/tracking_study.log` and `report/figures/tracking/*.png`.
The design is `designs/compare35_newphysics/offset_cassegrain` at its re-tuned sub settings.

**Allocation.** Pointing error ≤ **0.0025° per axis, 1σ** (TOLERANCES.md sec. 5, combined budget). That is 0.68 m at
15.6 km and 0.95 m at 21.7 km. In this document x is along the wing span (the offset plane, the tight axis) and y is
along the chord.

## Recommendation

**A hybrid tracker that closes the loop on the rectenna itself.**

| Layer | What | Why |
|---|---|---|
| Coarse | **X-Y (or az-el) mount**, type-2 servo: position loop 0.5 Hz, rate loop 2 Hz. Program track with rate feed-forward from aircraft telemetry (RTK/PPP GNSS + INS + lever arm, predicted over the link latency). | Holds the beam within the sub's fine-steer range: about 0.004–0.012° 1σ at 5–15 m/s. |
| Fine actuator | **Sub-reflector tip-tilt about its own centre** (the hexapod of TOLERANCES.md sec. 3), ±0.2° stroke, ≥ 5 Hz small-signal bandwidth. | Steers the spot by up to ±0.045° (12–16 m) with ≤ 0.5–1 point of coverage lost after re-centring. The feed does not move. |
| Fine sensor, x | **Rectenna panel powers** (12 panels, sampled at 100 Hz, 0.2 % noise) sent down the aircraft data link. Latency ≤ 30 ms. | Measures where the beam actually lands, so it includes every dish, sub and wind deflection. Noise is 1.1–1.3 cm per sample. |
| Fine sensor, y | **Two small power detectors fore and aft of the wing** (±5 m in chord), on the same link. A slow conscan (sub nutation) calibrates their gain ratio. | The chord-wise gradient of the 27 m-wide spot is zero on a 0.95 m chord. Five metres off the wing it is not. |
| Backup / acquisition | Pilot beacon (≈ −10 dBW EIRP, X-band) received by a 1.2 m monopulse tracker on the dish. | Acquisition, and coasting if the downlink drops. On its own it misses the allocation (boresight drift, unseen dish deformation). |

**Result.** At winds of 10 m/s or less this holds **0.0006–0.0009° per axis**, 3–4× inside the allocation. At 15 m/s
it holds **0.0022°**, which only just meets it. Open loop (0.004–0.012°) and a separate beacon tracker
(0.003–0.009°) do not meet it.

**Set an operational wind limit of about 12 m/s** for full performance with the assumed structure, or design the
mount and structure to the stiffer numbers in section 7.

## 1. What has to be tracked

The aircraft orbits a circle of radius 2 km centred on the site (`orbit`). Elevations are 82.6–84.7°.

| Altitude | Range | LOS rate at 15 / 60 m/s | Az-el: az rate (= v/r) | X-Y: max axis rate / accel. at 60 m/s | Bank angle at 15 / 60 m/s |
|---|---|---|---|---|---|
| 55 kft | 15.6 km | 0.055 / 0.22°/s | 0.43 / 1.72°/s | 0.22°/s, 0.0067°/s² | 0.7 / 10.4° |
| 65 kft | 18.6 km | 0.046 / 0.18°/s | 0.43 / 1.72°/s | 0.19°/s, 0.0056°/s² | 0.7 / 10.4° |
| 75 kft | 21.7 km | 0.040 / 0.16°/s | 0.43 / 1.72°/s | 0.16°/s, 0.0048°/s² | 0.7 / 10.4° |

* **The az-el keyhole sits exactly where this link works.** Near the zenith the azimuth axis must turn at v/r, which
  is 8–11× the line-of-sight rate. On a site-centred circle that rate is constant, so a type-2 loop with feed-forward
  still tracks it (0.0003–0.0004° in the simulation below). However, azimuth then **rotates continuously, once per
  orbit (3.5–14 min)**. That needs slip rings and a rotary joint for the RF feed, or a cable wrap with unwind gaps.
* **An X-Y mount** (lower axis horizontal, keyhole at the horizon) needs only the line-of-sight rate (≤ 0.22°/s) and
  oscillates instead of winding up. That fits a fixed feed and waveguide better. X-Y mounts are the usual answer for overhead satellite
  passes. This is the preferred mount; az-el is acceptable if a rotary joint at the RF power level
  is acceptable.
* **Accelerations are tiny** (< 0.01°/s²). A type-2 loop's steady error to a constant acceleration α is α/ωn²
  (checked by test). At ωn = 2π × 0.5 Hz that is < 1 × 10⁻⁶°. Aircraft dynamics are not the driver; wind is.

**Mount servo on the orbit (time domain, `simulate`).** Rate limit 3°/s, acceleration limit 1°/s², ωn 0.3 Hz, rate
loop 2 Hz. The aircraft path deviates by 5 m rms with a 10 s correlation time (second-order Gauss-Markov). Telemetry
error is 0.1 m rms.

| Mount, speed | With rate feed-forward | Without |
|---|---|---|
| Az-el, 60 m/s, 55 kft | 0.0004° rms | 0.0005° |
| X-Y, 60 m/s, 55 kft | 0.0003° | 0.0015° |
| X-Y, 15 m/s, 75 kft | 0.0002° | 0.0003° |

Feed-forward removes most of the lag. What remains is the telemetry error.

## 2. Architectures considered

| Option | How it senses the error | Verdict |
|---|---|---|
| **Open loop** (program track) | Aircraft RTK/PPP + INS + lever arm, predicted trajectory, mount pointing model | **Fails: 0.0038° (5 m/s) to 0.012° (15 m/s).** Telemetry is good (0.1 m = 0.0003–0.0004°). The ground antenna is the problem: pointing-model residual (0.003°), thermal drift (0.002°), wind deflection. A good mature telescope reaches about this level: GBT blind pointing is about 5″ = 0.0014° in low wind [Ries 2011]. A container-deployed mount will not do better. |
| **Monopulse via the main feed** | TE21 tracking coupler in the fixed horn | **Rejected.** The beacon would have to sit inside the narrow dual-mode horn band, next to an 80 kW magnetron and its broadband noise. That needs > 150 dB of Tx/Rx isolation. |
| **Monopulse on a separate tracking antenna** | 1.2 m X-band monopulse on the dish, beacon on the aircraft | **Fails alone (0.003–0.009°).** Thermal noise is negligible (−10 dBW EIRP gives 91 dB-Hz and 0.00005°). The error is boresight: the tracker cannot see dish and sub-support deflection under wind, or thermal drift between it and the 5.8 GHz beam. Even with its boresight calibrated it gives 0.0026° at 10 m/s. **Kept for acquisition and backup.** |
| **Conscan by nutating the sub** | Rectenna total power modulated by a ±0.5 m beam nutation at 10 Hz | **Works only up to ~10 m/s in y (0.0018°)**, and it costs 0.0013° of dither. The 0.95 m chord sits in a flat-topped 27 m spot, so the modulation is only 0.19–0.37 % per metre. Kept as the **slow calibrator** of the fore/aft detectors. DSN conscan reaches about 5 mdeg [TDA 42-124]. DSS-13 demonstrated conscan by tilting a beam-waveguide mirror [TDA 42-117], which is the same idea as tilting the sub. |
| **Retro-directive / phase conjugation** | Pilot tone, conjugated per element | **Not applicable.** It needs element-level phase, i.e. an active array. A single-feed reflector has none. This was the SPS choice because a 1 km array cannot be pointed mechanically [JPL 1978; NASA CR SPS reports]. |
| **Rectenna panel imbalance (x) + fore/aft detectors (y)** | The delivered power distribution itself | **Recommended.** It sees everything. It has no boresight bias except the panel-gain calibration (0.0002°, x; 0.0005–0.0007°, y). |

**Precedents.**
* SHARP (CRC, 1987) beamed 10 kW at 2.45 GHz from a 4.5 m dish to a circling model aircraft at 150 m.
* MILAX (Kyoto, 1992) used an electronically steered phased array to follow a model aircraft.

Neither needed anything like 0.0025°. This link's beam is 0.1° wide at 16–22 km, so it is closer to DSN Ka-band
pointing (1 mdeg rms [Gawronski 2005]) than to past power-beaming demonstrations.

## 3. The model (`beamdesign/tracking.py`)

* **Servo.** PI position loop on a first-order rate loop, giving open loop L = (Kp s + Ki)/s² · ωr/(s + ωr) · e^(−sτ).
  Kp = 2ζωn and Ki = ωn². The loop is type 2: zero error to a ramp, and α/ωn² to a constant acceleration.
* **Wind torque → axis.** θ/T = s / (J(s³ + ωr s² + ωr Kp s + ωr Ki)). The rate loop resists torque (stiffness J ωr),
  and the integrator removes the mean.
* **Wind torque → beam not seen by the encoders.** One structural mode: 1/(K (1 − r² + 2jζ r)).
* **Fine loop.** The same type-2 form with a pure latency and a 5 Hz actuator. Mount errors pass through its
  sensitivity S. Sensor noise passes through T. Static biases are removed if the sensor sees them (S(0) = 0); a sensor
  bias stays (T(0) = 1).
* **Gusts.** Linearised drag torque S_T = (2 T̄/U)² · S_u · χ². S_u is the von Kármán spectrum (L = 100 m,
  I_u = 0.15). χ² is the Davenport-form aerodynamic admittance for D = 35 m. T̄ is the TOLERANCES.md sec. 7 moment
  (0.54 MN·m at 10 m/s).
* **Monopulse noise.** σ = θ3 / (k_m √(2 C/(N0 B_n))), with k_m = 1.6 (Barton; Skolnik, Radar Handbook ch. 9).
* **Rectenna sensor.** Cramér-Rao bound on x from ln(panel powers), with the common level as an unknown. y comes from
  the log-ratio of two detectors at ±L, or from a dither. Both use the design's GO + Fresnel model.

**Independent checks.**
* The time-domain gust response of a random-phase torque realisation agrees with the PSD integral to 0.2–0.6 %
  (0.00046 / 0.0034 / 0.0104° at 5 / 10 / 15 m/s).
* |S| from the frequency domain matches the simulated sinusoidal error to 2 %.
* The phase margin with delay equals the delay-free margin minus ωc·τ.
* The wind moment reproduces TOLERANCES.md.

## 4. Assumptions (all in `tracking_study.py`, change them there)

| Item | Value | Basis |
|---|---|---|
| Axis inertia J | 8 × 10⁶ kg·m² | About 80 t moving mass at about 10 m radius of gyration. **Assumed.** |
| Locked-rotor frequency / rate-loop bandwidth | ≥ 2 Hz / 2 Hz | Gawronski: raise the bandwidth until it reaches the antenna's fundamental frequency. **Needs the structure model.** |
| Beam compliance under wind moment | 0.01° per 0.54 MN·m (3.1 × 10⁹ N·m/rad), mode at 2 Hz | **Assumed.** Section 7 sweeps it. |
| Gust intensity, length | 0.15, 100 m | Open terrain at dish height. |
| Pointing-model residual / thermal drift (open loop) | 0.003° / 0.002° | GBT: 5″ blind in low wind, 4–10″/h thermal drift [Ries 2011]. |
| Aircraft path deviation | 5 m rms, 10 s | **Assumed** (autopilot in the stratosphere). |
| Telemetry | 0.1 m rms, 30 s | RTK/PPP + INS (TOLERANCES.md sec. 8). |
| Panel power telemetry | 100 Hz, 0.2 % per sample, 1 % panel-gain mismatch, 30 ms latency | DC bus V·I per panel. **To confirm with the rectenna.** |
| Sub tip-tilt bandwidth | 5 Hz | **Assumed** for a ~300 kg, 5 m CFRP sub with small strokes. |
| Beacon tracker | 8 GHz, 1.2 m, 300 K, 3 dB loss, −10 dBW EIRP, 0.003° boresight (0.0005° once calibrated) | |

## 5. Sub-reflector fine steering (GO, `fine_steer`)

The sub (at its re-tuned setting) is tilted about three pivots. For each tilt the rectenna is re-centred on the moved
spot. A loss of coverage after re-centring means the motion **defocused** the beam, not just steered it.

| Pivot | Steer per 0.01° of sub tilt, x / y | Loss after re-centring up to 0.045° beam (12–16 m) |
|---|---|---|
| **Sub centre** | 0.22–0.24 / 0.16–0.17 (beam deg per sub deg) | x: ≤ 0.9 points (≤ 0.5 at 60–75 kft); y: ≤ 0.3 points |
| Main focus F | 0.11–0.14 / 0.13–0.14 | x: ≤ 0 (no loss); y: ≤ 0.3 points |
| Feed focus F′ | 0.15–0.16 / 0.24 | x: **collapses at 55–65 kft beyond 0.1–0.2° of tilt** (17–32 points); y: fine |

* **Tilt about the sub centre steers without defocusing** over ±0.045° of beam (±0.2° of sub tilt). That is 18× the
  allocation and about 3× the open-loop mount residual at 15 m/s. Beyond about 0.055° x-steer the loss passes 1 point.
* **Tilt about x steers y with almost no x coupling** (< 0.2 m). The x-z plane is the offset plane of symmetry.
* **Mechanism.** A small sub tilt moves the virtual focus off the main dish's focus by Δ ≈ (distance from pivot) ×
  tilt. A lateral focal shift tilts the aperture phase linearly, which steers the beam by the beam-deviation factor
  times Δ/f, plus a small coma term (Milligan ch. 8; Ruze 1965). The coma loss grows as (scan / beamwidth)². Here the
  scan is ≤ 0.4 of the 0.1° beamwidth and the parent f/D ≈ 1, so the loss is negligible.
  * **Pivoting about F** keeps the virtual focus fixed, giving the least aberration but less steer per degree.
  * **Pivoting about F′** swings the virtual focus 9.8 m × tilt in the offset plane, which is a large lateral defocus
    of the main dish. Where the illumination goes then has not been checked.
* **The sub centre is the practical pivot.** It is the hexapod's natural rotation centre, and it gives the most steer
  per degree.
* **Required stroke and rate.** Stroke ±0.2°. Correcting 0.006° of beam error at 0.3 Hz needs about 0.03° of sub tilt
  at 0.06°/s. Nutating ±0.5 m (about ±0.01° of tilt) at 10 Hz needs about 330 N·m on an I of about 500 kg·m² (assumed). Neither is
  demanding.
* **Re-aiming gain.** The aimed beam is not at the best rectenna position: re-centring by −0.5 to −1.5 m in x adds 0.1–1.4
  points at every altitude. The x loop should servo to the GO-predicted best offset, not to panel balance.

## 6. Sensors

**Rectenna panel powers (x).** Per-panel d ln P/dx runs from +0.055 to −0.085 per m (port to starboard).
* **Noise:** σx = 1.1–1.3 cm per 100 Hz sample, which is 0.00004° and negligible.
* **Calibration bias:** a 1 % panel-gain mismatch gives 6 cm (0.0002°).

**Fore/aft detectors (y).** Small rectifying patches on the fuselage or a boom, ±L in chord.

| L | Slope d ln(S₊/S₋)/dy | σy per sample | Bias from 1 % gain mismatch |
|---|---|---|---|
| 2 m | 0.015–0.030 per m | 0.09–0.19 m | 0.33–0.67 m |
| **5 m** | 0.037–0.076 per m | **0.04–0.08 m** | **0.13–0.27 m (0.0005–0.0007°)** |
| 8 m | 0.060–0.123 per m | 0.02–0.05 m | 0.08–0.17 m |

* The bias can be removed in flight by a slow sub-nutation conscan, which has no fixed bias.
* For comparison, a conscan on the wing alone at ±0.5 m dither gives only 0.19–0.37 % per metre (0.38–0.75 m per
  sample). Its dither costs ≤ 0.03 points of coverage at ±0.5 m (0.25 at ±1 m).

**Beacon (backup).** 1.2 m at 8 GHz has θ3 = 2.2°.

| EIRP | C/N0 at 21.7 km | σ (B_n 3 Hz) |
|---|---|---|
| −40 dBW | 61 dB-Hz | 0.0014° |
| −30 dBW | 71 dB-Hz | 0.00045° |
| **−10 dBW** | **91 dB-Hz** | **0.00005°** |

So **100 mW EIRP is ample**. Thermal noise never limits; boresight does.

## 7. Error budgets per axis (1σ, deg; 55 kft, 15.6 km; 75 kft within ±0.0003°)

| Wind | Open loop | Beacon, separate tracker | Beacon, calibrated | **x: panel imbalance** | **y: fore/aft ±5 m** | y: conscan only |
|---|---|---|---|---|---|---|
| 5 m/s | 0.0038 | 0.0032 | 0.0008 | **0.0002** | **0.0005** | 0.0015 |
| 10 m/s | 0.0057 | 0.0050 | 0.0026 | **0.0006** | **0.0007** | 0.0019 |
| 15 m/s | 0.0115 | 0.0094 | 0.0059 | **0.0022** | **0.0022** | 0.0044 |

**Recommended architecture at 10 m/s, 55 kft:**

| Contribution | x | y |
|---|---|---|
| Gust, servo (residual after the fine loop) | 0.00052 | 0.00052 |
| Gust, structure (residual) | 0.00013 | 0.00013 |
| Aircraft motion / telemetry (residual) | 0.00004 | 0.00004 |
| Sensor noise | 0.00001 | 0.00003 |
| Sensor bias (1 % gain mismatch) | 0.00022 | 0.00049 |
| Static terms (pointing model, thermal, mean wind, refraction) | removed by the RF loop | removed |
| **Total** | **0.0006** | **0.0007** |

**What sets the limits.**
* **The fine loop's bandwidth against gusts.** With 30 ms latency and a 5 Hz actuator, the loop keeps a 45° phase
  margin up to ωn ≈ 0.6 Hz.
* **Gust residual ≤ 0.001°** (0.4 of the allocation) needs a fine loop of ωn ≥ 0.05 Hz at 5 m/s and ≥ 0.3 Hz at
  10 m/s. **At 15 m/s no stable loop reaches it** at 30 ms latency.
* **Ways to go past about 12 m/s:**
  * cut the latency (10 ms allows 0.9 Hz; 5 ms allows 1.0 Hz with a 5 Hz actuator, 1.8 Hz with a 10 Hz one);
  * a stiffer mount (ωn 0.7 Hz with a 3 Hz rate loop cuts the 15 m/s servo gust term from 0.0064° to 0.0023°);
  * a wind fence or radome.
* **The open loop's structure term needs stiffness.** Holding the gust deflection to ≤ 0.0005° at 10 m/s with no RF
  loop needs a beam compliance ≤ 0.002° per 0.54 MN·m (≥ 1.5 × 10¹⁰ N·m/rad). That matches TOLERANCES.md sec. 7's
  10¹⁰. The fine loop removes this requirement.

## 8. Requirements flowed down

| Subsystem | Requirement | Source |
|---|---|---|
| Mount | X-Y preferred (or az-el with continuous-rotation RF joint). Axis rate ≥ 0.3°/s (X-Y) or ≥ 2°/s az (az-el). Accel ≥ 0.1°/s². | Sec. 1 |
| Mount servo | Type 2, position ωn ≥ 0.5 Hz, rate loop ≥ 2 Hz, phase margin ≥ 40°, rate feed-forward from telemetry. Locked-rotor frequency ≥ 2–3 Hz. | Sec. 1, 7 |
| Mount residual (into the fine stage) | ≤ 0.015° 1σ at the wind limit (≤ ±0.045° at 3σ) | Sec. 5, 7 |
| Sub fine stage | Tip-tilt about the sub centre, ±0.2°, resolution ≤ 0.002°, small-signal bandwidth ≥ 5 Hz (10 Hz preferred), nutation ±0.01° at 10 Hz | Sec. 5, 6 |
| Rectenna telemetry | Per-panel DC power at ≥ 100 Hz, ≤ 0.2 % noise, panel-gain ratio known to ≤ 1 %, GNSS time-stamped | Sec. 6 |
| y sensor | Two power detectors at ≥ ±5 m in chord (fore/aft), gain ratio ≤ 1 % after conscan calibration | Sec. 6 |
| Data link / processing | Measurement-to-actuator latency ≤ 30 ms (≤ 10 ms to operate to 15 m/s) | Sec. 7 |
| Aircraft navigation | RTK/PPP position ≤ 0.1–0.2 m of the rectenna centre (lever arm + attitude), 10–50 Hz, for feed-forward and acquisition | TOLERANCES.md sec. 8 |
| Beacon (backup) | ≥ −20 dBW EIRP toward the ground (X-band, ~0 dBi), 1.2 m monopulse tracker on the dish | Sec. 6 |
| Operations | Full performance to ≈ 12 m/s mean wind with the assumed structure | Sec. 7 |

## Open questions

* **Structure.** J, the locked-rotor frequency and the beam compliance are assumed. They set the gust terms
  directly. A finite-element model of the container-deployable mount is needed, and the same model is needed for
  TOLERANCES.md sec. 7.
* **Rectenna measurement.** Can the rectenna DC bus report per-panel power at 100 Hz with 0.2 % noise? Panel-to-panel
  efficiency differences with temperature and density drift will look like a bias. They need an in-flight
  calibration scan.
* **Wing bending and banking.** In a 60 m/s orbit the wing banks 10°, and it flexes in gusts. The rectenna model
  keeps the rectenna level by rule. What the bank does to coverage and to the panel-imbalance estimator needs its own
  study, together with the aircraft team.
* **Re-allocation.** Coverage is first-order insensitive to small y errors (the chord gradient is zero), and the y
  pointing tolerance in TOLERANCES.md sec. 2 is 3× looser than x. Rerun the combined Monte Carlo with y at 0.005° to
  free margin.
* **Re-aiming.** The x loop's set point should be the GO-predicted best offset (+0.1–1.4 points). Check this with PO.
* **Acquisition and loss of link.** Hand-over from beacon or telemetry to the rectenna loop, and coasting on the
  feed-forward if the downlink drops. Safety interlocks are out of scope here.
* **Az-el vs X-Y** for a container-deployable 35 m mount: the RF rotary joint against an X-Y structure.
* **Sub nutation** reaction torques exciting the sub-support mode.

## Sources

* Gawronski, LQG controller tuning for antennas, IFAC 2005: DSN Ka-band needs 1 mdeg rms; tune
  the bandwidth up to the fundamental frequency. https://skoge.folk.ntnu.no/prost/proceedings/ifac2005/Fullpapers/01722.pdf
* JPL TDA Progress Report 42-124 (1996), Ka-band monopulse analysis: conscan about 5 mdeg.
  https://ipnpr.jpl.nasa.gov/progress_report/42-124/124F.html
* TDA PR 42-117 (1994), conscan by tilting beam-waveguide mirror M6 at DSS-13.
  https://ipnpr.jpl.nasa.gov/progress_report/42-117/117f.html
* TDA PR 42-115 (1993), Gawronski, 34 m BWG servo for LEO tracking: feed-forward, monopulse.
  https://ipnpr.jpl.nasa.gov/progress_report/42-115/115l.html
* IPN PR 42-195 (2013), DSS-28 34 m drive performance: about 1 mdeg rms oscillations.
  https://ipnpr.jpl.nasa.gov/progress_report/42-195/195B.html
* Ries et al. 2011, GBT wind-induced pointing (quadrant detector): wind error power below 0.3 Hz, feed-arm dominated,
  sub-reflector correction, 5″ blind pointing. https://arxiv.org/abs/1104.1593
* GBT documentation: 8 m sub-reflector on a Stewart platform. https://gbtdocs.readthedocs.io/en/latest/references/gbt.html
* JPL 1978, large active retrodirective arrays for SPS. https://ssi.org/wp-content/fbs/sps-jpl-lgarray-1978
* NASA SPS phase-control reports: https://ntrs.nasa.gov/api/citations/19800010284/downloads/19800010284.pdf
* SHARP (CRC 1987): https://en.wikipedia.org/wiki/Stationary_High_Altitude_Relay_Platform and https://friendsofcrc.ca/Projects/SHARP/sharp.html
* MILAX (1992): https://space.rish.kyoto-u.ac.jp/people/shino/research-mpte.htm
* Skolnik, *Radar Handbook*, ch. 9 (tracking radar: monopulse angle noise); Barton, *Radar System Analysis and
  Modeling*.
* Milligan, *Modern Antenna Design*, ch. 8 (lateral defocus, beam-deviation factor); Ruze, "Lateral-feed displacement
  in a paraboloid", IEEE Trans. AP-13, 1965.
* EN 1991-1-4 / ESDU 85020: von Kármán gust spectrum.
