/* Equation reference shown in the ⓘ pop-ups and the Equations page.
   Every entry states the form implemented in beamdesign, its source (Milligan,
   Modern Antenna Design 2e, unless noted) and the audit confidence. */
(function () {
  const fr = (a, b) => `<span class="frac"><span>${a}</span><span>${b}</span></span>`;
  const sq = (x) => `√<span style="text-decoration:overline">${x}</span>`;
  const H = "High", M = "Medium", L = "Low", N = "Not textbook";

  const EQ = {
    horn_pattern: {
      group: "Feed horn", title: "TE11 conical horn pattern", ref: "Sec. 7-2, Eqs. 7-16 to 7-18; Table 7-4", conf: H,
      eq: `F<sub>E,H</sub>(θ) = ${fr("1 + cos θ", "2")} ∫<sub>0</sub><sup><i>a</i></sup> [ <i>A</i>(ρ) J<sub>0</sub>(<i>k</i>ρ sin θ) ∓ <i>B</i>(ρ) J<sub>2</sub>(<i>k</i>ρ sin θ) ] e<sup>−j2π<i>S</i>(ρ/<i>a</i>)²</sup> ρ dρ
           <br><i>A</i>, <i>B</i> = ½ [ J<sub>1</sub>(<i>u</i>)/<i>u</i> ± J<sub>1</sub>′(<i>u</i>) ],&nbsp; <i>u</i> = χ′<sub>11</sub> ρ/<i>a</i>,&nbsp; χ′<sub>11</sub> = 1.8412
           <br>co-pol (CP) = (F<sub>E</sub> + F<sub>H</sub>)/2,&nbsp;&nbsp; cross-pol = (F<sub>E</sub> − F<sub>H</sub>)/2`,
      vars: [["a", "horn aperture radius"], ["S", "aperture quadratic phase error (cycles)"], ["k", "2π/λ"], ["θ", "angle from the horn axis"]],
      text: "The TE11 aperture field with a quadratic phase error radiates the E- and H-plane patterns above. For a circularly polarised feed the co-polar pattern is their average and the cross-polar their half-difference; the cross-polar power is counted as a loss (Eq. 8-9, XOL). The 10-dB beamwidth points reproduce Table 7-4 to four decimals (unit test).",
      used: "Horn sizing for a given edge taper at the subreflector or dish rim; feed patterns for all ray tracing."
    },
    horn_geom: {
      group: "Feed horn", title: "Horn flare geometry", ref: "Sec. 7-2 (definition of S)", conf: H,
      eq: `<i>S</i> = ${fr("<i>a</i>²", "2 λ <i>R</i>")} &nbsp;&nbsp; α = sin<sup>−1</sup>(<i>a</i>/<i>R</i>) &nbsp;&nbsp; <i>L</i> = ${fr("<i>a</i> − <i>a</i><sub>w</sub>", "tan α")}`,
      vars: [["R", "slant radius (apex to aperture rim)"], ["α", "flare half-angle"], ["L", "flare length, throat to mouth"], ["a_w", "waveguide radius"]],
      text: "A smaller S means a longer horn with less phase error; S = 0.12–0.16 keeps the horn short while the phase centre stays close to the mouth.",
      used: "Horn dimensions in the HFSS tab."
    },
    horn_gain: {
      group: "Feed horn", title: "Horn directivity and cross-polar loss", ref: "Directivity definition (Ch. 1) integrated numerically; Eq. 8-9 (XOL); cf. Eq. 7-19", conf: H,
      eq: `<i>D</i><sub>CP</sub> = ${fr("2 |F<sub>co</sub>(0)|²", "∫<sub>0</sub><sup>π/2</sup> ( |F<sub>co</sub>|² + |F<sub>x</sub>|² ) sin θ dθ")} &nbsp;&nbsp; XOL = ${fr("∫ |F<sub>co</sub>|² sin θ dθ", "∫ ( |F<sub>co</sub>|² + |F<sub>x</sub>|² ) sin θ dθ")}`,
      vars: [["F_co, F_x", "co- and cross-polar patterns"]],
      text: "CP directivity from the computed pattern, integrated over the forward hemisphere (the TE11 horn is −43 dB at 90°, so the back lobe is negligible). Eq. 7-19's 20 log(πD/λ) − GF estimate agrees to ~0.2 dB but is not used. Ohmic loss is excluded here and counted in the loss budget.",
      used: "Horn directivity (dBic) and cross-polar loss in the horn table; feed gain in Eq. 8-30."
    },
    phase_centre: {
      group: "Feed horn", title: "Practical phase centre", ref: "Sec. 8-4, Eq. 8-7; Table 7-5", conf: M,
      eq: `PEL(<i>d</i>) = ${fr("| ∫<sub>0</sub><sup>θ<sub>0</sub></sup> F<sub>co</sub>(ψ) e<sup>j<i>k d</i> cos ψ</sup> tan(ψ/2) dψ |²", "[ ∫<sub>0</sub><sup>θ<sub>0</sub></sup> |F<sub>co</sub>(ψ)| tan(ψ/2) dψ ]²")}, &nbsp;&nbsp; <i>p</i><sub>c</sub> = arg max<sub><i>d</i></sub> PEL(<i>d</i>)`,
      vars: [["d", "trial point behind the horn mouth"], ["θ₀", "half-angle the horn illuminates"], ["p_c", "phase centre used to place the horn"]],
      text: "Milligan defines the practical phase centre as the point giving the minimum phase-error loss when placed at the focus. It depends on the illuminated cone, so it differs from the principal-plane values of Table 7-5 (E/H least-squares centres are also reported; they match Table 7-5 to ~7%).",
      used: "Horn position: the phase centre sits at the reflector focus (or the hyperboloid's second focus)."
    },
    waveguide: {
      group: "Feed horn", title: "Circular waveguide sizing", ref: "Not in Milligan — standard waveguide theory (Pozar)", conf: N,
      eq: `<i>f</i><sub>c,TE11</sub> = ${fr("χ′<sub>11</sub> <i>c</i>", "2π <i>a</i><sub>w</sub>")} &nbsp; <i>f</i><sub>c,TM01</sub> = ${fr("2.4048 <i>c</i>", "2π <i>a</i><sub>w</sub>")} &nbsp; <i>f</i> = 1.17 <i>f</i><sub>c,TE11</sub> &nbsp; λ<sub>g</sub> = ${fr("λ", sq("1 − (<i>f</i><sub>c</sub>/<i>f</i>)²"))}`,
      vars: [["a_w", "waveguide radius"], ["λ_g", "guided wavelength; guide length λ_g/4"]],
      text: "TE11 runs at 1.17 × cutoff, about 11 % below the TM01 cutoff, so the guide is single-mode.",
      used: "Waveguide radius and length in the horn table."
    },
    paraboloid: {
      group: "Reflector geometry", title: "Paraboloid", ref: "Sec. 8-1, Eqs. 8-1 and 8-2", conf: H,
      eq: `<i>z</i> = ${fr("<i>r</i>²", "4<i>f</i>")} &nbsp;&nbsp;&nbsp; ψ<sub>0</sub> = 2 tan<sup>−1</sup> ${fr("1", "4 <i>f</i>/<i>D</i>")}`,
      vars: [["f", "focal length"], ["D", "diameter"], ["ψ₀", "half-angle subtended at the focus"]],
      text: "All rays from the focus travel the same distance to the aperture plane, so a point source at the focus gives a plane wave.",
      used: "Main reflector of every design (offset designs use an off-axis section)."
    },
    go_mapping: {
      group: "Reflector geometry", title: "Geometric-optics power mapping", ref: "Eq. 8-84 (and Sec. 8-20 for shaped duals)", conf: H,
      eq: `<i>P</i>(θ) sin θ dθ = <i>A</i>(<i>r</i>) <i>r</i> d<i>r</i> &nbsp;&nbsp;&nbsp; (offset: |<i>E</i><sub>ap</sub>| = ${fr(sq("<i>P</i>(θ)"), "ρ")}, Gregorian: × ρ<sub>F</sub>/ρ<sub>f</sub>)`,
      vars: [["P(θ)", "feed power pattern"], ["A(r)", "aperture power density"], ["ρ", "focus-to-reflector distance"]],
      text: "Rays are traced exactly from the feed phase centre via the subreflector to the aperture plane; amplitude follows from power conservation in each ray tube and phase from the exact path length. Checked numerically: aperture power equals intercepted feed power to 0.04 %.",
      used: "Aperture field for efficiency, gain and the near field."
    },
    cassegrain: {
      group: "Reflector geometry", title: "Cassegrain hyperboloid", ref: "Sec. 8-13, Eqs. 8-52 to 8-67", conf: H,
      eq: `<i>e</i> = ${fr("sin[(ψ<sub>0</sub> + θ<sub>0</sub>)/2]", "sin[(ψ<sub>0</sub> − θ<sub>0</sub>)/2]")} &nbsp;(8-63) &nbsp;&nbsp; <i>M</i> = ${fr("<i>e</i> + 1", "<i>e</i> − 1")} = ${fr("<i>f</i><sub>eff</sub>", "<i>f</i>")} &nbsp;(8-64)
           <br><i>z</i><sub>sub</sub>(<i>r</i>) = <i>z</i><sub>c</sub> + <i>a</i> ${sq("1 + <i>r</i>²/<i>b</i>²")}, &nbsp; <i>c</i> = <i>e a</i>, &nbsp; <i>b</i>² = <i>c</i>² − <i>a</i>², &nbsp; <i>z</i><sub>c</sub> = <i>f</i> − <i>c</i>, &nbsp; feed at <i>z</i> = <i>f</i> − 2<i>c</i>
           <br>vertex feed (horn mouth at the dish vertex): &nbsp; 2<i>c</i> = <i>f</i> + <i>p</i><sub>c</sub>`,
      vars: [["θ₀", "feed half-angle to the sub rim"], ["ψ₀", "main-dish half-angle"], ["2c", "interfocal distance (Antenna Toolkit input)"], ["M", "magnification"]],
      text: "The hyperboloid's foci are the main focus F and the feed phase centre. The sub diameter is found by intersecting the ray from F to the main rim with the hyperboloid (equivalent to Eq. 8-67).",
      used: "Cassegrain and vertex-fed Cassegrain geometry and the Antenna Toolkit inputs."
    },
    gregorian: {
      group: "Reflector geometry", title: "Gregorian ellipsoid (regular, on axis)", ref: "Sec. 8-13, Eqs. 8-63 to 8-67; Granet 1998", conf: H,
      eq: `<i>e</i> = ${fr("sin[(ψ<sub>0</sub> − θ<sub>0</sub>)/2]", "sin[(ψ<sub>0</sub> + θ<sub>0</sub>)/2]")} &nbsp;(8-63) &nbsp;&nbsp; <i>M</i> = ${fr("1 + <i>e</i>", "1 − <i>e</i>")} = ${fr("<i>f</i><sub>eff</sub>", "<i>f</i>")} &nbsp;(8-64)
           <br><i>z</i><sub>sub</sub>(<i>r</i>) = <i>z</i><sub>c</sub> + <i>a</i> ${sq("1 − <i>r</i>²/<i>b</i>²")}, &nbsp; <i>c</i> = <i>e a</i>, &nbsp; <i>b</i>² = <i>a</i>² − <i>c</i>², &nbsp; <i>z</i><sub>c</sub> = <i>f</i> − <i>c</i>, &nbsp; feed at <i>z</i> = <i>f</i> − 2<i>c</i>`,
      vars: [["θ₀", "feed half-angle to the sub rim"], ["ψ₀", "main-dish half-angle"], ["2c", "interfocal distance"], ["M", "magnification"]],
      text: "The ellipsoid's near focus is the main focus F, its far focus the feed phase centre. Rays from the feed reflect through the real focus F, so the main dish's illumination is inverted. The sub diameter comes from the ray from F to the main rim (Eq. 8-67); sub sized for equal sub and horn shadows (Sec. 8-13.1) or Kildal's optimum (Sec. 8-13.2), with no rim extension (Sec. 8-13.2 says it does not help a Gregorian). Geometry checked against Granet (1998) Fig. 6.",
      used: "Regular Gregorian geometry and the HFSS curves."
    },
    blockage: {
      group: "Losses", title: "Central blockage", ref: "Sec. 4-23, Eq. 4-111; Fig. 8-15", conf: M,
      eq: `η<sub>B</sub> = ${fr("| ∬<sub>unblocked</sub> <i>E</i> d<i>s</i> |²", "| ∬<sub>full</sub> <i>E</i> d<i>s</i> |²")} &nbsp;&nbsp; feed shadow: <i>r</i><sub>s</sub> = 2<i>f</i> tan(α/2), &nbsp; α = tan<sup>−1</sup>${fr("<i>r</i><sub>horn</sub>", "<i>f</i> − <i>z</i><sub>mouth</sub>")}`,
      vars: [["r_s", "shadow radius on the aperture"]],
      text: "The aperture field is set to zero inside the larger of the sub and horn shadows (the 'scattered' case, the more severe one). Milligan labels Eq. 4-111 as |∬ over the blocked aperture|² / |∬ over the unblocked aperture|² — the same ratio with the opposite naming. The raised Cassegrain sub is sized so that sub and feed shadows are equal (Sec. 8-13.1).",
      used: "Aperture field, gain and near field of the centre-fed designs."
    },
    diffraction: {
      group: "Losses", title: "Subreflector diffraction loss", ref: "Sec. 8-13.2, Table 8-4", conf: L,
      eq: `<i>L</i><sub>diff</sub> = Table 8-4( <i>D</i><sub>s</sub>/λ, <i>f</i><sub>eff</sub>/<i>D</i>, taper ), &nbsp;&nbsp; <i>f</i><sub>eff</sub>/<i>D</i> = ${fr("1", "4 tan(θ<sub>0</sub>/2)")}`,
      vars: [["D_s", "built subreflector diameter"], ["taper", "feed edge taper, clamped to the table's 10–15 dB"]],
      text: "GTD results for a CP feed. Interpolated log-log in diameter; below 6λ the 6→10λ power law is continued and flagged as extrapolated. The taper is clamped to the table: a feed taper below 10 dB (e.g. the vertex-fed design's 8 dB) is read at 10 dB, which UNDER-estimates the loss; above 15 dB it is read at 15 dB, which over-estimates it. For concave (Gregorian, ring-focus) subs the book states the loss is lower, so the value is an upper bound. Applied as a uniform power factor — it does not reshape the near field. This is the largest uncertainty; HFSS (IE/MoM) measures it directly.",
      used: "Loss budget of every dual-reflector design."
    },
    kildal: {
      group: "Losses", title: "Kildal's optimum subreflector", ref: "Sec. 8-13.2", conf: M,
      eq: `${fr("<i>d</i>", "<i>D</i>")} = [ ${fr("cos⁴(θ<sub>0</sub>/2)", "(4π)² sin ψ<sub>0</sub>")} <i>E</i> ${fr("λ", "<i>D</i>")} ]<sup>1/5</sup> &nbsp;&nbsp; η ≈ { 1 − <i>C</i><sub>b</sub> [1 + 4${sq("1 − <i>d</i>/<i>D</i>")}] (<i>d</i>/<i>D</i>)² }², &nbsp; <i>C</i><sub>b</sub> = ${fr("−ln √<i>E</i>", "1 − √<i>E</i>")}`,
      vars: [["E", "power illumination at the sub edge (0.1 for 10 dB)"]],
      text: "First estimate of the sub size that minimises blockage + diffraction loss. On these ~19λ dishes the horn shadow already forces a larger sub, so the Kildal size is reported but not used. The book also recommends extending the sub 1–2λ beyond the GO edge; the designer tries this and keeps it only if the gain improves.",
      used: "Reported in the geometry table of Cassegrain designs."
    },
    surface: {
      group: "Losses", title: "Surface-error loss", ref: "Eqs. 8-68, 8-69; Tables 8-6, 8-7", conf: H,
      eq: `PEL(dB) = −685.8 <i>A</i> (ε/λ)²`,
      vars: [["ε", "rms surface error"], ["A", "scale factor: 1 for a paraboloid; Table 8-6 (path error) or 8-7 (normal error) by eccentricity and f/D"]],
      text: "Hyperboloids (e > 1) are more tolerant than paraboloids; ellipsoids (e < 1) less. Values outside the tables are extrapolated linearly.",
      used: "Loss budget."
    },
    struts: {
      group: "Losses", title: "Strut blockage (induced field ratio)", ref: "Sec. 8-14, Eqs. 8-70 to 8-73 with Eq. 4-111", conf: M,
      eq: `IFR = ${fr("1", "<i>ka</i>")} Σ<sub><i>n</i></sub> ε<sub><i>n</i></sub> <i>T</i><sub><i>n</i></sub>, &nbsp; <i>T</i><sub><i>n</i></sub> = ${fr("J<sub><i>n</i></sub>(<i>ka</i>)", "H<sub><i>n</i></sub><sup>(2)</sup>(<i>ka</i>)")} (TM), ${fr("J′<sub><i>n</i></sub>(<i>ka</i>)", "H′<sub><i>n</i></sub><sup>(2)</sup>(<i>ka</i>)")} (TE)
           <br>IFR<sub>M</sub> = (IFR<sub>E</sub> + IFR<sub>H</sub>)/2 (CP), &nbsp; blocked area = <i>N w</i> (<i>D</i>/2 − <i>r</i><sub>s</sub>) · IFR<sub>M</sub>`,
      vars: [["a", "strut radius"], ["w", "strut width 2a"], ["N", "number of struts (rim-attached)"], ["r_s", "inner end of the strut = subreflector radius"]],
      text: "Kay's IFR from the closed-form infinite-cylinder solution; a thin strut blocks more than its area for E parallel to it. Sign convention: normalised so a wide strut gives IFR → +1 (Milligan's Eq. 8-70 carries a minus sign, giving −1); the loss is the same. The blocked field is subtracted from the aperture integral (Eq. 4-111).",
      used: "Loss budget of the centre-fed designs (set the strut count/diameter under Advanced)."
    },
    mismatch: {
      group: "Losses", title: "Feed mismatch from the subreflector", ref: "Sec. 8-9, Eqs. 8-30 and 8-31", conf: M,
      eq: `|Γ| = ${fr("<i>G</i><sub>f</sub>", "4<i>k</i>ρ<sub>0</sub>")} ${sq(fr("ρ<sub>1</sub>ρ<sub>2</sub>", "(ρ<sub>1</sub> + ρ<sub>0</sub>)(ρ<sub>2</sub> + ρ<sub>0</sub>)"))} &nbsp;&nbsp; (paraboloid vertex: |Γ| = <i>G</i><sub>f</sub>/(2<i>kf</i>)) &nbsp;&nbsp; <i>L</i> = −10 log(1 − |Γ|²)`,
      vars: [["G_f", "feed gain towards the stationary point"], ["ρ₀", "distance to the sub vertex = c + a"], ["ρ₁, ρ₂", "radii of curvature at the vertex = b²/a"]],
      text: "The sub vertex reflects straight back into the horn. Uses the far-field horn gain although the sub is in the horn's near field, so it is an upper estimate. The return is in the OPPOSITE CP sense, so it couples into the orthogonal port mode: in HFSS check S(1:2,1:1) (mode-2 ↔ mode-1 coupling), not only S11 of the driven mode. In hardware it emerges from the polariser's other port (into a load or the circulator), not back towards the source. Offset designs and the ring focus have no stationary point facing the feed.",
      used: "Return loss and mismatch loss of the Cassegrains."
    },
    offset: {
      group: "Reflector geometry", title: "Offset paraboloid", ref: "Sec. 8-11, Eqs. 8-35 to 8-38", conf: H,
      eq: `tan ψ<sub>e</sub> = ${fr("8 <i>f D</i>", "16<i>f</i>² + 4<i>H</i>² − <i>D</i>²")} &nbsp;&nbsp; tan ψ<sub>0</sub> = ${fr("16 <i>f H</i>", "16<i>f</i>² + <i>D</i>² − 4<i>H</i>²")} &nbsp;&nbsp; <i>H</i> = clearance + <i>D</i>/2`,
      vars: [["H", "offset of the aperture centre from the parent axis"], ["ψ₀", "feed axis angle"], ["ψe", "half-angle of the rim cone at the focus"]],
      text: "The projected aperture is a circle of diameter D centred at H; the feed points along ψ₀ and sees a circular cone of half-angle ψe.",
      used: "Offset single and offset Gregorian main reflectors."
    },
    squint: {
      group: "Reflector geometry", title: "CP beam squint of an offset reflector", ref: "Eq. 8-48", conf: M,
      eq: `ψ<sub>s</sub> = sin<sup>−1</sup> ${fr("λ sin ψ<sub>0</sub>", "4π <i>f</i>")} &nbsp;&nbsp;&nbsp; spot walk at range <i>R</i>: &nbsp;Δ<i>y</i> = <i>R</i> tan ψ<sub>s</sub>`,
      vars: [["ψs", "squint angle, in the plane perpendicular to the offset plane"]],
      text: "Applied as a linear phase tilt across the aperture. The operating table assumes the dish is pointed to cancel it and also reports coverage if it is not. Opposite CP senses squint in opposite directions (the book gives the magnitude only): with the RHCP horn the LHCP beam squints towards +y, as the GO trace, the package PO and PyPO all agree (report/SQUINT_FIX.md). The offset Gregorian does not squint (Mizugutch).",
      used: "Offset single reflector."
    },
    mizugutch: {
      group: "Reflector geometry", title: "Offset Gregorian, Mizugutch condition", ref: "Sec. 8-17, Eqs. 8-85 to 8-87", conf: H,
      eq: `tan(α/2) = <i>M</i> tan(β/2) &nbsp;(8-85), &nbsp; <i>M</i> = ${fr("1 + <i>e</i>", "1 − <i>e</i>")} &nbsp;&nbsp; <i>H</i> = ${fr("−2<i>f</i> [ tan(β/2) − <i>M</i> tan(α/2) ]", "1 + <i>M</i> tan(β/2) tan(α/2)")} &nbsp;(8-86)`,
      vars: [["β", "subreflector axis tilt"], ["α", "feed axis tilt from the sub axis"], ["e", "ellipsoid eccentricity"]],
      text: "With this tilt the dual reflector behaves like an equivalent on-axis paraboloid: no CP squint and no cross-polarisation to first order. Sign convention: the book writes M = (e + 1)/(e − 1), negative for an ellipse with its angle convention; the code uses |M| = (1 + e)/(1 − e) with the angles as shown. Independent checks (unit tests): Eq. 8-86 reproduces the offset H to 1e-6 m and the feed cone is circular to < 0.1°.",
      used: "Offset Gregorian and offset Cassegrain geometry."
    },
    granet: {
      group: "Reflector geometry", title: "Classical offset Cassegrain / Gregorian in closed form (Granet 2002)",
      ref: "Granet, IEEE AP Magazine 44(3) 2002, Eqs. 1-39, Tables 1-5", conf: H,
      eq: `θ<sub>0</sub> = −2 tan<sup>−1</sup> ${fr("<i>h</i>", "2<i>F</i>")}, &nbsp; θ<sub>U,L</sub> = −2 tan<sup>−1</sup> ${fr("2<i>h</i> ± <i>D</i><sub>m</sub>", "4<i>F</i>")} &nbsp;(1, 2, 4)
           <br><i>e</i> = ${fr("1 − σ √( tan(β/2) / tan((β − θ<sub>0</sub>)/2) )", "1 + σ √( tan(β/2) / tan((β − θ<sub>0</sub>)/2) )")} &nbsp;(5), &nbsp; α = 2 tan<sup>−1</sup>[ ${fr("<i>e</i> + 1", "<i>e</i> − 1")} tan(β/2) ] &nbsp;(6)
           <br>θ<sub>e</sub> = −σ { 2 tan<sup>−1</sup>[ ${fr("1 − <i>e</i>", "1 + <i>e</i>")} tan((θ<sub>U</sub> − β)/2) ] − α } &nbsp;(7)`,
      vars: [["σ", "−1 Cassegrain (hyperboloid sub), +1 Gregorian (ellipsoid sub)"], ["β", "sub axis tilt from the main axis"],
             ["α", "feed axis tilt from the sub axis"], ["θe", "feed half-angle to the sub edge"], ["Dm, F, h", "main aperture diameter, focal length, offset"]],
      text: "Five of the 21 parameters are prescribed (12 options, always Dm and β); the rest follow in closed form, and every design satisfies the Mizugutch condition. The tool's offset Gregorian and offset Cassegrain fix the main dish (D, clearance, rim cone) and the horn's feed cone θe, and solve Eqs. 5-7 for β (a 1-D root), then size the sub. Eq. 38 (sub-aperture centre) is used with two corrections checked against Table 5: +a in z, and the rim radius ρ(φ) in x for the Cassegrain. Validation: all 12 options reproduce Table 5, and the traced geometry matches Granet's examples to 1e-4 λ. Command line: python -m beamdesign.granet.",
      used: "Offset Gregorian and offset Cassegrain: the Mizugutch solve and the construction-parameter table on the HFSS tab."
    },
    ring_focus: {
      group: "Reflector geometry", title: "Ring focus (displaced-axis ellipse)", ref: "Sec. 8-16, Eqs. 8-81 to 8-84; Table 8-10", conf: H,
      eq: `<i>z</i><sub>main</sub> = ${fr("(<i>r</i> − <i>D</i><sub>s</sub>/2)²", "4<i>f</i>")} &nbsp;&nbsp; <i>c</i> = ${fr("<i>D</i><sub>s</sub>", "4 sin φ")}, &nbsp; <i>a</i> = ${fr("<i>D</i><sub>s</sub>", "8")} ( ${fr("cos θ<sub>0</sub> + 1", "sin θ<sub>0</sub>")} + ${fr("4<i>f</i>", "<i>D</i> − <i>D</i><sub>s</sub>")} ) &nbsp;(8-83)`,
      vars: [["φ", "tilt of the ellipse axis (Eq. 8-82)"], ["D_s", "subreflector diameter = ring diameter"]],
      text: "Each half of the subreflector images the feed onto the ring focus on the same side (Fig. 8-16): rays from near the sub's centre go to the main rim and rays from the sub rim go to the ring vertex at r = D<sub>s</sub>/2. The aperture inside r = D<sub>s</sub>/2 is therefore not illuminated rather than blocked. Spillover and taper loss reproduce Table 8-10 within 0.03 dB (unit test).",
      used: "Ring-focus design."
    },
    nearfield: {
      group: "Near field & rectenna", title: "Radiating near field (Fresnel form)", ref: "Sec. 2-2.1, Eq. 2-21 (Fresnel approximation)", conf: H,
      eq: `<i>S</i>(<i>x</i>,<i>y</i>) = ( ${fr("<i>k</i>", "2π<i>R</i>")} )² | ∬ <i>A</i>(<i>x</i>′,<i>y</i>′) e<sup>−j<i>k</i>[(<i>x</i>−<i>x</i>′)² + (<i>y</i>−<i>y</i>′)²]/2<i>R</i></sup> d<i>x</i>′d<i>y</i>′ |²
           <br>axisymmetric: &nbsp;<i>S</i>(ρ) = ( ${fr("<i>k</i>", "<i>R</i>")} )² | ∫ <i>A</i>(<i>r</i>) e<sup>−j<i>kr</i>²/2<i>R</i></sup> J<sub>0</sub>(<i>k</i>ρ<i>r</i>/<i>R</i>) <i>r</i> d<i>r</i> |², &nbsp; with ∬|<i>A</i>|² d<i>s</i> = <i>P</i><sub>horn</sub> η<sub>spill</sub> XOL`,
      vars: [["R", "range from the aperture plane"], ["A", "GO aperture field carrying the power the reflector intercepts (horn power × spillover × cross-pol efficiency); the other antenna losses are applied afterwards as one factor"]],
      text: "Matches the analytic on-axis result for a uniform disc and conserves power over the map window. In HFSS use S = |E|²/(2·376.73) (local plane-wave approximation; HFSS fields are peak values) or the Poynting vector ½Re(E×H*)·ẑ. Valid while the neglected quartic phase k·L⁴/(8R³) stays below π/8 (the GUI warns otherwise).",
      used: "Every power-density map, profile and coverage figure."
    },
    rectenna_metric: {
      group: "Near field & rectenna", title: "Rectenna in-band coverage", ref: "Project metric (not textbook)", conf: N,
      eq: `<i>f</i><sub>band</sub> = ${fr("1", "<i>N</i>")} Σ<sub>cells</sub> 1[ <i>S</i><sub>lo</sub> ≤ <i>p</i> · <i>s</i><sub><i>i</i></sub> ≤ <i>S</i><sub>hi</sub> ], &nbsp; <i>p</i> ≤ <i>P</i><sub>horn,max</sub> chosen to maximise <i>f</i><sub>band</sub> &nbsp;&nbsp; <i>P</i><sub>rect</sub> = <i>A</i><sub>rect</sub> · mean(<i>S</i>)`,
      vars: [["s_i", "density per watt at cell i"], ["p", "horn power (source tuned, never above the rating)"], ["N", "cells inside the rectenna outline"]],
      text: "The rectenna (square, rectangle or circle) is sampled at the centres of ~20 cells across (≥ 8 across the short side of a rectangle). Cell centres miss the outermost half-cell strip, so s_min and the in-band share are slightly optimistic at the edges (the map's own in-band share can be up to ~5 points lower). At each range the focus setting and the source power are optimised for the largest in-band share; ties go to more power — a hot spot is not penalised, so check s_max.",
      used: "Coverage figures, operating tables, dish sizing."
    },
    efficiency: {
      group: "Near field & rectenna", title: "Power budget and efficiencies", ref: "Definitions (not textbook)", conf: N,
      eq: `<i>P</i><sub>horn</sub> = <i>P</i><sub>source</sub> 10<sup>−<i>L</i><sub>line</sub>/10</sup> &nbsp;&nbsp; η<sub>h→r</sub> = ${fr("<i>P</i><sub>rect</sub>", "<i>P</i><sub>horn</sub>")} &nbsp;&nbsp; η<sub>e2e</sub> = ${fr("<i>P</i><sub>rect</sub>", "<i>P</i><sub>source</sub>")} &nbsp;&nbsp; <i>P</i><sub>DC</sub> ≈ η<sub>RF→DC</sub> <i>P</i><sub>rect</sub>`,
      vars: [["P_horn", "horn input (HFSS port) power"], ["η_h→r", "horn-to-rectenna efficiency: includes spillover, cross-pol, diffraction, mismatch, strut and surface losses and the beam falling outside the rectenna"], ["L_line", "feed-line loss (WR159, circulators, polariser)"], ["η_RF→DC", "your rectifier efficiency (one value — a simple estimate)"]],
      text: "P_rect is the RF power incident on the rectenna area. The DC estimate assumes one conversion efficiency; real rectennas fall off outside their design density, which is why the in-band share matters.",
      used: "Performance tab power budget."
    },
    gain: {
      group: "Near field & rectenna", title: "Aperture efficiency and gain", ref: "Eqs. 8-10, 8-11", conf: M,
      eq: `η<sub>ap</sub> = ${fr("| ∬<sub>aperture</sub> <i>A</i> d<i>s</i> |²", "π (<i>D</i>/2)² · <i>P</i><sub>feed</sub>")} · 10<sup>−<i>L</i><sub>extra</sub>/10</sup> &nbsp;&nbsp; <i>G</i> = η<sub>ap</sub> (π<i>D</i>/λ)²`,
      vars: [["A", "GO aperture field from a feed radiating P_feed in total"], ["L_extra", "itemised antenna losses (diffraction, struts, surface, mismatch, ohmic)"]],
      text: "Far-field gain at the nominal (infinity) focus — not at the near-field operating settings. Includes spillover, taper, phase error, cross-polar loss, blockage and the loss budget; excludes the feed-line loss. For the dual reflectors the Table 8-4 diffraction term (rated Low) dominates the uncertainty, hence Medium confidence.",
      used: "Overview KPIs."
    },
    focus: {
      group: "Near field & rectenna", title: "Focus control", ref: "Sec. 8-4 (Eq. 8-14), Sec. 8-13.3", conf: M,
      eq: `virtual-feed shift per sub shift ≈ 1 + 1/<i>M</i>² (ray trace ≈ 1.2) &nbsp;&nbsp; axial defocus phase: <i>S</i> = ${fr("<i>z</i>", "λ")} [ 1 − cos(2 tan<sup>−1</sup> ${fr("1", "4<i>f</i>/<i>D</i>")}) ]`,
      vars: [["dz_sub", "subreflector shift (+ = towards the target)"], ["slide", "offset horn slide along its axis"], ["sub_dx, sub_dz", "offset Gregorian subreflector translation in the plane of symmetry"]],
      text: "Each range is focused by moving the subreflector (or sliding the offset horn) so the near-field spot matches the rectenna. Shifts are found by exact ray tracing, which is more accurate than Eq. 8-14. Note: the (M−1)/M rule printed in Sec. 8-13.3 disagrees with the trace by about 2× — do not hand-check the tables with it. Offset Gregorian: the moved ellipsoid is traced exactly (feed → translated sub inside its rim → main → aperture, ray-tube amplitudes) and (dx, dz) is optimised directly. It is not modelled as a point source at a virtual focus: a translated ellipsoid is astigmatic, and at the large short-range moves its ray map folds (a caustic near the aperture). Designs made before this change used the point-source model and are optimistic at 5–10 m (see validation/GREGORIAN_VALIDATION.md).",
      used: "Operating tables."
    },
    robust: {
      group: "Near field & rectenna", title: "Robust settings and margins", ref: "beamdesign/robust.py; report/TRADE_ROBUST.md, TRADE_RESULTS.md §4 (TS2)", conf: H,
      eq: `margin = 10 log<sub>10</sub>(<i>S</i><sub>hi</sub>/<i>S</i><sub>lo</sub>) − spread<sub>f</sub> &nbsp;&nbsp; <i>P</i><sub>robust</sub> = min <i>P</i> : one set of ≥ <i>f</i> cells has <i>S</i><sub>lo</sub>·10<sup>δ/10</sup> ≤ <i>P v</i><sub>i</sub> ≤ <i>S</i><sub>hi</sub>·10<sup>−δ/10</sup>`,
      vars: [["v_i", "density per horn watt at rectenna cell i (loss budget and level-rectenna factor included)"], ["f", "coverage target share (e.g. 80 %)"], ["spread_f", "narrowest log-density window (dB) that holds the share f"], ["δ", "common level error to absorb (dB): source power, horn gain, atmosphere, range, model level"]],
      text: "The least-power setting puts the band edge exactly on the target share, so any error loses coverage (zero margin). A robust setting is scored on the beam SHAPE instead: the margin is how much of the band is left after the target share's density spread, and the robust power is the least power at which the same cells stay in band for any common error within ±δ (it exists only when the margin is at least 2δ). 'Robust' settings minimise that power; 'most margin' maximises the margin within the power limit. On the 35 m offset Cassegrain ±0.25 dB costs about 25–45 % more power at 15 km (TS2). The Margins tab adds pointing error (the spot moves R·θ in the beam plane, 8 directions) and sub-position error (± along each focus axis) on top of the level error and reports the power that still holds the target. These are deterministic worst cases over the listed errors, not probabilities.",
      used: "New design form (Focus settings optimise), operating table (Least, Margin, Robust OK), Margins (Performance tab)."
    },
    horn_search: {
      group: "Feed horn", title: "Horn search (per design)", ref: "Sec. 7-2 (TE11 horn), Table 7-4; Balanis Eq. 13-59, Fig. 15.20", conf: H,
      eq: `choice = (θ₀, edge taper, <i>S</i>) &nbsp;&nbsp; <i>S</i> = ${fr("<i>a</i>²", "2λ<i>R</i>")}`,
      vars: [["θ₀", "feed half-angle to the reflector / subreflector rim (also sets the reflector geometry)"], ["taper", "horn pattern level at θ₀"], ["S", "aperture phase error; sets the flare length"]],
      text: "Every design gets its own smooth-wall conical TE11 horn. Stage 1 evaluates every feed half-angle × edge taper (middle S) on each candidate dish with the full model (focus search, all ranges); stage 2 tries every S and ±2 dB of taper around the best. Horns are ranked by the design goal (best coverage, or least power). Horns over the size limits (default aperture 8 λ, flare 25 λ) are skipped; for the offset Gregorian, geometries whose horn or feed line blocks the ray bundles are rejected; the raised Cassegrain keeps, per horn, the sub size / rim extension with the best far-field efficiency; the vertex-fed Cassegrain searches its horn jointly with the hyperboloid as before. The horn model is checked against Milligan Table 7-4 (within 0.03 dB) and Balanis Table 12.2.",
      used: "New design form (Optimise the horn), Overview horn panel, build sheet Horn trade."
    },
    slant: {
      group: "Near field & rectenna", title: "Slant geometry: altitude, ground offset, incidence", ref: "Geometry; projected-area (cosine) factor", conf: H,
      eq: `<i>R</i> = √(<i>h</i>² + <i>x</i>²) &nbsp;&nbsp; ψ = tan<sup>−1</sup>(<i>x</i>/<i>h</i>) &nbsp;&nbsp; <i>S</i><sub>rect</sub> = <i>S</i><sub>beam</sub>(<i>R</i>) · cos<sup>1+q</sup>ψ · 10<sup>−L<sub>z</sub>/(10 cos ψ)</sup>`,
      vars: [["h", "rectenna altitude above the transmitter"], ["x", "horizontal (ground) offset"], ["ψ", "incidence angle on the level rectenna (elevation 90° − ψ)"], ["q", "optional element-pattern exponent (0 = projected area only)"], ["L_z", "optional zenith atmospheric loss (dB)"]],
      text: "The transmitter tracks the rectenna, so the beam axis points at its centre at slant range R; the beam itself is computed exactly as for a direct range. The level rectenna meets the beam at ψ: each cell is projected onto the plane normal to the beam (foreshortened by cos ψ along the direction to the transmitter, rotated by the heading) and the band is applied to the density on the rectenna surface. Delivered power = surface density × true rectenna area. Checked: far-field surface density P·G·cos ψ/(4πR²); projected-at-R vs exact 3-D Rayleigh–Sommerfeld at each cell's true position within 0.07 % (validation/slant_validation.py).",
      used: "Altitude + ground offset geometry; operating envelope charts; maps show the projected rectenna outline."
    },
    tau: {
      group: "Near field & rectenna", title: "Beam-collection ceiling (τ): sizing check", ref: "Goubau–Schwering; used in the JPL/Brown power-beaming work (JPL TM 33-741). Not in Milligan", conf: H,
      eq: `τ = ${fr("√(<i>A</i><sub>t</sub> <i>A</i><sub>r</sub>)", "λ<i>R</i>")} &nbsp;&nbsp; η<sub>max</sub> = 1 − e<sup>−τ²</sup> &nbsp;&nbsp; <i>P</i><sub>floor</sub> = ${fr("target · <i>s</i><sub>lo</sub> · <i>A</i> cos ψ / factor", "η<sub>max</sub>")} × line loss`,
      vars: [["A_t", "dish aperture area πD²/4"], ["A_r", "rectenna area seen by the beam, A cos ψ"], ["R", "range (slant range)"], ["η_max", "largest share of the radiated power any illumination can put on the rectenna"], ["factor", "surface / beam-normal density (cos ψ, element factor, atmosphere)"]],
      text: "A quick physical bound, independent of the antenna model. To hold the target share of the rectenna at or above the band floor, the rectenna must intercept target × s_lo × A cos ψ / factor watts, and no aperture of area A_t can put more than η_max of its radiated power there. The worst operating case sets the floor. τ ≫ 1: almost all the power can be collected (short range). τ ≪ 1: η_max ≈ τ² (Friis with the uniform-aperture gain), and only more aperture area or power helps. Real designs need more than the floor (spillover, taper, overshoot above the band). For a long, thin rectenna the ceiling assumes a matched beam shape, so it is optimistic.",
      used: "New design form (live check under the dish sizing), Overview KPI, sizing chart (dashed line), build sheet, design.json tau_check."
    },
    sizing_goal: {
      group: "Near field & rectenna", title: "Sizing goal: best coverage or least power", ref: "Not in Milligan — design objective", conf: N,
      eq: `<i>P</i><sub>needed</sub>(<i>D</i>) = max<sub><i>R</i></sub> min{ <i>P</i> : in-band share(<i>R</i>, <i>P</i>, focus) ≥ target }`,
      vars: [["P", "source power (horn power × line loss)"], ["D", "dish diameter"], ["R", "each requested distance"]],
      text: "Best coverage: for each dish the focus and source power (≤ the rating) maximise the share of the rectenna inside the band, and the smallest dish within the coverage tolerance of the best is chosen. Least power: the rating becomes a search limit; at every distance the focus setting is the one that reaches the coverage target with the least power, the dish needs the largest of those powers (one amplifier serves all distances), and the smallest dish within the power tolerance of the least-power dish is chosen. A dish that cannot reach the target at some distance is marked as missing it. Hot-spot guard: no point on a coarse grid beside the rectenna may exceed 1.25 × the band ceiling; otherwise an unlimited power could hold the cells in band with the flank of a beam steered off the rectenna. A circular beam on a long, thin rectenna must be about as wide as the long side in both directions, so most of the power falls beside the rectenna; that dominates the power needed.",
      used: "New design form (Sizing goal), Overview KPIs and sizing chart, build sheet sizing table."
    },
    beam: {
      group: "Near field & rectenna", title: "Gain and beamwidth over the rectenna", ref: "Sec. 2-2 / Eq. 2-21 (near field), aperture gain 4πA_eff/λ²; Balanis Eqs. 4-55 (regions)", conf: H,
      eq: `<i>G</i><sub>ff</sub> = ${fr("4π", "λ²")} |∫<i>E</i><sub>ap</sub> d<i>A</i>|² · <i>L</i> &nbsp;&nbsp; <i>G</i>(<i>R</i>) = ${fr("4π<i>R</i>² <i>S</i><sub>peak</sub>(<i>R</i>)", "<i>P</i><sub>horn</sub>")} &nbsp;&nbsp; θ = 2 tan<sup>−1</sup>(<i>w</i> / 2<i>R</i>)`,
      vars: [["E_ap", "aperture field per watt at the horn"], ["L", "antenna loss factor (budget, no feed line)"], ["S_peak", "peak density at range R"], ["w", "full spot width at −3 or −10 dB from the peak"]],
      text: "Per distance, at that distance's focus setting. G_ff is the far-field gain along the aperture normal: it drops as the beam is defocused to spread it. G(R) is the gain a Friis budget needs to reproduce the peak density at the rectenna range; in the near field it is below G_ff, and it tends to G_ff beyond 2D²/λ. Widths are the outermost −3 / −10 dB points of cuts through the rectenna centre along x (offset plane) and y, in the rectenna plane and as angles seen from the aperture; '—' means the spot is still above that level at the end of the cut. Checked against the Airy pattern of a uniform circular aperture (1.029 λ/D) and 4πA/λ².",
      used: "Performance tab (At this distance, Beamwidth and Gain charts), build sheet table, beam_table.csv."
    },
    line_loss: {
      group: "Near field & rectenna", title: "Feed-line loss", ref: "Not in Milligan — WR159 TE10 attenuation (Pozar) + component data", conf: N,
      eq: `<i>L</i><sub>line</sub> = <i>L</i><sub>WR159</sub> + <i>L</i><sub>circulators</sub> + <i>L</i><sub>polariser</sub> &nbsp; (default 0.94 dB, range 0.57–1.57 dB)`,
      vars: [],
      text: "Reduces the power reaching the horn; the operating table reports source watts so you can set the amplifier directly.",
      used: "Every power figure."
    },
    farfield: {
      group: "Near field & rectenna", title: "Far-field distance", ref: "Sec. 2-2.1", conf: H,
      eq: `<i>R</i><sub>ff</sub> = ${fr("2<i>D</i>²", "λ")}`,
      vars: [],
      text: "At 5.79 GHz, 2D²/λ is 24.7 m for D = 0.8 m and 38.6 m for D = 1.0 m, so most of the 5–25 m ranges are in the radiating near field, where the beam is shaped by focusing rather than by far-field gain. The Fresnel model is valid on both sides of this distance.",
      used: "Warnings."
    },
    multipath: {
      group: "Near field & rectenna", title: "Ground reflection (two-ray image)", ref: "Sec. 1-18, Eq. 1-64 (reflection coefficients), Eq. 1-62 (ripple); Table 1-3 (grounds)", conf: H,
      eq: `<i>E</i><sub>total</sub>(<i>v</i>) = <i>E</i><sub>0</sub>(<i>c<sub>v</sub></i> + <i>v</i>) + ρ <i>E</i><sub>0</sub>(<i>c<sub>v</sub></i> − 2<i>h</i><sub>R</sub> − <i>v</i>) e<sup>2j<i>ks</i>(<i>h</i><sub>R</sub> + <i>v</i>)</sup> &nbsp;&nbsp; <i>s</i> = ${fr("<i>h</i><sub>R</sub> − <i>h</i><sub>T</sub> − <i>c<sub>v</sub></i>", "<i>R</i>")}
           <br>ρ<sub>h</sub> = ${fr("sin ψ − √(ε<sub>c</sub> − cos²ψ)", "sin ψ + √(ε<sub>c</sub> − cos²ψ)")} &nbsp; ρ<sub>v</sub> = ${fr("ε<sub>c</sub> sin ψ − √(ε<sub>c</sub> − cos²ψ)", "ε<sub>c</sub> sin ψ + √(ε<sub>c</sub> − cos²ψ)")} &nbsp; ε<sub>c</sub> = ε<sub>r</sub> − j·17 975 σ/<i>f</i><sub>MHz</sub>
           <br>ripple (Eq. 1-62): 20 log(1 ± |ρ|·<i>E</i><sub>image</sub>/<i>E</i><sub>direct</sub>)`,
      vars: [["E_0", "beam field (Fresnel integral of the aperture) in the untilted frame of the aperture"], ["v", "vertical offset of a rectenna point from its centre"], ["c_v", "vertical coordinate of the rectenna centre in that frame (the beam is aimed at it)"],
             ["h_T, h_R", "antenna aperture centre and rectenna centre heights above the ground"], ["ψ", "grazing angle of the reflected ray, tan ψ = (h_T + h)/R"], ["ε_r, σ", "ground permittivity and conductivity (S/m)"]],
      text: "Flat-ground image method: the reflected wave is the beam of a mirrored aperture, multiplied by the Fresnel reflection coefficient of each polarisation. The CP beam is (h + jv)/√2, so the reflected wave is (ρh + ρv)/2 of the same hand plus (ρh − ρv)/2 of the opposite hand. Within the Fresnel approximation the formula above is exact (it reproduces the two-ray path difference 2 h_T h/R); for steep reflected rays (short range, high mounts) the exact two-ray path difference and 1/r amplitude ratio replace the paraxial ones along the central ray (phase error < 0.01 rad at 160 m). The fringes across the rectenna and the change of power with range follow; the vertical rectenna axis (x or y) sets which axis carries the fringes.",
      used: "New design form (Ground reflection, range geometry only), maps and coverage of ground-level links."
    },
    rectenna_pol: {
      group: "Near field & rectenna", title: "Rectenna polarisation: what the band applies to", ref: "Sec. 1-11, Eqs. 1-45/1-46 (polarisation efficiency); Balanis Sec. 2.12 (polarisation loss factor)", conf: H,
      eq: `CP: <i>S</i><sub>co</sub> = ${fr("|<i>E</i> · ê<sub>same hand</sub>|²", "2η")} &nbsp;&nbsp; linear (free space): <i>S</i> = PLF · <i>S</i><sub>inc</sub> = ½ <i>S</i><sub>inc</sub> &nbsp;&nbsp; PLF = |ρ̂<sub>w</sub> · ρ̂<sub>a</sub>|²`,
      vars: [["PLF", "polarisation loss factor between the wave and the element (1 matched, ½ CP wave on a linear element, 0 opposite-hand CP)"], ["η", "free-space impedance 376.73 Ω"]],
      text: "Incident: the band applies to the total power density, whatever the rectenna. CP rectenna (same hand as the beam): only the co-polar power counts — cross-polar power from the antenna or from the ground reflection (which reverses part of the hand) is lost. Linear rectenna (horizontal or vertical): a linear element captures half the power of a CP wave (PLF ½); with a ground reflection the horizontal and vertical components reflect with different coefficients (ρh, ρv), so the h and v rectennas see different fringes.",
      used: "New design form (Polarisation the band applies to); coverage, power needed and τ floor (×2 for linear in free space)."
    },
    back_radiation: {
      group: "Losses", title: "Back radiation (front-to-back ratio)", ref: "Sec. 8-10, Eqs. 8-33 / 8-34", conf: M,
      eq: `F/B = <i>G</i> + <i>T</i> + <i>K</i> − <i>G</i><sub>f</sub> (dB) &nbsp;&nbsp; <i>K</i> = 10 log[1 + ${fr("1", "(4<i>f</i>/<i>D</i>)²")}] &nbsp;&nbsp; <i>S</i><sub>back</sub>(<i>r</i>) = ${fr("<i>P</i><sub>horn</sub> 10<sup>(<i>G</i> − F/B)/10</sup>", "4π<i>r</i>²")}`,
      vars: [["G", "antenna gain (dBi)"], ["T", "feed edge taper at the rim (dB)"], ["G_f", "feed gain (dBi)"], ["K", "rim-angle term; dual reflectors use the equivalent paraboloid of the feed cone θ₀, K = −20 log cos(θ₀/2)"], ["P_horn", "largest horn input power the design uses"]],
      text: "Rim diffraction adds up on the axis behind the dish and forms a back lobe of gain G − F/B. The estimate is for a front-fed truncated circular rim; spillover past the rim and the feed's own back radiation are not included, so it is a lower bound on what is radiated backwards. The densities are given at multiples of the dish size (D, 10 D) and at 100 m; closer than about D (the antenna's near zone) the far-field estimate does not apply, so distances to a level that fall inside it are reported as “within ≈ D”. Compare them with the RF exposure limit that applies to you — the GUI's reference level is adjustable (e.g. ICNIRP 2020, general public, 2–300 GHz: 10 W/m² whole-body, 30-min average).",
      used: "Overview KPI, Losses & checks (back radiation panel), build sheet."
    },
    dual_mode_horn: {
      group: "Feed horn", title: "Dual-mode (Potter) horn", ref: "Sec. 7-9; Balanis Sec. 13.8", conf: M,
      eq: `<i>E</i><sub>ap</sub> = <i>E</i><sub>TE11</sub> + α <i>E</i><sub>TM11</sub> &nbsp;&nbsp; α = arg min ∫<sub>0</sub><sup>θ₀</sup> |F<sub>E</sub> − F<sub>H</sub>|² sin θ dθ &nbsp;&nbsp; (β<sub>TE11</sub> − β<sub>TM11</sub>) <i>L</i><sub>p</sub> + ∫<sub>flare</sub>(β<sub>TE11</sub> − β<sub>TM11</sub>) d<i>z</i> = 2π<i>n</i>`,
      vars: [["α", "TM11 / TE11 amplitude at the aperture"], ["L_p", "phasing section after the step"], ["β", "guided propagation constants of each mode"]],
      text: "A step in the circular guide (to a radius where TM11 propagates, below the TE12 cutoff) adds a TM11 mode; phased to arrive with TE11 at the aperture, it cancels the E-plane edge field, equalising the E- and H-plane beamwidths and phase centres and lowering cross-polarisation. The tool picks α for the least cross-polar power within the feed cone θ₀ (typically ~0.45, about 12–14 % of the aperture power in TM11), re-solving the aperture for the same edge taper. Milligan notes the step ratio and phasing length are finished empirically: the build sheet values are starting points to tune in HFSS for equal E/H beamwidths. Narrow-band (the phasing is exact at one frequency).",
      used: "New design form (Horn type), horn table (step radius, phasing section, TM11 amplitude and power share), HFSS build steps."
    },
    shaped_dual: {
      group: "Reflector geometry", title: "Dual-shaped Cassegrain (GO synthesis)", ref: "Sec. 8-20.4, Eq. 8-110 (power mapping), Eq. 8-96 (reflection law, polar form); Galindo, Williams", conf: M,
      eq: `${fr("∫<sub>0</sub><sup>θ</sup> <i>G</i>(θ′) sin θ′ dθ′", "∫<sub>0</sub><sup>θ<sub>e</sub></sup> <i>G</i>(θ′) sin θ′ dθ′")} = ${fr("∫<sub>0</sub><sup><i>r</i></sup> <i>P</i>(<i>r</i>′) <i>r</i>′ d<i>r</i>′", "∫<sub>0</sub><sup><i>a</i></sup> <i>P</i>(<i>r</i>′) <i>r</i>′ d<i>r</i>′")} &nbsp;&nbsp; ρ + <i>t</i> + (<i>z</i><sub>A</sub> − <i>z</i><sub>m</sub>) = <i>C</i>
           <br>${fr("dρ", "dθ")} = ρ cot ${fr("γ − θ", "2")} &nbsp;&nbsp; tan ${fr("γ", "2")} = ${fr("<i>K</i>", "<i>r</i>(θ) − <i>S<sub>x</sub></i>")}, &nbsp; <i>K</i> = <i>C</i> − ρ − <i>z</i><sub>A</sub> + <i>S<sub>z</sub></i>`,
      vars: [["G(θ)", "feed power pattern"], ["P(r)", "prescribed aperture power distribution (parabola on a pedestal, edge level = aperture taper)"], ["θ, θ_e", "feed angle and feed cone edge"],
             ["r(θ)", "aperture radius the feed ray θ must reach (from the power mapping)"], ["ρ", "feed → subreflector distance"], ["γ", "angle of the ray reflected at the sub, from +z"],
             ["t", "sub → main path"], ["S", "sub point (ρ sin θ, z_feed + ρ cos θ)"], ["C", "constant total path (uniform aperture phase)"]],
      text: "Both reflectors of an on-axis Cassegrain are shaped so that the feed pattern maps onto a prescribed aperture power distribution with uniform phase (geometric optics). Power conservation fixes r(θ); equal path fixes the direction γ of each ray leaving the sub; the reflection law at the sub gives the ODE for ρ(θ), integrated with RK4 from the sub vertex; the main reflector points follow along each reflected ray and send it parallel to the axis. The reference classical Cassegrain (f/D 0.35, equal-blockage sub) fixes the feed position, sub vertex, dish diameter and feed cone; with the classical mapping the synthesis returns the paraboloid and hyperboloid (unit test). A flatter aperture distribution than the feed's natural taper raises the aperture efficiency at the cost of more spillover past the sub. The surfaces have no closed form: HFSS builds them from the tabulated (r, z) profiles. Focus control: subreflector axial shift, traced through the tabulated surfaces.",
      used: "Antenna type cassegrain_shaped: geometry, HFSS profile curves, horn search (with the aperture taper), operating table (sub shift)."
    },
    fanbeam: {
      group: "Reflector geometry", title: "Offset fan-beam (elongated) reflector", ref: "Sec. 8-20.3 (doubly curved reflector for shaped beams); feed: cos^q model, Balanis Sec. 15.4.1", conf: M,
      eq: `aperture: ellipse <i>D</i><sub>long</sub> × <i>D</i><sub>short</sub>, aspect = <i>D</i><sub>long</sub>/<i>D</i><sub>short</sub> &nbsp;&nbsp; <i>U</i>(θ, φ) = <i>C</i> cos<sup><i>q</i>(φ)</sup>θ, &nbsp; <i>q</i>(φ) = <i>q<sub>x</sub></i> cos²φ + <i>q<sub>y</sub></i> sin²φ
           <br><i>q</i> set so that <i>U</i> is <i>T</i> dB down at the rim in each principal plane: <i>q</i> = ${fr("<i>T</i>/10", "−log<sub>10</sub> cos θ<sub>rim</sub>")}`,
      vars: [["D_long", "long aperture side (the 'dish diameter' of this type), across the rectenna strip"], ["D_short", "short side, along the strip"], ["q_x, q_y", "feed pattern exponents in the offset plane and across it"], ["T", "feed edge taper (dB)"]],
      text: "A long, thin rectenna wants a spot narrow across the strip and long along it. A round dish makes a round spot, so most of the power falls beside the strip. Here the projected aperture is an ellipse, long across the strip (narrow spot) and short along it (wide spot); an optional quadratic surface correction along the strip (the doubly curved shaping of Sec. 8-20.3, in waves of edge path) spreads the spot further along it. The aperture field is geometric optics from an idealised elliptical-beam CP feed; the feed search tries feed half-angle × edge taper × aspect (× surface correction). The feed is NOT designed by this tool: the result gives the beamwidths, exponents and gain it must have (fan-beam CP feeds of this kind exist, e.g. sequentially rotated patch arrays). Focus control is the feed slide along its axis.",
      used: "Antenna type offset_fanbeam: feed search, feed requirements, operating table (feed slide)."
    },
  };
  window.EQ = EQ;
  window.EQ_CONF = {
    [H]: "Matches the book exactly or is verified numerically against it.",
    [M]: "Physically sound; uses an approximation or a method the book does not use. Small effect on results.",
    [L]: "Relies on an extrapolation or an assumption the book does not support — verify in HFSS.",
    [N]: "Outside the textbook's scope; standard engineering definitions.",
  };
})();
