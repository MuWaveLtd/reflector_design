/* formspec.js: the values of the New design / Re-evaluate form -> a Spec dict plus validation messages.
   formToSpec is pure (no DOM access): the caller passes the control values read from the form, so the rules can be
   tested on their own. Validation mirrors Spec.validate and spec.LIST_LIMITS on the server, which stay the authority. */
import { M_PER_FT, fmt, fmtPower, parsePower, studyFolder } from "./util/format.js";
import { slantCases } from "./design/model.js";

export const D_UNIT = { m: 1, km: 1000, ft: M_PER_FT };         // metres per distance unit of the form
export function parseList(s) { return s.split(/[\s,;]+/).filter(Boolean).map(Number); }
/* altitude / elevation / offset lists: "55,000, 60,000" or "55000; 60000" -> [55000, 60000]. A comma followed by exactly
   three digits is a thousands separator ("10,250" = 10250); otherwise commas, semicolons and spaces separate values.
   Non-numbers come back as NaN so the form can flag them. */
export function parseNumList(s) {
  const toks = String(s).trim().split(/[;\s]+|,(?=\s)|,(?!\d{3}(?:\D|$))/).filter(t => t !== "");
  return toks.map(t => /^[-+]?\d{1,3}(,\d{3})+(\.\d+)?$/.test(t) ? +t.replace(/,/g, "") : (/^[-+]?(\d+\.?\d*|\.\d+)(e[-+]?\d+)?$/i.test(t) ? +t : NaN));
}
/* a, a+step, ... up to b (inclusive), at most max values */
export function sweep(a, b, st, max = 60) {
  const out = [];
  if (!(st > 0) || !(b >= a)) return out;
  for (let v = a; v <= b + 1e-9 && out.length < max; v += st) out.push(+v.toFixed(4));
  return out;
}

/* Spec dict from the form.
   raw = {values: {controlId: string}, checked: {controlId: boolean}}; st = the form's button-group state;
   ctx = {isEval, base, baseSpec, sp, LIM, LL, catalogue} (limits from /api/meta, the design being re-evaluated or copied).
   Returns {spec, marks, errs, ds, fan, horns}: marks = [controlId, message | false] in the order they were set (false clears
   the field's error); errs = the entries of marks that are messages. */
export function formToSpec(raw, st, ctx) {
  const marks = [];
  const markBad = (id, bad) => { marks.push([id, bad]); };
  const markedBad = (id) => marks.some(([i, m]) => i === id && m);
  const val = (id) => raw.values[id] ?? "";
  const c = { ...ctx, st, val, checked: raw.checked, markBad, markedBad };
  const src = sourceSection(c);
  const dist = distanceSection(c);
  const rect = rectennaSection(c);
  const ground = groundSection(c, { ...dist, ...rect });
  const form = baseForm(c, { ...src, ...dist, ...rect, ...ground });
  searchSection(c, { ...src, form });
  return { spec: { ...ctx.baseSpec, ...form }, marks, errs: marks.filter(([, m]) => m).map(([id, msg]) => ({ id, msg })), ds: dist.ds, fan: src.fan, horns: src.horns };
}

/* 1 source: power, coverage target, frequency, line loss */
function sourceSection({ st, val, LIM, markBad }) {
  const fan = st.ants.includes("offset_fanbeam"), horns = st.ants.some(a => a !== "offset_fanbeam");
  const power = st.objective === "min_power" && val("f-power").trim() === "" ? LIM.max_power_w : parsePower(val("f-power"));
  markBad("f-power", !(power > 0 && power <= LIM.max_power_w) && (isFinite(power) ? `Power must be > 0 and ≤ ${fmtPower(LIM.max_power_w)}` : "Enter watts, e.g. 200, 50k, 1.5M or 1e9 (k, M, G)"));
  const target = +val("f-target");
  markBad("f-target", st.objective === "min_power" && !(target > 0 && target <= 100) && "Target must be > 0 and ≤ 100 %");
  if (st.objective !== "min_power") markBad("f-target", false);
  const freq = +val("f-freq") * 1e9; markBad("f-freq", !(freq >= 1e8 && freq <= 3e11) && "Frequency must be 0.1–300 GHz");
  const loss = +val("f-loss"); markBad("f-loss", !(loss >= 0 && loss < 20) && "Line loss must be 0–20 dB");
  return { fan, horns, power, target, freq, loss };
}

/* 2 propagation: distances, or the slant altitudes x offsets / envelope cases */
function distanceSection({ st, val, sp, isEval, LIM, LL, markBad }) {
  let ds = [];
  const nMax = LL.distances_m;
  // clear errors on fields that are hidden in the current mode
  for (const id of (st.distMode === "sweep" ? ["f-dl"] : ["f-d0", "f-d1", "f-ds"])) markBad(id, false);
  if (st.shape !== "rectangle") markBad("f-rh", false);
  if (isEval || st.dishMode !== "auto") ["f-dishes", "f-dk0", "f-dk1", "f-dks"].forEach(id => markBad(id, false));
  if (isEval || st.dishMode !== "fixed") markBad("f-dish", false);
  if (st.distMode === "sweep") {
    const a = +val("f-d0"), b = +val("f-d1"), stp = +val("f-ds");
    const n = (b - a) / stp + 1;
    markBad("f-d0", !(a > 0) && "From must be > 0");
    markBad("f-d1", (a > 0 && !(b >= a)) ? "To must be ≥ From" : (b * D_UNIT[st.dUnit] > LIM.max_distance_m) && `Distances must be ≤ ${LIM.max_distance_m / 1e3} km`);
    markBad("f-ds", !(stp > 0) ? "Step must be > 0" : (b >= a && a > 0 && n > nMax + 0.001) ? `This gives ${Math.floor(n)} distances; max ${nMax}` : false);
    if (a > 0 && b >= a && stp > 0 && n <= nMax + 0.001) ds = sweep(a, b, stp, nMax);
  } else {
    const raw = parseList(val("f-dl"));
    markBad("f-dl", !raw.length ? "Enter at least one distance" : raw.some(v => !(v > 0) || !isFinite(v)) ? "Distances must be positive numbers" : raw.length > nMax ? `At most ${nMax} distances`
      : raw.some(v => v * D_UNIT[st.dUnit] > LIM.max_distance_m) ? `Distances must be ≤ ${LIM.max_distance_m / 1e3} km` : false);
    ds = raw.filter(v => v > 0);
  }
  ds = [...new Set(ds.map(v => +(v * D_UNIT[st.dUnit]).toFixed(3)))].sort((a, b) => a - b);
  let alts = [], offs = [], site = 0, env = null;
  const ENV_IDS = ["f-env-r", "f-env-a", "f-env-h"], ALTOFF_IDS = ["f-alts", "f-offs", "f-site"];
  if (st.geo === "slant" && st.slantMode === "envelope") {
    for (const id of ["f-d0", "f-d1", "f-ds", "f-dl", ...ALTOFF_IDS]) markBad(id, false);
    // the envelope's R and ψ do not depend on the transmitter elevation; it only sets the reported altitudes, so keep the saved one
    site = sp.site_altitude_m || 0;
    const uniq = (v) => [...new Set(v)].sort((a, b) => a - b);
    const rs = uniq(parseList(val("f-env-r"))), as = uniq(parseList(val("f-env-a")));
    const hTxt = val("f-env-h").trim(), hs = hTxt === "" ? null : uniq(parseList(hTxt));
    // mirrors Spec.validate (envelope branch) and LIST_LIMITS
    markBad("f-env-r", !rs.length ? "Enter at least one slant range" : rs.some(v => !(v > 0)) ? "Slant ranges must be positive numbers (km)"
      : rs.some(v => v * 1000 > LIM.max_distance_m) ? `Slant ranges must be ≤ ${LIM.max_distance_m / 1e3} km`
      : rs.length > LL.slant_ranges_m ? `At most ${LL.slant_ranges_m} slant ranges` : false);
    markBad("f-env-a", !as.length ? "Enter at least one angle" : as.some(v => !(v >= 0 && v <= 89)) ? "Angles must be 0–89° from vertical (above 89° is grazing)"
      : as.length > LL.slant_angles_deg ? `At most ${LL.slant_angles_deg} angles` : false);
    markBad("f-env-h", !!hs && (hs.some(v => !(v >= -360 && v <= 360)) ? "Headings must be −360 to 360°"
      : hs.length > LL.rectenna_headings_deg ? `At most ${LL.rectenna_headings_deg} headings` : false));
    env = { slant_ranges_m: rs.map(v => +(v * 1000).toFixed(3)), slant_angles_deg: as, rectenna_headings_deg: hs };
    ds = slantCases(env).map(k => k.R);          // one entry per case, like the altitudes x offsets branch
  } else if (st.geo === "slant") {
    for (const id of ["f-d0", "f-d1", "f-ds", "f-dl", ...ENV_IDS]) markBad(id, false);
    alts = parseNumList(val("f-alts")).map(v => +(v * D_UNIT[st.aUnit]).toFixed(3));
    const siteL = val("f-site").trim() === "" ? [0] : parseNumList(val("f-site"));
    site = siteL.length === 1 && isFinite(siteL[0]) ? siteL[0] * D_UNIT[st.aUnit] : NaN;
    markBad("f-site", !isFinite(site) && "Enter one number (e.g. 4265 or 4,265)");
    offs = parseNumList(val("f-offs")).map(v => +(v * D_UNIT[st.oUnit]).toFixed(3));
    markBad("f-alts", !alts.length ? "Enter at least one altitude" : alts.some(v => !isFinite(v)) ? "Altitudes must be numbers (thousands separators are fine: 55,000, 60,000)"
      : alts.some(v => v < 30.48) ? `${fmt(Math.min(...alts) / D_UNIT[st.aUnit], 1)} ${st.aUnit} is implausibly low for a rectenna altitude — check the unit or the separators`
      : alts.some(v => !(v > site)) ? "Altitudes must be above the transmitter elevation"
      : alts.length > LL.altitudes_m ? `At most ${LL.altitudes_m} altitudes` : false);
    markBad("f-offs", !offs.length ? "Enter at least one offset" : offs.some(v => !(v >= 0) || !isFinite(v)) ? "Offsets must be numbers ≥ 0"
      : offs.length > LL.ground_offsets_m ? `At most ${LL.ground_offsets_m} offsets`
      : alts.length * offs.length > LIM.max_cases ? `${alts.length} × ${offs.length} = ${alts.length * offs.length} cases; max ${LIM.max_cases}` : false);
    alts = [...new Set(alts)].sort((a, b) => a - b); offs = [...new Set(offs)].sort((a, b) => a - b);
    ds = [];
    for (const a of alts) for (const o of offs) ds.push(+Math.hypot(a - site, o).toFixed(3));
    if (ds.some(v => v > LIM.max_distance_m)) markBad("f-offs", `Slant ranges must be ≤ ${LIM.max_distance_m / 1e3} km`);
  } else [...ALTOFF_IDS, ...ENV_IDS].forEach(id => markBad(id, false));
  return { ds, alts, offs, site, env };
}

/* 3 rectenna: size, struts, band, wing panels */
function rectennaSection({ st, val, LIM, markBad }) {
  const w = +val("f-rw"), hh = +val("f-rh");
  markBad("f-rw", !(w > 0 && w <= LIM.max_rectenna_m) && `Rectenna size must be > 0 and ≤ ${LIM.max_rectenna_m} m`);
  if (st.shape === "rectangle") markBad("f-rh", !(hh > 0 && hh <= LIM.max_rectenna_m) ? `Rectenna height must be > 0 and ≤ ${LIM.max_rectenna_m} m`
    : (w > 0 && Math.max(w, hh) / Math.min(w, hh) > LIM.max_aspect) ? `Aspect ratio must be ≤ ${LIM.max_aspect}` : false);
  markBad("f-struts", !(Number.isInteger(+val("f-struts")) && +val("f-struts") >= 0 && +val("f-struts") <= 12) && "0–12 struts");
  const slo = +val("f-slo"), shi = +val("f-shi");
  markBad("f-slo", !(slo > 0) && "Must be > 0");
  markBad("f-shi", (slo > 0 && !(shi > slo)) && "Upper must be greater than lower");
  let panelsOut = null;
  if (st.shape === "panels") {
    panelsOut = st.panels.map(p => ({ name: String(p.name || "").trim(), side: p.side === "starboard" ? "starboard" : "port",
      span_root_m: +p.span_root_m, span_tip_m: +p.span_tip_m, area_m2: +p.area_m2, chord_offset_m: +(p.chord_offset_m ?? 0) || 0 }));
    const names = panelsOut.map(p => p.name);
    const badP = panelsOut.find(p => !(p.span_root_m >= 0 && p.span_tip_m > p.span_root_m && p.span_tip_m <= 100) || !(p.area_m2 > 0));
    markBad("f-panels", st.geo !== "slant" ? "Wing panels need the slant geometry"
      : !panelsOut.length ? "Add at least one panel" : panelsOut.length > 40 ? "At most 40 panels"
      : names.some(n => !n) ? "Every panel needs a name" : new Set(names).size !== names.length ? "Panel names must be unique"
      : badP ? `${badP.name || "A panel"}: need 0 ≤ root < tip ≤ 100 m and area > 0` : false);
    const cell = val("f-pcell").trim();
    markBad("f-pcell", cell !== "" && !(+cell >= 0.005 && +cell <= 1) && "0.005–1 m, or empty for auto");
  } else { markBad("f-panels", false); markBad("f-pcell", false); }
  return { w, hh, slo, shi, panelsOut };
}

/* ground reflection (range geometry only) */
function groundSection({ st, val, checked, markBad, markedBad }, { w, hh, ds }) {
  // ground reflection
  const mpOn = st.geo === "range" && !!checked["f-mp"];
  const gt = val("f-ground") || "average";
  const txh = +val("f-txh"), rxh = +val("f-rxh"), eps = +val("f-eps"), sig = +val("f-sig");
  if (mpOn) {
    const half = 0.5 * (st.vaxis === "x" || st.shape !== "rectangle" ? w : hh);
    markBad("f-txh", !(txh > 0 && txh <= 1000) && "Height must be > 0 and ≤ 1000 m");
    markBad("f-rxh", !(rxh > 0 && rxh <= 1000) ? "Height must be > 0 and ≤ 1000 m" : (half > 0 && !(rxh > half)) ? `Must exceed ${fmt(half, 3)} m (half the rectenna along the vertical axis) — the rectenna would touch the ground` : false);
    if (txh > 0 && rxh > 0 && ds.length && Math.min(...ds) <= Math.abs(rxh - txh) && !markedBad("f-rxh"))
      markBad("f-rxh", `Every distance must exceed the height difference |hR − hT| = ${fmt(Math.abs(rxh - txh), 2)} m (shortest is ${fmt(Math.min(...ds), 2)} m)`);
    markBad("f-eps", gt === "custom" && !(eps >= 1 && eps <= 200) && "εr must be 1–200");
    markBad("f-sig", gt === "custom" && !(sig >= 0 && sig <= 100) && "σ must be 0–100 S/m");
  } else ["f-txh", "f-rxh", "f-eps", "f-sig"].forEach(id => markBad(id, false));
  return { mpOn, gt, txh, rxh, eps, sig };
}

/* the Spec fields that every mode sets */
function baseForm({ st, val, checked, base, sp, isEval, LL, catalogue, markBad },
                  { power, freq, loss, target, ds, alts, offs, site, env, fan, w, hh, panelsOut, slo, shi, mpOn, gt, txh, rxh, eps, sig }) {
  const form = {
    power_w: power, freq_hz: isEval ? base.spec.freq_hz : freq, distances_m: ds, antenna: st.ants[0],
    rectenna_shape: st.shape, rectenna_side_m: w, rectenna_height_m: st.shape === "rectangle" ? hh : null,
    rectenna_panels: panelsOut, rectenna_orientation: val("f-orient") || "span_along_beam",
    rectenna_cell_m: st.shape === "panels" && val("f-pcell").trim() !== "" ? +val("f-pcell") : null,
    s_lo: slo, s_hi: shi, line_loss_db: loss,
    strut_count: Math.max(0, Math.round(+val("f-struts"))), strut_diameter_m: +val("f-strutd") / 1000,
    horn_ohmic_db: +val("f-ohm"), surface_rms_main_m: +val("f-sm") / 1000, surface_rms_sub_m: +val("f-ss") / 1000,
    surface_rms_is_normal: !!checked["f-snorm"],
    sizing_objective: st.objective, coverage_target_pct: st.objective === "min_power" ? target : (sp.coverage_target_pct ?? 90),
    geometry: st.geo, rectenna_polarization: val("f-pol") || "incident",
    multipath: mpOn, horn_type: st.hornType,
    slant_ranges_m: null, slant_angles_deg: null, rectenna_headings_deg: null,     // set below for the envelope only
    settings_search: val("f-search") || "coarse",
    settings_objective: val("f-robust") || "rank", robust_delta_db: val("f-rdelta") === "" ? 0.25 : +val("f-rdelta"),
  };
  if (form.settings_objective !== "rank") {
    markBad("f-search", form.settings_search === "coarse" ? "Robust settings need the refine, dense or global focus search" : false);
    markBad("f-rdelta", !(form.robust_delta_db >= 0 && form.robust_delta_db <= 3) ? "±δ must be 0–3 dB" : false);
  } else { markBad("f-search", false); markBad("f-rdelta", false); }
  if (mpOn) Object.assign(form, { tx_height_m: txh, rectenna_centre_height_m: rxh, ground_type: gt, vertical_axis: st.vaxis },
    gt === "custom" ? { ground_eps_r: eps, ground_sigma: sig } : {});
  if (st.geo === "slant") {
    Object.assign(form, { distances_m: [], altitudes_m: alts, ground_offsets_m: offs, site_altitude_m: +site.toFixed(3), rectenna_heading_deg: +val("f-heading") || 0,
      element_cos_exponent: Math.max(0, +val("f-elq") || 0), atmos_zenith_loss_db: Math.max(0, +val("f-atm") || 0) },
      env ? { altitudes_m: null, ground_offsets_m: null, ...env } : {});
  }
  if (fan) {
    const asp = parseList(val("f-aspects"));
    markBad("f-aspects", (!asp.length || asp.length > LL.fanbeam_aspects) ? `Give 1–${LL.fanbeam_aspects} aspect ratios` : asp.some(v => !(v >= 1 && v <= 10)) ? "Aspect ratios must be 1–10" : false);
    form.fanbeam_aspects = asp;
  } else markBad("f-aspects", false);
  const studyRaw = val("f-study").trim();
  markBad("f-study", studyRaw && !studyFolder(studyRaw) && studyRaw.toLowerCase() !== "gui_runs" ? "Use at least one letter or digit"
    : catalogue.includes(studyFolder(studyRaw)) ? "That is a frozen catalogue folder — choose another study name" : false);
  return form;
}

/* new designs only: dish sizing, horn search, physics options; offset dual-reflector limits (adds to `form`) */
function searchSection({ st, val, checked, isEval, LIM, LL, markBad }, { horns, form }) {
  if (!isEval) {
    if (st.dishMode === "auto") {
      let c = [];
      if (st.dishList === "sweep") {
        ["f-dishes"].forEach(id => markBad(id, false));
        const a = +val("f-dk0"), b = +val("f-dk1"), stp = +val("f-dks"), n = (b - a) / stp + 1;
        markBad("f-dk0", !(a >= LIM.min_dish_m && a <= LIM.max_dish_m) && `From must be ${LIM.min_dish_m}–${LIM.max_dish_m} m`);
        markBad("f-dk1", !(b >= a && b <= LIM.max_dish_m) && `To must be ≥ From and ≤ ${LIM.max_dish_m} m`);
        markBad("f-dks", !(stp > 0) ? "Step must be > 0" : (b >= a && n > LL.dish_candidates_m + 0.001) ? `This gives ${Math.floor(n)} dishes; max ${LL.dish_candidates_m}` : false);
        if (a > 0 && b >= a && stp > 0 && n <= LL.dish_candidates_m + 0.001) c = sweep(a, b, stp, LL.dish_candidates_m);
      } else {
        ["f-dk0", "f-dk1", "f-dks"].forEach(id => markBad(id, false));
        c = parseList(val("f-dishes"));
        markBad("f-dishes", (!c.length || c.length > LL.dish_candidates_m) ? `Give 1–${LL.dish_candidates_m} candidate dish diameters`
          : c.some(v => !(v >= LIM.min_dish_m && v <= LIM.max_dish_m)) ? `Dish diameters must be ${LIM.min_dish_m}–${LIM.max_dish_m} m` : false);
        c = c.filter(v => v > 0);
      }
      form.dish_candidates_m = [...new Set(c)].sort((a, b) => a - b); form.dish_diameter_m = null;
    } else {
      const D = +val("f-dish"); markBad("f-dish", !(D >= LIM.min_dish_m && D <= LIM.max_dish_m) && `Dish diameter must be ${LIM.min_dish_m}–${LIM.max_dish_m} m`);
      form.dish_diameter_m = D;
    }
    form.coverage_tolerance_pct = +val("f-tol");
    form.power_tolerance_pct = Math.max(0, +val("f-ptol") || 0);
    form.workers = Math.max(1, Math.round(+val("f-workers") || 1));
    form.max_horn_length_m = val("f-hornmax") ? +val("f-hornmax") / 1000 : null;
    form.max_horn_aperture_m = val("f-hornap") ? +val("f-hornap") / 1000 : null;
    form.horn_search = !!checked["f-hornsearch"];
    // physics options: empty = null (automatic); the horn guide diameter in mm becomes horn_input_radius_m
    for (const [id, key, scale, max, unit] of [["f-hornin", "horn_input_radius_m", 1 / 2000, 1000, " mm"], ["f-mainfd", "main_f_over_d", 1, 5, ""],
                                               ["f-subd", "sub_diameter_m", 1, LIM.max_dish_m, " m"]]) {
      const raw = val(id).trim(), v = +raw;
      markBad(id, raw !== "" && !(v > 0 && v <= max) && `Must be > 0 and ≤ ${max}${unit}, or empty for automatic`);
      form[key] = raw === "" ? null : v * scale;
    }
    if (horns && form.horn_search) {
      const hS = parseList(val("f-hornS"));
      markBad("f-hornS", (!hS.length || hS.length > LL.horn_S) ? `Give 1–${LL.horn_S} values` : hS.some(v => !(v >= 0 && v <= 0.4)) ? "S must be 0–0.4" : false);
      form.horn_S = hS;
    } else markBad("f-hornS", false);
  }
  {   // offset dual-reflector limits (empty = none)
    const offs = !isEval && st.ants.some(a => a === "offset_gregorian" || a === "offset_cassegrain");
    for (const [id, key, pos] of [["f-maxL", "max_length_m", true], ["f-maxH", "max_height_m", true], ["f-minF", "min_feed_clearance_m", false], ["f-minS", "min_sub_clearance_m", false]]) {
      const raw = val(id).trim(), v = +raw;
      const bad = offs && raw !== "" && !(isFinite(v) && (pos ? v > 0 : v >= 0) && v <= 1000) && (pos ? "Must be > 0 and ≤ 1000 m" : "Must be 0–1000 m");
      markBad(id, bad);
      if (offs) form[key] = raw === "" ? null : v;
    }
  }
}
