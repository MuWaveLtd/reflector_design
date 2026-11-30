/* specform.js */
import { api } from "./api.js";
import { areaOf, slantCases, tauFloor } from "./design/model.js";
import { info } from "./eqref.js";
import { D_UNIT, formToSpec, parseList, parseNumList } from "./formspec.js";
import { addJob, fmtSecs } from "./jobs.js";
import { S, antInfo, dishText } from "./state.js";
import { $, $$, IC, closeModal, h, modal, svgIcon, toast } from "./util/dom.js";
import { KM_SWITCH_M, fmt, fmtDist, fmtPower, parsePower, powerInputText, studyFolder } from "./util/format.js";

// ------------------------------------------------------------------ spec form (new design / re-evaluate)
const ANT_ICON = {
  cassegrain: '<path d="M8 6 Q30 34 52 6" stroke="currentColor" stroke-width="2.2" fill="none"/><path d="M24 14 Q30 9 36 14" stroke="var(--series-2)" stroke-width="2.2" fill="none"/><path d="M27 34 L29 26 L31 26 L33 34Z" fill="var(--series-7)"/><path d="M30 26 L26 14 M30 26 L34 14" stroke="var(--series-1)" stroke-width="1" opacity=".7"/>',
  cassegrain_vertex: '<path d="M8 6 Q30 34 52 6" stroke="currentColor" stroke-width="2.2" fill="none"/><path d="M25 10 Q30 6 35 10" stroke="var(--series-2)" stroke-width="2.2" fill="none"/><path d="M27 34 L28 20 L32 20 L33 34Z" fill="var(--series-7)"/>',
  gregorian: '<path d="M8 6 Q30 34 52 6" stroke="currentColor" stroke-width="2.2" fill="none"/><path d="M24 6 Q30 11 36 6" stroke="var(--series-2)" stroke-width="2.2" fill="none"/><path d="M27 34 L29 26 L31 26 L33 34Z" fill="var(--series-7)"/><path d="M30 26 L35 7 M30 26 L25 7" stroke="var(--series-1)" stroke-width="1" opacity=".7"/>',
  ring_focus: '<path d="M6 6 Q15 26 27 20 M54 6 Q45 26 33 20" stroke="currentColor" stroke-width="2.2" fill="none"/><path d="M24 12 L30 9 L36 12" stroke="var(--series-2)" stroke-width="2.2" fill="none"/><path d="M28 32 L29 22 L31 22 L32 32Z" fill="var(--series-7)"/>',
  offset: '<path d="M20 34 Q34 30 52 6" stroke="currentColor" stroke-width="2.2" fill="none"/><path d="M8 20 L14 16 L16 19 L10 24Z" fill="var(--series-7)"/><path d="M14 18 L34 28 M14 18 L46 14" stroke="var(--series-1)" stroke-width="1" opacity=".7"/>',
  offset_gregorian: '<path d="M22 34 Q36 30 52 6" stroke="currentColor" stroke-width="2.2" fill="none"/><path d="M6 8 Q4 18 10 26" stroke="var(--series-2)" stroke-width="2.2" fill="none"/><path d="M16 32 L20 26 L23 28 L19 34Z" fill="var(--series-7)"/>',
  // offset dish, convex sub between the focus and the dish, horn below the dish's lower edge
  offset_cassegrain: '<path d="M22 34 Q36 30 52 6" stroke="currentColor" stroke-width="2.2" fill="none"/><path d="M12 9 Q17 15 13 23" stroke="var(--series-2)" stroke-width="2.2" fill="none"/><path d="M8 33 L12 27 L15 29 L11 35Z" fill="var(--series-7)"/>',
  // shaped main + shaped sub (flatter than the parabola: more uniform aperture), horn at the vertex
  cassegrain_shaped: '<path d="M8 8 Q14 30 30 31 Q46 30 52 8" stroke="currentColor" stroke-width="2.2" fill="none"/><path d="M23 13 Q30 7 37 13" stroke="var(--series-6)" stroke-width="2.2" fill="none"/><path d="M27 34 L29 25 L31 25 L33 34Z" fill="var(--series-7)"/><path d="M30 25 L24 13 M30 25 L36 13" stroke="var(--series-1)" stroke-width="1" opacity=".7"/><path d="M16 23 V6 M44 23 V6" stroke="var(--series-1)" stroke-width="1" opacity=".5"/>',
  // elongated offset dish: side view plus the wide, flat elliptical rim seen from the front
  offset_fanbeam: '<path d="M10 34 Q24 31 36 8" stroke="currentColor" stroke-width="2.2" fill="none"/><path d="M2 20 L7 16 L9 19 L4 23Z" fill="var(--series-7)"/><path d="M7 18 L22 30 M7 18 L31 16" stroke="var(--series-1)" stroke-width="1" opacity=".7"/><ellipse cx="46" cy="21" rx="6" ry="16" stroke="var(--series-9)" stroke-width="2" fill="none"/><path d="M46 7 V35" stroke="var(--series-9)" stroke-width="1" stroke-dasharray="2 2" opacity=".6"/>',
};
export const GROUND_LABEL = { dry: "Dry ground", average: "Average ground", wet: "Wet ground", fresh_water: "Fresh water", sea_water: "Sea water", custom: "Custom" };
const POL_OPTS = [["incident", "Incident power density (any rectenna)"], ["cp", "CP rectenna, same hand as the beam"],
                  ["linear_h", "Linear rectenna, horizontal (∥ ground)"], ["linear_v", "Linear rectenna, vertical"]];
export const POL_SHORT = { incident: "incident density", cp: "CP rectenna", linear_h: "linear rectenna (h)", linear_v: "linear rectenna (v)" };
const POL_HINT = { incident: "The band applies to the power density arriving at the rectenna, whatever its polarisation.",
  cp: "The band applies to the co-polar (same-hand CP) power the elements capture; cross-polar power (antenna or ground reflection) is lost.",
  linear_h: "A linear element captures half of the CP power: the band applies to that half. With a ground reflection, h and v see different reflection coefficients.",
  linear_v: "A linear element captures half of the CP power: the band applies to that half. With a ground reflection, h and v see different reflection coefficients." };
// run-time model: seconds = u × (dishes × search candidates) × cases / workers + final evaluation; u (s per candidate
// per case) is the median over this library's runs of the same antenna, else these defaults (numpy machine)
const U_DEFAULT = { offset: 0.35, cassegrain: 0.6, cassegrain_vertex: 0.5, ring_focus: 1.4, offset_gregorian: 1.9, offset_cassegrain: 1.9, offset_fanbeam: 0.55, cassegrain_shaped: 3.1, gregorian: 0.6 };
function unitCost(a) {
  const us = (S.designs || []).filter(x => x.antenna === a && x.kind !== "evaluate" && x.elapsed_s > 0 && x.n_hs > 1 && x.n_cases > 0)
    .map(x => x.elapsed_s * Math.min(x.workers || 1, x.n_dishes * x.n_hs) / (x.n_dishes * x.n_hs * x.n_cases)).sort((p, q) => p - q);
  return us.length ? us[Math.floor(us.length / 2)] : (U_DEFAULT[a] ?? 1);
}
function searchCount(spec, a) {
  const n = (k, d) => ((spec[k] && spec[k].length) ? spec[k] : d).length;
  const th = n("horn_theta0_deg", [26, 32, 38]), tp = n("horn_tapers_db", [10, 14, 18, 22]), nS = n("horn_S", [0.08, 0.12, 0.2]);
  if (a === "offset_fanbeam") return tp * n("fanbeam_aspects", [1, 1.5, 2, 3, 4, 6, 8]) + (th - 1) + 6;
  if (spec.horn_search === false) return a === "cassegrain" || a === "cassegrain_vertex" ? 3 : a === "gregorian" ? 2 : 1;
  if (a === "cassegrain_vertex") return 8;
  return th * tp * (a === "cassegrain_shaped" ? 5 : 1) + (nS - 1) + 2;
}
export function estimateSecs(spec, a, nCases, isEval) {
  const u = unitCost(a) * (spec.multipath ? 1.6 : 1) * (S.meta && S.meta.fast === false ? 3 : 1);
  if (isEval) return u * nCases * 2 + 2;
  const nD = spec.dish_diameter_m ? 1 : Math.max(1, (spec.dish_candidates_m || []).length);
  const jobs = nD * searchCount(spec, a), w = Math.max(1, Math.min(spec.workers || 1, jobs));
  return u * jobs * nCases / w + u * nCases * 2 + 3;
}
const isRegular = (v) => v.length > 2 && v.every((x, i) => i === 0 || Math.abs((x - v[i - 1]) - (v[1] - v[0])) < 1e-6);
export function openSpecForm(mode, base) {
  // mode "new" | "eval"; base = design json (for eval / duplicate)
  const isEval = mode === "eval";
  const d0 = S.meta.defaults;
  // input limits and per-list limits come from the server (spec.py: MAX_*, LIST_LIMITS); Spec.validate stays the authority
  const LIM = S.meta.limits, LL = LIM.lists, GROUNDS = S.meta.grounds;
  // every Spec field the form does not show (horn grid, strut override, rim extensions, ...) is kept from the base design
  const baseSpec = base ? { ...d0, ...base.spec } : { ...d0 };
  const sp = base ? baseSpec : { ...d0, power_w: 200, freq_hz: 5.79e9, distances_m: [5, 7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25], antenna: "offset" };
  const st = {
    ants: [sp.antenna], multi: false, shape: sp.rectenna_shape || (sp.geometry === "slant" ? "panels" : "square"), shapeTouched: !!base,
    distMode: "sweep", dishMode: isEval ? "fixed" : (sp.dish_diameter_m ? "fixed" : "auto"), dishList: "list",
    objective: sp.sizing_objective || "coverage", dUnit: "m",
    geo: sp.geometry || "range", aUnit: "ft", oUnit: "km",
    slantMode: sp.slant_ranges_m ? "envelope" : "altoff",      // slant cases: altitudes x ground offsets, or the envelope
    hornType: sp.horn_type || "conical", vaxis: sp.vertical_axis || "x", busy: false,
    savedPower: sp.sizing_objective === "min_power" ? powerInputText(base && base.performance && base.performance.required_source_W > 0
      ? Math.ceil(base.performance.required_source_W) : 200) : null,
  };
  const dists = sp.distances_m || [];
  st.distMode = isRegular(dists) || !dists.length ? "sweep" : "list";

  let fid = 0;
  const num = (id, val, unit, attrs = {}) => h("div", { class: "input-unit" },
    h("input", { class: "input num", id, type: "number", value: val, step: "any", ...attrs }), unit ? h("span", { class: "unit" }, unit) : null);
  /* a field: the visible label is a <label for> the control (or plain text for a button group); the ⓘ button sits outside it */
  const fld = (label, ctl, hint, eqKey, extra) => {
    const inp = ctl.matches && ctl.matches("input, select, textarea") ? ctl : ctl.querySelector && ctl.querySelector("input, select, textarea");
    let id = inp ? inp.id : null;
    if (inp && !id) { id = "f-auto-" + (++fid); inp.id = id; }
    const hid = hint && id ? id + "-hint" : null;
    if (inp && hid) inp.setAttribute("aria-describedby", hid);
    return h("div", { class: "field" },
      h("div", { class: "lab" }, inp ? h("label", { for: id }, label) : h("span", null, label), eqKey ? info(eqKey) : null, extra ? h("span", { class: "lab-x" }, extra) : null),
      ctl, h("span", { class: "field-err", "aria-live": "polite" }), hint ? h("span", { class: "hint", id: hid }, hint) : null);
  };
  const seg = (name, opts, cur, onPick) => {
    const box = h("div", { class: "seg", role: "group", "aria-label": name });
    for (const [v, lab] of opts) box.appendChild(h("button", { type: "button", "aria-pressed": v === cur ? "true" : "false", "data-v": v,
      onclick: (e) => { if (e.currentTarget.disabled) return; $$("button", box).forEach(b => b.setAttribute("aria-pressed", "false")); e.currentTarget.setAttribute("aria-pressed", "true"); onPick(v); } }, lab));
    return box;
  };
  const setSeg = (box, v) => $$("button", box).forEach(b => b.setAttribute("aria-pressed", b.dataset.v === v ? "true" : "false"));

  // --- 1 source
  const powerIn = h("input", { class: "input num", id: "f-power", type: "text", inputmode: "decimal", autocomplete: "off", spellcheck: "false",
    value: st.objective === "min_power" && sp.power_w >= LIM.max_power_w ? "" : powerInputText(sp.power_w), placeholder: st.objective === "min_power" ? "no limit" : "e.g. 200, 50k, 1.5M" });
  const objSeg = seg("Sizing goal", [["coverage", "Best coverage at this power"], ["min_power", "Least power for a coverage target"]], st.objective, (v) => {
    if (v === "min_power" && st.objective !== "min_power") {            // the power is only a search cap: empty = no limit
      st.savedPower = powerIn.value; powerIn.value = "";
    } else if (v === "coverage" && st.objective === "min_power") { powerIn.value = st.savedPower ?? "200"; st.savedPower = null; }
    st.objective = v; upd(); });
  const secSource = h("fieldset", { class: "sec" }, h("legend", null, h("span", { class: "n" }, "1"), "Source"),
    h("div", { class: "row three" },
      fld(h("span", { id: "f-power-lab" }, "Source power"), h("div", { class: "input-unit" }, powerIn, h("span", { class: "unit" }, "W")),
        h("span", { id: "f-power-hint" }, "amplifier rating")),
      fld("Frequency", num("f-freq", +(sp.freq_hz / 1e9).toFixed(6), "GHz", { min: 0.1, disabled: isEval || null }), isEval ? "fixed by the design" : null),
      fld("Feed-line loss", num("f-loss", sp.line_loss_db, "dB", { min: 0 }), "WR159 + circulators + polariser", "line_loss")),
    h("div", { class: "row" },
      fld("Sizing goal", objSeg, h("span", { id: "f-goal-hint" }, ""), "sizing_goal"),
      h("div", { id: "f-target-box" }, fld("Coverage target", num("f-target", sp.coverage_target_pct ?? 90, "% in band", { min: 0.1, max: 100 }), "required at every distance"))));

  // --- 2 propagation
  const a0 = dists.length ? dists[0] : 5, step0 = dists.length > 1 ? +(dists[1] - dists[0]).toFixed(4) : 2.5, b0 = dists.length ? dists[dists.length - 1] : 25;
  const distPreview = h("div", { class: "chips", "aria-live": "polite" });
  const dSegs = [];
  const mkUnitSegD = () => { const sg = seg("Distance unit", [["m", "m"], ["km", "km"], ["ft", "ft"]], st.dUnit, (v) => {
    const f = D_UNIT[st.dUnit] / D_UNIT[v], cv = (x) => +(x * f).toPrecision(8);
    for (const id of ["f-d0", "f-d1", "f-ds"]) { const e = document.getElementById(id); if (e && e.value !== "") e.value = cv(+e.value); }
    const l = document.getElementById("f-dl"); if (l) l.value = parseList(l.value).map(cv).join(", ");
    st.dUnit = v; $$(".unit", distSweep).forEach(u => u.textContent = v); $$(".unit", distList).forEach(u => u.textContent = v);
    dSegs.forEach(x => setSeg(x, v)); upd(); }); sg.classList.add("seg-sm"); dSegs.push(sg); return sg; };
  const distSweep = h("div", { class: "row three" }, fld("From", num("f-d0", a0, "m", { min: 0 }), null, null, mkUnitSegD()), fld("To", num("f-d1", b0, "m", { min: 0 })), fld("Step", num("f-ds", step0, "m", { min: 0 })));
  const distList = h("div", null, fld("Distances", h("div", { class: "input-unit" }, h("input", { class: "input", id: "f-dl", value: dists.join(", "), placeholder: "e.g. 5, 10, 25" }), h("span", { class: "unit" }, "m")),
    "comma separated, from the aperture plane", null, mkUnitSegD()));
  const fromUnit = (vals, u) => (vals || []).map(v => +(v / D_UNIT[u]).toFixed(u === "km" ? 4 : 1)).join(", ");
  const unitSeg2 = (name, key, ids) => { const sg = seg(name, [["m", "m"], ["km", "km"], ["ft", "ft"]], st[key], (v) => {
    const f = D_UNIT[st[key]] / D_UNIT[v];
    for (const id of ids) { const e = document.getElementById(id); if (e) { e.value = parseNumList(e.value).map(x => +(x * f).toFixed(v === "km" ? 4 : 1)).join(", ");
      const u = e.parentNode.querySelector(".unit"); if (u) u.textContent = v; } }
    st[key] = v; upd(); }); sg.classList.add("seg-sm"); return sg; };
  const unitIn = (id, value, u) => h("div", { class: "input-unit" }, h("input", { class: "input", id, value }), h("span", { class: "unit" }, u));
  // slant cases, two ways (Spec.validate refuses both at once, so the form sends one and clears the other):
  // altitudes x ground offsets (at most max_cases pairs) or the envelope, slant ranges x angles from vertical x
  // rectenna headings (Spec.slant_ranges_m ...; each list has its own limit, no case-count cap)
  const slantModeSeg = seg("Slant cases", [["altoff", "Altitudes × ground offsets"], ["envelope", "Envelope: slant range × angle × heading"]], st.slantMode,
    (v) => { st.slantMode = v; upd(); });
  const envBox = h("div", { class: "row three" },
    fld("Slant ranges", unitIn("f-env-r", sp.slant_ranges_m ? fromUnit(sp.slant_ranges_m, "km") : "15, 16, 17, 18, 19, 20, 21, 22, 23, 24", "km"),
      `propagation distance to the rectenna centre, comma separated, at most ${LL.slant_ranges_m}`),
    fld("Angles from vertical", unitIn("f-env-a", (sp.slant_angles_deg || [0, 10, 20, 30]).join(", "), "deg"), `beam angle ψ from vertical, 0–89, at most ${LL.slant_angles_deg}`, "slant"),
    fld("Rectenna headings", unitIn("f-env-h", (sp.rectenna_headings_deg || []).join(", "), "deg"),
      `optional, at most ${LL.rectenna_headings_deg}; empty = the single rectenna heading below`));
  const altOffBox = h("div", { class: "stack gap-10" },
    h("div", { class: "row" },
      fld("Altitudes", unitIn("f-alts", sp.altitudes_m ? fromUnit(sp.altitudes_m, "ft") : "55000, 60000, 65000, 70000, 75000", "ft"), `rectenna altitude, comma separated, at most ${LL.altitudes_m} (same datum as the transmitter elevation)`, null,
        unitSeg2("Altitude and elevation unit", "aUnit", ["f-alts", "f-site"])),
      fld("Transmitter elevation", unitIn("f-site", fromUnit([sp.site_altitude_m || 0], "ft"), "ft"), "antenna site height on the altitudes' datum (e.g. MSL); 0 = altitudes are above the transmitter; same unit as the altitudes", "slant")),
    h("div", { class: "row" },
      fld("Ground offsets", unitIn("f-offs", sp.ground_offsets_m ? fromUnit(sp.ground_offsets_m, "km") : "0, 2.5, 5, 7.5, 10, 12.5, 15, 17.5, 20", "km"), "horizontal distance from the transmitter, comma separated", null,
        unitSeg2("Offset unit", "oUnit", ["f-offs"])), h("span")));
  const slantBox = h("div", { class: "stack gap-10" },
    h("div", { class: "flex" }, slantModeSeg), altOffBox, envBox,
    h("div", { class: "row three" },
      fld("Rectenna heading", num("f-heading", sp.rectenna_heading_deg ?? 0, "deg"), "angle of the rectenna height axis to the transmitter direction (0 = parallel); an envelope headings list replaces it", "slant"),
      fld("Element factor q", num("f-elq", sp.element_cos_exponent ?? 0, "", { min: 0 }), h("span", null, "extra cos", h("sup", null, "q"), "ψ (0 = projected area only)")),
      fld("Zenith atmos. loss", num("f-atm", sp.atmos_zenith_loss_db ?? 0, "dB", { min: 0 }), "scaled by 1/cos(ψ)")),
    h("span", { class: "hint" }, "The transmitter tracks the rectenna (beam centred on it). The rectenna is level, so the beam meets it at ψ = atan(offset / (altitude − transmitter elevation)) and the band applies to the density on its surface = beam density × cos ψ. In the maps, x is the rectenna height axis foreshortened by cos ψ (heading 0) and y its width."));
  const rangeBox = h("div", { class: "stack gap-10" },
    h("div", { class: "flex" }, seg("Distance input", [["sweep", "Sweep"], ["list", "List"]], st.distMode, (v) => { st.distMode = v; upd(); })),
    distSweep, distList);
  // ground reflection (range geometry only)
  const groundSel = h("select", { class: "input", id: "f-ground" }, Object.keys(GROUND_LABEL).map(k => h("option", { value: k, selected: (sp.ground_type || "average") === k || null },
    k === "custom" ? "Custom (enter εr, σ)" : `${GROUND_LABEL[k]} (εr ${(GROUNDS[k] || [])[0]}, σ ${(GROUNDS[k] || [])[1]} S/m)`)));
  const vaxisSeg = seg("Vertical axis", [["x", "x (width / offset plane)"], ["y", "y (height)"]], st.vaxis, (v) => { st.vaxis = v; upd(); });
  const mpFields = h("div", { class: "stack gap-10" },
    h("div", { class: "row three" },
      fld("Antenna height", num("f-txh", sp.tx_height_m ?? 3, "m", { min: 0 }), "aperture centre above the ground"),
      fld("Rectenna centre height", num("f-rxh", sp.rectenna_centre_height_m ?? 3, "m", { min: 0 }), h("span", { id: "f-rxh-ext" }, "must exceed half the rectenna along the vertical")),
      fld("Vertical rectenna axis", vaxisSeg, "the axis in the plane of incidence")),
    h("div", { class: "row three" },
      fld("Ground", groundSel, "Milligan Table 1-3"),
      h("div", { id: "f-eps-box" }, fld("Relative permittivity εr", num("f-eps", sp.ground_eps_r ?? 15, "", { min: 1, max: 200 }))),
      h("div", { id: "f-sig-box" }, fld("Conductivity σ", num("f-sig", sp.ground_sigma ?? 0.005, "S/m", { min: 0, max: 100 })))));
  const mpBox = h("div", { class: "subsec" },
    h("div", { class: "flex" }, h("label", { class: "check" }, h("input", { type: "checkbox", id: "f-mp", checked: sp.multipath || null }), h("b", null, "Ground reflection (multipath)")), info("multipath")),
    h("span", { class: "hint" }, "Adds the wave reflected by flat ground (two-ray image, Fresnel coefficients): fringes across the rectenna and a different power per range. Range geometry only."),
    mpFields);
  const secRange = h("fieldset", { class: "sec" }, h("legend", null, h("span", { class: "n" }, "2"), "Propagation", info("nearfield")),
    seg("Geometry", [["range", "Direct range"], ["slant", "Slant (level rectenna aloft)"]], st.geo, (v) => {
      st.geo = v;
      if (v === "slant" && !st.shapeTouched) st.shape = "panels";
      if (v !== "slant" && st.shape === "panels") st.shape = "square";
      setSeg(shapeSeg, st.shape); upd(); }),
    rangeBox, slantBox, distPreview, mpBox);

  // --- 3 rectenna
  const rectArea = h("span", { class: "badge num" });
  const dims = h("div", { class: "row" });
  const polSel = h("select", { class: "input", id: "f-pol" }, POL_OPTS.map(([v, lab]) => h("option", { value: v, selected: (sp.rectenna_polarization || "incident") === v || null }, lab)));
  const polHint = h("span", { id: "f-pol-note" });
  const shapeSeg = seg("Rectenna shape", [["panels", "▤ Wing panels"], ["square", "□ Square"], ["rectangle", "▭ Rectangle"], ["circle", "○ Circle"]], st.shape,
    (v) => { st.shape = v; st.shapeTouched = true; upd(); });
  // wing-panel rectenna (altitude + offset only): bundled preset, editable per design
  const PRESETS = (S.meta && S.meta.rectenna_presets) || {};
  const presetPanels = (k) => ((PRESETS[k] || PRESETS.phase3_wing || {}).panels || []).map(p => ({ ...p }));
  st.panels = (sp.rectenna_panels && sp.rectenna_panels.length ? sp.rectenna_panels : presetPanels(sp.rectenna_preset || "phase3_wing")).map(p => ({ ...p }));
  const PCOLS = [["span_root_m", "Root span (m)"], ["span_tip_m", "Tip span (m)"], ["area_m2", "Area (m²)"], ["chord_offset_m", "Chord offset (m)"]];
  const chordOf = (p) => { const s = +p.span_tip_m - +p.span_root_m; return s > 0 && +p.area_m2 > 0 ? (+p.area_m2 / s).toFixed(3) : "—"; };
  const panelBody = h("tbody");
  function drawPanelRows() {
    panelBody.replaceChildren(...st.panels.map((p, i) => {
      const chordTd = h("td", { class: "n num" }, chordOf(p));
      const set = (k, v) => { p[k] = v; chordTd.textContent = chordOf(p); upd(); };
      return h("tr", null,
        h("td", null, h("input", { class: "input", value: p.name || "", maxlength: 40, "aria-label": `Panel ${i + 1} name`, oninput: (e) => set("name", e.target.value) })),
        h("td", null, h("select", { class: "input", "aria-label": `Panel ${i + 1} side`, onchange: (e) => set("side", e.target.value) },
          [["port", "Port"], ["starboard", "Starboard"]].map(([v, l]) => h("option", { value: v, selected: p.side === v || null }, l)))),
        PCOLS.map(([k, lab]) => h("td", null, h("input", { class: "input num", type: "number", step: "any", value: p[k] ?? (k === "chord_offset_m" ? 0 : ""),
          "aria-label": `Panel ${i + 1} ${lab}`, oninput: (e) => set(k, e.target.value === "" ? NaN : +e.target.value) }))),
        chordTd,
        h("td", null, h("button", { type: "button", class: "btn ghost sm icon-btn", title: "Remove this panel", "aria-label": `Remove panel ${i + 1}`,
          onclick: () => { st.panels.splice(i, 1); drawPanelRows(); upd(); } }, svgIcon(IC.x, 14))));
    }));
  }
  drawPanelRows();
  const orientSel = h("select", { class: "input", id: "f-orient" }, [["span_along_beam", "Span along the beam (wings parallel to the incoming beam)"],
    ["span_across_beam", "Span across the beam"], ["custom", "Custom: the rectenna heading in section 2"]]
    .map(([v, l]) => h("option", { value: v, selected: (sp.rectenna_orientation || "span_along_beam") === v || null }, l)));
  const panelTable = h("div", { class: "table-wrap", id: "f-panels", tabindex: -1 }, h("table", { class: "t panel-edit" },
    h("thead", null, h("tr", null, ["Panel", "Side", ...PCOLS.map(c => c[1]), "Chord (m)", ""].map(t => h("th", null, t)))), panelBody));
  const panelBox = h("div", { class: "subsec stack gap-10" },
    h("div", { class: "row" },
      fld("Span direction", orientSel, "the aircraft circles the transmitter; the default keeps the wing span parallel to the incoming beam"),
      fld("Sampling cell", num("f-pcell", sp.rectenna_cell_m ?? "", "m", { min: 0.005, max: 1, placeholder: "auto" }), "optional; empty = chord / 16 across, ≤ 0.1 m along the span")),
    h("div", { class: "field" }, h("div", { class: "lab" }, h("span", null, "Panels: flat and level, port at negative span; the beam is aimed at 0 m span, 0 m chord")),
      panelTable, h("span", { class: "field-err", "aria-live": "polite" }),
      h("div", { class: "flex" },
        h("button", { type: "button", class: "btn sm", onclick: () => { st.panels.push({ name: `Panel ${st.panels.length + 1}`, side: "port", span_root_m: 0, span_tip_m: 1, area_m2: 0.5, chord_offset_m: 0 }); drawPanelRows(); upd(); } }, "+ Add panel"),
        h("button", { type: "button", class: "btn sm", onclick: () => { st.panels = presetPanels("phase3_wing"); drawPanelRows(); upd(); } }, "Reset to the Phase 3 wing preset"),
        h("span", { class: "hint" }, "chord = area / span; no dihedral, wing bending or roll"))));
  const secRect = h("fieldset", { class: "sec" }, h("legend", null, h("span", { class: "n" }, "3"), "Rectenna", info("rectenna_metric")),
    h("div", { class: "flex" }, shapeSeg, rectArea),
    dims, panelBox,
    h("div", { class: "row" }, fld("Target band, lower", num("f-slo", sp.s_lo, "W/m²", { min: 0.01 })), fld("Target band, upper", num("f-shi", sp.s_hi, "W/m²", { min: 0.01 }))),
    fld("Polarisation the band applies to", polSel, polHint, "rectenna_pol"),
    h("span", { class: "hint" }, "Coverage = share of the rectenna area whose power density falls inside this band (the source power is tuned per range)."));
  const wIn = num("f-rw", sp.rectenna_side_m, "m", { min: 0.05 }), hIn = num("f-rh", sp.rectenna_height_m || sp.rectenna_side_m, "m", { min: 0.05 });

  // --- 4 antenna
  const antGrid = h("div", { class: "ant-grid", role: "group", "aria-label": "Antenna type" });
  if (isEval) antGrid.classList.add("single");
  const paintAnts = () => $$(".ant", antGrid).forEach(x => x.setAttribute("aria-pressed", st.ants.includes(x.dataset.ant) ? "true" : "false"));
  for (const a of (S.meta ? S.meta.antennas : [])) {
    if (isEval && a !== st.ants[0]) continue;
    const ai = antInfo(a);
    const b = h("button", { type: "button", class: "ant", "data-ant": a, "aria-pressed": st.ants.includes(a) ? "true" : "false", disabled: isEval || null, title: ai.blurb,
      onclick: () => {
        if (st.multi) {
          if (st.ants.includes(a)) { if (st.ants.length > 1) st.ants = st.ants.filter(x => x !== a); }
          else st.ants = st.ants.concat([a]);
        } else st.ants = [a];
        paintAnts(); upd(); } });
    const ic = Charts.svgEl("svg", { viewBox: "0 0 60 40", "aria-hidden": "true" }); ic.innerHTML = ANT_ICON[a] || ANT_ICON.offset;
    b.append(ic, h("b", null, ai.label), h("span", null, ai.tagline || ai.blurb));
    antGrid.appendChild(b);
  }
  const tradeName = () => { const t = new Date(); return `trade_${t.getFullYear()}-${String(t.getMonth() + 1).padStart(2, "0")}-${String(t.getDate()).padStart(2, "0")}`; };
  const allBtn = h("button", { type: "button", class: "btn sm hidden", onclick: () => { st.ants = (S.meta ? S.meta.antennas : []).slice(); paintAnts(); upd(); } }, "All types");
  const multiChk = isEval ? null : h("div", { class: "flex" }, h("label", { class: "check" }, h("input", { type: "checkbox", id: "f-multi", onchange: (e) => {
    st.multi = e.target.checked; if (!st.multi) st.ants = st.ants.slice(0, 1);
    const si = document.getElementById("f-study");                    // several types belong together: give them a study
    if (st.multi && si && !si.value.trim()) si.value = tradeName();
    allBtn.classList.toggle("hidden", !st.multi); paintAnts(); upd(); } }),
    "Run the same study for several antenna types (one run per selected type, saved in one study)"), allBtn);
  const dk = sp.dish_candidates_m || [0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.4, 1.6];
  st.dishList = isRegular(dk) && dk.length > 4 ? "sweep" : "list";
  const dishSweepBox = h("div", { class: "row three" }, fld("From", num("f-dk0", dk[0], "m", { min: 0 })), fld("To", num("f-dk1", dk[dk.length - 1], "m", { min: 0 })),
    fld("Step", num("f-dks", dk.length > 1 ? +(dk[1] - dk[0]).toFixed(4) : 0.1, "m", { min: 0 })));
  const dishListBox = h("div", null, fld("Candidate dish diameters", h("input", { class: "input", id: "f-dishes", value: dk.join(", ") })));
  const dishPreview = h("div", { class: "chips", "aria-live": "polite" });
  const dishAuto = h("div", { class: "stack gap-8" },
    h("div", { class: "flex" }, seg("Dish candidate input", [["list", "List"], ["sweep", "Sweep"]], st.dishList, (v) => { st.dishList = v; upd(); }),
      h("span", { class: "hint", id: "f-dishes-hint" }, "")),
    dishListBox, dishSweepBox, dishPreview);
  const dishFixed = h("div", null, fld(h("span", { id: "f-dish-lab" }, "Dish diameter"), num("f-dish", sp.dish_diameter_m || 1.0, "m", { min: LIM.min_dish_m, disabled: isEval || null }), isEval ? "fixed by the design" : null));
  const fanBox = h("div", { class: "subsec" },
    fld("Aperture aspect ratios", h("input", { class: "input", id: "f-aspects", value: (sp.fanbeam_aspects || [1, 1.5, 2, 3, 4, 6, 8]).join(", ") }),
      `long / short aperture side, 1–10, comma separated (at most ${LL.fanbeam_aspects}); the feed search tries each. For this type the dish diameter is the LONG aperture side.`, "fanbeam"),
    h("div", { class: "callout note" }, svgIcon(IC.info, 18), h("div", null, h("b", null, "Feed: "),
      "an idealised elliptical-beam CP feed (cos^q per plane). The result states the beamwidths and gain it needs — its physical design is not done by this tool, so this type has no horn options.")));
  const hornTypeSeg = seg("Horn type", [["conical", "Conical (TE11)"], ["dual_mode", "Dual-mode (Potter TE11 + TM11)"]], st.hornType, (v) => { st.hornType = v; upd(); });
  const hornBox = h("div", { class: "stack gap-8" },
    h("div", { class: "flex" }, h("label", { class: "check" }, h("input", { type: "checkbox", id: "f-hornsearch", checked: (sp.horn_search ?? true) || null }),
      "Optimise the horn for this design (smooth wall: feed half-angle, edge taper and flare searched for the best result)"), info("horn_search")),
    h("div", { class: "flex" }, h("span", { class: "hint" }, "Horn type"), hornTypeSeg, info("dual_mode_horn")),
    h("div", { class: "row" },
      fld("Max horn aperture", num("f-hornap", sp.max_horn_aperture_m ? +(sp.max_horn_aperture_m * 1000).toFixed(1) : "", "mm", { min: 10, placeholder: "8 λ" }), "aperture diameter limit"),
      fld("Max horn flare length", num("f-hornmax", sp.max_horn_length_m ? +(sp.max_horn_length_m * 1000).toFixed(1) : "", "mm", { min: 20, placeholder: "25 λ" }), "flare length limit")),
    h("div", null, fld("Flare phase errors S", h("input", { class: "input", id: "f-hornS", value: (sp.horn_S || [0.08, 0.12, 0.2]).join(", ") }),
      "comma separated, 0–0.4. S = a²/(2λR): larger S = shorter, wider-flared horn (≈ 0.375 is the optimum-gain horn)")));
  // offset duals: Granet (2002) parameters as design limits (envelope and clearances below the dish's lower edge)
  const optM = (id, v, ph) => num(id, v != null ? +(+v).toFixed(3) : "", "m", { min: 0, step: "any", placeholder: ph });
  const offBox = h("div", { class: "subsec" },
    h("div", { class: "flex" }, h("b", null, "Offset dual-reflector limits"), h("span", { class: "hint" }, "optional — Granet (2002) parameters; geometries outside them are skipped"), info("granet")),
    h("div", { class: "row" },
      fld("Max length Lt", optM("f-maxL", sp.max_length_m, "none"), "reflector envelope along the main axis"),
      fld("Max height Ht", optM("f-maxH", sp.max_height_m, "none"), "envelope across it, in the offset plane")),
    h("div", { class: "row" },
      fld("Min feed clearance d f–mr", optM("f-minF", sp.min_feed_clearance_m, "none"), "feed phase centre below the dish's lower edge"),
      fld("Min sub clearance d sr–mr", optM("f-minS", sp.min_sub_clearance_m, "none"), "sub rim below the dish's lower edge")));
  const tauBox = h("div", { class: "hint", "aria-live": "polite" });
  const dishSizeSeg = isEval ? null : seg("Dish sizing", [["auto", "Auto-size dish"], ["fixed", "Fixed dish"]], st.dishMode, (v) => { st.dishMode = v; upd(); });
  const secAnt = h("fieldset", { class: "sec" }, h("legend", null, h("span", { class: "n" }, "4"), isEval ? "Antenna (fixed)" : "Antenna"),
    multiChk, antGrid, dishSizeSeg, dishAuto, dishFixed, tauBox, fanBox, hornBox, offBox);

  // --- 5 save
  const studies = [...new Set(S.designs.map(x => x.id.split("/")).filter(p => p[0] === "designs" && p.length > 2 && p[1] !== "gui_runs").map(p => p[1]))].sort();
  const baseStudy = base && base.__meta && base.__meta.group_kind === "study" ? base.__meta.group : null;
  const studyList = h("datalist", { id: "f-study-list" }, (baseStudy ? [baseStudy] : []).concat(studies.filter(x => x !== baseStudy)).map(x => h("option", { value: x })));
  const studyHint = h("span", { id: "f-study-note" }, "");
  const secSave = h("fieldset", { class: "sec" }, h("legend", null, h("span", { class: "n" }, "5"), "Save as"),
    h("div", { class: "row" },
      fld("Study", h("input", { class: "input", id: "f-study", list: "f-study-list", value: baseStudy || "", placeholder: "optional — groups runs in the library", autocomplete: "off", maxlength: 80 }), studyHint),
      fld("Name", h("input", { class: "input", id: "f-label", value: "", maxlength: 120, placeholder: isEval ? "optional — default: type · re-evaluated · rectenna · time" : "optional — default: type · power or goal · rectenna · ranges" }))),
    studyList);

  // --- advanced
  // per-case sub-reflector (focus) setting search, Spec.settings_search (designer.py applies it to the finalists)
  const SEARCH_NOTE = { coarse: "the designer's grid of sub moves (fastest; the reference results)",
    refine: "pattern search from the best grid point of each case (slower; can find less power between grid points)",
    dense: "fine scan of every sub-move axis, then a pattern search (slowest; finds narrow valleys the grid misses)",
    global: "sample of the whole sub-move box plus the previous range's best move, then a local polish (finds valleys in any direction; faster than dense)" };
  const searchSel = h("select", { class: "input", id: "f-search" }, Object.keys(SEARCH_NOTE).map(k =>
    h("option", { value: k, selected: (sp.settings_search || "coarse") === k || null }, k)));
  // robust focus settings, Spec.settings_objective / robust_delta_db (core.robust_operating, search.robust_power)
  const ROBUST_NOTE = { rank: "least power per case (knife edge: the target holds only at exactly that power)",
    robust: "least power that still holds the target for any ±δ level error (power, gain, atmosphere); the operating power becomes that robust power",
    margin: "most margin whose robust power fits the power limit (the source power above)" };
  const ROBUST_LABEL = { rank: "least power (knife edge)", robust: "robust ±δ dB", margin: "most margin within the power limit" };
  const robustSel = h("select", { class: "input", id: "f-robust", onchange: () => {
    if (val("f-robust") !== "rank" && val("f-search") === "coarse") { searchSel.value = "dense"; toast("Robust settings need a finer focus search: set to dense"); }
    upd(); } }, Object.keys(ROBUST_NOTE).map(k =>
    h("option", { value: k, selected: (sp.settings_objective || "rank") === k || null }, ROBUST_LABEL[k])));
  // physics options (Spec, None = automatic). The horn input guide is entered as a DIAMETER (WC175: 44.418 mm), stored as a radius.
  const optNum = (id, v, unit) => num(id, v != null ? +(+v).toPrecision(6) : "", unit, { min: 0, step: "any", placeholder: "auto" });
  const secAdv = h("details", { class: "adv" }, h("summary", null, "Advanced: losses, struts, surface, focus search, physics options, compute, note"),
    h("div", { class: "stack gap-10" },
      h("div", { class: "row three" },
        fld("Struts", num("f-struts", sp.strut_count ?? 3, "", { min: 0, step: 1 }), "centre-fed designs", "struts"),
        fld("Strut diameter", num("f-strutd", +(1000 * (sp.strut_diameter_m ?? 0.01)).toFixed(2), "mm", { min: 0 })),
        fld("Horn ohmic loss", num("f-ohm", sp.horn_ohmic_db ?? 0.03, "dB", { min: 0 }))),
      h("div", { class: "row three" },
        fld("Main surface rms", num("f-sm", +(1000 * (sp.surface_rms_main_m ?? 5e-4)).toFixed(3), "mm", { min: 0 }), null, "surface"),
        fld("Sub surface rms", num("f-ss", +(1000 * (sp.surface_rms_sub_m ?? 3e-4)).toFixed(3), "mm", { min: 0 })),
        h("label", { class: "check", style: { alignSelf: "end", paddingBottom: "8px" } }, h("input", { type: "checkbox", id: "f-snorm", checked: sp.surface_rms_is_normal || null }), "rms is normal to surface (Table 8-7)")),
      isEval ? null : h("div", { class: "row three" },
        fld("Coverage tolerance", num("f-tol", sp.coverage_tolerance_pct ?? 2, "pts", { min: 0 }), "auto sizing, best-coverage goal"),
        fld("Power tolerance", num("f-ptol", sp.power_tolerance_pct ?? 5, "%", { min: 0 }), "auto sizing, least-power goal"),
        fld("Worker processes", num("f-workers", Math.min(4, (S.meta && S.meta.cpu) || 1), "", { min: 1, max: (S.meta && S.meta.cpu) || 1, step: 1 }), "parallel search")),
      h("div", { class: "row" },
        fld("Focus-setting search", searchSel, h("span", { id: "f-search-note" }, ""), "focus"), h("span")),
      h("div", { class: "row" },
        fld("Focus settings optimise", robustSel, h("span", { id: "f-robust-note" }, ""), "robust"),
        fld("Robust level error ±δ", num("f-rdelta", sp.robust_delta_db ?? 0.25, "dB", { min: 0, max: 3, step: 0.05 }), "robust / margin: the common level error each case must absorb")),
      isEval ? null : h("div", { class: "row three" },
        fld("Horn input guide Ø", optNum("f-hornin", sp.horn_input_radius_m != null ? 2000 * sp.horn_input_radius_m : null, "mm"), "throat guide diameter, e.g. 44.418 (WC175); empty = automatic"),
        fld("Main dish f/D", optNum("f-mainfd", sp.main_f_over_d, ""), "centre-fed duals; empty = automatic"),
        fld("Sub diameter", optNum("f-subd", sp.sub_diameter_m, "m"), "centre-fed duals; empty = automatic")),
      fld("Note", h("input", { class: "input", id: "f-note", placeholder: "optional", maxlength: 2000 }))));

  const errBox = h("div", { class: "err-text", "aria-live": "polite" });
  const est = h("span", { class: "left" });
  const runBtn = h("button", { class: "btn primary", type: "button", onclick: submit }, isEval ? "Re-evaluate" : "Run design");
  const body = h("div", null,
    isEval ? h("div", { class: "callout note mb-14" }, svgIcon(IC.info, 18),
      h("div", null, "Keeps the antenna (dish ", dishText(base), " m, same horn and subreflector choice) and recomputes focus settings, source power and rectenna coverage for the inputs below. ",
        "The geometry is rebuilt with the current physics; ", base.choice ? "it should match this file." : h("b", null, "this older file did not store its design choice, so default choices are used — any changed dimensions are listed in the result's warnings."))) : null,
    secSource, secRange, secRect, secAnt, secSave, secAdv);
  let initial = null;
  const snapshot = () => JSON.stringify(collect().spec) + st.ants.join() + val("f-label") + val("f-note") + val("f-study");
  modal({ title: isEval ? "Re-evaluate design" : "New design", sub: isEval ? base.__label : "Inputs → sizing search → HFSS parameters and rectenna performance",
    body, foot: [est, errBox, h("button", { class: "btn", onclick: () => closeModal() }, "Cancel"), runBtn],
    isDirty: () => initial !== null && snapshot() !== initial });

  function val(id) { const e = document.getElementById(id); return e ? e.value : ""; }
  /* the control values of the form, for formToSpec */
  function readForm() {
    const values = {}, checked = {};
    for (const e of document.querySelectorAll("input, select, textarea")) if (e.id) { if (e.type === "checkbox") checked[e.id] = e.checked; else values[e.id] = e.value; }
    return { values, checked };
  }
  const formCtx = { isEval, base, baseSpec, sp, LIM, LL, catalogue: S.meta.catalogue || [] };
  /* spec + validation from the form; shows each field's message (and clears the ones that no longer apply) */
  function collect() {
    const res = formToSpec(readForm(), st, formCtx);
    for (const [id, bad] of res.marks) {
      const e = document.getElementById(id);
      if (!e) continue;
      e.classList.toggle("invalid", !!bad);
      e.setAttribute("aria-invalid", bad ? "true" : "false");
      const box = e.closest(".field"), fe = box && box.querySelector(".field-err");
      if (fe) fe.textContent = bad || "";
    }
    return res;
  }
  function upd() {
    distSweep.classList.toggle("hidden", st.distMode !== "sweep");
    distList.classList.toggle("hidden", st.distMode !== "list");
    rangeBox.classList.toggle("hidden", st.geo === "slant");
    slantBox.classList.toggle("hidden", st.geo !== "slant");
    altOffBox.classList.toggle("hidden", st.slantMode !== "altoff");
    envBox.classList.toggle("hidden", st.slantMode !== "envelope");
    $("#f-search-note").textContent = SEARCH_NOTE[val("f-search")] || "";
    $("#f-robust-note").textContent = ROBUST_NOTE[val("f-robust")] || "";
    { const rd = document.getElementById("f-rdelta"); if (rd) rd.disabled = val("f-robust") === "rank"; }
    mpBox.classList.toggle("hidden", st.geo === "slant");
    const mpOn = !!(document.getElementById("f-mp") || {}).checked;
    const custom = val("f-ground") === "custom";
    mpFields.classList.toggle("hidden", !mpOn);
    for (const id of ["f-eps-box", "f-sig-box"]) { const e = document.getElementById(id); if (e) e.classList.toggle("hidden", !custom); }
    if (!custom) { const g = GROUNDS[val("f-ground")]; if (g) { document.getElementById("f-eps").value = g[0]; document.getElementById("f-sig").value = g[1]; } }
    if (!dims.children.length || dims.dataset.shape !== st.shape) {
      dims.dataset.shape = st.shape;
      dims.replaceChildren(
        fld(st.shape === "circle" ? "Diameter" : st.shape === "rectangle" ? "Width (x, offset / elevation plane)" : "Side", wIn),
        st.shape === "rectangle" ? fld("Height (y)", hIn) : h("span"));
    }
    dims.classList.toggle("hidden", st.shape === "panels");
    panelBox.classList.toggle("hidden", st.shape !== "panels");
    { const pb = shapeSeg.querySelector('[data-v="panels"]'); if (pb) pb.classList.toggle("hidden", st.geo !== "slant"); }
    polHint.textContent = POL_HINT[val("f-pol")] || "";
    {   // ground reflection: what the chosen vertical axis means for this rectenna
      const w0 = +val("f-rw"), h0 = st.shape === "rectangle" ? +val("f-rh") : w0, ext = st.vaxis === "x" || st.shape !== "rectangle" ? w0 : h0, hc = +val("f-rxh");
      const ex = document.getElementById("f-rxh-ext");
      if (ex) ex.textContent = ext > 0 && hc > 0 ? `vertical extent ${fmt(ext, 2)} m (${st.vaxis === "x" ? "width x" : "height y"}), centre ${fmt(hc, 2)} m → lower edge ${fmt(hc - ext / 2, 2)} m above the ground`
        : "must exceed half the rectenna along the vertical";
    }
    const fan = st.ants.includes("offset_fanbeam"), horns = st.ants.some(a => a !== "offset_fanbeam");
    dishAuto.classList.toggle("hidden", st.dishMode !== "auto" || isEval);
    dishFixed.classList.toggle("hidden", st.dishMode !== "fixed");
    dishListBox.classList.toggle("hidden", st.dishList !== "list");
    dishSweepBox.classList.toggle("hidden", st.dishList !== "sweep");
    fanBox.classList.toggle("hidden", !fan || isEval);
    hornBox.classList.toggle("hidden", isEval || !horns);
    offBox.classList.toggle("hidden", isEval || !st.ants.some(a => a === "offset_gregorian" || a === "offset_cassegrain"));
    const hsOn = !!(document.getElementById("f-hornsearch") || {}).checked;
    for (const id of ["f-hornap", "f-hornmax", "f-hornS"]) { const e = document.getElementById(id); if (e) e.disabled = !hsOn; }
    const dl = document.getElementById("f-dish-lab");
    if (dl) dl.textContent = fan && !horns ? "Dish size (long aperture side)" : fan ? "Dish diameter (fan-beam: long side)" : "Dish diameter";
    const mp = st.objective === "min_power";
    $("#f-target-box").classList.toggle("hidden", !mp);
    $("#f-power-lab").textContent = mp ? "Power cap (optional)" : "Source power";
    const dh = $("#f-dishes-hint");
    if (dh) dh.textContent = `m, ${LIM.min_dish_m}–${LIM.max_dish_m}, at most ${LL.dish_candidates_m}${fan ? " (fan-beam: long side)" : ""}. ` + (mp
      ? "The smallest dish within the power tolerance of the least power is chosen."
      : "The smallest dish within the tolerance of the best coverage is chosen.");
    const { spec, errs, ds } = collect();
    const pw = parsePower(val("f-power"));
    powerIn.placeholder = mp ? "no limit" : "e.g. 200, 50k, 1.5M";
    $("#f-power-hint").textContent = mp ? (val("f-power").trim() === "" ? "optional cap — empty = no limit; the result gives the power needed" : `cap ${isFinite(pw) && pw > 0 ? "= " + fmtPower(pw) : ""} — the result gives the power needed`)
      : (isFinite(pw) && pw > 0 ? `= ${fmtPower(pw)} · ` : "") + "amplifier rating (k, M, G accepted)";
    $("#f-goal-hint").textContent = mp ? `finds the least source power (and dish) that keeps ≥ ${fmt(+val("f-target") || 90, 0)} % of the rectenna in band at every ${st.geo === "slant" ? "case" : "distance"}`
      : "finds the dish and focus settings that put the most of the rectenna in band at this power";
    if (st.geo === "slant") distPreview.replaceChildren(h("span", { class: "badge num" }, `${ds.length} case${ds.length === 1 ? "" : "s"}`),
      h("span", { class: "hint" }, ds.length ? `slant ranges ${fmtDist(Math.min(...ds))} – ${fmtDist(Math.max(...ds))}` : ""));
    else distPreview.replaceChildren(...ds.slice(0, 24).map(v => h("span", { class: "badge num" }, (v >= KM_SWITCH_M ? +(v / 1e3).toFixed(3) + " km" : v + " m"))), ds.length > 24 ? h("span", { class: "hint" }, `+${ds.length - 24} more`) : "");
    const cands = spec.dish_candidates_m || [];
    dishPreview.replaceChildren(...(st.dishMode === "auto" && !isEval ? [h("span", { class: "hint" }, `${cands.length} candidate${cands.length === 1 ? "" : "s"}:`)].concat(cands.slice(0, 25).map(v => h("span", { class: "badge num" }, v + " m"))) : []));
    const area = areaOf(spec);
    rectArea.textContent = isFinite(area) && area > 0 ? `area ${area.toFixed(3)} m²` : "area —";
    const sf = studyFolder(val("f-study"));
    studyHint.textContent = sf ? `saved to designs/${sf}/<antenna>` : "empty: saved to designs/gui_runs/ (My designs)";
    const dishes = isEval ? [base.dish_diameter_m] : st.dishMode === "auto" ? (spec.dish_candidates_m || []) : [spec.dish_diameter_m];
    const fl = errs.length ? [] : dishes.filter(D => D > 0).map(D => [D, tauFloor(spec, D)]).filter(x => isFinite(x[1]));
    if (!fl.length) tauBox.replaceChildren();
    else {
      const lo = Math.min(...fl.map(x => x[1]));
      const short = spec.power_w < lo;
      const loD = fl.find(x => x[1] === lo)[0];
      tauBox.replaceChildren(h("b", null, "τ floor: "), `least source power any aperture could use for ${mp ? fmt(spec.coverage_target_pct ?? 90, 0) + " % of the rectenna" : "the full rectenna"} at ≥ ${fmt(spec.s_lo, 0)} W/m² in the worst case — `,
        fl.length > 1 ? `${fmtPower(lo)} with the ${fmt(loD, 2)} m candidate (the largest; smaller dishes need more)` : `${fmtPower(lo)} for the ${fmt(loD, 2)} m dish`,
        fan ? " (fan-beam: for a circular aperture of the long side; the elongated aperture has less area, so its own floor is higher)" : "",
        spec.multipath ? " · indicative: the bound is for free space, not the ground reflection" : "", " ", info("tau"),
        !isEval && st.dishMode === "auto" ? h("span", null, " ", h("button", { type: "button", class: "btn sm", title: "Fill the candidate list from the τ floor", onclick: () => suggestDishes(spec) }, "Suggest dish range")) : "",
        short ? h("div", { class: "tau-warn" }, svgIcon(IC.warn, 14),
          mp ? h("span", null, `The ${fmtPower(spec.power_w)} power cap is below the floor for every dish (least ${fmtPower(lo)}): the search cannot reach the target. `,
                 h("button", { type: "button", class: "btn sm", onclick: () => { powerIn.value = ""; upd(); } }, "Remove the cap"))
             : h("span", null, `The ${fmtPower(spec.power_w)} source is below the floor for every dish (least ${fmtPower(lo)}): full coverage is impossible.`)) : "");
    }
    const per = st.ants.map(a => estimateSecs({ ...spec, antenna: a }, a, ds.length, isEval));
    const runs = st.ants.length, tot = runs > 1 ? Math.max(Math.max(...per), per.reduce((x, y) => x + y, 0) / 2) : per[0];   // 2 run at a time
    est.textContent = errs.length ? "" : `${runs > 1 ? runs + " runs (2 at a time) · " : ""}rough run time ≈ ${fmtSecs(tot)}${runs > 1 ? " in total" : ""}`;
    est.title = "Calibrated on this library's past runs of the same antenna type (median time per search candidate per case)";
    runBtn.textContent = isEval ? "Re-evaluate" : runs > 1 ? `Run ${runs} designs` : "Run design";
    errBox.textContent = errs.length ? `${errs.length} field${errs.length > 1 ? "s need" : " needs"} attention` : "";
  }
  body.addEventListener("input", upd);
  body.addEventListener("change", upd);
  upd();
  initial = snapshot();

  /* candidate dishes from the τ floor: best coverage -> around the dish whose floor equals the power rating;
     least power -> around τ = 1 at the longest range (where more aperture stops paying off quickly) */
  function suggestDishes(spec) {
    const floorAt = (D) => tauFloor(spec, D);
    let Dc;
    if (spec.sizing_objective === "min_power") {
      const lam = 2.99792458e8 / spec.freq_hz;
      const A = areaOf(spec);
      const Rm = Math.max(...(spec.geometry === "slant" ? slantCases(spec).map(k => k.R) : spec.distances_m));
      Dc = Math.sqrt(4 / Math.PI * Math.pow(lam * Rm, 2) / A);
    } else {
      let lo = LIM.min_dish_m, hi = LIM.max_dish_m;
      if (floorAt(hi) > spec.power_w) Dc = hi; else if (floorAt(lo) <= spec.power_w) Dc = lo;
      else { for (let k = 0; k < 50; k++) { const m = Math.sqrt(lo * hi); if (floorAt(m) > spec.power_w) lo = m; else hi = m; } Dc = hi; }
    }
    const [f0, f1] = spec.sizing_objective === "min_power" ? [0.5, 2.5] : [0.8, 2.5];
    const nice = (x) => { const e = Math.pow(10, Math.floor(Math.log10(x)) - 1); return +(Math.round(x / e) * e).toPrecision(2); };
    const vals = [...new Set(Array.from({ length: 9 }, (_, k) => nice(Math.min(LIM.max_dish_m, Math.max(LIM.min_dish_m, Dc * f0 * Math.pow(f1 / f0, k / 8))))))];
    st.dishList = "list"; document.getElementById("f-dishes").value = vals.join(", ");
    $$('.seg[aria-label="Dish candidate input"] button', body).forEach(b => b.setAttribute("aria-pressed", b.dataset.v === "list" ? "true" : "false"));
    upd(); toast(`Dish candidates ${vals[0]}–${vals[vals.length - 1]} m from the τ floor`);
  }
  function revealFirstError(errs) {
    const el = errs.map(e => document.getElementById(e.id)).find(Boolean);
    if (!el) return;
    const det = el.closest("details");
    if (det && !det.open) det.open = true;
    el.scrollIntoView({ block: "center", behavior: "smooth" });
    setTimeout(() => el.focus({ preventScroll: true }), 50);
  }
  async function submit() {
    if (st.busy) return;
    const { spec, errs } = collect();
    if (errs.length) { errBox.textContent = `${errs.length > 1 ? errs.length + " fields need attention — " : ""}${errs[0].msg}`; revealFirstError(errs); return; }
    st.busy = true; runBtn.disabled = true;
    const label = val("f-label").trim(), note = val("f-note"), study = val("f-study").trim();
    const started = [], nC = (spec.geometry === "slant" ? slantCases(spec).length : (spec.distances_m || []).length) || 1;
    try {
      if (isEval) started.push(Object.assign((await api("/api/evaluate", { id: base.__id, overrides: spec, label, note, study })).job, { est: estimateSecs(spec, spec.antenna, nC, true), study }));
      else {
        for (const a of st.ants) {
          // one type: your name; several: your name + type, or the server's default label (type · goal · rectenna · cases)
          const lab = st.ants.length > 1 ? (label ? `${label} · ${antInfo(a).short}` : "") : label;
          started.push(Object.assign((await api("/api/run", { spec: { ...spec, antenna: a }, label: lab, note, study })).job, { est: estimateSecs({ ...spec, antenna: a }, a, nC, false), study }));
        }
      }
      closeModal(true);
      started.forEach(addJob);
      toast(isEval ? "Re-evaluation started" : started.length > 1 ? `${started.length} designs queued — progress is in the sidebar` : "Design started — progress is in the sidebar");
    } catch (e) {
      if (!started.length) { errBox.textContent = e.message; st.busy = false; runBtn.disabled = false; return; }
      // some runs already started: close the form (re-submitting would duplicate them) and say what failed
      closeModal(true);
      started.forEach(addJob);
      toast(`${started.length} of ${isEval ? 1 : st.ants.length} runs started; the next one failed: ${e.message}`, 8000);
    }
  }
}
