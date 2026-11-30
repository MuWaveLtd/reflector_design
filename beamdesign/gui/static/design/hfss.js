/* design/hfss.js */
import { url } from "../api.js";
import { redrawKeepScroll } from "../app.js";
import { info } from "../eqref.js";
import { IC, copyBtn, copyText, h, svgIcon } from "../util/dom.js";
import { asciiText, caseLabel, fmt, fmtPower, fmtW, minus, prettyNodes, prettyText } from "../util/format.js";
import { SETTING_LABELS, isLen, prettyKey, showVal, unitSeg } from "./overview.js";

// ---------- HFSS tab
export function tabHfss(c, d) {
  const hf = d.hfss || {}, rows = d.operating || [], nf = d.near_field_setup;
  c.appendChild(h("div", { class: "callout note mb-14" }, svgIcon(IC.info, 18), h("div", null,
    h("div", { class: "flex", style: { marginBottom: "4px" } }, h("b", null, "Units"), unitSeg(() => redrawKeepScroll()), h("span", { class: "hint" }, "applies to the geometry, horn and Toolkit tables")),
    "Set the HFSS model units to ", h("b", null, "mm"), ". Variables are listed with their units (paste as shown). _t / _u ranges are always in mm because the expressions use _t*1mm. ",
    "Per-distance settings and set-up coordinates are always in mm.")));
  if (d.spec.antenna === "offset" && d.geometry && d.geometry.aim_correction)
    c.appendChild(h("div", { class: "callout warn mb-14" }, svgIcon(IC.warn, 18), h("div", null, h("b", null, "CP squint (Eq. 8-48): "), prettyNodes(d.geometry.aim_correction), " ", info("squint"))));
  if (d.toolkit) {
    const tk = h("div", { class: "panel mb-16" }, h("div", { class: "panel-title" }, "Ansys Antenna Toolkit inputs", info("cassegrain"),
      h("span", { class: "r" }, copyBtn(() => Object.entries(d.toolkit).map(([k, v]) => asciiText(`${prettyKey(k)}\t${showVal(v, k, true)}`)).join("\n"), "Copy all", "Toolkit inputs"))));
    tk.appendChild(h("div", { class: "kpis mb-0" }, Object.entries(d.toolkit).map(([k, v]) =>
      h("div", { class: "kpi" }, h("div", { class: "k" }, prettyKey(k)), h("div", { class: "v num fs-20" }, showVal(v, k))))));
    if (d.toolkit_checks) {
      const tc = d.toolkit_checks;
      tk.appendChild(h("h4", { style: { margin: "14px 0 6px" } }, "The Toolkit should then produce"));
      const dl = h("dl", { class: "kv" });
      for (const [k, v] of Object.entries(tc)) if (k !== "note") dl.append(h("dt", null, prettyKey(k)), h("dd", null, showVal(v, k)));
      tk.appendChild(dl);
      if (tc.note) tk.appendChild(h("p", { class: "hint mb-0" }, prettyNodes(tc.note)));
    }
    c.appendChild(tk);
  }
  const g = h("div", { class: "grid g2" });
  const vp = h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Design variables", h("span", { class: "r" },
    copyBtn(() => (hf.variables || []).map(v => `${v[0]}\t${v[1]}`).join("\n"), "Copy all", "Variables"),
    h("a", { class: "btn sm", href: url("/api/file", { id: d.__id, name: "hfss_variables.csv", download: 1 }) }, svgIcon(IC.dl, 14), "CSV"))));
  vp.appendChild(h("p", { class: "desc" }, "Add in Design Properties in this order (later expressions reference earlier ones)."));
  const tb = h("table", { class: "t" }, h("thead", null, h("tr", null, h("th", null, "Name"), h("th", null, "Value"), h("th", null, "Meaning"), h("th"))));
  const tbody = h("tbody");
  for (const [n, val, m] of hf.variables || []) tbody.appendChild(h("tr", null, h("td", null, h("code", null, n)), h("td", null, h("code", null, val)), h("td", null, prettyNodes(m)),
    h("td", null, h("button", { class: "btn ghost sm icon-btn", title: "Copy the value of " + n, "aria-label": "Copy " + n, onclick: () => copyText(val, `${n} = ${val}`) }, svgIcon(IC.copy, 13)))));
  tb.appendChild(tbody); vp.appendChild(h("div", { class: "table-wrap" }, tb));
  const tabulated = (hf.curves || []).length && (hf.curves || []).every(cv => Array.isArray(cv.points_mm));
  const cp = h("div", { class: "panel" }, h("div", { class: "panel-title" }, tabulated ? "Reflector profiles (tabulated, shaped)" : "Equation-based curves / surfaces",
    tabulated ? info("shaped_dual") : null));
  cp.appendChild(h("p", { class: "desc" }, tabulated
    ? "Shaped surfaces have no closed form: draw a spline through each (r, z) profile (always in mm) and sweep it 360° about Z."
    : "HFSS converts each variable to model units before evaluating, so _t*1mm makes _t a length in mm in any model unit."));
  for (const cv of hf.curves || []) {
    if (Array.isArray(cv.points_mm)) { cp.appendChild(profileCurve(cv, d)); continue; }
    const lines = "u_start" in cv
      ? [`X(_u,_v) = ${cv.X}`, `Y(_u,_v) = ${cv.Y}`, `Z(_u,_v) = ${cv.Z}`, `_u: ${cv.u_start} -> ${cv.u_end}    _v: ${cv.v_start} -> ${cv.v_end}`]
      : [`X(_t) = ${cv.X}`, `Y(_t) = ${cv.Y}`, `Z(_t) = ${cv.Z}`, `_t: ${cv.t_start} -> ${cv.t_end}`];
    cp.appendChild(h("div", { class: "mb-14" }, h("b", null, cv.name),
      h("div", { class: "codebox", style: { marginTop: "6px" } }, h("pre", { class: "code", style: { whiteSpace: "pre", overflowX: "auto", paddingRight: "80px" } }, lines.join("\n")), h("span", { class: "copy" }, copyBtn(lines.join("\n"), "Copy", cv.name))),
      h("div", { class: "hint mt-4" }, prettyText(`${cv.t_meaning}; sweep: ${cv.sweep}`), cv.helpers ? ` · helpers: ${cv.helpers}` : "", cv.structure ? ` · structure (reference only): ${cv.structure}` : ""),
      cv.end_points ? h("div", { class: "hint", style: { marginTop: "2px" } }, h("b", null, "Check points (mm): "),
        cv.end_points.map(p => `(${p.map(v => (+v).toFixed(2)).join(", ")})`).join("  "), cv.end_note ? ` — ${cv.end_note}` : " — at the start and end of the parameter range") : null));
  }
  g.append(vp, cp); c.appendChild(g);
  const g2 = h("div", { class: "grid g2 mt" });
  const hk = (d.horn || {}).kind === "elliptical_feed" ? "feed" : (d.horn || {}).type === "dual_mode" ? "dual" : "conical";
  const hp = h("div", { class: "panel" }, h("div", { class: "panel-title" },
    hk === "feed" ? "Feed requirements (elliptical-beam CP feed)" : hk === "dual" ? "Horn (dual-mode Potter, TE11 + TM11)" : "Horn (smooth-wall conical TE11)",
    info(hk === "feed" ? "fanbeam" : hk === "dual" ? "dual_mode_horn" : "horn_geom")));
  if (hk === "feed") hp.appendChild(h("div", { class: "callout warn mb-10" }, svgIcon(IC.warn, 18),
    h("div", null, h("b", null, "Feed not designed by this tool: "), "these are the pattern, gain and taper the model assumed. Import or build a CP feed that meets them, with its phase centre at the focus.")));
  hp.appendChild(kvTable(d.horn || {}));
  hp.appendChild(h("h4", { style: { margin: "14px 0 6px" } }, "Build and excitation steps"));
  hp.appendChild(h("ol", { style: { margin: 0, paddingLeft: "20px" } }, (hf.horn_build || []).map(s => h("li", { style: { marginBottom: "5px" } }, prettyNodes(s)))));
  hp.appendChild(h("div", { class: "callout note mt" }, svgIcon(IC.info, 18), h("div", null, h("b", null, "Polarisation: "), prettyText(hf.polarisation) || "—")));
  const gp = h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Geometry", h("span", { class: "r" }, copyBtn(() => Object.entries(d.geometry || {}).map(([k, v]) => asciiText(`${prettyKey(k)}\t${showVal(v, k, true)}`)).join("\n"), "Copy", "Geometry"))));
  gp.appendChild(kvTable(d.geometry || {}));
  g2.append(hp, gp); c.appendChild(g2);
  // per-distance set-up
  const slantH = rows.some(r => r.altitude_m != null);
  const np = h("div", { class: "panel mt" }, h("div", { class: "panel-title" }, slantH ? "Simulation set-up per case" : "Simulation set-up per distance", info("nearfield"),
    h("span", { class: "r" }, copyBtn(() => setupRows(true).map(r => asciiText(r.join("\t"))).join("\n"), "Copy table", "Set-up table"))));
  const settingKeys = Object.keys(SETTING_LABELS).filter(k => rows.length && k in rows[0]);
  const hasNF = rows.length && "nf_z_mm" in rows[0];
  const horn = (r) => r.horn_W ?? r.source_W * Math.pow(10, -d.spec.line_loss_db / 10);
  /* raw = true: plain numbers (W) for copying; otherwise readable powers (W / kW / MW) */
  function setupRows(raw) {
    const P = raw ? fmtW : fmtPower, u = raw ? " (W)" : "", F = raw ? fmt : (v, dd) => minus(fmt(v, dd));
    const head = (slantH ? ["Case", "Slant range (m)"] : ["Distance (m)"]).concat(settingKeys.map(k => SETTING_LABELS[k]), [`Source${u}`, `Port total${u}`, `Each mode${u}`])
      .concat(hasNF ? ["NF centre x (mm)", "NF centre y (mm)", "NF centre z (mm)"] : []);
    return [head].concat(rows.map(r => (slantH ? [caseLabel(r), fmt(r.range_m, 1)] : [fmt(r.range_m, 1)]).concat(settingKeys.map(k => F(r[k], 2)), [P(r.source_W), P(horn(r)), P(horn(r) / 2)])
      .concat(hasNF ? [F(r.nf_x_mm, 1), F(r.nf_y_mm, 1), F(r.nf_z_mm, 1)] : [])));
  }
  np.appendChild(h("ul", { class: "desc", style: { margin: "0 0 10px", paddingLeft: "18px" } },
    h("li", null, "Wave port: 2 modes, each driven at ", h("b", null, "half"), " the port total (phases per the horn steps)."),
    nf ? h("li", null, `Near-field rectangle ${fmt(nf.size_mm, 0)} × ${fmt(nf.size_mm, 0)} mm, spacing ≈ ${fmt(nf.spacing_mm, 1)} mm (λ/2), normal +Z, centred at the NF centre below (aperture plane z = ${fmt(nf.plane_z_mm, 2)} mm; ${nf.centre_note}).`) :
         h("li", null, "Near-field rectangle centred on the rectenna at the given distance from the aperture plane (re-evaluate for exact coordinates)."),
    h("li", null, "Power density: S = mag(NearETotal)²/(2·376.73) (HFSS fields are peak values), or the Poynting vector ½Re(E×H*)·ẑ.")));
  const sr = setupRows(false);
  np.appendChild(h("div", { class: "table-wrap" }, h("table", { class: "t" }, h("thead", null, h("tr", null, sr[0].map(x => h("th", { class: "n" }, x)))),
    h("tbody", null, sr.slice(1).map(r => h("tr", null, r.map(x => h("td", { class: "n" }, x))))))));
  c.appendChild(np);
}
/* shaped reflectors: a tabulated (r, z) profile instead of X/Y/Z expressions */
function profileCurve(cv, d) {
  const pts = cv.points_mm, txt = "r_mm\tz_mm\n" + pts.map(p => `${p[0]}\t${p[1]}`).join("\n");
  const fmtP = (p) => `(${(+p[0]).toFixed(2)}, ${(+p[1]).toFixed(2)})`;
  return h("div", { class: "mb-14" }, h("b", null, cv.name),
    h("div", { class: "flex", style: { margin: "6px 0 4px" } }, h("span", { class: "badge num" }, `${pts.length} points (r, z) in mm`),
      copyBtn(txt, "Copy points", cv.name), h("span", { class: "hint" }, "tab-separated r, z — paste into a spreadsheet or HFSS dataset")),
    h("details", null, h("summary", { class: "hint", style: { cursor: "pointer" } }, `first ${fmtP(pts[0])} … last ${fmtP(pts[pts.length - 1])} — show all`),
      h("pre", { class: "code", style: { maxHeight: "220px", overflow: "auto", marginTop: "6px" } }, pts.map(p => `${(+p[0]).toFixed(4)}  ${(+p[1]).toFixed(4)}`).join("\n"))),
    h("div", { class: "hint mt-4" }, prettyText(`${cv.t_meaning || "profile points"}; sweep: ${cv.sweep || "—"}`)));
}
const VAL_FMT = { type: (v) => ({ dual_mode: "dual-mode (Potter, TE11 + TM11)", conical: "conical (TE11)" })[v] || v,
  kind: (v) => v === "elliptical_feed" ? "elliptical-beam CP feed (idealised)" : v,
  tm11_power_fraction: (v) => fmt(100 * v, 1) + " %", tm11_te11_amplitude: (v) => fmt(v, 3), tm11_edge_cancel_amplitude: (v) => fmt(v, 3) };
function kvTable(obj) {
  const dl = h("dl", { class: "kv" });
  for (const [k, v] of Object.entries(obj)) {
    if (v && typeof v === "object" && !isLen(v) && !Array.isArray(v)) continue;
    if (k === "aim_correction") continue;
    dl.append(h("dt", null, prettyKey(k)), h("dd", null, VAL_FMT[k] && typeof v !== "object" ? VAL_FMT[k](v) : showVal(v, k)));
  }
  return dl;
}
// ---------- losses
export const LOSS_EQ = { "sub diffraction": "diffraction", struts: "struts", "main surface": "surface", "sub surface": "surface", "ellipsoid sub surface": "surface", "feed mismatch": "mismatch" };
export const COL_DEC = { range_m: 1, inband_pct: 1, source_W: 1, horn_W: 1, rectenna_W: 1, s_min: 1, s_max: 1, beam_collection_pct: 1, end_to_end_pct: 1,
  dz_sub_mm: 1, dz_feed_mm: 1, horn_slide_mm: 1, sub_dx_mm: 1, sub_dz_mm: 1, virtual_slide_mm: 1, squint_walk_mm: 0, inband_if_not_aimed_pct: 1,
  nf_x_mm: 1, nf_y_mm: 1, nf_z_mm: 1, feed_slide_mm: 1, altitude_m: 0, ground_offset_m: 0, height_above_tx_m: 0, elevation_deg: 2, incidence_deg: 2,
  heading_deg: 1, surface_factor: 4, tau: 3, eta_max_pct: 1, tau_floor_source_W: 1, least_source_W: 1, margin_dB: 2 };
