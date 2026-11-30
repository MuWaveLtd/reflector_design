/* pages/granet.js */
import { api } from "../api.js";
import { GRANET_LABEL } from "../design/overview.js";
import { info } from "../eqref.js";
import { go } from "../router.js";
import { refSwitch } from "./welcome.js";
import { S, newView, tokens } from "../state.js";
import { $, $$, IC, copyBtn, h, svgIcon } from "../util/dom.js";
import { asciiText, fmt, minus, prettyText } from "../util/format.js";

// ------------------------------------------------------------------ Granet (2002) calculator
// Table 5 of the paper (Option 1 inputs, lengths in wavelengths) to try the calculator
const GRANET_EXAMPLES = [
  { name: "Example 1 (Cassegrain)", type: "cassegrain", vals: { Dm: 100, F: 107.3, h: 79.4, Dsx: 15, beta: 10.1 } },
  { name: "Example 2 (Gregorian)", type: "gregorian", vals: { Dm: 100, F: 82.8, h: 58.7, Dsx: 15, beta: 5.4 } },
  { name: "Example 3 (Cassegrain)", type: "cassegrain", vals: { Dm: 45, F: 38, h: 40, Dsx: 10, beta: 6 } },
  { name: "Example 4 (Gregorian)", type: "gregorian", vals: { Dm: 24, F: 18, h: 18, Dsx: 10, beta: 5.6 } }];
const GRANET_ANGLES = new Set(["theta0", "thetaU", "thetaL", "beta", "theta_e", "alpha"]);
export function renderGranet() {
  const v = $("#view");
  const meta = (S.meta && S.meta.granet) || null;
  if (!meta) { v.replaceChildren(h("p", { class: "hint" }, "The calculator needs a newer server: restart Beamdesign Studio.")); return; }
  const pre = S.granetPrefill || null; S.granetPrefill = null;
  const st = pre ? { type: pre.type, option: pre.option, unit: pre.unit, vals: Object.assign({}, pre.vals) }
    : { type: "gregorian", option: 1, unit: "λ", vals: Object.assign({}, GRANET_EXAMPLES[1].vals) };
  const out = h("div", { "aria-live": "polite" });
  const inputs = h("div", { class: "row", style: { flexWrap: "wrap" } });
  const optSel = h("select", { class: "input", "aria-label": "Design option", style: { maxWidth: "440px" } },
    Object.entries(meta.options).map(([k, ps]) => h("option", { value: k }, `Option ${k}: ${ps.map(p => GRANET_LABEL[p] || p).join(", ")}`)));
  optSel.value = String(st.option);
  const unitSel = h("select", { class: "input", "aria-label": "Length unit", style: { width: "90px" } }, ["λ", "mm", "m", "in"].map(u => h("option", { value: u }, u)));
  unitSel.value = st.unit;
  let timer = null, seq = 0;
  const schedule = () => { clearTimeout(timer); timer = setTimeout(compute, 250); };
  const paint = () => {
    inputs.replaceChildren(...meta.options[String(st.option)].map(p => {
      const ang = GRANET_ANGLES.has(p);
      const inp = h("input", { class: "input num", type: "number", step: "any", id: "g-" + p, value: st.vals[p] ?? "" });
      inp.addEventListener("input", () => { st.vals[p] = inp.value === "" ? undefined : +inp.value; schedule(); });
      return h("div", { class: "field", style: { minWidth: "170px", flex: "1 1 170px" } },
        h("label", { for: "g-" + p }, h("b", null, GRANET_LABEL[p] || p), ` (${ang ? "°" : st.unit})`), inp,
        h("div", { class: "hint" }, meta.descriptions[p] || ""));
    }));
  };
  async function compute() {
    const my = ++seq;
    const ps = meta.options[String(st.option)];
    const missing = ps.filter(p => !(typeof st.vals[p] === "number" && isFinite(st.vals[p])));
    if (missing.length) { out.replaceChildren(h("p", { class: "hint" }, `Enter ${missing.map(p => GRANET_LABEL[p] || p).join(", ")}.`)); return; }
    let r;
    try { r = await api("/api/granet", { type: st.type, option: st.option, params: Object.fromEntries(ps.map(p => [p, st.vals[p]])) }); }
    catch (e) {
      if (my === seq) out.replaceChildren(h("div", { class: "callout warn" }, svgIcon(IC.warn, 18), h("div", null, h("b", null, "No design: "), prettyText(e.message))));
      return;
    }
    if (my !== seq) return;
    const given = new Set(r.given), u = st.unit;
    const show = (k, x) => GRANET_ANGLES.has(k) ? `${minus(fmt(x, 4))}°` : k === "e" ? fmt(x, 6) : `${minus(fmt(x, 4))} ${u}`;
    const raw = (k, x) => GRANET_ANGLES.has(k) ? `${fmt(x, 6)}\tdeg` : k === "e" ? `${fmt(x, 8)}\t` : `${fmt(x, 6)}\t${asciiText(u)}`;
    const t1 = h("table", { class: "t" }, h("thead", null, h("tr", null, h("th", null, "Parameter"), h("th", { class: "num" }, "Value"), h("th", null, "Meaning"))),
      h("tbody", null, r.rows.map(([k, x, , m]) => h("tr", null,
        h("td", null, h("b", null, GRANET_LABEL[k] || k), given.has(k) ? h("span", { class: "hint" }, " · given") : null),
        h("td", { class: "num" }, show(k, x)), h("td", null, m)))));
    const t2 = h("table", { class: "t" }, h("thead", null, h("tr", null, h("th", null, "Point"), h("th", { class: "num" }, `x (${u})`), h("th", { class: "num" }, `z (${u})`), h("th", null, "Meaning"))),
      h("tbody", null, r.points.map(([k, x, z, m]) => h("tr", null, h("td", null, h("b", null, k)),
        h("td", { class: "num" }, minus(fmt(x, 4))), h("td", { class: "num" }, minus(fmt(z, 4))), h("td", null, m)))));
    const val = (k) => (r.rows.find(y => y[0] === k) || [])[1];
    const kpi = (k, vv, sub) => h("div", { class: "kpi" }, h("div", { class: "k" }, k), h("div", { class: "v num fs-20" }, vv), sub ? h("div", { class: "s" }, sub) : null);
    out.replaceChildren(
      h("div", { class: "kpis mb-14" },
        kpi("Envelope Lt × Ht", `${fmt(val("Lt"), 2)} × ${fmt(val("Ht"), 2)} ${u}`, "reflectors only, no horn"),
        kpi("Sub eccentricity e", fmt(val("e"), 4), st.type === "gregorian" ? "ellipsoid (e < 1)" : "hyperboloid (e > 1)"),
        kpi("Sub tilt β", show("beta", val("beta"))), kpi("Feed tilt α", show("alpha", val("alpha"))),
        kpi("Feed half-angle θe", show("theta_e", val("theta_e")))),
      h("div", { class: "grid g2" },
        h("div", { class: "panel" }, h("div", { class: "panel-title" }, "All 21 parameters",
          h("span", { class: "r" }, copyBtn(() => r.rows.map(([k, x]) => `${k}\t${raw(k, x)}`).join("\n"), "Copy", "Parameters"))),
          h("div", { class: "table-wrap" }, t1)),
        h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Table 2 points (y = 0)",
          h("span", { class: "r" }, copyBtn(() => ["Point\tx\tz"].concat(r.points.map(([k, x, z]) => `${k}\t${fmt(x, 6)}\t${fmt(z, 6)}`)).join("\n"), "Copy", "Points"))),
          h("p", { class: "hint mt-0" }, "Granet's frame: origin at the main focus O, z along the main axis towards the beam, x towards the dish offset."),
          h("div", { class: "table-wrap" }, t2))));
  }
  const seg = (name, opts, cur, onPick) => {
    const box = h("div", { class: "seg", role: "group", "aria-label": name });
    for (const [k, lab] of opts) box.appendChild(h("button", { type: "button", "aria-pressed": k === cur ? "true" : "false", "data-v": k,
      onclick: (e) => { $$("button", box).forEach(b => b.setAttribute("aria-pressed", "false")); e.currentTarget.setAttribute("aria-pressed", "true"); onPick(k); } }, lab));
    return box;
  };
  const typeBox = h("div");
  const paintType = () => typeBox.replaceChildren(seg("Reflector type", [["gregorian", "Gregorian (ellipsoid sub)"], ["cassegrain", "Cassegrain (hyperboloid sub)"]],
    st.type, (x) => { st.type = x; schedule(); }));
  optSel.addEventListener("change", () => { st.option = +optSel.value; paint(); schedule(); });
  unitSel.addEventListener("change", () => { st.unit = unitSel.value; paint(); schedule(); });
  v.replaceChildren(
    h("div", { class: "page-head" }, h("div", null, h("h2", null, "Offset dual-reflector calculator"),
      h("div", { class: "sub" }, "Classical offset Cassegrain or Gregorian with the Mizugutch condition (no GO cross-polarisation, no CP squint), from five prescribed parameters: Granet, ",
        h("i", null, "IEEE Antennas and Propagation Magazine"), " 44(3), 2002, Appendix A. ", info("granet")))),
    h("div", { class: "panel mb-16" },
      h("div", { class: "flex mb-10" }, typeBox, h("span", { class: "hint" }, "Lengths in"), unitSel,
        h("span", { class: "hint" }, "any consistent unit; angles in degrees, positive counter-clockwise about y (the main-dish angles are negative)")),
      h("div", { class: "flex mb-10" }, optSel, h("span", { class: "hint" }, "Paper examples:"),
        ...GRANET_EXAMPLES.map(ex => h("button", { type: "button", class: "btn sm", title: "Table 5 values (Option 1, lengths in wavelengths)", onclick: () => {
          st.type = ex.type; st.option = 1; st.unit = "λ"; st.vals = Object.assign({}, ex.vals);
          optSel.value = "1"; unitSel.value = "λ"; paintType(); paint(); compute(); } }, ex.name))),
      inputs),
    out);
  paintType(); paint(); compute();
}
export async function renderDocs(path) {
  const tok = newView(), v = $("#view");             // a newer view (or a second click) wins
  let docs = [];
  try { docs = await api("/api/docs"); } catch (e) { if (tok === tokens.view) v.replaceChildren(h("p", { class: "err-text" }, e.message)); return; }
  if (tok !== tokens.view) return;
  if (!path) { const df = docs.find(x => x.default); if (df) path = df.path; }       // open the current design report by default
  const list = h("div", { class: "stack gap-4" });
  const filt = h("input", { class: "input", type: "search", placeholder: "Filter documents", "aria-label": "Filter documents", value: S.docFilter || "" });
  const drawList = () => {
    const q = filt.value.toLowerCase().trim(); S.docFilter = filt.value;
    list.replaceChildren();
    const groups = {};
    for (const d of docs) if (!q || (d.title + " " + d.path).toLowerCase().includes(q)) (groups[d.group] = groups[d.group] || []).push(d);
    for (const [g, ds] of Object.entries(groups)) {
      const arch = /^Archive/.test(g), open = !arch || !!q || S.docArchiveOpen || ds.some(d => d.path === path);
      list.appendChild(h("div", { class: "lib-group" }, h("h3", null, arch ? h("button", { class: "g-tog", type: "button", "aria-expanded": open ? "true" : "false",
        onclick: () => { S.docArchiveOpen = !open; drawList(); } }, h("span", { class: "chev", "aria-hidden": "true" }, open ? "▾" : "▸"), `${g} · ${ds.length}`) : g)));
      if (!open) continue;
      for (const d of ds) list.appendChild(h("div", { class: "card" + (d.path === path ? " active" : ""), tabindex: 0, role: "button", onclick: () => go("docs", d.path),
        onkeydown: (e) => { if (e.key === "Enter") go("docs", d.path); } }, h("div", { class: "t" }, h("span", { class: "lbl" }, d.title.replace(/^(.*) \(v1 archive\)$/, "v1 · $1"))), h("div", { class: "m" }, d.path)));
    }
    if (!list.children.length) list.appendChild(h("p", { class: "hint" }, "No documents match."));
  };
  filt.addEventListener("input", drawList); drawList();
  const body = h("div", { class: "panel md", "aria-busy": path ? "true" : null });
  v.replaceChildren(h("div", { class: "page-head" }, h("div", null, h("div", { class: "ref-switch" }, refSwitch("docs")), h("h2", null, "Documents"), h("div", { class: "sub" }, "Hand-built HFSS build sheets, design catalogues and the physics audit."))),
    h("div", { class: "doc-layout" }, h("div", { class: "panel", style: { padding: "8px" } }, filt, list), body));
  if (path) {
    body.appendChild(h("p", { class: "hint", role: "status" }, h("span", { class: "spinner", "aria-hidden": "true", style: { display: "inline-block", verticalAlign: "middle", marginRight: "6px" } }), "Loading…"));
    try {
      const r = await api.get("/api/doc", { path });
      if (tok !== tokens.view) return;
      body.innerHTML = MD.render(r.text);
    } catch (e) { if (tok === tokens.view) body.textContent = e.message; }
    body.removeAttribute("aria-busy");
  } else body.appendChild(h("p", { class: "hint" }, "Choose a document on the left."));
}
