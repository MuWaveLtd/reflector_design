/* design/flow.js */
import { api, url } from "../api.js";
import { info } from "../eqref.js";
import { S, ls } from "../state.js";
import { h, loadPanel, toast } from "../util/dom.js";
import { fmt, fmtLen, fmtPower } from "../util/format.js";
import { kpi } from "./overview.js";

// ---------- shared: the beam model of one case (view3d.beam), cached per design for the 3-D view and Beam profile tabs
export function v3State(id, nCases) {
  if (!S.v3 || S.v3.id !== id) S.v3 = { id, beams: {}, caseIdx: Math.min(S.rangeIdx || 0, Math.max(0, nCases - 1)), slice: null };
  return S.v3;
}
export async function v3Beam(id, i) {
  const st = S.v3;
  return st.beams[i] || (st.beams[i] = await api.get("/api/view3d/beam", { id, case: i }));
}
// ---------- Power flow tab: a Sankey diagram of one operating case, source to rectenna (beamdesign/sankey.py)
const SK_COL = { trunk: "--series-7", loss: "--text-muted", miss: "--series-2", inband: "--band-in", below: "--band-below", above: "--band-above" };
/* the same layout rules as sankey.layout (Python): columns left to right, nodes stacked with a gap, link bands
   stacked in link order at both ends; thin flows get a minimum thickness so they stay visible */
function sankeyLayout(fl, W, H, nw = 14, gap = 36, minH = 2) {
  const cols = [...new Set(fl.nodes.map(n => n.col))].sort((a, b) => a - b);
  const byCol = cols.map(c => fl.nodes.filter(n => n.col === c));
  const sum = (ns) => ns.reduce((a, n) => a + n.W, 0);
  let k = Math.min(...byCol.map(ns => (H - gap * (ns.length - 1)) / Math.max(sum(ns), 1e-12)));
  k = Math.min(k, H / Math.max(...byCol.map(sum), 1));
  const nodes = {};
  byCol.forEach((ns, ci) => { let y = 0; const x = (W - nw) * ci / Math.max(cols.length - 1, 1);
    for (const n of ns) { nodes[n.id] = Object.assign({}, n, { x, y, h: Math.max(n.W * k, minH) }); y += nodes[n.id].h + gap; } });
  const oy = {}, iy = {};
  for (const id in nodes) { oy[id] = nodes[id].y; iy[id] = nodes[id].y; }
  const links = fl.links.map(l => { const s = nodes[l.s], t = nodes[l.t], th = Math.max(l.W * k, l.W > 0 ? minH : 0);
    const o = Object.assign({}, l, { x0: s.x + nw, x1: t.x, y0: oy[l.s], y1: iy[l.t], th }); oy[l.s] += th; iy[l.t] += th; return o; });
  return { nodes: Object.values(nodes), links, nw };
}
export function caseLabelRow(r, sp) {
  let s = fmtLen(r.range_m);
  if (sp.geometry === "slant") {
    if (r.altitude_m != null) s = `${fmtLen(r.altitude_m)} alt · ${s}`;
    if (r.incidence_deg != null) s += ` · ψ ${fmt(r.incidence_deg, 1)}°`;
    if (r.heading_deg) s += ` · φ ${fmt(r.heading_deg, 0)}°`;
  }
  return s;
}
export async function tabFlow(c, d) {
  const id = d.__id, rows = d.operating || [];
  const head = h("div", { class: "panel-title" }, "Where the power goes", info("efficiency"), h("span", { class: "r hint" }, "one operating case, source to rectenna"));
  const panel = h("div", { class: "panel" }, head);
  c.appendChild(panel);
  if (!rows.length) { panel.appendChild(h("p", { class: "hint" }, "This design has no operating cases.")); return; }
  S.flowIdx = Math.min(S.flowIdx != null ? S.flowIdx : (S.rangeIdx || 0), rows.length - 1);
  const anim = { on: ls.get("bd-flow-anim", false) };
  const caseSel = h("select", { "aria-label": "Operating case", onchange: (e) => { S.flowIdx = +e.target.value; load(); } },
    rows.map((r, i) => h("option", { value: i, selected: i === S.flowIdx ? "" : null }, `${caseLabelRow(r, d.spec)} · ${fmtPower(r.source_W)}`)));
  const exportBtn = h("button", { class: "btn ghost sm chart-export", type: "button", title: "Save this diagram as a PNG in the design's plots folder (for slides)", onclick: async () => {
    exportBtn.disabled = true;
    try { const r = await api("/api/sankey", { id, case: S.flowIdx });
      const a = h("a", { href: url("/api/plotfile", { id, name: r.name }), download: r.name });
      document.body.appendChild(a); a.click(); a.remove(); toast(`PNG saved in ${id}/plots/`, 4200); }
    catch (e) { toast(e.message, 5000); } finally { exportBtn.disabled = false; } } }, "PNG ↓");
  const animChk = h("label", { class: "chk", title: "Animate the flow along each band" }, h("input", { type: "checkbox", checked: anim.on ? "" : null,
    onchange: (e) => { anim.on = e.target.checked; ls.set("bd-flow-anim", anim.on); box.classList.toggle("sk-anim", anim.on); } }), " Animate");
  const bar = h("div", { class: "flex", style: { flexWrap: "wrap", gap: "8px", alignItems: "center", margin: "4px 0 10px" } },
    h("span", { class: "hint" }, "Case"), caseSel, animChk, h("span", { class: "ml-auto" }), exportBtn);
  const kp = h("div"), box = h("div", { class: "sankey" + (anim.on ? " sk-anim" : "") }), foot = h("p", { class: "hint" });
  panel.append(bar, kp, box, foot);
  let fl = null;
  async function load() {
    const i = S.flowIdx;
    box.replaceChildren(h("p", { class: "hint" }, "Computing…"));
    fl = await loadPanel(box, api.get("/api/sankey", { id, case: i }));
    if (!fl) return;
    if (!box.isConnected || i !== S.flowIdx) return;
    draw();
  }
  function draw() {
    const src = fl.source_W, pct = (w) => `${fmt(100 * w / src, w / src < 0.1 ? 2 : 1)} %`;
    kp.replaceChildren(h("div", { class: "kpis secondary" },
      kpi("Source", fmtPower(src), "", fl.label),
      kpi("Radiated", fmtPower(fl.radiated_W), "", pct(fl.radiated_W) + " of the source"),
      kpi("On the rectenna", fmtPower(fl.rectenna_W), "", pct(fl.rectenna_W) + " of the source"),
      fl.inband_W != null ? kpi("In band", fmtPower(fl.inband_W), "", `${fmt(100 * fl.inband_W / fl.rectenna_W, 0)} % of the rectenna's power · ${fmt(fl.cells_inband_pct, 1)} % of its cells`) : null));
    const W = Math.max(560, box.clientWidth || 900), mag = fl.inband_W != null && fl.rectenna_W < 0.2 * src;
    const labW = 190, magW = mag ? 170 : 0, H = 360, top = 10;
    const L = sankeyLayout(fl, W - labW - magW, H);
    const svg = Charts.svgEl("svg", { viewBox: `0 0 ${W} ${H + top + 20}`, role: "img", "aria-label": `Power flow of ${fl.label}: ${fl.nodes.map(n => n.label + " " + fmtPower(n.W)).join(", ")}` });
    const g = Charts.svgEl("g", { transform: `translate(4 ${top})` }, svg);
    for (const l of L.links) {
      const xm = (l.x0 + l.x1) / 2, col = `var(${SK_COL[l.kind] || SK_COL.trunk})`;
      const p = Charts.svgEl("path", { d: `M${l.x0} ${l.y0}C${xm} ${l.y0} ${xm} ${l.y1} ${l.x1} ${l.y1}L${l.x1} ${l.y1 + l.th}C${xm} ${l.y1 + l.th} ${xm} ${l.y0 + l.th} ${l.x0} ${l.y0 + l.th}Z`,
        fill: col, "fill-opacity": 0.35, class: "sk-band" }, g);
      Charts.svgEl("title", {}, p).textContent = `${fl.nodes.find(n => n.id === l.s).label} → ${fl.nodes.find(n => n.id === l.t).label}: ${fmtPower(l.W)} (${pct(l.W)})`;
      if (l.th >= 3) Charts.svgEl("path", { d: `M${l.x0} ${l.y0 + l.th / 2}C${xm} ${l.y0 + l.th / 2} ${xm} ${l.y1 + l.th / 2} ${l.x1} ${l.y1 + l.th / 2}`, class: "sk-flowline",
        stroke: col, "stroke-width": Math.min(3, l.th / 3), fill: "none" }, g);
    }
    const maxCol = Math.max(...L.nodes.map(n => n.col));
    for (const n of L.nodes) {
      const r = Charts.svgEl("rect", { x: n.x, y: n.y, width: L.nw, height: n.h, fill: `var(${SK_COL[n.kind] || SK_COL.trunk})`, rx: 2 }, g);
      const tip = n.items && n.items.length ? "\n" + n.items.map(it => `${it.item}: ${fmt(it.loss_dB, 3)} dB, ${fmtPower(it.W)}`).join("\n") : "";
      Charts.svgEl("title", {}, r).textContent = `${n.label}: ${fmtPower(n.W)} (${pct(n.W)})${tip}`;
      const tx = n.x + L.nw + 6, ty = n.y + n.h / 2;
      const t = Charts.svgEl("text", { x: tx, y: ty - 3, class: "sk-lab" }, g); t.textContent = n.label;
      const t2 = Charts.svgEl("text", { x: tx, y: ty + 12, class: "sk-val" }, g); t2.textContent = `${fmtPower(n.W)} · ${pct(n.W)}`;
      if (n.col < maxCol) { t.setAttribute("paint-order", "stroke"); t2.setAttribute("paint-order", "stroke"); t.classList.add("halo"); t2.classList.add("halo"); }
    }
    if (mag) {                                                  // the rectenna's split is too thin to read: a magnified bar
      const split = ["inband", "below", "above"].map(k => L.nodes.find(n => n.id === k)).filter(Boolean);
      const x0 = W - magW + 8, bh = H - 40, gm = Charts.svgEl("g", { transform: `translate(${x0} ${top + 24})` }, svg);
      const tt = Charts.svgEl("text", { x: 0, y: -10, class: "sk-lab" }, gm); tt.textContent = "On the rectenna, magnified";
      let y = 0;
      for (const n of split) {
        const f = n.W / fl.rectenna_W, hh = Math.max(2, f * bh);
        const r = Charts.svgEl("rect", { x: 0, y, width: 22, height: hh, fill: `var(${SK_COL[n.kind]})` }, gm);
        Charts.svgEl("title", {}, r).textContent = `${n.label}: ${fmtPower(n.W)}, ${fmt(100 * f, 1)} % of the rectenna's power`;
        const a = Charts.svgEl("text", { x: 30, y: y + hh / 2 - 2, class: "sk-lab" }, gm); a.textContent = n.label;
        const b = Charts.svgEl("text", { x: 30, y: y + hh / 2 + 12, class: "sk-val" }, gm); b.textContent = `${fmtPower(n.W)} · ${fmt(100 * f, 1)} %`;
        y += hh;
      }
    }
    box.replaceChildren(svg);
    foot.textContent = `${fl.note} Feed line from the spec (${fmt(d.spec.line_loss_db, 2)} dB); antenna losses are the Milligan loss budget (hover the node for its items). `
      + `End to end, ${fmt(fl.end_to_end_pct, 2)} % of the source power reaches the rectenna. The CLI writes the same diagram: python -m beamdesign sankey <folder> --all.`;
  }
  load();
}
