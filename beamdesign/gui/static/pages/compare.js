/* pages/compare.js */
import { api } from "../api.js";
import { rectLabel } from "../design/index.js";
import { info } from "../eqref.js";
import { renderLibrary, saveCompare } from "../library.js";
import { ANT_COLOR, S, antInfo, dishText, newView, tokens } from "../state.js";
import { $, IC, h, loadingBox, svgIcon } from "../util/dom.js";
import { KM_SWITCH_M, fmt, fmtPower, fmtPowerTick, markEnvelope, prettyText } from "../util/format.js";

/* designs for Compare / Study pages: fetched in parallel without field maps (?lite=1), cached per library entry */
const dCache = new Map();
export function fetchDesign(id) {
  const li = S.designs.find(x => x.id === id) || {};
  const key = `${id}|${li.created}|${li.mean_inband}|${li.dish_m}|${li.label}|${li.elapsed_s}`;
  if (!dCache.has(key)) {
    if (dCache.size > 60) dCache.clear();
    dCache.set(key, api.get("/api/design", { lite: 1, id }).then(d => { d.__id = id; d.__label = li.label || id; d.__meta = li; return markEnvelope(d); })
      .catch(e => { dCache.delete(key); throw e; }));
  }
  return dCache.get(key);
}
/* same antenna -> same hue for the first two (solid, dashed); further repeats take unused series colours */
export function designColors(ds) {
  const seen = {}, used = new Set(ds.map(d => ANT_COLOR[d.spec.antenna]));
  const spare = ["var(--series-4)", "var(--series-6)", "var(--series-8)", "var(--series-5)", "var(--series-3)", "var(--series-7)"].filter(c => !used.has(c));
  const cols = [], dashes = [];
  for (const d of ds) {
    const n = seen[d.spec.antenna] = (seen[d.spec.antenna] || 0) + 1;
    if (n <= 2) { cols.push(ANT_COLOR[d.spec.antenna]); dashes.push(n === 1 ? null : "6 4"); }
    else { cols.push(spare.shift() || ANT_COLOR[d.spec.antenna]); dashes.push(["2 3", "8 3 2 3", "1 4"][(n - 3) % 3]); }
  }
  return { cols, dashes };
}
/* log axis only when the positive values span more than ~20x */
export const spanLog = (series) => { const ys = series.flatMap(s => s.pts.map(p => p[1])).filter(x => isFinite(x) && x > 0); return ys.length > 1 && Math.max(...ys) / Math.min(...ys) > 20; };
export const worstCov = (d) => { const r = d.operating || []; return r.length ? Math.min(...r.map(x => x.inband_pct)) : NaN; };
/* x axis shared by several designs (km beyond 10 km; slant range when any is slant) */
export function sharedAxis(ds) {
  const all = ds.flatMap(d => d.operating || []);
  const km = all.some(r => r.range_m > KM_SWITCH_M), slant = all.some(r => r.altitude_m != null);
  return { x: (r) => km ? r.range_m / 1000 : r.range_m, axis: { label: `${slant ? "Slant range" : "Distance"} (${km ? "km" : "m"})`, unit: km ? "km" : "m" } };
}
export async function renderCompare() {
  const tok = newView(), v = $("#view");
  const ids = [...S.compare];
  const head = h("div", { class: "page-head" }, h("div", null, h("h2", null, "Compare designs"),
    h("div", { class: "sub" }, "Tick the box on library cards to add designs (up to 8). To rank a whole study, use “Compare” on its library group.")));
  if (!ids.length) { v.replaceChildren(head, h("div", { class: "empty" }, h("p", null, "No designs selected yet."))); return; }
  v.replaceChildren(head, loadingBox(`Loading ${Math.min(8, ids.length)} design${ids.length > 1 ? "s" : ""}…`));
  const res = await Promise.all(ids.slice(0, 8).map(id => fetchDesign(id).catch(() => null)));
  if (tok !== tokens.view) return;                          // another view (or a newer compare) took over
  const ds = res.filter(Boolean);
  v.replaceChildren(head);
  if (ids.length > 8) v.appendChild(h("p", { class: "hint" }, `Showing the first 8 of ${ids.length} selected designs.`));
  if (!ds.length) { v.appendChild(h("p", { class: "err-text" }, "The selected designs could not be loaded.")); return; }
  const { cols, dashes } = designColors(ds);
  const ax = sharedAxis(ds);
  const single = ds.every(d => (d.operating || []).length === 1);       // one case each: bars, not lines
  const pc = h("div", { class: "panel" }, h("div", { class: "panel-title" }, single ? "In-band coverage" : "In-band coverage vs " + ax.axis.label.split(" (")[0].toLowerCase(), info("rectenna_metric")));
  const cc = h("div"); pc.appendChild(cc);
  const pp = h("div", { class: "panel" + (single ? "" : " span-all") }, h("div", { class: "panel-title" }, "RF power on the rectenna"));
  const pcc = h("div"); pp.appendChild(pcc);
  const ps = h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Source power to set"));
  const psc = h("div"); ps.appendChild(psc);
  const g = h("div", { class: "grid g2 mt" }); g.append(ps, pc, pp);
  const rowsDef = [["Antenna", d => antInfo(d.spec.antenna).label], ["Dish (m)", d => dishText(d)],
    ["Source power", d => d.spec.sizing_objective !== "min_power" ? fmtPower(d.spec.power_w)
      : d.performance.meets_target === false ? h("span", { class: "miss" }, `${fmtPower(d.performance.required_source_W)} · misses ${fmt(d.spec.coverage_target_pct, 0)} %`)
      : "needs " + fmtPower(d.performance.required_source_W)],
    ["Rectenna", d => rectLabel(d.spec)], ["Band (W/m²)", d => `${fmt(d.spec.s_lo, 0)}–${fmt(d.spec.s_hi, 0)}`],
    ["Mean in band (%)", d => fmt(d.performance.mean_inband_pct, 1)], ["Worst case in band (%)", d => fmt(worstCov(d), 1)],
    ["Source power range", d => { const w = (d.operating || []).map(r => r.source_W); return w.length ? `${fmtPower(Math.min(...w))} – ${fmtPower(Math.max(...w))}` : "—"; }],
    ["τ floor", d => d.tau_check ? fmtPower(d.tau_check.floor_source_W) : "—"],
    ["Gain (dBic)", d => fmt(d.performance.gain_dBic, 2)], ["Aperture efficiency (%)", d => fmt(d.performance.aperture_efficiency_pct, 1)],
    ["Antenna losses (dB)", d => fmt(d.performance.extra_antenna_loss_dB, 2)], ["Back radiation F/B (dB)", d => d.back_radiation ? fmt(d.back_radiation.front_to_back_dB, 1) : "—"],
    ["Polarisation", d => prettyText((d.hfss || {}).polarisation) || "—"]];
  const t = h("table", { class: "t cmp" }, h("thead", null, h("tr", null, h("th"), ds.map((d, i) => h("th", null, h("span", { class: "flex nowrap" }, h("i", { class: "dot", style: { background: cols[i] } }),
    h("a", { href: "#/design/" + encodeURIComponent(d.__id) + "/overview" }, d.__label), h("button", { class: "btn ghost sm icon-btn", "aria-label": "Remove from comparison", title: "Remove", onclick: () => { S.compare.delete(d.__id); saveCompare(); renderLibrary(); renderCompare(); } }, svgIcon(IC.x, 12))))))),
    h("tbody", null, rowsDef.filter(([lab]) => !(single && lab === "Source power range")).map(([lab, fn]) => h("tr", null, h("td", null, h("b", null, lab)), ds.map(d => h("td", null, fn(d)))))));
  v.appendChild(h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Summary"), h("div", { class: "table-wrap summary" }, t)));
  v.appendChild(g);
  requestAnimationFrame(() => {
    if (tok !== tokens.view) return;
    if (single) {
      const lab = (d) => `${antInfo(d.spec.antenna).short} · ${dishText(d)} m`;
      const bars = (f, fm) => ds.map((d, i) => ({ label: lab(d), value: f(d.operating[0]), color: cols[i], sub: d.__label }));
      Charts.hbars(psc, { aria: "Source power per design", fmt: fmtPower, items: bars(r => r.source_W) });
      Charts.hbars(cc, { aria: "Coverage per design", fmt: (x) => fmt(x, 1) + " %", items: bars(r => r.inband_pct) });
      Charts.hbars(pcc, { aria: "RF on the rectenna per design", fmt: fmtPower, items: bars(r => r.rectenna_W) });
      return;
    }
    const ser = (f) => ds.map((d, i) => ({ name: d.__label, color: cols[i], dash: dashes[i] || null, pts: (d.operating || []).map(r => [ax.x(r), f(r)]) }));
    Charts.line(cc, { height: 260, aria: "Coverage comparison", series: ser(r => r.inband_pct), x: ax.axis, y: { label: "In band (%)", min: 0, max: 100, unit: "%" }, legend: true });
    const yP = (sr, label) => { const lg = spanLog(sr); return { label: label + (lg ? " (log)" : ""), log: lg, min: lg ? undefined : 0, fmt: fmtPowerTick, tipFmt: fmtPower }; };
    const s1 = ser(r => r.source_W), s2 = ser(r => r.rectenna_W);
    Charts.line(psc, { height: 260, aria: "Source power comparison", series: s1, x: ax.axis, y: yP(s1, "source power"), legend: true });
    Charts.line(pcc, { height: 260, aria: "Rectenna power comparison", series: s2, x: ax.axis, y: yP(s2, "RF on the rectenna"), legend: true });
  });
}
