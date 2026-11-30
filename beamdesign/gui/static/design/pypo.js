/* design/pypo.js */
import { api } from "../api.js";
import { PANEL_POLL_MS, addJob, fmtSecs, jobSig } from "../jobs.js";
import { S } from "../state.js";
import { attachOrbitControls, sizeCanvas } from "../util/canvas.js";
import { cssVar, parseColor } from "../util/color.js";
import { IC, askConfirm, h, svgIcon, toast } from "../util/dom.js";
import { caseLabel, fmt, fmtPower } from "../util/format.js";
import { heatmap, rectGeom } from "./rectenna.js";

// ---------- PyPO tab: the design's geometry from PyPO in 3-D, and every operating case through PyPO
export async function tabPypo(c, d) {
  const geoP = h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Geometry in PyPO"), h("p", { class: "hint" }, "Loading…"));
  const runP = h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Operating cases through PyPO"), h("p", { class: "hint" }, "Loading…"));
  c.append(geoP, runP);
  let st;
  try { st = await api.get("/api/pypo", { id: d.__id }); } catch (e) { runP.replaceChildren(h("p", { class: "err-text" }, e.message)); geoP.remove(); return; }
  if (!c.isConnected) return;
  if (!st.available || !st.supported) {
    const msg = !st.available
      ? ["PyPO is not available on this machine (", h("code", null, st.error || "not found"), "). Build PyPO and set ", h("code", null, "PYPO_SRC"),
         " to its src folder, then restart the server. See validation/PYPO_ASSESSMENT.md."]
      : ["PyPO cannot model this antenna: ", st.reason, ". The PyPO check covers the offset Gregorian, offset Cassegrain and offset single reflector."];
    geoP.remove();
    runP.replaceChildren(h("div", { class: "panel-title" }, "PyPO check"), h("div", { class: "callout note" }, svgIcon(IC.info, 18), h("div", null, ...msg)));
    return;
  }
  api.get("/api/pypo/geometry", { id: d.__id }).then(g => { if (c.isConnected) viewer3d(geoP, g); })
    .catch(e => geoP.replaceChildren(h("div", { class: "panel-title" }, "Geometry in PyPO"), h("p", { class: "err-text" }, e.message)));
  pypoCases(runP, d, st);
}
function pypoCases(box, d, st) {
  const est = st.estimate, job = st.job, res = st.results;
  const running = !!job && (job.status === "running" || job.status === "queued");
  const long = est.total_s > st.auto_limit_s;
  const refresh = async () => {
    if (!box.isConnected) return;
    try {
      const ns = await api.get("/api/pypo", { id: d.__id });
      if (!box.isConnected) return;
      if (jobSig(ns) !== jobSig(st)) pypoCases(box, d, ns); else if (running) setTimeout(refresh, PANEL_POLL_MS);       // nothing new: keep the panel as it is
    } catch (e) { /* keep the last view */ }
  };
  const start = async () => {
    if (long && !(await askConfirm({ title: "Run a long PyPO check?", ok: "Run it",
      text: `PyPO needs about ${fmtSecs(est.total_s)} for the ${est.cases.length} cases of this design (${(est.n_main / 1e6).toFixed(2)} M main-dish and ${(est.n_sub / 1e3).toFixed(0)} k sub samples). It runs in the background and takes one of the two worker slots.` }))) return;
    try { const r = await api("/api/pypo", { id: d.__id, allow_long: long }); addJob(Object.assign(r.job, { kind: "pypo", est: est.total_s })); refresh(); }
    catch (e) { toast(e.message, 5000); }
  };
  const head = h("div", { class: "panel-title" }, "Operating cases through PyPO",
    h("span", { class: "r" }, running ? h("span", { class: "hint" }, h("span", { class: "spinner", "aria-hidden": "true" }), " ", job.status === "queued" ? "queued" : "running…")
      : h("button", { class: "btn sm primary", type: "button", onclick: start }, svgIcon(IC.redo, 14), res ? "Run again" : "Run through PyPO")));
  const lastLog = running && job.log && job.log.length ? job.log[job.log.length - 1].msg : "";
  const out = [head,
    h("p", { class: "desc" }, "Every operating case at full scale, with the design's own ", est.kind === "dual" ? "sub move" : "horn slide",
      " and horn power: the horn's mouth currents → ", est.kind === "dual" ? "subreflector → " : "", "main dish → the design's rectenna map points. ",
      "Our PO runs on the same points for comparison. ",
      `PyPO ${st.version}; estimated ${fmtSecs(est.total_s)} for ${est.cases.length} cases`,
      long ? ` (above the ${fmtSecs(st.auto_limit_s)} limit for automatic checks)` : "", "."),
    running && lastLog ? h("p", { class: "hint" }, lastLog) : null,
    job && job.status === "error" ? h("p", { class: "err-text" }, "Last PyPO run failed: " + (job.error || "")) : null];
  if (running) setTimeout(refresh, PANEL_POLL_MS);
  if (!res) { out.push(h("p", { class: "hint" }, running ? "Results appear here when the run finishes." : "Not run yet.")); box.replaceChildren(...out.filter(Boolean)); return; }
  const sel = Math.min(S.pypoIdx || 0, res.cases.length - 1);
  const pct = (v) => v == null ? "—" : fmt(v, 1) + " %";
  const half = Math.min(d.spec.rectenna_side_m, d.spec.rectenna_height_m || d.spec.rectenna_side_m) / 2;
  const shift = (cm) => Math.hypot(cm.pypo[0] - cm.design[0], cm.pypo[1] - cm.design[1]);
  const pick = (i) => { S.pypoIdx = i; pypoCases(box, d, st); };
  out.push(h("div", { class: "table-wrap" }, h("table", { class: "t" },
    h("thead", null, h("tr", null, h("th", null, "Case"), h("th", { class: "n" }, "Horn"),
      h("th", { class: "n", title: "The design's GO + Fresnel map, points inside the rectenna" }, "Design in band"),
      h("th", { class: "n" }, "Our PO in band"), h("th", { class: "n" }, "PyPO in band"),
      h("th", { class: "n", title: "rms difference over the rectenna, relative to the mean" }, "PyPO vs our PO"),
      h("th", { class: "n", title: "rms difference over the rectenna, relative to the design's mean" }, "PyPO vs design"),
      h("th", { class: "n", title: "PyPO spot centroid relative to the design's spot centroid (an aiming error shows here)" }, "Spot shift"),
      h("th", { class: "n" }, "PyPO min–max W/m²"))),
    h("tbody", null, res.cases.map((cs, i) => { const o = shift(cs.spot_centroid_mm);
      return h("tr", { class: "click" + (i === sel ? " sel" : ""), tabindex: 0, title: "Show this case's maps",
        onclick: () => pick(i), onkeydown: (e) => { if (e.key === "Enter") pick(i); } },
        h("td", null, caseLabel(cs)), h("td", { class: "n" }, fmtPower(cs.horn_W)), h("td", { class: "n" }, pct(cs.design.inband_pct)),
        h("td", { class: "n" }, pct(cs.package_po.inband_pct)), h("td", { class: "n" }, h("b", null, pct(cs.pypo.inband_pct))),
        h("td", { class: "n" + (cs.rms_pct.pypo_vs_package > 5 ? " hi" : "") }, fmt(cs.rms_pct.pypo_vs_package, 2) + " %"),
        h("td", { class: "n" + (cs.rms_pct.pypo_vs_design > 10 ? " lo" : "") }, fmt(cs.rms_pct.pypo_vs_design, 1) + " %"),
        h("td", { class: "n" + (o > 200 * half ? " lo" : "") }, fmt(o, 0) + " mm"),
        h("td", { class: "n" }, `${fmt(cs.pypo.s_min, 1)}–${fmt(cs.pypo.s_max, 1)}`)); })))));
  const cs = res.cases[sel];
  const ops = d.operating || [], same = (a, b) => (a ?? null) === (b ?? null);
  const r = (cs.row != null ? ops[cs.row] : ops.find(x => same(x.range_m, cs.range_m) && same(x.altitude_m, cs.altitude_m) && same(x.ground_offset_m, cs.ground_offset_m))) || {};
  const rect = rectGeom(d.spec);
  const asRow = (S_, inb) => Object.assign({}, r, { map: { x_m: cs.map.x_m, y_m: cs.map.y_m, S_W_m2: S_ }, inband_pct: inb });
  const m1 = h("div"), m2 = h("div"), o = shift(cs.spot_centroid_mm);
  out.push(h("div", { class: "pypo-maps mt" },
    h("div", null, h("div", { class: "panel-title" }, `Design (GO + Fresnel) · ${caseLabel(cs)}`), m1),
    h("div", null, h("div", { class: "panel-title" }, `PyPO · ${caseLabel(cs)}`), m2)));
  out.push(h("p", { class: "hint" }, `Densities: field per feed watt × horn power ${fmtPower(cs.horn_W)} × the loss budget without its sub-diffraction item (×${fmt(res.loss_factor, 3)}; PO contains diffraction)`,
    cs.factor !== 1 ? ` × case factor ${fmt(cs.factor, 4)} (level rectenna / rectenna polarisation)` : "", `. ${cs.n_inside} map points inside the rectenna. `,
    `Spot centroid from the rectenna centre: design (${cs.spot_centroid_mm.design.map(v => fmt(v, 0)).join(", ")}) mm, PyPO (${cs.spot_centroid_mm.pypo.map(v => fmt(v, 0)).join(", ")}) mm`,
    o > 200 * half ? " — the PyPO spot is not where the design aims it" : "", `. This case took ${fmtSecs(cs.secs)}.`));
  box.replaceChildren(...out.filter(Boolean));
  requestAnimationFrame(() => { if (!box.isConnected) return; heatmap(m1, d, asRow(cs.map.design, cs.design.inband_pct), rect); heatmap(m2, d, asRow(cs.map.pypo, cs.pypo.inband_pct), rect); });
}
/* Dependency-free 3-D view of PyPO surface grids: painter's algorithm on a canvas, orthographic camera.
   Drag: rotate · Shift+drag: pan · wheel: zoom · arrows / + / − / 0: rotate, zoom, reset. z is up (the boresight). */
function viewer3d(box, g) {
  const ROLE = { main: "--series-1", sub: "--series-2", feed: "--series-7" };
  const quads = [];
  for (const e of g.elements) {
    const nu = e.x.length, nv = e.x[0].length;
    for (let i = 0; i + 1 < nu; i++) for (let j = 0; j < nv; j++) {            // uv grids: close the seam at 360°
      const j2 = (j + 1) % nv, P = [[i, j], [i + 1, j], [i + 1, j2], [i, j2]].map(([a, b]) => [e.x[a][b], e.y[a][b], e.z[a][b]]);
      quads.push({ P, role: e.role });
    }
  }
  const all = g.elements.flatMap(e => e.x.flatMap((row, i) => row.map((_, j) => [e.x[i][j], e.y[i][j], e.z[i][j]])));
  const lo = [0, 1, 2].map(k => Math.min(...all.map(p => p[k]))), hi = [0, 1, 2].map(k => Math.max(...all.map(p => p[k])));
  const ctr = lo.map((v, k) => (v + hi[k]) / 2), span = Math.max(...hi.map((v, k) => v - lo[k]));
  const V0 = { az: -55, el: 18, zoom: 1, px: 0, py: 0 }, V = Object.assign({}, V0);
  const cv = h("canvas", { class: "viewer3d", tabindex: 0, role: "img",
    "aria-label": `3-D view of the ${g.elements.map(e => e.label).join(", ")}. Drag to rotate, shift-drag to pan, scroll to zoom; arrow keys rotate, plus and minus zoom, 0 resets.` });
  const views = [["Oblique", { az: -55, el: 18 }], ["Side", { az: -90, el: 0 }], ["Front", { az: 0, el: 0 }], ["Top", { az: -90, el: 89 }]];
  const bar = h("div", { class: "flex", style: { flexWrap: "wrap", gap: "6px", marginBottom: "8px" } }, views.map(([lab, v]) => h("button", { class: "btn sm", type: "button",
    onclick: () => { Object.assign(V, V0, v); draw(); } }, lab)), h("span", { class: "hint ml-auto" }, "drag to rotate · shift-drag to pan · click, then scroll to zoom · double-click to reset"));
  const sw = (role) => h("span", { style: { background: `var(${ROLE[role]})`, display: "inline-block", width: "10px", height: "10px", borderRadius: "2px", marginRight: "5px", verticalAlign: "-1px" } });
  const legend = h("div", { class: "flex hint", style: { flexWrap: "wrap", gap: "14px", marginTop: "8px" } },
    g.elements.map(e => h("span", null, sw(e.role), e.label)), g.rays.length ? h("span", null, "lines: GO ray fan at the nominal setting") : null);
  const inf = g.info, facts = [`D ${fmt(inf.D_m, 2)} m`, `f ${fmt(inf.f_m, 3)} m`, `offset H ${fmt(inf.H_m, 3)} m`, `λ ${fmt(inf.lam_mm, 1)} mm`,
    inf.sub_lambda ? `sub ${fmt(inf.sub_long_m, 2)} m (${fmt(inf.sub_lambda, 1)} λ, e ${fmt(inf.sub_e, 3)})` : null, `horn mouth ${fmt(inf.horn_mouth_mm, 0)} mm`].filter(Boolean);
  box.replaceChildren(h("div", { class: "panel-title" }, "Geometry in PyPO", h("span", { class: "r hint" }, "PyPO " + g.pypo_version)), bar, cv, legend,
    h("p", { class: "hint" }, facts.join(" · ") + ". " + g.note + "."));
  const proj = (p) => {
    const a = V.az * Math.PI / 180, e = V.el * Math.PI / 180, x = p[0] - ctr[0], y = p[1] - ctr[1], z = p[2] - ctr[2];
    const x1 = Math.cos(a) * x - Math.sin(a) * y, y1 = Math.sin(a) * x + Math.cos(a) * y;
    return [x1, z * Math.cos(e) - y1 * Math.sin(e), y1 * Math.cos(e) + z * Math.sin(e)];     // screen x, screen y (up), depth
  };
  let raf = 0;
  function draw() {
    cancelAnimationFrame(raf);
    raf = requestAnimationFrame(() => {
      if (!cv.isConnected) return;
      const W = Math.max(280, box.clientWidth - 2), Hh = Math.round(Math.min(520, Math.max(300, W * 0.62)));
      const x = sizeCanvas(cv, W, Hh);
      x.fillStyle = cssVar("--surface-2") || "#f4f4f4"; x.fillRect(0, 0, W, Hh);
      const sc = 0.82 * Math.min(W, Hh) / span * V.zoom, X = (q) => W / 2 + V.px + q[0] * sc, Y = (q) => Hh / 2 + V.py - q[1] * sc;
      const col = {}; for (const k in ROLE) col[k] = parseColor(cssVar(ROLE[k]));
      const L = [0.35, 0.55, -0.76];                                       // light from the viewer's upper left
      const items = quads.map(q => {
        const s = q.P.map(proj), u = s[2].map((v, k) => v - s[0][k]), w = s[3].map((v, k) => v - s[1][k]);
        const n = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]], nn = Math.hypot(...n) || 1;
        const lam = Math.abs((n[0] * L[0] + n[1] * L[1] + n[2] * L[2]) / nn);
        return { s, depth: (s[0][2] + s[1][2] + s[2][2] + s[3][2]) / 4, shade: 0.55 + 0.45 * lam, role: q.role };
      }).sort((a, b) => b.depth - a.depth);
      for (const it of items) {
        const c0 = col[it.role];
        x.beginPath(); it.s.forEach((p, k) => k ? x.lineTo(X(p), Y(p)) : x.moveTo(X(p), Y(p))); x.closePath();
        x.fillStyle = `rgb(${c0.map(v => Math.round(v * it.shade)).join(",")})`; x.fill();
        x.strokeStyle = `rgba(${c0.map(v => Math.round(v * it.shade * 0.7)).join(",")},0.9)`; x.lineWidth = 0.5; x.stroke();
      }
      x.strokeStyle = cssVar("--text-primary") || "#222"; x.globalAlpha = 0.75; x.lineWidth = 1;
      for (const ray of g.rays) { x.beginPath(); ray.map(proj).forEach((p, k) => k ? x.lineTo(X(p), Y(p)) : x.moveTo(X(p), Y(p))); x.stroke(); }
      x.globalAlpha = 1;
      const font = cssVar("--sans") || "sans-serif";
      x.font = `12px ${font}`; x.fillStyle = cssVar("--crit-ink") || "#c00";
      for (const pt of g.points) { const p = proj(pt.xyz); x.beginPath(); x.arc(X(p), Y(p), 3.5, 0, 2 * Math.PI); x.fill(); x.fillText(" " + pt.label, X(p) + 4, Y(p) - 4); }
      const o = [44, Hh - 40]; x.lineWidth = 1.6; x.font = `11px ${font}`;           // axis triad, bottom left
      [["x", [1, 0, 0], "--series-8"], ["y", [0, 1, 0], "--series-6"], ["z", [0, 0, 1], "--series-1"]].forEach(([n, v, c]) => {
        const p = proj([ctr[0] + v[0], ctr[1] + v[1], ctr[2] + v[2]]); x.strokeStyle = x.fillStyle = cssVar(c);
        x.beginPath(); x.moveTo(o[0], o[1]); x.lineTo(o[0] + 26 * p[0], o[1] - 26 * p[1]); x.stroke(); x.fillText(n, o[0] + 31 * p[0] - 3, o[1] - 31 * p[1] + 4); });
    });
  }
  attachOrbitControls(cv, V, { draw, box, zoomMax: 40, onReset: () => { Object.assign(V, V0); draw(); } });
  draw();
}
