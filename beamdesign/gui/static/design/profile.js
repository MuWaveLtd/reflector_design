/* design/profile.js */
import { api } from "../api.js";
import { S, ls, onLeaveView } from "../state.js";
import { sizeCanvas } from "../util/canvas.js";
import { cssVar, lerpColor, parseColor, seqStops } from "../util/color.js";
import { h, loadPanel, reducedMotion } from "../util/dom.js";
import { fmt, fmtAlt, fmtFt, fmtLen, fmtPower } from "../util/format.js";
import { caseLabelRow, v3Beam, v3State } from "./flow.js";
import { fmtDensityN, kpi } from "./overview.js";
import { contourPath } from "./rectenna.js";
import { niceStep } from "./view3d.js";

// ---------- Beam profile tab: the beam's cross-section at any altitude (or distance) between the dish and the rectenna
/* The planes are view3d.beam's (the design's own aperture field and Fresnel solver, at the case's operating power and
   saved loss budget). Densities are beam-normal; at the rectenna plane the rectenna outline is drawn as the beam sees it. */
export async function tabProfile(c, d) {
  const id = d.__id;
  const head = h("div", { class: "panel-title" }, "Beam profile along the link", h("span", { class: "r hint" }, "slide from the dish to the rectenna"));
  const panel = h("div", { class: "panel" }, head, h("p", { class: "hint" }, "Loading…"));
  c.appendChild(panel);
  const sc = await loadPanel(panel, api.get("/api/view3d", { id }), head);
  if (!sc) return;
  if (!panel.isConnected) return;
  if (!sc.beam_available) { panel.replaceChildren(head, h("p", { class: "hint" }, sc.beam_error ? `Beam not available: ${sc.beam_error}.` : "This design has no operating cases.")); return; }
  const st = v3State(id, sc.cases.length);
  const pv = S.prof = S.prof && S.prof.id === id ? S.prof : { id, mode: ls.get("bd-prof-mode", "band"), plane: null, playing: false };
  let bm = null, timer = 0;
  const caseSel = h("select", { "aria-label": "Operating case", onchange: (e) => { st.caseIdx = +e.target.value; pv.plane = null; load(); } },
    sc.cases.map(cs => h("option", { value: cs.i, selected: cs.i === st.caseIdx ? "" : null }, `${caseLabelRow((d.operating || [])[cs.i] || {}, d.spec)} · ${fmtPower(cs.source_W)}`)));
  const slider = h("input", { type: "range", min: 0, max: 0, step: 1, value: 0, "aria-label": "Altitude along the beam", style: { flex: "1 1 260px" },
    oninput: (e) => { pv.plane = +e.target.value; stop(); draw(); } });
  const sLab = h("b", { class: "num", style: { minWidth: "13em" } });
  const playBtn = h("button", { class: "btn sm primary", type: "button", onclick: () => pv.playing ? stop() : play() }, "▶ Play");
  const modeSeg = h("span", { class: "seg", role: "group", "aria-label": "Colours" }, [["band", "Against the band"], ["rel", "Relative (dB)"]].map(([k, lab]) =>
    h("button", { type: "button", class: pv.mode === k ? "on" : "", "aria-pressed": pv.mode === k ? "true" : "false", onclick: () => { pv.mode = k; ls.set("bd-prof-mode", k); render(); } }, lab)));
  if (!pv.sect) pv.sect = ls.get("bd-prof-sect", "p");
  const sectSeg = h("span", { class: "seg", role: "group", "aria-label": "Section plane" }, [["p", "⟂ beam axis"], ["h", "Horizontal plane"]].map(([k, lab]) =>
    h("button", { type: "button", "aria-pressed": pv.sect === k ? "true" : "false", title: k === "h" ? "On the level plane through the same point: footprint × 1/cos ψ along the slant, density × cos ψ (what the level rectenna sees)" : "Perpendicular to the beam axis (what the Fresnel solver computes)",
      onclick: () => { pv.sect = k; ls.set("bd-prof-sect", k); draw(); } }, lab)));
  const bar1 = h("div", { class: "flex", style: { flexWrap: "wrap", gap: "8px", alignItems: "center" } }, h("span", { class: "hint" }, "Case"), caseSel, h("span", { class: "ml-auto" }), sectSeg, modeSeg);
  const bar2 = h("div", { class: "flex", style: { flexWrap: "wrap", gap: "10px", alignItems: "center", margin: "10px 0" } }, playBtn, slider, sLab);
  const kp = h("div"), mapBox = h("div", { class: "prof-map" }), cutBox = h("div"), legend = h("div", { class: "legend" }), trend = h("div"), foot = h("p", { class: "hint" });
  const grid = h("div", { class: "prof-grid" }, h("div", null, mapBox, legend), h("div", null, h("div", { class: "panel-title sm" }, "Cuts through the peak"), cutBox));
  panel.replaceChildren(head, bar1, bar2, kp, grid, h("div", { class: "panel-title mt" }, "Along the link"), trend, foot);

  function stop() { pv.playing = false; clearInterval(timer); playBtn.textContent = "▶ Play"; }
  const MAP_MIN_PX = 260, MAP_MAX_PX = 460, MAP_DEFAULT_PX = 420;      // side of the cross-section map
  const SLICE_STEP_MS = 220, SLICE_PAUSE_MS = 1600;        // slice animation: step time, hold on the rectenna plane
  onLeaveView(stop);
  function play() {
    if (!bm) return;
    const iR = rIdx();
    if (reducedMotion()) { pv.plane = iR; slider.value = pv.plane; draw(); return; }      // no animation: show the end plane
    pv.playing = true; playBtn.textContent = "❚❚ Pause";
    if (pv.plane >= iR) pv.plane = 0;
    clearInterval(timer);
    timer = setInterval(() => {
      if (!panel.isConnected || document.hidden) return stop();
      pv.plane = pv.plane >= iR ? 0 : pv.plane + 1;
      slider.value = pv.plane; draw();
      if (pv.plane === iR) { clearInterval(timer); setTimeout(() => { if (pv.playing && panel.isConnected) play(); }, SLICE_PAUSE_MS); }
    }, SLICE_STEP_MS);
  }
  const rIdx = () => bm.planes.findIndex(p => Math.abs(p.z - bm.R) < 1e-6 * bm.R + 1e-3);
  async function load() {
    stop(); bm = null; mapBox.replaceChildren(h("p", { class: "hint" }, "Computing the beam…"));
    const i = st.caseIdx;
    try { bm = await v3Beam(id, i); } catch (e) { mapBox.replaceChildren(h("p", { class: "err-text" }, e.message)); return; }
    if (!panel.isConnected || i !== st.caseIdx) return;
    slider.max = bm.planes.length - 1;
    if (pv.plane == null || pv.plane >= bm.planes.length) pv.plane = rIdx();
    slider.value = pv.plane;
    render();
  }
  function render() {
    if (!bm) return;
    [...modeSeg.children].forEach(b => { const on = b.textContent === (pv.mode === "band" ? "Against the band" : "Relative (dB)"); b.classList.toggle("on", on); b.setAttribute("aria-pressed", on); });
    draw(); drawTrend();
  }
  const where = (pl) => pl.alt != null ? `${fmtAlt(pl.alt)} altitude` : `${fmtLen(pl.z)} from the dish`;
  function draw() {
    if (!bm) return;
    const pl = bm.planes[pv.plane], atR = pv.plane === rIdx();
    // horizontal plane (slant cases): the beam-plane x (plane of incidence) stretched by 1/cos psi, density x cos psi
    const ps = bm.psi_deg * Math.PI / 180, horiz = pv.sect === "h" && bm.slant && ps > 0;
    const sx = horiz ? 1 / Math.cos(ps) : 1, sd = horiz ? Math.cos(ps) : 1;
    sectSeg.classList.toggle("hidden", !(bm.slant && ps > 0));
    [...sectSeg.children].forEach((b2, k) => { const on = (k === 1) === horiz; b2.setAttribute("aria-pressed", on ? "true" : "false"); });
    sLab.textContent = where(pl) + (atR ? " · the rectenna" : "");
    const n3 = pl.r3.length, w = (r) => { const v = r.slice(0, n3 / 2).map((x, k) => { const a = 2 * Math.PI * k / n3; return (x + r[k + n3 / 2]) * Math.hypot(Math.cos(a) * sx, Math.sin(a)); }); return [Math.min(...v), Math.max(...v)]; };
    const w3 = w(pl.r3), w10 = w(pl.r10), pk = pl.peak * sd;
    const [lo, hi] = bm.rect.band;
    kp.replaceChildren(h("div", { class: "kpis secondary" },
      kpi(pl.alt != null ? "Altitude" : "Distance", pl.alt != null ? fmtLen(pl.alt) : fmtLen(pl.z), "", pl.alt != null ? `${fmtFt(pl.alt)} · ${fmtLen(pl.z)} along the beam` : "from the aperture plane"),
      kpi(horiz ? "Peak density, horizontal" : "Peak density", fmtDensityN(pk), "W/m²", pk > hi ? `${fmt(pk / hi, 1)}× the top of the band` : pk < lo ? "below the band" : "inside the band"),
      kpi("−3 dB width", fmtLen(w3[1]), "", w3[1] - w3[0] > 0.02 * w3[1] ? `widest; narrowest ${fmtLen(w3[0])}` : "round beam"),
      kpi("−10 dB width", fmtLen(w10[1]), "", w10[1] - w10[0] > 0.02 * w10[1] ? `widest; narrowest ${fmtLen(w10[0])}` : "round beam")));
    // map, centred on the beam; one scale for both axes
    const m = pl.map_full || pl.map, n = m.length, hs = pl.grid[2] * (pl.map_full ? 0.5 : 1), x0 = pl.grid[0], y0 = pl.grid[1];
    const ext = (n - 1) * hs, S0 = Math.min(MAP_MAX_PX, Math.max(MAP_MIN_PX, mapBox.clientWidth || MAP_DEFAULT_PX)), pad = { l: 46, b: 34, t: 8, r: 8 };
    const cx = pl.c[0], cy = pl.c[1], half = (ext + hs) * sx / 2;
    const xh = (v) => cx + (v - cx) * sx;                       // beam-plane x -> plotted x (horizontal: stretched)
    const cv = h("canvas", { class: "prof-cv", role: "img", "aria-label": `Beam cross-section ${horiz ? "on the horizontal plane" : "perpendicular to the beam"} at ${where(pl)}` });
    const Wc = S0 + pad.l + pad.r, Hc = S0 + pad.t + pad.b;
    const x = sizeCanvas(cv, Wc, Hc);
    x.fillStyle = cssVar("--surface-2") || "#eee"; x.fillRect(0, 0, Wc, Hc);
    const k0 = S0 / (2 * half), X = (v) => pad.l + S0 / 2 + (v - cx) * k0, Y = (v) => pad.t + S0 / 2 - (v - cy) * k0;
    const stops = seqStops(), C = { below: parseColor(cssVar("--band-below")), inb: parseColor(cssVar("--band-in")), above: parseColor(cssVar("--band-above")) };
    const pxw = hs * sx * k0 + 0.6, pyh = hs * k0 + 0.6;
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
      const v = m[i][j] / 255, sv0 = v * pk;
      let col;
      if (pv.mode === "band") { if (sv0 < 0.1 * lo) continue; col = sv0 < lo ? C.below : sv0 > hi ? C.above : C.inb; x.globalAlpha = sv0 < lo ? 0.35 + 0.65 * sv0 / lo : 1; x.fillStyle = `rgb(${col.join(",")})`; }
      else { if (v < 0.01) continue; x.globalAlpha = 1; x.fillStyle = lerpColor(stops, 0.12 + 0.88 * (1 + Math.log10(v) / 2)); }
      x.fillRect(X(xh(x0 + i * hs)) - pxw / 2, Y(y0 + j * hs) - pyh / 2, pxw, pyh);
    }
    x.globalAlpha = 1;
    // -3 / -10 dB contours
    const val = (i, j) => m[i][j] / 255, xs = m.map((_, i) => xh(x0 + i * hs)), ys = m[0].map((_, j) => y0 + j * hs);
    const ink = cssVar("--text-primary");
    [[0.5, []], [0.1, [4, 3]]].forEach(([L, dash]) => {
      const { pts } = contourPath(val, xs, ys, L, X, Y);
      x.strokeStyle = ink; x.lineWidth = 1.2; x.setLineDash(dash); x.beginPath();
      for (let k = 0; k + 1 < pts.length; k += 2) { x.moveTo(pts[k][0], pts[k][1]); x.lineTo(pts[k + 1][0], pts[k + 1][1]); }
      x.stroke();
    });
    x.setLineDash([]);
    // the dish size for scale, centred on the beam
    const Dd = sc.dish_m || 2 * sc.ap_radius;
    x.strokeStyle = cssVar("--text-muted"); x.setLineDash([2, 4]); x.beginPath(); x.arc(X(cx), Y(cy), Dd / 2 * k0, 0, 2 * Math.PI); x.stroke(); x.setLineDash([]);
    // the rectenna: level, so on the horizontal plane it has its true shape; perpendicular to the beam it is foreshortened
    if (atR) {
      const ph = bm.phi_deg * Math.PI / 180;
      const P = (u, v) => { if (!bm.slant) return [bm.aim[0] + u, bm.aim[1] + v]; const a = v * Math.cos(ph) - u * Math.sin(ph); return [bm.aim[0] + a * Math.cos(ps), bm.aim[1] + v * Math.sin(ph) + u * Math.cos(ph)]; };
      const outl = bm.rect.panels.length ? bm.rect.panels.map(p => p.rect) : [[Math.min(...bm.rect.bins.map(b => b[0])), Math.max(...bm.rect.bins.map(b => b[1])), Math.min(...bm.rect.bins.map(b => b[2])), Math.max(...bm.rect.bins.map(b => b[3]))]];
      x.strokeStyle = ink; x.lineWidth = 1.6;
      for (const [u0, u1, v0, v1] of outl) { const q = [P(u0, v0), P(u1, v0), P(u1, v1), P(u0, v1)]; x.beginPath(); q.forEach((p, k) => k ? x.lineTo(X(xh(p[0])), Y(p[1])) : x.moveTo(X(xh(p[0])), Y(p[1]))); x.closePath(); x.stroke(); }
    }
    // axes: metres from the beam centre
    x.fillStyle = cssVar("--text-secondary"); x.strokeStyle = cssVar("--border"); x.font = `11px ${cssVar("--sans") || "sans-serif"}`;
    const step = niceStep(2 * half / 5);
    x.textAlign = "center";
    for (let t = Math.ceil(-half / step) * step; t <= half; t += step) x.fillText(fmt(t, step < 1 ? 1 : 0), X(cx + t), pad.t + S0 + 14);
    x.textAlign = "right";
    for (let t = Math.ceil(-half / step) * step; t <= half; t += step) x.fillText(fmt(t, step < 1 ? 1 : 0), pad.l - 5, Y(cy + t) + 4);
    x.textAlign = "center"; x.fillText(horiz ? "horizontal distance (m) in the slant plane, from the beam centre" : "x (m, offset plane), from the beam centre", pad.l + S0 / 2, Hc - 4);
    x.save(); x.translate(11, pad.t + S0 / 2); x.rotate(-Math.PI / 2); x.fillText("y (m)", 0, 0); x.restore();
    mapBox.replaceChildren(cv);
    legend.replaceChildren(...(pv.mode === "band"
      ? [["--band-in", `in band ${fmt(lo, 0)}–${fmt(hi, 0)} W/m²`, "sq"], ["--band-below", "below (fades out under a tenth of the band)", "sq"], ["--band-above", "above the band", "sq"]]
      : [["--seq-600", "density relative to this altitude's peak, 0 to −20 dB", "sq"]])
      .concat([["--text-primary", "−3 dB (solid) and −10 dB (dashed) outlines", "ln"], ["--text-muted", `dish diameter (${fmtLen(Dd)}) for scale`, "ln"]])
      .concat(atR ? [["--text-primary", horiz ? "rectenna (level, true shape)" : "rectenna as the beam sees it (foreshortened)", "ln"]] : [])
      .map(([v, lab, kind]) => h("span", null, h("i", { class: kind, style: { background: `var(${v})` } }), lab)));
    // cuts through the peak (absolute W/m2, in the section shown)
    const ip = Math.round((pl.peak_xy[0] - x0) / hs), jp = Math.round((pl.peak_xy[1] - y0) / hs);
    const ci = Math.max(0, Math.min(n - 1, ip)), cj = Math.max(0, Math.min(n - 1, jp));
    Charts.line(cutBox, { height: 260, aria: "Density cuts through the beam peak", band: { lo, hi },
      series: [{ name: horiz ? "x cut (horizontal)" : "x cut", color: "var(--series-1)", pts: m.map((col, i) => [(x0 + i * hs - cx) * sx, col[cj] / 255 * pk]) },
               { name: "y cut", color: "var(--series-2)", pts: m[ci].map((v, j) => [y0 + j * hs - cy, v / 255 * pk]) }],
      x: { label: "From the beam centre (m)", unit: "m" }, y: { label: "Density (W/m²)", unit: "W/m²", min: 0 } });
    if (trend.__mark) trend.__mark(pl);
  }
  function drawTrend() {
    const pts = bm.planes.map(p => [p.alt != null ? p.alt : p.z, p.peak]);
    const wid = bm.planes.map(p => { const n = p.r3.length; return [p.alt != null ? p.alt : p.z, Math.max(...p.r3.slice(0, n / 2).map((v, k) => v + p.r3[k + n / 2]))]; });
    const holder = h("div", { class: "prof-trend" }), a = h("div"), b = h("div");
    holder.append(a, b); trend.replaceChildren(holder);
    const xl = bm.planes[0].alt != null ? { label: "Altitude", fmt: (v) => fmtLen(v) } : { label: "Distance", fmt: (v) => fmtLen(v) };
    const rx = bm.alt_rx != null ? bm.alt_rx : bm.R;
    const draw2 = (sel) => {
      const vl = [{ x: rx, label: "rectenna" }].concat(sel ? [{ x: sel.alt != null ? sel.alt : sel.z, label: "" }] : []);
      Charts.line(a, { height: 200, aria: "Peak density along the link", vlines: vl, band: { lo: bm.rect.band[0], hi: bm.rect.band[1] },
        series: [{ name: "Peak density", color: "var(--series-1)", pts }], x: xl, y: { label: "Peak (W/m², log)", unit: "W/m²", log: true, tipFmt: (v) => fmtDensityN(v) } });
      Charts.line(b, { height: 200, aria: "−3 dB width along the link", vlines: vl,
        series: [{ name: "−3 dB width (widest)", color: "var(--series-2)", pts: wid }], x: xl, y: { label: "−3 dB width (m)", unit: "m", min: 0 } });
    };
    trend.__mark = draw2;
    requestAnimationFrame(() => { if (trend.isConnected) draw2(bm.planes[pv.plane]); });
    foot.textContent = `Beam-normal density at the operating power (${fmtPower(bm.source_W)} source) with the saved loss budget (${fmt(bm.loss_dB, 2)} dB). `
      + `Not computed closer than ${fmtLen(bm.z_near)} to the dish (the Fresnel region starts at 0.62√(D³/λ) = ${fmtLen(bm.z_fresnel)}). `
      + (bm.alt_rx != null ? `Altitudes on the spec's datum, along the straight line from the dish (${fmtLen(bm.alt_site)}) to the rectenna (${fmtLen(bm.alt_rx)}).` : "");
  }
  load();
}
