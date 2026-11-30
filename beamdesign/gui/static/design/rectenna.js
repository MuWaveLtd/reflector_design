/* design/rectenna.js */
import { info } from "../eqref.js";
import { openSpecForm } from "../specform.js";
import { S, isFan, ls } from "../state.js";
import { cssVar, lerpColor, parseColor, seqStops } from "../util/color.js";
import { $$, IC, h, svgIcon } from "../util/dom.js";
import { KM_SWITCH_M, M_PER_FT, caseLabel, fmt, fmtDist, fmtPower, fmtPowerTick, minus, powerParts } from "../util/format.js";
import { rectLabel } from "./index.js";
import { areaOf, distAxis, planeRect } from "./model.js";
import { SERIES, settingText } from "./overview.js";

export function tabRectenna(c, d) {
  const rows = d.operating || [];
  if (!rows.length) { c.appendChild(h("p", null, "No operating rows in this design.")); return; }
  S.rangeIdx = Math.max(0, Math.min(rows.length - 1, S.rangeIdx));
  const sp = d.spec;
  const ax = distAxis(d), vsD = ax.slant ? "slant range" : "distance";
  // controls row (one row, above everything it scopes)
  const slider = h("input", { type: "range", min: 0, max: rows.length - 1, step: 1, value: S.rangeIdx, "aria-label": ax.slant ? "Operating case" : "Distance" });
  // case grid: rows x columns = altitude x ground offset, or for the slant envelope (slant range · heading) x angle ψ
  const envD = rows.some(r => r.envelope), nHd = new Set(rows.map(r => r.heading_deg)).size;
  const rowKey = envD ? (r) => `${+(r.range_m / 1000).toFixed(2)} km` + (nHd > 1 ? ` · φ ${+(+r.heading_deg).toFixed(0)}°` : "") : (r) => `${+(r.altitude_m / M_PER_FT / 1000).toFixed(1)} kft`;
  const offKmG = rows.some(r => r.ground_offset_m >= KM_SWITCH_M);
  const colKey = envD ? (r) => `ψ ${+(+r.incidence_deg).toFixed(1)}°` : (r) => offKmG ? `${+(r.ground_offset_m / 1e3).toFixed(2)} km` : `${+(+r.ground_offset_m).toFixed(1)} m`;
  const order = envD ? (a, b) => a.range_m - b.range_m || a.heading_deg - b.heading_deg : (a, b) => a.altitude_m - b.altitude_m;
  const gRows = ax.slant ? [...new Set(rows.slice().sort(order).map(rowKey))] : [];
  const gCols = ax.slant ? [...new Set(rows.slice().sort(envD ? (a, b) => a.incidence_deg - b.incidence_deg : (a, b) => a.ground_offset_m - b.ground_offset_m).map(colKey))] : [];
  const tgt = sp.sizing_objective === "min_power" ? sp.coverage_target_pct : 80;
  const covCls = (r) => r.inband_pct >= tgt - 0.05 ? "good" : r.inband_pct >= 0.6 * tgt ? "warn" : "crit";
  const lp = sp.sizing_objective === "min_power";
  const pws = rows.map(r => r.source_W).filter(isFinite), pLo = Math.min(...pws), pHi = Math.max(...pws);
  const cellStyle = (r) => { if (!lp) return null; const t = pHi > pLo ? (r.source_W - pLo) / (pHi - pLo) : 0.5;
    return { background: `color-mix(in srgb, var(--seq-500) ${Math.round(12 + 58 * t)}%, var(--surface-1))`, color: t > 0.55 ? "#fff" : "var(--text-primary)" }; };
  const chips = ax.slant && gRows.length > 1 && gCols.length > 1
    ? h("div", { class: "table-wrap case-grid" }, h("table", { class: "t" }, h("thead", null, h("tr", null,
        h("th", null, envD ? `slant range${nHd > 1 ? " · heading" : ""} ↓ · angle from vertical →` : "altitude ↓ · ground offset →"),
        gCols.map(o => h("th", { class: "n" }, o)))),
        h("tbody", null, gRows.map(a => h("tr", null, h("th", null, a), gCols.map(o => {
          const i = rows.findIndex(r => rowKey(r) === a && colKey(r) === o);
          return h("td", { class: "n" }, i < 0 ? "" : h("button", { class: "chip num " + (lp ? "pw" + (rows[i].inband_pct < tgt - 0.05 ? " cov-crit" : "") : "cov-" + covCls(rows[i])), type: "button", "data-i": i,
            "aria-pressed": i === S.rangeIdx ? "true" : "false", style: cellStyle(rows[i]),
            title: `${caseLabel(rows[i])}: source ${fmtPower(rows[i].source_W)}, ${fmt(rows[i].inband_pct, 1)} % in band`, onclick: () => setIdx(i) },
            lp ? fmtPower(rows[i].source_W) : fmt(rows[i].inband_pct, 0) + " %"));
        }))))))
    : h("div", { class: "chips" }, rows.map((r, i) => h("button", { class: "chip num", type: "button", "data-i": i, "aria-pressed": i === S.rangeIdx ? "true" : "false",
        onclick: () => setIdx(i) }, caseLabel(r))));
  const dcIn = h("input", { class: "input num", type: "number", min: 0, max: 100, value: S.dcEff, style: { width: "74px" }, "aria-label": "RF to DC efficiency" });
  dcIn.addEventListener("change", () => { S.dcEff = Math.max(0, Math.min(100, +dcIn.value || 0)); ls.set("bd-dceff", S.dcEff); renderStats(); drawRangeCharts(); });
  const modeSeg = h("div", { class: "seg", role: "group", "aria-label": "Map colouring" },
    [["band", "Band view"], ["continuous", "Continuous"]].map(([k, lab]) => h("button", { type: "button", "aria-pressed": S.mapMode === k ? "true" : "false",
      onclick: (e) => { S.mapMode = k; ls.set("bd-mapmode", k); $$("button", e.currentTarget.parentNode).forEach(b => b.setAttribute("aria-pressed", b === e.currentTarget ? "true" : "false")); drawMap(); } }, lab)));
  const viewSeg = h("div", { class: "seg", role: "group", "aria-label": "Map and cut extent", title: "Rectenna: zoomed on the rectenna. Full beam: about ±1× the −10 dB spot width, to show the whole beam" },
    [["rectenna", "Rectenna"], ["beam", "Full beam"]].map(([k, lab]) => h("button", { type: "button", "aria-pressed": S.mapView === k ? "true" : "false",
      onclick: (e) => { S.mapView = k; ls.set("bd-mapview", k); $$("button", e.currentTarget.parentNode).forEach(b => b.setAttribute("aria-pressed", b === e.currentTarget ? "true" : "false")); drawMap(); drawCuts(); } }, lab)));
  const contourBtn = h("button", { type: "button", class: "btn sm", "aria-pressed": S.contours ? "true" : "false", title: "Contours at −1, −3, −6 and −10 dB from the peak density",
    onclick: (e) => { S.contours = !S.contours; ls.set("bd-contours", S.contours); e.currentTarget.setAttribute("aria-pressed", S.contours ? "true" : "false"); drawMap(); } }, "dB contours");
  c.appendChild(h("div", { class: "panel mb-16" },
    h("div", { class: "range-picker" }, rows.length === 1
        ? h("span", null, h("b", null, ax.slant ? "Case: " : "Distance: "), ax.slant ? `${caseLabel(rows[0])} (slant ${fmtDist(rows[0].range_m)})` : fmtDist(rows[0].range_m))
        : chips.classList.contains("case-grid") ? h("b", null, lp ? "Case · source power per case (colour) — pick one" : "Case — pick one") : [h("b", null, ax.slant ? "Case" : "Distance"), slider],
      h("span", { class: "flex ml-auto" }, "RF→DC efficiency", info("efficiency"), dcIn, "%")),
    rows.length > 1 ? h("div", { style: { marginTop: "10px" } }, chips) : null,
    h("div", { class: "hint mt-8" }, `${rectLabel(sp)}, target ${fmt(sp.s_lo, 0)}–${fmt(sp.s_hi, 0)} W/m². To try another rectenna shape, band, distance list or power on this geometry, use `,
      h("a", { href: "#", onclick: (e) => { e.preventDefault(); openSpecForm("eval", d); } }, "Re-evaluate…"), ".")));
  let sliderRaf = 0;
  slider.addEventListener("input", () => { cancelAnimationFrame(sliderRaf); sliderRaf = requestAnimationFrame(() => setIdx(+slider.value)); });
  function setIdx(i) {
    S.rangeIdx = i; slider.value = i;
    $$(".chip", chips).forEach(b => b.setAttribute("aria-pressed", "false"));
    $$(".chip", chips).forEach(b => { if (+b.dataset.i === i) b.setAttribute("aria-pressed", "true"); });
    drawMap(); renderStats(); drawCuts(); drawRangeCharts();
  }
  const g = h("div", { class: "grid g-7-5" });
  const mapTitle = h("span", null, "Power density at the rectenna"), mapSub = h("div", { class: "hint map-sub" });
  const mapP = h("div", { class: "panel" }, h("div", { class: "panel-title map-title" }, mapTitle, info("nearfield"), h("span", { class: "r flex" }, viewSeg, contourBtn, modeSeg)), mapSub);
  const mapBox = h("div"); mapP.appendChild(mapBox);
  const stP = h("div", { class: "panel" }, h("div", { class: "panel-title" }, ax.slant ? "At this case" : "At this distance", h("span", { class: "r" }, info("rectenna_metric"))));
  const stBox = h("div"); stP.appendChild(stBox);
  g.append(mapP, stP);
  c.appendChild(g);
  const hasPanels = !!(rows[0] && rows[0].panels);
  const panP = h("div", { class: "panel mt" }, h("div", { class: "panel-title" }, "Coverage per rectenna panel",
    h("span", { class: "r hint" }, "same band and source power as the total")));
  const panBox = h("div"); panP.appendChild(panBox);
  if (hasPanels) c.appendChild(panP);
  const cutP = h("div", { class: "panel mt" }, h("div", { class: "panel-title" }, "Cuts through the rectenna centre", h("span", { class: "r hint" }, "shaded = target band; vertical dotted lines = rectenna edges; grey dashed = −3 / −10 dB from the peak")));
  const cutBox = h("div"); cutP.appendChild(cutBox); c.appendChild(cutP);
  const g2 = h("div", { class: "grid g2 mt" });
  const p1 = h("div", { class: "panel" }, h("div", { class: "panel-title" }, `Power density range vs ${vsD}`, h("span", { class: "r hint" }, "min / mean / max over the rectenna")));
  const c1 = h("div"); p1.appendChild(c1);
  const p2 = h("div", { class: "panel" }, h("div", { class: "panel-title" }, `Transfer efficiency vs ${vsD}`, info("efficiency")));
  const c2 = h("div"); p2.appendChild(c2);
  const multi = rows.length > 1;                     // one case: the per-distance charts would be single dots
  g2.append(p1, p2); if (multi) c.appendChild(g2);          // coverage and power vs distance are on the Overview
  const hasBeam = multi && rows[0].beam;
  const p5 = h("div", { class: "panel" }, h("div", { class: "panel-title" }, `Beamwidth at the rectenna vs ${vsD}`, info("beam"), h("span", { class: "r hint" }, ax.slant ? "spot full width in the beam plane; dotted = rectenna as the beam sees it" : "spot full width; dotted = rectenna")));
  const c5 = h("div"); p5.appendChild(c5);
  const p6 = h("div", { class: "panel" }, h("div", { class: "panel-title" }, `Antenna gain vs ${vsD}`, info("beam")));
  const c6 = h("div"); p6.appendChild(c6);
  if (hasBeam) { const g3 = h("div", { class: "grid g2 mt" }); g3.append(p5, p6); c.appendChild(g3); }
  const isSlant = ax.slant;
  const nOffs = new Set(rows.map(r => r.ground_offset_m)).size, byAlt = isSlant && nOffs === 1;     // one offset: plot against altitude
  const envX = byAlt ? "altitude" : "ground offset";
  const p7 = h("div", { class: "panel" }, h("div", { class: "panel-title" }, `Operating envelope: source power vs ${envX}`, info("slant"), h("span", { class: "r hint" }, byAlt ? `ground offset ${fmtDist(rows[0].ground_offset_m)}` : "one line per altitude")));
  const c7 = h("div"); p7.appendChild(c7);
  const p8 = h("div", { class: "panel" }, h("div", { class: "panel-title" }, `Operating envelope: coverage vs ${envX}`, info("slant")));
  const c8 = h("div"); p8.appendChild(c8);
  if (isSlant && multi && !envD) { const g4 = h("div", { class: "grid g2 mt" }); g4.append(p7, p8); c.appendChild(g4); }

  const rect = rectGeom(sp);
  function drawMap() {
    const r = rows[S.rangeIdx];
    mapTitle.textContent = r.altitude_m != null ? `Power density · ${caseLabel(r)}` : `Power density at ${fmtDist(r.range_m)}`;
    mapSub.textContent = r.altitude_m != null ? `on the rectenna surface · slant ${fmtDist(r.range_m)} · incidence ψ ${fmt(r.incidence_deg, 1)}° · ${fmt(r.inband_pct, 1)} % in band`
      : `${fmt(r.inband_pct, 1)} % of the rectenna in band · source ${fmtPower(r.source_W)}`;
    heatmap(mapBox, d, r, rect);
  }
  function renderStats() {
    const r = rows[S.rangeIdx];
    const mean = r.rectenna_W / rect.area;
    const horn = r.horn_W ?? r.source_W * Math.pow(10, -sp.line_loss_db / 10);
    const coll = r.beam_collection_pct ?? 100 * r.rectenna_W / horn;
    const [dcV, dcU] = powerParts(r.rectenna_W * S.dcEff / 100);
    const e2e = r.end_to_end_pct ?? 100 * r.rectenna_W / r.source_W;
    const inb = r.inband_pct;
    const status = inb >= 80 ? ["good", "Good coverage"] : inb >= 50 ? ["warn", "Partial coverage"] : ["crit", "Poor coverage"];
    const over = r.s_max / sp.s_hi;
    stBox.replaceChildren(
      h("div", { class: "flex mb-12" }, h("span", { class: "kpi", style: { flex: 1, padding: "10px 12px" } },
        h("span", { class: "k" }, "Rectenna area in band"), h("span", { class: "v num" }, fmt(inb, 1), h("small", null, "%")),
        h("span", { class: "badge " + status[0] }, svgIcon(status[0] === "good" ? IC.check : IC.warn, 12), status[1])),
        h("span", { class: "kpi", style: { flex: 1, padding: "10px 12px" } },
        h("span", { class: "k" }, "DC estimate"), h("span", { class: "v num" }, dcV, h("small", null, dcU)),
        h("span", { class: "s" }, `at η = ${S.dcEff} %`))),
      h("dl", { class: "kv" },
        h("dt", null, "Set the source to"), h("dd", null, h("b", null, fmtPower(r.source_W)), sp.sizing_objective === "min_power" ? ` (least power for ≥ ${fmt(sp.coverage_target_pct, 0)} % in band)` : ` (rating ${fmtPower(sp.power_w)})`),
        h("dt", null, isFan(d) ? "Feed input power" : "Horn input (port) power"), h("dd", null, fmtPower(horn)),
        h("dt", null, "RF on the rectenna"), h("dd", null, fmtPower(r.rectenna_W)),
        h("dt", null, isFan(d) ? "Feed → rectenna" : "Horn → rectenna"), h("dd", null, fmt(coll, 1) + (isFan(d) ? " % of feed input" : " % of horn input")),
        h("dt", null, "End to end (RF)"), h("dd", null, fmt(e2e, 1) + " % of source power"),
        h("dt", null, "Density min / mean / max"), h("dd", null, `${fmt(r.s_min, 1)} / ${fmt(mean, 1)} / ${fmt(r.s_max, 1)} W/m²`),
        h("dt", null, "Uniformity (min/max)"), h("dd", null, fmt(100 * r.s_min / r.s_max, 0) + " %"),
        "inband_if_not_aimed_pct" in r ? [h("dt", null, "If not aimed (squint)"), h("dd", null, fmt(r.inband_if_not_aimed_pct, 1) + " % in band")] : null,
        r.altitude_m != null ? [h("dt", null, "Slant geometry"), h("dd", null, `R ${fmtDist(r.range_m)}, elevation ${fmt(r.elevation_deg, 1)}°, incidence ψ ${fmt(r.incidence_deg, 1)}°, surface factor ${fmt(r.surface_factor, 3)}`)] : null,
        r.beam ? beamRows(r.beam, planeRect(r, rect)) : null,
        over > 1.5 ? h("dd", { style: { gridColumn: "1 / -1", margin: "6px 0 0" } }, h("div", { class: "callout warn" }, svgIcon(IC.warn, 18),
          h("div", null, h("b", null, `Peak ${fmt(r.s_max, 0)} W/m² is ${fmt(over, 1)}× the band limit. `),
            "The optimiser maximises the in-band share, so a hot spot elsewhere is not penalised — check rectifier overload and RF-exposure limits."))) : null,
        h("dt", { style: { gridColumn: "1 / -1", marginTop: "8px", fontWeight: 600, color: "var(--text-primary)" } }, h("span", { class: "flex gap-4" }, "Focus setting", info("focus"))),
        settingText(r).map(([k, v]) => [h("dt", null, k), h("dd", null, v)])));
    renderPanels();
  }
  function renderPanels() {
    if (!hasPanels) return;
    const r = rows[S.rangeIdx], ps = r.panels || [];
    const tone = (v) => v >= tgt - 0.05 ? "good" : v >= 0.6 * tgt ? "warn" : "crit";
    const chart = h("div");
    const tb = h("table", { class: "t" },
      h("thead", null, h("tr", null, ["Panel", "Side", "Area (m²)", "In band", "Min / mean / max (W/m²)", "RF on panel"].map((t, i) => h("th", { class: i > 1 ? "n" : "" }, t)))),
      h("tbody", null, ps.map(p => h("tr", null, h("td", null, p.name), h("td", null, p.side), h("td", { class: "n" }, fmt(p.area_m2, 3)),
          h("td", { class: "n" }, h("span", { class: "badge " + tone(p.inband_pct) }, fmt(p.inband_pct, 1) + " %")),
          h("td", { class: "n" }, `${fmt(p.s_min, 1)} / ${fmt(p.s_mean, 1)} / ${fmt(p.s_max, 1)}`), h("td", { class: "n" }, fmtPower(p.rectenna_W)))),
        h("tr", { class: "sel" }, h("td", null, h("b", null, "Total")), h("td"), h("td", { class: "n" }, fmt(rect.area, 3)),
          h("td", { class: "n" }, h("b", null, fmt(r.inband_pct, 1) + " %")),
          h("td", { class: "n" }, `${fmt(r.s_min, 1)} / ${fmt(r.rectenna_W / rect.area, 1)} / ${fmt(r.s_max, 1)}`), h("td", { class: "n" }, fmtPower(r.rectenna_W)))));
    panBox.replaceChildren(h("div", { class: "grid g2" }, chart, h("div", { class: "table-wrap" }, tb)));
    requestAnimationFrame(() => Charts.hbars(chart, { aria: `In-band coverage per panel · ${caseLabel(r)}`, xlabel: "Panel area in band (%)",
      fmt: (x) => fmt(x, 1) + " %", items: ps.map(p => ({ label: p.name, value: p.inband_pct, sub: `${p.side}, ${fmt(p.area_m2, 3)} m²`,
        color: { good: "var(--series-3)", warn: "var(--series-4)", crit: "var(--series-8)" }[tone(p.inband_pct)] })) }));
  }
  function beamRows(b, pr) {
    const w = (m, deg) => m == null ? "beyond the cut" : `${fmt(m, 2)} m (${fmt(deg, 2)}°)`;
    // spot width / rectenna extent along the same beam-plane axis (slant: the projected rectenna)
    const ex = pr.x1 - pr.x0, ey = pr.y1 - pr.y0;
    const rel = (mx, my) => mx == null && my == null ? "" : ` · ${mx == null ? "—" : fmt(mx / ex, 1) + "×"} / ${my == null ? "—" : fmt(my / ey, 1) + "×"} the rectenna (x / y)`;
    return [
      h("dt", { style: { gridColumn: "1 / -1", marginTop: "8px", fontWeight: 600, color: "var(--text-primary)" } }, h("span", { class: "flex gap-4" }, "Gain and beamwidth", info("beam"))),
      h("dt", null, "Gain, far field at this focus"), h("dd", null, fmt(b.gain_ff_dBic, 2) + " dBic"),
      h("dt", null, "Gain at this range"), h("dd", null, h("b", null, fmt(b.gain_at_range_dBic, 2) + " dBic"), ` (4πR²·S_peak / ${isFan(d) ? "P_feed" : "P_horn"}, peak ${fmt(b.s_peak_W_m2, 1)} W/m²)`),
      h("dt", null, "−3 dB spot, x × y"), h("dd", null, `${w(b.bw3_x_m, b.bw3_x_deg)} × ${w(b.bw3_y_m, b.bw3_y_deg)}`, h("small", { class: "hint" }, rel(b.bw3_x_m, b.bw3_y_m))),
      h("dt", null, "−10 dB spot, x × y"), h("dd", null, `${w(b.bw10_x_m, b.bw10_x_deg)} × ${w(b.bw10_y_m, b.bw10_y_deg)}`, h("small", { class: "hint" }, rel(b.bw10_x_m, b.bw10_y_m)))];
  }
  function drawCuts() {
    const r = rows[S.rangeIdx];
    const m = viewMap(r);
    if (!m && !r.profile_rho_m) { cutBox.replaceChildren(h("p", { class: "hint" }, "No field data stored for this file — re-evaluate to generate maps.")); return; }
    let sx, sy;
    if (m) {
      const ix = Math.floor(m.x_m.length / 2), iy = Math.floor(m.y_m.length / 2);   // centre column / row (maps need not be square)
      sx = m.x_m.map((x, i) => [x, m.S_W_m2[i][iy]]);
      sy = m.y_m.map((y, j) => [y, m.S_W_m2[ix][j]]);
    } else {
      const pr = r.profile_rho_m.map((x, i) => [x, r.profile_W_m2[i]]);
      sx = pr.slice().reverse().map(p => [-p[0], p[1]]).concat(pr.slice(1)); sy = sx;
    }
    const pr = planeRect(r, rect);
    const g3 = h("div", { class: "grid g2" }); const a = h("div"), b = h("div"); g3.append(a, b);
    cutBox.replaceChildren(g3);
    const pk = Math.max(...sx.concat(sy).map(p => p[1]).filter(isFinite), (r.beam && r.beam.s_peak_W_m2) || 0);
    const ref = (pts, db) => ({ name: `−${db} dB`, color: "var(--text-muted)", dash: db === 3 ? "5 4" : "2 4", marker: false, width: 1.2,
      pts: [[pts[0][0], pk * Math.pow(10, -db / 10)], [pts[pts.length - 1][0], pk * Math.pow(10, -db / 10)]] });
    const opt = (pts, lab, edges, col) => ({ height: 210, aria: lab, legend: true, series: [{ name: lab, color: col, pts, marker: false }, ref(pts, 3), ref(pts, 10)],
      x: { label: lab + " (m)" }, y: { label: "W/m²", min: 0, unit: "W/m²", cap: Math.max(2.5 * sp.s_hi, 60) },
      band: { lo: sp.s_lo, hi: sp.s_hi, label: `${fmt(sp.s_lo, 0)}–${fmt(sp.s_hi, 0)} W/m²` }, vlines: edges.map(x => ({ x })),
      tipX: (x) => `${lab} = ${x.toFixed(3)} m` });
    Charts.line(a, opt(sx, "x", [pr.x0, pr.x1], "var(--series-1)"));
    Charts.line(b, opt(sy, "y", [pr.y0, pr.y1], "var(--series-2)"));
  }
  function drawRangeCharts() {
    if (!multi) return;
    const xs = ax.axis, X = ax.x, tipX = ax.tip;
    const vl = [{ x: X(rows[S.rangeIdx]) }];
    const pick = (x) => { const i = ax.idx(x); if (i >= 0) setIdx(i); };
    Charts.line(c1, { height: 220, aria: "Density range vs " + vsD, vlines: vl, tipX, onClick: pick, series: [
      { name: "max", color: "var(--series-8)", pts: rows.map(r => [X(r), r.s_max]) },
      { name: "mean", color: "var(--series-1)", pts: rows.map(r => [X(r), r.rectenna_W / rect.area]) },
      { name: "min", color: "var(--series-7)", pts: rows.map(r => [X(r), r.s_min]) }],
      band: { lo: sp.s_lo, hi: sp.s_hi, legend: "target band" }, x: xs, y: { label: "W/m²", min: 0, unit: "W/m²", cap: Math.max(2.5 * sp.s_hi, 60) } });
    Charts.line(c2, { height: 220, aria: "Efficiency vs " + vsD, vlines: vl, tipX, onClick: pick, series: [
      { name: "Horn → rectenna (rectenna RF / horn input)", color: "var(--series-3)", pts: rows.map(r => [X(r), r.beam_collection_pct ?? 100 * r.rectenna_W / (r.source_W * Math.pow(10, -sp.line_loss_db / 10))]) },
      { name: "End to end (rectenna / source)", color: "var(--series-1)", pts: rows.map(r => [X(r), r.end_to_end_pct ?? 100 * r.rectenna_W / r.source_W]) }],
      x: xs, y: { label: "%", min: 0, unit: "%" } });
    if (isSlant && !envD) {
      const alts = [...new Set(rows.map(r => r.altitude_m))].sort((a, b) => a - b);
      const kft = (a) => `${+(a / M_PER_FT / 1000).toFixed(1)} kft`;
      const offKm = rows.some(r => r.ground_offset_m >= 1000);
      const ser = (f) => byAlt
        ? [{ name: `ground offset ${fmtDist(rows[0].ground_offset_m)}`, color: SERIES[0], pts: rows.map(r => [r.altitude_m / M_PER_FT / 1000, f(r)]) }]
        : alts.map((a, i) => ({ name: kft(a), color: SERIES[i % SERIES.length],
            pts: rows.filter(r => r.altitude_m === a).map(r => [offKm ? r.ground_offset_m / 1000 : r.ground_offset_m, f(r)]) }));
      const xo = byAlt ? { label: "Rectenna altitude (kft)", unit: "kft" } : { label: `Ground offset (${offKm ? "km" : "m"})`, unit: offKm ? "km" : "m" };
      Charts.line(c7, { height: 220, aria: "Source power vs " + envX, legend: true, series: ser(r => r.source_W), x: xo, y: { label: "source power", min: 0, fmt: fmtPowerTick, tipFmt: fmtPower } });
      Charts.line(c8, { height: 220, aria: "Coverage vs " + envX, legend: true, series: ser(r => r.inband_pct), x: xo, y: { label: "% in band", min: 0, max: 100, unit: "%" } });
    }
    if (hasBeam) {
      const v = (r, k) => r.beam[k] == null ? NaN : r.beam[k];
      // rectenna extent along each beam-plane axis (slant: the projected footprint, so it changes with the case)
      const ext = rows.map(r => { const pr = planeRect(r, rect); return [pr.x1 - pr.x0, pr.y1 - pr.y0]; });
      const sameXY = ext.every(e => Math.abs(e[0] - e[1]) < 1e-6 * Math.max(1, e[0]));
      Charts.line(c5, { height: 220, aria: "Beamwidth vs " + vsD, vlines: vl, tipX, onClick: pick, legend: true, series: [
        { name: "−3 dB, x", color: "var(--series-1)", pts: rows.map(r => [X(r), v(r, "bw3_x_m")]) },
        { name: "−3 dB, y", color: "var(--series-2)", pts: rows.map(r => [X(r), v(r, "bw3_y_m")]) },
        { name: "−10 dB, x", color: "var(--series-1)", dash: "5 4", pts: rows.map(r => [X(r), v(r, "bw10_x_m")]) },
        { name: "−10 dB, y", color: "var(--series-2)", dash: "5 4", pts: rows.map(r => [X(r), v(r, "bw10_y_m")]) }]
        .concat(sameXY ? [{ name: "rectenna", color: "var(--text-muted)", dash: "2 3", marker: false, pts: rows.map((r, i) => [X(r), ext[i][0]]) }]
          : [{ name: "rectenna extent, x", color: "var(--series-1)", dash: "1 3", marker: false, pts: rows.map((r, i) => [X(r), ext[i][0]]) },
             { name: "rectenna extent, y", color: "var(--series-2)", dash: "1 3", marker: false, pts: rows.map((r, i) => [X(r), ext[i][1]]) }]),
        x: xs, y: { label: "spot width (m)", min: 0, unit: "m" } });
      Charts.line(c6, { height: 220, aria: "Gain vs " + vsD, vlines: vl, tipX, onClick: pick, legend: true, series: [
        { name: "far field, at this focus setting", color: "var(--series-3)", pts: rows.map(r => [X(r), v(r, "gain_ff_dBic")]) },
        { name: "at the rectenna range (4πR²S_peak/P_horn)", color: "var(--series-4)", pts: rows.map(r => [X(r), v(r, "gain_at_range_dBic")]) }],
        x: xs, y: { label: "gain (dBic)", unit: "dBic", min: Math.floor(Math.min(...rows.flatMap(r => [v(r, "gain_ff_dBic"), v(r, "gain_at_range_dBic")]).filter(isFinite)) - 2) } });
    }
  }
  requestAnimationFrame(() => { if (!c.isConnected) return; drawMap(); renderStats(); drawCuts(); drawRangeCharts(); });
}
export function rectGeom(sp) {
  const shape = sp.rectenna_shape || "square", w = sp.rectenna_side_m, hh = shape === "rectangle" ? sp.rectenna_height_m : w;
  if (shape === "panels") {
    const ps = sp.rectenna_panels || [];
    return { shape, w: Math.max(0, ...ps.map(p => p.area_m2 / (p.span_tip_m - p.span_root_m))), h: 2 * Math.max(0, ...ps.map(p => p.span_tip_m)), area: areaOf(sp) };
  }
  return { shape, w, h: hh, area: shape === "circle" ? Math.PI * w * w / 4 : w * hh };
}
const DB_LEVELS = [[1, "1 3"], [3, null], [6, "6 3"], [10, "2 4"]];
export function contourPath(val, xs, ys, L, X, Y) {
  // marching squares; corners: bit0 (i,j), bit1 (i+1,j), bit2 (i+1,j+1), bit3 (i,j+1)
  const segs = { 1: [[3, 0]], 2: [[0, 1]], 3: [[3, 1]], 4: [[1, 2]], 5: [[3, 0], [1, 2]], 6: [[0, 2]], 7: [[3, 2]],
                 8: [[2, 3]], 9: [[0, 2]], 10: [[0, 1], [2, 3]], 11: [[1, 2]], 12: [[1, 3]], 13: [[0, 1]], 14: [[0, 3]] };
  const ip = (a, b, va, vb) => a + (L - va) / (vb - va) * (b - a);
  let d = "";
  const pts = [];
  for (let i = 0; i + 1 < xs.length; i++) for (let j = 0; j + 1 < ys.length; j++) {
    const v00 = val(i, j), v10 = val(i + 1, j), v11 = val(i + 1, j + 1), v01 = val(i, j + 1);
    if (!(isFinite(v00) && isFinite(v10) && isFinite(v11) && isFinite(v01))) continue;
    const code = (v00 >= L) | (v10 >= L) << 1 | (v11 >= L) << 2 | (v01 >= L) << 3;
    if (!segs[code]) continue;
    const e = [[ip(xs[i], xs[i + 1], v00, v10), ys[j]], [xs[i + 1], ip(ys[j], ys[j + 1], v10, v11)],
               [ip(xs[i], xs[i + 1], v01, v11), ys[j + 1]], [xs[i], ip(ys[j], ys[j + 1], v00, v01)]];
    for (const [a, b] of segs[code]) {
      const p = [X(e[a][0]), Y(e[a][1])], q = [X(e[b][0]), Y(e[b][1])];
      d += `M${p[0].toFixed(1)} ${p[1].toFixed(1)}L${q[0].toFixed(1)} ${q[1].toFixed(1)}`;
      pts.push(p, q);
    }
  }
  return { d, pts };
}
/* the map shown for a row: the full-beam map when that view is chosen and stored, else the rectenna map */
const viewMap = (r) => S.mapView === "beam" && r.map && r.map.wide ? r.map.wide : r.map;
export function heatmap(box, d, r, rect) {
  box.replaceChildren();
  const sp = d.spec;
  const mp = viewMap(r), wideView = !!(r.map && mp !== r.map), noWide = S.mapView === "beam" && r.map && !r.map.wide;
  let xs, ys, val;
  if (mp) { xs = mp.x_m; ys = mp.y_m; val = (i, j) => mp.S_W_m2[i][j]; }
  else if (r.profile_rho_m) {
    const n = 41, half = 0.8 * Math.max(rect.w, rect.h);
    xs = Array.from({ length: n }, (_, i) => -half + 2 * half * i / (n - 1)); ys = xs;
    const step = r.profile_rho_m[1] - r.profile_rho_m[0];
    val = (i, j) => { const rr = Math.hypot(xs[i], ys[j]) / step, k = Math.floor(rr);
      if (k >= r.profile_W_m2.length - 1) return NaN; const f = rr - k; return r.profile_W_m2[k] * (1 - f) + r.profile_W_m2[k + 1] * f; };
  } else {
    box.appendChild(h("div", { class: "callout note" }, svgIcon(IC.info, 18), h("div", null, "This design file has no stored field maps. ",
      h("button", { class: "btn sm", onclick: () => openSpecForm("eval", d) }, "Re-evaluate to generate them"))));
    return;
  }
  const nx = xs.length, ny = ys.length;
  const fs = Math.round(11 * Math.max(1, 486 / Math.max(240, (box.clientWidth || 486) - (window.innerWidth < 560 ? 0 : 74))));
  const dx = xs[1] - xs[0], dy = ys[1] - ys[0];
  const x0 = xs[0] - dx / 2, y0 = ys[0] - dy / 2, ex = dx * nx, ey = dy * ny;
  // the longer extent gets 440 px and the shorter one its share; maps longer than MAXR:1 (wing panels) stretch the short axis
  const P = 440, MAXR = 3.2;
  let Px = ex >= ey ? P : P * ex / ey, Py = ey >= ex ? P : P * ey / ex, vex = 1;
  if (Px / Py > MAXR) { vex = Px / MAXR / Py; Py = Px / MAXR; } else if (Py / Px > MAXR) { vex = Py / MAXR / Px; Px = Py / MAXR; }
  const M = { l: 18 + 3.8 * fs, b: 12 + 3 * fs, t: 6, r: 6 }, W = M.l + Px + M.r, Hh = M.t + Py + M.b;   // tick labels + an axis-title row / column
  const ox = M.l, oy = M.t;
  const tickStyle = `fill: var(--text-muted); font: ${fs}px var(--sans)`;
  const X = (x) => ox + (x - x0) / ex * Px, Y = (y) => oy + Py - (y - y0) / ey * Py;
  let vmax = 0; for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) { const v = val(i, j); if (isFinite(v)) vmax = Math.max(vmax, v); }
  const capRaw = Math.max(sp.s_hi * 1.5, Math.min(vmax, sp.s_hi * 3));
  const ct = Charts.niceTicks(0, capRaw, 5), cmax = ct[ct.length - 1];
  const stops = seqStops();
  const C = { below: parseColor(cssVar("--band-below")), inb: parseColor(cssVar("--band-in")), above: parseColor(cssVar("--band-above")) };
  const cls = (v) => !isFinite(v) ? -9 : v < sp.s_lo ? -1 : v > sp.s_hi ? 1 : 0;
  const inside = planeRect(r, rect).inside;           // slant: the projected footprint (beam-plane X = height × cos ψ)
  const prr = planeRect(r, rect);
  // raster: one pixel per cell, scaled without smoothing
  const cv = document.createElement("canvas"); cv.width = nx; cv.height = ny;
  const cx = cv.getContext("2d"), img = cx.createImageData(nx, ny);
  for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) {
    const v = val(i, j), k = 4 * ((ny - 1 - j) * nx + i);
    let rgb;
    if (!isFinite(v)) { img.data[k + 3] = 0; continue; }
    if (S.mapMode === "band") rgb = v < sp.s_lo ? C.below : v > sp.s_hi ? C.above : C.inb;
    else rgb = lerpColor(stops, v / cmax).match(/\d+/g).map(Number);
    img.data[k] = rgb[0]; img.data[k + 1] = rgb[1]; img.data[k + 2] = rgb[2]; img.data[k + 3] = 255;
  }
  cx.putImageData(img, 0, 0);
  const wrap = h("div", { class: "heat-wrap" });
  const svg = Charts.svgEl("svg", { viewBox: `0 0 ${W} ${Hh}`, role: "img", "aria-label": `Power density map at ${caseLabel(r)}; ${fmt(r.inband_pct, 0)} % of the rectenna in band. Focus it and use the arrow keys to read the cells` });
  Charts.svgEl("image", { href: cv.toDataURL(), x: ox, y: oy, width: Px, height: Py, preserveAspectRatio: "none", style: "image-rendering: pixelated; image-rendering: crisp-edges" }, svg);
  // dim everything outside the rectenna
  const hx = rect.w / 2, hy = rect.h / 2;
  const pathOf = (pts) => "M" + pts.map(p => `${X(p[0]).toFixed(1)} ${Y(p[1]).toFixed(1)}`).join("L") + "Z";
  const poly = prr.polys ? prr.polys.map(pathOf).join(" ") : r.footprint ? pathOf(r.footprint) : null;
  const hole = poly ? poly : rect.shape === "circle"
    ? `M${X(-hx)} ${Y(0)} a${hx / ex * Px} ${hx / ey * Py} 0 1 0 ${2 * hx / ex * Px} 0 a${hx / ex * Px} ${hx / ey * Py} 0 1 0 ${-2 * hx / ex * Px} 0Z`
    : `M${X(-hx)} ${Y(hy)} H${X(hx)} V${Y(-hy)} H${X(-hx)} Z`;
  if (!wideView) Charts.svgEl("path", { d: `M${ox} ${oy} H${ox + Px} V${oy + Py} H${ox} Z ${hole}`, "fill-rule": "evenodd", fill: "var(--surface-1)", opacity: 0.5 }, svg);
  // band contours (continuous view): edges between cells of different band class
  if (S.mapMode !== "band") {
    let dd = "";
    for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) {
      const c0 = cls(val(i, j));
      if (i + 1 < nx && cls(val(i + 1, j)) !== c0) { const xe = X(xs[i] + dx / 2); dd += `M${xe.toFixed(1)} ${Y(ys[j] + dy / 2).toFixed(1)}V${Y(ys[j] - dy / 2).toFixed(1)}`; }
      if (j + 1 < ny && cls(val(i, j + 1)) !== c0) { const ye = Y(ys[j] + dy / 2); dd += `M${X(xs[i] - dx / 2).toFixed(1)} ${ye.toFixed(1)}H${X(xs[i] + dx / 2).toFixed(1)}`; }
    }
    Charts.svgEl("path", { d: dd, fill: "none", stroke: "var(--text-primary)", "stroke-width": 1.4, "stroke-linecap": "round" }, svg);
  }
  // dB-drop contours from the peak density (marching squares, linear interpolation along cell edges)
  if (S.contours) {
    const peak = Math.max(vmax, (r.beam && r.beam.s_peak_W_m2) || 0);
    const placed = [], smallMap = (box.clientWidth || 486) < 420 || Math.min(Px, Py) < 220;
    DB_LEVELS.forEach(([db, dash], k) => {
      const { d: cd, pts } = contourPath(val, xs, ys, peak * Math.pow(10, -db / 10), X, Y);
      if (!cd) return;
      Charts.svgEl("path", { d: cd, fill: "none", stroke: "rgba(0,0,0,0.55)", "stroke-width": 3.2, "stroke-linejoin": "round" }, svg);
      Charts.svgEl("path", { d: cd, fill: "none", stroke: "#fff", "stroke-width": 1.4, "stroke-dasharray": dash, "stroke-linejoin": "round" }, svg);
      // each level labelled in its own direction from the centre, trying further directions until its box overlaps no earlier label
      if (db === 1 && smallMap) return;                       // narrow maps: the −1 dB ring sits too close to −3 dB to label
      const cxp = ox + Px / 2, cyp = oy + Py / 2, tw = 4.2 * fs;
      const order = [60, 30, 0, -30, -60, 90, 120, 150, 180, -90, -120, -150].map(a => a + 15 * (k % 2)).slice(k % 4).concat([60, 30, 0, -30].slice(0, k % 4));
      let lx = null, ly = null;
      for (const deg of order) {
        const ang = deg * Math.PI / 180;
        let best = null, bs = -Infinity;
        for (const t of pts) { const sc = (t[0] - cxp) * Math.cos(ang) - (t[1] - cyp) * Math.sin(ang); if (sc > bs) { bs = sc; best = t; } }
        if (!best) break;
        const x1 = Math.min(ox + Px - 2, Math.max(ox + 2 + tw, best[0] - 3)), y1 = Math.min(oy + Py - 3, Math.max(oy + fs, best[1] - 3));
        const box = [x1 - tw, y1 - 1.2 * fs, x1 + 2, y1 + 0.5 * fs];
        if (placed.some(q => !(box[2] < q[0] || box[0] > q[2] || box[3] < q[1] || box[1] > q[3]))) continue;
        placed.push(box); lx = x1; ly = y1; break;
      }
      if (lx === null) return;
      Charts.svgText(svg, lx, ly, `−${db} dB`, { "text-anchor": "end", style: `fill: var(--text-primary); font: 600 ${fs}px var(--sans); paint-order: stroke; stroke: var(--surface-1); stroke-width: 3.5px; stroke-linejoin: round` });
    });
  }
  const ground = sp.multipath && sp.geometry !== "slant";    // positive vertical coordinate is up: the ground is on the − side
  if (ground) {                                       // a thick edge on the ground side; the words go in the caption
    const vx = sp.vertical_axis !== "y";
    Charts.svgEl("line", Object.assign(vx ? { x1: ox - 3, x2: ox - 3, y1: oy, y2: oy + Py } : { x1: ox, x2: ox + Px, y1: oy + Py + 3, y2: oy + Py + 3 },
      { stroke: "var(--series-6)", "stroke-width": 4 }), svg);
  }
  const oStyle = { fill: "none", stroke: "var(--text-primary)", "stroke-width": 2, "stroke-dasharray": "6 4" };
  if (poly) Charts.svgEl("path", { d: poly, ...oStyle }, svg);
  else if (rect.shape === "circle") Charts.svgEl("ellipse", { cx: X(0), cy: Y(0), rx: hx / ex * Px, ry: hx / ey * Py, ...oStyle }, svg);
  else Charts.svgEl("rect", { x: X(-hx), y: Y(hy), width: 2 * hx / ex * Px, height: 2 * hy / ey * Py, ...oStyle }, svg);
  // axes in metres
  Charts.svgEl("rect", { x: ox, y: oy, width: Px, height: Py, fill: "none", stroke: "var(--axis)" }, svg);
  const tk = Charts.niceTicks(x0, x0 + ex, Math.max(2, Math.round(6 * Px / P))), tf = Charts.stepFmt(tk.step || 0.1);
  for (const t of tk) {
    if (t < x0 - 1e-9 || t > x0 + ex + 1e-9) continue;
    Charts.svgEl("line", { x1: X(t), x2: X(t), y1: oy + Py, y2: oy + Py + 4, stroke: "var(--axis)" }, svg);
    Charts.svgText(svg, X(t), oy + Py + 4 + fs * 1.1, minus(tf(t)), { "text-anchor": "middle", style: tickStyle });
  }
  const tky = Charts.niceTicks(y0, y0 + ey, Math.max(2, Math.round(6 * Py / P)));
  for (const t of tky) {
    if (t < y0 - 1e-9 || t > y0 + ey + 1e-9) continue;
    Charts.svgEl("line", { x1: ox - 4, x2: ox, y1: Y(t), y2: Y(t), stroke: "var(--axis)" }, svg);
    Charts.svgText(svg, ox - 7, Y(t) + 3.5, minus(tf(t)), { "text-anchor": "end", style: tickStyle });
  }
  Charts.svgText(svg, ox + Px / 2, Hh - 4, "x (m)", { "text-anchor": "middle", style: tickStyle });
  Charts.svgText(svg, fs, oy + Py / 2, "y (m)", { "text-anchor": "middle", transform: `rotate(-90 ${fs} ${oy + Py / 2})`, style: tickStyle });
  const hover = Charts.svgEl("rect", { width: Px / nx, height: Py / ny, fill: "none", stroke: "var(--text-primary)", "stroke-width": 1.5, visibility: "hidden", "pointer-events": "none" }, svg);
  const readout = h("div", { class: "sr-only", "aria-live": "polite", "aria-atomic": "true" });     // the hovered / focused cell, for screen readers
  const probe = (evt, i, j) => {
    const v = val(i, j);
    hover.setAttribute("x", X(xs[i] - dx / 2)); hover.setAttribute("y", Y(ys[j] + dy / 2)); hover.setAttribute("visibility", "visible");
    const st = !isFinite(v) ? "—" : v < sp.s_lo ? "↓ below band" : v > sp.s_hi ? "↑ above band" : "✓ in band";
    const on = inside(xs[i], ys[j]) ? "yes" : "no", dens = isFinite(v) ? v.toFixed(1) + " W/m²" : "—";
    Charts.showTip(evt, `x ${xs[i].toFixed(3)} m, y ${ys[j].toFixed(3)} m`, [
      { name: "Power density", value: dens }, { name: "Band", value: st }, { name: "On the rectenna", value: on }]);
    readout.textContent = `x ${xs[i].toFixed(3)} m, y ${ys[j].toFixed(3)} m: ${dens}, ${st.replace(/^[^a-z]+/, "")}, on the rectenna: ${on}`;
  };
  const hideProbe = () => { hover.setAttribute("visibility", "hidden"); Charts.hideTip(); };
  svg.addEventListener("pointermove", (evt) => {
    const b = svg.getBoundingClientRect();
    const px = (evt.clientX - b.left) * W / b.width - ox, py = (evt.clientY - b.top) * Hh / b.height - oy;
    const i = Math.floor(px / Px * nx), j = ny - 1 - Math.floor(py / Py * ny);
    if (i < 0 || j < 0 || i >= nx || j >= ny) hideProbe(); else probe(evt, i, j);
  });
  svg.addEventListener("pointerleave", hideProbe);
  let ci = Math.floor(nx / 2), cj = Math.floor(ny / 2);            // keyboard cell: arrow keys step it, the readout announces it
  svg.setAttribute("tabindex", "0");
  svg.addEventListener("keydown", (evt) => {
    const d = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, 1], ArrowDown: [0, -1] }[evt.key];
    if (!d) return;
    evt.preventDefault();
    ci = Math.max(0, Math.min(nx - 1, ci + d[0])); cj = Math.max(0, Math.min(ny - 1, cj + d[1]));
    const b = svg.getBoundingClientRect();
    probe({ clientX: b.left + X(xs[ci]) * b.width / W, clientY: b.top + Y(ys[cj]) * b.height / Hh }, ci, cj);
  });
  svg.addEventListener("blur", hideProbe);
  const left = h("div"); left.append(svg, readout);
  left.appendChild(h("div", { class: "hint", style: { display: "flex", justifyContent: "space-between", gap: "10px", marginTop: "4px", flexWrap: "wrap" } },
    h("span", null, `Dashed outline = rectenna${prr.polys ? " panels" : ""}${wideView ? "; full-beam view" : "; area outside it is dimmed"}. Peak in window ${fmt(vmax, 1)} W/m². ${vex > 1.01 ? `Not to scale: the ${Px >= Py ? "y" : "x"} axis is stretched ×${fmt(vex, 1)}.` : "To scale."}${noWide ? " This file has no full-beam map — re-evaluate to add it." : ""}`),
    ground ? h("span", null, h("span", { class: "status-swatch", style: { background: "var(--series-6)", verticalAlign: "middle", marginRight: "4px" } }),
      `ground side (${sp.vertical_axis !== "y" ? "−x" : "−y"}): lower edge ${fmt(sp.rectenna_centre_height_m - (sp.vertical_axis !== "y" || rect.shape !== "rectangle" ? rect.w : rect.h) / 2, 2)} m above the ground`) : null,
    h("span", null, S.mapMode === "band" ? "" : "Black lines = band edges")));
  const scale = h("div", { class: "scale-bar" });
  const rgbs = (c) => `rgb(${c.join(",")})`;
  if (S.mapMode === "band") {
    scale.append(h("div", { style: { fontWeight: 600, color: "var(--text-secondary)" } }, "W/m²"),
      h("div", { style: { display: "grid", gap: "10px", alignContent: "start" } },
        [[C.above, "↑", `> ${fmt(sp.s_hi, 0)}`, "above"], [C.inb, "✓", `${fmt(sp.s_lo, 0)}–${fmt(sp.s_hi, 0)}`, "in band"], [C.below, "↓", `< ${fmt(sp.s_lo, 0)}`, "below"]].map(([col, ic, v, lab]) =>
          h("div", null, h("div", { class: "flex gap-6 nowrap" },
            h("span", { class: "status-swatch", style: { background: rgbs(col), color: "#fff", fontSize: "9px", lineHeight: "12px", textAlign: "center" } }, ic),
            h("b", { style: { color: "var(--text-primary)" } }, v)), h("div", null, lab)))), h("span"));
  } else {
    const grad = `linear-gradient(to top, ${stops.map((c, k) => `rgb(${c.join(",")}) ${(100 * k / (stops.length - 1)).toFixed(0)}%`).join(", ")})`;
    const bar = h("div", { style: { background: grad, borderRadius: "4px", width: "14px", height: "100%", position: "relative", minHeight: "260px", flex: "none" } });
    const labels = h("div", { style: { position: "relative", flex: 1 } });
    for (const t of ct) labels.appendChild(h("span", { class: "num", style: { position: "absolute", left: "2px", bottom: `calc(${100 * t / cmax}% - 7px)`, whiteSpace: "nowrap" } }, fmt(t, 0) + (t === cmax ? "+" : "")));
    for (const v of [sp.s_lo, sp.s_hi]) {
      bar.appendChild(h("div", { style: { position: "absolute", left: "-3px", width: "20px", height: "2px", background: "var(--text-primary)", bottom: `${Math.min(100, 100 * v / cmax)}%` } }));
      labels.appendChild(h("span", { class: "num", style: { position: "absolute", left: "26px", bottom: `calc(${Math.min(100, 100 * v / cmax)}% - 7px)`, fontWeight: 700, color: "var(--text-primary)" } }, "◂" + fmt(v, 0)));
    }
    scale.append(h("div", { style: { fontWeight: 600, color: "var(--text-secondary)" } }, "W/m²"), h("div", { style: { display: "flex", gap: "4px", height: "100%" } }, bar, labels),
      h("div", null, "— band edges"));
  }
  wrap.append(left, scale);
  box.appendChild(wrap);
  const outline = r.footprint || (rect.shape === "circle"
    ? Array.from({ length: 72 }, (_, i) => [rect.w / 2 * Math.cos(2 * Math.PI * i / 72), rect.w / 2 * Math.sin(2 * Math.PI * i / 72)])
    : [[-rect.w / 2, -rect.h / 2], [rect.w / 2, -rect.h / 2], [rect.w / 2, rect.h / 2], [-rect.w / 2, rect.h / 2]]);
  const values = Array.from({ length: nx }, (_, i) => Array.from({ length: ny }, (_, j) => {
    const v = val(i, j); return isFinite(v) ? v : null;
  }));
  Charts.addExportButton(box, { kind: "heatmap", title: `Power density at ${caseLabel(r)}${wideView ? " (full beam)" : ""}`, xlabel: "x (m)", ylabel: "y (m)",
    x: xs, y: ys, values, vmin: 0, vmax: cmax, peak: r.beam && r.beam.s_peak_W_m2, mode: S.mapMode,
    band: [sp.s_lo, sp.s_hi], outlines: prr.polys || [outline] });
}
