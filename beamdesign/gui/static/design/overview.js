/* design/overview.js */
import { redrawKeepScroll } from "../app.js";
import { info } from "../eqref.js";
import { go } from "../router.js";
import { S, dishText, isFan, ls } from "../state.js";
import { IC, copyBtn, h, svgIcon } from "../util/dom.js";
import { M_PER_FT, asciiText, caseLabel, fmt, fmtDist, fmtPower, fmtPowerTick, minus, powerParts, prettyNodes, prettyText } from "../util/format.js";
import { tabFlow } from "./flow.js";
import { distAxis, isSlantD } from "./model.js";

// ---------- overview
export function kpi(label, value, unit, sub, eqKey, cls, title) {
  return h("div", { class: "kpi" + (cls ? " " + cls : ""), title: title || null }, h("div", { class: "k" }, label, eqKey ? info(eqKey) : null),
    h("div", { class: "v num" }, value, unit ? h("small", null, unit) : null), sub ? h("div", { class: "s" }, sub) : null);
}
/* the Overview results table: quantity | value | unit | note, built from kpi() cells so labels, links and notes stay as they are */
function readout(cells) {
  const pick = (el, sel) => el.querySelector(sel);
  const rowOf = (el) => {
    const k = pick(el, ".k"), v = pick(el, ".v"), s = pick(el, ".s");
    const unit = v.querySelector("small"); if (unit) unit.remove();
    return h("tr", { class: el.classList.contains("bad") ? "over" : null, title: el.title || null },
      h("th", { scope: "row" }, ...k.childNodes), h("td", { class: "n" }, ...v.childNodes),
      h("td", { class: "u" }, unit ? unit.textContent : ""), h("td", { class: "note" }, ...(s ? s.childNodes : [])));
  };
  const half = Math.ceil(cells.length / 2);
  const tbl = (part) => h("table", { class: "t readout" }, h("tbody", null, ...part.map(rowOf)));
  return h("div", { class: "readout-pair", role: "group", "aria-label": "Key results" }, tbl(cells.slice(0, half)), tbl(cells.slice(half)));
}
export const kpiP = (label, w, sub, eqKey, cls, title) => { const [v, u] = powerParts(w); return kpi(label, v, u, sub, eqKey, cls, title); };
const caseWord = (d) => isSlantD(d) ? "case" : "range";
export function tabOverview(c, d) {
  const p = d.performance, rows = d.operating || [], sp = d.spec, g = d.geometry || {}, fan = isFan(d);
  const minCov = rows.length ? Math.min(...rows.map(r => r.inband_pct)) : NaN;
  const worstRow = rows.find(r => r.inband_pct === minCov);
  const mp = sp.sizing_objective === "min_power";
  const tc = d.tau_check, br = d.back_radiation;
  const lineF = Math.pow(10, -(p.line_loss_dB ?? sp.line_loss_db ?? 0) / 10);
  const ax = distAxis(d);
  const ref = backRef();
  const over = tc && tc.floor_source_W && p.required_source_W ? p.required_source_W / tc.floor_source_W : NaN;
  const missed = mp && p.meets_target === false;
  const bFirst = br ? Object.entries(br.back_density_W_m2 || {})[0] : null;
  const bRef = br ? backRefText(br, ref) : null;
  const top = [
    p.required_source_W != null ? kpiP(mp ? "Source power needed" : "Source power used", p.required_source_W,
      missed ? h("span", { class: "badge crit" }, svgIcon(IC.warn, 12), `misses ${fmt(sp.coverage_target_pct, 0)} %`) : `${fmtPower(p.required_source_W * lineF)} into the ${fan ? "feed" : "horn"}`,
      "sizing_goal", missed ? "bad" : "", mp ? `Least source power that holds every ${caseWord(d)} at ≥ ${fmt(sp.coverage_target_pct, 0)} % in band (search limit ${fmtPower(sp.power_w)})` : `Amplifier rating ${fmtPower(sp.power_w)}`) : null,
    tc && !mp ? kpi("× τ floor", "n/a", "", `floor ${fmtPower(tc.floor_source_W)}`, "tau", "", "fixed-power (best-coverage) design: no power-needed figure to compare with the floor") : null,
    tc && mp ? kpi("× τ floor", missed ? "—" : fmt(over, 2), missed ? "" : "×", `floor ${fmtPower(tc.floor_source_W)}${sp.multipath ? " · indicative" : ""}`, "tau", "",
      `The least source power any aperture of this size could use is ${fmtPower(tc.floor_source_W)} (worst case ${tauCaseLabel(d, tc)}, τ ${fmt(tc.tau_min, 3)})${sp.multipath ? "; free-space bound, the ground reflection is not included" : ""}.`) : null,
    kpi(rows.length > 1 ? "Worst-case coverage" : "Coverage", fmt(minCov, 1), "%", rows.length > 1 ? `mean ${fmt(p.mean_inband_pct, 1)} %` : "of the rectenna in band", "rectenna_metric",
      missed ? "bad" : "", worstRow ? `Worst ${caseWord(d)}: ${caseLabel(worstRow)}` : null),
    br ? kpi(bFirst ? `Behind the dish, ${bFirst[0]}` : "Back radiation", bFirst ? fmtDensityN(bFirst[1]) : fmt(br.front_to_back_dB, 1), bFirst ? "W/m²" : "dB F/B",
      bRef.reached ? h("span", { class: "badge warn" }, `≥ ${fmt(ref, ref < 10 ? 1 : 0)} W/m² within ${fmt(bRef.m, 1)} m`) : `F/B ${fmt(br.front_to_back_dB, 1)} dB · < ${fmt(ref, ref < 10 ? 1 : 0)} W/m² beyond ≈ D`,
      "back_radiation", "", `Front-to-back ${fmt(br.front_to_back_dB, 1)} dB at ${fmtPower(br.horn_power_W)} into the horn. Reference level ${fmt(ref, 1)} W/m² (set on the Losses tab).`) : null,
    fan ? kpi("Aperture", dishText(d), "m", `long × short · aspect ${fmt(g.aspect, 1)}`, "fanbeam", "smallv", `Same area as a Ø ${fmt(((g.equivalent_diameter || {}).mm) / 1000, 2)} m dish`)
        : kpi("Dish diameter", fmt(d.dish_diameter_m, 2), "m", `${fmt(d.dish_diameter_m * 1000 / d.wavelength_mm, 0)} λ`, "paraboloid")];
  const more = [
    kpi("Gain", fmt(p.gain_dBic, 2), "dBic", "far field", "gain", "", "Far-field gain at the nominal focus, LHCP"),
    kpi("Aperture efficiency", fmt(p.aperture_efficiency_pct, 1), "%", null, "gain"),
    kpi("Antenna losses", fmt(p.extra_antenna_loss_dB, 2), "dB", `+ ${fmt(p.line_loss_dB, 2)} dB line`, "diffraction"),
    rows.length > 1 ? kpi("Mean coverage", fmt(p.mean_inband_pct, 1), "%", null, "rectenna_metric") : null,
    mp ? null : kpiP("Max horn power", p.horn_power_max_W, null, "efficiency")];
  // one sentence with the answer, then every figure as a row of a results table (no big-number tiles)
  const worstTxt = isFinite(minCov) ? `${fmt(minCov, 1)} %` : "—";
  const head = p.required_source_W == null ? null : missed
    ? h("p", { class: "headline" }, h("b", { class: "miss" }, `Misses the ${fmt(sp.coverage_target_pct, 0)} % target`),
        ` at the search limit of ${fmtPower(sp.power_w)}: worst ${caseWord(d)} ${worstTxt} of the rectenna in band.`)
    : h("p", { class: "headline" }, h("b", null, fmtPower(p.required_source_W)),
        ` at the source (${fmtPower(p.required_source_W * lineF)} into the ${fan ? "feed" : "horn"}) `,
        mp ? `holds ≥ ${fmt(sp.coverage_target_pct, 0)} % of the rectenna in band${rows.length > 1 ? ` in every ${caseWord(d)}` : ""}; ` : "",
        rows.length > 1 ? `worst ${worstTxt}, mean ${fmt(p.mean_inband_pct, 1)} %.` : `${worstTxt} in band.`);
  if (head) c.appendChild(head);
  c.appendChild(readout([...top, ...more].filter(Boolean)));
  if (d.warnings && d.warnings.length) c.appendChild(warnBox(d.warnings));
  const grid = h("div", { class: "grid g-7-5" });
  const sch = h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Geometry (side view)", h("span", { class: "r hint" }, prettyText(d.schematic && d.schematic.note) || "cross-section through the axis")));
  const schBox = h("div", { class: "schem" });
  sch.appendChild(schBox);
  const keyP = h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Key dimensions", h("span", { class: "r" }, unitSeg(() => redrawKeepScroll()))));
  keyP.appendChild(keyDims(d));
  grid.append(sch, keyP);
  c.appendChild(grid);
  drawSchematic(schBox, d);
  const g2 = h("div", { class: "grid g2 mt" });
  const covP = h("div", { class: "panel" }, h("div", { class: "panel-title" }, `Coverage vs ${vsText(d)}`, info("rectenna_metric"), h("span", { class: "r hint" }, slantEnv(d) && !slantEnv(d).single ? "" : "click a point to inspect it")));
  const covC = h("div"); covP.appendChild(covC);
  const pwP = h("div", { class: "panel" }, h("div", { class: "panel-title" }, `Power vs ${vsText(d)}`, info("efficiency"), h("span", { class: "r hint" }, "log scale")));
  const pwC = h("div"); pwP.appendChild(pwC);
  // one case: a line chart would be a single dot; the power flow below gives that case's budget
  g2.append(covP, pwP);
  if (rows.length > 1) c.appendChild(g2);
  const flowBox = h("div", { class: "mt" }); c.appendChild(flowBox);
  tabFlow(flowBox, d);
  const opP = h("div", { class: "panel mt" }, h("div", { class: "panel-title" }, "Operating summary", info("focus"),
    h("span", { class: "r hint" }, "set the amplifier to the source power; full table under Operating table")));
  const sk = rows.length ? Object.keys(SETTING_LABELS).filter(k => k in rows[0]) : [];
  opP.appendChild(h("div", { class: "table-wrap" }, h("table", { class: "t" },
    h("thead", null, h("tr", null, ax.slant ? [h("th", null, rows.some(r => r.envelope) ? "Case (slant range · angle ψ · heading φ)" : "Case (altitude · ground offset)"), h("th", { class: "n" }, "Slant range"), h("th", { class: "n" }, "Elevation (°)")]
        : h("th", { class: "n" }, `Distance (${ax.km ? "km" : "m"})`),
      h("th", { class: "n" }, "Source power"), h("th", { class: "n" }, "In band (%)"),
      h("th", { class: "n" }, "RF on rectenna"), sk.map(k => h("th", { class: "n" }, SETTING_LABELS[k])))),
    h("tbody", null, rows.map((r, i) => h("tr", { class: "click", tabindex: 0, title: "Open this case in the Performance tab", onclick: () => { S.rangeIdx = i; go("design", d.__id, "performance"); } },
      ax.slant ? [h("td", null, caseLabel(r)), h("td", { class: "n" }, fmtDist(r.range_m)), h("td", { class: "n" }, fmt(r.elevation_deg, 1))]
        : h("td", { class: "n" }, ax.km ? fmt(r.range_m / 1000, 3) : fmt(r.range_m, 1)),
      h("td", { class: "n" }, h("b", null, fmtPower(r.source_W))), h("td", { class: "n" }, fmt(r.inband_pct, 1)),
      h("td", { class: "n" }, fmtPower(r.rectenna_W)), sk.map(k => h("td", { class: "n" }, typeof r[k] === "boolean" ? (r[k] ? "yes" : "no") : minus(fmt(r[k], 1))))))))));
  c.appendChild(opP);
  requestAnimationFrame(() => {
    if (!flowBox.isConnected) return;                 // the user already moved on
    if (rows.length < 2) return;
    coverageChart(covC, d, (i) => { S.rangeIdx = i; go("design", d.__id, "performance"); });
    powerChart(pwC, d);
  });
  if (fan && d.horn && d.horn.kind === "elliptical_feed") c.appendChild(feedPanel(d));
  // how it was sized: the searches and the Granet geometry, collapsed (they explain the design, they are not results)
  // built when first opened, so its charts are measured at their real width
  const sizedBody = (c) => {
  if (d.feed_search && d.feed_search.length) feedSearchPanel(c, d);
  if (d.horn_search && d.horn_search.length) {
    const hs = d.horn_search, ch = hs.find(x => x.chosen) || hs[0];
    const dual = sp.horn_type === "dual_mode";
    const hp = h("div", { class: "panel mt" }, h("div", { class: "panel-title" }, "Horn search", info(dual ? "dual_mode_horn" : "horn_search"),
      h("span", { class: "r hint" }, `${hs.length} ${dual ? "dual-mode (TE11 + TM11)" : "smooth-wall conical"} horns evaluated on this dish; chosen: ${fmt(ch.theta0_deg, 0)}° / ${fmt(ch.taper_dB, 0)} dB / S ${fmt(ch.S, 2)}${ch.aperture_taper_dB != null ? ` / aperture taper ${fmt(ch.aperture_taper_dB, 1)} dB` : ""}`)));
    const hc = h("div"); hp.appendChild(hc);
    const apT = hs.some(x => x.aperture_taper_dB != null);       // shaped Cassegrain: prescribed aperture power taper
    const HC = [["θ₀ (°)", x => fmt(x.theta0_deg, 0)], ["Taper (dB)", x => fmt(x.taper_dB, 0)], ["S", x => fmt(x.S, 2)]]
      .concat(apT ? [["Aperture taper (dB)", x => fmt(x.aperture_taper_dB, 1)]] : [],
        [["Aperture Ø (mm)", x => fmt(x.aperture_diameter_mm, 1)], ["Flare (mm)", x => fmt(x.flare_length_mm, 1)], ["Horn gain (dBic)", x => fmt(x.horn_gain_dBic, 2)],
         ["Mean in band", x => fmt(x.mean_inband_pct, 1) + " %"], ["Worst " + caseWord(d), x => fmt(x.worst_inband_pct, 1) + " %"],
         [mp ? "Source power needed" : "Source power", x => fmtPower(x.required_source_W)], ["Efficiency", x => fmt(x.efficiency_pct, 1) + " %"]])
      .filter(([, f]) => new Set(hs.map(f)).size > 1);                 // a column that never changes says nothing
    const consts = [["θ₀", x => x.theta0_deg, v => fmt(v, 0) + "°"], ["taper", x => x.taper_dB, v => fmt(v, 0) + " dB"], ["S", x => x.S, v => fmt(v, 2)]]
      .concat(apT ? [["aperture taper", x => x.aperture_taper_dB, v => fmt(v, 1) + " dB"]] : []).filter(([, g]) => new Set(hs.map(g)).size === 1);
    const tb = h("table", { class: "t" }, h("thead", null, h("tr", null, HC.map(([t]) => h("th", { class: "n" }, t)))),
      h("tbody", null, hs.slice(0, 12).map(x => h("tr", { class: x.chosen ? "sel" : "" }, HC.map(([, f]) => h("td", { class: "n" }, f(x)))))));
    hp.appendChild(h("div", { class: "table-wrap mt" }, tb));
    hp.appendChild(h("p", { class: "hint mb-0" }, `${hs.length > 12 ? `Best 12 of ${hs.length} horns (chosen highlighted). ` : ""}${consts.length ? "Same for every horn here: " + consts.map(([n, g, f]) => n + " " + f(g(hs[0]))).join(", ") + "." : ""}`));
    c.appendChild(hp);
    const ths = [...new Set(hs.map(x => x.theta0_deg))].sort((a, b) => a - b);
    // the stage-1 grid: its most common flare S (and aperture taper); stage 2 refines S around the winner, so the
    // chosen horn usually sits off the grid and is drawn as its own marker
    const mode = (f) => { const c = new Map(); for (const x of hs) c.set(f(x), (c.get(f(x)) || 0) + 1); return [...c.entries()].sort((a, b) => b[1] - a[1])[0][0]; };
    const gS = mode(x => x.S), gA = apT ? mode(x => x.aperture_taper_dB) : null;
    const yv = (x) => mp ? x.required_source_W : x.mean_inband_pct;
    requestAnimationFrame(() => Charts.line(hc, { height: 220, aria: "Coverage vs horn taper", legend: true,
      series: ths.map((t, i) => ({ name: `θ₀ ${fmt(t, 0)}° (S ${fmt(gS, 2)})`, color: SERIES[i % SERIES.length],
        pts: hs.filter(x => x.theta0_deg === t && x.S === gS && (!apT || x.aperture_taper_dB === gA)).map(x => [x.taper_dB, yv(x)]) })).filter(s => s.pts.length)
        .concat([{ name: `chosen: θ₀ ${fmt(ch.theta0_deg, 0)}°, S ${fmt(ch.S, 2)}${apT ? `, aperture ${fmt(ch.aperture_taper_dB, 1)} dB` : ""}`, color: "var(--text-primary)", marker: true, line: false,
          pts: [[ch.taper_dB, yv(ch)]] }]),
      x: { label: "Horn edge taper (dB)" + (apT ? `, aperture taper ${fmt(gA, 1)} dB` : "") }, y: mp ? { label: "source power needed", min: 0, fmt: fmtPowerTick, tipFmt: fmtPower } : { label: "mean in band (%)", min: 0, max: 100, unit: "%" } }));
  }
  if (d.sizing && d.sizing.length > 1) {
    const xl = fan ? "Long aperture side (m)" : "Dish diameter (m)";
    const sz = h("div", { class: "panel mt" }, h("div", { class: "panel-title" }, fan ? "Aperture sizing search" : "Dish sizing search", info("sizing_goal"), h("span", { class: "r hint" }, mp
      ? `least source power with every ${caseWord(d)} ≥ ${fmt(sp.coverage_target_pct, 0)} % in band; smallest dish within ${fmt(sp.power_tolerance_pct ?? 5, 0)} % of it chosen`
      : `smallest dish within ${fmt(sp.coverage_tolerance_pct ?? 2, 0)} pts of the best was chosen`)));
    const szc = h("div"); sz.appendChild(szc); c.appendChild(sz);
    if (d.sizing.some(s => s.required_source_W != null)) {
      const szp = h("div", { class: "mt" }); sz.appendChild(szp);
      const pw = (s, ok) => [s.D, (ok === undefined || !!s.meets_target === ok) ? s.required_source_W : NaN];
      requestAnimationFrame(() => Charts.line(szp, { height: 220, aria: "Source power needed vs dish size", legend: true,
        series: (mp ? [{ name: `meets ${fmt(sp.coverage_target_pct, 0)} % at every ${caseWord(d)}`, color: "var(--series-3)", pts: d.sizing.map(s => pw(s, true)) },
                       { name: "misses the target (power at its best coverage)", color: "var(--series-8)", pts: d.sizing.map(s => pw(s, false)) }]
                    : [{ name: "Source power at the coverage-maximising settings", color: "var(--series-3)", pts: d.sizing.map(s => pw(s)) }])
          .concat(d.sizing.some(s => s.tau_floor_source_W) ? [{ name: "τ floor (no antenna can do better)", color: "var(--series-2)", dash: "5 4",
            pts: d.sizing.map(s => [s.D, s.tau_floor_source_W || NaN]) }] : []),
        x: { label: xl }, y: { label: "source power", min: 0, fmt: fmtPowerTick, tipFmt: fmtPower },
        vlines: [{ x: d.dish_diameter_m, label: "chosen" }] }));
    }
    requestAnimationFrame(() => Charts.line(szc, { height: 220, aria: "Mean coverage vs dish size",
      series: [{ name: "Mean in-band coverage", color: "var(--series-1)", pts: d.sizing.map(s => [s.D, s.mean_inband_pct]) },
               { name: "Aperture efficiency", color: "var(--series-2)", pts: d.sizing.map(s => [s.D, s.efficiency_pct]), dash: "5 4" }],
      x: { label: xl }, y: { label: "%", min: 0, max: 100, unit: "%" },
      vlines: [{ x: d.dish_diameter_m, label: "chosen" }] }));
  }
  if (d.granet) c.appendChild(granetPanel(d.granet));
  };
  if ((d.feed_search && d.feed_search.length) || (d.horn_search && d.horn_search.length) || (d.sizing && d.sizing.length > 1) || d.granet) {
    const body = h("div");
    const det = h("details", { class: "adv mt sized", ontoggle: () => { ls.set("bd-sized-open", det.open); if (det.open && !body.childNodes.length) sizedBody(body); } },
      h("summary", null, "How it was sized", h("span", { class: "hint sized-hint" }, "dish, horn and feed searches; Granet geometry")), body);
    c.appendChild(det);
    if (ls.get("bd-sized-open", false)) det.open = true;
  }
}
/* the τ check's worst case as the app labels cases (slant: kft · km) */
const tauCaseLabel = (d, tc) => { const r = (d.operating || []).find(x => tc.rows && tc.rows.some(t => t.label === tc.worst_case && Math.abs(t.range_m - x.range_m) < 1e-3));
  return r ? caseLabel(r) : tc.worst_case; };
export const SERIES = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)", "var(--series-5)", "var(--series-6)", "var(--series-7)", "var(--series-8)"];
/* back-radiation values: numbers formatted; older files may carry text ("< D (inside the near zone)") — shown verbatim */
export const backDensity = (v) => typeof v === "number" ? fmtDensity(v) : String(v);
export function backDist(br, key, v) {
  if ((br.inside_near_zone || {})[key]) return `only within ≈ D (near zone, ${fmt(br.near_zone_m, 1)} m)`;
  return typeof v === "number" ? `within ${fmt(v, v < 10 ? 1 : 0)} m` : String(v);
}
/* distance behind the antenna where the back lobe falls to a reference density S (far-field estimate) */
export const backDistanceFor = (br, S) => Math.sqrt(br.horn_power_W * Math.pow(10, br.back_gain_dBi / 10) / (4 * Math.PI * S));
const backRef = () => { const v = +ls.get("bd-backref", 10); return v > 0 ? v : 10; };
/* where the back lobe falls to the reference: {reached: outside the near zone, m} */
function backRefText(br, ref) {
  const m = backDistanceFor(br, ref);
  return { m, reached: isFinite(m) && !(br.near_zone_m && m < br.near_zone_m) };
}
export const fmtDensityN = (v) => typeof v !== "number" ? String(v) : v >= 10 ? fmt(v, 0) : v >= 1 ? fmt(v, 1) : String(+v.toPrecision(2));
const fmtDensity = (v) => !isFinite(v) ? "—" : (v >= 10 ? fmt(v, 0) : v >= 1 ? fmt(v, 1) : String(+(+v).toPrecision(2))) + " W/m²";
/* fan-beam: the feed is specified, not designed */
function feedPanel(d) {
  const f = d.horn;
  return h("div", { class: "panel mt" }, h("div", { class: "panel-title" }, "Feed requirements (elliptical-beam CP feed)", info("fanbeam")),
    h("div", { class: "callout warn mb-12" }, svgIcon(IC.warn, 18), h("div", null, h("b", null, "Feed not designed by this tool. "),
      "The model uses an idealised circularly polarised feed with the cos^q pattern below. Build or source a feed with these beamwidths, gain and edge taper (e.g. a sequentially rotated patch array) and check its pattern and phase centre in HFSS.")),
    h("dl", { class: "kv" },
      h("dt", null, "Gain"), h("dd", null, fmt(f.gain_dbic, 2) + " dBic"),
      h("dt", null, "−3 dB beamwidth, offset plane"), h("dd", null, fmt(f.hpbw_offset_plane_deg, 2) + "°"),
      h("dt", null, "−3 dB beamwidth, across"), h("dd", null, fmt(f.hpbw_across_deg, 2) + "°"),
      h("dt", null, "Edge taper at the rim"), h("dd", null, fmt(f.edge_taper_dB, 1) + " dB"),
      h("dt", null, "Rim half-angles (offset plane, across)"), h("dd", null, (f.rim_half_angles_deg || []).map(v => fmt(v, 2) + "°").join(", ")),
      h("dt", null, "cos^q exponents (offset plane, across)"), h("dd", null, `${fmt(f.q_offset_plane, 2)}, ${fmt(f.q_across, 2)}`),
      h("dt", null, "Polarisation"), h("dd", null, prettyText((d.hfss || {}).polarisation) || "circular (same hand as the design)")));
}
function feedSearchPanel(c, d) {
  const fs = d.feed_search, ch = fs.find(x => x.chosen) || fs[0], mp = d.spec.sizing_objective === "min_power";
  const panel = h("div", { class: "panel mt" }, h("div", { class: "panel-title" }, "Feed and aperture search", info("fanbeam"),
    h("span", { class: "r hint" }, `${fs.length} combinations on this aperture; chosen: θ₀ ${fmt(ch.theta0_deg, 0)}° · taper ${fmt(ch.taper_dB, 0)} dB · aspect ${fmt(ch.aspect, 1)} · correction ${fmt(ch.astig_waves, 1)} waves`)));
  const chart = h("div"); panel.appendChild(chart);
  // least power among the combinations that reach the target (the others last) | best mean coverage
  const ok = (x) => !mp || (x.worst_inband_pct ?? 0) >= (d.spec.coverage_target_pct ?? 90) - 0.05;
  const key = (x) => mp ? (x.required_source_W ?? Infinity) : -(x.mean_inband_pct ?? -Infinity);
  const sorted = fs.slice().sort((a, b) => (b.chosen - a.chosen) || (ok(b) - ok(a)) || key(a) - key(b));
  const FC = [["θ₀ (°)", x => fmt(x.theta0_deg, 0)], ["Taper (dB)", x => fmt(x.taper_dB, 0)], ["Aspect", x => fmt(x.aspect, 1)], ["Correction (waves)", x => minus(fmt(x.astig_waves, 1))],
    ["Mean in band", x => fmt(x.mean_inband_pct, 1) + " %"], ["Worst " + caseWord(d), x => fmt(x.worst_inband_pct, 1) + " %"], [mp ? "Source power needed" : "Source power", x => fmtPower(x.required_source_W)],
    ["Efficiency", x => fmt(x.efficiency_pct, 1) + " %"]].filter(([, f]) => new Set(fs.map(f)).size > 1);     // a column that never changes says nothing
  const fConst = [["θ₀", x => fmt(x.theta0_deg, 0) + "°"], ["taper", x => fmt(x.taper_dB, 0) + " dB"], ["aspect", x => fmt(x.aspect, 1)], ["correction", x => minus(fmt(x.astig_waves, 1)) + " waves"]]
    .filter(([, f]) => new Set(fs.map(f)).size === 1);
  panel.appendChild(h("div", { class: "table-wrap mt" }, h("table", { class: "t" },
    h("thead", null, h("tr", null, FC.map(([t]) => h("th", { class: "n" }, t)))),
    h("tbody", null, sorted.slice(0, 15).map(x => h("tr", { class: x.chosen ? "sel" : "" }, FC.map(([, f]) => h("td", { class: "n" }, f(x)))))))));
  if (fConst.length) panel.appendChild(h("p", { class: "hint mb-0" }, "Same for every combination: " + fConst.map(([n, f]) => `${n} ${f(fs[0])}`).join(", ") + "."));
  if (fs.length > 15) panel.appendChild(h("p", { class: "hint mb-0" }, `Best 15 of ${fs.length} shown (chosen first).`));
  c.appendChild(panel);
  const ths = [...new Set(fs.map(x => x.theta0_deg))].sort((a, b) => a - b);
  const ser = ths.map((t, i) => ({ name: `θ₀ ${fmt(t, 0)}°`, color: SERIES[i % SERIES.length],
    pts: fs.filter(x => x.theta0_deg === t && x.taper_dB === ch.taper_dB && x.astig_waves === ch.astig_waves).map(x => [x.aspect, mp ? x.required_source_W : x.mean_inband_pct]) }))
    .filter(s => s.pts.length);
  if (ser.reduce((n, s) => n + s.pts.length, 0) < 3) { chart.remove(); return; }
  requestAnimationFrame(() => Charts.line(chart, { height: 220, aria: "Feed search: result vs aperture aspect", legend: true, series: ser,
    x: { label: `Aperture aspect (long / short), taper ${fmt(ch.taper_dB, 0)} dB, correction ${fmt(ch.astig_waves, 1)} waves` },
    y: mp ? { label: "source power needed", min: 0, fmt: fmtPowerTick, tipFmt: fmtPower } : { label: "mean in band (%)", min: 0, max: 100, unit: "%" } }));
}
/* backend warnings: expected / informational lines are notes; the rest are model warnings */
const isNote = (w) => /\(expected|expected;|inside the far-field distance|^ground reflection at|^tau ceiling|^note:/i.test(w);
function warnBox(ws) {
  const notes = ws.filter(isNote), warns = ws.filter(w => !isNote(w));
  return h("div", { class: "stack", style: { gap: "10px", marginBottom: "16px" } },
    warns.length ? h("div", { class: "callout warn" }, svgIcon(IC.warn, 18),
      h("div", null, h("b", null, "Model warnings"), h("ul", null, warns.map(w => h("li", null, prettyNodes(w)))))) : null,
    notes.length ? h("div", { class: "callout note" }, svgIcon(IC.info, 18),
      h("div", null, h("b", null, "Notes"), h("ul", null, notes.map(w => h("li", null, prettyNodes(w)))))) : null);
}
export function unitSeg(onChange) {
  const box = h("div", { class: "seg", role: "group", "aria-label": "Units" });
  for (const u of ["mm", "in"]) box.appendChild(h("button", { type: "button", "aria-pressed": S.unit === u ? "true" : "false",
    onclick: () => { S.unit = u; ls.set("bd-unit", u); onChange(); } }, u));
  return box;
}
export const isLen = (v) => v && typeof v === "object" && "mm" in v && "in" in v;
/* raw = true for copy buttons (ASCII minus, backend text unchanged) */
// Granet (2002) construction parameters of the classical offset Cassegrain / Gregorian (HFSS tab)
export const GRANET_LABEL = { Dm: "Dm", F: "F", h: "h", theta0: "θ₀", thetaU: "θU", thetaL: "θL", beta: "β", theta_e: "θe", e: "e", a: "a", f: "f",
  Dsx: "Ds x", Dsy: "Ds y", alpha: "α", Ls: "Ls", Lm: "Lm", dsr_mr: "d sr–mr", df_mr: "d f–mr", Lt: "Lt", Ht: "Ht", xC: "C sr x", zC: "C sr z" };
export function granetPanel(gr) {
  const val = (v, u, raw) => u === "mm" ? showVal({ mm: v, in: v / 25.4 }, "", raw) : u === "deg" ? (raw ? `${fmt(v, 4)} deg` : `${minus(fmt(v, 4))}°`) : (raw ? fmt(v, 6) : minus(fmt(v, 6)));
  const pn = h("div", { class: "panel mt" }, h("div", { class: "panel-title" }, `Granet (2002) construction parameters — classical offset ${gr.type}`, info("granet"),
    h("span", { class: "r" }, h("button", { class: "btn sm", type: "button", title: "Open these parameters (Option 1: Dm, F, h, Ds x, β) in the offset dual-reflector calculator",
      onclick: () => { const g = Object.fromEntries(gr.rows.map(r => [r[0], r[1]]));
        S.granetPrefill = { type: gr.type.toLowerCase(), option: 1, unit: "mm", vals: { Dm: g.Dm, F: g.F, h: g.h, Dsx: g.Dsx, beta: g.beta } }; go("granet"); } }, "Open in calculator"),
      copyBtn(() => gr.rows.map(([k, v, u, m]) => asciiText(`${k}\t${val(v, u, true)}\t${m}`)).join("\n"), "Copy", "Granet parameters"))));
  pn.appendChild(h("p", { class: "desc" }, `Origin at the main focus, z along the main axis towards the beam, x towards the dish offset. Reflector envelope Lt × Ht = ${showVal({ mm: gr.envelope_mm[0], in: gr.envelope_mm[0] / 25.4 })} × ${showVal({ mm: gr.envelope_mm[1], in: gr.envelope_mm[1] / 25.4 })} (horn not included).`));
  if (gr.limits && gr.limits.length) pn.appendChild(h("div", { class: "callout " + (gr.limits.every(x => x[3]) ? "note" : "warn"), style: { marginBottom: "10px" } },
    svgIcon(gr.limits.every(x => x[3]) ? IC.info : IC.warn, 18), h("div", null, h("b", null, "Design limits: "),
    gr.limits.map(([n, v, lim, ok]) => `${n} ${fmt(v, 1)} mm (limit ${minus(lim)} mm, ${ok ? "met" : "NOT met"})`).join("; "))));
  const tb = h("table", { class: "t" }, h("thead", null, h("tr", null, h("th", null, "Parameter"), h("th", { class: "num" }, "Value"), h("th", null, "Meaning"))));
  const body = h("tbody");
  for (const [k, v, u, m] of gr.rows) body.appendChild(h("tr", null, h("td", null, h("b", null, GRANET_LABEL[k] || k)), h("td", { class: "num" }, val(v, u)), h("td", null, prettyNodes(m))));
  tb.appendChild(body); pn.appendChild(h("div", { class: "table-wrap" }, tb));
  if (gr.points && gr.points.length) {
    const L = (v) => showVal({ mm: v, in: v / 25.4 });
    pn.appendChild(h("h4", { style: { margin: "16px 0 4px" } }, "Table 2 points (plane of symmetry, y = 0)",
      h("span", { class: "r" }, copyBtn(() => ["Point\tx (mm)\tz HFSS (mm)\tz Granet (mm)"].concat(gr.points.map(([k, x, zg, , zh]) => `${k}\t${fmt(x, 3)}\t${fmt(zh, 3)}\t${fmt(zg, 3)}`)).join("\n"), "Copy", "Table 2 points"))));
    pn.appendChild(h("p", { class: "hint mt-0" }, "HFSS frame: origin at the main vertex, as the design variables. Granet's frame: origin at the main focus (z HFSS − f)."));
    const pt = h("table", { class: "t" }, h("thead", null, h("tr", null, h("th", null, "Point"), h("th", { class: "num" }, "x"), h("th", { class: "num" }, "z (HFSS)"),
      h("th", { class: "num" }, "z (Granet)"), h("th", null, "Meaning"))));
    const pb = h("tbody");
    for (const [k, x, zg, , zh, m] of gr.points) pb.appendChild(h("tr", null, h("td", null, h("b", null, k)),
      h("td", { class: "num" }, L(x)), h("td", { class: "num" }, L(zh)), h("td", { class: "num" }, L(zg)), h("td", null, m)));
    pt.appendChild(pb); pn.appendChild(h("div", { class: "table-wrap" }, pt));
  }
  pn.appendChild(h("div", { class: "callout note mt" }, svgIcon(IC.info, 18), h("div", null, h("b", null, "Sub cut for CAD: "), prettyNodes(gr.cut))));
  pn.appendChild(h("p", { class: "hint mb-0" }, prettyNodes(gr.note)));
  return pn;
}
export function showVal(v, key, raw) {
  const mn = raw ? (t) => t : (t) => String(t).replace(/(^|[ (,])-(?=\d)/g, "$1\u2212");
  if (isLen(v) && Array.isArray(v.mm)) return mn(S.unit === "in" ? `(${v.in.map(x => fmt(x, 3)).join(", ")}) in` : `(${v.mm.map(x => fmt(x, 2)).join(", ")}) mm`);
  if (isLen(v)) return mn(S.unit === "in" ? `${fmt(v.in, 4)} in` : `${fmt(v.mm, 2)} mm`);
  if (Array.isArray(v)) return v.map(x => showVal(x, key, raw)).join(" × ");
  if (typeof v === "string" && !raw) return prettyText(v);
  if (typeof v === "number") { const t = Math.abs(v) < 1e-3 && v !== 0 ? v.toExponential(3) : (+v.toFixed(6)).toString(); return raw ? t : minus(t); }
  if (typeof v === "boolean") return v ? "yes" : "no";
  return v === null || v === undefined ? "—" : String(v);
}
const KEY_LABEL = { cp_squint_deg: "CP squint (deg)", f_over_D: "f/D", psi0_deg: "ψ₀ feed-axis angle (deg)", psi_e_deg: "ψe rim half-angle (deg)",
  feed_tilt_psif_deg: "Feed tilt ψf (deg)", sub_axis_tilt_beta_deg: "Sub axis tilt β (deg)",
  cross_pol_loss_dB: "Cross-pol loss (dB)", quadratic_phase_S: "Quadratic phase S", waveguide_TE11_cutoff_GHz: "TE11 cutoff (GHz)",
  waveguide_TM01_cutoff_GHz: "TM01 cutoff (GHz)", feed_return_loss_from_sub_dB: "Opposite-hand coupling from sub (dB, sign flipped)", feed_coupling_from_sub_dB: "Opposite-hand coupling from sub vertex (dB, Eq. 8-30)", feed_reflection_gamma: "|Γ| at the feed (Eq. 8-30)",
  blockage_pct_of_diameter: "Blockage (% of diameter)", sub_rim_extension_lambda: "Sub rim extension (λ)", feed_edge_taper_db: "Feed edge taper (dB)",
  feed_half_angle_deg: "Feed half-angle θ₀ (deg)", kildal_optimum_sub_diameter: "Kildal optimum sub diameter", sub_diameter_GO: "Sub diameter (GO edge)",
  aperture_plane_z: "Aperture plane z (range reference)", psif_aperture_centre_deg: "ψf, focus → aperture centre (deg, Eq. 8-37)",
  rim_ellipse_major: "Rim ellipse, major axis", rim_ellipse_minor: "Rim ellipse, minor axis", horn_mouth_centre_xyz: "Horn mouth centre (x, y, z)",
  port_face_centre_xyz: "Port face centre (x, y, z)", feed_phase_centre_xyz: "Feed phase centre F′ (x, y, z)", sub_rim_chord: "Sub rim chord",
  sub_rim_width: "Sub rim projected width", walk_free_axis_deg: "Walk-free focus axis from −Z (deg)", sub_move_axis_deg: "Sub-move search axis, from +X towards +Z (deg)", eq_8_86_H: "H from Eq. 8-86 (check)",
  mizugutch_check: "Mizugutch check (Eq. 8-85)", blockage_check_nominal: "Ray-blockage check", feed_axis_unit: "Feed axis unit vector",
  feed_tilt_alpha_deg: "Feed tilt α from the sub axis F′→F (deg)", primary_centre_hole_radius: "Primary centre-hole radius",
  phase_centre_lsq_fit: "Phase centre, least-squares fit", phase_centre_definition: "Phase-centre definition", gain_dBic: "Directivity (dBic)",
  max_horn_slide: "Max horn slide (clearance)", lower_rim_clearance: "Lower-rim clearance", directivity_dBic: "Directivity (dBic)",
  // offset fan-beam
  aperture_x: "Aperture, x (offset plane)", aperture_y: "Aperture, y", aspect: "Aperture aspect (long / short)", strip_axis: "Rectenna strip axis",
  equivalent_diameter: "Equivalent diameter (same area)", rim_half_angle_offset_plane_deg: "Rim half-angle, offset plane (deg)",
  rim_half_angle_across_deg: "Rim half-angle, across (deg)", surface_correction_waves: "Surface correction (waves of edge path)",
  surface_correction_coefficient_per_m: "Surface correction coefficient (1/m)", feed_q_offset_plane: "Feed cos^q exponent, offset plane",
  feed_q_across: "Feed cos^q exponent, across", feed_hpbw_deg: "Feed −3 dB beamwidths (offset plane × across, deg)", feed_gain_dBic: "Feed gain (dBic)",
  max_feed_slide: "Max feed slide (clearance)", kind: "Feed kind", gain_dbic: "Gain (dBic)", hpbw_offset_plane_deg: "−3 dB beamwidth, offset plane (deg)",
  hpbw_across_deg: "−3 dB beamwidth, across (deg)", q_offset_plane: "cos^q exponent, offset plane", q_across: "cos^q exponent, across",
  edge_taper_dB: "Edge taper (dB)", rim_half_angles_deg: "Rim half-angles (offset plane × across, deg)", note: "Note",
  // dual-shaped Cassegrain
  reference_focal_length: "Reference focal length (classical design)", reference_f_over_D: "Reference f/D (classical design)",
  aperture_power_taper_dB: "Aperture power taper, edge (dB)", main_rim_height: "Main rim height", primary_hole_radius: "Main centre-hole radius",
  sub_vertex_height: "Sub vertex height", sub_rim_height: "Sub rim height", sub_vertex_radius_of_curvature: "Sub vertex radius of curvature (Eq. 8-30)",
  feed_focus_height: "Feed phase-centre height", blockage_radius: "Blockage radius", reference_hyperboloid_eccentricity: "Reference hyperboloid eccentricity",
  // dual-mode horn
  type: "Horn type", step_radius: "Step radius (TM11 generator)", phasing_section_length: "Phasing section length", flare_from_step: "Flare length from the step",
  tm11_te11_amplitude: "TM11 / TE11 amplitude", tm11_edge_cancel_amplitude: "TM11 amplitude for zero E-plane edge field", tm11_power_fraction: "TM11 share of the aperture power",
  dual_mode_note: "Dual-mode note" };
export const prettyKey = (k) => KEY_LABEL[k] || k.replace(/_/g, " ").replace(/\bdeg\b/, "(deg)").replace(/\bdb\b/i, "(dB)").replace(/\bpct\b/, "(%)").replace(/^./, c => c.toUpperCase()).trim();
function keyDims(d) {
  const g = d.geometry || {}, hn = d.horn || {};
  const pick = ["aperture_x", "aperture_y", "aspect", "equivalent_diameter", "primary_diameter", "main_diameter", "aperture_diameter", "primary_focal_length", "focal_length", "main_focal_length", "f_over_D",
    "reference_f_over_D", "aperture_power_taper_dB", "main_rim_height",
    "sub_diameter", "sub_vertex_radius_of_curvature", "sub_eccentricity", "interfocal_distance", "centre_offset", "lower_rim_clearance", "rim_half_angle_offset_plane_deg", "rim_half_angle_across_deg", "surface_correction_waves",
    "blockage_pct_of_diameter", "cp_squint_deg", "ellipse_2a", "sub_axis_tilt_beta_deg"];
  const dl = h("dl", { class: "kv" });
  for (const k of pick) if (k in g) dl.append(h("dt", null, prettyKey(k).replace(/ \(deg\)$/, "")), h("dd", null, /_deg$/.test(k) && typeof g[k] === "number" ? minus(fmt(g[k], 2)) + "°" : showVal(g[k])));
  if (hn.kind === "elliptical_feed") {
    dl.append(h("dt", null, h("span", { class: "flex gap-4" }, "Feed", info("fanbeam"))), h("dd", null, "elliptical-beam CP feed (see Feed requirements)"),
      h("dt", null, "Feed gain"), h("dd", null, fmt(hn.gain_dbic, 2) + " dBic"),
      h("dt", null, "Feed −3 dB beamwidths"), h("dd", null, `${fmt(hn.hpbw_offset_plane_deg, 2)}° (offset plane) × ${fmt(hn.hpbw_across_deg, 2)}° (across)`),
      h("dt", null, "Feed edge taper"), h("dd", null, fmt(hn.edge_taper_dB, 1) + " dB"));
  } else {
    if (hn.type === "dual_mode") dl.append(h("dt", null, h("span", { class: "flex gap-4" }, "Horn type", info("dual_mode_horn"))),
      h("dd", null, `dual-mode (Potter), TM11 ${fmt(100 * hn.tm11_power_fraction, 1)} % of the power`), h("dt", null, "Step radius"), h("dd", null, showVal(hn.step_radius)));
    dl.append(h("dt", null, "Horn aperture radius"), h("dd", null, showVal(hn.aperture_radius)),
      h("dt", null, "Horn flare length"), h("dd", null, showVal(hn.flare_length)),
      h("dt", null, h("span", { class: "flex gap-4" }, "Phase centre behind mouth", info("phase_centre"))), h("dd", null, showVal(hn.phase_centre_behind_mouth)),
      h("dt", null, "Horn directivity"), h("dd", null, fmt(hn.directivity_dBic ?? hn.gain_dBic, 2) + " dBic"));
  }
  dl.append(h("dt", null, "Polarisation"), h("dd", null, prettyText((d.hfss || {}).polarisation) || "—"));
  return dl;
}
/* slant designs with several altitudes: plot per altitude against ground offset (or, with one offset, against altitude)
   instead of against slant range, where the cases interleave and the lines zig-zag. null = use distAxis. */
function slantEnv(d) {
  const rows = d.operating || [];
  if (rows.length < 2 || !rows.some(r => r.altitude_m != null)) return null;
  if (rows[0].envelope) {          // slant envelope: x = slant range, one line per angle from vertical (x heading)
    const nH = new Set(rows.map(r => r.heading_deg)).size, groups = new Map();
    for (const r of rows) {
      const k = `ψ ${+(+r.incidence_deg).toFixed(1)}°` + (nH > 1 ? ` · φ ${+(+r.heading_deg).toFixed(0)}°` : "");
      if (!groups.has(k)) groups.set(k, []);
      groups.get(k).push(r);
    }
    const gs = [...groups].map(([name, rs]) => ({ name, rows: rs.slice().sort((a, b) => a.range_m - b.range_m) }));
    return { single: gs.length === 1, x: (r) => r.range_m / 1000, axis: { label: "Slant range (km)", unit: "km" },
      what: nH > 1 ? "slant range, per angle and heading" : "slant range, per angle", groups: gs };
  }
  const alts = [...new Set(rows.map(r => r.altitude_m))].sort((a, b) => a - b), offs = new Set(rows.map(r => r.ground_offset_m));
  const kft = (a) => +(a / M_PER_FT / 1000).toFixed(3);
  if (offs.size === 1) return { single: true, x: (r) => kft(r.altitude_m), axis: { label: "Rectenna altitude (kft)", unit: "kft" }, what: "altitude",
    groups: [{ name: `ground offset ${fmtDist(rows[0].ground_offset_m)}`, rows }] };
  if (alts.length === 1) return null;
  const km = [...offs].some(o => o >= 1000);
  return { single: false, x: (r) => km ? r.ground_offset_m / 1000 : r.ground_offset_m, axis: { label: `Ground offset (${km ? "km" : "m"})`, unit: km ? "km" : "m" },
    what: "ground offset, per altitude", groups: alts.map(a => ({ name: `${+kft(a).toFixed(1)} kft`, rows: rows.filter(r => r.altitude_m === a) })) };
}
export const vsText = (d) => { const e = slantEnv(d); return e ? e.what : isSlantD(d) ? "slant range" : "distance"; };
/* onPick(row index) when a point is clicked; sel = selected row index (vertical marker) */
export function coverageChart(el, d, onPick, sel) {
  const rows = d.operating || [], env = slantEnv(d), ax = distAxis(d);
  if (env) {
    const series = env.groups.map((g, i) => ({ name: env.single ? "In-band coverage" : g.name, color: SERIES[i % SERIES.length], pts: g.rows.map(r => [env.x(r), r.inband_pct]) }));
    Charts.line(el, { height: 230, series, legend: !env.single, aria: "In-band coverage per case", x: env.axis, y: { label: "Rectenna area in band (%)", min: 0, max: 100, unit: "%" },
      vlines: sel != null && rows[sel] ? [{ x: env.x(rows[sel]) }] : null,
      onClick: env.single && onPick ? (x) => { const i = rows.findIndex(r => env.x(r) === x); if (i >= 0) onPick(i); } : null });
    return;
  }
  const series = [{ name: "In-band coverage", color: "var(--series-1)", pts: rows.map(r => [ax.x(r), r.inband_pct]), area: !ax.slant }];
  if (rows.length && "inband_if_not_aimed_pct" in rows[0])
    series.push({ name: "If the dish is not aimed (CP squint)", color: "var(--series-2)", dash: "5 4", pts: rows.map(r => [ax.x(r), r.inband_if_not_aimed_pct]) });
  Charts.line(el, { height: 230, series, aria: "In-band coverage against distance", tipX: ax.tip,
    onClick: onPick ? (x) => { const i = ax.idx(x); if (i >= 0) onPick(i); } : null, vlines: sel != null && rows[sel] ? [{ x: ax.x(rows[sel]) }] : null,
    x: ax.axis, y: { label: "Rectenna area in band (%)", min: 0, max: 100, unit: "%" } });
}
export function powerChart(el, d, sel) {
  const rows = d.operating || [], ax = distAxis(d), env = slantEnv(d);
  const eff = S.dcEff / 100;
  if (env) {
    const series = env.groups.flatMap((g, i) => [
      { name: env.single ? "Source" : `${g.name}: source`, color: env.single ? "var(--series-7)" : SERIES[i % SERIES.length], pts: g.rows.map(r => [env.x(r), r.source_W]) },
      { name: env.single ? "RF on rectenna" : `${g.name}: RF on rectenna`, color: env.single ? "var(--series-3)" : SERIES[i % SERIES.length], dash: "5 4", noLegend: !env.single, pts: g.rows.map(r => [env.x(r), r.rectenna_W]) }]);
    Charts.line(el, { height: 230, aria: "Source and rectenna power per case (log scale)", series, legend: true, x: env.axis,
      vlines: sel != null && rows[sel] ? [{ x: env.x(rows[sel]) }] : null,
      y: { label: env.single ? "Power (log scale)" : "solid source · dashed RF on rectenna (log)", log: true, fmt: fmtPowerTick, tipFmt: fmtPower } });
    return;
  }
  Charts.line(el, { height: 230, aria: "Power budget against distance (log scale)", tipX: ax.tip, vlines: sel != null && rows[sel] ? [{ x: ax.x(rows[sel]) }] : null, series: [
    { name: "Source", color: "var(--series-7)", pts: rows.map(r => [ax.x(r), r.source_W]) },
    { name: isFan(d) ? "Feed input" : "Horn input", color: "var(--series-1)", pts: rows.map(r => [ax.x(r), r.horn_W ?? r.source_W * Math.pow(10, -d.spec.line_loss_db / 10)]), dash: "5 4" },
    { name: "RF on rectenna", color: "var(--series-3)", pts: rows.map(r => [ax.x(r), r.rectenna_W]) },
    { name: `DC estimate (η ${S.dcEff} %)`, color: "var(--series-4)", pts: rows.map(r => [ax.x(r), r.rectenna_W * eff]), dash: "2 3" }],
    x: ax.axis, y: { label: "Power (log scale)", log: true, fmt: fmtPowerTick, tipFmt: fmtPower } });
}
export const SETTING_LABELS = { dz_sub_mm: "Sub shift (mm)", dz_feed_mm: "Horn shift (mm)", horn_slide_mm: "Horn slide (mm)", feed_slide_mm: "Feed slide (mm)",
  sub_dx_mm: "Sub Δx (mm)", sub_dz_mm: "Sub Δz (mm)" };
// ---------- schematic
function drawSchematic(box, d) {
  const sc = d.schematic;
  if (!sc || !sc.parts || !sc.parts.length) {
    box.appendChild(h("div", { class: "hint", style: { padding: "30px", textAlign: "center" } }, "No schematic stored in this file. Re-evaluate the design to add one."));
    return;
  }
  const all = sc.parts.flatMap(p => p.pts).concat(sc.points.map(p => p.xy));
  let x0 = Math.min(...all.map(p => p[0])), x1 = Math.max(...all.map(p => p[0]));
  let z0 = Math.min(...all.map(p => p[1])), z1 = Math.max(...all.map(p => p[1]));
  for (const r of sc.rays) for (const p of r) { x0 = Math.min(x0, p[0]); x1 = Math.max(x1, p[0]); z1 = Math.max(z1, p[1]); }
  const pad = 0.08 * Math.max(x1 - x0, z1 - z0);
  x0 -= pad; x1 += pad; z0 -= pad; z1 += pad * 2.2;
  const W = 640, Hh = Math.max(220, Math.min(520, W * (z1 - z0) / (x1 - x0)));
  const s = Math.min(W / (x1 - x0), Hh / (z1 - z0));
  const ox = (W - s * (x1 - x0)) / 2, oz = (Hh - s * (z1 - z0)) / 2;
  const X = (x) => ox + (x - x0) * s, Z = (z) => Hh - oz - (z - z0) * s;
  const svg = Charts.svgEl("svg", { viewBox: `0 0 ${W} ${Hh}`, role: "img", "aria-label": "Side view of the antenna geometry with geometric-optics rays" });
  Charts.svgEl("line", { x1: X(0), x2: X(0), y1: 0, y2: Hh, class: "ax", "stroke-dasharray": "2 4" }, svg);
  const path = (pts) => pts.map((p, i) => (i ? "L" : "M") + X(p[0]).toFixed(1) + " " + Z(p[1]).toFixed(1)).join(" ");
  for (const r of sc.rays) Charts.svgEl("path", { d: path(r), class: "ray" }, svg);
  for (const p of sc.parts) Charts.svgEl("path", { d: path(p.pts) + (p.kind === "horn" ? " Z" : ""), class: p.kind }, svg);
  const seen = new Set();
  const hornPts = (sc.parts.find(p => p.kind === "horn") || { pts: [] }).pts;
  const hornR = hornPts.length ? Math.max(...hornPts.map(q => q[0])) : 0;
  for (const p of sc.points) {
    Charts.svgEl("circle", { cx: X(p.xy[0]), cy: Z(p.xy[1]), r: 3.5, class: "pt" }, svg);
    if (seen.has(p.name)) continue;
    seen.add(p.name);
    const nearHorn = /phase centre/.test(p.name) && hornPts.length && Math.abs(p.xy[0]) < hornR;
    const lx = nearHorn ? X(hornR) + 8 : X(p.xy[0]) + 7;
    if (nearHorn) Charts.svgEl("line", { x1: X(p.xy[0]) + 4, x2: lx - 2, y1: Z(p.xy[1]), y2: Z(p.xy[1]), stroke: "var(--text-muted)", "stroke-width": 0.8 }, svg);
    Charts.svgText(svg, lx, Z(p.xy[1]) + (nearHorn ? 4 : -6), p.name);
  }
  // scale bar
  const bar = Math.pow(10, Math.floor(Math.log10((x1 - x0) / 4)));
  const barMM = [1, 2, 5].map(m => m * bar).filter(v => v * s < W / 3).pop() || bar;
  Charts.svgEl("path", { d: `M14 ${Hh - 18} V${Hh - 10} M14 ${Hh - 14} H${14 + barMM * s} M${14 + barMM * s} ${Hh - 18} V${Hh - 10}`, stroke: "var(--text-secondary)", "stroke-width": 1.6, fill: "none" }, svg);
  Charts.svgText(svg, 14, Hh - 22, `${barMM} mm`);
  Charts.svgText(svg, W - 12, 16, "beam → +z (up)", { "text-anchor": "end" });
  box.appendChild(svg);
  const lg = h("div", { class: "legend" },
    h("span", null, h("i", { class: "ln", style: { background: "var(--text-primary)" } }), "main reflector"),
    sc.parts.some(p => p.kind === "sub") ? h("span", null, h("i", { class: "ln", style: { background: "var(--series-2)" } }), "subreflector") : null,
    h("span", null, h("i", { class: "sq", style: { background: "color-mix(in srgb, var(--series-7) 40%, transparent)" } }), "horn"),
    h("span", null, h("i", { class: "ln", style: { background: "var(--series-1)" } }), "GO rays"),
    h("span", null, h("i", { class: "dot", style: { background: "var(--series-8)" } }), "foci / phase centre"),
    sc.parts.some(p => p.kind === "guide") ? h("span", null, h("i", { class: "ln", style: { background: "var(--axis)" } }), "parent paraboloid") : null);
  box.appendChild(lg);
}
// ---------- rectenna tab
export function settingText(r) {
  const out = [];
  const m1 = (v, dd = 1) => minus(fmt(v, dd));
  if ("dz_sub_mm" in r) out.push(["Subreflector shift", `${m1(r.dz_sub_mm)} mm`]);
  if ("dz_feed_mm" in r) out.push(["Horn shift", `${m1(r.dz_feed_mm)} mm`]);
  if ("horn_slide_mm" in r) out.push(["Horn slide (towards dish)", `${m1(r.horn_slide_mm)} mm`]);
  if ("feed_slide_mm" in r) out.push(["Feed slide (towards dish)", `${m1(r.feed_slide_mm)} mm`]);
  if ("sub_dx_mm" in r) out.push(["Subreflector Δx, Δz", `${m1(r.sub_dx_mm)}, ${m1(r.sub_dz_mm)} mm`]);
  if ("virtual_slide_mm" in r) out.push(["Virtual-focus slide", `${m1(r.virtual_slide_mm)} mm`]);
  if ("clear_of_beams" in r) out.push(["Sub clear of the beams", r.clear_of_beams ? "yes" : "NO — check"]);
  if ("squint_walk_mm" in r) out.push(["CP squint walk (aimed out)", `${fmt(r.squint_walk_mm, 0)} mm`]);
  return out;
}
