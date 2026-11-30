/* pages/study.js */
import { api } from "../api.js";
import { rectLabel } from "../design/index.js";
import { tauFloor } from "../design/model.js";
import { info } from "../eqref.js";
import { addJob, fmtSecs } from "../jobs.js";
import { loadLibrary, renderLibrary, saveCompare } from "../library.js";
import { go } from "../router.js";
import { estimateSecs, openSpecForm } from "../specform.js";
import { S, antInfo, dishText, isFan, newView, rankSummary, studyTitle, tokens } from "../state.js";
import { $, IC, closeModal, h, loadingBox, modal, svgIcon, toast } from "../util/dom.js";
import { M_PER_FT, fmt, fmtPower, fmtPowerTick } from "../util/format.js";
import { designColors, fetchDesign, sharedAxis, spanLog, worstCov } from "./compare.js";
import { openHelp } from "./welcome.js";

/* Study table sub-line: what is not already in the label (feed / horn and f/D) */
function studySubline(d) {
  const g = d.geometry || {};
  const feed = isFan(d) ? `elliptical feed · aspect ${fmt(g.aspect, 1)}` : d.spec.horn_type === "dual_mode" ? "dual-mode horn" : "conical horn";
  const fd = g.f_over_D ?? g.reference_f_over_D;
  return [feed, fd != null ? `f/D ${fmt(fd, 2)}` : null, d.horn && d.horn.directivity_dBic ? `horn ${fmt(d.horn.directivity_dBic, 1)} dBic` : null].filter(Boolean).join(" · ");
}
/* put ids on the Compare page: ask Replace / Add when a different set is already there */
function openInCompare(ids) {
  const cur = [...S.compare];
  const same = cur.length === ids.length && ids.every(x => S.compare.has(x));
  const apply = (mode) => { if (mode === "replace") S.compare.clear(); ids.forEach(x => S.compare.add(x)); saveCompare(); renderLibrary(); go("compare"); };
  if (!cur.length || same) { apply("replace"); return; }
  const cBtn = h("button", { class: "btn", onclick: () => closeModal(true) }, "Cancel");
  modal({ title: "Compare these designs?", narrow: true, focus: cBtn, body: h("p", { class: "m-0" }, `Compare already holds ${cur.length} design${cur.length > 1 ? "s" : ""}. Replace them with these ${ids.length}, or add these (the page shows the first 8)?`),
    foot: [cBtn, h("button", { class: "btn", onclick: () => { closeModal(true); apply("add"); } }, "Add"),
           h("button", { class: "btn primary", onclick: () => { closeModal(true); apply("replace"); } }, "Replace")] });
}
/* edit designs/<study>/study.json (title, phase, status) */
function editStudy(group) {
  const i0 = S.designs.find(x => x.group === group) || {};
  const ti = h("input", { class: "input", id: "st-title", value: i0.study_title || "", placeholder: group, maxlength: 160 });
  const ph = h("input", { class: "input num", id: "st-phase", type: "number", min: 0, max: 99, step: 1, value: i0.phase ?? "" });
  const stS = h("select", { class: "input", id: "st-status" }, [["current", "Current"], ["superseded", "Superseded"]].map(([v, l]) => h("option", { value: v, selected: (i0.study_status || "current") === v || null }, l)));
  const err = h("div", { class: "err-text", "aria-live": "polite" });
  modal({ title: "Study details", sub: "designs/" + group + "/study.json", narrow: true,
    body: h("div", { class: "stack gap-10" },
      h("div", { class: "field" }, h("div", { class: "lab" }, h("label", { for: "st-title" }, "Title")), ti),
      h("div", { class: "row" }, h("div", { class: "field" }, h("div", { class: "lab" }, h("label", { for: "st-phase" }, "Phase")), ph),
        h("div", { class: "field" }, h("div", { class: "lab" }, h("label", { for: "st-status" }, "Status")), stS)), err),
    foot: [h("button", { class: "btn", onclick: () => closeModal(true) }, "Cancel"), h("button", { class: "btn primary", onclick: async () => {
      try { await api("/api/study", { study: group, title: ti.value, status: stS.value, phase: ph.value === "" ? "" : Math.round(+ph.value) });
        closeModal(true); await loadLibrary(); renderStudy(group); toast("Study details saved"); }
      catch (e) { err.textContent = e.message; } } }, "Save")] });
}
/* queue a re-evaluation of every design of a study (same study folder; results land as <antenna>_eval) */
function reevaluateStudy(group, items) {
  const todo = items.filter(x => x.kind !== "evaluate");
  if (!todo.length) { toast("Nothing to re-evaluate (only re-evaluations in this study)"); return; }
  const cBtn = h("button", { class: "btn", onclick: () => closeModal() }, "Cancel");
  modal({ title: "Re-evaluate the whole study?", narrow: true, focus: cBtn,
    body: h("div", { class: "stack gap-8" }, h("p", { class: "m-0" }, `${todo.length} design${todo.length > 1 ? "s" : ""} of “${group}” will be re-evaluated with the current physics, keeping each antenna and its inputs. `,
      "This adds what older files lack (τ check, back radiation, gain and beamwidth). Results are saved in the same study as <antenna>_eval; the originals stay."),
      h("p", { class: "hint m-0" }, `Runs queue 2 at a time; rough total ${fmtSecs(((ts) => Math.max(Math.max(...ts), ts.reduce((a, b) => a + b, 0) / 2))(todo.map(x => estimateSecs({}, x.antenna, x.n_cases || 1, true))))}.`)),
    foot: [cBtn, h("button", { class: "btn primary", onclick: async (e) => {
      e.currentTarget.disabled = true;
      let n = 0, err = null;
      for (const x of todo) {
        try { addJob(Object.assign((await api("/api/evaluate", { id: x.id, overrides: {}, study: group })).job, { est: estimateSecs({}, x.antenna, x.n_cases || 1, true), study: group })); n++; }
        catch (er) { err = er; break; }
      }
      closeModal(true);
      toast(err ? `${n} of ${todo.length} queued; then: ${err.message}` : `${n} re-evaluations queued — progress is in the sidebar`, err ? 8000 : 3000);
    } }, `Re-evaluate ${todo.length}`)] });
}
/* Study comparison: every design of one library group, ranked */
export async function renderStudy(group) {
  const tok = newView(), v = $("#view");
  const items = S.designs.filter(x => x.group === group);
  const MAXN = 40;
  const toCompare = h("button", { class: "btn", type: "button", title: "Put the best 8 of these designs on the Compare page (ranked, winner first)", onclick: () => openInCompare(rankSummary(items).ranked.slice(0, 8).map(x => x.id)) }, "Open in Compare");
  const reevalAll = h("button", { class: "btn", type: "button", title: "Re-evaluate every design of this study with the current physics (adds the τ check, back radiation, beam table)",
    onclick: () => reevaluateStudy(group, items) }, svgIcon(IC.redo), "Re-evaluate all…");
  const i0 = items[0] || {}, isStudy = i0.group_kind === "study";
  const editBtn = isStudy ? h("button", { class: "btn ghost icon-btn", type: "button", title: "Edit the study title, phase and status (study.json)", "aria-label": "Edit study details",
    onclick: () => editStudy(group) }, svgIcon(IC.edit)) : null;
  const head = h("div", { class: "page-head" }, h("div", null,
    h("div", { class: "eyebrow" }, isStudy ? (i0.phase != null ? `Phase ${i0.phase} study` : "Study") : "Library group"),
    h("h2", null, isStudy ? studyTitle(group) : group),
    h("div", { class: "sub" }, isStudy && i0.study_title ? h("code", { class: "folder" }, "designs/" + group) : null,
      h("span", null, `${items.length} design${items.length === 1 ? "" : "s"}, ranked`),
      i0.study_status === "superseded" ? h("span", { class: "badge warn" }, "superseded",
        i0.superseded_by ? [" → ", h("a", { href: "#/study/" + encodeURIComponent(i0.superseded_by) }, studyTitle(i0.superseded_by))] : null) : null)),
    h("div", { class: "actions" }, editBtn, isStudy ? reevalAll : null, items.length ? toCompare : null));
  if (!items.length) { v.replaceChildren(head, h("div", { class: "empty" }, h("p", null, "No designs in this group (it may have been renamed or deleted)."))); return; }
  v.replaceChildren(head, loadingBox(`Loading ${Math.min(items.length, MAXN)} designs…`));
  const res = await Promise.all(items.slice(0, MAXN).map(x => fetchDesign(x.id).catch(() => null)));
  if (tok !== tokens.view) return;
  const ds = res.filter(Boolean);
  v.replaceChildren(head);
  if (items.length > MAXN) v.appendChild(h("p", { class: "hint" }, `Showing the first ${MAXN} of ${items.length} designs.`));
  if (!ds.length) { v.appendChild(h("p", { class: "err-text" }, "The designs in this group could not be loaded.")); return; }
  const allMin = ds.every(d => d.spec.sizing_objective === "min_power");
  const need = (d) => d.performance.required_source_W;
  const meets = (d) => d.performance.meets_target !== false;
  const floorOf = (d) => d.tau_check ? [d.tau_check.floor_source_W, false] : [tauFloor(d.spec, d.dish_diameter_m), true];
  // rank: least power needed (designs that miss the target last) | best worst-case coverage
  const ranked = ds.slice().sort(allMin
    ? (a, b) => (meets(b) - meets(a)) || ((need(a) ?? Infinity) - (need(b) ?? Infinity))
    : (a, b) => (worstCov(b) - worstCov(a)) || (b.performance.mean_inband_pct - a.performance.mean_inband_pct) || (a.dish_diameter_m - b.dish_diameter_m));
  const { cols, dashes } = designColors(ranked);
  const colOf = new Map(ranked.map((d, i) => [d, i]));
  // same question? (server signature: rectenna, band, cases, goal, polarisation, ground)
  const specs = new Set(ranked.map(d => (d.__meta && d.__meta.spec_sig) || JSON.stringify([d.spec.rectenna_side_m, d.spec.rectenna_height_m, d.spec.distances_m, d.spec.altitudes_m, d.spec.sizing_objective])));
  const d0 = ranked[0];
  v.appendChild(h("p", { class: "hint", style: { marginTop: "-4px" } },
    allMin ? `Ranked by the source power needed to hold every case at ≥ ${fmt(d0.spec.coverage_target_pct, 0)} % in band (designs that miss the target come last). `
           : "Ranked by the worst-case in-band coverage, then the mean. ",
    `${rectLabel(d0.spec)}, ${fmt(d0.spec.s_lo, 0)}–${fmt(d0.spec.s_hi, 0)} W/m², ${fmt(d0.frequency_GHz, 3)} GHz. `,
    specs.size > 1 ? h("b", { class: "miss" }, "The designs do not share one specification (rectenna, band, cases, goal or ground differ), so no column is marked best — compare with care.") : " Bold ✓ = best in the column."));
  // columns: [[short header, unit line, full title], value fn, format, better ("min" | "max" | null), eq key]
  const C = [
    allMin ? [["Need", "source", "Source power needed for the target at every case"], d => meets(d) ? need(d) : NaN, (x, d) => meets(d) ? fmtPower(need(d)) : h("span", { class: "miss" }, `${fmtPower(need(d))} · misses`), "min", "sizing_goal"]
           : [["Source", "max used", "Source power used (maximum over the cases)"], d => need(d) ?? d.spec.power_w, (x) => fmtPower(x), null],
    [["×τ", "floor", "Power needed ÷ the τ floor of this dish"], d => allMin && meets(d) && need(d) ? need(d) / floorOf(d)[0] : NaN, (x) => isFinite(x) ? fmt(x, 2) + "×" : "—", null, "tau"],
    [["Worst", "%", "Worst-case share of the rectenna in band"], d => worstCov(d), (x) => fmt(x, 1), "max", "rectenna_metric"],
    [["Mean", "%", "Mean share in band over the cases"], d => d.performance.mean_inband_pct, (x) => fmt(x, 1), "max"],
    [["τ floor", "any antenna", "Least source power any aperture of this size could use"], d => floorOf(d)[0], (x, d) => fmtPower(x) + (floorOf(d)[1] ? " (est.)" : ""), null, "tau"],
    [["Gain", "dBic", "Far-field gain"], d => d.performance.gain_dBic, (x) => fmt(x, 2), "max"],
    [["Eff.", "%", "Aperture efficiency"], d => d.performance.aperture_efficiency_pct, (x) => fmt(x, 1), "max"],
    [["Loss", "dB", "Antenna losses (without the feed line)"], d => d.performance.extra_antenna_loss_dB, (x) => fmt(x, 2), "min"],
    [["F/B", "dB", "Back-lobe front-to-back ratio"], d => d.back_radiation ? d.back_radiation.front_to_back_dB : NaN, (x) => fmt(x, 1), "max", "back_radiation"]];
  // drop columns with no data (older files), then mark the best value per column (not when every design ties)
  for (let k = C.length - 1; k > 0; k--) if (!ranked.some(d => { const x = C[k][1](d); return x != null && isFinite(x); })) C.splice(k, 1);
  const best = C.map(([, fn, , better]) => {
    if (!better || specs.size > 1) return null;
    const vals = ranked.map(fn).filter(isFinite);
    const lo = Math.min(...vals), hi = Math.max(...vals);
    return vals.length > 1 && hi - lo > 1e-9 * Math.max(1, Math.abs(hi)) ? (better === "min" ? lo : hi) : null;
  });
  const tb = h("table", { class: "t study summary" },
    h("thead", null, h("tr", null, h("th", { class: "n" }, "#"), h("th", null, "Design", h("small", null, "feed · f/D")),
      C.map(([[lab, unit, full], , , , eq]) => h("th", { class: "n", title: full }, h("span", { class: "th-l" }, lab, eq ? info(eq) : null), h("small", null, unit))))),
    h("tbody", null, ranked.map((d, i) => h("tr", { class: "click", tabindex: 0, title: "Open " + d.__label, onclick: () => go("design", d.__id, "overview") },
      h("td", { class: "n" }, i + 1), h("td", { class: "dname" }, h("span", { class: "flex nowrap" }, h("i", { class: "dot", style: { background: cols[i] } }),
        h("a", { href: "#/design/" + encodeURIComponent(d.__id) + "/overview", onclick: (e) => e.stopPropagation() }, d.__label)),
        h("div", { class: "hint" }, studySubline(d))),
      C.map(([, fn, f], k) => { const x = fn(d), b = best[k] !== null && isFinite(x) && x === best[k];
        return h("td", { class: "n" + (b ? " best" : ""), title: b ? "best in this study" : null }, b ? "✓ " : "", f(x, d)); })))));
  v.appendChild(h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Ranking"), h("div", { class: "table-wrap summary" }, tb)));
  // charts
  const grid = h("div", { class: "grid g2 mt" }); v.appendChild(grid);
  const barP = h("div", { class: "panel" }, h("div", { class: "panel-title" }, allMin ? "Source power needed" : "Worst-case coverage", info(allMin ? "sizing_goal" : "rectenna_metric"),
    h("span", { class: "r hint" }, allMin ? "tick = τ floor; dashed outline = misses the target" : "")));
  const barC = h("div"); barP.appendChild(barC); grid.appendChild(barP);
  const sized = ranked.filter(d => (d.sizing || []).length > 1);
  const szP = h("div", { class: "panel" }, h("div", { class: "panel-title" }, allMin ? "Power needed vs dish size" : "Coverage vs dish size", info("sizing_goal"),
    h("span", { class: "r hint" }, allMin ? "solid = meets the target; dotted = τ floor" : "")));
  const szC = h("div"); szP.appendChild(szC);
  if (sized.length) grid.appendChild(szP);
  // per-case charts (only when the designs have more than one case)
  const multi = ranked.some(d => (d.operating || []).length > 1);
  const isSl = (d) => (d.operating || []).some(r => r.altitude_m != null);
  const mixed = ranked.some(isSl) && !ranked.every(isSl);          // range and slant designs together: plot against range
  const envAny = ranked.some(d => (d.operating || []).some(r => r.envelope));
  const slant = !mixed && !envAny && ranked.some(isSl);
  const oneOff = slant && ranked.every(d => new Set((d.operating || []).map(r => r.ground_offset_m)).size === 1);
  const caseP = h("div", { class: "panel span-all" }), caseC = h("div"), covC = h("div", { class: "mt" });
  if (multi) {
    caseP.append(h("div", { class: "panel-title" }, `Source power per case vs ${slant ? (oneOff ? "altitude" : "ground offset") : mixed ? "range (slant or direct)" : envAny ? "slant range" : "distance"}`, info(slant || mixed ? "slant" : "efficiency"),
      h("span", { class: "r hint" }, slant && !oneOff ? "colour = design, dash = altitude" : "log scale")), caseC, covC);
    grid.appendChild(caseP);
  }
  requestAnimationFrame(() => {
    if (tok !== tokens.view) return;
    Charts.hbars(barC, { aria: allMin ? "Source power needed per design" : "Worst-case coverage per design", fmt: allMin ? fmtPower : (x) => fmt(x, 1) + " %",
      items: ranked.map((d, i) => ({ label: `${antInfo(d.spec.antenna).short} · ${dishText(d)} m`, value: allMin ? need(d) : worstCov(d), color: cols[i], best: i === 0 && specs.size === 1,
        marker: allMin ? floorOf(d)[0] : NaN, markerLabel: "τ floor", outline: allMin && !meets(d), suffix: allMin && !meets(d) ? " · misses" : "",
        sub: allMin ? `${meets(d) ? "meets the target" : "MISSES the target"} · τ floor ${fmtPower(floorOf(d)[0])}` : `mean ${fmt(d.performance.mean_inband_pct, 1)} %` })) });
    if (sized.length) {
      const fan = sized.some(isFan);
      const series = [], floors = new Map();
      for (const d of sized) {
        const i = colOf.get(d), sz = d.sizing.slice().sort((a, b) => a.D - b.D);
        if (allMin) {
          series.push({ name: d.__label, color: cols[i], dash: dashes[i], pts: sz.map(s => [s.D, s.meets_target ? s.required_source_W : NaN]) });
          if (sz.some(s => !s.meets_target)) series.push({ name: d.__label + " (misses)", color: cols[i], dash: "1 4", noLegend: true, marker: false, pts: sz.map(s => [s.D, !s.meets_target ? s.required_source_W : NaN]) });
          const fam = isFan(d) ? `fan-beam, aspect ${fmt((d.geometry || {}).aspect, 1)}` : "circular dish";
          if (!floors.has(fam)) floors.set(fam, new Map());
          for (const s of sz) if (s.tau_floor_source_W) floors.get(fam).set(s.D, s.tau_floor_source_W);
        } else series.push({ name: d.__label, color: cols[i], dash: dashes[i], pts: sz.map(s => [s.D, s.mean_inband_pct]) });
      }
      [...floors.entries()].forEach(([fam, mp_], k) => { if (mp_.size) series.push({ name: `τ floor (${fam})`, color: "var(--text-muted)", dash: ["2 3", "6 3", "1 3"][k % 3], marker: false,
        pts: [...mp_.entries()].sort((a, b) => a[0] - b[0]) }); });
      const logY = allMin && spanLog(series);
      Charts.line(szC, { height: 260, aria: "Sizing searches of the study", legend: true, series,
        x: { label: fan ? "Dish diameter / long aperture side (m)" : "Dish diameter (m)" },
        y: allMin ? { label: "source power needed", min: logY ? undefined : 0, log: logY, fmt: fmtPowerTick, tipFmt: fmtPower } : { label: "mean in band (%)", min: 0, max: 100, unit: "%" } });
    }
    if (multi) {
      const sAx = sharedAxis(ranked), kft = (a) => a / M_PER_FT / 1000;
      const offKm = ranked.some(d => (d.operating || []).some(r => r.ground_offset_m >= 1000));
      let mk, xAxis;
      if (!slant) { mk = (f) => ranked.map((d, i) => ({ name: d.__label, color: cols[i], dash: dashes[i], pts: (d.operating || []).map(r => [sAx.x(r), f(r)]) }));
        xAxis = mixed ? { ...sAx.axis, label: sAx.axis.label.replace(/^(Slant range|Distance)/, "Range (slant or direct)") } : sAx.axis; }
      else if (oneOff) { mk = (f) => ranked.map((d, i) => ({ name: d.__label, color: cols[i], dash: dashes[i], pts: (d.operating || []).map(r => [kft(r.altitude_m), f(r)]) })); xAxis = { label: "Rectenna altitude (kft)", unit: "kft" }; }
      else {
        const ALT_DASH = [null, "6 4", "2 3", "8 3 2 3", "1 4", "10 4"];
        mk = (f) => ranked.flatMap((d, i) => { const alts = [...new Set((d.operating || []).map(r => r.altitude_m))].sort((a, b) => a - b);
          return alts.map((a, k) => ({ name: `${d.__label} · ${+kft(a).toFixed(1)} kft`, color: cols[i], dash: ALT_DASH[k % ALT_DASH.length],
            pts: d.operating.filter(r => r.altitude_m === a).map(r => [offKm ? r.ground_offset_m / 1000 : r.ground_offset_m, f(r)]) })); });
        xAxis = { label: `Ground offset (${offKm ? "km" : "m"})`, unit: offKm ? "km" : "m" };
      }
      const ps = mk(r => r.source_W), lg = spanLog(ps);
      caseP.querySelector(".r.hint").textContent = (mixed ? "range and slant designs together: plotted against the range to the rectenna · " : "")
        + (slant && !oneOff ? "colour = design, dash = altitude" + (lg ? " · log scale" : "") : lg ? "log scale" : "");
      Charts.line(caseC, { height: 280, aria: "Source power per case", legend: true, series: ps, x: xAxis, y: { label: "source power", log: lg, min: lg ? undefined : 0, fmt: fmtPowerTick, tipFmt: fmtPower } });
      Charts.line(covC, { height: 240, aria: "Coverage per case", legend: false, series: mk(r => r.inband_pct).map(s => ({ ...s, noLegend: true })), x: xAxis, y: { label: "in band (%)", min: 0, max: 100, unit: "%" } });
    }
  });
}
// ------------------------------------------------------------------ boot
$("#new-btn").addEventListener("click", () => openSpecForm("new"));
$("#help-btn").addEventListener("click", openHelp);
