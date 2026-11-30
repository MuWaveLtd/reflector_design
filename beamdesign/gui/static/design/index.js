/* design/index.js */
import { api, url } from "../api.js";
import { info } from "../eqref.js";
import { loadLibrary, renderLibrary, saveCompare } from "../library.js";
import { go } from "../router.js";
import { GROUND_LABEL, POL_SHORT, openSpecForm } from "../specform.js";
import { S, antEq, typeTag, antInfo, isFan, ls, newView, rankSummary, runLeaveHooks, studyTitle, tokens } from "../state.js";
import { $, IC, closeModal, h, modal, svgIcon, toast } from "../util/dom.js";
import { M_PER_FT, fmt, fmtPower, markEnvelope } from "../util/format.js";
import { tabFiles } from "./files.js";
import { tabHfss } from "./hfss.js";
import { tabLosses } from "./losses.js";
import { tabMargins } from "./margins.js";
import { areaOf } from "./model.js";
import { tabOverview } from "./overview.js";
import { tabPypo } from "./pypo.js";
import { tabRectenna } from "./rectenna.js";
import { tabTable } from "./table.js";
import { tab3d } from "./view3d.js";

export async function openDesign(id, tab) {
  newView();                                             // compare / docs / study renders still loading stop here
  if (S.currentId !== id || !S.current) {
    const my = ++tokens.open;
    S.loadingId = id; renderLibrary();                   // highlight the card at once
    const spin = setTimeout(() => { if (my === tokens.open) $("#view").replaceChildren(h("div", { class: "empty", role: "status" },
      h("span", { class: "spinner big", "aria-hidden": "true" }), h("p", null, "Loading design…"))); }, 150);
    try {
      const d = await api.get("/api/design", { id });
      if (my !== tokens.open) return;                      // a newer click won
      clearTimeout(spin);
      const li = S.designs.find(x => x.id === id) || {};
      d.__id = id; d.__label = li.label || id; d.__meta = li; markEnvelope(d);
      S.current = d; S.currentId = id; S.loadingId = null; S.rangeIdx = defaultRangeIdx(d);
    } catch (e) {
      clearTimeout(spin);
      if (my !== tokens.open) return;
      S.current = null; S.currentId = null; S.loadingId = null; renderLibrary();
      $("#view").replaceChildren(h("div", { class: "empty" }, h("h2", null, "Design not found"), h("p", null, e.message),
        h("button", { class: "btn", onclick: () => go("") }, "Back")));
      return;
    }
  }
  if (tab === "view3d" || tab === "profile") ls.set("bd-3d-mode", tab === "profile" ? "profile" : "rays");
  S.tab = TAB_ALIAS[tab] || (TAB_VIEWS[tab] ? tab : "overview");
  renderLibrary();
  renderDesign();
}
const defaultRangeIdx = (d) => Math.max(0, (d.operating || []).length - 1);
/* five tabs; each groups the views it replaced as sections. Old tab names (links, saved jobs) still open their group. */
const TABS = [["overview", "Overview"], ["beam", "Beam"], ["performance", "Performance"], ["checks", "Checks"], ["outputs", "Outputs"]];
const TAB_ALIAS = { flow: "overview", view3d: "beam", profile: "beam", rectenna: "performance", margins: "performance",
  losses: "checks", pypo: "checks", hfss: "outputs", table: "outputs", files: "outputs" };
const section = (c, title, hint) => { const s = h("section", { class: "tab-sec" }, h("h3", { class: "tab-sec-title" }, title, hint ? h("span", { class: "hint" }, hint) : null)); c.appendChild(s); return s; };
const TAB_VIEWS = {
  overview: tabOverview,
  beam: tab3d,
  performance: (c, d) => { tabRectenna(c, d); tabMargins(section(c, "Margins", "how far each case is from losing the target"), d); },
  checks: (c, d) => { tabLosses(c, d); tabPypo(section(c, "PyPO cross-check", "the same design through an independent physical-optics code"), d); },
  outputs: (c, d) => { tabHfss(c, d); tabTable(section(c, "Operating table"), d); tabFiles(section(c, "CAD and files"), d); },
};
/* a labelled field of the page header ("Band 25–40 W/m²") in place of a "·"-separated string */
const fld = (k, v) => h("span", { class: "fld" }, h("span", { class: "k" }, k), v);
export function renderDesign() {
  runLeaveHooks();                                  // stop the previous tab's timers and animations
  const d = S.current, v = $("#view");
  const sp = d.spec, ai = antInfo(sp.antenna), p = d.performance;
  const meta = d.__meta || {};
  const head = h("div", { class: "page-head" },
    h("div", null,
      h("h2", null, d.__label),
      h("div", { class: "sub" },
        h("span", { class: "flex gap-6 nowrap" }, typeTag(sp.antenna), ai.label, info(antEq(sp.antenna))),
        sp.sizing_objective === "min_power" && p.meets_target === false
          ? h("span", { class: "miss", title: `no candidate reached ${fmt(sp.coverage_target_pct, 0)} % at every case; worst case ${fmt(p.worst_inband_pct, 1)} %` },
              `${fmtPower(p.required_source_W)} · misses ${fmt(sp.coverage_target_pct, 0)} % (worst ${fmt(p.worst_inband_pct, 0)} %)`)
          : null,
        fld("Goal", sp.sizing_objective === "min_power" ? `least power for ≥ ${fmt(sp.coverage_target_pct, 0)} % in band` : `best coverage at ${fmtPower(sp.power_w)}`),
        fld("Frequency", `${fmt(d.frequency_GHz, 3)} GHz (λ ${fmt(d.wavelength_mm, 2)} mm)`),
        fld("Rectenna", rectLabel(sp)), fld("Band", `${fmt(sp.s_lo, 0)}–${fmt(sp.s_hi, 0)} W/m²`),
        sp.geometry === "slant" ? h("span", { class: "badge", title: sp.slant_ranges_m ? "slant envelope: slant ranges × angles from vertical × rectenna headings"
            : "rectenna altitudes × ground offsets; the transmitter elevation is on the altitudes' datum" },
          `${(d.__meta || {}).case_span || ""} · Tx elevation ${fmt((sp.site_altitude_m || 0) / M_PER_FT, 0)} ft`, info("slant")) : null,
        sp.rectenna_polarization && sp.rectenna_polarization !== "incident" ? h("span", { class: "badge", title: "The band applies to the power this rectenna captures" }, POL_SHORT[sp.rectenna_polarization] || sp.rectenna_polarization, info("rectenna_pol")) : null,
        sp.multipath ? h("span", { class: "badge", title: `antenna ${sp.tx_height_m} m, rectenna centre ${sp.rectenna_centre_height_m} m above the ground; vertical axis ${sp.vertical_axis}` },
          `ground reflection: ${GROUND_LABEL[sp.ground_type] || sp.ground_type}, hT ${fmt(sp.tx_height_m, 1)} m, hR ${fmt(sp.rectenna_centre_height_m, 1)} m`, info("multipath")) : null,
        sp.horn_type === "dual_mode" && !isFan(d) ? h("span", { class: "badge" }, "dual-mode horn", info("dual_mode_horn")) : null,
        // settings_search block (only in refine / dense design.json files; older and coarse files have none)
        d.settings_search ? h("span", { class: "badge", title: `${d.settings_search.method || ""}${d.settings_search.applies_to ? "; " + d.settings_search.applies_to : ""}` },
          `focus search: ${d.settings_search.mode}`, info("focus")) : null,
        d.settings_search && d.settings_search.settings_objective ? h("span", { class: "badge", title: d.settings_search.operating_power || "" },
          d.settings_search.settings_objective === "margin" ? `most margin, ±${d.settings_search.robust_delta_db} dB` : `robust ±${d.settings_search.robust_delta_db} dB`, info("robust")) : null,
        null),
      studyLine(d)),
    h("div", { class: "actions" },
      h("button", { class: "btn", title: "Try another rectenna, band, distance or power on this geometry", onclick: () => openSpecForm("eval", d) }, svgIcon(IC.redo), "Re-evaluate…"),
      h("button", { class: "btn", title: "Start a new design pre-filled from this one", onclick: () => openSpecForm("new", d) }, svgIcon(IC.copy), "Duplicate…"),
      h("a", { class: "btn", href: url("/api/file", { id: d.__id, name: "HFSS_BUILD.md", download: 1 }), title: "Download the HFSS build sheet (Markdown)" }, svgIcon(IC.dl), "Build sheet"),
      h("button", { class: "btn", title: "Export STEP files of the reflectors and horn (Outputs tab)", onclick: () => go("design", d.__id, "outputs") }, svgIcon(IC.dl), "CAD (STEP)…"),
      meta.deletable ? h("button", { class: "btn ghost icon-btn", title: "Rename / note", "aria-label": "Rename", onclick: () => renameDesign(d) }, svgIcon(IC.edit)) : null,
      meta.deletable ? h("button", { class: "btn ghost icon-btn danger", title: "Delete this design", "aria-label": "Delete", onclick: () => deleteDesign(d) }, svgIcon(IC.trash)) : null));
  const tabKeys = TABS.map(t => t[0]);
  const tabs = h("div", { class: "tabs", role: "tablist", "aria-label": "Design views" }, TABS.map(([k, lab]) =>
    h("button", { class: "tab", role: "tab", id: "tab-" + k, "aria-controls": "tabpanel", "aria-selected": S.tab === k ? "true" : "false", tabindex: S.tab === k ? 0 : -1,
      onclick: () => go("design", d.__id, k),
      onkeydown: (e) => { const i = tabKeys.indexOf(k), n = e.key === "ArrowRight" ? i + 1 : e.key === "ArrowLeft" ? i - 1 : e.key === "Home" ? 0 : e.key === "End" ? tabKeys.length - 1 : null;
        if (n === null) return; e.preventDefault(); const nk = tabKeys[(n + tabKeys.length) % tabKeys.length]; go("design", d.__id, nk);
        setTimeout(() => { const b = document.getElementById("tab-" + nk); if (b) b.focus(); }, 0); } }, lab)));
  const content = h("div", { role: "tabpanel", id: "tabpanel", "aria-labelledby": "tab-" + S.tab });
  content.dataset.designId = d.__id;
  v.replaceChildren(head, meta.note ? h("p", { class: "hint", style: { marginTop: "-6px" } }, meta.note) : "", tabs, content);
  requestAnimationFrame(() => { const t = tabs.querySelector('[aria-selected="true"]'); if (t && tabs.scrollWidth > tabs.clientWidth) {
    const tr = t.getBoundingClientRect(), br = tabs.getBoundingClientRect();
    tabs.scrollLeft = Math.max(0, tabs.scrollLeft + (tr.left - br.left) - (br.width - tr.width) / 2); } });
  (TAB_VIEWS[S.tab] || tabOverview)(content, d);
}
/* "← Study: title · #2 of 7 · needs 2.0× the winner" for designs in a study folder */
function studyLine(d) {
  const meta = d.__meta || {};
  if (meta.group_kind !== "study") return meta.group ? h("div", { class: "hint mt-4" }, meta.group) : null;
  const { allMin, ranked } = rankSummary(S.designs.filter(x => x.group === meta.group));
  const i = ranked.findIndex(x => x.id === d.__id), w = ranked[0], me = ranked[i];
  let rel = "";
  if (i > 0 && me) rel = allMin && me.meets_target !== false && w.required_w ? ` · needs ${fmt(me.required_w / w.required_w, 2)}× the winner` : !allMin ? ` · worst case ${fmt(me.worst_inband, 1)} % vs ${fmt(w.worst_inband, 1)} %` : " · misses the target";
  else if (i === 0 && ranked.length > 1) rel = " · best in the study";
  return h("div", { class: "study-line" }, h("a", { href: "#/study/" + encodeURIComponent(meta.group) }, "← Study: ", studyTitle(meta.group)),
    meta.study_status === "superseded" ? h("span", { class: "badge warn" }, "superseded") : null,
    i >= 0 ? h("span", { class: "hint" }, `#${i + 1} of ${ranked.length}${rel}`) : null);
}
export function rectLabel(sp) {
  const sh = sp.rectenna_shape || "square", w = sp.rectenna_side_m;
  if (sh === "panels") {
    const o = sp.rectenna_orientation || "span_along_beam";
    return `${(sp.rectenna_panels || []).length}-panel wing rectenna (${fmt(areaOf(sp), 2)} m², span ${o === "span_across_beam" ? "across" : o === "custom" ? `at ${fmt(sp.rectenna_heading_deg || 0, 0)}° to` : "along"} the beam)`;
  }
  return sh === "circle" ? `Ø${fmt(w, 2)} m circular rectenna` : sh === "rectangle" ? `${fmt(w, 2)} × ${fmt(sp.rectenna_height_m, 2)} m rectenna` : `${fmt(w, 2)} m square rectenna`;
}
async function renameDesign(d) {
  const lab = h("input", { class: "input", value: d.__label }), note = h("textarea", { class: "input", rows: 3 }, (d.__meta || {}).note || "");
  modal({ title: "Rename design", narrow: true, body: h("div", { class: "stack" }, h("label", { class: "field" }, "Name", lab), h("label", { class: "field" }, "Note", note)),
    foot: [h("button", { class: "btn", onclick: closeModal }, "Cancel"), h("button", { class: "btn primary", onclick: async () => {
      try { await api("/api/rename", { id: d.__id, label: lab.value, note: note.value }); closeModal(); S.current = null; await loadLibrary(); openDesign(d.__id, S.tab); toast("Saved"); }
      catch (e) { toast(e.message); } } }, "Save")] });
}
function deleteDesign(d) {
  const cBtn = h("button", { class: "btn", onclick: () => closeModal() }, "Cancel");
  modal({ title: "Delete design?", narrow: true, focus: cBtn, body: h("p", null, `“${d.__label}” and its files in ${d.__id} will be removed. This cannot be undone.`),
    foot: [cBtn, h("button", { class: "btn primary", style: { background: "var(--critical)", borderColor: "var(--critical)" }, onclick: async () => {
      try { await api("/api/delete", { id: d.__id }); closeModal(); S.compare.delete(d.__id); saveCompare(); S.current = null; S.currentId = null; await loadLibrary();
        const g = (d.__meta || {}).group_kind === "study" ? d.__meta.group : null;
        go(g && S.designs.some(x => x.group === g) ? "study" : "", g || undefined); toast("Deleted"); }
      catch (e) { toast(e.message); } } }, "Delete")] });
}
