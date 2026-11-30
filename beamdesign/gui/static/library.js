/* library.js */
import { api } from "./api.js";
import { renderCompare } from "./pages/compare.js";
import { go } from "./router.js";
import { S, antInfo, ls, studyTitle, typeTag } from "./state.js";
import { $, $$, h, toast } from "./util/dom.js";
import { fmt, fmtPower, powerLabel } from "./util/format.js";

// ------------------------------------------------------------------ library
export async function loadLibrary() {
  S.designs = await api("/api/designs");
  S.libLoaded = true;
  for (const d of S.designs) d.label = String(d.label || "").replace(/\b(\d{4,}(?:\.\d+)?)\s*W\b/g, (m0, v) => fmtPower(+v));
  for (const id of [...S.compare]) if (!S.designs.find(d => d.id === id)) S.compare.delete(id);
  saveCompare();
  renderLibrary();
}
export function saveCompare() { ls.set("bd-compare", [...S.compare]); const c = $("#cmp-count"); c.textContent = S.compare.size; c.classList.toggle("hidden", !S.compare.size); }
/* group shown on the current page: the open design's group, or the study page's */
function activeGroup() {
  if (S.route.view === "study" && S.route.id) return S.route.id;
  const d = S.designs.find(x => x.id === (S.loadingId || S.currentId));
  return d ? d.group : null;
}
export const isOld = (d) => d.group_kind === "study" && d.study_status === "superseded";
let libScrolledTo = null;
export function renderLibrary() {
  const lib = $("#lib");
  lib.replaceChildren();
  const q = S.filter.toLowerCase().trim();
  const act = activeGroup();
  const items = S.designs.filter(d => !q || [d.label, d.antenna, antInfo(d.antenna).label, d.group, d.study_title, d.rectenna, d.note,
    String(d.power_w), String(d.dish_m)].join(" ").toLowerCase().includes(q));
  if (!items.length) {
    lib.appendChild(h("div", { class: "hint", style: { padding: "20px 10px" } }, S.designs.length ? "No designs match the filter." : "No designs yet — press New design."));
    return;
  }
  const groups = {};
  for (const d of items) (groups[d.group] = groups[d.group] || []).push(d);
  const nOld = Object.values(groups).filter(l => isOld(l[0]) && l[0].group !== act).length;     // the active one is shown anyway
  const newestPerPhase = new Set(), seenPh = new Set();                     // server order: newest first within a phase
  for (const l of Object.values(groups)) { const x = l[0]; if (x.group_kind === "study" && !isOld(x) && !seenPh.has(x.phase)) { seenPh.add(x.phase); newestPerPhase.add(x.group); } }
  let gi = 0, lastSep = null;
  for (const [g, list] of Object.entries(groups)) {
    const d0 = list[0], study = d0.group_kind === "study", old = isOld(d0);
    if (old && !S.showOld && !q && g !== act) continue;          // superseded studies stay out of the way
    const sep = d0.scoping ? "Scoping" : study ? (old ? "Older studies (superseded)" : d0.phase != null ? `Phase ${d0.phase}` : "Studies") : null;
    if (sep && sep !== lastSep) lib.appendChild(h("div", { class: "lib-sep" + (old ? " old" : "") }, sep));
    lastSep = sep || lastSep;
    const gid = "lib-g-" + (++gi);
    const dflt = g === act || d0.scoping || (study && !old && newestPerPhase.has(g));   // default: the active group and the newest current study per phase
    const open = !!q || (g in S.groupOpen ? S.groupOpen[g] : dflt);
    const name = study ? studyTitle(g) : g;
    const toggle = h("button", { class: "g-tog lib-nav", type: "button", tabindex: -1, "aria-expanded": open ? "true" : "false", "aria-controls": gid + "-list", id: gid,
      title: (open ? "Collapse" : "Expand") + (study ? ` · folder designs/${g}` : ""),
      onclick: () => { S.groupOpen[g] = !open; ls.set("bd-groupopen", S.groupOpen); renderLibrary(); } },
      h("span", { class: "chev", "aria-hidden": "true" }, open ? "▾" : "▸"), h("span", { class: "g-name" }, name));
    const cards = h("div", { role: "list", id: gid + "-list", "aria-labelledby": gid, class: open ? "" : "hidden" });
    const box = h("div", { class: "lib-group" + (study ? " study" : "") + (old ? " old" : "") + (g === act ? " active-group" : "") },
      h("h3", null, toggle, h("span", { class: "g-r" },
        old ? h("span", { class: "badge warn", title: d0.superseded_by ? `superseded by ${studyTitle(d0.superseded_by)}` : "superseded" }, "old") : null,
        list.length > 1 ? h("button", { class: "btn ghost sm g-cmp lib-nav", type: "button", tabindex: -1, title: `Rank and compare every design in “${name}”`,
          "aria-label": `Compare study ${name}`, onclick: () => go("study", g) }, "Compare") : null, h("span", { "aria-label": `${list.length} designs` }, list.length))), cards);
    for (const d of list) {
      const cov = d.mean_inband ?? 0;
      const toggleCmp = (on) => { on ? S.compare.add(d.id) : S.compare.delete(d.id); saveCompare(); if (S.route.view === "compare") renderCompare(); };
      const cb = h("input", { type: "checkbox", class: "cmp", tabindex: -1, title: "Add to comparison (Space on the card)", "aria-label": "Compare " + d.label,
        onclick: (e) => e.stopPropagation(), onchange: (e) => toggleCmp(e.target.checked) });
      cb.checked = S.compare.has(d.id);
      const card = h("div", { class: "card lib-nav" + (d.id === (S.loadingId || S.currentId) ? " active" : "") + (d.id === S.loadingId ? " loading" : ""), role: "listitem", tabindex: -1,
        "aria-busy": d.id === S.loadingId ? "true" : null, "aria-current": d.id === S.currentId ? "page" : null,
        title: d.label + "\n" + d.id + (d.note ? "\n" + d.note : "") + "\nEnter: open · Space: add to / remove from Compare", onclick: () => go("design", d.id, S.tab),
        onkeydown: (e) => { if (e.key === "Enter") { e.preventDefault(); go("design", d.id, S.tab); } else if (e.key === " ") { e.preventDefault(); cb.checked = !cb.checked; toggleCmp(cb.checked); toast(cb.checked ? "Added to Compare" : "Removed from Compare", 1200); } } },
        cb,
        h("div", { class: "t" }, typeTag(d.antenna), h("span", { class: "lbl" }, d.label)),
        h("div", { class: "m", title: d.rectenna || null },
          h("span", { class: "c-d" }, d.aperture ? d.aperture + " m" : "D " + fmt(d.dish_m, 2) + " m"),
          d.meets_target === false
            ? h("span", { class: "c-p miss", title: `misses the ${fmt(d.target_pct, 0)} % target: worst case ${fmt(d.worst_inband, 1)} % in band` }, fmtPower(d.required_w) + " miss")
            : h("span", { class: "c-p", title: powerLabel(d.objective, d.power_w, d.required_w) }, fmtPower(d.required_w ?? d.power_w)),
          h("span", { class: "c-c", title: "Mean in-band coverage" }, fmt(cov, 0) + " %")));
      cards.appendChild(card);
    }
    lib.appendChild(box);
  }
  if (nOld && !q) lib.appendChild(h("button", { class: "btn ghost sm lib-old lib-nav", type: "button", tabindex: -1, "aria-expanded": S.showOld ? "true" : "false", onclick: () => { S.showOld = !S.showOld; ls.set("bd-showold", S.showOld); renderLibrary(); } },
    S.showOld ? "Hide older studies" : `Show ${nOld} older ${nOld === 1 ? "study" : "studies"}`));
  // one tab stop: the active card (else the first item); arrows move inside the library
  const navs = $$(".lib-nav", lib).filter(x => x.offsetParent !== null || !x.closest(".hidden"));
  const cur = lib.querySelector(".card.active") || navs[0];
  if (cur) cur.tabIndex = 0;
  const key = S.loadingId || S.currentId || act;
  if (key && key !== libScrolledTo) {        // bring the active card (or group) into view once per navigation
    libScrolledTo = key;
    requestAnimationFrame(() => { const a = lib.querySelector(".card.active") || lib.querySelector(".active-group"); if (a) a.scrollIntoView({ block: "nearest" }); });
  }
}
$("#lib").addEventListener("keydown", (e) => {
  if (!["ArrowDown", "ArrowUp", "Home", "End"].includes(e.key)) return;
  const navs = $$(".lib-nav", $("#lib")).filter(x => !x.closest(".hidden"));
  const i = navs.indexOf(document.activeElement);
  if (i < 0) return;
  e.preventDefault();
  const n = e.key === "Home" ? 0 : e.key === "End" ? navs.length - 1 : Math.max(0, Math.min(navs.length - 1, i + (e.key === "ArrowDown" ? 1 : -1)));
  navs.forEach(x => x.tabIndex = -1); navs[n].tabIndex = 0; navs[n].focus();
});
$("#lib-search").addEventListener("input", (e) => { S.filter = e.target.value; renderLibrary(); });
// clickable table rows (class "click", tabindex 0) open with Enter / Space like a button
document.addEventListener("keydown", (e) => {
  const t = e.target;
  if ((e.key === "Enter" || e.key === " ") && t && t.matches && t.matches("tr.click")) { e.preventDefault(); t.click(); }
});
