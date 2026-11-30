/* pages/welcome.js */
import { fmtDensityN } from "../design/overview.js";
import { confBadge, eqBlock } from "../eqref.js";
import { isOld, renderLibrary } from "../library.js";
import { go } from "../router.js";
import { S, antInfo, ls, rankSummary, studyTitle, typeTag } from "../state.js";
import { $, IC, closeModal, h, modal, svgIcon } from "../util/dom.js";
import { fmt, fmtPower } from "../util/format.js";

// ------------------------------------------------------------------ other pages
/* the Reference page: equations and documents under one top-bar button */
export function refSwitch(active) {
  return h("div", { class: "seg", role: "group", "aria-label": "Reference" }, [["equations", "Equations"], ["docs", "Documents"]].map(([k, lab]) =>
    h("button", { type: "button", "aria-pressed": k === active ? "true" : "false", onclick: () => { if (k !== active) go(k); } }, lab)));
}
/* best design of a group from the library summary (no file fetches): least power that meets the target, else best worst case */
function studySummary(list) {
  const { allMin, ranked } = rankSummary(list);
  return { allMin, best: ranked[0], anyOk: list.some(x => x.meets_target !== false), mixedSpecs: new Set(list.map(x => x.spec_sig)).size > 1 };
}
export function renderWelcome() {
  const v = $("#view");
  const groups = {};
  for (const d of S.designs) if (d.group_kind === "study") (groups[d.group] = groups[d.group] || []).push(d);
  const rows = Object.entries(groups).map(([g, list]) => ({ g, list, ...studySummary(list), old: isOld(list[0]), phase: list[0].phase }));
  // starts in the data: the studies table, with a one-line page head (no centred hero with three equal buttons)
  const intro = h("div", { class: "page-head" }, h("div", null, h("h2", null, "Studies"),
      h("div", { class: "sub" }, "Best design of each study. Open a row for the full ranking; every figure links (§) to its equation and textbook section.")),
    h("div", { class: "actions" }, h("button", { class: "btn", onclick: openHelp }, "How it works"), h("button", { class: "btn", onclick: () => go("equations") }, "Equations")));
  if (!rows.length) { v.replaceChildren(intro, h("p", { class: "hint", style: { textAlign: "center" } }, "No studies yet: give a run a study name in the New design form (section 5) to group designs into one.")); return; }
  const open = (g) => go("study", g);
  const cell = (r) => {
    const { list, allMin, best: x, anyOk } = r;
    const ratio = allMin && anyOk && x.required_w && x.tau_floor_w ? x.required_w / x.tau_floor_w : NaN;
    const back = x.back_first ? `${fmtDensityN(x.back_first[1])} W/m² at ${x.back_first[0]}` : null;
    return { list, allMin, x, anyOk, ratio, back,
      need: allMin ? (anyOk ? fmtPower(x.required_w) : h("span", { class: "miss" }, "none meets")) : fmtPower(x.required_w ?? x.power_w),
      worst: `${fmt(x.worst_inband, 1)}`, ant: antInfo(x.antenna).short, dish: x.aperture || fmt(x.dish_m, 2) };
  };
  const tb = h("table", { class: "t summary dash" },
    h("thead", null, h("tr", null, h("th", null, "Study", h("small", null, "cases · rectenna")), h("th", null, "Best", h("small", null, "type · dish (m)")),
      h("th", { class: "n", title: "Source power needed (least-power studies) or used" }, "Need", h("small", null, "source")),
      h("th", { class: "n", title: "Worst-case share of the rectenna in band" }, "Worst", h("small", null, "%")),
      h("th", { class: "n", title: "Power needed ÷ τ floor of the best design" }, "×τ", h("small", null, "floor")),
      h("th", { class: "n", title: "Back-lobe density behind the best design (first reported distance)" }, "Behind", h("small", null, "W/m²")),
      h("th", { class: "n", title: "Front-to-back ratio" }, "F/B", h("small", null, "dB")))),
    h("tbody", null, ...phaseBlocks(rows, (r) => {
      const c = cell(r);
      return h("tr", { class: "click" + (r.old ? " old" : ""), tabindex: 0, role: "link", "aria-label": "Open study " + studyTitle(r.g), onclick: () => open(r.g) },
        h("td", { class: "dname" }, h("b", null, studyTitle(r.g)), r.old ? h("span", { class: "badge warn", style: { marginLeft: "6px" } }, "superseded") : null,
          h("div", { class: "hint meta" }, h("span", null, c.x.case_span || "—"), h("span", null, c.x.rectenna), r.mixedSpecs ? h("span", null, "mixed specs") : null, h("span", null, `${c.list.length} designs`))),
        h("td", null, h("span", { class: "flex", style: { flexWrap: "nowrap", gap: "6px" } }, typeTag(c.x.antenna), c.ant), h("div", { class: "hint" }, c.dish + " m")),
        h("td", { class: "n" }, c.need), h("td", { class: "n" }, c.worst),
        h("td", { class: "n", title: c.allMin ? null : "fixed-power (best-coverage) study: no power-needed figure to compare with the floor" }, isFinite(c.ratio) ? fmt(c.ratio, 2) + "×" : c.allMin ? "—" : "n/a"),
        h("td", { class: "n" }, c.x.back_first ? fmtDensityN(c.x.back_first[1]) : "—", c.x.back_first ? h("div", { class: "hint" }, "at " + c.x.back_first[0]) : null),
        h("td", { class: "n" }, c.x.fb_db != null ? fmt(c.x.fb_db, 1) : "—"));
    }, (label, n) => h("tr", { class: "phase-row" }, h("th", { colspan: 7 }, label)))));
  // phone: one card per study
  const cards = h("div", { class: "dash-cards" }, ...phaseBlocks(rows, (r) => {
    const c = cell(r);
    return h("button", { type: "button", class: "dash-card" + (r.old ? " old" : ""), onclick: () => open(r.g) },
      h("b", null, studyTitle(r.g)), r.old ? h("span", { class: "badge warn" }, "superseded") : null,
      h("span", { class: "hint" }, c.x.case_span || "", "  ", c.x.rectenna),
      h("span", null, [c.ant, c.dish + " m", typeof c.need === "string" ? c.need : "misses", isFinite(c.ratio) ? fmt(c.ratio, 2) + "× τ" : null, c.x.fb_db != null ? `F/B ${fmt(c.x.fb_db, 0)} dB` : null].filter(Boolean).join(" · ")));
  }, (label) => h("div", { class: "lib-sep" }, label)));
  const nOld = rows.filter(r => r.old).length;
  const oldBtn = nOld ? h("button", { class: "btn ghost sm", type: "button", "aria-expanded": S.showOld ? "true" : "false", onclick: () => { S.showOld = !S.showOld; ls.set("bd-showold", S.showOld); renderWelcome(); renderLibrary(); } },
    S.showOld ? "Hide older studies" : `Show ${nOld} older ${nOld === 1 ? "study" : "studies"}`) : null;
  v.replaceChildren(intro, h("div", null, h("div", { class: "table-wrap summary" }, tb), cards,
    h("div", { class: "flex mt-8" }, oldBtn,
      h("span", { class: "hint" }, "×τ “n/a”: a best-coverage study at a fixed power (no power-needed figure). “—”: a file without the τ check or back-radiation estimate — use Re-evaluate all on its study page."))));
}
/* rows grouped as "Phase N" (current studies), then "Older studies" when shown */
function phaseBlocks(rows, mk, sep) {
  const cur = rows.filter(r => !r.old), old = rows.filter(r => r.old);
  const out = [];
  let last = null;
  for (const r of cur) { const lab = r.phase != null ? `Phase ${r.phase}` : "Other studies"; if (lab !== last) { out.push(sep(lab)); last = lab; } out.push(mk(r)); }
  if (old.length && S.showOld) { out.push(sep("Older studies (superseded)")); old.forEach(r => out.push(mk(r))); }
  return out;
}
export function openHelp() {
  modal({ title: "How beamdesign works", narrow: false, body: h("div", { class: "stack" },
    h("ol", { style: { margin: 0, paddingLeft: "20px", display: "grid", gap: "8px" } },
      h("li", null, h("b", null, "New design"), " — choose power, frequency, distances, rectenna (square, rectangle or circle, with its target power-density band) and an antenna type. The designer searches dish sizes and focus settings and writes an HFSS package. Runs happen in the background; progress shows in the sidebar."),
      h("li", null, h("b", null, "Overview"), " — key numbers, a to-scale side view with geometric-optics rays, and coverage/power against distance."),
      h("li", null, h("b", null, "Rectenna performance"), " — the power-density map at each distance (band view: green in band, blue below, red above), cuts, efficiencies and a DC estimate from your RF→DC efficiency."),
      h("li", null, h("b", null, "Re-evaluate"), " — keep a design's geometry and try a different rectenna, band, distance list, power or line loss (seconds to a minute)."),
      h("li", null, h("b", null, "HFSS inputs"), " — Antenna Toolkit numbers, design variables, equation-based curves, horn build steps and per-distance set-up; copy buttons everywhere; mm / inch toggle."),
      h("li", null, h("b", null, "Losses & checks"), " — the itemised Milligan loss budget, each item linked to its equation and confidence rating, and what to verify in HFSS."),
      h("li", null, h("b", null, "Compare"), " — tick designs in the library and open Compare. ", h("b", null, "Compare"), " on a library group ranks all its designs (power needed or worst coverage, against the τ floor)."),
      h("li", null, h("b", null, "Studies"), " — give a run a study name to save it in designs/<study>/<antenna>; tick “several antenna types” to run the same inputs for each type into one study.")),
    h("div", { class: "callout note" }, svgIcon(IC.info, 18), h("div", null, "Model: geometric-optics ray tracing and a Fresnel near-field integral, with losses from Milligan, ", h("i", null, "Modern Antenna Design"), " 2e. It is a design tool — confirm final numbers in HFSS (IE/MoM for subreflectors under ~10λ).")),
    h("div", null, h("b", null, "Keyboard: "), h("code", null, "N"), " new design · ", h("code", null, "/"), " filter library · ", h("code", null, "?"), " this help · ", h("code", null, "Esc"), " close")),
    foot: [h("button", { class: "btn primary", onclick: closeModal }, "Got it")] });
}
export function renderEquations(focusKey) {
  const v = $("#view");
  const q = h("input", { class: "input", type: "search", placeholder: "Search equations, sections or symbols", style: { maxWidth: "360px" }, "aria-label": "Search equations" });
  const list = h("div", { class: "stack" });
  const count = h("span", { class: "hint", "aria-live": "polite" });
  const hiddenConf = {};
  v.replaceChildren(h("div", { class: "page-head" }, h("div", null, h("div", { class: "ref-switch" }, refSwitch("equations")), h("h2", null, "Equation reference"),
    h("div", { class: "sub" }, h("span", null, "Every model used by the designer, its source in Milligan, ", h("i", null, "Modern Antenna Design"), " (2nd ed.), and the audit's confidence rating.")))),
    h("div", { class: "flex mb-16" }, q, h("span", { class: "hint" }, "Show:"), ...Object.entries(window.EQ_CONF).map(([k, t]) => {
      const b = h("button", { type: "button", class: "eq-filter", "aria-pressed": "true", title: t + " (click to show/hide)", style: { background: "none", border: 0, padding: 0 },
        onclick: () => { const on = b.getAttribute("aria-pressed") === "true"; b.setAttribute("aria-pressed", on ? "false" : "true"); hiddenConf[k] = on; draw(); } }, confBadge(k));
      return b; }), count), list);
  function draw() {
    const s = q.value.toLowerCase();
    list.replaceChildren();
    const groups = {};
    let n = 0;
    for (const [k, e] of Object.entries(window.EQ)) {
      const hay = (e.title + e.ref + e.text + e.group + e.eq.replace(/<[^>]+>/g, "")).toLowerCase();
      if ((s && !hay.includes(s)) || hiddenConf[e.conf]) continue;
      n++;
      (groups[e.group] = groups[e.group] || []).push([k, e]);
    }
    for (const [g, es] of Object.entries(groups)) {
      list.appendChild(h("h3", { style: { margin: "8px 0 0" } }, g));
      for (const [k, e] of es) {
        const card = h("div", { class: "eq-card", id: "eq-" + k }, h("h4", null, e.title, h("span", { class: "ref" }, "· " + e.ref)), eqBlock(e, k));
        if (k === focusKey) card.style.boxShadow = "0 0 0 2px var(--accent)";
        list.appendChild(card);
      }
    }
    count.textContent = `${n} of ${Object.keys(window.EQ).length}`;
    if (!list.children.length) list.appendChild(h("p", { class: "hint" }, "No equations match."));
  }
  q.addEventListener("input", draw);
  draw();
  if (focusKey) setTimeout(() => { const el = document.getElementById("eq-" + focusKey); if (el) el.scrollIntoView({ block: "center" }); }, 50);
}
