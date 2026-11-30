/* state.js */
import { fmt } from "./util/format.js";
import { h } from "./util/dom.js";

export const ls = { get(k, d) { try { const v = localStorage.getItem(k); return v === null ? d : JSON.parse(v); } catch (e) { return d; } },
             set(k, v) { try { localStorage.setItem(k, JSON.stringify(v)); } catch (e) {} } };
// ------------------------------------------------------------------ state
export const S = {
  meta: null, designs: [], current: null, currentId: null, tab: "overview", unit: ls.get("bd-unit", "mm"),
  route: { view: "", id: null, tab: null },      // the parsed location.hash (set by router.route)
  compare: new Set(ls.get("bd-compare", [])), jobs: ls.get("bd-jobs", []), rangeIdx: 0,
  mapMode: ls.get("bd-mapmode", "band"), mapView: ls.get("bd-mapview", "rectenna"), dcEff: ls.get("bd-dceff", 70), filter: "", contours: ls.get("bd-contours", true),
  groupOpen: ls.get("bd-groupopen", {}), showOld: ls.get("bd-showold", false),
};
export const ANT_COLOR = { cassegrain: "var(--series-1)", cassegrain_vertex: "var(--series-7)", ring_focus: "var(--series-3)",
                    offset: "var(--series-2)", offset_gregorian: "var(--series-5)", offset_cassegrain: "var(--series-4)",
                    offset_fanbeam: "var(--series-9)",
                    cassegrain_shaped: "var(--series-10)", gregorian: "var(--series-6)" };
const ANT_EQ = { "sec8-11": "offset", "sec8-13": "cassegrain", "sec8-16": "ring_focus", "sec8-17": "mizugutch", "sec8-20": "fanbeam" };
// per antenna where one textbook section covers several types (Sec. 8-20: fan-beam and dual-shaped Cassegrain)
export const DUAL = new Set(["cassegrain", "cassegrain_vertex", "cassegrain_shaped", "ring_focus", "offset_gregorian", "offset_cassegrain", "gregorian"]);
export const CENTRE_FED = new Set(["cassegrain", "cassegrain_vertex", "cassegrain_shaped", "ring_focus", "gregorian"]);
const ANT_EQ_BY_ANT = { offset_fanbeam: "fanbeam", cassegrain_shaped: "shaped_dual", gregorian: "gregorian" };
export const antEq = (a) => ANT_EQ_BY_ANT[a] || ANT_EQ[antInfo(a).ref] || "cassegrain";
export const isFan = (d) => d && d.spec && d.spec.antenna === "offset_fanbeam";
/* fan-beam designs: D is the long aperture side; always "long × short" whatever the axes */
export const dishText = (d) => {
  const g = d.geometry || {};
  if (isFan(d) && g.aperture_x && g.aperture_y) {
    const [lo, hi] = [g.aperture_x.mm / 1000, g.aperture_y.mm / 1000].sort((a, b) => a - b);
    return `${fmt(hi, 2)} × ${fmt(lo, 2)}`;
  }
  return fmt(d.dish_diameter_m, 2);
};
/* study display name: study.json title, else the folder name with break points after underscores */
export function studyTitle(name) {
  const x = (S.designs || []).find(r => r.group === name && r.study_title);
  return x ? x.study_title : String(name).replace(/_/g, "_\u200b");
}
/* rank a group from the library summary: least power that meets the target (others after, by worst case), else worst coverage */
export function rankSummary(list) {
  const allMin = list.length && list.every(x => x.objective === "min_power");
  const r = list.slice().sort(allMin
    ? (p, q) => ((q.meets_target !== false) - (p.meets_target !== false)) || ((p.meets_target !== false) ? (p.required_w ?? Infinity) - (q.required_w ?? Infinity) : (q.worst_inband ?? -1) - (p.worst_inband ?? -1))
    : (p, q) => (q.worst_inband ?? -1) - (p.worst_inband ?? -1) || (q.mean_inband ?? 0) - (p.mean_inband ?? 0) || p.dish_m - q.dish_m);
  return { allMin, ranked: r };
}
/* view / design-load tokens: a started load is abandoned when the token has moved on */
export const tokens = { view: 0, open: 0 };
/* timers and animations of the current view register a stop function; it runs when the view or tab changes */
const leaveHooks = new Set();
export const onLeaveView = (stop) => { leaveHooks.add(stop); };
export function runLeaveHooks() { const hooks = [...leaveHooks]; leaveHooks.clear(); hooks.forEach(fn => { try { fn(); } catch (e) { /* the view is gone anyway */ } }); }
export const newView = () => { runLeaveHooks(); return ++tokens.view; };
/* short type codes shown in lists in place of a coloured dot (colour per type is kept for plots that compare types) */
export const ANT_CODE = { cassegrain: "CR", cassegrain_vertex: "CV", ring_focus: "RF", offset: "OS", offset_gregorian: "OG",
                          offset_cassegrain: "OC", offset_fanbeam: "FB", cassegrain_shaped: "CS" };
export const typeTag = (a) => h("span", { class: "tcode", title: antInfo(a).label }, ANT_CODE[a] || String(a || "?").slice(0, 2).toUpperCase());
export const antInfo = (a) => (S.meta && S.meta.antenna_info[a]) || { label: a, short: a, blurb: "" };
