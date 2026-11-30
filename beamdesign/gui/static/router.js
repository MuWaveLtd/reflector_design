/* router.js */
import { openDesign } from "./design/index.js";
import { renderLibrary } from "./library.js";
import { renderCompare } from "./pages/compare.js";
import { renderDocs, renderGranet } from "./pages/granet.js";
import { renderStudy } from "./pages/study.js";
import { renderEquations, renderWelcome } from "./pages/welcome.js";
import { S, newView, tokens } from "./state.js";
import { $, $$ } from "./util/dom.js";

// ------------------------------------------------------------------ routing
export function go(view, arg, tab) {
  let hash = "#/" + view;
  if (arg) hash += "/" + encodeURIComponent(arg);
  if (tab) hash += "/" + tab;
  if (location.hash !== hash) location.hash = hash; else route();
}
/* "#/design/<id>/<tab>" -> {view: "design", id, tab}; "#/study/<group>" -> {view: "study", id}; "" -> {view: ""} */
export function parseRoute(hash) {
  let parts;
  try { parts = hash.replace(/^#\/?/, "").split("/").map(decodeURIComponent); }
  catch (e) { parts = [""]; }
  return { view: parts[0] || "", id: parts[1] || null, tab: parts[2] || null };
}
export async function route() {
  const r = S.route = parseRoute(location.hash);          // the one place the hash is parsed
  document.body.classList.remove("drawer-open"); $("#menu-btn").setAttribute("aria-expanded", "false");
  const view = r.view;
  const navOf = view === "docs" ? "equations" : view;      // Reference = equations + documents
  $$(".topnav [data-nav]").forEach(b => b.classList.toggle("active", b.dataset.nav === navOf));
  Charts.hideTip();
  if (view === "design" && r.id) {
    await openDesign(r.id, r.tab || S.tab);
    $("#main").scrollTop = 0;
    return;
  }
  newView(); tokens.open++;                       // abandon any design / compare / docs still loading
  S.currentId = null; S.loadingId = null; renderLibrary();
  if (view === "equations") renderEquations(r.id);
  else if (view === "docs") renderDocs(r.id);
  else if (view === "granet") renderGranet();
  else if (view === "compare") renderCompare();
  else if (view === "study" && r.id) renderStudy(r.id);
  else renderWelcome();
  $("#main").scrollTop = 0;
}
window.addEventListener("hashchange", route);
