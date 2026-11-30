/* app.js */
import { api, url } from "./api.js";
import { renderDesign } from "./design/index.js";
import { pollJobs, renderJobs } from "./jobs.js";
import { loadLibrary, saveCompare } from "./library.js";
import { renderCompare } from "./pages/compare.js";
import { renderStudy } from "./pages/study.js";
import { openHelp, renderWelcome } from "./pages/welcome.js";
import { go, route } from "./router.js";
import { openSpecForm } from "./specform.js";
import { S } from "./state.js";
import { $, $$, closeModal, h, loadingBox, modalStack, svgIcon, toast } from "./util/dom.js";

Charts.setExportHandler(async (id, plot, button) => {
  button.disabled = true;
  try {
    const result = await api("/api/plot", { id, plot });
    const link = h("a", { href: url("/api/plotfile", { id, name: result.name }), download: result.name });
    document.body.appendChild(link); link.click(); link.remove();
    toast(`PNG saved in ${id}/plots/`, 4200);
  } catch (e) { toast(e.message, 5000); }
  finally { button.disabled = false; }
});
document.addEventListener("keydown", (e) => {
  if (e.key === "Escape" && modalStack.length) { closeModal(); return; }
  if (e.key === "Tab" && modalStack.length) {                  // keep focus inside the dialog
    const m = modalStack[modalStack.length - 1].ov;
    const f = $$("button, input, select, textarea, a[href], [tabindex='0']", m).filter(x => !x.disabled && x.offsetParent);
    if (!f.length) return;
    if (!m.contains(document.activeElement)) { f[0].focus(); e.preventDefault(); return; }
    if (e.shiftKey && document.activeElement === f[0]) { f[f.length - 1].focus(); e.preventDefault(); }
    else if (!e.shiftKey && document.activeElement === f[f.length - 1]) { f[0].focus(); e.preventDefault(); }
    return;
  }
  if (modalStack.length || /INPUT|TEXTAREA|SELECT/.test(document.activeElement.tagName)) return;
  if (e.key === "/") { $("#lib-search").focus(); e.preventDefault(); }
  else if (e.key === "n" || e.key === "N") { openSpecForm("new"); e.preventDefault(); }
  else if (e.key === "?") { openHelp(); }
});
const SUN = '<circle cx="12" cy="12" r="4"/><path d="M12 2v2M12 20v2M4.9 4.9l1.4 1.4M17.7 17.7l1.4 1.4M2 12h2M20 12h2M4.9 19.1l1.4-1.4M17.7 6.3l1.4-1.4"/>';
const MOON = '<path d="M21 13A9 9 0 1 1 11 3a7 7 0 0 0 10 10z"/>';
function themeIcon() {
  const dark = (document.documentElement.dataset.theme || (matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light")) === "dark";
  const b = $("#theme-btn"); b.replaceChildren(svgIcon(dark ? SUN : MOON, 16));
  b.title = dark ? "Switch to light theme" : "Switch to dark theme";
}
themeIcon();
const setDrawer = (on) => { document.body.classList.toggle("drawer-open", on); $("#menu-btn").setAttribute("aria-expanded", on ? "true" : "false"); };
$("#menu-btn").addEventListener("click", () => setDrawer(!document.body.classList.contains("drawer-open")));
$("#main").addEventListener("click", () => setDrawer(false));
/* redraw the current view without jumping to the top (charts are drawn in rAF, so restore after two frames) */
export async function redrawKeepScroll() {
  if (!S.meta || !S.libLoaded) return;                           // still booting: nothing to redraw yet
  const main = $("#main"), y = main.scrollTop;
  if (S.currentId && S.current) renderDesign();
  else if (S.route.view === "study" && S.route.id) await renderStudy(S.route.id);
  else if (S.route.view === "compare") await renderCompare();
  else if (S.route.view === "") renderWelcome();
  else return;
  main.scrollTop = y;
  requestAnimationFrame(() => requestAnimationFrame(() => { main.scrollTop = y; }));
}
$("#theme-btn").addEventListener("click", () => {
  const cur = document.documentElement.dataset.theme || (matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light");
  const nx = cur === "dark" ? "light" : "dark";
  document.documentElement.dataset.theme = nx;
  try { localStorage.setItem("bd-theme", nx); } catch (e) {}
  themeIcon();
  if (S.currentId || S.route.view === "study" || S.route.view === "compare") redrawKeepScroll();
});
$$(".topnav [data-nav]").forEach(b => b.addEventListener("click", () => go(b.dataset.nav)));
let rsT;
let lastW = window.innerWidth;
window.addEventListener("resize", () => { clearTimeout(rsT); rsT = setTimeout(() => {
  if (Math.abs(window.innerWidth - lastW) < 8 || modalStack.length) return;        // height-only changes (mobile toolbars) do not reflow charts
  lastW = window.innerWidth;
  redrawKeepScroll();
}, 250); });
window.__bdBooted = true;
(async function boot() {
  $("#view").replaceChildren(loadingBox("Loading the design library…"));
  $("#lib").replaceChildren(...Array.from({ length: 6 }, () => h("div", { class: "card skel", "aria-hidden": "true" }, h("i"), h("i"), h("i"))));
  try { S.meta = await api("/api/meta"); }
  catch (e) { $("#view").replaceChildren(h("div", { class: "empty" }, h("h2", null, "Cannot reach the beamdesign server"), h("p", null, "Start it with: python -m beamdesign.gui"))); return; }
  $("#brand-ver").textContent = S.meta.version ? "v" + S.meta.version : "";
  saveCompare();
  await loadLibrary();
  renderJobs();
  if (S.jobs.some(j => j.status === "running" || j.status === "queued")) pollJobs();
  route();
})();
