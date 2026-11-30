/* design/files.js */
import { api, url } from "../api.js";
import { IC, h, svgIcon, toast } from "../util/dom.js";
import { parseCsv } from "../util/format.js";

// ---------- CAD (STEP) export: written only when asked, to <design folder>/CAD/
const CAD_MODES = [["both", "Both: positioned and surface only"], ["positioned", "Positioned: main-vertex frame, with each part's rotation and offset"],
  ["surface", "Surface only: no position or rotation set"]];
async function cadPanel(d) {
  const panel = h("div", { class: "panel" }, h("div", { class: "panel-title" }, "CAD export (STEP)"));
  let st;
  try { st = await api.get("/api/cad", { id: d.__id }); } catch (e) { panel.appendChild(h("p", { class: "err-text" }, e.message)); return panel; }
  const list = h("div", { class: "mt" });
  const showFiles = (files) => list.replaceChildren(files.length ? h("div", { class: "table-wrap" }, h("table", { class: "t files" },
    h("thead", null, h("tr", null, h("th", null, "File (CAD folder)"), h("th", { class: "n" }, "Size"), h("th"))),
    h("tbody", null, files.map(f => h("tr", null, h("td", null, h("code", null, f.name)), h("td", { class: "n" }, (f.bytes / 1024).toFixed(1) + " kB"),
      h("td", null, h("a", { class: "btn sm", href: url("/api/cadfile", { id: d.__id, name: f.name }) }, svgIcon(IC.dl, 14), "Download")))))))
    : h("p", { class: "hint" }, "No STEP files yet."));
  const sel = h("select", { class: "input", "aria-label": "STEP export mode", style: { maxWidth: "460px" } }, CAD_MODES.map(([v, lab]) => h("option", { value: v }, lab)));
  const btn = h("button", { class: "btn primary", type: "button", disabled: !(st.supported && st.available) || null, onclick: async () => {
    btn.disabled = true; btn.textContent = "Exporting…";
    try { const r = await api("/api/cad", { id: d.__id, mode: sel.value }); showFiles(r.files); toast("STEP files written to CAD/"); }
    catch (e) { toast(e.message, 5000); }
    btn.disabled = false; btn.replaceChildren(svgIcon(IC.dl, 14), "Export STEP"); } }, svgIcon(IC.dl, 14), "Export STEP");
  panel.append(h("p", { class: "desc" }, "One STEP file per part (main reflector, subreflector, horn), written to the CAD folder of this design only when you press Export. " +
    "Reflectors are thin sheets with no thickness; the horn is a solid with a 3 mm wall. Units are mm."),
    h("div", { class: "flex" }, sel, btn),
    !st.supported ? h("p", { class: "hint" }, "STEP export is not available for this antenna type yet (supported: " + st.supported_antennas.join(", ") + ").") : null,
    st.supported && !st.available ? h("p", { class: "err-text" }, "STEP export needs the cadquery package (pip install cadquery).") : null, list);
  showFiles(st.files);
  return panel;
}
// ---------- files
export async function tabFiles(c, d) {
  const cadBox = h("div");
  c.appendChild(cadBox);
  cadPanel(d).then(el => cadBox.replaceChildren(el));
  const p = h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Files",
    h("span", { class: "r" }, h("a", { class: "btn sm", href: url("/api/zip", { id: d.__id }) }, svgIcon(IC.dl, 14), "Download all (.zip)"))),
    h("p", { class: "desc path" }, h("code", null, d.__id)));
  c.appendChild(p);
  let files = [];
  try { files = await api.get("/api/files", { id: d.__id }); } catch (e) { p.appendChild(h("p", { class: "err-text" }, e.message)); return; }
  const DESC = { "HFSS_BUILD.md": "Build sheet: geometry, horn, variables, curves, operating table", "design.json": "Everything, machine readable",
    "operating_table.csv": "Focus setting and power per distance", "hfss_variables.csv": "HFSS design variables", "density_profiles.csv": "Radial power density per distance",
    "density_maps.csv": "2-D power-density maps per distance", "gui_meta.json": "Name and note from the GUI", "beam_table.csv": "Gain and beamwidth per case",
    "main_profile.csv": "Shaped main reflector (r, z) profile, mm", "sub_profile.csv": "Shaped subreflector (r, z) profile, mm" };
  const preview = h("div", { class: "mt" });
  p.appendChild(h("div", { class: "table-wrap" }, h("table", { class: "t files" }, h("thead", null, h("tr", null, h("th", null, "File"), h("th", null, "Contents"), h("th", { class: "n" }, "Size"), h("th"))),
    h("tbody", null, files.map(f => h("tr", null, h("td", null, h("code", null, f.name)), h("td", null, DESC[f.name] || ""), h("td", { class: "n" }, (f.bytes / 1024).toFixed(1) + " kB"),
      h("td", null, h("div", { class: "flex" },
        /\.(md|csv)$/.test(f.name) && f.bytes < 600000 ? h("button", { class: "btn sm", onclick: () => previewFile(d, f.name, preview) }, svgIcon(IC.eye, 14), "View") : null,
        h("a", { class: "btn sm", href: url("/api/file", { id: d.__id, name: f.name, download: 1 }) }, svgIcon(IC.dl, 14), "Download")))))))));
  p.appendChild(preview);
}
async function previewFile(d, name, box) {
  let r, text;
  try { r = await fetch(url("/api/file", { id: d.__id, name })); text = await r.text(); }
  catch (e) { box.replaceChildren(h("p", { class: "err-text" }, "Could not load the file: " + e.message)); return; }
  if (!r.ok) { let m = `HTTP ${r.status}`; try { m = JSON.parse(text).error || m; } catch (e) {} box.replaceChildren(h("p", { class: "err-text" }, `Could not load ${name}: ${m}`)); return; }
  const head = h("div", { class: "panel-title" }, "Preview: ", h("code", null, name),
    h("span", { class: "r" }, h("button", { class: "btn ghost sm icon-btn", type: "button", "aria-label": "Close the preview", title: "Close", onclick: () => box.replaceChildren() }, svgIcon(IC.x, 14))));
  if (name.endsWith(".md")) box.replaceChildren(head, h("div", { class: "md panel" , html: MD.render(text) }));
  else {
    const all = parseCsv(text.trim()), lines = all.slice(0, 301);
    const num = (x) => /^[-+]?(\d+\.?\d*|\.\d+)(e[-+]?\d+)?$/i.test(x.trim());
    box.replaceChildren(head, h("div", { class: "table-wrap" }, h("table", { class: "t" }, h("thead", null, h("tr", null, lines[0].map(x => h("th", null, x)))),
      h("tbody", null, lines.slice(1).map(l => h("tr", null, l.map(x => h("td", { class: num(x) ? "n" : "wrap" }, x))))))),
      all.length > 301 ? h("p", { class: "hint" }, "First 300 rows shown — download for the rest.") : "");
  }
  box.scrollIntoView({ block: "start", behavior: "smooth" });
}
