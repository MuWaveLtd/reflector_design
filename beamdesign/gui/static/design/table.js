/* design/table.js */
import { url } from "../api.js";
import { go } from "../router.js";
import { S } from "../state.js";
import { IC, copyBtn, h, svgIcon } from "../util/dom.js";
import { fmtPower, minus } from "../util/format.js";
import { COL_DEC } from "./hfss.js";
import { COLS, POWER_COLS } from "./losses.js";

export function tabTable(c, d) {
  const rows = d.operating || [];
  const keys = rows.length ? Object.keys(rows[0]).filter(k => !k.startsWith("profile") && k !== "map" && k !== "beam" && k !== "footprint" && k !== "panels" && k !== "panel_footprints"
    && !((k === "nf_x_mm" || k === "nf_y_mm") && rows.every(r => r[k] === 0))) : [];
  const p = h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Operating table", h("span", { class: "r" },
    copyBtn(() => [keys.join("\t")].concat(rows.map(r => keys.map(k => r[k]).join("\t"))).join("\n"), "Copy", "Table"),
    h("a", { class: "btn sm", href: url("/api/file", { id: d.__id, name: "operating_table.csv", download: 1 }) }, svgIcon(IC.dl, 14), "CSV"))));
  p.appendChild(h("p", { class: "desc" }, `One row per ${rows.some(r => r.altitude_m != null) ? "operating case (altitude × ground offset)" : "distance"}: focus setting, source power, predicted rectenna performance and the HFSS near-field rectangle centre. Hover a column header for its meaning; ↑ red S max = above the band, ↓ amber S min = below it; NF x / NF y columns are hidden when they are all zero. Powers are rounded here — Copy and CSV give the exact watts. Click a row to see its map.`));
  const slantT = rows.some(r => r.altitude_m != null);
  const head = (k) => k === "range_m" && slantT ? "Slant range (m)" : POWER_COLS.has(k) ? (COLS[k] || [k])[0].replace(/ \(W\)$/, "") : (COLS[k] || [k])[0];
  const tb = h("table", { class: "t" }, h("thead", null, h("tr", null, keys.map(k => h("th", { class: typeof rows[0][k] === "number" ? "n" : "", title: (COLS[k] || [])[1] || k }, head(k))))),
    h("tbody", null, rows.map((r, i) => h("tr", { class: "click" + (i === S.rangeIdx ? " sel" : ""), tabindex: 0, title: "Open this distance in the Performance tab",
      onclick: () => { S.rangeIdx = i; go("design", d.__id, "performance"); } },
      keys.map(k => {
        const v = r[k];
        const flag = k === "s_max" && v > d.spec.s_hi ? "hi" : k === "s_min" && v < d.spec.s_lo ? "lo" : "";
        return h("td", { class: (typeof v === "number" ? "n " : "") + flag, title: flag === "hi" ? "above the band upper limit" : flag === "lo" ? "below the band lower limit" : null },
          flag === "hi" ? "↑ " : flag === "lo" ? "↓ " : "", typeof v === "boolean" ? (v ? "yes" : "no") : typeof v === "number" ? (POWER_COLS.has(k) ? fmtPower(v) : minus(v.toFixed((COL_DEC[k] ?? 2) + (flag ? 1 : 0)))) : String(v));
      })))));
  p.appendChild(h("div", { class: "table-wrap" }, tb));
  c.appendChild(p);
}
