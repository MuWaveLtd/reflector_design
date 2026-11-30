/* util/format.js */
import { h } from "./dom.js";

export const fmt = (v, d = 1) => (v === null || v === undefined || !isFinite(v)) ? "—" : (+v).toFixed(d);
export const M_PER_FT = 0.3048;      // metres per international foot
export const KM_SWITCH_M = 1e4;      // distances from this length on are shown in km
export const fmtDist = (m) => m >= KM_SWITCH_M ? `${+(m / 1e3).toFixed(3)} km` : `${+m.toFixed(2)} m`;
/* case labels: range geometry "25 m"; altitudes x offsets "60 kft · 10 km"; slant envelope "15 km · ψ 10° · φ 0°"
   (slant range, angle from vertical, rectenna heading: several headings share one altitude and offset) */
export const caseLabel = (r) => r.envelope ? `${+(r.range_m / 1000).toFixed(2)} km · ψ ${+(+r.incidence_deg).toFixed(1)}° · φ ${+(+r.heading_deg).toFixed(0)}°`
  : r.altitude_m != null ? `${+(r.altitude_m / M_PER_FT / 1000).toFixed(1)} kft · ${+(r.ground_offset_m / 1000).toFixed(1)} km` : fmtDist(r.range_m);
/* operating rows do not say whether they came from the slant envelope; the spec does (slant_ranges_m), so flag the
   rows once when a design is loaded. Older design.json files have no envelope lists and are unchanged. */
export const markEnvelope = (d) => { if (d && d.spec && d.spec.slant_ranges_m) for (const r of d.operating || []) r.envelope = true; return d; };
/* one power format everywhere it is read (W / kW / MW / GW, 3 significant figures); raw values only for copy / CSV */
export function powerParts(v) {
  if (v === null || v === undefined || v === "" || !isFinite(v)) return ["—", ""];
  const a = Math.abs(v);
  const [div, u] = a >= 1e9 ? [1e9, "GW"] : a >= 1e6 ? [1e6, "MW"] : a >= 1e3 ? [1e3, "kW"] : [1, "W"];
  const x = v / div, ax = Math.abs(x);
  return [ax >= 100 ? x.toFixed(0) : ax >= 10 ? x.toFixed(1) : ax >= 1 ? x.toFixed(2) : String(+x.toPrecision(3)), u];
}
export function fmtPower(v) { const [n, u] = powerParts(v); return u ? n + " " + u : n; }
export const fmtFt = (m) => `${Math.round(m / M_PER_FT).toLocaleString("en-GB")} ft`;
export const fmtLen = (m) => !isFinite(m) ? "—" : Math.abs(m) >= KM_SWITCH_M ? `${+(m / 1e3).toPrecision(3)} km` : `${+(+m).toPrecision(3)} m`;
/* typographic minus for a leading "-" (the same rule as the chart axes) */
export const minus = (t) => Charts.minus(t);
export const fmtAlt = (m) => `${fmtLen(m)} (${fmtFt(m)})`;
/* backend sentences -> readable text: arrows, ×, powers, Greek symbols, typographic minus, big lengths and powers */
export function prettyText(t) {
  if (t === null || t === undefined) return t;
  return String(t)
    .replace(/2D\^2\/lambda\s*=\s*([\d.]+)\s*m\b/g, (m0, v) => "2D²/λ = " + fmtLen(+v))
    .replace(/\b(\d+(?:\.\d+)?)e\+?(\d+)\s*W\b/g, (m0, a, e) => fmtPower(+a * Math.pow(10, +e)))
    .replace(/->/g, "→").replace(/<=/g, "≤").replace(/>=/g, "≥").replace(/\+-/g, "±")
    .replace(/(\d|\))\s+x\s+(?=[\d(])/g, "$1 × ")
    .replace(/\^2\b/g, "²").replace(/\^3\b/g, "³")
    .replace(/\blambda\b/g, "λ").replace(/\|?\brho_([hv])\b\|?/g, "|ρ$1|").replace(/\brho\b/g, "ρ")
    .replace(/\beps_r\b/g, "εr").replace(/\bsigma\b/g, "σ").replace(/\btheta0\b/g, "θ₀").replace(/\bpsi\b/g, "ψ").replace(/\bpi\b/g, "π")
    .replace(/(^|[\s(=,:\[])-(?=\d)/g, "$1\u2212")
    .replace(/(\d)\s+deg\b/g, "$1°");
}
/* copy buttons give plain ASCII (pastes cleanly into HFSS, spreadsheets, terminals) */
const ASCII_MAP = { "Δ": "d", "·": "-", "×": "x", "−": "-", "–": "-", "—": "-", "→": "->", "←": "<-", "≤": "<=", "≥": ">=", "±": "+-", "°": " deg", "²": "^2", "³": "^3",
  "λ": "lambda", "θ": "theta", "₀": "0", "ψ": "psi", "φ": "phi", "ρ": "rho", "ε": "eps", "σ": "sigma", "η": "eta", "τ": "tau", "Γ": "Gamma", "β": "beta", "α": "alpha",
  "′": "'", "μ": "u", "Ω": "ohm", "≈": "~", "…": "...", "\u00a0": " ", "\u200b": "" };
export const asciiText = (t) => String(t).replace(/[^\x00-\x7f]/g, (c) => ASCII_MAP[c] ?? "");
/* RFC-4180-ish CSV: quoted fields may contain commas, quotes ("") and newlines */
export function parseCsv(text) {
  const rows = []; let row = [], f = "", q = false;
  for (let i = 0; i < text.length; i++) {
    const c = text[i];
    if (q) { if (c === '"') { if (text[i + 1] === '"') { f += '"'; i++; } else q = false; } else f += c; continue; }
    if (c === '"') q = true;
    else if (c === ",") { row.push(f); f = ""; }
    else if (c === "\n" || c === "\r") { if (c === "\r" && text[i + 1] === "\n") i++; row.push(f); rows.push(row); row = []; f = ""; }
    else f += c;
  }
  if (f !== "" || row.length) { row.push(f); rows.push(row); }
  return rows.filter(r => r.length > 1 || r[0] !== "");
}
/* prettyText plus superscripts for what is left of "^x" (e.g. cos^q) */
export const prettyNodes = (t) => String(prettyText(t) ?? "").split(/\^([A-Za-z0-9.+\u2212-]+)/).map((x, i) => i % 2 ? h("sup", null, x) : x);
/* axis ticks: same units, no trailing zeros (1 kW, 2.5 kW, 500 W) */
export const fmtPowerTick = (v) => { if (!isFinite(v)) return ""; if (v === 0) return "0"; const a = Math.abs(v);
  const [div, u] = a >= 1e9 ? [1e9, "GW"] : a >= 1e6 ? [1e6, "MW"] : a >= 1e3 ? [1e3, "kW"] : [1, "W"]; return `${+(v / div).toPrecision(3)} ${u}`; };
/* "50k", "1.5M", "2 GW", "1e9", "750 W" -> watts (NaN if not understood; lower-case m is refused: milli or mega?) */
export function parsePower(s) {
  const m = String(s).trim().replace(/,/g, "").match(/^([0-9]*\.?[0-9]+(?:[eE][+-]?[0-9]+)?)\s*([kKMG]?)\s*[wW]?$/);
  if (!m) return NaN;
  return +m[1] * ({ "": 1, k: 1e3, K: 1e3, M: 1e6, G: 1e9 })[m[2]];
}
export const powerInputText = (w) => !(w > 0) ? "" : w >= 1e9 && w % 1e8 === 0 ? `${w / 1e9}G` : w >= 1e6 && w % 1e5 === 0 ? `${w / 1e6}M` : w >= 1e4 && w % 100 === 0 ? `${w / 1e3}k` : String(w);
export const powerLabel = (objective, rating, needed) => objective === "min_power" && needed != null ? `needs ${fmtPower(needed)}` : fmtPower(rating);
export const fmtW = (v) => (v === null || v === undefined || !isFinite(v)) ? "—" : v >= 1000 ? v.toFixed(0) : v.toFixed(1);
const esc = (t) => String(t).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
export const symHtml = (t) => esc(t).replace(/_([A-Za-z0-9→\-]+)/g, "<sub>$1</sub>");
/* study folder name: mirrors server.py _study_folder (the frozen catalogue names the form refuses come from /api/meta) */
export const studyFolder = (s) => {
  let f = String(s || "").trim().replace(/\s+/g, "_").replace(/[^A-Za-z0-9._-]/g, "").replace(/^[._-]+/, "").slice(0, 80).replace(/\.+$/, "");
  if (/^(CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])$/i.test(f.split(".")[0])) f = "study_" + f;
  return f === "gui_runs" ? "" : f;
};
