/* eqref.js */
import { go } from "./router.js";
import { closeModal, h, modal, modalStack } from "./util/dom.js";
import { symHtml } from "./util/format.js";

// ------------------------------------------------------------------ equation pop-ups
const CONF_CLASS = { "High": "good", "Medium": "warn", "Low": "crit", "Not textbook": "" };
export function confBadge(c) {
  return h("span", { class: "badge " + (CONF_CLASS[c] || ""), title: (window.EQ_CONF || {})[c] || "" },
    h("span", { class: "dot", style: { background: c === "High" ? "var(--good)" : c === "Medium" ? "var(--warning)" : c === "Low" ? "var(--critical)" : "var(--axis)" } }),
    "Confidence: " + c);
}
export function eqBlock(e, key) {
  return h("div", { class: "stack gap-10" },
    h("div", { class: "eq", html: e.eq }),
    e.vars && e.vars.length ? h("dl", { class: "eq-vars" }, e.vars.map(([s, d]) => [h("dt", { html: symHtml(s) }), h("dd", { html: symHtml(d) })])) : null,
    h("p", { class: "m-0" }, e.text),
    e.used ? h("p", { class: "hint m-0" }, h("b", null, "Used for: "), e.used) : null,
    h("div", { class: "flex" }, h("span", { class: "badge" }, "Source: " + e.ref), confBadge(e.conf)));
}
function openEq(key) {
  const e = window.EQ[key];
  if (!e) return;
  modal({ title: e.title, sub: e.group, narrow: false, body: eqBlock(e, key),
          foot: [h("button", { class: "btn", onclick: () => {
            closeModal(true);
            // close the dialogs underneath too (e.g. the New design form; it asks first if it has unsaved input)
            while (modalStack.length) { const n = modalStack.length; closeModal(); if (modalStack.length === n) return; }
            go("equations", key); } }, "Open in equation reference"),
                 h("button", { class: "btn primary", onclick: closeModal }, "Close")] });
}
export const info = (key, label) => h("button", { class: "info", type: "button", title: label || ("Equation: " + ((window.EQ[key] || {}).title || key)),
  "aria-label": "Show equation: " + ((window.EQ[key] || {}).title || key), onclick: (ev) => { ev.stopPropagation(); openEq(key); } }, "§");
