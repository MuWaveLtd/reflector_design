/* util/dom.js */
// ------------------------------------------------------------------ utilities
export const $ = (s, r = document) => r.querySelector(s);
export const $$ = (s, r = document) => [...r.querySelectorAll(s)];
export function h(tag, attrs, ...kids) {
  const n = document.createElement(tag);
  if (attrs) for (const [k, v] of Object.entries(attrs)) {
    if (v === undefined || v === null || v === false) continue;
    if (k === "class") n.className = v;
    else if (k === "html") n.innerHTML = v;            // only for trusted, static strings
    else if (k.startsWith("on")) n.addEventListener(k.slice(2), v);
    else if (k === "style" && typeof v === "object") Object.assign(n.style, v);
    else n.setAttribute(k, v === true ? "" : v);
  }
  for (const c of kids.flat(Infinity)) {
    if (c === null || c === undefined || c === false) continue;
    n.appendChild(c instanceof Node ? c : document.createTextNode(String(c)));
  }
  return n;
}
/* Wait for an API request that fills a panel: its data, or null after showing the error in the panel (below `head`
   when given). Nothing is touched when the panel has already left the page. */
export async function loadPanel(box, request, head) {
  try { return await request; }
  catch (e) { if (box.isConnected) box.replaceChildren(...(head ? [head] : []), h("p", { class: "err-text" }, e.message)); return null; }
}
/* true when the user asked the system for less motion: animations then jump to their end state */
export const reducedMotion = () => matchMedia("(prefers-reduced-motion: reduce)").matches;
export const svgIcon = (d, size = 16) => {
  const s = Charts.svgEl("svg", { viewBox: "0 0 24 24", fill: "none", stroke: "currentColor", "stroke-width": 2, "stroke-linecap": "round", "stroke-linejoin": "round" });
  s.style.width = s.style.height = size + "px"; s.innerHTML = d; return s; };
export const IC = {
  copy: '<rect x="9" y="9" width="11" height="11" rx="2"/><path d="M5 15V5a2 2 0 0 1 2-2h8"/>',
  dl: '<path d="M12 4v11M7 10l5 5 5-5M5 20h14"/>',
  redo: '<path d="M20 12a8 8 0 1 1-2.3-5.7M20 4v5h-5"/>',
  trash: '<path d="M4 7h16M9 7V4h6v3M6 7l1 13h10l1-13"/>',
  edit: '<path d="M4 20h4L19 9l-4-4L4 16v4zM14 6l4 4"/>',
  warn: '<path d="M12 3l10 18H2zM12 10v5M12 18v.01"/>',
  info: '<circle cx="12" cy="12" r="9"/><path d="M12 11v6M12 7.5v.01"/>',
  x: '<path d="M6 6l12 12M18 6L6 18"/>',
  eye: '<path d="M2 12s4-7 10-7 10 7 10 7-4 7-10 7S2 12 2 12z"/><circle cx="12" cy="12" r="3"/>',
  check: '<path d="M5 12l5 5 9-10"/>',
};
let toastT;
export function toast(msg, ms = 2600) {
  const t = $("#toast"); t.textContent = msg; t.classList.add("show");
  clearTimeout(toastT); toastT = setTimeout(() => t.classList.remove("show"), ms);
}
export async function copyText(s, what = "Text") {
  try { await navigator.clipboard.writeText(s); toast(what + " copied"); }
  catch (e) {
    const ta = h("textarea", { style: { position: "fixed", opacity: 0 } }, s); document.body.appendChild(ta); ta.select();
    try { document.execCommand("copy"); toast(what + " copied"); } catch (e2) { toast("Copy failed — select the text manually"); }
    ta.remove();
  }
}
export const copyBtn = (getText, label = "Copy", what) => h("button", { class: "btn sm", type: "button", title: label, onclick: () => copyText(typeof getText === "function" ? getText() : getText, what) }, svgIcon(IC.copy, 14), label);
// ------------------------------------------------------------------ modal
export const modalStack = [];
/* the page behind an open dialog is inert: no focus, clicks or screen-reader access (the dialog traps focus natively) */
function syncInert() { const app = document.querySelector(".app"); if (app) app.inert = modalStack.length > 0; }
export function modal({ title, sub, body, foot, narrow, onClose, isDirty, focus }) {
  const ov = h("div", { class: "overlay", role: "dialog", "aria-modal": "true", "aria-label": title });
  const m = h("div", { class: "modal" + (narrow ? " narrow" : "") },
    h("div", { class: "modal-head" }, h("div", null, h("h3", null, title), sub ? h("div", { class: "sub" }, sub) : null),
      h("button", { class: "btn ghost icon-btn x", "aria-label": "Close", onclick: () => closeModal() }, svgIcon(IC.x))),
    h("div", { class: "modal-body" }, body),
    foot ? h("div", { class: "modal-foot" }, foot) : null);
  ov.appendChild(m);
  ov.addEventListener("mousedown", (e) => { if (e.target === ov) closeModal(); });
  document.body.appendChild(ov);
  const prev = document.activeElement;
  modalStack.push({ ov, prev, onClose, isDirty });
  syncInert();
  requestAnimationFrame(() => { const f = focus || m.querySelector("input, select, textarea, .btn.primary") || m; if (f.focus) f.focus(); });
  return m;
}
export function closeModal(force) {
  const top = modalStack[modalStack.length - 1];
  if (!top) return;
  if (force !== true && top.isDirty && top.isDirty()) {
    if (top.asking) return;
    top.asking = true;
    askConfirm({ title: "Discard this form?", text: "The values you entered will be lost.", ok: "Discard", cancel: "Keep editing", danger: true })
      .then((ok) => { top.asking = false; if (ok && modalStack[modalStack.length - 1] === top) closeModal(true); });
    return;
  }
  modalStack.pop();
  top.ov.remove(); Charts.hideTip();
  syncInert();
  if (top.onClose) top.onClose();
  if (top.prev && top.prev.focus) top.prev.focus();
}
/* in-app confirmation (replaces window.confirm); resolves true / false */
export function askConfirm({ title, text, ok = "OK", cancel = "Cancel", danger = false }) {
  return new Promise((resolve) => {
    let done = false;
    const fin = (v) => { if (done) return; done = true; resolve(v); };
    const cBtn = h("button", { class: "btn", onclick: () => { fin(false); closeModal(true); } }, cancel);
    modal({ title, narrow: true, body: h("p", { class: "m-0" }, text), onClose: () => fin(false), focus: danger ? cBtn : null,
      foot: [cBtn, h("button", { class: "btn primary" + (danger ? " danger-fill" : ""), onclick: () => { fin(true); closeModal(true); } }, ok)] });
  });
}
export const loadingBox = (msg) => h("div", { class: "empty", role: "status" }, h("span", { class: "spinner big", "aria-hidden": "true" }), h("p", null, msg));
