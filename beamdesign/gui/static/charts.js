/* Small SVG chart kit: line charts with a snapping crosshair + tooltip, horizontal bars.
   Text always goes in via textContent; colours are CSS variables. */
(function () {
  const NS = "http://www.w3.org/2000/svg";
  const el = (tag, attrs = {}, parent) => {
    const n = document.createElementNS(NS, tag);
    for (const [k, v] of Object.entries(attrs)) if (v !== undefined && v !== null) n.setAttribute(k, v);
    if (parent) parent.appendChild(n);
    return n;
  };
  let exportHandler = null;
  function setExportHandler(handler) { exportHandler = handler; }
  function addExportButton(container, plot) {
    const owner = container.closest("[data-design-id]");
    if (!owner || !owner.dataset.designId || !exportHandler) return;
    const row = document.createElement("div"); row.className = "chart-export-row";
    const button = document.createElement("button");
    button.type = "button"; button.className = "btn ghost sm chart-export"; button.textContent = "PNG ↓";
    button.title = "Save this plot as a 300 dpi PNG in the design folder";
    button.addEventListener("click", () => exportHandler(owner.dataset.designId, plot, button));
    row.appendChild(button); container.prepend(row);
  }
  function axisLabel(axis) {
    const label = axis?.label || "", unit = axis?.unit || "";
    return unit && !label.toLowerCase().includes(unit.toLowerCase()) ? `${label} [${unit}]` : bracketUnit(label);
  }
  /* "Altitude (kft)" -> "Altitude [kft]": units in brackets, as on the exported (mplhep) plots */
  const bracketUnit = (s) => String(s || "").replace(/\s\(([^()]{1,10})\)$/, (m0, u) => /\s/.test(u.trim()) && !/^(dB|W|kW|MW)\b/.test(u) ? m0 : ` [${u}]`);
  /* the plot frame with inward major and minor ticks on all four sides (mplhep / CMS style of the PNG export) */
  function frame(g, m, W, Hh, xs, ys, xMinor, yMinor) {
    const L = m.l, R = W - m.r, T0 = m.t, B = Hh - m.b, d = [];
    const tk = (x1, y1, x2, y2) => d.push(`M${x1.toFixed(1)} ${y1.toFixed(1)}L${x2.toFixed(1)} ${y2.toFixed(1)}`);
    for (const x of xs) { tk(x, B, x, B - 6); tk(x, T0, x, T0 + 6); }
    for (const x of xMinor) { tk(x, B, x, B - 3); tk(x, T0, x, T0 + 3); }
    for (const y of ys) { tk(L, y, L + 6, y); tk(R, y, R - 6, y); }
    for (const y of yMinor) { tk(L, y, L + 3, y); tk(R, y, R - 3, y); }
    el("path", { d: d.join(""), class: "tick" }, g);
    el("rect", { x: L, y: T0, width: R - L, height: B - T0, class: "frame" }, g);
  }
  const minorOf = (t, lo, hi, n = 5) => { const st = t.step || (t.length > 1 ? t[1] - t[0] : 0), out = [];
    if (!(st > 0)) return out; for (let v = t[0] - st; v <= hi + 1e-9; v += st / n) if (v >= lo - 1e-9 && Math.abs((v - t[0]) / st - Math.round((v - t[0]) / st)) > 1e-6) out.push(v); return out; };
  const minus = (t) => String(t).replace(/^-(?=\d)/, "−");     // typographic minus on axis ticks
  const txt = (parent, x, y, s, attrs = {}) => { const t = el("text", { x, y, ...attrs }, parent); t.textContent = s; return t; };

  let tip;
  function tooltip() {
    if (!tip) { tip = document.createElement("div"); tip.className = "tooltip"; tip.setAttribute("role", "status"); tip.setAttribute("aria-live", "polite"); document.body.appendChild(tip); }
    return tip;
  }
  function showTip(evt, header, rows) {
    const t = tooltip();
    t.replaceChildren();
    const h = document.createElement("div"); h.className = "tt-h"; h.textContent = header; t.appendChild(h);
    for (const r of rows) {
      const row = document.createElement("div"); row.className = "tt-r";
      const s = document.createElement("span");
      if (r.color) { const i = document.createElement("i"); i.style.background = r.color; s.appendChild(i); }
      s.appendChild(document.createTextNode(r.name));
      const b = document.createElement("b"); b.textContent = r.value;
      row.append(s, b); t.appendChild(row);
    }
    t.style.display = "block";
    const pad = 14, w = t.offsetWidth, hgt = t.offsetHeight;
    let x = evt.clientX + pad, y = evt.clientY + pad;
    if (x + w > window.innerWidth - 8) x = evt.clientX - w - pad;
    if (y + hgt > window.innerHeight - 8) y = evt.clientY - hgt - pad;
    t.style.left = x + "px"; t.style.top = y + "px";
  }
  function hideTip() { if (tip) tip.style.display = "none"; }

  /* smallest of mults x 10^k that is >= x (a "nice" step); mults ascend from 1 to 10 */
  function niceCeil(x, mults = [1, 2, 5, 10]) {
    const p = Math.pow(10, Math.floor(Math.log10(x)));
    return mults.map(m => m * p).find(v => v >= x) || 10 * p;
  }
  /* ticks covering [lo, hi] completely (first <= lo, last >= hi) */
  function niceTicks(lo, hi, n = 5) {
    if (!isFinite(lo) || !isFinite(hi)) return [0, 1];
    if (hi === lo) { hi = lo + 1; }
    const span = hi - lo, step0 = span / n, mag = Math.pow(10, Math.floor(Math.log10(step0)));
    const step = [1, 2, 2.5, 5, 10].map(m => m * mag).find(s => span / s <= n) || 10 * mag;
    const out = [];
    const start = Math.floor(lo / step + 1e-9) * step;
    for (let v = start; v < hi + step * 0.999; v += step) out.push(+v.toFixed(10));
    if (out[out.length - 1] < hi - 1e-9 * step) out.push(+(out[out.length - 1] + step).toFixed(10));
    out.step = step;
    return out;
  }
  /* decimals needed to print every multiple of `step` exactly (2.5 -> 1, 0.25 -> 2, 10 -> 0) */
  const stepFmt = (step) => {
    const str = String(+(+step).toPrecision(6));
    const dec = str.includes("e") ? Math.max(0, 1 - Math.floor(Math.log10(step))) : ((str.split(".")[1]) || "").length;
    return (v) => v.toFixed(Math.min(8, dec));
  };
  const fmtNum = (v) => v === 0 ? "0" : Math.abs(v) >= 100 ? v.toFixed(0) : Math.abs(v) >= 10 ? (+v.toFixed(1)).toString()
    : Math.abs(v) >= 0.01 ? (+v.toFixed(2)).toString() : (+v.toPrecision(2)).toString();      // small values keep their digits (log axes: 0.001)

  /* line chart
     opts: {series:[{name,color,pts:[[x,y]],dash,area,marker}], x:{label,fmt,min,max,ticks},
            y:{label,fmt,min,max,unit,log}, band:{lo,hi,label}, vlines:[{x,label}], height, tipX:fn, aria}
     y.log: logarithmic y axis (decade ticks; values <= 0 are skipped; y.fmt formats the raw tick value) */
  function line(container, o) {
    container.replaceChildren();
    container.classList.add("chart");
    const W = Math.max(320, container.clientWidth || 600), Hh = o.height || 240;
    const m = { l: 52, r: 16, t: 14, b: 40 };
    const svg = el("svg", { viewBox: `0 0 ${W} ${Hh}`, role: "img", "aria-label": o.aria || o.y?.label || "chart" }, container);
    const logY = !!o.y.log;
    const T = logY ? (v => v > 0 ? Math.log10(v) : NaN) : (v => v);      // raw value -> axis coordinate
    const all = o.series.flatMap(s => s.pts).filter(p => p && isFinite(T(p[1])));
    const xs = all.map(p => p[0]);
    let x0 = o.x.min ?? Math.min(...xs), x1 = o.x.max ?? Math.max(...xs);
    if (!isFinite(x0) || !isFinite(x1)) { x0 = 0; x1 = 1; }
    if (x0 === x1) { x0 -= 1; x1 += 1; }
    let ys = all.map(p => T(p[1]));
    if (o.band) ys = ys.concat([T(o.band.lo), T(o.band.hi)].filter(isFinite));
    let y0, y1, yt, yFmt, clipped = false;
    if (logY) {
      y0 = o.y.min != null ? T(o.y.min) : Math.floor(Math.min(...ys) + 1e-9);
      y1 = o.y.max != null ? T(o.y.max) : Math.ceil(Math.max(...ys) - 1e-9);
      if (!isFinite(y0)) y0 = 0;
      if (!isFinite(y1) || y1 <= y0) y1 = y0 + 1;
      yt = [];
      for (let e = Math.floor(y0); e <= Math.ceil(y1); e++) {
        for (const mlt of (y1 - y0 <= 2.5 ? [1, 2, 5] : [1])) { const t = e + Math.log10(mlt); if (t >= y0 - 1e-9 && t <= y1 + 1e-9) yt.push(t); }
      }
      yFmt = (t) => (o.y.fmt || fmtNum)(+Math.pow(10, t).toPrecision(6));
    } else {
      y0 = o.y.min ?? Math.min(0, ...ys); y1 = o.y.max ?? Math.max(...ys) * 1.05;
      if (o.y.cap && y1 > o.y.cap) { y1 = o.y.cap; clipped = true; }
      if (!isFinite(y0)) y0 = 0;
      if (!isFinite(y1) || y1 === y0) y1 = y0 + 1;
      yt = niceTicks(y0, y1, 5); y0 = Math.min(y0, yt[0]); y1 = o.y.max ?? Math.max(y1, yt[yt.length - 1]);
      yFmt = o.y.fmt || stepFmt(yt.step || 1);
    }
    // widen the left margin for long tick labels ("250 kW") so they clear the rotated axis title
    const yLab = Math.max(0, ...yt.filter(t => t <= y1 + 1e-9).map(t => String(yFmt(t)).length));
    m.l = Math.max(m.l, Math.round(26 + 6.4 * yLab));
    const X = v => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r);
    const Y = v => Hh - m.b - (v - y0) / (y1 - y0) * (Hh - m.t - m.b);
    const g = el("g", {}, svg);
    for (const t of yt) {
      if (t > y1 + 1e-9) continue;
      el("line", { x1: m.l, x2: W - m.r, y1: Y(t), y2: Y(t), class: "gridline" }, g);
      txt(g, m.l - 8, Y(t) + 3.5, minus(yFmt(t)), { "text-anchor": "end" });
    }
    const xt = o.x.ticks || niceTicks(x0, x1, Math.min(8, Math.max(3, Math.floor((W - 80) / 70))));
    const xFmt = o.x.fmt || stepFmt(xt.step || 1);
    for (const t of xt) {
      if (t < x0 - 1e-9 || t > x1 + 1e-9) continue;
      el("line", { x1: X(t), x2: X(t), y1: m.t, y2: Hh - m.b, class: "gridline" }, g);
      txt(g, X(t), Hh - m.b + 16, minus(xFmt(t)), { "text-anchor": "middle" });
    }
    {
      const xIn = xt.filter(t => t >= x0 - 1e-9 && t <= x1 + 1e-9), yIn = yt.filter(t => t >= y0 - 1e-9 && t <= y1 + 1e-9);
      const yMin = logY ? yIn.flatMap(e => [2, 3, 4, 5, 6, 7, 8, 9].map(k => Math.floor(e) + Math.log10(k))).filter(t => t > y0 && t < y1 && !yIn.some(u => Math.abs(u - t) < 1e-6))
                        : minorOf(yt, y0, y1);
      frame(g, m, W, Hh, xIn.map(X), yIn.map(Y), o.x.ticks ? [] : minorOf(xt, x0, x1).map(X), [...new Set(yMin)].map(Y));
    }
    if (o.band) {
      const top = Y(Math.min(T(o.band.hi), y1)), bot = Y(Math.max(T(o.band.lo), y0));
      el("rect", { x: m.l, y: top, width: W - m.l - m.r, height: Math.max(0, bot - top), class: "band" }, g);
      el("line", { x1: m.l, x2: W - m.r, y1: top, y2: top, class: "band-edge" }, g);
      el("line", { x1: m.l, x2: W - m.r, y1: bot, y2: bot, class: "band-edge" }, g);
      if (o.band.label) txt(g, W - m.r - 4, top + 12, o.band.label, { "text-anchor": "end", class: "title" });
    }
    for (const v of o.vlines || []) {
      el("line", { x1: X(v.x), x2: X(v.x), y1: m.t, y2: Hh - m.b, class: "band-edge", style: "stroke: var(--axis)" }, g);
      if (v.label) txt(g, X(v.x) + 4, m.t + 10, v.label, { class: "title" });
    }
    txt(g, W - m.r, Hh - 6, bracketUnit(o.x.label), { "text-anchor": "end", class: "title" });
    const yl = txt(g, 12, m.t, bracketUnit(o.y.label), { "text-anchor": "end", class: "title" });
    yl.setAttribute("transform", `rotate(-90 12 ${m.t})`);
    const Yc = (v) => Y(Math.min(T(v), y1));
    for (const s of o.series) {
      const pts = s.pts.filter(p => p && isFinite(T(p[1]))).slice().sort((a, b) => a[0] - b[0]);   // x order (slant cases are not)
      if (!pts.length) continue;
      const d = pts.map((p, i) => (i ? "L" : "M") + X(p[0]).toFixed(1) + " " + Yc(p[1]).toFixed(1)).join(" ");
      if (s.area) {
        el("path", { d: d + ` L${X(pts[pts.length - 1][0])} ${Y(y0)} L${X(pts[0][0])} ${Y(y0)} Z`, fill: s.color, opacity: 0.12 }, g);
      }
      el("path", { d, fill: "none", stroke: s.color, "stroke-width": s.width || 1.6, "stroke-dasharray": s.dash || null,
                   "stroke-linejoin": "miter" }, g);
      if (s.marker !== false && pts.length <= 40) {
        for (const p of pts) {
          if (T(p[1]) > y1) el("path", { d: `M${X(p[0]) - 5} ${Y(y1) + 7} L${X(p[0]) + 5} ${Y(y1) + 7} L${X(p[0])} ${Y(y1) - 1} Z`, fill: s.color, stroke: "var(--surface-1)", "stroke-width": 1 }, g);
          else el("rect", { x: X(p[0]) - 2.8, y: Y(T(p[1])) - 2.8, width: 5.6, height: 5.6, fill: s.color }, g);
        }
      }
    }

    const rings = el("g", { visibility: "hidden" }, svg);
    // hover layer
    const xh = el("line", { y1: m.t, y2: Hh - m.b, class: "xhair", visibility: "hidden" }, svg);
    const hit = el("rect", { x: m.l, y: m.t, width: W - m.l - m.r, height: Hh - m.t - m.b, fill: "transparent", tabindex: 0, role: "button",
      "aria-label": (o.aria || o.y.label || "chart") + ": focus and use the left / right arrow keys to read the values" + (o.onClick ? "; click a point to select it" : "") }, svg);
    const xsU = [...new Set(o.series.flatMap(s => s.pts.filter(Boolean).map(p => p[0])))].sort((a, b) => a - b);
    const at = (xv) => {
      const xn = xsU.reduce((b, v) => Math.abs(v - xv) < Math.abs(b - xv) ? v : b, xsU[0]);
      return xn;
    };
    const show = (evt, xn) => {
      xh.setAttribute("x1", X(xn)); xh.setAttribute("x2", X(xn)); xh.setAttribute("visibility", "visible");
      rings.replaceChildren(); rings.setAttribute("visibility", "visible");
      for (const s of o.series) { const p = s.pts.find(q => q && q[0] === xn); if (p && isFinite(T(p[1]))) el("circle", { cx: X(xn), cy: Yc(p[1]), r: 5.5, fill: "none", stroke: s.color, "stroke-width": 2 }, rings); }
      const rows = o.series.filter(s => !s.noTip).map(s => {
        const p = s.pts.find(q => q && q[0] === xn);
        return p && isFinite(p[1]) ? { name: s.name, color: s.color, value: (s.fmt || o.y.tipFmt || fmtNum)(p[1]) + (o.y.unit ? " " + o.y.unit : "") } : null;
      }).filter(Boolean);
      showTip(evt, o.tipX ? o.tipX(xn) : o.x.unit ? `${fmtNum(xn)} ${o.x.unit}` : `${o.x.label || "x"}: ${fmtNum(xn)}`, rows);
    };
    hit.addEventListener("pointermove", (evt) => {
      const r = svg.getBoundingClientRect();
      const xv = x0 + ((evt.clientX - r.left) * W / r.width - m.l) / (W - m.l - m.r) * (x1 - x0);
      show(evt, at(xv));
    });
    hit.addEventListener("pointerleave", () => { xh.setAttribute("visibility", "hidden"); rings.setAttribute("visibility", "hidden"); hideTip(); });
    let ki = 0;
    hit.addEventListener("keydown", (evt) => {
      if (evt.key !== "ArrowRight" && evt.key !== "ArrowLeft") return;
      ki = Math.max(0, Math.min(xsU.length - 1, ki + (evt.key === "ArrowRight" ? 1 : -1)));
      const r = svg.getBoundingClientRect();
      show({ clientX: r.left + X(xsU[ki]) * r.width / W, clientY: r.top + 30 }, xsU[ki]);
      evt.preventDefault();
    });
    hit.addEventListener("blur", () => { xh.setAttribute("visibility", "hidden"); rings.setAttribute("visibility", "hidden"); hideTip(); });
    if (o.onClick) hit.addEventListener("click", (evt) => {
      const r = svg.getBoundingClientRect();
      o.onClick(at(x0 + ((evt.clientX - r.left) * W / r.width - m.l) / (W - m.l - m.r) * (x1 - x0)));
    });
    if (clipped) {
      const note = document.createElement("div"); note.className = "hint";
      note.textContent = "▲ values above " + yFmt(y1) + (o.y.unit ? " " + o.y.unit : "") + " are off-scale — hover for the value";
      container.appendChild(note);
    }
    if (o.series.length > 1 || o.legend) {
      const lg = document.createElement("div"); lg.className = "legend";
      for (const s of o.series) {
        if (s.noLegend) continue;
        const sp = document.createElement("span");
        const k = el("svg", { width: 22, height: 8, viewBox: "0 0 22 8", "aria-hidden": "true" });
        el("line", { x1: 1, x2: 21, y1: 4, y2: 4, stroke: s.color, "stroke-width": 2.2, "stroke-dasharray": s.dash || null, "stroke-linecap": "round" }, k);
        sp.append(k, document.createTextNode(s.name)); lg.appendChild(sp);
      }
      if (o.band && o.band.legend) {
        const sp = document.createElement("span"); const i = document.createElement("i"); i.className = "sq"; i.style.background = "color-mix(in srgb, var(--good) 25%, transparent)";
        sp.append(i, document.createTextNode(o.band.legend)); lg.appendChild(sp);
      }
      container.appendChild(lg);
    }
    addExportButton(container, { kind: "line", title: o.aria || o.y?.label || "Chart",
      xlabel: axisLabel(o.x || {}), ylabel: axisLabel(o.y || {}),
      x: { min: o.x?.min, max: o.x?.max }, y: { min: o.y?.min, max: o.y?.max, cap: o.y?.cap, log: !!o.y?.log },
      series: o.series.map(s => ({ name: s.name, pts: s.pts.filter(p => p && isFinite(p[0]) && isFinite(p[1])), dash: !!s.dash, area: !!s.area, marker: s.marker !== false })),
      band: o.band && { lo: o.band.lo, hi: o.band.hi },
      vlines: (o.vlines || []).map(v => typeof v === "number" ? v : v.x).filter(Number.isFinite) });
    return svg;
  }

  /* horizontal bars: items [{label, value, color, sub, best, marker, markerLabel, outline, suffix}]
     The label column is sized to the longest label (up to half the width); longer labels end in "…" with the full
     text in a <title>. marker: a tick at that value (e.g. the τ floor); outline: hollow bar (e.g. misses the target). */
  function hbars(container, o) {
    container.replaceChildren();
    container.classList.add("chart");
    const W = Math.max(300, container.clientWidth || 600);
    const rowH = 26, FS = 12;
    const meas = el("svg", { width: 1, height: 1, style: "position:absolute; visibility:hidden" }, container);
    const mt = el("text", { style: `font-size: ${FS}px; font-family: var(--sans)` }, meas);
    const width = (t) => { mt.textContent = t; const w = mt.getComputedTextLength ? mt.getComputedTextLength() : 0; return w > 0 ? w : t.length * 6.6; };
    const lw = Math.max(40, ...o.items.map(it => width(it.label)));
    const vfmt = (v) => isFinite(v) ? (o.fmt || fmtNum)(v) + (o.unit ? " " + o.unit : "") : "—";
    const rw = Math.max(60, ...o.items.map(it => width(vfmt(it.value) + (it.suffix || "")))) + 12;
    const m = { l: Math.min(W * 0.5, lw + 18), r: Math.min(W * 0.3, rw), t: 4, b: 4 };
    const fit = (t) => {                           // truncate to the label column
      const room = m.l - 14;
      if (width(t) <= room) return t;
      let lo = 1, hi = t.length;
      while (lo < hi) { const mid = (lo + hi + 1) >> 1; if (width(t.slice(0, mid) + "…") <= room) lo = mid; else hi = mid - 1; }
      return t.slice(0, lo) + "…";
    };
    const labels = o.items.map(it => fit(it.label));
    meas.remove();
    const Hh = m.t + m.b + rowH * o.items.length;
    const svg = el("svg", { viewBox: `0 0 ${W} ${Hh}`, role: "img", "aria-label": o.aria || "bar chart" }, container);
    const max = Math.max(...o.items.flatMap(i => [i.value, i.marker]).filter(isFinite), 1e-9);
    const X = v => m.l + v / max * (W - m.l - m.r);
    o.items.forEach((it, k) => {
      const y = m.t + k * rowH;
      if (it.divider) el("line", { x1: 0, x2: W, y1: y + 1, y2: y + 1, class: "gridline" }, svg);
      const lt = txt(svg, m.l - 10, y + rowH / 2 + 4, labels[k], { "text-anchor": "end", style: `fill: var(--text-secondary); font-size: ${FS}px` });
      if (labels[k] !== it.label) { const ti = el("title", {}, lt); ti.textContent = it.label; }
      const w = isFinite(it.value) ? Math.max(0, X(it.value) - m.l) : 0;
      const col = it.color || "var(--series-1)";
      const bar = el("rect", { x: m.l, y: y + 5, width: Math.max(w, it.value > 0 ? 2 : 0), height: rowH - 10, rx: 4, tabindex: 0,
        fill: it.outline ? "transparent" : col, stroke: it.outline ? col : null, "stroke-width": it.outline ? 1.6 : null, "stroke-dasharray": it.outline ? "4 3" : null,
        role: "img", "aria-label": `${it.label}: ${vfmt(it.value)}${it.suffix || ""}${it.sub ? " (" + it.sub + ")" : ""}` }, svg);
      if (isFinite(it.marker)) {
        const mx = X(it.marker);
        const mk = el("line", { x1: mx, x2: mx, y1: y + 2, y2: y + rowH - 2, stroke: "var(--text-primary)", "stroke-width": 2, "stroke-linecap": "round" }, svg);
        const ti = el("title", {}, mk); ti.textContent = (it.markerLabel || "marker") + ": " + vfmt(it.marker);
      }
      const vx = m.l + Math.max(w, isFinite(it.marker) ? X(it.marker) - m.l : 0) + 6;
      const vt = txt(svg, vx, y + rowH / 2 + 4, vfmt(it.value), { style: `fill: var(--text-primary); font-size: ${FS}px` + (it.best ? "; font-weight: 700" : "") });
      if (it.suffix) { const ts = el("tspan", { style: "fill: var(--warn-ink)" }, vt); ts.textContent = it.suffix; }
      const hitr = el("rect", { x: 0, y, width: W, height: rowH, fill: "transparent" }, svg);
      const rowsT = [{ name: it.sub || "", value: vfmt(it.value) + (it.suffix || "") }].concat(isFinite(it.marker) ? [{ name: it.markerLabel || "marker", value: vfmt(it.marker) }] : []);
      const sh = (evt) => { bar.setAttribute("opacity", 0.8); showTip(evt, it.label, rowsT); };
      hitr.addEventListener("pointermove", sh);
      hitr.addEventListener("pointerleave", () => { bar.setAttribute("opacity", 1); hideTip(); });
    });
    addExportButton(container, { kind: "bars", title: o.aria || "Bar chart", xlabel: o.xlabel || "", ylabel: "",
      items: o.items.map(it => ({ label: it.label, value: isFinite(it.value) ? it.value : null, marker: isFinite(it.marker) ? it.marker : null, outline: !!it.outline })) });
    return svg;
  }

  window.Charts = { line, hbars, showTip, hideTip, niceTicks, niceCeil, minus, stepFmt, fmtNum, svgEl: el, svgText: txt,
    addExportButton, setExportHandler };
})();
