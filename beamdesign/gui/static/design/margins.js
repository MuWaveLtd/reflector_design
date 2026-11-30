/* design/margins.js */
import { api } from "../api.js";
import { info } from "../eqref.js";
import { parseList } from "../formspec.js";
import { PANEL_POLL_MS, addJob, jobSig } from "../jobs.js";
import { S } from "../state.js";
import { $, IC, h, loadPanel, svgIcon } from "../util/dom.js";
import { fmt, fmtPower, fmtPowerTick, minus } from "../util/format.js";
import { kpi } from "./overview.js";

// ---------- Margins tab: robust power, pointing and sub-position margins of every case (beamdesign/margins.py)
export async function tabMargins(c, d) {
  const box = h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Margins"), h("p", { class: "hint" }, "Loading…"));
  c.appendChild(box);
  const st = await loadPanel(box, api.get("/api/margins", { id: d.__id }));
  if (st) marginsView(box, d, st);
}
function marginsView(box, d, st) {
  const job = st.job, res = st.results, lim = st.limits;
  const running = !!job && (job.status === "running" || job.status === "queued");
  const prev = res || st.defaults;
  const refresh = async () => {
    if (!box.isConnected) return;
    try {
      const ns = await api.get("/api/margins", { id: d.__id });
      if (!box.isConnected) return;
      if (jobSig(ns) !== jobSig(st)) marginsView(box, d, ns); else if (running) setTimeout(refresh, PANEL_POLL_MS);       // nothing new: keep the panel as it is
    } catch (e) { /* keep the last view */ }
  };
  const inp = (id, v, attrs = {}) => h("input", Object.assign({ class: "input", id, value: v }, attrs));
  const form = h("div", { class: "row three" },
    h("label", { class: "field" }, h("span", { class: "lab" }, "Level error ±δ (dB)"), inp("m-delta", prev.delta_db, { type: "number", min: 0, max: lim.delta_db[1], step: 0.05 })),
    h("label", { class: "field" }, h("span", { class: "lab" }, "Pointing errors (mdeg)"), inp("m-mdeg", (prev.mdeg || []).join(" "), { placeholder: "e.g. 2.5 5; empty = skip" })),
    h("label", { class: "field" }, h("span", { class: "lab" }, "Sub position errors (mm)"), inp("m-sub", (prev.sub_mm || []).join(" "), { placeholder: "e.g. 1 3; empty = skip" })),
    h("label", { class: "field" }, h("span", { class: "lab" }, "Focus settings"), h("select", { class: "input", id: "m-settings" },
      h("option", { value: "saved", selected: prev.settings !== "robust" || null }, "saved (the operating table's)"),
      h("option", { value: "robust", selected: prev.settings === "robust" || null }, "robust (search each case first; slow)"))));
  const err = h("p", { class: "err-text", "aria-live": "polite" });
  const start = async () => {
    const list = (id) => $("#" + id).value.trim() === "" ? [] : parseList($("#" + id).value);
    const body = { id: d.__id, delta_db: +$("#m-delta").value, mdeg: list("m-mdeg"), sub_mm: list("m-sub"), n_dir: prev.n_dir || 8, settings: $("#m-settings").value };
    if (body.mdeg.some(x => !(x > 0)) || body.sub_mm.some(x => !(x > 0))) { err.textContent = "Errors must be positive numbers"; return; }
    try { const r = await api("/api/margins", body); addJob(Object.assign(r.job, { kind: "margins" })); refresh(); }
    catch (e) { err.textContent = e.message; }
  };
  const head = h("div", { class: "panel-title" }, "Margins", info("robust"),
    h("span", { class: "r" }, running ? h("span", { class: "hint" }, h("span", { class: "spinner", "aria-hidden": "true" }), " ", job.status === "queued" ? "queued" : "running…")
      : h("button", { class: "btn sm primary", type: "button", onclick: start }, svgIcon(IC.redo, 14), res ? "Run again" : "Run margins")));
  const lastLog = running && job.log && job.log.length ? job.log[job.log.length - 1].msg : "";
  const out = [head,
    h("p", { class: "desc" }, "How much each operating case can take before the coverage target is lost. For every case: the knife-edge least power, ",
      "the power that holds the target for any common level error within ±δ (source power, gain, atmosphere, range), and the power that still holds it when a pointing error ",
      "or a sub position error is added on top. A blank power (—) means no power holds the target. Runs in the background; a few seconds per case at saved settings, ",
      "minutes per case with the robust search on a 35 m design."),
    form, err,
    running && lastLog ? h("p", { class: "hint" }, lastLog) : null,
    job && job.status === "error" ? h("p", { class: "err-text" }, "Last margins run failed: " + (job.error || "")) : null];
  if (running) setTimeout(refresh, PANEL_POLL_MS);
  if (!res) { out.push(h("p", { class: "hint" }, running ? "Results appear here when the run finishes." : "Not run yet.")); box.replaceChildren(...out.filter(Boolean)); return; }
  const kw = (v) => v == null ? "—" : fmtPower(v * 1000);
  const cap = res.cap_source_kW;
  const capCls = (v) => v == null ? "lo" : cap != null && v > cap ? "hi" : "";
  const subAll = (cs, m) => (cs.sub_kW.all || {})[String(m)];
  const mk = (m) => String(m);
  out.push(h("p", { class: "hint" }, `Run ${res.created} · settings: ${res.settings} · ±${res.delta_db} dB · ${res.n_dir} pointing directions · `,
    `cap ${kw(cap)} (red: above the cap) · ${res.elapsed_s} s.`, res.axes.length ? ` Sub errors are ± along each focus axis (${res.axes.join(", ")}); the column is the worst set, every axis at once.` : " This antenna type has no focus axes: no sub-position margin."));
  const sm = res.summary;
  if (res.cases.some(x => x.level_hold_kW == null))
    out.push(h("div", { class: "callout note" }, svgIcon(IC.info, 18), h("div", null,
      `${res.cases.filter(x => x.level_hold_kW == null).length} of ${res.cases.length} cases cannot hold the ${res.target_pct} % target for ±${res.delta_db} dB at any power, so the worst-case figures below are blank. The table shows the cases that can.`)));
  out.push(h("div", { class: "kpis" },
    kpi("Least power", kw(sm.least_kW), "", "worst case, no error"),
    kpi(`Hold ±${res.delta_db} dB`, kw(sm.level_hold_kW), "", "worst case, level error"),
    ...res.mdeg.map(m => kpi(`+ ${m} mdeg pointing`, kw(sm.pointing_kW[mk(m)]), "", "worst case")),
    ...res.sub_mm.map(m => kpi(`+ ${m} mm sub`, kw(sm.sub_kW[mk(m)]), "", "worst case")),
    kpi("Smallest margin", sm.margin_dB == null ? "—" : fmt(sm.margin_dB, 2), "dB", "beam shape vs band")));
  const sel = Math.min(S.marginIdx || 0, res.cases.length - 1);
  const pick = (i) => { S.marginIdx = i; marginsView(box, d, st); };
  out.push(h("div", { class: "table-wrap" }, h("table", { class: "t" },
    h("thead", null, h("tr", null, h("th", null, "Case"),
      h("th", { class: "n", title: "The focus setting scored (mm, per focus axis)" }, "Setting (mm)"),
      h("th", { class: "n", title: "The saved operating power, and the worse of its in-band shares at −δ and +δ" }, "Saved power · worst in band at ±δ"),
      h("th", { class: "n", title: "Knife-edge least power for the target, no error" }, "Least"),
      h("th", { class: "n", title: "Least power that holds the target for any common level error within ±δ" }, `Hold ±${res.delta_db} dB`),
      h("th", { class: "n", title: "robust.score: one fixed set of cells stays in band for any ±δ (the design search's robust power)" }, "Robust (fixed cells)"),
      h("th", { class: "n", title: "Band width minus the spread of the target share; ±δ needs at least 2δ" }, "Margin (dB)"),
      ...res.mdeg.map(m => h("th", { class: "n", title: `Holds the target for any pointing error up to ${m} mdeg (${res.n_dir} directions) and ±δ` }, `+${m} mdeg`)),
      ...res.sub_mm.map(m => h("th", { class: "n", title: `Holds the target with the sub off by ±${m} mm along every focus axis, and ±δ` }, `+${m} mm sub`)))),
    h("tbody", null, res.cases.map((cs, i) => h("tr", { class: "click" + (i === sel ? " sel" : ""), tabindex: 0, title: "Show this case's coverage curve",
      onclick: () => pick(i), onkeydown: (e) => { if (e.key === "Enter") pick(i); } },
      h("td", null, cs.label),
      h("td", { class: "n" }, Object.values(cs.setting_mm).map(v => fmt(v, 1)).join(", ") || "—"),
      h("td", { class: "n" + (Math.min(cs.row_inband_minus_pct, cs.row_inband_plus_pct) < res.target_pct - 0.05 ? " lo" : "") },
        `${kw(cs.row_source_kW)} · ${fmt(Math.min(cs.row_inband_minus_pct, cs.row_inband_plus_pct), 1)} %`),
      h("td", { class: "n " + capCls(cs.least_kW) }, kw(cs.least_kW)),
      h("td", { class: "n " + capCls(cs.level_hold_kW) }, h("b", null, kw(cs.level_hold_kW))),
      h("td", { class: "n " + capCls(cs.robust_kW) }, kw(cs.robust_kW), cs.robust_extra_pct != null ? h("span", { class: "hint" }, ` +${fmt(cs.robust_extra_pct, 0)} %`) : null),
      h("td", { class: "n" + (cs.margin_dB != null && cs.margin_dB < 2 * res.delta_db ? " lo" : "") }, cs.margin_dB == null ? "—" : minus(fmt(cs.margin_dB, 2))),
      ...res.mdeg.map(m => h("td", { class: "n " + capCls(cs.pointing_kW[mk(m)]) }, kw(cs.pointing_kW[mk(m)]))),
      ...res.sub_mm.map(m => h("td", { class: "n " + capCls(subAll(cs, m)) }, kw(subAll(cs, m))))))))));
  const cs = res.cases[sel];
  const chart = h("div");
  out.push(h("div", { class: "panel-title mt" }, `Coverage against source power · ${cs.label}`), chart,
    h("p", { class: "hint" }, "In-band share of the rectenna at the case's focus setting as the source power changes (no other error). ",
      "The flat top is the beam's margin: the wider it is above the target, the more level error the case can absorb. Vertical lines: least, hold ±δ and saved operating power."));
  box.replaceChildren(...out.filter(Boolean));
  requestAnimationFrame(() => {
    if (!box.isConnected || !cs.curve) { if (!cs.curve) chart.replaceChildren(h("p", { class: "hint" }, "No curve: the target share is never in band.")); return; }
    const v = [[cs.least_kW, "least"], [cs.level_hold_kW, "hold"], [cs.row_source_kW, "saved"]].filter(x => x[0] != null).map(([x, l]) => ({ x: x * 1000, label: l }));
    Charts.line(chart, { height: 240, aria: "In-band share against source power", vlines: v,
      series: [{ name: "In band", color: "var(--series-1)", pts: cs.curve.source_kW.map((p, i) => [p * 1000, cs.curve.inband_pct[i]]) },
        { name: `Target ${res.target_pct} %`, color: "var(--series-7)", dash: "4 4", pts: [[cs.curve.source_kW[0] * 1000, res.target_pct], [cs.curve.source_kW[cs.curve.source_kW.length - 1] * 1000, res.target_pct]] }],
      x: { label: "Source power", fmt: fmtPowerTick }, y: { label: "In band (%)", min: 0, max: 100, unit: "%" } });
  });
}
