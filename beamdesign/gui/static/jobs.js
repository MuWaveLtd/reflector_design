/* jobs.js */
import { api } from "./api.js";
import { renderDesign } from "./design/index.js";
import { loadLibrary } from "./library.js";
import { renderStudy } from "./pages/study.js";
import { go } from "./router.js";
import { S, ls } from "./state.js";
import { $, IC, askConfirm, closeModal, h, modal, svgIcon, toast } from "./util/dom.js";
import { fmt } from "./util/format.js";

// ------------------------------------------------------------------ jobs
function saveJobs() { ls.set("bd-jobs", S.jobs.map(j => ({ id: j.id, label: j.label, status: j.status, result_id: j.result_id, error: j.error, started: j.started, est: j.est, study: j.study, kind: j.kind }))); }
/* search stage from the backend log ("evaluating N candidate(s)", "horn search, stage 2: N candidate(s)", "final evaluation") */
function jobStage(j) {
  let st = "";
  for (const l of j.log || []) {
    const m1 = /evaluating (\d+) candidate/.exec(l.msg), m2 = /stage 2: (\d+) candidate/.exec(l.msg);
    if (m1) st = `stage 1 of 2 · ${m1[1]} candidates`;
    else if (m2) st = `stage 2 of 2 · ${m2[1]} candidates`;
    else if (/final evaluation|sizing done|re-evaluating/.test(l.msg)) st = /re-evaluating/.test(l.msg) ? "re-evaluating" : "final evaluation with maps";
  }
  return st;
}
export function renderJobs() {
  const box = $("#jobs");
  box.replaceChildren();
  for (const j of S.jobs) {
    const last = (j.log && j.log.length) ? j.log[j.log.length - 1].msg : (j.status === "running" ? "starting worker…" : "");
    const el = h("div", { class: "job" },
      h("div", { class: "jt" },
        j.status === "running" || j.status === "queued" ? h("span", { class: "spinner", "aria-hidden": "true" }) :
          svgIcon(j.status === "done" ? IC.check : IC.warn, 15),
        h("span", { style: { flex: 1, overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" } }, j.label),
        j.status === "running" && j.started ? h("span", { class: "hint num" }, fmtSecs(Date.now() / 1000 - j.started) + (j.est ? " / ~" + fmtSecs(j.est) : "")) : null),
      j.status === "running" ? (j.est ? h("div", { class: "progress det", role: "progressbar", "aria-label": "Estimated progress", "aria-valuemin": 0, "aria-valuemax": 100,
          "aria-valuenow": Math.round(Math.min(95, 100 * (Date.now() / 1000 - j.started) / j.est)) },
          h("i", { style: { width: Math.min(95, 100 * (Date.now() / 1000 - j.started) / j.est).toFixed(1) + "%" } })) : h("div", { class: "progress" }, h("i"))) : null,
      j.status === "running" && jobStage(j) ? h("div", { class: "hint" }, jobStage(j)) : null,
      h("div", { class: "jl" }, j.status === "queued" ? "queued — waiting for a free worker (2 run at a time)" : j.status === "error" || j.status === "cancelled" ? (j.error || j.status) : last),
      h("div", { class: "flex" },
        j.status === "done" && j.result_id ? h("button", { class: "btn sm primary", onclick: () => { go("design", j.result_id, j.kind === "pypo" ? "pypo" : j.kind === "margins" ? "margins" : "overview"); dismissJob(j); } }, j.kind === "pypo" ? "Open PyPO check" : j.kind === "margins" ? "Open margins" : "Open result") : null,
        j.log && j.log.length ? h("button", { class: "btn sm", onclick: () => showJobLog(j) }, "Log") : null,
        j.status !== "running" && j.status !== "queued" ? h("button", { class: "btn sm ghost", onclick: () => dismissJob(j) }, "Dismiss") : null,
        j.status === "running" || j.status === "queued" ? h("button", { class: "btn sm ghost danger ml-auto", onclick: () => cancelJob(j) }, "Cancel run…") : null));
    box.appendChild(el);
  }
}
function showJobLog(j) {
  modal({ title: "Job log", sub: j.label, narrow: true,
    body: h("pre", { class: "code", style: { whiteSpace: "pre-wrap", maxHeight: "50vh" } },
      (j.log || []).map(l => `[${fmt(l.t, 1)} s] ${l.msg}`).join("\n") + (j.error ? "\n\n" + j.error : "")),
    foot: [h("button", { class: "btn primary", onclick: closeModal }, "Close")] });
}
function dismissJob(j) { S.jobs = S.jobs.filter(x => x !== j); saveJobs(); renderJobs(); }
async function cancelJob(j) {
  if (!(await askConfirm({ title: "Cancel this run?", text: `“${j.label}” stops and its partial result is discarded.`, ok: "Cancel run", cancel: "Keep running", danger: true }))) return;
  try { await api("/api/cancel", { job: j.id }); } catch (e) { toast(e.message); }
  pollJobs();
}
export const fmtSecs = (x) => x < 90 ? Math.max(0, Math.round(x)) + " s" : x < 5400 ? Math.round(x / 60) + " min" : (x / 3600).toFixed(1) + " h";
export function addJob(job) { S.jobs.unshift(job); saveJobs(); renderJobs(); pollTicks = 0; pollJobs(); }
/* Polling: one GET /api/jobs per tick (not one request per job). Every second for the first POLL_FAST_TICKS ticks after a
   job is added, then every POLL_SLOW_MS. Design panels (PyPO, margins) re-poll every PANEL_POLL_MS. */
const POLL_FAST_MS = 1000, POLL_SLOW_MS = 3000, POLL_FAST_TICKS = 10;
export const PANEL_POLL_MS = 2000;
/* what a panel shows of a job: re-render only when this changes (keeps form input and scroll while a job runs) */
export const jobSig = (st) => { const j = st.job; return `${j ? j.status : ""}|${j && j.log ? j.log.length : 0}|${st.results ? 1 : 0}`; };
let pollT = null, polling = false, pollAgain = false, pollTicks = 0;
const active = (j) => j.status === "running" || j.status === "queued";
export async function pollJobs() {
  if (polling) { pollAgain = true; return; }        // one polling loop at a time
  polling = true; clearTimeout(pollT);
  let running = false;
  try {
    const live = S.jobs.filter(active);
    let byId = null;
    if (live.length) { try { byId = new Map((await api("/api/jobs")).map(x => [x.id, x])); } catch (e) { byId = new Map(); } }
    for (const j of live) {
      try {
        const nj = byId.get(j.id);
        if (!nj) throw new Error("job unknown to the server");
        const was = j.status;
        Object.assign(j, nj);
        if (was !== "done" && nj.status === "done" && (nj.kind === "pypo" || nj.kind === "margins")) {
          toast("Finished: " + nj.label);
          if (S.currentId === nj.result_id && S.tab === nj.kind && S.route.view === "design") renderDesign();
        } else if (was !== "done" && nj.status === "done") {
          if (nj.pypo_job && !S.jobs.some(x => x.id === nj.pypo_job.id))      // the server queued a PyPO check of the new design
            { S.jobs.unshift({ id: nj.pypo_job.id, label: nj.pypo_job.label, status: "queued", kind: "pypo" }); running = true; }
          try { await loadLibrary(); } catch (e2) { /* library refresh failed; the job itself is fine */ }
          toast("Finished: " + nj.label);
          const landed = S.designs.find(x => x.id === nj.result_id);
          if (landed && S.route.view === "study" && S.route.id === landed.group) renderStudy(landed.group);
          if (S.route.view === "") go("design", nj.result_id, "overview");
        } else if (was !== "error" && nj.status === "error") toast("Failed: " + nj.label, 4000);
      } catch (e) { j.status = "error"; j.error = "lost contact with the job (server restarted?)"; }
      if (active(j)) running = true;
    }
    saveJobs(); renderJobs();
  } finally { polling = false; }
  if (running || pollAgain) { pollAgain = false; pollTicks++; pollT = setTimeout(pollJobs, pollTicks < POLL_FAST_TICKS ? POLL_FAST_MS : POLL_SLOW_MS); }
}
