/* design/view3d.js */
import { api } from "../api.js";
import { ls, onLeaveView } from "../state.js";
import { attachOrbitControls, sizeCanvas } from "../util/canvas.js";
import { cssVar, lerpColor, parseColor, seqStops } from "../util/color.js";
import { h, loadPanel } from "../util/dom.js";
import { fmt, fmtAlt, fmtLen, fmtPower } from "../util/format.js";
import { v3Beam, v3State } from "./flow.js";
import { tabProfile } from "./profile.js";
import { fmtDensityN, kpi, kpiP } from "./overview.js";

// ---------- 3-D view tab: the reflectors, horn and GO rays, and the beam of one operating case out to the rectenna
/* Built from the design itself (beamdesign/view3d.py; no PyPO): surfaces from the re-built geometry (offset types) or
   the meridian schematic revolved (axisymmetric types); the beam from the design's aperture field and Fresnel solver.
   Lateral sizes are true scale; the beam axis is drawn compressed so a 15-24 km path fits beside a 35 m dish. */
const V3_ROLE = { main: "--series-1", sub: "--series-2", feed: "--series-7" };
const V3_SHOW0 = { rays: true, b3: true, b10: true, rect: true, slice: true, hslice: true };
const TOUR_STEP_MS = 4000;                             // time per case in the tour
export async function tab3d(c, d) {
  const id = d.__id;
  const head = h("div", { class: "panel-title" }, "Reflector and beam in 3-D", h("span", { class: "r hint" }, "built from this design: no PyPO needed"));
  const panel = h("div", { class: "panel" }, head, h("p", { class: "hint" }, "Loading the geometry…"));
  c.appendChild(panel);
  const sc = await loadPanel(panel, api.get("/api/view3d", { id }), head);
  if (!sc) return;
  if (!panel.isConnected) return;
  const show = Object.assign({}, V3_SHOW0, ls.get("bd-3d-show", {}));
  show.level = ls.get("bd-3d-level", true);                  // slant cases: drawn at the real launch angle unless turned off
  const saveShow = () => { ls.set("bd-3d-show", show); ls.set("bd-3d-level", show.level); };
  const st = v3State(id, sc.cases.length);
  const anim = { tour: null, pulse: false, phase: 0, raf: 0, last: 0 };
  let bm = null, err = null;
  const Dd = sc.dish_m || 2 * sc.ap_radius || 1;

  // ---- controls
  const caseSel = sc.cases.length ? h("select", { "aria-label": "Operating case", onchange: (e) => { st.caseIdx = +e.target.value; st.slice = null; stopTour(); loadBeam(); } },
    sc.cases.map(cs => h("option", { value: cs.i, selected: cs.i === st.caseIdx ? "" : null }, `${cs.label} · ${fmtPower(cs.source_W)} · ${fmt(cs.inband_pct, 1)} % in band`))) : null;
  const tog = (k, lab, title) => h("label", { class: "chk", title }, h("input", { type: "checkbox", checked: show[k] ? "" : null,
    onchange: (e) => { show[k] = e.target.checked; saveShow(); rebuild(); } }), " ", lab);
  const slider = h("input", { type: "range", min: 0, max: 0, step: 1, value: 0, "aria-label": "Cross-section distance", style: { flex: "1 1 160px", minWidth: "120px" },
    oninput: (e) => { st.slice = +e.target.value; rebuild(); if (site && bm) site.setPlane(bm.planes[st.slice]); } });
  const sliceLab = h("span", { class: "hint", style: { minWidth: "9em" } });
  const viewBtns = [["Oblique", { az: -55, el: 20 }], ["Side", { az: 0, el: 0 }], ["Front", { az: -90, el: 0 }], ["Top", { az: 0, el: 89 }]];   // side: the x-z plane of the Overview side view
  const bar1 = h("div", { class: "flex", style: { flexWrap: "wrap", gap: "6px", alignItems: "center" } },
    viewBtns.map(([lab, v]) => h("button", { class: "btn sm", type: "button", onclick: () => view.setView(v) }, lab)),
    h("span", { style: { width: "10px" } }),
    h("button", { class: "btn sm", type: "button", title: "Zoom to the reflectors and horn", onclick: () => view.fit("antenna") }, "Antenna"),
    h("button", { class: "btn sm", type: "button", title: "Whole beam out to the rectenna", onclick: () => view.fit("all") }, "Whole beam"),
    h("button", { class: "btn sm", type: "button", title: "Zoom to the rectenna end of the beam", onclick: () => view.fit("rect") }, "Rectenna end"));
  const bar2 = h("div", { class: "flex", style: { flexWrap: "wrap", gap: "12px", alignItems: "center", margin: "8px 0" } },
    tog("rays", "GO rays", "Geometric-optics rays at the nominal setting"), tog("b3", "Beam −3 dB", "Half-power outline of the beam, relative to each plane's own peak"),
    tog("b10", "Beam −10 dB", "−10 dB outline of the beam, relative to each plane's own peak"), tog("rect", "Rectenna", "Rectenna cells coloured by the density at the operating power"),
    tog("slice", "Cross-section ⟂ beam", "Density across the beam, perpendicular to its axis, at the distance set by the slider"),
    sc.cases.some(cs => cs.incidence_deg) ? tog("hslice", "Horizontal section", "Density on the horizontal plane through the same point (slant cases): the footprint stretched by 1/cos ψ, density × cos ψ, as the level rectenna sees it") : null,
    sc.cases.some(cs => cs.incidence_deg) ? tog("level", "Real launch angle", "Draw the ground level and the beam at its real angle from vertical (off: the antenna's own frame, beam straight up)") : null);
  // shared by both views: the case and the cross-section distance
  const barC = h("div", { class: "flex", style: { flexWrap: "wrap", gap: "12px", alignItems: "center", margin: "8px 0" } },
    caseSel ? h("span", { class: "flex", style: { gap: "6px", alignItems: "center" } }, h("span", { class: "hint" }, "Case"), caseSel) : null,
    h("span", { class: "flex", style: { flex: "1 1 260px", gap: "8px", alignItems: "center" } }, h("span", { class: "hint" }, "Cross-section at"), slider, sliceLab));
  // ---- animation: power pulses along the beam, tour the operating cases
  const pulseChk = h("label", { class: "chk", title: "Rings of power travelling along the −3 dB beam" }, h("input", { type: "checkbox", onchange: (e) => { anim.pulse = e.target.checked; if (!anim.pulse) view.setOverlay([]); kick(); } }), " Power pulses");
  const tourBtn = sc.cases.length > 1 ? h("button", { class: "btn sm", type: "button", title: "Step through every operating case, 4 s each", onclick: () => anim.tour ? stopTour() : startTour() }, "Tour cases") : null;
  const bar3 = h("div", { class: "flex v3-anim", style: { flexWrap: "wrap", gap: "12px", alignItems: "center", margin: "0 0 8px" } },
    h("span", { class: "hint" }, "Animate"), pulseChk, tourBtn);
  function kick() {
    if (anim.raf || !anim.pulse) return;
    anim.last = performance.now();
    const tick = (now) => {
      anim.raf = 0;
      if (!panel.isConnected) return;
      const dt = Math.min(0.1, (now - anim.last) / 1000); anim.last = now;
      if (anim.pulse && st.pulseRings) { anim.phase = (anim.phase + dt * 0.25) % 1; view.setOverlay(st.pulseRings(anim.phase)); }
      else view.redraw();
      if (anim.pulse) anim.raf = requestAnimationFrame(tick);
    };
    anim.raf = requestAnimationFrame(tick);
  }
  function startTour() {
    tourBtn.textContent = "■ Stop tour";
    sc.cases.forEach(cs => { v3Beam(id, cs.i).catch(() => null); });          // warm the cache
    anim.tour = setInterval(() => {
      if (!panel.isConnected || document.hidden) return stopTour();
      st.caseIdx = (st.caseIdx + 1) % sc.cases.length; if (caseSel) caseSel.value = st.caseIdx; loadBeam(true);
    }, TOUR_STEP_MS);
  }
  onLeaveView(() => { stopTour(); if (site) { site.stop(); site = null; } });
  function stopTour() { if (anim.tour) clearInterval(anim.tour); anim.tour = null; if (tourBtn) tourBtn.textContent = "Tour cases"; }
  const box = h("div");
  const legend = h("div", { class: "legend" });
  const readout = h("div", { class: "v3-read mt" });
  const notes = h("p", { class: "hint" });
  // ---- view mode: "rays" (the antenna frame, the beam drawn compressed), "site" (dish on its mount, tracking) or
  // "profile" (the beam's cross-section along the link, design/profile.js; it shares the case and the distance)
  const siteOk = sc.beam_available && sc.elements.some(e => e.role === "main") && sc.cases.length > 0;
  const modeOk = { rays: true, site: siteOk, profile: !!sc.beam_available && sc.cases.length > 0 };
  let mode = ls.get("bd-3d-mode", "rays"), site = null;
  if (!modeOk[mode]) mode = "rays";
  const profBox = h("div");
  const siteBox = h("div"), siteRead = h("div", { class: "kpis secondary mt" });
  const siteShow = Object.assign({ rays: true, env: true, truss: true, slice: true, hslice: true }, ls.get("bd-3d-site", {}));
  const sTog = (k, lab, title) => h("label", { class: "chk", title }, h("input", { type: "checkbox", checked: siteShow[k] ? "" : null,
    onchange: (e) => { siteShow[k] = e.target.checked; ls.set("bd-3d-site", siteShow); if (site) site.state.show[k] = siteShow[k]; } }), " ", lab);
  const playBtn = h("button", { class: "btn sm", type: "button", onclick: () => site && site.setPlaying(!site.state.playing) }, "❚❚ Pause");
  const speedSeg = h("div", { class: "seg", role: "group", "aria-label": "Animation speed" }, [1, 5, 20].map(v => h("button", { type: "button", "aria-pressed": v === 5 ? "true" : "false",
    onclick: (e) => { if (site) site.state.speed = v; speedSeg.querySelectorAll("button").forEach(b => b.setAttribute("aria-pressed", b === e.currentTarget ? "true" : "false")); } }, "×" + v)));
  const capScale = h("select", { "aria-label": "Capture resolution", title: "Capture resolution (multiple of the on-screen size)" },
    [["1", "×1"], ["2", "×2"], ["4", "×4"]].map(([v, l]) => h("option", { value: v, selected: v === "2" ? "" : null }, l)));
  const siteBar1 = h("div", { class: "flex", style: { flexWrap: "wrap", gap: "6px", alignItems: "center" } },
    [["dish", "Dish"], ["optics", "Optics"], ["eye", "Eye level"], ["link", "Whole link"], ["top", "Top"]].map(([k, lab]) => h("button", { class: "btn sm", type: "button", onclick: () => site && site.setCam(k) }, lab)),
    h("span", { style: { width: "10px" } }), playBtn, speedSeg,
    h("span", { style: { width: "10px" } }),
    h("button", { class: "btn sm", type: "button", title: "Save the current view as a PNG (the camera angle, overlays and labels as shown) at the chosen resolution",
      onclick: () => site && site.capture(+capScale.value, `${(d.__id || "design").split("/").pop()}_site_${Date.now()}.png`) }, "📷 Capture"),
    capScale);
  const siteBar2 = h("div", { class: "flex", style: { flexWrap: "wrap", gap: "12px", alignItems: "center", margin: "8px 0" } },
    sTog("rays", "GO rays", "Rays from the horn through the optics to the aperture (nominal sub), then flow lines that keep their share of the power inside the envelope"),
    sTog("env", "Beam envelope", "Radii holding 50 % and 75 % of the radiated power, from the aperture to the wing"),
    sTog("slice", "Cross-section ⟂ beam", "Density across the beam at the slider distance, perpendicular to the axis"),
    sTog("hslice", "Horizontal section", "The same beam on the level plane through that point (footprint × 1/cos ψ, density × cos ψ)"),
    sTog("truss", "Structure", "Procedural backing truss, sub support, cradle and alidade (representative only)"));
  const modeSeg = h("div", { class: "seg", role: "group", "aria-label": "3-D view mode", style: { marginLeft: "auto" } },
    [["rays", "Rays & beam"], ["site", "Dish & site"], ["profile", "Profile"]].map(([k, lab]) => h("button", { type: "button", "data-mode": k, "aria-pressed": k === mode ? "true" : "false", disabled: modeOk[k] ? null : "",
      title: k === "site" ? (siteOk ? "The dish on a representative mount at true scale, tracking the aircraft, with the beam to the wing (range designs: pointing straight up)" : "Needs a design with a computed beam")
        : k === "profile" ? (modeOk.profile ? "The beam's cross-section at any distance from the dish to the rectenna, perpendicular to the beam or on the horizontal plane" : "Needs a computed beam")
        : "The antenna's own frame with the beam drawn compressed",
      onclick: () => setMode(k) }, lab)));
  head.appendChild(modeSeg);
  panel.replaceChildren(head, bar1, bar2, bar3, siteBar1, siteBar2, barC, box, siteBox, siteRead, legend, readout, notes);
  c.appendChild(profBox);
  const view = scene3d(box, `3-D view of the ${sc.elements.map(e => e.label).join(", ")} and the beam`);
  function setMode(k) {
    const was = mode;
    mode = k; ls.set("bd-3d-mode", k);
    modeSeg.querySelectorAll("button").forEach(b => b.setAttribute("aria-pressed", b.dataset.mode === k ? "true" : "false"));
    for (const el of [bar1, bar2, bar3, box, legend, readout, notes]) el.classList.toggle("hidden", k !== "rays");
    for (const el of [siteBar1, siteBar2, siteBox, siteRead]) el.classList.toggle("hidden", k !== "site");
    barC.classList.toggle("hidden", k === "profile");             // the profile has its own case selector and slider
    head.querySelector(".r.hint")?.classList.toggle("hidden", k === "profile");
    if (k === "profile") {
      stopTour(); anim.pulse = false;
      if (site) { site.stop(); site = null; siteBox.replaceChildren(); }
      profBox.replaceChildren(); tabProfile(profBox, d);
      return;
    }
    if (was === "profile") {                                         // pick up the case chosen in the profile
      profBox.replaceChildren();
      if (caseSel) caseSel.value = st.caseIdx;
      if (st.beams[st.caseIdx] !== bm) loadBeam();
    }
    if (k === "site") {
      stopTour(); anim.pulse = false;
      if (!site) {
        site = siteView(siteBox, sc); Object.assign(site.state.show, siteShow);
        site.onPlay = (p) => { playBtn.textContent = p ? "❚❚ Pause" : "▶ Play"; };
        site.onPlay(site.state.playing);
        let lastT = 0;
        site.onFrame = (lk, azr) => { const now = performance.now(); if (now - lastT < 250) return; lastT = now; renderSiteRead(lk, azr); };
      }
      if (bm) site.setBeam(bm, bm.planes[st.slice != null ? st.slice : 0]);
    } else if (site) { site.stop(); site = null; siteBox.replaceChildren(); }
  }
  let siteAzr = null;
  function renderSiteRead(lk, azr) {
    if (!bm || !site) return;
    if (azr != null) siteAzr = azr;
    const pl = bm.planes[st.slice != null ? st.slice : 0], cs = Math.cos(bm.psi_deg * Math.PI / 180);
    siteRead.replaceChildren(
      kpi("Beam azimuth", fmt(lk.az, 1), "°", siteAzr != null ? `turning ${fmt(Math.abs(siteAzr), 2)}°/s` : "from north"),
      kpi("Launch from vertical", fmt(lk.launch, 2), "°", `computed beam axis · case ψ ${fmt(bm.psi_deg, 2)}°`, null, "", "Angle of the rotated computed beam axis from vertical, against the design case's incidence angle"),
      kpi("Range to the wing", fmtLen(lk.R), "", bm.alt_rx != null ? `wing at ${fmtAlt(bm.alt_rx)}` : ""),
      kpiP("Source power", bm.source_W, `${fmt(bm.rect.inband_saved_pct ?? bm.rect.inband_pct, 1)} % of the wing in band`),
      kpi("Section peak", fmtDensityN(pl.peak), "W/m²", `⟂ beam at ${fmtLen(pl.z)} · horizontal ${fmtDensityN(pl.peak * cs)} W/m²`),
      bm.sub_move_mm ? kpi("Sub move", `${fmt(bm.sub_move_mm[0], 0)} / ${fmt(bm.sub_move_mm[1], 0)}`, "mm", "dx / dz from nominal (too small to see here)") : kpi("Elevation axis", fmt(site.hEl, 0), "m", "representative mount"));
  }

  async function loadBeam(keepView) {
    const i = st.caseIdx;
    if (!keepView || !st.beams[i]) { bm = null; err = null; rebuild(); }
    if (!sc.beam_available || !sc.cases.length) return;
    try { bm = await v3Beam(id, i); err = null; }
    catch (e) { err = e.message; }
    if (!panel.isConnected || i !== st.caseIdx) return;
    if (bm) {
      slider.max = bm.planes.length - 1;
      if (st.slice == null || st.slice >= bm.planes.length) st.slice = bm.planes.findIndex(p => Math.abs(p.z - bm.R) < 1e-6 * bm.R + 1e-3);
      slider.value = st.slice;
      if (site) site.setBeam(bm, bm.planes[st.slice]);
    }
    rebuild(!keepView);
  }

  function rebuild(refit) {
    const prim = { quads: [], lines: [], pts: [], labels: [] }, groups = { antenna: [], rect: [], all: [] };
    const col = (v) => parseColor(cssVar(v));
    const add = (g, p) => { groups[g].push(p); groups.all.push(p); };
    // surfaces
    for (const e of sc.elements) {
      const c0 = col(V3_ROLE[e.role] || "--text-muted"), nu = e.x.length, nv = e.x[0].length;
      for (let i = 0; i + 1 < nu; i++) for (let j = 0; j < (e.closed ? nv : nv - 1); j++) {
        const j2 = (j + 1) % nv, P = [[i, j], [i + 1, j], [i + 1, j2], [i, j2]].map(([a, b]) => [e.x[a][b], e.y[a][b], e.z[a][b]]);
        prim.quads.push({ P, fill: c0, alpha: 1, shade: true }); P.forEach(p => add("antenna", p));
      }
    }
    const ink = col("--text-primary");
    if (show.rays) for (const r of sc.rays) { prim.lines.push({ pts: r, color: ink, alpha: 0.55, width: 1 }); r.forEach(p => add("antenna", p)); }
    for (const r of sc.sections || []) { prim.lines.push({ pts: r, color: col("--series-1"), alpha: 1, width: 2 }); r.forEach(p => add("antenna", p)); }
    for (const p of sc.points) { prim.pts.push({ p: p.xyz, color: col("--crit-ink"), label: p.label }); add("antenna", p.xyz); }
    let legendItems = sc.elements.map(e => [V3_ROLE[e.role] || "--text-muted", e.label, "sq"]);
    if (show.rays && sc.rays.length) legendItems.push(["--text-primary", "GO rays (nominal setting)", "ln"]);
    if (sc.sections && sc.sections.length) legendItems.push(["--series-1", "reflector cross-section (plane of symmetry)", "ln"]);
    // beam
    let c = 1, tf = (p) => p;
    if (bm) {
      const planes = bm.planes, R = bm.R, za = sc.z_ap;
      c = 4 * Dd / (1.25 * R);                                  // display compression of the beam axis
      const Z = (z) => za + z * c;
      const ring = (pl, r) => r.map((rr, k) => { const a = 2 * Math.PI * k / r.length; return [pl.c[0] + rr * Math.cos(a), pl.c[1] + rr * Math.sin(a), Z(pl.z)]; });
      const tube = (key, colour, alpha) => {
        const c0 = col(colour);
        for (let k = 0; k + 1 < planes.length; k++) {
          const A = ring(planes[k], planes[k][key]), B = ring(planes[k + 1], planes[k + 1][key]), n = A.length;
          for (let j = 0; j < n; j++) { const j2 = (j + 1) % n; prim.quads.push({ P: [A[j], B[j], B[j2], A[j2]], fill: c0, alpha, shade: true, edge: false }); }
          A.forEach(p => add("all", p));
        }
        const last = ring(planes[planes.length - 1], planes[planes.length - 1][key]); last.forEach(p => add("all", p));
        // outline at the rectenna plane
        const iR = planes.findIndex(p => Math.abs(p.z - R) < 1e-6 * R + 1e-3);
        if (iR >= 0) { const o = ring(planes[iR], planes[iR][key]); prim.lines.push({ pts: o.concat([o[0]]), color: c0, alpha: 0.95, width: 1.6 }); }
      };
      if (show.b10) { tube("r10", "--series-1", 0.16); legendItems.push(["--series-1", "beam −10 dB outline", "sq"]); }
      if (show.b3) { tube("r3", "--series-2", 0.45); legendItems.push(["--series-2", "beam −3 dB outline", "sq"]); }
      // power pulses: rings on the −3 dB outline at positions that move with the animation phase
      st.pulseRings = (phase) => {
        const out = [], z0 = planes[0].z, n = 5, pc = col("--series-4");
        for (let q = 0; q < n; q++) {
          const z = z0 + ((phase + q / n) % 1) * (R - z0);
          let k = planes.findIndex(p => p.z >= z); if (k <= 0) k = 1;
          const A = planes[k - 1], B = planes[k], f = (z - A.z) / ((B.z - A.z) || 1);
          const pl = { z, c: [A.c[0] + (B.c[0] - A.c[0]) * f, A.c[1] + (B.c[1] - A.c[1]) * f] };
          const o = ring(pl, A.r3.map((v, j) => v + (B.r3[j] - v) * f));
          out.push({ pts: o.concat([o[0]]), color: pc, alpha: 0.95, width: 3 });
        }
        return out;
      };
      // near zone: aperture rim -> first computed plane (not computed)
      const p0 = planes[0], nz = col("--text-muted");
      const rim = Array.from({ length: 49 }, (_, k) => { const a = 2 * Math.PI * k / 48; return [sc.ap_centre[0] + sc.ap_radius * Math.cos(a), sc.ap_centre[1] + sc.ap_radius * Math.sin(a), za]; });
      prim.lines.push({ pts: rim, color: nz, alpha: 0.8, width: 1, dash: [4, 3] });
      const o10 = ring(p0, p0.r10);
      for (let k = 0; k < 48; k += 6) prim.lines.push({ pts: [rim[k], o10[k]], color: nz, alpha: 0.6, width: 1, dash: [4, 4] });
      prim.labels.push({ p: [sc.ap_centre[0] + sc.ap_radius, sc.ap_centre[1], Z(p0.z / 2)], text: `near zone, not computed (< ${fmtLen(bm.z_near)})`, color: nz });
      legendItems.push(["--text-muted", "near zone (dashed): closer than the Fresnel limit, not computed", "ln"]);
      // beam axis with distance ticks
      const ax = (z) => [bm.aperture[0] + (bm.aim[0] - bm.aperture[0]) * z / R, bm.aperture[1] + (bm.aim[1] - bm.aperture[1]) * z / R, Z(z)];
      prim.lines.push({ pts: [ax(0), ax(1.25 * R)], color: ink, alpha: 0.5, width: 1, dash: [2, 4] });
      const step = niceStep(1.25 * R / 5);
      for (let z = step; z <= 1.25 * R + 1e-6; z += step) {
        const p = ax(z), t = [p[0] - 0.06 * Dd, p[1], p[2]];
        prim.lines.push({ pts: [p, t], color: ink, alpha: 0.8, width: 1 });
        prim.labels.push({ p: t, text: fmtLen(z), color: ink, align: "right" });
      }
      // rectenna cells at the operating power (level plane: tilted by psi against the beam axis)
      const ps = bm.psi_deg * Math.PI / 180, ph = bm.phi_deg * Math.PI / 180;
      // real launch angle: tilt everything by psi about y through the aperture centre, so the ground and the rectenna
      // are level and the beam leans psi from vertical (the angle survives the axis compression: it is applied after it)
      const level = show.level && bm.slant && ps;
      const o = [sc.ap_centre[0], 0, za], cs = Math.cos(ps), sn = Math.sin(ps);
      if (level) tf = (p) => { const x = p[0] - o[0], z = p[2] - o[2]; return [o[0] + x * cs + z * sn, p[1], o[2] - x * sn + z * cs]; };
      const tfInv = (p) => { const x = p[0] - o[0], z = p[2] - o[2]; return [o[0] + x * cs - z * sn, p[1], o[2] + x * sn + z * cs]; };
      const cellP = (u, v) => {
        if (!bm.slant) return [bm.aim[0] + u, bm.aim[1] + v, Z(R)];
        const a = v * Math.cos(ph) - u * Math.sin(ph);
        return [bm.aim[0] + a * Math.cos(ps), bm.aim[1] + v * Math.sin(ph) + u * Math.cos(ph), Z(R) + a * Math.sin(ps)];
      };
      if (show.rect) {
        const [lo, hi] = bm.rect.band, C = { below: col("--band-below"), inb: col("--band-in"), above: col("--band-above") };
        for (const [u0, u1, v0, v1, s] of bm.rect.bins) {
          const P = [cellP(u0, v0), cellP(u1, v0), cellP(u1, v1), cellP(u0, v1)];
          prim.quads.push({ P, fill: s < lo ? C.below : s > hi ? C.above : C.inb, alpha: 1, shade: false, edge: false, top: 2 }); P.forEach(p => add("rect", p));
        }
        for (const pn of bm.rect.panels) { const [u0, u1, v0, v1] = pn.rect; const P = [cellP(u0, v0), cellP(u1, v0), cellP(u1, v1), cellP(u0, v1)];
          prim.lines.push({ pts: P.concat([P[0]]), color: ink, alpha: 0.85, width: 1.2 }); }
        legendItems.push(["--band-in", `rectenna in band (${fmt(lo, 0)}–${fmt(hi, 0)} W/m²)`, "sq"], ["--band-below", "below band", "sq"], ["--band-above", "above band", "sq"]);
      }
      // cross-section slice
      const pl = planes[st.slice != null ? st.slice : 0];
      if (show.slice && pl) {
        const stops = seqStops(), [x0, y0, hs] = pl.grid, m = pl.map, n = m.length;
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
          const v = m[i][j] / 255; if (v < 0.01) continue;                    // below -20 dB: transparent
          const t = 1 + Math.log10(v) / 2, x = x0 + i * hs, y = y0 + j * hs, zz = Z(pl.z);
          prim.quads.push({ P: [[x - hs / 2, y - hs / 2, zz], [x + hs / 2, y - hs / 2, zz], [x + hs / 2, y + hs / 2, zz], [x - hs / 2, y + hs / 2, zz]],
            fill: parseColor(lerpColor(stops, 0.15 + 0.85 * t)), alpha: 0.85, shade: false, edge: false, top: 1 });
        }
        prim.lines.push({ pts: ring(pl, pl.r3).concat([ring(pl, pl.r3)[0]]), color: col("--series-2"), alpha: 1, width: 1.6 });
        legendItems.push(["--seq-600", "cross-section: density relative to its peak, 0 to −20 dB", "sq"]);
        sliceLab.textContent = fmtLen(pl.z) + (pl.alt != null ? ` · ${fmtAlt(pl.alt)} alt` : "") + (Math.abs(pl.z - R) < 1e-3 + 1e-6 * R ? " (rectenna)" : "");
      }
      // horizontal section through the same point on the axis: the beam-plane map sheared onto the level plane
      // (horizontal distance = beam-plane distance / cos psi in the plane of incidence, x here; density x cos psi)
      if (show.hslice && pl && bm.slant && ps) {
        const stops = seqStops(), [x0, y0, hs] = pl.grid, m = pl.map, n = m.length, tn = Math.tan(ps), zc = Z(pl.z);
        const H = (x, y) => [x, y, zc + (x - pl.c[0]) * tn];
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
          const v = m[i][j] / 255; if (v < 0.01) continue;
          const t = 1 + Math.log10(v) / 2, x = x0 + i * hs, y = y0 + j * hs;
          prim.quads.push({ P: [H(x - hs / 2, y - hs / 2), H(x + hs / 2, y - hs / 2), H(x + hs / 2, y + hs / 2), H(x - hs / 2, y + hs / 2)],
            fill: parseColor(lerpColor(stops, 0.15 + 0.85 * t)), alpha: 0.6, shade: false, edge: false, top: 1 });
        }
        const r3 = ring(pl, pl.r3).map(q => H(q[0], q[1]));
        prim.lines.push({ pts: r3.concat([r3[0]]), color: col("--series-7"), alpha: 1, width: 1.8, dash: [5, 3] });
        legendItems.push(["--series-7", `horizontal section: the same beam on the level plane (${fmt(1 / cs, 3)}× longer footprint, density × cos ψ)`, "ln"]);
        if (!show.slice) sliceLab.textContent = fmtLen(pl.z) + (pl.alt != null ? ` · ${fmtAlt(pl.alt)} alt` : "");
      }
      // ground and the vertical through the aperture centre, with the launch angle
      if (level) {
        const ant = groups.antenna.map(tf), zg = Math.min(...ant.map(q => q[2])) - 0.03 * Dd, g = 1.6 * Dd, gc = col("--text-muted");
        for (let k = -4; k <= 4; k++) {
          const a = k * g / 4;
          prim.lines.push({ pts: [tfInv([o[0] - g, a, zg]), tfInv([o[0] + g, a, zg])], color: gc, alpha: 0.35, width: 1 });
          prim.lines.push({ pts: [tfInv([o[0] + a, -g, zg]), tfInv([o[0] + a, g, zg])], color: gc, alpha: 0.35, width: 1 });
        }
        prim.labels.push({ p: tfInv([o[0] + g, -g, zg]), text: "ground (level)", color: gc });
        const top = (Z(R) - za) * cs;
        prim.lines.push({ pts: [tfInv([o[0], 0, za]), tfInv([o[0], 0, za + top])], color: ink, alpha: 0.7, width: 1.2, dash: [6, 4] });
        prim.labels.push({ p: tfInv([o[0], 0, za + top]), text: `vertical · beam ${fmt(bm.psi_deg, 1)}° from vertical (elevation ${fmt(90 - bm.psi_deg, 1)}°)`, color: ink });
        legendItems.push(["--text-muted", "ground (level) and the vertical: the beam is drawn at its real launch angle", "ln"]);
      }
    }
    legend.replaceChildren(...legendItems.map(([v, lab, kind]) => h("span", null, h("i", { class: kind, style: { background: `var(${v})` } }), lab)));
    view.set(prim, groups, tf, refit);
    renderReadout(c);
  }

  function renderReadout(c) {
    const cs = sc.cases[st.caseIdx];
    const out = [];
    if (!sc.beam_available) out.push(h("p", { class: "hint" }, sc.beam_error ? `Beam not drawn: ${sc.beam_error}.` : "Beam not drawn: this design has no operating cases."));
    else if (err) out.push(h("p", { class: "err-text" }, "Beam: " + err));
    else if (!bm) out.push(h("p", { class: "hint" }, "Computing the beam…"));
    else {
      const pl = bm.planes[st.slice != null ? st.slice : 0];
      const width = (r) => { const n = r.length, w = r.slice(0, n / 2).map((v, k) => v + r[k + n / 2]); return [Math.min(...w), Math.max(...w)]; };
      const w3 = width(pl.r3), w10 = width(pl.r10);
      const span = (w) => Math.abs(w[1] - w[0]) < 0.02 * w[1] ? fmtLen((w[0] + w[1]) / 2) : `${fmtLen(w[0])} – ${fmtLen(w[1])}`;
      const offAim = Math.hypot(pl.c[0] - pl.aim[0], pl.c[1] - pl.aim[1]);
      out.push(h("div", { class: "kpis secondary" },
        kpi("Source power", fmtPower(bm.source_W), "", `${fmtPower(bm.p_horn_W)} into the horn`, "efficiency"),
        kpi("In band", fmt(cs.inband_pct, 1), "%", `recomputed here: ${fmt(bm.rect.inband_pct, 1)} %`, "rectenna_metric", "", "Saved design value, and the same rectenna cells scored with the beam shown here"),
        kpi("Peak density", fmtDensityN(pl.peak), "W/m²", bm.slant && bm.psi_deg ? `⟂ beam · horizontal ${fmtDensityN(pl.peak * Math.cos(bm.psi_deg * Math.PI / 180))} W/m²` : `beam-normal, at ${fmtLen(pl.z)}`, null, "",
          "Perpendicular to the beam axis, and on the horizontal plane through the same point (× cos ψ)"),
        kpi("−3 dB width", span(w3), "", `−10 dB: ${span(w10)}`, null, "smallv", "Full width of the outline through its centre, smallest and largest over azimuth"),
        kpi("Beam centre", fmtLen(offAim), "", "from the aim line at this plane", null, "smallv", "Half-power centroid of the cross-section against the straight line from the aperture centre to the rectenna centre")));
      out.push(h("p", { class: "hint" }, `Lateral sizes are true scale; the beam axis is drawn ${fmt(1 / c, 0)}× shorter (${fmtLen(1.25 * bm.R)} drawn as ${fmt(5, 0)} dish diameters). `,
        `Densities at the operating power with the saved loss budget (${fmt(bm.loss_dB, 2)} dB); the outlines are relative to each plane's own peak. `,
        `Not computed closer than ${fmtLen(bm.z_near)} (Fresnel region starts at 0.62√(D³/λ) = ${fmtLen(bm.z_fresnel)}). `,
        d.spec.multipath ? "The beam is drawn in free space; the rectenna colours include the ground reflection. " : "",
        bm.slant ? (show.level ? `The beam is drawn at its real angle, ${fmt(bm.psi_deg, 1)}° from vertical, with the ground and the rectenna level. `
                               : `Antenna frame: the beam is drawn straight up, so the level rectenna appears tilted by ψ = ${fmt(bm.psi_deg, 1)}°. `)
          + "Two sections at the slider: perpendicular to the beam axis (what the Fresnel solver computes) and on the horizontal plane through the same point (the footprint stretched by 1/cos ψ, density × cos ψ, as the level rectenna is scored; the small change of distance across the section is neglected)." : ""));
    }
    readout.replaceChildren(...out);
    notes.textContent = sc.notes && sc.notes.length ? "Note: " + sc.notes.join("; ") + "." : "";
  }
  rebuild(true);
  setMode(mode);
  loadBeam();
}
export const niceStep = (x) => Charts.niceCeil(x);
/* "Dish & site" view of the 3-D tab: the design's reflectors on a procedural az-el mount at true scale (a person and a
   40 ft container for scale), turning to follow the aircraft on a level circle around the site (range and slant are
   then constant, so one operating case holds the whole orbit). The dish is rotated so the COMPUTED beam axis
   (aperture power centre to the case's aim point) passes through the aircraft, tilted in the plane the design assumed
   (world up = (-sin psi, 0, cos psi) in the design frame, so the rectenna stays level). GO rays from the horn to the
   aperture, then flow lines that keep their share of the power inside the envelope (view3d.beam env: the radii
   holding 50 % and 75 % of the radiated power). Beyond 120 m the beam axis is drawn compressed; widths true scale.
   Perspective camera, painter's algorithm. Structure is representative only. */
function siteView(box, sc) {
  const A3 = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]], S3 = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const M3 = (a, s) => [a[0] * s, a[1] * s, a[2] * s], D3 = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const X3 = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const N3 = (a) => Math.hypot(a[0], a[1], a[2]), U3 = (a) => M3(a, 1 / (N3(a) || 1)), L3 = (a, b, t) => A3(a, M3(S3(b, a), t));
  const R2D = 180 / Math.PI, UP = [0, 0, 1];
  const EL = {}; for (const e of sc.elements) EL[e.role] = e;
  const main = EL.main, subE = EL.sub, feedE = EL.feed;
  const P = (e, i, j) => [e.x[i][j], e.y[i][j], e.z[i][j]];
  const NR = main.x.length, NA = main.x[0].length;
  const span = (e, k) => { const v = e[k].flat().filter(Number.isFinite); return Math.max(...v) - Math.min(...v); };
  const Dx = span(main, "x"), Dy = span(main, "y"), Dd = sc.dish_m || 2 * sc.ap_radius;
  const sk = Math.sqrt(Dx * Dy) / 35;               // structure sized for a 35 m dish, scaled by the projected size
  const cen = (e) => { let s = [0, 0, 0], n = 0; for (let i = 0; i < e.x.length; i++) for (let j = 0; j < e.x[0].length; j++) { s = A3(s, P(e, i, j)); n++; } return M3(s, 1 / n); };
  // outward (back) normal of the main reflector from its grid; the centre ring takes ring 1's mean
  const nrm = (i, j) => {
    const i0 = Math.max(0, i - 1), i1 = Math.min(NR - 1, i + 1);
    let n = U3(X3(S3(P(main, i1, j), P(main, i0, j)), S3(P(main, i, (j + 1) % NA), P(main, i, (j - 1 + NA) % NA))));
    if (D3(n, UP) > 0) n = M3(n, -1);
    return n;
  };
  const n1 = U3(Array.from({ length: NA }, (_, j) => nrm(1, j)).reduce(A3, [0, 0, 0]));
  const backN = (i, j) => i === 0 ? n1 : nrm(i, j);
  const depth = (rho) => (3.6 - 1.8 * rho) * sk;
  const SURF = [];
  for (const [e, col] of [[main, "main"], [subE, "sub"], [feedE, "feed"]]) {
    if (!e) continue;
    const nu = e.x.length, nv = e.x[0].length;
    for (let i = 0; i + 1 < nu; i++) for (let j = 0; j < (e.closed === false ? nv - 1 : nv); j++) {
      const j2 = (j + 1) % nv; SURF.push({ P: [P(e, i, j), P(e, i + 1, j), P(e, i + 1, j2), P(e, i, j2)], col });
    }
  }
  const RAYS = (sc.rays && sc.rays.length) ? sc.rays : feedE ? (() => {
    const f0 = cen(feedE), out = [];
    for (const i of [Math.round(NR / 3), Math.round(2 * NR / 3), NR - 2]) for (let k = 0; k < 8; k++) { const q = P(main, i, (k * NA / 8 | 0) % NA); out.push([f0, q, [q[0], q[1], sc.z_ap]]); }
    return out;
  })() : [];
  // ---- procedural structure in the design frame: [a, b, width m, colour key]
  const TR = [], mem = (a, b, w, col = "steel") => TR.push([a, b, w * sk, col]);
  const RINGS = [0, 1, 2, 3, 4].map(k => Math.round(k * (NR - 1) / 4)), SP = 12, sj = (k) => ((k % SP + SP) % SP) * NA / SP | 0;
  const front = (ri, k) => P(main, RINGS[ri], sj(k));
  const back = (ri, k) => A3(front(ri, k), M3(backN(RINGS[ri], sj(k)), depth(RINGS[ri] / (NR - 1))));
  for (let ri = 1; ri < RINGS.length; ri++) for (let k = 0; k < SP; k++) {
    const f0 = front(ri, k), b0 = back(ri, k);
    mem(f0, b0, 0.18, "steel2"); mem(back(ri - 1, k), b0, 0.3); mem(front(ri - 1, k), b0, 0.14, "steel2");
    mem(b0, back(ri, k + 1), 0.24); mem(f0, front(ri, k + 1), 0.14, "steel2");
    if (ri < RINGS.length - 1 || k % 2 === 0) mem(f0, back(ri, k + 1), 0.12, "steel2");
  }
  const C0 = front(0, 0), nC = backN(0, 0), PIV = A3(C0, M3(nC, depth(0) + 3.2 * sk)), T = 0.71 * Dy / 2;     // elevation bearings under the rim, across the offset plane
  const yv = [0, 1, 0], xa = U3(X3(yv, nC));
  for (const s of [-1, 1]) {
    const a0 = A3(PIV, M3(xa, sk)), a1 = A3(PIV, M3(xa, -sk));
    for (let k = 0; k < 6; k++) {
      const t0 = s * T * k / 6, t1 = s * T * (k + 1) / 6, p0 = A3(a0, M3(yv, t0)), p1 = A3(a0, M3(yv, t1)), q1 = A3(a1, M3(yv, t1));
      mem(p0, p1, 0.5); mem(A3(a1, M3(yv, t0)), q1, 0.5); mem(p0, q1, 0.22, "steel2"); mem(p1, q1, 0.22, "steel2");
    }
    const B = A3(PIV, M3(yv, s * T)), kk = s > 0 ? 3 : 9;
    for (const ri of [1, 2, 3]) for (const dk of [-1, 0, 1]) mem(B, back(ri, kk + dk), ri === 2 && dk === 0 ? 0.55 : 0.32);
  }
  for (const k of [0, 2, 4, 6, 8, 10]) mem(PIV, back(1, k), 0.32);
  mem(PIV, back(0, 0), 0.6);
  // sub support: offset types a box-truss arm from the rim nearest the sub; axisymmetric a quadripod
  const target = subE ? cen(subE) : feedE ? cen(feedE) : null;
  const offset = sc.ap_centre && Math.abs(sc.ap_centre[0]) > 0.05 * Dd;
  let CAB = null;
  if (target) {
    const up = U3(S3(target, cen(main))), lift = (p) => A3(p, M3(up, 0.9 * sk));
    const se = subE, ring = se ? (j) => lift(P(se, se.x.length - 1, ((j % se.x[0].length) + se.x[0].length) % se.x[0].length)) : null;
    const nS = se ? se.x[0].length : 4;
    const tops = se ? [ring(nS / 8 | 0), ring(7 * nS / 8 | 0), ring(5 * nS / 8 | 0), ring(3 * nS / 8 | 0)]
                    : [[1, 1], [1, -1], [-1, -1], [-1, 1]].map(([a, b]) => A3(target, [a * sk, b * sk, 0]));
    if (offset) {
      let kL = 0; for (let k = 0; k < SP; k++) if (N3(S3(front(4, k), target)) < N3(S3(front(4, kL), target))) kL = k;
      const base = [front(4, kL - 1), front(4, kL + 1), back(4, kL + 1), back(4, kL - 1)];
      const LV = 9, ARM = [];
      for (let l = 0; l <= LV; l++) ARM.push([0, 1, 2, 3].map(c => L3(base[c], tops[c], l / LV)));
      for (let l = 0; l <= LV; l++) for (let c = 0; c < 4; c++) {
        const a = ARM[l][c], b = ARM[l][(c + 1) % 4];
        mem(a, b, l === LV ? 0.3 : 0.18, "steel2");
        if (l < LV) { mem(a, ARM[l + 1][c], 0.42); mem(l % 2 ? a : b, l % 2 ? ARM[l + 1][(c + 1) % 4] : ARM[l + 1][c], 0.14, "steel2"); }
      }
      CAB = { arm: ARM };
    } else for (let q = 0; q < 4; q++) { mem(front(4, 3 * q), tops[q], 0.45); mem(front(4, 3 * q + 1), tops[q], 0.2, "steel2"); }
    if (se) for (const t of tops) mem(t, A3(target, M3(up, 0.5 * sk)), 0.16, "steel2");
  }
  // raised horn on an axisymmetric dish: a four-leg tower from the hub ring to the horn throat
  if (feedE && !offset) {
    const throat = P(feedE, 0, 0);
    if (D3(S3(throat, P(main, 0, 0)), n1) < -0.08 * Dd) {
      const r0 = Math.max(1, RINGS[1] / 2 | 0), legs = [0, 1, 2, 3].map(q => P(main, r0, sj(3 * q))), top = [0, 1, 2, 3].map(q => L3(throat, legs[q], 0.04));
      for (let q = 0; q < 4; q++) { mem(legs[q], top[q], 0.3); mem(top[q], top[(q + 1) % 4], 0.14, "steel2"); mem(legs[q], top[(q + 1) % 4], 0.1, "steel2"); }
    }
  }
  // horn cabin around the feed horn, braced to the arm level nearest it
  const CABQ = [];
  if (feedE && offset) {
    const throat = P(feedE, 0, 0), mouth = P(feedE, feedE.x.length - 1, 0), hAx = U3(S3(mouth, throat)), hU = U3(X3(hAx, yv));
    const cc = S3(throat, M3(hAx, 1.3 * sk));
    CABQ.push(...boxQ(cc, hAx, hU, yv, 1.2 * sk, 0.9 * sk, 0.9 * sk));
    if (CAB) { const A = CAB.arm, l = A.reduce((b, L, i) => N3(S3(L[0], cc)) < N3(S3(A[b][0], cc)) ? i : b, 0); for (const c of A[l]) mem(cc, c, 0.2, "steel2"); }
  }
  function boxQ(c, ex, ey, ez, hx, hy, hz) {
    const Q = (a, b, d) => A3(A3(A3(c, M3(ex, a * hx)), M3(ey, b * hy)), M3(ez, d * hz));
    return [[[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1]], [[-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], [[-1, -1, -1], [1, -1, -1], [1, -1, 1], [-1, -1, 1]],
            [[-1, 1, -1], [1, 1, -1], [1, 1, 1], [-1, 1, 1]], [[-1, -1, -1], [-1, 1, -1], [-1, 1, 1], [-1, -1, 1]], [[1, -1, -1], [1, 1, -1], [1, 1, 1], [1, -1, 1]]].map(f => f.map(s => Q(...s)));
  }
  const cyl = (c, r, hgt, n, cap) => { const q = []; for (let k = 0; k < n; k++) { const a0 = 2 * Math.PI * k / n, a1 = 2 * Math.PI * (k + 1) / n, p = (a, z) => [c[0] + r * Math.cos(a), c[1] + r * Math.sin(a), c[2] + z];
    q.push([p(a0, 0), p(a1, 0), p(a1, hgt), p(a0, hgt)]); if (cap) q.push([[c[0], c[1], c[2] + hgt], p(a0, hgt), p(a1, hgt), [c[0], c[1], c[2] + hgt]]); } return q; };
  const person = (x, y) => { const X = [1, 0, 0], Y = [0, 1, 0], Z = [0, 0, 1];
    return [].concat(boxQ([x - 0.12, y, 0.43], X, Y, Z, 0.08, 0.09, 0.43), boxQ([x + 0.12, y, 0.43], X, Y, Z, 0.08, 0.09, 0.43), boxQ([x, y, 1.18], X, Y, Z, 0.22, 0.12, 0.33),
      boxQ([x - 0.3, y, 1.15], X, Y, Z, 0.06, 0.06, 0.3), boxQ([x + 0.3, y, 1.15], X, Y, Z, 0.06, 0.06, 0.3), boxQ([x, y, 1.66], X, Y, Z, 0.11, 0.11, 0.13)); };
  const Rt = Math.hypot(T, 9 * sk), PERS = [-(Rt + 4.5), 0.4 * Rt], CONT = [-(Rt + 14), -0.5 * Rt];

  // ---- pointing
  function frameFor(b) {
    let Hh = S3(b, M3(UP, D3(b, UP))); Hh = N3(Hh) < 1e-6 ? [1, 0, 0] : U3(Hh);
    const c = D3(b, UP), s = Math.sqrt(Math.max(0, 1 - c * c)), x = S3(M3(Hh, c), M3(UP, s));
    return { x, y: X3(b, x), z: b, H: Hh };
  }
  const toW = (M, v) => A3(A3(M3(M.x, v[0]), M3(M.y, v[1])), M3(M.z, v[2]));
  function rotTo(M, from, to) {
    const k = X3(from, to), s = N3(k), c = D3(from, to); if (s < 1e-12) return M;
    const u = M3(k, 1 / s), th = Math.atan2(s, c);
    const R = (v) => A3(A3(M3(v, Math.cos(th)), M3(X3(u, v), Math.sin(th))), M3(u, D3(u, v) * (1 - Math.cos(th))));
    return { x: R(M.x), y: R(M.y), z: R(M.z), H: M.H };
  }
  let hEl = 16 * sk;
  {
    const pts = SURF.flatMap(q => q.P).concat(TR.flatMap(m => [m[0], m[1]])), psMax = sc.cases.some(c => c.incidence_deg != null) ? Math.max(30, ...sc.cases.map(c => c.incidence_deg || 0)) : 0;
    let need = 0;
    for (let ps = 0; ps <= psMax; ps += 2.5) { const M = frameFor([Math.sin(ps / R2D), 0, Math.cos(ps / R2D)]); for (const p of pts) need = Math.max(need, -toW(M, S3(p, PIV))[2]); }
    hEl = Math.max(Math.ceil(need + 3 * sk), Math.round(16 * sk));
  }
  const E = [0, 0, hEl], dW = (M, p) => A3(E, toW(M, S3(p, PIV)));

  // ---- camera, renderer, animation
  const cv = h("canvas", { class: "viewer3d site3d", tabindex: 0, role: "img", "aria-label": "Dish on its mount tracking the aircraft, with the GO rays and the beam envelope. Drag to rotate, shift-drag to pan, scroll to zoom." });
  const plan = h("canvas", { class: "site-plan", "aria-hidden": "true" });
  const wrap = h("div", { class: "site-wrap" }, cv, plan);
  box.replaceChildren(wrap, h("div", { class: "hint", style: { textAlign: "right", margin: "4px 0 0" } }, "drag to rotate · shift-drag to pan · scroll to zoom"));
  const OPT = (() => { const all = [main, subE, feedE].filter(Boolean).flatMap(e => e.x.flatMap((r, i) => r.map((_, j) => P(e, i, j)))),
    lo = [0, 1, 2].map(k => Math.min(...all.map(p => p[k]))), hi = [0, 1, 2].map(k => Math.max(...all.map(p => p[k])));
    return { c: M3(A3(lo, hi), 0.5), diag: N3(S3(hi, lo)) }; })();
  const CAMS = { dish: { yaw: -35, pitch: 16, dist: Math.max(150, 2.4 * OPT.diag / sk), tgt: [0, 0, 22], follow: false }, optics: { yaw: 0, pitch: 4, dist: 1.6 * OPT.diag / sk, follow: "optics" },
                 eye: { yaw: 118, pitch: -17, dist: 56, tgt: [0, 0, 18], follow: false }, link: { yaw: 0, pitch: 6, dist: 950, follow: "link" },
                 top: { yaw: 0, pitch: 88, dist: 210, tgt: [0, 0, 0], follow: false } };
  const cam = { yawOff: 0 };
  const setCam = (k) => { const c = CAMS[k]; Object.assign(cam, c, { tgt: c.tgt ? c.tgt.map(v => v * sk) : [0, 0, 0], dist: c.dist * sk, yawOff: 0, key: k }); };
  setCam("dish");
  const st = { t: 30, speed: 5, playing: !matchMedia("(prefers-reduced-motion: reduce)").matches, last: performance.now(), prev: null, raf: 0,
               show: { rays: true, env: true, truss: true, slice: true, hslice: true }, bm: null, plane: null };
  const ORB_V = 60, Zt = 120 * sk, Smax = 560 * sk;
  let COL = {};
  const readCols = () => {
    const c = (v) => parseColor(cssVar(v));
    COL = { main: c("--series-1"), sub: c("--series-2"), feed: c("--series-7"), steel: c("--text-secondary"), steel2: c("--text-muted"), concrete: c("--axis"),
            ground: c("--surface-2"), grid: c("--grid"), sky: c("--surface-1"), ray: c("--series-4"), env: c("--series-4"), ink: c("--text-primary"), muted: c("--text-muted"),
            person: c("--series-1"), container: c("--series-8"), lo: c("--band-below"), inb: c("--band-in"), hi: c("--band-above"), seq: seqStops() };
  };
  readCols();
  const ctx = cv.getContext("2d"), pctx = plan.getContext("2d");
  let W = 0, H = 0, dpr = 1;
  const resize = () => { dpr = window.devicePixelRatio || 1; W = cv.clientWidth; H = cv.clientHeight; cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
    plan.width = Math.round(plan.clientWidth * dpr); plan.height = Math.round(plan.clientHeight * dpr); };
  const ro = new ResizeObserver(resize); ro.observe(cv); resize();

  function prep(bm) {
    if (bm._site) return bm._site;
    const pr = bm.env.map(e => ({ z: e.z, c: e.c, a: e.p50, b: e.p75 })), R = bm.R, ap = bm.aperture, NAZ = pr[0].a.length;
    const vd = U3([bm.aim[0] - ap[0], bm.aim[1] - ap[1], R]), k = Math.min(1, (Smax - Zt) / Math.max(1e-9, R - Zt));
    const s = (z) => z <= Zt ? z : Zt + (z - Zt) * k;
    const at = (z) => { let i = 0; while (i < pr.length - 2 && pr[i + 1].z < z) i++; const A = pr[i], B = pr[i + 1], t = Math.max(0, Math.min(1, (z - A.z) / (B.z - A.z)));
      const mx = (u, v) => u.map((x, n) => x + (v[n] - x) * t); return { c: mx(A.c, B.c), a: mx(A.a, B.a), b: mx(A.b, B.b) }; };
    const zMax = Math.min(pr[pr.length - 1].z, 1.06 * R);
    const zs = [0, 10, 25, 50, 80, Zt].map(v => v * (v === Zt ? 1 : sk)).concat(pr.filter(p => p.z > Zt && p.z < zMax).map(p => p.z), [zMax]);
    const rw = (arr, ph) => { ph = ((ph % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI); const f = ph / (2 * Math.PI) * NAZ, i = Math.floor(f), t = f - i; return arr[i % NAZ] * (1 - t) + arr[(i + 1) % NAZ] * t; };
    return (bm._site = { pr, vd, s, at, zs, rw, k, zMax });
  }
  function aircraft(bm, t) {
    const ps = bm.psi_deg / R2D, rH = bm.R * Math.sin(ps), hh = bm.R * Math.cos(ps), a = rH > 1 ? ORB_V / rH * t : 0;
    return { dir: U3([rH * Math.cos(a), rH * Math.sin(a), hh]), vel: [-Math.sin(a), Math.cos(a), 0] };
  }
  function pose(bm, ac) {
    const pp = prep(bm), A0d = [bm.aperture[0], bm.aperture[1], sc.z_ap];
    let A0 = E, M = null;
    M = frameFor(ac.dir); M = rotTo(M, toW(M, pp.vd), ac.dir); A0 = dW(M, A0d);
    ac.p = A3(A0, M3(ac.dir, bm.R));
    return { M, A0 };
  }

  function render(now) {
    const bm = st.bm;
    const B0 = (() => { const Y = (cam.yaw + cam.yawOff) / R2D, Pp = cam.pitch / R2D, fwd = [Math.cos(Pp) * Math.sin(Y), Math.cos(Pp) * Math.cos(Y), -Math.sin(Pp)];
      return { fwd }; })();
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = `rgb(${COL.sky})`; ctx.fillRect(0, 0, W, H);
    if (!bm) { ctx.fillStyle = `rgb(${COL.muted})`; ctx.font = "13px " + cssVar("--sans"); ctx.fillText("Computing the beam…", 16, 24); return null; }
    const pp = prep(bm), ac = aircraft(bm, st.t), ps = pose(bm, ac), M = ps.M;
    const beamW = toW(M, pp.vd), az = (Math.atan2(beamW[0], beamW[1]) * R2D + 360) % 360, launch = Math.acos(Math.min(1, Math.max(-1, beamW[2]))) * R2D;
    const azC = (z) => { const o = pp.at(z); return [o.c[0] - bm.aperture[0], o.c[1] - bm.aperture[1]]; };
    const bP = (z, dx, dy) => A3(ps.A0, toW(M, [dx, dy, pp.s(z)]));
    if (cam.follow === "optics") { cam.tgt = dW(M, OPT.c); cam.yaw = Math.atan2(M.y[0], M.y[1]) * R2D + 180; }
    if (cam.follow === "link") { cam.tgt = A3(bP(bm.R * 0.5, 0, 0), [0, 0, -40 * sk]); cam.yaw = Math.atan2(M.y[0], M.y[1]) * R2D + 180; }
    const Y = (cam.yaw + cam.yawOff) / R2D, Pp = cam.pitch / R2D, fwd = [Math.cos(Pp) * Math.sin(Y), Math.cos(Pp) * Math.cos(Y), -Math.sin(Pp)];
    const eye = S3(cam.tgt, M3(fwd, cam.dist)), right = U3(X3(fwd, UP)), upv = X3(right, fwd), f = (H / 2) / Math.tan(20 / R2D);
    const proj = (p) => { const d = S3(p, eye), z = D3(d, fwd); if (z < 0.5) return null; return [W / 2 + f * D3(d, right) / z, H / 2 - f * D3(d, upv) / z, z]; };
    void B0;
    const G = 200 * sk, gq = [[-G, -G, 0], [G, -G, 0], [G, G, 0], [-G, G, 0]].map(proj);
    if (gq.every(Boolean)) { ctx.fillStyle = `rgb(${COL.ground})`; ctx.beginPath(); gq.forEach((p, k) => k ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1])); ctx.fill(); }
    ctx.strokeStyle = `rgb(${COL.grid})`; ctx.lineWidth = 1;
    const gs = 10 * Math.max(1, Math.round(sk));
    for (let k = -G; k <= G + 1e-6; k += gs) for (const sg of [[[k, -G, 0], [k, G, 0]], [[-G, k, 0], [G, k, 0]]]) { const a = proj(sg[0]), b = proj(sg[1]); if (a && b) { ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]); ctx.stroke(); } }
    const items = [], L = U3([0.4, -0.5, 0.75]);
    const quad = (Pw, col, alpha = 1, shade = true) => { const s = Pw.map(proj); if (s.some(x => !x)) return; let k = 1;
      if (shade) { const n = U3(X3(S3(Pw[2], Pw[0]), S3(Pw[3], Pw[1]))); k = 0.55 + 0.45 * Math.abs(D3(n, L)); }
      items.push({ t: 0, s, d: (s[0][2] + s[1][2] + s[2][2] + s[3][2]) / 4, col, alpha, k }); };
    const line = (a, b, wm, col, alpha = 1, minPx = 0.6) => { const p = proj(a), q = proj(b); if (!p || !q) return; const zm = (p[2] + q[2]) / 2; items.push({ t: 1, s: [p, q], d: zm, col, alpha, w: Math.max(minPx, wm * f / zm) }); };
    const dot = (a, rm, col) => { const p = proj(a); if (p) items.push({ t: 2, s: [p], d: p[2] - 0.5, col, alpha: 1, r: Math.max(0.8, Math.min(3.2, rm * f / p[2])) }); };
    // base (fixed) and alidade (turns in azimuth)
    const Hh = M.H, Yw = U3(X3(UP, Hh)), elW = toW(M, [0, 1, 0]), sgn = D3(elW, Yw) >= 0 ? 1 : -1, hb = 1.4 * sk;
    for (const r of [Rt + 1.2 * sk, Rt - 1.2 * sk]) for (const q of cyl([0, 0, 0], r, hb, 36, false)) quad(q, COL.concrete);
    for (let k = 0; k < 36; k++) { const a0 = 2 * Math.PI * k / 36, a1 = 2 * Math.PI * (k + 1) / 36, p = (r, a) => [r * Math.cos(a), r * Math.sin(a), hb];
      quad([p(Rt - 1.2 * sk, a0), p(Rt + 1.2 * sk, a0), p(Rt + 1.2 * sk, a1), p(Rt - 1.2 * sk, a1)], COL.concrete); }
    for (const q of cyl([0, 0, 0], 2.2 * sk, 2.2 * sk, 16, true)) quad(q, COL.concrete);
    if (st.show.truss) {
      const feet = [];
      for (const s of [-1, 1]) {
        const brg = A3(E, M3(Yw, s * T * sgn)), z0 = [0, 0, 2.4 * sk];
        const fA = A3(z0, A3(M3(Yw, s * T * sgn), M3(Hh, 9 * sk))), fB = A3(z0, A3(M3(Yw, s * T * sgn), M3(Hh, -9 * sk)));
        feet.push(fA, fB);
        const nL = Math.max(3, Math.round((hEl - 2.4 * sk) / (5 * sk)));
        let pa = fA, pb = fB;
        for (let l = 1; l <= nL; l++) { const qa = L3(fA, brg, l / nL), qb = L3(fB, brg, l / nL);
          line(pa, qa, 0.9 * sk, COL.steel); line(pb, qb, 0.9 * sk, COL.steel); if (l < nL) line(qa, qb, 0.35 * sk, COL.steel2); line(l % 2 ? pa : pb, l % 2 ? qb : qa, 0.25 * sk, COL.steel2); pa = qa; pb = qb; }
        for (const q of boxQ(brg, Hh, Yw, UP, 1.3 * sk, 1.3 * sk, 1.1 * sk)) quad(q, COL.steel);
        for (const ft of [fA, fB]) for (const q of boxQ(S3(ft, [0, 0, 0.6 * sk]), Hh, Yw, UP, 1.6 * sk, sk, 0.6 * sk)) quad(q, COL.steel);
      }
      for (const [a, b, w] of [[0, 2, 0.7], [1, 3, 0.7], [0, 3, 0.3], [1, 2, 0.3], [0, 1, 0.7], [2, 3, 0.7]]) line(feet[a], feet[b], w * sk, w > 0.5 ? COL.steel : COL.steel2);
    }
    for (const q of person(...PERS)) quad(q, COL.person);
    if (Dd >= 10) for (const q of boxQ([CONT[0], CONT[1], 1.295], [1, 0, 0], [0, 1, 0], [0, 0, 1], 6.095, 1.22, 1.295)) quad(q, COL.container);
    // antenna
    for (const q of SURF) quad(q.P.map(p => dW(M, p)), COL[q.col], q.col === "main" ? 0.93 : 1);
    for (const q of CABQ) quad(q.map(p => dW(M, p)), COL.feed);
    if (st.show.truss) for (const [a, b, w, col] of TR) line(dW(M, a), dW(M, b), w, COL[col]);
    // rays: horn -> (sub ->) main -> aperture plane, then flow lines inside the envelope
    if (st.show.rays) {
      const phase = now / 1000 * 0.9, v = 26 * sk * Math.sqrt(st.speed);
      RAYS.forEach((ray, r) => {
        const last = ray[ray.length - 2], pts = ray.slice(0, -1).concat([[last[0], last[1], sc.z_ap]]).map(p => dW(M, p));
        const o = [last[0] - bm.aperture[0], last[1] - bm.aperture[1]], ph = Math.atan2(o[1], o[0]), rel = Math.hypot(o[0], o[1]) / pp.rw(pp.pr[0].b, ph);
        const flow = pp.zs.slice(1).map(z => { const ol = pp.at(z), rb = pp.rw(ol.b, ph), cc = azC(z); return bP(z, cc[0] + rel * rb * Math.cos(ph), cc[1] + rel * rb * Math.sin(ph)); });
        const path = pts.concat(flow), nOpt = pts.length - 1;
        for (let k = 0; k + 1 < path.length; k++) line(path[k], path[k + 1], 0.06 * sk, COL.ray, k < nOpt ? 0.95 : 0.55, k < nOpt ? 1.2 : 0.8);
        const Ls = []; let tot = 0; for (let k = 0; k + 1 < path.length; k++) { const l = N3(S3(path[k + 1], path[k])); Ls.push(l); tot += l; }
        for (let s0 = (phase * v + r * 7.3 * sk) % (60 * sk); s0 < tot; s0 += 60 * sk) { let s = s0, k = 0; while (k < Ls.length - 1 && s > Ls[k]) { s -= Ls[k]; k++; } dot(L3(path[k], path[k + 1], Math.min(1, s / Ls[k])), 0.45 * sk, COL.ray); }
      });
    }
    if (st.show.env) {
      const nA = 24, ringAt = (z, key) => { const ol = pp.at(z), cc = azC(z); return Array.from({ length: nA }, (_, k) => { const ph = 2 * Math.PI * k / nA, r = pp.rw(ol[key], ph); return bP(z, cc[0] + r * Math.cos(ph), cc[1] + r * Math.sin(ph)); }); };
      for (const [key, al] of [["b", 0.09], ["a", 0.16]]) { let R0 = ringAt(0, key); for (let i = 1; i < pp.zs.length; i++) { const R1 = ringAt(pp.zs[i], key); for (let k = 0; k < nA; k++) quad([R0[k], R1[k], R1[(k + 1) % nA], R0[(k + 1) % nA]], COL.env, al, false); R0 = R1; } }
    }
    // cross-sections at the chosen plane: perpendicular to the beam axis, and on the level plane through the same point
    const pl = st.plane, tn = Math.tan(bm.psi_deg / R2D);
    if (pl && (st.show.slice || st.show.hslice)) {
      const [x0, y0, hs] = pl.grid, m = pl.map, n = m.length, zs = Math.min(pl.z, pp.zMax), axc = azC(zs);
      const ctrP = bP(zs, axc[0], axc[1]);
      const put = (fn, alpha) => { for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { const v = m[i][j] / 255; if (v < 0.01) continue;
        const x = x0 + i * hs - pl.c[0], y = y0 + j * hs - pl.c[1], t = 1 + Math.log10(v) / 2;
        quad([fn(x - hs / 2, y - hs / 2), fn(x + hs / 2, y - hs / 2), fn(x + hs / 2, y + hs / 2), fn(x - hs / 2, y + hs / 2)], parseColor(lerpColor(COL.seq, 0.15 + 0.85 * t)), alpha, false); } };
      if (st.show.slice) put((x, y) => A3(ctrP, toW(M, [x, y, 0])), 0.85);
      if (st.show.hslice && tn) put((x, y) => A3(ctrP, toW(M, [x, y, x * tn])), 0.6);
    }
    // aircraft: wing bins on the level plane at the drawn rectenna, coloured by the design's density
    const ac2 = A3(ps.A0, toW(M, [bm.aim[0] - bm.aperture[0], bm.aim[1] - bm.aperture[1], pp.s(bm.R)]));
    const ph = (bm.phi_deg || 0) / R2D, Yl = toW(M, [0, 1, 0]);
    const span = A3(M3(Hh, Math.cos(ph)), M3(Yl, Math.sin(ph))), chord = A3(M3(Yl, Math.cos(ph)), M3(Hh, -Math.sin(ph)));
    const wing = (u, v) => A3(ac2, A3(M3(chord, u), M3(span, v)));
    const [lo, hi] = bm.rect.band;
    for (const [u0, u1, v0, v1, S] of bm.rect.bins) quad([wing(u0, v0), wing(u1, v0), wing(u1, v1), wing(u0, v1)], S < lo ? COL.lo : S > hi ? COL.hi : COL.inb, 1, false);
    const fw = M3(chord, D3(chord, ac.vel) >= 0 ? 1 : -1);
    line(A3(ac2, M3(fw, -11 * sk)), A3(ac2, M3(fw, 12 * sk)), 1.4 * sk, COL.ink);
    items.sort((a, b) => b.d - a.d);
    for (const it of items) {
      ctx.globalAlpha = it.alpha;
      if (it.t === 0) { ctx.fillStyle = `rgb(${it.col.map(v => Math.round(v * it.k))})`; ctx.beginPath(); it.s.forEach((p, k) => k ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1])); ctx.closePath(); ctx.fill();
        if (it.alpha >= 0.9) { ctx.strokeStyle = ctx.fillStyle; ctx.lineWidth = 0.5; ctx.stroke(); } }
      else if (it.t === 1) { ctx.strokeStyle = `rgb(${it.col})`; ctx.lineWidth = it.w; ctx.lineCap = "round"; ctx.beginPath(); ctx.moveTo(it.s[0][0], it.s[0][1]); ctx.lineTo(it.s[1][0], it.s[1][1]); ctx.stroke(); }
      else { ctx.fillStyle = `rgb(${it.col})`; ctx.beginPath(); ctx.arc(it.s[0][0], it.s[0][1], it.r, 0, 2 * Math.PI); ctx.fill(); }
    }
    ctx.globalAlpha = 1;
    ctx.font = "12px " + cssVar("--sans");
    const lab = (p, t, col = COL.ink) => { const q = proj(p); if (!q || q[0] < -50 || q[0] > W + 50) return; ctx.fillStyle = `rgb(${col})`; ctx.fillText(t, q[0] + 6, q[1] - 4); };
    if (cam.dist < 400 * sk) {
      lab([PERS[0], PERS[1], 2.3], "person, 1.8 m"); if (Dd >= 10) lab([CONT[0], CONT[1], 3.3], "40 ft container"); lab(A3(E, M3(Yw, T + 2 * sk)), `elevation axis, ${fmt(hEl, 0)} m`);
      if (subE) lab(dW(M, A3(cen(subE), [0, 0, 1.5 * sk])), "subreflector");
      if (feedE) lab(dW(M, P(feedE, feedE.x.length - 1, 0)), "horn", COL.muted);
    }
    if (st.show.env) {
      lab(bP(Zt, 17 * sk, 0), `beyond ${fmt(Zt, 0)} m: distance drawn ×1/${fmt(1 / pp.k, 0)}`, COL.muted);
      for (const km of [1, 2, 5, 10, 15, 20]) if (km * 1e3 < bm.R * 0.97) { const cc = azC(km * 1e3); lab(bP(km * 1e3, cc[0] + pp.rw(pp.at(km * 1e3).b, 0) + 2 * sk, cc[1]), `${km} km`, COL.muted); }
    }
    lab(A3(ac2, M3(UP, 6 * sk)), `${bm.slant ? "aircraft" : "rectenna"} · ${fmtLen(bm.R)}`);
    // plan inset
    const w = plan.width / dpr, hp = plan.height / dpr, rH = Math.hypot(ac.p[0], ac.p[1]), ext = Math.max(rH, 100) * 1.3, kk = (w / 2 - 10) / ext, cx = w / 2, cy = hp / 2;
    pctx.setTransform(dpr, 0, 0, dpr, 0, 0); pctx.clearRect(0, 0, w, hp);
    pctx.strokeStyle = `rgb(${COL.muted})`; pctx.lineWidth = 1; pctx.setLineDash([3, 3]); pctx.beginPath(); pctx.arc(cx, cy, rH * kk, 0, 2 * Math.PI); pctx.stroke(); pctx.setLineDash([]);
    pctx.strokeStyle = `rgb(${COL.ray})`; pctx.lineWidth = 2; pctx.beginPath(); pctx.moveTo(cx, cy); pctx.lineTo(cx + ac.p[0] * kk, cy - ac.p[1] * kk); pctx.stroke();
    pctx.fillStyle = `rgb(${COL.ink})`; pctx.beginPath(); pctx.arc(cx, cy, 3, 0, 2 * Math.PI); pctx.fill();
    pctx.fillStyle = `rgb(${COL.ray})`; pctx.beginPath(); pctx.arc(cx + ac.p[0] * kk, cy - ac.p[1] * kk, 4, 0, 2 * Math.PI); pctx.fill();
    pctx.fillStyle = `rgb(${COL.muted})`; pctx.font = "11px " + cssVar("--sans"); pctx.textAlign = "center"; pctx.fillText("N", cx, 12); pctx.textAlign = "left"; pctx.fillText(`orbit r ${fmtLen(rH)}`, 6, hp - 6);
    return { az, launch, R: N3(S3(ac.p, ps.A0)) };
  }
  const out = { el: null, onFrame: null };
  function tick(now) {
    st.raf = 0;
    if (!cv.isConnected) { ro.disconnect(); return; }
    const dt = Math.min(0.1, (now - st.last) / 1000); st.last = now;
    const step = st.playing ? dt * st.speed : 0; st.t += step;
    const lk = render(now);
    if (lk && out.onFrame) { let azr = null; if (st.prev && step > 0) { let da = lk.az - st.prev.az; da -= 360 * Math.round(da / 360); azr = da / step; } if (step > 0 || !st.prev) st.prev = lk; out.onFrame(lk, azr); }
    st.raf = requestAnimationFrame(tick);
  }
  st.raf = requestAnimationFrame(tick);
  let drag = null;
  cv.addEventListener("pointerdown", (e) => { drag = { x: e.clientX, y: e.clientY, pan: e.shiftKey }; cv.setPointerCapture(e.pointerId); });
  cv.addEventListener("pointermove", (e) => { if (!drag) return; const dx = e.clientX - drag.x, dy = e.clientY - drag.y; drag.x = e.clientX; drag.y = e.clientY;
    if (drag.pan) { cam.follow = false; const Y = (cam.yaw + cam.yawOff) / R2D, Pp = cam.pitch / R2D, fwd = [Math.cos(Pp) * Math.sin(Y), Math.cos(Pp) * Math.cos(Y), -Math.sin(Pp)], r = U3(X3(fwd, UP)), u = X3(r, fwd), s = cam.dist / 600;
      cam.tgt = A3(cam.tgt, A3(M3(r, -dx * s), M3(u, dy * s))); }
    else { if (cam.follow) cam.yawOff += dx * 0.3; else cam.yaw += dx * 0.3; cam.pitch = Math.max(-30, Math.min(89, cam.pitch + dy * 0.3)); } });
  cv.addEventListener("pointerup", () => { drag = null; }); cv.addEventListener("pointercancel", () => { drag = null; });
  cv.addEventListener("wheel", (e) => { e.preventDefault(); cam.dist = Math.max(15 * sk, Math.min(3000 * sk, cam.dist * Math.exp(e.deltaY * 0.001))); }, { passive: false });
  cv.addEventListener("keydown", (e) => { const k = e.key;
    if (k === "ArrowLeft") cam.yawOff -= 5; else if (k === "ArrowRight") cam.yawOff += 5; else if (k === "ArrowUp") cam.pitch = Math.min(89, cam.pitch + 5); else if (k === "ArrowDown") cam.pitch = Math.max(-30, cam.pitch - 5);
    else if (k === "+" || k === "=") cam.dist /= 1.15; else if (k === "-") cam.dist *= 1.15; else if (k === " ") out.setPlaying(!st.playing); else return; e.preventDefault(); });
  Object.assign(out, {
    state: st, hEl, setCam, readCols,
    // Redraws the canvas at `scale` x its CSS size (for a print-quality PNG), saves it, then restores the normal size.
    async capture(scale, name) {
      dpr = scale; cv.width = Math.round(W * scale); cv.height = Math.round(H * scale);
      await new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)));
      const blob = await new Promise(r => cv.toBlob(r, "image/png"));
      resize();
      const a = document.createElement("a"); a.href = URL.createObjectURL(blob); a.download = name; a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 10000);
    },
    setBeam(bm, plane) { st.bm = bm; st.plane = plane; st.prev = null; },
    setPlane(plane) { st.plane = plane; },
    setPlaying(p) { st.playing = p; if (out.onPlay) out.onPlay(p); },
    stop() { if (st.raf) cancelAnimationFrame(st.raf); st.raf = 0; ro.disconnect(); },
  });
  return out;
}
/* Generic canvas 3-D renderer (painter's algorithm, orthographic camera; z up). set(prim, groups, tf, refit):
   prim = {quads: [{P: [4 xyz], fill: [r,g,b], alpha, shade, edge, top}], lines: [{pts, color, alpha, width, dash}],
   pts: [{p, color, label}], labels: [{p, text, color, align}]}; groups name point sets the fit buttons frame;
   tf maps every point before drawing. Drag: rotate · Shift+drag: pan · wheel (after a click): zoom · double-click: reset. */
function scene3d(box, aria) {     // V.el > 0: the camera is above (looks down)
  const V0 = { az: -55, el: 20, zoom: 1, px: 0, py: 0 }, V = Object.assign({}, V0);
  let prim = { quads: [], lines: [], pts: [], labels: [] }, groups = { all: [] }, tf = (p) => p, ctr = [0, 0, 0], span = 1, fitKey = "all", overlay = [];
  const cv = h("canvas", { class: "viewer3d", tabindex: 0, role: "img", "aria-label": aria + ". Drag to rotate, shift-drag to pan, click then scroll to zoom; arrow keys rotate, plus and minus zoom, 0 resets." });
  const hint = h("div", { class: "hint", style: { textAlign: "right", margin: "4px 0 0" } }, "drag to rotate · shift-drag to pan · click, then scroll to zoom · double-click to reset");
  box.replaceChildren(cv, hint);
  const proj = (q) => {
    const p = tf(q), a = V.az * Math.PI / 180, e = -V.el * Math.PI / 180, x = p[0] - ctr[0], y = p[1] - ctr[1], z = p[2] - ctr[2];
    const x1 = Math.cos(a) * x - Math.sin(a) * y, y1 = Math.sin(a) * x + Math.cos(a) * y;
    return [x1, z * Math.cos(e) - y1 * Math.sin(e), y1 * Math.cos(e) + z * Math.sin(e)];
  };
  function bounds(key) {
    const pts = (groups[key] && groups[key].length ? groups[key] : groups.all).map(tf);
    if (!pts.length) return null;
    const lo = [0, 1, 2].map(k => Math.min(...pts.map(p => p[k]))), hi = [0, 1, 2].map(k => Math.max(...pts.map(p => p[k])));
    return { ctr: lo.map((v, k) => (v + hi[k]) / 2), span: Math.max(1e-6, ...hi.map((v, k) => v - lo[k])) };
  }
  function fit(key) {
    fitKey = key || fitKey;
    const b = bounds(fitKey);
    if (!b) return;
    ctr = b.ctr; span = b.span;
    V.zoom = 1; V.px = 0; V.py = 0; draw();
  }
  let raf = 0;
  function draw() {
    cancelAnimationFrame(raf);
    raf = requestAnimationFrame(() => {
      if (!cv.isConnected) return;
      const W = Math.max(280, box.clientWidth - 2), Hh = Math.round(Math.min(620, Math.max(320, W * 0.62)));
      const x = sizeCanvas(cv, W, Hh);
      x.fillStyle = cssVar("--surface-2") || "#f4f4f4"; x.fillRect(0, 0, W, Hh);
      const sc = 0.86 * Math.min(W, Hh) / span * V.zoom, X = (q) => W / 2 + V.px + q[0] * sc, Y = (q) => Hh / 2 + V.py - q[1] * sc;
      const L = [0.35, 0.55, -0.76];
      const items = [];
      for (const q of prim.quads) {
        const s = q.P.map(proj);
        let shade = 1;
        if (q.shade) {
          const u = s[2].map((v, k) => v - s[0][k]), w = s[3].map((v, k) => v - s[1][k]);
          const n = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]], nn = Math.hypot(...n) || 1;
          shade = 0.55 + 0.45 * Math.abs((n[0] * L[0] + n[1] * L[1] + n[2] * L[2]) / nn);
        }
        items.push({ t: 0, s, d: (s[0][2] + s[1][2] + s[2][2] + s[3][2]) / 4 - (q.top || 0) * 1e-3 * span, q, shade });
      }
      for (const ln of prim.lines.concat(overlay)) {
        const s = ln.pts.map(proj);
        for (let k = 0; k + 1 < s.length; k++) items.push({ t: 1, s: [s[k], s[k + 1]], d: (s[k][2] + s[k + 1][2]) / 2 - 1e-4 * span, q: ln });
      }
      items.sort((a, b) => b.d - a.d);
      for (const it of items) {
        if (it.t === 0) {
          const q = it.q, c0 = q.fill.map(v => Math.round(v * it.shade));
          x.beginPath(); it.s.forEach((p, k) => k ? x.lineTo(X(p), Y(p)) : x.moveTo(X(p), Y(p))); x.closePath();
          x.globalAlpha = q.alpha; x.fillStyle = `rgb(${c0.join(",")})`; x.fill();
          if (q.edge !== false) { x.strokeStyle = `rgb(${c0.map(v => Math.round(v * 0.7)).join(",")})`; x.lineWidth = 0.5; x.stroke(); }
          else if (q.alpha >= 1) { x.strokeStyle = x.fillStyle; x.lineWidth = 0.6; x.stroke(); }    // hide hairline seams
        } else {
          const q = it.q; x.globalAlpha = q.alpha; x.strokeStyle = `rgb(${q.color.join(",")})`; x.lineWidth = q.width || 1; x.setLineDash(q.dash || []);
          x.beginPath(); x.moveTo(X(it.s[0]), Y(it.s[0])); x.lineTo(X(it.s[1]), Y(it.s[1])); x.stroke(); x.setLineDash([]);
        }
      }
      x.globalAlpha = 1;
      const font = cssVar("--sans") || "sans-serif";
      x.font = `12px ${font}`;
      for (const pt of prim.pts) { const p = proj(pt.p); x.fillStyle = `rgb(${pt.color.join(",")})`; x.beginPath(); x.arc(X(p), Y(p), 3.5, 0, 2 * Math.PI); x.fill(); x.fillText(" " + pt.label, X(p) + 4, Y(p) - 4); }
      x.font = `11px ${font}`;
      for (const lb of prim.labels) { const p = proj(lb.p); x.fillStyle = `rgb(${lb.color.join(",")})`; x.textAlign = lb.align || "left"; x.fillText(lb.text, X(p) + (lb.align === "right" ? -4 : 4), Y(p) + 4); }
      x.textAlign = "left";
      const o = [44, Hh - 40]; x.lineWidth = 1.6;
      const t0 = tf([0, 0, 0]);                                              // axis triad, bottom left (design frame)
      [["x", [1, 0, 0], "--series-8"], ["y", [0, 1, 0], "--series-6"], ["z", [0, 0, 1], "--series-1"]].forEach(([n, v, cl]) => {
        const az = V.az * Math.PI / 180, e = -V.el * Math.PI / 180, dv = tf(v).map((c0, k) => c0 - t0[k]);
        const x1 = Math.cos(az) * dv[0] - Math.sin(az) * dv[1], y1 = Math.sin(az) * dv[0] + Math.cos(az) * dv[1], p = [x1, dv[2] * Math.cos(e) - y1 * Math.sin(e)];
        x.strokeStyle = x.fillStyle = cssVar(cl); x.beginPath(); x.moveTo(o[0], o[1]); x.lineTo(o[0] + 26 * p[0], o[1] - 26 * p[1]); x.stroke(); x.fillText(n, o[0] + 31 * p[0] - 3, o[1] - 31 * p[1] + 4); });
    });
  }
  attachOrbitControls(cv, V, { draw, box, zoomMax: 200, onReset: () => { Object.assign(V, V0); fit("all"); } });
  return {
    set(p, g, t, refit) { prim = p; groups = g; tf = t || ((q) => q); if (refit) fit(); else draw(); },
    setView(v) { Object.assign(V, v); draw(); },
    fit,
    setOverlay(lines) { overlay = lines; draw(); },
    redraw: draw,
  };
}
