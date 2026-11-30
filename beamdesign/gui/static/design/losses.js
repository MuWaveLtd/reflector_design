/* design/losses.js */
import { confBadge, info } from "../eqref.js";
import { GROUND_LABEL } from "../specform.js";
import { CENTRE_FED, DUAL, isFan, ls } from "../state.js";
import { IC, h, svgIcon } from "../util/dom.js";
import { fmt, fmtLen, fmtPower, minus, prettyNodes, prettyText } from "../util/format.js";
import { LOSS_EQ } from "./hfss.js";
import { SERIES, backDensity, backDist, backDistanceFor, fmtDensityN } from "./overview.js";

export function tabLosses(c, d) {
  const lb = d.loss_budget;
  const g = h("div", { class: "grid g-7-5" });
  const p1 = h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Antenna loss budget", h("span", { class: "r hint" }, "Milligan-based items; excludes the feed line")));
  const ch = h("div"); p1.appendChild(ch);
  const items = lb ? lb.items.map(it => ({ label: it.item, value: it.loss_dB, sub: it.note, color: "var(--series-1)" })).sort((a, b) => b.value - a.value) : [];
  items.push({ label: "feed line (not in total)", value: d.performance.line_loss_dB, sub: "WR159 + circulators + polariser (your input)", color: "var(--axis)", divider: true });
  const p2 = h("div", { class: "panel" }, h("div", { class: "panel-title" }, "Totals"));
  p2.appendChild(h("dl", { class: "kv" },
    h("dt", null, "Antenna losses"), h("dd", null, h("b", null, fmt(d.performance.extra_antenna_loss_dB, 3) + " dB")),
    h("dt", null, "Feed line"), h("dd", null, fmt(d.performance.line_loss_dB, 2) + " dB"),
    h("dt", null, "Source → aperture"), h("dd", null, fmt(d.performance.extra_antenna_loss_dB + d.performance.line_loss_dB, 2) + " dB  (" +
      fmt(100 * Math.pow(10, -(d.performance.extra_antenna_loss_dB + d.performance.line_loss_dB) / 10), 1) + " % of the power)"),
    h("dt", null, "Aperture efficiency"), h("dd", null, fmt(d.performance.aperture_efficiency_pct, 1) + " % (includes spillover, taper, blockage)")));
  const coup = d.geometry && ("feed_coupling_from_sub_dB" in d.geometry ? d.geometry.feed_coupling_from_sub_dB : "feed_return_loss_from_sub_dB" in d.geometry ? -d.geometry.feed_return_loss_from_sub_dB : null);
  if (coup !== null && coup !== undefined)
    p2.appendChild(h("div", { class: "callout warn mt" }, svgIcon(IC.warn, 18), h("div", null, h("div", { class: "flex", style: { gap: "6px" } }, h("b", null, `Opposite-hand coupling from the sub vertex: ${minus(fmt(coup, 1))} dB`), info("mismatch")),
      h("div", null, `|Γ| = ${fmt(d.geometry.feed_reflection_gamma, 3)} (Eq. 8-30, an upper estimate). The returned wave is in the opposite CP sense, so in HFSS look at the mode-2/mode-1 coupling S(1:2,1:1), not only S11 of the driven mode.`))));
  g.append(p1, p2); c.appendChild(g);
  requestAnimationFrame(() => Charts.hbars(ch, { items, unit: "dB", fmt: v => v.toFixed(3), aria: "Loss budget" }));
  const p3 = h("div", { class: "panel mt" }, h("div", { class: "panel-title" }, "Basis of each item"));
  const tb = h("table", { class: "t" }, h("thead", null, h("tr", null, h("th", null, "Item"), h("th", { class: "n" }, "Loss (dB)"), h("th", null, "Basis"), h("th", null, "Ref"))),
    h("tbody", null, (lb ? lb.items : []).map(it => h("tr", null, h("td", null, it.item), h("td", { class: "n" }, fmt(it.loss_dB, 3)), h("td", null, prettyNodes(it.note)),
      h("td", { class: "ref" }, LOSS_EQ[it.item] ? h("span", { class: "flex gap-6 nowrap" }, info(LOSS_EQ[it.item]), confBadge(window.EQ[LOSS_EQ[it.item]].conf)) : h("span", { class: "hint" }, "nominal"))))));
  p3.appendChild(h("div", { class: "table-wrap" }, tb));
  if (!lb) p3.appendChild(h("p", { class: "hint" }, "This older file has no itemised budget; re-evaluate to compute one."));
  c.appendChild(p3);
  const po = d.po_check;
  if (po) {
    const pp = h("div", { class: "panel mt" }, h("div", { class: "panel-title" }, "Physical-optics check (vector PO, nominal focus)", info("granet")));
    if (po.skipped) pp.appendChild(h("p", { class: "hint m-0" }, prettyText(po.skipped) + "."));
    else {
      const kp = (k, v, u, sub) => h("div", { class: "kpi" }, h("div", { class: "k" }, k), h("div", { class: "v num fs-20" }, v, h("small", null, " " + u)), sub ? h("div", { class: "s" }, sub) : null);
      pp.appendChild(h("div", { class: "kpis" },
        kp("PO gain", fmt(po.po_gain_dBic, 2), "dBic", `GO ${fmt(po.go_gain_dBic, 2)} dBic`),
        kp("PO − GO", minus(fmt(po.po_minus_go_dB, 2)), "dB", po.table_8_4_charged_dB != null ? `budget charges ${fmt(po.table_8_4_charged_dB, 2)} dB (Table 8-4)` : null),
        kp("Cross-pol peak", minus(fmt(po.cross_pol_peak_dB, 1)), "dB", "opposite hand, re the co-polar peak"),
        po.first_sidelobe_dB != null ? kp("First sidelobe", minus(fmt(po.first_sidelobe_dB, 1)), "dB", null) : null));
      const cv = h("div");
      pp.appendChild(cv);
      const t = po.cuts.theta_deg, cols = { "0": SERIES[0], "45": SERIES[1], "90": SERIES[2] };
      const ser = [];
      for (const k of Object.keys(po.cuts.co_dBic)) {
        ser.push({ name: `co φ ${k}°`, color: cols[k] || SERIES[3], pts: t.map((x, i) => [x, po.cuts.co_dBic[k][i]]) });
        const xp = po.cuts.xp_dBic[k];
        if (xp.some(v => v > -100)) ser.push({ name: `cross φ ${k}°`, color: cols[k] || SERIES[3], dash: "4 3", pts: t.map((x, i) => [x, xp[i]]) });
      }
      const top = Math.ceil(po.po_gain_dBic / 10) * 10;
      requestAnimationFrame(() => Charts.line(cv, { height: 240, aria: "Physical-optics far-field cuts", legend: true, series: ser,
        x: { label: "angle from boresight (°)" }, y: { label: "gain (dBic)", min: top - 60, max: top } }));
      pp.appendChild(h("p", { class: "hint mb-0" }, prettyNodes(po.note + ` (${po.samples})`)));
    }
    c.appendChild(pp);
  }
  const br = d.back_radiation;
  if (br) {
    const bd = br.back_density_W_m2 || {}, bt = br.distance_to_m || {};
    const refIn = h("input", { class: "input num", type: "number", min: 0.001, step: "any", value: ls.get("bd-backref", 10), style: { width: "90px" }, "aria-label": "Reference power density (W/m²)" });
    const refOut = h("span", { class: "num" });
    const dRows = Object.entries(bd).map(([k, v]) => h("tr", { "data-v": typeof v === "number" ? v : "" }, h("td", null, "at " + k), h("td", { class: "n" }, backDensity(v))));
    const bChart = h("div", { class: "mt" });
    const drawBack = (S0) => {
      const D = br.near_zone_m || d.dish_diameter_m, rmax = Math.max(100, 3 * backDistanceFor(br, S0), 12 * D);
      const xs = []; for (let k = 0; k <= 60; k++) xs.push(+(0.5 * D * Math.pow(rmax / (0.5 * D), k / 60)).toPrecision(4));
      const dens = (r) => br.horn_power_W * Math.pow(10, br.back_gain_dBi / 10) / (4 * Math.PI * r * r);
      Charts.line(bChart, { height: 210, aria: "Back-lobe power density against distance behind the antenna", legend: true,
        series: [{ name: "far-field estimate (1/r²)", color: "var(--series-8)", marker: false, pts: xs.map(r => [r, dens(r)]) },
                 { name: `reference ${fmt(S0, S0 < 10 ? 1 : 0)} W/m²`, color: "var(--text-muted)", dash: "5 4", marker: false, pts: [[xs[0], S0], [xs[xs.length - 1], S0]] }],
        vlines: [{ x: D, label: "≈ D: near zone inside" }],
        x: { label: "distance behind the antenna (m)", fmt: (v) => fmtLen(v) }, tipX: (x) => `${fmtLen(x)} behind${x < D ? " (near zone: estimate not valid)" : ""}`,
        y: { label: "W/m² (log)", log: true, unit: "W/m²", tipFmt: (v) => fmtDensityN(v) } });
    };
    const updRef = () => { const S0 = +refIn.value; if (!(S0 > 0)) { refOut.textContent = "—"; return; } ls.set("bd-backref", S0);
      const r = backDistanceFor(br, S0); refOut.textContent = br.near_zone_m && r < br.near_zone_m ? `only within ≈ D (near zone, ${fmt(br.near_zone_m, 1)} m)` : `within ${fmt(r, r < 10 ? 2 : 1)} m behind`;
      refOut.className = "num" + (br.near_zone_m && r < br.near_zone_m ? "" : " miss");
      for (const tr of dRows) tr.classList.toggle("over", tr.dataset.v !== "" && +tr.dataset.v >= S0);
      if (bChart.isConnected) drawBack(S0); };
    refIn.addEventListener("input", updRef); updRef();
    requestAnimationFrame(() => { if (bChart.isConnected) drawBack(+refIn.value > 0 ? +refIn.value : 10); });
    c.appendChild(h("div", { class: "panel mt" }, h("div", { class: "panel-title" }, "Back radiation (behind the antenna)", info("back_radiation"),
      h("span", { class: "r hint" }, `at the largest horn power used, ${fmtPower(br.horn_power_W)}`)),
      h("div", { class: "grid g2" },
        h("dl", { class: "kv" },
          h("dt", null, "Front-to-back ratio"), h("dd", null, h("b", null, fmt(br.front_to_back_dB, 1) + " dB")),
          h("dt", null, "Back-lobe gain"), h("dd", null, minus(fmt(br.back_gain_dBi, 1)) + " dBi"),
          h("dt", null, "Rim term K"), h("dd", null, fmt(br.K_dB, 3) + " dB"),
          h("dt", null, "Horn input power"), h("dd", null, fmtPower(br.horn_power_W))),
        h("div", { class: "table-wrap" }, h("table", { class: "t" },
          h("thead", null, h("tr", null, h("th", null, "Behind the antenna"), h("th", { class: "n" }, "Power density"))),
          h("tbody", null, dRows,
            Object.entries(bt).map(([k, v]) => h("tr", null, h("td", null, `${k.replace("W/m2", "W/m²")} or more`),
              h("td", { class: typeof v === "number" && !(br.inside_near_zone || {})[k] ? "n" : "wrap" }, backDist(br, k, v)))))))),
      h("div", { class: "flex mt" }, h("label", { for: "back-ref" }, h("b", null, "Reference level")), Object.assign(refIn, { id: "back-ref" }), "W/m² →", refOut),
      h("p", { class: "hint", style: { margin: "4px 0 0" } }, "An adjustable reference, not a verdict: check the exposure limit that applies to you (for example ICNIRP 2020, general public, 2–300 GHz: 10 W/m² whole-body, averaged over 30 min). Densities closer than about D are inside the antenna's near zone, where this far-field estimate does not hold."),
      bChart,
      br.note ? h("p", { class: "hint mb-0" }, prettyNodes(br.note)) : null));
  }
  if (d.warnings && d.warnings.length) c.appendChild(h("p", { class: "hint mt" }, `${d.warnings.length} model note${d.warnings.length > 1 ? "s" : ""} / warning${d.warnings.length > 1 ? "s" : ""} for this design: see the `,
    h("a", { href: "#/design/" + encodeURIComponent(d.__id) + "/overview" }, "Overview"), "."));
  const p4 = h("div", { class: "panel mt" }, h("div", { class: "panel-title" }, "What to verify in HFSS"));
  p4.appendChild(h("ul", { style: { margin: 0, paddingLeft: "20px" } },
    DUAL.has(d.spec.antenna) ? h("li", null, "Gain with and without the subreflector-diffraction term: the difference against the budget line is the real diffraction loss (Table 8-4 is extrapolated or an upper bound for these small subs).") : null,
    CENTRE_FED.has(d.spec.antenna) ? h("li", null, "S11 and the opposite-hand coupling S(1:2,1:1) of the horn (Eq. 8-30 estimate of the sub-vertex reflection).") : null,
    d.spec.multipath ? h("li", null, `Ground reflection: include the ground (${GROUND_LABEL[d.spec.ground_type] || d.spec.ground_type}) as an infinite ground plane or image in HFSS, with the antenna ${fmt(d.spec.tx_height_m, 2)} m and the rectenna centre ${fmt(d.spec.rectenna_centre_height_m, 2)} m above it, and compare the fringes across the rectenna.`) : null,
    d.spec.antenna === "offset" || d.spec.antenna === "offset_fanbeam" ? h("li", null, "Position of the LHCP spot in y at long range (CP squint, Eq. 8-48).") : null,
    d.spec.horn_type === "dual_mode" && !isFan(d) ? h("li", null, "Dual-mode horn: tune the step ratio and phasing length for equal E- and H-plane beamwidths at the design frequency (Sec. 7-9).") : null,
    isFan(d) ? h("li", null, "Fan-beam: replace the idealised feed with the real feed's pattern and check the spot shape along and across the strip.") : null,
    br ? h("li", null, "Back lobe level behind the dish against the F/B estimate above (Eqs. 8-33/8-34).") : null,
    h("li", null, "Near-field power density against the maps in the Performance tab, using S = |E|²/(2·376.73).")));
  c.appendChild(p4);
}
// ---------- operating table
export const COLS = {
  range_m: ["Distance (m)", "Distance from the aperture plane"], dz_sub_mm: ["Sub shift (mm)", "Subreflector axial shift, + towards the target"],
  dz_feed_mm: ["Horn shift (mm)", "Horn axial shift, + towards the target"], horn_slide_mm: ["Horn slide (mm)", "Offset horn slide along its axis, + towards the dish"],
  sub_dx_mm: ["Sub Δx (mm)", "Subreflector translation in x"], sub_dz_mm: ["Sub Δz (mm)", "Subreflector translation in z"],
  virtual_slide_mm: ["Virtual slide (mm)", "Older designs only: virtual-focus shift of the point-source model (superseded by the exact sub trace)"],
  clear_of_beams: ["Clear of beams", "Moved subreflector, horn and feed line stay out of all ray bundles"],
  inband_pct: ["In band (%)", "Share of the rectenna area inside the target band"], source_W: ["Source (W)", "Set the amplifier to this"],
  horn_W: ["Horn input (W)", "Horn input power = total HFSS port power (half per mode)"], rectenna_W: ["Rectenna RF (W)", "RF power incident on the rectenna"],
  s_min: ["S min (W/m²)", "Lowest density on the rectenna"], s_max: ["S max (W/m²)", "Highest density on the rectenna"],
  beam_collection_pct: ["Horn → rectenna (%)", "Rectenna RF / horn input power (includes spillover, diffraction, mismatch and beam outside the rectenna)"],
  end_to_end_pct: ["End to end (%)", "Rectenna RF / source power"],
  nf_x_mm: ["NF x (mm)", "HFSS near-field rectangle centre x"], nf_y_mm: ["NF y (mm)", "HFSS near-field rectangle centre y"], nf_z_mm: ["NF z (mm)", "HFSS near-field rectangle centre z"],
  squint_walk_mm: ["Squint walk (mm)", "Sideways spot shift if the dish is not aimed"], inband_if_not_aimed_pct: ["In band, not aimed (%)", "Coverage without the squint aim correction"],
  feed_slide_mm: ["Feed slide (mm)", "Fan-beam feed slide along its axis, + towards the dish"],
  altitude_m: ["Altitude (m)", "Rectenna altitude on the transmitter-elevation datum"], ground_offset_m: ["Ground offset (m)", "Horizontal distance from the transmitter"],
  height_above_tx_m: ["Height above Tx (m)", "Rectenna altitude minus the transmitter elevation"], elevation_deg: ["Elevation (°)", "Beam elevation angle seen from the transmitter"],
  incidence_deg: ["Incidence ψ (°)", "Angle between the beam and the rectenna normal"], heading_deg: ["Heading (°)", "Rectenna height axis to the transmitter direction"],
  surface_factor: ["Surface factor", "Surface / beam-normal density: cos^(1+q) ψ × atmospheric loss (× ½ for a linear rectenna)"],
  tau: ["τ", "Goubau–Schwering beam-collection parameter √(A_t A_r cos ψ)/(λR)"], eta_max_pct: ["η max (%)", "Largest share of the radiated power any aperture could put on the rectenna, 1 − e^(−τ²)"],
  tau_floor_source_W: ["τ floor", "Least source power any aperture of this size could use for this case (W)"],
  least_source_W: ["Least (W)", "Robust settings: the knife-edge least source power of the same setting (no level error); Source is the robust power"],
  margin_dB: ["Margin (dB)", "Band width minus the spread of the narrowest window holding the target share: the level error the beam shape can absorb is ± half of it"],
  robust_ok: ["Robust OK", "The target holds for any ±δ dB level error at a power within the power limit"],
};
export const POWER_COLS = new Set(["source_W", "horn_W", "rectenna_W", "tau_floor_source_W", "least_source_W"]);
