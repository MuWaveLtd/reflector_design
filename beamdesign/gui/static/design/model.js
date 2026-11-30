/* design/model.js */
import { KM_SWITCH_M, caseLabel, fmtDist } from "../util/format.js";

export const isSlantD = (d) => (d.operating || []).some(r => r.altitude_m != null);
/* x axis for "vs distance" charts: slant range for slant designs, km beyond 10 km; idx maps a chart x back to its row */
export function distAxis(d, rowsIn) {
  const rows = rowsIn || d.operating || [];
  const slant = rows.some(r => r.altitude_m != null), km = rows.some(r => r.range_m > KM_SWITCH_M);
  const x = (r) => km ? r.range_m / 1000 : r.range_m;
  const idx = (xv) => rows.findIndex(r => x(r) === xv);
  return { slant, km, x, idx,
    axis: { label: `${slant ? "Slant range" : "Distance from aperture"} (${km ? "km" : "m"})`, unit: km ? "km" : "m" },
    tip: (xv) => { const r = rows[idx(xv)]; return !r ? `${+(+xv).toPrecision(6)} ${km ? "km" : "m"}` : slant ? `${caseLabel(r)} · slant ${fmtDist(r.range_m)}` : fmtDist(r.range_m); } };
}
/* the rectenna in a map's beam-plane coordinates. Slant rows carry its projected outline (footprint: X = height × cos ψ,
   Y = width at heading 0, rotated by the heading); range rows use the plain shape (x = width, y = height).
   Wing-panel rows also carry one outline per panel (panel_footprints); inside = on any panel. */
const inPoly = (poly, x, y) => { let c = false;
  for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
    const [xi, yi] = poly[i], [xj, yj] = poly[j];
    if ((yi > y) !== (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi) c = !c;
  }
  return c; };
export function planeRect(r, rect) {
  const polys = r && r.panel_footprints && r.panel_footprints.length ? r.panel_footprints.map(p => p.pts) : null;
  if (polys) {
    const all = polys.flat(), xs = all.map(p => p[0]), ys = all.map(p => p[1]);
    return { x0: Math.min(...xs), x1: Math.max(...xs), y0: Math.min(...ys), y1: Math.max(...ys), poly: null, polys,
      inside: (x, y) => polys.some(p => inPoly(p, x, y)) };
  }
  const poly = r && r.footprint && r.footprint.length > 2 ? r.footprint : null;
  if (poly) {
    const xs = poly.map(p => p[0]), ys = poly.map(p => p[1]);
    return { x0: Math.min(...xs), x1: Math.max(...xs), y0: Math.min(...ys), y1: Math.max(...ys), poly,
      inside: (x, y) => inPoly(poly, x, y) };
  }
  const hx = rect.w / 2, hy = rect.h / 2;
  return { x0: -hx, x1: hx, y0: -hy, y1: hy, poly: null,
    inside: rect.shape === "circle" ? (x, y) => x * x + y * y <= hx * hx * (1 + 1e-9) : (x, y) => Math.abs(x) <= hx + 1e-9 && Math.abs(y) <= hy + 1e-9 };
}
// Goubau-Schwering beam-collection ceiling (mirrors beamdesign/tau.py): least source power for dish D, worst case
const panelArea = (ps) => (ps || []).reduce((a, p) => a + (+p.area_m2 || 0), 0);
export function areaOf(sp) {
  const sh = sp.rectenna_shape || "square", w = sp.rectenna_side_m;
  return sh === "panels" ? panelArea(sp.rectenna_panels) : sh === "circle" ? Math.PI * w * w / 4 : sh === "rectangle" ? w * sp.rectenna_height_m : w * w;
}
/* the slant cases of a spec as {R, c = cos ψ}, one per case in Spec.cases(): the envelope (slant ranges x angles from
   vertical x headings; the heading changes neither R nor ψ) or altitudes x ground offsets */
export function slantCases(sp) {
  if (sp.slant_ranges_m) {
    const nH = sp.rectenna_headings_deg ? sp.rectenna_headings_deg.length : 1;
    return sp.slant_ranges_m.flatMap(R => (sp.slant_angles_deg || []).flatMap(a => Array.from({ length: nH }, () => ({ R, c: Math.cos(a * Math.PI / 180) }))));
  }
  return (sp.altitudes_m || []).flatMap(a => (sp.ground_offsets_m || []).map(x => { const dh = a - (sp.site_altitude_m || 0), R = Math.hypot(dh, x); return { R, c: dh / R }; }));
}
export const tauFloor = (sp, D) => {
  const lam = 2.99792458e8 / sp.freq_hz, At = Math.PI * D * D / 4;
  const A = areaOf(sp);
  // least power: the target share; best coverage: the whole rectenna (the target field is hidden then)
  const frac = sp.sizing_objective === "min_power" ? (sp.coverage_target_pct ?? 90) / 100 : 1, line = Math.pow(10, (sp.line_loss_db || 0) / 10);
  const cases = sp.geometry === "slant"
    ? slantCases(sp).map(({ R, c }) => ({ R, c, f: Math.pow(c, 1 + (sp.element_cos_exponent || 0)) * Math.pow(10, -(sp.atmos_zenith_loss_db || 0) / (10 * c)) }))
    : (sp.distances_m || []).map(R => ({ R, c: 1, f: 1 }));
  // a linear rectenna on the CP beam captures half the power (Case.factor in the backend, with or without a ground reflection)
  if (String(sp.rectenna_polarization || "").startsWith("linear")) for (const k of cases) k.f *= 0.5;
  let worst = NaN;
  for (const k of cases) {
    const tau = Math.sqrt(At * A * k.c) / (lam * k.R), eta = -Math.expm1(-tau * tau);
    const P = frac * sp.s_lo * A * k.c / k.f / eta * line;
    if (!(P <= worst)) worst = P;
  }
  return worst;
};
