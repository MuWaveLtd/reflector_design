/* util/color.js */
export function lerpColor(stops, t) {
  t = Math.max(0, Math.min(1, t));
  const k = Math.min(stops.length - 2, Math.floor(t * (stops.length - 1)));
  const f = t * (stops.length - 1) - k;
  const a = stops[k], b = stops[k + 1];
  return `rgb(${Math.round(a[0] + (b[0] - a[0]) * f)},${Math.round(a[1] + (b[1] - a[1]) * f)},${Math.round(a[2] + (b[2] - a[2]) * f)})`;
}
const hexRgb = (hx) => [1, 3, 5].map(i => parseInt(hx.slice(i, i + 2), 16));
export function seqStops() {
  return ["--seq-100", "--seq-200", "--seq-300", "--seq-400", "--seq-500", "--seq-600", "--seq-700"]
    .map(cssVar).map(parseColor);
}
export function cssVar(n) { return getComputedStyle(document.documentElement).getPropertyValue(n).trim(); }
export function parseColor(c) {
  if (c.startsWith("#")) return hexRgb(c.length === 4 ? "#" + [...c.slice(1)].map(x => x + x).join("") : c);
  const m = c.match(/\d+(\.\d+)?/g); return m ? m.slice(0, 3).map(Number) : [128, 128, 128];
}
