/* Canvas helpers shared by the 3-D scene, the PyPO geometry viewer and the beam cross-section. */

const ORBIT_DEG_PER_PX = 0.4;        // rotation per pixel of pointer drag
const ELEVATION_LIMIT_DEG = 89;      // the camera never goes over the pole
const WHEEL_ZOOM_RATE = 0.0015;      // zoom factor exponent per wheel delta unit
const ZOOM_MIN = 0.2;
const KEY_TURN_DEG = 5, KEY_TURN_BIG_DEG = 15;   // arrow keys (with Shift)
const KEY_ZOOM = 1.2;                // + and - keys

/* Set the backing store of a canvas to w x h CSS pixels at the device pixel ratio (only when the size changed)
   and return its 2-D context with the transform set, so drawing code works in CSS pixels. */
export function sizeCanvas(cv, w, h) {
  const dpr = window.devicePixelRatio || 1, pw = Math.round(w * dpr), ph = Math.round(h * dpr);
  if (cv.width !== pw || cv.height !== ph) {
    cv.width = pw; cv.height = ph;
    cv.style.width = w + "px"; cv.style.height = h + "px";
  }
  const ctx = cv.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return ctx;
}

/* Orbit-camera controls on a canvas. V = {az, el, zoom, px, py} (degrees, zoom factor, pan in pixels) is changed in
   place; draw() redraws (callers coalesce with requestAnimationFrame); onReset() restores the default view.
   Drag: rotate | Shift+drag: pan | wheel (once the canvas has focus): zoom | double-click or 0: reset |
   arrows: rotate (Shift: faster) | + and -: zoom. Calls draw() also when the observed box is resized. */
export function attachOrbitControls(cv, V, { draw, onReset, zoomMax, box }) {
  let drag = null;
  cv.addEventListener("pointerdown", (e) => { drag = { x: e.clientX, y: e.clientY, pan: e.shiftKey }; cv.setPointerCapture(e.pointerId); cv.focus(); });
  cv.addEventListener("pointermove", (e) => {
    if (!drag) return;
    const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
    drag.x = e.clientX; drag.y = e.clientY;
    if (drag.pan) { V.px += dx; V.py += dy; }
    else { V.az -= dx * ORBIT_DEG_PER_PX; V.el = Math.max(-ELEVATION_LIMIT_DEG, Math.min(ELEVATION_LIMIT_DEG, V.el + dy * ORBIT_DEG_PER_PX)); }
    draw();
  });
  cv.addEventListener("pointerup", () => { drag = null; });
  cv.addEventListener("pointercancel", () => { drag = null; });
  cv.addEventListener("wheel", (e) => {
    if (document.activeElement !== cv) return;           // the page scrolls until the view is clicked
    e.preventDefault();
    V.zoom = Math.max(ZOOM_MIN, Math.min(zoomMax, V.zoom * Math.exp(-e.deltaY * WHEEL_ZOOM_RATE)));
    draw();
  }, { passive: false });
  cv.addEventListener("dblclick", onReset);
  cv.addEventListener("keydown", (e) => {
    const k = e.key, step = e.shiftKey ? KEY_TURN_BIG_DEG : KEY_TURN_DEG;
    if (k === "ArrowLeft") V.az += step;
    else if (k === "ArrowRight") V.az -= step;
    else if (k === "ArrowUp") V.el = Math.min(ELEVATION_LIMIT_DEG, V.el + step);
    else if (k === "ArrowDown") V.el = Math.max(-ELEVATION_LIMIT_DEG, V.el - step);
    else if (k === "+" || k === "=") V.zoom *= KEY_ZOOM;
    else if (k === "-") V.zoom /= KEY_ZOOM;
    else if (k === "0") { onReset(); e.preventDefault(); return; }
    else return;
    e.preventDefault();
    draw();
  });
  if (window.ResizeObserver) new ResizeObserver(() => draw()).observe(box);
}
