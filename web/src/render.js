// Change-map logic: which pixels count as significant change, and how they are coloured.
// The DoD raster is Int16 centimetres (March minus October); -32768 = no data.
// Mask bits: 1 stable ground, 2 vegetation (either survey), 4 tip, 8 survey edge band,
// 16 vegetation in the earlier survey, 32 vegetation in the later survey (labels only).

export const NODATA = -32768;
export const BIT = { stable: 1, veg: 2, tip: 4, edge: 8, vegRef: 16, vegTba: 32 };

/** Turn a canvas into an object URL for a MapLibre image source. */
export function canvasUrl(canvas) {
  return new Promise((resolve) => canvas.toBlob((b) => resolve(URL.createObjectURL(b)), "image/png"));
}

// ---- classed palette used on the public change map (stronger, easier to read than a smooth ramp) ----
// Each class: [lower bound in metres, colour]. Values beyond the last bound use the last colour.
export const CLASSES = {
  lower: [[1, "#fb7185"], [1.5, "#f43f5e"], [2, "#be123c"], [Infinity, "#881337"]],
  higher: [[1, "#26c6da"], [1.5, "#1e88e5"], [2, "#1a4fbf"], [Infinity, "#1a237e"]],
};
const rgb = (h) => [1, 3, 5].map((i) => parseInt(h.slice(i, i + 2), 16));
const CLASS_RGB = { lower: CLASSES.lower.map(([u, c]) => [u, rgb(c)]), higher: CLASSES.higher.map(([u, c]) => [u, rgb(c)]) };

/**
 * Decide which pixels count as significant change: inside the tip, not masked, at least as large as the
 * level of detection, and part of a patch of at least `minPx` touching pixels of the same sign.
 * The level of detection is either one number for every pixel (`threshold`, metres) or a per-pixel raster
 * (`lod`, Int16 centimetres, larger on steep ground). Returns Int8Array: -1 lower, +1 higher, 0 none.
 */
export function significantChange(dod, masks, { threshold, lod = null, minPx = 20 }) {
  const { width: W, height: H, data } = dod;
  const sign = new Int8Array(data.length);
  const fixed = threshold * 100;
  for (let i = 0; i < data.length; i++) {
    const v = data[i];
    const m = masks[i];
    if (v === NODATA || m === 255 || !(m & BIT.tip) || m & (BIT.veg | BIT.edge)) continue;
    const t = lod ? lod[i] : fixed;
    if (lod && t === NODATA) continue;
    if (v <= -t) sign[i] = -1;
    else if (v >= t) sign[i] = 1;
  }
  const seen = new Uint8Array(data.length), stack = new Int32Array(data.length), patch = [];
  for (let i = 0; i < data.length; i++) {
    if (!sign[i] || seen[i]) continue;
    const s = sign[i];
    let top = 0; stack[top++] = i; seen[i] = 1; patch.length = 0;
    while (top) {
      const k = stack[--top]; patch.push(k);
      const x = k % W, y = (k - x) / W;
      for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) {
        const nx = x + dx, ny = y + dy;
        if ((dx || dy) && nx >= 0 && ny >= 0 && nx < W && ny < H) {
          const n = ny * W + nx;
          if (!seen[n] && sign[n] === s) { seen[n] = 1; stack[top++] = n; }
        }
      }
    }
    if (patch.length < minPx) for (const k of patch) sign[k] = 0;
  }
  return sign;
}

/** Paint significant change in classes. Masked pixels inside the tip can be washed white. */
export function paintClasses(canvas, dod, masks, sig, { showLower = true, showRaised = true, washMasked = false }) {
  const { width, height, data } = dod;
  canvas.width = width;
  canvas.height = height;
  const ctx = canvas.getContext("2d");
  const img = ctx.createImageData(width, height);
  const px = img.data;
  for (let i = 0; i < data.length; i++) {
    const o = i * 4;
    if (washMasked && masks[i] !== 255 && masks[i] & BIT.tip && masks[i] & (BIT.veg | BIT.edge) && data[i] !== NODATA) {
      px[o] = px[o + 1] = px[o + 2] = 248; px[o + 3] = 150;
      continue;
    }
    const s = sig[i];
    if (!s || (s < 0 && !showLower) || (s > 0 && !showRaised)) continue;
    const a = Math.abs(data[i] / 100);
    const arm = s < 0 ? CLASS_RGB.lower : CLASS_RGB.higher;
    const c = (arm.find(([upper]) => a < upper) || arm[arm.length - 1])[1];
    px[o] = c[0]; px[o + 1] = c[1]; px[o + 2] = c[2]; px[o + 3] = 255;
  }
  ctx.putImageData(img, 0, 0);
  return canvas;
}
