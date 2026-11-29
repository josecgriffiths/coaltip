// Unit tests for the website's significance rule. Run: node --test tests/
import { test } from "node:test";
import assert from "node:assert/strict";
import { significantChange, BIT, NODATA } from "../src/render.js";

const W = 30, H = 30;
const blank = () => ({ dod: { width: W, height: H, data: new Int16Array(W * H) }, masks: new Uint8Array(W * H).fill(BIT.tip) });
const put = (d, x0, y0, w, h, v) => { for (let y = y0; y < y0 + h; y++) for (let x = x0; x < x0 + w; x++) d.data[y * W + x] = v; };
const count = (sig, s) => sig.reduce((n, v) => n + (v === s), 0);

test("no change gives no detections", () => {
  const { dod, masks } = blank();
  assert.equal(count(significantChange(dod, masks, { threshold: 0.66, minPx: 4 }), 0), W * H);
});

test("threshold is inclusive at exactly the threshold and exclusive below it", () => {
  const { dod, masks } = blank();
  put(dod, 0, 0, 3, 3, -66);   // exactly -0.66 m
  put(dod, 10, 0, 3, 3, -65);  // just below threshold
  put(dod, 20, 0, 3, 3, 66);
  const sig = significantChange(dod, masks, { threshold: 0.66, minPx: 1 });
  assert.equal(count(sig, -1), 9);
  assert.equal(count(sig, 1), 9);
});

test("patches smaller than minPx are removed, patches at minPx are kept", () => {
  const { dod, masks } = blank();
  put(dod, 0, 0, 4, 5, -100);   // 20 px
  put(dod, 10, 10, 19, 1, -100); // 19 px
  const sig = significantChange(dod, masks, { threshold: 0.66, minPx: 20 });
  assert.equal(count(sig, -1), 20);
});

test("diagonal neighbours join a patch (8-connectivity)", () => {
  const { dod, masks } = blank();
  for (let i = 0; i < 5; i++) dod.data[i * W + i] = -100;
  assert.equal(count(significantChange(dod, masks, { threshold: 0.66, minPx: 5 }), -1), 5);
});

test("lowering and raising are separate patches and do not merge", () => {
  const { dod, masks } = blank();
  put(dod, 0, 0, 3, 3, -100); put(dod, 3, 0, 3, 3, 100);   // touching, opposite signs, 9 px each
  const sig = significantChange(dod, masks, { threshold: 0.66, minPx: 10 });
  assert.equal(count(sig, 0), W * H);
});

test("vegetation, survey edge, outside-tip and no-data pixels are never flagged", () => {
  const { dod, masks } = blank();
  put(dod, 0, 0, W, H, -300);
  for (let i = 0; i < W * H; i++) {
    const x = i % W;
    if (x < 5) masks[i] = BIT.tip | BIT.veg;
    else if (x < 10) masks[i] = BIT.tip | BIT.edge;
    else if (x < 15) masks[i] = BIT.stable;          // outside the tip
    else if (x < 20) dod.data[i] = NODATA;
    else if (x < 25) masks[i] = 255;                 // mask no-data
  }
  const sig = significantChange(dod, masks, { threshold: 0.66, minPx: 1 });
  for (let i = 0; i < W * H; i++) assert.equal(sig[i] !== 0, i % W >= 25, `pixel x=${i % W}`);
});

test("large values are not clipped or wrapped (int16 range)", () => {
  const { dod, masks } = blank();
  put(dod, 0, 0, 3, 3, -32000); put(dod, 10, 10, 3, 3, 32000);
  const sig = significantChange(dod, masks, { threshold: 0.66, minPx: 9 });
  assert.equal(count(sig, -1), 9); assert.equal(count(sig, 1), 9);
});

test("per-pixel level of detection: the same change passes on flat ground but not on steep ground", () => {
  const { dod, masks } = blank();
  put(dod, 0, 0, 30, 30, -80);                     // -0.80 m everywhere
  const lod = new Int16Array(W * H).fill(66);      // flat: 0.66 m
  for (let i = 0; i < W * H; i++) if (i % W >= 15) lod[i] = 95;   // steep half: 0.95 m
  const sig = significantChange(dod, masks, { lod, minPx: 1 });
  for (let i = 0; i < W * H; i++) assert.equal(sig[i], i % W < 15 ? -1 : 0);
});
