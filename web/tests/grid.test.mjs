// Unit tests for the map grid lookup used by the hover readout (src/data.js).
import { test } from "node:test";
import assert from "node:assert/strict";
import proj4 from "proj4";
import { makeGrid } from "../src/data.js";

const P4 = "+proj=utm +zone=30 +datum=WGS84 +units=m +no_defs";
const toLL = (x, y) => proj4(P4, "EPSG:4326", [x, y]);
const meta = (t) => ({ proj4: P4, grid: { transform: t, width: 400, height: 300, res: 0.25 } });

test("north-up grid: pixel centres map back to the same pixel", () => {
  const g = makeGrid(meta([0.25, 0, 475800, 0, -0.25, 5730900]));
  for (const [c, r] of [[0, 0], [10, 20], [399, 299], [123, 45]]) {
    const [lng, lat] = toLL(475800 + (c + 0.5) * 0.25, 5730900 - (r + 0.5) * 0.25);
    assert.equal(g.index(lng, lat), r * 400 + c);
  }
});

test("slightly rotated grid (comparison drawn through another survey): exact inverse", () => {
  const th = (0.3 * Math.PI) / 180, s = 1.0002, res = 0.25;
  const a = res * s * Math.cos(th), b = -res * s * Math.sin(th), d = res * s * Math.sin(th), e = -res * s * Math.cos(th);
  const c = 475801.3, f = 5730898.7;
  const g = makeGrid(meta([a, b, c, d, e, f]));
  for (const [col, row] of [[0, 0], [10, 20], [399, 299], [250, 7]]) {
    const x = c + (col + 0.5) * a + (row + 0.5) * b, y = f + (col + 0.5) * d + (row + 0.5) * e;
    assert.equal(g.index(...toLL(x, y)), row * 400 + col);
    const [pc, pr] = g.toPixel(...toLL(x, y));
    assert.ok(Math.abs(pc - col - 0.5) < 1e-3 && Math.abs(pr - row - 0.5) < 1e-3);
  }
  assert.equal(g.index(...toLL(c - 50, f + 50)), -1);
});
