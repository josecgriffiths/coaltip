// Runs the website's own significance rule (src/render.js) on raw arrays, for the Python test-suite.
// Usage: node significance_cli.mjs <dod.int16> <masks.uint8> <lod.int16> <width> <height> <minPx> <out.int8>
import { readFileSync, writeFileSync } from "node:fs";
import { significantChange } from "../src/render.js";
const [dodPath, maskPath, lodPath, w, h, minPx, out] = process.argv.slice(2);
const buf = readFileSync(dodPath);
const dod = { width: +w, height: +h, data: new Int16Array(buf.buffer, buf.byteOffset, buf.length / 2) };
const masks = new Uint8Array(readFileSync(maskPath));
const lb = readFileSync(lodPath);
const lod = new Int16Array(lb.buffer, lb.byteOffset, lb.length / 2);
const sig = significantChange(dod, masks, { lod, minPx: +minPx });
writeFileSync(out, Buffer.from(sig.buffer));
