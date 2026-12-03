// Packs the app and its survey data into ONE html file that opens by double-clicking (no server needed).
// Usage: npm run build:single   ->   coaltip-change-viewer.html
import { readFileSync, writeFileSync, readdirSync } from "node:fs";
import { join, extname } from "node:path";

const root = new URL("..", import.meta.url).pathname.replace(/^\/([A-Za-z]:)/, "$1");
const dist = join(root, "dist-single");
const dataDir = join(root, "public", "data");
const out = process.argv[2] || join(root, "coaltip-change-viewer.html");

const types = { ".tif": "image/tiff", ".webp": "image/webp", ".json": "application/json", ".geojson": "application/geo+json" };
const dataUrl = (file) => `data:${types[extname(file)] || "application/octet-stream"};base64,${readFileSync(join(dataDir, file)).toString("base64")}`;

// swap every "data/..." path for an embedded data: URL, and put each comparison's metadata inside the index
const index = JSON.parse(readFileSync(join(dataDir, "index.json"), "utf8"));
const embed = (v) => (typeof v === "string" && v.startsWith("data/") ? dataUrl(v.slice(5)) : v);
const walk = (o) => {
  for (const [k, v] of Object.entries(o)) {
    if (v && typeof v === "object") walk(v);
    else o[k] = embed(v);
  }
};
for (const pair of index.pairs) {
  const meta = JSON.parse(readFileSync(join(dataDir, pair.meta.slice(5)), "utf8"));
  walk(meta.files);
  pair.metaData = meta;
}
index.tip = embed(index.tip);

let html = readFileSync(join(dist, "index.html"), "utf8");
const assets = readdirSync(join(dist, "assets"));
const js = assets.find((f) => f.endsWith(".js"));
const css = assets.find((f) => f.endsWith(".css"));
const jsText = readFileSync(join(dist, "assets", js), "utf8").replace(/<\/script/gi, "<\\/script");
const cssText = readFileSync(join(dist, "assets", css), "utf8");

html = html
  .replace(/<link rel="stylesheet"[^>]*href="[^"]*\.css"[^>]*>/, () => `<style>${cssText}</style>`)
  .replace(/<script type="module"[^>]*src="[^"]*\.js"[^>]*><\/script>/, () =>
    `<script>window.__COALTIP_INDEX__ = ${JSON.stringify(index)};</script>\n<script type="module">${jsText}</script>`);
writeFileSync(out, html);
console.log(`wrote ${out} (${(html.length / 1e6).toFixed(1)} MB)`);
