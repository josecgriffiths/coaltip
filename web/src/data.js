import { fromArrayBuffer } from "geotiff";
import proj4 from "proj4";

/** The list of surveys and comparisons (written by processing/run_all.py). */
export async function loadIndex() {
  // the single-file viewer (npm run build:single) embeds the index, metadata and data files in the page
  if (window.__COALTIP_INDEX__) return window.__COALTIP_INDEX__;
  const res = await fetch("data/index.json");
  if (!res.ok) throw new Error("Could not load data/index.json. Run processing/run_all.py first.");
  return res.json();
}

/** Metadata for one comparison. */
export async function loadMeta(pair) {
  if (pair.metaData) return pair.metaData;
  const res = await fetch(pair.meta);
  if (!res.ok) throw new Error(`Could not load ${pair.meta}`);
  return res.json();
}

/** Read a single-band GeoTIFF into a typed array. */
export async function loadRaster(url) {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`Could not load ${url}`);
  const tiff = await fromArrayBuffer(await res.arrayBuffer());
  const img = await tiff.getImage();
  const [data] = await img.readRasters();
  return { data, width: img.getWidth(), height: img.getHeight() };
}

/** Converts between lon/lat and pixel positions on the change grid. The grid's map position is a full
 *  affine transform (it may be very slightly rotated for comparisons drawn through another survey). */
export function makeGrid(meta) {
  const [a, b, c, d, e, f] = meta.grid.transform;
  const det = a * e - b * d;
  const toUtm = proj4("EPSG:4326", meta.proj4);
  const { width, height } = meta.grid;
  return {
    width,
    height,
    res: meta.grid.res,
    /** fractional pixel position (col, row) of a lon/lat */
    toPixel(lng, lat) {
      const [x, y] = toUtm.forward([lng, lat]);
      const dx = x - c, dy = y - f;
      return [(e * dx - b * dy) / det, (a * dy - d * dx) / det];
    },
    toLngLat(col, row) {
      return toUtm.inverse([c + col * a + row * b, f + col * d + row * e]);
    },
    index(lng, lat) {
      const [col, row] = this.toPixel(lng, lat);
      const ci = Math.floor(col), ri = Math.floor(row);
      if (ci < 0 || ri < 0 || ci >= width || ri >= height) return -1;
      return ri * width + ci;
    },
  };
}
