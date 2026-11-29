import { fromArrayBuffer } from "geotiff";
import proj4 from "proj4";

export async function loadMeta() {
  // the single-file viewer (npm run build:single) embeds the metadata and data files in the page
  if (window.__COALTIP_META__) return window.__COALTIP_META__;
  const res = await fetch("data/meta.json");
  if (!res.ok) throw new Error("Could not load data/meta.json. Run the processing scripts first.");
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

/** Converts between lon/lat and pixel positions on the analysis grid (UTM 30N). */
export function makeGrid(meta) {
  const [a, , c, , e, f] = meta.grid.transform;
  const toUtm = proj4("EPSG:4326", meta.proj4);
  const { width, height } = meta.grid;
  return {
    width,
    height,
    res: meta.grid.res,
    /** fractional pixel position (col, row) of a lon/lat */
    toPixel(lng, lat) {
      const [x, y] = toUtm.forward([lng, lat]);
      return [(x - c) / a, (y - f) / e];
    },
    toLngLat(col, row) {
      return toUtm.inverse([c + col * a, f + row * e]);
    },
    index(lng, lat) {
      const [col, row] = this.toPixel(lng, lat);
      const ci = Math.floor(col), ri = Math.floor(row);
      if (ci < 0 || ri < 0 || ci >= width || ri >= height) return -1;
      return ri * width + ci;
    },
  };
}
