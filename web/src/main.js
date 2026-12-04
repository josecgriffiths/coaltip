import "maplibre-gl/dist/maplibre-gl.css";
import "./style.css";
import maplibregl from "maplibre-gl";
import { loadIndex, loadMeta, loadRaster, makeGrid } from "./data.js";
import { paintClasses, significantChange, CLASSES, canvasUrl, NODATA, BIT } from "./render.js";

const $ = (id) => document.getElementById(id);
const signed = (v, d = 2) => `${v >= 0 ? "+" : "−"}${Math.abs(v).toFixed(d)}`;

// Keyless aerial basemap (works from a downloaded file). Desaturated so the survey layers stand out.
// If it cannot load (offline), the dark stage background shows instead.
const BASE_STYLE = {
  version: 8,
  sources: {
    base: {
      type: "raster",
      tiles: ["https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}"],
      tileSize: 256,
      maxzoom: 19,
      attribution: "Imagery © Esri, Maxar, Earthstar Geographics",
    },
  },
  layers: [
    { id: "bg", type: "background", paint: { "background-color": getComputedStyle(document.documentElement).getPropertyValue("--bg").trim() || "#12100c" } },
    { id: "base", type: "raster", source: "base", paint: { "raster-saturation": -0.55, "raster-brightness-max": 0.8, "raster-fade-duration": 0 } },
  ],
};

// "Oct 2024" from "October 2024"
const short = (label) => label.replace(/^(\w{3})\w*/, "$1");
// months between two survey keys ("YYYY-MM")
const monthsApart = (a, b) => { const [ya, ma] = a.split("-").map(Number), [yb, mb] = b.split("-").map(Number); return (yb - ya) * 12 + (mb - ma); };

/** Which comparison to show: ?from=YYYY-MM&to=YYYY-MM in the address, otherwise the index default. */
function choosePair(index) {
  const q = new URLSearchParams(location.search);
  const want = `${q.get("from")}_to_${q.get("to")}`;
  return index.pairs.find((p) => p.key === want) || index.pairs.find((p) => p.key === index.default) || index.pairs[0];
}

/** The From / To pickers. Changing them reloads the page for the new pair (the address can be shared). */
function setupPickers(index, pair) {
  const keys = Object.keys(index.surveys);
  const from = $("pick-from"), to = $("pick-to");
  const opt = (k, sel) => `<option value="${k}"${sel ? " selected" : ""}>${short(index.surveys[k].label)}</option>`;
  const fillTo = (f, current) => {
    const later = keys.filter((k) => k > f && index.pairs.some((p) => p.key === `${f}_to_${k}`));
    to.innerHTML = later.map((k) => opt(k, k === current)).join("");
    if (!later.includes(current)) to.value = later[later.length - 1];
  };
  from.innerHTML = keys.filter((k) => index.pairs.some((p) => p.reference === k)).map((k) => opt(k, k === pair.reference)).join("");
  fillTo(pair.reference, pair.aligned);
  const go = () => {
    const q = new URLSearchParams(location.search);
    q.set("from", from.value); q.set("to", to.value);
    location.assign(`${location.pathname}?${q}${location.hash}`);
  };
  from.addEventListener("change", () => { fillTo(from.value, to.value); go(); });
  to.addEventListener("change", go);
}

function boundsOf(coords) {
  const xs = coords.map((c) => c[0]), ys = coords.map((c) => c[1]);
  return [[Math.min(...xs), Math.min(...ys)], [Math.max(...xs), Math.max(...ys)]];
}
// "style.load" is enough to add layers and does not wait for basemap tiles (which may be offline)
const styleReady = (map) => new Promise((r) => (map.isStyleLoaded() ? r() : map.once("style.load", r)));

function newMap(container, meta, extra = {}) {
  return new maplibregl.Map({
    container,
    style: BASE_STYLE,
    bounds: boundsOf(meta.grid.coordinates),
    fitBoundsOptions: { padding: extra.padding ?? 24 },
    maxZoom: 21,
    attributionControl: { compact: true },
    ...Object.fromEntries(Object.entries(extra).filter(([k]) => k !== "padding")),
  });
}
function addImage(map, id, file, opts = {}) {
  map.addSource(id, { type: "image", url: file.url, coordinates: file.coordinates });
  map.addLayer({
    id, type: "raster", source: id,
    paint: { "raster-fade-duration": 0, "raster-resampling": opts.nearest ? "nearest" : "linear", ...(opts.paint || {}) },
  });
}

// ---------- loading screen ----------
const loaderStart = performance.now();
let loaded = 0;
const TOTAL = 6;
function progress(text) {
  loaded++;
  $("loader-bar").style.width = `${Math.min(100, (loaded / TOTAL) * 100)}%`;
  if (text) $("loader-text").textContent = text;
}
function hideLoader() {
  const wait = Math.max(0, 1600 - (performance.now() - loaderStart)); // let the animation play once
  setTimeout(() => { $("loader").classList.add("done"); showNotice(); }, wait);
}

// ---------- disclaimer (shown once per browser; storage may be unavailable, so it then shows every visit) ----------
const NOTICE_KEY = "coaltip-disclaimer-ack";
function showNotice() {
  let seen = false;
  try { seen = localStorage.getItem(NOTICE_KEY) === "1"; } catch {}
  if (!seen) { $("notice").hidden = false; $("notice-ok").focus(); }
}
function ackNotice() {
  $("notice").hidden = true;
  try { localStorage.setItem(NOTICE_KEY, "1"); } catch {}
}
$("notice-ok").addEventListener("click", ackNotice);
$("notice-limits").addEventListener("click", ackNotice);
const idleOrTimeout = (map, ms) => new Promise((r) => { map.once("idle", r); setTimeout(r, ms); });

// ---------- views (#change, #compare, #method, #limitations) ----------
const VIEWS = ["change", "compare", "method", "limitations"];
let lastMapView = "change";
const onView = [];
function showView() {
  let v = location.hash.replace("#", "");
  if (!VIEWS.includes(v)) v = "change";
  const sheet = v === "method" || v === "limitations";
  if (!sheet) lastMapView = v;
  $("view-change").hidden = lastMapView !== "change";
  $("view-compare").hidden = lastMapView !== "compare";
  $("view-method").hidden = v !== "method";
  $("view-limitations").hidden = v !== "limitations";
  document.querySelectorAll(".views a").forEach((a) => {
    if (a.dataset.view === v) a.setAttribute("aria-current", "page");
    else a.removeAttribute("aria-current");
  });
  if (sheet) document.querySelector(`#view-${v}`).scrollTop = 0;
  onView.forEach((f) => f(lastMapView));
}
window.addEventListener("hashchange", showView);
document.addEventListener("keydown", (e) => {
  if (e.key === "Escape" && (location.hash === "#method" || location.hash === "#limitations")) location.hash = lastMapView;
});
// clicking the dimmed area around a sheet closes it
["view-method", "view-limitations"].forEach((id) => $(id).addEventListener("click", (e) => { if (e.target.id === id) location.hash = lastMapView; }));

async function init() {
  showView();
  const index = await loadIndex();
  const pair = choosePair(index);
  setupPickers(index, pair);
  const meta = await loadMeta(pair);
  progress("Reading survey metadata…");
  const grid = makeGrid(meta);
  const steps = meta.steps;
  const FINAL_STEP = meta.final_key;
  const final = steps.find((s) => s.key === FINAL_STEP);
  const th = meta.threshold;
  const ref = meta.surveys[meta.reference], tba = meta.surveys[meta.aligned];

  // ---------- text that comes from the processing results ----------
  const lower = (t) => t.charAt(0).toLowerCase() + t.slice(1);
  const gap = monthsApart(meta.reference, meta.aligned);
  const binds = {
    ref_label: ref.label,
    tba_label: tba.label,
    tba_short: short(tba.label),
    base_label: index.surveys[index.map_frame]?.label ?? ref.label,
    gap: `${gap} months apart${pair.key === index.default ? " · first and latest surveys" : ""}`,
    chip_left: `${ref.label} · ${lower(ref.season || "")}`,
    chip_right: `${tba.label} · ${lower(tba.season || "")}`,
    seasons: `${ref.label}: ${lower(ref.season || "n/a")}; ${tba.label}: ${lower(tba.season || "n/a")}`,
    drones: ref.drone === tba.drone ? `both ${ref.drone}` : `${ref.drone} and ${tba.drone}`,
    raw_dir: steps[0].median_m > 0 ? "risen" : "dropped",
    raw_offset: `${Math.abs(steps[0].median_m).toFixed(1)} m`,
    tilt: `${Math.abs(final.rot_x_deg).toFixed(2)}°`,
    stable_area: `${(meta.stable_area_m2 / 1e4).toFixed(1)} hectares`,
    edge: String(meta.edge_buffer_m ?? 30),
    nmad: final.nmad_m.toFixed(2),
    lod: th.lod_flat_m.toFixed(2),
    lod_20: th.lod_at_20deg_m.toFixed(2),
    lod_35: th.lod_at_35deg_m.toFixed(2),
    sigma_h: th.sigma_h_m.toFixed(2),
    img_shift: `${Math.hypot(final.image_shift_east_m, final.image_shift_north_m).toFixed(2)} m`,
    img_tiles: String(meta.image_check.before_step4.tiles_used),
    stable_frac: `${(meta.accuracy_check.stable_frac_beyond_lod * 100).toFixed(1)}%`,
    cc_refine: meta.cloudcompare ? meta.cloudcompare.icp_refinement_from_ours.move_median_m.toFixed(2) : "",
    cc_tip_nmad: meta.cloudcompare ? meta.cloudcompare.mar_tip_ours.nmad_m.toFixed(2) : "",
    cc_tip_nmad_icp: meta.cloudcompare ? meta.cloudcompare.mar_tip_ccicp.nmad_m.toFixed(2) : "",
    tip_shift: meta.tip_local_test ? meta.tip_local_test.shift_h_m.toFixed(2) : "0.75",
    p95_stable: meta.accuracy_check ? meta.accuracy_check.stable_abs_p95_m.toFixed(2) : "0.68",
    p975_steep: meta.accuracy_check ? meta.accuracy_check.tip_steep_p97_5_m.toFixed(2) : "0.85",
    hshift: `${Math.hypot(final.shift_x_m, final.shift_y_m).toFixed(1)} m`,
    // height change produced by the tilt across the north-south length of the site
    tilt_m: `${(Math.tan((Math.abs(final.rot_x_deg) * Math.PI) / 180) * meta.grid.height * meta.grid.res).toFixed(1)} m`,
  };
  // whole-tip offset: real change is local, so a shift of the whole tip at once points to model distortion
  const tipMed = final.tip_ground_median_m;
  const dir = tipMed >= 0 ? "higher" : "lower";
  binds.tip_offset_text = `Across the tip as a whole, the ${tba.label} surface sits a median ${Math.abs(tipMed).toFixed(2)} m ${dir} than ${ref.label}, while the reference ground matches. A shift of the whole tip at once is more likely a distortion in one of the 3D models than ground movement.`;
  if (Math.abs(tipMed) >= 0.5 * th.lod_flat_m) {
    $("tip-bias").hidden = false;
    $("tip-bias").innerHTML = `<b>Caution:</b> the whole tip reads ${Math.abs(tipMed).toFixed(2)} m ${dir} in ${tba.label} than in ${ref.label}. This is likely model distortion, so some of the widespread colour may not be real ground change. <a href="#method">Details</a>
      <label class="switch mini"><input type="checkbox" id="adjust-toggle" /><span class="track" aria-hidden="true"><span class="thumb"></span></span><span class="switch-text">Remove this offset<small>adjusted view, labelled as such</small></span></label>`;
  }
  binds.gsds = `${ref.gsd_cm ?? "?"} cm and ${tba.gsd_cm ?? "?"} cm`;
  const tc = index.tip_consistency;
  if (tc) {
    $("consistency").hidden = false;
    const offs = Object.entries(tc.offsets_m).map(([k, v]) => `${index.surveys[k].label} ${signed(v)} m`).join(", ");
    binds.consistency = `With ${Object.keys(tc.offsets_m).length} surveys, every pair of dates can be checked against the others. The comparisons agree with each other to within ${Math.max(0.01, tc.closure_rms_m).toFixed(2)} m, but the whole tip sits at a slightly different height in each model (${offs}, relative to their average). These whole-tip offsets are not ground movement; they show how much the 3D models themselves differ over the tip, and they affect every comparison involving that survey.`;
  }
  const applyBinds = () => document.querySelectorAll("[data-bind]").forEach((n) => { if (binds[n.dataset.bind] != null) n.textContent = binds[n.dataset.bind]; });
  applyBinds();

  // the CloudCompare check exists only for comparisons it was run on
  document.querySelectorAll(".cc-only").forEach((n) => (n.hidden = !meta.cloudcompare));
  document.querySelectorAll(".no-cc").forEach((n) => (n.hidden = !!meta.cloudcompare));
  document.title = `TipAware · ${ref.label} to ${tba.label}`;

  $("survey-cards").innerHTML = [meta.reference, meta.aligned].map((k, i) => {
    const s = meta.surveys[k];
    return `<article class="survey-card">
      <span class="tag">Survey ${i + 1}${i === 0 ? " · reference" : " · aligned to survey 1"}</span>
      <h4>${s.label}</h4>
      <dl>
        <dt>Drone</dt><dd>${s.drone}</dd>
        <dt>Conditions</dt><dd>${s.season || "n/a"}</dd>
        <dt>Processing</dt><dd>Pix4Dmapper photogrammetry</dd>
        <dt>Outputs</dt><dd>Surface model and orthomosaic, ${s.gsd_cm ? `${s.gsd_cm} cm` : "n/a"} pixels</dd>
        <dt>Positioning</dt><dd>Drone GNSS only, no ground control</dd>
      </dl></article>`;
  }).join("");

  const labels = { "0_raw": "None (as captured)", "1_vertical": "Raise or lower only", "2_translation": "Plus a sideways shift (from heights)",
    "3_similarity": "Plus tilt, rotation and scale", "4_final": "Plus sideways correction from aerial images (used)" };
  $("steps-table").querySelector("tbody").innerHTML = steps.map((s) => {
    const err = s.key === "0_raw" ? `${Math.abs(s.median_m).toFixed(1)} m height gap` : `${s.nmad_m.toFixed(2)} m`;
    const lod = s.key === "0_raw" ? "Not meaningful" : s.key === FINAL_STEP ? `${s.lod95_m.toFixed(2)} m (flat) to ${th.lod_at_35deg_m.toFixed(2)} m (35° slope)` : `${s.lod95_m.toFixed(2)} m`;
    return `<tr class="${s.key === FINAL_STEP ? "final" : ""}"><td>${labels[s.key] || s.label}</td><td>${err}</td><td>${lod}</td></tr>`;
  }).join("");

  // legend classes (start at the flat-ground threshold; steep ground needs more, see Method)
  const lod = th.lod_flat_m;
  const classRows = (arm) => {
    let lo = lod;
    return CLASSES[arm].map(([hi, c]) => {
      const label = hi === Infinity ? `over ${lo.toFixed(1)} m` : `${lo.toFixed(lo === lod ? 2 : 1)} to ${hi.toFixed(1)} m`;
      lo = hi;
      return `<li><i style="background:${c}"></i>${label}</li>`;
    }).join("");
  };
  $("classes-lower").innerHTML = classRows("lower");
  $("classes-higher").innerHTML = classRows("higher");

  // ---------- Figure 1: change map ----------
  // leave room for the legend (right) and info card (left) so they never cover the survey
  const changePadding = () => (window.innerWidth > 760 ? { top: 110, bottom: 48, left: 380, right: 320 } : { top: 300, bottom: 320, left: 16, right: 16 });
  const mapC = newMap("map-change", meta, { padding: changePadding() });
  mapC.addControl(new maplibregl.NavigationControl({ showCompass: false }), "bottom-right");
  mapC.addControl(new maplibregl.ScaleControl({ unit: "metric" }), "bottom-right");

  const [, masks, dod, lodRaster] = await Promise.all([
    styleReady(mapC),
    loadRaster(meta.files.masks).then((r) => (progress("Loading masks…"), r)),
    loadRaster(meta.files.dod[FINAL_STEP]).then((r) => (progress("Loading change model…"), r)),
    loadRaster(meta.files.lod),
  ]);
  const tipGeo = await (await fetch(index.tip || meta.files.tip)).json();
  // only the tip is assessed, so frame the map on it
  const tipBounds = boundsOf(tipGeo.features[0].geometry.coordinates[0]);
  mapC.fitBounds(tipBounds, { padding: changePadding(), duration: 0 });
  progress("Building change map…");

  addImage(mapC, "aerial", meta.files.ortho[meta.aligned]);
  mapC.setLayoutProperty("aerial", "visibility", "none");
  addImage(mapC, "hillshade", meta.files.hillshade[meta.reference]);

  // significant change: inside the tip only, at least the local threshold, patches of at least 5 m²
  const minPx = Math.round(5 / (meta.grid.res * meta.grid.res));
  // Optional adjusted view: remove the whole-tip offset (offered only when the caution is shown). Real change is
  // local, so a shift of the whole tip at once is treated as model distortion. Clearly labelled as adjusted.
  const offsetCm = Math.round(tipMed * 100);
  const adjusted = { ...dod, data: dod.data.map((v) => (v === NODATA ? v : v - offsetCm)) };
  let cur = dod, sig;
  const pct = (n, ground) => { const v = (100 * n) / ground; return `${v < 0.1 ? v.toFixed(2) : v.toFixed(1)}%`; };
  const updateStats = (isAdj) => {
    sig = significantChange(cur, masks.data, { lod: lodRaster.data, minPx });
    let ground = 0, nLower = 0, nHigher = 0;
    for (let i = 0; i < sig.length; i++) {
      const m = masks.data[i];
      if (m === 255 || !(m & BIT.tip) || m & (BIT.veg | BIT.edge) || cur.data[i] === NODATA) continue;
      ground++;
      if (sig[i] < 0) nLower++; else if (sig[i] > 0) nHigher++;
    }
    binds.tip_lower = pct(nLower, ground);
    binds.tip_higher = pct(nHigher, ground);
    binds.tip_within = `${((100 * (ground - nLower - nHigher)) / ground).toFixed(1)}%`;
    const flagged = (100 * (nLower + nHigher)) / ground;
    const how = isAdj ? ` (adjusted view: whole-tip offset of ${signed(tipMed)} m removed)` : "";
    binds.verdict = flagged < 0.5
      ? `Between ${ref.label} and ${tba.label}${how}, no clear ground movement on the tip can be identified at this level of sensitivity. The few small coloured patches may be measurement error.`
      : `Between ${ref.label} and ${tba.label}${how}, ${flagged.toFixed(1)}% of the tip's open ground changed by more than the detection limit. Coloured areas show where the surface differs; each should be checked on site before it is treated as ground movement.`;
    binds.legend_title = isAdj ? "Change in surface height (adjusted)" : "Change in surface height";
    applyBinds();
  };
  updateStats(false);

  const state = { change: true, raised: true, aerial: false, adjust: false, water: false };
  const canvas = document.createElement("canvas");
  const render = async () => {
    paintClasses(canvas, cur, masks.data, sig, { showRaised: state.raised, washMasked: !state.aerial });
    return canvasUrl(canvas);
  };
  let changeUrl = await render();
  addImage(mapC, "change", { url: changeUrl, coordinates: meta.grid.coordinates }, { nearest: true });
  // surface water flow for the later survey (optional: present when the pipeline had the LiDAR)
  const water = index.water?.[meta.aligned];
  if (water) {
    addImage(mapC, "water", water, { paint: { "raster-opacity": 0.95 } });
    mapC.setLayoutProperty("water", "visibility", "none");
    $("water-switch").hidden = false;
    const ha = (v) => (v >= 10 ? v.toFixed(0) : v.toFixed(1));
    binds.water_note = `The main stream along the foot of the tip drains about ${ha(water.largest_flow_at_tip_foot_ha)} ha. `
      + (water.ponds_on_tip_count ? `${water.ponds_on_tip_count} hollow${water.ponds_on_tip_count > 1 ? "s" : ""} on the tip would hold water (${Math.round(water.ponds_on_tip_m2)} m², up to ${water.max_pond_depth_m.toFixed(1)} m deep). ` : "No hollows on the tip would hold water. ")
      + "A guide to where water runs, not a flood model.";
    applyBinds();
    $("water-toggle").addEventListener("change", (e) => {
      state.water = e.target.checked;
      mapC.setLayoutProperty("water", "visibility", state.water ? "visible" : "none");
      $("water-key").hidden = !state.water;
      document.querySelector(".legend").classList.toggle("water-on", state.water);
    });
  }
  const refresh = async () => {
    const url = await render();
    mapC.getSource("change").updateImage({ url, coordinates: meta.grid.coordinates });
    const old = changeUrl; changeUrl = url; setTimeout(() => URL.revokeObjectURL(old), 2000);
    mapC.setLayoutProperty("change", "visibility", state.change ? "visible" : "none");
    mapC.setLayoutProperty("aerial", "visibility", state.aerial ? "visible" : "none");
    mapC.setLayoutProperty("hillshade", "visibility", state.aerial ? "none" : "visible");
    $("key-mask").classList.toggle("clear", state.aerial);
    $("key-none").classList.toggle("clear", state.aerial);
    $("mask-note").textContent = state.aerial ? "trees, scrub and survey edges on the tip (no colour)" : "trees, scrub and survey edges on the tip";
    $("raised-toggle").disabled = !state.change;
    document.querySelector(".legend").classList.toggle("no-change", !state.change);
    document.querySelector(".legend").classList.toggle("no-raised", !state.raised);
  };
  $("change-toggle").addEventListener("change", (e) => { state.change = e.target.checked; refresh(); });
  $("raised-toggle").addEventListener("change", (e) => { state.raised = e.target.checked; refresh(); });
  $("aerial-toggle").addEventListener("change", (e) => { state.aerial = e.target.checked; refresh(); });
  $("adjust-toggle")?.addEventListener("change", (e) => {
    state.adjust = e.target.checked;
    cur = state.adjust ? adjusted : dod;
    updateStats(state.adjust);
    document.querySelector(".legend").classList.toggle("adjusted", state.adjust);
    refresh();
  });

  // dim everything outside the tip so attention stays on the assessed area
  const ring = tipGeo.features[0].geometry.coordinates[0];
  mapC.addSource("outside", { type: "geojson", data: { type: "Feature", geometry: { type: "Polygon",
    coordinates: [[[-180, -85], [180, -85], [180, 85], [-180, 85], [-180, -85]], [...ring].reverse()] } } });
  mapC.addLayer({ id: "outside", type: "fill", source: "outside", paint: { "fill-color": "#050b1a", "fill-opacity": 0.55 } }, "change");
  mapC.addSource("tip", { type: "geojson", data: tipGeo });
  mapC.addLayer({ id: "tip-halo", type: "line", source: "tip", paint: { "line-color": "#050b1a", "line-width": 4.5, "line-opacity": 0.9 } });
  mapC.addLayer({ id: "tip", type: "line", source: "tip", paint: { "line-color": "#ffffff", "line-width": 2, "line-dasharray": [2, 1.5] } });

  const hover = $("hover");
  mapC.on("mousemove", (e) => {
    const i = grid.index(e.lngLat.lng, e.lngLat.lat);
    const v = i >= 0 ? cur.data[i] : NODATA;
    const asMeasured = state.adjust && i >= 0 ? ` (${signed(dod.data[i] / 100)} m as measured)` : "";
    if (v === NODATA) return (hover.hidden = true);
    const m = masks.data[i];
    let html;
    if (!(m & BIT.tip)) html = `<b>Outside the tip</b><br><span class="muted">not assessed</span>`;
    else if (m & BIT.veg || m & BIT.edge) {
      const r = m & BIT.vegRef, t = m & BIT.vegTba;
      const why = !(m & BIT.veg) ? "survey edge"
        : r && t ? "trees or scrub in both surveys"
        : r ? `trees or scrub in ${ref.label}, not in ${tba.label}`
        : t ? `trees or scrub in ${tba.label}, not in ${ref.label}`
        : "trees or scrub";
      html = `<b>Not assessed</b><br><span class="muted">${why}</span>`;
    }
    else if (!sig[i]) {
      const here = lodRaster.data[i] / 100;
      html = Math.abs(v) < lodRaster.data[i]
        ? `<b>No measurable change</b><br><span class="muted">${signed(v / 100)} m${asMeasured}, threshold here ±${here.toFixed(2)} m</span>`
        : `<b>No measurable change</b><br><span class="muted">isolated patch under 5 m²</span>`;
    }
    else html = `<b>${signed(v / 100)} m${state.adjust ? " adjusted" : ""}</b><br><span class="muted">surface ${v > 0 ? "higher" : "lower"} in ${tba.label}${asMeasured} (threshold here ±${(lodRaster.data[i] / 100).toFixed(2)} m)</span>`;
    hover.innerHTML = html;
    hover.hidden = false;
    const W = mapC.getContainer().clientWidth;
    hover.style.left = `${Math.min(e.point.x + 14, W - hover.offsetWidth - 8)}px`;
    hover.style.top = `${e.point.y + 14}px`;
  });
  mapC.on("mouseout", () => (hover.hidden = true));

  await idleOrTimeout(mapC, 5000);
  progress("Loading aerial imagery…");

  // ---------- swipe comparison ----------
  const mapB = newMap("map-before", meta);
  const mapA = newMap("map-after", meta, { interactive: false, attributionControl: false });
  mapB.addControl(new maplibregl.NavigationControl({ showCompass: false }), "bottom-right");
  await Promise.all([styleReady(mapB), styleReady(mapA)]);
  addImage(mapB, "ortho", meta.files.ortho[meta.reference]);
  addImage(mapA, "ortho", meta.files.ortho[meta.aligned]);
  const sync = () => mapA.jumpTo({ center: mapB.getCenter(), zoom: mapB.getZoom(), bearing: mapB.getBearing(), pitch: mapB.getPitch() });
  mapB.on("move", sync);
  mapB.on("resize", () => { mapA.resize(); sync(); placeSwipe(); });
  sync();

  const frame = $("view-compare"), swipe = $("swipe");
  let split = 0.5;
  function placeSwipe() {
    const x = Math.round(frame.clientWidth * split);
    swipe.style.left = `${x}px`;
    $("map-after").style.clipPath = `inset(0 0 0 ${x}px)`;
    swipe.setAttribute("aria-valuenow", String(Math.round(split * 100)));
  }
  swipe.addEventListener("pointerdown", (e) => {
    swipe.setPointerCapture(e.pointerId);
    const move = (ev) => {
      const r = frame.getBoundingClientRect();
      split = Math.min(0.98, Math.max(0.02, (ev.clientX - r.left) / r.width));
      placeSwipe();
    };
    const up = () => { swipe.removeEventListener("pointermove", move); swipe.removeEventListener("pointerup", up); };
    swipe.addEventListener("pointermove", move);
    swipe.addEventListener("pointerup", up);
  });
  swipe.addEventListener("keydown", (e) => {
    const d = e.key === "ArrowLeft" ? -0.05 : e.key === "ArrowRight" ? 0.05 : 0;
    if (!d) return;
    e.preventDefault();
    split = Math.min(0.98, Math.max(0.02, split + d));
    placeSwipe();
  });
  window.addEventListener("resize", placeSwipe);
  placeSwipe();

  // maps inside hidden views have no size: resize them when their view is shown
  const fitted = new Set();
  const fit = (map, key, padding, bounds = boundsOf(meta.grid.coordinates)) => {
    map.resize();
    if (!fitted.has(key) && map.getContainer().clientWidth > 0) {
      map.fitBounds(bounds, { padding, duration: 0 });
      fitted.add(key);
    }
  };
  onView.push((v) => {
    requestAnimationFrame(() => {
      if (v === "change") fit(mapC, "change", changePadding(), tipBounds);
      if (v === "compare") { fit(mapB, "compare", { top: 110, bottom: 40, left: 40, right: 40 }); mapA.resize(); sync(); placeSwipe(); }
    });
  });
  showView();
  progress("Ready");
  hideLoader();
}

init().catch((err) => {
  console.error(err);
  $("loader-text").textContent = `Could not load the survey data: ${err.message}`;
});
