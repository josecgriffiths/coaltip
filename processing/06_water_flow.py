"""Step 6 (per survey): where surface water would flow on and around the tip (see water.py for the method).

For every survey:
  * a 1 m ground surface: the survey's own surface model where it shows open ground, and the Welsh Government
    LiDAR bare-earth model under trees and scrub and for 300 m around the survey, moved onto the survey's own
    position and height with a 7-parameter fit on open ground outside the tip;
  * D8 flow routing, ponding hollows and the ground that drains onto the tip;
  * a picture for the website, drawn in the map frame (BASE survey) like the change maps, and summary figures.

Writes web/public/data/water/water_<survey>.webp + water.json, and outputs/water/<survey>_*.tif for QGIS.
Skipped (with a message) when no LiDAR file is configured (config.LIDAR_DTM / COALTIP_LIDAR).
"""
import json, sys
import numpy as np, rasterio
from PIL import Image
from pyproj import Transformer
from rasterio.features import rasterize
from rasterio.transform import Affine
from rasterio.warp import reproject, Resampling, transform_bounds
from rasterio.windows import from_bounds
from scipy import ndimage as ndi
from config import *
from frames import to_base
from simtrans import fit, sampler
from vegetation import tall_or_rough, dilate
import water

if not LIDAR_DTM.exists():
    print(f"water flow skipped: no LiDAR at {LIDAR_DTM} (set COALTIP_LIDAR)"); sys.exit(0)

R1 = 1.0          # m, routing grid
MARGIN = 600.0    # m of LiDAR beyond the survey, so water arriving from upslope is counted
F = int(round(R1 / ANALYSIS_RES))
OUTW = OUTPUTS / "water"; WEBW = WEB_DATA / "water"
for p in (OUTW, WEBW): p.mkdir(parents=True, exist_ok=True)

tip_fc = json.load(open(OUTPUTS / "tip_polygon_utm30n.geojson"))
tip_ring = tip_fc["features"][0]["geometry"]["coordinates"][0]          # BASE survey frame
ref = rasterio.open(WORK / f"dsm_{available()[0]}.tif"); T25, CRS = ref.transform, ref.crs
H25, W25 = ref.shape
to_ll = Transformer.from_crs(CRS, 4326, always_xy=True)

# 1 m routing grid: the shared survey grid plus MARGIN all round (whole 1 m cells, aligned with the 0.25 m grid)
G = Affine(R1, 0, T25.c - MARGIN, 0, -R1, T25.f + MARGIN)
GW, GH = int(W25 * ANALYSIS_RES / R1 + 2 * MARGIN / R1), int(H25 * ANALYSIS_RES / R1 + 2 * MARGIN / R1)
off = int(MARGIN / R1)

# LiDAR on the 1 m grid (its own, true position)
gb = (G.c, G.f - GH * R1, G.c + GW * R1, G.f)
with rasterio.open(LIDAR_DTM) as L:
    bb = transform_bounds(CRS, L.crs, *gb)
    win = from_bounds(bb[0] - 50, bb[1] - 50, bb[2] + 50, bb[3] + 50, transform=L.transform).round_offsets().round_lengths()
    crop = L.read(1, window=win, boundless=True, fill_value=L.nodata if L.nodata is not None else NODATA).astype(np.float32)
    crop[(crop <= -1000) | ~np.isfinite(crop)] = NODATA
    lid = np.full((GH, GW), np.nan, np.float32)
    reproject(crop, lid, src_transform=L.window_transform(win), src_crs=L.crs, src_nodata=NODATA,
              dst_transform=G, dst_crs=CRS, dst_nodata=np.nan, resampling=Resampling.bilinear)
lid = lid.astype(np.float64)
gy, gx = np.gradient(np.where(np.isfinite(lid), lid, np.nanmedian(lid)), R1)
slope = np.degrees(np.arctan(np.hypot(gx, gy)))


def block(a, f=F):
    H, W = a.shape; Hp, Wp = -(-H // f) * f, -(-W // f) * f
    p = np.full((Hp, Wp), np.nan); p[:H, :W] = a
    with np.errstate(all="ignore"):
        return np.nanmean(p.reshape(Hp // f, f, Wp // f, f), axis=(1, 3))


def corners(tr, w, h):
    return [[round(v, 7) for v in to_ll.transform(*(tr * p))] for p in [(0, 0), (w, 0), (w, h), (0, h)]]


POND = (56, 189, 248, 170)

summary = {}
for k in available():
    a = rasterio.open(WORK / f"dsm_{k}.tif").read(1, masked=True).filled(np.nan).astype(np.float64)
    D = to_base(k)                         # this survey's frame -> map frame
    inv = ~D
    tip_k = [inv * (x, y) for x, y in tip_ring]
    tip = rasterize([({"type": "Polygon", "coordinates": [tip_k]}, 1)], out_shape=(GH, GW), transform=G).astype(bool)
    tipbuf = ndi.binary_dilation(tip, iterations=int(20 / R1))

    # drone open ground at 1 m (cells at least 75% open ground)
    veg = dilate(tall_or_rough(a, ANALYSIS_RES)[0], ANALYSIS_RES)
    open_ = np.where(veg | ~np.isfinite(a), np.nan, a)
    share = block(np.isfinite(open_).astype(float))
    dr_small = np.where(share >= 0.75, block(open_), np.nan)
    drone = np.full((GH, GW), np.nan); dr_h, dr_w = dr_small.shape
    drone[off:off + dr_h, off:off + dr_w] = dr_small
    cover = np.zeros((GH, GW), bool); cover[off:off + dr_h, off:off + dr_w] = block(np.isfinite(a).astype(float)) > 0.5
    inner = ndi.distance_transform_edt(cover) * R1 >= 30

    # move the LiDAR onto this survey: fit survey -> LiDAR on open ground outside the tip, then read the LiDAR
    # back through the inverse (heights in the survey's own datum, positions in its own frame)
    stable = np.isfinite(drone) & np.isfinite(lid) & inner & ~tipbuf & (slope < 40)
    vz = float(np.nanmedian((drone - lid)[stable]))
    sim = fit(lid, drone, G, stable, init=[0, 0, -vz, 0, 0, 0, 0], smooth_m=1.0)
    cols, rows = np.meshgrid(np.arange(GW) + 0.5, np.arange(GH) + 0.5)
    X, Y = G * (cols, rows)
    P = sim.forward(np.stack([X.ravel(), Y.ravel(), np.full(X.size, np.nanmedian(drone))], -1))
    lz = sampler(lid, G)(P[:, 0], P[:, 1])
    back = sim.inverse_xy(P[:, 0], P[:, 1], np.where(np.isfinite(lz), lz, 0.0))
    lid_k = np.where(np.isfinite(lz), back[:, 2], np.nan).reshape(GH, GW)
    fit_err = (drone - lid_k)[stable]
    fit_nmad = float(1.4826 * np.median(np.abs(fit_err - np.median(fit_err))))

    # ground surface: drone open ground away from the survey edges (Pix4D's edge artefacts reach ~30 m in),
    # LiDAR elsewhere, joined over 15 m so there are no steps (and no false dams) where the two meet
    ground = np.isfinite(drone) & inner
    w = ndi.uniform_filter(ground.astype(float), 15)
    z = np.where(ground, w * drone + (1 - w) * np.where(np.isfinite(lid_k), lid_k, drone), lid_k)
    dam_check = float(np.nanpercentile(np.abs((drone - lid_k)[ground & ~tipbuf]), 95))
    r = water.route(z, G, crs=CRS.to_string(), smooth=3)
    pond, depth = water.ponds(r, R1)
    pond &= cover
    catch = water.drains_onto(r["fdir"], tip)
    edge_hit = bool(catch[[0, -1], :].any() or catch[:, [0, -1]].any())
    cls = water.flow_class(r["area_m2"])
    ring = ndi.binary_dilation(tip, iterations=int(15 / R1)) & ~ndi.binary_erosion(tip, iterations=int(5 / R1))   # the tip's foot

    # where flow paths cross the tip edge: inflows (from outside) and outflows (leaving the tip)
    dest = water.downstream(r["fdir"]).reshape(GH, GW)
    flat_tip = tip.ravel()
    d_ok = dest.ravel() >= 0
    src_in = np.zeros(GH * GW, bool); src_in[d_ok] = ~flat_tip[d_ok] & flat_tip[dest.ravel()[d_ok]]
    src_out = np.zeros(GH * GW, bool); src_out[d_ok] = flat_tip[d_ok] & ~flat_tip[dest.ravel()[d_ok]]
    A = r["area_m2"].ravel()
    inflow_big = A[src_in & (A >= 10_000)]
    outflow_big = A[src_out & (A >= 10_000)]

    # picture: survey area only (with 10 m), drawn at 0.5 m so lines read well, placed through D
    rows_c, cols_c = np.nonzero(ndi.binary_dilation(cover, iterations=10))
    r0, r1_, c0, c1 = rows_c.min(), rows_c.max() + 1, cols_c.min(), cols_c.max() + 1
    sub = lambda m: m[r0:r1_, c0:c1]
    up = 2
    img = np.zeros(((r1_ - r0) * up, (c1 - c0) * up, 4), np.uint8)
    K = lambda m: np.kron(sub(m), np.ones((up, up), dtype=sub(m).dtype))
    # (the D8 catchment onto the tip is reported in the QGIS outputs only: on smooth open slopes its edges follow
    # the grid and it flips by tens of hectares depending on which side of the tip edge one stream runs)
    img[K(pond).astype(bool)] = POND
    # flow: D-infinity upslope area, light cyan where water starts to gather to deep blue in the main channels
    t = K(water.flow_intensity(r["area_dinf_m2"]))
    m = np.isfinite(t)
    # sky blue to deep navy: readable on the white shaded relief, the dark surroundings and the aerial image
    lo_c, hi_c = np.array([14, 165, 233]), np.array([23, 37, 120])
    rgb = lo_c + (hi_c - lo_c) * t[..., None]
    img[m, :3] = rgb[m].astype(np.uint8)
    img[m, 3] = (150 + 105 * t[m]).astype(np.uint8)
    Image.fromarray(img, "RGBA").save(WEBW / f"water_{k}.webp", lossless=True, method=6)
    Ts = D * G * Affine.translation(c0, r0) * Affine.scale(1 / up)
    area_tip = float(tip.sum() * R1 * R1)
    summary[k] = {
        "label": SURVEYS[k]["label"], "url": f"data/water/water_{k}.webp",
        "coordinates": corners(Ts, img.shape[1], img.shape[0]),
        "catchment_onto_tip_ha": float(catch.sum() * R1 * R1 / 1e4), "catchment_reaches_window_edge": edge_hit,
        "largest_flow_at_tip_foot_ha": float(np.nanmax(r["area_dinf_m2"][ring]) / 1e4),
        "tip_area_ha": area_tip / 1e4,
        "ponds_on_tip_m2": float((pond & tip).sum() * R1 * R1), "ponds_on_tip_count": int(ndi.label(pond & tip)[1]),
        "ponds_total_m2": float(pond.sum() * R1 * R1), "max_pond_depth_m": float(depth[pond].max()) if pond.any() else 0.0,
        "inflows_over_1ha": int(inflow_big.size), "largest_inflow_ha": float(inflow_big.max() / 1e4) if inflow_big.size else 0.0,
        "outflows_over_1ha": int(outflow_big.size), "largest_outflow_ha": float(outflow_big.max() / 1e4) if outflow_big.size else 0.0,
        "open_ground_share": float(ground[cover].mean()), "lidar_fit_nmad_m": fit_nmad, "drone_vs_lidar_p95_m": dam_check,
        "filled_area_ha": float(((r["filled"] - r["surface"]) > 0.05)[cover].sum() * R1 * R1 / 1e4),
    }
    # GeoTIFFs for QGIS, in this survey's own frame
    prof = dict(driver="GTiff", width=GW, height=GH, count=1, crs=CRS, transform=G, compress="deflate")
    with rasterio.open(OUTW / f"{k}_upslope_area_m2.tif", "w", dtype="float32", nodata=NODATA, **prof) as o:
        o.write(np.where(np.isfinite(r["area_m2"]), r["area_m2"], NODATA).astype(np.float32), 1)
    with rasterio.open(OUTW / f"{k}_pond_depth_m.tif", "w", dtype="float32", nodata=0, **prof) as o:
        o.write(depth.astype(np.float32), 1)
    with rasterio.open(OUTW / f"{k}_ground_1m.tif", "w", dtype="float32", nodata=NODATA, **prof) as o:
        o.write(np.where(np.isfinite(z), z, NODATA).astype(np.float32), 1)
    print(k, {kk: (round(v, 3) if isinstance(v, float) else v) for kk, v in summary[k].items() if kk not in ("coordinates", "url")}, flush=True)

json.dump(summary, open(WEBW / "water.json", "w"), indent=1)
