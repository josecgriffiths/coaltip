"""Step 4 (per comparison): write the small files the web app loads (web/public/data/pairs/<comparison>).

Everything is placed on the map in the BASE survey's frame (see frames.py), so the same feature sits in the
same place whichever two dates are compared. The change values are written on the exact grid on which the
error was measured: only the map position (the GeoTIFF transform) changes, never the values."""
import json, numpy as np, rasterio
from PIL import Image
from pyproj import Transformer
from rasterio.warp import reproject, Resampling
from rasterio.transform import Affine
from config import *
from hillshade import hillshade
from simtrans import Sim3
from frames import to_base, horizontal_affine
from vegetation import tall_or_rough, dilate

pair_dirs()
rep = json.load(open(PAIR_OUT / "coregistration_report.json"))
M = np.load(PAIR_WORK / "masks.npz")
D = to_base(REF)   # this comparison's reference frame -> map (BASE) frame
ref_ds = rasterio.open(WORK / f"dsm_{REF}.tif"); crs = ref_ds.crs; T25 = ref_ds.transform
to_ll = Transformer.from_crs(crs, 4326, always_xy=True)
H25, W25 = ref_ds.shape

def corners(tr, w, h):
    pts = [(0, 0), (w, 0), (w, h), (0, h)]                       # TL, TR, BR, BL
    return [list(map(lambda v: round(v, 7), to_ll.transform(*(tr * p)))) for p in pts]

def survey_info(k):
    """Label, drone, season and ground pixel size (from the Pix4D orthomosaic) of one survey."""
    with rasterio.open(ortho_path(k)) as o:
        gsd = abs(o.res[0]) if o.crs and o.crs.is_projected else None
    if "gsd_cm" in SURVEYS[k]: gsd = SURVEYS[k]["gsd_cm"] / 100        # files were averaged down before upload
    return {**{x: SURVEYS[k][x] for x in ("label", "drone", "season")}, "gsd_cm": round(gsd * 100, 1) if gsd else None}

def read(path): return rasterio.open(path).read(1, masked=True).filled(np.nan).astype(np.float64)

def block(a, f, how="mean"):
    H, W = a.shape; Hp, Wp = -(-H // f) * f, -(-W // f) * f
    pad = np.full((Hp, Wp), np.nan if a.dtype.kind == "f" else 0, a.dtype); pad[:H, :W] = a
    r = pad.reshape(Hp // f, f, Wp // f, f)
    if how == "mean":
        with np.errstate(all="ignore"): return np.nanmean(r, axis=(1, 3))
    return r.any(axis=(1, 3))

f = int(round(WEB_RES / ANALYSIS_RES))
T50 = T25 * Affine.scale(f)
TD = D * T50       # map position of the change grid
ref = read(WORK / f"dsm_{REF}.tif")
FINAL = rep["final_key"]   # the only alignment shown on the map; earlier steps are summarised as statistics
dod = block(read(PAIR_WORK / f"dsm_{TBA}_{FINAL}.tif") - ref, f)
H50, W50 = dod.shape

def write_int(path, arr, dtype, nodata):
    p = dict(driver="GTiff", width=arr.shape[1], height=arr.shape[0], count=1, dtype=dtype, nodata=nodata, crs=crs,
             transform=TD, compress="deflate", predictor=2, tiled=False, blockysize=64)
    with rasterio.open(path, "w", **p) as o: o.write(arr.astype(dtype), 1)

write_int(PAIR_WEB / f"dod_{FINAL}.tif", np.where(np.isfinite(dod), np.round(dod * 100), -32768), "int16", -32768)
# per-pixel level of detection (cm), larger on steep ground (see 03_coregister.py)
lod = block(np.load(PAIR_WORK / "lod.npy").astype(float), f)
write_int(PAIR_WEB / "lod.tif", np.where(np.isfinite(dod), np.ceil(lod * 100), -32768), "int16", -32768)

# mask bits: 1 stable ground, 2 vegetation (in either survey), 4 tip, 8 survey edge band (EDGE_BUFFER, least reliable),
# 16 vegetation in the reference survey, 32 vegetation in the later survey (so the map can say WHEN there were trees).
# Same rule as 03_coregister.py: dilate(veg_ref | veg_tba) == dilate(veg_ref) | dilate(veg_tba).
veg_aligned = np.load(PAIR_WORK / "vegetation_aligned.npy")
aligned = read(PAIR_WORK / f"dsm_{TBA}_{FINAL}.tif")
veg_r = dilate(tall_or_rough(ref, ANALYSIS_RES)[0], ANALYSIS_RES) & np.isfinite(ref)
veg_t = dilate(tall_or_rough(aligned, ANALYSIS_RES)[0], ANALYSIS_RES) & np.isfinite(ref)
# The aligned surface is re-read from its Float32 file, so a handful of borderline pixels can differ from step 3;
# keep the step-3 mask as the authority (it decides what is assessed) and only use these bits for the label.
mismatch = float(np.mean((veg_r | veg_t) != veg_aligned))
veg_r &= veg_aligned; veg_t = (veg_t & veg_aligned) | (veg_aligned & ~veg_r)
print(f"per-survey vegetation labels: {mismatch:.5%} of pixels reconciled with the step-3 mask")
bits = ((block(M["stable"], f, "any") * 1) | (block(veg_aligned, f, "any") * 2)
        | (block(veg_r, f, "any") * 16) | (block(veg_t, f, "any") * 32)
        | ((block(M["tip"].astype(float), f) >= 0.5) * 4) | ((block(M["inner"].astype(float), f) < 0.5) * 8))
write_int(PAIR_WEB / "masks.tif", bits, "uint8", 255)

# Consistency check: the error on the exported map grid must match the error used for the threshold.
st50 = (block(M["stable"].astype(float), f) == 1) & np.isfinite(dod)
d50 = dod[st50]
web_check = {"nmad_m": float(1.4826 * np.median(np.abs(d50 - np.median(d50)))),
             "abs_p95_m": float(np.percentile(np.abs(d50 - np.median(d50)), 95))}
print("map grid check on stable ground:", {k: round(v, 3) for k, v in web_check.items()})

# hillshade (0.25 m) of the reference survey; shared by every comparison with the same reference
hs_files = {}
for key, z in [(REF, ref)]:
    hs = (hillshade(z, ANALYSIS_RES, 315) * 0.5 + hillshade(z, ANALYSIS_RES, 45) * 0.25 + hillshade(z, ANALYSIS_RES, 225) * 0.25)
    g = np.clip(np.nan_to_num(hs) * 255 * 1.1, 0, 255).astype(np.uint8)
    a = np.where(np.isfinite(z), 255, 0).astype(np.uint8)
    Image.fromarray(np.dstack([g, g, g, a]), "RGBA").save(WEB_DATA / f"hillshade_{key}.webp", quality=82, method=6)
    hs_files[key] = {"url": f"data/hillshade_{key}.webp", "coordinates": corners(D * T25, W25, H25)}

# orthomosaics at 0.2 m on the map (BASE) frame; the later one is moved with this comparison's alignment
move = horizontal_affine(Sim3(rep["similarity"]["params"], rep["similarity"]["centre"]))
fo = ANALYSIS_RES / ORTHO_RES
Wo, Ho = int(W25 * fo), int(H25 * fo)
To = T25 * Affine.scale(1 / fo)
ortho_files = {}
for key in (REF, TBA):
    src = rasterio.open(ortho_path(key))
    src_tr = D * ((move * src.transform) if key == TBA else src.transform)
    out = np.zeros((4, Ho, Wo), np.uint8)
    for bnd in range(4):
        reproject(src.read(bnd + 1), out[bnd], src_transform=src_tr, src_crs=src.crs, dst_transform=To, dst_crs=crs,
                  resampling=Resampling.average, num_threads=2)
    Image.fromarray(np.moveaxis(out, 0, -1), "RGBA").save(PAIR_WEB / f"ortho_{key}.webp", quality=78, method=6)
    ortho_files[key] = {"url": f"data/pairs/{PAIR}/ortho_{key}.webp", "coordinates": corners(To, Wo, Ho)}

# tip polygon in WGS84
tip = json.load(open(OUTPUTS / "tip_polygon_utm30n.geojson"))
ring = [list(to_ll.transform(x, y)) for x, y in tip["features"][0]["geometry"]["coordinates"][0]]
json.dump({"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {"name": "Coal tip"},
           "geometry": {"type": "Polygon", "coordinates": [ring]}}]}, open(WEB_DATA / "tip.geojson", "w"))

cx, cy = TD * (W50 / 2, H50 / 2)
meta = {
    "site": "Nant yr Odyn coal tip",
    "crs": "EPSG:32630",
    "proj4": "+proj=utm +zone=30 +datum=WGS84 +units=m +no_defs",
    "center": list(to_ll.transform(cx, cy)),
    "surveys": {k: survey_info(k) for k in (REF, TBA)},
    "pair": PAIR, "reference": REF, "aligned": TBA, "map_frame": BASE,
    "grid": {"res": WEB_RES, "width": W50, "height": H50, "transform": list(TD)[:6], "coordinates": corners(TD, W50, H50)},
    "edge_buffer_m": EDGE_BUFFER,
    "final_key": FINAL, "threshold": rep["threshold"], "image_check": rep["image_check"],
    # independent check in CloudCompare (see VERIFICATION.md); optional
    "cloudcompare": json.load(open(PAIR_OUT / "cloudcompare_check.json")) if (PAIR_OUT / "cloudcompare_check.json").exists() else None,
    "files": {"dod": {FINAL: f"data/pairs/{PAIR}/dod_{FINAL}.tif"}, "lod": f"data/pairs/{PAIR}/lod.tif", "masks": f"data/pairs/{PAIR}/masks.tif",
              "tip": "data/tip.geojson", "ortho": ortho_files, "hillshade": hs_files},
    "steps": rep["steps"], "deramp_test": rep["deramp_test"], "tip_local_test": rep["tip_local_test"], "accuracy_check": rep.get("accuracy_check"), "web_grid_check": web_check, "stable_area_m2": rep["stable_area_m2"],
}
json.dump(meta, open(PAIR_WEB / "meta.json", "w"), indent=1)
for p in sorted(PAIR_WEB.iterdir()): print(f"{p.name:28s} {p.stat().st_size/1e6:6.2f} MB")
