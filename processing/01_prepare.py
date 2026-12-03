"""Step 1: put every survey's DSM and orthomosaic on one shared 0.25 m grid (UTM 30N, the Pix4D export CRS).
Run once for all surveys; every comparison then uses this same grid."""
import numpy as np, rasterio
from rasterio.warp import reproject, Resampling
from rasterio.transform import from_origin
from config import *

keys = available()
assert len(keys) >= 2, f"need at least two surveys in {INPUT_DIR}, found {keys}"
srcs = {k: rasterio.open(dsm_path(k)) for k in keys}
crs = srcs[keys[0]].crs
assert all(s.crs == crs for s in srcs.values()), "DSMs are in different CRSs; reproject one first"
L = min(s.bounds.left for s in srcs.values()); R = max(s.bounds.right for s in srcs.values())
B = min(s.bounds.bottom for s in srcs.values()); T = max(s.bounds.top for s in srcs.values())
L = np.floor(L); T = np.ceil(T)
W = int(np.ceil((R - L) / ANALYSIS_RES)); H = int(np.ceil((T - B) / ANALYSIS_RES))
tr = from_origin(L, T, ANALYSIS_RES, ANALYSIS_RES)
base = dict(driver="GTiff", width=W, height=H, crs=crs, transform=tr, compress="deflate", tiled=True)

for k, s in srcs.items():
    dst = np.full((H, W), NODATA, np.float32)
    reproject(rasterio.band(s, 1), dst, src_nodata=s.nodata, dst_transform=tr, dst_crs=crs,
              dst_nodata=NODATA, resampling=Resampling.average, num_threads=2)
    with rasterio.open(WORK / f"dsm_{k}.tif", "w", **base, count=1, dtype="float32", nodata=NODATA, predictor=3) as o:
        o.write(dst, 1)
    v = dst[dst != NODATA]
    print(f"DSM {k}: {s.res[0]*100:.1f} cm -> {ANALYSIS_RES} m, heights {np.percentile(v,1):.1f} to {np.percentile(v,99):.1f} m")

    o_src = rasterio.open(ortho_path(k))
    out = np.zeros((4, H, W), np.uint8)
    for b in range(4):
        reproject(rasterio.band(o_src, b + 1), out[b], dst_transform=tr, dst_crs=crs, resampling=Resampling.average, num_threads=2)
    with rasterio.open(WORK / f"ortho_{k}.tif", "w", **base, count=4, dtype="uint8", predictor=2) as o:
        o.write(out)
print("grid", W, "x", H)
