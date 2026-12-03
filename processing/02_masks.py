"""Step 2 (per comparison): decide which ground can be trusted as 'stable' for alignment.

Stable = inside both surveys, >30 m from the ragged survey edges, outside the tip,
not trees/scrub in either survey, and not steeper than 40 degrees.
"""
import json, numpy as np, rasterio
from rasterio.features import rasterize
from scipy import ndimage as ndi
from config import *
from frames import to_base
from vegetation import tall_or_rough, dilate

# Coal tip outline, digitised from the March 2025 hillshade (UTM 30N). Deliberately generous.
E0, N0 = 475800, 5730300
tip_local = [(200,235),(205,300),(218,350),(234,392),(255,422),(290,440),(325,448),(350,464),(385,486),
             (425,492),(462,478),(483,448),(490,400),(485,352),(476,325),(432,284),(392,244),(356,208),
             (322,192),(280,196),(238,208),(200,235)]
tip_geom = {"type": "Polygon", "coordinates": [[[E0 + x, N0 + y] for x, y in tip_local]]}   # BASE survey frame
json.dump({"type": "FeatureCollection", "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:EPSG::32630"}},
           "features": [{"type": "Feature", "properties": {"name": "Coal tip (area of interest)"}, "geometry": tip_geom}]},
          open(OUTPUTS / "tip_polygon_utm30n.geojson", "w"))

pair_dirs()
ref = rasterio.open(WORK / f"dsm_{REF}.tif"); res = ref.res[0]
z = {k: rasterio.open(WORK / f"dsm_{k}.tif").read(1) for k in (REF, TBA)}
valid = np.logical_and.reduce([a != NODATA for a in z.values()])
inner = ndi.distance_transform_edt(valid) * res >= EDGE_BUFFER   # away from the ragged survey edges

veg, ndsm = {}, {}
for k, a in z.items():
    veg[k], ndsm[k] = tall_or_rough(a, res, NODATA)
# Used only to choose stable ground for the alignment. The later survey is not yet aligned here,
# so its trees sit a few metres from their true position; step 3 rebuilds the mask after alignment.
vegetation = dilate(veg[REF] | veg[TBA], res)
# The outline is drawn in the BASE survey's frame; move it into this comparison's reference frame.
inv = ~to_base(REF)
tip_here = {"type": "Polygon", "coordinates": [[list(inv * (x, y)) for x, y in tip_geom["coordinates"][0]]]}
tip = rasterize([(tip_here, 1)], out_shape=valid.shape, transform=ref.transform).astype(bool)
gy, gx = np.gradient(np.where(valid, z[REF], 0).astype(float), res)
slope = np.degrees(np.arctan(np.hypot(gx, gy)))
stable = inner & ~tip & ~vegetation & (slope < 40)

np.savez_compressed(PAIR_WORK / "masks.npz", valid=valid, inner=inner, stable=stable, tip=tip, vegetation=vegetation,
                    ndsm_ref=ndsm[REF].astype(np.float32), ndsm_tba=ndsm[TBA].astype(np.float32))
cls = np.full(valid.shape, 255, np.uint8)
cls[valid] = 0; cls[valid & vegetation] = 2; cls[valid & tip] = 3; cls[stable] = 1
p = ref.profile.copy(); p.update(dtype="uint8", nodata=255, predictor=1)
with rasterio.open(PAIR_OUT / "mask_classes.tif", "w", **p) as o:
    o.write(cls, 1)
    o.update_tags(classes="0=unused 1=stable ground 2=vegetation 3=tip")
print(f"{PAIR} stable ground: {stable.sum()*res*res:,.0f} m2 ({stable.sum()/valid.sum():.0%} of overlap); vegetation {np.mean(vegetation[valid]):.0%}")
