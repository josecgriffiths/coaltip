"""Experiment: align every drone survey to the Welsh Government LiDAR instead of to each other.

Question: does aligning each survey on its own to the national LiDAR (a fixed, independent reference) give
better change detection than the current pairwise method?

LiDAR: Welsh Government 2020-2022 LiDAR DTM (bare earth), averaged to 2 m by the coal tip mapping project
(qgis/rasters/dtm_2m_m.tif), cropped here to the drone surveys around the Nant yr Odyn tip plus 60 m.

For each survey, on reference ground (outside the tip with a 20 m buffer, not trees or scrub in that survey,
>30 m from its edge, slope < 40 deg):
  A  7-parameter similarity fitted to the LiDAR heights (surfaces smoothed to the LiDAR's 2 m scale)
  B  A + a sideways shift against the LiDAR (Nuth & Kaab 2011, xDEM)
  C  B + a smooth "bowl" (2nd-order surface) fitted to the remaining height error on reference ground,
     to remove doming; the tip is never used for it
Then every pair of surveys is compared as the website does (per-pixel level of detection, tip only,
patches >= 5 m2), with the sideways error measured from the aerial images exactly as in the main pipeline.

Run:  COALTIP_INPUT=<folder with the Pix4D files> python experiments/lidar_alignment.py <lidar dtm tif>
Needs the main pipeline's work/ folder (01_prepare.py output). Writes outputs/lidar_experiment/.
"""
import json, sys, time, warnings, itertools
from pathlib import Path
import numpy as np, rasterio, xdem
from rasterio.warp import reproject, Resampling, transform_bounds
from rasterio.windows import from_bounds
from rasterio.features import rasterize
from rasterio.transform import Affine
from scipy import ndimage as ndi
from shapely.geometry import Polygon, mapping
from shapely import affinity

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
from simtrans import Sim3, fit, apply, nmad
from vegetation import tall_or_rough, dilate
from horizontal import tile_offsets, summarise
from frames import horizontal_affine
warnings.filterwarnings("ignore")

WORK = HERE / "work"; OUT = HERE / "outputs" / "lidar_experiment"; OUT.mkdir(parents=True, exist_ok=True)
NODATA = -9999.0
KEYS = ["2024-10", "2025-03", "2026-12"]
LABEL = {"2024-10": "Oct 2024", "2025-03": "Mar 2025", "2026-12": "Dec 2026"}
E0, N0 = 475800, 5730300   # tip outline, October 2024 survey frame (as in 02_masks.py)
TIP = Polygon([(E0 + x, N0 + y) for x, y in [(200,235),(205,300),(218,350),(234,392),(255,422),(290,440),(325,448),(350,464),(385,486),
              (425,492),(462,478),(483,448),(490,400),(485,352),(476,325),(432,284),(392,244),(356,208),(322,192),(280,196),(238,208),(200,235)]])
t0 = time.time()
log = lambda *a: print(f"[{time.time() - t0:6.0f}s]", *a, flush=True)

# ---------- common grid and LiDAR on it ----------
g = rasterio.open(WORK / f"dsm_{KEYS[0]}.tif"); T, CRS, SH = g.transform, g.crs, g.shape; res = T.a
raw = {k: rasterio.open(WORK / f"dsm_{k}.tif").read(1, masked=True).filled(np.nan).astype(np.float64) for k in KEYS}
orth = {k: rasterio.open(WORK / f"ortho_{k}.tif").read() for k in KEYS}
anyvalid = np.logical_or.reduce([np.isfinite(a) for a in raw.values()])
rows, cols = np.nonzero(anyvalid)
xs, ys = T * (np.array([cols.min(), cols.max() + 1]), np.array([rows.max() + 1, rows.min()]))
bl = transform_bounds(CRS, "EPSG:27700", xs[0] - 60, ys[0] - 60, xs[1] + 60, ys[1] + 60)
with rasterio.open(sys.argv[1]) as L:
    win = from_bounds(*bl, transform=L.transform).round_offsets().round_lengths()
    crop = L.read(1, window=win).astype(np.float32); ctr = L.window_transform(win)
    crop[crop <= -1000] = np.nan
    prof = dict(driver="GTiff", width=crop.shape[1], height=crop.shape[0], count=1, dtype="float32", crs=L.crs,
                transform=ctr, nodata=NODATA, compress="deflate")
with rasterio.open(OUT / "lidar_dtm_2m_nant_yr_odyn_bng.tif", "w", **prof) as o:
    o.write(np.where(np.isfinite(crop), crop, NODATA).astype(np.float32), 1)
lid = np.full(SH, np.nan, np.float32)
reproject(np.where(np.isfinite(crop), crop, NODATA), lid, src_transform=ctr, src_crs="EPSG:27700", src_nodata=NODATA,
          dst_transform=T, dst_crs=CRS, dst_nodata=np.nan, resampling=Resampling.bilinear)
lid = lid.astype(np.float64)
log("LiDAR crop", crop.shape, "2 m cells; on grid:", np.isfinite(lid).mean().round(3), "of grid")
fl = np.where(np.isfinite(lid), lid, np.nanmedian(lid))
gy, gx = np.gradient(ndi.gaussian_filter(fl, 1.0 / res), res)
tan_slope = np.hypot(gx, gy); slope = np.degrees(np.arctan(tan_slope))

def tip_mask(poly): return rasterize([(mapping(poly), 1)], out_shape=SH, transform=T).astype(bool)

def block(a, f=8):
    H, W = a.shape; Hp, Wp = H // f * f, W // f * f
    with np.errstate(all="ignore"):
        return np.nanmean(a[:Hp, :Wp].reshape(Hp // f, f, Wp // f, f), axis=(1, 3))

def as_dem(a): return xdem.DEM.from_array(np.where(np.isfinite(a), a, NODATA).astype(np.float32), T, CRS, nodata=NODATA)

def bowl_fit(resid, mask):
    """2nd-order surface fitted robustly to residuals on reference ground (2 m blocks)."""
    r2, m2 = block(resid), block(mask.astype(float)) > 0.75
    H2, W2 = r2.shape
    yy, xx = np.mgrid[0:H2, 0:W2]; xx = (xx - W2 / 2) / W2; yy = (yy - H2 / 2) / H2
    ok = m2 & np.isfinite(r2)
    A = lambda X, Y: np.stack([np.ones_like(X), X, Y, X * X, X * Y, Y * Y], -1)
    keep = ok.copy()
    for _ in range(4):
        coef, *_ = np.linalg.lstsq(A(xx[keep], yy[keep]), r2[keep], rcond=None)
        e = r2 - A(xx, yy) @ coef
        s = nmad(e[ok]); keep = ok & (np.abs(e - np.median(e[ok])) < 3 * s)
    Y, X = np.mgrid[0:SH[0], 0:SH[1]]
    X = ((X + 0.5) / 8 - 0.5 - W2 / 2) / W2; Y = ((Y + 0.5) / 8 - 0.5 - H2 / 2) / H2
    surf = A(X, Y) @ coef
    return surf - np.median(surf[mask]), coef   # keep the vertical offset with the similarity fit

# ---------- align each survey to the LiDAR ----------
tipbuf_base = tip_mask(TIP.buffer(20))
surf, info, H_aff, SIMB = {}, {}, {}, {}
for k in KEYS:
    a = raw[k]
    valid = np.isfinite(a) & np.isfinite(lid)
    inner = ndi.distance_transform_edt(np.isfinite(a)) * res >= 30
    veg_raw = dilate(tall_or_rough(a, res)[0], res)
    # the tip outline is in the October frame; surveys can sit a few metres off before alignment -> 20 m buffer
    stable0 = valid & inner & ~tipbuf_base & ~veg_raw & (slope < 40)
    vz = float(np.nanmedian((a - lid)[stable0]))
    simA = fit(lid, a, T, stable0, init=[0, 0, -vz, 0, 0, 0, 0], smooth_m=1.0)
    sA = apply(simA, a, T).astype(np.float64)
    veg = dilate(tall_or_rough(sA, res)[0], res)
    stable = np.isfinite(sA) & np.isfinite(lid) & ndi.binary_erosion(inner, iterations=4) & ~tipbuf_base & ~veg & (slope < 40)
    nk = xdem.coreg.NuthKaab(max_iterations=20)
    nk.fit(as_dem(lid), as_dem(sA), inlier_mask=stable, random_state=42)
    af = nk.meta["outputs"]["affine"]
    simB = Sim3(simA.p.copy(), simA.c); simB.p[0] += af["shift_x"]; simB.p[1] += af["shift_y"]
    sB = apply(simB, a, T).astype(np.float64)
    dzB = float(np.nanmedian((sB - lid)[stable])); simB.p[2] -= dzB; sB -= dzB
    bowl, coef = bowl_fit(sB - lid, stable)
    sC = sB - bowl
    def vs_lidar(s):
        d2 = block(s - lid)[block(stable.astype(float)) > 0.75]
        return {"nmad_2m_m": float(nmad(d2)), "median_m": float(np.nanmedian(d2)), "n_2m_cells": int(np.isfinite(d2).sum())}
    surf[k] = {"A": sA, "B": sB, "C": sC}
    H_aff[k] = horizontal_affine(simB); SIMB[k] = simB
    info[k] = {"stable_area_ha": float(stable.sum() * res * res / 1e4), "raw_offset_m": vz,
               "similarity": {kk: float(v) for kk, v in simA.describe().items()},
               "nuth_kaab_shift_m": [float(af["shift_x"]), float(af["shift_y"])],
               "bowl_range_on_tip_m": float(np.ptp(np.percentile(bowl[tip_mask(TIP)], [2, 98]))),
               "vs_lidar": {"A": vs_lidar(sA), "B": vs_lidar(sB), "C": vs_lidar(sC)}}
    log(k, "stable %.1f ha" % info[k]["stable_area_ha"], "NK shift %.2f %.2f" % tuple(info[k]["nuth_kaab_shift_m"]),
        {v: round(info[k]["vs_lidar"][v]["nmad_2m_m"], 3) for v in "ABC"}, "bowl on tip %.2f m" % info[k]["bowl_range_on_tip_m"])

# tip outline in the LiDAR frame: move the October-frame outline with October's own alignment
TIP_L = affinity.affine_transform(TIP, [H_aff["2024-10"].a, H_aff["2024-10"].b, H_aff["2024-10"].d, H_aff["2024-10"].e, H_aff["2024-10"].c, H_aff["2024-10"].f])
tipL = tip_mask(TIP_L)

def warp_ortho(k):
    out = np.zeros_like(orth[k])
    for b in range(4):
        reproject(orth[k][b], out[b], src_transform=H_aff[k] * T, src_crs=CRS, dst_transform=T, dst_crs=CRS, resampling=Resampling.bilinear)
    return out
orthoL = {k: warp_ortho(k) for k in KEYS}

def significant(dod, lod, assess, minpx=80):
    sgn = np.zeros(dod.shape, np.int8)
    ok = assess & np.isfinite(dod)
    sgn[ok & (dod <= -lod)] = -1; sgn[ok & (dod >= lod)] = 1
    for s in (-1, 1):
        lab, n = ndi.label(sgn == s, structure=np.ones((3, 3)))
        if n:
            sizes = ndi.sum(np.ones_like(lab), lab, range(1, n + 1))
            small = np.isin(lab, np.nonzero(sizes < minpx)[0] + 1)
            sgn[small] = 0
    return sgn

# ---------- compare every pair ----------
pairs = {}
for a, b in itertools.combinations(KEYS, 2):
    inner = (ndi.distance_transform_edt(np.isfinite(raw[a]) & np.isfinite(raw[b])) * res >= 30)  # approx. (raw frames)
    veg = dilate(tall_or_rough(surf[a]["B"], res)[0] | tall_or_rough(surf[b]["B"], res)[0], res)
    usable = inner & ~tip_mask(TIP_L.buffer(20)) & ~veg
    img = summarise(tile_offsets(orthoL[a], orthoL[b], T, usable))
    sh = img["sigma_h_m"]
    pairs[f"{a}_to_{b}"] = {"image_check": img}
    # D (hybrid): heights and tilt from the LiDAR (B), sideways from matching the two surveys' images
    simD = Sim3(SIMB[b].p.copy(), SIMB[b].c); simD.p[0] += img["mean_east_m"]; simD.p[1] += img["mean_north_m"]
    sD = apply(simD, raw[b], T).astype(np.float64)
    oD = np.zeros_like(orth[b])
    for bb in range(4):
        reproject(orth[b][bb], oD[bb], src_transform=horizontal_affine(simD) * T, src_crs=CRS, dst_transform=T, dst_crs=CRS, resampling=Resampling.bilinear)
    imgD = summarise(tile_offsets(orthoL[a], oD, T, usable))
    pairs[f"{a}_to_{b}"]["image_check_D"] = imgD
    variants = {"B": (surf[b]["B"], sh), "C": (surf[b]["C"], sh), "D": (sD, imgD["sigma_h_m"])}
    for v, (sb, sh) in variants.items():
        d = sb - (surf[a]["C"] if v == "C" else surf[a]["B"])
        st = usable & (slope < 40) & np.isfinite(d)
        d -= np.median(d[st])                                 # same re-centring as the main pipeline
        n_ = nmad(d[st])
        lod = 1.96 * np.sqrt(n_ ** 2 + (sh * tan_slope) ** 2)
        assess = tipL & ~veg & inner
        sgn = significant(d, lod, assess)
        g_ = assess & np.isfinite(d)
        pairs[f"{a}_to_{b}"][v] = {
            "nmad_m": float(n_), "sigma_h_m": float(sh), "lod_flat_m": float(1.96 * n_),
            "lod_35_m": float(1.96 * np.hypot(n_, sh * np.tan(np.radians(35)))),
            "stable_p95_m": float(np.percentile(np.abs(d[st]), 95)),
            "stable_frac_beyond_lod": float(np.mean(np.abs(d[st]) > lod[st])),
            "tip_median_m": float(np.median(d[g_])), "tip_lower_pct": float(100 * np.mean(sgn[g_] < 0)),
            "tip_higher_pct": float(100 * np.mean(sgn[g_] > 0))}
        np.save(OUT / f"dod_{a}_to_{b}_{v}.npy", d.astype(np.float32))
    log(a, "->", b, "sigma_h %.2f" % sh, {v: {kk: round(pairs[f'{a}_to_{b}'][v][kk], 3) for kk in ("nmad_m", "lod_flat_m", "tip_median_m", "tip_lower_pct", "tip_higher_pct")} for v in "BCD"})

# with every survey aligned to the same reference, the three comparisons agree exactly by construction;
# the per-survey whole-tip offset against the LiDAR replaces the closure check
for v in ("A", "B", "C"):
    for k in KEYS:
        d = surf[k][v] - lid
        m = tipL & np.isfinite(d) & ~dilate(tall_or_rough(surf[k][v], res)[0], res)
        info[k].setdefault("tip_vs_lidar_median_m", {})[v] = float(np.median(d[m]))

json.dump({"lidar": {"source": "Welsh Government LiDAR 2020-2022 DTM, 2 m average (coal tip mapping project)",
                     "crop_bng": [round(v, 1) for v in bl]}, "surveys": info, "pairs": pairs,
           "tip_outline_lidar_frame_utm": mapping(TIP_L)}, open(OUT / "report.json", "w"), indent=1)
log("done")
