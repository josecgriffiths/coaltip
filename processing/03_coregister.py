"""Step 3: move the March 2025 DSM onto the October 2024 DSM using stable ground only, then work out
how big a height change has to be before it can be trusted.

Alignment, in the order it is built up (each step is reported; step 4 is the one used for the map):
  step 0  no correction
  step 1  vertical shift (median stable-ground difference)
  step 2  + horizontal shift from heights (Nuth & Kaab 2011, via xDEM)        [reported for comparison]
  step 3  + tilt, rotation and scale: 7-parameter 3D similarity fitted to stable-ground heights
  step 4  + sideways correction measured from matching features in the two orthomosaics on stable
          ground (heights on gentle ground say little about sideways position), then the vertical
          offset is re-centred.                                                 <- used for the map

Threshold (level of detection, LoD), per pixel:
  LoD = 1.96 * sqrt(NMAD^2 + (sigma_h * tan(slope))^2)
  NMAD    = spread of height differences on stable ground after step 4
  sigma_h = remaining sideways mismatch measured from the orthomosaics after step 4
  A sideways error dx on a slope of angle a appears as a height change dx * tan(a), so steeper ground
  needs a larger threshold.

Diagnostics (reported, never used for the map):
  deramp test   a 2nd-order surface fitted to the stable-ground residuals
  tip-only test an extra shift fitted on the tip itself (circular: it assumes the tip did not move)
"""
import copy, json, warnings, numpy as np, rasterio, xdem
from rasterio.transform import Affine
from rasterio.warp import reproject, Resampling
from scipy import ndimage as ndi
from config import *
from simtrans import Sim3, fit, apply, nmad
from vegetation import tall_or_rough, dilate
from horizontal import tile_offsets, summarise
warnings.filterwarnings("ignore")

with rasterio.open(WORK / f"dsm_{REF}.tif") as d:
    prof, tr, crs = d.profile, d.transform, d.crs
    ref = d.read(1, masked=True).filled(np.nan).astype(np.float64)
raw = rasterio.open(WORK / f"dsm_{TBA}.tif").read(1, masked=True).filled(np.nan).astype(np.float64)
M = np.load(WORK / "masks.npz"); stable, tip, inner = M["stable"], M["tip"], M["inner"]
veg = M["vegetation"]          # replaced after alignment by a mask built from the aligned March surface
res = tr.a
ortho_ref = rasterio.open(WORK / f"ortho_{REF}.tif").read()
ortho_raw = rasterio.open(WORK / f"ortho_{TBA}.tif").read()


def as_dem(a):
    return xdem.DEM.from_array(np.where(np.isfinite(a), a, NODATA).astype(np.float32), tr, crs, nodata=NODATA)


def horizontal_affine(sim):
    """The sideways part of a similarity transform, as an affine for warping the orthomosaic."""
    A = sim.s * sim.R[:2, :2]; c = sim.c[:2]; t = sim.p[:2]
    b = c + t - A @ c
    return Affine(A[0, 0], A[0, 1], b[0], A[1, 0], A[1, 1], b[1])


def warp_ortho(sim):
    out = np.zeros_like(ortho_raw)
    for k in range(4):
        reproject(ortho_raw[k], out[k], src_transform=horizontal_affine(sim) * tr, src_crs=crs,
                  dst_transform=tr, dst_crs=crs, resampling=Resampling.bilinear)
    return out


def stats(dem):
    dh = dem - ref
    d = dh[stable & np.isfinite(dh)]
    n = nmad(d)
    tipg = dh[tip & ~veg & np.isfinite(dh)]
    return {"median_m": float(np.median(d)), "nmad_m": float(n), "lod95_m": float(1.96 * n),
            "tip_ground_median_m": float(np.median(tipg)), "tip_ground_nmad_m": float(nmad(tipg))}


steps = [("0_raw", "No correction", "Heights straight from each drone's GNSS.", raw, {})]

# step 1
vz = float(np.nanmedian((raw - ref)[stable]))
s1 = raw - vz
steps.append(("1_vertical", "Vertical shift", "Raise or lower the whole surface so stable ground matches.", s1, {"shift_z_m": -vz}))

# step 2 (reported only; also gives the starting point for step 3)
nk = xdem.coreg.NuthKaab(max_iterations=20)
nk.fit(as_dem(ref), as_dem(s1), inlier_mask=stable, random_state=42)
a = nk.meta["outputs"]["affine"]
s2 = nk.apply(as_dem(s1)).data.filled(np.nan).astype(np.float64)
steps.append(("2_translation", "Horizontal + vertical shift", "Slide the surface sideways too (Nuth & Kaab 2011).", s2,
              {"shift_x_m": float(a["shift_x"]), "shift_y_m": float(a["shift_y"]), "shift_z_m": float(-vz + a["shift_z"])}))

# step 3
sim3 = fit(ref, raw, tr, stable, init=[a["shift_x"], a["shift_y"], -vz + a["shift_z"], 0, 0, 0, 0])
s3 = apply(sim3, raw, tr).astype(np.float64)
steps.append(("3_similarity", "Shift + tilt + rotation + scale", "Full 3D similarity transform fitted to stable-ground heights.", s3,
              {k: float(v) for k, v in sim3.describe().items()}))

# vegetation in aligned positions (October trees + March trees after step 3)
veg_ref, _ = tall_or_rough(ref, res)
veg_tba, _ = tall_or_rough(s3, res)
veg = dilate(veg_ref | veg_tba, res) & np.isfinite(ref)
usable = inner & ~tip & ~veg            # where image features may be matched: open ground away from the tip

# step 4: sideways correction from the orthomosaics, then re-centre the height
before = summarise(tile_offsets(ortho_ref, warp_ortho(sim3), tr, usable))
sim4 = Sim3(sim3.p.copy(), sim3.c)
if before["sigma_h_m"] is not None:
    sim4.p[0] += before["mean_east_m"]; sim4.p[1] += before["mean_north_m"]
s4 = apply(sim4, raw, tr).astype(np.float64)
dz4 = float(np.nanmedian((s4 - ref)[stable]))
sim4.p[2] -= dz4; s4 -= dz4
after = summarise(tile_offsets(ortho_ref, warp_ortho(sim4), tr, usable))
steps.append(("4_final", "Plus sideways correction from the aerial images",
              "Shift measured by matching features in the two orthomosaics on stable ground.", s4,
              {**{k: float(v) for k, v in sim4.describe().items()},
               "image_shift_east_m": before.get("mean_east_m", 0.0), "image_shift_north_m": before.get("mean_north_m", 0.0)}))
print("image check before step 4:", before)
print("image check after step 4: ", after)
final = s4
veg_tba, _ = tall_or_rough(final, res)
veg = dilate(veg_ref | veg_tba, res) & np.isfinite(ref)
np.save(WORK / "vegetation_aligned.npy", veg)

report = {"reference": REF, "aligned": TBA, "grid_res_m": res, "stable_area_m2": float(stable.sum() * res * res),
          "final_key": "4_final", "similarity": {"params": sim4.p.tolist(), "centre": sim4.c.tolist()},
          "image_check": {"before_step4": before, "after_step4": after}, "steps": []}
for key, label, blurb, dem, params in steps:
    st = stats(dem); report["steps"].append({"key": key, "label": label, "blurb": blurb, **params, **st})
    print(f"{key:14s} NMAD {st['nmad_m']:.3f}  LoD95 {st['lod95_m']:.2f}  bias {st['median_m']:+.2f}  tip {st['tip_ground_median_m']:+.2f} (tip NMAD {st['tip_ground_nmad_m']:.2f})")
    p = prof.copy(); p.update(nodata=NODATA)
    with rasterio.open(WORK / f"dsm_{TBA}_{key}.tif", "w", **p) as o:
        o.write(np.where(np.isfinite(dem), dem, NODATA).astype(np.float32), 1)

# per-pixel level of detection
fin = report["steps"][-1]
sigma_h = after["sigma_h_m"] if after["sigma_h_m"] is not None else 0.0
ref_s = np.where(np.isfinite(ref), ref, np.nanmedian(ref))
gy, gx = np.gradient(ndi.gaussian_filter(ref_s, 1.0 / res), res)          # slope at ~1 m scale
tan_slope = np.hypot(gx, gy)
lod = 1.96 * np.sqrt(fin["nmad_m"] ** 2 + (sigma_h * tan_slope) ** 2)
np.save(WORK / "lod.npy", lod.astype(np.float32))
report["threshold"] = {"nmad_m": fin["nmad_m"], "sigma_h_m": sigma_h, "lod_flat_m": 1.96 * fin["nmad_m"],
                       "lod_at_20deg_m": float(1.96 * np.hypot(fin["nmad_m"], sigma_h * np.tan(np.radians(20)))),
                       "lod_at_35deg_m": float(1.96 * np.hypot(fin["nmad_m"], sigma_h * np.tan(np.radians(35))))}
print("threshold", {k: round(v, 3) for k, v in report["threshold"].items()})

# empirical checks of the threshold
dh_final = final - ref
d_st = dh_final[stable & np.isfinite(dh_final)]
tip_ground = tip & ~veg & inner
slope = np.degrees(np.arctan(tan_slope))
d_steep = dh_final[tip_ground & (slope > 30) & np.isfinite(dh_final)]
report["accuracy_check"] = {
    "stable_abs_p95_m": float(np.percentile(np.abs(d_st - np.median(d_st)), 95)),
    "stable_frac_beyond_lod": float(np.mean(np.abs(dh_final - np.median(d_st))[stable & np.isfinite(dh_final)] > lod[stable & np.isfinite(dh_final)])),
    "tip_steep_p2_5_m": float(np.percentile(d_steep, 2.5)),
    "tip_steep_p97_5_m": float(np.percentile(d_steep, 97.5)),
}
print("accuracy check", {k: round(v, 3) for k, v in report["accuracy_check"].items()})

# diagnostic 1: deramp (reported only)
d = dh_final[stable]
stable2 = stable & (np.abs(dh_final - np.nanmedian(d)) < 4 * nmad(d))
dr = xdem.coreg.Deramp(poly_order=2); dr.fit(as_dem(ref), as_dem(final), inlier_mask=stable2, random_state=42)
s_dr = dr.apply(as_dem(final)).data.filled(np.nan).astype(np.float64)
s_dr -= np.nanmedian((s_dr - ref)[stable2])
report["deramp_test"] = stats(s_dr)
print(f"{'deramp test':14s} NMAD {report['deramp_test']['nmad_m']:.3f}  tip {report['deramp_test']['tip_ground_median_m']:+.2f}  (not used)")

# diagnostic 2: how much further would the tip have to move to match itself? (circular, not used)
nk_tip = xdem.coreg.NuthKaab(max_iterations=20)
nk_tip.fit(as_dem(ref), as_dem(final), inlier_mask=tip_ground, random_state=42)
at = nk_tip.meta["outputs"]["affine"]
s_tip = nk_tip.apply(as_dem(final)).data.filled(np.nan).astype(np.float64)
def tip_frac(dem):
    dd = (dem - ref); m = tip_ground & np.isfinite(dd)
    return float(nmad(dd[m])), float(np.mean(np.abs(dd[m]) > lod[m]))
b_nmad, b_frac = tip_frac(final); a_nmad, a_frac = tip_frac(s_tip)
report["tip_local_test"] = {"shift_x_m": float(at["shift_x"]), "shift_y_m": float(at["shift_y"]), "shift_z_m": float(at["shift_z"]),
                            "shift_h_m": float(np.hypot(at["shift_x"], at["shift_y"])),
                            "tip_nmad_before_m": b_nmad, "tip_nmad_after_m": a_nmad,
                            "tip_frac_above_lod_before": b_frac, "tip_frac_above_lod_after": a_frac}
print(f"{'tip-only test':14s} extra shift {report['tip_local_test']['shift_h_m']:.2f} m; tip NMAD {b_nmad:.2f} -> {a_nmad:.2f}; "
      f"tip pixels beyond LoD {b_frac:.1%} -> {a_frac:.1%}  (not used: circular)")

# keep the useful products for QGIS
p = prof.copy(); p.update(nodata=NODATA)
with rasterio.open(OUTPUTS / f"dsm_{TBA}_aligned_to_{REF}.tif", "w", **p) as o:
    o.write(np.where(np.isfinite(final), final, NODATA).astype(np.float32), 1)
with rasterio.open(OUTPUTS / f"dod_{TBA}_minus_{REF}.tif", "w", **p) as o:
    o.write(np.where(np.isfinite(dh_final), dh_final, NODATA).astype(np.float32), 1)
with rasterio.open(OUTPUTS / "level_of_detection.tif", "w", **p) as o:
    o.write(np.where(np.isfinite(ref), lod, NODATA).astype(np.float32), 1)
json.dump(report, open(OUTPUTS / "coregistration_report.json", "w"), indent=2)
