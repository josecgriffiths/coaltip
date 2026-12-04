# TipAware: drone change detection on a South Wales coal tip (Nant yr Odyn), without ground control

Research by Joseph Griffiths.

This project compares drone surveys of the same tip and works out which differences are real. Any two survey dates can be compared; every pair is aligned and tested on its own. There are two parts:

- `processing/`: Python scripts that align the two surveys and calculate the change.
- `web/`: the web page (Vite + MapLibre) that shows the results.

## 1. Input data

| | October 2024 | March 2025 | December 2026 |
|---|---|---|---|
| Drone | DJI Mini 2 | DJI Mini 3 | DJI Mini 4 Pro |
| Software | Pix4Dmapper | Pix4Dmapper | Pix4Dmapper |
| Outputs used | DSM + orthomosaic | DSM + orthomosaic | DSM + orthomosaic |
| Resolution | 4.9 cm | 5.4 cm | read from the files |
| Coordinate system | WGS 84 / UTM 30N (EPSG:32630) | same | same |
| Ground control | none | none | none |
| Area | | | slightly wider than the earlier surveys |

Without ground control, each model is positioned only by the drone's own consumer-grade GNSS. The raw heights differ by about 300 m (October about 495 m, March about 193 m), and the models are also shifted and tilted relative to each other.

## 2. Processing, step by step

Run everything with `python run_all.py`. It runs `01` once for all surveys, then `02` to `04` for every pair of surveys (the later survey is always moved onto the earlier one), and writes `web/public/data/index.json`, which lists the comparisons for the website's date pickers. `config.py` holds the paths, the list of surveys and the settings.

**December 2026 files:** Pix4D exported 2.43 cm pixels (about 0.9 GB per file). They were block-averaged 5 x 5 to 12.15 cm on the laptop before upload, keeping the same corner and coordinate system (`processing/tools/shrink_pix4d.py`). The pipeline then averages to 0.25 m as for the other surveys.

**Water flow (`06_water_flow.py`, `water.py`):** for each survey, a 1 m ground surface (the drone survey where it shows open ground away from its edges, the Welsh Government LiDAR bare-earth model under trees and scrub and for 600 m around) is routed downhill with pysheds: depressions filled, D8 and D-infinity flow, hollows at least 0.15 m deep and 20 m². The website's "Show water flow" switch shows it for the later survey of the pair. Needs the LiDAR file: `set COALTIP_LIDAR=C:\path\to\lidar_dtm.tif` (British National Grid; Open Government Licence v3.0, "Contains Welsh Government LiDAR data © Crown copyright"). Without it the step is skipped. It shows where water would run, not how much: it is not a flood model and cannot see drains or culverts.

**Adding a survey:** put its Pix4D DSM and orthomosaic in the input folder, add one line to `SURVEYS` in `config.py`, and run `python run_all.py`.

**Map position of each comparison (`frames.py`):** each comparison is aligned in its earlier survey's own frame. Comparisons that start at the first survey (October 2024) are drawn as they are. Comparisons that start later are drawn through the alignment of that survey onto October 2024, so a feature appears in the same place whichever dates are chosen. Only the map position (the GeoTIFF transform) changes; the change values are never resampled.

### Step 01: put both surveys on one grid (`01_prepare.py`)
- Both DSMs and orthomosaics are resampled onto a single shared 0.25 m grid in UTM 30N.
- The grid covers the full extent of both surveys.
- Resampling uses averaging, so each 0.25 m cell is the mean of the roughly 25 original 5 cm pixels inside it. This also reduces photogrammetric noise.

### Step 02: decide what counts as stable ground (`02_masks.py`)
The alignment must only use ground that has not changed. A pixel counts as **stable ground** only if all of the following are true:
1. **In both surveys**, and at least **30 m from the edge** of either one. Pix4D produces false interpolated shapes ("fins") up to about 30 m in from the edges.
2. **Outside the tip outline.** The tip is the thing being monitored, so it must not be used to align itself. The outline was digitised by hand from the March hillshade, deliberately generously, and is saved as `outputs/tip_polygon_utm30n.geojson`.
3. **Not vegetation in either survey.** A pixel counts as vegetation if:
   - it is more than 1.5 m above the estimated bare ground (estimated with a 12 m morphological opening of the DSM), **or**
   - its surface roughness is above 0.3 m (the RMS of the DSM minus a 1 m Gaussian-smoothed copy).

   The vegetation mask is then grown outwards by 1 m.
4. **Slope below 40°**, because very steep cells are unreliable.

This leaves about 4.4 ha of stable ground, mainly grassland, tracks and low moorland around the tip.

### Step 03: align March onto October and set the threshold (`03_coregister.py`)
October 2024 is the reference; March 2025 is moved onto it using reference ground only.

| Step | Correction | How |
|---|---|---|
| 0 | None | Raw difference (about -298.7 m) |
| 1 | Height offset | Median difference on reference ground |
| 2 | + sideways shift from heights | Nuth & Kaab (2011) via xDEM. Reported for comparison; it is confused by the tilt |
| 3 | + tilt, rotation, scale | 7-parameter 3D similarity fitted to reference-ground heights by robust least squares, on surfaces lightly smoothed (sigma 0.5 m) to avoid a noise-induced bias (`simtrans.py`) |
| 4 | + sideways correction from images (used) | Features in the two orthomosaics are matched by phase correlation in overlapping 32 m tiles (one every 4 m) on reference ground only (`horizontal.py`). March is shifted by the mean offset and the height offset is re-centred |

Heights on gently sloping ground say little about sideways position, which is why step 4 exists: several fits match the reference ground equally well but place the tip up to about 1 m apart (see `VERIFICATION.md`).

**Level of detection, per pixel:** `LoD = 1.96 x sqrt(NMAD^2 + (sigma_h x tan(slope))^2)`
- NMAD: robust spread of height differences on reference ground after step 4 (0.34 m)
- sigma_h: remaining sideways mismatch between the orthomosaics after step 4, because a sideways error dx on a slope looks like a height change dx x tan(slope)

| Comparison | NMAD | sigma_h | LoD flat / 20 deg / 35 deg | Reference ground: 95% within / passing by chance |
|---|---|---|---|---|
| Oct 2024 to Mar 2025 | 0.34 m | 0.70 m | 0.66 / 0.83 / 1.17 m | +/-0.69 m / 2.8% |
| Oct 2024 to Dec 2026 | 0.35 m | 0.56 m | 0.69 / 0.80 / 1.04 m | +/-0.77 m / 5.1% |
| Mar 2025 to Dec 2026 | 0.24 m | 0.53 m | 0.47 / 0.61 / 0.87 m | +/-0.56 m / 5.5% |

Two diagnostics are reported but never used: a polynomial "deramp" (lifts the tip) and an extra shift fitted on the tip itself (circular).

### Step 04: export for the web (`04_export_web.py`)
Writes, on the same 0.25 m grid as the statistics: the change map (`dod_4_final.tif`, Int16 cm), the per-pixel threshold (`lod.tif`), a mask raster (bits: 1 reference ground, 2 vegetation from the aligned surfaces, 4 tip, 8 survey edge), the October hillshade, both orthomosaics (March moved with the final transform), the tip outline and `meta.json`.

### Tests
`cd processing && python -m pytest tests/` (47 tests) and `cd web && npm test` (10 tests). They run the real pipeline and the website's detection code on three synthetic surveys with known, different misalignments and known changes at different dates, and check every pair of dates. See `VERIFICATION.md` for what they cover and what they found.

## 3. The web page

A full-screen map app with a loading screen (an animated drone scanning a coal tip) and four views in the top bar. Each view has its own link (`#change`, `#compare`, `#method`, `#limitations`). **From** and **To** pickers on the map card choose the two survey dates; the choice is kept in the address (`?from=2024-10&to=2026-12`) so a comparison can be shared, and every number, label and map on the page follows it. By default the first and latest surveys are compared.

- **Change detection** (default): the final aligned change map, framed on the tip. Only the tip is assessed (the area outside the tip boundary is dimmed). Only changes at least as large as the local 95% threshold (larger on steep ground), in patches of at least 5 m², are coloured, in four classes each way (pink to dark crimson = lower in March, cyan to dark blue = higher). Trees, scrub and survey edges are "not assessed". Switches in the legend turn the change layer off, hide raised areas, and swap the white shaded relief for the March 2025 aerial image, so changes can be seen against the real ground. The legend is on the right; a card on the left gives the key figures and states it is not a stability assessment. Hover for the value at any point.
- **Hover labels for areas not assessed** say which survey had trees or scrub (mask bits 16 and 32), e.g. "trees or scrub in October 2024, not in December 2026".
- **Whole-tip offset caution and adjusted view**: when the tip as a whole differs by at least half the flat-ground threshold (currently only March 2025 to December 2026), a caution explains it is likely model distortion and offers a switch to remove that offset. The adjusted view is labelled in the legend, summary and hover readout, which also gives the value as measured.
- **Link preview**: `web/public/og-image.png` plus Open Graph tags. On Vercel the image URL is made absolute from `VERCEL_PROJECT_PRODUCTION_URL`; set `SITE_URL` in the Vercel project to use a custom domain instead.
- **Compare surveys**: full-screen swipe between the October and aligned March aerial images.
- **Method**: survey details, why alignment was needed, the five steps, and a table of how much each correction reduced the error.
- **Limitations**: lack of ground control first, then the other limitations and recommendations for operational monitoring.

Method and Limitations open as panels over the map; press Esc or click outside to close. The basemap is Esri World Imagery, which needs no API key. All numbers are read from `meta.json`.

## 4. Verification
See `VERIFICATION.md`: automated tests, the problems they found, and an independent check of the alignment in CloudCompare using the Pix4D meshes (scripts in `verification/cloudcompare/`).

## 5. Point clouds and CloudCompare (M3C2)

The web page uses a DEM of Difference (DoD): two raster surfaces subtracted cell by cell. CloudCompare's M3C2 compares the point clouds directly, measuring along the local surface normal, which suits steep tip faces better and gives a per-point level of detection.

1. Export the densified point clouds (.las) from both Pix4D projects.
2. Align March onto October with the same transform used here, either:
   - `python processing/05_pointcloud_alignment.py "<March cloud>.las"` (writes `..._aligned_to_2024-10.las`), or
   - in CloudCompare, Edit > Apply transformation, pasting the matrix from `processing/outputs/alignment_matrix_cloudcompare.txt` (use the global-shift version and accept the same global shift when opening the files).
3. Remove vegetation from both clouds (e.g. the CSF ground filter plugin).
4. Clip both clouds to the tip boundary (`processing/outputs/tip_polygon_utm30n.geojson`).
5. Run M3C2 with October as reference, setting the registration error to that comparison's stable-ground NMAD, and remember its sideways uncertainty (sigma_h, table above). Typical starting scales: normal 1 to 2 m, projection 0.5 to 1 m.
6. Export the M3C2 distances and the "significant change" field; these can be gridded and added to the web page as another layer.

## 6. Running it yourself

**Processing** (Python 3.10+; conda is easiest on Windows):
```
conda create -n coaltip -c conda-forge python=3.11 xdem rasterio scipy pyproj pillow
conda activate coaltip
cd processing
set COALTIP_INPUT=C:\path\to\folder\with\the\Pix4D\tifs
python run_all.py
```
Outputs go to `processing/outputs/pairs/<comparison>/` (GeoTIFFs for QGIS) and `web/public/data/` (files for the web page, one folder per comparison under `pairs/`).

**Web page** (Node 18 or newer):
```
cd web
npm install
npm run dev            # local preview at http://localhost:5173
npm run build          # normal site in web/dist (upload this folder, or deploy to Vercel)
npm run build:single   # one self-contained HTML file: coaltip-change-viewer.html
```

For a personal website, uploading the contents of `web/dist` as a sub-folder (e.g. `/coal-tip/`) loads faster than the 16 MB single-file version, because the browser only downloads each data file when it needs it.

## 7. References
- Höhle, J. and Höhle, M. (2009) ISPRS J. Photogramm. Remote Sens., 64(4), 398-406.
- Hugonnet, R. et al. (2022) IEEE JSTARS, 15, 6456-6472.
- James, M.R. and Robson, S. (2014) Earth Surf. Process. Landforms, 39(10), 1413-1420.
- Nuth, C. and Kääb, A. (2011) The Cryosphere, 5, 271-290.
- Wheaton, J.M. et al. (2010) Earth Surf. Process. Landforms, 35(2), 136-156.
- xDEM (GlacioHack), open-source Python package.
