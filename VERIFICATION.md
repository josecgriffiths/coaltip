# Verification of the change-detection workflow

This file records how the processing and the website were checked before publication: what was tested, what was found, and what was changed as a result.

## 1. What the workflow does (and nothing more)

1. **Common grid.** Both Pix4D DSMs and orthomosaics are resampled to one 0.25 m grid (UTM 30N).
2. **Reference ground.** 4.4 ha of ground assumed unchanged is selected. Excluded: the tip, trees and scrub, slopes over 40°, and anything within 30 m of a survey edge.
3. **Alignment from heights.** A 7-parameter 3D similarity transform (shift, tilt, rotation, scale) moves March onto October. It is fitted to the reference-ground heights by robust least squares.
4. **Sideways correction from images.** Matching features in the two orthomosaics on the reference ground (never on the tip) measure any remaining sideways offset. March is shifted by that amount, then the height offset is re-centred.
5. **Threshold.** The 95% level of detection is calculated per pixel: `LoD = 1.96 × √(NMAD² + (σh × tan slope)²)`.
   - NMAD is the spread of height differences on the reference ground.
   - σh is the remaining sideways mismatch measured from the images.
6. **Change map.** October is subtracted from aligned March, square by square. A square is coloured only if all of the following hold:
   - it is on the tip;
   - it is not vegetation or survey edge;
   - its change is at least the local LoD;
   - it is part of a patch of at least 5 m² of the same sign.

The website runs only step 6, and it uses the 0.25 m grid on which the error was measured.

## 2. Automated tests (all passing)

Run with `cd processing && python -m pytest tests/` and `cd web && npm test`.

| Test | What it proves |
|---|---|
| `test_simtrans.py` (10 tests) | The transform maths is correct: forward/inverse round trip, pixel-centre sampling, NMAD. A known transform, including a 300 m offset, 0.28° tilt and scale, is recovered to within 5 cm. Aligning an unchanged surface leaves no false change. A planted 2 m hole is measured as 2 m. |
| `test_pipeline_end_to_end.py` (37 checks: 12 per comparison plus the index) | The real scripts 01 to 04 and the website's own detection code are run on three synthetic surveys with a known misalignment and known changes. Results: the transform is recovered; a 1.5 m slump and a 1.2 m deposit are detected (over 95% of their area) with the right sign and in the right place (within 1 m); a 0.1 m change below the threshold is not reported; fewer than 0.1% of other tip pixels are coloured; trees are masked; the image check finds no residual offset; the threshold is self-consistent. |
| `web/tests/significance.test.mjs` (8 tests) and `grid.test.mjs` (2 tests) | The website rule: the threshold is inclusive; the 5 m² patch filter works; diagonal pixels join a patch; raised and lowered patches never merge; masked, outside-tip and no-data pixels are never coloured; the per-pixel threshold is honoured; large values are not clipped. |

### Three surveys and every pair of dates

`test_pipeline_end_to_end.py` builds three synthetic surveys (October, March, December), each with its own known misalignment (December is moved differently from March and covers a wider area). Changes are planted at different dates: a slump and a deposit appear in March, a gully only in December. The whole pipeline (`run_all.py`) and the website's detection code are then checked for **each** of the three comparisons (37 checks in total):

- October to March shows only the slump and deposit; October to December shows all three; March to December shows only the gully. A change from other dates must read as zero (within 8 cm) and must not be coloured.
- Each fitted alignment matches the true transform between that pair of surveys to within 10 cm.
- Every detected change is drawn within 1 m of where it was planted, including March to December, which is drawn on the map through the March-onto-October alignment (`frames.py`).
- A deliberately broken version of `frames.py` (ignoring the map frame) was run against these tests: the March to December placement test failed, as it should. The real code passes.
- `index.json` lists the surveys and comparisons in order.

`web/tests/grid.test.mjs` checks that the hover readout finds the right square on grids that are very slightly rotated (as comparisons drawn through another survey can be).

The October to March results on the real data are **identical, bit for bit,** before and after the change to multiple surveys.

## 3. Problems found and fixed

1. **Biased alignment with noisy surfaces (significant).** Fitting heights by interpolating a noisy reference surface pulled the rotation and scale off. On synthetic data with 0.15 m pixel noise, this caused about 0.5 m of sideways error. **Fix:** both surfaces are lightly smoothed (σ = 0.5 m) before fitting; the unsmoothed data is used for the change map. The error fell to under 1 cm. A regression test (`test_fit_is_unbiased_with_noisy_surfaces`) fails without the fix.
2. **Sideways position poorly fixed by heights (significant).** On the real data, fits that matched the reference ground equally well (NMAD about 0.33 m) placed the tip up to about 1 m apart sideways. On steep tip faces this produced false "raised" areas. **Fix:** an independent sideways check from the orthomosaics (step 4), plus a slope-dependent threshold (step 5).
3. **Vegetation mask built before alignment (minor).** March trees were masked about 2 m from where they sit after alignment. **Fix:** the mask is rebuilt from the aligned March surface. This affected under 1% of coloured pixels.
4. **Resampling between statistics and map (minor).** The map used 0.5 m squares while the error was measured at 0.25 m. **Fix:** the map now uses the same 0.25 m grid. A consistency check in `04_export_web.py` confirms the error on the exported grid matches.
5. **Dead code removed.** Unused rendering, volume and profile functions, and unused data files (earlier-step change maps, DSMs, the March hillshade), were removed from the website.

6. **Image tiles placed on a sparse lattice (significant, found 3 Dec 2026).** Adding the December survey widened the shared grid, which moved the 32 m image tiles by a few metres. That alone changed the October to March sideways correction by up to 0.5 m and σh from 0.65 to 0.74 m. Testing four lattice positions 4 m apart gave σh from 0.68 to 0.95 m, from only 13 to 29 usable tiles each. **Fix:** tiles now sit on a fixed map lattice and overlap heavily (a new tile every 4 m: about 300 to 1,200 usable tiles per comparison). Shifting that lattice by 1, 2 or 3 m now changes σh by at most 0.09 m and the remaining mean offset by at most 0.16 m. For October to March, σh is now 0.70 m (previously reported 0.65 m), the threshold is 0.66 m on flat ground and 1.17 m at 35°, and the tip result is unchanged (0.04% lower, 0.11% higher).

## 4. Independent check in CloudCompare

CloudCompare 2.11.3 was run on Pix4D's simplified 3D meshes, a different product from the DSMs. The scripts are in `verification/cloudcompare/`.

1. **Mesh positions.** The meshes are in local coordinates. Each mesh's offset was recovered by fitting it to its own DSM. The residual spread was 0.25 m (October) and 0.20 m (March), which is consistent with mesh simplification.
2. **ICP from scratch.** CloudCompare ICP (rigid, and with scale) was run on reference-ground points only, starting from a vertical shift alone:

| Alignment | Reference ground: height spread | Tip: height spread | Tip: slope-direction signal* |
|---|---|---|---|
| Height fit only (step 3) | 0.33 m | 0.47 m | 0.60 m |
| **Final (step 4: heights + image sideways correction)** | **0.34 m** | **0.27 m** | **0.31 m** |
| CloudCompare ICP, rigid | 0.33 m | 0.73 m | 1.17 m |
| CloudCompare ICP, with scale | 0.33 m | 0.75 m | 1.11 m |

\*The amplitude of height difference that varies with which way a slope faces. It is the signature of a sideways misalignment.

All methods fit the reference ground equally well. This is the core limitation of working without ground control: heights alone do not fix the sideways position. The image-based sideways correction, which is measured off the tip, is the only option that also makes the tip consistent.

3. **ICP refinement from our final alignment.** CloudCompare moved it a further 0.25 m median (95th percentile 0.33 m), smaller than the sideways uncertainty σh = 0.70 m used in the threshold.
4. **Cloud-to-mesh distances (CloudCompare C2M).** These measure the 3D distance from the aligned March surface to the October mesh:
   - reference ground: median −0.03 m, spread 0.28 m;
   - tip: median +0.14 m, spread 0.24 m.

   CloudCompare's own ICP result left a tip spread of 0.66 m.

5. **Recomputed for the current alignment (3 Dec 2026).** After fix 6, the October to March alignment moved by about 6 cm. The cloud-to-mesh distances were recomputed in CloudCompare: reference ground median −0.03 m, spread 0.28 m; tip median +0.14 m, spread 0.25 m (previously 0.24 m). The ICP runs were not repeated; they started from scratch, or from an alignment 6 cm away.

The CloudCompare check has not yet been run for the December 2026 comparisons (no December mesh supplied).

## 5. Result on the real data

| | Value |
|---|---|
| Height spread on reference ground (NMAD) | 0.34 m |
| Remaining sideways mismatch (images, σh) | 0.70 m |
| Threshold | 0.66 m flat, 0.83 m at 20°, 1.17 m at 35° |
| Reference ground passing the threshold by chance | 2.9% |
| Tip open ground with significant lowering | 0.04% (2 patches, about 8 m² each) |
| Tip open ground with significant raising | 0.11% (5 patches, 5 to 19 m²) |

**Conclusion:** at this method's sensitivity, no ground movement on the tip can be identified between October 2024 and March 2025.

## 6. Remaining limitations

- No ground control means accuracy cannot be independently verified against surveyed points.
- σh comes from matched image tiles on reference ground; only about 15% of tiles match well for October to March (leaf-on vs leaf-off). It includes image-matching noise, so it is probably conservative.
- The tip's open ground still sits a median +0.23 m above October. That is well inside the threshold, but it could be a small systematic distortion.
- The meshes and DSMs come from the same Pix4D projects, so the CloudCompare check is independent in method but not in source data.

## 7. Three surveys (December 2026 added)

| Comparison | NMAD | σh | Threshold flat / 35° | Reference ground 95% within | Tip lower | Tip higher | Whole-tip median |
|---|---|---|---|---|---|---|---|
| Oct 2024 to Mar 2025 | 0.34 m | 0.70 m | 0.66 / 1.17 m | ±0.69 m | 0.04% | 0.11% | +0.23 m |
| Oct 2024 to Dec 2026 | 0.35 m | 0.56 m | 0.69 / 1.04 m | ±0.77 m | 5.0% | 0.45% | −0.09 m |
| Mar 2025 to Dec 2026 | 0.24 m | 0.53 m | 0.47 / 0.87 m | ±0.56 m | 15.3% | 0.31% | −0.29 m |

**The three comparisons agree with each other.** October to December should equal October to March plus March to December. On the tip's open ground, the difference has a median of 0.05 m and a spread (NMAD) of 0.12 m; on reference ground, 0.02 m and 0.08 m. This is an independent check of the alignments: each pair was aligned separately.

**The March 2025 model sits high over the tip.** Splitting the whole-tip medians into one offset per survey (closure 0.006 m) gives October −0.05 m, March +0.17 m, December −0.13 m. The March surface is about 0.2 to 0.3 m higher over the tip than both other surveys, while the reference ground matches. This is most likely a distortion of the March model, not ground movement. Because March to December has the lowest threshold (0.47 m), much of the widespread pale lowering in that comparison is this offset; October to December, which does not involve March, does not show it. The website shows a caution on any comparison where the whole tip is offset by at least half the flat-ground threshold.

**Clear change between March 2025 and December 2026.** Both December comparisons show the same large lowering on the east side of the tip (about 730 m², median −2.9 m, up to −6.2 m) and linear changes along the track at the south-east foot of the tip. The December aerial image shows earthworks there: a new, wider surfaced track, cleared ground and stockpiled stone. The October to March comparison shows none of this, so it happened after March 2025. It is consistent with works on site rather than a slope failure, but it should be confirmed with the landowner or council.

**Reference ground in the December comparisons** passes the threshold by chance slightly more often than 5% (5.1% and 5.5%), and 95% of its differences fall within ±0.77 m and ±0.56 m, a little wider than the flat-ground thresholds (0.69 m and 0.47 m). The error has heavier tails than a normal distribution, so single small patches near the threshold should not be over-interpreted.

## 8. Checks before publishing (3 Dec 2026)

- **Vegetation labels.** The per-survey vegetation bits add up exactly to the vegetation mask used for the statistics (checked in `04_export_web.py`; 0 pixels differ). Example: a shrub present in October 2024 and March 2025 and cleared by December 2026 is labelled "trees or scrub in October 2024, not in December 2026" and stays not assessed, because the October surface there is the top of the shrub, not the ground.
- **Adjusted view (March 2025 to December 2026).** Removing the whole-tip offset (−0.29 m) reduces the lowering shown from 15.3% to 5.1% of the tip's open ground, close to October 2024 to December 2026 (5.0%), which does not involve the March model. The as-measured value is always shown in the hover readout.
- **Privacy.** The aerial images on the website are 20 cm per pixel. The site is open moorland with no houses or gardens in the surveyed area; a few vehicles near the site entrance are a handful of pixels across and cannot be identified, and no people are recognisable. No blurring was needed.

## 9. Experiment: aligning each survey to the national LiDAR (4 Dec 2026)

Script: `processing/experiments/lidar_alignment.py`; results: `processing/outputs/lidar_experiment/report.json`.
Reference: Welsh Government LiDAR 2020-2022 bare-earth DTM, 2 m (from the coal tip mapping project), cropped to the
drone surveys around the tip plus 60 m (`lidar_dtm_2m_nant_yr_odyn_bng.tif`, 344 x 375 cells). The 1 m DTM and DSM
tiles could not be downloaded from this environment.

Variants: B = similarity + sideways shift (Nuth & Kaab), both against the LiDAR; C = B + a smooth bowl fitted to
the remaining error on reference ground; D = B for heights and tilt, sideways from matching the two surveys' images.

| Comparison | Current (pairwise) NMAD / sigma_h | LiDAR B NMAD / sigma_h | LiDAR C | Hybrid D | Tip median: current / B |
|---|---|---|---|---|---|
| Oct 2024 to Mar 2025 | 0.34 / 0.70 m | 0.31 / 0.94 m | 0.27 m, 1.8% false raising | 0.32 / 0.82 m | +0.23 / +0.26 m |
| Oct 2024 to Dec 2026 | 0.35 / 0.56 m | 0.34 / 0.73 m | 0.28 m, 8.7% false raising | 0.34 / 0.70 m | -0.09 / -0.19 m |
| Mar 2025 to Dec 2026 | 0.24 / 0.53 m | 0.23 / 0.69 m | 0.19 m | 0.25 / 0.55 m | -0.29 / -0.37 m |

Findings:
- Heights: slightly less noise against the LiDAR (NMAD 0.01 to 0.03 m lower). Small gain.
- Sideways: worse. After LiDAR alignment the surveys still disagree by about 0.6 m sideways (image check), and
  sigma_h rises by 0.14 to 0.24 m. A 2 m bare-earth model has too little sharp detail on gentle ground to fix
  sideways position; matching the surveys' own images does this better.
- The bowl (doming) correction lowers the noise on reference ground but invents raised areas on the tip
  (up to 8.7%), because a surface fitted around the tip is extrapolated across it. Rejected.
- The March tip offset is not removed (+0.26 / -0.37 m, against +0.23 / -0.29 m now).
- Against the LiDAR, March fits reference ground best (NMAD 0.12 m against 0.33 m October and 0.23 m December).
  The drone measures the vegetation surface and the LiDAR model is bare earth, so bracken and grass on reference
  ground bias the fit, most in leaf-on October. Whole-tip offsets against the LiDAR (October -0.32, March -0.11,
  December -0.53 m) are therefore confounded and cannot say which model is distorted.

Conclusion: with the 2 m bare-earth DTM, LiDAR alignment does not beat the current method. Keep pairwise alignment
with the image-based sideways correction as the standard. Use the LiDAR for (1) a common national position and
height datum, (2) an independent per-survey quality check, and retest with the 1 m DSM and DTM, which allow
reference ground to be limited to truly bare surfaces (where DSM equals DTM).
