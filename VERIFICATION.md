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
| `test_pipeline_end_to_end.py` (12 tests) | The real scripts 01 to 04 and the website's own detection code are run on synthetic surveys with a known misalignment and known changes. Results: the transform is recovered; a 1.5 m slump and a 1.2 m deposit are detected (over 95% of their area) with the right sign and in the right place (within 1 m); a 0.1 m change below the threshold is not reported; fewer than 0.1% of other tip pixels are coloured; trees are masked; the image check finds no residual offset; the threshold is self-consistent. |
| `web/tests/significance.test.mjs` (8 tests) | The website rule: the threshold is inclusive; the 5 m² patch filter works; diagonal pixels join a patch; raised and lowered patches never merge; masked, outside-tip and no-data pixels are never coloured; the per-pixel threshold is honoured; large values are not clipped. |

## 3. Problems found and fixed

1. **Biased alignment with noisy surfaces (significant).** Fitting heights by interpolating a noisy reference surface pulled the rotation and scale off. On synthetic data with 0.15 m pixel noise, this caused about 0.5 m of sideways error. **Fix:** both surfaces are lightly smoothed (σ = 0.5 m) before fitting; the unsmoothed data is used for the change map. The error fell to under 1 cm. A regression test (`test_fit_is_unbiased_with_noisy_surfaces`) fails without the fix.
2. **Sideways position poorly fixed by heights (significant).** On the real data, fits that matched the reference ground equally well (NMAD about 0.33 m) placed the tip up to about 1 m apart sideways. On steep tip faces this produced false "raised" areas. **Fix:** an independent sideways check from the orthomosaics (step 4), plus a slope-dependent threshold (step 5).
3. **Vegetation mask built before alignment (minor).** March trees were masked about 2 m from where they sit after alignment. **Fix:** the mask is rebuilt from the aligned March surface. This affected under 1% of coloured pixels.
4. **Resampling between statistics and map (minor).** The map used 0.5 m squares while the error was measured at 0.25 m. **Fix:** the map now uses the same 0.25 m grid. A consistency check in `04_export_web.py` confirms the error on the exported grid matches.
5. **Dead code removed.** Unused rendering, volume and profile functions, and unused data files (earlier-step change maps, DSMs, the March hillshade), were removed from the website.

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

3. **ICP refinement from our final alignment.** CloudCompare moved it a further 0.25 m median (95th percentile 0.33 m), smaller than the sideways uncertainty σh = 0.65 m used in the threshold.
4. **Cloud-to-mesh distances (CloudCompare C2M).** These measure the 3D distance from the aligned March surface to the October mesh:
   - reference ground: median −0.03 m, spread 0.28 m;
   - tip: median +0.14 m, spread 0.24 m.

   CloudCompare's own ICP result left a tip spread of 0.66 m.

## 5. Result on the real data

| | Value |
|---|---|
| Height spread on reference ground (NMAD) | 0.34 m |
| Remaining sideways mismatch (images, σh) | 0.65 m |
| Threshold | 0.67 m flat, 0.81 m at 20°, 1.12 m at 35° |
| Reference ground passing the threshold by chance | 2.9% |
| Tip open ground with significant lowering | 0.04% (2 patches, about 8 m² each) |
| Tip open ground with significant raising | 0.11% (5 patches, 5 to 19 m²) |

**Conclusion:** at this method's sensitivity, no ground movement on the tip can be identified between October 2024 and March 2025.

## 6. Remaining limitations

- No ground control means accuracy cannot be independently verified against surveyed points.
- σh comes from only 18 to 23 matched image tiles (leaf-on vs leaf-off images match poorly). It includes image-matching noise, so it is probably conservative.
- The tip's open ground still sits a median +0.23 m above October. That is well inside the threshold, but it could be a small systematic distortion.
- The meshes and DSMs come from the same Pix4D projects, so the CloudCompare check is independent in method but not in source data.
