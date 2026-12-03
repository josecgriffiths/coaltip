"""Independent check of the HORIZONTAL alignment using the aerial images.

Heights on gently sloping ground say little about sideways position, so the sideways accuracy of the
alignment is checked separately: features in the aligned March orthomosaic (tracks, rocks, edges of bare
ground) are matched to the October orthomosaic in overlapping 32 m tiles away from the tip. The leftover offsets
measure how far apart the two surveys still are sideways. Their spread (sigma_h, per axis) feeds the
slope-dependent detection threshold, because a sideways error dx on a slope of angle a looks like a
height change of dx * tan(a).
"""
import numpy as np
from scipy import ndimage as ndi
from skimage.registration import phase_cross_correlation

TILE_M = 32.0
# Tiles overlap heavily (a new 32 m tile every 4 m). With only every 16 m, the result depended on exactly where the
# tile lattice fell: on the real October/March pair the mean offset moved by up to 0.5 m and sigma_h from 0.68 to
# 0.95 m as the lattice was shifted by a few metres. Dense sampling averages that out (see VERIFICATION.md).
TILE_STEP_M = 4.0
MIN_CORR = 0.25


def _edges(rgb):
    lum = 0.3 * rgb[0] + 0.59 * rgb[1] + 0.11 * rgb[2]
    return ndi.gaussian_gradient_magnitude(ndi.gaussian_filter(lum.astype(float), 1), 1.5)


def tile_offsets(ortho_ref, ortho_mov, transform, usable):
    """Offsets (east, north, in metres) that would move `ortho_mov` features onto `ortho_ref`, per tile.
    `usable` is a boolean grid of where tiles may be placed (open ground away from the tip)."""
    res = transform.a
    T = int(TILE_M / res)
    ga, gb = _edges(ortho_ref), _edges(ortho_mov)
    valid = (ortho_ref[3] > 0) & (ortho_mov[3] > 0)
    win = np.outer(np.hanning(T), np.hanning(T))
    out = []
    # Tiles sit on a fixed lattice in map coordinates (every TILE_STEP_M metres east and north), not relative to the
    # grid's corner, so the result does not change when another survey widens the shared grid.
    step = int(round(TILE_STEP_M / res))
    i0 = int(round((transform.f % (step * res)) / res)) % step
    j0 = int(round((-transform.c % (step * res)) / res)) % step
    for i in range(i0, ga.shape[0] - T, step):
        for j in range(j0, ga.shape[1] - T, step):
            sl = (slice(i, i + T), slice(j, j + T))
            if valid[sl].mean() < 0.98 or usable[sl].mean() < 0.4:
                continue
            a = ga[sl] - ga[sl].mean(); b = gb[sl] - gb[sl].mean()
            shift, _, _ = phase_cross_correlation(a * win, b * win, upsample_factor=20, normalization=None)
            if np.hypot(*shift) * res > 5:               # implausibly large: a mismatch
                continue
            bs = ndi.shift(b, shift, order=1)
            corr = np.corrcoef(a[8:-8, 8:-8].ravel(), bs[8:-8, 8:-8].ravel())[0, 1]
            x, y = transform * (j + T / 2, i + T / 2)
            out.append([x, y, shift[1] * res, -shift[0] * res, corr])
    return np.array(out).reshape(-1, 5)


def summarise(offsets):
    """Keep well-matched tiles, drop outliers, and return sigma_h (RMS sideways offset per axis)."""
    good = offsets[offsets[:, 4] > MIN_CORR]
    if len(good) < 5:
        return {"tiles_measured": int(len(offsets)), "tiles_used": int(len(good)), "sigma_h_m": None}
    d = good[:, 2:4]
    med = np.median(d, 0)
    mad = 1.4826 * np.median(np.abs(d - med), 0)
    keep = np.all(np.abs(d - med) < 3 * np.maximum(mad, 0.1), 1)
    d = d[keep]
    return {"tiles_measured": int(len(offsets)), "tiles_used": int(keep.sum()),
            "mean_east_m": float(d[:, 0].mean()), "mean_north_m": float(d[:, 1].mean()),
            "sigma_h_m": float(np.sqrt(np.mean(d ** 2)))}
