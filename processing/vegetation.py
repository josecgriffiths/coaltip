"""Vegetation detection shared by the masking (step 2) and change-map (step 3/4) stages."""
import numpy as np
from scipy import ndimage as ndi


def tall_or_rough(a, res, nodata=None):
    """Flag trees and scrub in a surface model.

    A pixel is vegetation if it stands more than 1.5 m above a rough bare-earth estimate
    (a 12 m morphological opening), or if the surface is rough at the 1 m scale (RMS > 0.3 m),
    which is typical of canopy texture. Returns (mask, height_above_ground).
    """
    f = a.astype(np.float64)
    if nodata is not None:
        f = np.where(f == nodata, np.nan, f)
    f = np.where(np.isnan(f), np.nanmedian(f), f)
    ground = ndi.uniform_filter(ndi.grey_opening(f, size=(int(12 / res),) * 2), int(4 / res))
    ndsm = f - ground
    resid = f - ndi.gaussian_filter(f, 1.0 / res)
    rough = np.sqrt(np.clip(ndi.uniform_filter(resid ** 2, int(1.5 / res)), 0, None))
    return (ndsm > 1.5) | (rough > 0.3), ndsm


def dilate(mask, res, metres=1.0):
    return ndi.binary_dilation(mask, iterations=int(metres / res))
