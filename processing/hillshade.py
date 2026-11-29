import numpy as np
def hillshade(z, res, az=315, alt=45, nodata=None):
    z = z.astype(np.float64).copy()
    m = np.isnan(z) if nodata is None else (z == nodata) | np.isnan(z)
    if m.any():
        z[m] = np.nanmean(np.where(m, np.nan, z))
    gy, gx = np.gradient(z, res)
    slope = np.arctan(np.hypot(gx, gy))
    aspect = np.arctan2(-gx, gy)
    azr, altr = np.radians(360 - az + 90), np.radians(alt)
    hs = np.sin(altr) * np.cos(slope) + np.cos(altr) * np.sin(slope) * np.cos(azr - aspect)
    hs = np.clip(hs, 0, 1)
    hs[m] = np.nan
    return hs
