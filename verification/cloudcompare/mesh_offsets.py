"""Recover each Pix4D mesh's coordinate offset by matching its vertices to the same survey's DSM (translation only).

Pix4D writes meshes in a local frame (UTM minus an offset). Coarse offset: cross-correlate the slope pattern of the
rasterised mesh with the DSM at 1 m. Fine offset: robust least squares of vertex height against the DSM.
"""
import sys, json, numpy as np, rasterio
from rasterio.transform import from_origin
from scipy.optimize import least_squares
from scipy import ndimage as ndi
from skimage.registration import phase_cross_correlation
sys.path.insert(0, "/home/claude/ct/project/processing")
from simtrans import sampler, nmad

UP = "/mnt/user-data/uploads"

def rasterise(x, y, z, x0, y1, W, H, res=1.0):
    c = ((x - x0) / res).astype(int); r = ((y1 - y) / res).astype(int)
    ok = (c >= 0) & (c < W) & (r >= 0) & (r < H)
    s = np.zeros((H, W)); n = np.zeros((H, W))
    np.add.at(s, (r[ok], c[ok]), z[ok]); np.add.at(n, (r[ok], c[ok]), 1)
    out = np.where(n > 0, s / np.maximum(n, 1), np.nan)
    return out

def slope_img(a):
    f = np.where(np.isfinite(a), a, np.nanmedian(a))
    f = ndi.gaussian_filter(f, 1)
    gy, gx = np.gradient(f)
    g = np.hypot(gx, gy); g[~np.isfinite(a)] = 0
    return g

out = {}
for key, name in [("2024-10", "October 2024"), ("2025-03", "March 2025")]:
    V = np.load(f"verts_{key}.npy")
    with rasterio.open(f"/home/claude/ct/project/processing/work/dsm_{key}.tif") as d:
        z = d.read(1, masked=True).filled(np.nan).astype(float); tr = d.transform
    # DSM at 1 m
    f4 = 4
    Hc, Wc = z.shape[0] // f4, z.shape[1] // f4
    z1 = np.nanmean(z[:Hc * f4, :Wc * f4].reshape(Hc, f4, Wc, f4), axis=(1, 3))
    X0, Y1 = tr.c, tr.f
    # mesh rasterised on the same 1 m grid, after removing the bbox-centre difference
    rows, cols = np.nonzero(np.isfinite(z1))
    # robust centres (medians): meshes contain stray far-away vertices that spoil a bounding box
    cx = X0 + np.median(cols) + 0.5; cy = Y1 - np.median(rows) - 0.5
    t_xy = np.array([cx - np.median(V[:, 0]), cy - np.median(V[:, 1])])
    m1 = rasterise(V[:, 0] + t_xy[0], V[:, 1] + t_xy[1], V[:, 2], X0, Y1, Wc, Hc)
    shift, err, _ = phase_cross_correlation(slope_img(z1), slope_img(m1), upsample_factor=4)
    t = np.array([t_xy[0] + shift[1], t_xy[1] - shift[0], 0.0])
    f = sampler(z, tr)
    t[2] = np.nanmedian(f(V[:, 0] + t[0], V[:, 1] + t[1]) - V[:, 2])
    sub = V[np.random.default_rng(0).choice(len(V), 150000, replace=False)]
    for loss_scale in (2.0, 0.5, 0.2):
        def r(p):
            q = f(sub[:, 0] + p[0], sub[:, 1] + p[1]) - (sub[:, 2] + p[2])
            return np.where(np.isfinite(q), q, 0)
        t = least_squares(r, t, loss="soft_l1", f_scale=loss_scale).x
    res = f(V[:, 0] + t[0], V[:, 1] + t[1]) - (V[:, 2] + t[2])
    out[key] = {"offset": t.tolist(), "coarse_shift_px": shift.tolist(), "median_m": float(np.nanmedian(res)),
                "nmad_m": float(nmad(res)), "abs_p95_m": float(np.nanpercentile(np.abs(res), 95))}
    print(key, json.dumps({k: (np.round(v, 3).tolist() if isinstance(v, list) else round(v, 3)) for k, v in out[key].items()}))
json.dump(out, open("mesh_offsets.json", "w"), indent=2)
