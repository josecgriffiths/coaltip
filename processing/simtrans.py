"""7-parameter 3D similarity (Helmert) transform fitted DEM-to-DEM on stable ground.

The to-be-aligned DEM is treated as a point cloud; each point is moved by
    p' = s * R(rx, ry, rz) (p - c) + c + t
and the residual is its height minus the reference DEM height at its new (x, y).
"""
import numpy as np
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation

def nmad(x):
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x)))

class Sim3:
    def __init__(self, params, c):
        self.p = np.asarray(params, float)   # tx, ty, tz, rx, ry, rz (rad), log-scale
        self.c = np.asarray(c, float)
    @property
    def R(self): return Rotation.from_rotvec(self.p[3:6]).as_matrix()
    @property
    def s(self): return float(np.exp(self.p[6]))
    def forward(self, xyz):
        return (self.s * (self.R @ (xyz - self.c).T)).T + self.c + self.p[:3]
    def inverse_xy(self, X, Y, Z):
        q = np.stack([X, Y, Z], -1) - self.c - self.p[:3]
        return (self.R.T @ (q / self.s).reshape(-1, 3).T).T.reshape(q.shape) + self.c
    def describe(self):
        rx, ry, rz = np.degrees(self.p[3:6])
        return {"shift_x_m": self.p[0], "shift_y_m": self.p[1], "shift_z_m": self.p[2],
                "rot_x_deg": rx, "rot_y_deg": ry, "rot_z_deg": rz, "scale_ppm": (self.s - 1) * 1e6}

def sampler(arr, transform):
    """Bilinear sampler of a NaN-holed array at map coordinates."""
    filled = np.where(np.isfinite(arr), arr, 0.0)
    valid = np.isfinite(arr).astype(float)
    inv = ~transform
    def f(x, y):
        col, row = inv * (x, y)
        col = col - 0.5; row = row - 0.5          # pixel centres
        v = map_coordinates(filled, [row, col], order=1, mode="constant", cval=0.0)
        w = map_coordinates(valid, [row, col], order=1, mode="constant", cval=0.0)
        out = np.where(w > 0.999, v, np.nan)
        return out
    return f

def smooth(a, sigma_px):
    """NaN-aware Gaussian smoothing (cells with less than 90% valid support become NaN)."""
    valid = np.isfinite(a)
    num = gaussian_filter(np.where(valid, a, 0.0), sigma_px)
    den = gaussian_filter(valid.astype(float), sigma_px)
    out = num / np.maximum(den, 1e-9)
    out[den < 0.9] = np.nan
    return out


def fit(ref, tba, transform, mask, init=None, n=300000, seed=0, f_scale=0.3, rounds=3, smooth_m=0.5):
    """Estimate the transform that moves `tba` onto `ref`, using pixels in `mask` only.

    Both surfaces are lightly smoothed (Gaussian, sigma = smooth_m) before fitting. Without this,
    pixel-level noise in the reference makes the fit biased: bilinear interpolation averages noise
    by different amounts at different sub-pixel positions, which pulls the rotation and scale away
    from the truth (shown by tests/test_simtrans.py::test_fit_is_unbiased_with_noisy_surfaces).
    The smoothed surfaces are only used to estimate the parameters; apply() uses the original data.
    """
    if smooth_m:
        sig = smooth_m / abs(transform.a)
        ref, tba = smooth(ref, sig), smooth(tba, sig)
    rng = np.random.default_rng(seed)
    rows, cols = np.nonzero(mask & np.isfinite(tba) & np.isfinite(ref))
    pick = rng.choice(rows.size, min(n, rows.size), replace=False)
    rows, cols = rows[pick], cols[pick]
    x, y = transform * (cols + 0.5, rows + 0.5)
    xyz = np.stack([x, y, tba[rows, cols]], -1)
    c = xyz.mean(0)
    ref_s = sampler(ref, transform)
    p0 = np.zeros(7) if init is None else np.asarray(init, float)
    keep = np.ones(len(xyz), bool)
    for _ in range(rounds):
        def resid(p):
            q = Sim3(p, c).forward(xyz[keep])
            r = q[:, 2] - ref_s(q[:, 0], q[:, 1])
            return np.where(np.isfinite(r), r, 0.0)
        sol = least_squares(resid, p0, loss="soft_l1", f_scale=f_scale, x_scale=[1, 1, 1, 1e-3, 1e-3, 1e-3, 1e-3])
        p0 = sol.x
        q = Sim3(p0, c).forward(xyz)
        r = q[:, 2] - ref_s(q[:, 0], q[:, 1])
        m = np.nanmedian(r[keep]); s = nmad(r[keep])
        keep = np.isfinite(r) & (np.abs(r - m) < 3 * s)
    return Sim3(p0, c)

def apply(sim, tba, transform, iters=4):
    """Resample the transformed DEM back onto the same grid (inverse mapping)."""
    H, W = tba.shape
    cols, rows = np.meshgrid(np.arange(W) + 0.5, np.arange(H) + 0.5)
    X, Y = transform * (cols, rows)
    tba_s = sampler(tba, transform)
    Z = np.full(X.shape, np.nanmedian(tba) + sim.p[2])
    for _ in range(iters):
        p = sim.inverse_xy(X, Y, Z)
        zp = tba_s(p[..., 0], p[..., 1])
        q = sim.forward(np.stack([p[..., 0], p[..., 1], np.where(np.isfinite(zp), zp, 0)], -1).reshape(-1, 3)).reshape(p.shape)
        Z = np.where(np.isfinite(zp), q[..., 2], Z)
    Z[~np.isfinite(zp)] = np.nan
    return Z.astype(np.float32)
