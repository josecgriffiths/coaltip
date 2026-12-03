"""Build three synthetic Pix4D-style surveys with KNOWN misalignment and KNOWN ground change.

The surveys sit at the real site coordinates so the real tip outline in 02_masks.py applies.
Everything is analytic, so the expected answer is known exactly:
  * October = terrain + trees in leaf + noise
  * March   = terrain + bare trees + three changes on the tip + noise, then moved by a known
              7-parameter transform (300 m height offset, sideways shift, tilt, rotation, scale)
  * December = terrain + bare trees + the March changes + a new GULLY + noise, moved by a different
              known transform, over a wider area
Changes on the tip (in October coordinates), present from the survey named onwards:
  SLUMP   radius 10 m, -1.50 m   from March  (must be detected as lower)
  DEPOSIT radius  8 m, +1.20 m   from March  (must be detected as higher)
  SUBTLE  radius 12 m, -0.10 m   from March  (below the threshold: must NOT be detected)
  GULLY   radius  9 m, -1.40 m   from December
So October->March shows SLUMP and DEPOSIT, October->December shows all three, March->December only GULLY.
"""
import numpy as np, rasterio
from rasterio.transform import from_origin
from scipy.spatial.transform import Rotation

SRC_RES = 0.2
NOISE = 0.15
X0, X1, Y0, Y1 = 475816.0, 476374.0, 5730304.0, 5730903.0
TIP_C = (476145.0, 5730640.0)
SLUMP = (476090.0, 5730600.0, 10.0, -1.50)
DEPOSIT = (476200.0, 5730690.0, 8.0, +1.20)
SUBTLE = (476160.0, 5730560.0, 12.0, -0.10)
GULLY = (476120.0, 5730700.0, 9.0, -1.40)
CHANGES = {"oct": [], "mar": [SLUMP, DEPOSIT, SUBTLE], "dec": [SLUMP, DEPOSIT, SUBTLE, GULLY]}
# true transform: October frame = s*R*(raw - C) + C + T
TRUE = dict(t=np.array([-0.7, 2.2, 298.6]), rot_deg=np.array([-0.28, -0.06, -0.09]), scale=1 - 175e-6,
            centre=np.array([476100.0, 5730600.0, 200.0]))
TRUE_DEC = dict(t=np.array([1.4, -1.1, 301.9]), rot_deg=np.array([0.21, -0.12, 0.07]), scale=1 + 120e-6,
                centre=TRUE["centre"])
TRANSFORMS = {"mar": TRUE, "dec": TRUE_DEC}
rng_trees = np.random.default_rng(42)
TREES = np.c_[rng_trees.uniform(X0 + 20, X1 - 20, 220), rng_trees.uniform(Y0 + 20, Y1 - 20, 220)]
TREES = TREES[np.hypot(TREES[:, 0] - TIP_C[0], TREES[:, 1] - TIP_C[1]) > 140]   # keep the tip mostly open


def terrain(x, y):
    dx, dy = x - TIP_C[0], y - TIP_C[1]
    r = np.hypot(dx / 1.3, dy)
    tip = 40.0 / (1 + np.exp((r - 95) / 18))                 # the heap: steep flanks, flat-ish top
    regional = 0.12 * (x - X0) - 0.08 * (y - Y0)             # valley side
    texture = 0.8 * np.sin(x / 6.1) * np.cos(y / 7.3) + 0.5 * np.cos((x - y) / 4.7) + 0.3 * np.sin(x / 2.9 + y / 3.7)
    return 430.0 + regional + tip + texture


def disc(x, y, spec, edge=2.0):
    cx, cy, r, dz = spec
    d = np.hypot(x - cx, y - cy)
    return dz * np.clip((r - d) / edge + 0.5, 0, 1)


from scipy.spatial import cKDTree
_TREE_INDEX = cKDTree(TREES)


CROWN_R = 5.0


def trees(x, y, height):
    """Dome-shaped crowns of radius 5 m that end at the crown edge, like real canopy."""
    d, _ = _TREE_INDEX.query(np.stack([np.ravel(x), np.ravel(y)], -1))
    return (height * np.clip(1 - (d / CROWN_R) ** 2, 0, None) ** 0.5).reshape(np.shape(x))


def surface(x, y, epoch):
    z = terrain(x, y) + trees(x, y, 12.0 if epoch == "oct" else 4.0)
    for spec in CHANGES[epoch]:
        z = z + disc(x, y, spec)
    return z


def true_change(x, y, a, b):
    """Known change between epochs a and b, in October coordinates."""
    return sum((disc(x, y, s) for s in CHANGES[b] if s not in CHANGES[a]), np.zeros_like(x))


def true_matrix(epoch="mar"):
    T = TRANSFORMS[epoch]
    R = Rotation.from_rotvec(np.radians(T["rot_deg"])).as_matrix()
    return T["scale"] * R


def raw_heights(x, y, epoch, iters=8):
    """Height a misaligned survey records at raw horizontal position (x, y).

    A raw point p maps to the true frame as P = M (p - C) + C + T. The raw DSM stores the z for which
    P lies on the true March surface, i.e. g(z) = P_z - surface(P_x, P_y) = 0. Solved by Newton steps
    (dP_z/dz = M[2, 2]); converges to sub-millimetre in a few iterations.
    """
    M, C, T = true_matrix(epoch), TRANSFORMS[epoch]["centre"], TRANSFORMS[epoch]["t"]
    z = surface(x, y, epoch) - T[2]
    for _ in range(iters):
        p = np.stack([x, y, z], -1)
        P = (p - C) @ M.T + C + T
        g = P[..., 2] - surface(P[..., 0], P[..., 1], epoch)
        z = z - g / M[2, 2]
    return z


def footprint(x, y, which):
    """Irregular survey outlines, slightly different for each flight (ragged edges like Pix4D)."""
    cx, cy = (X0 + X1) / 2, (Y0 + Y1) / 2
    ang = np.arctan2(y - cy, x - cx)
    phase, extra = {"oct": (0.0, 0), "mar": (0.6, 0), "dec": (1.7, 25)}[which]     # December flew a wider area
    rad = 285 + extra + 12 * np.sin(3 * ang + phase) + 8 * np.cos(5 * ang)
    return np.hypot((x - cx) * 1.0, (y - cy) * 0.95) < rad


_rng_tex = np.random.default_rng(99)
_TEX = None


def texture(x, y):
    """Ground texture fixed to the ground (tracks, stones), so both orthomosaics show the same features."""
    global _TEX
    from scipy.ndimage import gaussian_filter, map_coordinates
    if _TEX is None:
        _TEX = gaussian_filter(_rng_tex.normal(0, 1, (3200, 3200)), 2.0)   # 0.25 m cells over 800 m
    col = (x - (X0 - 100)) / 0.25; row = ((Y1 + 100) - y) / 0.25
    v = map_coordinates(_TEX, [row, col], order=1, mode="nearest")
    return np.clip(128 + 300 * v, 0, 255)


def write(path_dsm, path_ortho, z, transform, seed, img=None):
    H, W = z.shape
    prof = dict(driver="GTiff", width=W, height=H, count=1, dtype="float32", crs="EPSG:32630",
                transform=transform, nodata=-10000.0, compress="lzw")
    with rasterio.open(path_dsm, "w", **prof) as o:
        o.write(np.where(np.isfinite(z), z, -10000.0).astype(np.float32), 1)
    rng = np.random.default_rng(seed)
    rgb = np.repeat(img[None].astype(np.uint8), 3, 0) if img is not None else rng.integers(60, 200, (3, H, W), dtype=np.uint8)
    alpha = np.where(np.isfinite(z), 255, 0).astype(np.uint8)
    prof.update(count=4, dtype="uint8", nodata=None)
    with rasterio.open(path_ortho, "w", **prof) as o:
        o.write(np.concatenate([rgb, alpha[None]]))


NAMES = {"oct": "Nant Yr Odyn (October 2024)", "mar": "Nant Yr Odyn (March 2025)", "dec": "Nant Yr Odyn (December 2026)"}


def build(out_dir, epochs=("oct", "mar", "dec")):
    pad = 30.0
    tr = from_origin(X0 - pad, Y1 + pad, SRC_RES, SRC_RES)
    W = int((X1 - X0 + 2 * pad) / SRC_RES); H = int((Y1 - Y0 + 2 * pad) / SRC_RES)
    cols, rows = np.meshgrid(np.arange(W) + 0.5, np.arange(H) + 0.5)
    x, y = tr * (cols, rows)
    rng = np.random.default_rng(7)
    light = {"oct": (1.0, 0), "mar": (0.8, 30), "dec": (0.7, 45)}
    for ep in epochs:
        if ep == "oct":
            z = surface(x, y, "oct") + rng.normal(0, NOISE, x.shape)
            P = np.stack([x, y, z], -1)
        else:
            z = raw_heights(x, y, ep) + rng.normal(0, NOISE, x.shape)
            M, C, T = true_matrix(ep), TRANSFORMS[ep]["centre"], TRANSFORMS[ep]["t"]
            P = (np.stack([x, y, np.where(np.isfinite(z), z, np.nanmedian(z))], -1) - C) @ M.T + C + T
        z[~footprint(x, y, ep)] = np.nan
        # orthomosaic: the same ground texture, seen from each survey's own (mis)registered position, different light
        gain, offset = light[ep]
        img = texture(P[..., 0], P[..., 1]) * gain + offset + rng.normal(0, 8, x.shape)
        write(out_dir / f"{NAMES[ep]}_dsm.tif", out_dir / f"{NAMES[ep]}_transparent_mosaic_group1.tif", z, tr, 1, img)
