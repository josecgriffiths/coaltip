"""Independent HORIZONTAL check from the aerial images: measure how far features (tracks, rocks, bare ground edges)
in the raw March orthomosaic are displaced from the October orthomosaic, tile by tile, away from the tip."""
import json, sys, numpy as np, rasterio
from scipy import ndimage as ndi
from skimage.registration import phase_cross_correlation
W = "/home/claude/ct/project/processing/work"
o1 = rasterio.open(f"{W}/ortho_2024-10.tif"); tr = o1.transform; res = tr.a
A = o1.read().astype(float); B = rasterio.open(f"{W}/ortho_2025-03.tif").read().astype(float)
M = np.load(f"{W}/masks.npz"); veg = np.load(f"{W}/vegetation_aligned.npy")
def lum(a): return 0.3 * a[0] + 0.59 * a[1] + 0.11 * a[2]
def edges(a):
    g = ndi.gaussian_gradient_magnitude(ndi.gaussian_filter(lum(a), 1), 1.5)
    return g
ga, gb = edges(A), edges(B)
alpha_ok = (A[3] > 0) & (B[3] > 0)
T = int(32 / res)   # 32 m tiles
rows = []
for i in range(0, ga.shape[0] - T, T // 2):
    for j in range(0, ga.shape[1] - T, T // 2):
        sl = (slice(i, i + T), slice(j, j + T))
        if alpha_ok[sl].mean() < 0.98 or M["tip"][sl].mean() > 0 or not M["inner"][sl].all(): continue
        if veg[sl].mean() > 0.6: continue
        a = ga[sl] - ga[sl].mean(); b = gb[sl] - gb[sl].mean()
        win = np.outer(np.hanning(T), np.hanning(T))
        shift, err, _ = phase_cross_correlation(a * win, b * win, upsample_factor=20, normalization=None)
        # quality: correlation of the tiles after shifting
        bs = ndi.shift(b, shift, order=1)
        cc = np.corrcoef(a[8:-8, 8:-8].ravel(), bs[8:-8, 8:-8].ravel())[0, 1]
        cy, cx = i + T / 2, j + T / 2
        X, Y = tr * (cx, cy)
        # shift = (drow, dcol) to apply to March to match October => March feature at (X - dx, Y + dy*...) etc.
        # skimage returns the shift that moves the March tile onto the October tile (rows down, cols right)
        dx = shift[1] * res; dy = -shift[0] * res     # October position minus March raw position, in metres (E, N)
        rows.append([X, Y, dx, dy, cc, veg[sl].mean()])
rows = np.array(rows)
np.save("ortho_tile_offsets.npy", rows)
json.dump(rows.tolist(), open("ortho_tile_offsets.json", "w"))
print("tiles measured:", len(rows))
