"""Compare each candidate alignment's HORIZONTAL movement with the image-measured offsets (independent of heights)."""
import json, sys, numpy as np
sys.path.insert(0, "/home/claude/ct/project/processing")
from simtrans import Sim3
exec(open("compare_alignments.py").read().split("with rasterio.open")[0])   # reuse the candidate definitions
T = np.array(json.load(open("ortho_tile_offsets.json")))
T = T[T[:, 4] > 0.25]                                      # tiles where the images match reasonably
# robust consensus: drop tiles more than 1.5 m from the median offset (mismatched by seasonal change)
med = np.median(T[:, 2:4], 0)
T = T[np.hypot(T[:, 2] - med[0], T[:, 3] - med[1]) < 1.5]
print(f"tiles used: {len(T)}  (median image offset E {med[0]:+.2f} m, N {med[1]:+.2f} m)")
X = np.c_[T[:, 0] - T[:, 2], T[:, 1] - T[:, 3]]           # raw March positions of the matched features
res = {}
for name, fn in cands.items():
    # horizontal effect of the candidate at raw position, height ~ local surface (use 190 m in the raw frame)
    P = np.c_[X, np.full(len(X), 190.0)]
    d = fn(P)[:, :2] - X
    r = d - T[:, 2:4]
    res[name] = {"rms_m": float(np.sqrt(np.mean(np.sum(r ** 2, 1)))), "mean_E_m": float(r[:, 0].mean()), "mean_N_m": float(r[:, 1].mean())}
    print(f"{name:26s} horizontal disagreement with images: RMS {res[name]['rms_m']:.2f} m (mean E {res[name]['mean_E_m']:+.2f}, N {res[name]['mean_N_m']:+.2f})")
# best horizontal fit from images alone (2D similarity), for reference
A = np.c_[X[:, 0] - X[:, 0].mean(), -(X[:, 1] - X[:, 1].mean()), np.ones(len(X)), np.zeros(len(X))]
Bm = np.c_[X[:, 1] - X[:, 1].mean(), X[:, 0] - X[:, 0].mean(), np.zeros(len(X)), np.ones(len(X))]
G = np.r_[A, Bm]; obs = np.r_[X[:, 0] + T[:, 2] - X[:, 0].mean(), X[:, 1] + T[:, 3] - X[:, 1].mean()]
a, b, tx, ty = np.linalg.lstsq(G, obs, rcond=None)[0]
scale = np.hypot(a, b); rot = np.degrees(np.arctan2(b, a))
pred = np.c_[a * (X[:, 0] - X[:, 0].mean()) - b * (X[:, 1] - X[:, 1].mean()) + tx, b * (X[:, 0] - X[:, 0].mean()) + a * (X[:, 1] - X[:, 1].mean()) + ty]
rr = pred - (X + T[:, 2:4] - X.mean(0))
print(f"image-only 2D similarity: rotation {rot:+.3f} deg, scale {(scale - 1) * 1e6:+.0f} ppm, residual RMS {np.sqrt(np.mean(np.sum(rr ** 2, 1))):.2f} m")
json.dump({"tiles": len(T), "candidates": res, "image_only": {"rot_deg": rot, "scale_ppm": (scale - 1) * 1e6}}, open("horizontal_check.json", "w"), indent=2)
