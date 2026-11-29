"""From the CloudCompare-sampled March mesh, pick (a) stable-ground points for ICP and (b) tip-ground points for checking.
March is first raised by the simple vertical offset only (step 1), so the selection masks are within a few metres."""
import json, sys, numpy as np, rasterio
from scipy import ndimage as ndi
sys.path.insert(0, "/home/claude/ct/project/processing")
O = np.array([476100.0, 5730600.0, 0.0])
rep = json.load(open("/home/claude/ct/project/processing/outputs/coregistration_report.json"))
dz = rep["steps"][1]["shift_z_m"]          # step 1: median height difference on stable ground
P = np.loadtxt("mar_sampled.asc")
P[:, 2] += dz
M = np.load("/home/claude/ct/project/processing/work/masks.npz")
veg_al = np.load("/home/claude/ct/project/processing/work/vegetation_aligned.npy")
tr = rasterio.open("/home/claude/ct/project/processing/work/dsm_2024-10.tif").transform
res = tr.a
stable_eroded = ndi.binary_erosion(M["stable"], iterations=int(4 / res))      # tolerate ~3 m of horizontal misplacement
tip_ground = M["tip"] & ~veg_al & M["inner"]
col, row = ~tr * (P[:, 0] + O[0], P[:, 1] + O[1])
col = col.astype(int); row = row.astype(int)
ok = (row >= 0) & (row < M["stable"].shape[0]) & (col >= 0) & (col < M["stable"].shape[1])
st = np.zeros(len(P), bool); st[ok] = stable_eroded[row[ok], col[ok]]
tp = np.zeros(len(P), bool); tp[ok] = tip_ground[row[ok], col[ok]]
np.savetxt("mar_stable_init.asc", P[st], fmt="%.4f")
np.savetxt("mar_tip_init.asc", P[tp], fmt="%.4f")
json.dump({"dz_init": dz}, open("init.json", "w"))
print("stable points", st.sum(), "tip points", tp.sum(), "dz", round(dz, 3))
