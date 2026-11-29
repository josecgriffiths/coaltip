"""Compare candidate alignments on the same footing: our similarity fit (before/after the bias fix) and
CloudCompare ICP (rigid and with scale). Every candidate maps raw March UTM -> October UTM."""
import json, sys, numpy as np, rasterio
sys.path.insert(0, "/home/claude/ct/project/processing")
from simtrans import Sim3, sampler, nmad
W = "/home/claude/ct/project/processing/work"
O = np.array([476100.0, 5730600.0, 0.0])
dz = json.load(open("init.json"))["dz_init"]
def cc_fn(path):
    Mx = np.loadtxt(path)[:3]; A, b = Mx[:, :3], Mx[:, 3]
    return lambda P: ((P - O + [0, 0, dz]) @ A.T + b) + O
def sim_fn(rep):
    s = Sim3(rep["similarity"]["params"], rep["similarity"]["centre"]); return s.forward
cands = {
    "ours, before bias fix": sim_fn(json.load(open("/tmp/claude-0/-home-claude/a654ca15-2d2e-5283-af64-58246f5183b7/scratchpad/report_before.json"))),
    "ours, after bias fix": sim_fn(json.load(open("/home/claude/ct/project/processing/outputs/coregistration_report.json"))),
    "CloudCompare ICP rigid": cc_fn("runs/icp_rigid.txt"),
    "CloudCompare ICP + scale": cc_fn("runs/icp_scale.txt"),
}
with rasterio.open(f"{W}/dsm_2024-10.tif") as d: ref = d.read(1, masked=True).filled(np.nan).astype(float); tr = d.transform
raw = rasterio.open(f"{W}/dsm_2025-03.tif").read(1, masked=True).filled(np.nan).astype(float)
M = np.load(f"{W}/masks.npz"); veg = np.load(f"{W}/vegetation_aligned.npy")
stable, tip = M["stable"], M["tip"] & ~veg & M["inner"]
f = sampler(ref, tr)
gy, gx = np.gradient(np.where(np.isfinite(ref), ref, 0), tr.a)
slope = np.degrees(np.arctan(np.hypot(gx, gy))); aspect = np.arctan2(-gx, gy)   # direction the slope faces
rows, cols = np.nonzero(np.isfinite(raw)); pick = np.random.default_rng(0).choice(rows.size, 1500000, replace=False)
rows, cols = rows[pick], cols[pick]
x, y = tr * (cols + 0.5, rows + 0.5); P = np.c_[x, y, raw[rows, cols]]
out = {}
for name, fn in cands.items():
    Q = fn(P); dh = Q[:, 2] - f(Q[:, 0], Q[:, 1])
    c, r = ~tr * (Q[:, 0], Q[:, 1]); c = c.astype(int); r = r.astype(int)
    ok = np.isfinite(dh) & (r >= 0) & (r < ref.shape[0]) & (c >= 0) & (c < ref.shape[1])
    st = ok.copy(); st[ok] = stable[r[ok], c[ok]]
    tp = ok.copy(); tp[ok] = tip[r[ok], c[ok]]
    steep = tp.copy(); steep[tp] = slope[r[tp], c[tp]] > 20
    asp = aspect[r[steep], c[steep]]
    A = np.c_[np.cos(asp), np.sin(asp), np.ones(steep.sum())]
    coef = np.linalg.lstsq(A, dh[steep], rcond=None)[0]
    lod = 1.96 * nmad(dh[st])
    out[name] = {"stable_nmad_m": nmad(dh[st]), "stable_median_m": float(np.median(dh[st])),
                 "tip_median_m": float(np.median(dh[tp])), "tip_nmad_m": nmad(dh[tp]),
                 "tip_frac_beyond_lod": float(np.mean(np.abs(dh[tp]) > lod)),
                 "tip_slope_aspect_signal_m": float(np.hypot(coef[0], coef[1]))}
    print(f"{name:26s} " + "  ".join(f"{k} {v:.3f}" for k, v in out[name].items()))
json.dump(out, open("alignment_comparison.json", "w"), indent=2)
