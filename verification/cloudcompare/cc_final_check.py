"""Write March stable/tip points moved by (a) our final alignment and (b) CloudCompare ICP, for CloudCompare C2M checks."""
import json, sys, numpy as np
sys.path.insert(0, "/home/claude/ct/project/processing")
from simtrans import Sim3
O = np.array([476100.0, 5730600.0, 0.0]); dz = json.load(open("init.json"))["dz_init"]
rep = json.load(open("/home/claude/ct/project/processing/outputs/pairs/2024-10_to_2025-03/coregistration_report.json"))
ours = Sim3(rep["similarity"]["params"], rep["similarity"]["centre"])
Mx = np.loadtxt("runs/icp_rigid.txt")[:3]
for part in ("stable", "tip"):
    P = np.loadtxt(f"mar_{part}_init.asc")                 # L frame, raised by dz
    raw_utm = P - [0, 0, dz] + O
    np.savetxt(f"mar_{part}_ours.asc", ours.forward(raw_utm) - O, fmt="%.4f")
    np.savetxt(f"mar_{part}_ccicp.asc", P @ Mx[:, :3].T + Mx[:, 3], fmt="%.4f")
# our final transform as a 4x4 in the L frame, to start a CloudCompare ICP refinement from it
A = ours.s * ours.R; b = ours.c + ours.p[:3] - A @ ours.c
# L-frame points p_L (raised by dz): utm = p_L - [0,0,dz] + O ; out_L = A utm + b - O
T = np.eye(4); T[:3, :3] = A; T[:3, 3] = A @ (O - [0, 0, dz]) + b - O
np.savetxt("ours_L_matrix.txt", T, fmt="%.10f")
print("written")
