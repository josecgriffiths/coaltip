"""Step 5 (optional): apply the same alignment to the March 2025 point cloud, for CloudCompare.

The DSMs were aligned with a 7-parameter 3D similarity transform (03_coregister.py). This script
  1. writes that transform as a 4x4 matrix CloudCompare can use, and
  2. if you give it a Pix4D point cloud (.las/.laz), writes an aligned copy you can open directly.

Usage:
  python 05_pointcloud_alignment.py                                  # matrix only
  python 05_pointcloud_alignment.py "Nant Yr Odyn (March 2025)_densified_point_cloud.las"
"""
import json, sys
from pathlib import Path
import numpy as np
from config import OUTPUTS
from simtrans import Sim3

rep = json.load(open(OUTPUTS / "coregistration_report.json"))
sim = Sim3(rep["similarity"]["params"], rep["similarity"]["centre"])

# p' = s R (p - c) + c + t   ->   p' = A p + b
A = sim.s * sim.R
b = sim.c + sim.p[:3] - A @ sim.c

def matrix(shift=np.zeros(3)):
    """4x4 matrix for coordinates expressed as (true coordinate + shift), e.g. CloudCompare's 'global shift'."""
    # x_local = x + shift  ->  x'_local = A (x_local - shift) + b + shift
    M = np.eye(4); M[:3, :3] = A; M[:3, 3] = b + shift - A @ shift
    return M

# CloudCompare normally suggests a global shift when it opens large UTM coordinates.
# Use the shift below when it asks (or edit it to match the one it suggests) and apply the second matrix.
cc_shift = -np.round(sim.c[:3] / 1000) * 1000
with open(OUTPUTS / "alignment_matrix_cloudcompare.txt", "w") as f:
    f.write("# March 2025 -> October 2024 alignment (3D similarity transform, UTM 30N metres)\n")
    f.write(f"# scale = {sim.s:.9f}\n\n# Matrix for full UTM coordinates (no global shift):\n")
    np.savetxt(f, matrix(), fmt="%.10f")
    f.write(f"\n# Matrix for CloudCompare with global shift x={cc_shift[0]:.0f} y={cc_shift[1]:.0f} z={cc_shift[2]:.0f}:\n")
    np.savetxt(f, matrix(cc_shift), fmt="%.10f")
print("wrote", OUTPUTS / "alignment_matrix_cloudcompare.txt")

if len(sys.argv) > 1:
    import laspy
    src = Path(sys.argv[1])
    las = laspy.read(src)
    xyz = np.vstack([las.x, las.y, las.z]).T
    out = xyz @ A.T + b
    hdr = laspy.LasHeader(point_format=las.header.point_format, version=las.header.version)
    hdr.offsets = np.floor(out.min(axis=0))
    hdr.scales = las.header.scales
    new = laspy.LasData(hdr)
    for dim in las.point_format.dimension_names:
        if dim not in ("X", "Y", "Z"):
            new[dim] = las[dim]
    new.x, new.y, new.z = out[:, 0], out[:, 1], out[:, 2]
    dst = src.with_name(src.stem + "_aligned_to_2024-10.las")
    new.write(dst)
    print(f"wrote {dst} ({len(out):,} points)")
