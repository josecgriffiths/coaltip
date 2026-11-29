"""Write both meshes in one local frame L = UTM - O (October in its own UTM position, March as captured)."""
import json, numpy as np
O = np.array([476100.0, 5730600.0, 0.0])
off = json.load(open("mesh_offsets.json"))
UP = "/mnt/user-data/uploads"
for key, name in [("2024-10", "October 2024"), ("2025-03", "March 2025")]:
    t = np.array(off[key]["offset"]) - O
    with open(f"{UP}/Nant Yr Odyn ({name})_simplified_3d_mesh.obj") as f, open(f"mesh_{key}_L.obj", "w") as g:
        for line in f:
            if line.startswith("v "):
                x, y, z = map(float, line.split()[1:4])
                g.write(f"v {x + t[0]:.4f} {y + t[1]:.4f} {z + t[2]:.4f}\n")
            elif line.startswith(("f ", "v")):
                if line.startswith("f "):
                    g.write("f " + " ".join(p.split("/")[0] for p in line.split()[1:]) + "\n")
print("done")
