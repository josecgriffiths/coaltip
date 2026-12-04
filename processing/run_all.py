"""Process every survey and every pair of surveys in one go, then write the index the website reads.

    python run_all.py

1. 01_prepare.py puts all available surveys on one shared grid.
2. For every pair of surveys (earlier = reference, later = moved onto it), 02_masks.py, 03_coregister.py and
   04_export_web.py are run with COALTIP_PAIR set. Pairs that start at the first survey run first, because the
   other pairs are drawn on the map through them (see frames.py).
3. 06_water_flow.py works out where surface water would flow on each survey (needs the LiDAR, config.LIDAR_DTM).
4. web/public/data/index.json lists the surveys, comparisons and water-flow layers for the website.

To add a survey: put its two Pix4D GeoTIFFs in the input folder, add a line to SURVEYS in config.py, run this.
"""
import itertools, json, os, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run(script, pair=None):
    env = dict(os.environ)
    if pair:
        env["COALTIP_PAIR"] = f"{pair[0]}:{pair[1]}"
    print(f"\n=== {script}" + (f"  ({pair[0]} -> {pair[1]})" if pair else ""), flush=True)
    subprocess.run([sys.executable, script], cwd=HERE, env=env, check=True)


def main():
    from config import available, BASE, WEB_DATA
    keys = available()
    assert len(keys) >= 2, f"need at least two surveys, found {keys}"
    assert keys[0] == BASE, f"the first survey ({BASE}) must be available: every map is drawn in its frame"
    pairs = sorted(itertools.combinations(keys, 2), key=lambda p: (p[0] != BASE, p))
    run("01_prepare.py")
    for pair in pairs:
        for script in ("02_masks.py", "03_coregister.py", "04_export_web.py"):
            run(script, pair)

    run("06_water_flow.py")      # skipped with a message when no LiDAR is configured

    index = {"site": "Nant yr Odyn coal tip", "map_frame": BASE, "tip": "data/tip.geojson",
             "surveys": {}, "pairs": [], "default": f"{keys[0]}_to_{keys[-1]}"}
    for a, b in pairs:
        key = f"{a}_to_{b}"
        meta = json.load(open(WEB_DATA / "pairs" / key / "meta.json"))
        index["surveys"].update(meta["surveys"])
        th = meta["threshold"]
        index["pairs"].append({"key": key, "reference": a, "aligned": b, "meta": f"data/pairs/{key}/meta.json",
                               "lod_flat_m": th["lod_flat_m"], "lod_at_35deg_m": th["lod_at_35deg_m"],
                               "nmad_m": th["nmad_m"], "sigma_h_m": th["sigma_h_m"]})
    index["surveys"] = {k: index["surveys"][k] for k in keys}

    # Consistency check across surveys. On the tip's open ground, each comparison has a whole-tip median difference.
    # Real change is local, so these medians mostly measure distortion of the 3D models over the tip. With three or
    # more surveys they can be split into one offset per survey (least squares, offsets summing to zero), and the
    # left-over (the closure) shows whether the comparisons agree with each other.
    if len(keys) >= 3:
        import numpy as np
        rows, rhs = [], []
        for a, b in pairs:
            meta = json.load(open(WEB_DATA / "pairs" / f"{a}_to_{b}" / "meta.json"))
            fin = next(s for s in meta["steps"] if s["key"] == meta["final_key"])
            r = np.zeros(len(keys)); r[keys.index(b)] = 1; r[keys.index(a)] = -1
            rows.append(r); rhs.append(fin["tip_ground_median_m"])
        A = np.vstack(rows + [np.ones(len(keys))]); y = np.array(rhs + [0.0])
        off, *_ = np.linalg.lstsq(A, y, rcond=None)
        index["tip_consistency"] = {"offsets_m": {k: float(v) for k, v in zip(keys, off)},
                                    "pair_medians_m": {f"{a}_to_{b}": float(v) for (a, b), v in zip(pairs, rhs)},
                                    "closure_rms_m": float(np.sqrt(np.mean((A[:-1] @ off - np.array(rhs)) ** 2)))}
        print("\nwhole-tip offset of each survey (m):", {k: round(v, 2) for k, v in index["tip_consistency"]["offsets_m"].items()},
              " closure RMS", round(index["tip_consistency"]["closure_rms_m"], 3))
    index["pairs"].sort(key=lambda p: (p["reference"], p["aligned"]))
    wj = WEB_DATA / "water" / "water.json"
    if wj.exists():
        index["water"] = json.load(open(wj))
    json.dump(index, open(WEB_DATA / "index.json", "w"), indent=1)
    print("\ncomparisons:")
    for p in index["pairs"]:
        print(f"  {p['key']:22s} NMAD {p['nmad_m']:.2f} m  sigma_h {p['sigma_h_m']:.2f} m  LoD {p['lod_flat_m']:.2f} m flat, {p['lod_at_35deg_m']:.2f} m at 35 deg")


if __name__ == "__main__":
    main()
