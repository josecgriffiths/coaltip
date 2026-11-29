"""End-to-end test: run the real pipeline (01-04) and the website's significance rule on a synthetic
survey pair whose misalignment and ground changes are known exactly (see synthetic_survey.py).

This is the main guard against "hallucinated" change: the only changes the map may show are the
ones that were put in.
"""
import json, os, subprocess, sys
from pathlib import Path
import numpy as np, pytest, rasterio
import synthetic_survey as S

HERE = Path(__file__).resolve().parent
PROC = HERE.parent
WEB = PROC.parent / "web"


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    root = tmp_path_factory.mktemp("synthetic")
    dirs = {k: root / k for k in ("input", "work", "outputs", "web")}
    for d in dirs.values(): d.mkdir()
    S.build(dirs["input"])
    env = dict(os.environ, COALTIP_INPUT=str(dirs["input"]), COALTIP_WORK=str(dirs["work"]),
               COALTIP_OUTPUTS=str(dirs["outputs"]), COALTIP_WEB_DATA=str(dirs["web"]))
    for script in ("01_prepare.py", "02_masks.py", "03_coregister.py", "04_export_web.py"):
        subprocess.run([sys.executable, script], cwd=PROC, env=env, check=True, capture_output=True)
    meta = json.load(open(dirs["web"] / "meta.json"))
    final_key = meta["final_key"]
    with rasterio.open(dirs["web"] / f"dod_{final_key}.tif") as d:
        dod = d.read(1); transform = d.transform
    lod = rasterio.open(dirs["web"] / "lod.tif").read(1)
    masks = rasterio.open(dirs["web"] / "masks.tif").read(1)
    final = next(s for s in meta["steps"] if s["key"] == final_key)
    # run the website's own significance code (src/render.js) on the exported files
    H, W = dod.shape
    (root / "dod.bin").write_bytes(dod.astype("<i2").tobytes())
    (root / "masks.bin").write_bytes(masks.astype(np.uint8).tobytes())
    (root / "lod.bin").write_bytes(lod.astype("<i2").tobytes())
    min_px = round(5 / (meta["grid"]["res"] ** 2))
    subprocess.run(["node", str(WEB / "tests" / "significance_cli.mjs"), str(root / "dod.bin"), str(root / "masks.bin"),
                    str(root / "lod.bin"), str(W), str(H), str(min_px), str(root / "sig.bin")], check=True)
    sig = np.frombuffer((root / "sig.bin").read_bytes(), np.int8).reshape(H, W)
    cols, rows = np.meshgrid(np.arange(W) + 0.5, np.arange(H) + 0.5)
    x, y = transform * (cols, rows)
    return dict(dirs=dirs, meta=meta, final=final, dod=dod, masks=masks, sig=sig, x=x, y=y, lod=lod,
                report=json.load(open(dirs["outputs"] / "coregistration_report.json")))


def within(x, y, spec, r_scale=1.0):
    cx, cy, r, _ = spec
    return np.hypot(x - cx, y - cy) < r * r_scale


def test_recovers_the_known_transform(run):
    from simtrans import Sim3
    est = Sim3(run["report"]["similarity"]["params"], run["report"]["similarity"]["centre"])
    M, C, T = S.true_matrix(), S.TRUE["centre"], S.TRUE["t"]
    rng = np.random.default_rng(0)
    P = np.c_[rng.uniform(S.X0 + 50, S.X1 - 50, 5000), rng.uniform(S.Y0 + 50, S.Y1 - 50, 5000), rng.uniform(100, 200, 5000)]
    truth = (P - C) @ M.T + C + T
    err = np.linalg.norm(est.forward(P) - truth, axis=1)
    assert np.percentile(err, 99) < 0.10, f"99th percentile point error {np.percentile(err, 99):.3f} m"


def test_error_estimate_matches_the_noise_that_was_added(run):
    """The threshold must reflect the real error: 95% of unchanged ground must fall inside it."""
    acc = run["report"]["accuracy_check"]
    lod = run["final"]["lod95_m"]
    assert acc["stable_abs_p95_m"] == pytest.approx(lod, rel=0.15)
    assert abs(run["final"]["median_m"]) < 0.02


def test_map_grid_uses_the_same_error_as_the_threshold(run):
    assert run["meta"]["grid"]["res"] == run["report"]["grid_res_m"]
    assert run["meta"]["web_grid_check"]["nmad_m"] == pytest.approx(run["final"]["nmad_m"], rel=0.02)


def test_known_changes_are_measured_correctly(run):
    d = np.where(run["dod"] == -32768, np.nan, run["dod"] / 100.0)
    for spec in (S.SLUMP, S.DEPOSIT, S.SUBTLE):
        core = within(run["x"], run["y"], spec, 0.6)
        assert np.nanmedian(d[core]) == pytest.approx(spec[3], abs=0.08), f"change at {spec[:2]}"


def test_real_changes_are_detected_with_the_right_sign(run):
    sig = run["sig"]
    slump = within(run["x"], run["y"], S.SLUMP, 0.8)
    deposit = within(run["x"], run["y"], S.DEPOSIT, 0.8)
    assert np.mean(sig[slump] == -1) > 0.95
    assert np.mean(sig[deposit] == 1) > 0.95


def test_change_below_threshold_is_not_reported(run):
    assert abs(S.SUBTLE[3]) < run["final"]["lod95_m"], "test set-up: the subtle change must be below the threshold"
    subtle = within(run["x"], run["y"], S.SUBTLE, 0.8)
    assert np.mean(run["sig"][subtle] != 0) < 0.02


def test_no_hallucinated_change_anywhere_else(run):
    """Outside the three planted changes, the tip must show (almost) nothing."""
    planted = within(run["x"], run["y"], S.SLUMP, 1.3) | within(run["x"], run["y"], S.DEPOSIT, 1.3) | within(run["x"], run["y"], S.SUBTLE, 1.3)
    assessed = ((run["masks"] & 4) > 0) & ((run["masks"] & 10) == 0) & (run["dod"] != -32768)
    false_pos = (run["sig"] != 0) & assessed & ~planted
    assert false_pos.sum() / (assessed & ~planted).sum() < 0.001


def test_leaf_fall_on_trees_is_masked_not_reported(run):
    tree_px = (S.trees(run["x"], run["y"], 1.0) > 0) & (run["dod"] != -32768)
    assert tree_px.sum() > 1000
    assert np.all(run["sig"][tree_px] == 0)
    assert np.mean((run["masks"][tree_px] & 2) > 0) > 0.99


def test_georeferencing_puts_the_slump_in_the_right_place(run):
    """Centre of the detected slump on the exported grid must be within 1 m of where it was planted."""
    det = (run["sig"] == -1) & within(run["x"], run["y"], S.SLUMP, 2.0)
    cx, cy = run["x"][det].mean(), run["y"][det].mean()
    assert np.hypot(cx - S.SLUMP[0], cy - S.SLUMP[1]) < 1.0
    # the transform written to meta.json must be the raster's own transform
    a, b, c, dd, e, f = run["meta"]["grid"]["transform"]
    with rasterio.open(run["dirs"]["web"] / f"dod_{run['meta']['final_key']}.tif") as r:
        assert (a, b, c, dd, e, f) == tuple(r.transform)[:6]


def test_alignment_steps_reduce_the_error(run):
    n = {s["key"]: s["nmad_m"] for s in run["meta"]["steps"]}
    assert n["4_final"] < n["1_vertical"]
    assert n["4_final"] < 0.5 * n["2_translation"]


def test_image_check_finds_no_remaining_sideways_offset(run):
    """The aerial-image check must agree with the height-based alignment when the truth is a pure similarity."""
    after = run["report"]["image_check"]["after_step4"]
    assert after["tiles_used"] >= 10
    assert abs(after["mean_east_m"]) < 0.1 and abs(after["mean_north_m"]) < 0.1
    assert after["sigma_h_m"] < 0.15


def test_threshold_is_consistent(run):
    th = run["report"]["threshold"]
    assert th["lod_flat_m"] == pytest.approx(1.96 * run["final"]["nmad_m"], rel=1e-6)
    assert th["lod_flat_m"] <= th["lod_at_20deg_m"] <= th["lod_at_35deg_m"]
    lod = run["lod"][run["lod"] != -32768] / 100
    assert lod.min() >= th["lod_flat_m"] - 0.011
    # about 5% (or fewer, since the threshold also allows for slope) of stable ground should pass by chance
    assert run["report"]["accuracy_check"]["stable_frac_beyond_lod"] <= 0.06
