"""End-to-end test: run the real pipeline (run_all.py: 01, then 02-04 for every pair) and the website's
significance rule on three synthetic surveys whose misalignment and ground changes are known exactly
(see synthetic_survey.py). Every comparison is checked.

This is the main guard against "hallucinated" change: the only changes the map may show are the
ones that were put in, for the dates being compared.
"""
import json, os, subprocess, sys
from pathlib import Path
import numpy as np, pytest, rasterio
import synthetic_survey as S

HERE = Path(__file__).resolve().parent
PROC = HERE.parent
WEB = PROC.parent / "web"
EPOCH = {"2024-10": "oct", "2025-03": "mar", "2026-12": "dec"}
PAIRS = ["2024-10_to_2025-03", "2024-10_to_2026-12", "2025-03_to_2026-12"]


@pytest.fixture(scope="session")
def pipeline(tmp_path_factory):
    root = tmp_path_factory.mktemp("synthetic")
    dirs = {k: root / k for k in ("input", "work", "outputs", "web")}
    for d in dirs.values(): d.mkdir()
    S.build(dirs["input"])
    env = dict(os.environ, COALTIP_INPUT=str(dirs["input"]), COALTIP_WORK=str(dirs["work"]),
               COALTIP_OUTPUTS=str(dirs["outputs"]), COALTIP_WEB_DATA=str(dirs["web"]))
    env.pop("COALTIP_PAIR", None)
    r = subprocess.run([sys.executable, "run_all.py"], cwd=PROC, env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
    return root, dirs


@pytest.fixture(scope="session", params=PAIRS)
def run(request, pipeline):
    root, dirs = pipeline
    pair = request.param
    pw = dirs["web"] / "pairs" / pair
    meta = json.load(open(pw / "meta.json"))
    final_key = meta["final_key"]
    with rasterio.open(pw / f"dod_{final_key}.tif") as d:
        dod = d.read(1); transform = d.transform
    lod = rasterio.open(pw / "lod.tif").read(1)
    masks = rasterio.open(pw / "masks.tif").read(1)
    final = next(s for s in meta["steps"] if s["key"] == final_key)
    # run the website's own significance code (src/render.js) on the exported files
    H, W = dod.shape
    tmp = root / pair; tmp.mkdir(exist_ok=True)
    (tmp / "dod.bin").write_bytes(dod.astype("<i2").tobytes())
    (tmp / "masks.bin").write_bytes(masks.astype(np.uint8).tobytes())
    (tmp / "lod.bin").write_bytes(lod.astype("<i2").tobytes())
    min_px = round(5 / (meta["grid"]["res"] ** 2))
    subprocess.run(["node", str(WEB / "tests" / "significance_cli.mjs"), str(tmp / "dod.bin"), str(tmp / "masks.bin"),
                    str(tmp / "lod.bin"), str(W), str(H), str(min_px), str(tmp / "sig.bin")], check=True)
    sig = np.frombuffer((tmp / "sig.bin").read_bytes(), np.int8).reshape(H, W)
    cols, rows = np.meshgrid(np.arange(W) + 0.5, np.arange(H) + 0.5)
    x, y = transform * (cols, rows)      # map (October) frame: where each change pixel is drawn
    a, b = meta["reference"], meta["aligned"]
    return dict(dirs=dirs, pair=pair, ref=EPOCH[a], tba=EPOCH[b], meta=meta, final=final, dod=dod, masks=masks,
                sig=sig, x=x, y=y, lod=lod, transform=transform,
                report=json.load(open(dirs["outputs"] / "pairs" / pair / "coregistration_report.json")))


def planted(run):
    """Changes that really happened between the two dates, and those that did not (in the map frame)."""
    a, b = run["ref"], run["tba"]
    new = [s for s in S.CHANGES[b] if s not in S.CHANGES[a]]
    return new, [s for s in (S.SLUMP, S.DEPOSIT, S.SUBTLE, S.GULLY) if s not in new]


def within(x, y, spec, r_scale=1.0):
    cx, cy, r, _ = spec
    return np.hypot(x - cx, y - cy) < r * r_scale


def test_recovers_the_known_transform(run):
    """The fitted transform must move the later survey onto the earlier one exactly (to within 10 cm)."""
    from simtrans import Sim3
    est = Sim3(run["report"]["similarity"]["params"], run["report"]["similarity"]["centre"])
    rng = np.random.default_rng(0)
    P = np.c_[rng.uniform(S.X0 + 50, S.X1 - 50, 5000), rng.uniform(S.Y0 + 50, S.Y1 - 50, 5000), rng.uniform(100, 200, 5000)]

    def to_oct(ep, Q):
        if ep == "oct": return Q
        M, C, T = S.true_matrix(ep), S.TRANSFORMS[ep]["centre"], S.TRANSFORMS[ep]["t"]
        return (Q - C) @ M.T + C + T

    def from_oct(ep, Q):
        if ep == "oct": return Q
        M, C, T = S.true_matrix(ep), S.TRANSFORMS[ep]["centre"], S.TRANSFORMS[ep]["t"]
        return (Q - C - T) @ np.linalg.inv(M).T + C

    truth = from_oct(run["ref"], to_oct(run["tba"], P))      # later raw -> true ground -> earlier raw
    err = np.linalg.norm(est.forward(P) - truth, axis=1)
    assert np.percentile(err, 99) < 0.10, f"{run['pair']}: 99th percentile point error {np.percentile(err, 99):.3f} m"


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
    new, old = planted(run)
    for spec in new:
        core = within(run["x"], run["y"], spec, 0.6)
        assert np.nanmedian(d[core]) == pytest.approx(spec[3], abs=0.08), f"{run['pair']}: change at {spec[:2]}"
    for spec in old:          # changes from other dates must read as (near) zero here
        core = within(run["x"], run["y"], spec, 0.6)
        assert abs(np.nanmedian(d[core])) < 0.08, f"{run['pair']}: no change expected at {spec[:2]}"


def test_real_changes_are_detected_with_the_right_sign(run):
    sig = run["sig"]
    new, _ = planted(run)
    for spec in new:
        if abs(spec[3]) < 1.0:
            continue
        area = within(run["x"], run["y"], spec, 0.8)
        assert np.mean(sig[area] == np.sign(spec[3])) > 0.95, f"{run['pair']}: {spec}"


def test_change_below_threshold_is_not_reported(run):
    assert abs(S.SUBTLE[3]) < run["final"]["lod95_m"], "test set-up: the subtle change must be below the threshold"
    subtle = within(run["x"], run["y"], S.SUBTLE, 0.8)
    assert np.mean(run["sig"][subtle] != 0) < 0.02


def test_no_hallucinated_change_anywhere_else(run):
    """Outside the changes made between these two dates, the tip must show (almost) nothing,
    including where changes happened between other dates."""
    new, _ = planted(run)
    zone = np.zeros(run["sig"].shape, bool)
    for spec in new:
        zone |= within(run["x"], run["y"], spec, 1.3)
    assessed = ((run["masks"] & 4) > 0) & ((run["masks"] & 10) == 0) & (run["dod"] != -32768)
    false_pos = (run["sig"] != 0) & assessed & ~zone
    assert false_pos.sum() / (assessed & ~zone).sum() < 0.001, f"{run['pair']}: {false_pos.sum()} false pixels"


def test_leaf_fall_on_trees_is_masked_not_reported(run):
    tree_px = (S.trees(run["x"], run["y"], 1.0) > 0) & (run["dod"] != -32768)
    assert tree_px.sum() > 1000
    assert np.all(run["sig"][tree_px] == 0)
    assert np.mean((run["masks"][tree_px] & 2) > 0) > 0.99


def test_georeferencing_puts_changes_in_the_right_place(run):
    """Each detected change must be drawn within 1 m of where it was planted, in every comparison
    (including those whose reference is not the first survey, which are drawn through frames.py)."""
    new, _ = planted(run)
    for spec in new:
        if abs(spec[3]) < 1.0:
            continue
        det = (run["sig"] == np.sign(spec[3])) & within(run["x"], run["y"], spec, 2.0)
        cx, cy = run["x"][det].mean(), run["y"][det].mean()
        assert np.hypot(cx - spec[0], cy - spec[1]) < 1.0, f"{run['pair']}: {spec} drawn at {cx:.1f}, {cy:.1f}"
    # the transform written to meta.json must be the raster's own transform
    assert tuple(run["meta"]["grid"]["transform"]) == tuple(run["transform"])[:6]


def test_all_comparisons_listed_in_the_index(pipeline):
    _, dirs = pipeline
    idx = json.load(open(dirs["web"] / "index.json"))
    assert [p["key"] for p in idx["pairs"]] == PAIRS
    assert list(idx["surveys"]) == list(EPOCH)
    assert idx["default"] == "2024-10_to_2026-12"
    for p in idx["pairs"]:
        assert (dirs["web"] / p["meta"].removeprefix("data/")).exists()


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
