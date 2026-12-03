"""Where each survey sits relative to the first one (BASE), so every comparison is drawn in one map frame.

Each comparison is aligned on its own (the later survey moved onto the earlier one), in the earlier
survey's own raw GNSS frame. When that earlier survey is not BASE, its results are drawn on the map
through the BASE-to-that-survey alignment, so a feature appears in the same place in every comparison.
Only positions on the map change; the heights and the change values are never resampled.
"""
import json
from rasterio.transform import Affine
from config import BASE, OUTPUTS
from simtrans import Sim3


def horizontal_affine(sim):
    """The sideways part of a similarity transform (raw position -> aligned position), as an affine."""
    A = sim.s * sim.R[:2, :2]; c = sim.c[:2]; t = sim.p[:2]
    b = c + t - A @ c
    return Affine(A[0, 0], A[0, 1], b[0], A[1, 0], A[1, 1], b[1])


def to_base(key):
    """Affine taking a position in survey `key`'s raw frame to the BASE survey's frame."""
    if key == BASE:
        return Affine.identity()
    path = OUTPUTS / "pairs" / f"{BASE}_to_{key}" / "coregistration_report.json"
    if not path.exists():
        raise FileNotFoundError(f"{path} is missing: process the {BASE} -> {key} comparison first (run_all.py does this)")
    rep = json.load(open(path))
    return horizontal_affine(Sim3(rep["similarity"]["params"], rep["similarity"]["centre"]))
