"""Paths and settings shared by every step of the pipeline."""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
# Folder holding the four Pix4D exports. Defaults to the folder above this one.
INPUT_DIR = Path(os.environ.get("COALTIP_INPUT", HERE.parent))
# Output folders can be redirected with environment variables (the automated tests use this).
WORK = Path(os.environ.get("COALTIP_WORK", HERE / "work"))                          # intermediate rasters (safe to delete)
OUTPUTS = Path(os.environ.get("COALTIP_OUTPUTS", HERE / "outputs"))                 # GeoTIFFs worth keeping / opening in QGIS
WEB_DATA = Path(os.environ.get("COALTIP_WEB_DATA", HERE.parent / "web" / "public" / "data"))

# Every survey of the site, oldest first. Add a line here for each new flight (file names as exported by Pix4D).
SURVEYS = {
    "2024-10": {"name": "Nant Yr Odyn (October 2024)", "label": "October 2024", "drone": "DJI Mini 2", "season": "Autumn, trees in leaf"},
    "2025-03": {"name": "Nant Yr Odyn (March 2025)", "label": "March 2025", "drone": "DJI Mini 3", "season": "Early spring, most trees bare"},
    "2026-12": {"name": "Nant Yr Odyn (December 2026)", "label": "December 2026", "drone": "DJI Mini 4 Pro", "season": "Winter, trees bare",
                # Pix4D exported 2.43 cm pixels (1.8 GB); the files were block-averaged 5 x 5 to 12.15 cm on the laptop
                # before upload (same corner, same CRS). Still much finer than the 0.25 m analysis grid.
                "gsd_cm": 2.4},
}
# The first survey sets the map position: every comparison is drawn in its frame, so all maps line up.
BASE = next(iter(SURVEYS))

def dsm_path(key): return INPUT_DIR / f"{SURVEYS[key]['name']}_dsm.tif"
def ortho_path(key): return INPUT_DIR / f"{SURVEYS[key]['name']}_transparent_mosaic_group1.tif"
def available(): return [k for k in SURVEYS if dsm_path(k).exists() and ortho_path(k).exists()]

# The comparison being processed: COALTIP_PAIR="REF:TBA" (the later survey is moved onto the earlier one).
# run_all.py sets this for every pair; by default the first two available surveys are compared.
_pair = os.environ.get("COALTIP_PAIR")
REF, TBA = _pair.split(":") if _pair else (available() + list(SURVEYS))[:2]
assert REF in SURVEYS and TBA in SURVEYS and REF < TBA, f"bad pair {REF}:{TBA}"
PAIR = f"{REF}_to_{TBA}"

# Welsh Government LiDAR bare-earth model (OGL v3.0) covering the site, in British National Grid. Used to fill the
# ground under trees and beyond the survey for the water-flow layer (06_water_flow.py). Optional.
LIDAR_DTM = Path(os.environ.get("COALTIP_LIDAR", INPUT_DIR / "lidar_dtm_bng.tif"))

ANALYSIS_RES = 0.25   # m, grid used for alignment
WEB_RES = ANALYSIS_RES  # the change map uses the same grid the error was measured on (no resampling in between)
ORTHO_RES = 0.2       # m, imagery shipped to the browser
NODATA = -9999.0
EDGE_BUFFER = 30.0  # m; Pix4D interpolation artefacts ("fins") reach ~30 m in from the survey edges

# Files shared by every comparison live in WORK / OUTPUTS / WEB_DATA; each comparison gets its own sub-folder.
PAIR_WORK = WORK / "pairs" / PAIR
PAIR_OUT = OUTPUTS / "pairs" / PAIR
PAIR_WEB = WEB_DATA / "pairs" / PAIR
for p in (WORK, OUTPUTS, WEB_DATA): p.mkdir(parents=True, exist_ok=True)


def pair_dirs():
    """Create this comparison's folders (only the scripts that write per-comparison files call this)."""
    for p in (PAIR_WORK, PAIR_OUT, PAIR_WEB): p.mkdir(parents=True, exist_ok=True)
