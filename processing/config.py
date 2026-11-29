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

SURVEYS = {
    "2024-10": {"name": "Nant Yr Odyn (October 2024)", "label": "October 2024", "drone": "DJI Mini 2"},
    "2025-03": {"name": "Nant Yr Odyn (March 2025)", "label": "March 2025", "drone": "DJI Mini 3"},
}
REF, TBA = "2024-10", "2025-03"   # earlier survey is the reference; the later one is moved onto it

ANALYSIS_RES = 0.25   # m, grid used for alignment
WEB_RES = ANALYSIS_RES  # the change map uses the same grid the error was measured on (no resampling in between)
ORTHO_RES = 0.2       # m, imagery shipped to the browser
NODATA = -9999.0
EDGE_BUFFER = 30.0  # m; Pix4D interpolation artefacts ("fins") reach ~30 m in from the survey edges

def dsm_path(key): return INPUT_DIR / f"{SURVEYS[key]['name']}_dsm.tif"
def ortho_path(key): return INPUT_DIR / f"{SURVEYS[key]['name']}_transparent_mosaic_group1.tif"
for p in (WORK, OUTPUTS, WEB_DATA): p.mkdir(parents=True, exist_ok=True)
