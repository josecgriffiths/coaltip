"""Surface water flow: where rain falling on and around the tip would run and collect.

Same method as the coal tip mapping project's runoff model, so the two agree:
  1. a ground surface: the drone survey where it shows bare or low ground, the Welsh Government LiDAR
     bare-earth model under trees and scrub and beyond the survey (so water from upslope is counted);
  2. light smoothing (3 x 3 cells at 1 m) so ruts and single stones do not steer the flow;
  3. pits and depressions filled, flats resolved, D8 flow directions and flow accumulation (pysheds);
  4. ponding: hollows at least POND_DEPTH deep and POND_AREA in area, where water would collect before
     spilling on;
  5. the ground outside the tip that drains onto it.

This shows where water would flow over the ground surface. It is not a flood or rainfall-runoff model:
it says nothing about how much water, how fast, soakaway into the tip, or drains and culverts.
"""
import numpy as np
from scipy import ndimage as ndi

if not hasattr(np, "in1d"):          # pysheds 0.5 still calls np.in1d (removed in NumPy 2.4)
    np.in1d = np.isin
from pysheds.grid import Grid
from pysheds.sview import Raster, ViewFinder

DIRMAP = (64, 128, 1, 2, 4, 8, 16, 32)          # N, NE, E, SE, S, SW, W, NW (pysheds encoding)
STEP = {64: (-1, 0), 128: (-1, 1), 1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1), 16: (0, -1), 32: (-1, -1)}
POND_DEPTH = 0.15    # m
POND_AREA = 20.0     # m2
NODATA = -9999.0


def route(z, transform, crs="EPSG:32630", smooth=3):
    """D8 routing on a surface (NaN = no data). Returns dict of arrays: smoothed surface, filled surface,
    flow direction codes and upslope area in m2 (each cell counts its own area)."""
    res = abs(transform.a)
    bad = ~np.isfinite(z)
    zs = ndi.uniform_filter(np.where(bad, np.nanmean(z), z), smooth) if smooth > 1 else np.where(bad, np.nanmean(z), z)
    zs = np.where(bad, NODATA, zs).astype(np.float64)
    vf = ViewFinder(affine=transform, shape=z.shape, crs=crs, nodata=NODATA)
    grid = Grid.from_raster(Raster(zs, viewfinder=vf))
    dem0 = Raster(zs, viewfinder=vf)
    filled = grid.fill_depressions(grid.fill_pits(dem0))
    flat = grid.resolve_flats(filled)
    fdir = grid.flowdir(flat, dirmap=DIRMAP)
    acc = np.asarray(grid.accumulation(fdir, dirmap=DIRMAP), dtype=np.float64) * res * res
    # D-infinity spreads flow between the two steepest neighbours, so on smooth open slopes water runs as a
    # sheet instead of D8's straight, grid-aligned lines; used for the picture. D8 is kept for tracing paths.
    fdinf = grid.flowdir(flat, routing="dinf")
    acc_dinf = np.asarray(grid.accumulation(fdinf, routing="dinf"), dtype=np.float64) * res * res
    out = {"surface": np.where(bad, np.nan, zs), "filled": np.where(bad, np.nan, np.asarray(filled, float)),
           "fdir": np.asarray(fdir), "area_m2": np.where(bad, np.nan, acc),
           "area_dinf_m2": np.where(bad, np.nan, acc_dinf)}
    return out


def ponds(r, res, depth=POND_DEPTH, area=POND_AREA):
    """Hollows where water would collect: filled minus actual surface, at least `depth` deep, in patches
    of at least `area` m2. Returns (mask, depth array)."""
    d = r["filled"] - r["surface"]
    m = np.isfinite(d) & (d >= depth)
    lab, n = ndi.label(m)
    if n:
        sizes = ndi.sum(np.ones_like(lab), lab, range(1, n + 1)) * res * res
        m = np.isin(lab, np.nonzero(sizes >= area)[0] + 1)
    return m, np.where(m, d, 0.0)


def downstream(fdir):
    """Index of the cell each cell drains to (-1 at the edge or a sink)."""
    R, C = fdir.shape
    rr, cc = np.indices((R, C))
    dest = np.full(R * C, -1, np.int64)
    for code, (dr, dc) in STEP.items():
        m = fdir == code
        r2, c2 = rr[m] + dr, cc[m] + dc
        ok = (r2 >= 0) & (r2 < R) & (c2 >= 0) & (c2 < C)
        src = (rr[m] * C + cc[m])[ok]
        dest[src] = r2[ok] * C + c2[ok]
    return dest


def drains_onto(fdir, target):
    """Cells outside `target` whose flow path reaches `target` (the catchment draining onto it).
    Grows upstream from the target one step at a time: a cell joins when the cell it drains to has joined."""
    dest = downstream(fdir)
    has = dest >= 0
    reached = target.ravel().copy()
    frontier = reached.copy()
    while frontier.any():
        new = has & ~reached
        new[new] = frontier[dest[new]]
        reached |= new
        frontier = new
    return reached.reshape(target.shape) & ~target


def flow_intensity(area_m2, lo=500.0, hi=1_000_000.0):
    """0..1 on a log scale from `lo` (0.05 ha, where water starts to gather) to `hi` (100 ha); NaN below `lo`."""
    a = np.where(np.isfinite(area_m2) & (area_m2 >= lo), area_m2, np.nan)
    return np.clip((np.log10(a) - np.log10(lo)) / (np.log10(hi) - np.log10(lo)), 0, 1)


def flow_class(area_m2, edges=(1_000.0, 5_000.0, 20_000.0, 100_000.0)):
    """0 = below the smallest edge (not drawn); 1..4 = flow paths draining 0.1, 0.5, 2 and 10 ha or more.
    0.1 ha is where overland flow starts to gather into a path (as in the coal tip mapping project)."""
    c = np.zeros(area_m2.shape, np.uint8)
    for i, e in enumerate(edges, start=1):
        c[np.isfinite(area_m2) & (area_m2 >= e)] = i
    return c
