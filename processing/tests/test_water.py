"""Water flow routing on surfaces whose answer is known."""
import numpy as np
from rasterio.transform import from_origin
import water

TR = from_origin(0, 200, 1.0, 1.0)


def valley():
    """A V-shaped valley sloping south: water must gather in the centre line and run south."""
    y, x = np.mgrid[0:200, 0:120].astype(float)
    return 100.0 - 0.05 * y + 0.2 * np.abs(x - 60)


def test_flow_gathers_in_the_valley_and_grows_downhill():
    r = water.route(valley(), TR, smooth=1)
    a = r["area_m2"]
    centre, side = a[150, 58:63].max(), a[150, 20]
    assert centre > 50 * side
    assert a[180, 58:63].max() > a[60, 58:63].max()


def test_upslope_area_is_conserved_at_the_outlet():
    """Everything drains south off a closed valley: the outlet row carries the whole area."""
    z = valley()
    r = water.route(z, TR, smooth=1)
    assert r["area_m2"][-1].sum() >= 0.95 * z.size


def test_a_hollow_is_found_as_a_pond_and_a_bump_is_not():
    yy, xx = np.mgrid[0:200, 0:120]
    z = 100.0 - 0.01 * yy                          # gentle slope, so a 0.5 m hollow holds water across its width
    hollow = np.hypot(yy - 100, xx - 30) < 6
    bump = np.hypot(yy - 100, xx - 90) < 6
    z = z - 0.5 * hollow + 0.5 * bump
    r = water.route(z, TR, smooth=1)
    m, d = water.ponds(r, 1.0)
    assert m[hollow].mean() > 0.5 and d[hollow].max() >= 0.4
    assert not m[bump].any()


def test_catchment_onto_a_target_is_the_ground_upslope_of_it():
    z = valley()
    r = water.route(z, TR, smooth=1)
    target = np.zeros(z.shape, bool); target[150:160, 40:80] = True
    c = water.drains_onto(r["fdir"], target)
    assert c[60, 60] and c[100, 45]           # upslope, inside the valley
    assert not c[190, 60]                     # downslope of the target
    assert not (c & target).any()


def test_dinf_also_concentrates_flow_in_the_valley():
    r = water.route(valley(), TR, smooth=1)
    a = r["area_dinf_m2"]
    assert a[150, 55:66].max() > 20 * a[150, 20]
    t = water.flow_intensity(np.array([100.0, 500.0, 1e6, 1e8]))
    assert np.isnan(t[0]) and t[1] == 0 and t[2] == 1 and t[3] == 1
