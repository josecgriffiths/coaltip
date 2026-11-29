"""Unit tests for the 7-parameter similarity transform (simtrans.py) on synthetic terrain with known answers."""
import numpy as np
import pytest
from rasterio.transform import from_origin
from simtrans import Sim3, sampler, fit, apply, nmad

RES = 0.5
TR = from_origin(1000.0, 2000.0, RES, RES)
H = W = 400   # 200 m x 200 m


def terrain(x, y):
    """Smooth hilly surface with slopes in every direction (needed to constrain horizontal shifts)."""
    x = x - 1100; y = y - 1900
    return (40 + 0.15 * x - 0.1 * y + 8 * np.sin(x / 17) * np.cos(y / 23)
            + 5 * np.cos((x + y) / 11) + 3 * np.sin(x / 7.3) + 2 * np.cos(y / 5.1))


def grid_xy():
    cols, rows = np.meshgrid(np.arange(W) + 0.5, np.arange(H) + 0.5)
    return TR * (cols, rows)


def raster_of_transformed_surface(sim_true, noise=0.0, seed=1):
    """Rasterise S^-1(true surface): what a survey that is offset by `sim_true` would record.
    Built independently of simtrans.apply() so the test is not circular."""
    from scipy.interpolate import griddata
    # dense points on the true surface (4x denser than the grid), moved by the inverse transform
    xs = np.arange(1000 - 10, 1000 + W * RES + 10, RES / 2)
    ys = np.arange(2000 + 10, 2000 - H * RES - 10, -RES / 2)
    X, Y = np.meshgrid(xs, ys)
    P = np.stack([X.ravel(), Y.ravel(), terrain(X, Y).ravel()], -1)
    M = sim_true.s * sim_true.R
    Pinv = ((P - sim_true.c - sim_true.p[:3]) @ np.linalg.inv(M).T) + sim_true.c
    gx, gy = grid_xy()
    z = griddata(Pinv[:, :2], Pinv[:, 2], (gx, gy), method="linear")
    rng = np.random.default_rng(seed)
    return z + rng.normal(0, noise, z.shape) if noise else z


def test_forward_inverse_roundtrip():
    sim = Sim3([1.2, -0.7, 300.0, 0.004, -0.002, 0.003, np.log(1.0003)], [1100, 1900, 40])
    rng = np.random.default_rng(0)
    P = rng.uniform([1000, 1800, 0], [1200, 2000, 100], (1000, 3))
    Q = sim.forward(P)
    back = sim.inverse_xy(Q[:, 0], Q[:, 1], Q[:, 2])
    assert np.allclose(back, P, atol=1e-8)


def test_sampler_uses_pixel_centres():
    """On a plane, bilinear sampling must return the exact plane value at any point."""
    gx, gy = grid_xy()
    plane = 3 + 0.2 * gx - 0.1 * gy
    f = sampler(plane, TR)
    x = np.array([1010.3, 1100.0, 1150.77]); y = np.array([1990.1, 1900.0, 1850.25])
    assert np.allclose(f(x, y), 3 + 0.2 * x - 0.1 * y, atol=1e-9)


def test_sampler_returns_nan_off_grid_and_in_holes():
    gx, gy = grid_xy()
    a = terrain(gx, gy); a[100:110, 100:110] = np.nan
    f = sampler(a, TR)
    hx, hy = TR * (105.5, 105.5)
    assert np.isnan(f(np.array([hx]), np.array([hy])))[0]
    assert np.isnan(f(np.array([900.0]), np.array([1900.0])))[0]


def test_nmad_matches_standard_deviation_for_normal_errors():
    x = np.random.default_rng(3).normal(0, 0.34, 200000)
    assert nmad(x) == pytest.approx(0.34, rel=0.01)


@pytest.mark.parametrize("params", [
    [0.0, 0.0, 0.0, 0, 0, 0, 0],                                  # identity
    [2.3, -1.4, 298.6, 0.0, 0.0, 0.0, 0.0],                       # pure translation (incl. 300 m height offset)
    [-0.7, 2.2, 298.6, np.radians(-0.28), np.radians(-0.06), np.radians(-0.09), np.log(1 - 175e-6)],  # real-world-like
])
def test_fit_recovers_known_transform(params):
    gx, gy = grid_xy()
    ref = terrain(gx, gy)
    centre = [1100.0, 1900.0, 40.0]
    truth = Sim3(params, centre)
    tba = raster_of_transformed_surface(truth, noise=0.05)
    mask = np.ones_like(ref, bool); mask[:40] = mask[-40:] = False; mask[:, :40] = mask[:, -40:] = False
    init = [0, 0, float(np.nanmedian(ref - tba)), 0, 0, 0, 0]
    est = fit(ref, tba, TR, mask, init=init)
    # compare what the transforms DO to points, which is independent of the centre used to parametrise them
    rng = np.random.default_rng(5)
    P = np.c_[rng.uniform(1030, 1170, 2000), rng.uniform(1830, 1970, 2000), rng.uniform(0, 100, 2000)]
    err = np.linalg.norm(est.forward(P) - truth.forward(P), axis=1)
    assert err.max() < 0.05, f"max point error {err.max():.3f} m"


def test_apply_reproduces_reference_with_no_false_change():
    """After fitting and applying, an unchanged surface must difference to ~0 everywhere."""
    gx, gy = grid_xy()
    ref = terrain(gx, gy)
    truth = Sim3([-0.7, 2.2, 298.6, np.radians(-0.28), np.radians(-0.06), np.radians(-0.09), np.log(1 - 175e-6)],
                 [1100.0, 1900.0, 40.0])
    tba = raster_of_transformed_surface(truth, noise=0.0)
    mask = np.zeros_like(ref, bool); mask[40:-40, 40:-40] = True
    est = fit(ref, tba, TR, mask, init=[0, 0, float(np.nanmedian(ref - tba)), 0, 0, 0, 0])
    aligned = apply(est, tba, TR)
    dh = (aligned - ref)[40:-40, 40:-40]
    assert np.nanmedian(np.abs(dh)) < 0.02
    assert np.nanpercentile(np.abs(dh), 99) < 0.1


def test_real_change_survives_alignment():
    """A 2 m deep hole that is NOT in the fitting mask must still be measured as about -2 m after alignment."""
    gx, gy = grid_xy()
    ref = terrain(gx, gy)
    truth = Sim3([1.0, -0.5, 250.0, np.radians(0.2), 0, np.radians(0.1), 0], [1100.0, 1900.0, 40.0])
    tba = raster_of_transformed_surface(truth)
    # carve the hole into the aligned frame: easiest is to lower the raw survey where the hole maps to
    hole = (gx - 1100) ** 2 + (gy - 1900) ** 2 < 15 ** 2
    hole_raw = truth.inverse_xy(gx, gy, ref)  # raw-frame position of hole points
    from scipy.interpolate import griddata
    in_hole_raw = griddata(hole_raw[..., :2].reshape(-1, 2), hole.ravel().astype(float), (gx, gy), method="nearest") > 0.5
    tba = np.where(in_hole_raw, tba - 2.0, tba)
    mask = np.zeros_like(ref, bool); mask[40:-40, 40:-40] = True
    mask &= ~((gx - 1100) ** 2 + (gy - 1900) ** 2 < 25 ** 2)   # the hole is excluded from fitting, like the tip
    est = fit(ref, tba, TR, mask, init=[0, 0, float(np.nanmedian(ref - tba)), 0, 0, 0, 0])
    dh = apply(est, tba, TR) - ref
    core = (gx - 1100) ** 2 + (gy - 1900) ** 2 < 10 ** 2
    assert np.nanmedian(dh[core]) == pytest.approx(-2.0, abs=0.1)
    assert np.nanmedian(np.abs(dh[mask])) < 0.05


def test_fit_is_unbiased_with_noisy_surfaces():
    """Regression test. Before smoothing was added, 0.15 m of pixel noise on both surfaces biased the
    rotation and scale enough to give ~0.5 m of horizontal error on a synthetic site."""
    gx, gy = grid_xy()
    ref = terrain(gx, gy)
    truth = Sim3([-0.7, 2.2, 298.6, np.radians(-0.28), np.radians(-0.06), np.radians(-0.09), np.log(1 - 175e-6)],
                 [1100.0, 1900.0, 40.0])
    tba = raster_of_transformed_surface(truth)
    rng = np.random.default_rng(11)
    ref_n = ref + rng.normal(0, 0.3, ref.shape)
    tba_n = tba + rng.normal(0, 0.3, tba.shape)
    mask = np.zeros_like(ref, bool); mask[40:-40, 40:-40] = True
    est = fit(ref_n, tba_n, TR, mask, init=[0, 0, float(np.nanmedian(ref_n - tba_n)), 0, 0, 0, 0])
    P = np.c_[np.random.default_rng(5).uniform(1030, 1170, 2000), np.random.default_rng(6).uniform(1830, 1970, 2000),
              np.random.default_rng(7).uniform(0, 100, 2000)]
    err = np.linalg.norm(est.forward(P) - truth.forward(P), axis=1)
    assert np.percentile(err, 99) < 0.05, f"99th percentile point error {np.percentile(err, 99):.3f} m"
