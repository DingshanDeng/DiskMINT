"""NaN handling in the regridding helpers (plan step 2.3, bugs B2 / B3)."""

import numpy as np
import pytest

from diskmint import disk_density as dd


def test_fill_nan_all_nan_column_copied_from_nearest():
    """B2: a theta column that is NaN everywhere used to crash np.interp."""
    arr = np.outer(np.logspace(0, 2, 6), np.ones(5))
    arr[2, 1] = np.nan          # ordinary hole: interpolated along r
    arr[:, 4] = np.nan          # whole column empty
    out = dd.fill_nan_in_2d_array_inlog(arr)
    assert np.all(np.isfinite(out))
    np.testing.assert_allclose(out[:, 4], out[:, 3], rtol=1e-12)
    np.testing.assert_allclose(out[2, 1], np.sqrt(arr[1, 1] * arr[3, 1]), rtol=1e-12)


def test_fill_nan_without_empty_column_unchanged():
    rng = np.random.default_rng(0)
    arr = 10 ** rng.uniform(-3, 3, (8, 6))
    arr[[1, 5], [2, 3]] = np.nan
    out = dd.fill_nan_in_2d_array_inlog(arr)
    ok = np.isfinite(arr)
    np.testing.assert_allclose(out[ok], arr[ok], rtol=1e-12)
    assert np.all(np.isfinite(out))


def test_fill_nan_all_nan_array_does_not_crash():
    out = dd.fill_nan_in_2d_array_inlog(np.full((4, 3), np.nan))
    assert np.all(np.isnan(out))


@pytest.mark.parametrize("nr,nt,rin,rout", [
    (144, 132, 0.017050268597520207, 646.4525935905448),
    (151, 168, 0.16826996411262926, 1557.7114644205174),
    (102, 143, 0.03312797543632048, 1235.5091820600092),
])
def test_smooth_gas_temp_outer_ring_finite(nr, nt, rin, rout):
    """B3: grids where logspace round-off made the whole outer ring NaN."""
    rc = np.logspace(np.log10(rin), np.log10(rout), nr)
    th = np.linspace(0.3, np.pi / 2 - 1e-3, nt)
    T = 100 * rc[:, None] ** -0.5 * np.ones(nt)
    out = dd.smooth_gas_temp(rc, th, T)
    assert np.all(np.isfinite(out))
    np.testing.assert_allclose(out[-1], T[-1], rtol=1e-6)
