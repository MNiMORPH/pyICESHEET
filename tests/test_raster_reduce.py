"""Area-averaging reduction operator (io.raster.block_reduce / read_netcdf_coarsened).

block_reduce underpins idea #1: reduce fine fields to the model grid by
area-averaging rather than striding, so a coarse cell is the mean of the fine
cells it covers (a fair coarse-vs-fine comparison, and consistent inputs across
resolutions).
"""

import numpy as np
import pytest

from pyicesheet.io.raster import block_reduce


def test_block_reduce_exact_mean():
    a = np.arange(16, dtype=float).reshape(4, 4)
    r = block_reduce(a, 2)
    # top-left 2x2 block is [[0,1],[4,5]] -> mean 2.5
    assert r.shape == (2, 2)
    assert r[0, 0] == pytest.approx(2.5)
    assert r[-1, -1] == pytest.approx(12.5)          # [[10,11],[14,15]]


def test_block_reduce_ignores_nan_and_all_nan_block_is_nan():
    a = np.ones((2, 4))
    a[0, 0] = np.nan                                  # one NaN in the first block
    a[:, 2:] = np.nan                                 # second block all NaN
    r = block_reduce(a, 2)
    assert r[0, 0] == pytest.approx(1.0)             # NaN ignored, rest are 1
    assert np.isnan(r[0, 1])                          # all-NaN block -> NaN


def test_block_reduce_trims_partial_trailing_block():
    a = np.ones((5, 5))
    r = block_reduce(a, 2)                            # 5 -> 4, last row/col dropped
    assert r.shape == (2, 2)


def test_block_reduce_factor_one_is_identity():
    a = np.arange(9, dtype=float).reshape(3, 3)
    assert np.array_equal(block_reduce(a, 1), a)


def test_block_reduce_preserves_area_mean_vs_stride():
    # A ramp: the block-mean equals the true area average; a strided sample does not.
    a = np.arange(100, dtype=float).reshape(10, 10)
    r = block_reduce(a, 5)
    assert r.mean() == pytest.approx(a.mean())        # area-average preserved


def test_read_netcdf_coarsened_matches_block_reduce(tmp_path):
    netCDF4 = pytest.importorskip("netCDF4")
    x = np.arange(12, dtype=float)
    y = np.arange(8, dtype=float)
    v = np.arange(8 * 12, dtype=float).reshape(8, 12)
    v[0, 0] = -9999.0                                 # a fill value
    p = tmp_path / "t.nc"
    ds = netCDF4.Dataset(p, "w")
    ds.createDimension("x", 12); ds.createDimension("y", 8)
    ds.createVariable("x", "f8", ("x",))[:] = x
    ds.createVariable("y", "f8", ("y",))[:] = y
    ds.createVariable("v", "f8", ("y", "x"))[:] = v
    ds.close()

    from pyicesheet.io.raster import read_netcdf_coarsened
    xr, yr, out = read_netcdf_coarsened(str(p), "v", factor=4)
    ref = block_reduce(np.where(v <= -9990.0, np.nan, v), 4)
    assert np.allclose(out, ref, equal_nan=True)
    assert xr.shape == (3,) and yr.shape == (2,)
