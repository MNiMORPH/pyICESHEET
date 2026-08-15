"""Raster input/output.

Readers for gridded fields (bed topography, and optionally a pre-rasterized
shear-stress field), plus a GeoTIFF writer for results. Heavy geospatial
dependencies (``netCDF4``, ``rasterio``) are imported lazily so the numerical
core does not require them.
"""

from __future__ import annotations

import warnings

import numpy as np

from ..fields import RasterField

__all__ = [
    "read_netcdf_downsampled",
    "read_netcdf_coarsened",
    "block_reduce",
    "fill_invalid",
    "grid_transform",
    "write_geotiff",
]


def read_netcdf_downsampled(path, var, factor=1, x_name="x", y_name="y",
                            fill_below=-9990.0):
    """Read a NetCDF variable, strided by ``factor`` for downsampling.

    Returns ``(x, y, values)`` with 1-D coordinate arrays and a 2-D array shaped
    ``(len(y), len(x))``. Values ``<= fill_below`` are set to NaN (BedMachine
    uses -9999 as a fill). Reading a coarse stride keeps a multi-GB file
    tractable and is itself a mild anti-alias smoothing.
    """
    import netCDF4

    ds = netCDF4.Dataset(path)
    try:
        x = np.asarray(ds[x_name][::factor], dtype=float)
        y = np.asarray(ds[y_name][::factor], dtype=float)
        v = np.asarray(ds[var][::factor, ::factor], dtype=float)
    finally:
        ds.close()
    if fill_below is not None:
        v = np.where(v <= fill_below, np.nan, v)
    return x, y, v


def block_reduce(values, factor, func=np.nanmean):
    """Area-reduce a 2-D array by an integer factor via block aggregation.

    Each output cell aggregates a ``factor x factor`` block of inputs with
    ``func`` (default :func:`numpy.nanmean`, so ``NaN`` fill cells are ignored and
    an all-``NaN`` block yields ``NaN``). Both axes are trimmed to a whole
    multiple of ``factor``; a partial trailing block is dropped. Unlike strided
    downsampling (:func:`read_netcdf_downsampled`), this preserves the
    *area-average* -- a coarse cell is the mean of the fine cells it covers --
    which is the correct reduction when comparing a coarse reconstruction to fine
    observations, or when feeding consistently-reduced fields to the solver across
    resolutions.
    """
    if factor < 1:
        raise ValueError("factor must be >= 1")
    values = np.asarray(values, dtype=float)
    if factor == 1:
        return values
    ny, nx = values.shape
    ny, nx = ny // factor * factor, nx // factor * factor
    blocks = values[:ny, :nx].reshape(ny // factor, factor, nx // factor, factor)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)   # all-NaN blocks
        return func(blocks, axis=(1, 3))


def _reduce_coords(c, factor):
    """Block-mean a 1-D coordinate array to match :func:`block_reduce` centres."""
    n = len(c) // factor * factor
    return c[:n].reshape(n // factor, factor).mean(axis=1)


def read_netcdf_coarsened(path, var, factor=1, x_name="x", y_name="y",
                          fill_below=-9990.0):
    """Read a NetCDF variable and area-average it to a coarser grid.

    Like :func:`read_netcdf_downsampled`, but block-averages ``factor x factor``
    cells (ignoring values ``<= fill_below``) instead of striding, so the result
    is the true area-mean at the coarse resolution rather than a point sample.
    The variable is read in row-strips of ``factor`` rows to keep memory bounded
    on multi-GB files. Returns ``(x, y, values)`` with block-centre coordinate
    arrays and a 2-D array shaped ``(len(y), len(x))``.
    """
    import netCDF4

    ds = netCDF4.Dataset(path)
    try:
        x = np.asarray(ds[x_name][:], dtype=float)
        y = np.asarray(ds[y_name][:], dtype=float)
        vobj = ds[var]
        ny_full, nx_full = vobj.shape
        ny = ny_full // factor * factor
        nx = nx_full // factor * factor
        xr, yr = _reduce_coords(x, factor), _reduce_coords(y, factor)
        out = np.empty((ny // factor, nx // factor), dtype=float)
        for j in range(0, ny, factor):
            strip = np.asarray(vobj[j:j + factor, :nx], dtype=float)
            if fill_below is not None:
                strip = np.where(strip <= fill_below, np.nan, strip)
            out[j // factor, :] = block_reduce(strip, factor)[0]
    finally:
        ds.close()
    return xr, yr, out


def fill_invalid(values, method="median"):
    """Fill NaNs in a 2-D array.

    ``method="median"`` fills with the array median (cheap; fine for fill cells
    that lie outside the ice). ``method="nearest"`` fills each NaN from its
    nearest valid neighbour (better near the ice boundary).
    """
    values = np.array(values, dtype=float)
    nan = np.isnan(values)
    if not nan.any():
        return values
    if method == "median":
        values[nan] = np.nanmedian(values)
    elif method == "nearest":
        from scipy.ndimage import distance_transform_edt
        idx = distance_transform_edt(nan, return_distances=False,
                                     return_indices=True)
        values = values[tuple(idx)]
    else:
        raise ValueError(f"unknown fill method {method!r}")
    return values


def grid_transform(x, y):
    """Affine transform (top-left origin) for a regular grid given 1-D coords."""
    from rasterio.transform import from_origin
    resx = abs(float(x[1] - x[0]))
    resy = abs(float(y[1] - y[0]))
    west = min(float(x[0]), float(x[-1]))
    north = max(float(y[0]), float(y[-1]))
    return from_origin(west - resx / 2, north + resy / 2, resx, resy), resx, resy


def write_geotiff(path, grid, x, y, crs=None, nodata=np.nan):
    """Write a 2-D array to a GeoTIFF. ``grid`` must be top-down (north first).

    ``crs`` may be anything rasterio understands (a pyproj CRS, ``"EPSG:3413"``,
    WKT, a proj4 string); ``None`` writes an unprojected raster.
    """
    import rasterio
    if crs is not None:
        from rasterio.crs import CRS
        crs = CRS.from_user_input(crs)
    transform, _, _ = grid_transform(x, y)
    grid = np.asarray(grid, dtype="float32")
    with rasterio.open(
        path, "w", driver="GTiff", height=grid.shape[0], width=grid.shape[1],
        count=1, dtype="float32", crs=crs, transform=transform, nodata=nodata,
    ) as dst:
        dst.write(grid, 1)


def field_from_netcdf(path, var, factor=1, fill="median", **kw):
    """Convenience: read a NetCDF variable and return a :class:`RasterField`."""
    x, y, v = read_netcdf_downsampled(path, var, factor=factor, **kw)
    v = fill_invalid(v, method=fill)
    return RasterField.from_arrays(x, y, v)
