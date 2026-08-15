"""Run a reconstruction from a declarative config (a dict or a YAML file).

This is the declarative counterpart to building :class:`~pyicesheet.grid.GridModel`
/ :class:`~pyicesheet.solver.FlowlineModel` by hand: pick a solver, describe the
inputs, solve, and (optionally) write the surface. It is the convenient entry
point for batch / HPC runs and for a GRASS-adjacent workflow.

Schema (paths absolute or relative to the working directory)::

    method: grid                 # grid (default) | flowline
    inputs:
      bed:    {path: bed.nc, var: bed, factor: 33, reduce: mean, smooth_sigma: 1.0}
      tau:    {polygons: tau.shp, attribute: shear_stre, smooth_sigma: 1.5}
              # ...or a raster: {path: tau.nc, var: tau, factor: 33, reduce: mean}
      margin: {path: margin.shp, simplify: 5000}
    config: {min_thickness: 1.0, min_elevation: 0.0, tol: 0.01}
    output: {path: out.tif}      # .tif (GeoTIFF) | .npz

``reduce`` is ``stride`` (fast point-sample) or ``mean`` (area-average; see
:func:`pyicesheet.io.raster.read_netcdf_coarsened`). Any field may instead be
given as an in-memory object — a :class:`~pyicesheet.fields.RasterField` for
bed/tau, a shapely geometry for the margin — for programmatic use.

Run from the command line with ``python -m pyicesheet CONFIG.yml``.
"""

from __future__ import annotations

import numpy as np

from .config import GridConfig, FlowlineConfig
from .fields import RasterField

__all__ = ["load_config", "run"]


def load_config(config):
    """Return a config dict from a dict (passthrough) or a YAML file path."""
    if isinstance(config, dict):
        return config
    import yaml
    with open(config) as fh:
        return yaml.safe_load(fh)


def _read_raster_arrays(spec):
    """Read a raster spec to native-orientation arrays ``(x, y, values)``."""
    from .io.raster import (read_netcdf_downsampled, read_netcdf_coarsened,
                            fill_invalid)
    read = read_netcdf_coarsened if spec.get("reduce") == "mean" \
        else read_netcdf_downsampled
    x, y, v = read(spec["path"], spec["var"], factor=int(spec.get("factor", 1)))
    v = fill_invalid(v, method="nearest")
    return x, y, _smooth(v, spec.get("smooth_sigma"))


def _smooth(values, sigma):
    sigma = float(sigma or 0.0)
    if sigma <= 0.0:
        return values
    from scipy.ndimage import gaussian_filter
    return gaussian_filter(values, sigma)


def _bed_field(spec):
    if isinstance(spec, RasterField):
        return spec
    return RasterField.from_arrays(*_read_raster_arrays(spec))


def _tau_field(spec, bed):
    """Build the shear-stress field on the bed grid (polygons or raster)."""
    if isinstance(spec, RasterField):
        return spec
    if "polygons" in spec:
        from .io.vector import read_polygons, rasterize_polygons
        from .io.raster import fill_invalid
        ss = read_polygons(spec["polygons"])
        # Rasterize onto the bed's grid, then smooth upstream. rasterize_polygons
        # returns north-first (row 0 = y max); RasterField wants ascending y
        # (row 0 = y min), so flip.
        tau = rasterize_polygons(ss.geometry, ss[spec.get("attribute", "value")],
                                 bed.x, bed.y, fill=np.nan)
        tau = _smooth(fill_invalid(tau, "nearest"), spec.get("smooth_sigma"))
        return RasterField(bed.x, bed.y, tau[::-1, :])
    x, y, v = _read_raster_arrays(spec)
    field = RasterField.from_arrays(x, y, v)
    if field.values.shape != bed.values.shape:
        raise ValueError(
            f"tau grid {field.values.shape} != bed grid {bed.values.shape}; "
            "give tau as polygons or on the bed's grid")
    return field


def _margin(spec):
    from shapely.geometry.base import BaseGeometry
    if isinstance(spec, BaseGeometry):
        return spec
    from .io.vector import read_polygon
    poly = read_polygon(spec["path"])
    tol = float(spec.get("simplify", 0) or 0)
    return poly.simplify(tol) if tol > 0 else poly


def _write_output(surface, spec):
    """Write a GridSurface/IceSurface to .tif (GeoTIFF) or .npz."""
    path = spec["path"]
    grid = hasattr(surface, "surface")            # GridSurface vs IceSurface cloud
    if path.endswith((".tif", ".tiff")):
        if not grid:
            raise ValueError("GeoTIFF output requires the grid solver")
        from .io.raster import write_geotiff
        # write_geotiff wants a north-first (top-down) array.
        write_geotiff(path, surface.surface[::-1, :], surface.x, surface.y)
    elif path.endswith(".npz"):
        if grid:
            np.savez(path, x=surface.x, y=surface.y, elevation=surface.surface,
                     thickness=surface.thickness, bed=surface.bed)
        else:
            np.savez(path, x=surface.x, y=surface.y, elevation=surface.elevation,
                     thickness=surface.thickness, bed=surface.bed)
    else:
        raise ValueError(f"unknown output extension: {path!r} (use .tif or .npz)")


def run(config):
    """Build inputs, solve, optionally write output; return the surface."""
    cfg = load_config(config)
    method = cfg.get("method", "grid")
    inputs = cfg["inputs"]

    bed = _bed_field(inputs["bed"])
    tau = _tau_field(inputs["tau"], bed)
    margin = _margin(inputs["margin"])
    params = cfg.get("config", {})

    if method == "grid":
        from .grid import GridModel
        surface = GridModel(bed, tau, margin, GridConfig(**params)).solve()
    elif method == "flowline":
        from .solver import FlowlineModel
        surface = FlowlineModel(bed, tau, margin, FlowlineConfig(**params)).solve()
    else:
        raise ValueError(f"unknown method {method!r} (use 'grid' or 'flowline')")

    if "output" in cfg:
        _write_output(surface, cfg["output"])
    return surface
